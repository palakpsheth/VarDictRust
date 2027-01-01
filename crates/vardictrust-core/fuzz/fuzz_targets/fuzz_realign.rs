#![no_main]

use std::collections::BTreeMap;
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::Path;
use std::sync::OnceLock;

use flate2::read::GzDecoder;
use libfuzzer_sys::fuzz_target;
use vardictrust_core::config::{
    CompatProfile, Config, COMPAT_OFF, COMPAT_SWITCH_COUNT, COMPAT_V1_1, COMPAT_V1_2, COMPAT_V1_3,
    COMPAT_VARDICTJAVA_1_8_3,
};
use vardictrust_core::realign::{
    adj_snv, adjust_mnp, find_35_match, find_35_match_compat, find_bp, find_mm3, find_mm5,
    realign_indels,
};
use vardictrust_core::reference::{LoadedRegion, Reference};
use vardictrust_core::regions::Region;
use vardictrust_core::tovars::ToVarsBuilder;
use vardictrust_core::types::Pos1;
use vardictrust_core::variations::{MnpContextKey, Sclip, Variation, VariationData, VariationMap};

#[path = "shared/accounting.rs"]
mod accounting;

use accounting::assert_accounting_invariants;

/// Assert the structural accounting invariants of a realigned [`VariationData`]:
/// reference coverage is never negative and every variation count is non-negative.
/// Pileup maps are `JavaHashMap`-like bookkeeping keyed by `i32` positions, so a
/// `p - 1` lookup at position 1 may legitimately leave a key at 0 (faithful to Java).
fn assert_variation_data_invariants(vd: &VariationData) {
    assert!(
        vd.max_read_length >= 0,
        "max_read_length must be non-negative: {}",
        vd.max_read_length
    );
    for (&pos, &cov) in &vd.ref_coverage {
        assert!(
            cov >= 0,
            "ref_coverage must be non-negative at {pos}: {cov}"
        );
    }
    for map in [&vd.non_insertion_variants, &vd.insertion_variants] {
        for (_, vm) in map.iter() {
            for (allele, var) in &vm.map {
                assert!(
                    var.cnt >= 0 && var.fwd >= 0 && var.rev >= 0 && var.hicnt >= 0,
                    "negative variation count for {allele}: cnt={}, fwd={}, rev={}, hicnt={}",
                    var.cnt,
                    var.fwd,
                    var.rev,
                    var.hicnt
                );
            }
        }
    }
}

/// 12-byte header + 2 * 258 bp max overhang.
const MAX_FUZZ_INPUT_BYTES: usize = 528;

/// Maximum overhang length (`258 bp` = 32 x 8B SWAR words + 2-byte tail).
const MAX_SWAR_OVERHANG_BP: usize = 258;
/// Real reference window slice used for `find_mm5` / `find_mm3` 8B SWAR probes.
const SWAR_REF_WINDOW_BP: usize = 1024;

static CACHED_REAL_REF: OnceLock<Option<Vec<u8>>> = OnceLock::new();

fn cached_real_ref() -> Option<&'static [u8]> {
    CACHED_REAL_REF
        .get_or_init(|| {
            let gz_path = Path::new(env!("CARGO_MANIFEST_DIR"))
                .join("../../../fixtures/v120/v120_real_loci.tsv.gz");
            let file = File::open(gz_path).ok()?;
            let reader = BufReader::new(GzDecoder::new(file));
            let mut out = Vec::with_capacity(4096);
            for line in reader.lines().map_while(Result::ok) {
                if let Some(rest) = line.strip_prefix("REF\t") {
                    if let Some(seq_col) = rest.split('\t').nth(4) {
                        out.extend_from_slice(seq_col.as_bytes());
                    }
                    if out.len() >= 4096 {
                        break;
                    }
                }
            }
            if out.len() < SWAR_REF_WINDOW_BP {
                return None;
            }
            out.truncate(4096);
            for b in &mut out {
                b.make_ascii_uppercase();
            }
            Some(out)
        })
        .as_deref()
}

fn decode_compat(mode: u8, mask64: u64) -> CompatProfile {
    match mode % 9 {
        0 => COMPAT_VARDICTJAVA_1_8_3,
        1 => COMPAT_OFF,
        2 => COMPAT_V1_1,
        3 => COMPAT_V1_2,
        4 => COMPAT_V1_3,
        5 => CompatProfile::only_switch((mask64 as usize) % COMPAT_SWITCH_COUNT)
            .unwrap_or(COMPAT_OFF),
        6 => CompatProfile::without_switch((mask64 as usize) % COMPAT_SWITCH_COUNT)
            .unwrap_or(COMPAT_OFF),
        _ => CompatProfile::from_mask(u128::from(mask64)),
    }
}

fn mutate_base(b: u8, selector: u8) -> u8 {
    match selector % 8 {
        0 => {
            if b == b'A' {
                b'C'
            } else {
                b'A'
            }
        }
        1 => {
            if b == b'G' {
                b'T'
            } else {
                b'G'
            }
        }
        2 => b'N',
        3 => b'R',
        4 => b'Y',
        5 => b.to_ascii_lowercase(),
        6 => b'#',
        _ => b'^',
    }
}

/// Fuzz `find_mm5` and `find_mm3` across `0..=258 bp` overhangs (8-byte SWAR aligned + tail)
/// against verbatim real reference bases from `fixtures/v120/v120_real_loci.tsv.gz`.
fn exercise_find_mm_swar(data: &[u8], seq5: &[u8], seq3: &[u8]) {
    let Some(real_pool) = cached_real_ref() else {
        return;
    };
    let max_pool_off = real_pool.len().saturating_sub(SWAR_REF_WINDOW_BP);
    let pool_off = usize::from(data[4]).saturating_mul(13) % max_pool_off.saturating_add(1);
    let win_seq = &real_pool[pool_off..pool_off + SWAR_REF_WINDOW_BP];
    let win_len = win_seq.len() as u32;

    let mut real_ref = Reference::new();
    real_ref.loaded_regions.push(LoadedRegion {
        chr: "chr1".to_string(),
        sequence_start: 1,
        sequence_end: win_len,
    });
    real_ref.region_sequences.push(win_seq.to_vec());

    let mut sc5_map: BTreeMap<i32, Sclip> = BTreeMap::new();
    let mut sc3_map: BTreeMap<i32, Sclip> = BTreeMap::new();

    // 1. Empty 0-bp overhang baseline.
    let empty_pos = i32::from(u16::from_le_bytes([data[2], data[3]]) % (win_len as u16)) + 1;
    let empty5 = find_mm5(&real_ref, "chr1", empty_pos, &[], &mut sc5_map);
    let empty3 = find_mm3(&real_ref, "chr1", empty_pos, &[], &mut sc3_map);
    assert_eq!(empty5.nm, 0);
    assert_eq!(empty3.nm, 0);

    // 2. Raw arbitrary fuzzer overhangs (`0..=258 bp`), including boundary/extreme coordinates.
    let raw5 = &seq5[..seq5.len().min(MAX_SWAR_OVERHANG_BP)];
    let raw3 = &seq3[..seq3.len().min(MAX_SWAR_OVERHANG_BP)];
    let probe_pos = match data[5] % 7 {
        0 => 1,
        1 => win_len as i32,
        2 => 0,
        3 => -1,
        4 => (win_len as i32) + 1,
        5 => i32::MAX,
        _ => i32::MIN,
    };
    let r5_raw = find_mm5(&real_ref, "chr1", probe_pos, raw5, &mut sc5_map);
    let r3_raw = find_mm3(&real_ref, "chr1", probe_pos, raw3, &mut sc3_map);
    assert!(r5_raw.nm >= 0, "find_mm5 negative nm: {}", r5_raw.nm);
    assert!(r3_raw.nm >= 0, "find_mm3 negative nm: {}", r3_raw.nm);

    // 3. Real-reference-anchored overhangs (`0..=258 bp`) covering full 8B SWAR word runs +
    //    unaligned 1..=7B tails, 0..=4 point mismatches, IUPAC bytes, and `#`/`^` markers.
    let ov_len = usize::from(u16::from_le_bytes([data[6], data[7]])) % (MAX_SWAR_OVERHANG_BP + 1);
    let max_start = win_seq.len().saturating_sub(ov_len.max(1));
    let start0 = usize::from(u16::from_le_bytes([data[8], data[9]])) % max_start.saturating_add(1);
    let base_slice = &win_seq[start0..start0 + ov_len];

    // 3a. 5' reverse SWAR scan (`find_mm5`): anchor `position` at the rightmost base (1-based).
    let mut ov5 = base_slice.to_vec();
    let pos5 = (start0 + ov_len) as i32;
    if !ov5.is_empty() {
        let mut_mode5 = data[10];
        if (mut_mode5 & 1) != 0 {
            // Single terminal mismatch at `ov_len - 1` triggers `reverse_swar_match_len`.
            let last = ov5.len() - 1;
            ov5[last] = mutate_base(ov5[last], mut_mode5 >> 4);
        }
        let extra_muts = usize::from((mut_mode5 >> 1) & 3);
        for k in 0..extra_muts {
            let idx = usize::from(seq5.get(k).copied().unwrap_or(data[1])) % ov5.len();
            ov5[idx] = mutate_base(ov5[idx], data[11].wrapping_add(k as u8));
        }
        sc5_map.insert(pos5.saturating_sub(ov_len as i32), Sclip::new());
    }
    let res5 = find_mm5(&real_ref, "chr1", pos5, &ov5, &mut sc5_map);
    assert!(res5.nm >= 0, "find_mm5 negative nm: {}", res5.nm);
    assert!(
        usize::try_from(res5.nm).is_ok_and(|n| n <= ov5.len()),
        "find_mm5 nm ({}) exceeded overhang length ({})",
        res5.nm,
        ov5.len()
    );

    // 3b. 3' forward SWAR scan (`find_mm3`): anchor `p` at the leftmost base (1-based).
    let mut ov3 = base_slice.to_vec();
    let pos3 = (start0 + 1) as i32;
    if !ov3.is_empty() {
        let mut_mode3 = data[11];
        if (mut_mode3 & 1) != 0 {
            // Single interior mismatch across 8B boundary triggers second/third forward SWAR runs.
            let m_idx = usize::from(u16::from_le_bytes([data[1], data[10]])) % ov3.len();
            ov3[m_idx] = mutate_base(ov3[m_idx], mut_mode3 >> 4);
        }
        let extra_muts = usize::from((mut_mode3 >> 1) & 3);
        for k in 0..extra_muts {
            let idx = usize::from(seq3.get(k).copied().unwrap_or(data[2])) % ov3.len();
            ov3[idx] = mutate_base(ov3[idx], data[10].wrapping_add(k as u8));
        }
        sc3_map.insert(pos3.saturating_add(ov_len as i32), Sclip::new());
    }
    let res3 = find_mm3(&real_ref, "chr1", pos3, &ov3, &mut sc3_map);
    assert!(res3.nm >= 0, "find_mm3 negative nm: {}", res3.nm);
    assert!(
        usize::try_from(res3.nm).is_ok_and(|n| n <= ov3.len()),
        "find_mm3 nm ({}) exceeded overhang length ({})",
        res3.nm,
        ov3.len()
    );
}

fn populate_sclip(sclip: &mut Sclip, overhang: &[u8], tie_probe: bool) {
    let bases = [b'A', b'C', b'G', b'T'];
    sclip.variation.cnt = 8;
    sclip.variation.fwd = 4;
    sclip.variation.rev = 4;
    sclip.variation.hicnt = 8;
    sclip.variation.pmean = 160.0;
    sclip.variation.qmean = 280.0;
    sclip.variation.mqmean = 480.0;
    sclip.variation.pstd = true;
    sclip.variation.qstd = true;
    for (idx, &raw) in overhang.iter().take(48).enumerate() {
        let pos_in_clip = idx as i32;
        let maj_base = match raw {
            b'A' | b'C' | b'G' | b'T' => raw,
            b'a' | b'c' | b'g' | b't' => raw.to_ascii_uppercase(),
            _ => bases[usize::from(raw) % 4],
        };
        let min_base = match maj_base {
            b'A' => b'C',
            b'C' => b'G',
            b'G' => b'T',
            _ => b'A',
        };
        let nt_entry = sclip.nt.entry(pos_in_clip).or_default();
        let seq_entry = sclip.seq.entry(pos_in_clip).or_default();
        if tie_probe && idx == 0 {
            // Exercise Switch 33 (`sclip_majority_count_first`): high-count lower-Q majority
            // (`cnt=6, qmean=26.0`) vs 1-read higher-Q error (`cnt=1, qmean=40.0`).
            nt_entry.insert(maj_base, 6);
            let mut maj_v = Variation::new();
            maj_v.cnt = 6;
            maj_v.qmean = 26.0;
            seq_entry.insert(maj_base, maj_v);

            nt_entry.insert(min_base, 1);
            let mut min_v = Variation::new();
            min_v.cnt = 1;
            min_v.qmean = 40.0;
            seq_entry.insert(min_base, min_v);
        } else {
            nt_entry.insert(maj_base, 7);
            let mut v = Variation::new();
            v.cnt = 7;
            v.qmean = 35.0;
            seq_entry.insert(maj_base, v);
        }
    }
}

fuzz_target!(|data: &[u8]| {
    if data.len() < 16 || data.len() > MAX_FUZZ_INPUT_BYTES {
        return;
    }

    let mode_byte = data[0];
    let dir = if mode_byte & 1 == 0 { 1 } else { -1 };
    let is_len3 = (mode_byte & 2) != 0;
    let tie_probe = (mode_byte & 4) != 0;
    let use_adaptor = (mode_byte & 8) != 0;
    let indel_len = (data[1] as i32).clamp(1, 200);
    let pos = (u16::from_le_bytes([data[2], data[3]]) as i32).clamp(1, 512);
    let mask64 = u64::from_le_bytes([
        data[4], data[5], data[6], data[7], data[8], data[9], data[10], data[11],
    ]);

    let mut config = Config::default();
    config.compat = decode_compat(mode_byte >> 4, mask64);
    if use_adaptor {
        config.adaptor.push("AGATCGGAAGAGC".to_string());
    }

    let rest = &data[12..];
    let mid = rest.len() / 2;
    let seq5 = &rest[..mid];
    let seq3 = &rest[mid..];

    let _ = find_35_match(seq5, seq3, is_len3);
    let _ = find_35_match_compat(seq5, seq3, false, config.compat.exact_35_overlap);
    exercise_find_mm_swar(data, seq5, seq3);

    let bases = [b'A', b'C', b'G', b'T', b'N'];
    let mut ref_seq: Vec<u8> = rest
        .iter()
        .take(512)
        .map(|&b| bases[(b as usize) % bases.len()])
        .collect();
    if ref_seq.len() < 64 {
        ref_seq.resize(64, b'A');
    }
    let chr_len = ref_seq.len() as u32;
    let mut reference = Reference::new();
    reference.loaded_regions.push(LoadedRegion {
        chr: "chr1".to_string(),
        sequence_start: 1,
        sequence_end: chr_len,
    });
    reference.region_sequences.push(ref_seq.clone());
    reference.seed.index_sequence(&ref_seq, 1, chr_len, chr_len);
    reference
        .reference_sequences
        .insert("chr1".to_string(), ref_seq.clone());

    let _ = find_bp(seq5, pos, &reference, dir, "chr1", indel_len, chr_len);

    // Exercise `realign_indels` and `adj_snv` under `Switch 33` (`sclip_majority_count_first`),
    // `Switch 37` (`adj_snv_full_sclip_match`), and `Switch 19` (`adaptor_all_consensus_dirs`).
    let anchor = (pos as u32).clamp(4, chr_len.saturating_sub(4).max(4)) as i32;
    let region = Region {
        chr: "chr1".to_string(),
        start: Pos1(1),
        end: Pos1(chr_len),
        gene: "FUZZ_REALIGN".to_string(),
        amplicon: None,
    };
    let mut vd = VariationData::new();
    vd.max_read_length = 100;
    vd.ref_coverage.insert(anchor, 20);

    // Seed SNV candidate at `anchor` + 1-bp / multi-bp 3' soft-clip at `anchor + 1` for `adj_snv` (`Switch 37`).
    let ref_b = ref_seq.get((anchor - 1) as usize).copied().unwrap_or(b'A');
    let alt_b = if ref_b == b'A' { b'G' } else { b'A' };
    let mut vmap = VariationMap::new();
    let mut ref_var = Variation::new();
    ref_var.cnt = 12;
    ref_var.fwd = 6;
    ref_var.rev = 6;
    ref_var.hicnt = 12;
    ref_var.pmean = 240.0;
    ref_var.qmean = 420.0;
    ref_var.mqmean = 720.0;
    vmap.map.insert((ref_b as char).to_string(), ref_var);

    let mut snv_var = Variation::new();
    snv_var.cnt = 4;
    snv_var.fwd = 2;
    snv_var.rev = 2;
    snv_var.hicnt = 4;
    snv_var.pmean = 40.0;
    snv_var.qmean = 140.0;
    snv_var.mqmean = 240.0;
    snv_var.pstd = true;
    snv_var.qstd = true;
    vmap.map.insert((alt_b as char).to_string(), snv_var);
    vd.non_insertion_variants.insert(anchor, vmap);

    // 3' soft-clip at `anchor`: 1-bp vs multi-bp (up to 48 bp) overhang starting with `alt_b`
    // so both `adj_snv` (`Switch 37`) and `realignlgins30` (`Switch 41`) are actively fuzzed.
    let sclip_len = if (mode_byte & 2) != 0 {
        1usize
    } else {
        seq3.len().clamp(2, 48)
    };
    let mut clip3_bytes = Vec::with_capacity(sclip_len);
    clip3_bytes.push(alt_b);
    for i in 1..sclip_len {
        let b = if (mode_byte & 1) != 0 {
            ref_seq
                .get((anchor as usize).saturating_add(i).saturating_sub(1))
                .copied()
                .unwrap_or(b'C')
        } else {
            bases[usize::from(seq3.get(i).copied().unwrap_or(0)) % 4]
        };
        clip3_bytes.push(b);
    }
    let mut sc3 = Sclip::new();
    populate_sclip(&mut sc3, &clip3_bytes, tie_probe);
    let p3_sep = i32::from(data[1] as i8).clamp(-32, 32);
    let p3 = anchor.saturating_add(p3_sep).clamp(1, chr_len as i32);
    vd.soft_clips_3_end.insert(p3, sc3);

    if !seq5.is_empty() {
        let mut sc5 = Sclip::new();
        populate_sclip(&mut sc5, seq5, tie_probe);
        vd.soft_clips_5_end.insert(anchor, sc5);
    }

    // Seed a 3-bp MNP + partial prefix/suffix sub-variants and `mnp_obs` buckets so
    // `adjust_mnp` (`Switch 40`, `mnp_exact_right_fold`) is actively fuzzed.
    if anchor.saturating_add(3) <= chr_len as i32 {
        let mnp_pos = anchor;
        let suf_pos = anchor + 2;
        vd.ref_coverage.entry(mnp_pos).or_insert(16);
        vd.mnp
            .entry(mnp_pos)
            .or_default()
            .insert("G&TG".to_string(), 5);
        let mut mnp_v = Variation::new();
        mnp_v.cnt = 5;
        mnp_v.fwd = 3;
        mnp_v.rev = 2;
        mnp_v.hicnt = 5;
        mnp_v.pmean = 100.0;
        mnp_v.qmean = 185.0;
        mnp_v.mqmean = 300.0;
        vd.non_insertion_variants
            .get_or_put_with(mnp_pos, VariationMap::new)
            .map
            .insert("G&TG".to_string(), mnp_v);

        let mut suf_v = Variation::new();
        suf_v.cnt = 2;
        suf_v.fwd = 1;
        suf_v.rev = 1;
        suf_v.hicnt = 2;
        suf_v.pmean = 20.0;
        suf_v.qmean = 74.0;
        suf_v.mqmean = 120.0;
        vd.non_insertion_variants
            .get_or_put_with(suf_pos, VariationMap::new)
            .map
            .insert("G".to_string(), suf_v);

        if config.compat.mnp_exact_right_fold {
            let mut ck = MnpContextKey::default();
            ck.unwalked_cov_gap = u32::from(data[2] % 8);
            ck.up_len = 2;
            ck.up_seq[0] = b'T';
            ck.up_seq[1] = b'G';
            ck.up_cov_mask = u16::from(data[3] & 0b11);
            ck.up_hq_mask = u16::from((data[3] >> 2) & 0b11);
            ck.up_anchor_len[1] = 1;
            vd.mnp_obs
                .entry(suf_pos)
                .or_default()
                .entry("G".to_string())
                .or_default()
                .insert(ck, 2);
        }
    }

    adjust_mnp(&reference, "chr1", chr_len, &region, &config, &mut vd);
    realign_indels(
        None,
        &mut reference,
        "chr1",
        chr_len,
        &region,
        &config,
        &mut vd,
    );
    adj_snv(&reference, "chr1", &config, &mut vd);

    assert_variation_data_invariants(&vd);

    // Same end-of-pipeline accounting invariants `fuzz_parse_and_realign` asserts:
    // finalize the realigned `VariationData` through `ToVarsBuilder` and check every
    // emitted variant row under the active `CompatProfile`.
    let mut chr_lengths = std::collections::HashMap::new();
    chr_lengths.insert("chr1".to_string(), chr_len as usize);
    let builder = ToVarsBuilder::new(&reference, &region, &chr_lengths, &config);
    let aligned = builder.build_aligned_variants(&vd);
    for (_, vars) in aligned.iter() {
        for v in &vars.variants {
            assert_accounting_invariants(v, &config.compat, false, false);
        }
        if let Some(ref rv) = vars.ref_variant {
            assert_accounting_invariants(rv, &config.compat, true, false);
        }
    }
});
