#![no_main]

use std::cell::Cell;
use std::collections::{BTreeMap, BTreeSet, HashSet};
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::Path;
use std::sync::{Arc, Once, OnceLock};

use flate2::read::GzDecoder;
use libfuzzer_sys::fuzz_target;
use vardictrust_core::config::{
    CompatProfile, Config, OrientationBiasConfig, WorkflowPreset, COMPAT_OFF, COMPAT_SWITCH_COUNT,
    COMPAT_V1_1, COMPAT_V1_2, COMPAT_V1_3, COMPAT_VARDICTJAVA_1_8_3,
};
use vardictrust_core::hotspot::{
    left_align_cpra_with_window, parse_hotspot_bytes, HotspotCatalog, HotspotConfig, HotspotSource,
};
use vardictrust_core::hotspot_builtin::BuiltinAssembly;
use vardictrust_core::javamap::JavaHashMap;
use vardictrust_core::noise::NoiseModelConfig;
use vardictrust_core::orientation::{
    channel_index, evaluate_learned_obp, SampleOrientationAggregator,
};
use vardictrust_core::output::vcf::{
    build_single_vcf_event, format_paired_vcf_record, SingleVcfEvent,
};
use vardictrust_core::postprocess::amplicon::{
    aggregate_sample_amplicon_vars, amplicon_post_process, amplicon_post_process_streaming,
    amplicon_retain_strict_bounds, amplicon_select_vcf_rows_for_config,
};
use vardictrust_core::postprocess::simple::simple_post_process;
use vardictrust_core::postprocess::somatic::{somatic_post_process_at, PositionPipelineFn};
use vardictrust_core::reference::{LoadedRegion, Reference};
use vardictrust_core::regions::{AmpliconInfo, Region};
use vardictrust_core::stats::fisher::FisherExact;
use vardictrust_core::types::{Pos1, VardictError};
use vardictrust_core::variations::{Variant, Vars};

/// Maximum accepted libFuzzer input payload (`4 KiB`) to bound per-iteration runtime.
const MAX_FUZZ_INPUT_BYTES: usize = 4096;
/// Maximum number of distinct genomic positions per `JavaHashMap<i32, Vars>` or `BTreeMap`.
const MAX_POSITIONS: usize = 32;
/// Maximum `Region` and `AmpliconInfo` interval span (`256 bp`, `AR-06`).
const MAX_SPAN_BP: u32 = 256;
/// Floor (`> 16_777_216 = MAX_DENSE_FISHER_SUPPORT`) triggering unimodal `FisherExact`.
const UNIMODAL_FLOOR: i32 = 16_777_220;

static CACHED_REAL_HOTSPOT_REF: OnceLock<Option<Vec<u8>>> = OnceLock::new();

fn cached_real_hotspot_ref() -> Option<&'static [u8]> {
    CACHED_REAL_HOTSPOT_REF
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
            if out.len() < 256 {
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

fn decode_compat(sel: u8, mask64: u64) -> CompatProfile {
    match sel % 9 {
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

fn fuzz_hotspot_catalog(
    cur: &mut ByteCursor<'_>,
    reg_start: u32,
    reg_end: u32,
) -> Option<(HotspotConfig, Arc<HotspotCatalog>)> {
    // Policy B `effective_min_vd`: duplex (`duplex_cnt >= 1`) => 1, simplex (`0`) => 2.
    let builtin_hs = HotspotConfig::builtin();
    assert_eq!(builtin_hs.effective_min_vd(0), 2);
    let dup_cnt = u32::from(cur.u16()).saturating_add(1);
    assert_eq!(builtin_hs.effective_min_vd(dup_cnt), 1);
    assert_eq!(builtin_hs.effective_min_vd(u32::MAX), 1);

    let ov_vd = i32::from(cur.u8() % 10) + 1;
    let override_hs = HotspotConfig {
        source: HotspotSource::Builtin,
        min_af: cur.f64_bounded(1.0).clamp(0.0001, 1.0),
        min_vd_override: Some(ov_vd),
    };
    assert_eq!(override_hs.effective_min_vd(0), ov_vd);
    assert_eq!(override_hs.effective_min_vd(dup_cnt), ov_vd);

    let mode = cur.u8();
    let mut ref_obj = Reference::new();
    let mut normalized_entry: Option<(u32, String, String)> = None;
    let acgt = [b'A', b'C', b'G', b'T'];

    if let Some(real_pool) = cached_real_hotspot_ref() {
        let win_len = 160usize.min(real_pool.len());
        let off =
            usize::from(cur.u16()) % real_pool.len().saturating_sub(win_len).saturating_add(1);
        let win_seq = &real_pool[off..off + win_len];
        let win_start1 = reg_start.min((i32::MAX as u32).saturating_sub(win_len as u32));
        let win_end1 = win_start1.saturating_add(win_len as u32 - 1);
        ref_obj.loaded_regions.push(LoadedRegion {
            chr: "chr1".to_string(),
            sequence_start: win_start1,
            sequence_end: win_end1,
        });
        ref_obj.region_sequences.push(win_seq.to_vec());

        let rel = usize::from(cur.u8()) % win_len.saturating_sub(12).max(1);
        let pos1 = win_start1.saturating_add(rel as u32);
        let r_len = (usize::from(cur.u8() % 10) + 1).min(win_len - rel);
        let ref_in = &win_seq[rel..rel + r_len];
        let mut alt_in = Vec::with_capacity(14);
        match cur.u8() % 4 {
            0 => {
                alt_in.extend_from_slice(ref_in);
                let flip = usize::from(cur.u8()) % alt_in.len();
                alt_in[flip] = if alt_in[flip] == b'C' { b'T' } else { b'C' };
            }
            1 => {
                let keep = (r_len / 2).max(1);
                alt_in.extend_from_slice(&ref_in[..keep]);
            }
            2 => {
                alt_in.extend_from_slice(ref_in);
                let ins_len = (usize::from(cur.u8()) % 6) + 1;
                alt_in.extend_from_slice(&win_seq[rel..(rel + ins_len).min(win_len)]);
            }
            _ => {
                let a_len = (usize::from(cur.u8()) % 10) + 1;
                for _ in 0..a_len {
                    alt_in.push(acgt[usize::from(cur.u8()) % 4]);
                }
            }
        }
        let (lp, lr, la) = left_align_cpra_with_window(pos1, ref_in, &alt_in, win_start1, win_seq);
        assert!(!lr.is_empty() && !la.is_empty());
        assert_eq!(
            left_align_cpra_with_window(lp, lr.as_bytes(), la.as_bytes(), win_start1, win_seq),
            (lp, lr.clone(), la.clone()),
            "left_align_cpra_with_window must be idempotent"
        );
        if lr != la
            && lr.bytes().all(|c| matches!(c, b'A' | b'C' | b'G' | b'T'))
            && la.bytes().all(|c| matches!(c, b'A' | b'C' | b'G' | b'T'))
        {
            normalized_entry = Some((lp, lr, la));
        }
        // Probe right-shifted duplicate against inverted/extreme coordinates for panic-freedom.
        let _ = left_align_cpra_with_window(0, ref_in, &alt_in, win_start1, win_seq);
        let _ = left_align_cpra_with_window(u32::MAX, ref_in, &alt_in, win_start1, win_seq);
    }

    let span = reg_end.saturating_sub(reg_start).saturating_add(1);
    let hit_pos = reg_start
        .saturating_add(u32::from(cur.u8()) % span)
        .min(i32::MAX as u32);
    let rb = acgt[usize::from(cur.u8()) % 4];
    let ab =
        acgt[(usize::from(cur.u8()) % 3 + 1 + acgt.iter().position(|&x| x == rb).unwrap_or(0)) % 4];

    let catalog = match mode % 5 {
        0 => {
            let cat = HotspotCatalog::Builtin(BuiltinAssembly::Grch38);
            assert!(cat.matches_cpra("chr17", 7_674_220, "C", "T"));
            assert!(cat.overlaps_position_window("17", 7_674_220));
            cat
        }
        1 => HotspotCatalog::Builtin(BuiltinAssembly::Grch37),
        2 => {
            let asm = if (mode & 8) == 0 {
                BuiltinAssembly::Grch38
            } else {
                BuiltinAssembly::Grch37
            };
            HotspotCatalog::BuiltinSolid(asm)
        }
        3 => {
            let asm = if (mode & 8) == 0 {
                BuiltinAssembly::Grch38
            } else {
                BuiltinAssembly::Grch37
            };
            HotspotCatalog::BuiltinHeme(asm)
        }
        _ => {
            let mut buf = format!("chr1\t{hit_pos}\t{}\t{}\n", rb as char, ab as char);
            if let Some((lp, ref lr, ref la)) = normalized_entry {
                if lp >= 1 {
                    buf.push_str(&format!("chr1\t{lp}\t{lr}\t{la}\n"));
                }
            }
            if cur.bool() && hit_pos >= 1 {
                let s0 = hit_pos - 1;
                let e1 = hit_pos.saturating_add(u32::from(cur.u8() % 24));
                if s0 < e1 {
                    buf.push_str(&format!("chr1\t{s0}\t{e1}\n"));
                }
            }
            match parse_hotspot_bytes(buf.as_bytes()) {
                Ok(tbl) => HotspotCatalog::Custom(tbl),
                Err(_) => HotspotCatalog::Builtin(BuiltinAssembly::Grch38),
            }
        }
    };

    let rs = (rb as char).to_string();
    let as_ = (ab as char).to_string();
    let ref_opt = (!ref_obj.loaded_regions.is_empty()).then_some(&ref_obj);
    for &(q_chr, q_pos, q_ref, q_alt) in &[
        ("chr1", hit_pos as i32, rs.as_str(), as_.as_str()),
        ("1", hit_pos as i32, rs.as_str(), as_.as_str()),
        ("chr1", hit_pos as i32, rs.as_str(), rs.as_str()),
        ("chr1", hit_pos as i32, rs.as_str(), "."),
        ("chr1", hit_pos as i32, rs.as_str(), "<INS>"),
        ("chr1", cur.i32(), rs.as_str(), as_.as_str()),
        ("chr17", 7_674_221i32, "G", "A"),
    ] {
        let hit = catalog.matches_cpra(q_chr, q_pos, q_ref, q_alt);
        if q_pos <= 0 || q_ref == q_alt || q_alt == "." || q_alt.starts_with('<') {
            assert!(!hit);
        }
        if hit {
            assert!(catalog.overlaps_position_window(q_chr, q_pos));
        }
        let mut v = Variant::new();
        v.start_pos = q_pos;
        v.end_pos = q_pos;
        v.ref_allele = q_ref.to_string();
        v.var_allele = q_alt.to_string();
        let mv = catalog.matches_variant(q_chr, &v, ref_opt);
        if hit {
            assert!(mv);
        }
        v.null_record = true;
        assert!(!catalog.matches_variant(q_chr, &v, ref_opt));
    }
    if let Some((lp, ref lr, ref la)) = normalized_entry {
        let mut iv = Variant::new();
        iv.start_pos = (lp as i32).max(1);
        iv.end_pos = iv.start_pos;
        iv.ref_allele = lr.clone();
        iv.var_allele = la.clone();
        let _ = catalog.matches_variant("chr1", &iv, ref_opt);
    }

    if (mode & 0x80) != 0 {
        let hs_cfg = if (mode & 0x40) == 0 {
            builtin_hs
        } else {
            override_hs
        };
        Some((hs_cfg, Arc::new(catalog)))
    } else {
        None
    }
}

fn fuzz_orientation_aggregator(cur: &mut ByteCursor<'_>, exact_binary_half_even: bool) {
    let acgt = [b'A', b'C', b'G', b'T'];
    let raw_r = cur.u8();
    let raw_a = cur.u8();
    assert_eq!(channel_index(raw_r, raw_r), None);
    if let Some(idx) = channel_index(raw_r, raw_a) {
        assert!(idx < 12);
        assert_eq!(
            channel_index(raw_r.to_ascii_lowercase(), raw_a.to_ascii_lowercase()),
            Some(idx)
        );
    }

    let mut agg = SampleOrientationAggregator::new();
    let n_obs = usize::from(cur.u8() % 48);
    // Optional skewed directional channel burst so EM learns non-zero `pi_f1` or `pi_f2`.
    let skew_r = acgt[usize::from(cur.u8()) % 4];
    let skew_a = acgt[(acgt.iter().position(|&b| b == skew_r).unwrap_or(0) + 1) % 4];
    let skew_f1 = cur.bool();
    for i in 0..n_obs {
        let (rb, ab, rf1, rf2, af1, af2, has_duplex) = if i < 12 && (cur.u8() & 3) == 0 {
            let (a1, a2) = if skew_f1 { (6, 0) } else { (0, 6) };
            (skew_r, skew_a, 40, 40, a1, a2, false)
        } else {
            let sel = cur.u8();
            let rb = if (sel & 1) == 0 {
                acgt[usize::from(cur.u8()) % 4]
            } else {
                cur.u8()
            };
            let ab = if (sel & 2) == 0 {
                acgt[usize::from(cur.u8()) % 4]
            } else {
                cur.u8()
            };
            let (rf1, rf2, af1, af2) = match (sel >> 2) & 3 {
                0 => (0, 0, 0, 0),
                1 => (u32::MAX, u32::MAX, u32::MAX, 0),
                2 => (
                    u32::from(cur.u16()),
                    u32::from(cur.u16()),
                    u32::from(cur.u8()),
                    u32::from(cur.u8()),
                ),
                _ => (
                    u32::from(cur.u8()) + 10,
                    u32::from(cur.u8()) + 10,
                    u32::from(cur.u8() % 16),
                    u32::from(cur.u8() % 16),
                ),
            };
            (rb, ab, rf1, rf2, af1, af2, (sel & 0x10) != 0)
        };
        agg.observe_snv(rb, ab, rf1, rf2, af1, af2, has_duplex);
    }

    let priors = agg.fit();
    for cp in priors.channels {
        assert!(
            cp.pi_bio.is_finite() && (0.0..=1.0).contains(&cp.pi_bio),
            "pi_bio out of [0, 1]: {}",
            cp.pi_bio
        );
        assert!(
            cp.pi_f1.is_finite() && (0.0..=1.0).contains(&cp.pi_f1),
            "pi_f1 out of [0, 1]: {}",
            cp.pi_f1
        );
        assert!(
            cp.pi_f2.is_finite() && (0.0..=1.0).contains(&cp.pi_f2),
            "pi_f2 out of [0, 1]: {}",
            cp.pi_f2
        );
        assert!(
            ((cp.pi_bio + cp.pi_f1 + cp.pi_f2) - 1.0).abs() < 1e-9,
            "ChannelPrior sum != 1.0: {cp:?}"
        );
    }
    assert!(!priors.to_string().is_empty());

    let skew_r_s = (skew_r as char).to_string();
    let skew_a_s = (skew_a as char).to_string();
    let max_fdr = cur.f64_bounded(1.0).clamp(0.0, 1.0);
    for idx in 0..6usize {
        let (r_s, a_s) = match idx {
            0 => (skew_r_s.clone(), skew_a_s.clone()),
            1 => ("AC".to_string(), "GT".to_string()),
            2 => ("C".to_string(), ".".to_string()),
            _ => (
                (acgt[usize::from(cur.u8()) % 4] as char).to_string(),
                (acgt[usize::from(cur.u8()) % 4] as char).to_string(),
            ),
        };
        let (rf1, rf2, af1, af2) = if idx == 3 {
            (u32::MAX, u32::MAX, 10, 0)
        } else if idx == 0 {
            (
                50,
                50,
                if skew_f1 { 8 } else { 0 },
                if skew_f1 { 0 } else { 8 },
            )
        } else {
            (
                u32::from(cur.u16()),
                u32::from(cur.u16()),
                u32::from(cur.u16()),
                u32::from(cur.u16()),
            )
        };
        let has_duplex = idx == 4 || cur.bool();
        let exact_he = if idx == 5 {
            !exact_binary_half_even
        } else {
            exact_binary_half_even
        };
        let (obp, filtered) = evaluate_learned_obp(
            &priors, &r_s, &a_s, rf1, rf2, af1, af2, has_duplex, max_fdr, exact_he,
        );
        assert!(
            obp.is_finite() && (0.0..=1.0).contains(&obp),
            "evaluate_learned_obp out of [0, 1]: {obp}"
        );
        if has_duplex {
            assert_eq!((obp, filtered), (1.0, false));
        }
    }
}

struct ByteCursor<'a> {
    data: &'a [u8],
    pos: usize,
}

impl<'a> ByteCursor<'a> {
    fn new(data: &'a [u8]) -> Self {
        Self { data, pos: 0 }
    }

    fn u8(&mut self) -> u8 {
        if self.data.is_empty() {
            return 0;
        }
        let idx = self.pos % self.data.len();
        self.pos = self.pos.wrapping_add(1);
        self.data.get(idx).copied().unwrap_or(0)
    }

    fn bool(&mut self) -> bool {
        (self.u8() & 1) != 0
    }

    fn u16(&mut self) -> u16 {
        u16::from_le_bytes([self.u8(), self.u8()])
    }

    fn i32(&mut self) -> i32 {
        i32::from_le_bytes([self.u8(), self.u8(), self.u8(), self.u8()])
    }

    fn u64(&mut self) -> u64 {
        u64::from_le_bytes([
            self.u8(),
            self.u8(),
            self.u8(),
            self.u8(),
            self.u8(),
            self.u8(),
            self.u8(),
            self.u8(),
        ])
    }

    fn f64_bounded(&mut self, max_val: f64) -> f64 {
        match self.u8() & 0x0f {
            0 => 0.0,
            1 => -0.0,
            2 => 0.01,
            3 => 0.05,
            4 => 0.25,
            5 => 0.5,
            6 => 1.0,
            7 => f64::from_bits(0x3f0a_36e2_eb1c_432d), // 5e-5 HALF_EVEN tie
            _ => (f64::from(self.u16()) / 65535.0) * max_val,
        }
    }

    fn dna_string(&mut self, max_len: usize) -> String {
        const BASES: &[u8; 5] = b"ACGTN";
        let len = (usize::from(self.u8()) % max_len.max(1)).saturating_add(1);
        let mut out = String::with_capacity(len);
        for _ in 0..len {
            let b = BASES[usize::from(self.u8()) % BASES.len()] as char;
            out.push(b);
        }
        out
    }
}

fn check_fisher_table(ref_fwd: i32, ref_rev: i32, alt_fwd: i32, alt_rev: i32) {
    let mut or_buf = String::with_capacity(32);
    for java_fisher in [false, true] {
        let fe = FisherExact::new_with_mode(ref_fwd, ref_rev, alt_fwd, alt_rev, java_fisher);
        for p in [
            fe.get_p_value(),
            fe.get_p_value_greater(),
            fe.get_p_value_less(),
        ] {
            assert!(
                p.is_finite(),
                "FisherExact p-value non-finite ({p}) for ({ref_fwd}, {ref_rev}, {alt_fwd}, {alt_rev}, java_fisher={java_fisher})"
            );
            assert!(
                (0.0..=1.0).contains(&p),
                "FisherExact p-value {p} outside [0, 1] for ({ref_fwd}, {ref_rev}, {alt_fwd}, {alt_rev}, java_fisher={java_fisher})"
            );
        }
        or_buf.clear();
        fe.write_odds_ratio_into(&mut or_buf);
        assert!(
            !or_buf.is_empty(),
            "write_odds_ratio_into empty for ({ref_fwd}, {ref_rev}, {alt_fwd}, {alt_rev}, java_fisher={java_fisher})"
        );
    }
}

fn fuzz_fisher_exact(cur: &mut ByteCursor<'_>) {
    // 1. Standard dense counts in 0..=2_048 AND negative / mixed-sign `i32` counts
    //    (exercising negative-count clamping in `FisherExact::new_with_mode`).
    let (rf, rr, af, ar) = match cur.u8() & 0x0f {
        0 => (0, 0, 0, 0),
        1 => (
            0,
            0,
            i32::from(cur.u16() % 2049),
            i32::from(cur.u16() % 2049),
        ),
        2 => (
            i32::from(cur.u16() % 2049),
            0,
            i32::from(cur.u16() % 2049),
            0,
        ),
        3 => (i32::MIN, -1, i32::from(cur.u16() % 2049), -42),
        4 => (
            cur.i32().min(-1),
            i32::from(cur.u16() % 2049),
            cur.i32().min(-1),
            i32::from(cur.u16() % 2049),
        ),
        5 => (
            cur.i32().min(0),
            cur.i32().min(0),
            cur.i32().min(0),
            cur.i32().min(0),
        ),
        _ => (
            i32::from(cur.u16() % 2049),
            i32::from(cur.u16() % 2049),
            i32::from(cur.u16() % 2049),
            i32::from(cur.u16() % 2049),
        ),
    };
    check_fisher_table(rf, rr, af, ar);

    // 2. 1/64-gated medium dense counts in 0..=8_192.
    let gate = cur.u8() & 0x3f;
    if gate == 0 {
        let m_rf = i32::from(cur.u16() % 8193);
        let m_rr = i32::from(cur.u16() % 8193);
        let m_af = i32::from(cur.u16() % 8193);
        let m_ar = i32::from(cur.u16() % 8193);
        check_fisher_table(m_rf, m_rr, m_af, m_ar);
    } else if gate == 1 {
        // 3. 1/64-gated bounded-sigma unimodal ultra-deep shapes (AR-03).
        let j0 = i32::from(cur.u16() % 512);
        let j1 = i32::from(cur.u16() % 512);
        if cur.bool() {
            let c1 = i32::from(cur.u16() % 2049);
            let c2 = i32::from(cur.u16() % 2049);
            check_fisher_table(UNIMODAL_FLOOR + j0, c1, c2, UNIMODAL_FLOOR + j1);
        } else {
            let a0 = i32::from(cur.u16() % 513);
            let a1 = i32::from(cur.u16() % 513);
            check_fisher_table(1_100_000_000 + j0, 1_100_000_000 + j1, a0, a1);
        }
    }
}

fn reduce_iupac_alt_outside_brackets(alt: &str) -> String {
    let bytes = alt.as_bytes();
    let mut out = String::with_capacity(bytes.len());
    let mut i = 0usize;
    while i < bytes.len() {
        let b = bytes[i];
        if b == b'<' {
            if let Some(rel_close) = bytes[i + 1..].iter().position(|&c| c == b'>') {
                out.push_str(&alt[i..=i + 1 + rel_close]);
                i += rel_close + 2;
                continue;
            }
        }
        let mapped = match b {
            b'A' | b'a' | b'W' | b'w' | b'M' | b'm' | b'R' | b'r' | b'D' | b'd' | b'H' | b'h'
            | b'V' | b'v' => b'A',
            b'C' | b'c' | b'S' | b's' | b'Y' | b'y' | b'B' | b'b' => b'C',
            b'G' | b'g' | b'K' | b'k' => b'G',
            b'T' | b't' | b'U' | b'u' => b'T',
            b'N' | b'n' => b'N',
            b'-' | b'+' | b'&' | b'#' | b'^' | b'<' | b'>' | b'/' => b,
            _ => b'N',
        };
        out.push(mapped as char);
        i += 1;
    }
    out
}

fn synth_variant_at(cur: &mut ByteCursor<'_>, anchor_pos: i32, compat: &CompatProfile) -> Variant {
    let reconcile_vd_dp = compat.reconcile_vd_dp;
    let mut v = Variant::new();
    let kind_sel = cur.u8() % 10;
    let shift = i32::from(cur.u8() % 5) - 1;
    v.start_pos = anchor_pos.saturating_add(shift).max(1);

    match kind_sel {
        0 => {
            // Reference-matching row
            let b = b"ACGT"[usize::from(cur.u8()) % 4] as char;
            v.ref_allele = b.to_string();
            v.var_allele = b.to_string();
            v.description = b.to_string();
            v.end_pos = v.start_pos;
        }
        1..=3 => {
            // SNV (occasionally injecting IUPAC ambiguity code into ALT)
            let r_idx = usize::from(cur.u8()) % 4;
            let rb = b"ACGT"[r_idx] as char;
            let ab = if (cur.u8() & 7) == 0 {
                b"RYMKSWBDHV"[usize::from(cur.u8()) % 10] as char
            } else {
                let a_idx = (r_idx + 1 + usize::from(cur.u8()) % 3) % 4;
                b"ACGT"[a_idx] as char
            };
            v.ref_allele = rb.to_string();
            v.var_allele = ab.to_string();
            v.description = ab.to_string();
            v.end_pos = v.start_pos;
        }
        4 => {
            // Deletion matching MINUS_NUM_NUM (-\d\d) to exercise combineAnalysis & splice filter
            let del_len = usize::from(cur.u8() % 14) + 10; // 10..=23
            let deleted = cur.dna_string(del_len);
            v.ref_allele = format!("A{deleted}");
            v.var_allele = "A".to_string();
            v.description = format!("-{}{deleted}", deleted.len());
            v.end_pos = v.start_pos.saturating_add(deleted.len() as i32);
        }
        5 => {
            // Long insertion (nt.len() > 10) to exercise combineAnalysis
            let ins = cur.dna_string(14);
            v.ref_allele = "G".to_string();
            v.var_allele = format!("G{ins}");
            v.description = format!("+{ins}");
            v.end_pos = v.start_pos;
        }
        6 => {
            // Complex MNP with shared prefix/suffix to exercise adj_complex()
            let mid_r = cur.dna_string(6);
            let mid_a = cur.dna_string(6);
            v.ref_allele = format!("AC{mid_r}GT");
            v.var_allele = format!("AC{mid_a}GT");
            v.description = format!("-{}&{}", v.ref_allele.len(), v.var_allele);
            v.end_pos = v.start_pos.saturating_add(v.ref_allele.len() as i32 - 1);
        }
        7 => {
            // Symbolic SV allele
            let sv_tok = ["<DEL>", "<DUP>", "<INV>", "<INS>"][usize::from(cur.u8()) % 4];
            v.ref_allele = "C".to_string();
            v.var_allele = sv_tok.to_string();
            v.description = sv_tok.to_string();
            v.end_pos = v.start_pos.saturating_add(i32::from(cur.u8() % 120) + 1);
        }
        8 => {
            // N-containing reference allele
            v.ref_allele = "AN".to_string();
            v.var_allele = "AT".to_string();
            v.description = "#AT".to_string();
            v.end_pos = v.start_pos.saturating_add(1);
        }
        _ => {
            v.ref_allele = cur.dna_string(16);
            v.var_allele = cur.dna_string(16);
            v.description = format!("^{}", v.var_allele);
            v.end_pos = v
                .start_pos
                .saturating_add(i32::from(cur.u8() % 16))
                .max(v.start_pos);
        }
    }

    let fwd = i32::from(cur.u8() % 64);
    let rev = i32::from(cur.u8() % 64);
    v.fwd = fwd;
    v.rev = rev;
    v.pos_coverage = if cur.bool() {
        // Low coverage window (< min_reads + 3) so combineAnalysis triggers
        i32::from(cur.u8() % 5) + 1
    } else {
        fwd.saturating_add(rev).max(1)
    };
    v.ref_fwd_cov = i32::from(cur.u8() % 80);
    v.ref_rev_cov = i32::from(cur.u8() % 80);
    v.total_pos_cov = v
        .pos_coverage
        .saturating_add(v.ref_fwd_cov)
        .saturating_add(v.ref_rev_cov)
        .max(1);
    v.hicnt = if cur.bool() {
        v.pos_coverage.max(2)
    } else {
        i32::from(cur.u8() % 16)
    };
    v.hicov = v.total_pos_cov.max(v.hicnt);
    v.f1r2 = i32::from(cur.u8() % 32);
    v.f2r1 = i32::from(cur.u8() % 32);
    v.ref_f1r2 = i32::from(cur.u8() % 40);
    v.ref_f2r1 = i32::from(cur.u8() % 40);

    // Bias towards passing is_good_var while frequently injecting noise-level normal rows (#45)
    // with non-zero `extra_freq`/`hi_freq` so `is_noise` + `reconcile_variant_dp_with_tie` is tested.
    if (cur.u8() & 3) == 0 {
        // Noise candidate for Variant::is_noise()
        v.mean_quality = f64::from(cur.u8() % 11);
        v.qstd = false;
        v.pos_coverage = i32::from(cur.u8() % 3) + 1;
        v.frequency = 0.02;
        v.extra_freq = 0.15;
        v.hi_freq = 0.15;
    } else {
        v.mean_quality = 24.0 + f64::from(cur.u8() % 18);
        v.qstd = cur.bool();
        v.frequency = cur.f64_bounded(1.0).clamp(0.0, 1.0);
        v.hi_freq = v.frequency;
        v.extra_freq = v.frequency;
    }
    v.mean_position = 6.0 + f64::from(cur.u8() % 30);
    v.pstd = cur.bool();
    v.mean_mapping_quality = f64::from(cur.u8() % 61);
    v.hq_lq_ratio = 1.6 + f64::from(cur.u8() % 20);
    v.msi = f64::from(cur.u8() % 18);
    v.msint = i32::from(cur.u8() % 5);
    v.shift3 = i32::from(cur.u8() % 8);
    v.nm = f64::from(cur.u8() % 6);
    if !compat.nonnegative_subtracted_means && (cur.u8() & 0x0f) == 0 {
        v.mean_quality = -2.5;
        v.nm = -0.5;
    }
    v.bias = ["0;0", "2;2", "2;1", "0;2", "1;2"][usize::from(cur.u8()) % 5].to_string();
    v.left_seq = cur.dna_string(8);
    v.right_seq = cur.dna_string(8);
    v.crispr = i32::from(cur.u8() as i8);
    if compat.sanitize_iupac_alt_alleles {
        v.var_allele = reduce_iupac_alt_outside_brackets(&v.var_allele);
    }
    if compat.indel_only_shift3
        && !v.ref_allele.is_empty()
        && !v.var_allele.starts_with('<')
        && v.ref_allele.len() == v.var_allele.len()
    {
        v.shift3 = 0;
    }
    v.var_type = v.var_type();
    if compat.reconcile_strand_and_hq_sums {
        let vd = v.pos_coverage.max(0);
        v.pos_coverage = vd;
        v.hicnt = v.hicnt.max(0).min(vd);
        v.hicov = v.hicov.max(v.hicnt).max(0);
        if vd == 0 {
            v.fwd = 0;
            v.rev = 0;
        } else {
            let mut f = v.fwd.max(0);
            let mut r = v.rev.max(0);
            if f == 0 && r == 0 {
                f = vd;
            } else {
                let sum = i64::from(f) + i64::from(r);
                let vd64 = i64::from(vd);
                if sum < vd64 {
                    let add = (vd64 - sum) as i32;
                    if f >= r {
                        f = f.saturating_add(add);
                    } else {
                        r = r.saturating_add(add);
                    }
                } else if sum > vd64 {
                    let excess = sum - vd64;
                    if f >= r {
                        let sub = excess.min(i64::from(f));
                        f -= sub as i32;
                        r -= (excess - sub) as i32;
                    } else {
                        let sub = excess.min(i64::from(r));
                        r -= sub as i32;
                        f -= (excess - sub) as i32;
                    }
                }
            }
            v.fwd = f;
            v.rev = r;
        }
    }
    if reconcile_vd_dp || compat.reconcile_rd_vd_dp {
        v.pos_coverage = v.pos_coverage.max(0);
        v.ref_fwd_cov = v.ref_fwd_cov.max(0);
        v.ref_rev_cov = v.ref_rev_cov.max(0);
        let rd = v.ref_fwd_cov.saturating_add(v.ref_rev_cov);
        let min_dp = if compat.reconcile_rd_vd_dp {
            rd.saturating_add(v.pos_coverage)
        } else {
            rd.max(v.pos_coverage)
        };
        v.total_pos_cov = v.total_pos_cov.max(min_dp).max(0);
        v.hicnt = v.hicnt.max(0);
        v.hicov = v.hicov.max(v.hicnt).max(0);
        v.frequency = if v.pos_coverage > 0 && v.total_pos_cov > 0 {
            (v.pos_coverage as f64 / v.total_pos_cov as f64).clamp(0.0, 1.0)
        } else {
            0.0
        };
        v.hi_freq = if v.pos_coverage > 0 && v.hicov > 0 {
            (v.hicnt as f64 / v.hicov as f64).clamp(0.0, 1.0)
        } else {
            0.0
        };
        v.extra_freq = if v.pos_coverage > 0 && v.total_pos_cov > 0 && v.extra_freq.is_finite() {
            v.extra_freq.clamp(0.0, 1.0)
        } else {
            0.0
        };
    }
    if compat.nonnegative_subtracted_means {
        let clamp_nonneg = |x: f64| if x.is_finite() && x > 0.0 { x } else { 0.0 };
        v.mean_position = clamp_nonneg(v.mean_position);
        v.mean_quality = clamp_nonneg(v.mean_quality);
        v.mean_mapping_quality = clamp_nonneg(v.mean_mapping_quality);
        v.nm = clamp_nonneg(v.nm);
    }
    let vd_cap = v.pos_coverage.max(0);
    let rd_cap = v.ref_fwd_cov.max(0).saturating_add(v.ref_rev_cov.max(0));
    v.alt_hp1 = i32::from(cur.u8() % 32).min(vd_cap);
    v.alt_hp2 = i32::from(cur.u8() % 32).min(vd_cap - v.alt_hp1);
    v.ref_hp1 = i32::from(cur.u8() % 32).min(rd_cap);
    v.ref_hp2 = i32::from(cur.u8() % 32).min(rd_cap - v.ref_hp1);
    v.hps = if cur.bool() { u32::from(cur.u16()) } else { 0 };
    v.dom_ps = if v.hps > 0 {
        f64::from(cur.u8()) / 255.0
    } else {
        0.0
    };
    let am_cnt = if vd_cap > 0 {
        u64::from(cur.u8() % 16)
    } else {
        0
    };
    v.alt_meth_cnt = am_cnt;
    v.alt_meth_sum = am_cnt.saturating_mul(u64::from(cur.u8()));
    let rm_cnt = if rd_cap > 0 {
        u64::from(cur.u8() % 16)
    } else {
        0
    };
    v.ref_meth_cnt = rm_cnt;
    v.ref_meth_sum = rm_cnt.saturating_mul(u64::from(cur.u8()));
    v
}

fn synth_vars_at(cur: &mut ByteCursor<'_>, pos: i32, compat: &CompatProfile) -> Vars {
    let mut vars = Vars::new();
    if cur.bool() {
        let mut rv = synth_variant_at(cur, pos, compat);
        rv.start_pos = pos;
        rv.end_pos = pos;
        rv.ref_allele = "A".to_string();
        rv.var_allele = "A".to_string();
        rv.description = "A".to_string();
        rv.shift3 = 0;
        rv.var_type.clear();
        if compat.reconcile_strand_and_hq_sums
            || compat.reconcile_rd_vd_dp
            || compat.reconcile_vd_dp
        {
            rv.pos_coverage = 0;
            rv.fwd = 0;
            rv.rev = 0;
            rv.frequency = 0.0;
            rv.extra_freq = 0.0;
            rv.ref_fwd_cov = rv.ref_fwd_cov.max(0);
            rv.ref_rev_cov = rv.ref_rev_cov.max(0);
            rv.total_pos_cov = rv
                .total_pos_cov
                .max(rv.ref_fwd_cov.saturating_add(rv.ref_rev_cov))
                .max(0);
            if compat.reconcile_strand_and_hq_sums {
                rv.hicnt = rv.hicnt.max(0).min(rv.hicov.max(0));
            }
        }
        vars.ref_variant = Some(rv);
    }
    if (cur.u8() & 7) == 0 {
        vars.sv = format!("{}-{}-{}", cur.u8() % 8, cur.u8() % 32 + 1, cur.u8() % 4);
    }
    let n_alts = usize::from(cur.u8() % 4); // 0..=3 variants per position
    let populate_desc_map = cur.bool();
    for _ in 0..n_alts {
        let v = synth_variant_at(cur, pos, compat);
        if populate_desc_map {
            vars.var_desc_to_variant
                .insert(v.description.clone(), v.clone());
        }
        vars.variants.push(v);
    }
    vars
}

fn synth_vars_map(
    cur: &mut ByteCursor<'_>,
    reg_start: u32,
    reg_span: u32,
    compat: &CompatProfile,
) -> JavaHashMap<i32, Vars> {
    let mut map = JavaHashMap::new();
    let count = (usize::from(cur.u8()) % MAX_POSITIONS).saturating_add(1);
    let span_with_halo = reg_span.saturating_add(8).max(1);
    let origin = reg_start.saturating_sub(4).max(1);
    for _ in 0..count {
        if map.len() >= MAX_POSITIONS {
            break;
        }
        let off = u32::from(cur.u16()) % span_with_halo;
        let pos = origin.saturating_add(off).min(i32::MAX as u32) as i32;
        let entry = synth_vars_at(cur, pos, compat);
        map.insert(pos, entry);
    }
    map
}

fn max_vcovs_capacity(vars_per_amplicon: &[JavaHashMap<i32, Vars>]) -> i32 {
    vars_per_amplicon
        .iter()
        .map(|m| {
            m.iter()
                .map(|(_, vt)| vt.variants.len().max(1))
                .max()
                .unwrap_or(1)
        })
        .sum::<usize>()
        .min(i32::MAX as usize) as i32
}

fn assert_aggregate_sample_amplicon_invariants(
    cfg: &Config,
    max_vcovs_cap: i32,
    amp_regions: &[Region],
    agg_vars: &JavaHashMap<i32, Vars>,
    agg_conc: &vardictrust_core::postprocess::amplicon::SampleAmpliconConcordance,
) {
    let skip_eq_non_pileup = !cfg.pileup && cfg.compat.sanitize_iupac_alt_alleles;
    for (_, entry) in agg_vars.iter() {
        for v in &entry.variants {
            let mut lookup = v.clone();
            if lookup.var_type_cow() == "Complex" {
                lookup.adj_complex();
            }
            if skip_eq_non_pileup && lookup.ref_allele == lookup.var_allele {
                continue;
            }
            assert!(
                agg_conc
                    .allele_concordance
                    .get(&lookup.start_pos)
                    .is_some_and(|entries| {
                        entries.iter().any(|(r, a, _)| {
                            r.as_ref() == lookup.ref_allele && a.as_ref() == lookup.var_allele
                        })
                    }),
                "post-adj_complex aggregated variant missing from allele_concordance: start={}, ref={}, alt={}",
                lookup.start_pos,
                lookup.ref_allele,
                lookup.var_allele
            );
            let resolved = agg_conc.resolve(
                lookup.start_pos,
                lookup.end_pos,
                &lookup.ref_allele,
                &lookup.var_allele,
                amp_regions,
            );
            assert!(
                0 <= resolved.gdamp
                    && resolved.gdamp <= resolved.tlamp
                    && 0 <= resolved.ncamp
                    && resolved.ncamp <= max_vcovs_cap,
                "invalid SampleAmpliconConcordance bounds: {resolved:?} (max_vcovs_cap={max_vcovs_cap}, amps={})",
                amp_regions.len()
            );
        }
    }
    if let Some(first_reg) = amp_regions.first() {
        let fb = agg_conc.resolve(
            first_reg.start.0 as i32,
            first_reg.start.0 as i32,
            "N",
            "<FUS>",
            amp_regions,
        );
        assert!(
            fb.gdamp == 0
                && 0 <= fb.tlamp
                && fb.tlamp <= amp_regions.len() as i32
                && 0 <= fb.ncamp
                && fb.ncamp <= max_vcovs_cap,
            "invalid fallback SampleAmpliconConcordance bounds: {fb:?} (max_vcovs_cap={max_vcovs_cap})"
        );
    }
}

fn check_multiallelic_ncamp_regression_once() {
    static ONCE: Once = Once::new();
    ONCE.call_once(|| {
        let mut cfg = Config::default();
        cfg.amplicon = Some("10:0.95".to_string());
        cfg.compat = COMPAT_OFF;
        let seg = vec![
            Region {
                chr: "chr1".to_string(),
                start: Pos1(100),
                end: Pos1(160),
                gene: "AMP0".to_string(),
                amplicon: Some(AmpliconInfo {
                    insert_start: Pos1(105),
                    insert_end: Pos1(155),
                }),
            },
            Region {
                chr: "chr1".to_string(),
                start: Pos1(102),
                end: Pos1(162),
                gene: "AMP1".to_string(),
                amplicon: Some(AmpliconInfo {
                    insert_start: Pos1(105),
                    insert_end: Pos1(155),
                }),
            },
        ];
        let mk_var = |ref_a: &str, var_a: &str, desc: &str, end_pos: i32, dp: i32, vd: i32| {
            let mut v = Variant::new();
            v.start_pos = 120;
            v.end_pos = end_pos;
            v.ref_allele = ref_a.to_string();
            v.var_allele = var_a.to_string();
            v.description = desc.to_string();
            v.total_pos_cov = dp;
            v.pos_coverage = vd;
            v.fwd = (vd + 1) / 2;
            v.rev = vd / 2;
            v.hicnt = vd;
            v.hicov = dp;
            v.frequency = vd as f64 / dp as f64;
            v.hi_freq = v.frequency;
            v.extra_freq = v.frequency;
            v.mean_quality = 35.0;
            v.mean_position = 15.0;
            v.mean_mapping_quality = 60.0;
            v.hq_lq_ratio = 10.0;
            v.pstd = true;
            v.qstd = true;
            v.var_type = v.var_type();
            v
        };
        // Multi-<DUP> amplicons at pos 120 with distinct `END` (`140` vs `150`), plus Complex MNP
        // and low-DP candidates exercising `ncamp` and `GDAMP <= TLAMP` (`F-09`).
        let mut vars0 = Vars::new();
        vars0
            .variants
            .push(mk_var("ACAAAGT", "ACTTTGT", "-7&ACTTTGT", 126, 200, 50));
        vars0
            .variants
            .push(mk_var("C", "<DUP>", "<dup21>", 140, 200, 40));
        vars0
            .variants
            .push(mk_var("C", "<DUP>", "<dup31>", 150, 200, 35));
        vars0.variants.push(mk_var("A", "C", "C", 120, 1, 1));
        vars0.variants.push(mk_var("A", "G", "G", 120, 1, 1));

        let mut vars1 = Vars::new();
        vars1
            .variants
            .push(mk_var("C", "<DUP>", "<dup21>", 140, 180, 45));

        let mut amp0 = JavaHashMap::new();
        amp0.insert(120, vars0);
        let mut amp1 = JavaHashMap::new();
        amp1.insert(120, vars1);
        let amps = vec![amp0, amp1];
        let cap = max_vcovs_capacity(&amps);
        let splice = HashSet::default();
        let (agg_vars, conc) = aggregate_sample_amplicon_vars(&cfg, &seg, amps, &splice);
        assert_aggregate_sample_amplicon_invariants(&cfg, cap, &seg, &agg_vars, &conc);
        let dup_140 = conc.resolve(120, 140, "C", "<DUP>", &seg);
        let dup_150 = conc.resolve(120, 150, "C", "<DUP>", &seg);
        assert!(dup_140.gdamp <= dup_140.tlamp && dup_140.gdamp == 2 && dup_140.tlamp == 2);
        assert!(dup_150.gdamp <= dup_150.tlamp && dup_150.gdamp == 1 && dup_150.tlamp == 2);

        // Regression guard: `combine_analysis` `CombineVerdict::Germline` rescues construct
        // `sv.variant2` via `Variant::new()` with empty `ref_allele`/`var_allele`/`var_type`
        // (`TYPE` lives exclusively on `sv.variant1`) and `pos_coverage > 0`.
        let mut som_cfg = Config::default();
        som_cfg.compat = COMPAT_OFF;
        let som_reg = Region {
            chr: "chr1".to_string(),
            start: Pos1(100),
            end: Pos1(150),
            gene: "SOM".to_string(),
            amplicon: None,
        };
        let mut bam1 = JavaHashMap::new();
        let mut vars1 = Vars::new();
        vars1
            .variants
            .push(mk_var("ACGTACGTACG", "A", "-10", 130, 40, 3));
        bam1.insert(120, vars1);
        let mut bam2 = JavaHashMap::new();
        let mut vars2 = Vars::new();
        vars2.variants.push(mk_var("A", "C", "C", 120, 40, 8));
        bam2.insert(120, vars2);
        let rescue_pipe = |_reg: &Region,
                           _sp: &mut HashSet<String, _>,
                           _rl: &mut i32,
                           _pos: i32|
         -> Result<Option<Vars>, VardictError> {
            let mut comb = Vars::new();
            comb.variants
                .push(mk_var("ACGTACGTACG", "A", "-10", 130, 80, 12));
            Ok(Some(comb))
        };
        let rescue_ref: &PositionPipelineFn<'_> = &rescue_pipe;
        let som_rows = somatic_post_process_at(
            &som_cfg,
            &som_reg,
            &bam1,
            &bam2,
            &splice,
            Some(rescue_ref),
            100,
        );
        let rescued = som_rows
            .iter()
            .find(|sv| sv.variant1.description == "-10")
            .expect("CombineVerdict::Germline rescue row must be emitted");
        assert_eq!(rescued.status, "Germline");
        let rescued_v2 = rescued
            .variant2
            .as_ref()
            .expect("CombineVerdict::Germline must populate variant2 subtraction placeholder");
        assert!(rescued_v2.ref_allele.is_empty() && rescued_v2.var_allele.is_empty());
        assert_eq!(rescued_v2.pos_coverage, 9);
        assert_wave5_variant_invariants(&rescued.variant1, &som_cfg.compat, false, true);
        let rescued_v2_ref_only =
            rescued_v2.ref_allele == rescued_v2.var_allele && rescued_v2.pos_coverage == 0;
        assert_wave5_variant_invariants(rescued_v2, &som_cfg.compat, rescued_v2_ref_only, false);
        let paired_rec = format_paired_vcf_record(rescued, &som_reg.chr, &som_cfg);
        assert_wave5_vcf_line_invariants(paired_rec.as_str(), &som_cfg, true);
    });
}

fn assert_wave5_variant_invariants(
    v: &Variant,
    compat: &CompatProfile,
    is_ref_only: bool,
    check_var_type: bool,
) {
    if compat.reconcile_rd_vd_dp {
        let rd = i64::from(v.ref_fwd_cov.max(0)) + i64::from(v.ref_rev_cov.max(0));
        let vd = i64::from(v.pos_coverage.max(0));
        assert!(
            i64::from(v.total_pos_cov) >= rd + vd,
            "reconcile_rd_vd_dp violated DP ({}) >= RD ({rd}) + VD ({vd})",
            v.total_pos_cov
        );
    }
    if compat.reconcile_strand_and_hq_sums {
        assert!(
            v.fwd >= 0
                && v.rev >= 0
                && i64::from(v.fwd) + i64::from(v.rev) == i64::from(v.pos_coverage),
            "reconcile_strand_and_hq_sums violated fwd ({}) + rev ({}) == VD ({})",
            v.fwd,
            v.rev,
            v.pos_coverage
        );
        if is_ref_only {
            assert!(
                0 <= v.hicnt && v.hicnt <= v.hicov.max(0),
                "ref-only row violated 0 <= hicnt ({}) <= hicov ({})",
                v.hicnt,
                v.hicov
            );
        } else {
            assert!(
                0 <= v.hicnt && v.hicnt <= v.pos_coverage,
                "reconcile_strand_and_hq_sums violated 0 <= hicnt ({}) <= VD ({})",
                v.hicnt,
                v.pos_coverage
            );
        }
    }
    if compat.nonnegative_subtracted_means {
        assert!(
            v.mean_position >= 0.0
                && v.mean_quality >= 0.0
                && v.mean_mapping_quality >= 0.0
                && v.nm >= 0.0,
            "nonnegative_subtracted_means violated non-negative means: pmean={}, qmean={}, mq={}, nm={}",
            v.mean_position,
            v.mean_quality,
            v.mean_mapping_quality,
            v.nm
        );
    }
    if compat.indel_only_shift3
        && !v.null_record
        && !v.ref_allele.is_empty()
        && !v.var_allele.contains('<')
        && v.ref_allele.len() == v.var_allele.len()
    {
        assert_eq!(
            v.shift3, 0,
            "indel_only_shift3 violated SHIFT3 == 0 on ref={} alt={}",
            v.ref_allele, v.var_allele
        );
    }
    if check_var_type
        && compat.recompute_vartype_after_adj_complex
        && !is_ref_only
        && !(v.ref_allele.is_empty() && v.var_allele.is_empty())
    {
        assert_eq!(
            v.var_type.as_str(),
            v.var_type_cow().as_ref(),
            "recompute_vartype_after_adj_complex stale var_type on ref={} alt={}",
            v.ref_allele,
            v.var_allele
        );
    }
}

fn assert_wave5_vcf_line_invariants(line: &str, config: &Config, paired: bool) {
    let cols: Vec<&str> = line.split('\t').collect();
    assert_eq!(cols.len(), if paired { 11 } else { 10 });
    let alt = cols[4];
    let qual: f64 = cols[5].parse().unwrap_or(-1.0);
    let info = cols[7];
    if config.compat.nonnegative_subtracted_means {
        assert!(
            qual >= 0.0,
            "nonnegative_subtracted_means violated QUAL >= 0 in VCF: {line}"
        );
    }
    if config.compat.omit_nonsv_vcf_end && !alt.starts_with('<') {
        assert!(
            !info.starts_with("END=") && !info.contains(";END="),
            "omit_nonsv_vcf_end leaked non-SV END= in VCF: {line}"
        );
    }
    if let Some(ob) = config.active_orientation_bias() {
        assert!(
            info.contains(";OBP=") && info.contains(";SOB="),
            "missing INFO/OBP or SOB when orientation_bias is active: {line}"
        );
        if !ob.filter_enabled() {
            assert!(
                !cols[6].split(';').any(|f| f == "OrientationBias"),
                "FILTER=OrientationBias emitted under annotate mode: {line}"
            );
        }
    }
    if let Some(nm) = config.noise_model {
        assert!(
            info.contains(";ERRP="),
            "missing INFO/ERRP when noise_model is active: {line}"
        );
        if nm.annotate_only {
            assert!(
                !cols[6].split(';').any(|f| f == "PolymerNoise"),
                "FILTER=PolymerNoise emitted under annotate mode: {line}"
            );
        }
    } else {
        assert!(
            !info.contains(";ERRP=") && !cols[6].split(';').any(|f| f == "PolymerNoise"),
            "ERRP/PolymerNoise leaked when noise_model=None: {line}"
        );
    }
    let fmt_keys: Vec<&str> = cols[8].split(':').collect();
    let dp_idx = fmt_keys.iter().position(|&k| k == "DP").unwrap_or(1);
    let vd_idx = fmt_keys.iter().position(|&k| k == "VD").unwrap_or(2);
    let ad_idx = fmt_keys.iter().position(|&k| k == "AD").unwrap_or(3);
    let ald_idx = fmt_keys.iter().position(|&k| k == "ALD").unwrap_or(6);
    for sample_col in &cols[9..] {
        let vals: Vec<&str> = sample_col.split(':').collect();
        let gt = vals.first().copied().unwrap_or("");
        if config.compat.canonical_vcf_gt {
            assert_ne!(gt, "1/0", "canonical_vcf_gt emitted 1/0 in VCF: {line}");
        }
        let ad_parts: Vec<i64> = vals[ad_idx]
            .split(',')
            .map(|s| s.parse::<i64>().unwrap_or(0))
            .collect();
        if config.compat.strict_vcf_ad_number_r {
            let n_alt = if alt == "." {
                0
            } else {
                alt.split(',').count()
            };
            let expected_len = 1 + n_alt;
            assert_eq!(
                ad_parts.len(),
                expected_len,
                "strict_vcf_ad_number_r violated AD cardinality ({expected_len}) on alt={alt}: {line}"
            );
        }
        if config.compat.reconcile_rd_vd_dp {
            let dp: i64 = vals[dp_idx].parse().unwrap_or(0);
            let ad_sum: i64 = ad_parts.iter().copied().sum();
            assert!(
                dp >= ad_sum,
                "reconcile_rd_vd_dp violated FORMAT DP ({dp}) >= sum(AD) ({ad_sum}): {line}"
            );
        }
        if config.compat.reconcile_strand_and_hq_sums {
            let vd: i64 = vals[vd_idx].parse().unwrap_or(0);
            let ald_sum: i64 = vals[ald_idx]
                .split(',')
                .map(|s| s.parse::<i64>().unwrap_or(0))
                .sum();
            assert_eq!(
                ald_sum, vd,
                "reconcile_strand_and_hq_sums violated sum(ALD) ({ald_sum}) == VD ({vd}): {line}"
            );
        }
        if config.methylation {
            let meth_idx = fmt_keys.iter().position(|&k| k == "METH").expect("METH");
            let meth_parts: Vec<&str> = vals[meth_idx].split(',').collect();
            if config.compat.strict_vcf_ad_number_r {
                let n_alt = if alt == "." {
                    0
                } else {
                    alt.split(',').count()
                };
                assert_eq!(meth_parts.len(), 1 + n_alt);
            }
            for &mt in &meth_parts {
                if mt != "." {
                    let mv: f64 = mt.parse().expect("METH float");
                    assert!(mv.is_finite() && (0.0..=1.0).contains(&mv));
                }
            }
        }
    }
}

fuzz_target!(|data: &[u8]| {
    check_multiallelic_ncamp_regression_once();
    if data.len() < 16 || data.len() > MAX_FUZZ_INPUT_BYTES {
        return;
    }

    let mut cur = ByteCursor::new(data);

    // Part A: FisherExact R vs Java (--fisher) statistical kernel (including negative counts).
    fuzz_fisher_exact(&mut cur);

    // Bounded genomic interval (<= 256 bp, Pos1 >= 1, AR-06).
    let mode = cur.u8();
    let reg_start = if (mode & 1) != 0 {
        let top = (i32::MAX as u32).saturating_sub(MAX_SPAN_BP + 16);
        top.saturating_sub(u32::from(cur.u8())).max(1)
    } else {
        (u32::from(cur.u16()) % 50_000).saturating_add(1)
    };
    let reg_span = (u32::from(cur.u8()) % MAX_SPAN_BP).saturating_add(1); // 1..=256
    let reg_end = reg_start
        .saturating_add(reg_span - 1)
        .min(i32::MAX as u32)
        .max(reg_start);

    let region = Region {
        chr: "chr1".to_string(),
        start: Pos1(reg_start),
        end: Pos1(reg_end),
        gene: "FUZZ".to_string(),
        amplicon: None,
    };

    let mut base_cfg = Config::default();
    base_cfg.pileup = (mode & 2) != 0;
    base_cfg.emit_intermediate = (mode & 4) != 0;
    base_cfg.vcf_pass_only = (mode & 8) != 0;
    base_cfg.debug = (mode & 16) != 0;
    base_cfg.fisher = (mode & 32) != 0;
    base_cfg.crispr_cutting_site = match cur.u8() % 4 {
        0 => None,
        1 => Some(0),
        2 => Some(reg_start.saturating_add(reg_span / 2) as i32),
        _ => Some(cur.i32()),
    };
    base_cfg.crispr_flanking_size = match cur.u8() % 3 {
        0 => None,
        1 => Some(0),
        _ => Some(i32::from(cur.u8() as i8)),
    };
    base_cfg.freq = if base_cfg.pileup && (mode & 64) != 0 {
        -1.0
    } else {
        cur.f64_bounded(0.25)
    };
    base_cfg.min_reads = u32::from(cur.u8() % 5);
    base_cfg.lofreq = cur.f64_bounded(0.2).max(0.001);
    base_cfg.vcf_all_alleles = cur.bool();
    base_cfg.amplicon_single_primer = cur.bool();
    base_cfg.compat = {
        let sel = cur.u8();
        let mask64 = cur.u64();
        decode_compat(sel, mask64)
    };
    base_cfg.omit_end_tag = cur.bool();
    base_cfg.methylation = base_cfg.compat != COMPAT_VARDICTJAVA_1_8_3 && cur.bool();
    base_cfg.orientation_bias = match cur.u8() % 6 {
        0 => None,
        1 => Some(OrientationBiasConfig::default()),
        2 => Some(OrientationBiasConfig::annotate()),
        3 => Some(OrientationBiasConfig::learned()),
        4 => Some(OrientationBiasConfig::off()),
        _ => Some(OrientationBiasConfig {
            max_af: cur.f64_bounded(1.0).clamp(0.0, 1.0),
            min_sob: cur.f64_bounded(1.0).clamp(0.0, 1.0),
            max_obp: cur.f64_bounded(1.0).clamp(0.0, 1.0),
            mode: if cur.bool() {
                vardictrust_core::config::OrientationBiasMode::Fixed
            } else {
                vardictrust_core::config::OrientationBiasMode::AnnotateOnly
            },
        }),
    };
    if base_cfg.compat == COMPAT_OFF && !base_cfg.amplicon_single_primer {
        base_cfg.preset = match cur.u8() % 4 {
            1 => Some(WorkflowPreset::Hifi),
            2 => Some(WorkflowPreset::Ont),
            3 => Some(WorkflowPreset::Ultima),
            _ => None,
        };
    }
    base_cfg.noise_model = match cur.u8() % 4 {
        0 => None,
        1 => Some(NoiseModelConfig::default()),
        2 => Some(NoiseModelConfig::annotate()),
        _ => Some(NoiseModelConfig {
            max_errp: cur.f64_bounded(1.0).clamp(0.0, 1.0),
            annotate_only: cur.bool(),
        }),
    };

    if let Some((hs_cfg, hs_cat)) = fuzz_hotspot_catalog(&mut cur, reg_start, reg_end) {
        base_cfg.hotspot = Some(hs_cfg);
        base_cfg.hotspot_catalog = Some(hs_cat);
    }
    fuzz_orientation_aggregator(&mut cur, base_cfg.compat.exact_binary_half_even);

    // Direct `Variant::is_noise` invariant probe (`VD == 0 => AF == 0 && HIAF == 0 && fwd == 0 && rev == 0`).
    {
        let mut noise_probe = synth_variant_at(&mut cur, reg_start as i32, &base_cfg.compat);
        if noise_probe.is_noise(base_cfg.base_qual, base_cfg.lofreq) {
            assert_eq!(noise_probe.pos_coverage, 0);
            assert_eq!(noise_probe.fwd, 0);
            assert_eq!(noise_probe.rev, 0);
            assert_eq!(noise_probe.frequency, 0.0);
            assert_eq!(noise_probe.hi_freq, 0.0);
        }
    }

    let reconcile_vd_dp = base_cfg.compat.reconcile_vd_dp;
    let aligned_bam1 = synth_vars_map(&mut cur, reg_start, reg_span, &base_cfg.compat);
    let aligned_bam2 = synth_vars_map(&mut cur, reg_start, reg_span, &base_cfg.compat);

    // Populate optional splice junction strings matching synthesized deletions.
    let mut splice = HashSet::default();
    if (mode & 128) != 0 {
        for (_, vars) in aligned_bam1.iter().take(4) {
            if let Some(v) = vars.variants.first() {
                splice.insert(format!("{}-{}", v.start_pos, v.end_pos));
            }
        }
    }

    // Part B: simple_post_process (single-sample germline / pileup / CRISPR / VCF bucketing).
    let simple_rows = simple_post_process(&base_cfg, &region, &aligned_bam1, &splice);
    if base_cfg.crispr_cutting_site.unwrap_or(0) == 0 {
        for row in &simple_rows {
            assert_eq!(row.crispr, 0);
        }
    }
    if !base_cfg.emit_intermediate && !base_cfg.vcf_all_alleles {
        let multi_sv =
            base_cfg.compat.canonical_sv_vcf_anchoring || base_cfg.compat.standard_dup_symbolic_alt;
        for pair in simple_rows.windows(2) {
            if multi_sv {
                assert!(pair[0].start_pos <= pair[1].start_pos);
            } else {
                assert!(pair[0].start_pos < pair[1].start_pos);
            }
        }
    } else if !base_cfg.emit_intermediate && base_cfg.vcf_all_alleles {
        let mut inter_cfg = base_cfg.clone();
        inter_cfg.emit_intermediate = true;
        let inter_rows = simple_post_process(&inter_cfg, &region, &aligned_bam1, &splice);
        assert_eq!(simple_rows.len(), inter_rows.len());
    }
    if base_cfg.compat.strict_region_bounds {
        for row in &simple_rows {
            let in_bounds =
                row.start_pos >= region.start.0 as i32 && row.start_pos <= region.end.0 as i32;
            let is_padded_sv = base_cfg.compat.canonical_sv_vcf_anchoring
                && row.start_pos >= 1
                && row.var_allele.starts_with('<')
                && row.end_pos > row.start_pos
                && row.start_pos.saturating_add(1) == region.start.0 as i32;
            assert!(
                in_bounds || is_padded_sv,
                "strict_region_bounds simple row out of bounds: start_pos={}, end_pos={}, alt={}, region={}..={}",
                row.start_pos,
                row.end_pos,
                row.var_allele,
                region.start.0,
                region.end.0
            );
        }
    }

    let mut vcf_scratch = String::with_capacity(256);
    for row in &simple_rows {
        let is_ref_only = row.ref_allele == row.var_allele && row.pos_coverage == 0;
        assert_wave5_variant_invariants(row, &base_cfg.compat, is_ref_only, true);
        if let SingleVcfEvent::Record(rec) =
            build_single_vcf_event(&mut vcf_scratch, row, &region, &base_cfg, None)
        {
            assert_wave5_vcf_line_invariants(rec.as_str(), &base_cfg, false);
        }
    }

    // Part C: somatic_post_process_at with mock PositionPipelineFn returning Ok(Some), Ok(None), or Err.
    let max_rl = i32::from(cur.u8() % 150) + 25;
    let use_pipeline = cur.bool();
    let pipe_seed = cur.u8();
    let call_counter = Cell::new(0u8);
    let comb_template = synth_vars_at(&mut cur, reg_start as i32, &base_cfg.compat);
    let mock_pipe = |comb_reg: &Region,
                     splice_set: &mut HashSet<String, _>,
                     rl: &mut i32,
                     target_pos: i32|
     -> Result<Option<Vars>, VardictError> {
        let step = call_counter.get();
        call_counter.set(step.wrapping_add(1));
        let selector = pipe_seed.wrapping_add(step).wrapping_add(target_pos as u8);
        match selector % 4 {
            0 => Err(VardictError::Parse("mock combine error".to_string())),
            1 => Ok(None),
            _ => {
                *rl = (*rl).max(50);
                if (selector & 4) != 0 {
                    splice_set.insert(format!("{}-{}", comb_reg.start.0, comb_reg.end.0));
                }
                let mut out = comb_template.clone();
                if let Some(v1_entry) = aligned_bam1.get(&target_pos) {
                    if let Some(first_v1) = v1_entry.variants.first() {
                        if (selector & 8) != 0 && !out.variants.is_empty() {
                            out.variants[0].description = first_v1.description.clone();
                            out.variants[0].start_pos = first_v1.start_pos;
                            out.variants[0].end_pos = first_v1.end_pos;
                        }
                    }
                }
                Ok(Some(out))
            }
        }
    };
    let pipe_ref: Option<&PositionPipelineFn<'_>> =
        if use_pipeline { Some(&mock_pipe) } else { None };
    let somatic_rows = somatic_post_process_at(
        &base_cfg,
        &region,
        &aligned_bam1,
        &aligned_bam2,
        &splice,
        pipe_ref,
        max_rl,
    );
    let full_somatic_reconcile =
        base_cfg.compat.reconcile_vd_dp || base_cfg.compat.reconcile_rd_vd_dp;
    for sv in &somatic_rows {
        assert!(!sv.status.is_empty());
        let v1_ref_only = sv.variant1.pos_coverage == 0
            && ((!sv.variant1.ref_allele.is_empty()
                && sv.variant1.ref_allele == sv.variant1.var_allele)
                || sv.end_is_variant2);
        assert_wave5_variant_invariants(&sv.variant1, &base_cfg.compat, v1_ref_only, true);
        let v2_ref_only = sv.variant2.as_ref().is_some_and(|v2| {
            !v2.ref_allele.is_empty() && v2.ref_allele == v2.var_allele && v2.pos_coverage == 0
        });
        if let Some(ref v2) = sv.variant2 {
            assert_wave5_variant_invariants(v2, &base_cfg.compat, v2_ref_only, false);
        }
        let paired_rec = format_paired_vcf_record(sv, &region.chr, &base_cfg);
        assert_wave5_vcf_line_invariants(paired_rec.as_str(), &base_cfg, true);
        if base_cfg.compat.strict_region_bounds {
            let sp = sv.variant1.start_pos;
            let in_bounds = sp >= region.start.0 as i32 && sp <= region.end.0 as i32;
            let is_padded_sv = base_cfg.compat.canonical_sv_vcf_anchoring
                && sp >= 1
                && sv.variant1.var_allele.starts_with('<')
                && sv.variant1.end_pos > sp
                && sp.saturating_add(1) == region.start.0 as i32;
            assert!(
                in_bounds || is_padded_sv,
                "strict_region_bounds somatic row out of bounds: start_pos={sp}, end_pos={}, alt={}, region={}..={}",
                sv.variant1.end_pos,
                sv.variant1.var_allele,
                region.start.0,
                region.end.0
            );
        }
        if reconcile_vd_dp || full_somatic_reconcile {
            for (is_ref_site, maybe_v) in [
                (v1_ref_only, Some(&sv.variant1)),
                (v2_ref_only, sv.variant2.as_ref()),
            ] {
                let Some(v) = maybe_v else {
                    continue;
                };
                assert!(
                    0 <= v.pos_coverage && v.pos_coverage <= v.total_pos_cov,
                    "somatic reconcile_vd_dp violated 0 <= VD ({}) <= DP ({}) on status={}",
                    v.pos_coverage,
                    v.total_pos_cov,
                    sv.status
                );
                assert!(
                    v.frequency.is_finite() && (0.0..=1.0).contains(&v.frequency),
                    "somatic reconcile_vd_dp violated AF in [0, 1]: {}",
                    v.frequency
                );
                assert!(
                    v.hi_freq.is_finite() && (0.0..=1.0).contains(&v.hi_freq),
                    "somatic reconcile_vd_dp violated HIAF in [0, 1]: {}",
                    v.hi_freq
                );
                assert!(
                    v.extra_freq.is_finite() && (0.0..=1.0).contains(&v.extra_freq),
                    "somatic reconcile_vd_dp violated ADJAF in [0, 1]: {}",
                    v.extra_freq
                );
                assert!(
                    0 <= v.hicnt && v.hicnt <= v.hicov,
                    "somatic reconcile_vd_dp violated 0 <= HICNT ({}) <= HICOV ({})",
                    v.hicnt,
                    v.hicov
                );
                if v.pos_coverage == 0 && base_cfg.compat.reconcile_strand_and_hq_sums {
                    assert_eq!(
                        v.frequency, 0.0,
                        "somatic VD == 0 must have AF == 0 on status={}",
                        sv.status
                    );
                    assert_eq!(
                        v.extra_freq, 0.0,
                        "somatic VD == 0 must have ADJAF == 0 on status={}",
                        sv.status
                    );
                    if !is_ref_site {
                        assert_eq!(
                            v.hi_freq, 0.0,
                            "somatic VD == 0 must have HIAF == 0 on status={}",
                            sv.status
                        );
                    }
                }
            }
        }
    }

    // Part C2: Explicit `#199` Switch 56 (`somatic_is_noise_indel_strong`) differential oracle
    // on a concrete non-symbolic indel whose normal call is zeroed by `Variant::is_noise()`.
    {
        let sw56_pos = reg_start.saturating_add(12) as i32;
        let mut t_ind = Variant::new();
        t_ind.start_pos = sw56_pos;
        t_ind.end_pos = sw56_pos + 2;
        t_ind.ref_allele = "ACG".to_string();
        t_ind.var_allele = "A".to_string();
        t_ind.description = "-2CG".to_string();
        t_ind.var_type = "Deletion".to_string();
        t_ind.total_pos_cov = 80;
        t_ind.pos_coverage = 20;
        t_ind.fwd = 10;
        t_ind.rev = 10;
        t_ind.ref_fwd_cov = 30;
        t_ind.ref_rev_cov = 30;
        t_ind.frequency = 0.25;
        t_ind.hi_freq = 0.25;
        t_ind.extra_freq = 0.25;
        t_ind.hicnt = 20;
        t_ind.hicov = 80;
        t_ind.mean_quality = 35.0;
        t_ind.mean_position = 25.0;
        t_ind.mean_mapping_quality = 60.0;
        t_ind.hq_lq_ratio = 20.0;
        t_ind.pstd = true;
        t_ind.qstd = true;
        t_ind.bias = "2;2".to_string();

        let mut n_noise = t_ind.clone();
        n_noise.total_pos_cov = 80;
        n_noise.pos_coverage = 1;
        n_noise.fwd = 1;
        n_noise.rev = 0;
        n_noise.ref_fwd_cov = 40;
        n_noise.ref_rev_cov = 39;
        n_noise.frequency = 0.0125;
        n_noise.mean_quality = 4.0; // triggers `is_noise` (< 4.5 && vd <= 3)
        n_noise.qstd = false;

        let mut m_t = JavaHashMap::new();
        let mut vt = Vars::new();
        vt.variants.push(t_ind);
        m_t.insert(sw56_pos, vt);

        let mut m_n = JavaHashMap::new();
        let mut vn = Vars::new();
        vn.variants.push(n_noise);
        m_n.insert(sw56_pos, vn);

        let mut sw56_cfg = base_cfg.clone();
        sw56_cfg.min_reads = 2;
        sw56_cfg.lofreq = 0.01;
        let sw56_rows = somatic_post_process_at(
            &sw56_cfg,
            &region,
            &m_t,
            &m_n,
            &HashSet::default(),
            None,
            100,
        );
        if let Some(sv56) = sw56_rows.first() {
            if sw56_cfg.compat.somatic_is_noise_indel_strong {
                assert_eq!(
                    sv56.status, "StrongSomatic",
                    "#199 Switch 56 must promote concrete is_noise-zeroed normal somatic indel to StrongSomatic"
                );
            }
        }
    }

    // Part D: amplicon_post_process + amplicon_post_process_streaming + amplicon_select_vcf_rows
    // over 1..=6 overlapping Regions clamped to <= 256 bp (including multi-`<DUP>` alleles).
    let mut amp_cfg = base_cfg.clone();
    amp_cfg.amplicon = Some("10:0.95".to_string());

    let num_amps = (usize::from(cur.u8()) % 6).saturating_add(1); // 1..=6
    let mut amp_regions = Vec::with_capacity(num_amps);
    let mut vars_per_amplicon = Vec::with_capacity(num_amps);
    let mut candidate_positions = BTreeSet::new();

    for idx in 0..num_amps {
        let rel_off = u32::from(cur.u8()) % reg_span;
        let a_start = reg_start.saturating_add(rel_off).min(reg_end);
        let a_span = (u32::from(cur.u8()) % MAX_SPAN_BP).saturating_add(1);
        let a_end = a_start
            .saturating_add(a_span - 1)
            .min(reg_start.saturating_add(MAX_SPAN_BP - 1))
            .min(i32::MAX as u32)
            .max(a_start);
        let ins_trim_l = u32::from(cur.u8() % 8);
        let ins_trim_r = u32::from(cur.u8() % 8);
        let ins_start = a_start.saturating_add(ins_trim_l).min(a_end);
        let ins_end = a_end.saturating_sub(ins_trim_r).max(ins_start);

        let amp_info = if idx > 0 && (cur.u8() & 0x0f) == 0 {
            None
        } else {
            Some(AmpliconInfo {
                insert_start: Pos1(ins_start),
                insert_end: Pos1(ins_end),
            })
        };
        amp_regions.push(Region {
            chr: "chr1".to_string(),
            start: Pos1(a_start),
            end: Pos1(a_end),
            gene: format!("AMP{idx}"),
            amplicon: amp_info,
        });

        let amp_span = a_end.saturating_sub(a_start).saturating_add(1);
        let mut amp_map = synth_vars_map(&mut cur, a_start, amp_span, &amp_cfg.compat);
        // Inject multi-`<DUP>` alleles with distinct `END` at `ins_start` to fuzz `GDAMP <= TLAMP`.
        if ins_end > ins_start.saturating_add(4) && (cur.u8() & 3) == 0 {
            let dup_pos = ins_start as i32;
            let entry = amp_map.get_or_put_with(dup_pos, Vars::new);
            for span_delta in [2i32, 4i32] {
                if entry.variants.len() < 5 {
                    let mut dv = synth_variant_at(&mut cur, dup_pos, &amp_cfg.compat);
                    dv.start_pos = dup_pos;
                    dv.end_pos = dup_pos
                        .saturating_add(span_delta)
                        .min(ins_end as i32)
                        .max(dup_pos + 1);
                    dv.ref_allele = "C".to_string();
                    dv.var_allele = "<DUP>".to_string();
                    dv.description = format!("<dup{}>", dv.end_pos.saturating_sub(dv.start_pos));
                    dv.var_type = "DUP".to_string();
                    entry.variants.push(dv);
                }
            }
        }
        for &p in amp_map.keys() {
            if candidate_positions.len() < MAX_POSITIONS {
                candidate_positions.insert(p);
            }
        }
        if candidate_positions.len() < MAX_POSITIONS {
            candidate_positions.insert(ins_start as i32);
        }
        vars_per_amplicon.push(amp_map);
    }

    let mut amplicons_on_positions: BTreeMap<i32, Vec<(usize, &Region)>> = BTreeMap::new();
    for pos in candidate_positions {
        let mut covering = Vec::new();
        for (idx, amp_reg) in amp_regions.iter().enumerate() {
            if let Some(ref amp) = amp_reg.amplicon {
                if pos >= amp.insert_start.0 as i32 && pos <= amp.insert_end.0 as i32 {
                    covering.push((idx, amp_reg));
                }
            }
        }
        if !covering.is_empty() {
            amplicons_on_positions.insert(pos, covering);
        }
    }

    let batch_amp = amplicon_post_process(
        &amp_cfg,
        &region,
        &vars_per_amplicon,
        &amplicons_on_positions,
        &splice,
    )
    .expect("infallible collector in amplicon_post_process");

    let mut streamed_amp = Vec::new();
    amplicon_post_process_streaming(
        &amp_cfg,
        &region,
        &vars_per_amplicon,
        amplicons_on_positions
            .iter()
            .map(|(&pos, regs)| (pos, regs.as_slice())),
        &splice,
        &mut |av| {
            streamed_amp.push(av);
            Ok(())
        },
    )
    .expect("infallible collector in amplicon_post_process_streaming");

    if amp_cfg.compat.strict_region_bounds {
        amplicon_retain_strict_bounds(
            &mut streamed_amp,
            &region,
            &amplicons_on_positions,
            amp_cfg.compat.canonical_sv_vcf_anchoring,
        );
    }
    let finalized_streamed = if !amp_cfg.emit_intermediate && !amp_cfg.vcf_all_alleles {
        amplicon_select_vcf_rows_for_config(streamed_amp, &amp_cfg)
    } else {
        streamed_amp
    };
    assert_eq!(batch_amp.len(), finalized_streamed.len());
    for (lhs, rhs) in batch_amp.iter().zip(finalized_streamed.iter()) {
        assert_eq!(lhs.variant.start_pos, rhs.variant.start_pos);
        assert_eq!(lhs.variant.var_allele, rhs.variant.var_allele);
        assert_eq!(lhs.gdamp, rhs.gdamp);
        assert_eq!(lhs.tlamp, rhs.tlamp);
        assert_eq!(lhs.ncamp, rhs.ncamp);
        assert_eq!(lhs.ampflag, rhs.ampflag);
    }
    for lhs in &batch_amp {
        assert!(
            0 <= lhs.gdamp && lhs.gdamp <= lhs.tlamp,
            "amplicon GDAMP ({}) > TLAMP ({}) on alt={}",
            lhs.gdamp,
            lhs.tlamp,
            lhs.variant.var_allele
        );
        let is_ref_only =
            lhs.variant.ref_allele == lhs.variant.var_allele && lhs.variant.pos_coverage == 0;
        assert_wave5_variant_invariants(&lhs.variant, &amp_cfg.compat, is_ref_only, true);
        if let SingleVcfEvent::Record(rec) = build_single_vcf_event(
            &mut vcf_scratch,
            &lhs.variant,
            &region,
            &amp_cfg,
            Some((lhs.gdamp, lhs.tlamp, lhs.ncamp, lhs.ampflag)),
        ) {
            assert_wave5_vcf_line_invariants(rec.as_str(), &amp_cfg, false);
        }
    }

    let max_vcovs_cap = max_vcovs_capacity(&vars_per_amplicon);
    let (agg_vars, agg_conc) =
        aggregate_sample_amplicon_vars(&amp_cfg, &amp_regions, vars_per_amplicon, &splice);
    assert_aggregate_sample_amplicon_invariants(
        &amp_cfg,
        max_vcovs_cap,
        &amp_regions,
        &agg_vars,
        &agg_conc,
    );
});
