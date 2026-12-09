#![no_main]

use std::collections::HashMap;
use std::fs::{self, File};
use std::io::{BufRead, BufReader};
use std::path::{Path, PathBuf};
use std::sync::{Arc, OnceLock};

use flate2::read::GzDecoder;
use libfuzzer_sys::fuzz_target;
use noodles::csi::binning_index::index::reference_sequence::{bin::Chunk, index::LinearIndex};
use noodles::csi::binning_index::Indexer;
use noodles::sam::alignment::io::Write as _;
use noodles::sam::alignment::record::cigar::{op::Kind as CigarKind, Op as CigarOp};
use noodles::sam::alignment::record::data::field::Tag;
use noodles::sam::alignment::record::{Flags, MappingQuality};
use noodles::sam::alignment::record_buf::{
    data::field::Value as BufValue, Cigar as CigarBuf, Data as DataBuf, RecordBuf,
};
use noodles::sam::header::record::value::{map::ReferenceSequence as RefSeqMap, Map as HeaderMap};
use noodles::sam::Header;
use vardictrust_core::bam::{clear_bam_caches, SamRecord};
use vardictrust_core::cigar::parse::CigarParser;
use vardictrust_core::config::{
    CompatProfile, Config, OrientationBiasConfig, WorkflowPreset, COMPAT_OFF, COMPAT_SWITCH_COUNT,
    COMPAT_V1_1, COMPAT_V1_2, COMPAT_V1_3, COMPAT_VARDICTJAVA_1_8_3,
};
use vardictrust_core::hotspot::{
    left_align_cpra_with_window, parse_hotspot_bytes, HotspotCatalog, HotspotConfig, HotspotSource,
};
use vardictrust_core::hotspot_builtin::BuiltinAssembly;
use vardictrust_core::orientation::{
    channel_index, evaluate_learned_obp, SampleOrientationAggregator,
};
use vardictrust_core::postprocess::simple::simple_post_process;
use vardictrust_core::realign::{adj_snv, adjust_mnp, realign_indels};
use vardictrust_core::reference::{get_reference, LoadedRegion, Reference};
use vardictrust_core::regions::Region;
use vardictrust_core::run_with_writer;
use vardictrust_core::sv::find_all_sv_paths;
use vardictrust_core::tovars::ToVarsBuilder;
use vardictrust_core::types::{Pos1, VardictError};
use vardictrust_core::variations::Variant;

/// Maximum accepted libFuzzer input payload (`4 KiB`) to bound per-iteration runtime.
const MAX_FUZZ_INPUT_BYTES: usize = 4096;

struct CacheClearGuard;

impl Drop for CacheClearGuard {
    fn drop(&mut self) {
        clear_bam_caches();
    }
}

/// Cached `80,000 bp` (`>= 70 kbp`) indexed real-reference FASTA built once per fuzzer process
/// by concatenating real `REF` windows from `fixtures/v120/v120_real_loci.tsv.gz` (`AGENTS.md §0c`).
const LONG_READ_FUZZ_REF_BP: usize = 80_000;

struct CachedLongReadRef {
    _dir: tempfile::TempDir,
    fa_path: PathBuf,
    bases: Vec<u8>,
}

static LONG_READ_FASTA_CACHE: OnceLock<Option<CachedLongReadRef>> = OnceLock::new();

fn cached_long_read_fasta() -> Option<(&'static Path, &'static [u8])> {
    let entry = LONG_READ_FASTA_CACHE
        .get_or_init(|| {
            let gz_path = Path::new(env!("CARGO_MANIFEST_DIR"))
                .join("../../../fixtures/v120/v120_real_loci.tsv.gz");
            let file = File::open(gz_path).ok()?;
            let reader = BufReader::new(GzDecoder::new(file));
            let mut concat = Vec::with_capacity(LONG_READ_FUZZ_REF_BP + 4096);
            for line in reader.lines() {
                let line = line.ok()?;
                if let Some(rest) = line.strip_prefix("REF\t") {
                    let seq_col = rest.split('\t').nth(4)?;
                    concat.extend_from_slice(seq_col.as_bytes());
                    if concat.len() >= LONG_READ_FUZZ_REF_BP {
                        break;
                    }
                }
            }
            if concat.len() < LONG_READ_FUZZ_REF_BP {
                return None;
            }
            concat.truncate(LONG_READ_FUZZ_REF_BP);
            for b in &mut concat {
                b.make_ascii_uppercase();
            }
            let dir = create_fuzz_tempdir()?;
            let fa_path = dir.path().join("v120_long_ref.fa");
            let fai_path = dir.path().join("v120_long_ref.fa.fai");
            let mut fa_bytes = Vec::with_capacity(LONG_READ_FUZZ_REF_BP + 8);
            fa_bytes.extend_from_slice(b">chr1\n");
            fa_bytes.extend_from_slice(&concat);
            fa_bytes.push(b'\n');
            let fai_txt = format!(
                "chr1\t{LONG_READ_FUZZ_REF_BP}\t6\t{LONG_READ_FUZZ_REF_BP}\t{}\n",
                LONG_READ_FUZZ_REF_BP + 1
            );
            fs::write(&fa_path, &fa_bytes).ok()?;
            fs::write(&fai_path, fai_txt.as_bytes()).ok()?;
            Some(CachedLongReadRef {
                _dir: dir,
                fa_path,
                bases: concat,
            })
        })
        .as_ref()?;
    Some((entry.fa_path.as_path(), entry.bases.as_slice()))
}

fn create_fuzz_tempdir() -> Option<tempfile::TempDir> {
    let shm_root = std::env::var_os("VDR_FUZZ_SHM_DIR")
        .filter(|v| !v.is_empty())
        .map(std::path::PathBuf::from)
        .unwrap_or_else(|| std::path::PathBuf::from("/dev/shm"));
    tempfile::Builder::new()
        .prefix("vdr-pr-fuzz-")
        .tempdir_in(&shm_root)
        .or_else(|_| tempfile::tempdir())
        .ok()
}

fn decode_compat_profile(sel: u8, mask64: u64) -> CompatProfile {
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
        _ => CompatProfile::from_mask(mask64),
    }
}

/// Fuzz `HotspotCatalog` (`left_align_cpra_with_window`, `matches_cpra`, `matches_variant`,
/// `overlaps_position_window`, `HotspotConfig::effective_min_vd` Policy B) using real reference
/// bytes from `cached_long_read_fasta()`, and `SampleOrientationAggregator` (`observe_snv`,
/// `fit`, `evaluate_learned_obp`, `channel_index`).
///
/// Returns an optional `(HotspotConfig, Arc<HotspotCatalog>)` to attach directly onto `Config`.
fn exercise_hotspot_and_orientation(
    payload: &[u8],
    reference: &Reference,
    chr: &str,
    reg_start: u32,
    reg_end: u32,
    extra_param: u8,
    exact_binary_half_even: bool,
) -> Option<(HotspotConfig, Arc<HotspotCatalog>)> {
    let b0 = payload.first().copied().unwrap_or(0);
    let b1 = payload.get(1).copied().unwrap_or(0);
    let b2 = payload.get(2).copied().unwrap_or(0);
    let b3 = payload.get(3).copied().unwrap_or(0);

    // 1. Policy B `effective_min_vd`: duplex (`duplex_cnt >= 1`) => 1, simplex (`0`) => 2.
    let builtin_hs = HotspotConfig::builtin();
    assert_eq!(builtin_hs.effective_min_vd(0), 2);
    let dup_probe = u32::from(b0).saturating_add(1);
    assert_eq!(builtin_hs.effective_min_vd(dup_probe), 1);
    assert_eq!(builtin_hs.effective_min_vd(u32::MAX), 1);
    let explicit_vd = i32::from(extra_param % 8) + 1;
    let override_hs = HotspotConfig {
        source: HotspotSource::Builtin,
        min_af: ((f64::from(b1) + 1.0) / 256.0).clamp(0.0001, 1.0),
        min_vd_override: Some(explicit_vd),
    };
    assert_eq!(override_hs.effective_min_vd(0), explicit_vd);
    assert_eq!(override_hs.effective_min_vd(dup_probe), explicit_vd);

    // 2. `left_align_cpra_with_window` over verbatim real GRCh38 window from `v120_real_loci.tsv.gz`.
    let acgt = [b'A', b'C', b'G', b'T'];
    let mut left_aligned_sample: Option<(u32, String, String)> = None;
    if let Some((_, real_bases)) = cached_long_read_fasta() {
        let win_len = 128usize;
        let max_off = real_bases.len().saturating_sub(win_len);
        let slice_off = usize::from(u16::from_le_bytes([b0, b1]))
            .saturating_mul(17)
            .checked_rem(max_off.saturating_add(1))
            .unwrap_or(0);
        let win_seq = &real_bases[slice_off..slice_off + win_len];
        let win_start1 = reg_start.min((i32::MAX as u32).saturating_sub(win_len as u32));
        let rel_pos = usize::from(b2) % (win_len - 12);
        let pos1 = win_start1.saturating_add(rel_pos as u32);
        let r_len = (usize::from(b3 & 0x07) + 1).min(win_len - rel_pos);
        let ref_in = &win_seq[rel_pos..rel_pos + r_len];
        let mut alt_in = Vec::with_capacity(12);
        match (b3 >> 3) % 4 {
            0 => {
                // Single-base or MNV substitution.
                alt_in.extend_from_slice(ref_in);
                let flip_i = usize::from(b0) % alt_in.len();
                alt_in[flip_i] = if alt_in[flip_i] == b'A' { b'G' } else { b'A' };
            }
            1 => {
                // Deletion relative to real ref slice.
                let keep = (r_len / 2).max(1);
                alt_in.extend_from_slice(&ref_in[..keep]);
            }
            2 => {
                // Repeat-unit insertion copied from adjacent real ref bases.
                alt_in.extend_from_slice(ref_in);
                let ins_len = (usize::from(b3 >> 5) % 6) + 1;
                let ins_src = &win_seq[rel_pos..(rel_pos + ins_len).min(win_len)];
                alt_in.extend_from_slice(ins_src);
            }
            _ => {
                // Arbitrary ACGT allele up to 10 bp.
                let a_len = (usize::from(b3 >> 5) % 10) + 1;
                for k in 0..a_len {
                    alt_in.push(acgt[usize::from(payload[k % payload.len()]) % 4]);
                }
            }
        }
        let (lp, lr, la) = left_align_cpra_with_window(pos1, ref_in, &alt_in, win_start1, win_seq);
        assert!(!lr.is_empty() && !la.is_empty());
        let re_aligned =
            left_align_cpra_with_window(lp, lr.as_bytes(), la.as_bytes(), win_start1, win_seq);
        assert_eq!(
            re_aligned,
            (lp, lr.clone(), la.clone()),
            "left_align_cpra_with_window must be idempotent on ACGT alleles"
        );
        if lr != la
            && lr.bytes().all(|c| matches!(c, b'A' | b'C' | b'G' | b'T'))
            && la.bytes().all(|c| matches!(c, b'A' | b'C' | b'G' | b'T'))
        {
            left_aligned_sample = Some((lp, lr, la));
        }

        // Hostile/boundary inputs (`pos1 = 0 | 1 | u32::MAX`, inverted window, empty/raw bytes).
        let raw_r = &payload[..payload.len().min(12)];
        let raw_a = &payload[payload.len().saturating_sub(12)..];
        let hostile_pos = match b2 % 4 {
            0 => 0,
            1 => 1,
            2 => u32::MAX,
            _ => win_start1.saturating_sub(1),
        };
        let _ = left_align_cpra_with_window(hostile_pos, raw_r, raw_a, win_start1, win_seq);
        let _ = left_align_cpra_with_window(pos1, &[], raw_a, win_start1.saturating_add(16), &[]);
    }

    // 3. `HotspotCatalog` (`Builtin` GRCh38/GRCh37 + `Custom` TSV/BED) lookup invariants.
    let anchor_pos = reg_start
        .saturating_add(u32::from(b1) % reg_end.saturating_sub(reg_start).saturating_add(1))
        .min(i32::MAX as u32);
    let anchor_ref_b = reference
        .get_base(chr, anchor_pos)
        .map(|b| b.to_ascii_uppercase())
        .filter(|b| matches!(b, b'A' | b'C' | b'G' | b'T'))
        .unwrap_or(b'C');
    let anchor_alt_b = if anchor_ref_b == b'C' { b'T' } else { b'C' };

    let catalog = match b0 % 5 {
        0 => {
            let cat = HotspotCatalog::Builtin(BuiltinAssembly::Grch38);
            // Curated GRCh38 `TP53 R248Q` (`chr17:7674220 C>T`) with UCSC/bare + case-folding.
            assert!(cat.matches_cpra("chr17", 7_674_220, "C", "T"));
            assert!(cat.matches_cpra("17", 7_674_220, "c", "t"));
            assert!(cat.overlaps_position_window("chr17", 7_674_220));
            cat
        }
        1 => HotspotCatalog::Builtin(BuiltinAssembly::Grch37),
        2 => {
            let asm = if (b1 & 1) == 0 {
                BuiltinAssembly::Grch38
            } else {
                BuiltinAssembly::Grch37
            };
            let cat = HotspotCatalog::BuiltinSolid(asm);
            if asm == BuiltinAssembly::Grch38 {
                assert!(cat.matches_cpra("chr7", 140_753_336, "A", "T")); // BRAF V600E
                assert!(!cat.matches_cpra("chr20", 32_434_638, "A", "AG")); // ASXL1 heme-only
            } else {
                assert!(cat.matches_cpra("7", 140_453_136, "A", "T")); // GRCh37 BRAF V600E
                assert!(cat.matches_cpra("7", 55_259_524, "T", "A")); // GRCh37 EGFR L861Q
                assert!(!cat.matches_cpra("20", 31_022_441, "A", "AG")); // GRCh37 ASXL1 heme-only
            }
            cat
        }
        3 => {
            let asm = if (b1 & 1) == 0 {
                BuiltinAssembly::Grch38
            } else {
                BuiltinAssembly::Grch37
            };
            let cat = HotspotCatalog::BuiltinHeme(asm);
            if asm == BuiltinAssembly::Grch38 {
                assert!(cat.matches_cpra("chr20", 32_434_638, "A", "AG")); // ASXL1
            } else {
                assert!(cat.matches_cpra("20", 31_022_441, "A", "AG")); // GRCh37 ASXL1
                assert!(!cat.matches_cpra("7", 55_259_524, "T", "A")); // EGFR L861Q solid-only
            }
            cat
        }
        _ => {
            let mut tsv = format!(
                "{chr}\t{anchor_pos}\t{}\t{}\n",
                anchor_ref_b as char, anchor_alt_b as char
            );
            if let Some((lp, ref lr, ref la)) = left_aligned_sample {
                if lp >= 1 {
                    tsv.push_str(&format!("{chr}\t{lp}\t{lr}\t{la}\n"));
                }
            }
            if (b2 & 1) != 0 && anchor_pos >= 1 {
                let s0 = anchor_pos - 1;
                let e1 = anchor_pos.saturating_add(u32::from(b3 % 16));
                if s0 < e1 {
                    tsv.push_str(&format!("{chr}\t{s0}\t{e1}\n"));
                }
            }
            match parse_hotspot_bytes(tsv.as_bytes()) {
                Ok(tbl) => HotspotCatalog::Custom(tbl),
                Err(_) => HotspotCatalog::Builtin(BuiltinAssembly::Grch38),
            }
        }
    };

    let ref_s = (anchor_ref_b as char).to_string();
    let alt_s = (anchor_alt_b as char).to_string();
    for &(q_chr, q_pos, q_ref, q_alt) in &[
        (chr, anchor_pos as i32, ref_s.as_str(), alt_s.as_str()),
        (chr, anchor_pos as i32, ref_s.as_str(), ref_s.as_str()),
        (chr, anchor_pos as i32, ref_s.as_str(), "."),
        (chr, anchor_pos as i32, ref_s.as_str(), "<DUP>"),
        (chr, 0i32, "C", "T"),
        (chr, -5i32, "C", "T"),
        (chr, i32::MAX, "C", "T"),
        ("chr17", 7_674_220i32, "C", "T"),
        ("chr_unknown", 100i32, "A", "G"),
    ] {
        let hit = catalog.matches_cpra(q_chr, q_pos, q_ref, q_alt);
        if q_ref.eq_ignore_ascii_case(q_alt) || q_alt == "." || q_alt.starts_with('<') || q_pos <= 0
        {
            assert!(!hit, "invalid/non-variant allele must not match hotspot");
        }
        if hit {
            assert!(
                catalog.overlaps_position_window(q_chr, q_pos),
                "matches_cpra(true) must imply overlaps_position_window(true)"
            );
        }
        let mut probe_v = Variant::new();
        probe_v.start_pos = q_pos;
        probe_v.end_pos = q_pos;
        probe_v.ref_allele = q_ref.to_string();
        probe_v.var_allele = q_alt.to_string();
        let mv_ref = catalog.matches_variant(q_chr, &probe_v, Some(reference));
        let mv_none = catalog.matches_variant(q_chr, &probe_v, None);
        if hit {
            assert!(mv_ref && mv_none);
        }
        probe_v.null_record = true;
        assert!(!catalog.matches_variant(q_chr, &probe_v, Some(reference)));
    }
    if let Some((lp, ref lr, ref la)) = left_aligned_sample {
        let mut indel_v = Variant::new();
        indel_v.start_pos = (lp as i32).max(1);
        indel_v.end_pos = indel_v.start_pos;
        indel_v.ref_allele = lr.clone();
        indel_v.var_allele = la.clone();
        let _ = catalog.matches_variant(chr, &indel_v, Some(reference));
        let _ = catalog.matches_variant(chr, &indel_v, None);
    }

    // 4. `SampleOrientationAggregator` (`channel_index`, `observe_snv` -> `fit()`, `evaluate_learned_obp`).
    assert_eq!(channel_index(b0, b0), None);
    if let Some(ch) = channel_index(b0, b1) {
        assert!(ch < 12);
        assert_eq!(
            channel_index(b0.to_ascii_lowercase(), b1.to_ascii_lowercase()),
            Some(ch)
        );
    }
    let mut agg = SampleOrientationAggregator::new();
    for chunk in payload.chunks(6).take(32) {
        let rb = if (chunk[0] & 0x80) == 0 {
            acgt[usize::from(chunk[0]) % 4]
        } else {
            chunk[0]
        };
        let ab = if (chunk.get(1).copied().unwrap_or(0) & 0x80) == 0 {
            acgt[usize::from(chunk.get(1).copied().unwrap_or(1)) % 4]
        } else {
            chunk.get(1).copied().unwrap_or(0)
        };
        let rf1 = u32::from(chunk.get(2).copied().unwrap_or(0));
        let rf2 = u32::from(chunk.get(3).copied().unwrap_or(0));
        let af1 = u32::from(chunk.get(4).copied().unwrap_or(0));
        let af2 = u32::from(chunk.get(5).copied().unwrap_or(0));
        let has_duplex = (chunk[0] & 0x40) != 0;
        agg.observe_snv(rb, ab, rf1, rf2, af1, af2, has_duplex);
    }
    let priors = agg.fit();
    for cp in priors.channels {
        assert!(cp.pi_bio.is_finite() && (0.0..=1.0).contains(&cp.pi_bio));
        assert!(cp.pi_f1.is_finite() && (0.0..=1.0).contains(&cp.pi_f1));
        assert!(cp.pi_f2.is_finite() && (0.0..=1.0).contains(&cp.pi_f2));
        assert!(
            ((cp.pi_bio + cp.pi_f1 + cp.pi_f2) - 1.0).abs() < 1e-9,
            "ChannelPrior weights did not sum to 1.0: {cp:?}"
        );
    }
    let max_fdr = f64::from(b2) / 255.0;
    for chunk in payload.chunks(4).take(4) {
        let r_ch = acgt[usize::from(chunk[0]) % 4] as char;
        let a_ch = acgt[usize::from(chunk.get(1).copied().unwrap_or(1)) % 4] as char;
        let r_tok = r_ch.to_string();
        let a_tok = a_ch.to_string();
        let has_duplex = (chunk[0] & 0x20) != 0;
        let (obp, filtered) = evaluate_learned_obp(
            &priors,
            &r_tok,
            &a_tok,
            u32::from(chunk.get(2).copied().unwrap_or(20)),
            u32::from(chunk.get(3).copied().unwrap_or(20)),
            u32::from(b3 % 32),
            u32::from((b3 >> 5) % 8),
            has_duplex,
            max_fdr,
            exact_binary_half_even,
        );
        assert!(obp.is_finite() && (0.0..=1.0).contains(&obp));
        if has_duplex {
            assert_eq!((obp, filtered), (1.0, false));
        }
    }

    if (extra_param & 0x80) != 0 {
        let hs_cfg = if (b1 & 1) == 0 {
            builtin_hs
        } else {
            override_hs
        };
        Some((hs_cfg, Arc::new(catalog)))
    } else {
        None
    }
}

#[inline]
fn assert_accounting_invariants(
    v: &Variant,
    compat: &CompatProfile,
    is_ref: bool,
    check_postproc_shift3: bool,
) {
    if compat.reconcile_vd_dp || compat.reconcile_rd_vd_dp {
        assert!(
            0 <= v.pos_coverage && v.pos_coverage <= v.total_pos_cov,
            "VD out of [0, DP]: vd={}, dp={}, is_ref={is_ref}",
            v.pos_coverage,
            v.total_pos_cov
        );
        if is_ref {
            assert!(
                0 <= v.ref_fwd_cov
                    && 0 <= v.ref_rev_cov
                    && v.ref_fwd_cov.saturating_add(v.ref_rev_cov) <= v.total_pos_cov,
                "ref_variant RD out of [0, DP]: rf={}, rr={}, dp={}",
                v.ref_fwd_cov,
                v.ref_rev_cov,
                v.total_pos_cov
            );
        }
        assert!(
            v.frequency.is_finite() && (0.0..=1.0).contains(&v.frequency),
            "AF out of [0, 1]: {}",
            v.frequency
        );
        assert!(
            v.extra_freq.is_finite() && (0.0..=1.0).contains(&v.extra_freq),
            "ADJAF out of [0, 1]: {}",
            v.extra_freq
        );
        assert!(
            0 <= v.hicnt && v.hicnt <= v.hicov,
            "HICNT out of [0, HICOV]: hicnt={}, hicov={}",
            v.hicnt,
            v.hicov
        );
        assert!(
            v.hi_freq.is_finite() && (0.0..=1.0).contains(&v.hi_freq),
            "HIAF out of [0, 1]: {}",
            v.hi_freq
        );
    }

    if compat.reconcile_rd_vd_dp {
        let rd = i64::from(v.ref_fwd_cov.max(0)) + i64::from(v.ref_rev_cov.max(0));
        let vd = i64::from(v.pos_coverage.max(0));
        assert!(
            v.ref_fwd_cov >= 0
                && v.ref_rev_cov >= 0
                && v.pos_coverage >= 0
                && rd + vd <= i64::from(v.total_pos_cov),
            "reconcile_rd_vd_dp violated RD ({rd}) + VD ({vd}) <= DP ({})",
            v.total_pos_cov
        );
    }

    if compat.reconcile_strand_and_hq_sums && !v.null_record {
        assert!(
            v.fwd >= 0 && v.rev >= 0,
            "reconcile_strand_and_hq_sums violated non-negative strands: fwd={}, rev={}",
            v.fwd,
            v.rev
        );
        if is_ref {
            assert!(
                0 <= v.hicnt && v.hicnt <= v.hicov.max(0),
                "ref_variant violated 0 <= hicnt ({}) <= hicov ({})",
                v.hicnt,
                v.hicov
            );
        } else {
            assert!(
                i64::from(v.fwd) + i64::from(v.rev) == i64::from(v.pos_coverage),
                "reconcile_strand_and_hq_sums violated VD ({}) == fwd ({}) + rev ({})",
                v.pos_coverage,
                v.fwd,
                v.rev
            );
            assert!(
                0 <= v.hicnt && v.hicnt <= v.pos_coverage,
                "reconcile_strand_and_hq_sums violated 0 <= hicnt ({}) <= VD ({})",
                v.hicnt,
                v.pos_coverage
            );
        }
    }

    if compat.nonnegative_subtracted_means && !v.null_record {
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

    if check_postproc_shift3
        && compat.indel_only_shift3
        && !v.null_record
        && !v.ref_allele.is_empty()
        && !v.var_allele.contains('<')
        && v.ref_allele.len() == v.var_allele.len()
    {
        assert_eq!(
            v.shift3, 0,
            "indel_only_shift3 violated SHIFT3 == 0 on equal-length allele ref={} alt={}",
            v.ref_allele, v.var_allele
        );
    }
}

fn write_indexed_bam_bufs(
    bam_path: &std::path::Path,
    chr_len: usize,
    mut raw_recs: Vec<(usize, RecordBuf)>,
) -> Option<()> {
    raw_recs.sort_by_key(|&(s, _)| s);
    let nz_len = std::num::NonZeroUsize::new(chr_len)?;
    let rs = HeaderMap::<RefSeqMap>::builder()
        .set_length(nz_len)
        .build()
        .ok()?;
    let header = Header::builder().add_reference_sequence("chr1", rs).build();
    let bai_path = bam_path.with_extension("bam.bai");

    let bgzf = noodles::bgzf::io::Writer::new(File::create(bam_path).ok()?);
    let mut bam_writer = noodles::bam::io::Writer::from(bgzf);
    bam_writer.write_alignment_header(&header).ok()?;
    let mut indexer = Indexer::<LinearIndex>::new(14, 5)?;
    for (_, rec) in &raw_recs {
        let s_vp = bam_writer.get_ref().virtual_position();
        bam_writer.write_alignment_record(&header, rec).ok()?;
        let e_vp = bam_writer.get_ref().virtual_position();
        let s = rec.alignment_start()?;
        let span = rec.cigar().alignment_span().max(1);
        let e = noodles::core::Position::new(s.get() + span - 1)?;
        indexer
            .add_record(Some((0, s, e, true)), Chunk::new(s_vp, e_vp))
            .ok()?;
    }
    bam_writer.try_finish().ok()?;
    noodles::bam::bai::fs::write(&bai_path, &indexer.build(1)).ok()
}

fn write_unsorted_single_chunk_bam_bufs(
    bam_path: &std::path::Path,
    chr_len: usize,
    raw_recs: &[(usize, RecordBuf)],
) -> Option<()> {
    if raw_recs.is_empty() {
        return None;
    }
    let nz_len = std::num::NonZeroUsize::new(chr_len)?;
    let rs = HeaderMap::<RefSeqMap>::builder()
        .set_length(nz_len)
        .build()
        .ok()?;
    let header = Header::builder().add_reference_sequence("chr1", rs).build();
    let bai_path = bam_path.with_extension("bam.bai");

    let bgzf = noodles::bgzf::io::Writer::new(File::create(bam_path).ok()?);
    let mut bam_writer = noodles::bam::io::Writer::from(bgzf);
    bam_writer.write_alignment_header(&header).ok()?;
    let mut indexer = Indexer::<LinearIndex>::new(14, 5)?;
    let first_vp = bam_writer.get_ref().virtual_position();
    let mut min_s = usize::MAX;
    let mut max_e = 1usize;
    for (_, rec) in raw_recs {
        bam_writer.write_alignment_record(&header, rec).ok()?;
        let s = rec.alignment_start()?.get();
        let span = rec.cigar().alignment_span().max(1);
        let e = s + span - 1;
        min_s = min_s.min(s);
        max_e = max_e.max(e);
    }
    let last_vp = bam_writer.get_ref().virtual_position();
    indexer
        .add_record(
            Some((
                0,
                noodles::core::Position::new(min_s)?,
                noodles::core::Position::new(max_e)?,
                true,
            )),
            Chunk::new(first_vp, last_vp),
        )
        .ok()?;
    bam_writer.try_finish().ok()?;
    noodles::bam::bai::fs::write(&bai_path, &indexer.build(1)).ok()
}

fn exercise_long_read_overhang_and_ext_feed(base_cfg: &Config, payload: &[u8], ctrl_byte: u8) {
    let Some((cached_fa, cached_bases)) = cached_long_read_fasta() else {
        return;
    };
    clear_bam_caches();
    let Some(temp_dir) = create_fuzz_tempdir() else {
        return;
    };
    let _guard = CacheClearGuard;
    let dir = temp_dir.path();
    let chr_len = cached_bases.len();

    // Build real-reference long reads spanning across a 32,768-bp tile boundary and `>= 65,536-bp`
    // overhang chunk, including `> 2,048S` soft-clips and pre-tile `-t` (`dedup`) halo reads
    // (both sorted and unsorted `[P1, P2, P1]`).
    let sclip_len = 2_060usize + (usize::from(payload[0]) % 256); // 2,060..=2,315 (> 2,048S!)
    let p1 = 32_600usize + (usize::from(payload.get(1).copied().unwrap_or(0)) % 80);
    let p2 = p1 + 8;
    let aln_span = 36_000usize; // extends from ~32.6 kbp to ~68.6 kbp across two 32 kbp tiles + 64 KiB overhang!
    if p2 + aln_span + sclip_len > chr_len {
        return;
    }

    let mk_lr = |name: &str,
                 start_1: usize,
                 mate_off: usize,
                 with_big_sclip: bool,
                 alt_at_33000: bool|
     -> Option<(usize, RecordBuf)> {
        let mut seq = Vec::with_capacity(aln_span + if with_big_sclip { sclip_len } else { 0 });
        seq.extend_from_slice(&cached_bases[start_1 - 1..start_1 - 1 + aln_span]);
        let mut nm = 0i32;
        if alt_at_33000 && 33_000 >= start_1 && 33_000 < start_1 + aln_span {
            let rel = 33_000 - start_1;
            seq[rel] = if seq[rel] == b'A' { b'G' } else { b'A' };
            nm = 1;
        }
        let cigar: CigarBuf = if with_big_sclip {
            seq.extend_from_slice(
                &cached_bases[start_1 - 1 + aln_span..start_1 - 1 + aln_span + sclip_len],
            );
            [
                CigarOp::new(CigarKind::Match, aln_span),
                CigarOp::new(CigarKind::SoftClip, sclip_len),
            ]
            .into_iter()
            .collect()
        } else {
            [CigarOp::new(CigarKind::Match, aln_span)]
                .into_iter()
                .collect()
        };
        let qlen = seq.len();
        let pos = noodles::core::Position::try_from(start_1).ok()?;
        let mate_pos = noodles::core::Position::try_from((start_1 + mate_off).min(chr_len)).ok()?;
        let mq = MappingQuality::try_from(60u8).ok()?;
        let data: DataBuf = [(Tag::EDIT_DISTANCE, BufValue::from(nm))]
            .into_iter()
            .collect();
        let rec = RecordBuf::builder()
            .set_name(name)
            .set_flags(Flags::SEGMENTED | Flags::PROPERLY_SEGMENTED | Flags::FIRST_SEGMENT)
            .set_reference_sequence_id(0)
            .set_alignment_start(pos)
            .set_mapping_quality(mq)
            .set_cigar(cigar)
            .set_mate_reference_sequence_id(0)
            .set_mate_alignment_start(mate_pos)
            .set_template_length(300)
            .set_sequence(seq.into())
            .set_quality_scores(vec![30u8; qlen].into())
            .set_data(data)
            .build();
        Some((start_1, rec))
    };

    let Some(r_wt_p1) = mk_lr("lr_wt_p1", p1, 100, false, false) else {
        return;
    };
    let Some(r_alt_p2) = mk_lr("lr_alt_p2", p2, 140, true, true) else {
        return;
    };
    let Some(r_alt_p1) = mk_lr("lr_alt_p1", p1, 180, true, true) else {
        return;
    };
    let Some(r_alt2_p2) = mk_lr("lr_alt2_p2", p2, 220, false, true) else {
        return;
    };

    let unsorted_mode = (ctrl_byte & 64) != 0;
    let bam_path = dir.join("lr_fuzz.bam");
    let wrote = if unsorted_mode {
        write_unsorted_single_chunk_bam_bufs(
            &bam_path,
            chr_len,
            &[r_wt_p1, r_alt_p2, r_alt_p1, r_alt2_p2],
        )
    } else {
        write_indexed_bam_bufs(
            &bam_path,
            chr_len,
            vec![r_wt_p1, r_alt_p1, r_alt_p2, r_alt2_p2],
        )
    };
    if wrote.is_none() {
        return;
    }

    let preset = if (ctrl_byte & 1) == 0 {
        WorkflowPreset::Hifi
    } else {
        WorkflowPreset::Ont
    };
    let mut untiled_cfg = Config::from_preset(preset);
    untiled_cfg.reference = cached_fa.to_string_lossy().into_owned();
    untiled_cfg.bam = bam_path.to_string_lossy().into_owned();
    untiled_cfg.sample = "LR_FUZZ".to_string();
    untiled_cfg.sample_explicit = true;
    untiled_cfg.region = Some("chr1:1000-66000:LR".to_string());
    untiled_cfg.zero_based = false;
    untiled_cfg.zero_based_defined = true;
    untiled_cfg.threads = 1;
    untiled_cfg.dedup = base_cfg.dedup || unsorted_mode;
    untiled_cfg.realign = base_cfg.realign;
    untiled_cfg.min_reads = 2;
    untiled_cfg.vcf_min_vd = Some(vardictrust_core::config::VcfThreshold::new(2));
    untiled_cfg.vcf_min_depth = Some(vardictrust_core::config::VcfThreshold::new(2));

    let mut tiled_cfg = untiled_cfg.clone();
    tiled_cfg.tile_size = Some(32_768);

    let mut u_buf = Vec::new();
    let mut t_buf = Vec::new();
    run_with_writer(&untiled_cfg, &mut u_buf).expect("long-read untiled run_with_writer");
    run_with_writer(&tiled_cfg, &mut t_buf).expect("long-read tiled run_with_writer");
    assert_eq!(
        String::from_utf8(t_buf).unwrap(),
        String::from_utf8(u_buf).unwrap(),
        "Long-read overhang + -t ext_feed Tiled (32768, unsorted={unsorted_mode}) != Untiled"
    );
}

fn exercise_tiled_vs_untiled(base_cfg: &Config, payload: &[u8], ctrl_byte: u8) {
    clear_bam_caches();
    let Some(temp_dir) = create_fuzz_tempdir() else {
        return;
    };
    let _guard = CacheClearGuard;
    let dir = temp_dir.path();

    // Build a 320-bp single-line FASTA + .fai sliced from real `fixtures/v120/v120_real_loci.tsv.gz`
    // reference bases so `tile_size = Some(64)` splits `chr1:16-272` into 4 tiles (`AGENTS.md §0c`).
    let ref_len = 320usize;
    let bases = [b'A', b'C', b'G', b'T'];
    let Some((_, real_bases)) = cached_long_read_fasta() else {
        return;
    };
    let slice_off = usize::from(payload[0])
        .saturating_mul(197)
        .min(real_bases.len().saturating_sub(ref_len));
    let ref_seq: Vec<u8> = real_bases[slice_off..slice_off + ref_len].to_vec();
    let fa_path = dir.join("ref.fa");
    let fai_path = dir.join("ref.fa.fai");
    let mut fa_bytes = Vec::with_capacity(ref_len + 8);
    fa_bytes.extend_from_slice(b">chr1\n");
    fa_bytes.extend_from_slice(&ref_seq);
    fa_bytes.push(b'\n');
    let fai_txt = format!("chr1\t{ref_len}\t6\t{ref_len}\t{}\n", ref_len + 1);
    if fs::write(&fa_path, &fa_bytes).is_err() || fs::write(&fai_path, fai_txt.as_bytes()).is_err()
    {
        return;
    }

    let build_sample_reads = |salt: usize| -> Option<Vec<(usize, RecordBuf)>> {
        let mut out = Vec::with_capacity(8);
        for (idx, chunk) in payload.chunks(12).take(8).enumerate() {
            let start_1 = 10 + (usize::from(chunk[0]).wrapping_add(salt * 17) % 240); // 10..=249
            let read_len = 36usize;
            if start_1 + read_len > ref_len {
                continue;
            }
            let mut seq = ref_seq[start_1 - 1..start_1 - 1 + read_len].to_vec();
            let mut nm = 0i32;
            let mut quals = vec![35u8; read_len];
            let edit_kind = chunk.get(1).copied().unwrap_or(0) % 6;
            let cigar: CigarBuf = match edit_kind {
                0 => {
                    // Clean reference or single SNV read (`36M` or spec-valid `=`/`X`)
                    let mut snv_off = None;
                    if (chunk.get(2).copied().unwrap_or(0) & 1) == 0 {
                        let off = usize::from(chunk.get(3).copied().unwrap_or(10)) % read_len;
                        seq[off] = if seq[off] == b'A' { b'G' } else { b'A' };
                        nm = 1;
                        snv_off = Some(off);
                    }
                    if base_cfg.compat.eqx_cigar_read_length && idx % 2 == 1 {
                        let mut ops = Vec::with_capacity(3);
                        if let Some(off) = snv_off {
                            if off > 0 {
                                ops.push(CigarOp::new(CigarKind::SequenceMatch, off));
                            }
                            ops.push(CigarOp::new(CigarKind::SequenceMismatch, 1));
                            if off + 1 < read_len {
                                ops.push(CigarOp::new(
                                    CigarKind::SequenceMatch,
                                    read_len - 1 - off,
                                ));
                            }
                        } else {
                            ops.push(CigarOp::new(CigarKind::SequenceMatch, read_len));
                        }
                        ops.into_iter().collect()
                    } else {
                        [CigarOp::new(CigarKind::Match, read_len)]
                            .into_iter()
                            .collect()
                    }
                }
                1 => {
                    // 2-bp insertion inside read (`16M2I18M` -> query=36, ref=34)
                    if start_1 + 34 > ref_len {
                        continue;
                    }
                    let ins0 = bases[usize::from(chunk.get(2).copied().unwrap_or(0)) % 4];
                    let ins1 = bases[usize::from(chunk.get(3).copied().unwrap_or(1)) % 4];
                    seq.clear();
                    seq.extend_from_slice(&ref_seq[start_1 - 1..start_1 - 1 + 16]);
                    seq.push(ins0);
                    seq.push(ins1);
                    seq.extend_from_slice(&ref_seq[start_1 - 1 + 16..start_1 - 1 + 34]);
                    nm = 2;
                    [
                        CigarOp::new(CigarKind::Match, 16),
                        CigarOp::new(CigarKind::Insertion, 2),
                        CigarOp::new(CigarKind::Match, 18),
                    ]
                    .into_iter()
                    .collect()
                }
                2 => {
                    // 2-bp deletion inside read (`18M2D18M` -> query=36, ref=38)
                    if start_1 + 38 > ref_len {
                        continue;
                    }
                    seq.clear();
                    seq.extend_from_slice(&ref_seq[start_1 - 1..start_1 - 1 + 18]);
                    seq.extend_from_slice(&ref_seq[start_1 - 1 + 20..start_1 - 1 + 38]);
                    nm = 2;
                    [
                        CigarOp::new(CigarKind::Match, 18),
                        CigarOp::new(CigarKind::Deletion, 2),
                        CigarOp::new(CigarKind::Match, 18),
                    ]
                    .into_iter()
                    .collect()
                }
                3 => {
                    // 3-bp MNV (`36M`) with optional interior low-Q split for `mnp_exact_right_fold`
                    let off = 4 + (usize::from(chunk.get(3).copied().unwrap_or(8)) % 24);
                    seq[off] = if seq[off] == b'A' { b'G' } else { b'A' };
                    seq[off + 2] = if seq[off + 2] == b'C' { b'T' } else { b'C' };
                    if (chunk.get(2).copied().unwrap_or(0) & 1) != 0 {
                        quals[off + 1] = 10;
                    }
                    nm = 2;
                    [CigarOp::new(CigarKind::Match, read_len)]
                        .into_iter()
                        .collect()
                }
                4 => {
                    // `>= 20 bp` soft-clip (`20S16M` or `16M20S`) for `strict_unspanned_lgins_stitch`
                    if start_1 + 16 > ref_len {
                        continue;
                    }
                    let sc_seed = usize::from(chunk.get(2).copied().unwrap_or(0));
                    seq.clear();
                    if (chunk.get(3).copied().unwrap_or(0) & 1) == 0 {
                        for k in 0..20usize {
                            seq.push(bases[(sc_seed + k * 3 + 1) % 4]);
                        }
                        seq.extend_from_slice(&ref_seq[start_1 - 1..start_1 - 1 + 16]);
                        [
                            CigarOp::new(CigarKind::SoftClip, 20),
                            CigarOp::new(CigarKind::Match, 16),
                        ]
                        .into_iter()
                        .collect()
                    } else {
                        seq.extend_from_slice(&ref_seq[start_1 - 1..start_1 - 1 + 16]);
                        for k in 0..20usize {
                            seq.push(bases[(sc_seed + k * 3 + 1) % 4]);
                        }
                        [
                            CigarOp::new(CigarKind::Match, 16),
                            CigarOp::new(CigarKind::SoftClip, 20),
                        ]
                        .into_iter()
                        .collect()
                    }
                }
                _ => {
                    // Outer hard-clip + soft-clip (`4H6S30M2H` -> query=36, ref=30)
                    if start_1 + 30 > ref_len {
                        continue;
                    }
                    let sc_seed = usize::from(chunk.get(2).copied().unwrap_or(0));
                    seq.clear();
                    for k in 0..6usize {
                        seq.push(bases[(sc_seed + k + 1) % 4]);
                    }
                    seq.extend_from_slice(&ref_seq[start_1 - 1..start_1 - 1 + 30]);
                    nm = 0;
                    [
                        CigarOp::new(CigarKind::HardClip, 4),
                        CigarOp::new(CigarKind::SoftClip, 6),
                        CigarOp::new(CigarKind::Match, 30),
                        CigarOp::new(CigarKind::HardClip, 2),
                    ]
                    .into_iter()
                    .collect()
                }
            };
            let pos = noodles::core::Position::try_from(start_1).ok()?;
            let mq = MappingQuality::try_from(60u8).ok()?;
            let flag_sel = chunk.get(4).copied().unwrap_or(0);
            let flags = match flag_sel & 3 {
                0 => Flags::empty(),
                1 => Flags::REVERSE_COMPLEMENTED,
                2 => {
                    Flags::SEGMENTED
                        | Flags::PROPERLY_SEGMENTED
                        | Flags::MATE_REVERSE_COMPLEMENTED
                        | Flags::FIRST_SEGMENT
                }
                _ => {
                    Flags::SEGMENTED
                        | Flags::PROPERLY_SEGMENTED
                        | Flags::REVERSE_COMPLEMENTED
                        | Flags::FIRST_SEGMENT
                }
            };
            let mut data_fields = vec![(Tag::EDIT_DISTANCE, BufValue::from(nm))];
            if (flag_sel & 4) != 0 {
                data_fields.push((Tag::new(b'c', b'D'), BufValue::from(24i32)));
                if (flag_sel & 8) != 0 {
                    data_fields.push((Tag::new(b'a', b'D'), BufValue::from(12i32)));
                    data_fields.push((Tag::new(b'b', b'D'), BufValue::from(12i32)));
                }
                data_fields.push((Tag::new(b'M', b'I'), BufValue::from(format!("{idx}/A"))));
            }
            let data_buf: DataBuf = data_fields.into_iter().collect();
            let mut builder = RecordBuf::builder()
                .set_name(format!("s{salt}_r{idx}"))
                .set_flags(flags)
                .set_reference_sequence_id(0)
                .set_alignment_start(pos)
                .set_mapping_quality(mq)
                .set_cigar(cigar)
                .set_sequence(seq.into())
                .set_quality_scores(quals.into())
                .set_data(data_buf);
            if flags.is_segmented() {
                builder = builder
                    .set_mate_reference_sequence_id(0)
                    .set_mate_alignment_start(pos)
                    .set_template_length(36);
            }
            let rec = builder.build();
            out.push((start_1, rec));
        }
        Some(out)
    };

    let Some(t_reads) = build_sample_reads(0) else {
        return;
    };
    if t_reads.is_empty() {
        return;
    }
    let tumor_bam = dir.join("tumor.bam");
    if write_indexed_bam_bufs(&tumor_bam, ref_len, t_reads).is_none() {
        return;
    }

    let paired = (ctrl_byte & 1) != 0;
    let is_amplicon = (ctrl_byte & 2) != 0;
    let emit_inter = (ctrl_byte & 4) != 0;

    let bam_spec = if paired {
        let Some(n_reads) = build_sample_reads(1) else {
            return;
        };
        let normal_bam = dir.join("normal.bam");
        if write_indexed_bam_bufs(&normal_bam, ref_len, n_reads).is_none() {
            return;
        }
        format!("{}|{}", tumor_bam.display(), normal_bam.display())
    } else {
        tumor_bam.to_string_lossy().into_owned()
    };

    let mut untiled_cfg = Config {
        reference: fa_path.to_string_lossy().into_owned(),
        bam: bam_spec,
        sample: if paired {
            "TUMOR|NORMAL".to_string()
        } else {
            "SAMPLE".to_string()
        },
        sample_explicit: true,
        threads: 1,
        realign: base_cfg.realign,
        chimeric: base_cfg.chimeric,
        dedup: base_cfg.dedup,
        three_prime: base_cfg.three_prime,
        unique_mode_alignment_enabled: base_cfg.unique_mode_alignment_enabled,
        pileup: (ctrl_byte & 8) != 0,
        fisher: (ctrl_byte & 16) != 0,
        vcf_all_alleles: (ctrl_byte & 32) != 0,
        emit_intermediate: emit_inter,
        compat: base_cfg.compat,
        preset: if is_amplicon { None } else { base_cfg.preset },
        orientation_bias: base_cfg.orientation_bias,
        hotspot: base_cfg.hotspot.clone(),
        hotspot_catalog: base_cfg.hotspot_catalog.clone(),
        tile_size: None,
        ..Config::default()
    };
    untiled_cfg.apply_pileup_overrides();

    if is_amplicon {
        let bed_path = dir.join("amp.bed");
        let bed_txt = "chr1\t20\t140\tAMP1\t0\t+\t28\t132\nchr1\t120\t260\tAMP2\t0\t+\t128\t252\n";
        if fs::write(&bed_path, bed_txt.as_bytes()).is_err() {
            return;
        }
        untiled_cfg.bed = Some(bed_path.to_string_lossy().into_owned());
        untiled_cfg.region = None;
        untiled_cfg.amplicon = Some("10:0.95".to_string());
        untiled_cfg.zero_based = true;
        untiled_cfg.zero_based_defined = true;
        untiled_cfg.col_chr = 0;
        untiled_cfg.col_start = 1;
        untiled_cfg.col_end = 2;
        untiled_cfg.col_seg_start = 6;
        untiled_cfg.col_seg_end = 7;
        untiled_cfg.col_gene = Some(3);
        untiled_cfg.column_for_chromosome = Some(0);
    } else {
        untiled_cfg.region = Some("chr1:16-272:FUZZ".to_string());
    }

    let mut tiled_cfg = untiled_cfg.clone();
    tiled_cfg.tile_size = Some(64);

    let mut untiled_buf = Vec::new();
    let mut tiled_buf = Vec::new();
    let untiled_res = run_with_writer(&untiled_cfg, &mut untiled_buf);
    let tiled_res = run_with_writer(&tiled_cfg, &mut tiled_buf);

    if paired && is_amplicon && !untiled_cfg.compat.paired_somatic_amplicon && !emit_inter {
        assert!(
            matches!(untiled_res, Err(VardictError::Unsupported(_))),
            "expected VardictError::Unsupported on paired -a VCF under !paired_somatic_amplicon, got {untiled_res:?}"
        );
        assert!(
            matches!(tiled_res, Err(VardictError::Unsupported(_))),
            "expected VardictError::Unsupported on tiled paired -a VCF under !paired_somatic_amplicon, got {tiled_res:?}"
        );
    } else {
        let () = untiled_res.expect("untiled synthetic run_with_writer must succeed");
        let () = tiled_res.expect("tiled synthetic run_with_writer (tile_size=64) must succeed");

        let untiled_str = String::from_utf8(untiled_buf).expect("valid UTF-8 untiled output");
        let tiled_str = String::from_utf8(tiled_buf).expect("valid UTF-8 tiled output");

        if untiled_cfg.compat == COMPAT_OFF {
            assert_eq!(
                tiled_str, untiled_str,
                "Tiled (tile_size=64) != Untiled under COMPAT_OFF (emit_intermediate={emit_inter})"
            );
            return;
        }
    }

    // Always verify exact byte-for-byte `Tiled (tile_size=64) == Untiled` under full `COMPAT_OFF`
    // (where deterministic coordinate sorting and split-allele reconciliation eliminate
    // `JavaHashMap` capacity-dependent tie-breaking across tile sizes).
    let mut off_untiled_cfg = untiled_cfg;
    off_untiled_cfg.compat = COMPAT_OFF;
    let mut off_tiled_cfg = off_untiled_cfg.clone();
    off_tiled_cfg.tile_size = Some(64);

    let mut off_untiled_buf = Vec::new();
    let mut off_tiled_buf = Vec::new();
    run_with_writer(&off_untiled_cfg, &mut off_untiled_buf)
        .expect("untiled COMPAT_OFF synthetic run_with_writer must succeed");
    run_with_writer(&off_tiled_cfg, &mut off_tiled_buf)
        .expect("tiled COMPAT_OFF synthetic run_with_writer (tile_size=64) must succeed");
    let off_untiled_str =
        String::from_utf8(off_untiled_buf).expect("valid UTF-8 COMPAT_OFF untiled output");
    let off_tiled_str =
        String::from_utf8(off_tiled_buf).expect("valid UTF-8 COMPAT_OFF tiled output");
    assert_eq!(
        off_tiled_str, off_untiled_str,
        "Tiled (tile_size=64) != Untiled under COMPAT_OFF (emit_intermediate={emit_inter})"
    );
}

fuzz_target!(|data: &[u8]| {
    if data.len() < 20 || data.len() > MAX_FUZZ_INPUT_BYTES {
        return;
    }

    let mode_bits = data[0];
    let high_coord_mode = (mode_bits & 1) != 0;
    let small_max_rl_mode = (mode_bits & 2) != 0;

    // Clamp reference/region span strictly to <= 4096 bp, Pos1 >= 1, start <= end (AR-19, AR-29).
    let span_len = ((usize::from(u16::from_le_bytes([data[1], data[2]])) % 4096) + 1).min(4096);
    let base_start: u32 = if high_coord_mode {
        // Cover coordinates near i32::MAX - 2048 without exceeding i32::MAX.
        let max_u32 = i32::MAX as u32;
        let anchor = max_u32.saturating_sub(2048);
        let jitter = u32::from(data[3]);
        anchor
            .saturating_sub(jitter)
            .min(max_u32.saturating_sub(span_len as u32).saturating_add(1))
            .max(1)
    } else {
        (u32::from(u16::from_le_bytes([data[3], data[4]])) % 2048).saturating_add(1)
    };
    let base_end = base_start
        .saturating_add(span_len as u32 - 1)
        .min(i32::MAX as u32)
        .max(base_start);
    let eff_len = (base_end - base_start + 1) as usize;

    let seed_max_rl: i32 = if small_max_rl_mode {
        i32::from(data[5] % 21) // 0..=20
    } else {
        i32::from(data[5]).saturating_add(21)
    };

    let mask64 = u64::from_le_bytes([
        data[11], data[12], data[13], data[14], data[15], data[16], data[17], data[18],
    ]);
    let compat_sel = (mode_bits >> 6).wrapping_add(data[10] >> 5);

    let mut config = Config::default();
    config.compat = decode_compat_profile(compat_sel, mask64);
    if (mode_bits & 128) != 0 && (data[10] & 1) != 0 {
        config.amplicon = Some("10:0.95".to_string());
    }
    config.realign = u8::from((mode_bits & 4) != 0);
    config.chimeric = (mode_bits & 8) != 0;
    config.dedup = (mode_bits & 16) != 0;
    config.minmatch = u32::from(data[6] % 40);
    config.extension_nuc = i32::from(data[7] as i8).clamp(-2, 15);
    if (mode_bits & 32) != 0 {
        config.trim_bases_after = i32::from(data[8]);
    }

    let extra_bits = data[9];
    let extra_param = data[10];
    let payload = &data[19..];
    if payload.is_empty() {
        return;
    }

    let bases = [b'A', b'C', b'G', b'T', b'N'];
    config.splice = (extra_bits & 1) != 0;
    config.debug = (extra_bits & 64) != 0;
    config.unique_mode_alignment_enabled = (extra_param & 2) != 0;
    config.three_prime = (extra_param & 4) != 0;
    config.vcf_all_alleles = (extra_param & 8) != 0;
    config.pileup = (extra_param & 16) != 0;
    config.orientation_bias = match (extra_bits >> 6) & 3 {
        0 => None,
        1 => Some(OrientationBiasConfig::default()),
        2 => Some(OrientationBiasConfig::annotate()),
        _ => Some(OrientationBiasConfig::learned()),
    };
    if config.compat == COMPAT_OFF && config.amplicon.is_none() {
        config.preset = match (mode_bits >> 3) & 3 {
            1 => Some(WorkflowPreset::Hifi),
            2 => Some(WorkflowPreset::Ont),
            _ => None,
        };
    }
    if config.pileup {
        config.apply_pileup_overrides();
    }
    if (extra_bits & 2) != 0 {
        let cut_site = if (extra_bits & 16) != 0 {
            match extra_param & 3 {
                0 => 0,
                1 => -1,
                2 => i32::MIN,
                _ => i32::MAX,
            }
        } else {
            let cut_off = u32::from(extra_param) % (eff_len as u32).max(1);
            base_start.saturating_add(cut_off).min(i32::MAX as u32) as i32
        };
        config.crispr_cutting_site = Some(cut_site);
    }
    if (extra_bits & 4) != 0 {
        config.crispr_flanking_size = Some(i32::from(extra_param as i8));
    }
    if (extra_bits & 8) != 0 {
        let ad_len = (usize::from(extra_param & 0x0f)).saturating_add(4); // 4..=19 bp
        let ad_seq: String = (0..ad_len)
            .map(|i| bases[usize::from(payload[i % payload.len()]) % 4] as char)
            .collect();
        config.adaptor.push(ad_seq);
        if (extra_bits & 32) != 0 {
            config.adaptor.push("AGATCGGAAGAGC".to_string());
        }
    }
    let sub_off = usize::from(data[8]) % eff_len;
    let reg_start = base_start.saturating_add(sub_off as u32).min(base_end);
    let reg_end = base_end.max(reg_start);
    let region = Region {
        chr: "chr1".to_string(),
        start: Pos1(reg_start),
        end: Pos1(reg_end),
        gene: "FUZZ".to_string(),
        amplicon: None,
    };

    let mut reference = Reference::new();
    let mut parser_chr_len = base_end;
    let mut chr_lengths = HashMap::new();
    if config.is_long_read_preset() && !high_coord_mode {
        if let Some((cached_fa, cached_bases)) = cached_long_read_fasta() {
            config.reference = cached_fa.to_string_lossy().into_owned();
            parser_chr_len = cached_bases.len() as u32;
            chr_lengths.insert("chr1".to_string(), cached_bases.len());
            let _ = get_reference(&region, 500, &chr_lengths, &config, &mut reference);
        }
    }
    if reference.loaded_regions.is_empty() {
        let ref_seq: Vec<u8> = (0..eff_len)
            .map(|i| bases[usize::from(payload[i % payload.len()]) % bases.len()])
            .collect();
        reference.loaded_regions.push(LoadedRegion {
            chr: "chr1".to_string(),
            sequence_start: base_start,
            sequence_end: base_end,
        });
        reference.region_sequences.push(ref_seq.clone());
        reference
            .seed
            .index_sequence(&ref_seq, base_start, base_end, base_end);
        chr_lengths.insert("chr1".to_string(), base_end as usize);
    }
    let ref_seq: Vec<u8> = (0..eff_len)
        .map(|i| {
            reference
                .get_base("chr1", base_start.saturating_add(i as u32))
                .unwrap_or(bases[usize::from(payload[i % payload.len()]) % bases.len()])
        })
        .collect();

    if let Some((hs_cfg, hs_cat)) = exercise_hotspot_and_orientation(
        payload,
        &reference,
        "chr1",
        reg_start,
        reg_end,
        extra_param,
        config.compat.exact_binary_half_even,
    ) {
        config.hotspot = Some(hs_cfg);
        config.hotspot_catalog = Some(hs_cat);
    }

    let cigar_kinds = [
        CigarKind::Match,
        CigarKind::Insertion,
        CigarKind::Deletion,
        CigarKind::Skip,
        CigarKind::SoftClip,
        CigarKind::HardClip,
        CigarKind::Pad,
        CigarKind::SequenceMatch,
        CigarKind::SequenceMismatch,
    ];

    let mut pre = vardictrust_core::bam::RecordPreprocessor::new();
    let mut parser =
        CigarParser::new_mut(&mut reference, &region, &config, false, 0, 0, seed_max_rl);
    parser.set_chr_len(parser_chr_len);
    let mut raw_records: Vec<SamRecord> = Vec::with_capacity(10);
    for (rec_idx, chunk) in payload.chunks(24).take(8).enumerate() {
        if chunk.len() < 6 {
            break;
        }
        let rel_pos = u32::from(u16::from_le_bytes([chunk[0], chunk[1]])) % (eff_len as u32);
        let aln_start = base_start.saturating_add(rel_pos).min(base_end);
        let mut cigar = Vec::new();
        let mut qlen = 0usize;
        let mut rlen = 0u32;
        for pair in chunk[2..].chunks(2).take(6) {
            let kind = cigar_kinds[usize::from(pair[0]) % cigar_kinds.len()];
            let raw_len = u32::from(pair.get(1).copied().unwrap_or(1));
            let op_len = if kind == CigarKind::Deletion && (pair[0] & 0x80) != 0 {
                // Exercise huge corrupt deletion coverage clipping without OOM (Fix #3)
                raw_len.saturating_mul(1_000_000).max(1)
            } else {
                (raw_len % 64).max(1)
            };
            if matches!(
                kind,
                CigarKind::Match
                    | CigarKind::Insertion
                    | CigarKind::SoftClip
                    | CigarKind::SequenceMatch
                    | CigarKind::SequenceMismatch
            ) {
                if qlen.saturating_add(op_len as usize) > 512 {
                    break;
                }
                qlen += op_len as usize;
            }
            if kind.consumes_reference() {
                rlen = rlen.saturating_add(op_len);
            }
            cigar.push((op_len, kind));
        }
        if cigar.is_empty() || qlen == 0 {
            continue;
        }
        let seq: Vec<u8> = (0..qlen)
            .map(|i| bases[usize::from(chunk[(i + 2) % chunk.len()]) % bases.len()])
            .collect();
        let quals: Vec<u8> = (0..qlen)
            .map(|i| b'!' + (chunk[(i + 3) % chunk.len()] % 41))
            .collect();
        let aln_end = aln_start
            .saturating_add(rlen.saturating_sub(1))
            .min(i32::MAX as u32);
        let flags = match chunk[0] & 3 {
            0 => u16::from(chunk[0] & 0x1b),
            1 => 0x1 | 0x2 | 0x20 | 0x40,        // F1R2
            2 => 0x1 | 0x2 | 0x10 | 0x40,        // F2R1
            _ => 0x1 | 0x2 | 0x10 | 0x20 | 0x40, // RR (Unpaired)
        };
        let has_cons = (chunk[4] & 1) != 0;
        let rec = SamRecord {
            name: format!("r{rec_idx}").into_bytes(),
            flags,
            reference_name: Some("chr1".to_string()),
            alignment_start: Some(Pos1(aln_start)),
            alignment_end: Some(Pos1(aln_end.max(aln_start))),
            mapping_quality: Some(chunk[1] % 61),
            cigar,
            sequence: seq,
            quality_scores: quals,
            nm: Some(i32::from(chunk[2] % 16)),
            mate_reference_name: Some("=".to_string()),
            mate_alignment_start: Some(Pos1(if (extra_bits & 128) != 0 {
                base_start.max(10)
            } else {
                u32::from(chunk[2] % 9).saturating_add(1)
            })),
            template_length: i32::from(chunk[3] as i8) * 10,
            consensus_depth: has_cons
                .then(|| std::num::NonZeroU32::new(u32::from(chunk[5]).saturating_add(1)))
                .flatten(),
            duplex_both_strands: has_cons && (chunk[4] & 2) != 0,
            consensus_mol_id: has_cons.then(|| rec_idx as u64 + 1),
            ..SamRecord::default()
        };
        raw_records.push(rec);
    }

    // When `-u` (`unique_mode_alignment_enabled`) is active, inject an agreed overlapping FR
    // mate pair sharing `qname` so deferred `finalize_overlap_strand_rebalance()` is exercised.
    if config.unique_mode_alignment_enabled && eff_len >= 40 {
        let p1 = reg_start;
        let p2 = reg_start.saturating_add(8).min(base_end);
        let m_len = 24u32
            .min(base_end.saturating_sub(p2).saturating_add(1))
            .max(1);
        let mut m_seq = vec![b'G'; m_len as usize];
        if let Some(first) = m_seq.first_mut() {
            *first = b'T';
        }
        let fwd_mate = SamRecord {
            name: b"ovl_pair".to_vec(),
            flags: 0x1 | 0x2 | 0x20 | 0x40,
            reference_name: Some("chr1".to_string()),
            alignment_start: Some(Pos1(p1)),
            alignment_end: Some(Pos1(p1.saturating_add(m_len - 1))),
            mapping_quality: Some(60),
            cigar: vec![(m_len, CigarKind::Match)],
            sequence: m_seq.clone(),
            quality_scores: vec![b'I'; m_len as usize],
            nm: Some(1),
            mate_reference_name: Some("=".to_string()),
            mate_alignment_start: Some(Pos1(p2)),
            template_length: (p2.saturating_sub(p1).saturating_add(m_len)) as i32,
            ..SamRecord::default()
        };
        let rev_mate = SamRecord {
            name: b"ovl_pair".to_vec(),
            flags: 0x1 | 0x2 | 0x10 | 0x80,
            alignment_start: Some(Pos1(p2)),
            alignment_end: Some(Pos1(p2.saturating_add(m_len - 1))),
            mate_alignment_start: Some(Pos1(p1)),
            template_length: -((p2.saturating_sub(p1).saturating_add(m_len)) as i32),
            ..fwd_mate.clone()
        };
        raw_records.push(fwd_mate);
        raw_records.push(rev_mate);
    }

    // Inject a multi-base MNV + >=20 bp soft-clip pair when `eff_len >= 60` so Switches 40
    // (`mnp_exact_right_fold`) and 41 (`strict_unspanned_lgins_stitch`) are exercised end-to-end.
    if (extra_param & 32) != 0 && eff_len >= 60 {
        let mnp_start = reg_start
            .saturating_add(4)
            .min(base_end.saturating_sub(32).max(base_start));
        let m_span = 24u32
            .min(base_end.saturating_sub(mnp_start).saturating_add(1))
            .max(4);
        let mut mnp_seq = Vec::with_capacity(22 + m_span as usize);
        for k in 0..22usize {
            mnp_seq.push(bases[usize::from(payload[k % payload.len()]) % 4]);
        }
        for k in 0..m_span as usize {
            let r_idx = (mnp_start as usize)
                .saturating_sub(base_start as usize)
                .saturating_add(k);
            let rb = ref_seq.get(r_idx).copied().unwrap_or(b'A');
            let mb = if k < 3 {
                if rb == b'C' {
                    b'T'
                } else {
                    b'C'
                }
            } else {
                rb
            };
            mnp_seq.push(mb);
        }
        let mut mnp_q = vec![b'I'; mnp_seq.len()];
        if (extra_param & 64) != 0 && mnp_q.len() > 23 {
            // Split interior MNV base quality on one read to exercise cis right-folding
            mnp_q[23] = b'+';
        }
        raw_records.push(SamRecord {
            name: b"mnp_sc5".to_vec(),
            flags: 0x1 | 0x2 | 0x40,
            reference_name: Some("chr1".to_string()),
            alignment_start: Some(Pos1(mnp_start)),
            alignment_end: Some(Pos1(mnp_start.saturating_add(m_span - 1))),
            mapping_quality: Some(60),
            cigar: vec![(22, CigarKind::SoftClip), (m_span, CigarKind::Match)],
            sequence: mnp_seq.clone(),
            quality_scores: vec![b'I'; mnp_seq.len()],
            nm: Some(3),
            mate_reference_name: Some("=".to_string()),
            mate_alignment_start: Some(Pos1(mnp_start)),
            template_length: m_span as i32,
            ..SamRecord::default()
        });
        raw_records.push(SamRecord {
            name: b"mnp_sc3_split".to_vec(),
            flags: 0x1 | 0x2 | 0x10 | 0x80,
            reference_name: Some("chr1".to_string()),
            alignment_start: Some(Pos1(mnp_start)),
            alignment_end: Some(Pos1(mnp_start.saturating_add(m_span - 1))),
            mapping_quality: Some(60),
            cigar: vec![(m_span, CigarKind::Match), (22, CigarKind::SoftClip)],
            sequence: {
                let mut s = mnp_seq[22..].to_vec();
                s.extend_from_slice(&mnp_seq[..22]);
                s
            },
            quality_scores: {
                let mut q = mnp_q[22..].to_vec();
                q.extend_from_slice(&mnp_q[..22]);
                q
            },
            nm: Some(3),
            mate_reference_name: Some("=".to_string()),
            mate_alignment_start: Some(Pos1(mnp_start)),
            template_length: -(m_span as i32),
            ..SamRecord::default()
        });

        // Switch 54 (`cigar_rescue_anchored_dual_sclip`, anchored `>= 25 bp` & `>= 50%`) +
        // Switch 55 (`cigar_mnv_no_plus5_qcliff`, adjacent cis-MNV at Q24 between base_qual and +5).
        let anch_m = 30u32.min(base_end.saturating_sub(mnp_start).saturating_add(1));
        if anch_m >= 25 {
            let mut dual_seq = Vec::with_capacity(10 + anch_m as usize + 10);
            dual_seq.extend_from_slice(&mnp_seq[..10]);
            for k in 0..anch_m as usize {
                let r_idx = (mnp_start as usize)
                    .saturating_sub(base_start as usize)
                    .saturating_add(k);
                let rb = ref_seq.get(r_idx).copied().unwrap_or(b'A');
                let b = if k == 8 || k == 9 {
                    if rb == b'G' {
                        b'A'
                    } else {
                        b'G'
                    }
                } else {
                    rb
                };
                dual_seq.push(b);
            }
            dual_seq.extend_from_slice(&mnp_seq[10..20]);
            let mut dual_q = vec![b'I'; dual_seq.len()];
            // Q24 (`!` + 24 = `9`) sits above `base_qual=22.5` but below `base_qual + 5.0`
            dual_q[18] = b'!' + 24;
            dual_q[19] = b'!' + 24;
            raw_records.push(SamRecord {
                name: b"sw54_55_dual_mnv".to_vec(),
                flags: 0x1 | 0x2 | 0x40,
                reference_name: Some("chr1".to_string()),
                alignment_start: Some(Pos1(mnp_start)),
                alignment_end: Some(Pos1(mnp_start.saturating_add(anch_m - 1))),
                mapping_quality: Some(60),
                cigar: vec![
                    (10, CigarKind::SoftClip),
                    (anch_m, CigarKind::Match),
                    (10, CigarKind::SoftClip),
                ],
                sequence: dual_seq,
                quality_scores: dual_q,
                nm: Some(2),
                mate_reference_name: Some("=".to_string()),
                mate_alignment_start: Some(Pos1(mnp_start)),
                template_length: anch_m as i32,
                ..SamRecord::default()
            });
        }
    }

    // When long-read preset is wired to the cached >=70 kbp real FASTA, inject an overhang read
    // with a `> 2,048S` soft-clip spanning across a `65,536-bp` quantum boundary so
    // `ensure_overhang_reference_loaded`, multi-chunk `contiguous_or_stitched_slice_cached`,
    // and `MAX_LONG_READ_SCLIP_BASES == 2,048` are exercised in-process on every long-read input.
    if config.is_long_read_preset() && !high_coord_mode && !config.reference.is_empty() {
        if let Some((_, cached_bases)) = cached_long_read_fasta() {
            let lr_start = reg_start.clamp(1, 3_500) as usize;
            let lr_m = 66_000usize.min(cached_bases.len().saturating_sub(lr_start + 2_300));
            let lr_sc = 2_100usize + (usize::from(payload[0]) % 150);
            if lr_m >= 1_024 && lr_start - 1 + lr_m + lr_sc <= cached_bases.len() {
                let mut lr_seq = Vec::with_capacity(lr_m + lr_sc);
                lr_seq.extend_from_slice(&cached_bases[lr_start - 1..lr_start - 1 + lr_m]);
                lr_seq.extend_from_slice(
                    &cached_bases[lr_start - 1 + lr_m..lr_start - 1 + lr_m + lr_sc],
                );
                let lr_qlen = lr_seq.len();
                raw_records.push(SamRecord {
                    name: b"lr_overhang_sclip".to_vec(),
                    flags: 0,
                    reference_name: Some("chr1".to_string()),
                    alignment_start: Some(Pos1(lr_start as u32)),
                    alignment_end: Some(Pos1((lr_start + lr_m - 1) as u32)),
                    mapping_quality: Some(60),
                    cigar: vec![
                        (lr_m as u32, CigarKind::Match),
                        (lr_sc as u32, CigarKind::SoftClip),
                    ],
                    sequence: lr_seq,
                    quality_scores: vec![b'I'; lr_qlen],
                    nm: Some(0),
                    ..SamRecord::default()
                });
            }
        }
    }

    raw_records.sort_by_key(|r| r.alignment_start.map_or(0, |p| p.0));
    for rec in &raw_records {
        if pre.preprocess_record(rec, &config) {
            let _ = parser.parse_cigar(rec);
        }
    }

    // Production pipeline order (`lib.rs:1305-1339`): extract unrebalanced pileup state first,
    // run `adjust_mnp` -> `realign_indels` -> `find_all_sv_paths` -> `adj_snv`, then finalize
    // `-u` mate-overlap strand rebalancing ONCE after all `sub_dir` subtractions finish.
    let mut var_data = parser.into_variation_data_unrebalanced();
    if config.is_long_read_preset() {
        for sc in var_data
            .soft_clips_3_end
            .values()
            .chain(var_data.soft_clips_5_end.values())
        {
            assert!(
                sc.nt.len() <= 2_048 && sc.seq.len() <= 2_048,
                "long-read Sclip exceeded MAX_LONG_READ_SCLIP_BASES (2048): nt={}, seq={}",
                sc.nt.len(),
                sc.seq.len()
            );
        }
    }
    if small_max_rl_mode {
        var_data.max_read_length = seed_max_rl; // force 0..=20 into realign_indels & find_all_sv_paths
    }
    adjust_mnp(
        &mut reference,
        "chr1",
        parser_chr_len,
        &region,
        &config,
        &mut var_data,
    );
    if config.realign == 1 {
        realign_indels(
            None,
            &mut reference,
            "chr1",
            parser_chr_len,
            &region,
            &config,
            &mut var_data,
        );
    }
    let _ = find_all_sv_paths(
        &mut var_data,
        &[],
        &mut reference,
        "chr1",
        parser_chr_len,
        &region,
        &config,
        &chr_lengths,
    );
    adj_snv(&reference, "chr1", &config, &mut var_data);
    var_data.finalize_overlap_strand_rebalance();

    let builder = ToVarsBuilder::new(&reference, &region, &chr_lengths, &config);
    let aligned = builder.build_aligned_variants(&var_data);

    for (_, vars) in aligned.iter() {
        for v in &vars.variants {
            assert_accounting_invariants(v, &config.compat, false, false);
        }
        if let Some(ref rv) = vars.ref_variant {
            assert_accounting_invariants(rv, &config.compat, true, false);
        }
    }

    if config.amplicon.is_none() {
        let mut var_cfg = config.clone();
        var_cfg.emit_intermediate = true;
        let var_rows = simple_post_process(&var_cfg, &region, &aligned, &var_data.splice);
        for v in &var_rows {
            let is_ref = v.var_type.is_empty() && v.pos_coverage == 0;
            assert_accounting_invariants(v, &var_cfg.compat, is_ref, true);
        }
        if var_cfg.compat.coordinate_sorted_vars {
            let mut prev_snv_pos = i32::MIN;
            for v in &var_rows {
                if v.description.len() == 1
                    && !v.description.starts_with(['+', '-'])
                    && v.var_type == "SNV"
                    && v.sv.is_empty()
                    && !v.null_record
                {
                    assert!(
                        v.start_pos >= prev_snv_pos,
                        "coordinate_sorted_vars SNV .var start_pos regressed: {} < {}",
                        v.start_pos,
                        prev_snv_pos
                    );
                    prev_snv_pos = v.start_pos;
                }
            }
        }

        let mut vcf_cfg = config.clone();
        vcf_cfg.emit_intermediate = false;
        let vcf_rows = simple_post_process(&vcf_cfg, &region, &aligned, &var_data.splice);
        for v in &vcf_rows {
            let is_ref = v.var_type.is_empty() && v.pos_coverage == 0;
            assert_accounting_invariants(v, &vcf_cfg.compat, is_ref, true);
        }
        if vcf_cfg.compat.coordinate_sorted_vars && !vcf_cfg.vcf_all_alleles {
            let mut prev_pos = i32::MIN;
            for v in &vcf_rows {
                assert!(
                    v.start_pos >= prev_pos,
                    "coordinate_sorted_vars VCF start_pos regressed: {} < {}",
                    v.start_pos,
                    prev_pos
                );
                prev_pos = v.start_pos;
            }
        }
    }

    // 1/8-gated end-to-end `run_with_writer` `Tiled (tile_size = Some(64)) == Untiled` check,
    // sampled from `payload.last()` so both `config.realign == 0` and `config.realign == 1` reach this oracle.
    if (payload.last().copied().unwrap_or(0) & 0x07) == 0
        && !high_coord_mode
        && eff_len <= 512
        && !config.splice
    {
        exercise_tiled_vs_untiled(&config, payload, extra_param);
    }
    if (payload.last().copied().unwrap_or(0) & 0x0f) == 1
        && !high_coord_mode
        && !config.splice
        && (config.is_long_read_preset() || config.dedup)
    {
        exercise_long_read_overhang_and_ext_feed(&config, payload, extra_param);
    }
});
