//! CIGAR parse (pileup engine) — ports CigarParser.java.

use crate::bam::SamRecord;
use crate::config::Config;
use crate::reference::Reference;
use crate::regions::Region;
use crate::types::VardictError;
use crate::variations::{
    get_variation, get_variation_maybe_mut as get_variation_maybe, Mate, SVStructures, Sclip,
    Variation, VariationData, VariationMap,
};
use noodles::sam::alignment::record::cigar::op::Kind as CigarKind;
use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;

/// Matches `MC_CLIP_CLIP` (`\d+S.*?\d+S`) without regex compilation or backtracking.
#[inline]
fn has_two_soft_clips(mc: &str) -> bool {
    let mut count = 0u8;
    let mut prev_digit = false;
    for &b in mc.as_bytes() {
        if b == b'\n' {
            count = 0;
            prev_digit = false;
        } else if b == b'S' && prev_digit {
            count += 1;
            if count >= 2 {
                return true;
            }
            prev_digit = false;
        } else {
            prev_digit = b.is_ascii_digit();
        }
    }
    false
}

/// Reference halo (`5,000 bp`) retained around each loaded FASTA interval when clipping deletion coverage spans (`AR-06`).
const REF_COV_HALO_BP: i64 = 5_000;
/// Minimum clipped deletion span (`64 bp`) deferred to the `O((R + K) log K)` coordinate-compressed sweep instead of point increments.
const LONG_DEL_COV_SWEEP_MIN_BP: i64 = 64;
/// Maximum deferred deletion coverage spans (`8,192`) buffered before an incremental `finish_ref_coverage` flush.
const MAX_PENDING_COV_SPANS: usize = 8_192;
/// Maximum in-flight pending overlapping mate entries buffered before evicting stale
/// `expected_mate_pos < cur_read_start` entries whose counterpart mate was filtered out.
const MAX_PENDING_OVERLAP_MATES: usize = crate::sv::MAX_PENDING_OVERLAP_MATES;

#[derive(Clone, Copy, Default)]
struct PosPileSlot {
    ref_pos: i32,
    anchor_pos: i32,
    anchor_len: u8,
    is_ref: bool,
    covered: bool,
    base: u8,
    is_hq_base: bool,
    is_duplex: bool,
}

/// Minimum raw CIGAR insertion length (`50 bp`) rescued from an unmatched `-u` forward-mate
/// overlap tail when `--sv=local|graph|full` is active (`PR-G`).
const OVERLAP_U_SV_INDEL_RESCUE_MIN_BP: usize = 50;

/// Maximum coordinate shift (`50 bp`) tolerated when matching a repeat-shifted reverse-mate
/// insertion against a deferred `-u` forward-mate insertion (`PR-G`).
const OVERLAP_U_SV_MATE_POS_TOL_BP: u32 = 50;

struct DeferredOverlapSvIns {
    pos: i32,
    desc: String,
    tp: i32,
    tmpq: f64,
    mq: f64,
    nm: f64,
    orient: crate::variations::ReadOrientation,
    tags: crate::variations::util::ReadLocusTags,
    platform: Option<crate::hybrid::PlatformTag>,
    mapq_u8: u8,
    needs_ref_cov: bool,
}

fn core_ins_seq_bytes(desc: &str) -> &[u8] {
    let body = desc.strip_prefix('+').unwrap_or(desc);
    body.split('&').next().unwrap_or(body).as_bytes()
}

fn is_cyclic_rotation(a: &[u8], b: &[u8]) -> bool {
    let n = a.len();
    if n == 0 || n != b.len() {
        return false;
    }
    for shift in 1..n {
        if (0..n).all(|i| a.get((i + shift) % n) == b.get(i)) {
            return true;
        }
    }
    false
}

fn deferred_sv_ins_matches_rev(d_pos: i32, d_desc: &str, r_pos: i32, r_desc: &str) -> bool {
    if r_pos == d_pos && r_desc == d_desc {
        return true;
    }
    if r_pos.abs_diff(d_pos) > OVERLAP_U_SV_MATE_POS_TOL_BP {
        return false;
    }
    let d_core = core_ins_seq_bytes(d_desc);
    let r_core = core_ins_seq_bytes(r_desc);
    if d_core.is_empty() || d_core.len() != r_core.len() {
        return false;
    }
    d_core == r_core || (d_core.len() <= 2_048 && is_cyclic_rotation(d_core, r_core))
}

struct PendingOverlapMate {
    qname: Vec<u8>,
    is_skipped_fwd: bool,
    expected_mate_pos: i32,
    fwd_min_cov_pos: Option<i32>,
    snvs: Vec<(i32, u8)>,
    descs: Vec<(i32, bool, usize, usize)>,
    desc_buf: String,
    deferred_sv_ins: Vec<DeferredOverlapSvIns>,
    /// Quality-agnostic `>= 50 bp` reverse-mate insertions used to suppress double-counting
    /// even when the reverse mate's insertion falls below `config.base_qual`.
    rev_sv_ins: Vec<(i32, String)>,
}

impl PendingOverlapMate {
    fn new() -> Self {
        Self {
            qname: Vec::new(),
            is_skipped_fwd: false,
            expected_mate_pos: 0,
            fwd_min_cov_pos: None,
            snvs: Vec::new(),
            descs: Vec::new(),
            desc_buf: String::new(),
            deferred_sv_ins: Vec::new(),
            rev_sv_ins: Vec::new(),
        }
    }

    fn clear(&mut self) {
        self.qname.clear();
        self.fwd_min_cov_pos = None;
        self.snvs.clear();
        self.descs.clear();
        self.desc_buf.clear();
        self.deferred_sv_ins.clear();
        self.rev_sv_ins.clear();
    }
}

fn build_cov_windows(reference: &Reference, region: &Region, config: &Config) -> Vec<(i32, i32)> {
    let reg_s = i64::from(region.start.0);
    let reg_e = i64::from(region.end.0);
    let has_loaded_on_chr = reference
        .loaded_regions
        .iter()
        .any(|lr| lr.chr == region.chr);
    if !has_loaded_on_chr {
        let fallback_halo = i64::from(config.max_region_len) + 65_536;
        let lo = (reg_s - fallback_halo).clamp(1, i64::from(i32::MAX)) as i32;
        let hi = (reg_e + fallback_halo).clamp(1, i64::from(i32::MAX)) as i32;
        return if lo <= hi { vec![(lo, hi)] } else { Vec::new() };
    }
    let mut raw: Vec<(i32, i32)> = Vec::with_capacity(reference.loaded_regions.len() + 1);
    let r_lo = (reg_s - REF_COV_HALO_BP).clamp(1, i64::from(i32::MAX)) as i32;
    let r_hi = (reg_e + REF_COV_HALO_BP).clamp(1, i64::from(i32::MAX)) as i32;
    if r_lo <= r_hi {
        raw.push((r_lo, r_hi));
    }
    for lr in &reference.loaded_regions {
        if lr.chr == region.chr && lr.sequence_start <= lr.sequence_end {
            let ls = (i64::from(lr.sequence_start) - REF_COV_HALO_BP).clamp(1, i64::from(i32::MAX))
                as i32;
            let le =
                (i64::from(lr.sequence_end) + REF_COV_HALO_BP).clamp(1, i64::from(i32::MAX)) as i32;
            if ls <= le {
                raw.push((ls, le));
            }
        }
    }
    raw.sort_unstable_by_key(|&(s, _)| s);
    let mut merged: Vec<(i32, i32)> = Vec::with_capacity(raw.len());
    for (s, e) in raw {
        if let Some((_, ce)) = merged.last_mut() {
            if i64::from(s) <= i64::from(*ce) + 1 {
                if e > *ce {
                    *ce = e;
                }
                continue;
            }
        }
        merged.push((s, e));
    }
    merged
}

/// Maximum number of soft-clipped bases recorded per clip into `Sclip::{nt, seq}`
/// under long-read presets (`--preset hifi|ont`), bounding per-locus pileup memory
/// on `40 kbp+` `ONT-UL` chimeric/adapter overhangs while preserving `sclip.variation` counts.
pub const MAX_LONG_READ_SCLIP_BASES: usize = 2_048;

/// Counts aligned query `'N'`/`'n'` bases across `M`/`=`/`X` CIGAR operations
/// (`SAMtags §1.5`: alignment gaps `D`/`N` and clips `S`/`H`/`P` are excluded, as are `I`
/// insertions already subtracted via `insertion_deletion_length`), early-exiting at `cap`.
#[inline]
pub(crate) fn count_aligned_query_ns(cigar: &[(u32, CigarKind)], seq: &[u8], cap: i32) -> i32 {
    if cap <= 0 || seq.is_empty() || cigar.is_empty() {
        return 0;
    }
    let mut qpos: usize = 0;
    let mut cnt: i32 = 0;
    for &(len, op) in cigar {
        let step = len as usize;
        match op {
            CigarKind::Match | CigarKind::SequenceMatch | CigarKind::SequenceMismatch => {
                let end = qpos.saturating_add(step).min(seq.len());
                let Some(slice) = seq.get(qpos..end) else {
                    break;
                };
                for &b in slice {
                    if matches!(b, b'N' | b'n') {
                        cnt = cnt.saturating_add(1);
                        if cnt >= cap {
                            return cap;
                        }
                    }
                }
                qpos = qpos.saturating_add(step);
            }
            CigarKind::Insertion | CigarKind::SoftClip => {
                qpos = qpos.saturating_add(step);
            }
            CigarKind::Deletion | CigarKind::Skip | CigarKind::HardClip | CigarKind::Pad => {}
        }
        if qpos >= seq.len() {
            break;
        }
    }
    cnt.min(cap)
}

/// Classifies a SAM/BAM record's physical read-pair orientation (`F1R2`, `F2R1`, or `Unpaired`)
/// ignoring consensus duplex tags (used as the fallback orientation when a per-base `ad`/`bd`
/// mate overhang or high-error base is demoted from `DuplexBalanced` under `Switch 42`).
#[inline]
pub(crate) fn classify_physical_read_orientation(
    record: &SamRecord,
) -> crate::variations::ReadOrientation {
    use crate::variations::ReadOrientation;

    if (record.flags & 0x4) != 0 {
        return ReadOrientation::Unpaired;
    }
    if (record.flags & 0x1) != 0
        && (record.flags & 0x8) == 0
        && crate::bam::mate_reference_is_equal(record)
    {
        let is_rev = (record.flags & 0x10) != 0;
        let is_mate_rev = (record.flags & 0x20) != 0;
        let is_first = (record.flags & 0x40) != 0;
        let is_last = (record.flags & 0x80) != 0;
        if (is_rev != is_mate_rev) && (is_first != is_last) {
            let is_fr = if record.template_length != 0 {
                if is_rev {
                    record.template_length < 0
                } else {
                    record.template_length > 0
                }
            } else {
                match (record.alignment_start, record.mate_alignment_start) {
                    (Some(p), Some(mp)) => {
                        if is_rev {
                            p.0 >= mp.0
                        } else {
                            p.0 <= mp.0
                        }
                    }
                    _ => false,
                }
            };
            if is_fr {
                return if (is_first && !is_rev) || (is_last && is_rev) {
                    ReadOrientation::F1R2
                } else {
                    ReadOrientation::F2R1
                };
            }
        }
    }
    ReadOrientation::Unpaired
}

/// Classifies a SAM/BAM record's fragment orientation (`F1R2`, `F2R1`, `DuplexBalanced`, or
/// `Unpaired`) for read-wide `SA:Z` / discordant SV accounting and `Switch 42` duplex rescue.
#[inline]
pub(crate) fn classify_read_orientation(
    record: &SamRecord,
    config: &Config,
) -> crate::variations::ReadOrientation {
    use crate::variations::ReadOrientation;

    if (record.flags & 0x4) != 0 {
        return ReadOrientation::Unpaired;
    }
    if config.compat.consensus_bam_compat {
        let is_read_duplex = if record.consensus_bases.has_ab_depths() {
            let seq_len = record.sequence.len();
            (0..seq_len).any(|q| record.consensus_bases.is_base_duplex_confirmed(q, seq_len))
        } else {
            record.duplex_both_strands
        };
        if is_read_duplex {
            return ReadOrientation::DuplexBalanced;
        }
    }
    classify_physical_read_orientation(record)
}

/// Classifies a query span `[q_start ..= q_end_incl]` (`0`-based into `query_seq`, shifted by
/// `lead_drained` if `CigarModifier` drained leading 5' chimeric bases) under `Switch 42`:
/// - When per-base `ad`/`bd` arrays are present on `record`, promotes to `DuplexBalanced`
///   **strictly iff every base in `[q_start ..= q_end_incl]` satisfies `ad >= 1 && bd >= 1`
///   (`&& ac == bc` non-`N` when both `ac` and `bc` are present) AND `ae/ad <= 0.05 && be/bd <= 0.05`**,
///   demoting single-strand `ad == 0 || bd == 0` mate overhangs or noisy bases to `phys_orient`
///   even if read-level `aD >= 1 && bD >= 1`.
/// - Falls back to read-level `record.duplex_both_strands` (`aD >= 1 && bD >= 1` or `XV >= 1 && XW >= 1`)
///   **only** when per-base `ad`/`bd` arrays are absent on `record`.
#[inline]
pub(crate) fn classify_span_orientation(
    record: &SamRecord,
    config: &Config,
    phys_orient: crate::variations::ReadOrientation,
    lead_drained: usize,
    q_start: usize,
    q_end_incl: usize,
) -> crate::variations::ReadOrientation {
    if (record.flags & 0x4) != 0 || !config.compat.consensus_bam_compat {
        return phys_orient;
    }
    let is_duplex = if record.consensus_bases.has_ab_depths() {
        record.consensus_bases.is_span_duplex_confirmed(
            q_start.saturating_add(lead_drained),
            q_end_incl.saturating_add(lead_drained),
            record.sequence.len(),
        )
    } else {
        record.duplex_both_strands
    };
    if is_duplex {
        crate::variations::ReadOrientation::DuplexBalanced
    } else {
        phys_orient
    }
}

/// Borrowed or mutable [`Reference`] handle held by [`CigarParser`] without self-referential
/// slice borrows, enabling on-demand quantized overhang FASTA fetching when mutable.
#[derive(Debug)]
pub enum ReferenceSlot<'a> {
    Shared(&'a Reference),
    Mutable(&'a mut Reference),
}

impl std::ops::Deref for ReferenceSlot<'_> {
    type Target = Reference;

    #[inline]
    fn deref(&self) -> &Reference {
        match self {
            Self::Shared(r) => r,
            Self::Mutable(r) => r,
        }
    }
}

impl ReferenceSlot<'_> {
    #[inline]
    pub(crate) fn as_mut(&mut self) -> Option<&mut Reference> {
        match self {
            Self::Shared(_) => None,
            Self::Mutable(r) => Some(r),
        }
    }
}

/// CigarParser stores the running state for parsing CIGAR strings and building pileups.
/// Ports `modules/CigarParser.java`.
pub struct CigarParser<'a> {
    pub reference: ReferenceSlot<'a>,
    pub region: &'a Region,
    pub config: &'a Config,
    pub svflag: bool,
    pub(crate) primary_ref_idx: Option<usize>,
    pub(crate) primary_shared_seq: Option<std::sync::Arc<[u8]>>,
    pub(crate) primary_ref_start: u32,
    pub(crate) primary_ref_len: u32,
    pub(crate) chr_len: u32,
    pub(crate) cov_lo: u32,
    pub(crate) cov_hi: u32,
    pub(crate) cov_windows: Vec<(i32, i32)>,
    pub(crate) pending_cov_spans: Vec<(i32, i32)>,

    pub non_insertion_variants: crate::javamap::JavaHashMap<i32, VariationMap>,
    pub insertion_variants: crate::javamap::JavaHashMap<i32, VariationMap>,
    // Iteration-order audit (W5.3, 2026-08-23): the String-keyed inner HashMaps
    // below never leak order into output or realignment decisions.
    // position_to_insertion_count/position_to_deletion_count/mnp are consumed
    // ONLY via fill_and_sort_tmp, whose (count,pos,desc) comparator is a total
    // order; splice_count DOES reach stdout (lib.rs -x print) but its VarDictJava
    // counterpart is also a HashMap iterated unordered (CigarParser.java:65,
    // :102-106), so record-set parity is unaffected. All four are `new HashMap<>()`
    // in CigarParser.java:62-65. SVStructures svffus/svrfus (variations/mod.rs)
    // use IndexMap + java_hashmap_key_order because is_best_sv_used (sv.rs)
    // tie-breaks across mate contigs in Java HashMap<String, List<Sclip>> order.
    pub position_to_insertion_count: BTreeMap<i32, rustc_hash::FxHashMap<String, i32>>,
    pub position_to_deletion_count: BTreeMap<i32, rustc_hash::FxHashMap<String, i32>>,
    pub sv_structures: SVStructures,
    pub ref_coverage: rustc_hash::FxHashMap<i32, i32>,
    pub soft_clips_5_end: BTreeMap<i32, Sclip>,
    pub soft_clips_3_end: BTreeMap<i32, Sclip>,
    pub max_read_length: i32,
    pub splice: rustc_hash::FxHashSet<String>,
    pub mnp: BTreeMap<i32, rustc_hash::FxHashMap<String, i32>>,
    pub mnp_obs: crate::variations::MnpObsTable,
    pub mnp_obs_total_buckets: usize,
    pub has_paired_reads: bool,
    pub splice_count: rustc_hash::FxHashMap<String, [i32; 1]>,
    pub discordant_count: i32,
    pub total_reads: i32,
    pub duplicate_reads: i32,
    live_read_counts: Option<(u64, u64)>,
    /// Parent BED/region 1-based start/end on split sub-tiles (`None` on untiled runs).
    ///
    /// Set to `Some(orig_start)` / `Some(orig_end)` when `region` is a split sub-tile, enabling
    /// cross-seam MNV growth, `nmoff` parity, and in-tile `ref_coverage` continuity across seams.
    pub split_parent_start: Option<crate::types::Pos1>,
    pub split_parent_end: Option<crate::types::Pos1>,
    /// Per-read scratch buffers reused across [`CigarParser::parse_cigar`]
    /// calls (zero per-read allocation after warmup). Never read across
    /// calls: refilled from each record before use.
    pub scratch_seq: Vec<u8>,
    pub scratch_qual: Vec<u8>,
    pub scratch_cigar_str: String,
    pub scratch_elements: Vec<(u32, CigarKind)>,
    /// Per-CIGAR-Match-block string scratch, reused across reads via
    /// per-read take/put-back (same pattern as the sequence buffers).
    pub scratch_s: String,
    pub scratch_ss: String,
    /// Splice-junction key buffer (F3 churn fix).
    pub scratch_splice_key: String,
    /// F4 scratch: per-indel-occurrence desc/quality buffers, take/put-back
    /// per process_insertion/process_deletion call (methods never nest, so
    /// one set suffices).
    pub scratch_f4_desc: String,
    pub scratch_f4_qual: Vec<u8>,
    pub scratch_f4_seg1: String,
    pub scratch_f4_seg2: Vec<u8>,
    /// Molecule-keyed `(lo_pos, hi_pos, qname_hash) -> Vec<PendingOverlapMate>` in-flight
    /// overlapping mates under `-u` + `mate_overlap_both_strands`, plus recycled buffer pool
    /// and amortized `O(1)` stale-eviction watermarks.
    pending_overlap_mates: rustc_hash::FxHashMap<(i32, i32, u64), Vec<PendingOverlapMate>>,
    pending_overlap_count: usize,
    min_pending_expected_mate_pos: i32,
    max_pending_expected_mate_pos: i32,
    evict_watermark: usize,
    overlap_mate_pool: Vec<PendingOverlapMate>,
    /// Per-read scratch for single-base mate-overlap observations `(pos, base_byte, delta)`.
    scratch_overlap_snv: Vec<(i32, u8, i8)>,
    scratch_clean_snv: Vec<(i32, u8)>,
    /// Per-read scratch `(pos, is_insertion, lo, hi)` slices into `scratch_overlap_desc_buf`.
    scratch_overlap_desc: Vec<(i32, bool, usize, usize)>,
    scratch_overlap_desc_buf: String,
    scratch_deferred_sv_ins: Vec<DeferredOverlapSvIns>,
    scratch_rev_sv_ins: Vec<(i32, String)>,
    seam_lo: u32,
    seam_hi: u32,
    seam_loaded_len: usize,
    scratch_seam_ref: Vec<u8>,
    /// Per-read un-anchored `CigarKind::Skip` (`N`) junction `read_pos_exc` offsets where
    /// `min(cum_mi_before_N, rlen1 - cum_mi_before_N) <= 10` under
    /// `CompatProfile::spliced_overhang_and_homopolymer_filter` (`Switch 46`).
    scratch_unanchored_n: Vec<i32>,
    /// Per-tile `(qname_hash, svtype, bp_bucket)` membership filter (`<= 4,096` entries;
    /// never iterated into output) and clustered intra-contig `SA:Z` SV candidates (`Task 2.2`).
    sa_seen_votes: crate::sv::SaVoteFilterSet,
    sa_candidates: Vec<crate::sv::SaSvCandidate>,
    sa_cap_drops: u64,
    /// Current read's `HP:i` haplotype (`1`, `2`, or `0` when absent/inactive; `Task 2.3`).
    cur_read_hp: u8,
    /// Current read's `PS:i` phase set (`> 0`, or `0` when absent/inactive; `Task 2.3`).
    cur_read_ps: u32,
    /// Per-tile reusable cis-CpG index (`Some` only when `config.methylation == true`; `Task 2.3`).
    cur_read_cpgs: Option<Box<crate::methylation::ReadCisCpGIndex>>,
    /// Current read's resolved sequencing platform (`Some` strictly when `config.hybrid_active()`).
    cur_read_platform: Option<crate::hybrid::PlatformTag>,
    /// Current read's MAPQ (`0..=255`) for [`HybridPileupTable`] accumulation.
    cur_read_mapq: u8,
    /// Sidecar per-platform pileup accumulator (`Some` strictly when `config.hybrid_active()`).
    pub(crate) hybrid_pileup: Option<Box<crate::hybrid::HybridPileupTable>>,
}

/// Zero-alloc single-base allele key for per-base variation lookups.
/// Returns a `&'static str` for ACGTN (either case — the overwhelmingly common
/// reference bytes); exotic bytes fall back to the caller-provided buffer.
/// Identical keys to `(base as char).to_string()`, without the per-base heap
/// allocation that dominates soft-clip walk-backs on deep data.
#[inline]
fn allele_key<'a>(base: u8, buf: &'a mut [u8; 4]) -> &'a str {
    match base {
        b'A' => "A",
        b'C' => "C",
        b'G' => "G",
        b'T' => "T",
        b'N' => "N",
        b'n' => "n",
        b'a' => "a",
        b'c' => "c",
        b'g' => "g",
        b't' => "t",
        _ => (base as char).encode_utf8(buf),
    }
}

#[inline]
fn sanitize_ascii_base(b: u8) -> u8 {
    if b <= 0x20 || b >= 0x7F || matches!(b, b';' | b',') {
        b'N'
    } else {
        b
    }
}

#[inline]
fn push_ascii_base(dst: &mut String, b: u8) {
    dst.push(sanitize_ascii_base(b) as char);
}

#[inline]
fn push_ascii_slice(dst: &mut String, bytes: &[u8]) {
    dst.reserve(bytes.len());
    for &b in bytes {
        push_ascii_base(dst, b);
    }
}

#[inline]
fn prepend_adjacent_deletion_into(buf_s: &mut String, next_del_len: u32) {
    if let Some(idx) = buf_s.find('&') {
        buf_s.remove(idx);
    }
    let mut prefix = crate::types::StackBuf::<24>::new();
    let _ = write!(prefix, "-{}&", next_del_len);
    buf_s.insert_str(0, prefix.as_str());
}

#[inline]
fn graft_adjacent_insertion_into(
    buf_s: &mut String,
    next_len: usize,
    query_seq: &[u8],
    read_pos_inc: usize,
) {
    let amp_idx = buf_s.find('&');
    let clean_len = buf_s.len() - usize::from(amp_idx.is_some());
    let sub_opt = read_pos_inc
        .checked_add(1)
        .and_then(|s| s.checked_add(next_len).and_then(|e| query_seq.get(s..e)));
    let sub_len = sub_opt.map_or(0, <[u8]>::len);
    let Some(total_len) = clean_len.checked_add(sub_len) else {
        return;
    };
    if next_len > total_len {
        return;
    }
    if next_len < clean_len {
        let orig_boundary = match amp_idx {
            Some(idx) if next_len >= idx => next_len + 1,
            _ => next_len,
        };
        if !buf_s.is_char_boundary(orig_boundary) {
            return;
        }
    }
    buf_s.reserve(sub_len.saturating_add(2));
    if let Some(idx) = amp_idx {
        buf_s.remove(idx);
    }
    if let Some(sub) = sub_opt {
        push_ascii_slice(buf_s, sub);
    }
    if buf_s.is_char_boundary(next_len) {
        buf_s.insert(next_len, '&');
        buf_s.insert(0, '+');
    }
}

/// Static single-base `&str` lookup matching [`push_ascii_base`] + `N`/`n` filtering:
/// printable non-delimiter ASCII `0x21..=0x7E` (excluding `,`, `;`, and `n`) map to their
/// 1-byte `&str` (preserving `=`, IUPAC codes, `*`, `-`, and case), while `<= 0x20`,
/// `>= 0x7F`, `,`, `;`, `N`, and `n` map to `"N"`.
const SINGLE_BASE_STR: [&str; 256] = [
    "N", "N", "N", "N", "N", "N", "N", "N", "N", "N", "N", "N", "N", "N", "N", "N", "N", "N", "N",
    "N", "N", "N", "N", "N", "N", "N", "N", "N", "N", "N", "N", "N", "N", "!", "\"", "#", "$", "%",
    "&", "'", "(", ")", "*", "+", "N", "-", ".", "/", "0", "1", "2", "3", "4", "5", "6", "7", "8",
    "9", ":", "N", "<", "=", ">", "?", "@", "A", "B", "C", "D", "E", "F", "G", "H", "I", "J", "K",
    "L", "M", "N", "O", "P", "Q", "R", "S", "T", "U", "V", "W", "X", "Y", "Z", "[", "\\", "]", "^",
    "_", "`", "a", "b", "c", "d", "e", "f", "g", "h", "i", "j", "k", "l", "m", "N", "o", "p", "q",
    "r", "s", "t", "u", "v", "w", "x", "y", "z", "{", "|", "}", "~", "N", "N", "N", "N", "N", "N",
    "N", "N", "N", "N", "N", "N", "N", "N", "N", "N", "N", "N", "N", "N", "N", "N", "N", "N", "N",
    "N", "N", "N", "N", "N", "N", "N", "N", "N", "N", "N", "N", "N", "N", "N", "N", "N", "N", "N",
    "N", "N", "N", "N", "N", "N", "N", "N", "N", "N", "N", "N", "N", "N", "N", "N", "N", "N", "N",
    "N", "N", "N", "N", "N", "N", "N", "N", "N", "N", "N", "N", "N", "N", "N", "N", "N", "N", "N",
    "N", "N", "N", "N", "N", "N", "N", "N", "N", "N", "N", "N", "N", "N", "N", "N", "N", "N", "N",
    "N", "N", "N", "N", "N", "N", "N", "N", "N", "N", "N", "N", "N", "N", "N", "N", "N", "N", "N",
    "N", "N", "N", "N", "N", "N", "N", "N", "N",
];

/// Phred quality at `idx`, defaulting missing/truncated QUAL (`*`) to 0.
/// Ports Java leniency: `getBaseQualityString` may yield `*`/short string where
/// `charAt(i)-33` would throw; Rust must not crash (AGENTS §11) — fail the
/// `base_qual` filter instead. `shortcut: O(1) bounds check, no upgrade needed`.
#[inline]
fn qual_phred<Q: AsRef<[u8]>>(query_qual: &Q, idx: usize) -> f64 {
    query_qual
        .as_ref()
        .get(idx)
        .copied()
        .unwrap_or(33)
        .saturating_sub(33) as f64
}

#[inline]
fn hash_qname(qname: &[u8]) -> u64 {
    use std::hash::{BuildHasher, Hasher};
    let mut hasher = rustc_hash::FxBuildHasher.build_hasher();
    hasher.write(qname);
    hasher.finish()
}

/// Records an agreed overlapping FR mate-pair observation under `-u`
/// (`CompatProfile::mate_overlap_both_strands`, `Clinical-Genomics/BALSAMIC#1396`,
/// `AstraZeneca-NGS/VarDictJava#239`). The `rev -> fwd` transfer runs once after
/// pileup and realignment subtractions finish via [`VariationData::finalize_overlap_strand_rebalance`],
/// preventing mid-stream `0.saturating_sub(1)` underflows on 3'-shifted insertions.
#[inline]
fn rebalance_agreed_overlap_strand(var: &mut Variation) {
    if var.rev > 0 {
        var.overlap_agreed_pairs = var.overlap_agreed_pairs.saturating_add(1);
    }
}

#[inline]
fn clamp_tp_unanchored_splice(mut tp: i32, rpe: i32, unanchored_n: &[i32]) -> i32 {
    if unanchored_n.is_empty() {
        return tp;
    }
    for &j in unanchored_n {
        let dist = if rpe < j {
            j.saturating_sub(rpe)
        } else {
            rpe.saturating_sub(j).saturating_add(1)
        };
        tp = tp.min(dist);
    }
    tp
}

impl<'a> CigarParser<'a> {
    /// Create a new CigarParser borrowing a shared [`Reference`].
    /// Ports `CigarParser.java:61-68`.
    pub fn new(
        reference: &'a Reference,
        region: &'a Region,
        config: &'a Config,
        svflag: bool,
        total_reads: i32,
        duplicate_reads: i32,
        seed_max_read_length: i32,
    ) -> Self {
        Self::with_reference_slot(
            ReferenceSlot::Shared(reference),
            region,
            config,
            svflag,
            total_reads,
            duplicate_reads,
            seed_max_read_length,
        )
    }

    /// Create a new CigarParser holding `&'a mut Reference` so long-read / `ONT-UL` alignments
    /// extending beyond a tile's preloaded halo can load quantized non-overlapping `>= 64 KiB`
    /// overhang FASTA intervals on demand.
    pub fn new_mut(
        reference: &'a mut Reference,
        region: &'a Region,
        config: &'a Config,
        svflag: bool,
        total_reads: i32,
        duplicate_reads: i32,
        seed_max_read_length: i32,
    ) -> Self {
        Self::with_reference_slot(
            ReferenceSlot::Mutable(reference),
            region,
            config,
            svflag,
            total_reads,
            duplicate_reads,
            seed_max_read_length,
        )
    }

    fn with_reference_slot(
        reference: ReferenceSlot<'a>,
        region: &'a Region,
        config: &'a Config,
        svflag: bool,
        total_reads: i32,
        duplicate_reads: i32,
        seed_max_read_length: i32,
    ) -> Self {
        let (primary_ref_idx, primary_ref_start, primary_ref_len) = reference
            .primary_region_index_and_bounds(&region.chr)
            .map_or((None, 1, 0), |(idx, s, len)| (Some(idx), s, len));
        let primary_shared_seq = primary_ref_idx.and_then(|idx| reference.shared_arc_for_idx(idx));
        let (cov_lo, cov_hi) = if primary_ref_len > 0 {
            (
                primary_ref_start,
                primary_ref_start.saturating_add(primary_ref_len - 1),
            )
        } else {
            (1, 0)
        };
        let cov_windows = build_cov_windows(&reference, region, config);
        Self {
            reference,
            region,
            config,
            svflag,
            primary_ref_idx,
            primary_shared_seq,
            primary_ref_start,
            primary_ref_len,
            chr_len: 0,
            cov_lo,
            cov_hi,
            cov_windows,
            pending_cov_spans: Vec::new(),
            non_insertion_variants: crate::javamap::JavaHashMap::new(),
            insertion_variants: crate::javamap::JavaHashMap::new(),
            position_to_insertion_count: BTreeMap::new(),
            position_to_deletion_count: BTreeMap::new(),
            sv_structures: SVStructures::new(),
            ref_coverage: rustc_hash::FxHashMap::default(),
            soft_clips_5_end: BTreeMap::new(),
            soft_clips_3_end: BTreeMap::new(),
            max_read_length: seed_max_read_length,
            splice: rustc_hash::FxHashSet::default(),
            mnp: BTreeMap::new(),
            mnp_obs: rustc_hash::FxHashMap::default(),
            has_paired_reads: false,
            mnp_obs_total_buckets: 0,
            splice_count: rustc_hash::FxHashMap::default(),
            discordant_count: 0,
            total_reads,
            duplicate_reads,
            live_read_counts: None,
            split_parent_start: None,
            split_parent_end: None,
            scratch_seq: Vec::new(),
            scratch_qual: Vec::new(),
            scratch_cigar_str: String::new(),
            scratch_elements: Vec::new(),
            scratch_s: String::new(),
            scratch_ss: String::new(),
            scratch_splice_key: String::new(),
            scratch_f4_desc: String::new(),
            scratch_f4_qual: Vec::new(),
            scratch_f4_seg1: String::new(),
            scratch_f4_seg2: Vec::new(),
            pending_overlap_mates: rustc_hash::FxHashMap::default(),
            pending_overlap_count: 0,
            min_pending_expected_mate_pos: i32::MAX,
            max_pending_expected_mate_pos: i32::MIN,
            evict_watermark: MAX_PENDING_OVERLAP_MATES,
            overlap_mate_pool: Vec::new(),
            scratch_overlap_snv: Vec::new(),
            scratch_clean_snv: Vec::new(),
            scratch_overlap_desc: Vec::new(),
            scratch_overlap_desc_buf: String::new(),
            scratch_deferred_sv_ins: Vec::new(),
            scratch_rev_sv_ins: Vec::new(),
            seam_lo: 1,
            seam_hi: 0,
            seam_loaded_len: 0,
            scratch_seam_ref: Vec::new(),
            scratch_unanchored_n: Vec::new(),
            sa_seen_votes: crate::sv::SaVoteFilterSet::default(),
            sa_candidates: Vec::new(),
            sa_cap_drops: 0,
            cur_read_hp: 0,
            cur_read_ps: 0,
            cur_read_platform: None,
            cur_read_mapq: 0,
            hybrid_pileup: if config.hybrid_active() {
                Some(Box::default())
            } else {
                None
            },
            cur_read_cpgs: config
                .methylation
                .then(|| Box::new(crate::methylation::ReadCisCpGIndex::empty())),
        }
    }

    #[inline]
    fn read_locus_tags(
        &self,
        pos: i32,
        record_opt: Option<&SamRecord>,
    ) -> crate::variations::util::ReadLocusTags {
        let hp = self.cur_read_hp;
        let ps = self.cur_read_ps;
        let (meth_sum, meth_cnt) = match self.cur_read_cpgs.as_deref() {
            None => (0, 0),
            Some(cpg_idx) => match cpg_idx.query_indexed(pos) {
                Some(hit) => hit,
                None => match record_opt {
                    Some(rec) => {
                        cpg_idx.query_cis_window(pos, rec, &self.reference, &self.region.chr)
                    }
                    None => (0, 0),
                },
            },
        };
        crate::variations::util::ReadLocusTags {
            hp,
            ps,
            meth_sum,
            meth_cnt,
        }
    }

    /// Extract accumulated intra-contig `SA:Z` SV candidates and per-tile deduplication set.
    #[inline]
    pub(crate) fn take_sa_state(
        &mut self,
    ) -> (Vec<crate::sv::SaSvCandidate>, crate::sv::SaVoteFilterSet) {
        (
            std::mem::take(&mut self.sa_candidates),
            std::mem::take(&mut self.sa_seen_votes),
        )
    }

    #[inline]
    pub(crate) fn take_sa_cap_drops(&mut self) -> u64 {
        std::mem::take(&mut self.sa_cap_drops)
    }

    /// Pre-scan a split-tile left-seam `[ts - 64 .. ts)` record (`read_end <= region.start`,
    /// before Tile `ts`'s `CigarParser` pass) applying the exact same CIGAR span, `adjusted_nm`
    /// (`effective_max_mismatches` + `consensus_bam_compat`), and `minmatch` gates as `parse_cigar`
    /// without mutating pileup state (`Tiled == Untiled` on `ALD`/`BIAS`/`SBF`/`QUAL`/`NM`).
    pub(crate) fn collect_pre_seam_sa_record(&mut self, record: &SamRecord) {
        if !self.config.effective_long_read_mode()
            || self.config.no_sv
            || self.svflag
            || record.sa.is_none()
            || (record.flags & 0x4) != 0
            || record.cigar.is_empty()
        {
            return;
        }
        let Some(pos1) = record.alignment_start else {
            return;
        };
        let read_start_u64 = u64::from(pos1.0);
        let mut ref_span_u64 = 0u64;
        let mut query_len_u64 = 0u64;
        let mut insertion_deletion_length = 0u32;
        for &(len, op) in &record.cigar {
            let len_u64 = u64::from(len);
            match op {
                CigarKind::Match | CigarKind::SequenceMatch | CigarKind::SequenceMismatch => {
                    ref_span_u64 = ref_span_u64.saturating_add(len_u64);
                    query_len_u64 = query_len_u64.saturating_add(len_u64);
                }
                CigarKind::Deletion => {
                    ref_span_u64 = ref_span_u64.saturating_add(len_u64);
                    insertion_deletion_length = insertion_deletion_length.saturating_add(len);
                }
                CigarKind::Skip => {
                    ref_span_u64 = ref_span_u64.saturating_add(len_u64);
                }
                CigarKind::Insertion => {
                    query_len_u64 = query_len_u64.saturating_add(len_u64);
                    insertion_deletion_length = insertion_deletion_length.saturating_add(len);
                }
                CigarKind::SoftClip => {
                    query_len_u64 = query_len_u64.saturating_add(len_u64);
                }
                CigarKind::HardClip | CigarKind::Pad => {}
            }
        }
        if ref_span_u64 > i32::MAX as u64
            || read_start_u64
                .saturating_sub(1)
                .saturating_add(ref_span_u64)
                > i32::MAX as u64
            || query_len_u64 > record.sequence.len() as u64
        {
            return;
        }
        let read_start = i32::try_from(pos1.0).unwrap_or(i32::MAX);
        let read_end = read_start.saturating_add(i32::try_from(ref_span_u64).unwrap_or(i32::MAX));
        let region_start = i32::try_from(self.region.start.0).unwrap_or(i32::MAX);
        // Only pre-collect reads ending strictly before `region_start`; overlapping reads (`read_end > region_start`)
        // are visited in coordinate order by the tile's main `feed`.
        if read_end > region_start {
            return;
        }
        let exempt_consensus_n = self
            .config
            .exempt_consensus_n(record.consensus_depth.is_some());
        let mut adjusted_nm = record.nm.map_or(0, |n| {
            n.saturating_sub(i32::try_from(insertion_deletion_length).unwrap_or(i32::MAX))
        });
        if exempt_consensus_n && adjusted_nm > 0 {
            let n_cnt = count_aligned_query_ns(&record.cigar, &record.sequence, adjusted_nm);
            adjusted_nm = adjusted_nm.saturating_sub(n_cnt).max(0);
        }
        if record.nm.is_some() {
            let eff_max_mm = self.config.effective_max_mismatches_for_platform(
                u32::try_from(ref_span_u64).unwrap_or(u32::MAX),
                record.platform,
            );
            if adjusted_nm > i32::try_from(eff_max_mm).unwrap_or(i32::MAX) {
                return;
            }
        }
        let include_eqx = self.config.compat.eqx_cigar_read_length;
        let read_len_match_ins = get_match_insertion_length_compat(&record.cigar, include_eqx);
        if self.config.minmatch != 0 && read_len_match_ins < self.config.minmatch {
            return;
        }
        let sa_orient = classify_read_orientation(record, self.config);
        crate::sv::collect_sa_split_candidates_with_caps(
            record,
            &self.region.chr,
            sa_orient,
            adjusted_nm,
            &mut self.sa_seen_votes,
            &mut self.sa_candidates,
            self.config,
            // Pre-seam left-halo reads are owned by the preceding tile, which already
            // accounts for any SA:Z cap drops during its main pass; avoid double-counting.
            None,
        );
    }

    /// Supplies a known 1-based contig length to avoid `.fai` lookup on overhang checks.
    #[inline]
    pub fn set_chr_len(&mut self, chr_len: u32) {
        self.chr_len = chr_len;
    }

    /// Record live `(total_reads, duplicate_reads)` `u64` counts from `RecordPreprocessor`
    /// for `COMPAT_OFF` `DUPRATE` computation.
    #[inline]
    pub(crate) fn set_live_read_counts(&mut self, total_reads: u64, duplicate_reads: u64) {
        self.live_read_counts = Some((total_reads, duplicate_reads));
    }

    /// Clear in-flight overlapping mate-pair tracking between distinct BAM streams so
    /// identical `QNAME`s or mate coordinates from an earlier BAM cannot pair with or
    /// poison eviction watermarks in a subsequent BAM.
    pub(crate) fn reset_for_next_bam(&mut self) {
        let mut drained: Vec<DeferredOverlapSvIns> = Vec::new();
        if !self.pending_overlap_mates.is_empty() {
            let pool = &mut self.overlap_mate_pool;
            for (_, bucket) in self.pending_overlap_mates.drain() {
                for mut mate in bucket {
                    if !mate.deferred_sv_ins.is_empty() {
                        drained.append(&mut mate.deferred_sv_ins);
                    }
                    if pool.len() < MAX_PENDING_OVERLAP_MATES {
                        mate.clear();
                        pool.push(mate);
                    }
                }
            }
        }
        self.pending_overlap_count = 0;
        self.min_pending_expected_mate_pos = i32::MAX;
        self.max_pending_expected_mate_pos = i32::MIN;
        self.evict_watermark = MAX_PENDING_OVERLAP_MATES;
        self.flush_deferred_overlap_sv_ins_sorted(drained, true);
    }

    #[inline]
    fn get_ref_base(&self, pos: u32) -> Option<u8> {
        if let Some(offset) = pos.checked_sub(self.primary_ref_start) {
            if offset < self.primary_ref_len {
                if let Some(ref seq) = self.primary_shared_seq {
                    if let Some(&b) = seq.get(offset as usize) {
                        return Some(b);
                    }
                } else if let Some(idx) = self.primary_ref_idx {
                    if let Some(&b) = self
                        .reference
                        .slice_for_idx(idx, &self.region.chr, self.primary_ref_len)
                        .get(offset as usize)
                    {
                        return Some(b);
                    }
                }
            }
        }
        self.reference.get_base(&self.region.chr, pos)
    }

    #[inline]
    fn ref_mismatch_not_n(&self, pos: u32, query_base: Option<u8>) -> bool {
        match (self.get_ref_base(pos), query_base) {
            (Some(ref_base), Some(qb)) => ref_base != qb && ref_base != b'N' && ref_base != b'n',
            _ => false,
        }
    }

    /// Parse a single read record and update the pileup counts.
    /// Ports `CigarParser.java:216-310,332-621`.
    pub fn parse_cigar(&mut self, record: &SamRecord) -> Result<(), VardictError> {
        // Guard direct library callers bypassing `RecordPreprocessor` (`AGENTS.md §9`):
        // reject coordinates, CIGAR reference spans, or reference end positions > `i32::MAX`,
        // and reject records whose query-consuming CIGAR length exceeds `record.sequence.len()`.
        if record
            .alignment_start
            .is_some_and(|p| p.0 > i32::MAX as u32)
            || record
                .mate_alignment_start
                .is_some_and(|p| p.0 > i32::MAX as u32)
        {
            return Ok(());
        }
        let read_start_u64 = record.alignment_start.map_or(0u64, |p| u64::from(p.0));
        let mut ref_span_u64 = 0u64;
        let mut query_len_u64 = 0u64;
        let mut insertion_deletion_length = 0u32;
        for &(len, op) in &record.cigar {
            let len_u64 = u64::from(len);
            match op {
                CigarKind::Match | CigarKind::SequenceMatch | CigarKind::SequenceMismatch => {
                    ref_span_u64 = ref_span_u64.saturating_add(len_u64);
                    query_len_u64 = query_len_u64.saturating_add(len_u64);
                }
                CigarKind::Deletion => {
                    ref_span_u64 = ref_span_u64.saturating_add(len_u64);
                    insertion_deletion_length = insertion_deletion_length.saturating_add(len);
                }
                CigarKind::Skip => {
                    ref_span_u64 = ref_span_u64.saturating_add(len_u64);
                }
                CigarKind::Insertion => {
                    query_len_u64 = query_len_u64.saturating_add(len_u64);
                    insertion_deletion_length = insertion_deletion_length.saturating_add(len);
                }
                CigarKind::SoftClip => {
                    query_len_u64 = query_len_u64.saturating_add(len_u64);
                }
                CigarKind::HardClip | CigarKind::Pad => {}
            }
        }
        if ref_span_u64 > i32::MAX as u64
            || read_start_u64
                .saturating_sub(1)
                .saturating_add(ref_span_u64)
                > i32::MAX as u64
            || query_len_u64 > record.sequence.len() as u64
        {
            return Ok(());
        }

        // Drop reads that do not overlap the target region
        let read_start = record
            .alignment_start
            .map_or(0, |p| i32::try_from(p.0).unwrap_or(i32::MAX));
        let read_end = read_start.saturating_add(i32::try_from(ref_span_u64).unwrap_or(i32::MAX));
        let region_start = i32::try_from(self.region.start.0).unwrap_or(i32::MAX);
        let region_end = i32::try_from(self.region.end.0).unwrap_or(i32::MAX);
        if read_start > region_end || read_end <= region_start {
            return Ok(());
        }
        if (record.flags & 0x1) != 0 {
            self.has_paired_reads = true;
        }

        let direction = (record.flags & 0x10) != 0;
        let exempt_consensus_n = self
            .config
            .exempt_consensus_n(record.consensus_depth.is_some());
        let mut adjusted_nm = record.nm.map_or(0, |n| {
            n.saturating_sub(i32::try_from(insertion_deletion_length).unwrap_or(i32::MAX))
        });
        if exempt_consensus_n && adjusted_nm > 0 {
            let n_cnt = count_aligned_query_ns(&record.cigar, &record.sequence, adjusted_nm);
            adjusted_nm = adjusted_nm.saturating_sub(n_cnt).max(0);
        }

        // T045 mismatch gate: drop read if NM - (I + D) > max_mismatches (CigarParser.java:244-251)
        if record.nm.is_some() {
            let eff_max_mm = self.config.effective_max_mismatches_for_platform(
                u32::try_from(ref_span_u64).unwrap_or(u32::MAX),
                record.platform,
            );
            if adjusted_nm > i32::try_from(eff_max_mm).unwrap_or(i32::MAX) {
                return Ok(()); // Drop read
            }
        } else if record.cigar.is_empty() || (record.flags & 0x4) != 0 {
            return Ok(());
        }
        if record.cigar.is_empty() {
            return Ok(());
        }

        let mut start_pos = read_start;
        // Amplicon read filter (Java parseCigarWithAmpCase, CigarParser.java:255-258):
        // skip reads that don't map to the amplicon. Runs before scratch
        // fill so dropped reads allocate nothing (cigar_elements still
        // equals record.cigar here — nothing has mutated it yet).
        if let Some(ref amp_param) = self.config.amplicon {
            let (distance_to_amplicon, overlap_fraction) = parse_amp_param(amp_param);
            let is_mate_ref_name_equal =
                record.reference_name.as_deref() == record.mate_reference_name.as_deref();
            if parse_cigar_with_amp_case_ext(
                &record.cigar,
                record,
                is_mate_ref_name_equal,
                self.region,
                distance_to_amplicon,
                overlap_fraction,
                self.config.compat.eqx_cigar_read_length,
                self.config.amplicon_single_primer,
            ) {
                return Ok(());
            }
        }

        if !self.svflag && self.ref_coverage.capacity() == 0 {
            let span_cap = (self
                .region
                .end
                .0
                .saturating_sub(self.region.start.0)
                .saturating_add(1) as usize)
                .min(4_096);
            self.ref_coverage.reserve(span_cap);
            self.non_insertion_variants.reserve_nodes(span_cap);
        }

        // Zero-copy read fast path: borrow `&record.sequence` and `&record.quality_scores`
        // directly unless `CigarModifier` fallback actually runs and materializes buffers.
        self.scratch_elements.clear();
        self.scratch_elements.extend_from_slice(&record.cigar);
        let mut cigar_elements = std::mem::take(&mut self.scratch_elements);
        if self.config.compat.eqx_cigar_read_length {
            coalesce_eqx_into_match(&mut cigar_elements);
        }
        if self.config.compat.cigar_strip_outer_hard_clips {
            strip_outer_positive_hard_clips_and_pads(&mut cigar_elements);
        }
        let mut modified_bufs: Option<(Vec<u8>, Vec<u8>)> = None;
        let mut lead_drained: usize = 0;

        // Ensure long-read / ONT-UL alignments extending beyond the preloaded tile halo
        // have quantized non-overlapping `>= 64 KiB` overhang FASTA intervals loaded.
        let lead_clip_u32 = cigar_elements
            .iter()
            .find(|&&(_, k)| !matches!(k, CigarKind::HardClip | CigarKind::Pad))
            .map_or(0u32, |&(l, k)| {
                if matches!(k, CigarKind::SoftClip | CigarKind::Insertion) {
                    l
                } else {
                    0
                }
            });
        let trail_clip_u32 = cigar_elements
            .iter()
            .rev()
            .find(|&&(_, k)| !matches!(k, CigarKind::HardClip | CigarKind::Pad))
            .map_or(0u32, |&(l, k)| {
                if matches!(k, CigarKind::SoftClip | CigarKind::Insertion) {
                    l
                } else {
                    0
                }
            });
        let need_lo = u32::try_from(read_start.max(1))
            .unwrap_or(1)
            .saturating_sub(lead_clip_u32)
            .saturating_sub(16)
            .max(1);
        let align_last =
            u32::try_from(read_end.saturating_sub(1).max(read_start).max(1)).unwrap_or(u32::MAX);
        let mut need_hi = align_last.saturating_add(trail_clip_u32);
        if self.config.realign == 1 {
            let seq_span_hi = u32::try_from(read_start.max(1))
                .unwrap_or(1)
                .saturating_add(u32::try_from(record.sequence.len()).unwrap_or(u32::MAX));
            need_hi = need_hi.max(seq_span_hi);
        }
        need_hi = need_hi.saturating_add(16);
        let eff_need_lo = if self.chr_len > 0 {
            need_lo.min(self.chr_len)
        } else {
            need_lo
        };
        let eff_need_hi = if self.chr_len > 0 {
            need_hi.max(eff_need_lo).min(self.chr_len)
        } else {
            need_hi.max(eff_need_lo)
        };
        let covered_by_cached = (self.primary_ref_idx.is_some()
            && eff_need_lo >= self.primary_ref_start
            && eff_need_hi < self.primary_ref_start.saturating_add(self.primary_ref_len))
            || (self.cov_lo <= self.cov_hi
                && eff_need_lo >= self.cov_lo
                && eff_need_hi <= self.cov_hi);
        if self.config.effective_long_read_mode()
            && !covered_by_cached
            && !self.config.reference.is_empty()
        {
            if self.chr_len == 0 {
                self.chr_len =
                    crate::reference::resolve_contig_len(&self.region.chr, 0, self.config);
            }
            let loaded_new = match self.reference.as_mut() {
                Some(ref_mut) => crate::reference::ensure_overhang_reference_loaded(
                    &self.region.chr,
                    need_lo,
                    need_hi,
                    self.chr_len,
                    self.config,
                    ref_mut,
                )?,
                None => false,
            };
            if loaded_new {
                if self.primary_ref_idx.is_none() {
                    if let Some((idx, s, len)) = self
                        .reference
                        .primary_region_index_and_bounds(&self.region.chr)
                    {
                        self.primary_ref_idx = Some(idx);
                        self.primary_shared_seq = self.reference.shared_arc_for_idx(idx);
                        self.primary_ref_start = s;
                        self.primary_ref_len = len;
                    }
                }
                self.cov_windows = build_cov_windows(&self.reference, self.region, self.config);
            }
            let clamped_lo = if self.chr_len > 0 {
                need_lo.min(self.chr_len)
            } else {
                need_lo
            };
            let clamped_hi = if self.chr_len > 0 {
                need_hi.max(clamped_lo).min(self.chr_len)
            } else {
                need_hi.max(clamped_lo)
            };
            if let Some((c_lo, c_hi)) = self.reference.contiguous_exposed_span_covering(
                &self.region.chr,
                clamped_lo,
                clamped_hi,
            ) {
                self.cov_lo = c_lo;
                self.cov_hi = c_hi;
            }
        }

        // T046: run CigarModifier if realignment is enabled
        // Ports CigarParser.java:257 — Java's `reference.referenceSequences` is a
        // single per-chromosome Map<Integer, Character> shared across all loaded
        // sub-regions (including secondary regions loaded by SV `partialPipeline`).
        // Select the loaded region on `self.region.chr` whose stored sequence covers
        // the read span `[start_pos, start_pos + query_seq.len()]` (or stitch across
        // non-overlapping quantized overhang chunks when straddling a seam).
        if self.config.realign == 1 {
            let qlen = i32::try_from(record.sequence.len()).unwrap_or(i32::MAX);
            let span_end = read_end.max(read_start.saturating_add(qlen));
            let ext_start = read_start
                .saturating_sub(i32::try_from(lead_clip_u32).unwrap_or(i32::MAX).max(qlen));
            let ext_end = span_end
                .saturating_add(i32::try_from(trail_clip_u32).unwrap_or(i32::MAX).max(qlen));
            let ref_borrow: &Reference = &self.reference;
            let mut seam_cache = (self.seam_lo, self.seam_hi, self.seam_loaded_len);
            let (ref_slice, ref_start) = Reference::contiguous_or_stitched_slice_cached(
                ref_borrow,
                &self.region.chr,
                read_start,
                span_end,
                ext_start,
                ext_end,
                &mut seam_cache,
                &mut self.scratch_seam_ref,
            );
            (self.seam_lo, self.seam_hi, self.seam_loaded_len) = seam_cache;

            // ports CigarModifier.java:619-791, CigarParser.java:80-95:
            // When modify_cigar returns an error (JavaThrows on malformed CIGAR with non-positive
            // operator lengths), emulate Java's catch block: log the exception and skip the read
            // cleanly without mutating start_pos, query_seq, or pileup structures, restoring all
            // parser-owned scratch buffers for the next read.
            let log_modify_err = |e: crate::types::VardictError| {
                log::warn!(
                    "There was Exception while processing record on {}. The processing will be continued from the next record. Exception: {}",
                    crate::util::SanitizedBytes(&record.name),
                    e
                );
                // ports Utils.java:261-277 and CLAUDE.md §5:
                // Count exceptions atomically. While Java terminates with exit(1) after
                // MAX_EXCEPTION_COUNT (10) continued exceptions, VarDictRust never aborts;
                // it logs a warning and continues processing valid reads.
                let count = self
                    .config
                    .exception_counter
                    .fetch_add(1, std::sync::atomic::Ordering::Relaxed)
                    + 1;
                if count > 10 {
                    log::warn!("VarDictRust encountered >10 exceptions. Java would abort here, but we continue (CLAUDE.md §5).");
                }
            };
            let run_fallback_modifier = match *cigar_elements.as_slice() {
                [(mch_u32, CigarKind::Match)] if i32::try_from(mch_u32).is_ok_and(|m| m > 0) => {
                    if let Err(e) = crate::cigar::modify::modify_single_match_in_place_ext(
                        &mut start_pos,
                        mch_u32 as i32,
                        &mut cigar_elements,
                        &record.sequence,
                        ref_slice,
                        ref_start,
                        exempt_consensus_n,
                    ) {
                        self.scratch_elements = cigar_elements;
                        log_modify_err(e);
                        return Ok(());
                    }
                    false
                }
                _ => match crate::cigar::modify::modify_pure_sm_in_place_ext(
                    &mut start_pos,
                    &mut cigar_elements,
                    &record.sequence,
                    &record.quality_scores,
                    ref_slice,
                    ref_start,
                    &self.reference.seed,
                    self.max_read_length,
                    self.config,
                    exempt_consensus_n,
                ) {
                    Ok(crate::cigar::modify::PureSmOutcome::Handled) => false,
                    Ok(crate::cigar::modify::PureSmOutcome::Fallback) => true,
                    Err(e) => {
                        self.scratch_elements = cigar_elements;
                        log_modify_err(e);
                        return Ok(());
                    }
                },
            };

            if run_fallback_modifier {
                self.scratch_seq.clear();
                self.scratch_seq.extend_from_slice(&record.sequence);
                self.scratch_qual.clear();
                self.scratch_qual.extend_from_slice(&record.quality_scores);
                let query_seq_buf = std::mem::take(&mut self.scratch_seq);
                let query_qual_buf = std::mem::take(&mut self.scratch_qual);
                let mut cigar_str = std::mem::take(&mut self.scratch_cigar_str);
                cigar_str.clear();
                crate::bam::push_cigar_string(&mut cigar_str, &cigar_elements);
                let mut modifier = crate::cigar::modify::CigarModifier::new(
                    start_pos,
                    cigar_str,
                    query_seq_buf,
                    query_qual_buf,
                    ref_slice,
                    ref_start,
                    &self.reference.seed,
                    i32::try_from(insertion_deletion_length).unwrap_or(i32::MAX),
                    self.max_read_length,
                    self.config,
                )
                .with_exempt_query_n(exempt_consensus_n);
                match modifier.modify_cigar_preserving_buffers() {
                    Ok(modified) => {
                        start_pos = modified.position;
                        if crate::cigar::parse_cigar_into(&modified.cigar, &mut cigar_elements)
                            .is_none()
                        {
                            // Unreachable in practice (modify emits normalized
                            // CIGARs), but replicate the old keep-previous shape
                            // exactly: refill from the record.
                            cigar_elements.clear();
                            cigar_elements.extend_from_slice(&record.cigar);
                            if self.config.compat.eqx_cigar_read_length {
                                coalesce_eqx_into_match(&mut cigar_elements);
                            }
                            if self.config.compat.cigar_strip_outer_hard_clips {
                                strip_outer_positive_hard_clips_and_pads(&mut cigar_elements);
                            }
                        }
                        lead_drained = modified.lead_drained;
                        modified_bufs = Some((modified.query_seq, modified.query_qual));
                        self.scratch_cigar_str = modified.cigar;
                    }
                    Err(e) => {
                        let (cigar_str, query_seq_buf, query_qual_buf) = modifier.into_buffers();
                        self.scratch_cigar_str = cigar_str;
                        self.scratch_seq = query_seq_buf;
                        self.scratch_qual = query_qual_buf;
                        self.scratch_elements = cigar_elements;
                        log_modify_err(e);
                        return Ok(());
                    }
                }
            }
        }

        // Determine discordant reads
        if !crate::bam::mate_reference_is_equal(record) {
            self.discordant_count = self.discordant_count.saturating_add(1);
        }

        // T046: Ignore reads that are softclipped at both ends and both greater than 10 bp
        // (`Patterns.java:161` `^\d\dS.*\d\dS$`, `CigarParser.java:296-299`), unless
        // bypassed on long-read presets (`--preset hifi|ont`) or rescued by Switch 54
        // (`CompatProfile::cigar_rescue_anchored_dual_sclip`, `Issue #199`).
        if should_drop_bilateral_soft_clip(self.config, &cigar_elements) {
            // F8 churn fix: put back scratch before dropping the read.
            if let Some((s, q)) = modified_bufs {
                self.scratch_seq = s;
                self.scratch_qual = q;
            }
            self.scratch_elements = cigar_elements;
            return Ok(()); // Drop read
        }

        let include_eqx = self.config.compat.eqx_cigar_read_length;
        let read_len_match_ins = get_match_insertion_length_compat(&cigar_elements, include_eqx);
        let total_len_mis = get_soft_clipped_length_compat(&cigar_elements, include_eqx);
        if self.config.minmatch != 0 && read_len_match_ins < self.config.minmatch {
            if let Some((s, q)) = modified_bufs {
                self.scratch_seq = s;
                self.scratch_qual = q;
            }
            self.scratch_elements = cigar_elements;
            return Ok(()); // Drop read shorter than minmatch (Java -M)
        }
        let read_len_match_ins_i32 = i32::try_from(read_len_match_ins).unwrap_or(i32::MAX);
        let total_length_including_soft_clipped = i32::try_from(total_len_mis).unwrap_or(i32::MAX);
        if total_length_including_soft_clipped > self.max_read_length {
            self.max_read_length = total_length_including_soft_clipped;
        }

        if self.config.effective_long_read_mode()
            && !self.config.no_sv
            && !self.svflag
            && record.sa.is_some()
            && !(self.config.hybrid_active()
                && record.platform == Some(crate::hybrid::PlatformTag::Rna))
        {
            let sa_orient = classify_read_orientation(record, self.config);
            crate::sv::collect_sa_split_candidates_with_caps(
                record,
                &self.region.chr,
                sa_orient,
                adjusted_nm,
                &mut self.sa_seen_votes,
                &mut self.sa_candidates,
                self.config,
                Some(&mut self.sa_cap_drops),
            );
        }

        // If supplementary alignment is present and flag filter is enabled, ignore it
        // Ports CigarParser.java:307-315: supplementary check runs AFTER updating maxReadLength.
        if self.config.skip_secondary_and_supplementary() && (record.flags & 0x800) != 0 {
            if let Some((s, q)) = modified_bufs {
                self.scratch_seq = s;
                self.scratch_qual = q;
            }
            self.scratch_elements = cigar_elements;
            return Ok(());
        }

        // CRISPR mode: skip reads not overlapping the cutting site region
        // Ports CigarParser.java:318, 634-646 (`skipSitesOutRegionOfInterest`).
        if let Some(cut_site) = self.config.crispr_cutting_site {
            if cut_site != 0 {
                if let Some(filter_bp) = self.config.crispr_flanking_size {
                    if filter_bp != 0 {
                        // Ports Patterns.java:152 (`ALIGNED_LENGTH_MD = "(\\d+)[MD=X]"`) + CigarParser.java:639.
                        let rlen3 = i64::from(get_aligned_length_md_eqx(&cigar_elements));
                        let cut_site = i64::from(cut_site);
                        let start_pos_64 = i64::from(start_pos);
                        let filter_bp = i64::from(filter_bp);
                        if !(cut_site - start_pos_64 > filter_bp
                            && start_pos_64 + rlen3 - cut_site > filter_bp)
                        {
                            if let Some((s, q)) = modified_bufs {
                                self.scratch_seq = s;
                                self.scratch_qual = q;
                            }
                            self.scratch_elements = cigar_elements;
                            return Ok(());
                        }
                    }
                }
            }
        }

        let (query_seq, query_qual): (&[u8], &[u8]) = match &modified_bufs {
            Some((s, q)) => (s.as_slice(), q.as_slice()),
            None => (record.sequence.as_slice(), record.quality_scores.as_slice()),
        };

        let paired = (record.flags & 0x1) != 0;
        let mate_unmapped = (record.flags & 0x8) != 0;
        let mapping_quality = record.mapping_quality.unwrap_or(0);
        let mapping_quality_i32 = i32::from(mapping_quality);
        let phys_orient = classify_physical_read_orientation(record);
        let orient = classify_read_orientation(record, self.config);
        self.cur_read_platform = record.platform;
        self.cur_read_mapq = mapping_quality;
        if self.config.effective_long_read_mode() {
            self.cur_read_hp = record.hp.unwrap_or(0);
            self.cur_read_ps = record.ps.unwrap_or(0);
        } else {
            self.cur_read_hp = 0;
            self.cur_read_ps = 0;
        }
        if let Some(ref mut cpg_idx) = self.cur_read_cpgs {
            cpg_idx.populate_from_record(
                record,
                &self.reference,
                &self.region.chr,
                region_start,
                region_end,
            );
        }
        if !(paired && mate_unmapped) {
            let is_hybrid_rna = self.config.hybrid_active()
                && record.platform == Some(crate::hybrid::PlatformTag::Rna);
            if mapping_quality > 10
                && !self.config.no_sv
                && !self.config.sv_mode.is_new_engine()
                && !is_hybrid_rna
            {
                self.prepare_sv_structures_for_analysis(
                    record,
                    query_qual,
                    adjusted_nm,
                    direction,
                    (record.flags & 0x20) == 0,
                    orient,
                    start_pos,
                    total_length_including_soft_clipped,
                    &cigar_elements,
                );
            }
        }

        // Main CIGAR parser / pileup loop
        let mut read_pos_inc: usize = 0;
        let mut read_pos_exc: usize = 0;
        let mut start = start_pos;
        let mut offset = 0;
        let mut ci = 0;

        let mate_alignment_start = record
            .mate_alignment_start
            .map_or(0, |p| i32::try_from(p.0).unwrap_or(i32::MAX));
        let paired_same_chr = (self.config.unique_mode_alignment_enabled
            || self.config.unique_mode_second_in_pair_enabled)
            && is_paired_and_same_chromosome(record);
        let overlap_u = self.config.unique_mode_alignment_enabled && !direction && paired_same_chr;
        let overlap_second = self.config.unique_mode_second_in_pair_enabled
            && (record.flags & 0x80) != 0
            && paired_same_chr;
        let overlap_second_end_i64: Option<i64> = if !overlap_second {
            None
        } else if start_pos >= mate_alignment_start {
            let ref_len = i64::from(get_reference_length(&record.cigar));
            Some(i64::from(mate_alignment_start) + ref_len - 1)
        } else {
            let alignment_end = record
                .alignment_end
                .map_or(0, |p| i32::try_from(p.0).unwrap_or(i32::MAX));
            if mate_alignment_start <= alignment_end {
                Some(i64::MAX)
            } else {
                None
            }
        };
        let has_overlap_gate = overlap_u || overlap_second_end_i64.is_some();
        let skip_overlap_second = |cur_start: i32| -> bool {
            overlap_second_end_i64.is_some_and(|max_s| {
                cur_start >= mate_alignment_start && i64::from(cur_start) <= max_s
            })
        };
        let skip_overlapping = |cur_start: i32| -> bool {
            (overlap_u && cur_start >= mate_alignment_start) || skip_overlap_second(cur_start)
        };
        let rebalance_u_enabled = self.config.unique_mode_alignment_enabled
            && self.config.compat.mate_overlap_both_strands;
        if rebalance_u_enabled
            && ((self.pending_overlap_count > self.evict_watermark
                && read_start > self.min_pending_expected_mate_pos)
                || (self.pending_overlap_count > MAX_PENDING_OVERLAP_MATES
                    && read_start > self.max_pending_expected_mate_pos))
        {
            self.evict_stale_pending_overlap_mates(read_start);
        }
        let pair_lo_pos = read_start.min(mate_alignment_start);
        let pair_hi_pos = read_start.max(mate_alignment_start);
        let qname_hash = if rebalance_u_enabled && paired_same_chr {
            hash_qname(&record.name)
        } else {
            0
        };
        let pair_key = (pair_lo_pos, pair_hi_pos, qname_hash);
        let pending_fwd_min_cov: Option<Option<i32>> = if rebalance_u_enabled
            && direction
            && paired_same_chr
            && !self.pending_overlap_mates.is_empty()
        {
            self.pending_overlap_mates
                .get(&pair_key)
                .and_then(|bucket| {
                    bucket
                        .iter()
                        .rfind(|m| m.is_skipped_fwd && m.qname == record.name)
                        .map(|m| m.fwd_min_cov_pos)
                })
        } else {
            None
        };
        let has_pending_fwd = pending_fwd_min_cov.is_some();
        let has_pending_rev = rebalance_u_enabled
            && overlap_u
            && mate_alignment_start < read_start
            && !self.pending_overlap_mates.is_empty()
            && self
                .pending_overlap_mates
                .get(&pair_key)
                .is_some_and(|bucket| {
                    bucket
                        .iter()
                        .any(|m| !m.is_skipped_fwd && m.qname == record.name)
                });
        let allow_u_rebalance = rebalance_u_enabled
            && overlap_u
            && (mate_alignment_start >= read_start || has_pending_rev);
        let track_paired_rev = rebalance_u_enabled
            && direction
            && paired_same_chr
            && (has_pending_fwd
                || (mate_alignment_start >= read_start && read_end >= mate_alignment_start));
        let mut in_u_rebalance = false;
        if allow_u_rebalance || track_paired_rev {
            self.scratch_overlap_snv.clear();
            self.scratch_clean_snv.clear();
            self.scratch_overlap_desc.clear();
            self.scratch_overlap_desc_buf.clear();
            self.scratch_deferred_sv_ins.clear();
            self.scratch_rev_sv_ins.clear();
        }

        let mut buf_s = std::mem::take(&mut self.scratch_s);
        let mut buf_ss = std::mem::take(&mut self.scratch_ss);
        let mut scratch_splice_key = std::mem::take(&mut self.scratch_splice_key);
        let track_mnp_ctx = !self.svflag
            && !self.config.splice
            && (self.config.compat.mnp_exact_right_fold
                || self.config.compat.mnp_cis_haplotype_phasing);
        let mut read_min_cov_pos: Option<i32> = if start_pos <= read_start {
            pending_fwd_min_cov.flatten()
        } else {
            None
        };
        let mut fwd_cov_at_overlap: Option<i32> = None;
        let upd_cov_min = |cur: &mut Option<i32>, p: i32| {
            *cur = Some(cur.map_or(p, |m| m.min(p)));
        };
        let mut pos_ring = [PosPileSlot::default(); crate::variations::MNP_CTX_WINDOW];
        self.scratch_unanchored_n.clear();
        if self.config.compat.spliced_overhang_and_homopolymer_filter
            && cigar_elements.iter().any(|&(_, k)| k == CigarKind::Skip)
        {
            /// Maximum exonic `Match + Insertion` anchor length (`10 bp`) on either side of a
            /// `Skip` (`N`) splice junction classified as an un-anchored splice overhang (`Switch 46`).
            const UNANCHORED_SPLICE_ANCHOR_MAX_BP: i32 = 10;
            let last_ci = cigar_elements.len().saturating_sub(1);
            let mut cum_mi: i32 = 0;
            let mut cum_rpe: i32 = 0;
            for (idx, &(elen, ek)) in cigar_elements.iter().enumerate() {
                let elen_i32 = i32::try_from(elen).unwrap_or(i32::MAX);
                match ek {
                    CigarKind::Skip => {
                        let right_mi = read_len_match_ins_i32.saturating_sub(cum_mi);
                        if cum_mi.min(right_mi) <= UNANCHORED_SPLICE_ANCHOR_MAX_BP
                            && self.scratch_unanchored_n.last() != Some(&cum_rpe)
                        {
                            self.scratch_unanchored_n.push(cum_rpe);
                        }
                    }
                    CigarKind::Match => {
                        cum_mi = cum_mi.saturating_add(elen_i32);
                        cum_rpe = cum_rpe.saturating_add(elen_i32);
                    }
                    CigarKind::SequenceMatch | CigarKind::SequenceMismatch => {
                        if include_eqx {
                            cum_mi = cum_mi.saturating_add(elen_i32);
                        }
                        cum_rpe = cum_rpe.saturating_add(elen_i32);
                    }
                    CigarKind::Insertion => {
                        cum_mi = cum_mi.saturating_add(elen_i32);
                        if idx > 0
                            && idx < last_ci
                            && !self.skip_indel_next_to_intron(&cigar_elements, idx)
                        {
                            cum_rpe = cum_rpe.saturating_add(elen_i32);
                        }
                    }
                    CigarKind::Deletion if self.skip_indel_next_to_intron(&cigar_elements, idx) => {
                        cum_rpe = cum_rpe.saturating_add(elen_i32);
                    }
                    _ => {}
                }
            }
        }

        while ci < cigar_elements.len() {
            if !rebalance_u_enabled {
                if has_overlap_gate && skip_overlapping(start) {
                    break;
                }
            } else {
                if skip_overlap_second(start) {
                    break;
                }
                if overlap_u && start >= mate_alignment_start {
                    if allow_u_rebalance {
                        if !in_u_rebalance {
                            fwd_cov_at_overlap = read_min_cov_pos;
                        }
                        in_u_rebalance = true;
                    } else {
                        break;
                    }
                }
            }
            let Some(&(cigar_element_len, raw_operator)) = cigar_elements.get(ci) else {
                break;
            };
            let operator = if (ci == 0 || ci == cigar_elements.len() - 1)
                && raw_operator == CigarKind::Insertion
            {
                CigarKind::SoftClip
            } else {
                raw_operator
            };

            match operator {
                CigarKind::Skip => {
                    read_min_cov_pos = None;
                    if track_mnp_ctx {
                        pos_ring = [PosPileSlot::default(); crate::variations::MNP_CTX_WINDOW];
                    }
                    if !in_u_rebalance {
                        // Reused key buffer + borrowed lookup: zero alloc for
                        // repeat junctions (the common case); two inserts only for
                        // a new junction. Set/count contents identical to the old
                        // clone+entry shape.
                        scratch_splice_key.clear();
                        let _ = write!(
                            scratch_splice_key,
                            "{}-{}",
                            i64::from(start) - 1,
                            i64::from(start) + i64::from(cigar_element_len) - 1
                        );
                        if let Some([cnt]) = self.splice_count.get_mut(scratch_splice_key.as_str())
                        {
                            *cnt = cnt.saturating_add(1);
                        } else {
                            self.splice.insert(scratch_splice_key.clone());
                            self.splice_count.insert(scratch_splice_key.clone(), [1]);
                        }
                    }
                    start =
                        start.saturating_add(i32::try_from(cigar_element_len).unwrap_or(i32::MAX));
                    ci += 1;
                    offset = 0;
                }
                CigarKind::SoftClip => {
                    if track_mnp_ctx {
                        pos_ring = [PosPileSlot::default(); crate::variations::MNP_CTX_WINDOW];
                    }
                    if in_u_rebalance {
                        read_pos_inc += cigar_element_len as usize;
                        offset = 0;
                        start = start_pos;
                    } else if let Some(ws) = self.process_soft_clip(
                        record,
                        query_seq,
                        query_qual,
                        &cigar_elements,
                        direction,
                        phys_orient,
                        lead_drained,
                        read_len_match_ins_i32,
                        total_length_including_soft_clipped,
                        adjusted_nm,
                        ci,
                        &mut start,
                        &mut read_pos_inc,
                        &mut read_pos_exc,
                        &mut offset,
                        start_pos,
                        track_paired_rev,
                    ) {
                        upd_cov_min(&mut read_min_cov_pos, ws);
                    }
                    ci += 1;
                }
                CigarKind::HardClip => {
                    ci += 1;
                    offset = 0;
                }
                CigarKind::Pad if self.config.compat.cigar_strip_outer_hard_clips => {
                    ci += 1;
                    offset = 0;
                    continue;
                }
                CigarKind::Insertion => {
                    if track_mnp_ctx {
                        pos_ring = [PosPileSlot::default(); crate::variations::MNP_CTX_WINDOW];
                    }
                    offset = 0;
                    ci = self.process_insertion(
                        record,
                        query_seq,
                        query_qual,
                        &cigar_elements,
                        ci,
                        direction,
                        phys_orient,
                        lead_drained,
                        read_len_match_ins_i32,
                        adjusted_nm,
                        &mut start,
                        &mut read_pos_inc,
                        &mut read_pos_exc,
                        &mut offset,
                        start_pos,
                        in_u_rebalance,
                        track_paired_rev,
                        mate_alignment_start,
                        &mut read_min_cov_pos,
                    );
                    ci += 1;
                }
                CigarKind::Deletion => {
                    read_min_cov_pos = None;
                    if track_mnp_ctx {
                        pos_ring = [PosPileSlot::default(); crate::variations::MNP_CTX_WINDOW];
                    }
                    offset = 0;
                    ci = self.process_deletion(
                        record,
                        query_seq,
                        query_qual,
                        &cigar_elements,
                        ci,
                        direction,
                        phys_orient,
                        lead_drained,
                        read_len_match_ins_i32,
                        adjusted_nm,
                        &mut start,
                        &mut read_pos_inc,
                        &mut read_pos_exc,
                        &mut offset,
                        in_u_rebalance,
                        track_paired_rev,
                    );
                    ci += 1;
                }
                _ => {
                    // Deal with matching part (Match / SequenceMatch / SequenceMismatch)
                    let mut nmoff: i32 = 0;
                    let mut moffset = 0;
                    let mut should_break = false;

                    let vext = self.config.extension_nuc.max(0) as usize;
                    let next_indel_kind = if self.config.realign == 1
                        && vext > 0
                        && !cigar_elements
                            .get(ci + 2)
                            .is_some_and(|&(_, kind)| kind == CigarKind::HardClip)
                    {
                        match cigar_elements.get(ci + 1).map(|&(_, kind)| kind) {
                            Some(CigarKind::Deletion) => Some(CigarKind::Deletion),
                            Some(CigarKind::Insertion) => Some(CigarKind::Insertion),
                            _ => None,
                        }
                    } else {
                        None
                    };
                    let indel_prox_start = if next_indel_kind.is_some() {
                        cigar_element_len.saturating_sub(u32::try_from(vext).unwrap_or(u32::MAX))
                    } else {
                        u32::MAX
                    };

                    let mnv_bound_start =
                        self.split_parent_start.map_or(self.region.start.0, |p| p.0);
                    let mnv_bound_end = self.split_parent_end.map_or(self.region.end.0, |p| p.0);
                    let pre_skip_start = i32::try_from(mnv_bound_start).unwrap_or(region_start);

                    let mut i = offset;
                    while i < cigar_element_len {
                        if !self.config.include_n
                            && !has_overlap_gate
                            && mnv_bound_start >= 2
                            && pre_skip_start <= region_end
                            && start >= 0
                            && start < pre_skip_start - 1
                            && i < indel_prox_start
                        {
                            let skip = ((i64::from(pre_skip_start) - 1 - i64::from(start))
                                as usize)
                                .min((indel_prox_start.min(cigar_element_len) - i) as usize)
                                .min(query_seq.len().saturating_sub(read_pos_inc));
                            if skip > 0 {
                                read_min_cov_pos = None;
                                i += skip as u32;
                                start = start.saturating_add(skip as i32);
                                read_pos_inc += skip;
                                read_pos_exc += skip;
                                if track_mnp_ctx {
                                    let keep = skip.min(crate::variations::MNP_CTX_WINDOW);
                                    for back in 1..=keep {
                                        let sp_pos = start.saturating_sub(back as i32);
                                        let sp_qidx = read_pos_inc.saturating_sub(back);
                                        let qb = query_seq.get(sp_qidx).copied().unwrap_or(b'N');
                                        let is_ref = u32::try_from(sp_pos)
                                            .ok()
                                            .and_then(|p| self.get_ref_base(p))
                                            .is_some_and(|rb| rb == qb);
                                        if let Some(slot) = pos_ring.get_mut(
                                            (sp_pos as usize)
                                                & (crate::variations::MNP_CTX_WINDOW - 1),
                                        ) {
                                            *slot = PosPileSlot {
                                                ref_pos: sp_pos,
                                                anchor_pos: 0,
                                                anchor_len: 0,
                                                is_ref,
                                                covered: false,
                                                base: sanitize_ascii_base(qb),
                                                is_hq_base: qual_phred(&query_qual, sp_qidx)
                                                    >= self.config.base_qual,
                                                is_duplex: classify_span_orientation(
                                                    record,
                                                    self.config,
                                                    phys_orient,
                                                    lead_drained,
                                                    sp_qidx,
                                                    sp_qidx,
                                                ) == crate::variations::ReadOrientation::DuplexBalanced,
                                            };
                                        }
                                    }
                                }
                                if i >= cigar_element_len {
                                    break;
                                }
                            }
                        }
                        if !self.config.include_n
                            && !has_overlap_gate
                            && region_start <= region_end
                            && start > region_end
                            && i < indel_prox_start
                        {
                            let skip = ((indel_prox_start.min(cigar_element_len) - i) as usize)
                                .min(query_seq.len().saturating_sub(read_pos_inc));
                            if skip > 0 {
                                read_min_cov_pos = None;
                                if track_mnp_ctx {
                                    pos_ring =
                                        [PosPileSlot::default(); crate::variations::MNP_CTX_WINDOW];
                                }
                                i += skip as u32;
                                start =
                                    start.saturating_add(i32::try_from(skip).unwrap_or(i32::MAX));
                                read_pos_inc += skip;
                                read_pos_exc += skip;
                                if i >= cigar_element_len {
                                    break;
                                }
                            }
                        }
                        let Some(&ch1) = query_seq.get(read_pos_inc) else {
                            break;
                        };
                        let is_trim_at_opt_t_bases = self.config.trim_bases_after != 0 && {
                            let dist = if direction {
                                i64::from(total_length_including_soft_clipped)
                                    - (read_pos_inc as i64)
                            } else {
                                read_pos_inc as i64
                            };
                            dist > i64::from(self.config.trim_bases_after)
                        };

                        if ch1 == b'N' || ch1 == b'n' {
                            if !in_u_rebalance && self.config.include_n {
                                inc_cnt(&mut self.ref_coverage, start, 1);
                                self.record_hybrid_ref(start, 1);
                                upd_cov_min(&mut read_min_cov_pos, start);
                                if track_mnp_ctx {
                                    if let Some(slot) = pos_ring.get_mut(
                                        (start as usize) & (crate::variations::MNP_CTX_WINDOW - 1),
                                    ) {
                                        *slot = PosPileSlot {
                                            ref_pos: start,
                                            anchor_pos: 0,
                                            anchor_len: 0,
                                            is_ref: true,
                                            covered: true,
                                            base: sanitize_ascii_base(ch1),
                                            is_hq_base: false,
                                            is_duplex: false,
                                        };
                                    }
                                }
                            } else {
                                read_min_cov_pos = None;
                                if track_mnp_ctx {
                                    pos_ring =
                                        [PosPileSlot::default(); crate::variations::MNP_CTX_WINDOW];
                                }
                            }
                            start = start.saturating_add(1);
                            read_pos_inc += 1;
                            read_pos_exc += 1;
                            i += 1;
                            continue;
                        }

                        let iter_q_start = read_pos_inc;
                        let mut q = qual_phred(&query_qual, read_pos_inc);
                        let mut qbases: i32 = 1;
                        let mut qibases: i32 = 0;
                        buf_ss.clear();
                        let mut start_with_deletion = false;

                        // T048: MNV Growth Look-Ahead
                        // H1: check reference base equality via `primary_ref_seq` first before
                        // evaluating the 5-clause MNV `while` condition.
                        let is_primary_ref_match = (start >= 0) && {
                            let su = start as u32;
                            match su.checked_sub(self.primary_ref_start) {
                                Some(off) if off < self.primary_ref_len => {
                                    if let Some(ref seq) = self.primary_shared_seq {
                                        seq.get(off as usize).is_some_and(|&rb| {
                                            rb == ch1 || rb == b'N' || rb == b'n'
                                        })
                                    } else if let Some(idx) = self.primary_ref_idx {
                                        self.reference
                                            .slice_for_idx(
                                                idx,
                                                &self.region.chr,
                                                self.primary_ref_len,
                                            )
                                            .get(off as usize)
                                            .is_some_and(|&rb| {
                                                rb == ch1 || rb == b'N' || rb == b'n'
                                            })
                                    } else {
                                        false
                                    }
                                }
                                _ => false,
                            }
                        };
                        if !is_primary_ref_match {
                            let mnv_ext_min_qual = if self.config.compat.cigar_mnv_no_plus5_qcliff {
                                self.config.base_qual
                            } else {
                                self.config.base_qual + 5.0
                            };
                            while start < i32::MAX
                                && u32::try_from(start.saturating_add(1))
                                    .is_ok_and(|pu| pu >= mnv_bound_start && pu <= mnv_bound_end)
                                && i + 1 < cigar_element_len
                                && q >= self.config.base_qual
                                && u32::try_from(start).is_ok_and(|su| {
                                    self.ref_mismatch_not_n(
                                        su,
                                        query_seq.get(read_pos_inc).copied(),
                                    )
                                })
                            {
                                let next_read_idx = read_pos_inc + 1;
                                let Some(&nuc) = query_seq.get(next_read_idx) else {
                                    break;
                                };
                                if qual_phred(&query_qual, next_read_idx) < mnv_ext_min_qual {
                                    break;
                                }
                                if nuc == b'N' || nuc == b'n' {
                                    break;
                                }
                                if let Some(next_ref_base) = u32::try_from(start.saturating_add(1))
                                    .ok()
                                    .and_then(|pu| self.get_ref_base(pu))
                                {
                                    if next_ref_base == b'N' || next_ref_base == b'n' {
                                        break;
                                    }
                                    if nuc != next_ref_base {
                                        push_ascii_base(&mut buf_ss, nuc);
                                        q += qual_phred(&query_qual, next_read_idx);
                                        qbases = qbases.saturating_add(1);
                                        read_pos_inc += 1;
                                        read_pos_exc += 1;
                                        i += 1;
                                        start = start.saturating_add(1);
                                        nmoff = nmoff.saturating_add(1);
                                    } else {
                                        // CigarParser.java:638 sub-segment lookahead span
                                        let mut subseq_len = 0;
                                        for ssi in 1..=vext {
                                            if i + 1 + u32::try_from(ssi).unwrap_or(u32::MAX)
                                                >= cigar_element_len
                                            {
                                                break;
                                            }
                                            let lookahead_read_idx = read_pos_inc + 1 + ssi;
                                            if let Some(&q_base) = query_seq.get(lookahead_read_idx)
                                            {
                                                if let Some(lookahead_ref_base) = u32::try_from(
                                                    i64::from(start) + 1 + (ssi as i64),
                                                )
                                                .ok()
                                                .and_then(|p| self.get_ref_base(p))
                                                {
                                                    if q_base != lookahead_ref_base {
                                                        subseq_len = ssi + 1;
                                                        break;
                                                    }
                                                }
                                            }
                                        }
                                        if subseq_len == 0 {
                                            break;
                                        }
                                        let subseq_read_idx = read_pos_inc + subseq_len;
                                        if subseq_read_idx >= query_seq.len()
                                            || qual_phred(&query_qual, subseq_read_idx)
                                                < mnv_ext_min_qual
                                        {
                                            break;
                                        }
                                        for ssi in 1..=subseq_len {
                                            let idx = read_pos_inc + ssi;
                                            if let Some(&q_base) = query_seq.get(idx) {
                                                push_ascii_base(&mut buf_ss, q_base);
                                            }
                                            q += qual_phred(&query_qual, idx);
                                            qbases = qbases.saturating_add(1);
                                        }
                                        read_pos_inc += subseq_len;
                                        read_pos_exc += subseq_len;
                                        i += u32::try_from(subseq_len).unwrap_or(u32::MAX);
                                        start = start.saturating_add(
                                            i32::try_from(subseq_len).unwrap_or(i32::MAX),
                                        );
                                    }
                                } else {
                                    break;
                                }
                            }
                        }

                        let mut ddlen = 0;
                        let mut grafted = false;
                        if i >= indel_prox_start
                            && next_indel_kind == Some(CigarKind::Deletion)
                            && self.is_closer_than_vext_and_good_base(
                                query_seq,
                                query_qual,
                                &cigar_elements,
                                ci,
                                i,
                                buf_ss.len(),
                                CigarKind::Deletion,
                                start,
                                read_pos_inc,
                            )
                        {
                            grafted = true;
                            buf_s.clear();
                            push_ascii_base(&mut buf_s, ch1);
                            if !buf_ss.is_empty() {
                                buf_s.push('&');
                                buf_s.push_str(&buf_ss);
                            }
                            while i + 1 < cigar_element_len {
                                if let (Some(&qb), Some(&qq)) = (
                                    query_seq.get(read_pos_inc + 1),
                                    query_qual.get(read_pos_inc + 1),
                                ) {
                                    push_ascii_base(&mut buf_s, qb);
                                    q += qq.saturating_sub(33) as f64;
                                    qbases = qbases.saturating_add(1);
                                }
                                i += 1;
                                read_pos_inc += 1;
                                read_pos_exc += 1;
                                start = start.saturating_add(1);
                            }
                            let next_del_len = cigar_elements.get(ci + 1).map_or(0, |&(l, _)| l);
                            prepend_adjacent_deletion_into(&mut buf_s, next_del_len);
                            start_with_deletion = true;
                            ddlen = i32::try_from(next_del_len).unwrap_or(i32::MAX);
                            ci += 1;

                            if self.is_two_insertions_ahead(&cigar_elements, ci) {
                                let next_next_len =
                                    cigar_elements.get(ci + 1).map_or(0, |&(l, _)| l as usize);
                                if let Some(sub) = query_seq
                                    .get(read_pos_inc + 1..read_pos_inc + 1 + next_next_len)
                                {
                                    buf_s.push('^');
                                    push_ascii_slice(&mut buf_s, sub);
                                }
                                for qi in 1..=next_next_len {
                                    if let Some(&qq) = query_qual.get(read_pos_inc + 1 + qi) {
                                        q += qq.saturating_sub(33) as f64;
                                        qibases = qibases.saturating_add(1);
                                    }
                                }
                                read_pos_inc += next_next_len;
                                read_pos_exc += next_next_len;
                                ci += 1;
                            }

                            if self.is_next_after_num_matched(&cigar_elements, ci, 1) {
                                let next_next_next_len =
                                    cigar_elements.get(ci + 1).map_or(0, |&(l, _)| l as usize);
                                let offset_read_pos = read_pos_inc + 1;
                                let (toffset, offset_nm) = self.find_offset(
                                    start.saturating_add(ddlen).saturating_add(1),
                                    offset_read_pos,
                                    next_next_next_len,
                                    query_seq,
                                    query_qual,
                                );
                                if toffset != 0 {
                                    moffset = i32::try_from(toffset).unwrap_or(i32::MAX);
                                    nmoff = nmoff.saturating_add(offset_nm);
                                    buf_s.push('&');
                                    if let Some(sub) =
                                        query_seq.get(offset_read_pos..offset_read_pos + toffset)
                                    {
                                        push_ascii_slice(&mut buf_s, sub);
                                    }
                                    if let Some(q_sub) =
                                        query_qual.get(offset_read_pos..offset_read_pos + toffset)
                                    {
                                        for &b in q_sub {
                                            q += b.saturating_sub(33) as f64;
                                            qibases = qibases.saturating_add(1);
                                        }
                                    }
                                    if !in_u_rebalance {
                                        for osi in 0..moffset {
                                            let cov_entry = self
                                                .ref_coverage
                                                .entry(
                                                    start
                                                        .saturating_add(ddlen)
                                                        .saturating_add(1)
                                                        .saturating_add(osi),
                                                )
                                                .or_default();
                                            *cov_entry = cov_entry.saturating_add(1);
                                        }
                                    }
                                }
                            }
                        } else if i >= indel_prox_start
                            && next_indel_kind == Some(CigarKind::Insertion)
                            && self.is_closer_than_vext_and_good_base(
                                query_seq,
                                query_qual,
                                &cigar_elements,
                                ci,
                                i,
                                buf_ss.len(),
                                CigarKind::Insertion,
                                start,
                                read_pos_inc,
                            )
                        {
                            grafted = true;
                            buf_s.clear();
                            push_ascii_base(&mut buf_s, ch1);
                            if !buf_ss.is_empty() {
                                buf_s.push('&');
                                buf_s.push_str(&buf_ss);
                            }
                            while i + 1 < cigar_element_len {
                                if let (Some(&qb), Some(&qq)) = (
                                    query_seq.get(read_pos_inc + 1),
                                    query_qual.get(read_pos_inc + 1),
                                ) {
                                    push_ascii_base(&mut buf_s, qb);
                                    q += qq.saturating_sub(33) as f64;
                                    qbases = qbases.saturating_add(1);
                                }
                                i += 1;
                                read_pos_inc += 1;
                                read_pos_exc += 1;
                                start = start.saturating_add(1);
                            }
                            let next_len =
                                cigar_elements.get(ci + 1).map_or(0, |&(l, _)| l as usize);
                            graft_adjacent_insertion_into(
                                &mut buf_s,
                                next_len,
                                query_seq,
                                read_pos_inc,
                            );

                            for qi in 1..=next_len {
                                if let Some(&qq) = query_qual.get(read_pos_inc + 1 + qi) {
                                    q += qq.saturating_sub(33) as f64;
                                    qibases = qibases.saturating_add(1);
                                }
                            }
                            read_pos_inc += next_len;
                            read_pos_exc += next_len;
                            ci += 1;
                            qibases = qibases.saturating_sub(1);
                            qbases = qbases.saturating_add(1);
                        } else if !buf_ss.is_empty() {
                            buf_s.clear();
                            push_ascii_base(&mut buf_s, ch1);
                            buf_s.push('&');
                            buf_s.push_str(&buf_ss);
                        }

                        // Add matching/mismatched Variation (CigarParser.java:582-590)
                        if !is_trim_at_opt_t_bases {
                            let pos = start.saturating_sub(qbases).saturating_add(1);
                            let iter_q_end = read_pos_inc.saturating_add(moffset.max(0) as usize);
                            let span_orient = classify_span_orientation(
                                record,
                                self.config,
                                phys_orient,
                                lead_drained,
                                iter_q_start,
                                iter_q_end,
                            );
                            if u32::try_from(pos)
                                .is_ok_and(|p| p >= self.region.start.0 && p <= self.region.end.0)
                            {
                                if !grafted && buf_ss.is_empty() {
                                    let s = SINGLE_BASE_STR
                                        .get(usize::from(ch1))
                                        .copied()
                                        .unwrap_or("N");
                                    if s != "N" {
                                        if !in_u_rebalance {
                                            let tags = self.read_locus_tags(pos, Some(record));
                                            if ch1 != b'+' {
                                                self.add_single_base_match_variation(
                                                    mapping_quality_i32,
                                                    adjusted_nm,
                                                    direction,
                                                    span_orient,
                                                    tags,
                                                    read_len_match_ins_i32,
                                                    nmoff,
                                                    s,
                                                    q,
                                                    pos,
                                                    i32::try_from(read_pos_exc).unwrap_or(i32::MAX),
                                                );
                                                if track_mnp_ctx {
                                                    let is_hi = q >= self.config.base_qual;
                                                    let is_ref = u32::try_from(pos)
                                                        .ok()
                                                        .and_then(|p| self.get_ref_base(p))
                                                        .is_some_and(|rb| rb == ch1);
                                                    if !is_ref {
                                                        self.record_mnp_ctx_obs(
                                                            pos,
                                                            s,
                                                            read_min_cov_pos,
                                                            span_orient,
                                                            phys_orient,
                                                            &pos_ring,
                                                        );
                                                    }
                                                    if let Some(slot) = pos_ring.get_mut(
                                                        (pos as usize)
                                                            & (crate::variations::MNP_CTX_WINDOW
                                                                - 1),
                                                    ) {
                                                        *slot = PosPileSlot {
                                                            ref_pos: pos,
                                                            anchor_pos: pos,
                                                            anchor_len: 1,
                                                            is_ref,
                                                            covered: true,
                                                            base: sanitize_ascii_base(ch1),
                                                            is_hq_base: is_hi,
                                                            is_duplex: span_orient
                                                                == crate::variations::ReadOrientation::DuplexBalanced,
                                                        };
                                                    }
                                                }
                                                upd_cov_min(&mut read_min_cov_pos, pos);
                                            } else {
                                                self.add_variation_for_matching_part(
                                                    mapping_quality_i32,
                                                    adjusted_nm,
                                                    direction,
                                                    span_orient,
                                                    tags,
                                                    read_len_match_ins_i32,
                                                    nmoff,
                                                    s,
                                                    false,
                                                    q,
                                                    qbases,
                                                    qibases,
                                                    ddlen,
                                                    pos,
                                                    i32::try_from(read_pos_exc).unwrap_or(i32::MAX),
                                                    start,
                                                );
                                                upd_cov_min(&mut read_min_cov_pos, pos);
                                            }
                                        }
                                        if in_u_rebalance || track_paired_rev {
                                            let is_ref = u32::try_from(pos)
                                                .ok()
                                                .and_then(|p| self.get_ref_base(p))
                                                .is_some_and(|rb| rb == ch1);
                                            if is_ref || q >= self.config.base_qual {
                                                if ch1 != b'+' {
                                                    self.record_overlap_snv(pos, ch1, 1);
                                                } else {
                                                    self.record_overlap_desc(pos, true, s);
                                                }
                                            }
                                        }
                                    } else {
                                        read_min_cov_pos = None;
                                        if track_mnp_ctx {
                                            pos_ring = [PosPileSlot::default();
                                                crate::variations::MNP_CTX_WINDOW];
                                        }
                                    }
                                } else if !buf_s.contains('N') && !buf_s.contains('n') {
                                    if !in_u_rebalance {
                                        let tags = self.read_locus_tags(pos, Some(record));
                                        self.add_variation_for_matching_part(
                                            mapping_quality_i32,
                                            adjusted_nm,
                                            direction,
                                            span_orient,
                                            tags,
                                            read_len_match_ins_i32,
                                            nmoff,
                                            &buf_s,
                                            start_with_deletion,
                                            q,
                                            qbases,
                                            qibases,
                                            ddlen,
                                            pos,
                                            i32::try_from(read_pos_exc).unwrap_or(i32::MAX),
                                            start,
                                        );
                                        if !grafted
                                            && !start_with_deletion
                                            && !buf_s.starts_with('+')
                                        {
                                            if track_mnp_ctx {
                                                self.record_mnp_ctx_obs(
                                                    pos,
                                                    &buf_s,
                                                    read_min_cov_pos,
                                                    span_orient,
                                                    phys_orient,
                                                    &pos_ring,
                                                );
                                                let qb_usize = qbases.max(0) as usize;
                                                let q_base_start = read_pos_inc
                                                    .saturating_add(1)
                                                    .saturating_sub(qb_usize);
                                                let alen = qb_usize.min(255) as u8;
                                                for off in qb_usize.saturating_sub(
                                                    crate::variations::MNP_CTX_WINDOW,
                                                )
                                                    ..qb_usize
                                                {
                                                    let cur_p = pos.saturating_add(
                                                        i32::try_from(off).unwrap_or(i32::MAX),
                                                    );
                                                    let q_idx = q_base_start.saturating_add(off);
                                                    let qb = query_seq
                                                        .get(q_idx)
                                                        .copied()
                                                        .unwrap_or(b'N');
                                                    let is_ref = u32::try_from(cur_p)
                                                        .ok()
                                                        .and_then(|p| self.get_ref_base(p))
                                                        .is_some_and(|rb| rb == qb);
                                                    if let Some(slot) = pos_ring.get_mut(
                                                        (cur_p as usize)
                                                            & (crate::variations::MNP_CTX_WINDOW
                                                                - 1),
                                                    ) {
                                                        *slot = PosPileSlot {
                                                            ref_pos: cur_p,
                                                            anchor_pos: pos,
                                                            anchor_len: alen,
                                                            is_ref,
                                                            covered: true,
                                                            base: sanitize_ascii_base(qb),
                                                            is_hq_base: qual_phred(
                                                                &query_qual,
                                                                q_idx,
                                                            ) >= self.config.base_qual,
                                                            is_duplex: classify_span_orientation(
                                                                record,
                                                                self.config,
                                                                phys_orient,
                                                                lead_drained,
                                                                q_idx,
                                                                q_idx,
                                                            ) == crate::variations::ReadOrientation::DuplexBalanced,
                                                        };
                                                    }
                                                }
                                            }
                                            upd_cov_min(&mut read_min_cov_pos, pos);
                                        } else {
                                            if track_mnp_ctx {
                                                pos_ring = [PosPileSlot::default();
                                                    crate::variations::MNP_CTX_WINDOW];
                                            }
                                            if start_with_deletion {
                                                read_min_cov_pos = if moffset > 0 {
                                                    Some(
                                                        start
                                                            .saturating_add(ddlen)
                                                            .saturating_add(1),
                                                    )
                                                } else {
                                                    None
                                                };
                                            } else {
                                                let shift = if buf_s.starts_with('+')
                                                    && buf_s.contains('&')
                                                {
                                                    1
                                                } else {
                                                    0
                                                };
                                                let shift_pos = pos.saturating_add(shift);
                                                if !grafted && shift > 0 {
                                                    read_min_cov_pos =
                                                        (qbases > shift).then_some(shift_pos);
                                                } else if qbases > shift {
                                                    upd_cov_min(&mut read_min_cov_pos, shift_pos);
                                                }
                                            }
                                        }
                                    }
                                    if in_u_rebalance || track_paired_rev {
                                        let mean_q = q / (qbases.saturating_add(qibases)) as f64;
                                        if mean_q >= self.config.base_qual {
                                            self.record_overlap_desc(
                                                pos,
                                                buf_s.starts_with('+'),
                                                &buf_s,
                                            );
                                        }
                                    }
                                } else {
                                    read_min_cov_pos = None;
                                    if track_mnp_ctx {
                                        pos_ring = [PosPileSlot::default();
                                            crate::variations::MNP_CTX_WINDOW];
                                    }
                                }
                            } else if !in_u_rebalance
                                && (grafted || !buf_ss.is_empty())
                                && !buf_s.contains('N')
                                && !buf_s.contains('n')
                                && self.split_parent_start.is_some_and(|orig_s| {
                                    pos >= i32::try_from(orig_s.0).unwrap_or(i32::MAX)
                                        && pos < region_start
                                })
                            {
                                let shift = if buf_s.starts_with('+') && buf_s.contains('&') {
                                    1
                                } else {
                                    0
                                };
                                if pos.saturating_add(shift) < region_start || shift > 0 {
                                    read_min_cov_pos = None;
                                }
                                for qi in 1..=qbases.saturating_sub(shift) {
                                    let cov_pos = start.saturating_sub(qi).saturating_add(1);
                                    if cov_pos >= region_start && cov_pos <= region_end {
                                        inc_cnt(&mut self.ref_coverage, cov_pos, 1);
                                        self.record_hybrid_ref(cov_pos, 1);
                                        upd_cov_min(&mut read_min_cov_pos, cov_pos);
                                    }
                                }
                                if start_with_deletion {
                                    let first = (i64::from(start) + 1).max(i64::from(region_start));
                                    let last = (i64::from(start) + i64::from(ddlen) - 1)
                                        .min(i64::from(region_end));
                                    if first <= last {
                                        self.record_deletion_ref_coverage(first, last);
                                    }
                                    read_min_cov_pos = if moffset > 0 {
                                        Some(start.saturating_add(ddlen).saturating_add(1))
                                    } else {
                                        None
                                    };
                                    if track_mnp_ctx {
                                        pos_ring = [PosPileSlot::default();
                                            crate::variations::MNP_CTX_WINDOW];
                                    }
                                } else if track_mnp_ctx && !grafted && !buf_s.starts_with('+') {
                                    let qb_usize = qbases.max(0) as usize;
                                    let q_base_start =
                                        read_pos_inc.saturating_add(1).saturating_sub(qb_usize);
                                    let alen = qb_usize.min(255) as u8;
                                    for off in qb_usize
                                        .saturating_sub(crate::variations::MNP_CTX_WINDOW)
                                        ..qb_usize
                                    {
                                        let cur_p = pos
                                            .saturating_add(i32::try_from(off).unwrap_or(i32::MAX));
                                        let q_idx = q_base_start.saturating_add(off);
                                        let qb = query_seq.get(q_idx).copied().unwrap_or(b'N');
                                        let is_ref = u32::try_from(cur_p)
                                            .ok()
                                            .and_then(|p| self.get_ref_base(p))
                                            .is_some_and(|rb| rb == qb);
                                        if let Some(slot) = pos_ring.get_mut(
                                            (cur_p as usize)
                                                & (crate::variations::MNP_CTX_WINDOW - 1),
                                        ) {
                                            *slot = PosPileSlot {
                                                ref_pos: cur_p,
                                                anchor_pos: pos,
                                                anchor_len: alen,
                                                is_ref,
                                                covered: cur_p >= region_start
                                                    && cur_p <= region_end,
                                                base: sanitize_ascii_base(qb),
                                                is_hq_base: qual_phred(&query_qual, q_idx)
                                                    >= self.config.base_qual,
                                                is_duplex: classify_span_orientation(
                                                    record,
                                                    self.config,
                                                    phys_orient,
                                                    lead_drained,
                                                    q_idx,
                                                    q_idx,
                                                ) == crate::variations::ReadOrientation::DuplexBalanced,
                                            };
                                        }
                                    }
                                } else if track_mnp_ctx {
                                    pos_ring =
                                        [PosPileSlot::default(); crate::variations::MNP_CTX_WINDOW];
                                }
                            } else if track_mnp_ctx
                                && !in_u_rebalance
                                && !grafted
                                && buf_ss.is_empty()
                                && pos >= 1
                            {
                                read_min_cov_pos = None;
                                let is_ref = u32::try_from(pos)
                                    .ok()
                                    .and_then(|p| self.get_ref_base(p))
                                    .is_some_and(|rb| rb == ch1);
                                if let Some(slot) = pos_ring.get_mut(
                                    (pos as usize) & (crate::variations::MNP_CTX_WINDOW - 1),
                                ) {
                                    *slot = PosPileSlot {
                                        ref_pos: pos,
                                        anchor_pos: 0,
                                        anchor_len: 0,
                                        is_ref,
                                        covered: false,
                                        base: sanitize_ascii_base(ch1),
                                        is_hq_base: q >= self.config.base_qual,
                                        is_duplex: span_orient
                                            == crate::variations::ReadOrientation::DuplexBalanced,
                                    };
                                }
                            } else {
                                if track_mnp_ctx {
                                    pos_ring =
                                        [PosPileSlot::default(); crate::variations::MNP_CTX_WINDOW];
                                }
                                read_min_cov_pos =
                                    if !in_u_rebalance && start_with_deletion && moffset > 0 {
                                        Some(start.saturating_add(ddlen).saturating_add(1))
                                    } else {
                                        None
                                    };
                            }
                        } else {
                            read_min_cov_pos = None;
                            if track_mnp_ctx {
                                pos_ring =
                                    [PosPileSlot::default(); crate::variations::MNP_CTX_WINDOW];
                            }
                        }

                        if start_with_deletion {
                            start = start.saturating_add(ddlen);
                        }

                        if operator != CigarKind::Insertion {
                            start = start.saturating_add(1);
                        }
                        if operator != CigarKind::Deletion {
                            read_pos_inc += 1;
                            read_pos_exc += 1;
                        }

                        if !rebalance_u_enabled {
                            if has_overlap_gate && skip_overlapping(start) {
                                should_break = true;
                                break;
                            }
                        } else {
                            if skip_overlap_second(start) {
                                should_break = true;
                                break;
                            }
                            if overlap_u && start >= mate_alignment_start {
                                if allow_u_rebalance {
                                    if !in_u_rebalance {
                                        fwd_cov_at_overlap = read_min_cov_pos;
                                    }
                                    in_u_rebalance = true;
                                } else {
                                    should_break = true;
                                    break;
                                }
                            }
                            if in_u_rebalance && start > region_end.saturating_add(1) {
                                should_break = true;
                                break;
                            }
                        }

                        i += 1;
                    }

                    if should_break {
                        break;
                    }

                    if moffset != 0 {
                        offset = moffset as u32;
                        read_pos_inc += moffset as usize;
                        start = start.saturating_add(moffset);
                        read_pos_exc += moffset as usize;
                    }
                    ci += 1;
                }
            }

            if start > region_end {
                break;
            }
        }

        if (allow_u_rebalance || track_paired_rev)
            && (!self.scratch_overlap_snv.is_empty()
                || !self.scratch_overlap_desc.is_empty()
                || !self.scratch_deferred_sv_ins.is_empty()
                || !self.scratch_rev_sv_ins.is_empty()
                || (!self.pending_overlap_mates.is_empty()
                    && self.pending_overlap_mates.contains_key(&pair_key)))
        {
            self.commit_read_overlap_observations(
                record,
                !direction,
                pair_key,
                mate_alignment_start,
                fwd_cov_at_overlap,
            );
        }

        // Reclaim per-read buffers into parser scratch for the next read.
        // Output-identical: buffers are refilled from each record before use.
        if let Some((s, q)) = modified_bufs {
            self.scratch_seq = s;
            self.scratch_qual = q;
        }
        self.scratch_elements = cigar_elements;
        self.scratch_s = buf_s;
        self.scratch_ss = buf_ss;
        self.scratch_splice_key = scratch_splice_key;

        Ok(())
    }

    #[inline]
    #[expect(
        clippy::too_many_arguments,
        reason = "hot single-base Match fast path passes scalar pileup registers directly"
    )]
    fn add_single_base_match_variation(
        &mut self,
        mapping_quality: i32,
        nm: i32,
        dir: bool,
        orient: crate::variations::ReadOrientation,
        tags: crate::variations::util::ReadLocusTags,
        rlen1: i32,
        nmoff: i32,
        s: &str,
        q: f64,
        pos: i32,
        read_pos_exc: i32,
    ) {
        let hv = get_variation(&mut self.non_insertion_variants, pos, s);
        hv.inc_dir(dir);
        crate::variations::util::inc_orientation(hv, orient);
        crate::variations::util::apply_locus_tags(hv, tags);
        hv.cnt = hv.cnt.saturating_add(1);

        let dist_from_end = rlen1.saturating_sub(read_pos_exc);
        let tp_raw = if read_pos_exc < dist_from_end {
            read_pos_exc.saturating_add(1)
        } else {
            dist_from_end
        };
        let tp = clamp_tp_unanchored_splice(tp_raw, read_pos_exc, &self.scratch_unanchored_n);

        if !hv.pstd && hv.pp != 0 && tp != hv.pp {
            hv.pstd = true;
        }
        if !hv.qstd && hv.pq != 0.0 && q != hv.pq {
            hv.qstd = true;
        }

        hv.push_pos_qual(tp as f64, q);
        hv.mqmean += mapping_quality as f64;
        hv.pp = tp;
        hv.pq = q;
        hv.nm += nm.wrapping_sub(nmoff) as f64;
        if q >= self.config.base_qual {
            hv.hicnt = hv.hicnt.saturating_add(1);
        } else {
            hv.locnt = hv.locnt.saturating_add(1);
        }

        inc_cnt(&mut self.ref_coverage, pos, 1);
        self.record_hybrid_ref(pos, 1);
        self.record_hybrid_alt(false, pos, s);
    }

    #[expect(
        clippy::too_many_arguments,
        reason = "ports CigarParser.addVariationForMatchingPart scalar pileup registers plus ReadOrientation"
    )]
    fn add_variation_for_matching_part(
        &mut self,
        mapping_quality: i32,
        nm: i32,
        dir: bool,
        orient: crate::variations::ReadOrientation,
        tags: crate::variations::util::ReadLocusTags,
        rlen1: i32,
        nmoff: i32,
        s: &str,
        start_with_deletion: bool,
        mut q: f64,
        qbases: i32,
        qibases: i32,
        ddlen: i32,
        pos: i32,
        read_pos_exc: i32,
        start: i32,
    ) {
        let hv = if s.starts_with('+') {
            increment(&mut self.position_to_insertion_count, pos, s);
            get_variation(&mut self.insertion_variants, pos, s)
        } else {
            if is_mnp(s) {
                increment(&mut self.mnp, pos, s);
            }
            get_variation(&mut self.non_insertion_variants, pos, s)
        };

        hv.inc_dir(dir);
        crate::variations::util::inc_orientation(hv, orient);
        crate::variations::util::apply_locus_tags(hv, tags);
        hv.cnt = hv.cnt.saturating_add(1);

        let dist_from_end = rlen1.saturating_sub(read_pos_exc);
        let tp_raw = if read_pos_exc < dist_from_end {
            read_pos_exc.saturating_add(1)
        } else {
            dist_from_end
        };
        let tp = clamp_tp_unanchored_splice(tp_raw, read_pos_exc, &self.scratch_unanchored_n);

        q = q / (qbases.saturating_add(qibases)) as f64;

        if !hv.pstd && hv.pp != 0 && tp != hv.pp {
            hv.pstd = true;
        }
        if !hv.qstd && hv.pq != 0.0 && q != hv.pq {
            hv.qstd = true;
        }

        hv.push_pos_qual(tp as f64, q);
        hv.mqmean += mapping_quality as f64;
        hv.pp = tp;
        hv.pq = q;
        hv.nm += nm.wrapping_sub(nmoff) as f64;
        if q >= self.config.base_qual {
            hv.hicnt = hv.hicnt.saturating_add(1);
        } else {
            hv.locnt = hv.locnt.saturating_add(1);
        }

        let shift = if s.starts_with('+') && s.contains('&') {
            1
        } else {
            0
        };
        for qi in 1..=(qbases - shift) {
            let cov_pos = start.saturating_sub(qi).saturating_add(1);
            inc_cnt(&mut self.ref_coverage, cov_pos, 1);
            self.record_hybrid_ref(cov_pos, 1);
        }
        self.record_hybrid_alt(s.starts_with('+'), pos, s);

        if start_with_deletion {
            increment(&mut self.position_to_deletion_count, pos, s);
            let first = i64::from(start) + 1;
            let last = i64::from(start) + i64::from(ddlen) - 1;
            self.record_deletion_ref_coverage(first, last);
        }
    }

    #[allow(clippy::too_many_arguments)]
    fn is_closer_than_vext_and_good_base(
        &self,
        query_seq: &[u8],
        query_qual: &[u8],
        cigar_elements: &[(u32, CigarKind)],
        ci: usize,
        i: u32,
        ss_len: usize,
        target_kind: CigarKind,
        start: i32,
        read_pos_inc: usize,
    ) -> bool {
        if cigar_elements
            .get(ci + 2)
            .is_some_and(|&(_, kind)| kind == CigarKind::HardClip)
        {
            return false;
        }
        if self.config.realign != 1 {
            return false;
        }
        let Some(&(cigar_element_len, _)) = cigar_elements.get(ci) else {
            return false;
        };
        let Ok(vext) = u32::try_from(self.config.extension_nuc) else {
            return false;
        };

        if cigar_element_len.saturating_sub(i) > vext {
            return false;
        }
        let Some(&(_, next_kind)) = cigar_elements.get(ci + 1) else {
            return false;
        };
        if next_kind != target_kind {
            return false;
        }
        let Ok(pos) = u32::try_from(start) else {
            return false;
        };
        let Some(ref_base) = self.get_ref_base(pos) else {
            return false;
        };
        let Some(&q_base) = query_seq.get(read_pos_inc) else {
            return false;
        };
        let q = query_qual
            .get(read_pos_inc)
            .copied()
            .unwrap_or(33)
            .saturating_sub(33) as f64;
        if q < self.config.base_qual {
            return false;
        }
        ss_len > 0 || q_base != ref_base
    }

    fn is_two_insertions_ahead(&self, cigar_elements: &[(u32, CigarKind)], ci: usize) -> bool {
        cigar_elements
            .get(ci + 1)
            .is_some_and(|&(_, kind)| kind == CigarKind::Insertion)
    }

    fn is_next_after_num_matched(
        &self,
        cigar_elements: &[(u32, CigarKind)],
        ci: usize,
        number: usize,
    ) -> bool {
        cigar_elements
            .get(ci.saturating_add(number))
            .is_some_and(|&(_, kind)| kind == CigarKind::Match)
    }

    fn is_insertion_or_deletion_with_next_matched(
        &self,
        cigar: &[(u32, CigarKind)],
        ci: usize,
    ) -> bool {
        if self.config.realign != 1 {
            return false;
        }
        let Ok(vext) = u32::try_from(self.config.extension_nuc) else {
            return false;
        };
        let (Some(&(len1, kind1)), Some(&(_, kind2))) = (cigar.get(ci + 1), cigar.get(ci + 2))
        else {
            return false;
        };
        if len1 > vext || kind1 != CigarKind::Match {
            return false;
        }
        if kind2 != CigarKind::Insertion && kind2 != CigarKind::Deletion {
            return false;
        }
        if let Some(&(_, op3)) = cigar.get(ci + 3) {
            if op3 == CigarKind::Insertion || op3 == CigarKind::Deletion {
                return false;
            }
        }
        true
    }

    fn is_next_matched(&self, cigar: &[(u32, CigarKind)], ci: usize) -> bool {
        self.config.realign == 1
            && cigar
                .get(ci + 1)
                .is_some_and(|&(_, k)| k == CigarKind::Match)
    }

    fn is_next_insertion(&self, cigar: &[(u32, CigarKind)], ci: usize) -> bool {
        self.config.realign == 1
            && cigar
                .get(ci + 1)
                .is_some_and(|&(_, k)| k == CigarKind::Insertion)
    }

    fn skip_indel_next_to_intron(&self, cigar: &[(u32, CigarKind)], ci: usize) -> bool {
        cigar
            .get(ci + 1)
            .is_some_and(|&(_, k)| k == CigarKind::Skip)
            || (ci > 0
                && cigar
                    .get(ci - 1)
                    .is_some_and(|&(_, k)| k == CigarKind::Skip))
    }

    fn append_segments(
        &self,
        query_sequence: &[u8],
        query_quality: &[u8],
        cigar_elements: &[(u32, CigarKind)],
        ci: usize,
        desc_string: &mut String,
        quality_segment: &mut Vec<u8>,
        m_len: usize,
        indel_len: usize,
        begin: usize,
        is_insertion: bool,
    ) {
        let sub_m = crate::util::subseq(query_sequence, begin, m_len).unwrap_or(&[]);
        desc_string.push('#');
        push_ascii_slice(desc_string, sub_m);

        let qual_m = crate::util::subseq(query_quality, begin, m_len).unwrap_or(&[]);
        quality_segment.extend_from_slice(qual_m);

        desc_string.push('^');
        let is_next_next_ins = cigar_elements
            .get(ci + 2)
            .is_some_and(|&(_, k)| k == CigarKind::Insertion);
        if is_next_next_ins {
            let sub_ins =
                crate::util::subseq(query_sequence, begin + m_len, indel_len).unwrap_or(&[]);
            push_ascii_slice(desc_string, sub_ins);
        } else {
            let _ = write!(desc_string, "{indel_len}");
        }

        if is_insertion {
            if is_next_next_ins {
                let qual_ins =
                    crate::util::subseq(query_quality, begin + m_len, indel_len).unwrap_or(&[]);
                quality_segment.extend_from_slice(qual_ins);
            } else {
                if let Some(q_char) = crate::util::char_at(query_quality, (begin + m_len) as isize)
                {
                    quality_segment.push(q_char);
                }
            }
        } else {
            if is_next_next_ins {
                let qual_ins =
                    crate::util::subseq(query_quality, begin + m_len, indel_len).unwrap_or(&[]);
                quality_segment.extend_from_slice(qual_ins);
            }
        }
    }

    #[expect(
        clippy::too_many_arguments,
        reason = "ports CigarParser.addVariationForDeletion scalar pileup registers plus ReadOrientation"
    )]
    fn add_variation_for_deletion(
        &mut self,
        mapping_quality: i32,
        nm: i32,
        dir: bool,
        orient: crate::variations::ReadOrientation,
        tags: crate::variations::util::ReadLocusTags,
        rlen1: i32,
        desc_string: &str,
        quality_segment: &[u8],
        nmoff: i32,
        start: i32,
        read_pos_exc: i32,
        cigar_element_len: u32,
    ) {
        let hv = get_variation(&mut self.non_insertion_variants, start, desc_string);
        increment(&mut self.position_to_deletion_count, start, desc_string);

        hv.inc_dir(dir);
        crate::variations::util::inc_orientation(hv, orient);
        crate::variations::util::apply_locus_tags(hv, tags);
        hv.cnt = hv.cnt.saturating_add(1);

        let dist_from_end = rlen1.saturating_sub(read_pos_exc);
        let tp_raw = if read_pos_exc < dist_from_end {
            read_pos_exc.saturating_add(1)
        } else {
            dist_from_end
        };
        let tp = clamp_tp_unanchored_splice(tp_raw, read_pos_exc, &self.scratch_unanchored_n);

        let mut tmpq = 0.0;
        if !quality_segment.is_empty() {
            for &b in quality_segment {
                tmpq += b.saturating_sub(33) as f64;
            }
            tmpq /= quality_segment.len() as f64;
        }

        if !hv.pstd && hv.pp != 0 && tp != hv.pp {
            hv.pstd = true;
        }
        if !hv.qstd && hv.pq != 0.0 && tmpq != hv.pq {
            hv.qstd = true;
        }

        hv.push_pos_qual(tp as f64, tmpq);
        hv.mqmean += mapping_quality as f64;
        hv.pp = tp;
        hv.pq = tmpq;
        hv.nm += nm.wrapping_sub(nmoff) as f64;

        if tmpq >= self.config.base_qual {
            hv.hicnt = hv.hicnt.saturating_add(1);
        } else {
            hv.locnt = hv.locnt.saturating_add(1);
        }

        let first = i64::from(start);
        let last = i64::from(start) + i64::from(cigar_element_len) - 1;
        self.record_hybrid_alt(false, start, desc_string);
        self.record_deletion_ref_coverage(first, last);
    }

    fn record_deletion_ref_coverage(&mut self, first: i64, last: i64) {
        if first > last {
            return;
        }
        let n_win = self.cov_windows.len();
        for idx in 0..n_win {
            let Some(&(w_lo, w_hi)) = self.cov_windows.get(idx) else {
                break;
            };
            let w_lo64 = i64::from(w_lo);
            if w_lo64 > last {
                break;
            }
            let w_hi64 = i64::from(w_hi);
            if w_hi64 < first {
                continue;
            }
            let lo = first.max(w_lo64) as i32;
            let hi_incl = last.min(w_hi64) as i32;
            let span_len = i64::from(hi_incl) - i64::from(lo) + 1;
            if span_len <= LONG_DEL_COV_SWEEP_MIN_BP {
                for cov_pos in i64::from(lo)..=i64::from(hi_incl) {
                    inc_cnt(&mut self.ref_coverage, cov_pos as i32, 1);
                    self.record_hybrid_ref(cov_pos as i32, 1);
                }
            } else {
                self.pending_cov_spans.push((lo, hi_incl));
                self.record_hybrid_del_span(lo, hi_incl);
                if self.pending_cov_spans.len() >= MAX_PENDING_COV_SPANS {
                    self.finish_ref_coverage();
                }
            }
        }
    }

    #[inline]
    fn record_hybrid_ref(&mut self, pos: i32, count: u32) {
        if let (Some(tbl), Some(tag)) = (&mut self.hybrid_pileup, self.cur_read_platform) {
            tbl.record_ref(pos, tag, self.cur_read_mapq, count);
        }
    }

    #[inline]
    fn record_hybrid_del_span(&mut self, lo: i32, hi_incl: i32) {
        if let (Some(tbl), Some(tag)) = (&mut self.hybrid_pileup, self.cur_read_platform) {
            tbl.record_del_span(lo, hi_incl, tag, self.cur_read_mapq);
        }
    }

    #[inline]
    fn record_hybrid_alt(&mut self, is_ins: bool, pos: i32, desc: &str) {
        if let (Some(tbl), Some(tag)) = (&mut self.hybrid_pileup, self.cur_read_platform) {
            tbl.record_alt(is_ins, pos, desc, tag, self.cur_read_mapq);
        }
    }

    /// Flushes any deferred long-deletion coverage spans into `self.ref_coverage`
    /// via an `i64` coordinate-compressed sweep. Idempotent; never inserts `0`
    /// into uncovered gap positions (`AR-06`).
    pub fn finish_ref_coverage(&mut self) {
        if let Some(ref mut tbl) = self.hybrid_pileup {
            tbl.flush_del_spans();
        }
        if self.pending_cov_spans.is_empty() {
            return;
        }
        let mut events: Vec<(i64, i64)> =
            Vec::with_capacity(self.pending_cov_spans.len().saturating_mul(2));
        for (lo, hi_incl) in self.pending_cov_spans.drain(..) {
            if lo <= hi_incl {
                events.push((i64::from(lo), 1i64));
                events.push((i64::from(hi_incl) + 1, -1i64));
            }
        }
        events.sort_unstable_by_key(|&(x, _)| x);
        let mut running = 0i64;
        let mut idx = 0usize;
        let mut prev_x: Option<i64> = None;
        while let Some(&(x, _)) = events.get(idx) {
            if let Some(px) = prev_x {
                if running > 0 && px < x {
                    let delta_i32 = i32::try_from(running).unwrap_or(i32::MAX);
                    for pos in px..x {
                        inc_cnt(&mut self.ref_coverage, pos as i32, delta_i32);
                    }
                }
            }
            let mut net = 0i64;
            while let Some(&(ex, ed)) = events.get(idx) {
                if ex != x {
                    break;
                }
                net += ed;
                idx += 1;
            }
            running += net;
            prev_x = Some(x);
        }
    }

    #[inline]
    fn record_overlap_snv(&mut self, pos: i32, base: u8, delta: i8) {
        self.scratch_overlap_snv.push((pos, base, delta));
    }

    #[inline]
    fn record_overlap_desc(&mut self, pos: i32, is_insertion: bool, desc: &str) {
        let lo = self.scratch_overlap_desc_buf.len();
        self.scratch_overlap_desc_buf.push_str(desc);
        let hi = self.scratch_overlap_desc_buf.len();
        self.scratch_overlap_desc.push((pos, is_insertion, lo, hi));
    }

    fn apply_deferred_overlap_sv_ins(&mut self, d: DeferredOverlapSvIns, ensure_ref_cov: bool) {
        if ensure_ref_cov && d.needs_ref_cov {
            inc_cnt(&mut self.ref_coverage, d.pos, 1);
            self.record_hybrid_ref(d.pos, 1);
        }
        increment(
            &mut self.position_to_insertion_count,
            d.pos,
            d.desc.as_str(),
        );
        let hv = get_variation(&mut self.insertion_variants, d.pos, d.desc.as_str());
        hv.inc_dir(false);
        crate::variations::util::inc_orientation(hv, d.orient);
        crate::variations::util::apply_locus_tags(hv, d.tags);
        hv.cnt = hv.cnt.saturating_add(1);
        if !hv.pstd && hv.pp != 0 && d.tp != hv.pp {
            hv.pstd = true;
        }
        if !hv.qstd && hv.pq != 0.0 && d.tmpq != hv.pq {
            hv.qstd = true;
        }
        hv.push_pos_qual(d.tp as f64, d.tmpq);
        hv.mqmean += d.mq;
        hv.pp = d.tp;
        hv.pq = d.tmpq;
        if d.tmpq >= self.config.base_qual {
            hv.hicnt = hv.hicnt.saturating_add(1);
        } else {
            hv.locnt = hv.locnt.saturating_add(1);
        }
        hv.nm += d.nm;
        if let (Some(tbl), Some(tag)) = (&mut self.hybrid_pileup, d.platform) {
            tbl.record_alt(true, d.pos, d.desc.as_str(), tag, d.mapq_u8);
        }
    }

    fn flush_deferred_overlap_sv_ins_sorted(
        &mut self,
        mut items: Vec<DeferredOverlapSvIns>,
        ensure_ref_cov: bool,
    ) {
        if items.is_empty() {
            return;
        }
        items.sort_by(|a, b| {
            (
                (
                    a.pos,
                    a.desc.as_str(),
                    a.tp,
                    a.tmpq.to_bits(),
                    a.mq.to_bits(),
                    a.nm.to_bits(),
                    a.mapq_u8,
                ),
                (
                    a.orient as u8,
                    a.tags.hp,
                    a.tags.ps,
                    a.tags.meth_sum,
                    a.tags.meth_cnt,
                    a.platform.map(crate::hybrid::PlatformTag::idx),
                ),
            )
                .cmp(&(
                    (
                        b.pos,
                        b.desc.as_str(),
                        b.tp,
                        b.tmpq.to_bits(),
                        b.mq.to_bits(),
                        b.nm.to_bits(),
                        b.mapq_u8,
                    ),
                    (
                        b.orient as u8,
                        b.tags.hp,
                        b.tags.ps,
                        b.tags.meth_sum,
                        b.tags.meth_cnt,
                        b.platform.map(crate::hybrid::PlatformTag::idx),
                    ),
                ))
        });
        for d in items {
            self.apply_deferred_overlap_sv_ins(d, ensure_ref_cov);
        }
    }

    fn finish_pending_overlap_sv_indels(&mut self) {
        if self.pending_overlap_mates.is_empty() {
            return;
        }
        let mut drained: Vec<DeferredOverlapSvIns> = Vec::new();
        for (_, mut bucket) in self.pending_overlap_mates.drain() {
            for mut mate in bucket.drain(..) {
                if !mate.deferred_sv_ins.is_empty() {
                    drained.append(&mut mate.deferred_sv_ins);
                }
            }
        }
        self.pending_overlap_count = 0;
        self.min_pending_expected_mate_pos = i32::MAX;
        self.max_pending_expected_mate_pos = i32::MIN;
        self.evict_watermark = MAX_PENDING_OVERLAP_MATES;
        self.flush_deferred_overlap_sv_ins_sorted(drained, true);
    }

    fn evict_stale_pending_overlap_mates(&mut self, cur_read_start: i32) {
        let pool = &mut self.overlap_mate_pool;
        let count = &mut self.pending_overlap_count;
        let mut new_min = i32::MAX;
        let mut new_max = i32::MIN;
        let mut evicted_sv_ins: Vec<DeferredOverlapSvIns> = Vec::new();
        self.pending_overlap_mates.retain(|_, bucket| {
            let mut idx = 0usize;
            while idx < bucket.len() {
                let Some(m_exp) = bucket.get(idx).map(|m| m.expected_mate_pos) else {
                    break;
                };
                if m_exp < cur_read_start {
                    let mut evicted = bucket.swap_remove(idx);
                    *count = count.saturating_sub(1);
                    if !evicted.deferred_sv_ins.is_empty() {
                        evicted_sv_ins.append(&mut evicted.deferred_sv_ins);
                    }
                    if pool.len() < MAX_PENDING_OVERLAP_MATES {
                        evicted.clear();
                        pool.push(evicted);
                    }
                } else {
                    if m_exp < new_min {
                        new_min = m_exp;
                    }
                    if m_exp > new_max {
                        new_max = m_exp;
                    }
                    idx += 1;
                }
            }
            !bucket.is_empty()
        });
        self.min_pending_expected_mate_pos = new_min;
        self.max_pending_expected_mate_pos = new_max;
        self.evict_watermark = self
            .pending_overlap_count
            .saturating_mul(2)
            .max(MAX_PENDING_OVERLAP_MATES);
        self.flush_deferred_overlap_sv_ins_sorted(evicted_sv_ins, true);
    }

    fn commit_read_overlap_observations(
        &mut self,
        record: &SamRecord,
        is_skipped_fwd: bool,
        pair_key: (i32, i32, u64),
        mate_alignment_start: i32,
        fwd_cov_at_overlap: Option<i32>,
    ) {
        let snv_len = self.scratch_overlap_snv.len();
        for idx in 0..snv_len {
            let Some(&(pos, base, delta)) = self.scratch_overlap_snv.get(idx) else {
                break;
            };
            if delta < 0 {
                for prev_idx in (0..idx).rev() {
                    if let Some((p, b, pd)) = self.scratch_overlap_snv.get_mut(prev_idx) {
                        if *p == pos && *b == base && *pd > 0 {
                            *pd = 0;
                            break;
                        }
                    }
                }
                if let Some((_, _, cur_d)) = self.scratch_overlap_snv.get_mut(idx) {
                    *cur_d = 0;
                }
            }
        }

        self.scratch_clean_snv.clear();
        for idx in 0..snv_len {
            let Some(&(pos, base, delta)) = self.scratch_overlap_snv.get(idx) else {
                break;
            };
            if delta > 0 {
                self.scratch_clean_snv.push((pos, base));
            }
        }
        self.scratch_overlap_snv.clear();
        self.scratch_clean_snv.sort_unstable();
        self.scratch_clean_snv.dedup();

        let matched_mate = if let Some(bucket) = self.pending_overlap_mates.get_mut(&pair_key) {
            let found_idx = bucket
                .iter()
                .rposition(|m| m.is_skipped_fwd != is_skipped_fwd && m.qname == record.name);
            if let Some(idx) = found_idx {
                let mate = bucket.swap_remove(idx);
                self.pending_overlap_count = self.pending_overlap_count.saturating_sub(1);
                if bucket.is_empty() {
                    self.pending_overlap_mates.remove(&pair_key);
                }
                if self.pending_overlap_count == 0 {
                    self.min_pending_expected_mate_pos = i32::MAX;
                    self.max_pending_expected_mate_pos = i32::MIN;
                    self.evict_watermark = MAX_PENDING_OVERLAP_MATES;
                } else if self.pending_overlap_count <= self.evict_watermark / 2 {
                    self.evict_watermark = self
                        .pending_overlap_count
                        .saturating_mul(2)
                        .max(MAX_PENDING_OVERLAP_MATES);
                }
                Some(mate)
            } else {
                None
            }
        } else {
            None
        };

        if let Some(mut mate) = matched_mate {
            let mut i = 0usize;
            let mut j = 0usize;
            while let (Some(&a), Some(&b)) = (self.scratch_clean_snv.get(i), mate.snvs.get(j)) {
                match a.cmp(&b) {
                    std::cmp::Ordering::Less => i += 1,
                    std::cmp::Ordering::Greater => j += 1,
                    std::cmp::Ordering::Equal => {
                        let (pos, base) = a;
                        let mut buf = [0u8; 4];
                        let key = allele_key(base, &mut buf);
                        if let Some(hv) = self
                            .non_insertion_variants
                            .get_mut(&pos)
                            .and_then(|vm| vm.map.get_mut(key))
                        {
                            rebalance_agreed_overlap_strand(hv);
                        }
                        i += 1;
                        j += 1;
                    }
                }
            }

            let desc_len = self.scratch_overlap_desc.len();
            for idx in 0..desc_len {
                let Some(&(pos, is_insertion, lo, hi)) = self.scratch_overlap_desc.get(idx) else {
                    break;
                };
                let Some(desc) = self.scratch_overlap_desc_buf.get(lo..hi) else {
                    continue;
                };
                let mut duplicate_on_self = false;
                for prev_idx in 0..idx {
                    if let Some(&(p_pos, p_ins, p_lo, p_hi)) =
                        self.scratch_overlap_desc.get(prev_idx)
                    {
                        if p_pos == pos
                            && p_ins == is_insertion
                            && self.scratch_overlap_desc_buf.get(p_lo..p_hi) == Some(desc)
                        {
                            duplicate_on_self = true;
                            break;
                        }
                    }
                }
                if duplicate_on_self {
                    continue;
                }

                let mut matched_desc = false;
                for m_idx in 0..mate.descs.len() {
                    let Some(&(m_pos, m_ins, m_lo, m_hi)) = mate.descs.get(m_idx) else {
                        break;
                    };
                    if m_lo <= m_hi
                        && m_pos == pos
                        && m_ins == is_insertion
                        && mate.desc_buf.get(m_lo..m_hi) == Some(desc)
                    {
                        if let Some(slot) = mate.descs.get_mut(m_idx) {
                            slot.2 = usize::MAX;
                        }
                        matched_desc = true;
                        break;
                    }
                }
                if matched_desc {
                    let target_map = if is_insertion {
                        &mut self.insertion_variants
                    } else {
                        &mut self.non_insertion_variants
                    };
                    if let Some(hv) = target_map.get_mut(&pos).and_then(|vm| vm.map.get_mut(desc)) {
                        rebalance_agreed_overlap_strand(hv);
                    }
                }
            }

            let fwd_deferred = if !is_skipped_fwd {
                std::mem::take(&mut mate.deferred_sv_ins)
            } else {
                std::mem::take(&mut self.scratch_deferred_sv_ins)
            };
            if !fwd_deferred.is_empty() {
                let rev_sv_ins = if !is_skipped_fwd {
                    std::mem::take(&mut self.scratch_rev_sv_ins)
                } else {
                    std::mem::take(&mut mate.rev_sv_ins)
                };
                for d in fwd_deferred {
                    if !rev_sv_ins.iter().any(|(r_pos, r_desc)| {
                        deferred_sv_ins_matches_rev(d.pos, d.desc.as_str(), *r_pos, r_desc.as_str())
                    }) {
                        self.apply_deferred_overlap_sv_ins(d, false);
                    }
                }
                if !is_skipped_fwd {
                    self.scratch_rev_sv_ins = rev_sv_ins;
                } else {
                    mate.rev_sv_ins = rev_sv_ins;
                }
            }

            if self.overlap_mate_pool.len() < MAX_PENDING_OVERLAP_MATES {
                mate.clear();
                self.overlap_mate_pool.push(mate);
            }
            self.scratch_clean_snv.clear();
            self.scratch_overlap_desc.clear();
            self.scratch_overlap_desc_buf.clear();
            self.scratch_deferred_sv_ins.clear();
            self.scratch_rev_sv_ins.clear();
            return;
        }

        let read_start = record
            .alignment_start
            .map_or(0, |p| i32::try_from(p.0).unwrap_or(i32::MAX));
        if mate_alignment_start >= read_start
            && (!self.scratch_clean_snv.is_empty()
                || !self.scratch_overlap_desc.is_empty()
                || !self.scratch_deferred_sv_ins.is_empty()
                || !self.scratch_rev_sv_ins.is_empty())
        {
            let mut mate = self
                .overlap_mate_pool
                .pop()
                .unwrap_or_else(PendingOverlapMate::new);
            mate.clear();
            mate.qname.extend_from_slice(&record.name);
            mate.is_skipped_fwd = is_skipped_fwd;
            mate.expected_mate_pos = mate_alignment_start;
            mate.fwd_min_cov_pos = if is_skipped_fwd {
                fwd_cov_at_overlap
            } else {
                None
            };
            std::mem::swap(&mut mate.snvs, &mut self.scratch_clean_snv);
            std::mem::swap(&mut mate.descs, &mut self.scratch_overlap_desc);
            std::mem::swap(&mut mate.desc_buf, &mut self.scratch_overlap_desc_buf);
            std::mem::swap(&mut mate.deferred_sv_ins, &mut self.scratch_deferred_sv_ins);
            std::mem::swap(&mut mate.rev_sv_ins, &mut self.scratch_rev_sv_ins);
            self.pending_overlap_mates
                .entry(pair_key)
                .or_default()
                .push(mate);
            self.pending_overlap_count = self.pending_overlap_count.saturating_add(1);
            if mate_alignment_start < self.min_pending_expected_mate_pos {
                self.min_pending_expected_mate_pos = mate_alignment_start;
            }
            if mate_alignment_start > self.max_pending_expected_mate_pos {
                self.max_pending_expected_mate_pos = mate_alignment_start;
            }
        } else {
            let orphan_sv_ins = std::mem::take(&mut self.scratch_deferred_sv_ins);
            self.flush_deferred_overlap_sv_ins_sorted(orphan_sv_ins, true);
            self.scratch_clean_snv.clear();
            self.scratch_overlap_desc.clear();
            self.scratch_overlap_desc_buf.clear();
            self.scratch_deferred_sv_ins.clear();
            self.scratch_rev_sv_ins.clear();
        }
    }

    #[expect(
        clippy::too_many_arguments,
        reason = "per-operator pileup helper borrows split CigarParser fields"
    )]
    fn process_deletion(
        &mut self,
        record: &SamRecord,
        query_seq: &[u8],
        query_qual: &[u8],
        cigar_elements: &[(u32, CigarKind)],
        ci: usize,
        direction: bool,
        phys_orient: crate::variations::ReadOrientation,
        lead_drained: usize,
        read_len_match_ins: i32,
        adjusted_nm: i32,
        start: &mut i32,
        read_pos_inc: &mut usize,
        read_pos_exc: &mut usize,
        offset: &mut u32,
        in_u_rebalance: bool,
        track_paired_rev: bool,
    ) -> usize {
        let cigar_element_len = cigar_elements.get(ci).map_or(0, |&(l, _)| l);
        let cel_i32 = i32::try_from(cigar_element_len).unwrap_or(i32::MAX);
        if self.skip_indel_next_to_intron(cigar_elements, ci) {
            *read_pos_exc += cigar_element_len as usize;
            return ci;
        }

        // F4 scratch: reuse take/put-back buffers instead of allocating per
        // deletion occurrence. Values identical; only allocation sites change.
        let mut desc_string = std::mem::take(&mut self.scratch_f4_desc);
        desc_string.clear();
        let _ = write!(desc_string, "-{cigar_element_len}");
        let mut sequence_to_append = std::mem::take(&mut self.scratch_f4_seg1);
        sequence_to_append.clear();
        let mut quality_of_segment_sb = std::mem::take(&mut self.scratch_f4_seg2);
        quality_of_segment_sb.clear();
        let quality_of_last_segment_before_del = if *read_pos_inc > 0 {
            query_qual.get(*read_pos_inc - 1).copied().unwrap_or(33)
        } else {
            33
        };
        let mut quality_of_segment = std::mem::take(&mut self.scratch_f4_qual);
        quality_of_segment.clear();

        let mut multoffs = 0;
        let mut multoffp = 0;
        let mut nmoff: i32 = 0;

        let mut next_ci = ci;

        if self.is_insertion_or_deletion_with_next_matched(cigar_elements, ci) {
            let m_len = cigar_elements.get(ci + 1).map_or(0, |&(l, _)| l as usize);
            let indel_len = cigar_elements.get(ci + 2).map_or(0, |&(l, _)| l as usize);
            let begin = *read_pos_inc;

            quality_of_segment_sb.clear();
            self.append_segments(
                query_seq,
                query_qual,
                cigar_elements,
                ci,
                &mut desc_string,
                &mut quality_of_segment_sb,
                m_len,
                indel_len,
                begin,
                false,
            );
            quality_of_segment.extend_from_slice(&quality_of_segment_sb);

            let is_next_next_del = cigar_elements
                .get(ci + 2)
                .is_some_and(|&(_, k)| k == CigarKind::Deletion);
            multoffs += m_len + if is_next_next_del { indel_len } else { 0 };
            multoffp += m_len + if !is_next_next_del { indel_len } else { 0 };

            if self.is_next_after_num_matched(cigar_elements, ci, 3) {
                if let Ok(vext) = usize::try_from(self.config.extension_nuc) {
                    let mut vsn = 0;
                    let tn = *read_pos_inc + multoffp;
                    let ts = start
                        .saturating_add(i32::try_from(multoffs).unwrap_or(i32::MAX))
                        .saturating_add(cel_i32);
                    let ci3_len = cigar_elements.get(ci + 3).map_or(0, |&(l, _)| l as usize);

                    let mut current_offset = 0;
                    for vi in 0..ci3_len {
                        if vsn > vext {
                            break;
                        }
                        let tn_idx = tn + vi;
                        let Some(&q_char) = query_seq.get(tn_idx) else {
                            break;
                        };
                        if q_char == b'N' || q_char == b'n' {
                            break;
                        }
                        if (query_qual
                            .get(tn_idx)
                            .copied()
                            .unwrap_or(33)
                            .saturating_sub(33) as f64)
                            < self.config.base_qual
                        {
                            break;
                        }
                        let ts_pos = ts.saturating_add(i32::try_from(vi).unwrap_or(i32::MAX));
                        if let Some(ref_ch) = self.get_ref_base(ts_pos as u32) {
                            if ref_ch == b'N' || ref_ch == b'n' {
                                break;
                            }
                            if q_char != ref_ch {
                                current_offset = vi + 1;
                                nmoff = nmoff.saturating_add(1);
                                vsn = 0;
                            } else {
                                vsn += 1;
                            }
                        }
                    }
                    if current_offset > 0 {
                        *offset = current_offset as u32;
                        if let Some(sub) = query_seq.get(tn..tn + current_offset) {
                            push_ascii_slice(&mut sequence_to_append, sub);
                        }
                        if let Some(sub) = query_qual.get(tn..tn + current_offset) {
                            quality_of_segment.extend_from_slice(sub);
                        }
                    }
                }
            }
            next_ci += 2;
        } else if self.is_next_insertion(cigar_elements, ci) {
            let ins_len = cigar_elements.get(ci + 1).map_or(0, |&(l, _)| l as usize);
            if let Some(sub) = query_seq.get(*read_pos_inc..*read_pos_inc + ins_len) {
                desc_string.push('^');
                push_ascii_slice(&mut desc_string, sub);
            }
            if let Some(sub) = query_qual.get(*read_pos_inc..*read_pos_inc + ins_len) {
                quality_of_segment.extend_from_slice(sub);
            }
            multoffp += ins_len;

            if self.is_next_after_num_matched(cigar_elements, ci, 2) {
                if let Ok(vext) = usize::try_from(self.config.extension_nuc) {
                    let m_len = cigar_elements.get(ci + 2).map_or(0, |&(l, _)| l as usize);
                    let mut vsn = 0;
                    let tn = *read_pos_inc + multoffp;
                    let ts = start.saturating_add(cel_i32);

                    let mut current_offset = 0;
                    for vi in 0..m_len {
                        if vsn > vext {
                            break;
                        }
                        let tn_idx = tn + vi;
                        let Some(&q_char) = query_seq.get(tn_idx) else {
                            break;
                        };
                        if q_char == b'N' || q_char == b'n' {
                            break;
                        }
                        if (query_qual
                            .get(tn_idx)
                            .copied()
                            .unwrap_or(33)
                            .saturating_sub(33) as f64)
                            < self.config.base_qual
                        {
                            break;
                        }
                        let ts_pos = ts.saturating_add(i32::try_from(vi).unwrap_or(i32::MAX));
                        if let Some(ref_ch) = self.get_ref_base(ts_pos as u32) {
                            if ref_ch == b'N' || ref_ch == b'n' {
                                break;
                            }
                            if q_char != ref_ch {
                                current_offset = vi + 1;
                                nmoff = nmoff.saturating_add(1);
                                vsn = 0;
                            } else {
                                vsn += 1;
                            }
                        }
                    }
                    if current_offset > 0 {
                        *offset = current_offset as u32;
                        if let Some(sub) = query_seq.get(tn..tn + current_offset) {
                            push_ascii_slice(&mut sequence_to_append, sub);
                        }
                        if let Some(sub) = query_qual.get(tn..tn + current_offset) {
                            quality_of_segment.extend_from_slice(sub);
                        }
                    }
                }
            }
            next_ci += 1;
        } else {
            if self.is_next_matched(cigar_elements, ci) {
                if let Ok(vext) = usize::try_from(self.config.extension_nuc) {
                    let m_len = cigar_elements.get(ci + 1).map_or(0, |&(l, _)| l as usize);
                    let mut vsn = 0;

                    let mut current_offset = 0;
                    for vi in 0..m_len {
                        if vsn > vext {
                            break;
                        }
                        let idx = *read_pos_inc + vi;
                        let Some(&q_char) = query_seq.get(idx) else {
                            break;
                        };
                        if q_char == b'N' || q_char == b'n' {
                            break;
                        }
                        if (query_qual
                            .get(idx)
                            .copied()
                            .unwrap_or(33)
                            .saturating_sub(33) as f64)
                            < self.config.base_qual
                        {
                            break;
                        }
                        let ts_pos = start
                            .saturating_add(cel_i32)
                            .saturating_add(i32::try_from(vi).unwrap_or(i32::MAX));
                        if let Some(ref_ch) = self.get_ref_base(ts_pos as u32) {
                            if ref_ch == b'N' || ref_ch == b'n' {
                                break;
                            }
                            if q_char != ref_ch {
                                current_offset = vi + 1;
                                nmoff = nmoff.saturating_add(1);
                                vsn = 0;
                            } else {
                                vsn += 1;
                            }
                        }
                    }
                    if current_offset > 0 {
                        *offset = current_offset as u32;
                        if let Some(sub) =
                            query_seq.get(*read_pos_inc..*read_pos_inc + current_offset)
                        {
                            push_ascii_slice(&mut sequence_to_append, sub);
                        }
                        if let Some(sub) =
                            query_qual.get(*read_pos_inc..*read_pos_inc + current_offset)
                        {
                            quality_of_segment.extend_from_slice(sub);
                        }
                    }
                }
            }
        }

        if *offset > 0 {
            desc_string.push('&');
            desc_string.push_str(&sequence_to_append);
        }

        let next_q_idx = *read_pos_inc + *offset as usize;
        if next_q_idx >= query_qual.len() {
            quality_of_segment.push(quality_of_last_segment_before_del);
        } else {
            let quality_of_segment_with_offset = query_qual.get(next_q_idx).copied().unwrap_or(33);
            let best_qual = if quality_of_last_segment_before_del > quality_of_segment_with_offset {
                quality_of_last_segment_before_del
            } else {
                quality_of_segment_with_offset
            };
            quality_of_segment.push(best_qual);
        }

        let region_start = i32::try_from(self.region.start.0).unwrap_or(i32::MAX);
        let region_end = i32::try_from(self.region.end.0).unwrap_or(i32::MAX);
        if *start >= region_start && *start <= region_end {
            if !in_u_rebalance {
                let del_q_start = read_pos_inc.saturating_sub(1);
                let del_q_end = read_pos_inc
                    .saturating_add(multoffp)
                    .saturating_add(*offset as usize)
                    .min(query_seq.len().saturating_sub(1))
                    .max(del_q_start);
                let del_orient = classify_span_orientation(
                    record,
                    self.config,
                    phys_orient,
                    lead_drained,
                    del_q_start,
                    del_q_end,
                );
                let tags = self.read_locus_tags(*start, Some(record));
                self.add_variation_for_deletion(
                    record.mapping_quality.unwrap_or(0) as i32,
                    adjusted_nm,
                    direction,
                    del_orient,
                    tags,
                    read_len_match_ins,
                    &desc_string,
                    &quality_of_segment,
                    nmoff,
                    *start,
                    i32::try_from(*read_pos_exc).unwrap_or(i32::MAX),
                    cigar_element_len,
                );
            }
            if in_u_rebalance || track_paired_rev {
                let mut tmpq = 0.0;
                if !quality_of_segment.is_empty() {
                    for &b in &quality_of_segment {
                        tmpq += b.saturating_sub(33) as f64;
                    }
                    tmpq /= quality_of_segment.len() as f64;
                }
                if tmpq >= self.config.base_qual {
                    self.record_overlap_desc(*start, false, &desc_string);
                }
            }
        } else if !in_u_rebalance
            && self.split_parent_start.is_some_and(|orig_s| {
                *start >= i32::try_from(orig_s.0).unwrap_or(i32::MAX) && *start < region_start
            })
        {
            let first = i64::from(*start).max(i64::from(region_start));
            let last =
                (i64::from(*start) + i64::from(cigar_element_len) - 1).min(i64::from(region_end));
            if first <= last {
                self.record_deletion_ref_coverage(first, last);
            }
        }

        *start = start
            .saturating_add(cel_i32)
            .saturating_add(i32::try_from(*offset).unwrap_or(i32::MAX))
            .saturating_add(i32::try_from(multoffs).unwrap_or(i32::MAX));
        *read_pos_inc += *offset as usize + multoffp;
        *read_pos_exc += *offset as usize + multoffp;

        // F4 put-back: buffers refilled on next call.
        self.scratch_f4_desc = desc_string;
        self.scratch_f4_seg1 = sequence_to_append;
        self.scratch_f4_qual = quality_of_segment;
        self.scratch_f4_seg2 = quality_of_segment_sb;

        next_ci
    }

    #[expect(
        clippy::too_many_arguments,
        reason = "per-operator pileup helper borrows split CigarParser fields"
    )]
    fn process_insertion(
        &mut self,
        record: &SamRecord,
        query_seq: &[u8],
        query_qual: &[u8],
        cigar_elements: &[(u32, CigarKind)],
        ci: usize,
        direction: bool,
        phys_orient: crate::variations::ReadOrientation,
        lead_drained: usize,
        read_len_match_ins: i32,
        adjusted_nm: i32,
        start: &mut i32,
        read_pos_inc: &mut usize,
        read_pos_exc: &mut usize,
        offset: &mut u32,
        position: i32,
        in_u_rebalance: bool,
        track_paired_rev: bool,
        mate_alignment_start: i32,
        read_min_cov_pos: &mut Option<i32>,
    ) -> usize {
        let cigar_element_len = cigar_elements.get(ci).map_or(0, |&(l, _)| l);
        if self.skip_indel_next_to_intron(cigar_elements, ci) {
            *read_pos_inc += cigar_element_len as usize;
            return ci;
        }

        // F4 scratch: reuse take/put-back buffers instead of allocating per
        // insertion occurrence. Values identical; only allocation sites change.
        let mut desc_string = std::mem::take(&mut self.scratch_f4_desc);
        desc_string.clear();
        if let Some(sub) = query_seq.get(*read_pos_inc..*read_pos_inc + cigar_element_len as usize)
        {
            push_ascii_slice(&mut desc_string, sub);
        }

        let mut quality_string = std::mem::take(&mut self.scratch_f4_qual);
        quality_string.clear();
        if let Some(sub) = query_qual.get(*read_pos_inc..*read_pos_inc + cigar_element_len as usize)
        {
            quality_string.extend_from_slice(sub);
        }

        let mut ss = std::mem::take(&mut self.scratch_f4_seg1);
        ss.clear();
        let mut quality_segment_sb = std::mem::take(&mut self.scratch_f4_seg2);
        quality_segment_sb.clear();
        let mut multoffs = 0;
        let mut multoffp = 0;
        let mut nmoff: i32 = 0;

        let mut next_ci = ci;

        if self.is_insertion_or_deletion_with_next_matched(cigar_elements, ci) {
            let m_len = cigar_elements.get(ci + 1).map_or(0, |&(l, _)| l as usize);
            let indel_len = cigar_elements.get(ci + 2).map_or(0, |&(l, _)| l as usize);
            let begin = *read_pos_inc + cigar_element_len as usize;

            quality_segment_sb.clear();
            self.append_segments(
                query_seq,
                query_qual,
                cigar_elements,
                ci,
                &mut desc_string,
                &mut quality_segment_sb,
                m_len,
                indel_len,
                begin,
                true,
            );
            quality_string.extend_from_slice(&quality_segment_sb);

            let is_next_next_del = cigar_elements
                .get(ci + 2)
                .is_some_and(|&(_, k)| k == CigarKind::Deletion);
            multoffs += m_len + if is_next_next_del { indel_len } else { 0 };
            multoffp += m_len + if !is_next_next_del { indel_len } else { 0 };

            let ci6 = cigar_elements.get(ci + 3).map_or(0, |&(l, _)| l as usize);
            if ci6 != 0
                && cigar_elements
                    .get(ci + 3)
                    .is_some_and(|&(_, k)| k == CigarKind::Match)
            {
                let offset_read_pos = *read_pos_inc + cigar_element_len as usize + multoffp;
                let multoffs_i32 = i32::try_from(multoffs).unwrap_or(i32::MAX);
                let (found_offset, _) = self.find_offset(
                    start.saturating_add(multoffs_i32),
                    offset_read_pos,
                    ci6,
                    query_seq,
                    query_qual,
                );
                *offset = found_offset as u32;
                if found_offset > 0 {
                    if let Some(sub) =
                        query_seq.get(offset_read_pos..offset_read_pos + found_offset)
                    {
                        push_ascii_slice(&mut ss, sub);
                    }
                    if let Some(sub) =
                        query_qual.get(offset_read_pos..offset_read_pos + found_offset)
                    {
                        quality_string.extend_from_slice(sub);
                    }
                    if !in_u_rebalance {
                        for osi in 0..(found_offset as i32) {
                            let cov_pos = start.saturating_add(multoffs_i32).saturating_add(osi);
                            inc_cnt(&mut self.ref_coverage, cov_pos, 1);
                            self.record_hybrid_ref(cov_pos, 1);
                        }
                    }
                }
            }
            next_ci += 2;
        } else {
            if self.is_next_matched(cigar_elements, ci) {
                if let Ok(vext) = usize::try_from(self.config.extension_nuc) {
                    let mut vsn = 0;
                    let m_len = cigar_elements.get(ci + 1).map_or(0, |&(l, _)| l as usize);

                    let mut current_offset = 0;
                    for vi in 0..m_len {
                        if vsn > vext {
                            break;
                        }
                        let idx = *read_pos_inc + cigar_element_len as usize + vi;
                        let Some(&q_char) = query_seq.get(idx) else {
                            break;
                        };
                        if q_char == b'N' || q_char == b'n' {
                            break;
                        }
                        if (query_qual
                            .get(idx)
                            .copied()
                            .unwrap_or(33)
                            .saturating_sub(33) as f64)
                            < self.config.base_qual
                        {
                            break;
                        }
                        let ts_pos = start.saturating_add(i32::try_from(vi).unwrap_or(i32::MAX));
                        if let Some(ref_ch) = self.get_ref_base(ts_pos as u32) {
                            if q_char != ref_ch {
                                current_offset = vi + 1;
                                nmoff = nmoff.saturating_add(1);
                                vsn = 0;
                            } else {
                                vsn += 1;
                            }
                        }
                    }
                    if current_offset > 0 {
                        *offset = current_offset as u32;
                        if let Some(sub) = query_seq.get(
                            *read_pos_inc + cigar_element_len as usize
                                ..*read_pos_inc + cigar_element_len as usize + current_offset,
                        ) {
                            push_ascii_slice(&mut ss, sub);
                        }
                        if let Some(sub) = query_qual.get(
                            *read_pos_inc + cigar_element_len as usize
                                ..*read_pos_inc + cigar_element_len as usize + current_offset,
                        ) {
                            quality_string.extend_from_slice(sub);
                        }
                        if !in_u_rebalance {
                            for osi in 0..current_offset {
                                let cov_pos =
                                    start.saturating_add(i32::try_from(osi).unwrap_or(i32::MAX));
                                inc_cnt(&mut self.ref_coverage, cov_pos, 1);
                                self.record_hybrid_ref(cov_pos, 1);
                            }
                            let cov_p = *start;
                            *read_min_cov_pos =
                                Some(read_min_cov_pos.map_or(cov_p, |m| m.min(cov_p)));
                        }
                    }
                }
            }
        }

        if *offset > 0 {
            desc_string.push('&');
            desc_string.push_str(&ss);
        }

        let region_start = i32::try_from(self.region.start.0).unwrap_or(i32::MAX);
        let region_end = i32::try_from(self.region.end.0).unwrap_or(i32::MAX);
        if start.saturating_sub(1) >= region_start
            && start.saturating_sub(1) <= region_end
            && !desc_string.contains('N')
            && !desc_string.contains('n')
        {
            let mut insertion_position = start.saturating_sub(1);
            if desc_string
                .bytes()
                .all(|b| matches!(b, b'A' | b'T' | b'G' | b'C'))
                && !desc_string.is_empty()
            {
                let (adjusted_insertion_position, split_idx) = crate::realign::adj_ins_pos_slice(
                    insertion_position,
                    desc_string.as_bytes(),
                    &self.reference,
                    &self.region.chr,
                );

                if adjusted_insertion_position != insertion_position
                    && (*read_pos_inc as i64)
                        - 1
                        - (i64::from(*start) - 1 - i64::from(adjusted_insertion_position))
                        > 0
                {
                    insertion_position = adjusted_insertion_position;
                    if split_idx > 0 {
                        if let (Some(tail), Some(head)) =
                            (desc_string.get(split_idx..), desc_string.get(..split_idx))
                        {
                            ss.clear();
                            ss.push_str(tail);
                            ss.push_str(head);
                            std::mem::swap(&mut desc_string, &mut ss);
                        }
                    }
                }
            }

            ss.clear();
            ss.push('+');
            ss.push_str(&desc_string);

            let mut tmpq = 0.0;
            if !quality_string.is_empty() {
                for &b in &quality_string {
                    tmpq += b.saturating_sub(33) as f64;
                }
                tmpq /= quality_string.len() as f64;
            }

            if in_u_rebalance {
                if tmpq >= self.config.base_qual {
                    self.record_overlap_desc(insertion_position, true, ss.as_str());
                }
                if self.config.sv_mode.is_new_engine()
                    && !self.config.no_sv
                    && (cigar_element_len as usize) >= OVERLAP_U_SV_INDEL_RESCUE_MIN_BP
                    && tmpq >= self.config.base_qual
                    && insertion_position >= region_start
                    && insertion_position <= region_end
                {
                    let index_of_insertion_in_query_sequence = (*read_pos_inc as i64)
                        - 1
                        - (i64::from(*start) - 1 - i64::from(insertion_position));
                    let anchor_q = usize::try_from(index_of_insertion_in_query_sequence.max(0))
                        .unwrap_or(*read_pos_inc)
                        .min(*read_pos_inc);
                    let ins_end_excl = read_pos_inc
                        .saturating_add(cigar_element_len as usize)
                        .saturating_add(multoffp)
                        .saturating_add(*offset as usize);
                    let ins_q_end = ins_end_excl.saturating_sub(1).max(anchor_q);
                    let ins_orient = classify_span_orientation(
                        record,
                        self.config,
                        phys_orient,
                        lead_drained,
                        anchor_q,
                        ins_q_end,
                    );
                    let ins_tags = self.read_locus_tags(insertion_position, Some(record));
                    let rpe = i32::try_from(*read_pos_exc).unwrap_or(i32::MAX);
                    let dist_from_end = read_len_match_ins.saturating_sub(rpe);
                    let tp_raw = if rpe < dist_from_end {
                        rpe.saturating_add(1)
                    } else {
                        dist_from_end
                    };
                    let tp = clamp_tp_unanchored_splice(tp_raw, rpe, &self.scratch_unanchored_n);
                    self.scratch_deferred_sv_ins.push(DeferredOverlapSvIns {
                        pos: insertion_position,
                        desc: ss.clone(),
                        tp,
                        tmpq,
                        mq: record.mapping_quality.unwrap_or(0) as f64,
                        nm: adjusted_nm.wrapping_sub(nmoff) as f64,
                        orient: ins_orient,
                        tags: ins_tags,
                        platform: self.cur_read_platform,
                        mapq_u8: self.cur_read_mapq,
                        needs_ref_cov: insertion_position >= mate_alignment_start,
                    });
                }
                let index_of_insertion_in_query_sequence = (*read_pos_inc as i64)
                    - 1
                    - (i64::from(*start) - 1 - i64::from(insertion_position));
                if insertion_position > position && insertion_position >= mate_alignment_start {
                    if let Ok(ins_q_idx) = usize::try_from(index_of_insertion_in_query_sequence) {
                        if let Some(sub_base) = query_seq.get(ins_q_idx).copied() {
                            if let Some(ref_ch) = u32::try_from(insertion_position)
                                .ok()
                                .and_then(|pos| self.get_ref_base(pos))
                            {
                                if sub_base == ref_ch && sub_base != b'+' {
                                    self.record_overlap_snv(insertion_position, sub_base, -1);
                                }
                            }
                        }
                    }
                }
                if ci == 1
                    && cigar_elements
                        .first()
                        .is_some_and(|&(_, k)| k == CigarKind::SoftClip || k == CigarKind::HardClip)
                {
                    if let Some(ref_base_char) = self.get_ref_base(insertion_position as u32) {
                        if ref_base_char != b'+'
                            && insertion_position >= region_start
                            && insertion_position <= region_end
                        {
                            self.record_overlap_snv(insertion_position, ref_base_char, 1);
                        }
                    }
                }
            } else {
                let index_of_insertion_in_query_sequence = (*read_pos_inc as i64)
                    - 1
                    - (i64::from(*start) - 1 - i64::from(insertion_position));
                let anchor_q = usize::try_from(index_of_insertion_in_query_sequence.max(0))
                    .unwrap_or(*read_pos_inc)
                    .min(*read_pos_inc);
                let ins_end_excl = read_pos_inc
                    .saturating_add(cigar_element_len as usize)
                    .saturating_add(multoffp)
                    .saturating_add(*offset as usize);
                let ins_q_end = ins_end_excl.saturating_sub(1).max(anchor_q);
                let ins_orient = classify_span_orientation(
                    record,
                    self.config,
                    phys_orient,
                    lead_drained,
                    anchor_q,
                    ins_q_end,
                );
                let ins_tags = self.read_locus_tags(insertion_position, Some(record));
                increment(
                    &mut self.position_to_insertion_count,
                    insertion_position,
                    ss.as_str(),
                );

                let hv = get_variation(
                    &mut self.insertion_variants,
                    insertion_position,
                    ss.as_str(),
                );
                hv.inc_dir(direction);
                crate::variations::util::inc_orientation(hv, ins_orient);
                crate::variations::util::apply_locus_tags(hv, ins_tags);
                hv.cnt = hv.cnt.saturating_add(1);

                let rpe = i32::try_from(*read_pos_exc).unwrap_or(i32::MAX);
                let dist_from_end = read_len_match_ins.saturating_sub(rpe);
                let tp_raw = if rpe < dist_from_end {
                    rpe.saturating_add(1)
                } else {
                    dist_from_end
                };
                let tp = clamp_tp_unanchored_splice(tp_raw, rpe, &self.scratch_unanchored_n);

                if !hv.pstd && hv.pp != 0 && tp != hv.pp {
                    hv.pstd = true;
                }
                if !hv.qstd && hv.pq != 0.0 && tmpq != hv.pq {
                    hv.qstd = true;
                }
                hv.push_pos_qual(tp as f64, tmpq);
                hv.mqmean += record.mapping_quality.unwrap_or(0) as f64;
                hv.pp = tp;
                hv.pq = tmpq;
                if tmpq >= self.config.base_qual {
                    hv.hicnt = hv.hicnt.saturating_add(1);
                } else {
                    hv.locnt = hv.locnt.saturating_add(1);
                }
                hv.nm += adjusted_nm.wrapping_sub(nmoff) as f64;
                let (hv_pstd, hv_qstd) = (hv.pstd, hv.qstd);
                self.record_hybrid_alt(true, insertion_position, ss.as_str());
                if track_paired_rev && tmpq >= self.config.base_qual {
                    self.record_overlap_desc(insertion_position, true, ss.as_str());
                }
                if track_paired_rev
                    && self.config.sv_mode.is_new_engine()
                    && !self.config.no_sv
                    && (cigar_element_len as usize) >= OVERLAP_U_SV_INDEL_RESCUE_MIN_BP
                {
                    self.scratch_rev_sv_ins
                        .push((insertion_position, ss.clone()));
                }

                if insertion_position > position {
                    if let Ok(ins_q_idx) = usize::try_from(index_of_insertion_in_query_sequence) {
                        if let Some(sub_base) = query_seq.get(ins_q_idx).copied() {
                            if let Some(ref_ch) = u32::try_from(insertion_position)
                                .ok()
                                .and_then(|pos| self.get_ref_base(pos))
                            {
                                if sub_base == ref_ch {
                                    let base_qual_val = query_qual
                                        .get(ins_q_idx)
                                        .copied()
                                        .unwrap_or(33)
                                        .saturating_sub(33)
                                        as f64;
                                    let sub_orient = classify_span_orientation(
                                        record,
                                        self.config,
                                        phys_orient,
                                        lead_drained,
                                        ins_q_idx,
                                        ins_q_idx,
                                    );
                                    if let Some(tv) = get_variation_maybe(
                                        &mut self.non_insertion_variants,
                                        insertion_position,
                                        Some(sub_base),
                                    ) {
                                        crate::variations::util::sub_cnt(
                                            tv,
                                            direction,
                                            tp,
                                            base_qual_val,
                                            record.mapping_quality.unwrap_or(0) as i32,
                                            adjusted_nm.wrapping_sub(nmoff) as f64,
                                            self.config.base_qual,
                                            sub_orient,
                                        );
                                        crate::variations::util::unapply_locus_tags(tv, ins_tags);
                                        if track_paired_rev && sub_base != b'+' {
                                            self.record_overlap_snv(
                                                insertion_position,
                                                sub_base,
                                                -1,
                                            );
                                        }
                                    }
                                }
                            }
                        }
                    }
                }

                if ci == 1
                    && cigar_elements
                        .first()
                        .is_some_and(|&(_, k)| k == CigarKind::SoftClip || k == CigarKind::HardClip)
                {
                    if let Some(ref_base_char) = self.get_ref_base(insertion_position as u32) {
                        let mut buf = [0u8; 4];
                        let ref_base_str = allele_key(ref_base_char, &mut buf);
                        let ttref = get_variation(
                            &mut self.non_insertion_variants,
                            insertion_position,
                            ref_base_str,
                        );
                        ttref.inc_dir(direction);
                        crate::variations::util::inc_orientation(ttref, ins_orient);
                        crate::variations::util::apply_locus_tags(ttref, ins_tags);
                        ttref.cnt = ttref.cnt.saturating_add(1);
                        ttref.pstd = hv_pstd;
                        ttref.qstd = hv_qstd;
                        ttref.push_pos_qual(tp as f64, tmpq);
                        ttref.mqmean += record.mapping_quality.unwrap_or(0) as f64;
                        ttref.pp = tp;
                        ttref.pq = tmpq;
                        ttref.nm += adjusted_nm.wrapping_sub(nmoff) as f64;
                        inc_cnt(&mut self.ref_coverage, insertion_position, 1);
                        self.record_hybrid_ref(insertion_position, 1);
                        self.record_hybrid_alt(false, insertion_position, ref_base_str);
                        *read_min_cov_pos = Some(
                            read_min_cov_pos
                                .map_or(insertion_position, |m| m.min(insertion_position)),
                        );
                        if track_paired_rev
                            && ref_base_char != b'+'
                            && insertion_position >= region_start
                            && insertion_position <= region_end
                        {
                            self.record_overlap_snv(insertion_position, ref_base_char, 1);
                        }
                    }
                }
            }
        }

        if multoffs > 0 {
            *read_min_cov_pos = if !in_u_rebalance && *offset > 0 {
                Some(start.saturating_add(i32::try_from(multoffs).unwrap_or(i32::MAX)))
            } else {
                None
            };
        }
        *read_pos_inc += cigar_element_len as usize + *offset as usize + multoffp;
        *read_pos_exc += cigar_element_len as usize + *offset as usize + multoffp;
        *start = start
            .saturating_add(i32::try_from(*offset).unwrap_or(i32::MAX))
            .saturating_add(i32::try_from(multoffs).unwrap_or(i32::MAX));

        // F4 put-back: buffers refilled on next call.
        self.scratch_f4_desc = desc_string;
        self.scratch_f4_qual = quality_string;
        self.scratch_f4_seg1 = ss;
        self.scratch_f4_seg2 = quality_segment_sb;

        next_ci
    }

    #[expect(
        clippy::too_many_arguments,
        reason = "ports CigarParser 5' soft-clip high-quality recording parameters plus ReadOrientation"
    )]
    fn sclip5_high_quality_processing(
        &mut self,
        record: &SamRecord,
        query_sequence: &[u8],
        mapping_quality: i32,
        query_quality: &[u8],
        number_of_mismatches: i32,
        dir: bool,
        phys_orient: crate::variations::ReadOrientation,
        lead_drained: usize,
        tags: crate::variations::util::ReadLocusTags,
        sum_of_read_qualities: i64,
        number_of_high_quality_bases: i32,
        number_of_low_quality_bases: i32,
        start: i32,
        cigar_element_len: u32,
    ) {
        let region_start = i32::try_from(self.region.start.0).unwrap_or(i32::MAX);
        let region_end = i32::try_from(self.region.end.0).unwrap_or(i32::MAX);
        let is_hybrid_rna = self.config.hybrid_active()
            && self.cur_read_platform == Some(crate::hybrid::PlatformTag::Rna);
        if cigar_element_len > 0
            && number_of_high_quality_bases >= 1
            && number_of_high_quality_bases > number_of_low_quality_bases
            && start >= region_start
            && start <= region_end
            && !is_hybrid_rna
        {
            let sclip = self
                .soft_clips_5_end
                .entry(start)
                .or_insert_with(Sclip::new);
            let cigar_len_i32 = i32::try_from(cigar_element_len).unwrap_or(i32::MAX);
            let record_hq_cap = if self.config.effective_long_read_mode() {
                number_of_high_quality_bases.min(MAX_LONG_READ_SCLIP_BASES as i32)
            } else {
                number_of_high_quality_bases
            };
            let mut si = cigar_len_i32.saturating_sub(1);
            while cigar_len_i32.saturating_sub(si) <= record_hq_cap {
                let Ok(si_usize) = usize::try_from(si) else {
                    break;
                };
                let Some(&ch) = query_sequence.get(si_usize) else {
                    break;
                };
                let idx = cigar_len_i32.saturating_sub(1).saturating_sub(si);

                let cnts = sclip.nt.entry(idx).or_default();
                let nt_cnt = cnts.entry(ch).or_default();
                *nt_cnt = nt_cnt.saturating_add(1);

                let base_orient = classify_span_orientation(
                    record,
                    self.config,
                    phys_orient,
                    lead_drained,
                    si_usize,
                    si_usize,
                );
                let seq_variation = get_variation_from_seq(sclip, idx, ch);
                crate::variations::util::add_cnt(
                    seq_variation,
                    dir,
                    si.saturating_sub(cigar_len_i32.saturating_sub(number_of_high_quality_bases)),
                    qual_phred(&query_quality, si_usize),
                    mapping_quality,
                    number_of_mismatches as f64,
                    self.config.base_qual,
                    base_orient,
                );
                crate::variations::util::apply_locus_tags(seq_variation, tags);
                si -= 1;
            }
            let hq_q_hi = (cigar_element_len as usize).saturating_sub(1);
            let hq_q_lo = (cigar_element_len as usize)
                .saturating_sub(record_hq_cap.max(1) as usize)
                .min(hq_q_hi);
            let clip_orient = classify_span_orientation(
                record,
                self.config,
                phys_orient,
                lead_drained,
                hq_q_lo,
                hq_q_hi,
            );
            crate::variations::util::add_cnt(
                &mut sclip.variation,
                dir,
                cigar_len_i32,
                sum_of_read_qualities as f64 / number_of_high_quality_bases as f64,
                mapping_quality,
                number_of_mismatches as f64,
                self.config.base_qual,
                clip_orient,
            );
            crate::variations::util::apply_locus_tags(&mut sclip.variation, tags);
        }
    }

    #[expect(
        clippy::too_many_arguments,
        reason = "ports CigarParser 3' soft-clip high-quality recording parameters plus ReadOrientation"
    )]
    fn sclip3_high_quality_processing(
        &mut self,
        record: &SamRecord,
        query_sequence: &[u8],
        mapping_quality: i32,
        query_quality: &[u8],
        number_of_mismatches: i32,
        dir: bool,
        phys_orient: crate::variations::ReadOrientation,
        lead_drained: usize,
        tags: crate::variations::util::ReadLocusTags,
        sum_of_read_qualities: i64,
        number_of_high_quality_bases: i32,
        number_of_low_quality_bases: i32,
        start: i32,
        cigar_element_len: u32,
        read_pos_inc: usize,
    ) {
        let region_start = i32::try_from(self.region.start.0).unwrap_or(i32::MAX);
        let region_end = i32::try_from(self.region.end.0).unwrap_or(i32::MAX);
        let is_hybrid_rna = self.config.hybrid_active()
            && self.cur_read_platform == Some(crate::hybrid::PlatformTag::Rna);
        if number_of_high_quality_bases >= 1
            && number_of_high_quality_bases > number_of_low_quality_bases
            && start >= region_start
            && start <= region_end
            && !is_hybrid_rna
        {
            let sclip = self
                .soft_clips_3_end
                .entry(start)
                .or_insert_with(Sclip::new);
            let record_hq_cap = if self.config.effective_long_read_mode() {
                (number_of_high_quality_bases as usize).min(MAX_LONG_READ_SCLIP_BASES)
            } else {
                number_of_high_quality_bases as usize
            };
            for si in 0..record_hq_cap {
                let idx = read_pos_inc.saturating_add(si);
                let Some(&ch) = query_sequence.get(idx) else {
                    break;
                };
                let si_i32 = i32::try_from(si).unwrap_or(i32::MAX);

                let cnts = sclip.nt.entry(si_i32).or_default();
                let nt_cnt = cnts.entry(ch).or_default();
                *nt_cnt = nt_cnt.saturating_add(1);

                let base_orient = classify_span_orientation(
                    record,
                    self.config,
                    phys_orient,
                    lead_drained,
                    idx,
                    idx,
                );
                let seq_variation = get_variation_from_seq(sclip, si_i32, ch);
                crate::variations::util::add_cnt(
                    seq_variation,
                    dir,
                    number_of_high_quality_bases.saturating_sub(si_i32),
                    qual_phred(&query_quality, idx),
                    mapping_quality,
                    number_of_mismatches as f64,
                    self.config.base_qual,
                    base_orient,
                );
                crate::variations::util::apply_locus_tags(seq_variation, tags);
            }
            let hq_q_hi = read_pos_inc.saturating_add(record_hq_cap.saturating_sub(1));
            let clip_orient = classify_span_orientation(
                record,
                self.config,
                phys_orient,
                lead_drained,
                read_pos_inc,
                hq_q_hi,
            );
            crate::variations::util::add_cnt(
                &mut sclip.variation,
                dir,
                i32::try_from(cigar_element_len).unwrap_or(i32::MAX),
                sum_of_read_qualities as f64 / number_of_high_quality_bases as f64,
                mapping_quality,
                number_of_mismatches as f64,
                self.config.base_qual,
                clip_orient,
            );
            crate::variations::util::apply_locus_tags(&mut sclip.variation, tags);
        }
    }

    #[expect(
        clippy::too_many_arguments,
        reason = "per-operator pileup helper borrows split CigarParser fields"
    )]
    fn process_soft_clip(
        &mut self,
        record: &SamRecord,
        query_seq: &[u8],
        query_qual: &[u8],
        cigar_elements: &[(u32, CigarKind)],
        direction: bool,
        phys_orient: crate::variations::ReadOrientation,
        lead_drained: usize,
        _read_len_match_ins: i32,
        total_length_including_soft_clipped: i32,
        adjusted_nm: i32,
        ci: usize,
        start: &mut i32,
        read_pos_inc: &mut usize,
        read_pos_exc: &mut usize,
        offset: &mut u32,
        position: i32,
        track_paired_rev: bool,
    ) -> Option<i32> {
        let mut walked_5p: Option<i32> = None;
        let cigar_element_len = cigar_elements.get(ci).map_or(0, |&(l, _)| l);
        let region_start = i32::try_from(self.region.start.0).unwrap_or(i32::MAX);
        let region_end = i32::try_from(self.region.end.0).unwrap_or(i32::MAX);
        let eff_max_rl = self.config.effective_realign_window(self.max_read_length);

        if ci == 0 {
            if !self.config.chimeric {
                // ports CigarParser.java:1110-1128: the SEED_1 branch runs whenever
                // there is no SA tag, including clips >= 20 without one.
                if cigar_element_len >= 20 && record.sa.is_some() {
                    if let Some(sa_tag_string) = &record.sa {
                        if crate::cigar::modify::is_read_chimeric_with_sa(
                            record,
                            position,
                            sa_tag_string,
                            direction,
                            true,
                            eff_max_rl,
                            self.config.verbose,
                        ) {
                            *read_pos_inc += cigar_element_len as usize;
                            *offset = 0;
                            *start = position;
                            return None;
                        }
                    }
                } else if cigar_element_len as usize >= 17 {
                    if let Some(reverse_complemented_seed) =
                        reverse_complement_seed17(record, 0, cigar_element_len as usize, true)
                    {
                        if let Some([pos0]) = self
                            .reference
                            .seed
                            .get(reverse_complemented_seed.as_slice())
                        {
                            if (i64::from(*start) - i64::from(*pos0)).abs()
                                < 2 * i64::from(eff_max_rl)
                            {
                                *read_pos_inc += cigar_element_len as usize;
                                *offset = 0;
                                *start = position;
                                if self.config.verbose {
                                    let sequence = get_reverse_complemented_sequence(
                                        record,
                                        0,
                                        cigar_element_len as usize,
                                    );
                                    crate::verbose_eprintln!(
                                        "{} at 5' is a chimeric at {} by SEED 17",
                                        crate::util::SanitizedBytes(&sequence),
                                        start
                                    );
                                }

                                return None;
                            }
                        }
                    }
                }
            }

            let mut element_len = cigar_element_len;
            while element_len > 0 && *start - 1 > 0 {
                // §9: single fetch — the loop condition only needs is_some.
                let Some(ref_base) = self.get_ref_base((*start - 1) as u32) else {
                    break;
                };
                let q_base = match query_seq.get(element_len as usize - 1) {
                    Some(&b) => b,
                    None => break,
                };
                let base_qual = query_qual
                    .get(element_len as usize - 1)
                    .copied()
                    .unwrap_or(33)
                    .saturating_sub(33);
                if q_base == ref_base && base_qual > 10 {
                    let walk_q_idx = element_len as usize - 1;
                    let walk_orient = classify_span_orientation(
                        record,
                        self.config,
                        phys_orient,
                        lead_drained,
                        walk_q_idx,
                        walk_q_idx,
                    );
                    let walk_tags = self.read_locus_tags(*start - 1, Some(record));
                    let mut buf = [0u8; 4];
                    let ref_base_str = allele_key(ref_base, &mut buf);
                    let variation =
                        get_variation(&mut self.non_insertion_variants, *start - 1, ref_base_str);
                    crate::variations::util::add_cnt(
                        variation,
                        direction,
                        i32::try_from(element_len).unwrap_or(i32::MAX),
                        base_qual as f64,
                        record.mapping_quality.unwrap_or(0) as i32,
                        adjusted_nm as f64,
                        self.config.base_qual,
                        walk_orient,
                    );
                    crate::variations::util::apply_locus_tags(variation, walk_tags);
                    inc_cnt(&mut self.ref_coverage, *start - 1, 1);
                    self.record_hybrid_ref(*start - 1, 1);
                    self.record_hybrid_alt(false, *start - 1, ref_base_str);
                    if track_paired_rev
                        && ref_base != b'+'
                        && *start - 1 >= region_start
                        && *start - 1 <= region_end
                    {
                        self.record_overlap_snv(*start - 1, ref_base, 1);
                    }
                    *start -= 1;
                    walked_5p = Some(*start);
                    element_len -= 1;
                } else {
                    break;
                }
            }

            if element_len > 0 {
                let mut sum_of_read_qualities: i64 = 0;
                let mut number_of_high_quality_bases: i32 = 0;
                let mut number_of_low_quality_bases: i32 = 0;
                let mut si = (i32::try_from(element_len).unwrap_or(i32::MAX) - 1)
                    .min(i32::try_from(query_seq.len()).unwrap_or(i32::MAX) - 1);
                while si >= 0 {
                    let Some(&q_char) = query_seq.get(si as usize) else {
                        break;
                    };
                    if q_char == b'N' || q_char == b'n' {
                        break;
                    }
                    let base_qual = query_qual
                        .get(si as usize)
                        .copied()
                        .unwrap_or(33)
                        .saturating_sub(33);
                    if base_qual <= 12 {
                        number_of_low_quality_bases = number_of_low_quality_bases.saturating_add(1);
                    }
                    if number_of_low_quality_bases > 1 {
                        break;
                    }
                    sum_of_read_qualities =
                        sum_of_read_qualities.saturating_add(i64::from(base_qual));
                    number_of_high_quality_bases = number_of_high_quality_bases.saturating_add(1);
                    si -= 1;
                }
                let sclip5_tags = self.read_locus_tags(*start, Some(record));
                self.sclip5_high_quality_processing(
                    record,
                    query_seq,
                    record.mapping_quality.unwrap_or(0) as i32,
                    query_qual,
                    adjusted_nm,
                    direction,
                    phys_orient,
                    lead_drained,
                    sclip5_tags,
                    sum_of_read_qualities,
                    number_of_high_quality_bases,
                    number_of_low_quality_bases,
                    *start,
                    element_len,
                );
            }
        } else if ci == cigar_elements.len() - 1 {
            if !self.config.chimeric {
                // ports CigarParser.java:1204-1216: the SEED_1 branch runs whenever
                // there is no SA tag, including clips >= 20 without one.
                if cigar_element_len >= 20 && record.sa.is_some() {
                    if let Some(sa_tag_string) = &record.sa {
                        if crate::cigar::modify::is_read_chimeric_with_sa(
                            record,
                            position,
                            sa_tag_string,
                            direction,
                            false,
                            eff_max_rl,
                            self.config.verbose,
                        ) {
                            *read_pos_inc += cigar_element_len as usize;
                            *offset = 0;
                            *start = position;
                            return None;
                        }
                    }
                } else if cigar_element_len as usize >= 17 {
                    if let Some(reverse_complemented_seed) = reverse_complement_seed17(
                        record,
                        -(cigar_element_len as isize),
                        cigar_element_len as usize,
                        false,
                    ) {
                        if let Some([pos0]) = self
                            .reference
                            .seed
                            .get(reverse_complemented_seed.as_slice())
                        {
                            if (i64::from(*start) - i64::from(*pos0)).abs()
                                < 2 * i64::from(eff_max_rl)
                            {
                                *read_pos_inc += cigar_element_len as usize;
                                *offset = 0;
                                *start = position;
                                if self.config.verbose {
                                    let sequence = get_reverse_complemented_sequence(
                                        record,
                                        -(cigar_element_len as isize),
                                        cigar_element_len as usize,
                                    );
                                    crate::verbose_eprintln!(
                                        "{} at 3' is a chimeric at {} by SEED 17",
                                        crate::util::SanitizedBytes(&sequence),
                                        start
                                    );
                                }

                                return None;
                            }
                        }
                    }
                }
            }

            let mut element_len = i32::try_from(cigar_element_len).unwrap_or(i32::MAX);
            while *read_pos_inc < query_seq.len() {
                // §9: single fetch — the loop condition only needs is_some.
                let Some(ref_base) = self.get_ref_base(*start as u32) else {
                    break;
                };
                let Some(&q_base) = query_seq.get(*read_pos_inc) else {
                    break;
                };
                let base_qual = query_qual
                    .get(*read_pos_inc)
                    .copied()
                    .unwrap_or(33)
                    .saturating_sub(33);
                if q_base == ref_base && base_qual > 10 {
                    let walk_orient = classify_span_orientation(
                        record,
                        self.config,
                        phys_orient,
                        lead_drained,
                        *read_pos_inc,
                        *read_pos_inc,
                    );
                    let walk_tags = self.read_locus_tags(*start, Some(record));
                    let mut buf = [0u8; 4];
                    let ref_base_str = allele_key(ref_base, &mut buf);
                    let variation =
                        get_variation(&mut self.non_insertion_variants, *start, ref_base_str);
                    crate::variations::util::add_cnt(
                        variation,
                        direction,
                        total_length_including_soft_clipped
                            .saturating_sub(i32::try_from(*read_pos_exc).unwrap_or(i32::MAX)),
                        base_qual as f64,
                        record.mapping_quality.unwrap_or(0) as i32,
                        adjusted_nm as f64,
                        self.config.base_qual,
                        walk_orient,
                    );
                    crate::variations::util::apply_locus_tags(variation, walk_tags);
                    inc_cnt(&mut self.ref_coverage, *start, 1);
                    self.record_hybrid_ref(*start, 1);
                    self.record_hybrid_alt(false, *start, ref_base_str);
                    if track_paired_rev
                        && ref_base != b'+'
                        && *start >= region_start
                        && *start <= region_end
                    {
                        self.record_overlap_snv(*start, ref_base, 1);
                    }
                    *read_pos_inc += 1;
                    *start = start.saturating_add(1);
                    element_len -= 1;
                    *read_pos_exc += 1;
                } else {
                    break;
                }
            }

            if query_seq.len() > *read_pos_inc {
                let mut sum_of_read_qualities: i64 = 0;
                let mut number_of_high_quality_bases: i32 = 0;
                let mut number_of_low_quality_bases: i32 = 0;
                let mut si = 0i32;
                while si < element_len {
                    let idx = *read_pos_inc + si as usize;
                    let Some(&q_char) = query_seq.get(idx) else {
                        break;
                    };
                    if q_char == b'N' || q_char == b'n' {
                        break;
                    }
                    let base_qual = query_qual
                        .get(idx)
                        .copied()
                        .unwrap_or(33)
                        .saturating_sub(33);
                    if base_qual <= 12 {
                        number_of_low_quality_bases = number_of_low_quality_bases.saturating_add(1);
                    }
                    if number_of_low_quality_bases > 1 {
                        break;
                    }
                    sum_of_read_qualities =
                        sum_of_read_qualities.saturating_add(i64::from(base_qual));
                    number_of_high_quality_bases = number_of_high_quality_bases.saturating_add(1);
                    si += 1;
                }
                let sclip3_tags = self.read_locus_tags(*start, Some(record));
                self.sclip3_high_quality_processing(
                    record,
                    query_seq,
                    record.mapping_quality.unwrap_or(0) as i32,
                    query_qual,
                    adjusted_nm,
                    direction,
                    phys_orient,
                    lead_drained,
                    sclip3_tags,
                    sum_of_read_qualities,
                    number_of_high_quality_bases,
                    number_of_low_quality_bases,
                    *start,
                    element_len.max(0) as u32,
                    *read_pos_inc,
                );
            }
        }

        *read_pos_inc += cigar_element_len as usize;
        *offset = 0;
        *start = position;
        walked_5p
    }

    fn record_mnp_ctx_obs(
        &mut self,
        pos: i32,
        key_str: &str,
        read_min_cov_pos: Option<i32>,
        span_orient: crate::variations::ReadOrientation,
        phys_orient: crate::variations::ReadOrientation,
        pos_ring: &[PosPileSlot; crate::variations::MNP_CTX_WINDOW],
    ) {
        let raw_gap = read_min_cov_pos.map_or(0, |m| {
            i64::from(pos)
                .saturating_sub(i64::from(m))
                .clamp(0, i64::from(u32::MAX)) as u32
        });
        let quant_gap = crate::variations::quantize_mnp_cov_gap(raw_gap);
        let self_duplex = self.config.compat.consensus_bam_compat
            && span_orient == crate::variations::ReadOrientation::DuplexBalanced;
        let mut ctx = crate::variations::MnpContextKey {
            unwalked_cov_gap: quant_gap,
            self_orient_flags: crate::variations::MnpContextKey::encode_self_orient(
                self_duplex,
                phys_orient,
            ),
            ..Default::default()
        };
        let mut up_len = 0usize;
        for u in 0..crate::variations::MNP_CTX_WINDOW {
            let target_p = pos.saturating_sub((u + 1) as i32);
            if target_p < 1 {
                break;
            }
            let Some(slot) =
                pos_ring.get((target_p as usize) & (crate::variations::MNP_CTX_WINDOW - 1))
            else {
                break;
            };
            if slot.ref_pos != target_p {
                break;
            }
            if let Some(dst) = ctx.up_seq.get_mut(u) {
                *dst = slot.base;
            }
            let bit = 1u16.checked_shl(u as u32).unwrap_or(0);
            if slot.covered {
                ctx.up_cov_mask |= bit;
            }
            if slot.is_hq_base {
                ctx.up_hq_mask |= bit;
            }
            if slot.is_duplex {
                ctx.up_duplex_mask |= bit;
            }
            if slot.anchor_pos == target_p && slot.anchor_len > 0 {
                if let Some(al) = ctx.up_anchor_len.get_mut(u) {
                    *al = slot.anchor_len;
                }
                if slot.is_ref {
                    ctx.up_anchor_is_ref |= bit;
                }
            }
            up_len = u + 1;
        }
        ctx.up_len = up_len as u8;

        let fallback = crate::variations::MnpContextKey {
            unwalked_cov_gap: quant_gap,
            ..Default::default()
        };
        if let Some(site_map) = self
            .mnp_obs
            .get_mut(&pos)
            .and_then(|pos_map| pos_map.get_mut(key_str))
        {
            if let Some(cnt) = site_map.get_mut(&ctx) {
                *cnt = cnt.saturating_add(1);
                return;
            }
            let site_full_cap = crate::variations::MAX_MNP_CTX_BUCKETS_PER_SITE
                - crate::variations::MNP_SITE_FALLBACK_RESERVE;
            if site_map.len() < site_full_cap
                && self.mnp_obs_total_buckets < crate::variations::MAX_MNP_OBS_TOTAL_BUCKETS
            {
                site_map.insert(ctx, 1);
                self.mnp_obs_total_buckets = self.mnp_obs_total_buckets.saturating_add(1);
            } else if let Some(cnt) = site_map.get_mut(&fallback) {
                *cnt = cnt.saturating_add(1);
            } else if site_map.len() < crate::variations::MAX_MNP_CTX_BUCKETS_PER_SITE
                && self.mnp_obs_total_buckets < crate::variations::MAX_MNP_OBS_TOTAL_BUCKETS
            {
                site_map.insert(fallback, 1);
                self.mnp_obs_total_buckets = self.mnp_obs_total_buckets.saturating_add(1);
            }
            return;
        }
        if self.mnp_obs_total_buckets >= crate::variations::MAX_MNP_OBS_TOTAL_BUCKETS {
            return;
        }
        let mut site_map = crate::variations::MnpObsSiteMap::default();
        site_map.insert(ctx, 1);
        self.mnp_obs
            .entry(pos)
            .or_default()
            .insert(key_str.to_owned(), site_map);
        self.mnp_obs_total_buckets = self.mnp_obs_total_buckets.saturating_add(1);
    }

    fn find_offset(
        &self,
        reference_position: i32,
        read_position: usize,
        cigar_length: usize,
        query_sequence: &[u8],
        query_quality: &[u8],
    ) -> (usize, i32) {
        let mut offset = 0;
        let mut tnm: i32 = 0;
        let mut vsn = 0;
        let Ok(vext) = usize::try_from(self.config.extension_nuc) else {
            return (0, 0);
        };

        for vi in 0..cigar_length {
            if vsn > vext {
                break;
            }
            let read_idx = read_position + vi;
            let Some(&ch) = query_sequence.get(read_idx) else {
                break;
            };
            if ch == b'N' || ch == b'n' {
                break;
            }
            let q = qual_phred(&query_quality, read_idx);
            if q < self.config.base_qual {
                break;
            }
            let ref_pos = reference_position.saturating_add(i32::try_from(vi).unwrap_or(i32::MAX));
            if let Some(ref_ch) = self.get_ref_base(ref_pos as u32) {
                if ch != ref_ch {
                    offset = vi + 1;
                    tnm = tnm.saturating_add(1);
                    vsn = 0;
                } else {
                    vsn += 1;
                }
            }
        }

        (offset, tnm)
    }

    /// Finalize and return the collected VariationData.
    /// Ports `CigarParser.java:101-150`.
    /// Note (G2): `CigarParser.java:78,162-163` copies `totalReads` and
    /// `duplicateReads` from `InitialData` in `initFromScope(scope)` BEFORE the
    /// `processor.nextRecord()` loop at `:86`, so both fields are 0 here in the
    /// production pipeline and `duprate` always evaluates to `0.0`.
    #[must_use]
    pub fn into_variation_data(self) -> VariationData {
        let mut vd = self.into_variation_data_unrebalanced();
        vd.finalize_overlap_strand_rebalance();
        vd
    }

    /// Finalize pileup state without running `-u` mate-overlap strand rebalancing yet.
    ///
    /// Callers running local realignment (`realign::realign_indels` / `realign::adj_snv`) MUST
    /// call `into_variation_data_unrebalanced()` before realignment and invoke
    /// [`VariationData::finalize_overlap_strand_rebalance`] once after `adj_snv` so soft-clip
    /// `sub_dir` subtractions complete before agreed overlapping FR reverse counts are halved.
    /// Callers that do not run realignment should use [`Self::into_variation_data`] instead.
    #[must_use]
    pub fn into_variation_data_unrebalanced(mut self) -> VariationData {
        self.finish_ref_coverage();
        self.finish_pending_overlap_sv_indels();
        let duprate = match (self.config.compat.live_duprate, self.live_read_counts) {
            (true, Some((live_total, live_dup))) => {
                if self.svflag {
                    if (i64::from(self.discordant_count) + 1) as f64
                        / ((live_total.saturating_sub(live_dup)) as f64 + 1.0)
                        > 0.5
                    {
                        0.0
                    } else {
                        1.0
                    }
                } else if self.config.dedup && live_total != 0 {
                    crate::types::round_half_even_compat(
                        live_dup as f64 / live_total as f64,
                        3,
                        self.config.compat.exact_binary_half_even,
                    )
                } else {
                    0.0
                }
            }
            _ => {
                if self.svflag {
                    if (i64::from(self.discordant_count) + 1) as f64
                        / (i64::from(self.total_reads) - i64::from(self.duplicate_reads) + 1) as f64
                        > 0.5
                    {
                        0.0
                    } else {
                        1.0
                    }
                } else if self.config.dedup && self.total_reads != 0 {
                    format!(
                        "{:.3}",
                        self.duplicate_reads as f64 / self.total_reads as f64
                    )
                    .parse::<f64>()
                    .unwrap_or(0.0)
                } else {
                    0.0
                }
            }
        };

        VariationData {
            non_insertion_variants: self.non_insertion_variants,
            insertion_variants: self.insertion_variants,
            position_to_insertion_count: self.position_to_insertion_count,
            position_to_deletion_count: self.position_to_deletion_count,
            sv_structures: self.sv_structures,
            ref_coverage: self.ref_coverage,
            soft_clips_5_end: self.soft_clips_5_end,
            soft_clips_3_end: self.soft_clips_3_end,
            max_read_length: self.max_read_length,
            splice: self.splice,
            mnp: self.mnp,
            splice_count: self.splice_count,
            duprate,
            sv_structures_filtered: false,
            overlap_strand_rebalanced: false,
            // G3 (mate-window ownership): the pileup region is the owning
            // tile's active range (whole region in whole-region runs). Merge
            // temps built over mate windows are discarded, never emitted
            // through, so stamping unconditionally is safe.
            owning_range: Some((self.region.start, self.region.end)),
            split_parent_start: self.split_parent_start,
            split_parent_end: self.split_parent_end,
            merge_planted: BTreeSet::new(),
            piled_split_overhang_spans: Vec::new(),
            mnp_obs: self.mnp_obs,
            has_paired_reads: self.has_paired_reads,
            hybrid_pileup: self.hybrid_pileup,
            is_bam2: false,
        }
    }

    #[expect(
        clippy::too_many_arguments,
        reason = "ports CigarParser.prepareSVStructuresForAnalysis parameters plus ReadOrientation"
    )]
    fn prepare_sv_structures_for_analysis(
        &mut self,
        record: &SamRecord,
        query_qual: &[u8],
        number_of_mismatches: i32,
        read_direction: bool,
        mate_direction: bool,
        orient: crate::variations::ReadOrientation,
        start: i32,
        total_length_including_soft_clipped: i32,
        cigar_elements: &[(u32, CigarKind)],
    ) {
        let sv_tags = self.read_locus_tags(start, Some(record));
        let mate_start = record
            .mate_alignment_start
            .map_or(0, |p| i32::try_from(p.0).unwrap_or(i32::MAX));
        let mend = mate_start.saturating_add(total_length_including_soft_clipped);

        let read_dir_num: i32 = if read_direction { -1 } else { 1 };
        let read_dir_num_64 = i64::from(read_dir_num);
        let mate_dir_num: i32 = if mate_direction { 1 } else { -1 };
        let min_d: i64 = 75;
        let start_64 = i64::from(start);
        let eff_max_rl = self.config.effective_realign_window(self.max_read_length);

        if crate::bam::mate_reference_is_equal(record) {
            let mut mlen = i64::from(record.template_length);

            if let Some(ref mc) = record.mc {
                if has_two_soft_clips(mc) {
                    return;
                }
            }

            if let Some(mate_mq) = record.mq {
                if mate_mq < 15 {
                    return;
                }
            }

            let end = compute_sv_end_compat(
                start,
                cigar_elements,
                self.config.compat.eqx_cigar_read_length,
            );
            let mq = record.mapping_quality.unwrap_or(0);

            let min_svc_dist = 1.5;
            let limit = (min_svc_dist * eff_max_rl as f64) as i64;

            if read_dir_num * mate_dir_num == -1
                && (mlen * read_dir_num_64) > 0
                && query_qual.len() > 15
            {
                // Deletion candidate
                mlen = if mate_start > start {
                    i64::from(mend) - start_64
                } else {
                    i64::from(end) - i64::from(mate_start)
                };
                let sv_min_len = i64::from(self.config.sv_read_len).saturating_add(
                    (self.config.sv_min_af as f64 * self.config.sv_flanking as f64) as i64,
                );
                if mlen.abs() > sv_min_len {
                    let (soft5, soft3) = compute_sv_soft5_soft3(
                        start,
                        end,
                        cigar_elements,
                        query_qual,
                        self.config.base_qual,
                    );
                    let mlen_i32 = mlen.clamp(i64::from(i32::MIN), i64::from(i32::MAX)) as i32;
                    if read_dir_num == 1 {
                        if self.sv_structures.svfdel.is_empty()
                            || start_64 - i64::from(self.sv_structures.svdelfend) > limit
                        {
                            let mut sclip = Sclip::new();
                            sclip.variation.reset_counts_compat(
                                self.config.compat.reconcile_strand_and_hq_sums,
                            );
                            self.sv_structures.svfdel.push(sclip);
                        }
                        if let Some(sdref) = self.sv_structures.svfdel.last_mut() {
                            add_sv(
                                sdref,
                                start,
                                end,
                                mate_start,
                                mend,
                                read_dir_num,
                                orient,
                                sv_tags,
                                total_length_including_soft_clipped,
                                mlen_i32,
                                soft3,
                                eff_max_rl as f64 / 2.0,
                                qual_phred(&query_qual, 15),
                                mq as f64,
                                number_of_mismatches as f64,
                                self.config.base_qual,
                            );
                        }
                        self.sv_structures.svdelfend = end;
                    } else {
                        if self.sv_structures.svrdel.is_empty()
                            || start_64 - i64::from(self.sv_structures.svdelrend) > limit
                        {
                            let mut sclip = Sclip::new();
                            sclip.variation.reset_counts_compat(
                                self.config.compat.reconcile_strand_and_hq_sums,
                            );
                            self.sv_structures.svrdel.push(sclip);
                        }
                        if let Some(sdref) = self.sv_structures.svrdel.last_mut() {
                            add_sv(
                                sdref,
                                start,
                                end,
                                mate_start,
                                mend,
                                read_dir_num,
                                orient,
                                sv_tags,
                                total_length_including_soft_clipped,
                                mlen_i32,
                                soft5,
                                eff_max_rl as f64 / 2.0,
                                qual_phred(&query_qual, 15),
                                mq as f64,
                                number_of_mismatches as f64,
                                self.config.base_qual,
                            );
                        }
                        self.sv_structures.svdelrend = end;
                    }

                    if !self.sv_structures.svfdel.is_empty()
                        && (start_64 - i64::from(self.sv_structures.svdelfend)).abs() <= limit
                    {
                        if let Some(sdref) = self.sv_structures.svfdel.last_mut() {
                            sdref.disc = sdref.disc.saturating_add(1);
                        }
                    }
                    if !self.sv_structures.svrdel.is_empty()
                        && (start_64 - i64::from(self.sv_structures.svdelrend)).abs() <= limit
                    {
                        if let Some(sdref) = self.sv_structures.svrdel.last_mut() {
                            sdref.disc = sdref.disc.saturating_add(1);
                        }
                    }
                    if !self.sv_structures.svfdup.is_empty()
                        && (start_64 - i64::from(self.sv_structures.svdupfend)).abs() <= min_d
                    {
                        if let Some(sdref) = self.sv_structures.svfdup.last_mut() {
                            sdref.disc = sdref.disc.saturating_add(1);
                        }
                    }
                    if !self.sv_structures.svrdup.is_empty()
                        && (start_64 - i64::from(self.sv_structures.svduprend)).abs() <= min_d
                    {
                        if let Some(sdref) = self.sv_structures.svrdup.last_mut() {
                            sdref.disc = sdref.disc.saturating_add(1);
                        }
                    }
                    if !self.sv_structures.svfinv5.is_empty()
                        && (start_64 - i64::from(self.sv_structures.svinvfend5)).abs() <= min_d
                    {
                        if let Some(sdref) = self.sv_structures.svfinv5.last_mut() {
                            sdref.disc = sdref.disc.saturating_add(1);
                        }
                    }
                    if !self.sv_structures.svrinv5.is_empty()
                        && (start_64 - i64::from(self.sv_structures.svinvrend5)).abs() <= min_d
                    {
                        if let Some(sdref) = self.sv_structures.svrinv5.last_mut() {
                            sdref.disc = sdref.disc.saturating_add(1);
                        }
                    }
                    if !self.sv_structures.svfinv3.is_empty()
                        && (start_64 - i64::from(self.sv_structures.svinvfend3)).abs() <= min_d
                    {
                        if let Some(sdref) = self.sv_structures.svfinv3.last_mut() {
                            sdref.disc = sdref.disc.saturating_add(1);
                        }
                    }
                    if !self.sv_structures.svrinv3.is_empty()
                        && (start_64 - i64::from(self.sv_structures.svinvrend3)).abs() <= min_d
                    {
                        if let Some(sdref) = self.sv_structures.svrinv3.last_mut() {
                            sdref.disc = sdref.disc.saturating_add(1);
                        }
                    }
                }
            } else if read_dir_num * mate_dir_num == -1
                && read_dir_num_64 * mlen < 0
                && query_qual.len() > 15
            {
                // Duplication: under the opt-in unified SV engine (`--sv=local|graph|full`),
                // skip overlapping proper-pair FR mates (`0x0002`) and short templates
                // (`|TLEN| <= eff_max_rl`) so adapter/short-fragment read-throughs do not
                // seed false discordant `<DUP>` clusters in `svfdup`/`svrdup`.
                if self.config.sv_mode.is_new_engine()
                    && !self.config.no_sv
                    && ((record.flags & 0x0002) != 0
                        || mlen.saturating_abs() <= i64::from(eff_max_rl))
                {
                    return;
                }
                if !self.config.no_sv && self.config.compat.sv_filter_proper_pair_and_dovetail_dup {
                    let mate_end = record
                        .mc
                        .as_deref()
                        .and_then(|mc| compute_mc_aligned_end(mate_start, mc))
                        .unwrap_or(mend);
                    let is_disjoint_outward = mate_start > 0
                        && ((read_dir_num == 1 && mate_end <= start)
                            || (read_dir_num == -1 && end <= mate_start));
                    let mates_overlap = mate_start > 0 && start < mate_end && mate_start < end;
                    let raw_same_start = record.alignment_start.is_some()
                        && record.alignment_start == record.mate_alignment_start;
                    let is_overlapping_missigned_fr = mates_overlap
                        && i64::from(read_dir_num) * (i64::from(start) - i64::from(mate_start))
                            <= 0;
                    let is_overlapping_adapter_dovetail = mates_overlap
                        && dup_readthrough_clip_matches_adapter(
                            record,
                            cigar_elements,
                            read_dir_num == 1,
                            self.config,
                        );
                    if ((record.flags & 0x0002) != 0 && !is_disjoint_outward)
                        || start == mate_start
                        || raw_same_start
                        || is_overlapping_missigned_fr
                        || is_overlapping_adapter_dovetail
                    {
                        return;
                    }
                }
                let (soft5, soft3) = compute_sv_soft5_soft3(
                    start,
                    end,
                    cigar_elements,
                    query_qual,
                    self.config.base_qual,
                );
                let mlen_i32 = mlen.clamp(i64::from(i32::MIN), i64::from(i32::MAX)) as i32;
                if read_dir_num == 1 {
                    if self.sv_structures.svfdup.is_empty()
                        || start_64 - i64::from(self.sv_structures.svdupfend) > limit
                    {
                        let mut sclip = Sclip::new();
                        sclip
                            .variation
                            .reset_counts_compat(self.config.compat.reconcile_strand_and_hq_sums);
                        self.sv_structures.svfdup.push(sclip);
                    }
                    if let Some(sdref) = self.sv_structures.svfdup.last_mut() {
                        add_sv(
                            sdref,
                            start,
                            end,
                            mate_start,
                            mend,
                            read_dir_num,
                            orient,
                            sv_tags,
                            total_length_including_soft_clipped,
                            mlen_i32,
                            soft3,
                            eff_max_rl as f64 / 2.0,
                            qual_phred(&query_qual, 15),
                            mq as f64,
                            number_of_mismatches as f64,
                            self.config.base_qual,
                        );
                    }
                    self.sv_structures.svdupfend = end;
                } else {
                    if self.sv_structures.svrdup.is_empty()
                        || start_64 - i64::from(self.sv_structures.svduprend) > limit
                    {
                        let mut sclip = Sclip::new();
                        sclip
                            .variation
                            .reset_counts_compat(self.config.compat.reconcile_strand_and_hq_sums);
                        self.sv_structures.svrdup.push(sclip);
                    }
                    if let Some(sdref) = self.sv_structures.svrdup.last_mut() {
                        add_sv(
                            sdref,
                            start,
                            end,
                            mate_start,
                            mend,
                            read_dir_num,
                            orient,
                            sv_tags,
                            total_length_including_soft_clipped,
                            mlen_i32,
                            soft5,
                            eff_max_rl as f64 / 2.0,
                            qual_phred(&query_qual, 15),
                            mq as f64,
                            number_of_mismatches as f64,
                            self.config.base_qual,
                        );
                    }
                    self.sv_structures.svduprend = end;
                }
                if !self.sv_structures.svfdup.is_empty()
                    && (start_64 - i64::from(self.sv_structures.svdupfend)).abs() <= limit
                {
                    if let Some(sdref) = self.sv_structures.svfdup.last_mut() {
                        sdref.disc = sdref.disc.saturating_add(1);
                    }
                }
                if !self.sv_structures.svrdup.is_empty()
                    && (start_64 - i64::from(self.sv_structures.svduprend)).abs() <= limit
                {
                    if let Some(sdref) = self.sv_structures.svrdup.last_mut() {
                        sdref.disc = sdref.disc.saturating_add(1);
                    }
                }
                if !self.sv_structures.svfdel.is_empty()
                    && (start_64 - i64::from(self.sv_structures.svdelfend)).abs() <= min_d
                {
                    if let Some(sdref) = self.sv_structures.svfdel.last_mut() {
                        sdref.disc = sdref.disc.saturating_add(1);
                    }
                }
                if !self.sv_structures.svrdel.is_empty()
                    && (start_64 - i64::from(self.sv_structures.svdelrend)).abs() <= min_d
                {
                    if let Some(sdref) = self.sv_structures.svrdel.last_mut() {
                        sdref.disc = sdref.disc.saturating_add(1);
                    }
                }
                if !self.sv_structures.svfinv5.is_empty()
                    && (start_64 - i64::from(self.sv_structures.svinvfend5)).abs() <= min_d
                {
                    if let Some(sdref) = self.sv_structures.svfinv5.last_mut() {
                        sdref.disc = sdref.disc.saturating_add(1);
                    }
                }
                if !self.sv_structures.svrinv5.is_empty()
                    && (start_64 - i64::from(self.sv_structures.svinvrend5)).abs() <= min_d
                {
                    if let Some(sdref) = self.sv_structures.svrinv5.last_mut() {
                        sdref.disc = sdref.disc.saturating_add(1);
                    }
                }
                if !self.sv_structures.svfinv3.is_empty()
                    && (start_64 - i64::from(self.sv_structures.svinvfend3)).abs() <= min_d
                {
                    if let Some(sdref) = self.sv_structures.svfinv3.last_mut() {
                        sdref.disc = sdref.disc.saturating_add(1);
                    }
                }
                if !self.sv_structures.svrinv3.is_empty()
                    && (start_64 - i64::from(self.sv_structures.svinvrend3)).abs() <= min_d
                {
                    if let Some(sdref) = self.sv_structures.svrinv3.last_mut() {
                        sdref.disc = sdref.disc.saturating_add(1);
                    }
                }
            } else if read_dir_num * mate_dir_num == 1 && query_qual.len() > 15 {
                // Inversion
                let mlen_i32 = mlen.clamp(i64::from(i32::MIN), i64::from(i32::MAX)) as i32;
                let max_rl_64 = i64::from(eff_max_rl);
                if mlen != 0 && (mlen < -3 * max_rl_64 || mlen > 3 * max_rl_64) {
                    let (soft5, soft3) = compute_sv_soft5_soft3(
                        start,
                        end,
                        cigar_elements,
                        query_qual,
                        self.config.base_qual,
                    );
                    if read_dir_num == 1 {
                        if mlen < -3 * max_rl_64 {
                            if self.sv_structures.svfinv3.is_empty()
                                || start_64 - i64::from(self.sv_structures.svinvfend3) > limit
                            {
                                let mut sclip = Sclip::new();
                                sclip.variation.reset_counts_compat(
                                    self.config.compat.reconcile_strand_and_hq_sums,
                                );
                                self.sv_structures.svfinv3.push(sclip);
                            }
                            if let Some(sdref) = self.sv_structures.svfinv3.last_mut() {
                                add_sv(
                                    sdref,
                                    start,
                                    end,
                                    mate_start,
                                    mend,
                                    read_dir_num,
                                    orient,
                                    sv_tags,
                                    total_length_including_soft_clipped,
                                    mlen_i32,
                                    soft3,
                                    eff_max_rl as f64 / 2.0,
                                    qual_phred(&query_qual, 15),
                                    mq as f64,
                                    number_of_mismatches as f64,
                                    self.config.base_qual,
                                );
                                sdref.disc = sdref.disc.saturating_add(1);
                            }
                            self.sv_structures.svinvfend3 = end;
                        } else {
                            if self.sv_structures.svfinv5.is_empty()
                                || start_64 - i64::from(self.sv_structures.svinvfend5) > limit
                            {
                                let mut sclip = Sclip::new();
                                sclip.variation.reset_counts_compat(
                                    self.config.compat.reconcile_strand_and_hq_sums,
                                );
                                self.sv_structures.svfinv5.push(sclip);
                            }
                            if let Some(sdref) = self.sv_structures.svfinv5.last_mut() {
                                add_sv(
                                    sdref,
                                    start,
                                    end,
                                    mate_start,
                                    mend,
                                    read_dir_num,
                                    orient,
                                    sv_tags,
                                    total_length_including_soft_clipped,
                                    mlen_i32,
                                    soft3,
                                    eff_max_rl as f64 / 2.0,
                                    qual_phred(&query_qual, 15),
                                    mq as f64,
                                    number_of_mismatches as f64,
                                    self.config.base_qual,
                                );
                                sdref.disc = sdref.disc.saturating_add(1);
                            }
                            self.sv_structures.svinvfend5 = end;
                        }
                    } else if mlen < -3 * max_rl_64 {
                        if self.sv_structures.svrinv3.is_empty()
                            || start_64 - i64::from(self.sv_structures.svinvrend3) > limit
                        {
                            let mut sclip = Sclip::new();
                            sclip.variation.reset_counts_compat(
                                self.config.compat.reconcile_strand_and_hq_sums,
                            );
                            self.sv_structures.svrinv3.push(sclip);
                        }
                        if let Some(sdref) = self.sv_structures.svrinv3.last_mut() {
                            add_sv(
                                sdref,
                                start,
                                end,
                                mate_start,
                                mend,
                                read_dir_num,
                                orient,
                                sv_tags,
                                total_length_including_soft_clipped,
                                mlen_i32,
                                soft5,
                                eff_max_rl as f64 / 2.0,
                                qual_phred(&query_qual, 15),
                                mq as f64,
                                number_of_mismatches as f64,
                                self.config.base_qual,
                            );
                            sdref.disc = sdref.disc.saturating_add(1);
                        }
                        self.sv_structures.svinvrend3 = end;
                    } else {
                        if self.sv_structures.svrinv5.is_empty()
                            || start_64 - i64::from(self.sv_structures.svinvrend5) > limit
                        {
                            let mut sclip = Sclip::new();
                            sclip.variation.reset_counts_compat(
                                self.config.compat.reconcile_strand_and_hq_sums,
                            );
                            self.sv_structures.svrinv5.push(sclip);
                        }
                        if let Some(sdref) = self.sv_structures.svrinv5.last_mut() {
                            add_sv(
                                sdref,
                                start,
                                end,
                                mate_start,
                                mend,
                                read_dir_num,
                                orient,
                                sv_tags,
                                total_length_including_soft_clipped,
                                mlen_i32,
                                soft5,
                                eff_max_rl as f64 / 2.0,
                                qual_phred(&query_qual, 15),
                                mq as f64,
                                number_of_mismatches as f64,
                                self.config.base_qual,
                            );
                            sdref.disc = sdref.disc.saturating_add(1);
                        }
                        self.sv_structures.svinvrend5 = end;
                    }
                }

                if mlen != 0 {
                    // ports CigarParser.java:2190-2202: signed comparisons, no abs().
                    if !self.sv_structures.svfdel.is_empty()
                        && start_64 - i64::from(self.sv_structures.svdelfend) <= min_d
                    {
                        if let Some(sdref) = self.sv_structures.svfdel.last_mut() {
                            sdref.disc = sdref.disc.saturating_add(1);
                        }
                    }
                    if !self.sv_structures.svrdel.is_empty()
                        && start_64 - i64::from(self.sv_structures.svdelrend) <= min_d
                    {
                        if let Some(sdref) = self.sv_structures.svrdel.last_mut() {
                            sdref.disc = sdref.disc.saturating_add(1);
                        }
                    }
                    if !self.sv_structures.svfdup.is_empty()
                        && start_64 - i64::from(self.sv_structures.svdupfend) <= min_d
                    {
                        if let Some(sdref) = self.sv_structures.svfdup.last_mut() {
                            sdref.disc = sdref.disc.saturating_add(1);
                        }
                    }
                    if !self.sv_structures.svrdup.is_empty()
                        && start_64 - i64::from(self.sv_structures.svduprend) <= min_d
                    {
                        if let Some(sdref) = self.sv_structures.svrdup.last_mut() {
                            sdref.disc = sdref.disc.saturating_add(1);
                        }
                    }
                }
            }
        } else if query_qual.len() > 15 {
            // Inter-chr translocation / unmapped mate (`IndexMap` `&str` lookup avoids per-read String allocs).
            // ports CigarParser.java:2208-2215: the MC-tag and mate-MQ(MQ tag) filters,
            // not the read's own mapping quality.
            let sv_allowed = !(record.mc.as_ref().is_some_and(|mc| has_two_soft_clips(mc))
                || record.mq.is_some_and(|mate_mq| mate_mq < 15));

            if sv_allowed {
                let mchr = get_mate_reference_name_str(record);
                let end = compute_sv_end_compat(
                    start,
                    cigar_elements,
                    self.config.compat.eqx_cigar_read_length,
                );
                let (soft5, soft3) = compute_sv_soft5_soft3(
                    start,
                    end,
                    cigar_elements,
                    query_qual,
                    self.config.base_qual,
                );
                let mq = record.mapping_quality.unwrap_or(0);
                let min_svc_dist = 1.5;
                let limit = (min_svc_dist * eff_max_rl as f64) as i64;

                if read_dir_num == 1 {
                    let last_fus_end = self.sv_structures.svfusfend.get(mchr).copied().unwrap_or(0);
                    if !self.sv_structures.svffus.contains_key(mchr)
                        || start_64 - i64::from(last_fus_end) > limit
                    {
                        let mut sclip = Sclip::new();
                        sclip
                            .variation
                            .reset_counts_compat(self.config.compat.reconcile_strand_and_hq_sums);
                        if let Some(sclips) = self.sv_structures.svffus.get_mut(mchr) {
                            sclips.push(sclip);
                        } else {
                            self.sv_structures
                                .svffus
                                .insert(mchr.to_owned(), vec![sclip]);
                        }
                    }
                    if let Some(sclips) = self.sv_structures.svffus.get_mut(mchr) {
                        if let Some(sdref) = sclips.last_mut() {
                            add_sv(
                                sdref,
                                start,
                                end,
                                mate_start,
                                mend,
                                read_dir_num,
                                orient,
                                sv_tags,
                                total_length_including_soft_clipped,
                                0,
                                soft3,
                                eff_max_rl as f64 / 2.0,
                                qual_phred(&query_qual, 15),
                                mq as f64,
                                number_of_mismatches as f64,
                                self.config.base_qual,
                            );
                            sdref.disc = sdref.disc.saturating_add(1);
                        }
                    }
                    if let Some(slot) = self.sv_structures.svfusfend.get_mut(mchr) {
                        *slot = end;
                    } else {
                        self.sv_structures.svfusfend.insert(mchr.to_owned(), end);
                    }
                } else {
                    let last_fus_end = self.sv_structures.svfusrend.get(mchr).copied().unwrap_or(0);
                    if !self.sv_structures.svrfus.contains_key(mchr)
                        || start_64 - i64::from(last_fus_end) > limit
                    {
                        let mut sclip = Sclip::new();
                        sclip
                            .variation
                            .reset_counts_compat(self.config.compat.reconcile_strand_and_hq_sums);
                        if let Some(sclips) = self.sv_structures.svrfus.get_mut(mchr) {
                            sclips.push(sclip);
                        } else {
                            self.sv_structures
                                .svrfus
                                .insert(mchr.to_owned(), vec![sclip]);
                        }
                    }
                    if let Some(sclips) = self.sv_structures.svrfus.get_mut(mchr) {
                        if let Some(sdref) = sclips.last_mut() {
                            add_sv(
                                sdref,
                                start,
                                end,
                                mate_start,
                                mend,
                                read_dir_num,
                                orient,
                                sv_tags,
                                total_length_including_soft_clipped,
                                0,
                                soft5,
                                eff_max_rl as f64 / 2.0,
                                qual_phred(&query_qual, 15),
                                mq as f64,
                                number_of_mismatches as f64,
                                self.config.base_qual,
                            );
                            sdref.disc = sdref.disc.saturating_add(1);
                        }
                    }
                    if let Some(slot) = self.sv_structures.svfusrend.get_mut(mchr) {
                        *slot = end;
                    } else {
                        self.sv_structures.svfusrend.insert(mchr.to_owned(), end);
                    }
                }
            }

            let min_sv_pos: i64 = 25;
            if !self.sv_structures.svfdel.is_empty()
                && start_64 - i64::from(self.sv_structures.svdelfend) <= min_sv_pos
            {
                if let Some(sdref) = self.sv_structures.svfdel.last_mut() {
                    sdref.disc = sdref.disc.saturating_add(1);
                }
            }
            if !self.sv_structures.svrdel.is_empty()
                && start_64 - i64::from(self.sv_structures.svdelrend) <= min_sv_pos
            {
                if let Some(sdref) = self.sv_structures.svrdel.last_mut() {
                    sdref.disc = sdref.disc.saturating_add(1);
                }
            }
            if !self.sv_structures.svfdup.is_empty()
                && start_64 - i64::from(self.sv_structures.svdupfend) <= min_sv_pos
            {
                if let Some(sdref) = self.sv_structures.svfdup.last_mut() {
                    sdref.disc = sdref.disc.saturating_add(1);
                }
            }
            if !self.sv_structures.svrdup.is_empty()
                && start_64 - i64::from(self.sv_structures.svduprend) <= min_sv_pos
            {
                if let Some(sdref) = self.sv_structures.svrdup.last_mut() {
                    sdref.disc = sdref.disc.saturating_add(1);
                }
            }
            if !self.sv_structures.svfinv5.is_empty()
                && start_64 - i64::from(self.sv_structures.svinvfend5) <= min_sv_pos
            {
                if let Some(sdref) = self.sv_structures.svfinv5.last_mut() {
                    sdref.disc = sdref.disc.saturating_add(1);
                }
            }
            if !self.sv_structures.svrinv5.is_empty()
                && start_64 - i64::from(self.sv_structures.svinvrend5) <= min_sv_pos
            {
                if let Some(sdref) = self.sv_structures.svrinv5.last_mut() {
                    sdref.disc = sdref.disc.saturating_add(1);
                }
            }
            if !self.sv_structures.svfinv3.is_empty()
                && start_64 - i64::from(self.sv_structures.svinvfend3) <= min_sv_pos
            {
                if let Some(sdref) = self.sv_structures.svfinv3.last_mut() {
                    sdref.disc = sdref.disc.saturating_add(1);
                }
            }
            if !self.sv_structures.svrinv3.is_empty()
                && start_64 - i64::from(self.sv_structures.svinvrend3) <= min_sv_pos
            {
                if let Some(sdref) = self.sv_structures.svrinv3.last_mut() {
                    sdref.disc = sdref.disc.saturating_add(1);
                }
            }
        }
    }
}

#[inline]
fn get_mate_reference_name_str(record: &SamRecord) -> &str {
    match (
        record.reference_name.as_deref(),
        record.mate_reference_name.as_deref(),
    ) {
        (None, _) | (_, None) => "*",
        (Some(ref_name), Some(mate_ref)) => {
            if ref_name == mate_ref {
                "="
            } else {
                mate_ref
            }
        }
    }
}

#[inline]
fn compute_sv_end_compat(
    start: i32,
    cigar_elements: &[(u32, CigarKind)],
    include_eqx: bool,
) -> i32 {
    let mut end = start;
    for &(len, op) in cigar_elements {
        if matches!(op, CigarKind::Match | CigarKind::Deletion | CigarKind::Skip)
            || (include_eqx && matches!(op, CigarKind::SequenceMatch | CigarKind::SequenceMismatch))
        {
            end = end.saturating_add(i32::try_from(len).unwrap_or(i32::MAX));
        }
    }
    end
}

#[inline]
fn compute_sv_soft5_soft3(
    start: i32,
    end: i32,
    cigar_elements: &[(u32, CigarKind)],
    query_qual: &[u8],
    base_qual: f64,
) -> (i32, i32) {
    let mut soft5 = 0;
    if let Some(&(len, op)) = cigar_elements.first() {
        if matches!(op, CigarKind::SoftClip | CigarKind::HardClip) {
            let len = len as usize;
            if len > 0 && len <= query_qual.len() && qual_phred(&query_qual, len - 1) > base_qual {
                soft5 = start;
            }
        }
    }
    let mut soft3 = 0;
    if let Some(&(len, op)) = cigar_elements.last() {
        if matches!(op, CigarKind::SoftClip | CigarKind::HardClip) {
            let len = len as usize;
            if len > 0
                && query_qual.len() >= len
                && qual_phred(&query_qual, query_qual.len() - len) > base_qual
            {
                soft3 = end;
            }
        }
    }
    (soft5, soft3)
}

#[inline]
fn outer_soft_clip_len_skipping_hard_clips(
    cigar_elements: &[(u32, CigarKind)],
    clip_is_right: bool,
) -> Option<usize> {
    let &(len, kind) = if clip_is_right {
        cigar_elements
            .iter()
            .rev()
            .find(|&&(_, k)| !matches!(k, CigarKind::HardClip | CigarKind::Pad))?
    } else {
        cigar_elements
            .iter()
            .find(|&&(_, k)| !matches!(k, CigarKind::HardClip | CigarKind::Pad))?
    };
    if kind == CigarKind::SoftClip && len > 0 {
        usize::try_from(len).ok()
    } else {
        None
    }
}

#[inline]
fn cigar_query_consuming_len(cigar_elements: &[(u32, CigarKind)]) -> usize {
    let mut sum = 0usize;
    for &(len, kind) in cigar_elements {
        if matches!(
            kind,
            CigarKind::Match
                | CigarKind::Insertion
                | CigarKind::SoftClip
                | CigarKind::SequenceMatch
                | CigarKind::SequenceMismatch
        ) {
            sum = sum.saturating_add(usize::try_from(len).unwrap_or(usize::MAX));
        }
    }
    sum
}

/// Derives the 1-based half-open mate alignment end (`mate_start + aligned_ref_span`) from a
/// SAM `MC:Z:` mate CIGAR string when valid and reference-consuming (`M | D | N | = | X`),
/// returning `None` on empty, `"*"`, or malformed strings so callers fall back to `mend`.
#[inline]
fn compute_mc_aligned_end(mate_start: i32, mc: &str) -> Option<i32> {
    let bytes = mc.as_bytes();
    if bytes.is_empty() || bytes == b"*" {
        return None;
    }
    let mut i = 0usize;
    let mut ref_span: i32 = 0;
    while i < bytes.len() {
        let mut op_len: u32 = 0;
        let mut has_digit = false;
        while let Some(&b) = bytes.get(i) {
            if !b.is_ascii_digit() {
                break;
            }
            has_digit = true;
            op_len = op_len.checked_mul(10)?.checked_add(u32::from(b - b'0'))?;
            i += 1;
        }
        if !has_digit || op_len == 0 {
            return None;
        }
        let &op = bytes.get(i)?;
        i += 1;
        match op {
            b'M' | b'D' | b'N' | b'=' | b'X' => {
                ref_span = ref_span.saturating_add(i32::try_from(op_len).unwrap_or(i32::MAX));
            }
            b'I' | b'S' | b'H' | b'P' => {}
            _ => return None,
        }
    }
    (ref_span > 0).then(|| mate_start.saturating_add(ref_span))
}

/// Checks whether the 3' read-through soft-clip (`trailing` for `clip_is_right = true` /
/// forward read, `leading` for `clip_is_right = false` / reverse read, skipping outer hard clips)
/// has length `>= 12` (or `>= min_user_adaptor_len` when `-x` is shorter than `12`) and matches
/// a multi-platform or user-supplied sequencing adapter motif.
fn dup_readthrough_clip_matches_adapter(
    record: &SamRecord,
    cigar_elements: &[(u32, CigarKind)],
    clip_is_right: bool,
    config: &Config,
) -> bool {
    let seq = record.sequence.as_slice();
    if seq.is_empty() || seq == b"*" {
        return false;
    }
    let min_clip_len = config
        .adaptor
        .iter()
        .map(|s| s.trim().len())
        .filter(|&len| len > 0)
        .fold(crate::util::MIN_ADAPTER_PREFIX_LEN, usize::min);

    let slice_clip = |clip_len: usize| -> Option<&[u8]> {
        if clip_is_right {
            seq.len()
                .checked_sub(clip_len)
                .and_then(|start| seq.get(start..))
        } else {
            seq.get(..clip_len)
        }
    };

    let mut checked_mod_clip_len: Option<usize> = None;
    if let Some(mod_clip_len) =
        outer_soft_clip_len_skipping_hard_clips(cigar_elements, clip_is_right)
    {
        if mod_clip_len >= min_clip_len && cigar_query_consuming_len(cigar_elements) == seq.len() {
            checked_mod_clip_len = Some(mod_clip_len);
            if let Some(tail) = slice_clip(mod_clip_len) {
                if crate::util::clip_tail_matches_any_adapter(tail, clip_is_right, &config.adaptor)
                {
                    return true;
                }
            }
        }
    }
    if let Some(raw_clip_len) =
        outer_soft_clip_len_skipping_hard_clips(&record.cigar, clip_is_right)
    {
        if Some(raw_clip_len) != checked_mod_clip_len
            && raw_clip_len >= min_clip_len
            && cigar_query_consuming_len(&record.cigar) == seq.len()
        {
            if let Some(tail) = slice_clip(raw_clip_len) {
                return crate::util::clip_tail_matches_any_adapter(
                    tail,
                    clip_is_right,
                    &config.adaptor,
                );
            }
        }
    }
    false
}

#[expect(
    clippy::too_many_arguments,
    reason = "ports CigarParser.addSV discordant/split-read parameters plus ReadOrientation"
)]
fn add_sv(
    sdref: &mut Sclip,
    start_s: i32,
    end_e: i32,
    mate_start_ms: i32,
    mate_end_me: i32,
    dir: i32,
    orient: crate::variations::ReadOrientation,
    tags: crate::variations::util::ReadLocusTags,
    rlen: i32,
    mlen: i32,
    softp: i32,
    pmean_rp: f64,
    qmean: f64,
    mqmean: f64,
    nm: f64,
    goodq: f64,
) {
    sdref.variation.cnt = sdref.variation.cnt.saturating_add(1);
    sdref.variation.inc_dir(dir != 1);
    crate::variations::util::inc_orientation(&mut sdref.variation, orient);
    crate::variations::util::apply_locus_tags(&mut sdref.variation, tags);

    if qmean >= goodq {
        sdref.variation.hicnt = sdref.variation.hicnt.saturating_add(1);
    } else {
        sdref.variation.locnt = sdref.variation.locnt.saturating_add(1);
    }

    if sdref.start == 0 || sdref.start >= start_s {
        sdref.start = start_s;
    }
    if sdref.end == 0 || sdref.end <= end_e {
        sdref.end = end_e;
    }
    sdref.mates.push(Mate {
        mate_start: mate_start_ms,
        mate_end: mate_end_me,
        mate_len: mlen,
        start: start_s,
        end: end_e,
        pmean: pmean_rp,
        qmean,
        mqmean,
        nm,
    });

    if sdref.mstart == 0 || sdref.mstart >= mate_start_ms {
        sdref.mstart = mate_start_ms;
    }
    if sdref.mend == 0 || sdref.mend <= mate_end_me {
        sdref.mend = mate_start_ms.saturating_add(rlen);
    }
    if softp != 0 {
        if dir == 1 {
            if (i64::from(softp) - i64::from(sdref.end)).abs() < 10 {
                let soft_count = sdref.soft.entry(softp).or_insert(0);
                *soft_count = soft_count.saturating_add(1);
            }
        } else {
            if (i64::from(softp) - i64::from(sdref.start)).abs() < 10 {
                let soft_count = sdref.soft.entry(softp).or_insert(0);
                *soft_count = soft_count.saturating_add(1);
            }
        }
    }
}

pub(crate) fn is_paired_and_same_chromosome(record: &SamRecord) -> bool {
    (record.flags & 0x1) != 0 && crate::bam::mate_reference_is_equal(record)
}

pub(crate) fn get_reference_length(cigar: &[(u32, CigarKind)]) -> u32 {
    cigar
        .iter()
        .filter(|&&(_, kind)| {
            matches!(
                kind,
                CigarKind::Match
                    | CigarKind::Deletion
                    | CigarKind::Skip
                    | CigarKind::SequenceMatch
                    | CigarKind::SequenceMismatch
            )
        })
        .fold(0u32, |acc, &(len, _)| acc.saturating_add(len))
}

/// Helper function to calculate the length of insertion and deletion CIGAR elements.
/// Ports `CigarParser.java:1636-1644`.
pub fn get_insertion_deletion_length(cigar: &[(u32, CigarKind)]) -> u32 {
    cigar
        .iter()
        .filter(|(_, kind)| matches!(kind, CigarKind::Insertion | CigarKind::Deletion))
        .fold(0u32, |acc, &(len, _)| acc.saturating_add(len))
}

/// Sum of query-consuming CIGAR operators (`M | I | S | = | X`) in `u64` (no `u32` wrap).
/// Used by the BAM record query-consumption consistency gate (SAMv1 §1.4.6).
pub fn query_consumed_len(cigar: &[(u32, CigarKind)]) -> u64 {
    cigar
        .iter()
        .filter(|(_, kind)| {
            matches!(
                kind,
                CigarKind::Match
                    | CigarKind::Insertion
                    | CigarKind::SoftClip
                    | CigarKind::SequenceMatch
                    | CigarKind::SequenceMismatch
            )
        })
        .map(|&(len, _)| u64::from(len))
        .sum()
}

/// Coalesce contiguous runs of `M`, `=`, and `X` CIGAR operations in-place into `(acc_len, CigarKind::Match)`
/// using `u32::saturating_add`, preserving all other `CigarKind` operations verbatim without heap allocation.
pub fn coalesce_eqx_into_match(elements: &mut Vec<(u32, CigarKind)>) {
    let mut prev_was_match = false;
    let mut needs_coalesce = false;
    for &(_, kind) in elements.iter() {
        match kind {
            CigarKind::SequenceMatch | CigarKind::SequenceMismatch => {
                needs_coalesce = true;
                break;
            }
            CigarKind::Match => {
                if prev_was_match {
                    needs_coalesce = true;
                    break;
                }
                prev_was_match = true;
            }
            _ => {
                prev_was_match = false;
            }
        }
    }
    if !needs_coalesce {
        return;
    }

    let mut write_idx: usize = 0;
    let total = elements.len();
    for read_idx in 0..total {
        let Some(&(len, kind)) = elements.get(read_idx) else {
            break;
        };
        if matches!(
            kind,
            CigarKind::Match | CigarKind::SequenceMatch | CigarKind::SequenceMismatch
        ) {
            if let Some(prev_idx) = write_idx.checked_sub(1) {
                if let Some((prev_len, CigarKind::Match)) = elements.get_mut(prev_idx) {
                    *prev_len = prev_len.saturating_add(len);
                    continue;
                }
            }
            if let Some(slot) = elements.get_mut(write_idx) {
                *slot = (len, CigarKind::Match);
            }
            write_idx = write_idx.saturating_add(1);
        } else {
            if write_idx != read_idx {
                if let Some(slot) = elements.get_mut(write_idx) {
                    *slot = (len, kind);
                }
            }
            write_idx = write_idx.saturating_add(1);
        }
    }
    elements.truncate(write_idx);
}

/// Permanently strips consecutive strictly-positive (`len > 0`) outer
/// `CigarKind::HardClip` and `CigarKind::Pad` elements in place
/// (`AstraZeneca-NGS/VarDictJava#341`, `AstraZeneca-NGS/VarDictJava#103`,
/// `Kennedy-Lab-UW/VarDictJava@9a0beb0d`), leaving `len == 0` elements untouched
/// so `CigarModifier` rejects malformed inputs with `Err(VardictError::JavaThrows)`.
pub fn strip_outer_positive_hard_clips_and_pads(elements: &mut Vec<(u32, CigarKind)>) {
    while let Some(&(len, kind)) = elements.last() {
        if len > 0 && matches!(kind, CigarKind::HardClip | CigarKind::Pad) {
            elements.pop();
        } else {
            break;
        }
    }
    let lead = elements
        .iter()
        .take_while(|&&(len, kind)| len > 0 && matches!(kind, CigarKind::HardClip | CigarKind::Pad))
        .count();
    if lead > 0 {
        elements.drain(..lead);
    }
}

/// Returns `true` when a non-long-read alignment carries bilateral soft-clips matching
/// VarDictJava's `BEGIN_dig_dig_S_ANY_dig_dig_S_END` (`^\d\dS.*\d\dS$`: leading `10..=99S`
/// and trailing `>= 10S`, `Patterns.java:161`, `CigarParser.java:296-299`) and is not
/// rescued by Switch 54 (`CompatProfile::cigar_rescue_anchored_dual_sclip`, `Issue #199`).
///
/// Called identically from `CigarParser::parse_cigar`, `scan_multi_tile_max_read_lengths`
/// (`replay_prescan_candidate`), and `complex_ref::gate_and_realign_record` to preserve
/// `Tiled == Untiled` and `M_conflict` reference-depth invariance.
#[inline]
pub(crate) fn should_drop_bilateral_soft_clip(
    config: &Config,
    cigar_elements: &[(u32, CigarKind)],
) -> bool {
    if config.effective_long_read_mode() || cigar_elements.len() < 2 {
        return false;
    }
    let (Some(&(len_first, CigarKind::SoftClip)), Some(&(len_last, CigarKind::SoftClip))) =
        (cigar_elements.first(), cigar_elements.last())
    else {
        return false;
    };
    if !(10..=99).contains(&len_first) || len_last < 10 {
        return false;
    }
    if !config.compat.cigar_rescue_anchored_dual_sclip {
        return true;
    }
    let include_eqx = config.compat.eqx_cigar_read_length;
    let mut aligned_mx = 0u64;
    let mut total_len_mis = 0u64;
    for &(len, kind) in cigar_elements {
        let len64 = u64::from(len);
        match kind {
            CigarKind::Match => {
                aligned_mx = aligned_mx.saturating_add(len64);
                total_len_mis = total_len_mis.saturating_add(len64);
            }
            CigarKind::SequenceMatch | CigarKind::SequenceMismatch if include_eqx => {
                aligned_mx = aligned_mx.saturating_add(len64);
                total_len_mis = total_len_mis.saturating_add(len64);
            }
            CigarKind::Insertion | CigarKind::SoftClip => {
                total_len_mis = total_len_mis.saturating_add(len64);
            }
            _ => {}
        }
    }
    let min_anchored = u64::from(config.minmatch.max(25));
    !(aligned_mx >= min_anchored && aligned_mx.saturating_mul(2) >= total_len_mis)
}

/// Helper to calculate the read length including matched, soft-clipped, and insertion segments,
/// plus `=` (`SequenceMatch`) and `X` (`SequenceMismatch`) when `include_eqx` is `true`.
/// Ports `CigarParser.java:1605-1614`.
pub fn get_soft_clipped_length_compat(cigar: &[(u32, CigarKind)], include_eqx: bool) -> u32 {
    cigar
        .iter()
        .filter(|(_, kind)| {
            matches!(
                kind,
                CigarKind::Match | CigarKind::Insertion | CigarKind::SoftClip
            ) || (include_eqx
                && matches!(kind, CigarKind::SequenceMatch | CigarKind::SequenceMismatch))
        })
        .fold(0u32, |acc, &(len, _)| acc.saturating_add(len))
}

/// Helper to calculate the read length including matched, soft-clipped and insertions segments.
/// Ports `CigarParser.java:1605-1614`.
#[inline]
pub fn get_soft_clipped_length(cigar: &[(u32, CigarKind)]) -> u32 {
    get_soft_clipped_length_compat(cigar, false)
}

/// Parse the `-a` amplicon parameter "distance:fraction" into (distance, fraction).
/// Ports `CigarParser.parseCigarWithAmpCase` (`CigarParser.java:1311-1321`):
/// `split(":")[0]` via `Integer.parseInt` (strict, no whitespace) and `split[1]` via
/// `Double.parseDouble` (trims surrounding whitespace). Falls back to (10, 0.95) on
/// parse failure, matching the Java `NumberFormatException` catch.
pub(crate) fn parse_amp_param(param: &str) -> (i32, f64) {
    crate::config::parse_amplicon_param(param).unwrap_or((10, 0.95))
}

/// Sum of `[MD=X]` segment lengths (`Patterns.java:152` `ALIGNED_LENGTH_MD = "(\\d+)[MD=X]"`,
/// used by `CigarParser.skipSitesOutRegionOfInterest` at `CigarParser.java:639`).
pub(crate) fn get_aligned_length_md_eqx(elements: &[(u32, CigarKind)]) -> u32 {
    elements
        .iter()
        .filter(|(_, kind)| {
            matches!(
                kind,
                CigarKind::Match
                    | CigarKind::Deletion
                    | CigarKind::SequenceMatch
                    | CigarKind::SequenceMismatch
            )
        })
        .fold(0u32, |acc, &(len, _)| acc.saturating_add(len))
}

/// Ports `CigarParser.parseCigarWithAmpCase`. Returns true if the read should be
/// filtered out (does not belong to the amplicon).
#[cfg(test)]
fn parse_cigar_with_amp_case(
    cigar_elements: &[(u32, CigarKind)],
    record: &crate::bam::SamRecord,
    is_mate_ref_name_equal: bool,
    region: &crate::regions::Region,
    distance_to_amplicon: i32,
    overlap_fraction: f64,
    include_eqx: bool,
) -> bool {
    parse_cigar_with_amp_case_ext(
        cigar_elements,
        record,
        is_mate_ref_name_equal,
        region,
        distance_to_amplicon,
        overlap_fraction,
        include_eqx,
        false,
    )
}

/// Ports `CigarParser.parseCigarWithAmpCase` (`CigarParser.java:1320-1367`), extended
/// with single-primer extension (`-sp` / `--amplicon-single-primer`) support
/// (`AstraZeneca-NGS/VarDictJava#301`, `AstraZeneca-NGS/VarDictJava#303`,
/// `AstraZeneca-NGS/VarDictJava#326`, `AstraZeneca-NGS/VarDict#191`).
/// Returns `true` if the read should be filtered out (does not belong to the amplicon).
#[expect(
    clippy::too_many_arguments,
    reason = "ports CigarParser.parseCigarWithAmpCase parameters plus eqx and single_primer flags"
)]
pub(crate) fn parse_cigar_with_amp_case_ext(
    cigar_elements: &[(u32, CigarKind)],
    record: &crate::bam::SamRecord,
    is_mate_ref_name_equal: bool,
    region: &crate::regions::Region,
    distance_to_amplicon: i32,
    overlap_fraction: f64,
    include_eqx: bool,
    single_primer: bool,
) -> bool {
    if cigar_elements.is_empty() {
        return false;
    }
    let read_length = i64::from(crate::bam::get_aligned_length_md_compat(
        cigar_elements,
        include_eqx,
    ));
    let read_start = record.alignment_start.map_or(0i64, |p| i64::from(p.0));
    let read_end = read_start + read_length - 1;
    let mut segstart = read_start;
    let mut segend = read_end;
    let region_start = i64::from(region.start.0);
    let region_end = i64::from(region.end.0);
    let distance_to_amplicon = i64::from(distance_to_amplicon);
    let tlen = i64::from(record.template_length);

    if single_primer {
        if read_length <= 0 || read_end < region_start || read_start > region_end {
            return true;
        }
        if is_mate_ref_name_equal && tlen != 0 {
            if tlen > 0 {
                segend = segstart + tlen - 1;
            } else {
                segstart = record.mate_alignment_start.map_or(0i64, |p| i64::from(p.0));
                segend = segstart - tlen - 1;
            }
        }
        let amp = region.amplicon.as_ref();
        let primed_5p_only = amp
            .is_some_and(|a| a.insert_start.0 > region.start.0 && a.insert_end.0 >= region.end.0);
        let primed_3p_only = amp
            .is_some_and(|a| a.insert_end.0 < region.end.0 && a.insert_start.0 <= region.start.0);
        if primed_5p_only {
            return (segstart - region_start).abs() > distance_to_amplicon;
        }
        if primed_3p_only {
            return (segend - region_end).abs() > distance_to_amplicon;
        }
        return (segstart - region_start).abs() > distance_to_amplicon
            && (segend - region_end).abs() > distance_to_amplicon;
    }

    let first_op = cigar_elements.first().map(|&(_, op)| op);
    let last_op = cigar_elements.last().map(|&(_, op)| op);

    // Java `!(ratio > overlapFraction)` is true for NaN too; partial_cmp != Greater matches that.
    let not_gt =
        |ratio: f64| ratio.partial_cmp(&overlap_fraction) != Some(std::cmp::Ordering::Greater);

    if first_op == Some(CigarKind::SoftClip) {
        let ts1 = segstart.max(region_start);
        let te1 = segend.min(region_end);
        not_gt((ts1 - te1).abs() as f64 / (segend - segstart) as f64)
    } else if last_op == Some(CigarKind::SoftClip) {
        let ts1 = segstart.max(region_start);
        let te1 = segend.min(region_end);
        not_gt((te1 - ts1).abs() as f64 / (segend - segstart) as f64)
    } else {
        if is_mate_ref_name_equal && tlen != 0 {
            if tlen > 0 {
                segend = segstart + tlen - 1;
            } else {
                segstart = record.mate_alignment_start.map_or(0i64, |p| i64::from(p.0));
                segend = segstart - tlen - 1;
            }
        }
        let ts1 = segstart.max(region_start);
        let te1 = segend.min(region_end);
        (segstart - region_start).abs() > distance_to_amplicon
            || (segend - region_end).abs() > distance_to_amplicon
            || (ts1 - te1).abs() as f64 / (segend - segstart) as f64 <= overlap_fraction
    }
}

/// Helper to calculate the read length including matched and insertion segments,
/// plus `=` (`SequenceMatch`) and `X` (`SequenceMismatch`) when `include_eqx` is `true`.
/// Ports `CigarParser.java:1621-1629`.
pub fn get_match_insertion_length_compat(cigar: &[(u32, CigarKind)], include_eqx: bool) -> u32 {
    cigar
        .iter()
        .filter(|(_, kind)| {
            matches!(kind, CigarKind::Match | CigarKind::Insertion)
                || (include_eqx
                    && matches!(kind, CigarKind::SequenceMatch | CigarKind::SequenceMismatch))
        })
        .fold(0u32, |acc, &(len, _)| acc.saturating_add(len))
}

/// Helper to calculate the read length including matched and insertions segments.
/// Ports `CigarParser.java:1621-1629`.
#[inline]
pub fn get_match_insertion_length(cigar: &[(u32, CigarKind)]) -> u32 {
    get_match_insertion_length_compat(cigar, false)
}

/// Fused single-lookup form of the old MNV guard conjunction
/// `is_has_and_not_equals(ref, chr, pos, qb) && is_not_equals_n(get_base(..))`:
/// one `get_base` (linear region scan + map lookups) per evaluation instead
/// of two identical ones. Truth table identical by construction (unit-tested).
/// `None` query base (read exhausted) yields `false` instead of panicking on a
/// bare index (AGENTS.md §9); the old code only survived that case by never
/// reaching it. Ports `CigarParser.java` MNV-growth mismatch gate.
#[cfg(test)]
#[inline]
fn ref_mismatch_not_n(reference: &Reference, chr: &str, pos: u32, query_base: Option<u8>) -> bool {
    match (reference.get_base(chr, pos), query_base) {
        (Some(ref_base), Some(qb)) => ref_base != qb && ref_base != b'N' && ref_base != b'n',
        _ => false,
    }
}

fn is_mnp(s: &str) -> bool {
    let mut parts = s.split('&');
    if let (Some(first), Some(second), None) = (parts.next(), parts.next(), parts.next()) {
        if first.len() == 1 {
            let is_first_base = first
                .bytes()
                .all(|b| matches!(b, b'A' | b'T' | b'G' | b'C' | b'a' | b't' | b'g' | b'c'));
            let is_second_base = second
                .bytes()
                .all(|b| matches!(b, b'A' | b'T' | b'G' | b'C' | b'a' | b't' | b'g' | b'c'));
            return is_first_base && is_second_base && !second.is_empty();
        }
    }
    false
}

fn increment(hash: &mut BTreeMap<i32, rustc_hash::FxHashMap<String, i32>>, k1: i32, k2: &str) {
    let map = hash.entry(k1).or_default();
    if let Some(cnt) = map.get_mut(k2) {
        *cnt = cnt.saturating_add(1);
    } else {
        map.insert(k2.to_owned(), 1);
    }
}

fn inc_cnt(hash: &mut rustc_hash::FxHashMap<i32, i32>, start: i32, count: i32) {
    let entry = hash.entry(start).or_default();
    *entry = entry.saturating_add(count);
}

fn get_variation_from_seq(sclip: &mut Sclip, idx: i32, ch: u8) -> &mut Variation {
    let map = sclip.seq.entry(idx).or_default();
    map.entry(ch).or_insert_with(Variation::new)
}

pub(crate) fn reverse_complement_seed17(
    record: &SamRecord,
    start_index: isize,
    length: usize,
    take_rc_head: bool,
) -> Option<[u8; 17]> {
    let start_idx = if start_index < 0 {
        record
            .sequence
            .len()
            .checked_sub(start_index.unsigned_abs())?
    } else {
        usize::try_from(start_index).ok()?
    };
    let end_idx = start_idx.saturating_add(length).min(record.sequence.len());
    let sub = record.sequence.get(start_idx..end_idx)?;
    let raw17 = if take_rc_head {
        sub.get(sub.len().checked_sub(17)?..)?
    } else {
        sub.get(..17)?
    };
    let mut seed = [0u8; 17];
    seed.copy_from_slice(raw17);
    crate::util::reverse_complement(&mut seed);
    Some(seed)
}

fn get_reverse_complemented_sequence(
    record: &SamRecord,
    mut start_index: isize,
    length: usize,
) -> Vec<u8> {
    let Ok(read_len) = isize::try_from(record.sequence.len()) else {
        return Vec::new();
    };
    if start_index < 0 {
        start_index = read_len.saturating_add(start_index);
    }
    let Ok(start_idx) = usize::try_from(start_index) else {
        return Vec::new();
    };
    if let Some(sub_slice) = record
        .sequence
        .get(start_idx..start_idx.saturating_add(length).min(record.sequence.len()))
    {
        let mut sub = sub_slice.to_vec();
        crate::util::reverse_complement(&mut sub);
        sub
    } else {
        Vec::new()
    }
}

/// Main pileup / CIGAR parsing engine interface.
/// Ports `CigarParser.java:75-150`.
pub fn pileup(
    records: &[SamRecord],
    reference: &Reference,
    region: &Region,
    config: &Config,
    svflag: bool,
    total_reads: i32,
    duplicate_reads: i32,
    seed_max_read_length: i32,
) -> Result<VariationData, VardictError> {
    let mut parser = CigarParser::new(
        reference,
        region,
        config,
        svflag,
        total_reads,
        duplicate_reads,
        seed_max_read_length,
    );
    for record in records {
        parser.parse_cigar(record)?;
    }
    Ok(parser.into_variation_data())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::types::Pos1;

    #[test]
    fn allele_key_preserves_case() {
        // `allele_key` must return identical keys to `(base as char).to_string()`
        // (Java char cast): lowercase `n` stays `"n"`, never folds to `"N"`.
        let mut buf = [0u8; 4];
        for (base, want) in [
            (b'A', "A"),
            (b'C', "C"),
            (b'G', "G"),
            (b'T', "T"),
            (b'N', "N"),
            (b'n', "n"),
            (b'a', "a"),
            (b'c', "c"),
            (b'g', "g"),
            (b't', "t"),
        ] {
            assert_eq!(allele_key(base, &mut buf), want);
        }
        assert_eq!(allele_key(b'X', &mut buf), "X");
    }

    #[test]
    fn ref_mismatch_not_n_fuses_double_lookup() {
        // H1 direction: the MNV look-ahead evaluated `is_has_and_not_equals`
        // (one `get_base`: linear region scan + map lookups) AND
        // `is_not_equals_n(get_base(..))` (a second, identical `get_base`) per
        // base. `ref_mismatch_not_n` must equal that conjunction with one lookup.
        let mut reference = Reference::new();
        reference
            .loaded_regions
            .push(crate::reference::LoadedRegion {
                chr: "chr1".to_string(),
                sequence_start: 1,
                sequence_end: 20,
            });
        let mut seq = vec![b'A'; 20];
        seq[10] = b'N'; // pos 11
        seq[11] = b'G'; // pos 12
        reference.region_sequences.push(seq.clone());
        reference
            .reference_sequences
            .insert("chr1".to_string(), seq);
        // (query_base, pos, expected conjunction)
        for (qb, pos, want) in [
            (Some(b'C'), 10u32, true),  // A != C, ref not N
            (Some(b'A'), 10u32, false), // ref == query
            (Some(b'C'), 11u32, false), // ref is N
            (Some(b'N'), 11u32, false), // ref == query (both N)
            (Some(b'C'), 99u32, false), // pos uncovered -> None
            (Some(b'n'), 10u32, true),  // A != n, ref not N
            (Some(b'A'), 12u32, true),  // G != A, ref not N
            (Some(b'G'), 12u32, false), // ref == query
            (None, 10u32, false),       // read exhausted -> no growth, no panic
        ] {
            assert_eq!(
                ref_mismatch_not_n(&reference, "chr1", pos, qb),
                want,
                "qb={:?} pos={}",
                qb.map(|b| b as char),
                pos
            );
        }
    }

    #[test]
    fn mnv_growth_records_identical_hicnt_locnt_qmean_nm() {
        // Parity anchor for the MNV look-ahead hoist: a two-base MNV must keep
        // producing identical hicnt/locnt/qmean/nm into tovars/realign inputs.
        let mut reference = Reference::new();
        reference
            .loaded_regions
            .push(crate::reference::LoadedRegion {
                chr: "chr1".to_string(),
                sequence_start: 1,
                sequence_end: 100,
            });
        let seq = vec![b'A'; 100];
        reference.region_sequences.push(seq.clone());
        reference
            .reference_sequences
            .insert("chr1".to_string(), seq);
        let region = Region {
            chr: "chr1".to_string(),
            start: Pos1(1),
            end: Pos1(100),
            gene: "G".to_string(),
            amplicon: None,
        };
        let mut config = Config::default();
        // Isolate the pileup MNV loop from CigarModifier rewriting (realign=1
        // would soft-clip/shift the mismatching 5' bases before pileup).
        config.realign = 0;
        let mut parser = CigarParser::new(&reference, &region, &config, false, 0, 0, 0);
        let rec = SamRecord {
            name: b"r_mnv".to_vec(),
            flags: 0,
            reference_name: Some("chr1".to_string()),
            alignment_start: Some(Pos1(10)),
            alignment_end: Some(Pos1(17)),
            mapping_quality: Some(60),
            cigar: vec![(8, CigarKind::Match)],
            sequence: b"CGAAAAAA".to_vec(),
            quality_scores: vec![70; 8],
            mate_reference_name: None,
            mate_alignment_start: None,
            template_length: 0,
            nm: Some(2),
            sa: None,
            mc: None,
            mq: None,
            ..SamRecord::default()
        };
        parser.parse_cigar(&rec).unwrap();
        let hv = parser
            .non_insertion_variants
            .get(&10)
            .and_then(|entry| entry.map.get("C&G"))
            .expect("MNV variation C&G at pos 10 must exist");
        assert_eq!(hv.cnt, 1);
        assert_eq!(hv.hicnt, 1);
        assert_eq!(hv.locnt, 0);
        assert_eq!(hv.qmean, 37.0);
        assert_eq!(hv.nm, 1.0);
        assert_eq!(hv.pmean, 2.0);
        assert_eq!(hv.mqmean, 60.0);
    }

    #[test]
    fn mismatch_gate() {
        let reference = Reference::new();
        let region = Region {
            chr: "chr1".to_string(),
            start: Pos1(10),
            end: Pos1(100),
            gene: "TEST".to_string(),
            amplicon: None,
        };
        let mut config = Config::default();
        config.max_mismatches = 2;

        let mut parser = CigarParser::new(&reference, &region, &config, false, 0, 0, 0);

        let record_pass = SamRecord {
            name: b"read1".to_vec(),
            flags: 0,
            reference_name: Some("chr1".to_string()),
            alignment_start: Some(Pos1(10)),
            alignment_end: Some(Pos1(20)),
            mapping_quality: Some(60),
            cigar: vec![(10, CigarKind::Match)],
            sequence: b"AAAAAAAAAA".to_vec(),
            quality_scores: vec![30; 10],
            mate_reference_name: None,
            mate_alignment_start: None,
            template_length: 0,
            nm: Some(1),
            sa: None,
            mc: None,
            mq: None,
            ..SamRecord::default()
        };

        let record_indel_pass = SamRecord {
            name: b"read3".to_vec(),
            flags: 0,
            reference_name: Some("chr1".to_string()),
            alignment_start: Some(Pos1(10)),
            alignment_end: Some(Pos1(20)),
            mapping_quality: Some(60),
            cigar: vec![(8, CigarKind::Match), (2, CigarKind::Insertion)],
            sequence: b"AAAAAAAAAA".to_vec(),
            quality_scores: vec![30; 10],
            mate_reference_name: None,
            mate_alignment_start: None,
            template_length: 0,
            nm: Some(4),
            sa: None,
            mc: None,
            mq: None,
            ..SamRecord::default()
        };

        assert!(parser.parse_cigar(&record_pass).is_ok());
        assert_eq!(get_insertion_deletion_length(&record_pass.cigar), 0);
        assert_eq!(get_insertion_deletion_length(&record_indel_pass.cigar), 2);
    }

    #[test]
    fn filter_double_softclips() {
        let reference = Reference::new();
        let region = Region {
            chr: "chr1".to_string(),
            start: Pos1(10),
            end: Pos1(100),
            gene: "TEST".to_string(),
            amplicon: None,
        };
        let config = Config::default();

        let mut parser = CigarParser::new(&reference, &region, &config, false, 0, 0, 0);

        let record = SamRecord {
            name: b"read1".to_vec(),
            flags: 0,
            reference_name: Some("chr1".to_string()),
            alignment_start: Some(Pos1(10)),
            alignment_end: Some(Pos1(30)),
            mapping_quality: Some(60),
            cigar: vec![
                (12, CigarKind::SoftClip),
                (10, CigarKind::Match),
                (15, CigarKind::SoftClip),
            ],
            sequence: b"AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA".to_vec(),
            quality_scores: vec![30; 37],
            mate_reference_name: None,
            mate_alignment_start: None,
            template_length: 0,
            nm: None,
            sa: None,
            mc: None,
            mq: None,
            ..SamRecord::default()
        };

        parser.parse_cigar(&record).unwrap();
        assert_eq!(parser.max_read_length, 0);
    }

    #[test]
    fn match_loop_test() {
        // Setup Reference with a simple chromosome and sequence
        let mut reference = Reference::new();
        reference
            .loaded_regions
            .push(crate::reference::LoadedRegion {
                chr: "chr1".to_string(),
                sequence_start: 1,
                sequence_end: 20,
            });
        reference
            .reference_sequences
            .insert("chr1".to_string(), b"ACGTACGTACGTACGTACGT".to_vec());

        let region = Region {
            chr: "chr1".to_string(),
            start: Pos1(1),
            end: Pos1(20),
            gene: "TEST".to_string(),
            amplicon: None,
        };

        let mut config = Config::default();
        config.realign = 0;
        let mut parser = CigarParser::new(&reference, &region, &config, false, 0, 0, 0);

        // A read record with matches and mismatches
        let record = SamRecord {
            name: b"read1".to_vec(),
            flags: 0,
            reference_name: Some("chr1".to_string()),
            alignment_start: Some(Pos1(1)),
            alignment_end: Some(Pos1(5)),
            mapping_quality: Some(60),
            cigar: vec![(5, CigarKind::Match)],
            // Ref:   A C G T A
            // Read:  A C T T A   (mismatch G -> T at position 3)
            sequence: b"ACTTA".to_vec(),
            quality_scores: vec![60; 5],
            mate_reference_name: None,
            mate_alignment_start: None,
            template_length: 0,
            nm: Some(1),
            sa: None,
            mc: None,
            mq: None,
            ..SamRecord::default()
        };

        parser.parse_cigar(&record).unwrap();

        // At position 3 (1-based), we should have a Variation for "T" in non_insertion_variants
        let var_t = parser
            .non_insertion_variants
            .get(&3)
            .unwrap()
            .map
            .get("T")
            .unwrap();
        assert_eq!(var_t.cnt, 1);

        // At position 1 (1-based), we should have a Variation for "A" matching the reference
        let var_a = parser
            .non_insertion_variants
            .get(&1)
            .unwrap()
            .map
            .get("A")
            .unwrap();
        assert_eq!(var_a.cnt, 1);

        // Ref coverage should be incremented at each matched/mismatched position
        assert_eq!(parser.ref_coverage.get(&1), Some(&1));
        assert_eq!(parser.ref_coverage.get(&2), Some(&1));
        assert_eq!(parser.ref_coverage.get(&3), Some(&1));
        assert_eq!(parser.ref_coverage.get(&4), Some(&1));
        assert_eq!(parser.ref_coverage.get(&5), Some(&1));
    }

    #[test]
    fn del_test() {
        let mut reference = Reference::new();
        reference
            .loaded_regions
            .push(crate::reference::LoadedRegion {
                chr: "chr1".to_string(),
                sequence_start: 1,
                sequence_end: 20,
            });
        reference
            .reference_sequences
            .insert("chr1".to_string(), b"ACGTACGTACGT".to_vec());

        let region = Region {
            chr: "chr1".to_string(),
            start: Pos1(1),
            end: Pos1(20),
            gene: "TEST".to_string(),
            amplicon: None,
        };

        let mut config = Config::default();
        config.realign = 0;
        let mut parser = CigarParser::new(&reference, &region, &config, false, 0, 0, 0);

        let record = SamRecord {
            name: b"read1".to_vec(),
            flags: 0,
            reference_name: Some("chr1".to_string()),
            alignment_start: Some(Pos1(1)),
            alignment_end: Some(Pos1(7)),
            mapping_quality: Some(60),
            cigar: vec![
                (2, CigarKind::Match),
                (3, CigarKind::Deletion),
                (2, CigarKind::Match),
            ],
            sequence: b"ACGT".to_vec(),
            quality_scores: vec![60; 4],
            mate_reference_name: None,
            mate_alignment_start: None,
            template_length: 0,
            nm: Some(0),
            sa: None,
            mc: None,
            mq: None,
            ..SamRecord::default()
        };

        parser.parse_cigar(&record).unwrap();

        // At position 3 (1-based), we should have a Deletion Variation for "-3"
        let var_del = parser
            .non_insertion_variants
            .get(&3)
            .unwrap()
            .map
            .get("-3")
            .unwrap();
        assert_eq!(var_del.cnt, 1);
    }

    #[test]
    fn ins_test() {
        let mut reference = Reference::new();
        reference
            .loaded_regions
            .push(crate::reference::LoadedRegion {
                chr: "chr1".to_string(),
                sequence_start: 1,
                sequence_end: 20,
            });
        reference
            .reference_sequences
            .insert("chr1".to_string(), b"ACGTACGTACGT".to_vec());

        let region = Region {
            chr: "chr1".to_string(),
            start: Pos1(1),
            end: Pos1(20),
            gene: "TEST".to_string(),
            amplicon: None,
        };

        let mut config = Config::default();
        config.realign = 0;
        let mut parser = CigarParser::new(&reference, &region, &config, false, 0, 0, 0);

        let record = SamRecord {
            name: b"read1".to_vec(),
            flags: 0,
            reference_name: Some("chr1".to_string()),
            alignment_start: Some(Pos1(1)),
            alignment_end: Some(Pos1(4)),
            mapping_quality: Some(60),
            cigar: vec![
                (2, CigarKind::Match),
                (2, CigarKind::Insertion),
                (2, CigarKind::Match),
            ],
            sequence: b"ACTTGT".to_vec(),
            quality_scores: vec![60; 6],
            mate_reference_name: None,
            mate_alignment_start: None,
            template_length: 0,
            nm: Some(0),
            sa: None,
            mc: None,
            mq: None,
            ..SamRecord::default()
        };

        parser.parse_cigar(&record).unwrap();

        // At position 2 (1-based), we should have an Insertion Variation for "+TT"
        let var_ins = parser
            .insertion_variants
            .get(&2)
            .unwrap()
            .map
            .get("+TT")
            .unwrap();
        assert_eq!(var_ins.cnt, 1);
    }

    #[test]
    fn splice_test() {
        let mut reference = Reference::new();
        reference
            .loaded_regions
            .push(crate::reference::LoadedRegion {
                chr: "chr1".to_string(),
                sequence_start: 1,
                sequence_end: 20,
            });
        reference
            .reference_sequences
            .insert("chr1".to_string(), b"ACGTACGTACGT".to_vec());

        let region = Region {
            chr: "chr1".to_string(),
            start: Pos1(1),
            end: Pos1(20),
            gene: "TEST".to_string(),
            amplicon: None,
        };

        let mut config = Config::default();
        config.realign = 0;
        let mut parser = CigarParser::new(&reference, &region, &config, false, 0, 0, 0);

        let record = SamRecord {
            name: b"read1".to_vec(),
            flags: 0,
            reference_name: Some("chr1".to_string()),
            alignment_start: Some(Pos1(1)),
            alignment_end: Some(Pos1(9)),
            mapping_quality: Some(60),
            cigar: vec![
                (2, CigarKind::Match),
                (5, CigarKind::Skip),
                (2, CigarKind::Match),
            ],
            sequence: b"ACGT".to_vec(),
            quality_scores: vec![60; 4],
            mate_reference_name: None,
            mate_alignment_start: None,
            template_length: 0,
            nm: Some(0),
            sa: None,
            mc: None,
            mq: None,
            ..SamRecord::default()
        };

        parser.parse_cigar(&record).unwrap();

        assert!(parser.splice.contains("2-7"));
        assert_eq!(parser.splice_count.get("2-7"), Some(&[1]));
    }

    #[test]
    fn softclip_test() {
        let mut reference = Reference::new();
        reference
            .loaded_regions
            .push(crate::reference::LoadedRegion {
                chr: "chr1".to_string(),
                sequence_start: 1,
                sequence_end: 20,
            });
        reference
            .reference_sequences
            .insert("chr1".to_string(), b"ACGTACGTACGT".to_vec());

        let region = Region {
            chr: "chr1".to_string(),
            start: Pos1(1),
            end: Pos1(20),
            gene: "TEST".to_string(),
            amplicon: None,
        };

        let mut config = Config::default();
        config.realign = 0;
        let mut parser = CigarParser::new(&reference, &region, &config, false, 0, 0, 0);

        let record = SamRecord {
            name: b"read1".to_vec(),
            flags: 0,
            reference_name: Some("chr1".to_string()),
            alignment_start: Some(Pos1(1)),
            alignment_end: Some(Pos1(5)),
            mapping_quality: Some(60),
            cigar: vec![(2, CigarKind::SoftClip), (5, CigarKind::Match)],
            sequence: b"ATACGTA".to_vec(),
            quality_scores: vec![60; 7],
            mate_reference_name: None,
            mate_alignment_start: None,
            template_length: 0,
            nm: Some(0),
            sa: None,
            mc: None,
            mq: None,
            ..SamRecord::default()
        };

        parser.parse_cigar(&record).unwrap();

        // At position 1 (1-based), we should have a 5' soft clip entry
        assert!(parser.soft_clips_5_end.contains_key(&1));
    }

    fn chimeric_seed_test_record(sa: Option<String>) -> SamRecord {
        // 24bp 3' clip whose reverse-complement seeds uniquely into the reference.
        let clip = *b"CAGTGAATTACAGTTAAAAGATCG";
        let mut seq = b"ACGTA".to_vec();
        seq.extend_from_slice(&clip);
        SamRecord {
            name: b"read1".to_vec(),
            flags: 0,
            reference_name: Some("chrZ".to_string()),
            alignment_start: Some(Pos1(1)),
            alignment_end: Some(Pos1(5)),
            mapping_quality: Some(60),
            cigar: vec![(5, CigarKind::Match), (24, CigarKind::SoftClip)],
            sequence: seq,
            quality_scores: vec![60; 29],
            mate_reference_name: None,
            mate_alignment_start: None,
            template_length: 0,
            nm: Some(0),
            sa,
            mc: None,
            mq: None,
            ..SamRecord::default()
        }
    }

    #[test]
    fn softclip_3p_chimeric_seed_check_runs_without_sa_tag() {
        // ports CigarParser.java:1204-1216: a clip >= SEED_1 without an SA tag must
        // go through the seed-based chimeric check (the SA branch requires an SA tag).
        let mut reference = Reference::new();
        let ref_seq = vec![b'T'; 100];
        reference
            .reference_sequences
            .insert("chrZ".to_string(), ref_seq);
        reference
            .loaded_regions
            .push(crate::reference::LoadedRegion {
                chr: "chrZ".to_string(),
                sequence_start: 1,
                sequence_end: 100,
            });
        let record = chimeric_seed_test_record(None);
        let seq_tail = get_reverse_complemented_sequence(&record, -24, 24);
        let seed = seq_tail[seq_tail.len() - 17..].to_vec();
        assert_eq!(seed.len(), 17);
        reference.seed.insert(seed, vec![30]);

        let region = Region {
            chr: "chrZ".to_string(),
            start: Pos1(1),
            end: Pos1(100),
            gene: "T".to_string(),
            amplicon: None,
        };
        let config = Config::default();
        let mut parser = CigarParser::new(&reference, &region, &config, false, 0, 0, 0);

        parser.parse_cigar(&record).unwrap();

        // The clip is chimeric: no 3' cluster may be registered at the walk position.
        assert!(parser.soft_clips_3_end.is_empty());
    }

    #[test]
    fn softclip_3p_seed_check_skipped_when_sa_tag_present() {
        // ports CigarParser.java:1110-1128: with an SA tag present and len >= 20 only
        // the SA check runs; when it says non-chimeric the clip is registered even if
        // the seed would have matched.
        let mut reference = Reference::new();
        let ref_seq = vec![b'T'; 100];
        reference
            .reference_sequences
            .insert("chrZ".to_string(), ref_seq);
        reference
            .loaded_regions
            .push(crate::reference::LoadedRegion {
                chr: "chrZ".to_string(),
                sequence_start: 1,
                sequence_end: 100,
            });
        // Same unique seed as above; must be ignored because an SA tag exists.
        let record = chimeric_seed_test_record(Some("chrOther,30,+,24M,60,0".to_string()));
        let seq_tail = get_reverse_complemented_sequence(&record, -24, 24);
        let seed = seq_tail[seq_tail.len() - 17..].to_vec();
        reference.seed.insert(seed, vec![30]);

        let region = Region {
            chr: "chrZ".to_string(),
            start: Pos1(1),
            end: Pos1(100),
            gene: "T".to_string(),
            amplicon: None,
        };
        let config = Config::default();
        let mut parser = CigarParser::new(&reference, &region, &config, false, 0, 0, 0);

        parser.parse_cigar(&record).unwrap();

        // Non-chimeric per SA: the remaining clip is registered as usual.
        assert!(
            parser.soft_clips_3_end.keys().next().is_some(),
            "expected a 3' soft-clip cluster"
        );
    }

    #[test]
    fn sv_collection_uses_nm_minus_indel_length() {
        // ports CigarParser.java:227-236: SV structures receive NM - (I + D), not raw NM.
        let mut reference = Reference::new();
        reference
            .loaded_regions
            .push(crate::reference::LoadedRegion {
                chr: "chr1".to_string(),
                sequence_start: 1,
                sequence_end: 200,
            });
        reference
            .reference_sequences
            .insert("chr1".to_string(), vec![b'A'; 200]);

        let region = Region {
            chr: "chr1".to_string(),
            start: Pos1(1),
            end: Pos1(200),
            gene: "T".to_string(),
            amplicon: None,
        };
        let config = Config::default();
        let mut parser = CigarParser::new(&reference, &region, &config, false, 0, 0, 0);
        parser.max_read_length = 150;

        let record = SamRecord {
            name: b"read1".to_vec(),
            flags: 0x61, // paired, mate-reverse, read1, forward
            reference_name: Some("chr1".to_string()),
            alignment_start: Some(Pos1(10)),
            alignment_end: Some(Pos1(157)),
            mapping_quality: Some(60),
            cigar: vec![
                (40, CigarKind::Match),
                (3, CigarKind::Insertion),
                (107, CigarKind::Match),
            ],
            sequence: vec![b'A'; 150],
            quality_scores: vec![60; 150],
            mate_reference_name: Some("=".to_string()),
            mate_alignment_start: Some(Pos1(500)),
            template_length: -520, // negative -> duplication branch
            nm: Some(3),           // 3 == the 3I; adjusted NM must be 0
            sa: None,
            mc: None,
            mq: None,
            ..SamRecord::default()
        };

        parser.parse_cigar(&record).unwrap();

        let dup = parser.sv_structures.svfdup.last().expect("dup cluster");
        assert_eq!(dup.variation.cnt, 1);
        assert_eq!(dup.variation.nm, 0.0, "nm must be NM minus indel length");
        assert_eq!(dup.mates[0].nm, 0.0);
    }

    #[test]
    fn interchromosomal_sv_ignores_own_mapq_and_mate_mc_tag() {
        // ports CigarParser.java:2208-2215: the fusion branch filters on the MC tag
        // and the mate MQ tag, never on the read's own mapping quality.
        let mut reference = Reference::new();
        reference
            .reference_sequences
            .insert("chr1".to_string(), vec![b'A'; 200]);
        let region = Region {
            chr: "chr1".to_string(),
            start: Pos1(1),
            end: Pos1(200),
            gene: "T".to_string(),
            amplicon: None,
        };
        let config = Config::default();

        let mk_record = |mc: Option<String>, mq: Option<u8>| SamRecord {
            name: b"read1".to_vec(),
            flags: 0x61, // paired, mate-reverse, read1, forward
            reference_name: Some("chr1".to_string()),
            alignment_start: Some(Pos1(50)),
            alignment_end: Some(Pos1(73)),
            mapping_quality: Some(13), // above 10 but below 15: must not filter
            cigar: vec![(24, CigarKind::Match)],
            sequence: vec![b'A'; 24],
            quality_scores: vec![60; 24],
            mate_reference_name: Some("chr2".to_string()),
            mate_alignment_start: Some(Pos1(900)),
            template_length: 0,
            nm: Some(0),
            sa: None,
            mc,
            mq,
            ..SamRecord::default()
        };

        // Own MAPQ 13 but no MQ tag: Java collects the pair.
        let mut parser = CigarParser::new(&reference, &region, &config, false, 0, 0, 0);
        parser.max_read_length = 150;
        parser.parse_cigar(&mk_record(None, None)).unwrap();
        let fus = parser
            .sv_structures
            .svffus
            .get("chr2")
            .expect("fusion list");
        assert_eq!(fus.last().unwrap().variation.cnt, 1);

        // Mate MQ tag < 15: Java skips collection.
        let mut parser = CigarParser::new(&reference, &region, &config, false, 0, 0, 0);
        parser.max_read_length = 150;
        parser.parse_cigar(&mk_record(None, Some(10u8))).unwrap();
        assert!(!parser.sv_structures.svffus.contains_key("chr2"));

        // MC tag with clips on both ends: Java skips collection.
        let mut parser = CigarParser::new(&reference, &region, &config, false, 0, 0, 0);
        parser.max_read_length = 150;
        parser
            .parse_cigar(&mk_record(Some("20S50M23S".to_string()), None))
            .unwrap();
        assert!(!parser.sv_structures.svffus.contains_key("chr2"));
    }

    #[test]
    fn del_branch_dup_disc_bump_uses_abs_distance() {
        // ports CigarParser.java:2064: the deletion-tail dup disc bump uses
        // abs(start - svdupfend) <= MIN_D. Signed forms exist only in the
        // inversion-tail block (CigarParser.java:2191-2202).
        let mut reference = Reference::new();
        reference
            .reference_sequences
            .insert("chr1".to_string(), vec![b'A'; 300]);
        let region = Region {
            chr: "chr1".to_string(),
            start: Pos1(1),
            end: Pos1(300),
            gene: "T".to_string(),
            amplicon: None,
        };
        let config = Config::default();
        let mut parser = CigarParser::new(&reference, &region, &config, false, 0, 0, 0);
        parser.max_read_length = 100;

        // Dup cluster ending far to the RIGHT of the upcoming read:
        // |start - svdupfend| = 200 > MIN_D -> must NOT bump.
        // Mate-reverse flag (0x20) makes dirnum*mdirnum == -1 with positive
        // template length -> deletion branch. Mate placed far away so the
        // recomputed |mlen| = mateStart+softclips-start = 950 clears Java's
        // INSSIZE+INSSTD gate (:2038) — the disc bumps live inside it.
        // Pre-seeded del cluster guards branch entry: its tail bump uses
        // |start - svdelfend(0)| = 50 <= MINSVCDIST*maxReadLength = 150.
        let mut sc = Sclip::new();
        sc.end = 250;
        parser.sv_structures.svfdup.push(sc);
        parser.sv_structures.svdupfend = 250;
        parser.sv_structures.svfdel.push(Sclip::new());

        let record = SamRecord {
            name: b"read1".to_vec(),
            flags: 0x21, // paired + mate reverse -> deletion branch
            reference_name: Some("chr1".to_string()),
            alignment_start: Some(Pos1(50)),
            alignment_end: Some(Pos1(177)),
            mapping_quality: Some(60),
            cigar: vec![(128, CigarKind::Match)],
            sequence: vec![b'A'; 128],
            quality_scores: vec![60; 128],
            mate_reference_name: Some("=".to_string()),
            mate_alignment_start: Some(Pos1(1000)),
            template_length: 1000,
            nm: Some(0),
            sa: None,
            mc: None,
            mq: None,
            ..SamRecord::default()
        };

        parser.parse_cigar(&record).unwrap();

        let del = parser.sv_structures.svfdel.first().unwrap();
        assert_eq!(
            del.disc, 1,
            "deletion cluster within MINSVCDIST*maxReadLength must bump"
        );
        let dup = parser.sv_structures.svfdup.first().unwrap();
        assert_eq!(
            dup.disc, 0,
            "abs(start - svdupfend) > MIN_D must not fire on far-left starts"
        );
    }

    #[test]
    fn inversion_tail_disc_bump_uses_signed_distance() {
        // ports CigarParser.java:2191-2202: the INVERSION branch's tail-bump
        // block (reached when mlen != 0 but |mlen| <= 3*maxReadLength, so no
        // inversion cluster is created) uses SIGNED start - tail comparisons
        // with NO abs(). W2.2 erratum restore: the old deleted test exercised
        // this signed site while claiming to cover the abs() deletion-branch
        // site (see del_branch_dup_disc_bump_uses_abs_distance above).
        //
        // svfdup ends at 250, read starts at 50: start - svdupfend = -200,
        // which is <= MIN_D(75) signed -> MUST bump, although |diff| = 200
        // would reject under an abs() form. svrdel ends at -100:
        // start - svdelrend = +150 > 75 -> must NOT bump.
        let mut reference = Reference::new();
        reference
            .reference_sequences
            .insert("chr1".to_string(), vec![b'A'; 300]);
        let region = Region {
            chr: "chr1".to_string(),
            start: Pos1(1),
            end: Pos1(300),
            gene: "T".to_string(),
            amplicon: None,
        };
        let config = Config::default();
        let mut parser = CigarParser::new(&reference, &region, &config, false, 0, 0, 0);
        parser.max_read_length = 100;

        let mut dup_sc = Sclip::new();
        dup_sc.end = 250;
        parser.sv_structures.svfdup.push(dup_sc);
        parser.sv_structures.svdupfend = 250;
        let mut rdel_sc = Sclip::new();
        rdel_sc.end = -100;
        parser.sv_structures.svrdel.push(rdel_sc);
        parser.sv_structures.svdelrend = -100;

        let record = SamRecord {
            name: b"read1".to_vec(),
            flags: 0x1, // paired only: read and mate both forward -> dirnum*mdirnum == 1 -> inversion branch
            reference_name: Some("chr1".to_string()),
            alignment_start: Some(Pos1(50)),
            alignment_end: Some(Pos1(177)),
            mapping_quality: Some(60),
            cigar: vec![(128, CigarKind::Match)],
            sequence: vec![b'A'; 128],
            quality_scores: vec![60; 128],
            mate_reference_name: Some("=".to_string()),
            mate_alignment_start: Some(Pos1(1000)),
            template_length: 100, // != 0 but |mlen| <= 3*max_read_length -> skips cluster creation
            nm: Some(0),
            sa: None,
            mc: None,
            mq: None,
            ..SamRecord::default()
        };

        parser.parse_cigar(&record).unwrap();

        let dup = parser.sv_structures.svfdup.first().unwrap();
        assert_eq!(
            dup.disc, 1,
            "signed diff -200 <= MIN_D(75) must bump; an abs() form would reject at 200 > 75"
        );
        let rdel = parser.sv_structures.svrdel.first().unwrap();
        assert_eq!(rdel.disc, 0, "signed diff +150 > MIN_D(75) must not bump");
    }

    #[test]
    fn crispr_filter_uses_1based_start_without_extra_offset() {
        // ports CigarParser.java:288, 292-318, 634-646:
        // 1. `start` is already the 1-based alignment start (`position`), so
        //    `skipSitesOutRegionOfInterest` evaluates
        //    `cutSite - start > filterBp && start + rlen3 - cutSite > filterBp`
        //    without adding an extra +1 to `start`.
        // 2. `rlen3` uses `ALIGNED_LENGTH_MD` (`[MD=X]`, excluding `N`/Skip).
        // 3. The filter runs after `maxReadLength` is updated (:309-318).
        let mut reference = Reference::new();
        reference
            .loaded_regions
            .push(crate::reference::LoadedRegion {
                chr: "chr1".to_string(),
                sequence_start: 1,
                sequence_end: 100,
            });
        reference
            .reference_sequences
            .insert("chr1".to_string(), vec![b'A'; 100]);

        let region = Region {
            chr: "chr1".to_string(),
            start: Pos1(1),
            end: Pos1(100),
            gene: "T".to_string(),
            amplicon: None,
        };
        let mut config = Config::default();
        config.realign = 0;
        config.crispr_cutting_site = Some(50);
        config.crispr_flanking_size = Some(10);

        // Case 1: start = 39, rlen3 = 30.
        // Java: cutSite - start = 50 - 39 = 11 > 10 (true)
        //       start + rlen3 - cutSite = 39 + 30 - 50 = 19 > 10 (true) -> ACCEPTED.
        // Buggy +1 offset gives 50 - 40 = 10 > 10 (false) -> REJECTED.
        let mut parser_accept = CigarParser::new(&reference, &region, &config, false, 0, 0, 0);
        let read_accept = SamRecord {
            name: b"read_accept".to_vec(),
            flags: 0,
            reference_name: Some("chr1".to_string()),
            alignment_start: Some(Pos1(39)),
            alignment_end: Some(Pos1(68)),
            mapping_quality: Some(60),
            cigar: vec![(30, CigarKind::Match)],
            sequence: vec![b'A'; 30],
            quality_scores: vec![60; 30],
            mate_reference_name: None,
            mate_alignment_start: None,
            template_length: 0,
            nm: Some(0),
            sa: None,
            mc: None,
            mq: None,
            ..SamRecord::default()
        };
        parser_accept.parse_cigar(&read_accept).unwrap();
        assert_eq!(
            parser_accept.ref_coverage.get(&39),
            Some(&1),
            "read at 1-based start=39 satisfies 50 - 39 > 10 and must be kept"
        );

        // Case 2: start = 30, rlen3 = 30.
        // Java: start + rlen3 - cutSite = 30 + 30 - 50 = 10 > 10 (false) -> SKIPPED,
        //       but maxReadLength is updated before skipSitesOutRegionOfInterest (:309-318).
        // Buggy +1 offset gives 31 + 30 - 50 = 11 > 10 (true) -> ACCEPTED.
        let mut parser_reject = CigarParser::new(&reference, &region, &config, false, 0, 0, 0);
        let read_reject = SamRecord {
            name: b"read_reject".to_vec(),
            flags: 0,
            reference_name: Some("chr1".to_string()),
            alignment_start: Some(Pos1(30)),
            alignment_end: Some(Pos1(59)),
            mapping_quality: Some(60),
            cigar: vec![(30, CigarKind::Match)],
            sequence: vec![b'A'; 30],
            quality_scores: vec![60; 30],
            mate_reference_name: None,
            mate_alignment_start: None,
            template_length: 0,
            nm: Some(0),
            sa: None,
            mc: None,
            mq: None,
            ..SamRecord::default()
        };
        parser_reject.parse_cigar(&read_reject).unwrap();
        assert!(
            parser_reject.ref_coverage.is_empty(),
            "read at 1-based start=30 has 30 + 30 - 50 == 10 (not > 10) and must be skipped"
        );
        assert_eq!(
            parser_reject.max_read_length, 30,
            "CigarParser.java:309-318 updates maxReadLength before skipSitesOutRegionOfInterest"
        );

        // Case 3: Spliced CIGAR (15M20N15M at start=30, end=79).
        // Java ALIGNED_LENGTH_MD ([MD=X], excluding N/Skip) gives rlen3 = 30 -> 30 + 30 - 50 = 10 -> SKIPPED.
        // Including N (get_reference_length = 50) gives 30 + 50 - 50 = 30 > 10 -> ACCEPTED.
        let mut parser_spliced = CigarParser::new(&reference, &region, &config, false, 0, 0, 0);
        let read_spliced = SamRecord {
            alignment_end: Some(Pos1(79)),
            cigar: vec![
                (15, CigarKind::Match),
                (20, CigarKind::Skip),
                (15, CigarKind::Match),
            ],
            ..read_reject
        };
        parser_spliced.parse_cigar(&read_spliced).unwrap();
        assert!(
            parser_spliced.ref_coverage.is_empty(),
            "spliced read 15M20N15M has ALIGNED_LENGTH_MD = 30 (not 50) and must be skipped"
        );
        assert_eq!(parser_spliced.max_read_length, 30);

        // Case 4: `=`/`X` CIGAR (`75=1X74=` at start=125 under -J 200 -j 25).
        // Ports Patterns.java:152 (`ALIGNED_LENGTH_MD = "(\\d+)[MD=X]"`) + CigarParser.java:639:
        // rlen3 = 150 -> 200 - 125 = 75 > 25 && 125 + 150 - 200 = 75 > 25 -> ACCEPTED.
        let mut ref_eqx = Reference::new();
        ref_eqx.loaded_regions.push(crate::reference::LoadedRegion {
            chr: "chr1".to_string(),
            sequence_start: 1,
            sequence_end: 300,
        });
        ref_eqx.region_sequences.push(vec![b'A'; 300]);
        ref_eqx
            .reference_sequences
            .insert("chr1".to_string(), vec![b'A'; 300]);
        let reg_eqx = Region {
            chr: "chr1".to_string(),
            start: Pos1(100),
            end: Pos1(300),
            gene: "T".to_string(),
            amplicon: None,
        };
        let mut cfg_eqx = Config::default();
        cfg_eqx.realign = 0;
        cfg_eqx.crispr_cutting_site = Some(200);
        cfg_eqx.crispr_flanking_size = Some(25);
        let mut parser_eqx = CigarParser::new(&ref_eqx, &reg_eqx, &cfg_eqx, false, 0, 0, 0);
        let mut seq_eqx = vec![b'A'; 150];
        seq_eqx[75] = b'C';
        let read_eqx = SamRecord {
            name: b"read_eqx".to_vec(),
            flags: 0,
            reference_name: Some("chr1".to_string()),
            alignment_start: Some(Pos1(125)),
            alignment_end: Some(Pos1(274)),
            mapping_quality: Some(60),
            cigar: vec![
                (75, CigarKind::SequenceMatch),
                (1, CigarKind::SequenceMismatch),
                (74, CigarKind::SequenceMatch),
            ],
            sequence: seq_eqx,
            quality_scores: vec![60; 150],
            mate_reference_name: None,
            mate_alignment_start: None,
            template_length: 0,
            nm: Some(1),
            sa: None,
            mc: None,
            mq: None,
            ..SamRecord::default()
        };
        parser_eqx.parse_cigar(&read_eqx).unwrap();
        assert!(
            parser_eqx
                .non_insertion_variants
                .get(&200)
                .is_some_and(|vm| vm.map.contains_key("C")),
            "75=1X74= read at start=125 has ALIGNED_LENGTH_MD = 150 and must retain SNV at pos 200"
        );
    }

    #[test]
    fn increment_and_inc_cnt_preserve_counts() {
        let mut counts: BTreeMap<i32, rustc_hash::FxHashMap<String, i32>> = BTreeMap::new();
        increment(&mut counts, 10, "+AT");
        increment(&mut counts, 10, "+AT");
        increment(&mut counts, 10, "+G");
        assert_eq!(counts.get(&10).unwrap().get("+AT"), Some(&2));
        assert_eq!(counts.get(&10).unwrap().get("+G"), Some(&1));

        let reference = Reference::new();
        let region = Region {
            chr: "chr1".to_string(),
            start: Pos1(1),
            end: Pos1(100),
            gene: "T".to_string(),
            amplicon: None,
        };
        let config = Config::default();
        let mut parser = CigarParser::new(&reference, &region, &config, false, 0, 0, 0);
        inc_cnt(&mut parser.ref_coverage, 42, 1);
        inc_cnt(&mut parser.ref_coverage, 42, 3);
        inc_cnt(&mut parser.ref_coverage, 43, 2);
        assert_eq!(parser.ref_coverage.get(&42), Some(&4));
        assert_eq!(parser.ref_coverage.get(&43), Some(&2));
        assert_eq!(parser.ref_coverage.get(&99), None);
    }

    #[test]
    fn parse_cigar_selects_secondary_loaded_region_for_partial_pipeline() {
        // Issue #42 (Bug A): when SV `partial_pipeline` loads a secondary sub-region
        // into `reference.loaded_regions[1]` / `reference.region_sequences[1]`,
        // `CigarParser::parse_cigar` must pass that secondary region's sequence and
        // `sequence_start` to `CigarModifier` instead of `loaded_regions[0]`.
        let mut reference = Reference::new();
        // Primary region at 1..=200
        let seq0 = vec![b'A'; 200];
        reference
            .loaded_regions
            .push(crate::reference::LoadedRegion {
                chr: "chr20".to_string(),
                sequence_start: 1,
                sequence_end: 200,
            });
        reference
            .reference_sequences
            .insert("chr20".to_string(), seq0.clone());
        reference.region_sequences.push(seq0);

        // Secondary region at 1000..=1200 where 1050..1075 is "ACGTACGT..." with a 2-bp
        // soft-clip match at the 5' end that CigarModifier rewrites when given the
        // secondary region's reference bases.
        let mut seq1 = vec![b'T'; 201];
        // Positions 1050..=1051 (offsets 50..=51) are 'G', 'C'
        seq1[50] = b'G';
        seq1[51] = b'C';
        for (i, slot) in seq1[52..80].iter_mut().enumerate() {
            *slot = b"ACGT"[i % 4];
        }
        reference
            .loaded_regions
            .push(crate::reference::LoadedRegion {
                chr: "chr20".to_string(),
                sequence_start: 1000,
                sequence_end: 1200,
            });
        reference.region_sequences.push(seq1.clone());

        let region = Region {
            chr: "chr20".to_string(),
            start: Pos1(1040),
            end: Pos1(1100),
            gene: "G".to_string(),
            amplicon: None,
        };
        let config = Config::default();
        let mut parser = CigarParser::new(&reference, &region, &config, true, 0, 0, 0);

        // Read aligned at 1052 with 2S28M where the 2S bases ("GC") match 1050..=1051 in seq1.
        let mut read_seq = vec![b'G', b'C'];
        read_seq.extend_from_slice(&seq1[52..80]);
        let record = SamRecord {
            name: b"r_sec".to_vec(),
            flags: 0,
            reference_name: Some("chr20".to_string()),
            alignment_start: Some(Pos1(1052)),
            alignment_end: Some(Pos1(1079)),
            mapping_quality: Some(60),
            cigar: vec![(2, CigarKind::SoftClip), (28, CigarKind::Match)],
            sequence: read_seq,
            quality_scores: vec![60; 30],
            mate_reference_name: None,
            mate_alignment_start: None,
            template_length: 0,
            nm: Some(0),
            sa: None,
            mc: None,
            mq: None,
            ..SamRecord::default()
        };
        parser.parse_cigar(&record).unwrap();
        // Because CigarModifier matched the 2S ("GC") against 1050..=1051 in `region_sequences[1]`,
        // it rewrote 2S28M @ 1052 -> 30M @ 1050, adding reference coverage at 1050 and 1051.
        assert_eq!(
            parser.ref_coverage.get(&1050),
            Some(&1),
            "CigarModifier must use secondary loaded_region[1] reference sequence"
        );
        assert_eq!(parser.ref_coverage.get(&1051), Some(&1));

        // Also verify a spliced read (`15M50N13M2S` at 1052 -> 1130) when an earlier
        // secondary region covers `read_start + qlen` (`1000..=1090`) but only a wider
        // secondary region covers the true reference-consuming `read_end` (`1000..=1200`).
        let mut ref_spliced = Reference::new();
        ref_spliced
            .loaded_regions
            .push(crate::reference::LoadedRegion {
                chr: "chr20".to_string(),
                sequence_start: 1000,
                sequence_end: 1090,
            });
        ref_spliced.region_sequences.push(vec![b'T'; 91]);
        let mut seq2 = vec![b'T'; 201];
        for (i, slot) in seq2[52..67].iter_mut().enumerate() {
            *slot = b"ACGT"[i % 4];
        }
        for (i, slot) in seq2[117..130].iter_mut().enumerate() {
            *slot = b"ACGT"[i % 4];
        }
        seq2[130] = b'G';
        seq2[131] = b'C';
        ref_spliced
            .loaded_regions
            .push(crate::reference::LoadedRegion {
                chr: "chr20".to_string(),
                sequence_start: 1000,
                sequence_end: 1200,
            });
        ref_spliced.region_sequences.push(seq2.clone());

        let region_spliced = Region {
            chr: "chr20".to_string(),
            start: Pos1(1040),
            end: Pos1(1150),
            gene: "G".to_string(),
            amplicon: None,
        };
        let mut parser_spliced =
            CigarParser::new(&ref_spliced, &region_spliced, &config, true, 0, 0, 0);
        let mut spliced_seq = Vec::with_capacity(30);
        spliced_seq.extend_from_slice(&seq2[52..67]);
        spliced_seq.extend_from_slice(&seq2[117..130]);
        spliced_seq.extend_from_slice(b"GC"); // 2S matching 1130..=1131 in seq2
        let spliced_record = SamRecord {
            name: b"r_spliced".to_vec(),
            flags: 0,
            reference_name: Some("chr20".to_string()),
            alignment_start: Some(Pos1(1052)),
            alignment_end: Some(Pos1(1129)),
            mapping_quality: Some(60),
            cigar: vec![
                (15, CigarKind::Match),
                (50, CigarKind::Skip),
                (13, CigarKind::Match),
                (2, CigarKind::SoftClip),
            ],
            sequence: spliced_seq,
            quality_scores: vec![60; 30],
            mate_reference_name: None,
            mate_alignment_start: None,
            template_length: 0,
            nm: Some(0),
            sa: None,
            mc: None,
            mq: None,
            ..SamRecord::default()
        };
        parser_spliced.parse_cigar(&spliced_record).unwrap();
        assert_eq!(
            parser_spliced.ref_coverage.get(&1130),
            Some(&1),
            "spliced read spanning 50N past 1090 must select the 1000..=1200 region slice"
        );
        assert_eq!(parser_spliced.ref_coverage.get(&1131), Some(&1));
    }

    #[test]
    fn parse_cigar_handles_empty_and_truncated_quality_scores() {
        let mut reference = Reference::new();
        reference
            .loaded_regions
            .push(crate::reference::LoadedRegion {
                chr: "chr1".to_string(),
                sequence_start: 1,
                sequence_end: 100,
            });
        reference
            .region_sequences
            .push(b"ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT".to_vec());
        reference.reference_sequences.insert(
            "chr1".to_string(),
            b"ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT".to_vec(),
        );
        let region = Region {
            chr: "chr1".to_string(),
            start: Pos1(1),
            end: Pos1(100),
            gene: "G".to_string(),
            amplicon: None,
        };
        let mut config = Config::default();
        config.base_qual = 0.0;
        let mut parser = CigarParser::new(&reference, &region, &config, true, 0, 0, 0);

        // 1. Completely empty quality_scores (`*` in SAM) with 5' softclip, match/mismatch, indel, and 3' softclip
        let rec_empty_qual = SamRecord {
            name: b"r_empty_qual".to_vec(),
            flags: 0,
            reference_name: Some("chr1".to_string()),
            alignment_start: Some(Pos1(10)),
            alignment_end: Some(Pos1(25)),
            mapping_quality: Some(60),
            cigar: vec![
                (4, CigarKind::SoftClip),
                (5, CigarKind::Match),
                (2, CigarKind::Deletion),
                (1, CigarKind::Match),
                (2, CigarKind::Insertion),
                (4, CigarKind::Match),
                (4, CigarKind::SoftClip),
            ],
            sequence: b"TTTTCGTACATTCGGGGGGG".to_vec(),
            quality_scores: Vec::new(),
            mate_reference_name: None,
            mate_alignment_start: None,
            template_length: 0,
            nm: Some(4),
            sa: None,
            mc: None,
            mq: None,
            ..SamRecord::default()
        };
        parser.parse_cigar(&rec_empty_qual).unwrap();

        // 2. Truncated quality_scores shorter than sequence across 5' and 3' softclips and sub-33 bytes
        let rec_trunc_qual = SamRecord {
            name: b"r_trunc_qual".to_vec(),
            flags: 0,
            reference_name: Some("chr1".to_string()),
            alignment_start: Some(Pos1(20)),
            alignment_end: Some(Pos1(30)),
            mapping_quality: Some(60),
            cigar: vec![
                (5, CigarKind::SoftClip),
                (6, CigarKind::Match),
                (5, CigarKind::SoftClip),
            ],
            sequence: b"GGGGGCGTACGTTTTT".to_vec(),
            // Only 12 quality bytes for 16-base sequence (so 3' softclip has 1 high-qual + missing bytes)
            // plus a sub-33 byte (10) to verify saturation to Phred 0.
            quality_scores: vec![70, 70, 70, 70, 10, 70, 70, 70, 70, 70, 70, 70],
            mate_reference_name: None,
            mate_alignment_start: None,
            template_length: 0,
            nm: Some(0),
            sa: None,
            mc: None,
            mq: None,
            ..SamRecord::default()
        };
        parser.parse_cigar(&rec_trunc_qual).unwrap();
        assert_eq!(qual_phred(&[10u8], 0), 0.0);
        assert_eq!(qual_phred(&Vec::<u8>::new(), 5), 0.0);
    }

    #[test]
    fn chimeric_realignment_debug_log_gated_solely_on_verbose() {
        let mut reference = Reference::new();
        reference
            .loaded_regions
            .push(crate::reference::LoadedRegion {
                chr: "chrZ".to_string(),
                sequence_start: 1,
                sequence_end: 100,
            });
        reference
            .reference_sequences
            .insert("chrZ".to_string(), vec![b'T'; 100]);
        let record_sa = chimeric_seed_test_record(Some("chrZ,10,-,5M24S,60,0".to_string()));
        let record_seed = chimeric_seed_test_record(None);
        let seq_tail = get_reverse_complemented_sequence(&record_seed, -24, 24);
        let seed = seq_tail[seq_tail.len() - 17..].to_vec();
        reference.seed.insert(seed, vec![30]);
        let region = Region {
            chr: "chrZ".to_string(),
            start: Pos1(1),
            end: Pos1(100),
            gene: "T".to_string(),
            amplicon: None,
        };

        for verbose in [false, true] {
            let mut config = Config::default();
            config.verbose = verbose;
            let mut parser = CigarParser::new(&reference, &region, &config, false, 0, 100, 100);
            assert!(crate::cigar::modify::is_read_chimeric_with_sa(
                &record_sa,
                1,
                "chrZ,10,-,5M24S,60,0",
                false,
                false,
                parser
                    .config
                    .effective_realign_window(parser.max_read_length),
                parser.config.verbose,
            ));
            parser.parse_cigar(&record_sa).unwrap();
            assert!(parser.soft_clips_3_end.is_empty());
            parser.parse_cigar(&record_seed).unwrap();
            assert!(parser.soft_clips_3_end.is_empty());
        }
    }

    #[test]
    fn supplementary_read_updates_max_read_length_before_early_return() {
        // Issue #60 (#18): CigarParser.java:307-315 updates `maxReadLength` from
        // `totalLengthIncludingSoftClipped` before checking `(flags & 0x800) != 0`.
        // Observed on HG008 Ultima UG100 chr20:323309 where a 317 bp supplementary
        // read increases maxReadLength from 287 to 317.
        let mut reference = Reference::new();
        reference
            .loaded_regions
            .push(crate::reference::LoadedRegion {
                chr: "chr20".to_string(),
                sequence_start: 1,
                sequence_end: 500,
            });
        let ref_seq = vec![b'A'; 500];
        reference.region_sequences.push(ref_seq.clone());
        reference
            .reference_sequences
            .insert("chr20".to_string(), ref_seq);
        let region = Region {
            chr: "chr20".to_string(),
            start: Pos1(1),
            end: Pos1(500),
            gene: "T".to_string(),
            amplicon: None,
        };
        let config = Config::default();
        let mut parser = CigarParser::new(&reference, &region, &config, false, 0, 500, 287);
        let rec = SamRecord {
            name: b"ug100_supp_317bp".to_vec(),
            flags: 0x800, // supplementary
            reference_name: Some("chr20".to_string()),
            alignment_start: Some(Pos1(10)),
            alignment_end: Some(Pos1(326)),
            mapping_quality: Some(60),
            cigar: vec![(317, CigarKind::Match)],
            sequence: vec![b'A'; 317],
            quality_scores: vec![73; 317],
            ..SamRecord::default()
        };
        parser.parse_cigar(&rec).unwrap();
        assert_eq!(
            parser.max_read_length, 317,
            "supplementary read must update max_read_length before early return"
        );
    }

    #[test]
    fn m_after_i_n_reference_base_counts_as_mismatch_and_advances_offset() {
        // Issue #60 (#4): CigarParser.java:1680-1695 (`isCloserThenVextAndGoodBase`)
        // compares `q != refCh` directly when `refCh == 'N'`, setting `offset = vi + 1`
        // and incrementing `nmoff` so the `M` after `I` merges into a complex variant
        // instead of breaking early on `N`. Observed on HG002 MGI DNBSEQ chr20:31059956.
        let mut reference = Reference::new();
        reference
            .loaded_regions
            .push(crate::reference::LoadedRegion {
                chr: "chr20".to_string(),
                sequence_start: 1,
                sequence_end: 60,
            });
        let mut ref_seq = vec![b'A'; 60];
        // At 1-based pos 11 (index 10), place 'N' right after the 1I at pos 10.
        ref_seq[10] = b'N';
        reference.region_sequences.push(ref_seq.clone());
        reference
            .reference_sequences
            .insert("chr20".to_string(), ref_seq);
        let region = Region {
            chr: "chr20".to_string(),
            start: Pos1(1),
            end: Pos1(50),
            gene: "T".to_string(),
            amplicon: None,
        };
        let config = Config::default();
        let mut parser = CigarParser::new(&reference, &region, &config, false, 0, 1, 60);
        // 10M (pos 1..10) + 1I ('C') + 10M (pos 11..20, where ref[11] == 'N' and read has 'G')
        let mut seq = vec![b'A'; 21];
        seq[10] = b'C'; // 1I
        seq[11] = b'G'; // pos 11 against ref 'N'
        let rec = SamRecord {
            name: b"mgi_n_after_ins".to_vec(),
            flags: 0,
            reference_name: Some("chr20".to_string()),
            alignment_start: Some(Pos1(1)),
            alignment_end: Some(Pos1(20)),
            mapping_quality: Some(60),
            cigar: vec![
                (10, CigarKind::Match),
                (1, CigarKind::Insertion),
                (10, CigarKind::Match),
            ],
            sequence: seq,
            quality_scores: vec![73; 21],
            nm: Some(2),
            ..SamRecord::default()
        };
        parser.parse_cigar(&rec).unwrap();
        let ins_at_10 = parser
            .insertion_variants
            .get(&10)
            .expect("expected insertion map at pos 10");
        assert!(
            ins_at_10.map.contains_key("+C&G"),
            "expected +C&G complex insertion spanning ref 'N' at pos 11, got keys: {:?}",
            ins_at_10.map.keys().collect::<Vec<_>>()
        );
    }

    #[test]
    fn sclip3_rescue_negative_element_len_does_not_underflow() {
        // Issue #60 (#10, #12): CigarParser.java:611-616, 1238-1258 preserves `offset`
        // when `moffset == 0` on a second `I` and uses signed comparison in the 3'
        // soft-clip rescue loop (`for (int si = 0; si < cigarElementLength; si++)`).
        // Observed on HG002 Ultima UG100 chr20:13697661 and HG008 Roche SBX chr20:72357.
        let mut reference = Reference::new();
        reference
            .loaded_regions
            .push(crate::reference::LoadedRegion {
                chr: "chr1".to_string(),
                sequence_start: 1,
                sequence_end: 60,
            });
        let mut ref_seq = vec![b'A'; 60];
        ref_seq[11] = b'T'; // 1-based pos 12
        ref_seq[24] = b'T'; // 1-based pos 25 (i = 14 of 16M, within extension_nuc = 2)
        ref_seq[37] = b'T'; // 1-based pos 38
        reference.region_sequences.push(ref_seq.clone());
        reference
            .reference_sequences
            .insert("chr1".to_string(), ref_seq);

        let region = Region {
            chr: "chr1".to_string(),
            start: Pos1(1),
            end: Pos1(50),
            gene: "T".to_string(),
            amplicon: None,
        };
        let config = Config::default();
        let mut parser = CigarParser::new(&reference, &region, &config, false, 0, 100, 100);

        let mut seq = vec![b'A'; 42];
        seq[10] = b'G'; // first 2I ("GG")
        seq[11] = b'G';
        seq[13] = b'C'; // mismatch at pos 12 (vi = 1 after first 2I -> offset = 2)
        seq[26] = b'C'; // mismatch at pos 25 (i = 14 of 16M -> absorbed into second 2I)
        seq[28] = b'G'; // second 2I ("GG")
        seq[29] = b'G';
        seq[41] = b'C'; // trailing mismatch at pos 38
        let qual = vec![73; 42];
        let rec = SamRecord {
            name: b"r1".to_vec(),
            flags: 0,
            reference_name: Some("chr1".to_string()),
            alignment_start: Some(Pos1(1)),
            alignment_end: Some(Pos1(37)),
            mapping_quality: Some(60),
            cigar: vec![
                (10, CigarKind::Match),
                (2, CigarKind::Insertion),
                (16, CigarKind::Match),
                (2, CigarKind::Insertion),
                (11, CigarKind::Match),
                (1, CigarKind::SoftClip),
            ],
            sequence: seq,
            quality_scores: qual,
            mate_reference_name: None,
            mate_alignment_start: None,
            template_length: 0,
            nm: Some(3),
            sa: None,
            mc: None,
            mq: None,
            ..SamRecord::default()
        };
        parser.parse_cigar(&rec).unwrap();
        assert!(
            parser.soft_clips_3_end.is_empty(),
            "negative remaining 3' soft-clip element_len must not wrap around and populate soft_clips_3_end"
        );
    }

    fn make_non_repeating_ref(len: usize) -> Vec<u8> {
        let bases = b"ACGT";
        let mut s = Vec::with_capacity(len);
        let mut state: u64 = 0x1234_5678_9ABC_DEF0;
        for i in 0..len {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            let mut b = bases[(state as usize) % 4];
            if i > 0 && s[i - 1] == b {
                b = bases[((state as usize) + 1) % 4];
            }
            s.push(b);
        }
        s
    }

    #[test]
    fn deletion_tp_after_skipped_intron_del_is_negative() {
        let mut ref_seq = make_non_repeating_ref(1000);
        // Ensure CigarModifier's 3'-end check (which counts 50D in ALIGNED_LENGTH_MND)
        // sees matching bases at 543..553 so 10M is not soft-clipped.
        let tail = ref_seq[493..503].to_vec();
        ref_seq[543..553].copy_from_slice(&tail);
        let mut reference = Reference::new();
        reference
            .loaded_regions
            .push(crate::reference::LoadedRegion {
                chr: "chr1".to_string(),
                sequence_start: 1,
                sequence_end: 1000,
            });
        reference.region_sequences.push(ref_seq.clone());
        reference
            .reference_sequences
            .insert("chr1".to_string(), ref_seq.clone());

        let region = Region {
            chr: "chr1".to_string(),
            start: Pos1(99),
            end: Pos1(700),
            gene: "G".to_string(),
            amplicon: None,
        };
        let config = Config::default();
        let mut parser = CigarParser::new(&reference, &region, &config, false, 0, 1, 1000);

        // 20M (101..=120) + 50D (skipped next to 300N) + 300N (121..=420) + 70M (421..=490) + 3D (491..=493) + 10M (494..=503)
        let mut seq = Vec::with_capacity(100);
        seq.extend_from_slice(&ref_seq[100..120]);
        seq.extend_from_slice(&ref_seq[420..490]);
        seq.extend_from_slice(&ref_seq[493..503]);

        let rec = SamRecord {
            name: b"j1_del".to_vec(),
            flags: 0,
            reference_name: Some("chr1".to_string()),
            alignment_start: Some(Pos1(101)),
            alignment_end: Some(Pos1(553)),
            mapping_quality: Some(60),
            cigar: vec![
                (20, CigarKind::Match),
                (50, CigarKind::Deletion),
                (300, CigarKind::Skip),
                (70, CigarKind::Match),
                (3, CigarKind::Deletion),
                (10, CigarKind::Match),
            ],
            sequence: seq,
            quality_scores: vec![b'I'; 100],
            nm: Some(53),
            ..SamRecord::default()
        };
        parser.parse_cigar(&rec).unwrap();

        let vmap = parser
            .non_insertion_variants
            .get(&491)
            .expect("expected deletion variant at pos 491");
        let del_var = vmap.map.get("-3").expect("expected -3 deletion at pos 491");
        assert_eq!(del_var.pp, -40);
        assert_eq!(del_var.pmean, -40.0);
    }

    #[test]
    fn insertion_tp_after_skipped_intron_del_is_negative() {
        let ref_seq = make_non_repeating_ref(1000);
        let mut reference = Reference::new();
        reference
            .loaded_regions
            .push(crate::reference::LoadedRegion {
                chr: "chr1".to_string(),
                sequence_start: 1,
                sequence_end: 1000,
            });
        reference.region_sequences.push(ref_seq.clone());
        reference
            .reference_sequences
            .insert("chr1".to_string(), ref_seq.clone());

        let region = Region {
            chr: "chr1".to_string(),
            start: Pos1(99),
            end: Pos1(700),
            gene: "G".to_string(),
            amplicon: None,
        };
        let config = Config::default();
        let mut parser = CigarParser::new(&reference, &region, &config, false, 0, 1, 1000);

        // 20M (101..=120) + 50D (skipped next to 300N) + 300N (121..=420) + 60M (421..=480) + 2I + 28M (481..=508)
        let mut seq = Vec::with_capacity(110);
        seq.extend_from_slice(&ref_seq[100..120]);
        seq.extend_from_slice(&ref_seq[420..480]);
        // Pick 2I bases different from flanking reference bases so 3' shift does not move it
        let avoid1 = ref_seq[479];
        let avoid2 = ref_seq[480];
        let ins_base = [b'A', b'C', b'G', b'T']
            .into_iter()
            .find(|&b| b != avoid1 && b != avoid2)
            .unwrap();
        seq.push(ins_base);
        seq.push(ins_base);
        seq.extend_from_slice(&ref_seq[480..508]);

        let rec = SamRecord {
            name: b"j1_ins".to_vec(),
            flags: 0,
            reference_name: Some("chr1".to_string()),
            alignment_start: Some(Pos1(101)),
            alignment_end: Some(Pos1(558)),
            mapping_quality: Some(60),
            cigar: vec![
                (20, CigarKind::Match),
                (50, CigarKind::Deletion),
                (300, CigarKind::Skip),
                (60, CigarKind::Match),
                (2, CigarKind::Insertion),
                (28, CigarKind::Match),
            ],
            sequence: seq,
            quality_scores: vec![b'I'; 110],
            nm: Some(52),
            ..SamRecord::default()
        };
        parser.parse_cigar(&rec).unwrap();

        let ins_key = format!("+{}{}", ins_base as char, ins_base as char);
        let vmap = parser
            .insertion_variants
            .get(&480)
            .expect("expected insertion variant at pos 480");
        let ins_var = vmap
            .map
            .get(&ins_key)
            .expect("expected +2I insertion at pos 480");
        assert_eq!(ins_var.pp, -20);
        assert_eq!(ins_var.pmean, -20.0);
    }

    #[test]
    fn tp_boundary_p_eq_rlen1_and_rlen1_plus_1() {
        let ref_seq = make_non_repeating_ref(1000);
        let mut reference = Reference::new();
        reference
            .loaded_regions
            .push(crate::reference::LoadedRegion {
                chr: "chr1".to_string(),
                sequence_start: 1,
                sequence_end: 1000,
            });
        reference.region_sequences.push(ref_seq.clone());
        reference
            .reference_sequences
            .insert("chr1".to_string(), ref_seq.clone());

        let region = Region {
            chr: "chr1".to_string(),
            start: Pos1(99),
            end: Pos1(700),
            gene: "G".to_string(),
            amplicon: None,
        };
        let config = Config::default();

        // Case 1: p == rlen1 -> tp == 0 (20M + 10D + 300N + 70M + 3D + 10M => rlen1=100, p at 3D = 20+10+70 = 100)
        let mut parser0 = CigarParser::new(&reference, &region, &config, false, 0, 1, 1000);
        let mut seq0 = Vec::with_capacity(100);
        seq0.extend_from_slice(&ref_seq[100..120]);
        seq0.extend_from_slice(&ref_seq[420..490]);
        seq0.extend_from_slice(&ref_seq[493..503]);
        let rec0 = SamRecord {
            name: b"j1_p_eq_rlen1".to_vec(),
            flags: 0,
            reference_name: Some("chr1".to_string()),
            alignment_start: Some(Pos1(101)),
            alignment_end: Some(Pos1(513)),
            mapping_quality: Some(60),
            cigar: vec![
                (20, CigarKind::Match),
                (10, CigarKind::Deletion),
                (300, CigarKind::Skip),
                (70, CigarKind::Match),
                (3, CigarKind::Deletion),
                (10, CigarKind::Match),
            ],
            sequence: seq0,
            quality_scores: vec![b'I'; 100],
            nm: Some(13),
            ..SamRecord::default()
        };
        parser0.parse_cigar(&rec0).unwrap();
        let del0 = &parser0.non_insertion_variants.get(&491).unwrap().map["-3"];
        assert_eq!(del0.pp, 0);
        assert_eq!(del0.pmean, 0.0);

        // Case 2: p == rlen1 + 1 -> tp == -1 (20M + 11D + 300N + 70M + 3D + 10M => rlen1=100, p at 3D = 101)
        let mut parser1 = CigarParser::new(&reference, &region, &config, false, 0, 1, 1000);
        let mut seq1 = Vec::with_capacity(100);
        seq1.extend_from_slice(&ref_seq[100..120]);
        seq1.extend_from_slice(&ref_seq[420..490]);
        seq1.extend_from_slice(&ref_seq[493..503]);
        let rec1 = SamRecord {
            name: b"j1_p_eq_rlen1_plus_1".to_vec(),
            flags: 0,
            reference_name: Some("chr1".to_string()),
            alignment_start: Some(Pos1(101)),
            alignment_end: Some(Pos1(514)),
            mapping_quality: Some(60),
            cigar: vec![
                (20, CigarKind::Match),
                (11, CigarKind::Deletion),
                (300, CigarKind::Skip),
                (70, CigarKind::Match),
                (3, CigarKind::Deletion),
                (10, CigarKind::Match),
            ],
            sequence: seq1,
            quality_scores: vec![b'I'; 100],
            nm: Some(14),
            ..SamRecord::default()
        };
        parser1.parse_cigar(&rec1).unwrap();
        let del1 = &parser1.non_insertion_variants.get(&491).unwrap().map["-3"];
        assert_eq!(del1.pp, -1);
        assert_eq!(del1.pmean, -1.0);
    }

    #[test]
    fn eqx_cigar_excluded_from_read_length_helpers_and_sv_end() {
        assert_eq!(
            get_match_insertion_length(&[(100, CigarKind::SequenceMatch)]),
            0
        );
        let sclip_eqx = [
            (10, CigarKind::SoftClip),
            (50, CigarKind::SequenceMatch),
            (1, CigarKind::SequenceMismatch),
            (49, CigarKind::SequenceMatch),
        ];
        assert_eq!(get_soft_clipped_length(&sclip_eqx), 10);
        assert_eq!(query_consumed_len(&sclip_eqx), 110);
        assert_eq!(
            query_consumed_len(&[(268_435_455, CigarKind::Match); 17]),
            17 * 268_435_455u64
        );

        // Without =/X, helpers must match query_consumed_len / M+I sums
        let classic = [
            (10, CigarKind::SoftClip),
            (50, CigarKind::Match),
            (2, CigarKind::Insertion),
            (3, CigarKind::Deletion),
            (48, CigarKind::Match),
        ];
        assert_eq!(get_soft_clipped_length(&classic), 110);
        assert_eq!(get_match_insertion_length(&classic), 100);
        assert_eq!(query_consumed_len(&classic), 110);

        // Test 10=1X10= read through CigarParser:
        // get_reference_length consumes =/X (21 bp), while rlen1 == 0 and max_read_length == 0,
        // giving tp = -10 at 1X (pos 11) and SV end == start.
        let cigar_10eq_1x_10eq = [
            (10, CigarKind::SequenceMatch),
            (1, CigarKind::SequenceMismatch),
            (10, CigarKind::SequenceMatch),
        ];
        assert_eq!(get_reference_length(&cigar_10eq_1x_10eq), 21);
        assert_eq!(get_match_insertion_length(&cigar_10eq_1x_10eq), 0);
        assert_eq!(get_soft_clipped_length(&cigar_10eq_1x_10eq), 0);
        assert_eq!(query_consumed_len(&cigar_10eq_1x_10eq), 21);

        let ref_seq = vec![b'A'; 100];
        let mut reference = Reference::new();
        reference
            .loaded_regions
            .push(crate::reference::LoadedRegion {
                chr: "chr1".to_string(),
                sequence_start: 1,
                sequence_end: 100,
            });
        reference.region_sequences.push(ref_seq.clone());
        reference
            .reference_sequences
            .insert("chr1".to_string(), ref_seq);

        let region = Region {
            chr: "chr1".to_string(),
            start: Pos1(1),
            end: Pos1(100),
            gene: "G".to_string(),
            amplicon: None,
        };
        let config = Config::default();
        let mut parser = CigarParser::new(&reference, &region, &config, false, 0, 1, 0);

        let mut seq = vec![b'A'; 21];
        seq[10] = b'T'; // 1X at 1-based pos 11 (read_pos_exc = 10)
        let rec = SamRecord {
            name: b"eqx_read".to_vec(),
            flags: 0x1, // paired with mate on chr2 to also exercise prepare_sv_structures_for_analysis
            reference_name: Some("chr1".to_string()),
            alignment_start: Some(Pos1(1)),
            alignment_end: Some(Pos1(21)),
            mapping_quality: Some(60),
            mate_reference_name: Some("chr2".to_string()),
            mate_alignment_start: Some(Pos1(500)),
            cigar: cigar_10eq_1x_10eq.to_vec(),
            sequence: seq,
            quality_scores: vec![b'I'; 21],
            nm: Some(1),
            ..SamRecord::default()
        };
        parser.parse_cigar(&rec).unwrap();
        assert_eq!(parser.max_read_length, 0);
        assert_eq!(
            parser.sv_structures.svfusfend.get("chr2").copied(),
            Some(1),
            "SV end loop must exclude =/X, keeping end == start (1)"
        );
        let snv = &parser.non_insertion_variants.get(&11).unwrap().map["T"];
        assert_eq!(snv.pp, -10);
        assert_eq!(snv.pmean, -10.0);
    }

    #[test]
    fn high_phred_quality_mean_matches_java() {
        let mut reference = Reference::new();
        reference
            .loaded_regions
            .push(crate::reference::LoadedRegion {
                chr: "chr1".to_string(),
                sequence_start: 1,
                sequence_end: 200,
            });
        let ref_seq: Vec<u8> = b"ACGTACGTAC".iter().copied().cycle().take(200).collect();
        reference.region_sequences.push(ref_seq.clone());
        reference
            .reference_sequences
            .insert("chr1".to_string(), ref_seq.clone());

        let region = Region {
            chr: "chr1".to_string(),
            start: Pos1(1),
            end: Pos1(200),
            gene: "T".to_string(),
            amplicon: None,
        };
        let mut config = Config::default();
        config.realign = 0;

        for phred in [95u8, 100u8] {
            let q_byte = phred + 33; // 128 for Phred 95, 133 for Phred 100 (>= 0x80)
            let mut parser = CigarParser::new(&reference, &region, &config, false, 0, 100, 100);

            // 1. 50M2I48M with raw Phred `phred` on the 2 inserted bases
            let mut ins_seq = Vec::new();
            ins_seq.extend_from_slice(&ref_seq[0..50]);
            ins_seq.extend_from_slice(b"GG");
            ins_seq.extend_from_slice(&ref_seq[50..98]);
            let mut ins_qual = vec![73u8; 100];
            ins_qual[50] = q_byte;
            ins_qual[51] = q_byte;
            let ins_rec = SamRecord {
                name: b"r_ins".to_vec(),
                flags: 0,
                reference_name: Some("chr1".to_string()),
                alignment_start: Some(Pos1(1)),
                alignment_end: Some(Pos1(98)),
                mapping_quality: Some(60),
                cigar: vec![
                    (50, CigarKind::Match),
                    (2, CigarKind::Insertion),
                    (48, CigarKind::Match),
                ],
                sequence: ins_seq,
                quality_scores: ins_qual,
                mate_reference_name: None,
                mate_alignment_start: None,
                template_length: 0,
                nm: Some(2),
                sa: None,
                mc: None,
                mq: None,
                ..SamRecord::default()
            };
            parser.parse_cigar(&ins_rec).unwrap();
            let ins_var = parser
                .insertion_variants
                .iter()
                .find_map(|(_, vm)| vm.map.get("+GG"))
                .expect("expected +GG insertion variant");
            assert_eq!(
                ins_var.qmean,
                f64::from(phred),
                "insertion qmean for Phred {phred} must equal {phred}.0, got {}",
                ins_var.qmean
            );

            // 2. 50M1D50M with raw Phred `phred` at the base preceding the deletion
            let mut del_seq = Vec::new();
            del_seq.extend_from_slice(&ref_seq[0..50]);
            del_seq.extend_from_slice(&ref_seq[51..101]);
            let mut del_qual = vec![73u8; 100];
            del_qual[49] = q_byte;
            let del_rec = SamRecord {
                name: b"r_del".to_vec(),
                flags: 0,
                reference_name: Some("chr1".to_string()),
                alignment_start: Some(Pos1(1)),
                alignment_end: Some(Pos1(101)),
                mapping_quality: Some(60),
                cigar: vec![
                    (50, CigarKind::Match),
                    (1, CigarKind::Deletion),
                    (50, CigarKind::Match),
                ],
                sequence: del_seq,
                quality_scores: del_qual,
                mate_reference_name: None,
                mate_alignment_start: None,
                template_length: 0,
                nm: Some(1),
                sa: None,
                mc: None,
                mq: None,
                ..SamRecord::default()
            };
            parser.parse_cigar(&del_rec).unwrap();
            let del_var = parser
                .non_insertion_variants
                .get(&51)
                .and_then(|vm| vm.map.get("-1"))
                .expect("expected -1 deletion variant at pos 51");
            assert_eq!(
                del_var.qmean,
                f64::from(phred),
                "deletion qmean for Phred {phred} must equal {phred}.0, got {}",
                del_var.qmean
            );
        }
    }

    #[test]
    fn split_at_non_ascii_no_panic() {
        let mut reference = Reference::new();
        reference
            .loaded_regions
            .push(crate::reference::LoadedRegion {
                chr: "chr1".to_string(),
                sequence_start: 1,
                sequence_end: 60,
            });
        let ref_seq = vec![b'A'; 60];
        reference.region_sequences.push(ref_seq.clone());
        reference
            .reference_sequences
            .insert("chr1".to_string(), ref_seq);

        let region = Region {
            chr: "chr1".to_string(),
            start: Pos1(1),
            end: Pos1(50),
            gene: "T".to_string(),
            amplicon: None,
        };
        let config = Config::default();
        let mut parser = CigarParser::new(&reference, &region, &config, false, 0, 100, 100);

        let mut seq = vec![b'A'; 22];
        seq[9] = 0xc9; // non-ASCII mismatch within vext before 2I
        seq[10] = 0x80; // non-ASCII inserted base
        seq[11] = b'G';
        let qual = vec![128u8; 22];
        let rec = SamRecord {
            name: b"r_non_ascii".to_vec(),
            flags: 0,
            reference_name: Some("chr1".to_string()),
            alignment_start: Some(Pos1(1)),
            alignment_end: Some(Pos1(20)),
            mapping_quality: Some(60),
            cigar: vec![
                (10, CigarKind::Match),
                (2, CigarKind::Insertion),
                (10, CigarKind::Match),
            ],
            sequence: seq,
            quality_scores: qual,
            mate_reference_name: None,
            mate_alignment_start: None,
            template_length: 0,
            nm: Some(3),
            sa: None,
            mc: None,
            mq: None,
            ..SamRecord::default()
        };
        parser.parse_cigar(&rec).unwrap();
    }

    #[test]
    fn parse_amp_param_iterator_parity() {
        assert_eq!(parse_amp_param("15:0.85"), (15, 0.85));
        assert_eq!(parse_amp_param("15:0.85:extra"), (15, 0.85));
        // Double.parseDouble trims the fraction field; Integer.parseInt does not trim distance.
        assert_eq!(parse_amp_param("15:0.85 "), (15, 0.85));
        assert_eq!(parse_amp_param(" 15:0.85"), (10, 0.95));
        assert_eq!(parse_amp_param("bad"), (10, 0.95));
        assert_eq!(parse_amp_param(""), (10, 0.95));
        assert_eq!(parse_amp_param("15:"), (10, 0.95));
        assert_eq!(parse_amp_param(":0.85"), (10, 0.95));
    }

    #[test]
    fn is_read_chimeric_with_sa_field_count_parity() {
        let reference = Reference::new();
        let region = Region {
            chr: "chr1".to_string(),
            start: Pos1(1),
            end: Pos1(200),
            gene: "T".to_string(),
            amplicon: None,
        };
        let config = Config::default();
        let mut parser = CigarParser::new(&reference, &region, &config, false, 0, 100, 100);
        parser.max_read_length = 100;

        let rec = SamRecord {
            name: b"r_sa".to_vec(),
            reference_name: Some("chr1".to_string()),
            alignment_start: Some(Pos1(100)),
            alignment_end: Some(Pos1(199)),
            ..SamRecord::default()
        };

        // < 4 comma-separated fields -> false
        let eff_max_rl = parser
            .config
            .effective_realign_window(parser.max_read_length);
        let chimeric = |sa: &str, dir: bool, is_5_side: bool| {
            crate::cigar::modify::is_read_chimeric_with_sa(
                &rec, 100, sa, dir, is_5_side, eff_max_rl, false,
            )
        };
        for short_sa in ["", "chr1", "chr1,110", "chr1,110,+"] {
            assert!(
                !chimeric(short_sa, true, true),
                "expected false for SA tag with < 4 fields: {short_sa:?}"
            );
        }

        // >= 4 comma-separated fields -> parsed without Vec allocation
        assert!(chimeric("chr1,110,+,25S75M", true, true));
        assert!(chimeric("chr1,110,+,25S75M,60,0;", true, true));
        assert!(chimeric("chr1,110,+,75M25S,60,0;", true, false));
        assert!(!chimeric("chr1,bad,+,25S75M,60,0;", true, true));
        assert!(!chimeric("chr2,110,+,25S75M,60,0;", true, true));
    }

    #[test]
    fn get_ref_base_primary_slice_cache_and_fallbacks_match_reference() {
        let config = Config::default();

        // Case (a) + (b) + (d): Primary region `loaded_regions[0]` covers 10..=59 (50 bp)
        // with `region_sequences[0]` truncated by `SEED1_LEN` (17 bp -> 33 bytes stored,
        // covering 10..=42), and a secondary loaded region `loaded_regions[1]` covering
        // the truncated tail 40..=70.
        let mut ref_with_tail = Reference::new();
        let full_seq: Vec<u8> = (0..100).map(|i| b"ACGT"[i % 4]).collect();
        ref_with_tail
            .loaded_regions
            .push(crate::reference::LoadedRegion {
                chr: "chr1".to_string(),
                sequence_start: 10,
                sequence_end: 59,
            });
        // Truncate primary sequence by 17 bp (50 - 17 = 33 bytes -> covers 10..=42)
        ref_with_tail
            .region_sequences
            .push(full_seq[9..9 + 33].to_vec());
        // Secondary loaded region covering 40..=70 (including the 17-bp tail 43..=59)
        ref_with_tail
            .loaded_regions
            .push(crate::reference::LoadedRegion {
                chr: "chr1".to_string(),
                sequence_start: 40,
                sequence_end: 70,
            });
        ref_with_tail
            .region_sequences
            .push(full_seq[39..70].to_vec());

        let region = Region {
            chr: "chr1".to_string(),
            start: Pos1(10),
            end: Pos1(59),
            gene: "G".to_string(),
            amplicon: None,
        };
        let parser = CigarParser::new(&ref_with_tail, &region, &config, false, 0, 0, 0);
        assert_eq!(parser.primary_ref_start, 10);
        assert_eq!(parser.primary_ref_len, 33);

        // Verify exact parity across out-of-bounds (<10, >70), in-bounds primary (10..=42),
        // and the 17-bp SEED1_LEN truncated tail (43..=59) + secondary region extension (60..=70).
        for pos in 0..=80u32 {
            assert_eq!(
                parser.get_ref_base(pos),
                ref_with_tail.get_base(&region.chr, pos),
                "mismatch at pos={pos}"
            );
        }

        // Case (c) + (d): Legacy `reference_sequences`-only test setup (`loaded_regions` empty
        // or without `region_sequences`).
        let mut ref_legacy = Reference::new();
        ref_legacy
            .reference_sequences
            .insert("chr1".to_string(), b"ACGTNacgtn".to_vec());
        let region_legacy = Region {
            chr: "chr1".to_string(),
            start: Pos1(1),
            end: Pos1(10),
            gene: "G".to_string(),
            amplicon: None,
        };
        let parser_legacy = CigarParser::new(&ref_legacy, &region_legacy, &config, false, 0, 0, 0);
        assert_eq!(parser_legacy.primary_ref_len, 0);
        for pos in 0..=15u32 {
            assert_eq!(
                parser_legacy.get_ref_base(pos),
                ref_legacy.get_base(&region_legacy.chr, pos),
                "legacy mismatch at pos={pos}"
            );
        }
    }

    #[test]
    fn reverse_complement_seed17_matches_full_rc_head_and_tail_over_17bp() {
        // 25-bp 5' clip + 10M + 25-bp 3' clip = 60 bp total, asymmetric sequences
        // so the first 17 bp and last 17 bp of each reverse-complemented 25-bp clip differ.
        let clip_5p = b"AAACCCGGGTTTACGTACGTACGTA"; // 25 bp
        let mid_10m = b"TTTTTTTTTT"; // 10 bp
        let clip_3p = b"CGATCGATCGATGGGCCCAAATTTA"; // 25 bp
        let mut seq = Vec::with_capacity(60);
        seq.extend_from_slice(clip_5p);
        seq.extend_from_slice(mid_10m);
        seq.extend_from_slice(clip_3p);

        let record = SamRecord {
            name: b"seed17_25bp".to_vec(),
            flags: 0,
            reference_name: Some("chr1".to_string()),
            alignment_start: Some(Pos1(26)),
            alignment_end: Some(Pos1(35)),
            mapping_quality: Some(60),
            cigar: vec![
                (25, CigarKind::SoftClip),
                (10, CigarKind::Match),
                (25, CigarKind::SoftClip),
            ],
            sequence: seq,
            quality_scores: vec![60; 60],
            ..SamRecord::default()
        };

        // 5' clip (ci == 0): start_index = 0, length = 25, take_rc_head = true -> full_rc[..17]
        let full_5p = get_reverse_complemented_sequence(&record, 0, 25);
        assert_eq!(full_5p.len(), 25);
        assert_ne!(full_5p.get(..17), full_5p.get(25 - 17..));
        let seed_5p = reverse_complement_seed17(&record, 0, 25, true);
        assert_eq!(seed_5p.as_ref().map(|s| s.as_slice()), full_5p.get(..17));

        // 3' clip (ci == last): start_index = -25, length = 25, take_rc_head = false -> full_rc[len - 17..]
        let full_3p = get_reverse_complemented_sequence(&record, -25, 25);
        assert_eq!(full_3p.len(), 25);
        assert_ne!(full_3p.get(..17), full_3p.get(25 - 17..));
        let seed_3p = reverse_complement_seed17(&record, -25, 25, false);
        assert_eq!(
            seed_3p.as_ref().map(|s| s.as_slice()),
            full_3p.get(full_3p.len() - 17..)
        );

        // Edge cases: < 17 bp clip and out-of-bounds negative start_index return None
        assert_eq!(reverse_complement_seed17(&record, 0, 16, true), None);
        assert_eq!(reverse_complement_seed17(&record, -16, 16, false), None);
        assert_eq!(reverse_complement_seed17(&record, -100, 25, false), None);
    }

    #[test]
    fn has_two_soft_clips_and_2digit_s_len_match_regexes() {
        use crate::cigar::modify::{leading_2digit_s_len, trailing_2digit_s_len};

        let re_mc = regex::Regex::new(r"\d+S.*?\d+S").unwrap();
        let re_5 = regex::Regex::new(r"^(\d\d+)S").unwrap();
        let re_3 = regex::Regex::new(r"(\d\d+)S$").unwrap();

        assert_eq!(trailing_2digit_s_len("80M125S"), Some(125));
        assert_eq!(leading_2digit_s_len("125S80M"), Some(125));
        assert_eq!(leading_2digit_s_len("9S80M"), None);
        assert_eq!(trailing_2digit_s_len("80M9S"), None);

        let samples = [
            "",
            "*",
            "100M",
            "5S95M",
            "95M5S",
            "10S80M",
            "80M10S",
            "80M125S",
            "125S80M",
            "10S80M15S",
            "1S2S",
            "0S100M0S",
            "00S50M",
            "50M00S",
            "10SS",
            "S10S",
            "10H80M10S",
            "10S20M5I30M12S",
            "10S\n20S",
            "10S\n20S30S",
            "99999999999S10M",
            "10M99999999999S",
            "-12S10M",
            "10M-12S",
        ];
        for s in samples {
            assert_eq!(
                has_two_soft_clips(s),
                re_mc.is_match(s),
                "has_two_soft_clips mismatch on {s:?}"
            );
            let exp_5 = re_5
                .captures(s)
                .map(|c| c[1].parse::<i32>().unwrap_or(0) as usize);
            assert_eq!(
                leading_2digit_s_len(s),
                exp_5,
                "leading_2digit_s_len mismatch on {s:?}"
            );
            let exp_3 = re_3
                .captures(s)
                .map(|c| c[1].parse::<i32>().unwrap_or(0) as usize);
            assert_eq!(
                trailing_2digit_s_len(s),
                exp_3,
                "trailing_2digit_s_len mismatch on {s:?}"
            );
        }
    }

    #[test]
    fn parse_cigar_tlen_i32_min_crispr_sa_and_scratch_restores() {
        let mut reference = Reference::new();
        let ref_seq = b"AATCCTCTGTTTGGAAACCAGCCCGATTCAAGGAGGGTTCTGATGCACTGCGGTGAATTTTTGGCAATGAGCGGGCCAGCAGCTCAATAGAGGCGAGAATCTACAAAAAAAAAAAGAAAAAAAAAAGAAAAAAAAAGAAAAAAGAAAAAAAAAGAAAGAAAGAAAAAGAAAAAACAGAAAGAAGAATGAAAATCTGGGTG".to_vec();
        reference
            .loaded_regions
            .push(crate::reference::LoadedRegion {
                chr: "chr1".to_string(),
                sequence_start: 1,
                sequence_end: ref_seq.len() as u32,
            });
        reference.region_sequences.push(ref_seq.clone());
        reference
            .reference_sequences
            .insert("chr1".to_string(), ref_seq.clone());

        let region = Region {
            chr: "chr1".to_string(),
            start: Pos1(1),
            end: Pos1(ref_seq.len() as u32),
            gene: "G".to_string(),
            amplicon: None,
        };
        let mut config = Config::default();
        config.minmatch = 25;
        let mut parser = CigarParser::new(&reference, &region, &config, false, 0, 0, 150);

        // 1. template_length = i32::MIN with query_qual.len() <= 15 (hits :2471 and :2598)
        let short_tlen_min = SamRecord {
            name: b"tlen_min_short".to_vec(),
            flags: 0x1 | 0x10, // paired, reverse (read_dir_num = -1, mate_dir_num = 1)
            reference_name: Some("chr1".to_string()),
            alignment_start: Some(Pos1(10)),
            alignment_end: Some(Pos1(39)),
            mapping_quality: Some(60),
            mate_reference_name: Some("chr1".to_string()),
            mate_alignment_start: Some(Pos1(50)),
            template_length: i32::MIN,
            cigar: vec![(30, CigarKind::Match)],
            sequence: ref_seq[9..39].to_vec(),
            quality_scores: vec![b'I'; 12], // <= 15 -> evaluates :2471 then falls into :2598
            nm: Some(0),
            ..SamRecord::default()
        };
        parser.parse_cigar(&short_tlen_min).unwrap();

        // Also template_length = i32::MIN with query_qual.len() > 15 across deletion/duplication/inversion
        for flags in [0x1 | 0x10, 0x1 | 0x20, 0x1] {
            let rec = SamRecord {
                quality_scores: vec![b'I'; 30],
                flags,
                ..short_tlen_min.clone()
            };
            parser.parse_cigar(&rec).unwrap();
        }

        // Amplicon mode with template_length = i32::MIN hitting :3258 (segstart - template_length - 1)
        let mut amp_cfg = config.clone();
        amp_cfg.amplicon = Some("10:0.95".to_string());
        let mut amp_parser = CigarParser::new(&reference, &region, &amp_cfg, false, 0, 0, 150);
        amp_parser.parse_cigar(&short_tlen_min).unwrap();

        // 2. SA:Z:chr1,2147483647,+,20S80M,60,0; (and reverse extreme position difference)
        let mut sa_seq = vec![b'A'; 100];
        sa_seq[20..100].copy_from_slice(&ref_seq[0..80]);
        let sa_rec = SamRecord {
            name: b"sa_i32_max".to_vec(),
            flags: 0x10,
            reference_name: Some("chr1".to_string()),
            alignment_start: Some(Pos1(1)),
            alignment_end: Some(Pos1(80)),
            mapping_quality: Some(60),
            cigar: vec![(20, CigarKind::SoftClip), (80, CigarKind::Match)],
            sequence: sa_seq,
            quality_scores: vec![b'I'; 100],
            nm: Some(0),
            sa: Some("chr1,2147483647,+,20S80M,60,0;".to_string()),
            ..SamRecord::default()
        };
        parser.parse_cigar(&sa_rec).unwrap();
        assert!(!crate::cigar::modify::is_read_chimeric_with_sa(
            &sa_rec,
            -10,
            "chr1,2147483647,+,20S80M,60,0;",
            true,
            true,
            parser
                .config
                .effective_realign_window(parser.max_read_length),
            parser.config.verbose,
        ));

        // 3. Warm up all 7 scratch buffers (including scratch_cigar_str, scratch_s, scratch_ss, scratch_splice_key)
        let mut warmup_seq = ref_seq[0..30].to_vec();
        warmup_seq[5] = b'T';
        warmup_seq[6] = b'G';
        let warmup_rec = SamRecord {
            name: b"warmup".to_vec(),
            flags: 0,
            reference_name: Some("chr1".to_string()),
            alignment_start: Some(Pos1(1)),
            alignment_end: Some(Pos1(40)),
            mapping_quality: Some(60),
            cigar: vec![
                (15, CigarKind::Match),
                (10, CigarKind::Skip),
                (15, CigarKind::Match),
            ],
            sequence: warmup_seq,
            quality_scores: vec![b'I'; 30],
            nm: Some(2),
            ..SamRecord::default()
        };
        parser.parse_cigar(&warmup_rec).unwrap();
        let assert_all_7_scratch_populated = |p: &CigarParser<'_>, ctx: &str| {
            assert!(p.scratch_seq.capacity() > 0, "{ctx}: scratch_seq");
            assert!(p.scratch_qual.capacity() > 0, "{ctx}: scratch_qual");
            assert!(
                p.scratch_cigar_str.capacity() > 0,
                "{ctx}: scratch_cigar_str"
            );
            assert!(p.scratch_elements.capacity() > 0, "{ctx}: scratch_elements");
            assert!(p.scratch_s.capacity() > 0, "{ctx}: scratch_s");
            assert!(p.scratch_ss.capacity() > 0, "{ctx}: scratch_ss");
            assert!(
                p.scratch_splice_key.capacity() > 0,
                "{ctx}: scratch_splice_key"
            );
        };
        assert_all_7_scratch_populated(&parser, "after warmup");

        // 3a. Early return when modify_cigar_preserving_buffers returns Err (PR #402 malformed rewrite)
        let pr402_seq = b"AATCCTCTGTTTGGAAACCAGCCCGATTCAAGGAGGGTTCTGATGCACTGCGGTGAATTTTTGGCAATGAGCGGGCCAGCAGCTCAATAGAGGCGAGAATCTACAAAAAAAAAAAAAAAAAAAAGAAAAAAGAAAAAAAAAG".to_vec();
        let pr402_qual = b"BBFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF=74??44444444FFFFFFFFFFFFFFFFFFFFFFFFFFFFF".to_vec();
        let err_rec = SamRecord {
            name: b"pr402_err".to_vec(),
            flags: 0,
            reference_name: Some("chr1".to_string()),
            alignment_start: Some(Pos1(1)),
            alignment_end: Some(Pos1(155)),
            mapping_quality: Some(60),
            cigar: crate::cigar::parse_cigar("104M1I2M2D1M1D5M1D2M9D27M").unwrap(),
            sequence: pr402_seq,
            quality_scores: pr402_qual,
            nm: Some(18),
            ..SamRecord::default()
        };
        parser.parse_cigar(&err_rec).unwrap();
        assert_all_7_scratch_populated(&parser, "after modify_cigar Err early return");

        // 3b. Early return on minmatch filter (:425-427)
        let short_match_rec = SamRecord {
            name: b"short_minmatch".to_vec(),
            flags: 0,
            reference_name: Some("chr1".to_string()),
            alignment_start: Some(Pos1(1)),
            alignment_end: Some(Pos1(10)),
            mapping_quality: Some(60),
            cigar: vec![(10, CigarKind::Match)], // < config.minmatch (25)
            sequence: ref_seq[0..10].to_vec(),
            quality_scores: vec![b'I'; 10],
            nm: Some(0),
            ..SamRecord::default()
        };
        parser.parse_cigar(&short_match_rec).unwrap();
        assert_all_7_scratch_populated(&parser, "after minmatch early return");

        // 3c. Direct-caller hostile bounds guards (`AGENTS.md §9`)
        for hostile_rec in [
            SamRecord {
                alignment_start: Some(Pos1(i32::MAX as u32 + 1)),
                cigar: vec![(10, CigarKind::Match)],
                sequence: vec![b'A'; 10],
                quality_scores: vec![b'I'; 10],
                ..SamRecord::default()
            },
            SamRecord {
                alignment_start: Some(Pos1(10)),
                mate_alignment_start: Some(Pos1(i32::MAX as u32 + 1)),
                cigar: vec![(10, CigarKind::Match)],
                sequence: vec![b'A'; 10],
                quality_scores: vec![b'I'; 10],
                ..SamRecord::default()
            },
            SamRecord {
                alignment_start: Some(Pos1(10)),
                cigar: vec![(10, CigarKind::Match), (i32::MAX as u32, CigarKind::Skip)],
                sequence: vec![b'A'; 10],
                quality_scores: vec![b'I'; 10],
                ..SamRecord::default()
            },
            SamRecord {
                alignment_start: Some(Pos1(10)),
                cigar: vec![(30, CigarKind::Match)],
                sequence: vec![b'A'; 10], // query_len (30) > sequence.len() (10)
                quality_scores: vec![b'I'; 10],
                ..SamRecord::default()
            },
        ] {
            parser.parse_cigar(&hostile_rec).unwrap();
            assert_all_7_scratch_populated(&parser, "after hostile direct-caller guard");
        }

        // 4. CRISPR cut site near 2e9 (:452-456) without overflow AND preserving scratch buffers
        let mut crispr_ref = Reference::new();
        let crispr_bases = vec![b'A'; 500];
        crispr_ref
            .loaded_regions
            .push(crate::reference::LoadedRegion {
                chr: "chr1".to_string(),
                sequence_start: 2_000_000_001,
                sequence_end: 2_000_000_500,
            });
        crispr_ref.region_sequences.push(crispr_bases);
        let crispr_region = Region {
            chr: "chr1".to_string(),
            start: Pos1(2_000_000_001),
            end: Pos1(2_000_000_500),
            gene: "G".to_string(),
            amplicon: None,
        };
        let mut crispr_cfg = Config::default();
        crispr_cfg.crispr_cutting_site = Some(2_000_000_250);
        crispr_cfg.crispr_flanking_size = Some(50);
        let mut crispr_parser =
            CigarParser::new(&crispr_ref, &crispr_region, &crispr_cfg, false, 0, 0, 150);
        crispr_parser.scratch_seq = Vec::with_capacity(128);
        crispr_parser.scratch_qual = Vec::with_capacity(128);
        crispr_parser.scratch_cigar_str = String::with_capacity(32);
        crispr_parser.scratch_elements = Vec::with_capacity(8);
        crispr_parser.scratch_s = String::with_capacity(16);
        crispr_parser.scratch_ss = String::with_capacity(16);
        crispr_parser.scratch_splice_key = String::with_capacity(16);

        // Read with huge Deletion (200_000_000D) starting near 2e9 so start_pos + rlen3 > i32::MAX,
        // and filtered out by CRISPR site check at :452-456.
        let crispr_rec = SamRecord {
            name: b"crispr_2e9".to_vec(),
            flags: 0,
            reference_name: Some("chr1".to_string()),
            alignment_start: Some(Pos1(2_000_000_240)),
            alignment_end: Some(Pos1(2_147_483_647)),
            mapping_quality: Some(60),
            cigar: vec![
                (20, CigarKind::Match),
                (200_000_000, CigarKind::Deletion),
                (20, CigarKind::Match),
            ],
            sequence: vec![b'A'; 40],
            quality_scores: vec![b'I'; 40],
            nm: None,
            ..SamRecord::default()
        };
        crispr_parser.parse_cigar(&crispr_rec).unwrap();
        assert_all_7_scratch_populated(&crispr_parser, "after CRISPR early return");
    }

    #[test]
    fn add_variation_for_deletion_caps_ref_coverage_on_corrupt_cigar() {
        // 1. Standard 5,000-bp loaded tile
        let mut reference = Reference::new();
        reference
            .loaded_regions
            .push(crate::reference::LoadedRegion {
                chr: "chr1".to_string(),
                sequence_start: 1,
                sequence_end: 5_000,
            });
        reference.region_sequences.push(vec![b'A'; 5_000]);
        let region = Region {
            chr: "chr1".to_string(),
            start: Pos1(1),
            end: Pos1(5_000),
            gene: "G".to_string(),
            amplicon: None,
        };
        let config = Config::default();
        let mut parser = CigarParser::new(&reference, &region, &config, false, 0, 0, 150);

        parser.add_variation_for_deletion(
            60,
            0,
            false,
            crate::variations::ReadOrientation::Unpaired,
            crate::variations::util::ReadLocusTags::NONE,
            100,
            "-268435455",
            b"I",
            0,
            100,
            10,
            268_435_455,
        );
        parser.finish_ref_coverage();
        assert!(
            !parser.ref_coverage.is_empty(),
            "ref_coverage should record covered positions"
        );
        let min_pos = *parser.ref_coverage.keys().min().unwrap();
        let max_pos = *parser.ref_coverage.keys().max().unwrap();
        assert_eq!(min_pos, 100);
        assert_eq!(
            max_pos,
            5_000 + 5_000,
            "ref_coverage must cap at loaded_end + 5000"
        );
        assert_eq!(
            parser.ref_coverage.len(),
            (5_000 + 5_000 - 100 + 1) as usize
        );

        // 2. High-coordinate 5,000-bp loaded tile near 2e9 where start + i as i32 would wrap negative
        let mut hi_ref = Reference::new();
        hi_ref.loaded_regions.push(crate::reference::LoadedRegion {
            chr: "chr1".to_string(),
            sequence_start: 2_000_000_001,
            sequence_end: 2_000_005_000,
        });
        hi_ref.region_sequences.push(vec![b'A'; 5_000]);
        let hi_region = Region {
            chr: "chr1".to_string(),
            start: Pos1(2_000_000_001),
            end: Pos1(2_000_005_000),
            gene: "G".to_string(),
            amplicon: None,
        };
        let mut hi_parser = CigarParser::new(&hi_ref, &hi_region, &config, false, 0, 0, 150);
        hi_parser.add_variation_for_deletion(
            60,
            0,
            false,
            crate::variations::ReadOrientation::Unpaired,
            crate::variations::util::ReadLocusTags::NONE,
            100,
            "-268435455",
            b"I",
            0,
            2_000_000_100,
            10,
            268_435_455,
        );
        hi_parser.finish_ref_coverage();
        assert!(
            hi_parser.ref_coverage.keys().all(|&pos| pos > 0),
            "no negative wrapped position allowed in ref_coverage"
        );
        assert_eq!(
            *hi_parser.ref_coverage.keys().max().unwrap(),
            2_000_005_000 + 5_000
        );

        // 3. Exhaustive 256-byte parity of SINGLE_BASE_STR against push_ascii_base + N/n filter
        let mut sb = String::new();
        for b in 0u8..=255u8 {
            sb.clear();
            push_ascii_base(&mut sb, b);
            let mapped = SINGLE_BASE_STR.get(usize::from(b)).copied().unwrap_or("N");
            if sb.contains('N') || sb.contains('n') {
                assert_eq!(mapped, "N", "byte {b:#04x} must map to 'N'");
            } else {
                assert_eq!(
                    mapped,
                    sb.as_str(),
                    "byte {b:#04x} must match push_ascii_base"
                );
            }
        }

        // 4. Bounded lazy pileup pre-sizing (0 B on new / svflag=true; <= 4096 cap on first read)
        let mut wide_ref = Reference::new();
        wide_ref
            .loaded_regions
            .push(crate::reference::LoadedRegion {
                chr: "chr1".to_string(),
                sequence_start: 1,
                sequence_end: 10_000,
            });
        let wide_seq: Vec<u8> = (0..10_000).map(|i| b"ACGT"[i % 4]).collect();
        wide_ref.region_sequences.push(wide_seq.clone());
        let wide_region = Region {
            chr: "chr1".to_string(),
            start: Pos1(1),
            end: Pos1(10_000),
            gene: "G".to_string(),
            amplicon: None,
        };

        let mut sv_parser = CigarParser::new(&wide_ref, &wide_region, &config, true, 0, 0, 150);
        assert_eq!(sv_parser.ref_coverage.capacity(), 0);
        assert_eq!(sv_parser.non_insertion_variants.capacity(), 0);
        let mapped_30m = SamRecord {
            name: b"r30m".to_vec(),
            flags: 0,
            reference_name: Some("chr1".to_string()),
            alignment_start: Some(Pos1(10)),
            alignment_end: Some(Pos1(39)),
            mapping_quality: Some(60),
            cigar: vec![(30, CigarKind::Match)],
            sequence: wide_seq[9..39].to_vec(),
            quality_scores: vec![b'I'; 30],
            nm: Some(0),
            ..SamRecord::default()
        };
        sv_parser.parse_cigar(&mapped_30m).unwrap();
        assert!(
            sv_parser.ref_coverage.capacity() < 128,
            "svflag=true must NOT pre-reserve 4096-entry ref_coverage (got {})",
            sv_parser.ref_coverage.capacity()
        );

        let mut lazy_parser = CigarParser::new(&wide_ref, &wide_region, &config, false, 0, 0, 150);
        assert_eq!(lazy_parser.ref_coverage.capacity(), 0);
        assert_eq!(lazy_parser.non_insertion_variants.capacity(), 0);
        lazy_parser.parse_cigar(&mapped_30m).unwrap();
        assert!(
            lazy_parser.ref_coverage.capacity() >= 4_096
                && lazy_parser.ref_coverage.capacity() <= 8_192,
            "ref_coverage must lazily reserve bounded 4096 span cap, got {}",
            lazy_parser.ref_coverage.capacity()
        );
        // Zero-copy check on [Match] and pure S/M ([S,M], [M,S], [S,M,S]):
        assert_eq!(lazy_parser.scratch_seq.capacity(), 0);
        assert_eq!(lazy_parser.scratch_qual.capacity(), 0);
        assert_eq!(lazy_parser.scratch_cigar_str.capacity(), 0);

        // 5. Pure S/M in-place modifier zero-copy & exact pileup parity against fallback CigarModifier
        let mut fallback_cfg = Config::default();
        fallback_cfg.adaptor = vec!["ZZZZZZZZZZZZZZZZ".to_string()]; // forces PureSmOutcome::Fallback
        let mut fast_sm_parser =
            CigarParser::new(&wide_ref, &wide_region, &config, false, 0, 0, 150);
        let mut full_sm_parser =
            CigarParser::new(&wide_ref, &wide_region, &fallback_cfg, false, 0, 0, 150);

        let mut sm_seq1 = wide_seq[19..49].to_vec(); // Pos1(24) with 4S26M: 2 rescue + 2 clip + SNV
        sm_seq1[0] = b'T';
        sm_seq1[1] = b'T';
        sm_seq1[10] = if sm_seq1[10] == b'A' { b'C' } else { b'A' };
        let rec_sm = SamRecord {
            name: b"sm".to_vec(),
            flags: 0,
            reference_name: Some("chr1".to_string()),
            alignment_start: Some(Pos1(24)),
            alignment_end: Some(Pos1(49)),
            mapping_quality: Some(60),
            cigar: vec![(4, CigarKind::SoftClip), (26, CigarKind::Match)],
            sequence: sm_seq1,
            quality_scores: vec![b'I'; 30],
            nm: Some(1),
            ..SamRecord::default()
        };

        let mut ms_seq = wide_seq[59..89].to_vec(); // Pos1(60) with 26M4S: 2 rescue + 2 clip
        ms_seq[28] = b'G';
        ms_seq[29] = b'G';
        let rec_ms = SamRecord {
            name: b"ms".to_vec(),
            flags: 0x10,
            reference_name: Some("chr1".to_string()),
            alignment_start: Some(Pos1(60)),
            alignment_end: Some(Pos1(85)),
            mapping_quality: Some(60),
            cigar: vec![(26, CigarKind::Match), (4, CigarKind::SoftClip)],
            sequence: ms_seq,
            quality_scores: vec![b'I'; 30],
            nm: Some(0),
            ..SamRecord::default()
        };

        let mut sms_seq = wide_seq[99..129].to_vec(); // Pos1(104) with 4S22M4S + terminal mismatch trim
        sms_seq[0] = b'T';
        sms_seq[1] = b'T';
        sms_seq[2] = b'T';
        sms_seq[3] = b'T';
        sms_seq[4] = if sms_seq[4] == b'A' { b'C' } else { b'A' }; // 5' terminal mismatch -> clipped
        sms_seq[25] = if sms_seq[25] == b'A' { b'C' } else { b'A' }; // 3' terminal mismatch -> clipped
        sms_seq[26] = b'G';
        sms_seq[27] = b'G';
        sms_seq[28] = b'G';
        sms_seq[29] = b'G';
        let rec_sms = SamRecord {
            name: b"sms".to_vec(),
            flags: 0,
            reference_name: Some("chr1".to_string()),
            alignment_start: Some(Pos1(104)),
            alignment_end: Some(Pos1(125)),
            mapping_quality: Some(60),
            cigar: vec![
                (4, CigarKind::SoftClip),
                (22, CigarKind::Match),
                (4, CigarKind::SoftClip),
            ],
            sequence: sms_seq,
            quality_scores: vec![b'I'; 30],
            nm: Some(2),
            ..SamRecord::default()
        };

        for r in [&rec_sm, &rec_ms, &rec_sms] {
            fast_sm_parser.parse_cigar(r).unwrap();
            full_sm_parser.parse_cigar(r).unwrap();
        }
        assert_eq!(
            fast_sm_parser.scratch_seq.capacity(),
            0,
            "pure S/M zero-copy path must never allocate scratch_seq"
        );
        assert_eq!(
            fast_sm_parser.scratch_qual.capacity(),
            0,
            "pure S/M zero-copy path must never allocate scratch_qual"
        );
        assert!(full_sm_parser.scratch_seq.capacity() > 0);
        assert_eq!(fast_sm_parser.ref_coverage, full_sm_parser.ref_coverage);
        let fast_vars: Vec<_> = fast_sm_parser
            .non_insertion_variants
            .iter()
            .map(|(&p, vm)| {
                (
                    p,
                    vm.map
                        .iter()
                        .map(|(k, v)| (k.to_owned(), v.cnt, v.hicnt, v.locnt, v.pmean, v.qmean))
                        .collect::<Vec<_>>(),
                )
            })
            .collect();
        let full_vars: Vec<_> = full_sm_parser
            .non_insertion_variants
            .iter()
            .map(|(&p, vm)| {
                (
                    p,
                    vm.map
                        .iter()
                        .map(|(k, v)| (k.to_owned(), v.cnt, v.hicnt, v.locnt, v.pmean, v.qmean))
                        .collect::<Vec<_>>(),
                )
            })
            .collect();
        assert_eq!(fast_vars, full_vars);

        // 6. Exact -T (trim_bases_after = 5) forward + reverse trimming with soft-clips
        let mut trim_ref = Reference::new();
        let trim_bases = b"ACGTACGTACGTACGTACGTACGTACGTAC".to_vec(); // 30 bp (Pos1(1..=30))
        trim_ref
            .loaded_regions
            .push(crate::reference::LoadedRegion {
                chr: "chr1".to_string(),
                sequence_start: 1,
                sequence_end: 30,
            });
        trim_ref.region_sequences.push(trim_bases.clone());
        let trim_region = Region {
            chr: "chr1".to_string(),
            start: Pos1(1),
            end: Pos1(30),
            gene: "G".to_string(),
            amplicon: None,
        };
        let mut trim_cfg = Config::default();
        trim_cfg.trim_bases_after = 5;
        trim_cfg.minmatch = 0;
        trim_cfg.realign = 0; // test CigarParser's exact read_pos_inc offsets without modifier clip changes

        // 6a. Forward strand (!direction) with 2S10M at Pos1(5) (total_len = 12):
        // read_pos_inc across 10M runs 2..=11 -> dist = read_pos_inc <= 5 keeps read_pos_inc 2,3,4,5 (Pos1 5,6,7,8)
        // and trims read_pos_inc 6..=11 (Pos1 9..=14).
        let mut fwd_parser2 =
            CigarParser::new(&trim_ref, &trim_region, &trim_cfg, false, 0, 0, 150);
        let mut fwd_seq2 = vec![b'C', b'A']; // ref Pos1(3)='G', Pos1(4)='T' -> 0 walkback!
        fwd_seq2.extend_from_slice(&trim_bases[4..14]);
        fwd_seq2[5] = if fwd_seq2[5] == b'A' { b'C' } else { b'A' }; // read_pos_inc=5 (Pos1 8, kept)
        fwd_seq2[10] = if fwd_seq2[10] == b'A' { b'C' } else { b'A' }; // read_pos_inc=10 (Pos1 13, trimmed)
        let fwd_rec2 = SamRecord {
            name: b"fwd_t5".to_vec(),
            flags: 0,
            reference_name: Some("chr1".to_string()),
            alignment_start: Some(Pos1(5)),
            alignment_end: Some(Pos1(14)),
            mapping_quality: Some(60),
            cigar: vec![(2, CigarKind::SoftClip), (10, CigarKind::Match)],
            sequence: fwd_seq2,
            quality_scores: vec![b'I'; 12],
            nm: Some(2),
            ..SamRecord::default()
        };
        fwd_parser2.parse_cigar(&fwd_rec2).unwrap();
        let mut fwd_cov2: Vec<i32> = fwd_parser2.ref_coverage.keys().copied().collect();
        fwd_cov2.sort_unstable();
        assert_eq!(
            fwd_cov2,
            vec![5, 6, 7, 8],
            "forward -T 5 with 2S10M must keep only read_pos_inc 2..=5 (Pos1 5..=8)"
        );
        assert!(fwd_parser2
            .non_insertion_variants
            .get(&8)
            .is_some_and(|vm| vm.map.len() == 1));
        assert!(fwd_parser2.non_insertion_variants.get(&9).is_none());
        assert!(fwd_parser2.non_insertion_variants.get(&13).is_none());

        // Also verify CigarParser.java:376 pre-MNV evaluation: an MNV starting at read_pos_inc=5 (<= 5)
        // extends into read_pos_inc=6 (Pos1 8..=9) because isTrimAtOptTBases is captured BEFORE MNV lookahead.
        let mut fwd_mnv_parser =
            CigarParser::new(&trim_ref, &trim_region, &trim_cfg, false, 0, 0, 150);
        let mut fwd_mnv_seq = vec![b'C', b'A'];
        fwd_mnv_seq.extend_from_slice(&trim_bases[4..14]);
        fwd_mnv_seq[5] = if fwd_mnv_seq[5] == b'A' { b'C' } else { b'A' };
        fwd_mnv_seq[6] = if fwd_mnv_seq[6] == b'A' { b'C' } else { b'A' };
        let fwd_mnv_rec = SamRecord {
            sequence: fwd_mnv_seq,
            ..fwd_rec2
        };
        fwd_mnv_parser.parse_cigar(&fwd_mnv_rec).unwrap();
        let mut fwd_mnv_cov: Vec<i32> = fwd_mnv_parser.ref_coverage.keys().copied().collect();
        fwd_mnv_cov.sort_unstable();
        assert_eq!(fwd_mnv_cov, vec![5, 6, 7, 8, 9]);

        // 6b. Reverse strand (direction) with 10M2S at Pos1(5) (total_len = 12):
        // dist = 12 - read_pos_inc <= 5 keeps read_pos_inc 7,8,9 (Pos1 12,13,14) and trims 0..=6 (Pos1 5..=11).
        let mut rev_parser = CigarParser::new(&trim_ref, &trim_region, &trim_cfg, false, 0, 0, 150);
        let mut rev_seq = trim_bases[4..14].to_vec(); // Pos1(5..=14)
        rev_seq.extend_from_slice(b"AA"); // 2S at Pos1(15)='G', Pos1(16)='T' -> 0 walk-forward!
        rev_seq[2] = if rev_seq[2] == b'A' { b'C' } else { b'A' }; // Pos1(7), dist=10 > 5 -> trimmed
        rev_seq[7] = if rev_seq[7] == b'A' { b'C' } else { b'A' }; // Pos1(12), dist=5 <= 5 -> kept
        let rev_rec = SamRecord {
            name: b"rev_t5".to_vec(),
            flags: 0x10,
            reference_name: Some("chr1".to_string()),
            alignment_start: Some(Pos1(5)),
            alignment_end: Some(Pos1(14)),
            mapping_quality: Some(60),
            cigar: vec![(10, CigarKind::Match), (2, CigarKind::SoftClip)],
            sequence: rev_seq,
            quality_scores: vec![b'I'; 12],
            nm: Some(2),
            ..SamRecord::default()
        };
        rev_parser.parse_cigar(&rev_rec).unwrap();
        let mut rev_cov: Vec<i32> = rev_parser.ref_coverage.keys().copied().collect();
        rev_cov.sort_unstable();
        assert_eq!(
            rev_cov,
            vec![12, 13, 14],
            "reverse -T 5 with 10M2S must keep only read_pos_inc 7..=9 (Pos1 12..=14)"
        );
        assert!(rev_parser.non_insertion_variants.get(&7).is_none());
        assert!(rev_parser.non_insertion_variants.get(&11).is_none());
        assert!(rev_parser.non_insertion_variants.get(&12).is_some());

        // 6c. Extreme trim_bases_after = i32::MIN + negative extension_nuc = -1 + contig end i32::MAX safety
        let mut min_t_cfg = Config::default();
        min_t_cfg.trim_bases_after = i32::MIN;
        min_t_cfg.minmatch = 0;
        let mut min_t_parser =
            CigarParser::new(&trim_ref, &trim_region, &min_t_cfg, false, 0, 0, 150);
        min_t_parser.parse_cigar(&rev_rec).unwrap();
        assert!(min_t_parser.ref_coverage.is_empty());

        let mut end_ref = Reference::new();
        end_ref.loaded_regions.push(crate::reference::LoadedRegion {
            chr: "chr1".to_string(),
            sequence_start: 2_147_483_640,
            sequence_end: 2_147_483_647,
        });
        end_ref.region_sequences.push(b"ACGTACGT".to_vec());
        let end_region = Region {
            chr: "chr1".to_string(),
            start: Pos1(2_147_483_640),
            end: Pos1(2_147_483_647),
            gene: "G".to_string(),
            amplicon: None,
        };
        let mut neg_vext_cfg = Config::default();
        neg_vext_cfg.extension_nuc = -1;
        neg_vext_cfg.minmatch = 0;
        neg_vext_cfg.realign = 0;
        let mut end_parser =
            CigarParser::new(&end_ref, &end_region, &neg_vext_cfg, false, 0, 0, 150);
        let end_rec = SamRecord {
            name: b"contig_end_max".to_vec(),
            flags: 0,
            reference_name: Some("chr1".to_string()),
            alignment_start: Some(Pos1(2_147_483_644)),
            alignment_end: Some(Pos1(2_147_483_647)),
            mapping_quality: Some(60),
            cigar: vec![
                (2, CigarKind::Match),
                (1, CigarKind::Insertion),
                (2, CigarKind::Match),
            ],
            sequence: b"TTTTT".to_vec(),
            quality_scores: vec![b'I'; 5],
            nm: Some(3),
            ..SamRecord::default()
        };
        end_parser.parse_cigar(&end_rec).unwrap();
        assert!(end_parser.ref_coverage.contains_key(&2_147_483_647));

        let mut neg_vext_realign_cfg = Config::default();
        neg_vext_realign_cfg.extension_nuc = -1;
        neg_vext_realign_cfg.minmatch = 0;
        let mut end_realign_parser = CigarParser::new(
            &end_ref,
            &end_region,
            &neg_vext_realign_cfg,
            false,
            0,
            0,
            150,
        );
        end_realign_parser.parse_cigar(&end_rec).unwrap();

        // CigarParser.java:700, 748, 786, 962, 1495: extension_nuc < 0 (-X -1) must execute
        // 0 iterations of post-indel lookahead (`offset = 0`), emitting plain `+T` / `-1`
        // without `&` grafting and retaining the leading SNV in the trailing 10M.
        let mut neg_vext_ins_parser = CigarParser::new(
            &trim_ref,
            &trim_region,
            &neg_vext_realign_cfg,
            false,
            0,
            0,
            150,
        );
        let mut ins_10m_seq = trim_bases[0..10].to_vec(); // Pos1(1..=10) = "ACGTACGTAC"
        ins_10m_seq.push(b'T'); // 1I between 'C' (Pos1 10) and 'G' (Pos1 11) -> no left-shift
        ins_10m_seq.push(b'A'); // leading mismatch in trailing 10M at Pos1(11) (ref 'G')
        ins_10m_seq.extend_from_slice(&trim_bases[11..20]); // Pos1(12..=20) exact match
        let ins_10m_rec = SamRecord {
            name: b"neg_vext_10m1i10m".to_vec(),
            flags: 0,
            reference_name: Some("chr1".to_string()),
            alignment_start: Some(Pos1(1)),
            alignment_end: Some(Pos1(20)),
            mapping_quality: Some(60),
            cigar: vec![
                (10, CigarKind::Match),
                (1, CigarKind::Insertion),
                (10, CigarKind::Match),
            ],
            sequence: ins_10m_seq,
            quality_scores: vec![b'I'; 21],
            nm: Some(2),
            ..SamRecord::default()
        };
        neg_vext_ins_parser.parse_cigar(&ins_10m_rec).unwrap();
        let ins_keys: Vec<&str> = neg_vext_ins_parser
            .insertion_variants
            .get(&10)
            .map(|vm| vm.map.keys().collect())
            .unwrap_or_default();
        assert_eq!(ins_keys, vec!["+T"]);
        assert!(ins_keys.iter().all(|k| !k.contains('&')));
        let trailing_ins_snv: Vec<&str> = neg_vext_ins_parser
            .non_insertion_variants
            .get(&11)
            .map(|vm| vm.map.keys().collect())
            .unwrap_or_default();
        assert_eq!(trailing_ins_snv, vec!["A"]);

        let mut neg_vext_del_parser = CigarParser::new(
            &trim_ref,
            &trim_region,
            &neg_vext_realign_cfg,
            false,
            0,
            0,
            150,
        );
        let mut del_10m_seq = trim_bases[0..10].to_vec(); // Pos1(1..=10) = "ACGTACGTAC"
                                                          // 1D deletes Pos1(11) ('G')
        del_10m_seq.push(b'A'); // leading mismatch in trailing 10M at Pos1(12) (ref 'T')
        del_10m_seq.extend_from_slice(&trim_bases[12..21]); // Pos1(13..=21) exact match
        let del_10m_rec = SamRecord {
            name: b"neg_vext_10m1d10m".to_vec(),
            flags: 0,
            reference_name: Some("chr1".to_string()),
            alignment_start: Some(Pos1(1)),
            alignment_end: Some(Pos1(21)),
            mapping_quality: Some(60),
            cigar: vec![
                (10, CigarKind::Match),
                (1, CigarKind::Deletion),
                (10, CigarKind::Match),
            ],
            sequence: del_10m_seq,
            quality_scores: vec![b'I'; 20],
            nm: Some(2),
            ..SamRecord::default()
        };
        neg_vext_del_parser.parse_cigar(&del_10m_rec).unwrap();
        let del_keys: Vec<&str> = neg_vext_del_parser
            .non_insertion_variants
            .get(&11)
            .map(|vm| vm.map.keys().collect())
            .unwrap_or_default();
        assert_eq!(del_keys, vec!["-1"]);
        assert!(del_keys.iter().all(|k| !k.contains('&')));
        let trailing_del_snv: Vec<&str> = neg_vext_del_parser
            .non_insertion_variants
            .get(&12)
            .map(|vm| vm.map.keys().collect())
            .unwrap_or_default();
        assert_eq!(trailing_del_snv, vec!["A"]);
    }

    #[test]
    fn graft_helpers_in_place_and_truncated_read_preservation() {
        // 1. prepend_adjacent_deletion_into removes '&' and prepends "-{len}&" via StackBuf<24>.
        let mut del_buf = String::with_capacity(32);
        del_buf.push_str("G&AT");
        let del_ptr = del_buf.as_ptr();
        prepend_adjacent_deletion_into(&mut del_buf, 12);
        assert_eq!(del_buf, "-12&GAT");
        assert_eq!(del_buf.as_ptr(), del_ptr);

        let mut max_del_buf = String::from("C&T");
        prepend_adjacent_deletion_into(&mut max_del_buf, u32::MAX);
        assert_eq!(max_del_buf, "-4294967295&CT");

        // 2. graft_adjacent_insertion_into mutates in-place without realloc when pre-reserved.
        let mut ins_buf = String::with_capacity(32);
        ins_buf.push_str("A&C");
        let ins_ptr = ins_buf.as_ptr();
        graft_adjacent_insertion_into(&mut ins_buf, 2, b"XTTYZ", 0);
        assert_eq!(ins_buf, "+AC&TT");
        assert_eq!(ins_buf.as_ptr(), ins_ptr);

        // 3. Truncated query_seq where post-removal + sub length < next_len MUST leave buf_s
        //    completely unchanged (preserving '&').
        let mut trunc_buf = String::from("A&C");
        graft_adjacent_insertion_into(&mut trunc_buf, 5, b"XT", 0);
        assert_eq!(trunc_buf, "A&C");

        // 4. Multi-byte UTF-8 char boundary split at next_len leaves buf_s unchanged without panic.
        let mut utf8_pre = String::from("ä&C");
        graft_adjacent_insertion_into(&mut utf8_pre, 1, b"", 0);
        assert_eq!(utf8_pre, "ä&C");

        let mut utf8_post = String::from("A&ä");
        graft_adjacent_insertion_into(&mut utf8_post, 2, b"", 0);
        assert_eq!(utf8_post, "A&ä");

        // 5. max_mismatches = u32::MAX clamps cleanly to i32::MAX instead of wrapping to -1.
        let mut reference = Reference::new();
        reference
            .loaded_regions
            .push(crate::reference::LoadedRegion {
                chr: "chr1".to_string(),
                sequence_start: 1,
                sequence_end: 20,
            });
        reference
            .reference_sequences
            .insert("chr1".to_string(), b"AAAAAAAAAA".to_vec());
        let region = Region {
            chr: "chr1".to_string(),
            start: Pos1(1),
            end: Pos1(10),
            gene: "TEST".to_string(),
            amplicon: None,
        };
        let mut cfg = Config::default();
        cfg.max_mismatches = u32::MAX;
        let mut parser = CigarParser::new(&reference, &region, &cfg, false, 0, 0, 0);
        let rec = SamRecord {
            name: b"r_u32_max_mm".to_vec(),
            flags: 0,
            reference_name: Some("chr1".to_string()),
            alignment_start: Some(Pos1(1)),
            alignment_end: Some(Pos1(5)),
            mapping_quality: Some(60),
            cigar: vec![(5, CigarKind::Match)],
            sequence: b"ACCCC".to_vec(),
            quality_scores: vec![60; 5],
            nm: Some(4),
            ..SamRecord::default()
        };
        parser.parse_cigar(&rec).unwrap();
        assert_eq!(
            parser.ref_coverage.get(&1),
            Some(&1),
            "max_mismatches = u32::MAX must accept reads instead of truncating to -1"
        );
    }

    #[test]
    fn push_ascii_base_and_single_base_str_neutralize_vcf_delimiters_and_controls_while_preserving_sam_tokens(
    ) {
        // SAM nybble-0 '=', IUPAC codes, '*', '-', and letter case must be preserved verbatim.
        for &keep in b"=ACMGRSVTWYHKDBacmgrsvtwyhkdb*-ACGTacgt" {
            let mut dst = String::new();
            push_ascii_base(&mut dst, keep);
            assert_eq!(dst.as_bytes(), &[keep], "must preserve {keep:#04x}");
            let mapped = SINGLE_BASE_STR.get(usize::from(keep)).copied().unwrap();
            assert_eq!(
                mapped.as_bytes(),
                &[keep],
                "SINGLE_BASE_STR must preserve {keep:#04x}"
            );
        }

        // 'N' and 'n' map to 'N'/'n' in push_ascii_base and "N" in SINGLE_BASE_STR.
        let mut dst_n = String::new();
        push_ascii_base(&mut dst_n, b'n');
        assert_eq!(dst_n, "n");
        assert_eq!(SINGLE_BASE_STR[usize::from(b'n')], "N");

        // Control bytes (<= 0x20, >= 0x7F) and VCF ALT/INFO delimiters (';', ',') map to 'N'/"N".
        for bad in (0u8..=0x20).chain([b';', b',', 0x7F, 0x80, 0xFF]) {
            let mut dst = String::new();
            push_ascii_base(&mut dst, bad);
            assert_eq!(dst, "N", "push_ascii_base must map {bad:#04x} to 'N'");
            assert_eq!(
                SINGLE_BASE_STR[usize::from(bad)],
                "N",
                "SINGLE_BASE_STR must map {bad:#04x} to \"N\""
            );
        }
    }

    #[test]
    fn deletion_ref_coverage_sweep_clips_to_loaded_windows_and_preserves_uncovered_gaps() {
        let config = Config::default();

        // (a) 100_000_000D deletion inside a 250 Mbp chromosome where both [10_000..=15_000]
        // and a distant 250 Mbp loaded span [249_990_001..=250_000_000] are loaded:
        // must ONLY touch the +-5,000 halo around loaded spans, never 100M gap bases!
        let mut chr1_ref = Reference::new();
        chr1_ref
            .loaded_regions
            .push(crate::reference::LoadedRegion {
                chr: "chr1".to_string(),
                sequence_start: 10_000,
                sequence_end: 15_000,
            });
        chr1_ref.region_sequences.push(vec![b'A'; 5_001]);
        chr1_ref
            .loaded_regions
            .push(crate::reference::LoadedRegion {
                chr: "chr1".to_string(),
                sequence_start: 249_990_001,
                sequence_end: 250_000_000,
            });
        chr1_ref.region_sequences.push(vec![b'A'; 10_000]);
        let reg_a = Region {
            chr: "chr1".to_string(),
            start: Pos1(10_000),
            end: Pos1(15_000),
            gene: "G".to_string(),
            amplicon: None,
        };
        let mut parser_a = CigarParser::new(&chr1_ref, &reg_a, &config, false, 0, 0, 150);
        parser_a.add_variation_for_deletion(
            60,
            0,
            false,
            crate::variations::ReadOrientation::Unpaired,
            crate::variations::util::ReadLocusTags::NONE,
            150,
            "-100000000",
            b"I",
            0,
            1_000,
            10,
            100_000_000,
        );
        // Grafted deletion path (add_variation_for_matching_part with start_with_deletion = true)
        parser_a.add_variation_for_matching_part(
            60,
            0,
            false,
            crate::variations::ReadOrientation::Unpaired,
            crate::variations::util::ReadLocusTags::NONE,
            150,
            0,
            "-100000000&A",
            true,
            40.0,
            1,
            0,
            100_000_000,
            1_000,
            10,
            1_000,
        );
        parser_a.finish_ref_coverage();
        // Idempotency: calling finish_ref_coverage() again must be a strict no-op.
        parser_a.finish_ref_coverage();
        assert_eq!(parser_a.ref_coverage.get(&4_999), None);
        assert_eq!(parser_a.ref_coverage.get(&5_000), Some(&2));
        assert_eq!(parser_a.ref_coverage.get(&20_000), Some(&2));
        assert_eq!(parser_a.ref_coverage.get(&20_001), None);
        assert!(
            parser_a.ref_coverage.len() <= 15_005,
            "100Mbp deletion must stay bounded to loaded +-5000 window, got {} entries",
            parser_a.ref_coverage.len()
        );

        // (b) Disjoint loaded windows [1_000..=2_000] and [50_000..=51_000] spanned by 60_000D:
        // uncovered gap [7_001..=44_999] must have contains_key == false (never 0-inserted, AR-06).
        let mut gap_ref = Reference::new();
        gap_ref.loaded_regions.push(crate::reference::LoadedRegion {
            chr: "chr1".to_string(),
            sequence_start: 1_000,
            sequence_end: 2_000,
        });
        gap_ref.region_sequences.push(vec![b'A'; 1_001]);
        gap_ref.loaded_regions.push(crate::reference::LoadedRegion {
            chr: "chr1".to_string(),
            sequence_start: 50_000,
            sequence_end: 51_000,
        });
        gap_ref.region_sequences.push(vec![b'A'; 1_001]);
        let gap_reg = Region {
            chr: "chr1".to_string(),
            start: Pos1(1_000),
            end: Pos1(2_000),
            gene: "G".to_string(),
            amplicon: None,
        };
        let mut gap_parser = CigarParser::new(&gap_ref, &gap_reg, &config, false, 0, 0, 150);
        gap_parser.add_variation_for_deletion(
            60,
            0,
            false,
            crate::variations::ReadOrientation::Unpaired,
            crate::variations::util::ReadLocusTags::NONE,
            150,
            "-60000",
            b"I",
            0,
            1_500,
            10,
            60_000,
        );
        let gap_vd = gap_parser.into_variation_data();
        assert_eq!(gap_vd.ref_coverage.get(&1_500), Some(&1));
        assert_eq!(gap_vd.ref_coverage.get(&7_000), Some(&1));
        assert!(!gap_vd.ref_coverage.contains_key(&7_001));
        assert!(!gap_vd.ref_coverage.contains_key(&25_000));
        assert!(!gap_vd.ref_coverage.contains_key(&44_999));
        assert_eq!(gap_vd.ref_coverage.get(&45_000), Some(&1));
        assert_eq!(gap_vd.ref_coverage.get(&56_000), Some(&1));
        assert!(!gap_vd.ref_coverage.contains_key(&56_001));

        // (c) i32::MAX boundary span (> 64 bp so pending_cov_spans sweep executes) without overflow.
        let mut max_ref = Reference::new();
        max_ref.loaded_regions.push(crate::reference::LoadedRegion {
            chr: "chr1".to_string(),
            sequence_start: (i32::MAX as u32) - 300,
            sequence_end: i32::MAX as u32,
        });
        max_ref.region_sequences.push(vec![b'A'; 301]);
        let max_reg = Region {
            chr: "chr1".to_string(),
            start: Pos1((i32::MAX as u32) - 300),
            end: Pos1(i32::MAX as u32),
            gene: "G".to_string(),
            amplicon: None,
        };
        let mut max_parser = CigarParser::new(&max_ref, &max_reg, &config, false, 0, 0, 150);
        max_parser.add_variation_for_deletion(
            60,
            0,
            false,
            crate::variations::ReadOrientation::Unpaired,
            crate::variations::util::ReadLocusTags::NONE,
            150,
            "-500",
            b"I",
            0,
            i32::MAX - 200,
            10,
            500,
        );
        max_parser.finish_ref_coverage();
        assert_eq!(max_parser.ref_coverage.get(&(i32::MAX - 200)), Some(&1));
        assert_eq!(max_parser.ref_coverage.get(&i32::MAX), Some(&1));
        assert!(max_parser.ref_coverage.keys().all(|&p| p > 0));
    }

    #[test]
    fn test_parse_cigar_preregion_skip_preserves_boundary_mnv_nmoff_and_plus_ascii() {
        let mut reference = Reference::new();
        let ref_seq = vec![b'A'; 250];
        reference
            .loaded_regions
            .push(crate::reference::LoadedRegion {
                chr: "chr1".to_string(),
                sequence_start: 1,
                sequence_end: 250,
            });
        reference.region_sequences.push(ref_seq.clone());
        reference
            .reference_sequences
            .insert("chr1".to_string(), ref_seq);

        let region = Region {
            chr: "chr1".to_string(),
            start: Pos1(100),
            end: Pos1(180),
            gene: "TEST".to_string(),
            amplicon: None,
        };

        // 1. Read spanning pos = 50..200 on region = 100..=180 with mismatches at 98, 99, 100
        //    (MNV boundary at region_start - 1 = 99 incrementing nmoff) + downstream SNV at 120.
        let mut seq = vec![b'A'; 150];
        seq[60 - 50] = b'T'; // pre-region mismatch at 60 (< 99)
        seq[98 - 50] = b'T'; // pre-region mismatch at 98 (< 99)
        seq[99 - 50] = b'T'; // region_start - 1 = 99 (starts MNV into 100 -> nmoff += 1!)
        seq[100 - 50] = b'T'; // region_start = 100 (consumed into 99..=100 MNV)
        seq[120 - 50] = b'C'; // in-region SNV at 120 (observes adjusted_nm - nmoff = 5 - 1 = 4)

        let boundary_rec = SamRecord {
            name: b"r_boundary_mnv".to_vec(),
            flags: 0,
            reference_name: Some("chr1".to_string()),
            alignment_start: Some(Pos1(50)),
            alignment_end: Some(Pos1(199)),
            mapping_quality: Some(60),
            cigar: vec![(150, CigarKind::Match)],
            sequence: seq,
            quality_scores: vec![b'I'; 150],
            nm: Some(5),
            ..SamRecord::default()
        };

        let cfg_fast = Config::default(); // include_n == false -> pre-region skip active
        let mut cfg_unskipped = Config::default();
        cfg_unskipped.include_n = true; // disables pre-region skip; read has zero 'N' bases

        let mut parser_fast = CigarParser::new(&reference, &region, &cfg_fast, false, 0, 0, 150);
        parser_fast.parse_cigar(&boundary_rec).unwrap();
        let vd_fast = parser_fast.into_variation_data();

        let mut parser_unskipped =
            CigarParser::new(&reference, &region, &cfg_unskipped, false, 0, 0, 150);
        parser_unskipped.parse_cigar(&boundary_rec).unwrap();
        let vd_unskipped = parser_unskipped.into_variation_data();

        assert_eq!(vd_fast.ref_coverage, vd_unskipped.ref_coverage);
        // pos 100 was absorbed into the 99..=100 MNV (whose start 99 < 100 is outside region),
        // so pos 100 must NOT have a standalone 'T' SNV or ref_coverage, and pos 120 must observe nmoff == 1!
        assert!(!vd_fast.ref_coverage.contains_key(&100));
        assert_eq!(vd_fast.ref_coverage.get(&101), Some(&1));
        assert!(vd_fast.non_insertion_variants.get(&100).is_none());
        let hv_120_fast = vd_fast
            .non_insertion_variants
            .get(&120)
            .and_then(|vm| vm.map.get("C"))
            .expect("expected C SNV at 120");
        let hv_120_unskipped = vd_unskipped
            .non_insertion_variants
            .get(&120)
            .and_then(|vm| vm.map.get("C"))
            .expect("expected C SNV at 120 in unskipped oracle");
        assert_eq!(
            hv_120_fast.nm, 4.0,
            "boundary MNV at 99..=100 must increment nmoff to 1"
        );
        assert_eq!(hv_120_fast.nm, hv_120_unskipped.nm);
        assert_eq!(hv_120_fast.pmean, hv_120_unskipped.pmean);
        assert_eq!(hv_120_fast.qmean, hv_120_unskipped.qmean);

        // 2. Negative `start` near contig start + `start == 0` (`alignment_start: None`) + truncated/exhausted
        //    `query_seq` (`skip == 0` non-hanging check via `60P60M` — `AR-07`).
        let mut neg_ref = Reference::new();
        let neg_seq = vec![b'A'; 260];
        neg_ref.loaded_regions.push(crate::reference::LoadedRegion {
            chr: "chr1".to_string(),
            sequence_start: (-10i32) as u32, // ref_start = -10 as i32
            sequence_end: 249,
        });
        neg_ref.region_sequences.push(neg_seq);
        let neg_start_rec = SamRecord {
            name: b"r_neg_start".to_vec(),
            flags: 0,
            reference_name: Some("chr1".to_string()),
            alignment_start: Some(Pos1(2)),
            alignment_end: Some(Pos1(151)),
            mapping_quality: Some(60),
            cigar: vec![(6, CigarKind::SoftClip), (150, CigarKind::Match)],
            sequence: vec![b'A'; 156],
            quality_scores: vec![b'I'; 156],
            nm: Some(0),
            ..SamRecord::default()
        };
        let mut neg_parser = CigarParser::new(&neg_ref, &region, &cfg_fast, false, 0, 0, 150);
        neg_parser.parse_cigar(&neg_start_rec).unwrap();
        assert_eq!(neg_parser.ref_coverage.get(&100), Some(&1));

        let zero_start_rec = SamRecord {
            name: b"r_zero_start".to_vec(),
            flags: 0,
            reference_name: Some("chr1".to_string()),
            alignment_start: None, // start = 0
            alignment_end: Some(Pos1(150)),
            mapping_quality: Some(60),
            cigar: vec![(150, CigarKind::Match)],
            sequence: vec![b'A'; 150],
            quality_scores: vec![b'I'; 150],
            nm: Some(0),
            ..SamRecord::default()
        };
        let mut zero_parser = CigarParser::new(&reference, &region, &cfg_fast, false, 0, 0, 150);
        zero_parser.parse_cigar(&zero_start_rec).unwrap();
        assert_eq!(zero_parser.ref_coverage.get(&100), Some(&1));

        // Exhausted query_seq (`60P` consumes all 60 query bytes before `60M` enters at `start = 70 < 99` -> `skip == 0`):
        // must break cleanly without hanging!
        let skip_zero_rec = SamRecord {
            name: b"r_skip_zero".to_vec(),
            flags: 0,
            reference_name: Some("chr1".to_string()),
            alignment_start: Some(Pos1(50)),
            alignment_end: Some(Pos1(109)),
            mapping_quality: Some(60),
            cigar: vec![(60, CigarKind::Pad), (60, CigarKind::Match)],
            sequence: vec![b'A'; 60],
            quality_scores: vec![b'I'; 60],
            nm: Some(0),
            ..SamRecord::default()
        };
        let mut skip_zero_parser =
            CigarParser::new(&reference, &region, &cfg_fast, false, 0, 0, 150);
        skip_zero_parser.parse_cigar(&skip_zero_rec).unwrap();

        // Whole Match block entirely pre-region (`20M30N80M` starting at 40: `20M` ends at 59 < 99):
        // skipping all 20 bases (`i == cigar_element_len`) must exit the `while` loop without consuming a 21st base!
        let mut splice_seq = vec![b'A'; 100];
        splice_seq[20 + (110 - 90)] = b'G'; // downstream SNV at 110
        let pre_splice_rec = SamRecord {
            name: b"r_pre_splice".to_vec(),
            flags: 0,
            reference_name: Some("chr1".to_string()),
            alignment_start: Some(Pos1(40)),
            alignment_end: Some(Pos1(169)),
            mapping_quality: Some(60),
            cigar: vec![
                (20, CigarKind::Match),
                (30, CigarKind::Skip),
                (80, CigarKind::Match),
            ],
            sequence: splice_seq,
            quality_scores: vec![b'I'; 100],
            nm: Some(1),
            ..SamRecord::default()
        };
        let mut sp_fast = CigarParser::new(&reference, &region, &cfg_fast, false, 0, 0, 150);
        sp_fast.parse_cigar(&pre_splice_rec).unwrap();
        let mut sp_unskipped =
            CigarParser::new(&reference, &region, &cfg_unskipped, false, 0, 0, 150);
        sp_unskipped.parse_cigar(&pre_splice_rec).unwrap();
        assert_eq!(sp_fast.splice_count, sp_unskipped.splice_count);
        assert!(sp_fast
            .non_insertion_variants
            .get(&110)
            .is_some_and(|vm| vm.map.contains_key("G")));

        // 3. Corrupt SamRecord containing literal ASCII '+' (0x2B) in sequence at Match:
        //    must still route to `insertion_variants` and `position_to_insertion_count` (`ch1 != b'+'` guard).
        let mut plus_seq = vec![b'A'; 40];
        plus_seq[10] = b'+'; // pos = 100 + 10 = 110
        let plus_rec = SamRecord {
            name: b"r_plus_ascii".to_vec(),
            flags: 0,
            reference_name: Some("chr1".to_string()),
            alignment_start: Some(Pos1(100)),
            alignment_end: Some(Pos1(139)),
            mapping_quality: Some(60),
            cigar: vec![(40, CigarKind::Match)],
            sequence: plus_seq,
            quality_scores: vec![b'I'; 40],
            nm: Some(1),
            ..SamRecord::default()
        };
        let mut plus_parser = CigarParser::new(&reference, &region, &cfg_fast, false, 0, 0, 150);
        plus_parser.parse_cigar(&plus_rec).unwrap();
        assert!(
            plus_parser
                .insertion_variants
                .get(&110)
                .and_then(|vm| vm.map.get("+"))
                .is_some_and(|hv| hv.cnt == 1),
            "literal '+' at Match must still route to insertion_variants"
        );
        assert_eq!(
            plus_parser
                .position_to_insertion_count
                .get(&110)
                .and_then(|m| m.get("+")),
            Some(&1)
        );
        assert!(plus_parser
            .non_insertion_variants
            .get(&110)
            .is_none_or(|vm| !vm.map.contains_key("+")));

        // 4. `get_mate_reference_name_str` parity with `crate::bam::get_mate_reference_name`.
        for (rname, mname) in [
            (None, None),
            (Some("chr1"), None),
            (None, Some("chr2")),
            (Some("chr1"), Some("chr1")),
            (Some("chr1"), Some("chr2")),
        ] {
            let r = SamRecord {
                reference_name: rname.map(str::to_string),
                mate_reference_name: mname.map(str::to_string),
                ..SamRecord::default()
            };
            assert_eq!(
                get_mate_reference_name_str(&r),
                crate::bam::get_mate_reference_name(&r)
            );
        }

        // 5. `prepare_sv_structures_for_analysis` deferred `end` / `(soft5, soft3)` and repeated `&str` `mchr` updates (`AR-13`).
        let mut sv_parser = CigarParser::new(&reference, &region, &cfg_fast, true, 0, 0, 150);
        for (start_p, flags, mchr) in [
            (105u32, 0x1u16, Some("chr2")),
            (110u32, 0x1u16, Some("chr2")),
            (115u32, 0x11u16, Some("chr2")),
            (120u32, 0u16, None),
        ] {
            let mut sv_seq = vec![b'C'; 5];
            sv_seq.extend_from_slice(&[b'A'; 30]);
            sv_seq.extend_from_slice(&[b'C'; 5]);
            let sv_rec = SamRecord {
                name: b"r_sv_fus".to_vec(),
                flags,
                reference_name: Some("chr1".to_string()),
                alignment_start: Some(Pos1(start_p)),
                alignment_end: Some(Pos1(start_p + 29)),
                mapping_quality: Some(60),
                cigar: vec![
                    (5, CigarKind::SoftClip),
                    (30, CigarKind::Match),
                    (5, CigarKind::SoftClip),
                ],
                sequence: sv_seq,
                quality_scores: vec![b'I'; 40],
                mate_reference_name: mchr.map(str::to_string),
                mate_alignment_start: Some(Pos1(500)),
                nm: Some(0),
                ..SamRecord::default()
            };
            sv_parser.parse_cigar(&sv_rec).unwrap();
        }
        assert_eq!(sv_parser.sv_structures.svffus["chr2"][0].variation.cnt, 2);
        assert_eq!(sv_parser.sv_structures.svfusfend["chr2"], 140);
        assert_eq!(
            sv_parser.sv_structures.svffus["chr2"][0].soft.get(&135),
            Some(&1)
        );
        assert_eq!(sv_parser.sv_structures.svrfus["chr2"][0].variation.cnt, 1);
        assert_eq!(
            sv_parser.sv_structures.svrfus["chr2"][0].soft.get(&115),
            Some(&1)
        );
        assert_eq!(sv_parser.sv_structures.svffus["*"][0].variation.cnt, 1);

        // 6. Post-region `[region_start - 10, region_end + 80]` (`90..=260` on `100..=180`) Match skip parity
        //    covering `indel_prox_start == u32::MAX`, trailing `Insertion`/`Deletion`/`SoftClip`,
        //    truncated `query_seq`, `-K` (`include_n`), and `-u` (`unique_mode_alignment_enabled`) (`AR-01`).
        let mut post_ref = Reference::new();
        let post_ref_seq = vec![b'A'; 350];
        post_ref
            .loaded_regions
            .push(crate::reference::LoadedRegion {
                chr: "chr1".to_string(),
                sequence_start: 1,
                sequence_end: 350,
            });
        post_ref.region_sequences.push(post_ref_seq.clone());
        post_ref
            .reference_sequences
            .insert("chr1".to_string(), post_ref_seq);

        let assert_post_region_parity = |rec: &SamRecord, base_cfg: &Config, label: &str| {
            let mut fast_cfg = base_cfg.clone();
            fast_cfg.include_n = false;
            let mut unskipped_cfg = base_cfg.clone();
            unskipped_cfg.include_n = true; // disables pre/post-region skip; caller supplies non-'N' seq

            let mut p_fast = CigarParser::new(&post_ref, &region, &fast_cfg, true, 0, 0, 200);
            p_fast.parse_cigar(rec).unwrap();
            let vd_f = p_fast.into_variation_data();

            let mut p_slow = CigarParser::new(&post_ref, &region, &unskipped_cfg, true, 0, 0, 200);
            p_slow.parse_cigar(rec).unwrap();
            let vd_s = p_slow.into_variation_data();

            assert_eq!(
                vd_f.ref_coverage, vd_s.ref_coverage,
                "{label}: ref_coverage"
            );
            assert_eq!(
                vd_f.position_to_insertion_count, vd_s.position_to_insertion_count,
                "{label}: ins_cnt"
            );
            assert_eq!(
                vd_f.position_to_deletion_count, vd_s.position_to_deletion_count,
                "{label}: del_cnt"
            );
            assert_eq!(
                vd_f.non_insertion_variants.len(),
                vd_s.non_insertion_variants.len(),
                "{label}: non_ins len"
            );
            for (pos, vm_f) in vd_f.non_insertion_variants.iter() {
                let vm_s = vd_s
                    .non_insertion_variants
                    .get(pos)
                    .unwrap_or_else(|| panic!("{label}: missing non_ins pos {pos}"));
                assert_eq!(
                    vm_f.map.keys().collect::<Vec<_>>(),
                    vm_s.map.keys().collect::<Vec<_>>(),
                    "{label}: keys at {pos}"
                );
                for (k, hv_f) in &vm_f.map {
                    let hv_s = &vm_s.map[k];
                    assert_eq!(hv_f.cnt, hv_s.cnt, "{label}: cnt at {pos}:{k}");
                    assert_eq!(hv_f.nm, hv_s.nm, "{label}: nm at {pos}:{k}");
                    assert_eq!(hv_f.pmean, hv_s.pmean, "{label}: pmean at {pos}:{k}");
                    assert_eq!(hv_f.qmean, hv_s.qmean, "{label}: qmean at {pos}:{k}");
                }
            }
            assert_eq!(
                vd_f.insertion_variants.len(),
                vd_s.insertion_variants.len(),
                "{label}: ins len"
            );
        };

        // (a) `indel_prox_start == u32::MAX` (`171M` spanning `90..=260`, plus `-k 0` `realign == 0` with trailing indel)
        let mut seq_171 = vec![b'A'; 171];
        seq_171[130 - 90] = b'C'; // in-region SNV at 130
        seq_171[180 - 90] = b'G'; // boundary SNV at region_end = 180
        seq_171[181 - 90] = b'T'; // first post-region base at 181 (must NOT enter region variants)
        seq_171[240 - 90] = b'C'; // deep post-region mismatch at 240
        let rec_171m = SamRecord {
            name: b"r_post_171m".to_vec(),
            flags: 0,
            reference_name: Some("chr1".to_string()),
            alignment_start: Some(Pos1(90)),
            alignment_end: Some(Pos1(260)),
            mapping_quality: Some(60),
            cigar: vec![(171, CigarKind::Match)],
            sequence: seq_171.clone(),
            quality_scores: vec![b'I'; 171],
            nm: Some(4),
            ..SamRecord::default()
        };
        assert_post_region_parity(&rec_171m, &cfg_fast, "post_171m_u32_max");

        let mut cfg_norealign = Config::default();
        cfg_norealign.realign = 0; // forces `indel_prox_start == u32::MAX` even before Insertion/Deletion
        let mut seq_171_ins = seq_171.clone();
        seq_171_ins.extend_from_slice(b"CCCC");
        seq_171_ins.extend_from_slice(&[b'A'; 10]);
        let rec_post_ins = SamRecord {
            name: b"r_post_ins".to_vec(),
            flags: 0,
            reference_name: Some("chr1".to_string()),
            alignment_start: Some(Pos1(90)),
            alignment_end: Some(Pos1(270)),
            mapping_quality: Some(60),
            cigar: vec![
                (171, CigarKind::Match),
                (4, CigarKind::Insertion),
                (10, CigarKind::Match),
            ],
            sequence: seq_171_ins,
            quality_scores: vec![b'I'; 185],
            nm: Some(8),
            ..SamRecord::default()
        };
        assert_post_region_parity(&rec_post_ins, &cfg_norealign, "post_ins_realign0_u32_max");
        // (b) Trailing `Insertion` with `realign == 1` (`indel_prox_start = 169 < 171`)
        assert_post_region_parity(&rec_post_ins, &cfg_fast, "post_ins_realign1");

        // (c) Trailing `Deletion` (`[(171, Match), (4, Deletion), (10, Match)]`) + trailing `SoftClip` (`[(171, Match), (15, SoftClip)]`)
        let mut seq_171_del = seq_171.clone();
        seq_171_del.extend_from_slice(&[b'A'; 10]);
        let rec_post_del = SamRecord {
            name: b"r_post_del".to_vec(),
            flags: 0,
            reference_name: Some("chr1".to_string()),
            alignment_start: Some(Pos1(90)),
            alignment_end: Some(Pos1(274)),
            mapping_quality: Some(60),
            cigar: vec![
                (171, CigarKind::Match),
                (4, CigarKind::Deletion),
                (10, CigarKind::Match),
            ],
            sequence: seq_171_del,
            quality_scores: vec![b'I'; 181],
            nm: Some(8),
            ..SamRecord::default()
        };
        assert_post_region_parity(&rec_post_del, &cfg_fast, "post_del_realign1");
        assert_post_region_parity(&rec_post_del, &cfg_norealign, "post_del_realign0");

        // Active post-region indel grafting at `i == indel_prox_start` (`i = 169`) + `find_offset` (`toffset = 2`):
        let mut seq_171_del_graft = seq_171.clone();
        seq_171_del_graft[169] = b'C'; // mismatch at `i == indel_prox_start` (`start = 259`) triggers `grafted = true`
        let mut tail_10m = [b'A'; 10];
        tail_10m[1] = b'G'; // mismatch at `vi = 1` (8 bp from 3' end) triggers `find_offset` `toffset == 2` -> `ref_coverage` at 265..=266
        seq_171_del_graft.extend_from_slice(&tail_10m);
        let rec_post_del_graft = SamRecord {
            name: b"r_post_del_graft".to_vec(),
            flags: 0,
            reference_name: Some("chr1".to_string()),
            alignment_start: Some(Pos1(90)),
            alignment_end: Some(Pos1(274)),
            mapping_quality: Some(60),
            cigar: vec![
                (171, CigarKind::Match),
                (4, CigarKind::Deletion),
                (10, CigarKind::Match),
            ],
            sequence: seq_171_del_graft,
            quality_scores: vec![b'I'; 181],
            nm: Some(10),
            ..SamRecord::default()
        };
        assert_post_region_parity(&rec_post_del_graft, &cfg_fast, "post_del_graft_find_offset");
        let mut p_graft_check = CigarParser::new(&post_ref, &region, &cfg_fast, true, 0, 0, 200);
        p_graft_check.parse_cigar(&rec_post_del_graft).unwrap();
        assert_eq!(
            p_graft_check.ref_coverage.get(&265),
            Some(&1),
            "grafted post-region deletion + find_offset must record ref_coverage at 265"
        );
        assert_eq!(
            p_graft_check.ref_coverage.get(&266),
            Some(&1),
            "grafted post-region deletion + find_offset must record ref_coverage at 266"
        );

        let mut seq_171_sc = seq_171.clone();
        seq_171_sc.extend_from_slice(&[b'T'; 15]);
        let rec_post_sc = SamRecord {
            name: b"r_post_sc".to_vec(),
            flags: 0x1,
            reference_name: Some("chr1".to_string()),
            alignment_start: Some(Pos1(90)),
            alignment_end: Some(Pos1(260)),
            mapping_quality: Some(60),
            cigar: vec![(171, CigarKind::Match), (15, CigarKind::SoftClip)],
            sequence: seq_171_sc,
            quality_scores: vec![b'I'; 186],
            mate_reference_name: Some("chr2".to_string()),
            mate_alignment_start: Some(Pos1(500)),
            nm: Some(4),
            ..SamRecord::default()
        };
        assert_post_region_parity(&rec_post_sc, &cfg_fast, "post_softclip");

        // (d) Truncated / mid-post-region exhausted `query_seq` (`20P171M` with 130-byte sequence:
        //     `20P` consumes 20 query bytes, leaving 110 bytes for `171M` so `query_seq` runs out at `start = 90 + 20 + 110 = 220 > 180`!)
        //     plus raw `query_len_u64 > sequence.len()` early-drop guard (`171M` with 120-byte sequence).
        let mut seq_pad_trunc = vec![b'A'; 130];
        seq_pad_trunc[20 + (140 - 110)] = b'G'; // in-region SNV at 140
        let rec_post_pad_trunc = SamRecord {
            name: b"r_post_pad_trunc".to_vec(),
            flags: 0,
            reference_name: Some("chr1".to_string()),
            alignment_start: Some(Pos1(90)),
            alignment_end: Some(Pos1(280)),
            mapping_quality: Some(60),
            cigar: vec![(20, CigarKind::Pad), (171, CigarKind::Match)],
            sequence: seq_pad_trunc,
            quality_scores: vec![b'I'; 130],
            nm: Some(1),
            ..SamRecord::default()
        };
        assert_post_region_parity(
            &rec_post_pad_trunc,
            &cfg_nocigarmod(&cfg_fast),
            "post_pad_trunc_mid_postregion",
        );

        let rec_raw_trunc = SamRecord {
            name: b"r_raw_trunc".to_vec(),
            flags: 0,
            reference_name: Some("chr1".to_string()),
            alignment_start: Some(Pos1(90)),
            alignment_end: Some(Pos1(260)),
            mapping_quality: Some(60),
            cigar: vec![(171, CigarKind::Match)],
            sequence: vec![b'A'; 120],
            quality_scores: vec![b'I'; 120],
            nm: Some(0),
            ..SamRecord::default()
        };
        assert_post_region_parity(&rec_raw_trunc, &cfg_fast, "post_raw_trunc_drop");

        // (e) `-K` (`include_n = true`): post-region `'N'` bases at `200` and `250` MUST still increment `ref_coverage`
        //     when `-K` is enabled, and MUST NOT increment `ref_coverage` when `-K` is disabled!
        let mut seq_with_post_n = seq_171.clone();
        seq_with_post_n[200 - 90] = b'N';
        seq_with_post_n[250 - 90] = b'n';
        let rec_post_n = SamRecord {
            name: b"r_post_n".to_vec(),
            flags: 0,
            reference_name: Some("chr1".to_string()),
            alignment_start: Some(Pos1(90)),
            alignment_end: Some(Pos1(260)),
            mapping_quality: Some(60),
            cigar: vec![(171, CigarKind::Match)],
            sequence: seq_with_post_n,
            quality_scores: vec![b'I'; 171],
            nm: Some(4),
            ..SamRecord::default()
        };
        let mut p_inc_n = CigarParser::new(&post_ref, &region, &cfg_unskipped, false, 0, 0, 200);
        p_inc_n.parse_cigar(&rec_post_n).unwrap();
        assert_eq!(p_inc_n.ref_coverage.get(&200), Some(&1));
        assert_eq!(p_inc_n.ref_coverage.get(&250), Some(&1));
        let mut p_no_n = CigarParser::new(&post_ref, &region, &cfg_fast, false, 0, 0, 200);
        p_no_n.parse_cigar(&rec_post_n).unwrap();
        assert!(!p_no_n.ref_coverage.contains_key(&200));
        assert!(!p_no_n.ref_coverage.contains_key(&250));

        // (f) `-u` (`unique_mode_alignment_enabled = true`) on reverse-strand paired read overlapping mate
        //     both inside region (`mate_start = 150`) and post-region (`mate_start = 200`).
        let mut cfg_u = Config::default();
        cfg_u.unique_mode_alignment_enabled = true;
        for mate_pos in [150u32, 200u32] {
            let rec_u = SamRecord {
                name: b"r_post_u".to_vec(),
                flags: 0x1 | 0x10,
                reference_name: Some("chr1".to_string()),
                alignment_start: Some(Pos1(90)),
                alignment_end: Some(Pos1(260)),
                mapping_quality: Some(60),
                cigar: vec![(171, CigarKind::Match)],
                sequence: seq_171.clone(),
                quality_scores: vec![b'I'; 171],
                mate_reference_name: Some("chr1".to_string()),
                mate_alignment_start: Some(Pos1(mate_pos)),
                nm: Some(4),
                ..SamRecord::default()
            };
            assert_post_region_parity(&rec_u, &cfg_u, &format!("post_u_mate_{mate_pos}"));
        }
    }

    /// Finding 15: Java accumulates `nm - nmoff` as a wrapping `int`
    /// (`CigarParser.java:1717`, `:1782`, `:1054`, `:1069`, `:1091`) and widens
    /// it to `double`, so a missing/zero NM with an MNV-consumed mismatch
    /// (`nmoff = 1`) contributes `-1`, and at the overflow extreme Java wraps
    /// (`i32::MIN - 1 == i32::MAX`) where `saturating_sub` would clamp at
    /// `i32::MIN`. (`i32::saturating_sub` does not clamp negatives at zero, so
    /// the ordinary `-1` case already matches Java; the wrap case is the real
    /// divergence.)
    #[test]
    fn nm_accumulates_signed_difference() {
        let mut reference = Reference::new();
        let ref_seq = vec![b'A'; 250];
        reference
            .loaded_regions
            .push(crate::reference::LoadedRegion {
                chr: "chr1".to_string(),
                sequence_start: 1,
                sequence_end: 250,
            });
        reference.region_sequences.push(ref_seq.clone());
        reference
            .reference_sequences
            .insert("chr1".to_string(), ref_seq);

        let region = Region {
            chr: "chr1".to_string(),
            start: Pos1(100),
            end: Pos1(180),
            gene: "TEST".to_string(),
            amplicon: None,
        };

        // Mismatch at 99..=100 starts before region_start and is consumed into the
        // boundary MNV (`nmoff = 1`); the downstream SNV at 120 observes `nm - nmoff`.
        let mut seq = vec![b'A'; 150];
        seq[99 - 50] = b'T';
        seq[100 - 50] = b'T';
        seq[120 - 50] = b'C';

        let rec = SamRecord {
            name: b"r_no_nm".to_vec(),
            flags: 0,
            reference_name: Some("chr1".to_string()),
            alignment_start: Some(Pos1(50)),
            alignment_end: Some(Pos1(199)),
            mapping_quality: Some(60),
            cigar: vec![(150, CigarKind::Match)],
            sequence: seq,
            quality_scores: vec![b'I'; 150],
            nm: None, // absent NM tag: Java's numberOfMismatches is 0
            ..SamRecord::default()
        };

        let cfg = Config::default();
        let run = |rec: &SamRecord| -> f64 {
            let mut parser = CigarParser::new(&reference, &region, &cfg, false, 0, 0, 150);
            parser.parse_cigar(rec).unwrap();
            parser
                .into_variation_data()
                .non_insertion_variants
                .get(&120)
                .and_then(|vm| vm.map.get("C"))
                .expect("expected C SNV at 120")
                .nm
        };

        // 1. Absent NM tag: Java's numberOfMismatches is 0, so 0 - 1 = -1.
        assert_eq!(run(&rec), -1.0, "Java accumulates nm - nmoff = 0 - 1 = -1");

        // 2. Overflow extreme: Java `int` subtraction wraps i32::MIN - 1 to
        //    i32::MAX; `saturating_sub` would clamp at i32::MIN instead.
        let mut wrap_rec = rec;
        wrap_rec.nm = Some(i32::MIN);
        assert_eq!(
            run(&wrap_rec),
            f64::from(i32::MAX),
            "Java int subtraction wraps; it does not saturate"
        );
    }

    fn cfg_nocigarmod(base: &Config) -> Config {
        let mut c = base.clone();
        c.realign = 0;
        c
    }

    #[test]
    fn compat_off_live_duprate_uses_u64_counts_with_half_even_rounding_and_preserves_legacy() {
        let reference = Reference::new();
        let region = Region {
            chr: "chr1".to_string(),
            start: Pos1(1),
            end: Pos1(100),
            gene: "T".to_string(),
            amplicon: None,
        };

        // 1. Default COMPAT_VARDICTJAVA_1_8_3 ignores set_live_read_counts (stays 0.0 when total_reads == 0)
        let mut cfg_legacy = Config::default();
        cfg_legacy.dedup = true;
        let mut p_legacy = CigarParser::new(&reference, &region, &cfg_legacy, false, 0, 0, 100);
        p_legacy.set_live_read_counts(3_000_000_000, 375_000_000);
        assert_eq!(p_legacy.into_variation_data().duprate, 0.0);

        // 2. COMPAT_OFF + dedup = true with u64 counts > i32::MAX computes exact 0.125
        let mut cfg_off = Config::default();
        cfg_off.compat = crate::config::COMPAT_OFF;
        cfg_off.dedup = true;
        let mut p_wgs = CigarParser::new(&reference, &region, &cfg_off, false, 0, 0, 100);
        p_wgs.set_live_read_counts(3_000_000_000, 375_000_000);
        assert_eq!(p_wgs.into_variation_data().duprate, 0.125);

        // 3. Half-even 3dp banker's rounding midpoints:
        //    125 / 2000 = 0.0625 -> 0.062 (even), 375 / 2000 = 0.1875 -> 0.188 (even)
        let mut p_even_down = CigarParser::new(&reference, &region, &cfg_off, false, 0, 0, 100);
        p_even_down.set_live_read_counts(2_000, 125);
        assert_eq!(p_even_down.into_variation_data().duprate, 0.062);

        let mut p_even_up = CigarParser::new(&reference, &region, &cfg_off, false, 0, 0, 100);
        p_even_up.set_live_read_counts(2_000, 375);
        assert_eq!(p_even_up.into_variation_data().duprate, 0.188);

        // 4. COMPAT_OFF with dedup = false or live_total == 0 yields 0.0; unset live_read_counts falls back
        let mut cfg_off_nodedup = cfg_off.clone();
        cfg_off_nodedup.dedup = false;
        let mut p_nodedup =
            CigarParser::new(&reference, &region, &cfg_off_nodedup, false, 0, 0, 100);
        p_nodedup.set_live_read_counts(2_000, 500);
        assert_eq!(p_nodedup.into_variation_data().duprate, 0.0);

        let mut p_zero = CigarParser::new(&reference, &region, &cfg_off, false, 0, 0, 100);
        p_zero.set_live_read_counts(0, 0);
        assert_eq!(p_zero.into_variation_data().duprate, 0.0);

        let p_unset = CigarParser::new(&reference, &region, &cfg_off, false, 1_000, 250, 100);
        assert_eq!(p_unset.into_variation_data().duprate, 0.25);

        // 5. COMPAT_OFF svflag = true uses live_read_counts for discordant ratio threshold
        let mut p_sv_high_disc = CigarParser::new(&reference, &region, &cfg_off, true, 0, 0, 100);
        p_sv_high_disc.discordant_count = 60;
        p_sv_high_disc.set_live_read_counts(100, 10); // (60+1)/(90+1) = 61/91 > 0.5 -> 0.0
        assert_eq!(p_sv_high_disc.into_variation_data().duprate, 0.0);

        let mut p_sv_low_disc = CigarParser::new(&reference, &region, &cfg_off, true, 0, 0, 100);
        p_sv_low_disc.discordant_count = 10;
        p_sv_low_disc.set_live_read_counts(100, 10); // (10+1)/(90+1) = 11/91 <= 0.5 -> 1.0
        assert_eq!(p_sv_low_disc.into_variation_data().duprate, 1.0);
    }

    #[test]
    fn eqx_slice_helpers_coalesce_and_length_compat() {
        // 1. Fast-path: no =/X and no adjacent (Match, Match) leaves Vec untouched
        let mut empty: Vec<(u32, CigarKind)> = Vec::new();
        coalesce_eqx_into_match(&mut empty);
        assert!(empty.is_empty());

        let mut classic = vec![
            (10, CigarKind::SoftClip),
            (50, CigarKind::Match),
            (2, CigarKind::Insertion),
            (3, CigarKind::Deletion),
            (48, CigarKind::Match),
            (5, CigarKind::HardClip),
        ];
        let expected_classic = classic.clone();
        let ptr_before = classic.as_ptr();
        let cap_before = classic.capacity();
        coalesce_eqx_into_match(&mut classic);
        assert_eq!(classic, expected_classic);
        assert_eq!(classic.as_ptr(), ptr_before);
        assert_eq!(classic.capacity(), cap_before);

        // 2. Single SequenceMatch / SequenceMismatch rewrites to Match
        let mut single_eq = vec![(100, CigarKind::SequenceMatch)];
        coalesce_eqx_into_match(&mut single_eq);
        assert_eq!(single_eq, vec![(100, CigarKind::Match)]);

        let mut single_x = vec![(4, CigarKind::SequenceMismatch)];
        coalesce_eqx_into_match(&mut single_x);
        assert_eq!(single_x, vec![(4, CigarKind::Match)]);

        // 3. Adjacent (Match, Match) without =/X still coalesces
        let mut adj_m = vec![
            (5, CigarKind::SoftClip),
            (20, CigarKind::Match),
            (30, CigarKind::Match),
            (5, CigarKind::SoftClip),
        ];
        coalesce_eqx_into_match(&mut adj_m);
        assert_eq!(
            adj_m,
            vec![
                (5, CigarKind::SoftClip),
                (50, CigarKind::Match),
                (5, CigarKind::SoftClip),
            ]
        );

        // 4. Contiguous M/=/X runs coalesce in-place with zero heap reallocation; non-match ops stay verbatim
        let mut mixed = vec![
            (5, CigarKind::HardClip),
            (10, CigarKind::SoftClip),
            (20, CigarKind::SequenceMatch),
            (1, CigarKind::SequenceMismatch),
            (29, CigarKind::SequenceMatch),
            (2, CigarKind::Insertion),
            (3, CigarKind::Insertion),
            (4, CigarKind::Deletion),
            (15, CigarKind::Match),
            (4, CigarKind::SequenceMismatch),
            (6, CigarKind::SequenceMatch),
            (100, CigarKind::Skip),
            (2, CigarKind::Pad),
            (8, CigarKind::SequenceMatch),
            (7, CigarKind::SoftClip),
        ];
        let mixed_ptr = mixed.as_ptr();
        let mixed_cap = mixed.capacity();
        coalesce_eqx_into_match(&mut mixed);
        assert_eq!(mixed.as_ptr(), mixed_ptr);
        assert_eq!(mixed.capacity(), mixed_cap);
        assert_eq!(
            mixed,
            vec![
                (5, CigarKind::HardClip),
                (10, CigarKind::SoftClip),
                (50, CigarKind::Match),
                (2, CigarKind::Insertion),
                (3, CigarKind::Insertion),
                (4, CigarKind::Deletion),
                (25, CigarKind::Match),
                (100, CigarKind::Skip),
                (2, CigarKind::Pad),
                (8, CigarKind::Match),
                (7, CigarKind::SoftClip),
            ]
        );

        // 5. u32::saturating_add overflow safety in coalesce_eqx_into_match
        let mut saturating = vec![
            (u32::MAX - 5, CigarKind::SequenceMatch),
            (10, CigarKind::SequenceMismatch),
            (20, CigarKind::Match),
        ];
        coalesce_eqx_into_match(&mut saturating);
        assert_eq!(saturating, vec![(u32::MAX, CigarKind::Match)]);

        // 6. get_soft_clipped_length_compat & get_match_insertion_length_compat across all 9 CigarKind variants
        let all_ops = [
            (4, CigarKind::HardClip),
            (10, CigarKind::SoftClip),
            (30, CigarKind::Match),
            (20, CigarKind::SequenceMatch),
            (3, CigarKind::SequenceMismatch),
            (5, CigarKind::Insertion),
            (7, CigarKind::Deletion),
            (50, CigarKind::Skip),
            (2, CigarKind::Pad),
        ];
        assert_eq!(get_soft_clipped_length(&all_ops), 45);
        assert_eq!(get_soft_clipped_length_compat(&all_ops, false), 45);
        assert_eq!(get_soft_clipped_length_compat(&all_ops, true), 68);

        assert_eq!(get_match_insertion_length(&all_ops), 35);
        assert_eq!(get_match_insertion_length_compat(&all_ops, false), 35);
        assert_eq!(get_match_insertion_length_compat(&all_ops, true), 58);

        let sat_ops = [
            (u32::MAX - 3, CigarKind::SequenceMatch),
            (10, CigarKind::Insertion),
            (5, CigarKind::SoftClip),
        ];
        assert_eq!(get_soft_clipped_length_compat(&sat_ops, false), 15);
        assert_eq!(get_soft_clipped_length_compat(&sat_ops, true), u32::MAX);
        assert_eq!(get_match_insertion_length_compat(&sat_ops, false), 10);
        assert_eq!(get_match_insertion_length_compat(&sat_ops, true), u32::MAX);
    }

    #[test]
    fn compat_off_eqx_matches_classic_m_across_pileup_amp_sv_and_live_duprate() {
        use crate::types::Pos1;

        let mut ref_seq = vec![b'A'; 300];
        for (idx, b) in ref_seq.iter_mut().enumerate() {
            *b = match idx % 4 {
                0 => b'A',
                1 => b'C',
                2 => b'G',
                _ => b'T',
            };
        }
        let mut reference = Reference::new();
        reference
            .loaded_regions
            .push(crate::reference::LoadedRegion {
                chr: "chr1".to_string(),
                sequence_start: 1,
                sequence_end: 300,
            });
        reference.region_sequences.push(ref_seq.clone());
        reference
            .reference_sequences
            .insert("chr1".to_string(), ref_seq.clone());
        reference.seed.index_sequence(&ref_seq, 1, 300, 300);

        let region = Region {
            chr: "chr1".to_string(),
            start: Pos1(1),
            end: Pos1(150),
            gene: "TP53".to_string(),
            amplicon: None,
        };

        // Build twin read pairs: SNV (`75=1X74=`), MNP (`75=2X73=`), indel+mismatch (`74=1X3D72=`),
        // and SV discordant soft-clipped read (`15S135=`).
        let mut seq_snv = ref_seq[0..150].to_vec();
        seq_snv[75] = if seq_snv[75] == b'A' { b'G' } else { b'A' };

        let mut seq_mnp = ref_seq[0..150].to_vec();
        seq_mnp[75] = if seq_mnp[75] == b'A' { b'G' } else { b'A' };
        seq_mnp[76] = if seq_mnp[76] == b'A' { b'G' } else { b'A' };

        let mut seq_indel = Vec::with_capacity(147);
        seq_indel.extend_from_slice(&ref_seq[0..75]);
        seq_indel[74] = if seq_indel[74] == b'A' { b'G' } else { b'A' };
        seq_indel.extend_from_slice(&ref_seq[78..150]);

        let mut seq_sv = vec![b'T'; 15];
        seq_sv.extend_from_slice(&ref_seq[0..135]);

        let make_rec = |name: &[u8],
                        cigar: Vec<(u32, CigarKind)>,
                        seq: Vec<u8>,
                        end_pos: u32,
                        nm: i32,
                        flags: u16,
                        mate_chr: &str,
                        mate_pos: u32,
                        tlen: i32| SamRecord {
            name: name.to_vec(),
            flags,
            reference_name: Some("chr1".to_string()),
            alignment_start: Some(Pos1(1)),
            alignment_end: Some(Pos1(end_pos)),
            mapping_quality: Some(60),
            cigar,
            quality_scores: vec![b'I'; seq.len()],
            sequence: seq,
            nm: Some(nm),
            mate_reference_name: Some(mate_chr.to_string()),
            mate_alignment_start: Some(Pos1(mate_pos)),
            template_length: tlen,
            ..SamRecord::default()
        };

        let m_records = vec![
            make_rec(
                b"snv",
                vec![(150, CigarKind::Match)],
                seq_snv.clone(),
                150,
                1,
                0x1 | 0x2 | 0x20,
                "chr1",
                1,
                150,
            ),
            make_rec(
                b"mnp",
                vec![(150, CigarKind::Match)],
                seq_mnp.clone(),
                150,
                2,
                0x1 | 0x2 | 0x20,
                "chr1",
                1,
                150,
            ),
            make_rec(
                b"indel",
                vec![
                    (75, CigarKind::Match),
                    (3, CigarKind::Deletion),
                    (72, CigarKind::Match),
                ],
                seq_indel.clone(),
                150,
                4,
                0x1 | 0x2 | 0x20,
                "chr1",
                1,
                150,
            ),
            make_rec(
                b"sv_del",
                vec![(15, CigarKind::SoftClip), (135, CigarKind::Match)],
                seq_sv.clone(),
                135,
                0,
                0x1 | 0x20,
                "chr1",
                500,
                600,
            ),
            make_rec(
                b"sv_fus",
                vec![(135, CigarKind::Match), (15, CigarKind::SoftClip)],
                seq_sv.clone(),
                135,
                0,
                0x1 | 0x20,
                "chr2",
                500,
                0,
            ),
        ];

        let eqx_records = vec![
            make_rec(
                b"snv",
                vec![
                    (75, CigarKind::SequenceMatch),
                    (1, CigarKind::SequenceMismatch),
                    (74, CigarKind::SequenceMatch),
                ],
                seq_snv,
                150,
                1,
                0x1 | 0x2 | 0x20,
                "chr1",
                1,
                150,
            ),
            make_rec(
                b"mnp",
                vec![
                    (75, CigarKind::SequenceMatch),
                    (2, CigarKind::SequenceMismatch),
                    (73, CigarKind::SequenceMatch),
                ],
                seq_mnp,
                150,
                2,
                0x1 | 0x2 | 0x20,
                "chr1",
                1,
                150,
            ),
            make_rec(
                b"indel",
                vec![
                    (74, CigarKind::SequenceMatch),
                    (1, CigarKind::SequenceMismatch),
                    (3, CigarKind::Deletion),
                    (72, CigarKind::SequenceMatch),
                ],
                seq_indel,
                150,
                4,
                0x1 | 0x2 | 0x20,
                "chr1",
                1,
                150,
            ),
            make_rec(
                b"sv_del",
                vec![(15, CigarKind::SoftClip), (135, CigarKind::SequenceMatch)],
                seq_sv.clone(),
                135,
                0,
                0x1 | 0x20,
                "chr1",
                500,
                600,
            ),
            make_rec(
                b"sv_fus",
                vec![(135, CigarKind::SequenceMatch), (15, CigarKind::SoftClip)],
                seq_sv,
                135,
                0,
                0x1 | 0x20,
                "chr2",
                500,
                0,
            ),
        ];

        let cfg_off = Config {
            compat: crate::config::COMPAT_OFF,
            minmatch: 50,
            ..Config::default()
        };
        let mut p_m = CigarParser::new(&reference, &region, &cfg_off, false, 0, 0, 0);
        let mut p_eqx = CigarParser::new(&reference, &region, &cfg_off, false, 0, 0, 0);
        for rec in &m_records {
            p_m.parse_cigar(rec).unwrap();
        }
        for rec in &eqx_records {
            p_eqx.parse_cigar(rec).unwrap();
        }
        let vd_m = p_m.into_variation_data();
        let vd_eqx = p_eqx.into_variation_data();

        assert_eq!(vd_eqx.max_read_length, vd_m.max_read_length);
        assert_eq!(vd_eqx.ref_coverage, vd_m.ref_coverage);
        assert_eq!(
            vd_eqx.non_insertion_variants.len(),
            vd_m.non_insertion_variants.len()
        );
        for (pos, map_m) in vd_m.non_insertion_variants.iter() {
            let map_eqx = vd_eqx
                .non_insertion_variants
                .get(pos)
                .unwrap_or_else(|| panic!("missing variant position {pos} in eqx pileup"));
            assert_eq!(
                map_eqx.map.keys().collect::<Vec<_>>(),
                map_m.map.keys().collect::<Vec<_>>()
            );
            for (allele, var_m) in &map_m.map {
                let var_eqx = &map_eqx.map[allele];
                assert_eq!(var_eqx.cnt, var_m.cnt, "cnt mismatch at {pos} {allele}");
                assert_eq!(
                    var_eqx.pmean, var_m.pmean,
                    "pmean mismatch at {pos} {allele}"
                );
                assert_eq!(
                    var_eqx.qmean, var_m.qmean,
                    "qmean mismatch at {pos} {allele}"
                );
            }
        }
        assert_eq!(vd_eqx.sv_structures.svdelfend, vd_m.sv_structures.svdelfend);
        assert_eq!(
            vd_eqx.sv_structures.svfusfend.get("chr2"),
            vd_m.sv_structures.svfusfend.get("chr2")
        );

        // Amplicon mode (`-a "10:0.95"`) single-end `150=` read (`tlen = 0`)
        let amp_snv_m = make_rec(
            b"amp_m",
            vec![(150, CigarKind::Match)],
            m_records[0].sequence.clone(),
            150,
            1,
            0,
            "*",
            0,
            0,
        );
        let amp_snv_eqx = make_rec(
            b"amp_eqx",
            eqx_records[0].cigar.clone(),
            eqx_records[0].sequence.clone(),
            150,
            1,
            0,
            "*",
            0,
            0,
        );
        let cfg_amp_default = Config {
            amplicon: Some("10:0.95".to_string()),
            ..Config::default()
        };
        let mut p_amp_def = CigarParser::new(&reference, &region, &cfg_amp_default, false, 0, 0, 0);
        p_amp_def.parse_cigar(&amp_snv_eqx).unwrap();
        assert!(
            p_amp_def
                .into_variation_data()
                .non_insertion_variants
                .is_empty(),
            "default amplicon mode drops 150= single-end read due to read_length == 0"
        );

        let cfg_amp_off = Config {
            amplicon: Some("10:0.95".to_string()),
            compat: crate::config::COMPAT_OFF,
            ..Config::default()
        };
        let mut p_amp_m = CigarParser::new(&reference, &region, &cfg_amp_off, false, 0, 0, 0);
        let mut p_amp_eqx = CigarParser::new(&reference, &region, &cfg_amp_off, false, 0, 0, 0);
        p_amp_m.parse_cigar(&amp_snv_m).unwrap();
        p_amp_eqx.parse_cigar(&amp_snv_eqx).unwrap();
        assert_eq!(
            p_amp_eqx.into_variation_data().non_insertion_variants.len(),
            p_amp_m.into_variation_data().non_insertion_variants.len()
        );

        // `live_duprate` exact binary tie `1 / 2_000 == 5e-4 -> 0.001` under COMPAT_OFF
        let cfg_dup_off = Config {
            dedup: true,
            compat: crate::config::COMPAT_OFF,
            ..Config::default()
        };
        let mut p_dup_off = CigarParser::new(&reference, &region, &cfg_dup_off, false, 0, 0, 100);
        p_dup_off.set_live_read_counts(2_000, 1);
        assert_eq!(p_dup_off.into_variation_data().duprate, 0.001);
    }

    #[test]
    fn test_single_primer_amplicon_filtering_5p_3p_both_softclip_and_mate_tlen() {
        use crate::regions::AmpliconInfo;

        let mk_rec = |pos: u32,
                      cigar: Vec<(u32, CigarKind)>,
                      mate_chr: Option<&str>,
                      mate_pos: Option<u32>,
                      tlen: i32|
         -> SamRecord {
            let qlen: usize = cigar
                .iter()
                .filter(|(_, k)| {
                    matches!(
                        k,
                        CigarKind::Match
                            | CigarKind::Insertion
                            | CigarKind::SoftClip
                            | CigarKind::SequenceMatch
                            | CigarKind::SequenceMismatch
                    )
                })
                .map(|&(n, _)| n as usize)
                .sum();
            let rlen = crate::bam::get_aligned_length_md_compat(&cigar, true);
            SamRecord {
                name: b"r_spe".to_vec(),
                flags: 0x2,
                reference_name: Some("chr1".to_string()),
                alignment_start: Some(Pos1(pos)),
                alignment_end: Some(Pos1(pos.saturating_add((rlen.max(1) - 1) as u32))),
                mapping_quality: Some(60),
                cigar,
                mate_reference_name: mate_chr.map(str::to_string),
                mate_alignment_start: mate_pos.map(Pos1),
                template_length: tlen,
                sequence: vec![b'A'; qlen.max(1)],
                quality_scores: vec![b'I'; qlen.max(1)],
                nm: Some(0),
                ..SamRecord::default()
            }
        };

        // 1. 5'-primed SPE amplicon: primer at 100..119, insert 120..200 (`insert_end == region_end`)
        let reg_5p = Region {
            chr: "chr1".to_string(),
            start: Pos1(100),
            end: Pos1(200),
            gene: "SPE_5P".to_string(),
            amplicon: Some(AmpliconInfo {
                insert_start: Pos1(120),
                insert_end: Pos1(200),
            }),
        };

        // 1a. Forward GSP R1 at 100 with paired sheared R2 extending to 279 (`tlen = 180`, >5% and >10bp past 200):
        //     rejected by standard `-a 10:0.95`, retained by `-sp`.
        let r1_long_pair = mk_rec(
            100,
            vec![(100, CigarKind::Match)],
            Some("chr1"),
            Some(180),
            180,
        );
        assert!(parse_cigar_with_amp_case(
            &r1_long_pair.cigar,
            &r1_long_pair,
            true,
            &reg_5p,
            10,
            0.95,
            false,
        ));
        assert!(!parse_cigar_with_amp_case_ext(
            &r1_long_pair.cigar,
            &r1_long_pair,
            true,
            &reg_5p,
            10,
            0.95,
            false,
            true,
        ));

        // 1b. Single-end SPE short sheared fragment (100..=159, 60M < 95% of 101bp): retained under `-sp`.
        let se_short = mk_rec(100, vec![(60, CigarKind::Match)], None, None, 0);
        assert!(!parse_cigar_with_amp_case_ext(
            &se_short.cigar,
            &se_short,
            false,
            &reg_5p,
            10,
            0.95,
            false,
            true,
        ));

        // 1c. Mate-anchored R2 (160..=229) carrying a 3' universal-linker soft-clip (`70M15S`)
        //     with mate R1 anchored at 5' primer (`mate_pos = 100, tlen = -130`):
        //     rejected by standard `-a 10:0.95` (overlap 40/69 = 0.58 <= 0.95), retained by `-sp`!
        let r2_linker_sc = mk_rec(
            160,
            vec![(70, CigarKind::Match), (15, CigarKind::SoftClip)],
            Some("chr1"),
            Some(100),
            -130,
        );
        assert!(parse_cigar_with_amp_case(
            &r2_linker_sc.cigar,
            &r2_linker_sc,
            true,
            &reg_5p,
            10,
            0.95,
            false,
        ));
        assert!(!parse_cigar_with_amp_case_ext(
            &r2_linker_sc.cigar,
            &r2_linker_sc,
            true,
            &reg_5p,
            10,
            0.95,
            false,
            true,
        ));

        // 1d. Un-anchored mate R1 (`mate_pos = 135`, |135 - 100| = 35 > 10) is rejected under `-sp`.
        let r2_unanchored_mate = mk_rec(
            160,
            vec![(41, CigarKind::Match), (10, CigarKind::SoftClip)],
            Some("chr1"),
            Some(135),
            -66,
        );
        assert!(parse_cigar_with_amp_case_ext(
            &r2_unanchored_mate.cigar,
            &r2_unanchored_mate,
            true,
            &reg_5p,
            10,
            0.95,
            false,
            true,
        ));

        // 1e. R2 completely outside `[region.start, region.end]` (`210..=279`) is skipped even if mate R1 is at 100.
        let r2_non_overlapping = mk_rec(
            210,
            vec![(70, CigarKind::Match)],
            Some("chr1"),
            Some(100),
            -180,
        );
        assert!(parse_cigar_with_amp_case_ext(
            &r2_non_overlapping.cigar,
            &r2_non_overlapping,
            true,
            &reg_5p,
            10,
            0.95,
            false,
            true,
        ));

        // 2. 3'-primed SPE amplicon: insert 100..180, primer 181..200 (`insert_start == region_start`)
        let reg_3p = Region {
            chr: "chr1".to_string(),
            start: Pos1(100),
            end: Pos1(200),
            gene: "SPE_3P".to_string(),
            amplicon: Some(AmpliconInfo {
                insert_start: Pos1(100),
                insert_end: Pos1(180),
            }),
        };
        // Sheared 5' forward R1 with 5' soft-clip (`12S80M`) starting at 60 (`< 100`), mate R2 ending at 200 (`tlen = 141`):
        let r1_sheared_5p = mk_rec(
            60,
            vec![(12, CigarKind::SoftClip), (80, CigarKind::Match)],
            Some("chr1"),
            Some(121),
            141,
        );
        assert!(parse_cigar_with_amp_case(
            &r1_sheared_5p.cigar,
            &r1_sheared_5p,
            true,
            &reg_3p,
            10,
            0.95,
            false,
        ));
        assert!(!parse_cigar_with_amp_case_ext(
            &r1_sheared_5p.cigar,
            &r1_sheared_5p,
            true,
            &reg_3p,
            10,
            0.95,
            false,
            true,
        ));
        // Un-anchored 3' end (`segend = 170`, |170 - 200| = 30 > 10) is rejected on 3'-primed SPE:
        let unanchored_3p = mk_rec(100, vec![(71, CigarKind::Match)], None, None, 0);
        assert!(parse_cigar_with_amp_case_ext(
            &unanchored_3p.cigar,
            &unanchored_3p,
            false,
            &reg_3p,
            10,
            0.95,
            false,
            true,
        ));

        // 3. Both-ends-primed / `insert == region`: accepts reads anchored at EITHER end (`&&` rejection), rejects internal-only.
        let reg_both = Region {
            chr: "chr1".to_string(),
            start: Pos1(100),
            end: Pos1(200),
            gene: "BOTH".to_string(),
            amplicon: Some(AmpliconInfo {
                insert_start: Pos1(115),
                insert_end: Pos1(185),
            }),
        };
        let only_5p = mk_rec(102, vec![(50, CigarKind::Match)], None, None, 0);
        let only_3p = mk_rec(150, vec![(50, CigarKind::Match)], None, None, 0);
        let neither = mk_rec(125, vec![(40, CigarKind::Match)], None, None, 0);
        assert!(!parse_cigar_with_amp_case_ext(
            &only_5p.cigar,
            &only_5p,
            false,
            &reg_both,
            10,
            0.95,
            false,
            true,
        ));
        assert!(!parse_cigar_with_amp_case_ext(
            &only_3p.cigar,
            &only_3p,
            false,
            &reg_both,
            10,
            0.95,
            false,
            true,
        ));
        assert!(parse_cigar_with_amp_case_ext(
            &neither.cigar,
            &neither,
            false,
            &reg_both,
            10,
            0.95,
            false,
            true,
        ));

        // 4. End-to-end `pileup` retains SNV on mate-anchored soft-clipped SPE R2 iff `amplicon_single_primer` is true.
        let mut reference = Reference::new();
        let ref_seq = vec![b'A'; 320];
        reference
            .reference_sequences
            .insert("chr1".to_string(), ref_seq.clone());
        reference.seed.index_sequence(&ref_seq, 1, 320, 320);
        let mut snv_seq = vec![b'A'; 85];
        snv_seq[15] = b'G'; // pos 160 + 15 = 175 inside insert [120, 200]
        let mut r2_snv = r2_linker_sc;
        r2_snv.sequence = snv_seq;
        r2_snv.nm = Some(1);

        let cfg_off = Config {
            amplicon: Some("10:0.95".to_string()),
            amplicon_single_primer: false,
            ..Config::default()
        };
        let vd_off = pileup(
            &[r2_snv.clone()],
            &reference,
            &reg_5p,
            &cfg_off,
            false,
            1,
            0,
            0,
        )
        .unwrap();
        assert!(vd_off.non_insertion_variants.get(&175).is_none());

        let cfg_sp = Config {
            amplicon: Some("10:0.95".to_string()),
            amplicon_single_primer: true,
            ..Config::default()
        };
        let vd_sp = pileup(&[r2_snv], &reference, &reg_5p, &cfg_sp, false, 1, 0, 0).unwrap();
        assert!(
            vd_sp
                .non_insertion_variants
                .get(&175)
                .and_then(|m| m.map.get("G"))
                .is_some_and(|v| v.cnt == 1),
            "pileup with amplicon_single_primer=true must retain mate-anchored soft-clipped R2 SNV"
        );
    }

    /// Finding 16: `CigarParser.java:1362` writes the final amplicon overlap check
    /// as `abs((ts1 - te1) / (double)(segend - segstart)) <= overlapFraction`, which
    /// keeps a read when the ratio is NaN (`NaN <= f` is false). The soft-clip
    /// branches (`:1334`, `:1342`) keep Java's `!(ratio > f)`, which filters on NaN.
    ///
    /// Real-data provenance: `scratch/g4/v120/hifi/HG008-N.hifi.v06_sv_chr20.bam`,
    /// QNAME `m84039_240114_032308_s2/262232/ccs` at `chr20:40896888` (CIGAR below is
    /// verbatim). `getAlignedLength` counts only M/D, so the single `1D` gives
    /// `read_length == 1` and `segstart == segend`; inside the region `ts1 == te1`,
    /// so the Java ratio is `0/0 = NaN`. `scratch/g4/hg008` itself has no eligible
    /// read (shortest M/D aligned length there is 19).
    #[test]
    fn single_base_alignment_is_not_filtered_by_nan_fraction() {
        let rec = SamRecord {
            name: b"m84039_240114_032308_s2/262232/ccs".to_vec(),
            flags: 0,
            reference_name: Some("chr20".to_string()),
            alignment_start: Some(Pos1(40896888)),
            alignment_end: Some(Pos1(40896888)),
            mapping_quality: Some(60),
            cigar: vec![
                (21, CigarKind::SequenceMatch),
                (1, CigarKind::Deletion),
                (6203, CigarKind::SequenceMatch),
                (1, CigarKind::Insertion),
                (4841, CigarKind::SequenceMatch),
            ],
            nm: Some(0),
            ..SamRecord::default()
        };
        let region = Region {
            chr: "chr20".to_string(),
            start: Pos1(40896883),
            end: Pos1(40896893),
            gene: "NAN".to_string(),
            amplicon: None,
        };
        assert!(
            !parse_cigar_with_amp_case_ext(
                &rec.cigar, &rec, false, &region, 10, 0.95, false, false
            ),
            "NaN overlap ratio must be kept (Java `<=`), not filtered by `not_gt`"
        );
    }

    #[test]
    fn compat_off_outer_hp_strip_3prime_sclip_interior_pad_and_sv_sclip_reset() {
        use crate::types::Pos1;

        let mut ref_seq = Vec::with_capacity(400);
        let cycle = b"ACGTTGCA";
        for i in 0..400 {
            ref_seq.push(cycle[i % cycle.len()]);
        }
        let non_matching_base = |ref_b: u8| -> u8 {
            if ref_b == b'A' {
                b'C'
            } else {
                b'A'
            }
        };

        let mut reference = Reference::new();
        reference
            .loaded_regions
            .push(crate::reference::LoadedRegion {
                chr: "chr1".to_string(),
                sequence_start: 1,
                sequence_end: 400,
            });
        reference.region_sequences.push(ref_seq.clone());
        reference
            .reference_sequences
            .insert("chr1".to_string(), ref_seq.clone());
        reference.seed.index_sequence(&ref_seq, 1, 400, 400);

        let region = Region {
            chr: "chr1".to_string(),
            start: Pos1(1),
            end: Pos1(300),
            gene: "TP53".to_string(),
            amplicon: None,
        };

        let cfg_default = Config::default();
        let cfg_off = Config {
            compat: crate::config::COMPAT_OFF,
            ..Config::default()
        };

        // 1. AstraZeneca-NGS/VarDictJava#341: 3' soft-clip assembly on `90M3D15M3I20H`
        //    under both `realign = 1` and `-k 0` (`realign = 0`).
        let mut q_108 = Vec::with_capacity(108);
        q_108.extend_from_slice(&ref_seq[9..99]); // 90M at 10..=99
        q_108.extend_from_slice(&ref_seq[102..117]); // 15M at 103..=117 (after 3D at 100..=102)
        for i in 0..3 {
            q_108.push(non_matching_base(ref_seq[117 + i])); // 3I -> 3S at 118
        }
        let rec_341 = SamRecord {
            name: b"r_341_3p_sclip".to_vec(),
            flags: 0,
            reference_name: Some("chr1".to_string()),
            alignment_start: Some(Pos1(10)),
            alignment_end: Some(Pos1(117)),
            mapping_quality: Some(60),
            cigar: crate::cigar::parse_cigar("90M3D15M3I20H").unwrap(),
            sequence: q_108,
            quality_scores: vec![b'I'; 108],
            nm: Some(6),
            ..SamRecord::default()
        };

        let vd_def_341 = pileup(
            std::slice::from_ref(&rec_341),
            &reference,
            &region,
            &cfg_default,
            false,
            1,
            0,
            150,
        )
        .unwrap();
        assert!(
            vd_def_341.soft_clips_3_end.is_empty(),
            "default mode leaves 20H at tail, masking 3' soft-clip assembly"
        );
        assert!(
            vd_def_341
                .position_to_deletion_count
                .get(&100)
                .is_none_or(|m| !m.contains_key("-3")),
            "default mode merges 3D15M3I into 18D18I instead of preserving -3"
        );

        let vd_off_341 = pileup(
            std::slice::from_ref(&rec_341),
            &reference,
            &region,
            &cfg_off,
            false,
            1,
            0,
            150,
        )
        .unwrap();
        assert_eq!(
            vd_off_341
                .position_to_deletion_count
                .get(&100)
                .and_then(|m| m.get("-3")),
            Some(&1),
            "COMPAT_OFF must preserve -3 deletion at 100 on 90M3D15M3I20H"
        );
        assert_eq!(
            vd_off_341
                .soft_clips_3_end
                .get(&118)
                .map(|sc| sc.variation.cnt),
            Some(1),
            "COMPAT_OFF must assemble 3' soft-clip at 118 on 90M3D15M3I20H"
        );

        let mut cfg_off_k0 = cfg_off.clone();
        cfg_off_k0.realign = 0;
        let vd_off_k0 = pileup(
            &[rec_341],
            &reference,
            &region,
            &cfg_off_k0,
            false,
            1,
            0,
            150,
        )
        .unwrap();
        assert_eq!(
            vd_off_k0
                .soft_clips_3_end
                .get(&118)
                .map(|sc| sc.variation.cnt),
            Some(1),
            "COMPAT_OFF with -k 0 must trim outer 20H on cigar_elements so 3I becomes 3' SoftClip"
        );

        // Also check `modify_single_match_in_place` (`10H150=20H`) and `modify_pure_sm_in_place`
        // (`10H15S135M20H`) plus pure `H`/`P` (`5H3P20H`) under `COMPAT_OFF`.
        let mut q_sm = Vec::with_capacity(150);
        for i in 0..15 {
            q_sm.push(non_matching_base(ref_seq[35 + i]));
        }
        q_sm.extend_from_slice(&ref_seq[50..185]);
        let rec_sm_hp = SamRecord {
            name: b"r_pure_sm_hp".to_vec(),
            flags: 0,
            reference_name: Some("chr1".to_string()),
            alignment_start: Some(Pos1(51)),
            alignment_end: Some(Pos1(185)),
            mapping_quality: Some(60),
            cigar: crate::cigar::parse_cigar("10H15S135M20H").unwrap(),
            sequence: q_sm,
            quality_scores: vec![b'I'; 150],
            nm: Some(0),
            ..SamRecord::default()
        };
        let vd_def_sm = pileup(
            std::slice::from_ref(&rec_sm_hp),
            &reference,
            &region,
            &cfg_default,
            false,
            1,
            0,
            150,
        )
        .unwrap();
        assert!(vd_def_sm.soft_clips_5_end.is_empty());
        let vd_off_sm = pileup(
            &[rec_sm_hp],
            &reference,
            &region,
            &cfg_off,
            false,
            1,
            0,
            150,
        )
        .unwrap();
        assert_eq!(
            vd_off_sm
                .soft_clips_5_end
                .get(&51)
                .map(|sc| sc.variation.cnt),
            Some(1),
            "COMPAT_OFF must trim 10H/20H before modify_pure_sm_in_place and assemble 5' soft-clip"
        );

        let mut q_eqx_snv = ref_seq[9..159].to_vec();
        let snv_alt = non_matching_base(q_eqx_snv[40]);
        q_eqx_snv[40] = snv_alt;
        let rec_eqx_hp = SamRecord {
            name: b"r_eqx_hp".to_vec(),
            flags: 0,
            reference_name: Some("chr1".to_string()),
            alignment_start: Some(Pos1(10)),
            alignment_end: Some(Pos1(159)),
            mapping_quality: Some(60),
            cigar: crate::cigar::parse_cigar("10H40=1X109=20H").unwrap(),
            sequence: q_eqx_snv,
            quality_scores: vec![b'I'; 150],
            nm: Some(1),
            ..SamRecord::default()
        };
        let vd_eqx_hp = pileup(
            &[rec_eqx_hp],
            &reference,
            &region,
            &cfg_off,
            false,
            1,
            0,
            150,
        )
        .unwrap();
        let snv_key = std::str::from_utf8(std::slice::from_ref(&snv_alt)).unwrap();
        assert_eq!(
            vd_eqx_hp
                .non_insertion_variants
                .get(&50)
                .and_then(|m| m.map.get(snv_key))
                .map(|v| v.cnt),
            Some(1)
        );

        let rec_pure_hp = SamRecord {
            name: b"r_pure_hp".to_vec(),
            flags: 0,
            reference_name: Some("chr1".to_string()),
            alignment_start: Some(Pos1(50)),
            alignment_end: Some(Pos1(50)),
            mapping_quality: Some(60),
            cigar: crate::cigar::parse_cigar("5H3P20H").unwrap(),
            sequence: Vec::new(),
            quality_scores: Vec::new(),
            nm: Some(0),
            ..SamRecord::default()
        };
        let vd_pure_hp = pileup(
            &[rec_pure_hp],
            &reference,
            &region,
            &cfg_off,
            false,
            1,
            0,
            150,
        )
        .unwrap();
        assert!(vd_pure_hp.ref_coverage.is_empty());

        let mut zero_hp_elems = vec![
            (5, CigarKind::HardClip),
            (0, CigarKind::HardClip),
            (90, CigarKind::Match),
            (0, CigarKind::Pad),
            (10, CigarKind::HardClip),
        ];
        strip_outer_positive_hard_clips_and_pads(&mut zero_hp_elems);
        assert_eq!(
            zero_hp_elems,
            vec![
                (0, CigarKind::HardClip),
                (90, CigarKind::Match),
                (0, CigarKind::Pad),
            ],
            "non-positive H/P elements must remain untouched so CigarModifier rejects them"
        );
        let cfg_zero_hp = Config {
            compat: crate::config::COMPAT_OFF,
            ..Config::default()
        };
        let rec_zero_hp = SamRecord {
            name: b"r_zero_hp".to_vec(),
            flags: 0,
            reference_name: Some("chr1".to_string()),
            alignment_start: Some(Pos1(10)),
            alignment_end: Some(Pos1(99)),
            mapping_quality: Some(60),
            cigar: vec![(0, CigarKind::HardClip), (90, CigarKind::Match)],
            sequence: ref_seq[9..99].to_vec(),
            quality_scores: vec![b'I'; 90],
            nm: Some(0),
            ..SamRecord::default()
        };
        let vd_zero_hp = pileup(
            &[rec_zero_hp],
            &reference,
            &region,
            &cfg_zero_hp,
            false,
            1,
            0,
            150,
        )
        .unwrap();
        assert!(vd_zero_hp.ref_coverage.is_empty());
        assert_eq!(
            cfg_zero_hp
                .exception_counter
                .load(std::sync::atomic::Ordering::Relaxed),
            1
        );

        // 2. Interior `CigarKind::Pad` (`50M5P2I48M` at Pos1(100)):
        //    SAMv1 §1.4.6 Table 1 specifies `P` consumes neither query nor reference.
        let mut q_pad = Vec::with_capacity(100);
        q_pad.extend_from_slice(&ref_seq[99..149]); // 50M at 100..=149
        let ins_b = non_matching_base(ref_seq[149]);
        q_pad.extend_from_slice(&[ins_b, ins_b]); // 2I anchored at 149
        q_pad.extend_from_slice(&ref_seq[149..197]); // 48M at 150..=197
        let rec_int_pad = SamRecord {
            name: b"r_interior_pad".to_vec(),
            flags: 0,
            reference_name: Some("chr1".to_string()),
            alignment_start: Some(Pos1(100)),
            alignment_end: Some(Pos1(197)),
            mapping_quality: Some(60),
            cigar: crate::cigar::parse_cigar("50M5P2I48M").unwrap(),
            sequence: q_pad,
            quality_scores: vec![b'I'; 100],
            nm: Some(2),
            ..SamRecord::default()
        };

        let vd_def_pad = pileup(
            std::slice::from_ref(&rec_int_pad),
            &reference,
            &region,
            &cfg_default,
            false,
            1,
            0,
            150,
        )
        .unwrap();
        let ins_key = format!("+{}{}", ins_b as char, ins_b as char);
        assert!(
            vd_def_pad
                .insertion_variants
                .get(&149)
                .is_none_or(|m| !m.map.contains_key(&ins_key)),
            "default mode treats 5P as Match, consuming query/reference and shifting 2I away from 149"
        );

        let vd_off_pad = pileup(
            &[rec_int_pad],
            &reference,
            &region,
            &cfg_off,
            false,
            1,
            0,
            150,
        )
        .unwrap();
        assert_eq!(
            vd_off_pad
                .insertion_variants
                .get(&149)
                .and_then(|m| m.map.get(&ins_key))
                .map(|v| v.cnt),
            Some(1),
            "COMPAT_OFF must treat interior 5P as non-consuming and anchor +2I at 149"
        );
        assert_eq!(vd_off_pad.ref_coverage.get(&197), Some(&1));
        assert!(!vd_off_pad.ref_coverage.contains_key(&198));

        // 3. AstraZeneca-NGS/VarDictJava#316: `sclip` `reset_counts_compat` across SV cluster sites
        //    (`svfdel`, `svrdel`, `svfdup`, `svrdup`, `svfinv3`, `svfinv5`, `svrinv3`, `svrinv5`,
        //    `svffus`, `svrfus`) and dirty `Sclip` accumulator clearing.
        let mut dirty_sclip = Sclip::new();
        dirty_sclip
            .variation
            .add_cnt(false, 25, 37.0, 60, 1.0, 22.5);
        dirty_sclip.variation.extracnt = 2;
        dirty_sclip
            .variation
            .reset_counts_compat(cfg_default.compat.reconcile_strand_and_hq_sums);
        assert_eq!(dirty_sclip.variation.cnt, 0);
        assert_eq!(dirty_sclip.variation.fwd, 1);
        dirty_sclip
            .variation
            .reset_counts_compat(cfg_off.compat.reconcile_strand_and_hq_sums);
        assert_eq!(dirty_sclip.variation.cnt, 0);
        assert_eq!(dirty_sclip.variation.fwd, 0);
        assert_eq!(dirty_sclip.variation.rev, 0);
        assert_eq!(dirty_sclip.variation.hicnt, 0);
        assert_eq!(dirty_sclip.variation.locnt, 0);
        assert_eq!(dirty_sclip.variation.extracnt, 0);
        assert_eq!(dirty_sclip.variation.pmean, 0.0);
        assert_eq!(dirty_sclip.variation.qmean, 0.0);
        assert_eq!(dirty_sclip.variation.mqmean, 0.0);
        assert_eq!(dirty_sclip.variation.nm, 0.0);

        let mk_sv_rec = |start_p: u32, flags: u16, mchr: &str, mpos: u32, tlen: i32| -> SamRecord {
            SamRecord {
                name: b"r_sv_cluster".to_vec(),
                flags,
                reference_name: Some("chr1".to_string()),
                alignment_start: Some(Pos1(start_p)),
                alignment_end: Some(Pos1(start_p + 49)),
                mapping_quality: Some(60),
                cigar: vec![(50, CigarKind::Match)],
                sequence: ref_seq[(start_p as usize - 1)..(start_p as usize + 49)].to_vec(),
                quality_scores: vec![b'I'; 50],
                mate_reference_name: Some(mchr.to_string()),
                mate_alignment_start: Some(Pos1(mpos)),
                template_length: tlen,
                nm: Some(0),
                ..SamRecord::default()
            }
        };
        let sv_recs = [
            mk_sv_rec(20, 0x1 | 0x20, "chr1", 250, 280), // svfdel (F1R2, mlen > 0)
            mk_sv_rec(250, 0x1 | 0x10, "chr1", 20, -280), // svrdel (R1F2, mlen < 0)
            mk_sv_rec(180, 0x1 | 0x20, "chr1", 20, -210), // svfdup (F1R2, mlen < 0)
            mk_sv_rec(20, 0x1 | 0x10, "chr1", 180, 210), // svrdup (R1F2, mlen > 0)
            mk_sv_rec(220, 0x1, "chr1", 20, -250),       // svfinv3 (F1F2, mlen < -3*max_rl)
            mk_sv_rec(20, 0x1, "chr1", 220, 250),        // svfinv5 (F1F2, mlen > 3*max_rl)
            mk_sv_rec(220, 0x1 | 0x10 | 0x20, "chr1", 20, -250), // svrinv3 (R1R2, mlen < -3*max_rl)
            mk_sv_rec(20, 0x1 | 0x10 | 0x20, "chr1", 220, 250), // svrinv5 (R1R2, mlen > 3*max_rl)
            mk_sv_rec(30, 0x1, "chr2", 500, 0),          // svffus
            mk_sv_rec(35, 0x1 | 0x10, "chr2", 500, 0),   // svrfus
        ];
        let mut cfg_sv = cfg_off.clone();
        cfg_sv.sv_read_len = 100;
        cfg_sv.sv_flanking = 0;
        let mut sv_p = CigarParser::new(&reference, &region, &cfg_sv, true, 0, 0, 50);
        for rec in &sv_recs {
            sv_p.parse_cigar(rec).unwrap();
        }
        for (name, clusters) in [
            ("svfdel", sv_p.sv_structures.svfdel.as_slice()),
            ("svrdel", sv_p.sv_structures.svrdel.as_slice()),
            ("svfdup", sv_p.sv_structures.svfdup.as_slice()),
            ("svrdup", sv_p.sv_structures.svrdup.as_slice()),
            ("svfinv3", sv_p.sv_structures.svfinv3.as_slice()),
            ("svfinv5", sv_p.sv_structures.svfinv5.as_slice()),
            ("svrinv3", sv_p.sv_structures.svrinv3.as_slice()),
            ("svrinv5", sv_p.sv_structures.svrinv5.as_slice()),
            ("svffus", sv_p.sv_structures.svffus["chr2"].as_slice()),
            ("svrfus", sv_p.sv_structures.svrfus["chr2"].as_slice()),
        ] {
            assert_eq!(clusters.len(), 1, "expected 1 cluster in {name}");
            let v = &clusters[0].variation;
            assert_eq!(v.cnt, 1, "{name}: cnt");
            assert_eq!(v.fwd + v.rev, 1, "{name}: fwd + rev");
            assert_eq!(v.hicnt + v.locnt, 1, "{name}: hicnt + locnt");
        }
    }

    fn build_non_repetitive_ref(len: usize) -> (Reference, Vec<u8>) {
        let mut ref_seq = Vec::with_capacity(len);
        let mut state: u32 = 0x9E37_79B9;
        let bases = *b"ACGT";
        for _ in 0..len {
            state ^= state << 13;
            state ^= state >> 17;
            state ^= state << 5;
            ref_seq.push(bases[(state & 3) as usize]);
        }
        // Pin pos 139..=145 (0-based 138..=144) to known non-homopolymer bases "CAGTCGA"
        // with pos 140 (idx 139) == 'A', pos 141 (idx 140) == 'G', pos 142 (idx 141) == 'T'.
        if len >= 146 {
            ref_seq[138..145].copy_from_slice(b"CAGTCGA");
        }
        let mut reference = Reference::new();
        reference
            .loaded_regions
            .push(crate::reference::LoadedRegion {
                chr: "chr1".to_string(),
                sequence_start: 1,
                sequence_end: len as u32,
            });
        reference.region_sequences.push(ref_seq.clone());
        reference
            .reference_sequences
            .insert("chr1".to_string(), ref_seq.clone());
        reference
            .seed
            .index_sequence(&ref_seq, 1, len as u32, len as u32);
        (reference, ref_seq)
    }

    #[test]
    fn mate_overlap_both_strands_snv_and_ref_rescue_is_arrival_order_commutative() {
        let (reference, ref_seq) = build_non_repetitive_ref(320);
        assert_eq!(ref_seq[139], b'A'); // Pos1(140) == 'A'
        let region = Region {
            chr: "chr1".to_string(),
            start: Pos1(100),
            end: Pos1(200),
            gene: "NRAS".to_string(),
            amplicon: None,
        };

        let mk_fr_snv_pair =
            |idx: usize, r1_start: u32, r2_start: u32, r1_b: u8, r2_b: u8, q: u8| {
                let len = 81usize;
                let mut seq1 =
                    ref_seq[(r1_start as usize - 1)..(r1_start as usize - 1 + len)].to_vec();
                let mut seq2 =
                    ref_seq[(r2_start as usize - 1)..(r2_start as usize - 1 + len)].to_vec();
                let off1 = (140 - r1_start) as usize;
                let off2 = (140 - r2_start) as usize;
                seq1[off1] = r1_b;
                seq2[off2] = r2_b;
                let nm1 = i32::from(r1_b != b'A');
                let nm2 = i32::from(r2_b != b'A');
                let tlen = (r2_start as i32 + len as i32 - r1_start as i32).max(1);
                let r1 = SamRecord {
                    name: format!("pair_{idx}").into_bytes(),
                    flags: 0x1 | 0x2 | 0x20 | 0x40, // paired, proper, mate_rev, R1 (forward +)
                    reference_name: Some("chr1".to_string()),
                    alignment_start: Some(Pos1(r1_start)),
                    alignment_end: Some(Pos1(r1_start + len as u32 - 1)),
                    mapping_quality: Some(60),
                    cigar: vec![(len as u32, CigarKind::Match)],
                    sequence: seq1,
                    quality_scores: vec![q + 33; len],
                    mate_reference_name: Some("chr1".to_string()),
                    mate_alignment_start: Some(Pos1(r2_start)),
                    template_length: tlen,
                    nm: Some(nm1),
                    ..SamRecord::default()
                };
                let r2 = SamRecord {
                    name: format!("pair_{idx}").into_bytes(),
                    flags: 0x1 | 0x2 | 0x10 | 0x80, // paired, proper, read_rev, R2 (reverse -)
                    reference_name: Some("chr1".to_string()),
                    alignment_start: Some(Pos1(r2_start)),
                    alignment_end: Some(Pos1(r2_start + len as u32 - 1)),
                    mapping_quality: Some(60),
                    cigar: vec![(len as u32, CigarKind::Match)],
                    sequence: seq2,
                    quality_scores: vec![q + 33; len],
                    mate_reference_name: Some("chr1".to_string()),
                    mate_alignment_start: Some(Pos1(r1_start)),
                    template_length: -tlen,
                    nm: Some(nm2),
                    ..SamRecord::default()
                };
                (r1, r2)
            };

        // 1a. Coordinate-sorted 14 agreed FR pairs (10 ALT='G', 4 REF='A'): R1+ 100..180, R2- 110..190
        let mut r1s_14 = Vec::new();
        let mut r2s_14 = Vec::new();
        for idx in 0..14 {
            let b = if idx < 10 { b'G' } else { b'A' };
            let (r1, r2) = mk_fr_snv_pair(idx, 100, 110, b, b, 35);
            r1s_14.push(r1);
            r2s_14.push(r2);
        }
        let mut coord_sorted_14 = r1s_14;
        coord_sorted_14.extend(r2s_14);

        let mut cfg_def = Config::default();
        cfg_def.unique_mode_alignment_enabled = true;
        let mut cfg_rebal = cfg_def.clone();
        cfg_rebal.compat.mate_overlap_both_strands = true;

        let vd_def_14 = pileup(
            &coord_sorted_14,
            &reference,
            &region,
            &cfg_def,
            false,
            28,
            0,
            81,
        )
        .unwrap();
        let g_def_14 = &vd_def_14.non_insertion_variants.get(&140).unwrap().map["G"];
        let a_def_14 = &vd_def_14.non_insertion_variants.get(&140).unwrap().map["A"];
        assert_eq!(vd_def_14.ref_coverage.get(&140), Some(&14));
        assert_eq!((g_def_14.cnt, g_def_14.fwd, g_def_14.rev), (10, 0, 10));
        assert_eq!((a_def_14.cnt, a_def_14.fwd, a_def_14.rev), (4, 0, 4));
        assert_eq!(g_def_14.overlap_agreed_pairs, 0);

        let vd_rebal_14 = pileup(
            &coord_sorted_14,
            &reference,
            &region,
            &cfg_rebal,
            false,
            28,
            0,
            81,
        )
        .unwrap();
        let g_rebal_14 = &vd_rebal_14.non_insertion_variants.get(&140).unwrap().map["G"];
        let a_rebal_14 = &vd_rebal_14.non_insertion_variants.get(&140).unwrap().map["A"];
        assert_eq!(vd_rebal_14.ref_coverage.get(&140), Some(&14));
        assert_eq!((g_rebal_14.cnt, g_rebal_14.fwd, g_rebal_14.rev), (10, 5, 5));
        assert_eq!(g_rebal_14.fwd + g_rebal_14.rev, g_rebal_14.cnt);
        assert_eq!(g_rebal_14.overlap_agreed_pairs, 10);
        assert_eq!((a_rebal_14.cnt, a_rebal_14.fwd, a_rebal_14.rev), (4, 2, 2));
        assert_eq!(a_rebal_14.overlap_agreed_pairs, 4);
        assert_eq!(g_rebal_14.hicnt, g_def_14.hicnt);
        assert_eq!(g_rebal_14.locnt, g_def_14.locnt);
        assert_eq!(g_rebal_14.qmean, g_def_14.qmean);
        assert_eq!(g_rebal_14.pmean, g_def_14.pmean);
        assert_eq!(g_rebal_14.mqmean, g_def_14.mqmean);
        assert_eq!(g_rebal_14.nm, g_def_14.nm);
        assert_eq!(
            crate::tovars::strand_bias(g_rebal_14.fwd, g_rebal_14.rev, 2),
            2
        );
        assert_eq!(
            crate::tovars::strand_bias(a_rebal_14.fwd, a_rebal_14.rev, 2),
            2
        );

        // 1b. High-depth >12 ALT reads (14 ALT='G' + 6 REF='A' = 20 pairs) proving strand_bias 1 -> 2
        //     across all 3 coordinate-sorted arrival orders (all R1+ first, interleaved R1+/R2-, and R2- before R1+ at pos 100).
        let mut order_r1_first = Vec::new();
        let mut r2_tail = Vec::new();
        let mut order_interleaved = Vec::new();
        let mut order_r2_first = Vec::new();
        for idx in 0..20 {
            let b = if idx < 14 { b'G' } else { b'A' };
            let (r1, r2) = mk_fr_snv_pair(idx, 100, 110, b, b, 35);
            order_r1_first.push(r1);
            r2_tail.push(r2);

            let s1 = 100 + (idx as u32);
            let s2 = s1 + 1;
            let (ir1, ir2) = mk_fr_snv_pair(idx, s1, s2, b, b, 35);
            order_interleaved.push(ir1);
            order_interleaved.push(ir2);

            let (zr1, zr2) = mk_fr_snv_pair(idx, 100, 100, b, b, 35);
            order_r2_first.push(zr2);
            order_r2_first.push(zr1);
        }
        order_r1_first.extend(r2_tail);

        let vd_def_20 = pileup(
            &order_r1_first,
            &reference,
            &region,
            &cfg_def,
            false,
            40,
            0,
            81,
        )
        .unwrap();
        let g_def_20 = &vd_def_20.non_insertion_variants.get(&140).unwrap().map["G"];
        assert_eq!((g_def_20.cnt, g_def_20.fwd, g_def_20.rev), (14, 0, 14));
        assert_eq!(
            crate::tovars::strand_bias(g_def_20.fwd, g_def_20.rev, 2),
            1,
            "default -u on 14 overlapping FR pairs must trigger single-strand bias == 1"
        );

        for (label, recs) in [
            ("r1_first", &order_r1_first),
            ("interleaved", &order_interleaved),
            ("r2_first_same_pos", &order_r2_first),
        ] {
            let vd = pileup(recs, &reference, &region, &cfg_rebal, false, 40, 0, 81).unwrap();
            assert_eq!(vd.ref_coverage.get(&140), Some(&20), "{label}: DP");
            let g = &vd.non_insertion_variants.get(&140).unwrap().map["G"];
            let a = &vd.non_insertion_variants.get(&140).unwrap().map["A"];
            assert_eq!((g.cnt, g.fwd, g.rev), (14, 7, 7), "{label}: G counts");
            assert_eq!(g.overlap_agreed_pairs, 14, "{label}: G agreed");
            assert_eq!(
                crate::tovars::strand_bias(g.fwd, g.rev, 2),
                2,
                "{label}: G strand_bias"
            );
            assert_eq!((a.cnt, a.fwd, a.rev), (6, 3, 3), "{label}: A counts");
            assert_eq!(a.overlap_agreed_pairs, 6, "{label}: A agreed");
        }
    }

    #[test]
    fn mate_overlap_both_strands_discordant_and_low_qual_pairs_do_not_rebalance() {
        let (reference, ref_seq) = build_non_repetitive_ref(320);
        let region = Region {
            chr: "chr1".to_string(),
            start: Pos1(100),
            end: Pos1(200),
            gene: "KRAS".to_string(),
            amplicon: None,
        };
        let mut cfg_rebal = Config::default();
        cfg_rebal.unique_mode_alignment_enabled = true;
        cfg_rebal.compat.mate_overlap_both_strands = true;

        let mk_pair = |idx: usize, r1_start: u32, r2_start: u32, b1: u8, q1: u8, b2: u8, q2: u8| {
            let len = 81usize;
            let mut seq1 = ref_seq[(r1_start as usize - 1)..(r1_start as usize - 1 + len)].to_vec();
            let mut seq2 = ref_seq[(r2_start as usize - 1)..(r2_start as usize - 1 + len)].to_vec();
            seq1[(140 - r1_start) as usize] = b1;
            seq2[(140 - r2_start) as usize] = b2;
            let mut qv1 = vec![35 + 33; len];
            let mut qv2 = vec![35 + 33; len];
            qv1[(140 - r1_start) as usize] = q1 + 33;
            qv2[(140 - r2_start) as usize] = q2 + 33;
            let r1 = SamRecord {
                name: format!("disc_{idx}").into_bytes(),
                flags: 0x1 | 0x2 | 0x20 | 0x40,
                reference_name: Some("chr1".to_string()),
                alignment_start: Some(Pos1(r1_start)),
                alignment_end: Some(Pos1(r1_start + len as u32 - 1)),
                mapping_quality: Some(60),
                cigar: vec![(len as u32, CigarKind::Match)],
                sequence: seq1,
                quality_scores: qv1,
                mate_reference_name: Some("chr1".to_string()),
                mate_alignment_start: Some(Pos1(r2_start)),
                template_length: 91,
                nm: Some(i32::from(b1 != b'A')),
                ..SamRecord::default()
            };
            let r2 = SamRecord {
                name: format!("disc_{idx}").into_bytes(),
                flags: 0x1 | 0x2 | 0x10 | 0x80,
                reference_name: Some("chr1".to_string()),
                alignment_start: Some(Pos1(r2_start)),
                alignment_end: Some(Pos1(r2_start + len as u32 - 1)),
                mapping_quality: Some(60),
                cigar: vec![(len as u32, CigarKind::Match)],
                sequence: seq2,
                quality_scores: qv2,
                mate_reference_name: Some("chr1".to_string()),
                mate_alignment_start: Some(Pos1(r1_start)),
                template_length: -91,
                nm: Some(i32::from(b2 != b'A')),
                ..SamRecord::default()
            };
            (r1, r2)
        };

        // Case A: Single-strand artifact on counted R2- (`R1+ = 'A' Q35`, `R2- = 'G' Q35` on 14 pairs + 6 A/A pairs)
        // 'G' MUST remain single-strand (`VD = 14, fwd = 0, rev = 14, overlap_agreed_pairs = 0`, `strand_bias == 1`).
        let mut r1_a = Vec::new();
        let mut r2_a = Vec::new();
        for idx in 0..20 {
            let b2 = if idx < 14 { b'G' } else { b'A' };
            let (r1, r2) = mk_pair(idx, 100, 110, b'A', 35, b2, 35);
            r1_a.push(r1);
            r2_a.push(r2);
        }
        r1_a.extend(r2_a);
        let vd_a = pileup(&r1_a, &reference, &region, &cfg_rebal, false, 40, 0, 81).unwrap();
        let g_a = &vd_a.non_insertion_variants.get(&140).unwrap().map["G"];
        let ref_a = &vd_a.non_insertion_variants.get(&140).unwrap().map["A"];
        assert_eq!((g_a.cnt, g_a.fwd, g_a.rev), (14, 0, 14));
        assert_eq!(g_a.overlap_agreed_pairs, 0);
        assert_eq!(crate::tovars::strand_bias(g_a.fwd, g_a.rev, 2), 1);
        assert_eq!((ref_a.cnt, ref_a.fwd, ref_a.rev), (6, 3, 3));
        assert_eq!(ref_a.overlap_agreed_pairs, 6);

        // Case B: Single-strand artifact on skipped R1+ (`R1+ = 'G' Q35`, `R2- = 'A' Q35` on 4 overlap pairs + 10 A/A overlap pairs)
        // 'G' must NOT even be inserted into `non_insertion_variants` (`None`), and 'A' agrees on only 10 pairs (`fwd = 5, rev = 9`).
        let mut r1_b = Vec::new();
        let mut r2_b = Vec::new();
        for idx in 0..14 {
            let b1 = if idx < 4 { b'G' } else { b'A' };
            let (r1, r2) = mk_pair(idx, 100, 110, b1, 35, b'A', 35);
            r1_b.push(r1);
            r2_b.push(r2);
        }
        r1_b.extend(r2_b);
        let vd_b = pileup(&r1_b, &reference, &region, &cfg_rebal, false, 28, 0, 81).unwrap();
        assert!(
            !vd_b
                .non_insertion_variants
                .get(&140)
                .unwrap()
                .map
                .contains_key("G"),
            "skipped discordant R1+ allele must never create a Variation entry"
        );
        let ref_b = &vd_b.non_insertion_variants.get(&140).unwrap().map["A"];
        assert_eq!((ref_b.cnt, ref_b.fwd, ref_b.rev), (14, 5, 9));
        assert_eq!(ref_b.overlap_agreed_pairs, 10);

        // Case C: Non-overlapping R1+ artifact (`R1+` at 100..180 with `mate_start = 185` > 140) has 4 'G' reads,
        // plus 10 overlapping A/A pairs: 'G' MUST stay `VD = 4, fwd = 4, rev = 0, overlap_agreed_pairs = 0`.
        let mut recs_c = Vec::new();
        for idx in 0..4 {
            let (mut r1_no_ov, _) = mk_pair(idx, 100, 110, b'G', 35, b'A', 35);
            r1_no_ov.mate_alignment_start = Some(Pos1(185));
            recs_c.push(r1_no_ov);
        }
        let mut r2_c = Vec::new();
        for idx in 4..14 {
            let (r1, r2) = mk_pair(idx, 100, 110, b'A', 35, b'A', 35);
            recs_c.push(r1);
            r2_c.push(r2);
        }
        recs_c.extend(r2_c);
        let vd_c = pileup(&recs_c, &reference, &region, &cfg_rebal, false, 24, 0, 81).unwrap();
        let g_c = &vd_c.non_insertion_variants.get(&140).unwrap().map["G"];
        assert_eq!((g_c.cnt, g_c.fwd, g_c.rev), (4, 4, 0));
        assert_eq!(g_c.overlap_agreed_pairs, 0);

        // Case D: Low-quality Q5 base on EITHER skipped R1+ (`Q5`/`Q35`) OR counted R2- (`Q35`/`Q5`)
        // must NOT validate strand support (`overlap_agreed_pairs == 0, fwd = 0, rev = 4`).
        let mut r1_lowq = Vec::new();
        let mut r2_lowq = Vec::new();
        let mut r1_lowq_rev = Vec::new();
        let mut r2_lowq_rev = Vec::new();
        for idx in 0..4 {
            let (r1, r2) = mk_pair(idx, 100, 110, b'G', 5, b'G', 35);
            r1_lowq.push(r1);
            r2_lowq.push(r2);
            let (sr1, sr2) = mk_pair(idx + 10, 100, 110, b'G', 35, b'G', 5);
            r1_lowq_rev.push(sr1);
            r2_lowq_rev.push(sr2);
        }
        r1_lowq.extend(r2_lowq);
        let vd_lowq = pileup(&r1_lowq, &reference, &region, &cfg_rebal, false, 8, 0, 81).unwrap();
        let g_lowq = &vd_lowq.non_insertion_variants.get(&140).unwrap().map["G"];
        assert_eq!((g_lowq.cnt, g_lowq.fwd, g_lowq.rev), (4, 0, 4));
        assert_eq!(g_lowq.overlap_agreed_pairs, 0);

        r1_lowq_rev.extend(r2_lowq_rev);
        let vd_lowq_rev = pileup(
            &r1_lowq_rev,
            &reference,
            &region,
            &cfg_rebal,
            false,
            8,
            0,
            81,
        )
        .unwrap();
        let g_lowq_rev = &vd_lowq_rev.non_insertion_variants.get(&140).unwrap().map["G"];
        assert_eq!((g_lowq_rev.cnt, g_lowq_rev.fwd, g_lowq_rev.rev), (4, 0, 4));
        assert_eq!(g_lowq_rev.overlap_agreed_pairs, 0);

        // Case E (Critical #1): Cross-pair discordant artifacts (`2` pairs `F+='G'/R-='A'` +
        // `2` `F+='G'` pairs whose `R-` mates are dropped by `NM > max_mismatches` +
        // `14` discordant `F+='A'/R-='G'` pairs) AND non-overlapping `R-='G'` pairs MUST NEVER
        // pool across distinct molecules (`overlap_agreed_pairs == 0, (cnt, fwd, rev) == (14, 0, 14), strand_bias == 1`).
        let mut cross_r1 = Vec::new();
        let mut cross_r2 = Vec::new();
        for idx in 0..2 {
            let (r1, r2) = mk_pair(idx, 100, 110, b'G', 35, b'A', 35);
            cross_r1.push(r1);
            cross_r2.push(r2);
        }
        for idx in 2..4 {
            let (r1, mut r2_dropped) = mk_pair(idx, 100, 110, b'G', 35, b'G', 35);
            r2_dropped.nm = Some(25); // exceeds default max_mismatches (8) -> R- dropped!
            cross_r1.push(r1);
            cross_r2.push(r2_dropped);
        }
        for idx in 4..18 {
            let (r1, r2) = mk_pair(idx, 100, 110, b'A', 35, b'G', 35);
            cross_r1.push(r1);
            cross_r2.push(r2);
        }
        cross_r1.extend(cross_r2);
        let vd_cross =
            pileup(&cross_r1, &reference, &region, &cfg_rebal, false, 36, 0, 81).unwrap();
        let g_cross = &vd_cross.non_insertion_variants.get(&140).unwrap().map["G"];
        assert_eq!(
            (g_cross.cnt, g_cross.fwd, g_cross.rev),
            (14, 0, 14),
            "distinct discordant molecules must never cross-pair"
        );
        assert_eq!(g_cross.overlap_agreed_pairs, 0);
        assert_eq!(crate::tovars::strand_bias(g_cross.fwd, g_cross.rev, 2), 1);

        // Subcase E2: `2` discordant `F+='G'/R-='A'` pairs + `14` non-overlapping `R-='G'` pairs (`F+` at 10..60, `R-` at 110..190)
        let mut non_ov_recs = Vec::new();
        let mut non_ov_r2 = Vec::new();
        for idx in 0..14 {
            let mut r1_early = SamRecord {
                name: format!("non_ov_{idx}").into_bytes(),
                flags: 0x1 | 0x2 | 0x20 | 0x40,
                reference_name: Some("chr1".to_string()),
                alignment_start: Some(Pos1(10)),
                alignment_end: Some(Pos1(60)),
                mapping_quality: Some(60),
                cigar: vec![(51, CigarKind::Match)],
                sequence: ref_seq[9..60].to_vec(),
                quality_scores: vec![35 + 33; 51],
                mate_reference_name: Some("chr1".to_string()),
                mate_alignment_start: Some(Pos1(110)),
                template_length: 181,
                nm: Some(0),
                ..SamRecord::default()
            };
            let (_, mut r2_late) = mk_pair(100 + idx, 100, 110, b'A', 35, b'G', 35);
            r2_late.name = r1_early.name.clone();
            r2_late.mate_alignment_start = Some(Pos1(10));
            r2_late.template_length = -181;
            non_ov_recs.push(std::mem::take(&mut r1_early));
            non_ov_r2.push(r2_late);
        }
        for idx in 0..2 {
            let (r1, r2) = mk_pair(200 + idx, 100, 110, b'G', 35, b'A', 35);
            non_ov_recs.push(r1);
            non_ov_r2.push(r2);
        }
        non_ov_recs.extend(non_ov_r2);
        let vd_non_ov = pileup(
            &non_ov_recs,
            &reference,
            &region,
            &cfg_rebal,
            false,
            32,
            0,
            81,
        )
        .unwrap();
        let g_non_ov = &vd_non_ov.non_insertion_variants.get(&140).unwrap().map["G"];
        assert_eq!((g_non_ov.cnt, g_non_ov.fwd, g_non_ov.rev), (14, 0, 14));
        assert_eq!(g_non_ov.overlap_agreed_pairs, 0);
        assert_eq!(crate::tovars::strand_bias(g_non_ov.fwd, g_non_ov.rev, 2), 1);

        // Subcase E3: Duplicate optical reads (`-t` off) sharing identical `(QNAME, lo_pos, hi_pos)` still rebalance cleanly
        let mut dup_r1 = Vec::new();
        let mut dup_r2 = Vec::new();
        for _ in 0..4 {
            let (mut r1, mut r2) = mk_pair(0, 100, 110, b'G', 35, b'G', 35);
            r1.name = b"optical_dup_qname".to_vec();
            r2.name = b"optical_dup_qname".to_vec();
            dup_r1.push(r1);
            dup_r2.push(r2);
        }
        dup_r1.extend(dup_r2);
        let vd_dup = pileup(&dup_r1, &reference, &region, &cfg_rebal, false, 8, 0, 81).unwrap();
        let g_dup = &vd_dup.non_insertion_variants.get(&140).unwrap().map["G"];
        assert_eq!((g_dup.cnt, g_dup.fwd, g_dup.rev), (4, 2, 2));
        assert_eq!(g_dup.overlap_agreed_pairs, 4);

        // Subcase E4 (Minor #1): `ci == 1` 5'-clipped insertion (`5H2I40M` at pos 141, `insertion_position = 140`)
        // symmetrically rebalances `ttref` reference allele alongside `+TG`.
        let mut hclip_ins_recs = Vec::new();
        for idx in 0..4 {
            let mut s = Vec::with_capacity(42);
            s.extend_from_slice(b"TG");
            s.extend_from_slice(&ref_seq[140..180]);
            let name = format!("hc_ins_{idx}").into_bytes();
            let mut cfg_k0_hc = cfg_rebal.clone();
            cfg_k0_hc.realign = 0;
            hclip_ins_recs.push(SamRecord {
                name: name.clone(),
                flags: 0x1 | 0x2 | 0x20 | 0x40,
                reference_name: Some("chr1".to_string()),
                alignment_start: Some(Pos1(141)),
                alignment_end: Some(Pos1(180)),
                mapping_quality: Some(60),
                cigar: vec![
                    (5, CigarKind::HardClip),
                    (2, CigarKind::Insertion),
                    (40, CigarKind::Match),
                ],
                sequence: s.clone(),
                quality_scores: vec![35 + 33; 42],
                mate_reference_name: Some("chr1".to_string()),
                mate_alignment_start: Some(Pos1(141)),
                template_length: 40,
                nm: Some(2),
                ..SamRecord::default()
            });
            hclip_ins_recs.push(SamRecord {
                name,
                flags: 0x1 | 0x2 | 0x10 | 0x80,
                reference_name: Some("chr1".to_string()),
                alignment_start: Some(Pos1(141)),
                alignment_end: Some(Pos1(180)),
                mapping_quality: Some(60),
                cigar: vec![
                    (5, CigarKind::HardClip),
                    (2, CigarKind::Insertion),
                    (40, CigarKind::Match),
                ],
                sequence: s,
                quality_scores: vec![35 + 33; 42],
                mate_reference_name: Some("chr1".to_string()),
                mate_alignment_start: Some(Pos1(141)),
                template_length: -40,
                nm: Some(2),
                ..SamRecord::default()
            });
        }
        let mut cfg_k0_hc = cfg_rebal.clone();
        cfg_k0_hc.realign = 0;
        let vd_hc = pileup(
            &hclip_ins_recs,
            &reference,
            &region,
            &cfg_k0_hc,
            false,
            8,
            0,
            42,
        )
        .unwrap();
        let hc_ttref = &vd_hc.non_insertion_variants.get(&140).unwrap().map["A"];
        assert_eq!((hc_ttref.cnt, hc_ttref.fwd, hc_ttref.rev), (4, 2, 2));

        // Subcase E5 (Important #1): Non-overlapping 350 bp WGS FR pairs perform 0 per-base
        // tracking and 0 map inserts; orphaned pending mates from dropped R- reads are evicted
        // once `pending_overlap_count > MAX_PENDING_OVERLAP_MATES` and `read_start > expected_mate_pos`.
        let wgs_region = Region {
            chr: "chr1".to_string(),
            start: Pos1(1),
            end: Pos1(320),
            gene: "WGS".to_string(),
            amplicon: None,
        };
        let mut wgs_parser =
            CigarParser::new(&reference, &wgs_region, &cfg_rebal, false, 2_000, 0, 50);
        for idx in 0..1_000usize {
            let name = format!("wgs_pair_{idx}").into_bytes();
            let f_rec = SamRecord {
                name: name.clone(),
                flags: 0x1 | 0x2 | 0x20 | 0x40,
                reference_name: Some("chr1".to_string()),
                alignment_start: Some(Pos1(20)),
                alignment_end: Some(Pos1(69)),
                mapping_quality: Some(60),
                cigar: vec![(50, CigarKind::Match)],
                sequence: ref_seq[19..69].to_vec(),
                quality_scores: vec![35 + 33; 50],
                mate_reference_name: Some("chr1".to_string()),
                mate_alignment_start: Some(Pos1(220)),
                template_length: 250,
                nm: Some(0),
                ..SamRecord::default()
            };
            let r_rec = SamRecord {
                name,
                flags: 0x1 | 0x2 | 0x10 | 0x80,
                reference_name: Some("chr1".to_string()),
                alignment_start: Some(Pos1(220)),
                alignment_end: Some(Pos1(269)),
                mapping_quality: Some(60),
                cigar: vec![(50, CigarKind::Match)],
                sequence: ref_seq[219..269].to_vec(),
                quality_scores: vec![35 + 33; 50],
                mate_reference_name: Some("chr1".to_string()),
                mate_alignment_start: Some(Pos1(20)),
                template_length: -250,
                nm: Some(0),
                ..SamRecord::default()
            };
            wgs_parser.parse_cigar(&f_rec).unwrap();
            wgs_parser.parse_cigar(&r_rec).unwrap();
        }
        assert!(
            wgs_parser.pending_overlap_mates.is_empty(),
            "non-overlapping WGS pairs must never insert into pending_overlap_mates"
        );
        assert_eq!(wgs_parser.pending_overlap_count, 0);
        assert_eq!(
            wgs_parser.scratch_overlap_snv.capacity(),
            0,
            "non-overlapping WGS R- reads must skip per-base scratch_overlap_snv tracking"
        );

        // Feed 600 (> MAX_PENDING_OVERLAP_MATES = 512) overlapping F+ reads whose R- mates at 110
        // are dropped by NM > max_mismatches, then advance coordinate stream to read_start = 150 > 110.
        for idx in 0..600usize {
            let (mut r1, mut r2_bad) = mk_pair(idx, 100, 110, b'G', 35, b'G', 35);
            r1.name = format!("orphan_{idx}").into_bytes();
            r2_bad.name = r1.name.clone();
            r2_bad.nm = Some(30);
            wgs_parser.parse_cigar(&r1).unwrap();
            wgs_parser.parse_cigar(&r2_bad).unwrap();
        }
        assert_eq!(wgs_parser.pending_overlap_count, 600);
        let downstream_rec = SamRecord {
            name: b"downstream_trigger".to_vec(),
            flags: 0,
            reference_name: Some("chr1".to_string()),
            alignment_start: Some(Pos1(150)),
            alignment_end: Some(Pos1(199)),
            mapping_quality: Some(60),
            cigar: vec![(50, CigarKind::Match)],
            sequence: ref_seq[149..199].to_vec(),
            quality_scores: vec![35 + 33; 50],
            nm: Some(0),
            ..SamRecord::default()
        };
        wgs_parser.parse_cigar(&downstream_rec).unwrap();
        assert_eq!(
            wgs_parser.pending_overlap_count, 0,
            "stale pending mates with expected_mate_pos < cur_read_start must be evicted"
        );
        assert!(wgs_parser.pending_overlap_mates.is_empty());
        assert!(wgs_parser.overlap_mate_pool.len() <= MAX_PENDING_OVERLAP_MATES);
    }

    #[test]
    fn mate_overlap_both_strands_deep_costarting_pileup_shards_by_qname_hash_and_bounds_sweeps() {
        let (reference, ref_seq) = build_non_repetitive_ref(320);
        let region = Region {
            chr: "chr1".to_string(),
            start: Pos1(90),
            end: Pos1(230),
            gene: "DEEP_CFDNA".to_string(),
            amplicon: None,
        };
        let mut cfg_rebal = Config::default();
        cfg_rebal.unique_mode_alignment_enabled = true;
        cfg_rebal.compat.mate_overlap_both_strands = true;

        let mut parser = CigarParser::new(&reference, &region, &cfg_rebal, false, 4_002, 0, 81);

        // Seed 1 early stale orphan at `(90, 95)` (`expected_mate_pos = 95 < 100`) before the 2,000
        // co-starting `(100, 140)` pairs so sweep #1 fires once at count == 513 and must NOT re-scan
        // on reads 514..2,000 while `read_start (100) <= min_pending_expected_mate_pos (140)`.
        let early_orphan = SamRecord {
            name: b"early_orphan_90".to_vec(),
            flags: 0x1 | 0x2 | 0x20 | 0x40,
            reference_name: Some("chr1".to_string()),
            alignment_start: Some(Pos1(90)),
            alignment_end: Some(Pos1(170)),
            mapping_quality: Some(60),
            cigar: vec![(81, CigarKind::Match)],
            sequence: ref_seq[89..170].to_vec(),
            quality_scores: vec![35 + 33; 81],
            mate_reference_name: Some("chr1".to_string()),
            mate_alignment_start: Some(Pos1(95)),
            template_length: 86,
            nm: Some(0),
            ..SamRecord::default()
        };
        parser.parse_cigar(&early_orphan).unwrap();
        assert_eq!(parser.pending_overlap_count, 1);

        // 2,000 co-starting pairs at `(100, 140)` overlapping at Pos1(150):
        // - `0..1_000`: agreed ALT `'C'` (ref at 150 is checked & flipped if `'C'`)
        // - `1_000..1_400`: agreed REF
        // - `1_400..2_000`: `600` orphaned `F+` whose `R-` mates at 140 fail `max_mismatches`
        let ref_150 = ref_seq[149];
        let alt_150 = if ref_150 == b'C' { b'G' } else { b'C' };
        let alt_150_key = if alt_150 == b'C' { "C" } else { "G" };

        let mut r2_batch = Vec::with_capacity(2_000);
        for idx in 0..2_000usize {
            let b = if !(1_000..1_400).contains(&idx) {
                alt_150
            } else {
                ref_150
            };
            let name = format!("amp5k_mol_{idx}").into_bytes();
            let mut s1 = ref_seq[99..180].to_vec(); // 100..=180
            let mut s2 = ref_seq[139..220].to_vec(); // 140..=220
            s1[150 - 100] = b;
            s2[150 - 140] = b;
            let nm = i32::from(b != ref_150);
            let f_rec = SamRecord {
                name: name.clone(),
                flags: 0x1 | 0x2 | 0x20 | 0x40,
                reference_name: Some("chr1".to_string()),
                alignment_start: Some(Pos1(100)),
                alignment_end: Some(Pos1(180)),
                mapping_quality: Some(60),
                cigar: vec![(81, CigarKind::Match)],
                sequence: s1,
                quality_scores: vec![35 + 33; 81],
                mate_reference_name: Some("chr1".to_string()),
                mate_alignment_start: Some(Pos1(140)),
                template_length: 121,
                nm: Some(nm),
                ..SamRecord::default()
            };
            let r_rec = SamRecord {
                name,
                flags: 0x1 | 0x2 | 0x10 | 0x80,
                reference_name: Some("chr1".to_string()),
                alignment_start: Some(Pos1(140)),
                alignment_end: Some(Pos1(220)),
                mapping_quality: Some(60),
                cigar: vec![(81, CigarKind::Match)],
                sequence: s2,
                quality_scores: vec![35 + 33; 81],
                mate_reference_name: Some("chr1".to_string()),
                mate_alignment_start: Some(Pos1(100)),
                template_length: -121,
                nm: Some(if idx >= 1_400 { 30 } else { nm }),
                ..SamRecord::default()
            };
            parser.parse_cigar(&f_rec).unwrap();
            r2_batch.push(r_rec);
        }

        // All 2,000 live `(100, 140)` F+ reads must shard across distinct `(100, 140, qname_hash)`
        // buckets (`>= 1_990` buckets, NOT 1 giant 2,000-element Vec!), and `early_orphan_90` was evicted.
        assert_eq!(parser.pending_overlap_count, 2_000);
        assert!(
            parser.pending_overlap_mates.len() >= 1_990,
            "co-starting deep pileup pairs must shard by qname_hash into O(1) buckets, got {}",
            parser.pending_overlap_mates.len()
        );

        for r_rec in &r2_batch {
            parser.parse_cigar(r_rec).unwrap();
        }
        assert_eq!(parser.pending_overlap_count, 600);

        // Advance coordinate stream past `expected_mate_pos = 140` (`read_start = 145 > 140`):
        // the 600 orphaned `(100, 140)` entries must be evicted in a single sweep.
        let post_140 = SamRecord {
            name: b"post_140_trigger".to_vec(),
            flags: 0,
            reference_name: Some("chr1".to_string()),
            alignment_start: Some(Pos1(145)),
            alignment_end: Some(Pos1(194)),
            mapping_quality: Some(60),
            cigar: vec![(50, CigarKind::Match)],
            sequence: ref_seq[144..194].to_vec(),
            quality_scores: vec![35 + 33; 50],
            nm: Some(0),
            ..SamRecord::default()
        };
        parser.parse_cigar(&post_140).unwrap();
        assert_eq!(parser.pending_overlap_count, 0);
        assert!(parser.pending_overlap_mates.is_empty());

        let vd = parser.into_variation_data();
        let alt_v = &vd.non_insertion_variants.get(&150).unwrap().map[alt_150_key];
        assert_eq!((alt_v.cnt, alt_v.fwd, alt_v.rev), (1_000, 500, 500));
        assert_eq!(alt_v.overlap_agreed_pairs, 1_000);
        assert_eq!(vd.ref_coverage.get(&150), Some(&1_401));
    }

    #[test]
    fn mate_overlap_both_strands_rebalances_indels_and_mnvs_without_inflating_dp() {
        let (reference, ref_seq) = build_non_repetitive_ref(320);
        let region = Region {
            chr: "chr1".to_string(),
            start: Pos1(100),
            end: Pos1(200),
            gene: "EGFR".to_string(),
            amplicon: None,
        };
        let mut cfg_def = Config::default();
        cfg_def.unique_mode_alignment_enabled = true;
        let mut cfg_rebal = cfg_def.clone();
        cfg_rebal.compat.mate_overlap_both_strands = true;

        // 1. 3-bp Deletion `-3` at Pos1(140..=142): R1+ `40M3D41M` @ 100, R2- `30M3D51M` @ 110
        let mut del_r1s = Vec::new();
        let mut del_r2s = Vec::new();
        for idx in 0..14 {
            let mut s1 = Vec::with_capacity(81);
            s1.extend_from_slice(&ref_seq[99..139]); // 100..=139 (40M)
            s1.extend_from_slice(&ref_seq[142..183]); // 143..=183 (41M)
            let mut s2 = Vec::with_capacity(81);
            s2.extend_from_slice(&ref_seq[109..139]); // 110..=139 (30M)
            s2.extend_from_slice(&ref_seq[142..193]); // 143..=193 (51M)
            del_r1s.push(SamRecord {
                name: format!("del_{idx}").into_bytes(),
                flags: 0x1 | 0x2 | 0x20 | 0x40,
                reference_name: Some("chr1".to_string()),
                alignment_start: Some(Pos1(100)),
                alignment_end: Some(Pos1(183)),
                mapping_quality: Some(60),
                cigar: vec![
                    (40, CigarKind::Match),
                    (3, CigarKind::Deletion),
                    (41, CigarKind::Match),
                ],
                sequence: s1,
                quality_scores: vec![35 + 33; 81],
                mate_reference_name: Some("chr1".to_string()),
                mate_alignment_start: Some(Pos1(110)),
                template_length: 94,
                nm: Some(3),
                ..SamRecord::default()
            });
            del_r2s.push(SamRecord {
                name: format!("del_{idx}").into_bytes(),
                flags: 0x1 | 0x2 | 0x10 | 0x80,
                reference_name: Some("chr1".to_string()),
                alignment_start: Some(Pos1(110)),
                alignment_end: Some(Pos1(193)),
                mapping_quality: Some(60),
                cigar: vec![
                    (30, CigarKind::Match),
                    (3, CigarKind::Deletion),
                    (51, CigarKind::Match),
                ],
                sequence: s2,
                quality_scores: vec![35 + 33; 81],
                mate_reference_name: Some("chr1".to_string()),
                mate_alignment_start: Some(Pos1(100)),
                template_length: -94,
                nm: Some(3),
                ..SamRecord::default()
            });
        }
        del_r1s.extend(del_r2s);
        let vd_del_def = pileup(&del_r1s, &reference, &region, &cfg_def, false, 28, 0, 81).unwrap();
        let vd_del_reb =
            pileup(&del_r1s, &reference, &region, &cfg_rebal, false, 28, 0, 81).unwrap();
        assert_eq!(vd_del_reb.ref_coverage, vd_del_def.ref_coverage);
        assert_eq!(
            vd_del_reb.position_to_deletion_count,
            vd_del_def.position_to_deletion_count
        );
        let d_def = &vd_del_def.non_insertion_variants.get(&140).unwrap().map["-3"];
        let d_reb = &vd_del_reb.non_insertion_variants.get(&140).unwrap().map["-3"];
        assert_eq!((d_def.cnt, d_def.fwd, d_def.rev), (14, 0, 14));
        assert_eq!((d_reb.cnt, d_reb.fwd, d_reb.rev), (14, 7, 7));
        assert_eq!(d_reb.overlap_agreed_pairs, 14);
        assert_eq!(crate::tovars::strand_bias(d_reb.fwd, d_reb.rev, 2), 2);

        // 2. 2-bp Insertion `+TG` at Pos1(140): R1+ `41M2I39M` @ 100, R2- `31M2I49M` @ 110
        let mut ins_r1s = Vec::new();
        let mut ins_r2s = Vec::new();
        for idx in 0..14 {
            let mut s1 = Vec::with_capacity(82);
            s1.extend_from_slice(&ref_seq[99..140]); // 100..=140 (41M)
            s1.extend_from_slice(b"TG"); // 2I anchored at 140
            s1.extend_from_slice(&ref_seq[140..179]); // 141..=179 (39M)
            let mut s2 = Vec::with_capacity(82);
            s2.extend_from_slice(&ref_seq[109..140]); // 110..=140 (31M)
            s2.extend_from_slice(b"TG"); // 2I anchored at 140
            s2.extend_from_slice(&ref_seq[140..189]); // 141..=189 (49M)
            ins_r1s.push(SamRecord {
                name: format!("ins_{idx}").into_bytes(),
                flags: 0x1 | 0x2 | 0x20 | 0x40,
                reference_name: Some("chr1".to_string()),
                alignment_start: Some(Pos1(100)),
                alignment_end: Some(Pos1(179)),
                mapping_quality: Some(60),
                cigar: vec![
                    (41, CigarKind::Match),
                    (2, CigarKind::Insertion),
                    (39, CigarKind::Match),
                ],
                sequence: s1,
                quality_scores: vec![35 + 33; 82],
                mate_reference_name: Some("chr1".to_string()),
                mate_alignment_start: Some(Pos1(110)),
                template_length: 90,
                nm: Some(2),
                ..SamRecord::default()
            });
            ins_r2s.push(SamRecord {
                name: format!("ins_{idx}").into_bytes(),
                flags: 0x1 | 0x2 | 0x10 | 0x80,
                reference_name: Some("chr1".to_string()),
                alignment_start: Some(Pos1(110)),
                alignment_end: Some(Pos1(189)),
                mapping_quality: Some(60),
                cigar: vec![
                    (31, CigarKind::Match),
                    (2, CigarKind::Insertion),
                    (49, CigarKind::Match),
                ],
                sequence: s2,
                quality_scores: vec![35 + 33; 82],
                mate_reference_name: Some("chr1".to_string()),
                mate_alignment_start: Some(Pos1(100)),
                template_length: -90,
                nm: Some(2),
                ..SamRecord::default()
            });
        }
        ins_r1s.extend(ins_r2s);
        let vd_ins_def = pileup(&ins_r1s, &reference, &region, &cfg_def, false, 28, 0, 82).unwrap();
        let vd_ins_reb =
            pileup(&ins_r1s, &reference, &region, &cfg_rebal, false, 28, 0, 82).unwrap();
        assert_eq!(vd_ins_reb.ref_coverage, vd_ins_def.ref_coverage);
        assert_eq!(
            vd_ins_reb.position_to_insertion_count,
            vd_ins_def.position_to_insertion_count
        );
        let i_def = &vd_ins_def.insertion_variants.get(&140).unwrap().map["+TG"];
        let i_reb = &vd_ins_reb.insertion_variants.get(&140).unwrap().map["+TG"];
        assert_eq!((i_def.cnt, i_def.fwd, i_def.rev), (14, 0, 14));
        assert_eq!((i_reb.cnt, i_reb.fwd, i_reb.rev), (14, 7, 7));
        assert_eq!(i_reb.overlap_agreed_pairs, 14);
        assert_eq!(crate::tovars::strand_bias(i_reb.fwd, i_reb.rev, 2), 2);

        // 3. 2-bp MNV `C&T` at Pos1(140..=141) (ref at 140..=141 is "AG"):
        //    rebalances `fwd`/`rev` to 7/7 without inflating `DP` or `mnp` counts.
        let mut mnv_r1s = Vec::new();
        let mut mnv_r2s = Vec::new();
        for idx in 0..14 {
            let mut s1 = ref_seq[99..180].to_vec();
            let mut s2 = ref_seq[109..190].to_vec();
            s1[40] = b'C';
            s1[41] = b'T';
            s2[30] = b'C';
            s2[31] = b'T';
            mnv_r1s.push(SamRecord {
                name: format!("mnv_{idx}").into_bytes(),
                flags: 0x1 | 0x2 | 0x20 | 0x40,
                reference_name: Some("chr1".to_string()),
                alignment_start: Some(Pos1(100)),
                alignment_end: Some(Pos1(180)),
                mapping_quality: Some(60),
                cigar: vec![(81, CigarKind::Match)],
                sequence: s1,
                quality_scores: vec![35 + 33; 81],
                mate_reference_name: Some("chr1".to_string()),
                mate_alignment_start: Some(Pos1(110)),
                template_length: 91,
                nm: Some(2),
                ..SamRecord::default()
            });
            mnv_r2s.push(SamRecord {
                name: format!("mnv_{idx}").into_bytes(),
                flags: 0x1 | 0x2 | 0x10 | 0x80,
                reference_name: Some("chr1".to_string()),
                alignment_start: Some(Pos1(110)),
                alignment_end: Some(Pos1(190)),
                mapping_quality: Some(60),
                cigar: vec![(81, CigarKind::Match)],
                sequence: s2,
                quality_scores: vec![35 + 33; 81],
                mate_reference_name: Some("chr1".to_string()),
                mate_alignment_start: Some(Pos1(100)),
                template_length: -91,
                nm: Some(2),
                ..SamRecord::default()
            });
        }
        mnv_r1s.extend(mnv_r2s);
        let vd_mnv_def = pileup(&mnv_r1s, &reference, &region, &cfg_def, false, 28, 0, 81).unwrap();
        let vd_mnv_reb =
            pileup(&mnv_r1s, &reference, &region, &cfg_rebal, false, 28, 0, 81).unwrap();
        assert_eq!(vd_mnv_reb.ref_coverage, vd_mnv_def.ref_coverage);
        assert_eq!(vd_mnv_reb.mnp, vd_mnv_def.mnp);
        let m_def = &vd_mnv_def.non_insertion_variants.get(&140).unwrap().map["C&T"];
        let m_reb = &vd_mnv_reb.non_insertion_variants.get(&140).unwrap().map["C&T"];
        assert_eq!((m_def.cnt, m_def.fwd, m_def.rev), (14, 0, 14));
        assert_eq!((m_reb.cnt, m_reb.fwd, m_reb.rev), (14, 7, 7));
        assert_eq!(m_reb.overlap_agreed_pairs, 14);

        // 4. Shifted homopolymer insertion (`adj_ins_pos_slice` + `sub_cnt` undo), `'N'` before
        //    `mate_alignment_start` (`pos 109`), odd `N = 1, 3` counts, and `-UN` invariance.
        let mut hp_ref_seq = ref_seq.clone();
        hp_ref_seq[139..144].copy_from_slice(b"AAAAA");
        let mut hp_ref = Reference::new();
        hp_ref.loaded_regions.push(crate::reference::LoadedRegion {
            chr: "chr1".to_string(),
            sequence_start: 1,
            sequence_end: 320,
        });
        hp_ref.region_sequences.push(hp_ref_seq.clone());
        hp_ref
            .reference_sequences
            .insert("chr1".to_string(), hp_ref_seq.clone());
        hp_ref.seed.index_sequence(&hp_ref_seq, 1, 320, 320);

        let mut hp_r1s = Vec::new();
        let mut hp_r2s = Vec::new();
        for idx in 0..4 {
            let mut s1 = Vec::with_capacity(82);
            s1.extend_from_slice(&hp_ref_seq[99..144]);
            s1[9] = b'N'; // 'N' at Pos1(109) immediately preceding mate_alignment_start = 110
            s1.extend_from_slice(b"AA");
            s1.extend_from_slice(&hp_ref_seq[144..179]);
            let mut s2 = Vec::with_capacity(82);
            s2.extend_from_slice(&hp_ref_seq[109..144]);
            s2.extend_from_slice(b"AA");
            s2.extend_from_slice(&hp_ref_seq[144..189]);
            hp_r1s.push(SamRecord {
                name: format!("hp_{idx}").into_bytes(),
                flags: 0x1 | 0x2 | 0x20 | 0x40,
                reference_name: Some("chr1".to_string()),
                alignment_start: Some(Pos1(100)),
                alignment_end: Some(Pos1(179)),
                mapping_quality: Some(60),
                cigar: vec![
                    (45, CigarKind::Match),
                    (2, CigarKind::Insertion),
                    (35, CigarKind::Match),
                ],
                sequence: s1,
                quality_scores: vec![35 + 33; 82],
                mate_reference_name: Some("chr1".to_string()),
                mate_alignment_start: Some(Pos1(110)),
                template_length: 90,
                nm: Some(3),
                ..SamRecord::default()
            });
            hp_r2s.push(SamRecord {
                name: format!("hp_{idx}").into_bytes(),
                flags: 0x1 | 0x2 | 0x10 | 0x80,
                reference_name: Some("chr1".to_string()),
                alignment_start: Some(Pos1(110)),
                alignment_end: Some(Pos1(189)),
                mapping_quality: Some(60),
                cigar: vec![
                    (35, CigarKind::Match),
                    (2, CigarKind::Insertion),
                    (45, CigarKind::Match),
                ],
                sequence: s2,
                quality_scores: vec![35 + 33; 82],
                mate_reference_name: Some("chr1".to_string()),
                mate_alignment_start: Some(Pos1(100)),
                template_length: -90,
                nm: Some(2),
                ..SamRecord::default()
            });
        }
        let mut hp_all = hp_r1s.clone();
        hp_all.extend(hp_r2s.clone());
        let mut cfg_def_k = cfg_def.clone();
        cfg_def_k.realign = 0;
        cfg_def_k.include_n = true;
        let mut cfg_reb_k = cfg_rebal.clone();
        cfg_reb_k.realign = 0;
        cfg_reb_k.include_n = true;

        let vd_hp_def = pileup(&hp_all, &hp_ref, &region, &cfg_def_k, false, 8, 0, 82).unwrap();
        let vd_hp_reb = pileup(&hp_all, &hp_ref, &region, &cfg_reb_k, false, 8, 0, 82).unwrap();
        assert_eq!(
            vd_hp_reb.ref_coverage, vd_hp_def.ref_coverage,
            "'N' at pos 109 before mate_alignment_start=110 must preserve exact ref_coverage"
        );
        let hp_ins_pos = *vd_hp_def.insertion_variants.keys().next().unwrap();
        let hp_ins_def = &vd_hp_def.insertion_variants.get(&hp_ins_pos).unwrap().map["+AA"];
        let hp_ins_reb = &vd_hp_reb.insertion_variants.get(&hp_ins_pos).unwrap().map["+AA"];
        assert_eq!((hp_ins_def.cnt, hp_ins_def.fwd, hp_ins_def.rev), (4, 0, 4));
        assert_eq!((hp_ins_reb.cnt, hp_ins_reb.fwd, hp_ins_reb.rev), (4, 2, 2));
        if let Some((_, sub_ref)) = vd_hp_reb
            .non_insertion_variants
            .get(&hp_ins_pos)
            .and_then(|vm| vm.map.iter().next())
        {
            assert_eq!(
                sub_ref.fwd + sub_ref.rev,
                sub_ref.cnt,
                "sub_cnt undo on shifted insertion must keep fwd + rev == cnt"
            );
        }

        // Odd agreed pair counts: N = 1 -> (1, 0, 1) (strand_bias == 0), N = 3 -> (3, 1, 2) (strand_bias == 2)
        let one_pair = vec![hp_r1s[0].clone(), hp_r2s[0].clone()];
        let vd_one = pileup(&one_pair, &hp_ref, &region, &cfg_reb_k, false, 2, 0, 82).unwrap();
        let ins_one = &vd_one.insertion_variants.get(&hp_ins_pos).unwrap().map["+AA"];
        assert_eq!((ins_one.cnt, ins_one.fwd, ins_one.rev), (1, 0, 1));
        assert_eq!(crate::tovars::strand_bias(ins_one.fwd, ins_one.rev, 2), 0);

        let three_pairs = vec![
            hp_r1s[0].clone(),
            hp_r1s[1].clone(),
            hp_r1s[2].clone(),
            hp_r2s[0].clone(),
            hp_r2s[1].clone(),
            hp_r2s[2].clone(),
        ];
        let vd_three = pileup(&three_pairs, &hp_ref, &region, &cfg_reb_k, false, 6, 0, 82).unwrap();
        let ins_three = &vd_three.insertion_variants.get(&hp_ins_pos).unwrap().map["+AA"];
        assert_eq!((ins_three.cnt, ins_three.fwd, ins_three.rev), (3, 1, 2));
        assert_eq!(
            crate::tovars::strand_bias(ins_three.fwd, ins_three.rev, 2),
            2
        );

        // -UN (`unique_mode_second_in_pair_enabled`) is 100% untouched by `mate_overlap_both_strands`
        let mut cfg_un_def = Config::default();
        cfg_un_def.unique_mode_second_in_pair_enabled = true;
        let mut cfg_un_reb = cfg_un_def.clone();
        cfg_un_reb.compat.mate_overlap_both_strands = true;
        let vd_un_def =
            pileup(&ins_r1s, &reference, &region, &cfg_un_def, false, 28, 0, 82).unwrap();
        let vd_un_reb =
            pileup(&ins_r1s, &reference, &region, &cfg_un_reb, false, 28, 0, 82).unwrap();
        let un_i_def = &vd_un_def.insertion_variants.get(&140).unwrap().map["+TG"];
        let un_i_reb = &vd_un_reb.insertion_variants.get(&140).unwrap().map["+TG"];
        assert_eq!(
            (
                un_i_reb.cnt,
                un_i_reb.fwd,
                un_i_reb.rev,
                un_i_reb.overlap_agreed_pairs,
            ),
            (un_i_def.cnt, un_i_def.fwd, un_i_def.rev, 0)
        );
    }

    #[test]
    fn test_mate_overlap_reset_for_next_bam_and_unmatched_upstream_mate_fwd_skip() {
        let mut ref_seq = Vec::with_capacity(320);
        for i in 0..320usize {
            ref_seq.push(b"ACGT"[(i * 7 + 3) % 4]);
        }
        ref_seq[139] = b'C'; // Pos1(140) = 'C'
        let mut reference = Reference::new();
        reference
            .loaded_regions
            .push(crate::reference::LoadedRegion {
                chr: "chr1".to_string(),
                sequence_start: 1,
                sequence_end: 320,
            });
        reference.region_sequences.push(ref_seq.clone());
        reference
            .reference_sequences
            .insert("chr1".to_string(), ref_seq.clone());
        let region = Region {
            chr: "chr1".to_string(),
            start: Pos1(1),
            end: Pos1(300),
            gene: "T".to_string(),
            amplicon: None,
        };
        let mut cfg = Config::default();
        cfg.unique_mode_alignment_enabled = true;
        cfg.compat.mate_overlap_both_strands = true;

        // (a) `reset_for_next_bam()` clears pending_overlap_mates, recycles buffers to pool,
        //     resets watermarks, and prevents cross-BAM QNAME pairing!
        let mut parser = CigarParser::new(&reference, &region, &cfg, false, 0, 0, 80);
        for idx in 0..2usize {
            let mut s1 = ref_seq[99..179].to_vec();
            s1[40] = b'A'; // 'C' -> 'A' at Pos1(140)
            let r1_bam1 = SamRecord {
                name: format!("shared_qname_{idx}").into_bytes(),
                flags: 0x1 | 0x2 | 0x20 | 0x40,
                reference_name: Some("chr1".to_string()),
                alignment_start: Some(Pos1(100)),
                alignment_end: Some(Pos1(179)),
                mapping_quality: Some(60),
                cigar: vec![(80, CigarKind::Match)],
                sequence: s1,
                quality_scores: vec![37 + 33; 80],
                mate_reference_name: Some("chr1".to_string()),
                mate_alignment_start: Some(Pos1(110)),
                template_length: 90,
                nm: Some(1),
                ..SamRecord::default()
            };
            parser.parse_cigar(&r1_bam1).unwrap();
        }
        assert_eq!(parser.pending_overlap_count, 2);
        assert_eq!(parser.min_pending_expected_mate_pos, 110);

        parser.reset_for_next_bam();
        assert_eq!(parser.pending_overlap_count, 0);
        assert!(parser.pending_overlap_mates.is_empty());
        assert_eq!(parser.overlap_mate_pool.len(), 2);
        assert_eq!(parser.min_pending_expected_mate_pos, i32::MAX);
        assert_eq!(parser.max_pending_expected_mate_pos, i32::MIN);
        assert_eq!(parser.evict_watermark, MAX_PENDING_OVERLAP_MATES);

        // BAM2 has orphan R- reads with the SAME QNAMEs and coordinates (`110`, `mate=100`):
        // because `reset_for_next_bam()` cleared BAM1's pending F+ mates, BAM2's orphan R-
        // reads MUST stay reverse-only (`fwd=0, rev=2`) and NEVER falsely pair across BAMs!
        for idx in 0..2usize {
            let mut s2 = ref_seq[109..189].to_vec();
            s2[30] = b'A'; // Pos1(140) = 'A'
            let r2_bam2 = SamRecord {
                name: format!("shared_qname_{idx}").into_bytes(),
                flags: 0x1 | 0x2 | 0x10 | 0x80,
                reference_name: Some("chr1".to_string()),
                alignment_start: Some(Pos1(110)),
                alignment_end: Some(Pos1(189)),
                mapping_quality: Some(60),
                cigar: vec![(80, CigarKind::Match)],
                sequence: s2,
                quality_scores: vec![37 + 33; 80],
                mate_reference_name: Some("chr1".to_string()),
                mate_alignment_start: Some(Pos1(100)),
                template_length: -90,
                nm: Some(1),
                ..SamRecord::default()
            };
            parser.parse_cigar(&r2_bam2).unwrap();
        }
        let hv = &parser.non_insertion_variants.get(&140).unwrap().map["A"];
        assert_eq!(
            (hv.cnt, hv.fwd, hv.rev, hv.overlap_agreed_pairs),
            (2, 0, 2, 0),
            "reset_for_next_bam must prevent cross-BAM QNAME pairing"
        );

        // (b) Outward-facing RF / orphan F+ read (`!direction`, `mate_alignment_start = 120 < read_start = 200`)
        //     with no pending R- mate breaks at `ci = 0` without inserting dead PendingOverlapMate or poisoning watermarks!
        let mut s_rf = ref_seq[199..279].to_vec();
        s_rf[10] = if s_rf[10] == b'A' { b'C' } else { b'A' };
        let orphan_fwd = SamRecord {
            name: b"outward_rf_fwd".to_vec(),
            flags: 0x1 | 0x20 | 0x40,
            reference_name: Some("chr1".to_string()),
            alignment_start: Some(Pos1(200)),
            alignment_end: Some(Pos1(279)),
            mapping_quality: Some(60),
            cigar: vec![(80, CigarKind::Match)],
            sequence: s_rf,
            quality_scores: vec![38 + 33; 80],
            mate_reference_name: Some("chr1".to_string()),
            mate_alignment_start: Some(Pos1(120)),
            template_length: -160,
            nm: Some(1),
            ..SamRecord::default()
        };
        parser.parse_cigar(&orphan_fwd).unwrap();
        assert_eq!(
            parser.pending_overlap_count, 0,
            "unmatched F+ with mate_alignment_start < read_start must not insert into pending_overlap_mates"
        );
        assert!(parser.pending_overlap_mates.is_empty());
        assert_eq!(
            parser.min_pending_expected_mate_pos,
            i32::MAX,
            "min_pending_expected_mate_pos must not be poisoned by upstream mate_alignment_start"
        );
        assert!(
            !parser.ref_coverage.contains_key(&210),
            "outward F+ read under -u must break at ci=0 without adding coverage"
        );
    }

    #[test]
    fn pr1_lane2_s04_public_unrebalanced_and_rebalance_contract() {
        let seq = b"ACGT".repeat(50);
        let mut ref_genome = Reference::new();
        ref_genome
            .loaded_regions
            .push(crate::reference::LoadedRegion {
                chr: "chr1".to_string(),
                sequence_start: 1,
                sequence_end: 200,
            });
        ref_genome
            .reference_sequences
            .insert("chr1".to_string(), seq.clone());
        ref_genome.region_sequences.push(seq.clone());
        let region = Region {
            chr: "chr1".to_string(),
            start: Pos1(1),
            end: Pos1(200),
            gene: "S04".to_string(),
            amplicon: None,
        };
        let mut cfg = Config::default();
        cfg.unique_mode_alignment_enabled = true;
        cfg.compat.mate_overlap_both_strands = true;

        let mut parser = CigarParser::new(&ref_genome, &region, &cfg, false, 0, 0, 100);
        for idx in 0..4 {
            let qname = format!("pair_{idx}").into_bytes();
            let f_read = SamRecord {
                name: qname.clone(),
                flags: 0x1 | 0x2 | 0x20 | 0x40,
                reference_name: Some("chr1".to_string()),
                alignment_start: Some(Pos1(20)),
                alignment_end: Some(Pos1(69)),
                mapping_quality: Some(60),
                cigar: vec![(50, CigarKind::Match)],
                sequence: seq[19..69].to_vec(),
                quality_scores: vec![37 + 33; 50],
                mate_reference_name: Some("chr1".to_string()),
                mate_alignment_start: Some(Pos1(40)),
                template_length: 70,
                nm: Some(0),
                ..SamRecord::default()
            };
            let r_read = SamRecord {
                name: qname,
                flags: 0x1 | 0x2 | 0x10 | 0x80,
                reference_name: Some("chr1".to_string()),
                alignment_start: Some(Pos1(40)),
                alignment_end: Some(Pos1(89)),
                mapping_quality: Some(60),
                cigar: vec![(50, CigarKind::Match)],
                sequence: seq[39..89].to_vec(),
                quality_scores: vec![37 + 33; 50],
                mate_reference_name: Some("chr1".to_string()),
                mate_alignment_start: Some(Pos1(20)),
                template_length: -70,
                nm: Some(0),
                ..SamRecord::default()
            };
            parser.parse_cigar(&f_read).unwrap();
            parser.parse_cigar(&r_read).unwrap();
        }

        let mut vd = parser.into_variation_data_unrebalanced();
        assert!(!vd.overlap_strand_rebalanced);
        {
            let ref_ch = (seq[49] as char).to_string();
            let v = vd
                .non_insertion_variants
                .get_mut(&50)
                .unwrap()
                .map
                .get_mut(&ref_ch)
                .unwrap();
            assert_eq!((v.fwd, v.rev, v.overlap_agreed_pairs), (0, 4, 4));
            // Simulate soft-clip realignment subtracting 2 reverse reads before finalize:
            v.sub_dir(true, 2);
            v.cnt -= 2;
        }
        vd.finalize_overlap_strand_rebalance();
        assert!(vd.overlap_strand_rebalanced);
        let ref_ch = (seq[49] as char).to_string();
        let v_after = vd
            .non_insertion_variants
            .get(&50)
            .unwrap()
            .map
            .get(&ref_ch)
            .unwrap();
        assert_eq!((v_after.fwd, v_after.rev), (1, 1));
    }

    /// Real-data provenance: verbatim ENA `PRJNA412416` `SRR6109255` (`PF1:54791`, `chr17:7673988`,
    /// `SAM\ttp53_r248q_tumor` + `REF\ttp53_r248q` in `fixtures/v120/v120_real_loci.tsv.gz`).
    /// Verifies `classify_read_orientation` classifies the intact `PF1:54791` record, returns
    /// `ReadOrientation::Unpaired` when ONLY `mate_alignment_start = None; template_length = 0;`
    /// are mutated for the missing-mate probe, and `CigarParser::into_variation_data_unrebalanced`
    /// preserves `split_parent_end`.
    #[test]
    fn v120_fix_r1_classify_read_orientation_missing_mate_pos_and_split_parent_end() {
        use crate::variations::ReadOrientation;
        use flate2::read::GzDecoder;
        use std::io::{BufRead, BufReader};
        use std::path::Path;

        let gz_path =
            Path::new(env!("CARGO_MANIFEST_DIR")).join("../../fixtures/v120/v120_real_loci.tsv.gz");
        let file = std::fs::File::open(&gz_path).expect("open v120_real_loci.tsv.gz");
        let reader = BufReader::new(GzDecoder::new(file));
        let mut tp53_ref_seq: Option<String> = None;
        let mut tp53_ref_end: usize = 0;
        let mut tp53_sam_line: Option<String> = None;
        for line in reader.lines() {
            let line = line.expect("read line");
            if let Some(rest) = line.strip_prefix("REF\ttp53_r248q\t") {
                let cols: Vec<&str> = rest.split('\t').collect();
                tp53_ref_end = cols[2].parse().expect("tp53_r248q end");
                tp53_ref_seq = Some(cols[3].to_string());
            } else if let Some(rest) = line.strip_prefix("SAM\ttp53_r248q_tumor\t") {
                if tp53_sam_line.is_none() {
                    tp53_sam_line = Some(rest.to_string());
                }
            }
        }
        let tp53_ref_seq = tp53_ref_seq.expect("tp53_r248q REF");
        let tp53_sam_line = tp53_sam_line.expect("tp53_r248q_tumor SAM");
        let mut sam_cols: Vec<&str> = tp53_sam_line.split('\t').collect();
        sam_cols.retain(|c| !c.starts_with("RG:Z:"));
        let sam_doc = format!(
            "@HD\tVN:1.6\n@SQ\tSN:chr17\tLN:{tp53_ref_end}\n{}\n",
            sam_cols.join("\t")
        );
        let mut sam_reader =
            noodles::sam::io::Reader::new(std::io::Cursor::new(sam_doc.as_bytes()));
        let header = sam_reader.read_header().expect("SAM header");
        let mut raw_rec = noodles::sam::Record::default();
        assert!(sam_reader.read_record(&mut raw_rec).expect("read SAM") > 0);
        let mut rec =
            SamRecord::from_alignment_record(&raw_rec, &header).expect("SamRecord from PF1:54791");

        let cfg = Config {
            orientation_bias: Some(crate::config::OrientationBiasConfig::default()),
            ..Config::default()
        };
        assert_eq!(
            classify_read_orientation(&rec, &cfg),
            ReadOrientation::F1R2,
            "intact PF1:54791 (FLAG=99, RNEXT='=', PNEXT=7674037, TLEN=338) under default compat must classify as F1R2"
        );
        rec.mate_alignment_start = None;
        rec.template_length = 0;
        assert_eq!(
            classify_read_orientation(&rec, &cfg),
            ReadOrientation::Unpaired,
            "missing mate_alignment_start with TLEN == 0 must classify as Unpaired"
        );

        let tp53_bytes = tp53_ref_seq.into_bytes();
        let mut ref_data = Reference::new();
        ref_data
            .reference_sequences
            .insert("chr17".to_string(), tp53_bytes.clone());
        ref_data
            .loaded_regions
            .push(crate::reference::LoadedRegion {
                chr: "chr17".to_string(),
                sequence_start: 1,
                sequence_end: tp53_bytes.len() as u32,
            });
        let reg = Region {
            chr: "chr17".to_string(),
            start: Pos1(1),
            end: Pos1(200),
            gene: "TP53".to_string(),
            amplicon: None,
        };
        let mut parser = CigarParser::new(&ref_data, &reg, &cfg, false, 0, 0, 0);
        parser.split_parent_end = Some(Pos1(500));
        let vd = parser.into_variation_data_unrebalanced();
        assert_eq!(vd.split_parent_end, Some(Pos1(500)));
    }

    /// Real-data provenance: verbatim STAR spliced human RNA-Seq reads and GRCh38/hg19 reference
    /// slices from `fixtures/v120/v120_real_loci.tsv.gz`:
    /// - `REF\trna_s6a_90534538` + `SAM\trna_s6a_90534538` (`chr8:90534538 T>C`, `4S8M59725N89M19724N49M`
    ///   & `5S8M59725N89M19724N46M2S` short-overhang splice artifact vs `29M30047N85M19724N36M`)
    /// - `REF\tnpe_tcov_140380287` + `SAM\tnpe_tcov_140380287` (`NPE_tcov_toVars.bam` *BRAF*
    ///   `chr7:140380287 C>G`, 53 spliced reads inside an anchored `93M` internal exon)
    #[test]
    fn wave8_switch46_splice_tp_drops_rna_s6a_90534538_fp_preserves_npe_tcov_140380287_tp_and_wires_push_pos_qual(
    ) {
        use crate::config::{CompatProfile, COMPAT_OFF, COMPAT_VARDICTJAVA_1_8_3};
        use flate2::read::GzDecoder;
        use std::io::{BufRead, BufReader};
        use std::path::Path;

        let gz_path =
            Path::new(env!("CARGO_MANIFEST_DIR")).join("../../fixtures/v120/v120_real_loci.tsv.gz");
        let file = std::fs::File::open(&gz_path).expect("open v120_real_loci.tsv.gz");
        let reader = BufReader::new(GzDecoder::new(file));

        let mut rna_ref: Option<(String, u32, u32, Vec<u8>)> = None;
        let mut rna_sams: Vec<String> = Vec::new();
        let mut npe_ref: Option<(String, u32, u32, Vec<u8>)> = None;
        let mut npe_sams: Vec<String> = Vec::new();

        for line in reader.lines() {
            let line = line.expect("read line");
            if line.starts_with('#') || line.is_empty() {
                continue;
            }
            let cols: Vec<&str> = line.split('\t').collect();
            match (cols.first().copied(), cols.get(1).copied()) {
                (Some("REF"), Some("rna_s6a_90534538")) => {
                    rna_ref = Some((
                        cols[2].to_string(),
                        cols[3].parse().expect("rna start"),
                        cols[4].parse().expect("rna end"),
                        cols[5].as_bytes().to_vec(),
                    ));
                }
                (Some("SAM"), Some("rna_s6a_90534538")) => {
                    let mut sc = cols[2..].to_vec();
                    sc.retain(|c| !c.starts_with("RG:Z:"));
                    rna_sams.push(sc.join("\t"));
                }
                (Some("REF"), Some("npe_tcov_140380287")) => {
                    npe_ref = Some((
                        cols[2].to_string(),
                        cols[3].parse().expect("npe start"),
                        cols[4].parse().expect("npe end"),
                        cols[5].as_bytes().to_vec(),
                    ));
                }
                (Some("SAM"), Some("npe_tcov_140380287")) => {
                    let mut sc = cols[2..].to_vec();
                    sc.retain(|c| !c.starts_with("RG:Z:"));
                    npe_sams.push(sc.join("\t"));
                }
                _ => {}
            }
        }

        let (rna_chr, rna_start, rna_end, rna_seq) = rna_ref.expect("rna_s6a_90534538 REF");
        let (npe_chr, npe_start, npe_end, npe_seq) = npe_ref.expect("npe_tcov_140380287 REF");
        assert_eq!(rna_sams.len(), 3);
        assert!(!npe_sams.is_empty());

        let parse_sam_records = |chr: &str, chr_end: u32, lines: &[String]| -> Vec<SamRecord> {
            let mut doc = format!("@HD\tVN:1.6\n@SQ\tSN:{chr}\tLN:{chr_end}\n");
            for l in lines {
                doc.push_str(l);
                doc.push('\n');
            }
            let mut rdr = noodles::sam::io::Reader::new(std::io::Cursor::new(doc.as_bytes()));
            let hdr = rdr.read_header().expect("SAM header");
            let mut out = Vec::with_capacity(lines.len());
            let mut raw = noodles::sam::Record::default();
            while rdr.read_record(&mut raw).expect("read SAM") > 0 {
                out.push(SamRecord::from_alignment_record(&raw, &hdr).expect("SamRecord"));
            }
            out
        };

        let rna_recs = parse_sam_records(&rna_chr, rna_end + 1_000, &rna_sams);
        let npe_recs = parse_sam_records(&npe_chr, npe_end + 1_000, &npe_sams);

        let mut ref_rna = Reference::new();
        ref_rna.loaded_regions.push(crate::reference::LoadedRegion {
            chr: rna_chr.clone(),
            sequence_start: rna_start,
            sequence_end: rna_end,
        });
        ref_rna.region_sequences.push(rna_seq);
        let reg_rna = Region {
            chr: rna_chr,
            start: Pos1(90_474_805),
            end: Pos1(90_554_400),
            gene: "NBN".to_string(),
            amplicon: None,
        };

        let run_rna = |compat: CompatProfile| {
            let cfg = Config {
                compat,
                ..Config::default()
            };
            let mut p = CigarParser::new(&ref_rna, &reg_rna, &cfg, false, 0, 0, 150);
            for r in &rna_recs {
                p.parse_cigar(r).expect("parse rna_s6a");
            }
            p.into_variation_data_unrebalanced()
        };

        let vd_rna_def = run_rna(COMPAT_VARDICTJAVA_1_8_3);
        let c_def = &vd_rna_def
            .non_insertion_variants
            .get(&90_534_538)
            .unwrap()
            .map["C"];
        assert_eq!((c_def.cnt, c_def.pmean), (2, 18.0));

        for compat in [CompatProfile::only_switch(45).unwrap(), COMPAT_OFF] {
            let vd_rna_sw = run_rna(compat);
            let c_sw = &vd_rna_sw
                .non_insertion_variants
                .get(&90_534_538)
                .unwrap()
                .map["C"];
            assert_eq!(
                (c_sw.cnt, c_sw.pmean),
                (2, 2.0),
                "Switch 46 must clamp tp=9 -> 1 on 1st base after un-anchored 59725N (4S8M59725N89M...)"
            );
            // Bilateral check BEFORE the un-anchored 59725N junction inside the 8M overhang:
            // `90474812` is the 8th base of `8M` (`rpe = 7`, 1 base before `59725N` at `j = 8`),
            // where unclamped `tp` was `8` (`pmean = 16.0` across 2 reads), clamped bilaterally to `1` (`pmean = 2.0`).
            let (_, pre_n_ref) = vd_rna_sw
                .non_insertion_variants
                .get(&90_474_812)
                .unwrap()
                .map
                .iter()
                .next()
                .unwrap();
            assert_eq!(
                (pre_n_ref.cnt, pre_n_ref.pmean),
                (2, 2.0),
                "Switch 46 must clamp tp bilaterally BEFORE un-anchored N inside 8M overhang too"
            );
        }

        // Falsification: NPE_tcov_toVars `chr7:140380287 C>G` inside anchored 93M internal exon
        // MUST preserve PMEAN > 40.0 under Switch 46 AND accumulate Welford (p_m2, q_m2) > 0.0!
        let mut ref_npe = Reference::new();
        ref_npe.loaded_regions.push(crate::reference::LoadedRegion {
            chr: npe_chr.clone(),
            sequence_start: npe_start,
            sequence_end: npe_end,
        });
        ref_npe.region_sequences.push(npe_seq);
        let reg_npe = Region {
            chr: npe_chr,
            start: Pos1(140_380_200),
            end: Pos1(140_380_400),
            gene: "BRAF".to_string(),
            amplicon: None,
        };
        let run_npe = |compat: CompatProfile| {
            let cfg = Config {
                compat,
                ..Config::default()
            };
            let mut p = CigarParser::new(&ref_npe, &reg_npe, &cfg, false, 0, 0, 150);
            for r in &npe_recs {
                if (r.flags & 0x400) == 0 {
                    p.parse_cigar(r).expect("parse npe_tcov");
                }
            }
            p.into_variation_data_unrebalanced()
        };
        let vd_npe_def = run_npe(COMPAT_VARDICTJAVA_1_8_3);
        let vd_npe_sw = run_npe(CompatProfile::only_switch(45).unwrap());
        let g_def = &vd_npe_def
            .non_insertion_variants
            .get(&140_380_287)
            .unwrap()
            .map["G"];
        let g_sw = &vd_npe_sw
            .non_insertion_variants
            .get(&140_380_287)
            .unwrap()
            .map["G"];
        assert!(
            g_sw.cnt >= 20,
            "expected >= 20 non-dup reads supporting chr7:140380287 C>G"
        );
        assert_eq!(
            (g_sw.cnt, g_sw.pmean, g_sw.qmean),
            (g_def.cnt, g_def.pmean, g_def.qmean),
            "anchored internal exon variant chr7:140380287 C>G must keep exact pmean/qmean under Switch 46"
        );
        assert!(
            g_sw.pmean / (g_sw.cnt as f64) > 35.0,
            "near-splice exonic TP chr7:140380287 C>G must keep PMEAN > 35.0, got {}",
            g_sw.pmean / (g_sw.cnt as f64)
        );
        assert!(
            g_def.p_m2 > 0.0 && g_def.q_m2 > 0.0,
            "Variation::push_pos_qual must populate Welford p_m2 ({}) and q_m2 ({}) > 0.0",
            g_def.p_m2,
            g_def.q_m2
        );

        // Verify all remaining inline `push_pos_qual` sites (`add_variation_for_matching_part`,
        // `add_variation_for_deletion`, `process_insertion` `hv`, and `ci == 1` `SoftClip + Insertion` `ttref`)
        // using verbatim `rna_s6a_90534538` / `npe_tcov_140380287` reads and real `HG002` `chr20:23748917` reads:
        let ins_ref_seq = b"CCACACATCCATGCACAGGCACACATGCTCCCATCCACCTCCCTGCACACACTGGCACAGGTGTGTACACACGTGCACCTTTCCACATGCACACCTACATGCACACCCCCCCATAAGTACATGAACACGTACACATCCATGCATACACGGCTCCCCACATACCCACCTGCACACACACACCCTCCAAACATGTGTAGGGCAGAGGCTGACACATACGCACCCCTCTGCAGTGCATGACTGGCCCGGGACCTGCATCAGGAACGTACCTTCTGCAGTTCTGGCTGTTCATGGAAGGCACAGGTGTCCAAGTTGGGCTGGGACTTGGTACATATGGTGCGGCCCACCTCTACG".to_vec();
        let mut ref_ins = Reference::new();
        ref_ins.loaded_regions.push(crate::reference::LoadedRegion {
            chr: "chr20".to_string(),
            sequence_start: 23_748_750,
            sequence_end: 23_748_750 + (ins_ref_seq.len() as u32) - 1,
        });
        ref_ins.region_sequences.push(ins_ref_seq);
        let reg_ins = Region {
            chr: "chr20".to_string(),
            start: Pos1(23_748_755),
            end: Pos1(23_749_090),
            gene: "HG002".to_string(),
            amplicon: None,
        };
        let cfg_w = Config {
            max_mismatches: 20,
            ..Config::default()
        };
        let mut p_w = CigarParser::new(&ref_ins, &reg_ins, &cfg_w, false, 0, 0, 250);
        for (qn, flg, st, cig, nm_v, sq, ql) in [
            ("D00360:95:H2YWMBCXX:2:1212:16685:100945", 83u16, 23_748_750u32, vec![(168, CigarKind::Match), (2, CigarKind::Insertion), (80, CigarKind::Match)], 9i32, b"CCACACATCCATGCACAGGCACACATGCTCCCATCCACCTCCCTGCACACACTGGCACAGGTGTGTACACACGTGCACCTTTCCACATGCACACCTACAGGCACACCCCTCCACAAGTACATGAACATGTACACATCCATGCATACATGACTCCCCACATACCCACCTACACACACACACACCCTCCAAACATGTGTAGGGCAGAGGCTGACACATACGCACCCCTCTGCAGTGCATGACTGGCCCGGGA".as_slice(), b"HHFG6FEGHEHG@@-@@FFHEHHH@GCHHHEGB8?B-HIHHFF?GIHGHHGFFHIIHHFHGHHHGAFECGDCCHHHIIHHFEEC<EFHGHHIHEHG?HHHEE<HHHHHGC=IIHHEHIIHHEHIIHEHFHHIIIHHHHHHIHG@GIHF<HIEIIHHFHHFDIHHCEHHHHFHDGFGHGCHEIHH@EFEHGHEHGHHGHIIGIIHHGHIHIIHHIIIIIIIHHHIIHIIHIIIIIIGIIHIIIGHIDDDDD".as_slice()),
            ("D00360:95:H2YWMBCXX:2:2208:13767:3615", 163, 23_748_768, vec![(150, CigarKind::Match), (2, CigarKind::Insertion), (98, CigarKind::Match)], 12, b"GCACACATGCTCCCATCCACCTCCCTGCACACACTGGCACAGGTGTGTACACACGTGCACCTTTCCACATGCACACCTACAGGCACACCCCTCCACAAGTACATGAACATGTACACATCCATGCATACATGACTCCCCACATACCCACCTACACACACACACACCCTCCAAACATCTGTAGGGCAGAGGCTGACACCTACGCACCCCTCTGCAGCGCATGACTGGCCCGGGACCTGCATCAGGAACGTAC", b"DDDACIIIIIIIHIIHIIIHIFHHIIGHHFHIEHHHCHHGHF?F1<GHFIIGIIHHHGIIIEEHHGIIIECECHIFH?@HH?G?GEHHIGH<EHHIIGIHF@GGEEECGFG1<FFGHEHHII?FHHHIEHGCFGHIHHHICH?GCE?GHGHICCF=0E0EHCC@EHGG//<DFG//<F<<<</DE7@--CF.7CH.9.88BC@>,@C--6.A.8-6>,6E-6.-6A-A>++>+6--46---6-6-64F-4"),
            ("HISEQ1:93:H2YHMBCXX:2:2104:2949:14914", 83, 23_748_841, vec![(1, CigarKind::SoftClip), (77, CigarKind::Match), (2, CigarKind::Insertion), (167, CigarKind::Match), (3, CigarKind::SoftClip)], 9, b"CCACCTACAGGCACACCCCTCCACAAGTACATGAACATGTACACATCCATGCATACATGACTCCCCACATACCCACCTACACACACACACACCCTCCAAACATGTGTAGGGCAGAGGCTGACACATACGCACCCCTCTGCAGTGCATGACTGGCCCGGGACCTGCATCAGGAACGTACCTTCTGCAGTTCTGGCTGTTCATGGAAGGCACAGGTGTCCAAGTTGGGCTGGGACTTGGTACATATGGTTCG", b"-@68-6-EEH@@5>-ID@.6-8.88...BA8.A.@G.?G?HIHHGAE?HFGHAF.F.;?A?=HCCE@D.:-CEC<</</C/DDF<</<<</GHG@DD?D<HFH@GE@EEHF?@EEHEIHIHHE@DGCHHDCIHHHFIIIHFEHEEHHEHIHHHDDHFHIIGHHHEIIIIIIHHFHGGIIGIIGHIIIHIGIIIHIIIGHHIIIIIHHGHIIHIIHHIIIIIIIIIIGIGIIIIIIIIIIIGIIHIDDDDD"),
            ("D00360:95:H2YWMBCXX:1:1212:3679:94239", 147, 23_748_850, vec![(3, CigarKind::SoftClip), (68, CigarKind::Match), (2, CigarKind::Insertion), (177, CigarKind::Match)], 9, b"CAGGCACACCCCTCCACAAGTACATGAACATGTACACATCCATGCATACATGACTCCCCACATACCCACCTACACACACACACACCCTCCAAACATGTGTAGGGCAGAGGCTGACACATACGCACCCCTCTGCAGTGCATGACTGGCCCGGGACCTGCATCAGGAACGTACCTTCTGCAGTTCTGGCTGTTCATGGAAGGCACAGGTGTCCAAGTTGGGCTGGGACTTGGTACATATGGTTCGGCCCACC", b"6-6@@6+-6+G@-@----6--66--@-HG@.A6HHHHF@GA6?CH?EEGB.CB>6CFCHGB.@CHFEFFGBAD.HHHEHDEED<GIHHHHGC<CHGIHIHIIIGIIHEHHHHIHIIGEEHIIIHIIHHEHIIIIHIIIHCHEIIIIHHCIHHHHIIIIIIHIIIIIIIIHIIGHIGIIIIIIIIHGIIIIIHIIIIIIIIIHIIIIIIIHIIIIIIIIIGIIGIIIIIIIIIIIIIIIIIIIIIIDCDDC"),
        ] {
            let rspan: u32 = cig.iter().filter(|&&(_, k)| k == CigarKind::Match).map(|&(l, _)| l).sum();
            p_w.parse_cigar(&SamRecord {
                name: qn.as_bytes().to_vec(),
                flags: flg,
                reference_name: Some("chr20".to_string()),
                alignment_start: Some(Pos1(st)),
                alignment_end: Some(Pos1(st + rspan - 1)),
                mapping_quality: Some(60),
                cigar: cig,
                sequence: sq.to_vec(),
                quality_scores: ql.to_vec(),
                nm: Some(nm_v),
                ..SamRecord::default()
            }).expect("parse HG002 ins read");
        }
        let vd_w = p_w.into_variation_data_unrebalanced();
        let amp_ins = &vd_w.insertion_variants.get(&23_748_917).unwrap().map["+AC&A"];
        let plain_ins = &vd_w.insertion_variants.get(&23_748_917).unwrap().map["+AC"];
        assert!(
            amp_ins.p_m2 > 0.0 && amp_ins.q_m2 > 0.0,
            "add_variation_for_matching_part (+AC&A) must accumulate Welford p_m2/q_m2 > 0.0"
        );
        assert!(
            plain_ins.p_m2 > 0.0 && plain_ins.q_m2 > 0.0,
            "process_insertion (+AC) must accumulate Welford p_m2/q_m2 > 0.0"
        );
    }

    /// Real-data provenance: `fixtures/v120/v120_real_loci.tsv.gz` `rna_s6a_90534538`
    /// (`MCF7` HISAT2 `chr8:90474805..90554400` spliced alignment spanning `chr8:90534538 T>C`).
    #[test]
    fn wave8_switch46_cum_rpe_deduplicates_consecutive_skips_and_counts_outer_deletion_next_to_intron(
    ) {
        use crate::config::COMPAT_OFF;
        use flate2::read::GzDecoder;
        use std::io::{BufRead, BufReader};
        use std::path::Path;

        let gz_path =
            Path::new(env!("CARGO_MANIFEST_DIR")).join("../../fixtures/v120/v120_real_loci.tsv.gz");
        let reader = BufReader::new(GzDecoder::new(std::fs::File::open(&gz_path).unwrap()));
        let mut rna_ref: Option<(String, u32, u32, Vec<u8>)> = None;
        let mut rna_sam_line: Option<String> = None;
        for line in reader.lines() {
            let line = line.unwrap();
            let cols: Vec<&str> = line.split('\t').collect();
            match (cols.first().copied(), cols.get(1).copied()) {
                (Some("REF"), Some("rna_s6a_90534538")) => {
                    rna_ref = Some((
                        cols[2].to_string(),
                        cols[3].parse().unwrap(),
                        cols[4].parse().unwrap(),
                        cols[5].as_bytes().to_vec(),
                    ));
                }
                (Some("SAM"), Some("rna_s6a_90534538")) if rna_sam_line.is_none() => {
                    let mut sc = cols[2..].to_vec();
                    sc.retain(|c| !c.starts_with("RG:Z:"));
                    rna_sam_line = Some(sc.join("\t"));
                }
                _ => {}
            }
        }
        let (chr, s1, e1, seq) = rna_ref.unwrap();
        let sam_doc = format!(
            "@HD\tVN:1.6\n@SQ\tSN:{chr}\tLN:{}\n{}\n",
            e1 + 1_000,
            rna_sam_line.unwrap()
        );
        let mut rdr = noodles::sam::io::Reader::new(std::io::Cursor::new(sam_doc.as_bytes()));
        let hdr = rdr.read_header().unwrap();
        let mut raw = noodles::sam::Record::default();
        assert!(rdr.read_record(&mut raw).unwrap() > 0);
        let base_rec = SamRecord::from_alignment_record(&raw, &hdr).unwrap();

        let mut ref_rna = Reference::new();
        ref_rna.loaded_regions.push(crate::reference::LoadedRegion {
            chr: chr.clone(),
            sequence_start: s1,
            sequence_end: e1,
        });
        ref_rna.region_sequences.push(seq);
        let reg_rna = Region {
            chr,
            start: Pos1(90_474_805),
            end: Pos1(90_554_400),
            gene: "NBN".to_string(),
            amplicon: None,
        };
        let cfg = Config {
            compat: COMPAT_OFF,
            ..Config::default()
        };

        // (a) Consecutive `Skip` ops (`30000N` + `29725N` replacing `59725N`) must push `cum_rpe = 8` ONCE:
        let mut multi_skip_rec = base_rec.clone();
        multi_skip_rec.cigar = vec![
            (4, CigarKind::SoftClip),
            (8, CigarKind::Match),
            (30_000, CigarKind::Skip),
            (29_725, CigarKind::Skip),
            (89, CigarKind::Match),
            (19_724, CigarKind::Skip),
            (46, CigarKind::Match),
            (2, CigarKind::SoftClip),
        ];
        let mut p_multi = CigarParser::new(&ref_rna, &reg_rna, &cfg, false, 0, 0, 150);
        p_multi.parse_cigar(&multi_skip_rec).unwrap();
        assert_eq!(
            p_multi.scratch_unanchored_n,
            vec![8],
            "consecutive Skip ops must deduplicate identical cum_rpe entries"
        );

        // (b) Under `-k 0` (`realign: 0`), a leading `Deletion` (`idx == 0`) adjacent to `Skip`
        // (`2D59725N89M19724N46M2S`) reaches `process_deletion` untouched and advances `read_pos_exc`
        // by 2, so `cum_rpe` must record `2` (clamping 1st base of 89M at `90534538` to `tp = 1`):
        let cfg_k0 = Config { realign: 0, ..cfg };
        let mut lead_del_rec = base_rec;
        lead_del_rec.alignment_start = Some(Pos1(90_474_813));
        lead_del_rec.sequence = lead_del_rec.sequence[12..].to_vec();
        lead_del_rec.quality_scores = lead_del_rec.quality_scores[12..].to_vec();
        lead_del_rec.cigar = vec![
            (2, CigarKind::Deletion),
            (59_725, CigarKind::Skip),
            (89, CigarKind::Match),
            (19_724, CigarKind::Skip),
            (46, CigarKind::Match),
            (2, CigarKind::SoftClip),
        ];
        let mut p_del = CigarParser::new(&ref_rna, &reg_rna, &cfg_k0, false, 0, 0, 150);
        p_del.parse_cigar(&lead_del_rec).unwrap();
        assert_eq!(
            p_del.scratch_unanchored_n,
            vec![2],
            "leading Deletion next to Skip must advance cum_rpe by dlen=2"
        );
        let vd_del = p_del.into_variation_data_unrebalanced();
        let c_lead = &vd_del.non_insertion_variants.get(&90_534_538).unwrap().map["C"];
        assert_eq!(
            (c_lead.cnt, c_lead.pmean),
            (1, 1.0),
            "1st base after 2D59725N must clamp tp to 1.0, got {}",
            c_lead.pmean
        );
    }

    /// Real-data provenance: `fixtures/v120/v120_real_loci.tsv.gz` (`tp53_r248q` GRCh38 `chr17:7673700-7674500`
    /// FASTA + real `SRR6109255` `fgumi` duplex consensus read `PF1:54791` carrying `cD`/`aD`/`bD`/`ad`/`bd`/`ae`/`be`/`ac`/`bc`,
    /// mirroring `SRR6109262` single-strand overhang `ad==0 || bd==0` when `aD>=1 && bD>=1` and `SRR6109255` `ad=66,bd=31,be=1`).
    #[test]
    fn task31_switch42_per_base_duplex_overhang_guard_and_span_demotion() {
        use std::io::BufRead;
        let gz_path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../../fixtures/v120/v120_real_loci.tsv.gz");
        let gz = flate2::read::GzDecoder::new(std::fs::File::open(&gz_path).unwrap());
        let mut ref_row: Option<(u32, Vec<u8>)> = None;
        let mut fwd_sam: Option<String> = None;
        for line in std::io::BufReader::new(gz).lines().map_while(Result::ok) {
            if let Some(rest) = line.strip_prefix("REF\ttp53_r248q\t") {
                let cols: Vec<&str> = rest.split('\t').collect();
                ref_row = Some((cols[1].parse().unwrap(), cols[3].as_bytes().to_vec()));
            } else if let Some(rest) = line.strip_prefix("SAM\ttp53_r248q_tumor\t") {
                let flag: u16 = rest.split('\t').nth(1).unwrap().parse().unwrap();
                if (flag & 0x10) == 0 && fwd_sam.is_none() {
                    fwd_sam = Some(rest.to_string());
                }
            }
        }
        let (ref_start, ref_bytes) = ref_row.expect("tp53_r248q REF");
        let ref_end = ref_start + (ref_bytes.len() as u32) - 1;
        let sam_line = fwd_sam.expect("forward duplex SAM");

        let mut reference = Reference::new();
        reference
            .loaded_regions
            .push(crate::reference::LoadedRegion {
                chr: "chr17".to_string(),
                sequence_start: ref_start,
                sequence_end: ref_end,
            });
        reference.region_sequences.push(ref_bytes);
        let region = Region {
            chr: "chr17".to_string(),
            start: Pos1(ref_start),
            end: Pos1(ref_end),
            gene: String::new(),
            amplicon: None,
        };

        let decode_sam = |tags: &str| -> SamRecord {
            let base_cols: Vec<&str> = sam_line.split('\t').take(11).collect();
            let sam_txt = format!(
                "@HD\tVN:1.6\n@SQ\tSN:chr17\tLN:83257441\n{}\t{}\n",
                base_cols.join("\t"),
                tags
            );
            let mut reader =
                noodles::sam::io::Reader::new(std::io::Cursor::new(sam_txt.as_bytes()));
            let hdr = reader.read_header().unwrap();
            let raw = reader.records().next().unwrap().unwrap();
            let mut rec = SamRecord::new();
            rec.fill_from_alignment_record(&raw, &hdr).unwrap();
            rec
        };

        let base_rec = decode_sam("NM:i:3\tcD:i:97\taD:i:66\tbD:i:31");
        let seq_len = base_rec.sequence.len();
        let aln_start = base_rec.alignment_start.unwrap().0 as i32;
        // Find the real interior somatic SNV base in this tumor duplex read (`chr17:7674089 A>C`, `qpos=101`).
        let (var_qpos, var_pos, var_allele) = (10..seq_len.saturating_sub(10))
            .find_map(|q| {
                let p = aln_start + (q as i32);
                let qb = base_rec.sequence[q];
                let rb = reference.get_base("chr17", p as u32)?;
                (qb != b'N' && qb != rb).then(|| (q, p, String::from_utf8(vec![qb]).unwrap()))
            })
            .expect("real somatic SNV on tp53_r248q_tumor read");

        let cfg = Config {
            compat: crate::config::COMPAT_OFF,
            ..Config::default()
        };

        // Case 1 (`SRR6109262` falsification): read has `aD=66, bD=31` (`duplex_both_strands == true`),
        // EXCEPT at `var_qpos` the mate overhung (`ad=66, bd=0`). Must demote `var_pos` to physical `F1R2`
        // (`duplex_cnt == 0, f1r2 == 1`)!
        let mut ad_vec = vec![66u16; seq_len];
        let mut bd_vec = vec![31u16; seq_len];
        bd_vec[var_qpos] = 0;
        let ae_vec = vec![0u16; seq_len];
        let mut be_vec = vec![0u16; seq_len];
        let fmt_u16 = |k: &str, v: &[u16]| -> String {
            format!(
                "{k}:B:S,{}",
                v.iter().map(u16::to_string).collect::<Vec<_>>().join(",")
            )
        };
        let overhang_rec = decode_sam(&format!(
            "NM:i:3\tcD:i:97\taD:i:66\tbD:i:31\t{}\t{}\t{}\t{}",
            fmt_u16("ad", &ad_vec),
            fmt_u16("bd", &bd_vec),
            fmt_u16("ae", &ae_vec),
            fmt_u16("be", &be_vec),
        ));
        let mut p1 = CigarParser::new(&reference, &region, &cfg, false, 0, 0, 300);
        p1.parse_cigar(&overhang_rec).unwrap();
        let vd1 = p1.into_variation_data_unrebalanced();
        let v_overhang = &vd1.non_insertion_variants.get(&var_pos).unwrap().map[&var_allele];
        assert_eq!(
            (v_overhang.duplex_cnt, v_overhang.f1r2 + v_overhang.f2r1),
            (0, 1),
            "ad==0||bd==0 mate overhang must demote duplex_cnt to 0 even when aD>=1 && bD>=1"
        );

        // Case 2 (`SRR6109255` positive): `ad=66, bd=31, be=1` (`be/bd = 3.23% <= 5%`) preserves `duplex_cnt == 1`.
        bd_vec[var_qpos] = 31;
        be_vec[var_qpos] = 1;
        let clean_dup_rec = decode_sam(&format!(
            "NM:i:3\tcD:i:97\taD:i:66\tbD:i:31\t{}\t{}\t{}\t{}",
            fmt_u16("ad", &ad_vec),
            fmt_u16("bd", &bd_vec),
            fmt_u16("ae", &ae_vec),
            fmt_u16("be", &be_vec),
        ));
        let mut p2 = CigarParser::new(&reference, &region, &cfg, false, 0, 0, 300);
        p2.parse_cigar(&clean_dup_rec).unwrap();
        let vd2 = p2.into_variation_data_unrebalanced();
        let v_clean = &vd2.non_insertion_variants.get(&var_pos).unwrap().map[&var_allele];
        assert_eq!(
            (v_clean.duplex_cnt, v_clean.f1r2 + v_clean.f2r1),
            (1, 0),
            "ad=66,bd=31,be=1 (3.23% <= 5%) must preserve DuplexBalanced (duplex_cnt=1)"
        );

        // Case 3: `ad=10, bd=10, be=1` (`be/bd = 10% > 5%`) and discordant `ac != bc` both demote!
        ad_vec[var_qpos] = 10;
        bd_vec[var_qpos] = 10;
        be_vec[var_qpos] = 1;
        let noisy_rec = decode_sam(&format!(
            "NM:i:3\tcD:i:20\taD:i:10\tbD:i:10\t{}\t{}\t{}\t{}",
            fmt_u16("ad", &ad_vec),
            fmt_u16("bd", &bd_vec),
            fmt_u16("ae", &ae_vec),
            fmt_u16("be", &be_vec),
        ));
        let mut p3 = CigarParser::new(&reference, &region, &cfg, false, 0, 0, 300);
        p3.parse_cigar(&noisy_rec).unwrap();
        let vd3 = p3.into_variation_data_unrebalanced();
        assert_eq!(
            vd3.non_insertion_variants.get(&var_pos).unwrap().map[&var_allele].duplex_cnt,
            0,
            "be/bd = 1/10 = 10% > 5% must demote duplex_cnt to 0"
        );

        be_vec[var_qpos] = 0;
        let ac_str = String::from_utf8(base_rec.sequence.clone()).unwrap();
        let mut bc_bytes = base_rec.sequence.clone();
        bc_bytes[var_qpos] = if bc_bytes[var_qpos] == b'A' {
            b'T'
        } else {
            b'A'
        };
        let bc_str = String::from_utf8(bc_bytes).unwrap();
        let discord_ab_rec = decode_sam(&format!(
            "NM:i:3\tcD:i:20\taD:i:10\tbD:i:10\tac:Z:{ac_str}\tbc:Z:{bc_str}\t{}\t{}\t{}\t{}",
            fmt_u16("ad", &ad_vec),
            fmt_u16("bd", &bd_vec),
            fmt_u16("ae", &ae_vec),
            fmt_u16("be", &be_vec),
        ));
        let mut p4 = CigarParser::new(&reference, &region, &cfg, false, 0, 0, 300);
        p4.parse_cigar(&discord_ab_rec).unwrap();
        let vd4 = p4.into_variation_data_unrebalanced();
        assert_eq!(
            vd4.non_insertion_variants.get(&var_pos).unwrap().map[&var_allele].duplex_cnt,
            0,
            "ac[qpos] != bc[qpos] must demote duplex_cnt to 0"
        );

        // Case 4: Read-level DRAGEN `XV:i:8` + `XW:i:6` fallback promotes ONLY when `ad`/`bd` are absent.
        let dragen_rec = decode_sam("NM:i:3\tXV:i:8\tXW:i:6");
        let mut p5 = CigarParser::new(&reference, &region, &cfg, false, 0, 0, 300);
        p5.parse_cigar(&dragen_rec).unwrap();
        let vd5 = p5.into_variation_data_unrebalanced();
        assert_eq!(
            vd5.non_insertion_variants.get(&var_pos).unwrap().map[&var_allele].duplex_cnt,
            1,
            "DRAGEN XV>=1 && XW>=1 must promote to DuplexBalanced when ad/bd are absent"
        );
    }

    /// Real-data provenance:
    /// - `GRCh38.d1.vd1.fa` `chr13:28033853-28034320` (*FLT3* exon 14-15, `468 bp`) and verbatim
    ///   `120 bp` primary wild-type read + Phred+33 quality profile from `C08-D3` AML
    ///   `SRR15006484` (`C08-D3_AML_ITDpos_bwa_SRR15006484.cram`, `m0_itd_calr.json`).
    #[test]
    fn sv_mode_new_engine_gates_proper_pair_and_short_tlen_duplication_clusters() {
        use crate::config::{SvMode, COMPAT_OFF};

        const FLT3_REF_468: &[u8] = b"GCATCTTTGTTGCTGTCCTTCCACTATACTGTACCTTTCAGCATTTTGACGGCAACCTGGATTGAGACTCCTGTTTTGCTAATTCCATAAGCTGTTGCGTTCATCACTTTTCCAAAAGCACCTGATCCTAGTACCTTCCCTGCAAAGACAAATGGTGAGTACGTGCATTTTAAAGATTTTCCAATGGAAAAGAAATGCTGCAGAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTACCATCTGTAGCTGGCTTTCATACCTAAATTGCTTCAGAGATGAAATGATGAGTCAGTTAGGAATAGGCAGTTCTGCAGATAGAGGAAAGAATAATGAATTTTTACCTTTGCTTTTACCTTTTTGTACTTGTGACAAA";
        // Verbatim 120-bp Phred+33 quality profile from `SRR15006484` (`chr13:28033853..`, `RL=120`).
        const WT_120_QUAL_ASCII: &[u8] = b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEE";
        // Align onto `FLT3_REF_468[..120]` (`chr13:28033853-28033972`) using exact reference slice at pos 1..=120
        // and real `SRR15006484` Phred+33 qualities so `NM == 0`.
        let aligned_120_seq = FLT3_REF_468[..120].to_vec();
        let aligned_120_hi_seq = FLT3_REF_468[300..420].to_vec();

        let mut reference = Reference::new();
        let mut ref_1based = vec![b'N'];
        ref_1based.extend_from_slice(FLT3_REF_468);
        reference
            .reference_sequences
            .insert("chr13".to_string(), ref_1based);
        reference
            .loaded_regions
            .push(crate::reference::LoadedRegion {
                chr: "chr13".to_string(),
                sequence_start: 1,
                sequence_end: FLT3_REF_468.len() as u32,
            });
        let region = Region {
            chr: "chr13".to_string(),
            start: Pos1(1),
            end: Pos1(FLT3_REF_468.len() as u32),
            gene: "FLT3".to_string(),
            amplicon: None,
        };

        let mk_fdup = |flags_extra: u16, tlen: i32| SamRecord {
            name: b"srr15006484_fdup".to_vec(),
            // Forward read (`read_dir_num = 1`), reverse mate (`0x20` -> `mate_dir_num = -1`), negative TLEN -> `svfdup`.
            flags: 0x0001 | 0x0020 | 0x0040 | flags_extra,
            reference_name: Some("chr13".to_string()),
            alignment_start: Some(Pos1(301)),
            alignment_end: Some(Pos1(420)),
            mapping_quality: Some(60),
            cigar: vec![(120, CigarKind::Match)],
            sequence: aligned_120_hi_seq.clone(),
            quality_scores: WT_120_QUAL_ASCII.to_vec(),
            mate_reference_name: Some("=".to_string()),
            mate_alignment_start: Some(Pos1(1)),
            template_length: tlen,
            nm: Some(0),
            mq: Some(60),
            ..SamRecord::default()
        };
        let mk_rdup = |flags_extra: u16, tlen: i32| SamRecord {
            name: b"srr15006484_rdup".to_vec(),
            // Reverse read (`0x10` -> `read_dir_num = -1`), forward mate (`mate_dir_num = 1`), positive TLEN -> `svrdup`.
            flags: 0x0001 | 0x0010 | 0x0080 | flags_extra,
            reference_name: Some("chr13".to_string()),
            alignment_start: Some(Pos1(1)),
            alignment_end: Some(Pos1(120)),
            mapping_quality: Some(60),
            cigar: vec![(120, CigarKind::Match)],
            sequence: aligned_120_seq.clone(),
            quality_scores: WT_120_QUAL_ASCII.to_vec(),
            mate_reference_name: Some("=".to_string()),
            mate_alignment_start: Some(Pos1(301)),
            template_length: tlen,
            nm: Some(0),
            mq: Some(60),
            ..SamRecord::default()
        };

        // 1. Legacy mode (`SvMode::Legacy`): proper-pair (`0x0002`), short `|TLEN| <= 120`, and
        //    discordant `|TLEN| > 120` ALL populate `svfdup` and `svrdup` (100% VarDictJava v1.8.3 parity).
        for (flags_extra, f_tlen, r_tlen) in [
            (0x0002u16, -420, 420),
            (0x0000u16, -120, 120),
            (0x0000u16, -80, 80),
            (0x0000u16, -121, 121),
        ] {
            let cfg_legacy = Config {
                sv_mode: SvMode::Legacy,
                ..Config::default()
            };
            let mut parser = CigarParser::new(&reference, &region, &cfg_legacy, false, 0, 0, 120);
            parser.parse_cigar(&mk_fdup(flags_extra, f_tlen)).unwrap();
            parser.parse_cigar(&mk_rdup(flags_extra, r_tlen)).unwrap();
            assert_eq!(
                parser.sv_structures.svfdup.len(),
                1,
                "Legacy must retain svfdup for flags_extra=0x{flags_extra:x}, tlen={f_tlen}"
            );
            assert_eq!(
                parser.sv_structures.svrdup.len(),
                1,
                "Legacy must retain svrdup for flags_extra=0x{flags_extra:x}, tlen={r_tlen}"
            );
        }

        // 2. New unified SV engine (`Local`, `Graph`, `Full`):
        //    - `parse_cigar` skips `prepare_sv_structures_for_analysis` altogether so dead legacy
        //      cluster vectors are never allocated on discordant deep panels (`#105 S9`).
        //    - Direct `prepare_sv_structures_for_analysis` still gates proper-pair (`0x0002`) and
        //      short `|TLEN| <= eff_max_rl` (`120`) only when `sv_mode.is_new_engine() && !no_sv`.
        for mode in [SvMode::Local, SvMode::Graph, SvMode::Full] {
            let cfg_new = Config {
                sv_mode: mode,
                compat: COMPAT_OFF,
                ..Config::default()
            };
            let mut parser_via_parse =
                CigarParser::new(&reference, &region, &cfg_new, false, 0, 0, 120);
            parser_via_parse
                .parse_cigar(&mk_fdup(0x0000, -121))
                .unwrap();
            parser_via_parse.parse_cigar(&mk_rdup(0x0000, 420)).unwrap();
            assert!(
                parser_via_parse.sv_structures.svfdup.is_empty()
                    && parser_via_parse.sv_structures.svrdup.is_empty(),
                "{mode} parse_cigar must skip prepare_sv_structures_for_analysis completely"
            );

            for (flags_extra, f_tlen, r_tlen) in [
                (0x0002u16, -420, 420),
                (0x0002u16, -80, 80),
                (0x0000u16, -120, 120),
                (0x0000u16, -80, 80),
            ] {
                let mut parser = CigarParser::new(&reference, &region, &cfg_new, false, 0, 0, 120);
                let f_rec = mk_fdup(flags_extra, f_tlen);
                let r_rec = mk_rdup(flags_extra, r_tlen);
                parser.prepare_sv_structures_for_analysis(
                    &f_rec,
                    &f_rec.quality_scores,
                    0,
                    false,
                    false,
                    classify_read_orientation(&f_rec, &cfg_new),
                    301,
                    120,
                    &f_rec.cigar,
                );
                parser.prepare_sv_structures_for_analysis(
                    &r_rec,
                    &r_rec.quality_scores,
                    0,
                    true,
                    true,
                    classify_read_orientation(&r_rec, &cfg_new),
                    1,
                    120,
                    &r_rec.cigar,
                );
                assert!(
                    parser.sv_structures.svfdup.is_empty(),
                    "{mode} must skip svfdup for flags_extra=0x{flags_extra:x}, tlen={f_tlen}"
                );
                assert!(
                    parser.sv_structures.svrdup.is_empty(),
                    "{mode} must skip svrdup for flags_extra=0x{flags_extra:x}, tlen={r_tlen}"
                );
            }

            let mut parser_disc = CigarParser::new(&reference, &region, &cfg_new, false, 0, 0, 120);
            let f_disc = mk_fdup(0x0000, -121);
            let r_disc = mk_rdup(0x0000, 420);
            parser_disc.prepare_sv_structures_for_analysis(
                &f_disc,
                &f_disc.quality_scores,
                0,
                false,
                false,
                classify_read_orientation(&f_disc, &cfg_new),
                301,
                120,
                &f_disc.cigar,
            );
            parser_disc.prepare_sv_structures_for_analysis(
                &r_disc,
                &r_disc.quality_scores,
                0,
                true,
                true,
                classify_read_orientation(&r_disc, &cfg_new),
                1,
                120,
                &r_disc.cigar,
            );
            assert_eq!(
                parser_disc.sv_structures.svfdup.len(),
                1,
                "{mode} must retain non-proper-pair |TLEN| > max_rl in svfdup"
            );
            assert_eq!(
                parser_disc.sv_structures.svrdup.len(),
                1,
                "{mode} must retain non-proper-pair |TLEN| > max_rl in svrdup"
            );

            let cfg_nosv = Config {
                sv_mode: mode,
                no_sv: true,
                compat: COMPAT_OFF,
                ..Config::default()
            };
            let mut parser_nosv =
                CigarParser::new(&reference, &region, &cfg_nosv, false, 0, 0, 120);
            let f_pp = mk_fdup(0x0002, -420);
            parser_nosv.prepare_sv_structures_for_analysis(
                &f_pp,
                &f_pp.quality_scores,
                0,
                false,
                false,
                classify_read_orientation(&f_pp, &cfg_nosv),
                301,
                120,
                &f_pp.cigar,
            );
            assert_eq!(
                parser_nosv.sv_structures.svfdup.len(),
                1,
                "{mode} with no_sv=true must not activate new-engine svfdup gate"
            );
        }
    }

    /// Real-data provenance: mirrors `HG002.GRCh38.2x250.bam` `chr21:17432509`
    /// (`D00360:97:H2YVMBCXX:1:2210:17516:26337`, `163`, `142M61I46M1S`, `PNEXT=17432500`,
    /// paired with soft-clipped reverse mate `83`, `8S242M` at `17432500`).
    #[test]
    fn overlap_u_rescues_unmatched_ge_50bp_fwd_insertion_without_double_counting() {
        let mut ref_seq = vec![b'A'; 400];
        // Make bases non-homopolymer around insertion anchor (pos 142) to prevent left-shift ambiguity.
        for (i, b) in ref_seq.iter_mut().enumerate() {
            *b = match i % 4 {
                0 => b'A',
                1 => b'C',
                2 => b'G',
                _ => b'T',
            };
        }
        let mut reference = crate::reference::Reference::new();
        reference
            .loaded_regions
            .push(crate::reference::LoadedRegion {
                chr: "chr21".to_string(),
                sequence_start: 1,
                sequence_end: 400,
            });
        reference
            .reference_sequences
            .insert("chr21".to_string(), ref_seq.clone());
        reference.region_sequences.push(ref_seq.clone());
        let region = Region {
            chr: "chr21".to_string(),
            start: Pos1(1),
            end: Pos1(400),
            gene: "TEST".to_string(),
            amplicon: None,
        };
        let ins_61: Vec<u8> =
            b"GAAAGAAAGAAAGAAAGAAAGAAAGAAAGAAAGAAAGAAAGAAAGAAAGAAAGAAAGAAAG".to_vec();
        assert_eq!(ins_61.len(), 61);
        let ins_20: Vec<u8> = ins_61[..20].to_vec();

        let mk_fwd_ins = |name: &[u8], ins: &[u8], rev_pos: u32| {
            let mut seq = Vec::new();
            seq.extend_from_slice(&ref_seq[10..150]); // 140M starting at pos 11 -> covers 11..=150
            seq.extend_from_slice(ins);
            seq.extend_from_slice(&ref_seq[150..200]); // 50M covering 151..=200
            let qlen = seq.len();
            SamRecord {
                name: name.to_vec(),
                flags: 163, // paired, proper, mate rev, R2
                reference_name: Some("chr21".to_string()),
                alignment_start: Some(Pos1(11)),
                alignment_end: Some(Pos1(200)),
                mapping_quality: Some(60),
                cigar: vec![
                    (140, CigarKind::Match),
                    (ins.len() as u32, CigarKind::Insertion),
                    (50, CigarKind::Match),
                ],
                sequence: seq,
                quality_scores: vec![b'I'; qlen],
                mate_reference_name: Some("=".to_string()),
                mate_alignment_start: Some(Pos1(rev_pos)),
                template_length: 250,
                nm: Some(0),
                mq: Some(60),
                ..SamRecord::default()
            }
        };
        let mk_rev_clip = |name: &[u8], rev_pos: u32| {
            let mut seq = vec![b'C'; 8]; // 8S soft-clipped overhang
            let m_start0 = (rev_pos - 1) as usize;
            seq.extend_from_slice(&ref_seq[m_start0..m_start0 + 140]);
            let qlen = seq.len();
            SamRecord {
                name: name.to_vec(),
                flags: 83, // paired, proper, rev, R1
                reference_name: Some("chr21".to_string()),
                alignment_start: Some(Pos1(rev_pos)),
                alignment_end: Some(Pos1(rev_pos + 139)),
                mapping_quality: Some(60),
                cigar: vec![(8, CigarKind::SoftClip), (140, CigarKind::Match)],
                sequence: seq,
                quality_scores: vec![b'I'; qlen],
                mate_reference_name: Some("=".to_string()),
                mate_alignment_start: Some(Pos1(11)),
                template_length: -250,
                nm: Some(0),
                mq: Some(60),
                ..SamRecord::default()
            }
        };
        let mk_rev_with_ins = |name: &[u8], ins: &[u8], rev_pos: u32| {
            let m_start0 = (rev_pos - 1) as usize;
            let left_m = (151 - rev_pos) as usize;
            let mut seq = Vec::new();
            seq.extend_from_slice(&ref_seq[m_start0..m_start0 + left_m]);
            seq.extend_from_slice(ins);
            seq.extend_from_slice(&ref_seq[150..220]);
            let qlen = seq.len();
            SamRecord {
                name: name.to_vec(),
                flags: 83,
                reference_name: Some("chr21".to_string()),
                alignment_start: Some(Pos1(rev_pos)),
                alignment_end: Some(Pos1(220)),
                mapping_quality: Some(60),
                cigar: vec![
                    (left_m as u32, CigarKind::Match),
                    (ins.len() as u32, CigarKind::Insertion),
                    (70, CigarKind::Match),
                ],
                sequence: seq,
                quality_scores: vec![b'I'; qlen],
                mate_reference_name: Some("=".to_string()),
                mate_alignment_start: Some(Pos1(11)),
                template_length: -250,
                nm: Some(0),
                mq: Some(60),
                ..SamRecord::default()
            }
        };

        let ins_key = format!("+{}", std::str::from_utf8(&ins_61).unwrap());
        let ins_20_key = format!("+{}", std::str::from_utf8(&ins_20).unwrap());
        let mut cfg = Config {
            compat: crate::config::COMPAT_OFF,
            sv_mode: crate::config::SvMode::Local,
            unique_mode_alignment_enabled: true,
            ..Config::default()
        };

        // 1. Unmatched 61I forward mate + soft-clipped reverse mate -> rescued (cnt==1, fwd==1, rev==0).
        let mut p1 = CigarParser::new(&reference, &region, &cfg, false, 0, 0, 260);
        p1.parse_cigar(&mk_fwd_ins(b"q_unmatched", &ins_61, 120))
            .unwrap();
        let cov_before_rev = p1.ref_coverage.get(&150).copied().unwrap_or(0);
        p1.parse_cigar(&mk_rev_clip(b"q_unmatched", 120)).unwrap();
        let cov_after_rev = p1.ref_coverage.get(&150).copied().unwrap_or(0);
        let vd1 = p1.into_variation_data();
        let v1 = vd1
            .insertion_variants
            .get(&150)
            .and_then(|vm| vm.map.get(&ins_key))
            .expect("unmatched >=50bp fwd insertion must be rescued under -u");
        assert_eq!((v1.cnt, v1.fwd, v1.rev), (1, 1, 0));
        assert_eq!(
            cov_after_rev,
            cov_before_rev + 1,
            "rescue must not double-count ref_coverage"
        );

        // 2. Both mates carry 61I -> cnt==1 (NO double counting), balanced strand from Switch #34.
        let mut p2 = CigarParser::new(&reference, &region, &cfg, false, 0, 0, 260);
        p2.parse_cigar(&mk_fwd_ins(b"q_both", &ins_61, 120))
            .unwrap();
        p2.parse_cigar(&mk_rev_with_ins(b"q_both", &ins_61, 120))
            .unwrap();
        let vd2 = p2.into_variation_data();
        let v2 = vd2
            .insertion_variants
            .get(&150)
            .and_then(|vm| vm.map.get(&ins_key))
            .expect("paired 61I must exist");
        assert_eq!(
            v2.cnt, 1,
            "matched reverse >=50bp insertion must prevent double count"
        );

        // 3. <50bp (20I) unmatched forward mate -> NOT rescued.
        let mut p3 = CigarParser::new(&reference, &region, &cfg, false, 0, 0, 260);
        p3.parse_cigar(&mk_fwd_ins(b"q_short", &ins_20, 120))
            .unwrap();
        p3.parse_cigar(&mk_rev_clip(b"q_short", 120)).unwrap();
        let vd3 = p3.into_variation_data();
        assert!(
            vd3.insertion_variants
                .get(&150)
                .and_then(|vm| vm.map.get(&ins_20_key))
                .is_none(),
            "<50bp insertion must NOT be rescued under -u"
        );

        // 4. Filtered/missing reverse mate flushed in into_variation_data_unrebalanced -> rescued
        //    with ref_coverage incremented so VD <= DP.
        let mut p4 = CigarParser::new(&reference, &region, &cfg, false, 0, 0, 260);
        p4.parse_cigar(&mk_fwd_ins(b"q_orphan", &ins_61, 120))
            .unwrap();
        let vd4 = p4.into_variation_data_unrebalanced();
        let v4 = vd4
            .insertion_variants
            .get(&150)
            .and_then(|vm| vm.map.get(&ins_key))
            .expect("orphan >=50bp fwd insertion must flush at end of tile");
        assert_eq!((v4.cnt, v4.fwd, v4.rev), (1, 1, 0));
        assert!(
            vd4.ref_coverage.get(&150).copied().unwrap_or(0) >= 1,
            "orphan rescue must keep ref_coverage >= VD"
        );

        // 5. --sv=off -> NOT rescued (preserves non-SV -u behavior).
        cfg.sv_mode = crate::config::SvMode::Off;
        let mut p5 = CigarParser::new(&reference, &region, &cfg, false, 0, 0, 260);
        p5.parse_cigar(&mk_fwd_ins(b"q_sv_off", &ins_61, 120))
            .unwrap();
        p5.parse_cigar(&mk_rev_clip(b"q_sv_off", 120)).unwrap();
        let vd5 = p5.into_variation_data();
        assert!(
            vd5.insertion_variants
                .get(&150)
                .and_then(|vm| vm.map.get(&ins_key))
                .is_none(),
            "--sv=off must NOT rescue unmatched fwd insertion under -u"
        );

        // 6. Low-quality reverse mate carrying the same 61I MUST suppress forward rescue (no double count).
        cfg.sv_mode = crate::config::SvMode::Local;
        let mut rev_lq = mk_rev_with_ins(b"q_lq_rev", &ins_61, 120);
        rev_lq.quality_scores = vec![b'!'; rev_lq.sequence.len()]; // Phred 0 < base_qual 22.5
        let mut p6 = CigarParser::new(&reference, &region, &cfg, false, 0, 0, 260);
        p6.parse_cigar(&mk_fwd_ins(b"q_lq_rev", &ins_61, 120))
            .unwrap();
        p6.parse_cigar(&rev_lq).unwrap();
        let vd6 = p6.into_variation_data();
        let v6 = vd6
            .insertion_variants
            .get(&150)
            .and_then(|vm| vm.map.get(&ins_key))
            .expect("LQ rev 61I must still be present");
        assert_eq!(
            v6.cnt, 1,
            "LQ rev >=50bp insertion must suppress fwd rescue"
        );

        // 7. Distinct nearby 61I insertion at pos 170 on reverse mate must NOT suppress pos 150.
        let mut distinct_61 = ins_61.clone();
        distinct_61[0] = b'C';
        let distinct_key = format!("+{}", std::str::from_utf8(&distinct_61).unwrap());
        let mut rev_distinct = mk_rev_with_ins(b"q_distinct", &distinct_61, 120);
        // Move insertion +20 bp right (from pos 150 to pos 170).
        let mut dseq = Vec::new();
        dseq.extend_from_slice(&ref_seq[119..170]);
        dseq.extend_from_slice(&distinct_61);
        dseq.extend_from_slice(&ref_seq[170..220]);
        rev_distinct.quality_scores = vec![b'I'; dseq.len()];
        rev_distinct.sequence = dseq;
        rev_distinct.cigar = vec![
            (51, CigarKind::Match),
            (distinct_61.len() as u32, CigarKind::Insertion),
            (50, CigarKind::Match),
        ];
        let mut p7 = CigarParser::new(&reference, &region, &cfg, false, 0, 0, 260);
        p7.parse_cigar(&mk_fwd_ins(b"q_distinct", &ins_61, 120))
            .unwrap();
        p7.parse_cigar(&rev_distinct).unwrap();
        let vd7 = p7.into_variation_data();
        assert_eq!(
            vd7.insertion_variants
                .get(&150)
                .and_then(|vm| vm.map.get(&ins_key))
                .map(|v| v.cnt),
            Some(1),
            "distinct rev insertion 20bp away must not suppress fwd pos 150"
        );
        assert_eq!(
            vd7.insertion_variants
                .get(&170)
                .and_then(|vm| vm.map.get(&distinct_key))
                .map(|v| v.cnt),
            Some(1)
        );

        // 8. reset_for_next_bam() flushes pending deferred insertions across multi-BAM streams.
        let mut p8 = CigarParser::new(&reference, &region, &cfg, false, 0, 0, 260);
        p8.parse_cigar(&mk_fwd_ins(b"q_reset", &ins_61, 120))
            .unwrap();
        p8.reset_for_next_bam();
        let vd8 = p8.into_variation_data_unrebalanced();
        assert_eq!(
            vd8.insertion_variants
                .get(&150)
                .and_then(|vm| vm.map.get(&ins_key))
                .map(|v| v.cnt),
            Some(1),
            "reset_for_next_bam must flush pending deferred >=50bp insertions"
        );

        // 9. evict_stale_pending_overlap_mates() flushes pending deferred insertions.
        let mut p9 = CigarParser::new(&reference, &region, &cfg, false, 0, 0, 260);
        p9.parse_cigar(&mk_fwd_ins(b"q_evict", &ins_61, 120))
            .unwrap();
        p9.evict_stale_pending_overlap_mates(200);
        let vd9 = p9.into_variation_data_unrebalanced();
        assert_eq!(
            vd9.insertion_variants
                .get(&150)
                .and_then(|vm| vm.map.get(&ins_key))
                .map(|v| v.cnt),
            Some(1),
            "evict_stale_pending_overlap_mates must flush pending deferred >=50bp insertions"
        );

        // 10. Repeat-shifted identical insertion (cyclic rotation) on reverse mate suppresses double count.
        let mut rot_61 = ins_61[3..].to_vec();
        rot_61.extend_from_slice(&ins_61[..3]);
        assert!(deferred_sv_ins_matches_rev(
            150,
            &ins_key,
            153,
            &format!("+{}", std::str::from_utf8(&rot_61).unwrap())
        ));
        assert!(!deferred_sv_ins_matches_rev(
            150,
            &ins_key,
            170,
            &distinct_key
        ));
    }
}
