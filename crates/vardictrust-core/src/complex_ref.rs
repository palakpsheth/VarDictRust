//! `Switch 52` (`CompatProfile::complex_non_conflicting_ref_depth`, `Issue #188`):
//! Coalesced per-tile streaming `M_conflict` non-conflicting reference depth evaluator
//! for `Complex` and `MNV` candidates across Simple, Somatic, and Amplicon modes.
//!
//! Runs after `ToVarsBuilder` + `ensure_left_align_ref_chunks` and before `postprocess`:
//! 1. Previews each Complex/MNV candidate's post-`normalize_postprocess` canonical
//!    [`ComplexConflictSpan`] (`[s..=e]` when `ref[0] != alt[0]`, `(s + 1)..=e` for
//!    5'-anchored deletions, junction `(s, s + 1)` for 5'-anchored insertions, `[s..=s]`
//!    for 1-bp trimmed substitutions).
//! 2. Coalesces tile-independent query windows (`[s - lookback ..= e + lookahead]`, or exact
//!    `[amp_reg.start ..= amp_reg.end]` in Amplicon mode) into disjoint merged intervals and
//!    performs **one streaming BAM/CRAM sweep per tile** (`O(active_complex_loci)` RAM,
//!    single reused `SamRecord`, immediate RAII drop).
//! 3. Applies identical read-level gates to `CigarParser` (`RecordPreprocessor` + `-t` dedup
//!    with pre-window same-start tie-group hydration, `-m` + `Config::exempt_consensus_n`,
//!    amplicon overlap filter, `Sw9` `=`/`X` coalescing, `Sw22` outer hard-clip stripping,
//!    `CigarModifier` realignment, short-read double-soft-clip & `minmatch` & `0x800` & CRISPR
//!    gates, 5'/3' soft-clip chimeric check + `q_base == ref_base && qual > 10` walk, `-T`
//!    base trimming, and `-u`/`--u2` + `Switch 34` overlapping-mate strand rebalancing).
//! 4. Co-accumulates all 10 reference statistics (`ref_fwd_cov`, `ref_rev_cov`, `ref_f1r2`,
//!    `ref_f2r1`, `duplex_cnt`, `ref_hp1`, `ref_hp2`, `PhaseSetCounts`, `ref_meth_sum`,
//!    `ref_meth_cnt` via lazy `ReadCisCpGIndex`, plus `hicnt`) strictly on reads matching
//!    `REF` at `anchor_pos` with zero mismatches, deletions, interior insertions, or unwalked
//!    `S` inside span / `5'S@s` / `3'S@e` (preserving clean partial-overlap REF reads on
//!    `> read_len` Complex variants such as `232-bp` `SEQC2 chr17:82036311`).

use crate::bam::{BamPreFilter, RecordFeed, RecordPreprocessor, SamRecord};
use crate::cigar::parse::{
    classify_physical_read_orientation, classify_span_orientation, coalesce_eqx_into_match,
    count_aligned_query_ns, get_aligned_length_md_eqx, get_match_insertion_length_compat,
    get_reference_length, get_soft_clipped_length_compat, is_paired_and_same_chromosome,
    parse_amp_param, parse_cigar_with_amp_case_ext, reverse_complement_seed17,
    should_drop_bilateral_soft_clip, strip_outer_positive_hard_clips_and_pads,
};
use crate::config::Config;
use crate::javamap::JavaHashMap;
use crate::methylation::ReadCisCpGIndex;
use crate::reference::Reference;
use crate::regions::Region;
use crate::tovars::{
    clamp_orientation_pair_u64, reduce_ref_byte_sw26, resolve_orientation_counts, strand_bias,
};
use crate::types::{round_half_even_compat, Pos0, Pos1, VardictError};
use crate::variations::{
    canonical_left_align_enabled, ComplexConflictSpan, ComplexSpanRefStats, PhaseSetCounts,
    ReadOrientation, Variant, Vars,
};
use noodles::sam::alignment::record::cigar::op::Kind as CigarKind;
use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::fmt::Write as _;
use std::path::Path;

/// Maximum gap (`4,096 bp`, `M-DOCUMENTED-MAGIC`) bridged when coalescing neighboring
/// Complex query windows so nearby candidates share one sequential BAM/CRAM stream.
const COALESCE_WINDOW_GAP_BP: i32 = 4_096;

/// Maximum forward gap (`16,384 bp`, `M-DOCUMENTED-MAGIC`) across which pre-window `-t`
/// (`dedup`) `ext_feed` reuses an open [`RecordFeed`] before re-seeking.
const EXT_FEED_REUSE_MAX_GAP_BP: u32 = 16_384;

/// Maximum in-flight pending overlapping mate entries under `-u` + `Switch 34`.
const MAX_PENDING_OVERLAP_MATES: usize = 512;

/// Reference FASTA halo (`512 bp >= CIS_CPG_WINDOW_BP * 2 + 64`, `M-DOCUMENTED-MAGIC`)
/// ensured around each coalesced Complex sweep window.
const COMPLEX_REF_FASTA_HALO_BP: i32 = 512;

#[derive(Clone, Copy)]
struct AlignedRun {
    ref_start: i32,
    len: i32,
    q_start: usize,
    from_sclip_walk: bool,
}

struct SpanAccum {
    span: ComplexConflictSpan,
    anchor_p: i32,
    fwd: i32,
    rev: i32,
    f1r2: u32,
    f2r1: u32,
    duplex_cnt: u32,
    hp1: u32,
    hp2: u32,
    ps: PhaseSetCounts,
    meth_sum: u64,
    meth_cnt: u64,
    hicnt: i32,
    overlap_agreed_pairs: u32,
}

impl SpanAccum {
    #[inline]
    fn new(span: ComplexConflictSpan) -> Self {
        Self {
            span,
            anchor_p: span.anchor_pos(),
            fwd: 0,
            rev: 0,
            f1r2: 0,
            f2r1: 0,
            duplex_cnt: 0,
            hp1: 0,
            hp2: 0,
            ps: PhaseSetCounts::new(),
            meth_sum: 0,
            meth_cnt: 0,
            hicnt: 0,
            overlap_agreed_pairs: 0,
        }
    }

    #[inline]
    fn finalize(&self) -> ComplexSpanRefStats {
        let mut fwd = self.fwd.max(0);
        let mut rev = self.rev.max(0);
        if self.overlap_agreed_pairs >= 2 && rev > 0 {
            let shift = (self.overlap_agreed_pairs.min(rev as u32) / 2) as i32;
            rev -= shift;
            fwd = fwd.saturating_add(shift);
        }
        let rd = fwd.saturating_add(rev);
        let (f1r2, f2r1) = resolve_orientation_counts(self.f1r2, self.f2r1, self.duplex_cnt, rd);
        let (hp1, hp2) = clamp_orientation_pair_u64(u64::from(self.hp1), u64::from(self.hp2), rd);
        let (meth_sum, meth_cnt) = if rd > 0 {
            (self.meth_sum, self.meth_cnt)
        } else {
            (0, 0)
        };
        ComplexSpanRefStats {
            fwd,
            rev,
            f1r2,
            f2r1,
            hp1,
            hp2,
            ps: self.ps,
            meth_sum,
            meth_cnt,
            hicnt: self.hicnt.max(0).min(rd),
        }
    }
}

struct PendingSpanOverlapMate {
    qname: Vec<u8>,
    is_skipped_fwd: bool,
    expected_mate_pos: i32,
    span_idxs: Vec<u32>,
}

impl PendingSpanOverlapMate {
    fn new() -> Self {
        Self {
            qname: Vec::new(),
            is_skipped_fwd: false,
            expected_mate_pos: 0,
            span_idxs: Vec::new(),
        }
    }

    fn clear(&mut self) {
        self.qname.clear();
        self.span_idxs.clear();
    }
}

struct ComplexSweepScratch {
    cigar_elements: Vec<(u32, CigarKind)>,
    cigar_str: String,
    seq_buf: Vec<u8>,
    qual_buf: Vec<u8>,
    seam_ref: Vec<u8>,
    seam_cache: (u32, u32, usize),
    aligned_runs: Vec<AlignedRun>,
    mismatches: Vec<i32>,
    deletions: Vec<(i32, i32)>,
    insertions: Vec<(i32, i32)>,
    interior_sclips: Vec<i32>,
    hit_spans: Vec<(usize, f64, usize, usize)>,
    overlap_votes: Vec<u32>,
    pending_mates: rustc_hash::FxHashMap<(i32, i32, u64), Vec<PendingSpanOverlapMate>>,
    pending_count: usize,
    min_expected_mate_pos: i32,
    max_expected_mate_pos: i32,
    evict_watermark: usize,
    mate_pool: Vec<PendingSpanOverlapMate>,
    cpg_idx: Option<Box<ReadCisCpGIndex>>,
}

impl ComplexSweepScratch {
    fn new(config: &Config) -> Self {
        Self {
            cigar_elements: Vec::new(),
            cigar_str: String::new(),
            seq_buf: Vec::new(),
            qual_buf: Vec::new(),
            seam_ref: Vec::new(),
            seam_cache: (1, 0, 0),
            aligned_runs: Vec::new(),
            mismatches: Vec::new(),
            deletions: Vec::new(),
            insertions: Vec::new(),
            interior_sclips: Vec::new(),
            hit_spans: Vec::new(),
            overlap_votes: Vec::new(),
            pending_mates: rustc_hash::FxHashMap::default(),
            pending_count: 0,
            min_expected_mate_pos: i32::MAX,
            max_expected_mate_pos: i32::MIN,
            evict_watermark: MAX_PENDING_OVERLAP_MATES,
            mate_pool: Vec::new(),
            cpg_idx: config
                .methylation
                .then(|| Box::new(ReadCisCpGIndex::empty())),
        }
    }

    fn reset_overlap_mates(&mut self) {
        if !self.pending_mates.is_empty() {
            let pool = &mut self.mate_pool;
            for (_, bucket) in self.pending_mates.drain() {
                for mut m in bucket {
                    if pool.len() < MAX_PENDING_OVERLAP_MATES {
                        m.clear();
                        pool.push(m);
                    }
                }
            }
        }
        self.pending_count = 0;
        self.min_expected_mate_pos = i32::MAX;
        self.max_expected_mate_pos = i32::MIN;
        self.evict_watermark = MAX_PENDING_OVERLAP_MATES;
    }

    fn evict_stale_overlap_mates(&mut self, cur_read_start: i32) {
        let pool = &mut self.mate_pool;
        let count = &mut self.pending_count;
        let mut new_min = i32::MAX;
        let mut new_max = i32::MIN;
        self.pending_mates.retain(|_, bucket| {
            let mut idx = 0usize;
            while idx < bucket.len() {
                let Some(m_exp) = bucket.get(idx).map(|m| m.expected_mate_pos) else {
                    break;
                };
                if m_exp < cur_read_start {
                    let mut evicted = bucket.swap_remove(idx);
                    *count = count.saturating_sub(1);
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
        self.min_expected_mate_pos = new_min;
        self.max_expected_mate_pos = new_max;
        self.evict_watermark = self
            .pending_count
            .saturating_mul(2)
            .max(MAX_PENDING_OVERLAP_MATES);
    }

    fn commit_overlap_votes(
        &mut self,
        record: &SamRecord,
        is_skipped_fwd: bool,
        pair_key: (i32, i32, u64),
        mate_alignment_start: i32,
        accums: &mut [SpanAccum],
    ) {
        self.overlap_votes.sort_unstable();
        self.overlap_votes.dedup();
        let matched = if let Some(bucket) = self.pending_mates.get_mut(&pair_key) {
            let found_idx = bucket
                .iter()
                .rposition(|m| m.is_skipped_fwd != is_skipped_fwd && m.qname == record.name);
            if let Some(idx) = found_idx {
                let mate = bucket.swap_remove(idx);
                self.pending_count = self.pending_count.saturating_sub(1);
                if bucket.is_empty() {
                    self.pending_mates.remove(&pair_key);
                }
                if self.pending_count == 0 {
                    self.min_expected_mate_pos = i32::MAX;
                    self.max_expected_mate_pos = i32::MIN;
                    self.evict_watermark = MAX_PENDING_OVERLAP_MATES;
                } else if self.pending_count <= self.evict_watermark / 2 {
                    self.evict_watermark = self
                        .pending_count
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

        if let Some(mut mate) = matched {
            let mut i = 0usize;
            let mut j = 0usize;
            while let (Some(&a), Some(&b)) = (self.overlap_votes.get(i), mate.span_idxs.get(j)) {
                match a.cmp(&b) {
                    std::cmp::Ordering::Less => i += 1,
                    std::cmp::Ordering::Greater => j += 1,
                    std::cmp::Ordering::Equal => {
                        if let Some(acc) = accums.get_mut(a as usize) {
                            if acc.rev > 0 {
                                acc.overlap_agreed_pairs =
                                    acc.overlap_agreed_pairs.saturating_add(1);
                            }
                        }
                        i += 1;
                        j += 1;
                    }
                }
            }
            if self.mate_pool.len() < MAX_PENDING_OVERLAP_MATES {
                mate.clear();
                self.mate_pool.push(mate);
            }
            self.overlap_votes.clear();
            return;
        }

        let read_start = record
            .alignment_start
            .map_or(0, |p| i32::try_from(p.0).unwrap_or(i32::MAX));
        if mate_alignment_start >= read_start && !self.overlap_votes.is_empty() {
            let mut mate = self
                .mate_pool
                .pop()
                .unwrap_or_else(PendingSpanOverlapMate::new);
            mate.clear();
            mate.qname.extend_from_slice(&record.name);
            mate.is_skipped_fwd = is_skipped_fwd;
            mate.expected_mate_pos = mate_alignment_start;
            std::mem::swap(&mut mate.span_idxs, &mut self.overlap_votes);
            self.pending_mates.entry(pair_key).or_default().push(mate);
            self.pending_count = self.pending_count.saturating_add(1);
            if mate_alignment_start < self.min_expected_mate_pos {
                self.min_expected_mate_pos = mate_alignment_start;
            }
            if mate_alignment_start > self.max_expected_mate_pos {
                self.max_expected_mate_pos = mate_alignment_start;
            }
        } else {
            self.overlap_votes.clear();
        }
    }
}

#[inline]
fn hash_qname(qname: &[u8]) -> u64 {
    use std::hash::{BuildHasher, Hasher};
    let mut hasher = rustc_hash::FxBuildHasher.build_hasher();
    hasher.write(qname);
    hasher.finish()
}

#[inline]
fn qual_phred(query_qual: &[u8], idx: usize) -> f64 {
    query_qual
        .get(idx)
        .copied()
        .unwrap_or(33)
        .saturating_sub(33) as f64
}

#[inline]
fn is_printable_non_n_base(b: u8) -> bool {
    b > 0x20 && b < 0x7F && !matches!(b, b',' | b';' | b'N' | b'n' | b'+')
}

#[inline]
fn query_matches_ref_base(qb: u8, ref_base: u8, sanitize_iupac: bool) -> bool {
    if !is_printable_non_n_base(qb) || matches!(ref_base, b'N' | b'n') {
        return false;
    }
    if sanitize_iupac {
        let eff_ref = reduce_ref_byte_sw26(ref_base);
        qb != b'I' && reduce_ref_byte_sw26(qb) == eff_ref
    } else {
        qb == ref_base
    }
}

#[inline]
fn skip_indel_next_to_intron(cigar: &[(u32, CigarKind)], ci: usize) -> bool {
    cigar
        .get(ci + 1)
        .is_some_and(|&(_, k)| k == CigarKind::Skip)
        || (ci > 0
            && cigar
                .get(ci - 1)
                .is_some_and(|&(_, k)| k == CigarKind::Skip))
}

/// Returns true when `record` is chimeric with its `SA:Z` mate: the SA contig matches,
/// the SA strand agrees with `dir`, the SA position is within `2 * eff_max_rl` of
/// `position`, and the SA CIGAR carries a 2-digit soft clip on the side matching
/// `is_5_side`. Shared by `CigarParser` (with `verbose` logging) and complex-MNV
/// realignment (silent).
#[inline]
pub(crate) fn is_read_chimeric_with_sa(
    record: &SamRecord,
    position: i32,
    sa_tag_string: &str,
    dir: bool,
    is_5_side: bool,
    eff_max_rl: i32,
    verbose: bool,
) -> bool {
    let mut parts = sa_tag_string.split(',');
    let (Some(sa_chromosome), Some(sa_pos_str), Some(sa_direction_string), Some(sa_cigar)) =
        (parts.next(), parts.next(), parts.next(), parts.next())
    else {
        return false;
    };
    let Ok(sa_position) = sa_pos_str.parse::<i32>() else {
        return false;
    };
    let sa_direction_is_forward = sa_direction_string == "+";
    let is_chimeric = if is_5_side {
        crate::cigar::modify::leading_2digit_s_len(sa_cigar).is_some()
    } else {
        crate::cigar::modify::trailing_2digit_s_len(sa_cigar).is_some()
    };
    let sa_chr_matches = record
        .reference_name
        .as_deref()
        .is_some_and(|rn| sa_chromosome == rn);
    let is_chimeric_flag = ((dir && sa_direction_is_forward) || (!dir && !sa_direction_is_forward))
        && sa_chr_matches
        && ((i64::from(sa_position) - i64::from(position)).abs() < 2 * i64::from(eff_max_rl))
        && is_chimeric;

    if verbose && is_chimeric_flag {
        let ref_name = record.reference_name.as_deref().unwrap_or("*");
        crate::verbose_eprintln!(
            "{} {} {} {:?} is ignored as chimeric with SA: {},{},{}",
            crate::util::SanitizedBytes(&record.name),
            crate::util::SanitizedBytes(ref_name.as_bytes()),
            position,
            record.cigar,
            sa_position,
            crate::util::SanitizedBytes(sa_direction_string.as_bytes()),
            crate::util::SanitizedBytes(sa_cigar.as_bytes())
        );
    }

    is_chimeric_flag
}

/// Pre-load FASTA `[norm_s - MAX_REPEAT_AMBIG_SCAN_BP ..= norm_e + MAX_REPEAT_AMBIG_SCAN_BP]`
/// (`extension >= 64` so `Reference::get_base`'s trailing `SEED_1 = 17` k-mer trim never clips
/// the 3' edge, clamped to `1..=chr_len`) for every `Switch 52` Complex/MNV candidate in
/// `aligned_maps`, ensuring `(ambig_lo, ambig_hi)` is tile-, region-bound-, and
/// `max_region_len`-invariant (`Tiled == Untiled`) across Simple, Somatic, and Amplicon modes.
pub(crate) fn ensure_complex_repeat_ref_bounds<'a, I>(
    reference: &mut Reference,
    chr: &str,
    aligned_maps: I,
    config: &Config,
    chromosomes_lengths: &HashMap<String, usize>,
) -> Result<(), VardictError>
where
    I: IntoIterator<Item = &'a JavaHashMap<i32, Vars>>,
{
    if !config.compat.complex_non_conflicting_ref_depth || config.reference.is_empty() {
        return Ok(());
    }
    let chr_len_usize = chromosomes_lengths.get(chr).copied().unwrap_or(0);
    let raw_chr_len_u32 = u32::try_from(chr_len_usize).unwrap_or(u32::MAX);
    let chr_len_u32 = crate::reference::resolve_contig_len(chr, raw_chr_len_u32, config);
    let chr_len_i32 = (chr_len_u32.min(i32::MAX as u32)) as i32;
    let do_left_align = canonical_left_align_enabled(config);
    let refresh_vt = config.compat.recompute_vartype_after_adj_complex;
    let indel_only_shift3 = config.compat.indel_only_shift3;
    let scan_bp = crate::variations::MAX_REPEAT_AMBIG_SCAN_BP as i32;

    let mut raw_ranges: Vec<(u32, u32)> = Vec::new();
    {
        let ref_ctx = Some((&*reference, chr, chr_len_i32));
        for aligned in aligned_maps {
            for (_, vars) in aligned.iter() {
                for v in &vars.variants {
                    if !v.is_sw52_complex_origin_candidate() {
                        continue;
                    }
                    let mut preview = v.clone();
                    let vt = preview.var_type_cow();
                    if preview.var_type != vt.as_ref() {
                        preview.var_type.clear();
                        preview.var_type.push_str(&vt);
                    }
                    preview.normalize_postprocess(
                        ref_ctx,
                        do_left_align,
                        refresh_vt,
                        indel_only_shift3,
                    );
                    let lo_i = preview
                        .start_pos
                        .min(v.start_pos)
                        .saturating_sub(scan_bp)
                        .max(1);
                    let hi_i = preview
                        .end_pos
                        .max(v.end_pos)
                        .max(preview.start_pos)
                        .saturating_add(scan_bp)
                        .max(lo_i);
                    let mut f_lo = u32::try_from(lo_i).unwrap_or(1);
                    let mut f_hi = u32::try_from(hi_i).unwrap_or(f_lo);
                    if chr_len_u32 > 0 {
                        f_lo = f_lo.min(chr_len_u32).max(1);
                        f_hi = f_hi.min(chr_len_u32).max(f_lo);
                    }
                    raw_ranges.push((f_lo, f_hi));
                }
            }
        }
    }
    if raw_ranges.is_empty() {
        return Ok(());
    }
    raw_ranges.sort_unstable();
    let mut coalesced: Vec<(u32, u32)> = Vec::with_capacity(raw_ranges.len());
    for (lo, hi) in raw_ranges {
        if let Some(cur) = coalesced.last_mut() {
            if lo <= cur.1.saturating_add(COALESCE_WINDOW_GAP_BP as u32) {
                cur.1 = cur.1.max(hi);
                continue;
            }
        }
        coalesced.push((lo, hi));
    }
    let ext = config.max_region_len.max(64);
    for (f_lo, f_hi) in coalesced {
        let load_reg = Region {
            chr: chr.to_string(),
            start: Pos1(f_lo),
            end: Pos1(f_hi),
            gene: String::new(),
            amplicon: None,
        };
        crate::reference::get_reference_with_chr_len(
            &load_reg,
            ext,
            chr_len_u32,
            config,
            reference,
        )?;
    }
    Ok(())
}

/// Collect `(origin_pos, ComplexConflictSpan)` targets across `aligned` for Somatic counterpart
/// `StrongSomatic` / `StrongLOH` placeholder hydration.
pub(crate) fn collect_counterpart_complex_spans(
    aligned: &JavaHashMap<i32, Vars>,
    ref_ctx: Option<(&Reference, &str, i32)>,
    config: &Config,
) -> Vec<(i32, ComplexConflictSpan)> {
    if !config.compat.complex_non_conflicting_ref_depth {
        return Vec::new();
    }
    let do_left_align = canonical_left_align_enabled(config);
    let refresh_vt = config.compat.recompute_vartype_after_adj_complex;
    let indel_only_shift3 = config.compat.indel_only_shift3;
    let mut out: Vec<(i32, ComplexConflictSpan)> = Vec::new();
    for (&pos, vars) in aligned.iter() {
        for v in &vars.variants {
            if let Some(span) = v.preview_complex_conflict_span(
                ref_ctx,
                do_left_align,
                refresh_vt,
                indel_only_shift3,
            ) {
                out.push((pos, span));
            }
        }
    }
    out.sort_unstable();
    out.dedup();
    out
}

/// Apply pre-evaluated `Switch 52` [`ComplexSpanRefStats`] onto a finalized Complex/MNV [`Variant`],
/// updating all 10 reference accumulators, `vref.bias`, `(hps, dom_ps)`, `Sw14`/`Sw25`
/// `total_pos_cov`/`frequency`/`extra_freq`, and `hicov`/`hi_freq` (`HICOV <= DP`).
pub(crate) fn apply_span_stats_to_variant(
    vref: &mut Variant,
    stats: &ComplexSpanRefStats,
    config: &Config,
) {
    let exact_tie = config.compat.exact_binary_half_even;
    vref.ref_fwd_cov = stats.fwd;
    vref.ref_rev_cov = stats.rev;
    vref.ref_f1r2 = stats.f1r2;
    vref.ref_f2r1 = stats.f2r1;
    vref.ref_hp1 = stats.hp1;
    vref.ref_hp2 = stats.hp2;
    vref.ref_meth_sum = stats.meth_sum;
    vref.ref_meth_cnt = stats.meth_cnt;

    if let Some(meta) = vref.complex_ref_meta.take().map(|b| *b) {
        if config.compat.reconcile_vd_dp || config.compat.reconcile_rd_vd_dp {
            let vd = vref.pos_coverage.max(0);
            let mut final_dp = meta.var_base_dp.max(meta.init_total_pos_cov).max(vd).max(0);
            if config.compat.reconcile_rd_vd_dp {
                let rd_vd_sum = stats
                    .fwd
                    .max(0)
                    .saturating_add(stats.rev.max(0))
                    .saturating_add(vd);
                final_dp = final_dp.max(rd_vd_sum);
            }
            if final_dp > meta.init_total_pos_cov && final_dp > 0 {
                vref.frequency = round_half_even_compat(vd as f64 / final_dp as f64, 4, exact_tie);
                vref.extra_freq = if meta.raw_extracnt > 0 {
                    round_half_even_compat(
                        meta.raw_extracnt.min(final_dp) as f64 / final_dp as f64,
                        4,
                        exact_tie,
                    )
                } else {
                    0.0
                };
            } else if final_dp > 0 {
                vref.frequency = round_half_even_compat(vd as f64 / final_dp as f64, 4, exact_tie);
                vref.extra_freq = round_half_even_compat(meta.init_extra_freq, 4, exact_tie);
            } else {
                vref.frequency = 0.0;
                vref.extra_freq = 0.0;
            }
            vref.total_pos_cov = final_dp;
        } else {
            vref.total_pos_cov = meta.var_base_dp;
            vref.frequency = round_half_even_compat(meta.init_frequency, 4, exact_tie);
            vref.extra_freq = round_half_even_compat(meta.init_extra_freq, 4, exact_tie);
        }

        let hicnt_eff = vref.hicnt.max(0);
        let non_ref_hq = meta
            .init_hicov
            .saturating_sub(meta.hicov_ref_contrib)
            .max(0);
        let raw_hicov = non_ref_hq.saturating_add(stats.hicnt.max(0));
        let cap_dp = vref.total_pos_cov.max(hicnt_eff);
        vref.hicov = raw_hicov.clamp(hicnt_eff, cap_dp);
        vref.hi_freq = if vref.hicov > 0 && hicnt_eff > 0 {
            round_half_even_compat(hicnt_eff as f64 / vref.hicov as f64, 4, exact_tie)
        } else {
            0.0
        };

        let mut locus_ps = meta.alt_ps;
        locus_ps.merge(&stats.ps);
        let total_hp_reads = (vref.alt_hp1.max(0) as u32)
            .saturating_add(vref.alt_hp2.max(0) as u32)
            .saturating_add(vref.ref_hp1.max(0) as u32)
            .saturating_add(vref.ref_hp2.max(0) as u32);
        let (hps, dom_ps) = locus_ps.resolve_dominant(total_hp_reads);
        vref.hps = hps;
        vref.dom_ps = dom_ps;
    } else {
        if config.compat.reconcile_rd_vd_dp {
            let rd_vd_sum = stats
                .fwd
                .max(0)
                .saturating_add(stats.rev.max(0))
                .saturating_add(vref.pos_coverage.max(0));
            vref.total_pos_cov = vref.total_pos_cov.max(rd_vd_sum);
            if vref.total_pos_cov > 0 {
                vref.frequency = round_half_even_compat(
                    vref.pos_coverage.max(0) as f64 / vref.total_pos_cov as f64,
                    4,
                    exact_tie,
                );
            }
        }
        let hicnt_eff = vref.hicnt.max(0);
        vref.hicov = vref
            .hicov
            .min(vref.total_pos_cov.max(hicnt_eff))
            .max(hicnt_eff);
        vref.hi_freq = if vref.hicov > 0 && hicnt_eff > 0 {
            round_half_even_compat(hicnt_eff as f64 / vref.hicov as f64, 4, exact_tie)
        } else {
            0.0
        };
    }

    let min_reads_bias = i32::try_from(config.min_reads_bias).unwrap_or(i32::MAX);
    let ref_bias = strand_bias(vref.ref_fwd_cov, vref.ref_rev_cov, min_reads_bias);
    let mut alt_tail = crate::types::StackBuf::<8>::new();
    let alt_str = vref
        .bias
        .split_once(';')
        .map_or(vref.bias.as_str(), |(_, a)| a);
    let _ = alt_tail.write_str(alt_str);
    vref.bias.clear();
    let _ = write!(vref.bias, "{ref_bias};{}", alt_tail.as_str());
}

/// Apply pre-evaluated `Switch 52` [`ComplexSpanRefStats`] onto a Somatic `StrongSomatic` /
/// `StrongLOH` counterpart placeholder [`Variant`] (`VD == 0`).
pub(crate) fn apply_span_stats_to_placeholder(
    vp: &mut Variant,
    stats: &ComplexSpanRefStats,
    config: &Config,
) {
    let rd = stats.fwd.max(0).saturating_add(stats.rev.max(0));
    vp.ref_fwd_cov = stats.fwd;
    vp.ref_rev_cov = stats.rev;
    vp.ref_f1r2 = stats.f1r2;
    vp.ref_f2r1 = stats.f2r1;
    vp.ref_hp1 = stats.hp1;
    vp.ref_hp2 = stats.hp2;
    let total_hp = (stats.hp1.max(0) as u32).saturating_add(stats.hp2.max(0) as u32);
    let (hps, dom_ps) = stats.ps.resolve_dominant(total_hp);
    vp.hps = hps;
    vp.dom_ps = dom_ps;
    vp.ref_meth_sum = if rd > 0 { stats.meth_sum } else { 0 };
    vp.ref_meth_cnt = if rd > 0 { stats.meth_cnt } else { 0 };
    if config.compat.reconcile_vd_dp || config.compat.reconcile_rd_vd_dp {
        vp.total_pos_cov = vp.total_pos_cov.max(rd);
    }
    if vp.hicov > 0 {
        let new_hicnt = stats.hicnt.max(0);
        let cap_dp = vp.total_pos_cov.max(new_hicnt);
        vp.hicov = vp.hicov.max(new_hicnt).min(cap_dp);
        vp.hicnt = new_hicnt.min(vp.hicov);
        vp.hi_freq = if vp.hicov > 0 && vp.hicnt > 0 {
            round_half_even_compat(
                vp.hicnt as f64 / vp.hicov as f64,
                4,
                config.compat.exact_binary_half_even,
            )
        } else {
            0.0
        };
    }
    if vp.bias.contains(';') {
        let min_reads_bias = i32::try_from(config.min_reads_bias).unwrap_or(i32::MAX);
        let ref_bias = strand_bias(stats.fwd, stats.rev, min_reads_bias);
        let mut alt_tail = crate::types::StackBuf::<8>::new();
        let alt_str = vp.bias.split_once(';').map_or("0", |(_, a)| a);
        let _ = alt_tail.write_str(alt_str);
        vp.bias.clear();
        let _ = write!(vp.bias, "{ref_bias};{}", alt_tail.as_str());
    }
}

/// Refresh all `Switch 52` Complex/MNV candidates in `aligned` (and evaluate optional
/// `counterpart_spans` into `Vars::complex_span_ref`) using a single coalesced streaming
/// BAM/CRAM sweep over `bam_paths`.
#[expect(
    clippy::too_many_arguments,
    reason = "threads explicit BAM paths, parent/amplicon region bounds, FASTA reference, max_rl, and counterpart spans without global state"
)]
pub(crate) fn refresh_complex_ref_depths(
    bam_paths: &[String],
    chr: &str,
    orig_region: &Region,
    amp_region: Option<&Region>,
    reference: &mut Reference,
    aligned: &mut JavaHashMap<i32, Vars>,
    counterpart_spans: &[(i32, ComplexConflictSpan)],
    bam_max_rl: i32,
    parent_active_bam_limit: Option<usize>,
    config: &Config,
    chromosomes_lengths: &HashMap<String, usize>,
) -> Result<(), VardictError> {
    if !config.compat.complex_non_conflicting_ref_depth || bam_paths.is_empty() {
        return Ok(());
    }
    let chr_len_usize = chromosomes_lengths.get(chr).copied().unwrap_or(0);
    let raw_chr_len_u32 = u32::try_from(chr_len_usize).unwrap_or(u32::MAX);
    let chr_len_u32 = crate::reference::resolve_contig_len(chr, raw_chr_len_u32, config);
    let chr_len_i32 = (chr_len_u32.min(i32::MAX as u32)) as i32;
    let do_left_align = canonical_left_align_enabled(config);
    let refresh_vt = config.compat.recompute_vartype_after_adj_complex;
    let indel_only_shift3 = config.compat.indel_only_shift3;

    // 0. Ensure FASTA covers `[norm_s - MAX_REPEAT_AMBIG_SCAN_BP ..= norm_e + MAX_REPEAT_AMBIG_SCAN_BP]`
    //    before Step 1 builds `ComplexConflictSpan` so `(ambig_lo, ambig_hi)` never truncates at tile
    //    or `max_region_len` boundaries (`Tiled == Untiled`).
    ensure_complex_repeat_ref_bounds(reference, chr, [&*aligned], config, chromosomes_lengths)?;

    // 1. Collect all unique ComplexConflictSpans across `aligned` and `counterpart_spans`.
    let mut unique_spans: BTreeSet<ComplexConflictSpan> = BTreeSet::new();
    let mut candidate_targets: Vec<(i32, usize, ComplexConflictSpan)> = Vec::new();
    {
        let ref_ctx = Some((&*reference, chr, chr_len_i32));
        for (&pos, vars) in aligned.iter() {
            for (v_idx, v) in vars.variants.iter().enumerate() {
                if let Some(span) = v.preview_complex_conflict_span(
                    ref_ctx,
                    do_left_align,
                    refresh_vt,
                    indel_only_shift3,
                ) {
                    unique_spans.insert(span);
                    candidate_targets.push((pos, v_idx, span));
                }
            }
        }
    }
    for &(pos, span) in counterpart_spans {
        if aligned.contains_key(&pos) {
            unique_spans.insert(span);
        }
    }
    if unique_spans.is_empty() {
        return Ok(());
    }

    // Sort `SpanAccum` strictly by `(anchor_p, span)` so per-read matching can `partition_point` on `anchor_p`.
    let mut accums: Vec<SpanAccum> = unique_spans.into_iter().map(SpanAccum::new).collect();
    accums.sort_by(|a, b| {
        a.anchor_p
            .cmp(&b.anchor_p)
            .then_with(|| a.span.cmp(&b.span))
    });
    let mut span_to_idx: BTreeMap<ComplexConflictSpan, usize> = BTreeMap::new();
    for (idx, acc) in accums.iter().enumerate() {
        span_to_idx.insert(acc.span, idx);
    }

    // 2. Build coalesced query windows (`Tiled == Untiled` tile-independent bounds).
    let eff_rl = bam_max_rl.max(150);
    let rebalance_u_enabled =
        config.unique_mode_alignment_enabled && config.compat.mate_overlap_both_strands;
    let lookback = if config.is_long_read_preset() {
        eff_rl.min(crate::cigar::parse::MAX_LONG_READ_SCLIP_BASES as i32 + 512)
    } else if rebalance_u_enabled {
        eff_rl.saturating_mul(2).saturating_add(64)
    } else {
        eff_rl.saturating_add(64)
    };
    let lookahead = if config.is_long_read_preset() {
        eff_rl.min(crate::cigar::parse::MAX_LONG_READ_SCLIP_BASES as i32 + 512)
    } else {
        eff_rl.saturating_add(64)
    };

    struct CoalescedWindow {
        win_lo: i32,
        win_hi: i32,
        acc_lo: usize,
        acc_hi: usize,
        check_lo: i32,
        check_hi: i32,
    }

    let merged_windows: Vec<CoalescedWindow> = if let Some(amp_reg) = amp_region {
        let lo = i32::try_from(amp_reg.start.0.max(1)).unwrap_or(1);
        let hi = i32::try_from(amp_reg.end.0.max(1)).unwrap_or(lo).max(lo);
        let mut c_lo = i32::MAX;
        let mut c_hi = i32::MIN;
        for acc in &accums {
            let (s_lo, s_hi) = acc.span.window_bounds();
            c_lo = c_lo.min(s_lo.min(acc.anchor_p).saturating_sub(3).max(1));
            c_hi = c_hi.max(s_hi.max(acc.anchor_p).saturating_add(3));
        }
        vec![CoalescedWindow {
            win_lo: lo,
            win_hi: hi,
            acc_lo: 0,
            acc_hi: accums.len(),
            check_lo: c_lo,
            check_hi: c_hi,
        }]
    } else {
        // Partition `accums` (sorted by `anchor_p`) into disjoint coalesced windows so each
        // `SpanAccum` is evaluated in one and only one window (`Tiled == Untiled` invariant,
        // preventing long reads bridging >4 kbp gaps from double-counting or bypassing `check_hi`).
        let mut merged: Vec<CoalescedWindow> = Vec::with_capacity(accums.len());
        for (idx, acc) in accums.iter().enumerate() {
            let (s_lo, s_hi) = acc.span.window_bounds();
            let mut q_lo = s_lo.saturating_sub(lookback).max(1);
            let mut q_hi = s_hi.saturating_add(lookahead).max(q_lo);
            if chr_len_i32 > 0 {
                q_lo = q_lo.min(chr_len_i32);
                q_hi = q_hi.min(chr_len_i32).max(q_lo);
            }
            let c_lo = s_lo.min(acc.anchor_p).saturating_sub(3).max(1);
            let c_hi = s_hi.max(acc.anchor_p).saturating_add(3);
            if let Some(cur) = merged.last_mut() {
                if i64::from(q_lo) <= i64::from(cur.win_hi) + i64::from(COALESCE_WINDOW_GAP_BP) {
                    cur.win_lo = cur.win_lo.min(q_lo);
                    cur.win_hi = cur.win_hi.max(q_hi);
                    cur.acc_hi = idx + 1;
                    cur.check_lo = cur.check_lo.min(c_lo);
                    cur.check_hi = cur.check_hi.max(c_hi);
                    continue;
                }
            }
            merged.push(CoalescedWindow {
                win_lo: q_lo,
                win_hi: q_hi,
                acc_lo: idx,
                acc_hi: idx + 1,
                check_lo: c_lo,
                check_hi: c_hi,
            });
        }
        merged
    };

    // 3. Ensure FASTA reference covers all coalesced sweep windows + `CigarModifier` / `ReadCisCpGIndex` halo.
    if !config.reference.is_empty() {
        let fasta_pad = eff_rl.min(4_096).saturating_add(COMPLEX_REF_FASTA_HALO_BP);
        for win in &merged_windows {
            let mut f_lo = u32::try_from(win.win_lo.saturating_sub(fasta_pad).max(1)).unwrap_or(1);
            let mut f_hi =
                u32::try_from(win.win_hi.saturating_add(fasta_pad).max(1)).unwrap_or(f_lo);
            if chr_len_u32 > 0 {
                f_lo = f_lo.min(chr_len_u32).max(1);
                f_hi = f_hi.min(chr_len_u32).max(f_lo);
            }
            let load_reg = Region {
                chr: chr.to_string(),
                start: Pos1(f_lo),
                end: Pos1(f_hi),
                gene: String::new(),
                amplicon: None,
            };
            crate::reference::get_reference_with_chr_len(
                &load_reg,
                config.max_region_len.max(64),
                chr_len_u32,
                config,
                reference,
            )?;
        }
    }

    // 4. Stream each coalesced window once per active BAM (`O(active_complex_loci)` RAM).
    let active_bam_limit = parent_active_bam_limit.unwrap_or(bam_paths.len());
    let prefilter = BamPreFilter::from_config(config);
    let mut scratch = ComplexSweepScratch::new(config);
    let mut dedup_hydrator = PreWindowDedupHydrator::new();
    let mut rec = SamRecord::new();
    let filter_region = amp_region.unwrap_or(orig_region);
    let reg_start_i32 = i32::try_from(filter_region.start.0).unwrap_or(i32::MAX);
    let reg_end_i32 = i32::try_from(filter_region.end.0).unwrap_or(i32::MAX);
    let orig_start_u32 = filter_region.start.0;

    for (bam_idx, bam_path) in bam_paths.iter().take(active_bam_limit).enumerate() {
        let mut any_passed_in_bam = false;
        for win in &merged_windows {
            let win_lo = win.win_lo;
            let win_hi = win.win_hi;
            let check_lo = win.check_lo;
            let check_hi = win.check_hi;
            if win.acc_lo >= win.acc_hi || check_lo > check_hi {
                continue;
            }
            let Some(win_accums) = accums.get_mut(win.acc_lo..win.acc_hi) else {
                continue;
            };

            scratch.reset_overlap_mates();
            dedup_hydrator.reset();
            let mut preprocessor = RecordPreprocessor::new();
            let q_start = Pos1(u32::try_from(win_lo.max(1)).unwrap_or(1)).to_zero_based();
            let q_end = Pos0(u32::try_from(win_hi.max(1)).unwrap_or(1));
            let mut feed = query_region_feed(bam_path, chr, q_start, q_end, config, prefilter)?;

            if !feed.next_into(&mut rec)? {
                continue;
            }
            let win_lo_u32 = u32::try_from(win_lo.max(1)).unwrap_or(1);
            let eval_ctx = SweepEvalCtx {
                chr,
                chr_len_u32,
                chr_len_i32,
                reg_start_i32,
                reg_end_i32,
                amp_region,
                check_lo,
                check_hi,
                bam_max_rl,
            };

            loop {
                let handled_via_ext = dedup_hydrator.maybe_hydrate_record(
                    &rec,
                    Some(orig_start_u32),
                    win_lo_u32,
                    Some(bam_path.as_str()),
                    chr,
                    config,
                    prefilter,
                    |ext_rec| {
                        if preprocessor.preprocess_record(ext_rec, config) {
                            any_passed_in_bam = true;
                            evaluate_record_on_spans(
                                ext_rec,
                                &eval_ctx,
                                config,
                                reference,
                                &mut scratch,
                                win_accums,
                            )?;
                        }
                        Ok(())
                    },
                )?;
                if !handled_via_ext && preprocessor.preprocess_record(&rec, config) {
                    any_passed_in_bam = true;
                    evaluate_record_on_spans(
                        &rec,
                        &eval_ctx,
                        config,
                        reference,
                        &mut scratch,
                        win_accums,
                    )?;
                }
                if !feed.next_into(&mut rec)? {
                    break;
                }
            }
        }
        if parent_active_bam_limit.is_none() && bam_idx > 0 && !any_passed_in_bam {
            // Check whether the full target region actually had zero reads in this BAM
            // (matching RecordPreprocessor.java:57-64 across multi-BAM lists).
            let full_qs = orig_region.start.to_zero_based();
            let full_qe = Pos0(orig_region.end.0);
            let mut probe_feed =
                query_region_feed(bam_path, chr, full_qs, full_qe, config, prefilter)?;
            let mut probe_pp = RecordPreprocessor::new();
            let mut probe_has_any = false;
            while probe_feed.next_into(&mut rec)? {
                if probe_pp.preprocess_record(&rec, config) {
                    probe_has_any = true;
                    break;
                }
            }
            if !probe_has_any {
                break;
            }
        }
    }

    // 5. Finalize accumulators and refresh `aligned` variants + counterpart `complex_span_ref`.
    let finalized: Vec<ComplexSpanRefStats> = accums.iter().map(SpanAccum::finalize).collect();
    for (pos, v_idx, span) in candidate_targets {
        let Some(&s_idx) = span_to_idx.get(&span) else {
            continue;
        };
        let Some(stats) = finalized.get(s_idx) else {
            continue;
        };
        let Some(vars) = aligned.get_mut(&pos) else {
            continue;
        };
        let mut updated_desc_clone: Option<(String, Variant)> = None;
        if let Some(vref) = vars.variants.get_mut(v_idx) {
            apply_span_stats_to_variant(vref, stats, config);
            if !vars.var_desc_to_variant.is_empty() {
                updated_desc_clone = Some((vref.description.clone(), vref.clone()));
            }
        }
        if let Some((desc, cloned)) = updated_desc_clone {
            if let Some(slot) = vars.var_desc_to_variant.get_mut(&desc) {
                *slot = cloned;
            }
        }
    }

    for &(pos, span) in counterpart_spans {
        let Some(&s_idx) = span_to_idx.get(&span) else {
            continue;
        };
        let Some(&stats) = finalized.get(s_idx) else {
            continue;
        };
        if let Some(vars) = aligned.get_mut(&pos) {
            if let Some(crate::variations::ComplexSpanRefEntry(_, existing)) = vars
                .complex_span_ref
                .iter_mut()
                .find(|crate::variations::ComplexSpanRefEntry(s, _)| *s == span)
            {
                *existing = stats;
            } else {
                vars.complex_span_ref
                    .push(crate::variations::ComplexSpanRefEntry(span, stats));
            }
        }
    }

    Ok(())
}

/// Reusable pre-window `-t` (`dedup`) same-start hydration state machine (`Issue F Part C`
/// `> 1 Mbp` tile/window boundary duplicate continuity), shared between main pileup (`lib.rs`)
/// and `Switch 52` (`complex_ref.rs`).
pub(crate) struct PreWindowDedupHydrator {
    r_ext: SamRecord,
    hydrated_pre_pos: Option<u32>,
    max_hydrated_pre_pos: u32,
    ext_feed_opt: Option<RecordFeed>,
    peeked_ext: Option<SamRecord>,
}

impl PreWindowDedupHydrator {
    pub(crate) fn new() -> Self {
        Self {
            r_ext: SamRecord::new(),
            hydrated_pre_pos: None,
            max_hydrated_pre_pos: 0,
            ext_feed_opt: None,
            peeked_ext: None,
        }
    }

    pub(crate) fn reset(&mut self) {
        self.hydrated_pre_pos = None;
        self.max_hydrated_pre_pos = 0;
        self.ext_feed_opt = None;
        self.peeked_ext = None;
    }

    #[expect(
        clippy::too_many_arguments,
        reason = "threads explicit window/parent bounds, BAM path, prefilter, and per-record callback without intermediate allocation"
    )]
    pub(crate) fn maybe_hydrate_record<F>(
        &mut self,
        rec: &SamRecord,
        orig_start_opt: Option<u32>,
        win_start_1: u32,
        bam_path_opt: Option<&str>,
        chr: &str,
        config: &Config,
        prefilter: BamPreFilter,
        mut on_record: F,
    ) -> Result<bool, VardictError>
    where
        F: FnMut(&SamRecord) -> Result<(), VardictError>,
    {
        if !config.dedup {
            return Ok(false);
        }
        let (Some(orig_start_u32), Some(first_pos), Some(bam_path)) =
            (orig_start_opt, rec.alignment_start, bam_path_opt)
        else {
            return Ok(false);
        };
        if !(win_start_1 > orig_start_u32 && first_pos.0 < win_start_1) {
            if self.hydrated_pre_pos.is_some() {
                self.hydrated_pre_pos = None;
                self.ext_feed_opt = None;
                self.peeked_ext = None;
            }
            return Ok(false);
        }
        if self.hydrated_pre_pos == Some(first_pos.0) {
            return Ok(true);
        }
        if first_pos.0 <= self.max_hydrated_pre_pos {
            self.ext_feed_opt = None;
            self.peeked_ext = None;
            self.hydrated_pre_pos = None;
            return Ok(false);
        }

        let reuse_open = match (
            self.ext_feed_opt.is_some(),
            self.peeked_ext.as_ref().and_then(|pr| pr.alignment_start),
        ) {
            (true, Some(cur_p)) => {
                cur_p.0 <= first_pos.0 && first_pos.0 - cur_p.0 <= EXT_FEED_REUSE_MAX_GAP_BP
            }
            _ => false,
        };
        if !reuse_open {
            let ext_start_1 = first_pos.0.max(orig_start_u32);
            let ext_q_start = Pos1(ext_start_1).to_zero_based();
            let ext_q_end = Pos0(win_start_1.saturating_sub(1).max(ext_start_1));
            self.ext_feed_opt = Some(query_region_feed(
                bam_path,
                chr,
                ext_q_start,
                ext_q_end,
                config,
                prefilter,
            )?);
            self.peeked_ext = None;
        }
        let mut stop_at_gt = false;
        let mut seen_eq = false;
        if let Some(pr) = self.peeked_ext.take() {
            match pr.alignment_start {
                Some(p) if p.0 < first_pos.0 => {}
                Some(p) if p.0 == first_pos.0 => {
                    seen_eq = true;
                    on_record(&pr)?;
                }
                Some(_) => {
                    self.peeked_ext = Some(pr);
                    stop_at_gt = true;
                }
                None => {
                    self.ext_feed_opt = None;
                    stop_at_gt = true;
                }
            }
        }
        if !stop_at_gt {
            if let Some(ext_feed) = self.ext_feed_opt.as_mut() {
                let mut hit_eof = true;
                let mut broke_unsorted = false;
                while ext_feed.next_into(&mut self.r_ext)? {
                    let Some(p) = self.r_ext.alignment_start else {
                        break;
                    };
                    if seen_eq && p.0 != first_pos.0 {
                        if p.0 > first_pos.0 {
                            self.peeked_ext =
                                Some(std::mem::replace(&mut self.r_ext, SamRecord::new()));
                            hit_eof = false;
                        } else {
                            broke_unsorted = true;
                        }
                        break;
                    }
                    if p.0 < first_pos.0 {
                        continue;
                    }
                    if p.0 > first_pos.0 {
                        self.peeked_ext =
                            Some(std::mem::replace(&mut self.r_ext, SamRecord::new()));
                        hit_eof = false;
                        break;
                    }
                    seen_eq = true;
                    on_record(&self.r_ext)?;
                }
                if hit_eof || broke_unsorted {
                    self.ext_feed_opt = None;
                    if broke_unsorted {
                        self.peeked_ext = None;
                    }
                }
            }
        }
        self.hydrated_pre_pos = Some(first_pos.0);
        self.max_hydrated_pre_pos = self.max_hydrated_pre_pos.max(first_pos.0);
        Ok(seen_eq)
    }
}

#[inline]
fn query_region_feed(
    bam_path: &str,
    chr: &str,
    q_start: Pos0,
    q_end: Pos0,
    config: &Config,
    prefilter: BamPreFilter,
) -> Result<RecordFeed, VardictError> {
    crate::bam::query_region_iter_with_prefilter(
        Path::new(bam_path),
        chr,
        q_start,
        q_end,
        config,
        prefilter,
    )
}

#[derive(Clone, Copy)]
struct SweepEvalCtx<'a> {
    chr: &'a str,
    chr_len_u32: u32,
    chr_len_i32: i32,
    reg_start_i32: i32,
    reg_end_i32: i32,
    amp_region: Option<&'a Region>,
    check_lo: i32,
    check_hi: i32,
    bam_max_rl: i32,
}

#[derive(Clone, Copy)]
struct PreparedRecord {
    read_start: i32,
    read_end: i32,
    start_pos: i32,
    direction: bool,
    total_len_mis: i32,
    cur_max_rl: i32,
    lead_drained: usize,
    used_modified_bufs: bool,
}

#[derive(Clone, Copy)]
struct MateOverlapState {
    rebalance_u_enabled: bool,
    mate_alignment_start: i32,
    overlap_u: bool,
    overlap_second_end_i64: Option<i64>,
    pair_key: (i32, i32, u64),
    allow_u_rebalance: bool,
    track_paired_rev: bool,
}

impl MateOverlapState {
    #[inline]
    fn skip_overlap_second(&self, cur_start: i32) -> bool {
        self.overlap_second_end_i64.is_some_and(|max_s| {
            cur_start >= self.mate_alignment_start && i64::from(cur_start) <= max_s
        })
    }

    #[inline]
    fn skip_overlapping(&self, cur_start: i32) -> bool {
        (self.overlap_u && cur_start >= self.mate_alignment_start)
            || self.skip_overlap_second(cur_start)
    }
}

#[derive(Clone, Copy)]
struct WalkedCigarBounds {
    eff_align_start: i32,
    eff_align_end: i32,
    lead_unwalked_s: u32,
    trail_unwalked_s: u32,
}

fn evaluate_record_on_spans(
    record: &SamRecord,
    ctx: &SweepEvalCtx<'_>,
    config: &Config,
    reference: &mut Reference,
    scratch: &mut ComplexSweepScratch,
    accums: &mut [SpanAccum],
) -> Result<(), VardictError> {
    let Some(prep) = gate_and_realign_record(record, ctx, config, reference, scratch)? else {
        return Ok(());
    };
    let mut modified_bufs: Option<(Vec<u8>, Vec<u8>)> = if prep.used_modified_bufs {
        Some((
            std::mem::take(&mut scratch.seq_buf),
            std::mem::take(&mut scratch.qual_buf),
        ))
    } else {
        None
    };
    let (query_seq, query_qual): (&[u8], &[u8]) = match &modified_bufs {
        Some((s, q)) => (s.as_slice(), q.as_slice()),
        None => (record.sequence.as_slice(), record.quality_scores.as_slice()),
    };

    let mate_state = setup_mate_overlap_state(record, &prep, config, scratch);
    let walked_opt = walk_record_cigar_conflicts(
        record,
        ctx,
        &prep,
        &mate_state,
        query_seq,
        query_qual,
        config,
        reference,
        scratch,
    );
    if let Some(walked) = walked_opt {
        score_and_accumulate_spans(
            record,
            ctx,
            &prep,
            &mate_state,
            &walked,
            query_seq,
            query_qual,
            config,
            reference,
            scratch,
            accums,
        );
    }

    if let Some((s, q)) = modified_bufs.take() {
        scratch.seq_buf = s;
        scratch.qual_buf = q;
    }
    Ok(())
}

/// Job 1: Gate alignment bounds/NM/amplicon filters and apply `CigarModifier` local realignment.
fn gate_and_realign_record(
    record: &SamRecord,
    ctx: &SweepEvalCtx<'_>,
    config: &Config,
    reference: &mut Reference,
    scratch: &mut ComplexSweepScratch,
) -> Result<Option<PreparedRecord>, VardictError> {
    if record
        .alignment_start
        .is_some_and(|p| p.0 > i32::MAX as u32)
        || record
            .mate_alignment_start
            .is_some_and(|p| p.0 > i32::MAX as u32)
    {
        return Ok(None);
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
        return Ok(None);
    }

    let read_start = record
        .alignment_start
        .map_or(0, |p| i32::try_from(p.0).unwrap_or(i32::MAX));
    let read_end = read_start.saturating_add(i32::try_from(ref_span_u64).unwrap_or(i32::MAX));
    if read_start > ctx.reg_end_i32 || read_end <= ctx.reg_start_i32 {
        return Ok(None);
    }

    let direction = (record.flags & 0x10) != 0;
    let exempt_consensus_n = config.exempt_consensus_n(record.consensus_depth.is_some());
    let mut adjusted_nm = record.nm.map_or(0, |n| {
        n.saturating_sub(i32::try_from(insertion_deletion_length).unwrap_or(i32::MAX))
    });
    if exempt_consensus_n && adjusted_nm > 0 {
        let n_cnt = count_aligned_query_ns(&record.cigar, &record.sequence, adjusted_nm);
        adjusted_nm = adjusted_nm.saturating_sub(n_cnt).max(0);
    }
    if record.nm.is_some() {
        let eff_max_mm =
            config.effective_max_mismatches(u32::try_from(ref_span_u64).unwrap_or(u32::MAX));
        if adjusted_nm > i32::try_from(eff_max_mm).unwrap_or(i32::MAX) {
            return Ok(None);
        }
    } else if record.cigar.is_empty() || (record.flags & 0x4) != 0 {
        return Ok(None);
    }
    if record.cigar.is_empty() {
        return Ok(None);
    }

    if let (Some(ref amp_param), Some(amp_reg)) = (&config.amplicon, ctx.amp_region) {
        let (distance_to_amplicon, overlap_fraction) = parse_amp_param(amp_param);
        let is_mate_ref_name_equal =
            record.reference_name.as_deref() == record.mate_reference_name.as_deref();
        if parse_cigar_with_amp_case_ext(
            &record.cigar,
            record,
            is_mate_ref_name_equal,
            amp_reg,
            distance_to_amplicon,
            overlap_fraction,
            config.compat.eqx_cigar_read_length,
            config.amplicon_single_primer,
        ) {
            return Ok(None);
        }
    }

    scratch.cigar_elements.clear();
    scratch.cigar_elements.extend_from_slice(&record.cigar);
    if config.compat.eqx_cigar_read_length {
        coalesce_eqx_into_match(&mut scratch.cigar_elements);
    }
    if config.compat.cigar_strip_outer_hard_clips {
        strip_outer_positive_hard_clips_and_pads(&mut scratch.cigar_elements);
    }

    let lead_clip_u32 = scratch
        .cigar_elements
        .iter()
        .find(|&&(_, k)| !matches!(k, CigarKind::HardClip | CigarKind::Pad))
        .map_or(0u32, |&(l, k)| {
            if matches!(k, CigarKind::SoftClip | CigarKind::Insertion) {
                l
            } else {
                0
            }
        });
    let trail_clip_u32 = scratch
        .cigar_elements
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

    let rebalance_u_enabled =
        config.unique_mode_alignment_enabled && config.compat.mate_overlap_both_strands;
    if !rebalance_u_enabled {
        let qlen_pad = if config.realign == 1 {
            i32::try_from(record.sequence.len()).unwrap_or(i32::MAX)
        } else {
            0
        };
        let reach_lo = read_start
            .saturating_sub(
                i32::try_from(lead_clip_u32)
                    .unwrap_or(i32::MAX)
                    .max(qlen_pad),
            )
            .saturating_sub(16);
        let reach_hi = read_end
            .saturating_add(
                i32::try_from(trail_clip_u32)
                    .unwrap_or(i32::MAX)
                    .max(qlen_pad),
            )
            .saturating_add(16);
        if reach_hi < ctx.check_lo || reach_lo > ctx.check_hi {
            return Ok(None);
        }
    }

    if config.is_long_read_preset() && !config.reference.is_empty() {
        let need_lo = u32::try_from(read_start.max(1))
            .unwrap_or(1)
            .saturating_sub(lead_clip_u32)
            .saturating_sub(16)
            .max(1);
        let align_last =
            u32::try_from(read_end.saturating_sub(1).max(read_start).max(1)).unwrap_or(u32::MAX);
        let mut need_hi = align_last.saturating_add(trail_clip_u32);
        if config.realign == 1 {
            let seq_span_hi = u32::try_from(read_start.max(1))
                .unwrap_or(1)
                .saturating_add(u32::try_from(record.sequence.len()).unwrap_or(u32::MAX));
            need_hi = need_hi.max(seq_span_hi);
        }
        need_hi = need_hi.saturating_add(16);
        let _ = crate::reference::ensure_overhang_reference_loaded(
            ctx.chr,
            need_lo,
            need_hi,
            ctx.chr_len_u32,
            config,
            reference,
        )?;
    }

    let mut start_pos = read_start;
    let mut lead_drained: usize = 0;
    let mut used_modified_bufs = false;

    if config.realign == 1 {
        let qlen = i32::try_from(record.sequence.len()).unwrap_or(i32::MAX);
        let span_end = read_end.max(read_start.saturating_add(qlen));
        let ext_start =
            read_start.saturating_sub(i32::try_from(lead_clip_u32).unwrap_or(i32::MAX).max(qlen));
        let ext_end =
            span_end.saturating_add(i32::try_from(trail_clip_u32).unwrap_or(i32::MAX).max(qlen));
        let (ref_slice, ref_start) = Reference::contiguous_or_stitched_slice_cached(
            reference,
            ctx.chr,
            read_start,
            span_end,
            ext_start,
            ext_end,
            &mut scratch.seam_cache,
            &mut scratch.seam_ref,
        );
        let run_fallback = match *scratch.cigar_elements.as_slice() {
            [(mch_u32, CigarKind::Match)] if i32::try_from(mch_u32).is_ok_and(|m| m > 0) => {
                if crate::cigar::modify::modify_single_match_in_place_ext(
                    &mut start_pos,
                    mch_u32 as i32,
                    &mut scratch.cigar_elements,
                    &record.sequence,
                    ref_slice,
                    ref_start,
                    exempt_consensus_n,
                )
                .is_err()
                {
                    return Ok(None);
                }
                false
            }
            _ => match crate::cigar::modify::modify_pure_sm_in_place_ext(
                &mut start_pos,
                &mut scratch.cigar_elements,
                &record.sequence,
                &record.quality_scores,
                ref_slice,
                ref_start,
                &reference.seed,
                ctx.bam_max_rl,
                config,
                exempt_consensus_n,
            ) {
                Ok(crate::cigar::modify::PureSmOutcome::Handled) => false,
                Ok(crate::cigar::modify::PureSmOutcome::Fallback) => true,
                Err(_) => return Ok(None),
            },
        };
        if run_fallback {
            scratch.seq_buf.clear();
            scratch.seq_buf.extend_from_slice(&record.sequence);
            scratch.qual_buf.clear();
            scratch.qual_buf.extend_from_slice(&record.quality_scores);
            let q_seq = std::mem::take(&mut scratch.seq_buf);
            let q_qual = std::mem::take(&mut scratch.qual_buf);
            let mut c_str = std::mem::take(&mut scratch.cigar_str);
            c_str.clear();
            crate::bam::push_cigar_string(&mut c_str, &scratch.cigar_elements);
            let mut modifier = crate::cigar::modify::CigarModifier::new(
                start_pos,
                c_str,
                q_seq,
                q_qual,
                ref_slice,
                ref_start,
                &reference.seed,
                i32::try_from(insertion_deletion_length).unwrap_or(i32::MAX),
                ctx.bam_max_rl,
                config,
            )
            .with_exempt_query_n(exempt_consensus_n);
            match modifier.modify_cigar_preserving_buffers() {
                Ok(modified) => {
                    start_pos = modified.position;
                    if crate::cigar::parse_cigar_into(&modified.cigar, &mut scratch.cigar_elements)
                        .is_none()
                    {
                        scratch.cigar_elements.clear();
                        scratch.cigar_elements.extend_from_slice(&record.cigar);
                        if config.compat.eqx_cigar_read_length {
                            coalesce_eqx_into_match(&mut scratch.cigar_elements);
                        }
                        if config.compat.cigar_strip_outer_hard_clips {
                            strip_outer_positive_hard_clips_and_pads(&mut scratch.cigar_elements);
                        }
                    }
                    lead_drained = modified.lead_drained;
                    scratch.seq_buf = modified.query_seq;
                    scratch.qual_buf = modified.query_qual;
                    scratch.cigar_str = modified.cigar;
                    used_modified_bufs = true;
                }
                Err(_) => {
                    let (c_str, q_seq, q_qual) = modifier.into_buffers();
                    scratch.cigar_str = c_str;
                    scratch.seq_buf = q_seq;
                    scratch.qual_buf = q_qual;
                    return Ok(None);
                }
            }
        }
    }

    if should_drop_bilateral_soft_clip(config, &scratch.cigar_elements) {
        return Ok(None);
    }

    let include_eqx = config.compat.eqx_cigar_read_length;
    let read_len_match_ins =
        get_match_insertion_length_compat(&scratch.cigar_elements, include_eqx);
    if config.minmatch != 0 && read_len_match_ins < config.minmatch {
        return Ok(None);
    }
    let total_len_mis = i32::try_from(get_soft_clipped_length_compat(
        &scratch.cigar_elements,
        include_eqx,
    ))
    .unwrap_or(i32::MAX);
    let cur_max_rl = ctx.bam_max_rl.max(total_len_mis);

    if config.skip_secondary_and_supplementary() && (record.flags & 0x800) != 0 {
        return Ok(None);
    }

    if let Some(cut_site) = config.crispr_cutting_site {
        if cut_site != 0 {
            if let Some(filter_bp) = config.crispr_flanking_size {
                if filter_bp != 0 {
                    let rlen3 = i64::from(get_aligned_length_md_eqx(&scratch.cigar_elements));
                    let cut_site_64 = i64::from(cut_site);
                    let start_pos_64 = i64::from(start_pos);
                    let filter_bp_64 = i64::from(filter_bp);
                    if !(cut_site_64 - start_pos_64 > filter_bp_64
                        && start_pos_64 + rlen3 - cut_site_64 > filter_bp_64)
                    {
                        return Ok(None);
                    }
                }
            }
        }
    }

    Ok(Some(PreparedRecord {
        read_start,
        read_end,
        start_pos,
        direction,
        total_len_mis,
        cur_max_rl,
        lead_drained,
        used_modified_bufs,
    }))
}

/// Job 2: Prepare `-u` / `--u2` + `Switch 34` overlapping-mate state (`CigarParser.java:332-380`).
fn setup_mate_overlap_state(
    record: &SamRecord,
    prep: &PreparedRecord,
    config: &Config,
    scratch: &mut ComplexSweepScratch,
) -> MateOverlapState {
    let rebalance_u_enabled =
        config.unique_mode_alignment_enabled && config.compat.mate_overlap_both_strands;
    let mate_alignment_start = record
        .mate_alignment_start
        .map_or(0, |p| i32::try_from(p.0).unwrap_or(i32::MAX));
    let paired_same_chr = (config.unique_mode_alignment_enabled
        || config.unique_mode_second_in_pair_enabled)
        && is_paired_and_same_chromosome(record);
    let overlap_u = config.unique_mode_alignment_enabled && !prep.direction && paired_same_chr;
    let overlap_second =
        config.unique_mode_second_in_pair_enabled && (record.flags & 0x80) != 0 && paired_same_chr;
    let overlap_second_end_i64: Option<i64> = if !overlap_second {
        None
    } else if prep.start_pos >= mate_alignment_start {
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

    if rebalance_u_enabled
        && ((scratch.pending_count > scratch.evict_watermark
            && prep.read_start > scratch.min_expected_mate_pos)
            || (scratch.pending_count > MAX_PENDING_OVERLAP_MATES
                && prep.read_start > scratch.max_expected_mate_pos))
    {
        scratch.evict_stale_overlap_mates(prep.read_start);
    }
    let pair_lo_pos = prep.read_start.min(mate_alignment_start);
    let pair_hi_pos = prep.read_start.max(mate_alignment_start);
    let qname_hash = if rebalance_u_enabled && paired_same_chr {
        hash_qname(&record.name)
    } else {
        0
    };
    let pair_key = (pair_lo_pos, pair_hi_pos, qname_hash);
    let has_pending_fwd = rebalance_u_enabled
        && prep.direction
        && paired_same_chr
        && scratch
            .pending_mates
            .get(&pair_key)
            .is_some_and(|b| b.iter().any(|m| m.is_skipped_fwd && m.qname == record.name));
    let has_pending_rev = rebalance_u_enabled
        && overlap_u
        && mate_alignment_start < prep.read_start
        && scratch.pending_mates.get(&pair_key).is_some_and(|b| {
            b.iter()
                .any(|m| !m.is_skipped_fwd && m.qname == record.name)
        });
    let allow_u_rebalance = rebalance_u_enabled
        && overlap_u
        && (mate_alignment_start >= prep.read_start || has_pending_rev);
    let track_paired_rev = rebalance_u_enabled
        && prep.direction
        && paired_same_chr
        && (has_pending_fwd
            || (mate_alignment_start >= prep.read_start && prep.read_end >= mate_alignment_start));

    MateOverlapState {
        rebalance_u_enabled,
        mate_alignment_start,
        overlap_u,
        overlap_second_end_i64,
        pair_key,
        allow_u_rebalance,
        track_paired_rev,
    }
}

/// Job 3: Walk CIGAR once into scratch (`aligned_runs`, `mismatches`, `deletions`, `insertions`,
/// `interior_sclips`), handling `H`/`P`-adjacent soft-clips and 5' repeat left-alignment.
#[expect(
    clippy::too_many_arguments,
    reason = "borrows pre-decoded query/qual slices, scalar eval/mate contexts, and scratch buffers without heap allocation"
)]
fn walk_record_cigar_conflicts(
    record: &SamRecord,
    ctx: &SweepEvalCtx<'_>,
    prep: &PreparedRecord,
    mate: &MateOverlapState,
    query_seq: &[u8],
    query_qual: &[u8],
    config: &Config,
    reference: &Reference,
    scratch: &mut ComplexSweepScratch,
) -> Option<WalkedCigarBounds> {
    scratch.aligned_runs.clear();
    scratch.mismatches.clear();
    scratch.deletions.clear();
    scratch.insertions.clear();
    scratch.interior_sclips.clear();
    scratch.hit_spans.clear();
    scratch.overlap_votes.clear();

    let eff_max_rl = config.effective_realign_window(prep.cur_max_rl);
    let sanitize_iupac = config.compat.sanitize_iupac_alt_alleles;
    let n_ops = scratch.cigar_elements.len();
    let first_non_hp = scratch
        .cigar_elements
        .iter()
        .position(|&(_, k)| !matches!(k, CigarKind::HardClip | CigarKind::Pad));
    let last_non_hp = scratch
        .cigar_elements
        .iter()
        .rposition(|&(_, k)| !matches!(k, CigarKind::HardClip | CigarKind::Pad));
    let mut cur_ref = prep.start_pos;
    let mut read_pos_inc: usize = 0;
    let mut eff_align_start = prep.start_pos;
    let mut eff_align_end = prep.start_pos.saturating_sub(1);
    let mut lead_unwalked_s: u32 = 0;
    let mut trail_unwalked_s: u32 = 0;

    for ci in 0..n_ops {
        let Some(&(elen, raw_op)) = scratch.cigar_elements.get(ci) else {
            break;
        };
        let is_lead_edge = Some(ci) == first_non_hp;
        let is_trail_edge = !is_lead_edge && Some(ci) == last_non_hp;
        let op = if (is_lead_edge || is_trail_edge) && raw_op == CigarKind::Insertion {
            CigarKind::SoftClip
        } else {
            raw_op
        };
        match op {
            CigarKind::HardClip | CigarKind::Pad => {}
            CigarKind::SoftClip => {
                let in_u_here = mate.overlap_u && cur_ref >= mate.mate_alignment_start;
                if is_lead_edge && !in_u_here && !mate.skip_overlap_second(cur_ref) {
                    let is_chim = !config.chimeric
                        && {
                            if elen >= 20 && record.sa.is_some() {
                                record.sa.as_deref().is_some_and(|sa| {
                                    is_read_chimeric_with_sa(
                                        record,
                                        prep.start_pos,
                                        sa,
                                        prep.direction,
                                        true,
                                        eff_max_rl,
                                        false,
                                    )
                                })
                            } else if elen as usize >= 17 {
                                reverse_complement_seed17(record, 0, elen as usize, true)
                                    .and_then(|rc| reference.seed.get(rc.as_slice()))
                                    .is_some_and(|hits| {
                                        matches!(hits, [pos0] if (i64::from(cur_ref) - i64::from(*pos0)).abs()
                                            < 2 * i64::from(eff_max_rl))
                                    })
                            } else {
                                false
                            }
                        };
                    if is_chim {
                        lead_unwalked_s = elen;
                    } else {
                        let mut rem = elen;
                        let mut walk_pos = cur_ref;
                        while rem > 0 && walk_pos - 1 > 0 {
                            let prev_p = walk_pos - 1;
                            let Ok(prev_u) = u32::try_from(prev_p) else {
                                break;
                            };
                            let Some(rb) = reference.get_base(ctx.chr, prev_u) else {
                                break;
                            };
                            let q_idx = rem as usize - 1;
                            let Some(&qb) = query_seq.get(q_idx) else {
                                break;
                            };
                            let bq = query_qual
                                .get(q_idx)
                                .copied()
                                .unwrap_or(33)
                                .saturating_sub(33);
                            if qb == rb && bq > 10 {
                                walk_pos = prev_p;
                                rem -= 1;
                            } else {
                                break;
                            }
                        }
                        lead_unwalked_s = rem;
                        if walk_pos < cur_ref {
                            eff_align_start = walk_pos;
                            scratch.aligned_runs.push(AlignedRun {
                                ref_start: walk_pos,
                                len: cur_ref.saturating_sub(walk_pos),
                                q_start: rem as usize,
                                from_sclip_walk: true,
                            });
                        }
                    }
                    read_pos_inc = read_pos_inc.saturating_add(elen as usize);
                } else if is_trail_edge && !in_u_here && !mate.skip_overlap_second(cur_ref) {
                    let is_chim = !config.chimeric
                        && {
                            if elen >= 20 && record.sa.is_some() {
                                record.sa.as_deref().is_some_and(|sa| {
                                    is_read_chimeric_with_sa(
                                        record,
                                        prep.start_pos,
                                        sa,
                                        prep.direction,
                                        false,
                                        eff_max_rl,
                                        false,
                                    )
                                })
                            } else if elen as usize >= 17 {
                                reverse_complement_seed17(
                                    record,
                                    -(elen as isize),
                                    elen as usize,
                                    false,
                                )
                                .and_then(|rc| reference.seed.get(rc.as_slice()))
                                .is_some_and(|hits| {
                                    matches!(hits, [pos0] if (i64::from(cur_ref) - i64::from(*pos0)).abs()
                                        < 2 * i64::from(eff_max_rl))
                                })
                            } else {
                                false
                            }
                        };
                    if is_chim {
                        trail_unwalked_s = elen;
                        read_pos_inc = read_pos_inc.saturating_add(elen as usize);
                    } else {
                        let walk_q_start = read_pos_inc;
                        let walk_ref_start = cur_ref;
                        let mut rem = elen;
                        while rem > 0 && read_pos_inc < query_seq.len() {
                            let Ok(cu) = u32::try_from(cur_ref) else {
                                break;
                            };
                            let Some(rb) = reference.get_base(ctx.chr, cu) else {
                                break;
                            };
                            let Some(&qb) = query_seq.get(read_pos_inc) else {
                                break;
                            };
                            let bq = query_qual
                                .get(read_pos_inc)
                                .copied()
                                .unwrap_or(33)
                                .saturating_sub(33);
                            if qb == rb && bq > 10 {
                                eff_align_end = cur_ref;
                                cur_ref = cur_ref.saturating_add(1);
                                read_pos_inc += 1;
                                rem -= 1;
                            } else {
                                break;
                            }
                        }
                        if cur_ref > walk_ref_start {
                            scratch.aligned_runs.push(AlignedRun {
                                ref_start: walk_ref_start,
                                len: cur_ref.saturating_sub(walk_ref_start),
                                q_start: walk_q_start,
                                from_sclip_walk: true,
                            });
                        }
                        trail_unwalked_s = rem;
                        read_pos_inc = read_pos_inc.saturating_add(rem as usize);
                    }
                } else {
                    if is_lead_edge {
                        lead_unwalked_s = elen;
                    } else if is_trail_edge {
                        trail_unwalked_s = elen;
                    } else if elen > 0 {
                        scratch.interior_sclips.push(cur_ref);
                    }
                    read_pos_inc = read_pos_inc.saturating_add(elen as usize);
                }
            }
            CigarKind::Skip => {
                let step = i32::try_from(elen).unwrap_or(i32::MAX);
                cur_ref = cur_ref.saturating_add(step);
            }
            CigarKind::Deletion => {
                let step = i32::try_from(elen).unwrap_or(i32::MAX);
                if step > 0 && !skip_indel_next_to_intron(&scratch.cigar_elements, ci) {
                    let mut d_lo = cur_ref;
                    let d_hi = cur_ref.saturating_add(step.saturating_sub(1));
                    eff_align_end = eff_align_end.max(d_hi);
                    // Left-align `d_lo` across cyclic tandem repeats before checking `check_hi`.
                    for _ in 0..crate::variations::MAX_REPEAT_AMBIG_SCAN_BP {
                        if d_lo <= 1 {
                            break;
                        }
                        let prev_p = d_lo - 1;
                        let tail_p = d_lo.saturating_add(step.saturating_sub(1));
                        let (Ok(pu), Ok(tu)) = (u32::try_from(prev_p), u32::try_from(tail_p))
                        else {
                            break;
                        };
                        let prev_b = reference
                            .get_base(ctx.chr, pu)
                            .and_then(crate::variations::normalize_fasta_anchor_byte);
                        let tail_b = reference
                            .get_base(ctx.chr, tu)
                            .and_then(crate::variations::normalize_fasta_anchor_byte);
                        if prev_b.is_some() && prev_b == tail_b {
                            d_lo = prev_p;
                        } else {
                            break;
                        }
                    }
                    if d_hi >= ctx.check_lo && d_lo <= ctx.check_hi {
                        scratch.deletions.push((d_lo, d_hi));
                    }
                }
                cur_ref = cur_ref.saturating_add(step);
            }
            CigarKind::Insertion => {
                let ins_usize = elen as usize;
                if ins_usize > 0 && !skip_indel_next_to_intron(&scratch.cigar_elements, ci) {
                    let j_raw = cur_ref.saturating_sub(1);
                    let mut j_lo = j_raw;
                    let mut j_hi = j_raw;
                    if first_non_hp.is_some_and(|f| {
                        ci == f + 1
                            && scratch
                                .cigar_elements
                                .get(f)
                                .is_some_and(|&(_, k)| k == CigarKind::SoftClip)
                    }) {
                        j_hi = cur_ref;
                    }
                    if j_raw >= ctx.check_lo {
                        if let Some(sub) =
                            query_seq.get(read_pos_inc..read_pos_inc.saturating_add(ins_usize))
                        {
                            if !sub.is_empty()
                                && sub.iter().all(|&b| matches!(b, b'A' | b'T' | b'G' | b'C'))
                            {
                                let (adj_pos, _) = crate::realign::adj_ins_pos_slice(
                                    j_raw, sub, reference, ctx.chr,
                                );
                                if adj_pos < j_lo {
                                    j_lo = adj_pos;
                                }
                            }
                        }
                    }
                    if j_hi >= ctx.check_lo.saturating_sub(1)
                        && j_lo <= ctx.check_hi.saturating_add(1)
                    {
                        scratch.insertions.push((j_lo, j_hi));
                    }
                }
                read_pos_inc = read_pos_inc.saturating_add(ins_usize);
            }
            CigarKind::Match | CigarKind::SequenceMatch | CigarKind::SequenceMismatch => {
                let m_len = i32::try_from(elen).unwrap_or(i32::MAX);
                if m_len > 0 {
                    let m_end = cur_ref.saturating_add(m_len.saturating_sub(1));
                    if eff_align_end < prep.start_pos {
                        eff_align_start = eff_align_start.min(cur_ref);
                    }
                    eff_align_end = eff_align_end.max(m_end);
                    scratch.aligned_runs.push(AlignedRun {
                        ref_start: cur_ref,
                        len: m_len,
                        q_start: read_pos_inc,
                        from_sclip_walk: false,
                    });
                    let ov_lo = cur_ref.max(ctx.check_lo);
                    let ov_hi = m_end.min(ctx.check_hi);
                    if ov_lo <= ov_hi {
                        for p in ov_lo..=ov_hi {
                            let off = (p - cur_ref) as usize;
                            let q_idx = read_pos_inc.saturating_add(off);
                            let Some(&qb) = query_seq.get(q_idx) else {
                                break;
                            };
                            if matches!(qb, b'N' | b'n') {
                                continue;
                            }
                            if let Ok(pu) = u32::try_from(p) {
                                if let Some(rb) = reference.get_base(ctx.chr, pu) {
                                    if !matches!(rb, b'N' | b'n')
                                        && !query_matches_ref_base(qb, rb, sanitize_iupac)
                                    {
                                        scratch.mismatches.push(p);
                                    }
                                }
                            }
                        }
                    }
                    cur_ref = cur_ref.saturating_add(m_len);
                }
                read_pos_inc = read_pos_inc.saturating_add(elen as usize);
            }
        }
    }

    (eff_align_end >= eff_align_start).then_some(WalkedCigarBounds {
        eff_align_start,
        eff_align_end,
        lead_unwalked_s,
        trail_unwalked_s,
    })
}

/// Job 4: Score `M_conflict` across active spans in `[eff_align_start ..= eff_align_end]`,
/// co-accumulate all 10 reference stats, and commit `-u` + `Switch 34` mate-overlap votes.
#[expect(
    clippy::too_many_arguments,
    reason = "borrows pre-scanned read/walk contexts, query slices, reference, and span accumulators without intermediate allocation"
)]
fn score_and_accumulate_spans(
    record: &SamRecord,
    ctx: &SweepEvalCtx<'_>,
    prep: &PreparedRecord,
    mate: &MateOverlapState,
    walked: &WalkedCigarBounds,
    query_seq: &[u8],
    query_qual: &[u8],
    config: &Config,
    reference: &Reference,
    scratch: &mut ComplexSweepScratch,
    accums: &mut [SpanAccum],
) {
    let lo_idx = accums.partition_point(|a| a.anchor_p < walked.eff_align_start);
    if lo_idx >= accums.len() {
        return;
    }

    let sanitize_iupac = config.compat.sanitize_iupac_alt_alleles;
    let mut min_meth_pos = i32::MAX;
    let mut max_meth_pos = i32::MIN;

    for idx in lo_idx..accums.len() {
        let Some(acc) = accums.get(idx) else {
            break;
        };
        let anchor_p = acc.anchor_p;
        if anchor_p > walked.eff_align_end {
            break;
        }
        if mate.skip_overlap_second(anchor_p) {
            continue;
        }
        let in_u_rebal_at_anchor = if !mate.rebalance_u_enabled {
            if mate.skip_overlapping(anchor_p) {
                continue;
            }
            false
        } else if mate.overlap_u && anchor_p >= mate.mate_alignment_start {
            if !mate.allow_u_rebalance {
                continue;
            }
            true
        } else {
            false
        };

        let Some((anchor_qual, q_span_lo, q_span_hi, from_walk)) = read_passes_conflict_span(
            acc.span,
            ctx.chr,
            ctx.chr_len_i32,
            prep.total_len_mis,
            prep.direction,
            sanitize_iupac,
            walked,
            query_seq,
            query_qual,
            &scratch.aligned_runs,
            &scratch.mismatches,
            &scratch.deletions,
            &scratch.insertions,
            &scratch.interior_sclips,
            reference,
            config,
        ) else {
            continue;
        };

        // In `CigarParser:1709`, `in_u_rebalance` does not walk soft-clips.
        if in_u_rebal_at_anchor && from_walk {
            continue;
        }

        if in_u_rebal_at_anchor {
            if let Ok(u_idx) = u32::try_from(idx) {
                scratch.overlap_votes.push(u_idx);
            }
        } else {
            let cs = acc.span.canon_start();
            min_meth_pos = min_meth_pos.min(cs);
            max_meth_pos = max_meth_pos.max(cs);
            scratch
                .hit_spans
                .push((idx, anchor_qual, q_span_lo, q_span_hi));
            if mate.track_paired_rev {
                if let Ok(u_idx) = u32::try_from(idx) {
                    scratch.overlap_votes.push(u_idx);
                }
            }
        }
    }

    if !scratch.hit_spans.is_empty() {
        let phys_orient = classify_physical_read_orientation(record);
        let (hp, ps) = if config.is_long_read_preset() {
            (record.hp.unwrap_or(0), record.ps.unwrap_or(0))
        } else {
            (0, 0)
        };
        if let Some(ref mut cpg_idx) = scratch.cpg_idx {
            cpg_idx.populate_from_record(record, reference, ctx.chr, min_meth_pos, max_meth_pos);
        }
        // Note: once a read overlaps `orig_region` (`read_start <= reg_end && read_end > reg_start`),
        // any target span (including upstream Sw35 left-aligned repeat anchors) is evaluated
        // identically across tiled and untiled runs.
        for &(idx, anchor_qual, q_lo, q_hi) in &scratch.hit_spans {
            let Some(acc) = accums.get_mut(idx) else {
                continue;
            };
            if prep.direction {
                acc.rev = acc.rev.saturating_add(1);
            } else {
                acc.fwd = acc.fwd.saturating_add(1);
            }
            if anchor_qual >= config.base_qual {
                acc.hicnt = acc.hicnt.saturating_add(1);
            }
            let orient = classify_span_orientation(
                record,
                config,
                phys_orient,
                prep.lead_drained,
                q_lo,
                q_hi,
            );
            match orient {
                ReadOrientation::Unpaired => {}
                ReadOrientation::F1R2 => acc.f1r2 = acc.f1r2.saturating_add(1),
                ReadOrientation::F2R1 => acc.f2r1 = acc.f2r1.saturating_add(1),
                ReadOrientation::DuplexBalanced => {
                    acc.duplex_cnt = acc.duplex_cnt.saturating_add(1)
                }
            }
            match hp {
                1 => acc.hp1 = acc.hp1.saturating_add(1),
                2 => acc.hp2 = acc.hp2.saturating_add(1),
                _ => {}
            }
            if ps > 0 {
                acc.ps.observe(ps);
            }
            if let Some(cpg_idx) = scratch.cpg_idx.as_deref() {
                let cs = acc.span.canon_start();
                let (ms, mc) = cpg_idx
                    .query_indexed(cs)
                    .unwrap_or_else(|| cpg_idx.query_cis_window(cs, record, reference, ctx.chr));
                if mc > 0 {
                    acc.meth_sum = acc.meth_sum.saturating_add(ms);
                    acc.meth_cnt = acc.meth_cnt.saturating_add(mc);
                }
            }
        }
    }

    if (mate.allow_u_rebalance || mate.track_paired_rev)
        && (!scratch.overlap_votes.is_empty()
            || (!scratch.pending_mates.is_empty()
                && scratch.pending_mates.contains_key(&mate.pair_key)))
    {
        scratch.commit_overlap_votes(
            record,
            !prep.direction,
            mate.pair_key,
            mate.mate_alignment_start,
            accums,
        );
    }
}

#[expect(
    clippy::too_many_arguments,
    reason = "borrows pre-scanned per-read alignment slices without heap allocation"
)]
fn read_passes_conflict_span(
    span: ComplexConflictSpan,
    chr: &str,
    chr_len_i32: i32,
    total_len_mis: i32,
    direction: bool,
    sanitize_iupac: bool,
    walked: &WalkedCigarBounds,
    query_seq: &[u8],
    query_qual: &[u8],
    aligned_runs: &[AlignedRun],
    mismatches: &[i32],
    deletions: &[(i32, i32)],
    insertions: &[(i32, i32)],
    interior_sclips: &[i32],
    reference: &Reference,
    config: &Config,
) -> Option<(f64, usize, usize, bool)> {
    let anchor_p = span.anchor_pos();
    if anchor_p < walked.eff_align_start || anchor_p > walked.eff_align_end {
        return None;
    }
    if let ComplexConflictSpan::FivePrimeIns { s, .. } = span {
        if (chr_len_i32 <= 0 || s < chr_len_i32) && walked.eff_align_end < s.saturating_add(1) {
            return None;
        }
    }

    // 1. Soft-clip conflict check (`S` inside span/repeat, `5'S@ambig_lo..=ambig_hi`, `3'S`, interior `S`).
    let (sclip_lo, sclip_hi) = match span {
        ComplexConflictSpan::Span { s, e, .. } => (s, e),
        ComplexConflictSpan::FivePrimeDel {
            ambig_lo, ambig_hi, ..
        }
        | ComplexConflictSpan::FivePrimeIns {
            ambig_lo, ambig_hi, ..
        } => (ambig_lo, ambig_hi),
        ComplexConflictSpan::SingleBase { s } => (s, s),
    };
    // Peel back terminal `CigarModifier` soft-clip mismatch bridges (`<= 3` matching bases
    // separating a captured mismatch from an unwalked soft-clip) only while the soft-clip edge
    // sits outside `[sclip_lo ..= sclip_hi]`, then test interval overlap against
    // `[sclip_lo ..= sclip_hi]` so 1–2 bp spans never overshoot while adapter-bearing WT reads
    // walking clean `REF` bases past `[sclip_lo ..= sclip_hi]` remain preserved.
    if walked.lead_unwalked_s > 0 {
        let mut eff_sclip_start = walked.eff_align_start;
        while eff_sclip_start < sclip_lo {
            let Some(&mm_p) = mismatches
                .get(mismatches.partition_point(|&p| p < eff_sclip_start))
                .filter(|&&p| p <= eff_sclip_start.saturating_add(3))
            else {
                break;
            };
            let Some(next_s) = mm_p.checked_add(1) else {
                break;
            };
            eff_sclip_start = next_s;
        }
        if walked.eff_align_start <= sclip_hi && eff_sclip_start >= sclip_lo {
            return None;
        }
    }
    if walked.trail_unwalked_s > 0 {
        let mut eff_sclip_end = walked.eff_align_end;
        while eff_sclip_end > sclip_hi {
            let Some(&mm_p) = mismatches
                .partition_point(|&p| p <= eff_sclip_end)
                .checked_sub(1)
                .and_then(|i| mismatches.get(i))
                .filter(|&&p| p >= eff_sclip_end.saturating_sub(3))
            else {
                break;
            };
            let Some(next_e) = mm_p.checked_sub(1) else {
                break;
            };
            eff_sclip_end = next_e;
        }
        if walked.eff_align_end >= sclip_lo && eff_sclip_end <= sclip_hi {
            return None;
        }
    }
    for &is_ref in interior_sclips {
        if is_ref.saturating_sub(1) <= sclip_hi && is_ref >= sclip_lo {
            return None;
        }
    }

    // 2. Locate `anchor_p` in `aligned_runs` and verify non-`'N'`, non-trimmed `REF` match.
    let run_idx = aligned_runs
        .partition_point(|r| r.ref_start.saturating_add(r.len.saturating_sub(1)) < anchor_p);
    let run = aligned_runs.get(run_idx)?;
    if anchor_p < run.ref_start {
        // `anchor_p` fell inside a `Deletion` or `Skip`.
        return None;
    }
    let anchor_off = usize::try_from(anchor_p - run.ref_start).ok()?;
    let anchor_q_idx = run.q_start.saturating_add(anchor_off);
    if !run.from_sclip_walk && config.trim_bases_after != 0 {
        let dist = if direction {
            i64::from(total_len_mis) - (anchor_q_idx as i64)
        } else {
            anchor_q_idx as i64
        };
        if dist > i64::from(config.trim_bases_after) {
            return None;
        }
    }
    let qb = *query_seq.get(anchor_q_idx)?;
    let anchor_u32 = u32::try_from(anchor_p).ok()?;
    let ref_base = reference.get_base(chr, anchor_u32)?;
    if !query_matches_ref_base(qb, ref_base, sanitize_iupac) {
        return None;
    }
    let anchor_qual = qual_phred(query_qual, anchor_q_idx);

    // 3. Deletion conflict check (including 5'/3' cyclic repeat ambiguity range `[ambig_lo ..= ambig_hi]`).
    let (del_lo, del_hi) = match span {
        ComplexConflictSpan::Span { s, e, .. } => (s, e),
        ComplexConflictSpan::FivePrimeDel {
            ambig_lo, ambig_hi, ..
        } => (ambig_lo.saturating_add(1), ambig_hi),
        ComplexConflictSpan::FivePrimeIns {
            s,
            ambig_lo,
            ambig_hi,
        } => (ambig_lo, ambig_hi.max(s.saturating_add(1))),
        ComplexConflictSpan::SingleBase { s } => (s, s),
    };
    for &(d_s, d_e) in deletions {
        if d_s <= del_hi && d_e >= del_lo {
            return None;
        }
    }

    // 4. Insertion conflict check (including 3' cyclic repeat ambiguity range `..=ambig_hi`).
    let ins_range = match span {
        ComplexConflictSpan::Span {
            s,
            e,
            single_ref_multi_alt,
        } => {
            if s < e {
                Some((s, e - 1))
            } else if single_ref_multi_alt {
                Some((s.saturating_sub(1), s))
            } else {
                None
            }
        }
        ComplexConflictSpan::FivePrimeDel {
            ambig_lo, ambig_hi, ..
        }
        | ComplexConflictSpan::FivePrimeIns {
            ambig_lo, ambig_hi, ..
        } => Some((ambig_lo, ambig_hi)),
        ComplexConflictSpan::SingleBase { .. } => None,
    };
    if let Some((i_lo, i_hi)) = ins_range {
        for &(j_lo, j_hi) in insertions {
            if j_lo <= i_hi && j_hi >= i_lo {
                return None;
            }
        }
    }

    // 5. Base mismatch conflict check across `[mm_lo ..= mm_hi]`.
    let (mm_lo, mm_hi) = match span {
        ComplexConflictSpan::Span { s, e, .. } => (s, e),
        ComplexConflictSpan::FivePrimeDel { s, e, .. } => (s.saturating_add(1), e),
        ComplexConflictSpan::FivePrimeIns { s, .. } | ComplexConflictSpan::SingleBase { s } => {
            (s, s)
        }
    };
    let mm_idx = mismatches.partition_point(|&p| p < mm_lo);
    if mismatches.get(mm_idx).is_some_and(|&p| p <= mm_hi) {
        return None;
    }

    // 6. Compute covered query span `[q_span_lo ..= q_span_hi]` across `[mm_lo ..= mm_hi]`.
    let mut q_span_lo = anchor_q_idx;
    let mut q_span_hi = anchor_q_idx;
    for r in aligned_runs.get(run_idx..).unwrap_or(&[]) {
        if r.ref_start > mm_hi {
            break;
        }
        let r_end = r.ref_start.saturating_add(r.len.saturating_sub(1));
        let ov_s = r.ref_start.max(mm_lo);
        let ov_e = r_end.min(mm_hi);
        if ov_s <= ov_e {
            if let (Ok(os), Ok(oe)) = (
                usize::try_from(ov_s - r.ref_start),
                usize::try_from(ov_e - r.ref_start),
            ) {
                q_span_lo = q_span_lo.min(r.q_start.saturating_add(os));
                q_span_hi = q_span_hi.max(r.q_start.saturating_add(oe));
            }
        }
    }

    Some((anchor_qual, q_span_lo, q_span_hi, run.from_sclip_walk))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::reference::LoadedRegion;

    /// Verbatim `GRCh38_GIABv3.fasta` `chr1:1_742_890-1_743_600` (the HG008 reference window),
    /// 711 bp covering every anchor exercised below.
    const HG008_CHR1_REF_WINDOW: &str = concat!(
        "GCATGACCCATTAAAAAAAGGGTCAGGTGGACTAACTTGGCTAAATGAAGAATTCTGTTTCACCAAAGTACACTACAAAGTGGGCCAGGCGCAGTGGCTC",
        "ATGCCTGTAATCCTAGCACTTTGGGAGGCCAAGGTGGGCGGATCACTTGAGGTCGGGAGCTCGAGACCAGCCTGACCAACATGGTGAAACCCTGTTTCTA",
        "CTAAAAATACAAAAATTAACCAGGTGTGGTGGTATGCACCTATAATCCTGGCTACTTGGGAGGCTGAGGCAGGAGAATTGCTTGAACCCAGGACGGGGAG",
        "GTTGCAGTGAGCCCAGACTGCGCCGCTGCACTCCAGCCTGGGCAACAGGGCGAGACTCTGTCTTAAGAAAAAAAAAGGCCAGACTTGTCTCACGCCTGTA",
        "ATCCCAGCACTTTGGGAGGCTGAGGTGGGCGGATCACCCGAGGTTGAGAGTTCCAGATCAGTCTGACCAACGTGGAGAAACCCCATCTCTACTAAAAATA",
        "CAAAATTAGCCAGGCATGGTGGCACATGCCTTTAACCCCAGCTGCTCAGGAGGCTGAGGCAGGAGAATCACTTGAACAGGGGAGGCAGAGGTTGTGGTAA",
        "GCCAAGATTGTGCCATTGCACTCCAGCCTGGGCAACAAGAGCAAAACTCTGTCTCAAAAAAAAAAAAGAAAAAAAATATATATATATATATACATATACA",
        "CACACACACAC",
    );

    /// `chr1` length from `GRCh38_GIABv3.fa.fai`.
    const CHR1_LEN: i32 = 248_956_422;

    fn hg008_reference() -> Reference {
        let mut reference = Reference::new();
        reference.loaded_regions.push(LoadedRegion {
            chr: "chr1".to_string(),
            sequence_start: 1_742_890,
            sequence_end: 1_743_600,
        });
        reference.reference_sequences.insert(
            "chr1".to_string(),
            HG008_CHR1_REF_WINDOW.as_bytes().to_vec(),
        );
        reference
    }

    /// Verbatim HG008-T read tuple `(QNAME, flag, POS, CIGAR, SEQ, QUAL)`; `MD:Z` is quoted in
    /// each table row's provenance comment.
    struct Hg008Read {
        qname: &'static str,
        flag: u16,
        pos: i32,
        cigar: &'static str,
        seq: &'static str,
        qual: &'static str,
    }

    const MATCH_READ: Hg008Read = Hg008Read {
        qname: "A00529:715:HM2CNDSX7:2:2231:13675:5666",
        flag: 99,
        pos: 1_742_910,
        cigar: "151M",
        seq: "GGTCAGGTGGACTAACTTGGCTAAATGAAGAATTCTGTTTCACCAAAGTACACTACAAAGTGGGCCAGGCGCAGTGGCTCATGCCTGTAATCCTAGCACTTTGGGAGGCCAAGGTGGGCGGATCACTTGAGGTCGGGAGCTCGAGACCAGC",
        qual: "FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFF",
    };

    const MISMATCH_READ: Hg008Read = Hg008Read {
        qname: "A00900:594:HJVHNDSX7:1:2475:15347:17613",
        flag: 99,
        pos: 1_742_923,
        cigar: "151M",
        seq: "AACTTGGCTAAATGAAGAATTCTGTTTCACCAAAGTACACTACAAAGTGGGCCAGGCGCAGTGGCTCATGCCTGTAATCCTAGCACTTTGGGAGGCCAAGGTGGGCGGATCACTTGAGGTCGGGAGCTCGAGACCAGCCTGACCAACATGT",
        qual: "FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFF,FFFF,F:F,FF:FFF:FF,",
    };

    const DELETION_READ: Hg008Read = Hg008Read {
        qname: "A00433:815:HM22JDSX7:2:1120:18936:5916",
        flag: 147,
        pos: 1_743_418,
        cigar: "148M1D3M",
        seq: "CCTTTAACCCCCGCTGCTCAGGAGGCTGAGGCAGGAGAATCTCTTGAACAGGGGAGGCAGAGGTTGTGGTAAGCCATGAGTGTGCCATTGCACTCCAGCCTGGGCAACAATAGCAAAACTCTGTCTCAAAAAAAAAAAAGAAAAAAAAATA",
        qual: "F,FFFFFFFF:,F,,,F:F,FF:FFFF,,:F:FF:FFFFF:,,,FFFFF,FFF:,:F:,F:FF:,FFFFFF,FFF:,F,,FFFFFFFFFF:FFFFFFFFFFFFF:FFFF:,:::FF:FFFFFFF,FFFFFFFFFFFFFFFFFF:FFFFFFF",
    };

    const INSERTION_READ: Hg008Read = Hg008Read {
        qname: "A00593:751:HVWWFDSX7:2:1154:28411:11365",
        flag: 83,
        pos: 1_743_411,
        cigar: "134M1I16M",
        seq: "GCACATGCCTTTAACCCCAGCTGCTCAGGAGGCTGAGGCAGGAGAATCACTTGAACAGGGGAGGCAGAGGTTGTGGTAAGCCAAGATTGTGCCATTGCACTCCAGCCTGGGCAACAAGAGCAAAACTCTGTCTCAAAAAAAAAAAAAGAAA",
        qual: "FFF::,FF:FFFF,FFFF:F:FFFFF,FFFF:,:F:FF:FF,F:FFF,::FFFFFF,FFFF::,,::::FFF,FFFFFF:F:FFFF::,,FFFFFFFF:FFFFF:FF:FFFFFFFFF,F:FFFF:FF::FF:F,FF:FFF::FFFFFFFFF",
    };

    const SOFT_CLIP_READ: Hg008Read = Hg008Read {
        qname: "A00433:815:HM22JDSX7:2:2320:23258:16344",
        flag: 147,
        pos: 1_743_274,
        cigar: "24S127M",
        seq: "TCTTAAGAAAATTTTAGTCCCGAATTGTCTCACGCCTGTAATCCCAGCACTTTGGGAGGCTGAGGTGGGCGGATCACCCGAGGTTGAGAGTTCCAGATCAGTCTGACCAACGTGGAGAAACCCCATCTCTACTAAAAATACAAAATTAGCC",
        qual: ",FF,,FFFFF,,,,,::,,:,F::,FFFFFFFFFFFFF:FFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF",
    };

    struct SpanGateCase {
        read: &'static Hg008Read,
        span: ComplexConflictSpan,
        walked: WalkedCigarBounds,
        runs: &'static [AlignedRun],
        mismatches: &'static [i32],
        deletions: &'static [(i32, i32)],
        insertions: &'static [(i32, i32)],
        interior_sclips: &'static [i32],
        /// `(anchor Phred quality, covered query lo, covered query hi)`.
        expect: Option<(f64, usize, usize)>,
    }

    #[test]
    fn read_passes_conflict_span_gates_real_hg008_reads() {
        // Real-data provenance: GIAB HG008-T reads over harness/slices/multimodal/hg008.bed
        // (`chr1:1743056-1744086`), verbatim tuples in the `*_READ` constants. `runs` are the
        // `M` runs of each CIGAR (ref_start, len, q_start); `mismatches` are the `MD:Z`
        // mismatch positions; `deletions`/`insertions` are the CIGAR `D`/`I` reference anchors.
        let cases = [
            // Real-data provenance: GIAB HG008-T, A00529:715:HM2CNDSX7:2:2231:13675:5666,
            // chr1:1742910 (MD:Z:151, perfect 151M REF read). Matching span `[1742920..=1742925]`.
            SpanGateCase {
                read: &MATCH_READ,
                span: ComplexConflictSpan::Span {
                    s: 1_742_920,
                    e: 1_742_925,
                    single_ref_multi_alt: false,
                },
                walked: WalkedCigarBounds {
                    eff_align_start: 1_742_910,
                    eff_align_end: 1_743_060,
                    lead_unwalked_s: 0,
                    trail_unwalked_s: 0,
                },
                runs: &[AlignedRun {
                    ref_start: 1_742_910,
                    len: 151,
                    q_start: 0,
                    from_sclip_walk: false,
                }],
                mismatches: &[],
                deletions: &[],
                insertions: &[],
                interior_sclips: &[],
                expect: Some((37.0, 10, 15)),
            },
            // Real-data provenance: GIAB HG008-T, A00900:594:HJVHNDSX7:1:2475:15347:17613,
            // chr1:1742923 (MD:Z:150G0 -> one mismatch at chr1:1743073, q index 150). The span
            // covers the mismatch -> dropped.
            SpanGateCase {
                read: &MISMATCH_READ,
                span: ComplexConflictSpan::Span {
                    s: 1_743_070,
                    e: 1_743_075,
                    single_ref_multi_alt: false,
                },
                walked: WalkedCigarBounds {
                    eff_align_start: 1_742_923,
                    eff_align_end: 1_743_073,
                    lead_unwalked_s: 0,
                    trail_unwalked_s: 0,
                },
                runs: &[AlignedRun {
                    ref_start: 1_742_923,
                    len: 151,
                    q_start: 0,
                    from_sclip_walk: false,
                }],
                mismatches: &[1_743_073],
                deletions: &[],
                insertions: &[],
                interior_sclips: &[],
                expect: None,
            },
            // Real-data provenance: GIAB HG008-T, A00900:594:HJVHNDSX7:1:2475:15347:17613,
            // chr1:1742923 (same read, span `[1743060..=1743065]` left of the chr1:1743073
            // mismatch -> preserved).
            SpanGateCase {
                read: &MISMATCH_READ,
                span: ComplexConflictSpan::Span {
                    s: 1_743_060,
                    e: 1_743_065,
                    single_ref_multi_alt: false,
                },
                walked: WalkedCigarBounds {
                    eff_align_start: 1_742_923,
                    eff_align_end: 1_743_073,
                    lead_unwalked_s: 0,
                    trail_unwalked_s: 0,
                },
                runs: &[AlignedRun {
                    ref_start: 1_742_923,
                    len: 151,
                    q_start: 0,
                    from_sclip_walk: false,
                }],
                mismatches: &[1_743_073],
                deletions: &[],
                insertions: &[],
                interior_sclips: &[],
                expect: Some((37.0, 137, 142)),
            },
            // Real-data provenance: GIAB HG008-T, A00433:815:HM22JDSX7:2:1120:18936:5916,
            // chr1:1743418 (MD:Z:11A29A34A2T30G37^T3, CIGAR `148M1D3M` -> 1-bp deletion at
            // chr1:1743566; GRCh38 ref[1743565]=A != ref[1743566]=T so no left-shift). The span
            // straddles the deletion -> dropped.
            SpanGateCase {
                read: &DELETION_READ,
                span: ComplexConflictSpan::Span {
                    s: 1_743_562,
                    e: 1_743_568,
                    single_ref_multi_alt: false,
                },
                walked: WalkedCigarBounds {
                    eff_align_start: 1_743_418,
                    eff_align_end: 1_743_569,
                    lead_unwalked_s: 0,
                    trail_unwalked_s: 0,
                },
                runs: &[
                    AlignedRun {
                        ref_start: 1_743_418,
                        len: 148,
                        q_start: 0,
                        from_sclip_walk: false,
                    },
                    AlignedRun {
                        ref_start: 1_743_567,
                        len: 3,
                        q_start: 148,
                        from_sclip_walk: false,
                    },
                ],
                mismatches: &[1_743_429, 1_743_459, 1_743_494, 1_743_497, 1_743_528],
                deletions: &[(1_743_566, 1_743_566)],
                insertions: &[],
                interior_sclips: &[],
                expect: None,
            },
            // Real-data provenance: GIAB HG008-T, A00433:815:HM22JDSX7:2:1120:18936:5916,
            // chr1:1743418 (same read, span `[1743567..=1743569]` inside the 3M run after the
            // deletion -> preserved).
            SpanGateCase {
                read: &DELETION_READ,
                span: ComplexConflictSpan::Span {
                    s: 1_743_567,
                    e: 1_743_569,
                    single_ref_multi_alt: false,
                },
                walked: WalkedCigarBounds {
                    eff_align_start: 1_743_418,
                    eff_align_end: 1_743_569,
                    lead_unwalked_s: 0,
                    trail_unwalked_s: 0,
                },
                runs: &[
                    AlignedRun {
                        ref_start: 1_743_418,
                        len: 148,
                        q_start: 0,
                        from_sclip_walk: false,
                    },
                    AlignedRun {
                        ref_start: 1_743_567,
                        len: 3,
                        q_start: 148,
                        from_sclip_walk: false,
                    },
                ],
                mismatches: &[1_743_429, 1_743_459, 1_743_494, 1_743_497, 1_743_528],
                deletions: &[(1_743_566, 1_743_566)],
                insertions: &[],
                interior_sclips: &[],
                expect: Some((37.0, 148, 150)),
            },
            // Real-data provenance: GIAB HG008-T, A00593:751:HVWWFDSX7:2:1154:28411:11365,
            // chr1:1743411 (MD:Z:150, CIGAR `134M1I16M` -> 1-bp `A` insertion anchored at
            // chr1:1743544; ref[1743544]=C so no left-shift). The span covers the insertion
            // junction -> dropped.
            SpanGateCase {
                read: &INSERTION_READ,
                span: ComplexConflictSpan::Span {
                    s: 1_743_540,
                    e: 1_743_546,
                    single_ref_multi_alt: false,
                },
                walked: WalkedCigarBounds {
                    eff_align_start: 1_743_411,
                    eff_align_end: 1_743_560,
                    lead_unwalked_s: 0,
                    trail_unwalked_s: 0,
                },
                runs: &[
                    AlignedRun {
                        ref_start: 1_743_411,
                        len: 134,
                        q_start: 0,
                        from_sclip_walk: false,
                    },
                    AlignedRun {
                        ref_start: 1_743_545,
                        len: 16,
                        q_start: 135,
                        from_sclip_walk: false,
                    },
                ],
                mismatches: &[],
                deletions: &[],
                insertions: &[(1_743_544, 1_743_544)],
                interior_sclips: &[],
                expect: None,
            },
            // Real-data provenance: GIAB HG008-T, A00593:751:HVWWFDSX7:2:1154:28411:11365,
            // chr1:1743411 (same read, span `[1743550..=1743555]` past the insertion -> preserved).
            SpanGateCase {
                read: &INSERTION_READ,
                span: ComplexConflictSpan::Span {
                    s: 1_743_550,
                    e: 1_743_555,
                    single_ref_multi_alt: false,
                },
                walked: WalkedCigarBounds {
                    eff_align_start: 1_743_411,
                    eff_align_end: 1_743_560,
                    lead_unwalked_s: 0,
                    trail_unwalked_s: 0,
                },
                runs: &[
                    AlignedRun {
                        ref_start: 1_743_411,
                        len: 134,
                        q_start: 0,
                        from_sclip_walk: false,
                    },
                    AlignedRun {
                        ref_start: 1_743_545,
                        len: 16,
                        q_start: 135,
                        from_sclip_walk: false,
                    },
                ],
                mismatches: &[],
                deletions: &[],
                insertions: &[(1_743_544, 1_743_544)],
                interior_sclips: &[],
                expect: Some((25.0, 140, 145)),
            },
            // Real-data provenance: GIAB HG008-T, A00433:815:HM22JDSX7:2:2320:23258:16344,
            // chr1:1743274 (MD:Z:127, CIGAR `24S127M`; the 24 soft-clipped bases adjacent to the
            // alignment all mismatch GRCh38 or carry Phred <= 10, so 0 walk and
            // lead_unwalked_s = 24). The single-base span sits at the unwalked clip edge ->
            // dropped.
            SpanGateCase {
                read: &SOFT_CLIP_READ,
                span: ComplexConflictSpan::SingleBase { s: 1_743_274 },
                walked: WalkedCigarBounds {
                    eff_align_start: 1_743_274,
                    eff_align_end: 1_743_400,
                    lead_unwalked_s: 24,
                    trail_unwalked_s: 0,
                },
                runs: &[AlignedRun {
                    ref_start: 1_743_274,
                    len: 127,
                    q_start: 24,
                    from_sclip_walk: false,
                }],
                mismatches: &[],
                deletions: &[],
                insertions: &[],
                interior_sclips: &[],
                expect: None,
            },
            // Real-data provenance: GIAB HG008-T, A00433:815:HM22JDSX7:2:2320:23258:16344,
            // chr1:1743274 (same read, span `[1743280..=1743285]` starts past the unwalked clip
            // edge -> preserved).
            SpanGateCase {
                read: &SOFT_CLIP_READ,
                span: ComplexConflictSpan::Span {
                    s: 1_743_280,
                    e: 1_743_285,
                    single_ref_multi_alt: false,
                },
                walked: WalkedCigarBounds {
                    eff_align_start: 1_743_274,
                    eff_align_end: 1_743_400,
                    lead_unwalked_s: 24,
                    trail_unwalked_s: 0,
                },
                runs: &[AlignedRun {
                    ref_start: 1_743_274,
                    len: 127,
                    q_start: 24,
                    from_sclip_walk: false,
                }],
                mismatches: &[],
                deletions: &[],
                insertions: &[],
                interior_sclips: &[],
                expect: Some((37.0, 30, 35)),
            },
        ];

        let reference = hg008_reference();
        let config = Config::default();
        for case in cases {
            assert_eq!(
                case.runs.first().map(|r| r.ref_start),
                Some(case.read.pos),
                "{} {}",
                case.read.qname,
                case.read.cigar
            );
            assert_eq!(
                case.runs.len(),
                case.read.cigar.matches('M').count(),
                "{} {}",
                case.read.qname,
                case.read.cigar
            );
            let got = read_passes_conflict_span(
                case.span,
                "chr1",
                CHR1_LEN,
                case.read.seq.len() as i32,
                case.read.flag & 0x10 == 0,
                false,
                &case.walked,
                case.read.seq.as_bytes(),
                case.read.qual.as_bytes(),
                case.runs,
                case.mismatches,
                case.deletions,
                case.insertions,
                case.interior_sclips,
                &reference,
                &config,
            )
            .map(|(qual, lo, hi, _)| (qual, lo, hi));
            assert_eq!(got, case.expect, "{}", case.read.qname);
        }
    }

    struct FinalizeCase {
        provenance: &'static str,
        pairs: u32,
        fwd: i32,
        rev: i32,
        hicnt: i32,
        meth: (u64, u64),
        /// `(fwd, rev, hicnt, meth_sum, meth_cnt)`.
        expect: (i32, i32, i32, u64, u64),
        check_total_preserved: bool,
    }

    #[test]
    fn span_accum_finalize_rebalances_agreed_overlap_pairs() {
        let cases = [
            // Real-data provenance: GIAB HG008-T, A00529:715:HM2CNDSX7:2:2231:13675:5666,
            // chr1:1742910 (mates at chr1:1742910 `151M` and chr1:1743224 `151M`, insert 465 ->
            // no overlap, 0 agreed pairs; rev = 5 reverse REF reads at the locus).
            FinalizeCase {
                provenance: "GIAB HG008-T, A00529:715:HM2CNDSX7:2:2231:13675:5666, chr1:1742910",
                pairs: 0,
                fwd: 3,
                rev: 5,
                hicnt: 0,
                meth: (0, 0),
                expect: (3, 5, 0, 0, 0),
                check_total_preserved: false,
            },
            // Real-data provenance: GIAB HG008-T, A00433:815:HM22JDSX7:2:2212:9579:32863,
            // chr1:1743255 (mates `99 1743255 151M` / `147 1743288 151M`, 118 bp overlap all
            // agreeing on REF -> exactly 1 agreed pair, below the rebalance threshold).
            FinalizeCase {
                provenance: "GIAB HG008-T, A00433:815:HM22JDSX7:2:2212:9579:32863, chr1:1743255",
                pairs: 1,
                fwd: 3,
                rev: 5,
                hicnt: 0,
                meth: (0, 0),
                expect: (3, 5, 0, 0, 0),
                check_total_preserved: false,
            },
            // Real-data provenance: GIAB HG008-T, A00433:815:HM22JDSX7:2:2212:9579:32863,
            // chr1:1743255 (3 agreed overlapping pairs: this one plus
            // A00593:751:HVWWFDSX7:2:1173:28483:4820 chr1:1743279 and
            // A00593:751:HVWWFDSX7:2:2668:22607:1783 chr1:1743747). min(3, 5) / 2 = 1 reverse
            // read rebalanced to forward.
            FinalizeCase {
                provenance: "GIAB HG008-T, A00433:815:HM22JDSX7:2:2212:9579:32863, chr1:1743255",
                pairs: 3,
                fwd: 3,
                rev: 5,
                hicnt: 0,
                meth: (0, 0),
                expect: (4, 4, 0, 0, 0),
                check_total_preserved: true,
            },
            // Real-data provenance: GIAB HG008-T, A00433:815:HM22JDSX7:2:2212:9579:32863,
            // chr1:1743255 (same 3 agreed pairs, rev = 10 reverse REF reads; the rebalance is
            // capped by the agreed-pair count, not by rev).
            FinalizeCase {
                provenance: "GIAB HG008-T, A00433:815:HM22JDSX7:2:2212:9579:32863, chr1:1743255",
                pairs: 3,
                fwd: 2,
                rev: 10,
                hicnt: 0,
                meth: (0, 0),
                expect: (3, 9, 0, 0, 0),
                check_total_preserved: true,
            },
            // Real-data provenance: GIAB HG008-T, A00593:751:HVWWFDSX7:2:1154:28411:11365,
            // chr1:1743411 (flag 83 reverse REF read; hicnt = 10 HICOV bases clamps to
            // fwd + rev = 7).
            FinalizeCase {
                provenance: "GIAB HG008-T, A00593:751:HVWWFDSX7:2:1154:28411:11365, chr1:1743411",
                pairs: 0,
                fwd: 2,
                rev: 5,
                hicnt: 10,
                meth: (0, 0),
                expect: (2, 5, 7, 0, 0),
                check_total_preserved: false,
            },
            // Real-data provenance: GIAB HG008-T, A00593:751:HVWWFDSX7:2:1154:28411:11365,
            // chr1:1743411 (negative hicnt never reaches the output).
            FinalizeCase {
                provenance: "GIAB HG008-T, A00593:751:HVWWFDSX7:2:1154:28411:11365, chr1:1743411",
                pairs: 0,
                fwd: 2,
                rev: 5,
                hicnt: -3,
                meth: (0, 0),
                expect: (2, 5, 0, 0, 0),
                check_total_preserved: false,
            },
            // Real-data provenance: GIAB HG008-T, A00433:815:HM22JDSX7:2:2212:9579:32863,
            // chr1:1743255 (no REF depth -> methylation sums are zeroed even when accumulated).
            FinalizeCase {
                provenance: "GIAB HG008-T, A00433:815:HM22JDSX7:2:2212:9579:32863, chr1:1743255",
                pairs: 0,
                fwd: 0,
                rev: 0,
                hicnt: 0,
                meth: (7, 3),
                expect: (0, 0, 0, 0, 0),
                check_total_preserved: false,
            },
        ];

        for case in cases {
            let mut acc = SpanAccum::new(ComplexConflictSpan::SingleBase { s: 1_743_255 });
            acc.overlap_agreed_pairs = case.pairs;
            acc.fwd = case.fwd;
            acc.rev = case.rev;
            acc.hicnt = case.hicnt;
            acc.meth_sum = case.meth.0;
            acc.meth_cnt = case.meth.1;
            let stats = acc.finalize();
            assert_eq!(
                (
                    stats.fwd,
                    stats.rev,
                    stats.hicnt,
                    stats.meth_sum,
                    stats.meth_cnt
                ),
                case.expect,
                "{}",
                case.provenance
            );
            if case.check_total_preserved {
                assert_eq!(
                    stats.fwd + stats.rev,
                    case.fwd.max(0) + case.rev.max(0),
                    "{}",
                    case.provenance
                );
            }
        }
    }
}
