//! Alt-versus-Ref haplotype read-margin scorer for local SV contigs (`PR 2a`).
//!
//! Scores candidate reads against `Ref` and `Alt` haplotype windows using quality-masked
//! (`min_base_q = DEFAULT_MIN_BASE_Q = 10`) two-piece convex-affine local Smith-Waterman
//! alignment, requiring a strict `Alt > Ref` score margin (`>= min_score_margin`) to assign
//! reads to `Alt`, a symmetric `Ref > Alt` margin (`>= min_score_margin`) to assign reads to
//! `Ref`, and classifying uninformative / tie reads as `Ambiguous`.
//!
//! # Key Empirical Invariants (`M0`)
//! 1. **`DEFAULT_MIN_BASE_Q = 10`**: Retains Illumina 6-level binned `Q = 14` (`'/'`) junction
//!    bases in clinical `C08-D3` AML CRAMs while neutralizing `Q = 2` (`'#'`) tail errors;
//!    empty [`QualSlice`] (`QUAL = *`) leaves ACGT bases unmasked, while non-empty truncated
//!    [`QualSlice`] masks trailing bases.
//! 2. **Strict `Alt > Ref` margin gate**: Eliminates `HG002` proper-pair / adapter-clip `<DUP>`
//!    false positives (`alt_vd == 0`, `Alt <= Ref`) while passing `57..213 bp` `FLT3-ITDs`,
//!    `CALR 52D`, and `HG002 v5.0q` tandem-repeat truth SVs.
//! 3. **Cis-phased MNV preservation**: `DEFAULT_MIN_SCORE_MARGIN = 6` (one full high-Q base
//!    substitution delta `+2 - (-4) = +6`) preserves genuine cis-phased germline/somatic MNVs
//!    (`92.1%` of `HG002` `Complex`/`MNV` calls decompose into real phased `v4.2.1` truth SNVs).

use crate::sv_align::AlignedSvEvent;
use crate::sv_kmer::{QualSlice, DEFAULT_MIN_BASE_Q};
use crate::types::{Pos1, VardictError};
use crate::util::reverse_complement;

/// Default minimum strict `Alt - Ref` score margin (`6` = one full high-Q base substitution
/// `+2 - (-4)` under `match = 2, mismatch = 4`), preserving cis-phased MNVs (`+12` for 2 SNVs)
/// and small indels (`+7` for 1 bp, `+9` for 3 bp) while rejecting ties and noise.
pub const DEFAULT_MIN_SCORE_MARGIN: i32 = 6;

/// Default minimum `Alt`-supporting primary/tumor read count required by `passes_margin_gate`.
pub const DEFAULT_MIN_ALT_READS: u32 = 2;

/// Default minimum mean `MAPQ` across primary/tumor `Alt`-supporting reads (`10.0`), rejecting
/// `MAPQ = 0` multi-mapping subtelomeric/segdup artifacts (`Issue #234`).
pub const DEFAULT_MIN_MEAN_MAPQ: f64 = 10.0;

/// Default flanking reference context (`300 bp` on each side of the variant) extracted by
/// [`build_haplotype_pair`].
pub const DEFAULT_HAPLOTYPE_FLANK_BP: usize = 300;

/// Default hard cap on `ref_hap` or `alt_hap` length (`16,384 bp`).
pub const DEFAULT_MAX_HAPLOTYPE_LEN: usize = 16_384;

/// Default hard cap on individual scored read length (`8,192 bp`).
pub const DEFAULT_MAX_SCORE_READ_LEN: usize = 8_192;

/// Default hard cap on per-read Smith-Waterman DP cells (`4,194,304` cells).
pub const DEFAULT_MAX_SCORE_DP_CELLS: usize = 4_194_304;

const MAX_SCORE_PARAM: i32 = 10_000;
const NEG_INF: i32 = i32::MIN / 4;

/// Self-contained read view scored against `Ref` and `Alt` haplotype windows.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ScoreRead<'a> {
    /// Read nucleotide bytes (`A/C/G/T/N`, case-insensitive ASCII).
    pub seq: &'a [u8],
    /// Zero-allocation base quality slice (`QualSlice::Raw` or `QualSlice::Phred33`;
    /// empty `&[]` represents SAM `QUAL = *`).
    pub qual: QualSlice<'a>,
    /// `true` for primary/tumor sample reads (and single-sample runs); `false` for matched normal.
    pub is_tumor: bool,
    /// `true` when the read aligned to (or originated from) the reverse strand (`FLAG & 0x10 != 0`).
    pub is_rev: bool,
    /// Read mapping quality (`0..=255`).
    pub mapq: u8,
}

/// Per-read haplotype assignment produced by [`score_single_read`].
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum ReadSupportClass {
    /// `alt_score - ref_score >= min_score_margin`.
    Alt,
    /// `ref_score - alt_score >= min_score_margin`.
    Ref,
    /// `|alt_score - ref_score| < min_score_margin` (flank-only, low-quality, or uninformative read).
    Ambiguous,
}

/// Detailed `Ref` vs `Alt` alignment scores for a single [`ScoreRead`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ReadHaplotypeScore {
    /// Local two-piece convex-affine Smith-Waterman score against `ref_hap`.
    pub ref_score: i32,
    /// Local two-piece convex-affine Smith-Waterman score against `alt_hap`.
    pub alt_score: i32,
    /// Signed margin `alt_score - ref_score`.
    pub alt_margin: i32,
    /// Thresholded read support class.
    pub class: ReadSupportClass,
}

/// Aggregated tumor/normal read-margin support summary across a candidate `Ref` vs `Alt` haplotype pair.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct HaplotypeSupport {
    /// Tumor/primary reads assigned to [`ReadSupportClass::Alt`].
    pub alt_vd: u32,
    /// Tumor/primary reads assigned to [`ReadSupportClass::Ref`].
    pub ref_rd: u32,
    /// Forward-strand (`!is_rev`) tumor/primary reads assigned to [`ReadSupportClass::Alt`].
    pub alt_fwd: u32,
    /// Reverse-strand (`is_rev`) tumor/primary reads assigned to [`ReadSupportClass::Alt`].
    pub alt_rev: u32,
    /// Matched-normal (`!is_tumor`) reads assigned to [`ReadSupportClass::Alt`].
    pub normal_alt_vd: u32,
    /// Matched-normal (`!is_tumor`) reads assigned to [`ReadSupportClass::Ref`].
    pub normal_ref_rd: u32,
    /// Mean `MAPQ` across tumor/primary `Alt`-supporting reads (`0.0` when `alt_vd == 0`).
    pub mean_mapq: f64,
    /// Median `(alt_score - ref_score)` margin across tumor/primary `Alt`-supporting reads
    /// (`0.0` when `alt_vd == 0`).
    pub median_alt_margin: f64,
    /// `true` iff `alt_vd >= min_alt_reads`, `median_alt_margin >= min_score_margin`,
    /// and `mean_mapq >= min_mean_mapq`.
    pub passes_margin_gate: bool,
}

/// Configuration for [`score_reads_against_haplotypes`] and [`score_single_read`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SvScoreConfig {
    /// Minimum raw Phred base quality (`M0` default: `DEFAULT_MIN_BASE_Q = 10`).
    /// Bases with `Q < min_base_q` receive neutral `0` substitution score on both haplotypes.
    pub min_base_q: u8,
    /// Minimum strict score delta (`>= 1`, default: `6`) required to assign `Alt` or `Ref`.
    pub min_score_margin: i32,
    /// Minimum tumor/primary `alt_vd` required for `passes_margin_gate` (`default: 2`).
    pub min_alt_reads: u32,
    /// Minimum `mean_mapq` across tumor/primary `Alt` reads for `passes_margin_gate` (`default: 10.0`).
    pub min_mean_mapq: f64,
    /// Nucleotide match reward (`default: 2`).
    pub match_score: i32,
    /// Nucleotide mismatch penalty (`default: 4`).
    pub mismatch_penalty: i32,
    /// Piece-1 short-indel gap-open penalty `o1` (`default: 6`).
    pub gap_open1: i32,
    /// Piece-1 short-indel gap-extension penalty `e1` (`default: 1`).
    pub gap_extend1: i32,
    /// Piece-2 long-SV convex gap-open penalty `o2` (`default: 24`).
    pub gap_open2: i32,
    /// Piece-2 long-SV convex gap-extension penalty `e2` (`default: 0`).
    pub gap_extend2: i32,
    /// Flanking reference window size on each side of an event for [`score_event_reads`] (`default: 300`).
    pub flank_bp: usize,
    /// Hard cap on haplotype window length (`default: 16_384`).
    pub max_haplotype_len: usize,
    /// Hard cap on scored read length (`default: 8_192`).
    pub max_read_len: usize,
    /// Hard cap on `(hap_len + 1) * (read_len + 1)` DP cells (`default: 4_194_304`).
    pub max_dp_cells: usize,
    /// Rescue unmapped reverse-complemented OEA reads when forward alignment fails to match
    /// `< 50%` of active read bases on both `Ref` and `Alt` (`default: true`).
    pub rescue_reverse_complement_oea: bool,
}

/// Default `M0`-calibrated [`SvScoreConfig`].
pub const DEFAULT_SV_SCORE_CONFIG: SvScoreConfig = SvScoreConfig {
    min_base_q: DEFAULT_MIN_BASE_Q,
    min_score_margin: DEFAULT_MIN_SCORE_MARGIN,
    min_alt_reads: DEFAULT_MIN_ALT_READS,
    min_mean_mapq: DEFAULT_MIN_MEAN_MAPQ,
    match_score: 2,
    mismatch_penalty: 4,
    gap_open1: 6,
    gap_extend1: 1,
    gap_open2: 24,
    gap_extend2: 0,
    flank_bp: DEFAULT_HAPLOTYPE_FLANK_BP,
    max_haplotype_len: DEFAULT_MAX_HAPLOTYPE_LEN,
    max_read_len: DEFAULT_MAX_SCORE_READ_LEN,
    max_dp_cells: DEFAULT_MAX_SCORE_DP_CELLS,
    rescue_reverse_complement_oea: true,
};

impl Default for SvScoreConfig {
    #[inline]
    fn default() -> Self {
        DEFAULT_SV_SCORE_CONFIG
    }
}

impl SvScoreConfig {
    /// Validates scoring parameters, margin thresholds, and memory caps.
    ///
    /// # Errors
    /// Returns [`VardictError::Parse`] if any parameter is invalid.
    pub fn validate(&self) -> Result<(), VardictError> {
        if self.min_score_margin < 1 || self.min_score_margin > MAX_SCORE_PARAM {
            return Err(VardictError::Parse(format!(
                "SvScoreConfig::min_score_margin must be in 1..={MAX_SCORE_PARAM} (got {})",
                self.min_score_margin
            )));
        }
        if self.match_score <= 0 || self.match_score > MAX_SCORE_PARAM {
            return Err(VardictError::Parse(format!(
                "SvScoreConfig::match_score must be in 1..={MAX_SCORE_PARAM} (got {})",
                self.match_score
            )));
        }
        for (name, val) in [
            ("mismatch_penalty", self.mismatch_penalty),
            ("gap_open1", self.gap_open1),
            ("gap_extend1", self.gap_extend1),
            ("gap_open2", self.gap_open2),
            ("gap_extend2", self.gap_extend2),
        ] {
            if !(0..=MAX_SCORE_PARAM).contains(&val) {
                return Err(VardictError::Parse(format!(
                    "SvScoreConfig::{name} must be in 0..={MAX_SCORE_PARAM} (got {val})"
                )));
            }
        }
        if !self.min_mean_mapq.is_finite() || !(0.0..=255.0).contains(&self.min_mean_mapq) {
            return Err(VardictError::Parse(format!(
                "SvScoreConfig::min_mean_mapq must be finite in 0.0..=255.0 (got {})",
                self.min_mean_mapq
            )));
        }
        if self.max_haplotype_len == 0 || self.max_read_len == 0 || self.max_dp_cells == 0 {
            return Err(VardictError::Parse(
                "SvScoreConfig length and DP cell caps must be >= 1".to_string(),
            ));
        }
        Ok(())
    }
}

#[inline]
fn normalize_acgt(b: u8) -> u8 {
    let up = b.to_ascii_uppercase();
    match up {
        b'A' | b'C' | b'G' | b'T' => up,
        _ => 0,
    }
}

/// Reusable scratch buffers avoiding per-read heap allocations during batch haplotype scoring.
struct SwScratch {
    /// Active uppercase ACGT byte per read position (`0` when `Q < min_base_q` or non-ACGT).
    active_read: Vec<u8>,
    rc_seq: Vec<u8>,
    rc_active: Vec<u8>,
    prev_h: Vec<i32>,
    prev_d1: Vec<i32>,
    prev_d2: Vec<i32>,
    curr_h: Vec<i32>,
    curr_d1: Vec<i32>,
    curr_d2: Vec<i32>,
}

impl SwScratch {
    fn with_capacity(max_read_len: usize) -> Self {
        let cols = max_read_len.saturating_add(1);
        Self {
            active_read: Vec::with_capacity(max_read_len),
            rc_seq: Vec::with_capacity(max_read_len),
            rc_active: Vec::with_capacity(max_read_len),
            prev_h: vec![0; cols],
            prev_d1: vec![NEG_INF; cols],
            prev_d2: vec![NEG_INF; cols],
            curr_h: vec![0; cols],
            curr_d1: vec![NEG_INF; cols],
            curr_d2: vec![NEG_INF; cols],
        }
    }

    /// Populates `self.active_read` with uppercase `A/C/G/T` for bases with `Q >= min_base_q`
    /// (or unmasked `QUAL = *`) and `0` for masked (`Q < min_base_q`, truncated `QUAL`, or `'N'`)
    /// bases, returning the count of active ACGT bases.
    fn prepare_active_read(&mut self, seq: &[u8], qual: QualSlice<'_>, min_base_q: u8) -> usize {
        self.active_read.clear();
        self.active_read.reserve(seq.len());
        let unmasked = qual.is_empty();
        let mut active_count = 0usize;
        for (idx, &b) in seq.iter().enumerate() {
            let acgt = normalize_acgt(b);
            let q_ok = if unmasked {
                true
            } else {
                qual.phred_at(idx).is_some_and(|q| q >= min_base_q)
            };
            if acgt != 0 && q_ok {
                self.active_read.push(acgt);
                active_count = active_count.saturating_add(1);
            } else {
                self.active_read.push(0);
            }
        }
        active_count
    }

    fn prepare_reverse_complement(&mut self, seq: &[u8]) -> usize {
        self.rc_seq.clear();
        self.rc_seq.extend_from_slice(seq);
        reverse_complement(&mut self.rc_seq);

        self.rc_active.clear();
        self.rc_active.reserve(self.active_read.len());
        let mut active_count = 0usize;
        for (&orig_active, &rc_b) in self.active_read.iter().rev().zip(self.rc_seq.iter()) {
            let rc_acgt = normalize_acgt(rc_b);
            if orig_active != 0 && rc_acgt != 0 {
                self.rc_active.push(rc_acgt);
                active_count = active_count.saturating_add(1);
            } else {
                self.rc_active.push(0);
            }
        }
        active_count
    }
}

/// `O(N)` exact upper-bound check: if `active_read` aligns gaplessly inside `hap_upper` such
/// that every active (`!= 0`) read base matches an ACGT haplotype base, the score equals the
/// global mathematical upper bound `active_count * match_score`.
#[inline]
fn exact_gapless_upper_bound_hit(
    hap_upper: &[u8],
    active_read: &[u8],
    active_count: usize,
    match_score: i32,
) -> Option<i32> {
    let m = active_read.len();
    if m == 0 || active_count == 0 {
        return Some(0);
    }
    if hap_upper.len() < m {
        return None;
    }
    // Find first active anchor byte for fast skipping.
    let (anchor_off, anchor_byte) = active_read
        .iter()
        .copied()
        .enumerate()
        .find(|&(_, b)| b != 0)?;
    let max_start = hap_upper.len().saturating_sub(m);

    for start in 0..=max_start {
        if hap_upper.get(start.saturating_add(anchor_off)).copied() != Some(anchor_byte) {
            continue;
        }
        let window = hap_upper.get(start..start.saturating_add(m))?;
        let all_match = active_read
            .iter()
            .zip(window.iter())
            .all(|(&rb, &hb)| rb == 0 || rb == hb);
        if all_match {
            let count_i32 = i32::try_from(active_count).ok()?;
            return count_i32.checked_mul(match_score);
        }
    }
    None
}

/// Full local two-piece convex-affine Smith-Waterman DP against uppercase `hap_upper`
/// (`0` for non-ACGT `'N'`).
fn sw_local_2piece_dp(
    hap_upper: &[u8],
    active_read: &[u8],
    config: &SvScoreConfig,
    prev_h: &mut Vec<i32>,
    prev_d1: &mut Vec<i32>,
    prev_d2: &mut Vec<i32>,
    curr_h: &mut Vec<i32>,
    curr_d1: &mut Vec<i32>,
    curr_d2: &mut Vec<i32>,
) -> Option<i32> {
    let n = hap_upper.len();
    let m = active_read.len();
    if n == 0 || m == 0 {
        return Some(0);
    }
    let cols = m.checked_add(1)?;
    if prev_h.len() < cols {
        prev_h.resize(cols, 0);
        prev_d1.resize(cols, NEG_INF);
        prev_d2.resize(cols, NEG_INF);
        curr_h.resize(cols, 0);
        curr_d1.resize(cols, NEG_INF);
        curr_d2.resize(cols, NEG_INF);
    }

    prev_h.get_mut(..cols)?.fill(0);
    prev_d1.get_mut(..cols)?.fill(NEG_INF);
    prev_d2.get_mut(..cols)?.fill(NEG_INF);

    let mut best = 0i32;
    for &hb in hap_upper {
        *curr_h.get_mut(0)? = 0;
        *curr_d1.get_mut(0)? = NEG_INF;
        *curr_d2.get_mut(0)? = NEG_INF;
        let mut run_i1 = NEG_INF;
        let mut run_i2 = NEG_INF;
        let mut left_h = 0i32;

        for j in 1..=m {
            let rb = *active_read.get(j.saturating_sub(1))?;
            let sub = if rb != 0 && hb != 0 {
                if rb == hb {
                    config.match_score
                } else {
                    -config.mismatch_penalty
                }
            } else {
                0
            };
            let diag = prev_h.get(j.saturating_sub(1))?.saturating_add(sub);

            let up_h = *prev_h.get(j)?;
            let d1 = prev_d1
                .get(j)?
                .max(&up_h.saturating_sub(config.gap_open1))
                .saturating_sub(config.gap_extend1);
            let d2 = prev_d2
                .get(j)?
                .max(&up_h.saturating_sub(config.gap_open2))
                .saturating_sub(config.gap_extend2);

            run_i1 = run_i1
                .max(left_h.saturating_sub(config.gap_open1))
                .saturating_sub(config.gap_extend1);
            run_i2 = run_i2
                .max(left_h.saturating_sub(config.gap_open2))
                .saturating_sub(config.gap_extend2);

            let h = 0.max(diag).max(d1).max(d2).max(run_i1).max(run_i2);
            *curr_h.get_mut(j)? = h;
            *curr_d1.get_mut(j)? = d1;
            *curr_d2.get_mut(j)? = d2;
            left_h = h;
            if h > best {
                best = h;
            }
        }

        std::mem::swap(prev_h, curr_h);
        std::mem::swap(prev_d1, curr_d1);
        std::mem::swap(prev_d2, curr_d2);
    }

    Some(best)
}

#[inline]
fn score_active_read_against_hap(
    hap_upper: &[u8],
    active_read: &[u8],
    active_count: usize,
    config: &SvScoreConfig,
    prev_h: &mut Vec<i32>,
    prev_d1: &mut Vec<i32>,
    prev_d2: &mut Vec<i32>,
    curr_h: &mut Vec<i32>,
    curr_d1: &mut Vec<i32>,
    curr_d2: &mut Vec<i32>,
    use_fast_path: bool,
) -> Option<i32> {
    if active_count == 0 {
        return Some(0);
    }
    if use_fast_path {
        if let Some(exact) =
            exact_gapless_upper_bound_hit(hap_upper, active_read, active_count, config.match_score)
        {
            return Some(exact);
        }
    }
    sw_local_2piece_dp(
        hap_upper,
        active_read,
        config,
        prev_h,
        prev_d1,
        prev_d2,
        curr_h,
        curr_d1,
        curr_d2,
    )
}

fn score_one_with_scratch(
    ref_upper: &[u8],
    alt_upper: &[u8],
    read: &ScoreRead<'_>,
    config: &SvScoreConfig,
    scratch: &mut SwScratch,
) -> Option<ReadHaplotypeScore> {
    if read.seq.is_empty() || read.seq.len() > config.max_read_len {
        return None;
    }
    let max_hap = ref_upper.len().max(alt_upper.len());
    let cells = max_hap
        .checked_add(1)?
        .checked_mul(read.seq.len().checked_add(1)?)?;
    if cells > config.max_dp_cells {
        return None;
    }

    let active_count = scratch.prepare_active_read(read.seq, read.qual, config.min_base_q);
    let mut ref_score = score_active_read_against_hap(
        ref_upper,
        &scratch.active_read,
        active_count,
        config,
        &mut scratch.prev_h,
        &mut scratch.prev_d1,
        &mut scratch.prev_d2,
        &mut scratch.curr_h,
        &mut scratch.curr_d1,
        &mut scratch.curr_d2,
        true,
    )?;
    let mut alt_score = score_active_read_against_hap(
        alt_upper,
        &scratch.active_read,
        active_count,
        config,
        &mut scratch.prev_h,
        &mut scratch.prev_d1,
        &mut scratch.prev_d2,
        &mut scratch.curr_h,
        &mut scratch.curr_d1,
        &mut scratch.curr_d2,
        true,
    )?;

    // Reverse-complement rescue ONLY when NEITHER haplotype aligned on `+` strand
    // (`max(ref_score, alt_score) < 50%` of active read bases * match_score), rescuing
    // unmapped `-`-strand placed OEA reads without flipping already-oriented reads across inversions.
    if config.rescue_reverse_complement_oea && active_count > 0 {
        let max_possible = i32::try_from(active_count)
            .ok()?
            .saturating_mul(config.match_score);
        if ref_score.max(alt_score).saturating_mul(2) < max_possible {
            let rc_count = scratch.prepare_reverse_complement(read.seq);
            let rc_ref = score_active_read_against_hap(
                ref_upper,
                &scratch.rc_active,
                rc_count,
                config,
                &mut scratch.prev_h,
                &mut scratch.prev_d1,
                &mut scratch.prev_d2,
                &mut scratch.curr_h,
                &mut scratch.curr_d1,
                &mut scratch.curr_d2,
                true,
            )?;
            let rc_alt = score_active_read_against_hap(
                alt_upper,
                &scratch.rc_active,
                rc_count,
                config,
                &mut scratch.prev_h,
                &mut scratch.prev_d1,
                &mut scratch.prev_d2,
                &mut scratch.curr_h,
                &mut scratch.curr_d1,
                &mut scratch.curr_d2,
                true,
            )?;
            if rc_ref.max(rc_alt) > ref_score.max(alt_score) {
                ref_score = rc_ref;
                alt_score = rc_alt;
            }
        }
    }

    let alt_margin = alt_score.saturating_sub(ref_score);
    let class = if alt_margin >= config.min_score_margin {
        ReadSupportClass::Alt
    } else if ref_score.saturating_sub(alt_score) >= config.min_score_margin {
        ReadSupportClass::Ref
    } else {
        ReadSupportClass::Ambiguous
    };

    Some(ReadHaplotypeScore {
        ref_score,
        alt_score,
        alt_margin,
        class,
    })
}

/// Constructs bounded `(ref_hap, alt_hap)` windows around `(event_pos, ref_allele, alt_allele)`
/// within `(ref_seq, ref_start)` using up to `max_flank_bp` of flanking reference sequence on
/// each side.
///
/// Returns `None` if `event_pos` or `ref_allele` falls outside `ref_seq`, if `ref_seq` at
/// `event_pos` does not match `ref_allele` (case-insensitive), or if `ref_allele == alt_allele`.
#[must_use]
pub fn build_haplotype_pair(
    ref_seq: &[u8],
    ref_start: Pos1,
    event_pos: Pos1,
    ref_allele: &[u8],
    alt_allele: &[u8],
    max_flank_bp: usize,
) -> Option<(Vec<u8>, Vec<u8>)> {
    if ref_start.0 == 0
        || event_pos.0 < ref_start.0
        || ref_seq.is_empty()
        || ref_allele.is_empty()
        || alt_allele.is_empty()
    {
        return None;
    }
    let same_len = ref_allele.len() == alt_allele.len();
    if same_len
        && ref_allele
            .iter()
            .zip(alt_allele.iter())
            .all(|(&a, &b)| a.eq_ignore_ascii_case(&b))
    {
        return None;
    }

    let off = usize::try_from(event_pos.0.checked_sub(ref_start.0)?).ok()?;
    let end = off.checked_add(ref_allele.len())?;
    let observed_ref = ref_seq.get(off..end)?;
    if !observed_ref
        .iter()
        .zip(ref_allele.iter())
        .all(|(&a, &b)| a.eq_ignore_ascii_case(&b))
    {
        return None;
    }

    let left_start = off.saturating_sub(max_flank_bp);
    let right_end = end.saturating_add(max_flank_bp).min(ref_seq.len());
    let left_flank = ref_seq.get(left_start..off)?;
    let right_flank = ref_seq.get(end..right_end)?;

    let mut ref_hap = Vec::with_capacity(left_flank.len() + ref_allele.len() + right_flank.len());
    ref_hap.extend(left_flank.iter().map(|b| b.to_ascii_uppercase()));
    ref_hap.extend(ref_allele.iter().map(|b| b.to_ascii_uppercase()));
    ref_hap.extend(right_flank.iter().map(|b| b.to_ascii_uppercase()));

    let mut alt_hap = Vec::with_capacity(left_flank.len() + alt_allele.len() + right_flank.len());
    alt_hap.extend(left_flank.iter().map(|b| b.to_ascii_uppercase()));
    alt_hap.extend(alt_allele.iter().map(|b| b.to_ascii_uppercase()));
    alt_hap.extend(right_flank.iter().map(|b| b.to_ascii_uppercase()));

    Some((ref_hap, alt_hap))
}

/// Scores a single [`ScoreRead`] against `ref_hap` and `alt_hap`.
///
/// Returns `None` if `config` is invalid, either haplotype is empty or exceeds
/// `config.max_haplotype_len`, `read.seq` is empty or exceeds `config.max_read_len`,
/// or `(hap_len + 1) * (read_len + 1) > config.max_dp_cells`.
#[must_use]
pub fn score_single_read(
    ref_hap: &[u8],
    alt_hap: &[u8],
    read: &ScoreRead<'_>,
    config: &SvScoreConfig,
) -> Option<ReadHaplotypeScore> {
    if config.validate().is_err()
        || ref_hap.is_empty()
        || alt_hap.is_empty()
        || ref_hap.len() > config.max_haplotype_len
        || alt_hap.len() > config.max_haplotype_len
    {
        return None;
    }
    let ref_upper: Vec<u8> = ref_hap.iter().copied().map(normalize_acgt).collect();
    let alt_upper: Vec<u8> = alt_hap.iter().copied().map(normalize_acgt).collect();
    let mut scratch = SwScratch::with_capacity(read.seq.len().min(config.max_read_len));
    score_one_with_scratch(&ref_upper, &alt_upper, read, config, &mut scratch)
}

/// Scores `reads` against `ref_hap` and `alt_hap` with zero per-read heap allocations,
/// returning aggregated tumor/normal [`HaplotypeSupport`].
///
/// Returns `None` if `config` fails validation or if `ref_hap` / `alt_hap` is empty or exceeds
/// `config.max_haplotype_len`. Individual empty or oversized reads exceeding `max_read_len` /
/// `max_dp_cells` are safely skipped as [`ReadSupportClass::Ambiguous`].
#[must_use]
pub fn score_reads_against_haplotypes(
    ref_hap: &[u8],
    alt_hap: &[u8],
    reads: &[ScoreRead<'_>],
    config: &SvScoreConfig,
) -> Option<HaplotypeSupport> {
    if config.validate().is_err()
        || ref_hap.is_empty()
        || alt_hap.is_empty()
        || ref_hap.len() > config.max_haplotype_len
        || alt_hap.len() > config.max_haplotype_len
    {
        return None;
    }
    if reads.is_empty() {
        return Some(HaplotypeSupport::default());
    }

    let ref_upper: Vec<u8> = ref_hap.iter().copied().map(normalize_acgt).collect();
    let alt_upper: Vec<u8> = alt_hap.iter().copied().map(normalize_acgt).collect();

    let max_seen_read_len = reads
        .iter()
        .map(|r| r.seq.len())
        .filter(|&len| len <= config.max_read_len)
        .max()
        .unwrap_or(0);
    let mut scratch = SwScratch::with_capacity(max_seen_read_len);

    let mut alt_vd = 0u32;
    let mut ref_rd = 0u32;
    let mut alt_fwd = 0u32;
    let mut alt_rev = 0u32;
    let mut normal_alt_vd = 0u32;
    let mut normal_ref_rd = 0u32;
    let mut tumor_alt_mapq_sum = 0u64;
    let mut tumor_alt_margins: Vec<i32> = Vec::new();

    for read in reads {
        let Some(scored) =
            score_one_with_scratch(&ref_upper, &alt_upper, read, config, &mut scratch)
        else {
            continue;
        };
        match (read.is_tumor, scored.class) {
            (true, ReadSupportClass::Alt) => {
                alt_vd = alt_vd.saturating_add(1);
                if read.is_rev {
                    alt_rev = alt_rev.saturating_add(1);
                } else {
                    alt_fwd = alt_fwd.saturating_add(1);
                }
                tumor_alt_mapq_sum = tumor_alt_mapq_sum.saturating_add(u64::from(read.mapq));
                tumor_alt_margins.push(scored.alt_margin);
            }
            (true, ReadSupportClass::Ref) => {
                ref_rd = ref_rd.saturating_add(1);
            }
            (false, ReadSupportClass::Alt) => {
                normal_alt_vd = normal_alt_vd.saturating_add(1);
            }
            (false, ReadSupportClass::Ref) => {
                normal_ref_rd = normal_ref_rd.saturating_add(1);
            }
            (_, ReadSupportClass::Ambiguous) => {}
        }
    }

    let mean_mapq = if alt_vd > 0 {
        (tumor_alt_mapq_sum as f64) / f64::from(alt_vd)
    } else {
        0.0
    };

    tumor_alt_margins.sort_unstable();
    let median_alt_margin = if tumor_alt_margins.is_empty() {
        0.0
    } else {
        let len = tumor_alt_margins.len();
        let mid = len / 2;
        if len % 2 == 1 {
            tumor_alt_margins.get(mid).copied().map_or(0.0, f64::from)
        } else {
            let lo = tumor_alt_margins
                .get(mid.saturating_sub(1))
                .copied()
                .unwrap_or(0);
            let hi = tumor_alt_margins.get(mid).copied().unwrap_or(0);
            (f64::from(lo) + f64::from(hi)) * 0.5
        }
    };

    let passes_margin_gate = alt_vd >= config.min_alt_reads
        && median_alt_margin >= f64::from(config.min_score_margin)
        && mean_mapq >= config.min_mean_mapq;

    Some(HaplotypeSupport {
        alt_vd,
        ref_rd,
        alt_fwd,
        alt_rev,
        normal_alt_vd,
        normal_ref_rd,
        mean_mapq,
        median_alt_margin,
        passes_margin_gate,
    })
}

/// Convenience entry point building bounded `(ref_hap, alt_hap)` windows for an
/// [`AlignedSvEvent`] (using `config.flank_bp`) and scoring `reads`.
#[must_use]
pub fn score_event_reads(
    ref_seq: &[u8],
    ref_start: Pos1,
    event: &AlignedSvEvent,
    reads: &[ScoreRead<'_>],
    config: &SvScoreConfig,
) -> Option<HaplotypeSupport> {
    if config.validate().is_err() {
        return None;
    }
    let (ref_hap, alt_hap) = build_haplotype_pair(
        ref_seq,
        ref_start,
        event.pos,
        &event.ref_allele,
        &event.alt_allele,
        config.flank_bp,
    )?;
    score_reads_against_haplotypes(&ref_hap, &alt_hap, reads, config)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::sv_align::{align_contig_to_ref, DEFAULT_SV_ALIGN_CONFIG};

    /// Verbatim `GRCh38.d1.vd1.fa` `chr13:28033853-28034320` (`468 bp`, *FLT3* exons 14-15)
    /// reference slice from `m0_itd_calr.json`.
    const FLT3_REF_START1: Pos1 = Pos1(28_033_853);
    const FLT3_REF_SEQ: &[u8] = b"GCATCTTTGTTGCTGTCCTTCCACTATACTGTACCTTTCAGCATTTTGACGGCAACCTGGATTGAGACTCCTGTTTTGCTAATTCCATAAGCTGTTGCGTTCATCACTTTTCCAAAAGCACCTGATCCTAGTACCTTCCCTGCAAAGACAAATGGTGAGTACGTGCATTTTAAAGATTTTCCAATGGAAAAGAAATGCTGCAGAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTACCATCTGTAGCTGGCTTTCATACCTAAATTGCTTCAGAGATGAAATGATGAGTCAGTTAGGAATAGGCAGTTCTGCAGATAGAGGAAAGAATAATGAATTTTTACCTTTGCTTTTACCTTTTTGTACTTGTGACAAA";

    /// Verbatim `GRCh38.d1.vd1.fa` `chr19:12943650-12943938` (`289 bp`, *CALR* exon 9)
    /// reference slice from `C06-D4 SRR30868984` (`m0_itd_calr.json`).
    const CALR_REF_START1: Pos1 = Pos1(12_943_650);
    const CALR_REF_SEQ: &[u8] = b"TGATGTCGGGGGCGGGCAGGGCTGGCAGGGGGCAAGGCCCTGAGGTGTGTGCTCTGCCTGCAGGCAGCAGAGAAACAAATGAAGGACAAACAGGACGAGGAGCAGAGGCTTAAGGAGGAGGAAGAAGACAAGAAACGCAAAGAGGAGGAGGAGGCAGAGGACAAGGAGGATGATGAGGACAAAGATGAGGATGAGGAGGATGAGGAGGACAAGGAGGAAGATGAGGAGGAAGATGTCCCCGGCCAGGCCAAGGACGAGCTGTAGAGAGGCCTGCCTCCAGGGCTGGACT";

    #[derive(Clone, Copy)]
    struct RawTuple {
        flag: u16,
        mapq: u8,
        seq: &'static [u8],
        qual: &'static [u8],
    }

    fn to_score_reads(tuples: &[RawTuple], is_tumor: bool) -> Vec<ScoreRead<'static>> {
        tuples
            .iter()
            .map(|t| ScoreRead {
                seq: t.seq,
                qual: QualSlice::Phred33(t.qual),
                is_tumor,
                is_rev: (t.flag & 0x10) != 0,
                mapq: t.mapq,
            })
            .collect()
    }

    fn build_flt3_itd_alt_hap(dup_start1: u32, dup_end1: u32, spacer: &[u8]) -> Vec<u8> {
        let ds0 = (dup_start1 - FLT3_REF_START1.0) as usize;
        let de0 = (dup_end1 - FLT3_REF_START1.0 + 1) as usize;
        let mut out = Vec::with_capacity(FLT3_REF_SEQ.len() + (de0 - ds0) + spacer.len());
        out.extend_from_slice(&FLT3_REF_SEQ[..de0]);
        out.extend_from_slice(spacer);
        out.extend_from_slice(&FLT3_REF_SEQ[ds0..de0]);
        out.extend_from_slice(&FLT3_REF_SEQ[de0..]);
        out
    }

    /// Real-data provenance:
    /// Verbatim read tuples (`6` mutant + `4` wildtype each = `50` clinical CRAM reads) across ALL 5
    /// missed `C08-D3` AML *FLT3*-ITD events (`57/69/75/126/213 bp`) from `m0_itd_calr.json`.
    #[test]
    fn c08_d3_all_five_flt3_itds_pass_strict_alt_gt_ref_margin_gate() {
        const ITD_57_READS: [RawTuple; 10] = [
            RawTuple { flag: 83, mapq: 60, seq: b"ACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGG", qual: b"EEEEEAEEEEEEEEEEEEEAAEAEEAEEEAAAEEEEEAAE<EEEEEEE<EEEEEEEEEEEEEEEAEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA" },
            RawTuple { flag: 99, mapq: 60, seq: b"CCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAG", qual: b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEAEEEEEEEEEEEEEEEEEEE/EEEEEEEEE//EEEE6EEAEE/E/EEEEE//<AEEA/EE<AEE/A6AAAEEEEEEEE<AEE" },
            RawTuple { flag: 83, mapq: 60, seq: b"ACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGG", qual: b"AEA<EEEAE/EEEEEEEEE/AAEEAEEEEEEEEEEEAEAEEEEAE<EEEAEEEEEEAEAEE<EE<<EEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA" },
            RawTuple { flag: 83, mapq: 60, seq: b"ACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGG", qual: b"EEAE<<E</<<EAEEEEEEEEEA/EEE/EEE/EEEE/EAE/EE/EE/EEEEEEEEEEAE6E/EEE6/A6/EEEEE/EEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEAAAAA" },
            RawTuple { flag: 99, mapq: 60, seq: b"CCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGC", qual: b"/AAAAEEEEAEEEEEEEE/EEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEAEEEEEEEEEEEEEE/AEEEEA/<E////A/EEEEE//AEEEA</EE/EE<EEEEE//" },
            RawTuple { flag: 83, mapq: 60, seq: b"ACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGG", qual: b"/EEAE///EEEE<EA/EEEEE/AE/AE/A/EEEAEE/AAE/AE6A<EE</A/AEEEEEEAAEEEAAEE//EAEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEAEAAAAA" },
            RawTuple { flag: 163, mapq: 60, seq: b"GGTTGACACCCCAATCCACTCCATTTTTAGCCTTGAAACAAGGCAAACAGTAACCATTAAAAGGATGGAAAAGAGAAGAAGGCATGGGTGGGAAACTGTGCCTCCCATTTTTGGGCAT", qual: b"AAAAAAEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEE" },
            RawTuple { flag: 99, mapq: 60, seq: b"CTCCATTTTTAGCCTTGAAACAAGGCAAACAGTAACCATTAAAAGGATGGAAAAGAGAAGAAGGCATGGGTGGGAAACTGTGCCTCCCATTTTTGGGCATCTTTGTTGCTGTCCTTCCA", qual: b"AAAAAEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEE<EEEEE<AEEEAAEAAEEEEEEEEEAEAEEAEEEEA" },
            RawTuple { flag: 99, mapq: 60, seq: b"GGCAAACAGTAACCATTAAAAGGATGGAAAAGAGAAGAAGGCATGGGTGGGAAACTGTGCCTCCCATTTTTGGGCATCTTTGTTGCTGTCCTTCCACTATACTGTACCTTTCAGCATTTT", qual: b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEE" },
            RawTuple { flag: 163, mapq: 60, seq: b"AACCATTAAAAGGATGGAAAAGAGAAGAAGGCATGGGTGGGAAACTGTGCCTCCCATTTTTGGGCATCTTTGTTGCTGTCCTTCCACTATACTGTACCTTTCAGCATTTTGACGGCAAC", qual: b"AAAAAEEEEEEEEEEEEEAEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAEEAEEEEEEEEEEEEEEEEEEEA<EEEEAEEEE" },
        ];

        const ITD_69_READS: [RawTuple; 10] = [
            RawTuple { flag: 83, mapq: 60, seq: b"CGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTGGGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTACCATCTGTAGCTGGCTTTCATACCTAAATTGCTTCAGAGATG", qual: b"</AA//E/EEAEAE/<<///A<EEEAE//EAEAE/AA/A<EEAE/EEEEEEEEEEEEEEEEEEEAEE/EEEEEEEEAEEEEE/EEEEEEEEEEEEEE/E/EEEEEEEEEEEEEEEEE6EEEEE6EEAEEEEEEEEEEAEEEEEEEAAAAA" },
            RawTuple { flag: 99, mapq: 60, seq: b"CGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTGGGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATATGAGCAGCCTGTCAACTGTACCATATGTTGATGGCTTTCATAGCTAAATTGATTCAGAGATG", qual: b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEA//E//E////EE////EEE<//AA/AA////<EAEE//AE///E/E/A//////E<///E/6////E/E/////A//////E///E////A///</E/E//EEA//////E" },
            RawTuple { flag: 147, mapq: 60, seq: b"AAACTCTAAATTTTCTCTTGGAAACTCCAATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGACGTACTCATTATCTGAGGAGCCGGTCACCTGTGGGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATC", qual: b"E<E//A/<<<EAEE<EAAE<<AE//EA</EEAE/E<A/EEEA/EA</EAEEAA/AEEEEEE</EEA/E/AEEEEEEE/AEAEAA<EEAAE</EE/EEEEEE<EAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA" },
            RawTuple { flag: 147, mapq: 60, seq: b"AAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTGGGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATC", qual: b"</AEAA//EE/////<EEE//EEEA////EE<E/EE/EAE/EAEA</EEEEEEAAEE</EE/EEAEAEEAEEEEEEEAEEEEE/E<EEEEEE6EEEE/AEE/EEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEAAAAA" },
            RawTuple { flag: 147, mapq: 60, seq: b"TTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTGGGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTAC", qual: b"EAA<//A<E/EEA/<6AE</EEAEEAE//EEEEEA//EAEA/EEAEEE</EAEEAEEEEEE<EEEEEEE</AEA/<<A/EEEE<E/EEAE/AAAE/EE//EEEEE<AE//EEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA" },
            RawTuple { flag: 83, mapq: 60, seq: b"TTCTTACCAAACTATAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTGGGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTAC", qual: b"EEEA////E/EEE/E//EAE///EEA/EEEEEAE/EEEEEAEEA/A/<///E/EEEEA//EEEEE/AEEEE/EEAE/E/AEEEAEEEEAEEAEEEA/EA/EEEEE//EEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEAAAAA" },
            RawTuple { flag: 163, mapq: 60, seq: b"TATTCATGACTGGGTTGACACCCCAATCCACTCCATTTTTAGCCTTGAAACAAGGCAAACAGTAACCATTAAAAGGATGGAAAAGAGAAGAAGGCATGGGTGGGAAACTGTGCCTCCCATTTTTGGGCATCTTTGTTGCTGTCCTTCCA", qual: b"AAAAAEEEEEEEEEEEEEE6EEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEE" },
            RawTuple { flag: 99, mapq: 60, seq: b"GAAGGCATGGGTGGGAAACTGTGCCTCCCATTTTTGGGCATCTTTGTTGCTGTCCTTCCACTATACTGTACCTTTCAGCATTTTGACGGCAACCTGGATTGAGACTCCTGTTTTGCTAATTCCATAAGCTGTTGCGTTCATCACTTTTC", qual: b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAE<EEAEEEEEEAEEEEEEEEEEEEEEEAAAEEEEEEEEEEEE<AEEEEEEEEEEEEEAEEEEEAEEEEEE" },
            RawTuple { flag: 147, mapq: 60, seq: b"CTGTGCCTCCCATTTTTGGGCATCTTTGTTGCTGTCCTTCCACTATACTGTACCTTTCAGCATTTTGACGGCAACCTGGATTGAGACTCCTGTTTTGCTAATTCCATAAGCTGTTGCGTTCATCACTTTTCCAAAAGCACCTGATCCTAG", qual: b"EEEAEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA" },
            RawTuple { flag: 83, mapq: 60, seq: b"CCCATTTTTGGGCATCTTTGTTGCTGTCCTTCCACTATACTGTACCTTTCAGCATTTTGACGGCAACCTGGATTGAGACTCCTGTTTTGCTAATTCCATAAGCTGTTGCGTTCA", qual: b"EEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA" },
        ];

        const ITD_75_READS: [RawTuple; 10] = [
            RawTuple { flag: 147, mapq: 60, seq: b"AAATGCTGCAGAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTCATCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAG", qual: b"A/E//EEEEE/EE//A/EAE<AE/////E///E/EEA<EA</AE<<E/E/EEEEEEEE<EAEEEE/AEEEEEEEAEEEEEEE//E//EEEEEEE/EEE/EEAAAEEEEEEAEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA" },
            RawTuple { flag: 163, mapq: 60, seq: b"CCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTCATCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTAATTATCTGAGGAGACGGTCACATGTA", qual: b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEE<EEEA/EEEEAEAEEEEEAEE/AEAA//EEEE//EAEEEAE//<<EEAEEE///EAEA/<EE/EE//<EEAE/AA/<//EAE////E/EE//</EEEE//E/E/" },
            RawTuple { flag: 147, mapq: 60, seq: b"TAAATGCTGCAGAAACATTTGGCACATTCCTTTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTCATCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAG", qual: b"/EEE///////EEE/EEE/</EA/E//EAA//A6/<EAEA/EEEEEEE</EAEEE//EEAE/EEEAEEE/EEEE<A/EEEAEE/EEAEEAEEEEEE/EEEEEEE/EEEEE//EEEAEEEAAEEEEEE/EEEEEEEEEEEEEEEEEAAAAA" },
            RawTuple { flag: 99, mapq: 60, seq: b"CCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTCATCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTA", qual: b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEA/EEEA//EEE/E6/AEAEE/E//EE///AEE<A/EEAEE/E///AEEEEEE///66A///EE/AE//AAAEE/EA///<AAA<///E<EEA/E////6A6//EA" },
            RawTuple { flag: 147, mapq: 60, seq: b"TAAATGCTGCAGAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTCATCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAG", qual: b"//EEA//A//E/<E//E//E//AE///A/</<EAA<E/6//E/E/<E//AEEEAEE<EE/A/AAAE/<AEE//E/AEEEE//EAE//AEEE/E<E/AEAEE6/AE/EEEEEE6EEEEEEEEEEEEEEEEEEEE<EEEEEEEEEEEAAAAA" },
            RawTuple { flag: 147, mapq: 60, seq: b"AAATGCTGCAGAATCATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGTAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTCATCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGA", qual: b"EE//<E<E/EEEE//A//A/E<A/A/E<A</EE<AA/E/AE6EE/E////EEEE//EEE/E/AEEEEEEE/EEE/EEEE</AEE/E//A//</AE//EEEE////EA/E/A/EE/EEEEEEEEEEEEEEEEE/EEAEEEEEEAEEAAAAA" },
            RawTuple { flag: 99, mapq: 60, seq: b"TGACTGGGTTGACACCCCAATCCACTCCATTTTTAGCCTTGAAACAAGGCAAACAGTAACCATTAAAAGGATGGAAAAGAGAAGAAGGCATGGGTGGGAAACTGTGCCTCCCATTTTTGGGCATCTTTGTTGCTGTCCTTCCACTATA", qual: b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEAEEEEEE6EEEEEEEEEEEEEEEEEEEAAEEEAE" },
            RawTuple { flag: 99, mapq: 60, seq: b"GAAGGCATGGGTGGGAAACTGTGCCTCCCATTTTTGGGCATCTTTGTTGCTGTCCTTCCACTATACTGTACCTTTCAGCATTTTGACGGCAACCTGGATTGAGACTCCTGTTTTGCTAATTCCATAAGCTGTTGCGTTCATCACTTTTC", qual: b"AAAAAEEEEEEEEEEEE6EEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEAEEEEEEEAEEEEEEEEEAEEEEEEEEAEEEEEEEEEEEEEEEEEAEEEE<EEEEEEEAEE<AEEE" },
            RawTuple { flag: 83, mapq: 60, seq: b"GGGAAACTGTGCCTCCCATTTTTGGGCATCTTTGTTGCTGTCCTTCCACTATACTGTACCTTTCAGCATTTTGACGGCAACCTGGATTGAGACTCCTGTTTTGCTAATTCCATAAGCTGTTGCGTTCATCACTTTTCCAAAAGC", qual: b"A<EEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA" },
            RawTuple { flag: 163, mapq: 60, seq: b"CCCATTTTTGGGCATCTTTGTTGCTGTCCTTCCACTATACTGTACCTTTCAGCATTTTGACGGCAACCTGGATTGAGACTCCTGTTTTGCTAATTCCATAAGCTGTTGCGTTCATCACTTTTCCAAAAGCACCTGATCCTAGTACCTTC", qual: b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEAEEEEEEEEEAEAEEEEEEEEEEEEEAEE<EEEEEEEEEEEAEEEE<EEEEEEAEEEEAEEEEEE6EEA" },
        ];

        const ITD_126_READS: [RawTuple; 10] = [
            RawTuple { flag: 147, mapq: 60, seq: b"CCATTTGAGAGCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCGGAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAG", qual: b"E/AEE/EEEE/E<AAE/EAEAA/EEEEEE<<E/<<AAE<EEAEEAAEAEEEA<E/EEE//EAEAE//EAE/EE6EEEEEEEEEEAEE/EE/E/EEEE//EEEEAEEEEEEEE/AEEA/EEEEEEEEEEEEAAAAA" },
            RawTuple { flag: 99, mapq: 60, seq: b"AAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCGGAAACATTTGGCACATTCCATTCTTACCA", qual: b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEAEEEEEEEAEEEEEEEEEEEEEEEEEEEE<E<EEEEEAEEEEEEEEEEEAEEEEEEEEAEEEEEEE6E" },
            RawTuple { flag: 147, mapq: 60, seq: b"GGAGCCGGTCACCGGAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTAC", qual: b"AE<AEAAAEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA" },
            RawTuple { flag: 147, mapq: 60, seq: b"AAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCGGAAACATTTGGCACATTCCATTCTTACCA", qual: b"EEEEEEEEEEEEEEEEEEEEAEEEEEEEEE<EEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEE/EEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA" },
            RawTuple { flag: 99, mapq: 60, seq: b"GGAGCCGGTCACCGGAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTAC", qual: b"AAAAAEEEEEEAEEEEEAEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEE/EEEEEEEEEEEEEEEEAEEEEEEEEEAEAEEEEEEEEEEAEAEAEEEEEEEEEAEEEE/EEEEEE" },
            RawTuple { flag: 83, mapq: 60, seq: b"GCAGAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCGGAAACATTTGG", qual: b"EEEEEEEEEEEEAEEEEEAEEEEEEAE/EEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA" },
            RawTuple { flag: 99, mapq: 60, seq: b"TGACTGGGTTGACACCCCAATCCACTCCATTTTTAGCCTTGAAACAAGGCAAACAGTAACCATTAAAAGGATGGAAAAGAGAAGAAGGCATGGGTGGGAAACTGTGCCTCCCATTTTTGGGCATCTTTGTTGCTGTCCTTCCACTATA", qual: b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEAEEEEEE6EEEEEEEEEEEEEEEEEEEAAEEEAE" },
            RawTuple { flag: 99, mapq: 60, seq: b"GAAGGCATGGGTGGGAAACTGTGCCTCCCATTTTTGGGCATCTTTGTTGCTGTCCTTCCACTATACTGTACCTTTCAGCATTTTGACGGCAACCTGGATTGAGACTCCTGTTTTGCTAATTCCATAAGCTGTTGCGTTCATCACTTTTC", qual: b"AAAAAEEEEEEEEEEEE6EEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEAEEEEEEEAEEEEEEEEEAEEEEEEEEAEEEEEEEEEEEEEEEEEAEEEE<EEEEEEEAEE<AEEE" },
            RawTuple { flag: 83, mapq: 60, seq: b"GGGAAACTGTGCCTCCCATTTTTGGGCATCTTTGTTGCTGTCCTTCCACTATACTGTACCTTTCAGCATTTTGACGGCAACCTGGATTGAGACTCCTGTTTTGCTAATTCCATAAGCTGTTGCGTTCATCACTTTTCCAAAAGC", qual: b"A<EEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA" },
            RawTuple { flag: 163, mapq: 60, seq: b"CCCATTTTTGGGCATCTTTGTTGCTGTCCTTCCACTATACTGTACCTTTCAGCATTTTGACGGCAACCTGGATTGAGACTCCTGTTTTGCTAATTCCATAAGCTGTTGCGTTCATCACTTTTCCAAAAGCACCTGATCCTAGTACCTTC", qual: b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEAEEEEEEEEEAEAEEEEEEEEEEEEEAEE<EEEEEEEEEEEAEEEE<EEEEEEAEEEEAEEEEEE6EEA" },
        ];

        const ITD_213_READS: [RawTuple; 10] = [
            RawTuple { flag: 99, mapq: 60, seq: b"CCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGCGGGGGTTTGCGTTCATCACTTTTCCAAAAGCACCTGATCCTAGTACCTTCCCTGCAAAGACAAATGGTGAGTACGTGCATTTTAAAGATTTTCCAATGGAAAAGA", qual: b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEE/EEEEEEEEEEEEEEEEAEEEEEEEEEAEEEEEEEEEEEEEEEEEEAEEEEEEAEEEEEEEEEEEEEEEEEEE<EEEAEEEEE/EAEEEAEEEEAEEEEEEEEEE" },
            RawTuple { flag: 83, mapq: 60, seq: b"TCATATTCATATTCTCTGAAATCAACGTAGAAGCGGGGGTTTGCGTTCATCACTTTTCCAAAAGCACCTGATCCTAGTACCTTCCCTGCAAAGACAAATGGTGAGTACGTGCATTTTAAAGATTTTCCAATGGAAAAGAAATGCTGCAGA", qual: b"EEEEE<EEE<EAAEEEAEEEAEEEEEEEEEE<EE<EEEEEEAEEA//EEE<AEEEEE/EEEAEEEEEAEE/EEEEEAEEEEEEEEE/EEEEEEEEEEEEEEAEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEAEA6AAA" },
            RawTuple { flag: 163, mapq: 60, seq: b"GAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGCGGGGGTTTGCGTTCATCACTTTTCCAAAAGCACCTGATCCTAGTACCTTC", qual: b"AAAAAEEEEEEEEEEEEEEEEE<EEEEEEEEEEEEEEEEEAAEEEEEEEEEAEEAEEEEEEEEEEEEEEEAEEAEEEAEEEEEEEEEEEEEEEEEEEEEEEAAEEEEEEEAEEAEAEAEAEEEEAEAEAEEEE</AEEEEEEEEEEEEE" },
            RawTuple { flag: 99, mapq: 60, seq: b"CTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGCGGGGGTTTGCGTTCATCACTTTTCCAAAAGCACCTGATCCTAGTACCTTCCCTGCAAAGACAAATGGTGAGTACGTGCATTTTAAAGATTTT", qual: b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEE6EEE/EEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEAEEEEEEEEEEEEEEAEAEE/EEEEEEEEAAAEEEEEEEEEEEEEEEEEEEA<EAAEAEAE" },
            RawTuple { flag: 99, mapq: 60, seq: b"CCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGCGGGGGTTTGCGTTCATCACTTTTCCAAAAGCACCTGATCCTAGTACCTTCCCTGCAAAGACAAATGGTGAGTACGTGCATTTTAAAGATTTTCCAATGGAAAAGAA", qual: b"AAAAAEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEE<EEAEEEEEEEEEEEEEEEEEE66EEAEEEEEEEEEEEEEEEEEEEEEEEEEEE//EEEEEEEEE<EEEEEEEAE<EEEEEE" },
            RawTuple { flag: 99, mapq: 60, seq: b"CTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGCGGGGGTTTGCGTTCATCACTTTTCCAAAAGCACCTGATCCTAGTACCTTCCCTGCAAAGACAAATGGTGAGTACGTGCATTTTAAAGATTTT", qual: b"AAAAAEEEEEEEEEAEE/EEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEAEEEEEEEEE<EEEEAEEEEEEAEEEEAEEEEEEEEEAE<6EEEEEEEEEEEAAEEEAEAEE<EEEEE<EEEEEAAEEAAEEE" },
            RawTuple { flag: 99, mapq: 60, seq: b"TGACTGGGTTGACACCCCAATCCACTCCATTTTTAGCCTTGAAACAAGGCAAACAGTAACCATTAAAAGGATGGAAAAGAGAAGAAGGCATGGGTGGGAAACTGTGCCTCCCATTTTTGGGCATCTTTGTTGCTGTCCTTCCACTATA", qual: b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEAEEEEEE6EEEEEEEEEEEEEEEEEEEAAEEEAE" },
            RawTuple { flag: 99, mapq: 60, seq: b"GAAGGCATGGGTGGGAAACTGTGCCTCCCATTTTTGGGCATCTTTGTTGCTGTCCTTCCACTATACTGTACCTTTCAGCATTTTGACGGCAACCTGGATTGAGACTCCTGTTTTGCTAATTCCATAAGCTGTTGCGTTCATCACTTTTC", qual: b"AAAAAEEEEEEEEEEEE6EEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEAEEEEEEEAEEEEEEEEEAEEEEEEEEAEEEEEEEEEEEEEEEEEAEEEE<EEEEEEEAEE<AEEE" },
            RawTuple { flag: 83, mapq: 60, seq: b"GGGAAACTGTGCCTCCCATTTTTGGGCATCTTTGTTGCTGTCCTTCCACTATACTGTACCTTTCAGCATTTTGACGGCAACCTGGATTGAGACTCCTGTTTTGCTAATTCCATAAGCTGTTGCGTTCATCACTTTTCCAAAAGC", qual: b"A<EEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA" },
            RawTuple { flag: 163, mapq: 60, seq: b"CCCATTTTTGGGCATCTTTGTTGCTGTCCTTCCACTATACTGTACCTTTCAGCATTTTGACGGCAACCTGGATTGAGACTCCTGTTTTGCTAATTCCATAAGCTGTTGCGTTCATCACTTTTCCAAAAGCACCTGATCCTAGTACCTTC", qual: b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEAEEEEEEEEEAEAEEEEEEEEEEEEEAEE<EEEEEEEEEEEAEEEE<EEEEEEAEEEEAEEEEEE6EEA" },
        ];

        struct ItdScoreCase {
            label: &'static str,
            ds1: u32,
            de1: u32,
            spacer: &'static [u8],
            raw_reads: &'static [RawTuple],
            exp_fwd: u32,
            exp_rev: u32,
        }

        let cases: [ItdScoreCase; 5] = [
            ItdScoreCase {
                label: "57bp_ITD",
                ds1: 28_034_126,
                de1: 28_034_182,
                spacer: b"",
                raw_reads: &ITD_57_READS,
                exp_fwd: 2,
                exp_rev: 4,
            },
            ItdScoreCase {
                label: "69bp_ITD",
                ds1: 28_034_116,
                de1: 28_034_182,
                spacer: b"GG",
                raw_reads: &ITD_69_READS,
                exp_fwd: 1,
                exp_rev: 5,
            },
            ItdScoreCase {
                label: "75bp_ITD",
                ds1: 28_034_082,
                de1: 28_034_153,
                spacer: b"CAT",
                raw_reads: &ITD_75_READS,
                exp_fwd: 2,
                exp_rev: 4,
            },
            ItdScoreCase {
                label: "126bp_ITD",
                ds1: 28_034_055,
                de1: 28_034_179,
                spacer: b"G",
                raw_reads: &ITD_126_READS,
                exp_fwd: 2,
                exp_rev: 4,
            },
            ItdScoreCase {
                label: "213bp_ITD",
                ds1: 28_033_947,
                de1: 28_034_152,
                spacer: b"CGGGGGT",
                raw_reads: &ITD_213_READS,
                exp_fwd: 5,
                exp_rev: 1,
            },
        ];

        for c in cases {
            let (label, ds1, de1, spacer, raw_reads, exp_fwd, exp_rev) = (
                c.label,
                c.ds1,
                c.de1,
                c.spacer,
                c.raw_reads,
                c.exp_fwd,
                c.exp_rev,
            );
            let alt_hap = build_flt3_itd_alt_hap(ds1, de1, spacer);
            let ev = align_contig_to_ref(
                FLT3_REF_SEQ,
                FLT3_REF_START1,
                &alt_hap,
                &DEFAULT_SV_ALIGN_CONFIG,
            )
            .expect(label);
            let reads = to_score_reads(raw_reads, true);

            let sup = score_event_reads(
                FLT3_REF_SEQ,
                FLT3_REF_START1,
                &ev,
                &reads,
                &DEFAULT_SV_SCORE_CONFIG,
            )
            .expect(label);

            assert!(sup.passes_margin_gate, "{label}: must pass margin gate");
            assert_eq!(sup.alt_vd, 6, "{label}: all 6 mutant reads support Alt");
            assert_eq!(sup.alt_fwd, exp_fwd, "{label}: alt_fwd");
            assert_eq!(sup.alt_rev, exp_rev, "{label}: alt_rev");
            assert_eq!(
                sup.ref_rd, 0,
                "{label}: upstream flank WT anchors are Ambiguous (0)"
            );
            assert!((sup.mean_mapq - 60.0).abs() < 1e-9, "{label}: mean_mapq");
            assert!(
                sup.median_alt_margin >= 24.0,
                "{label}: median_alt_margin={}",
                sup.median_alt_margin
            );
        }
    }

    /// Real-data provenance:
    /// - `C06-D4 SRR30868984` Type-1 *CALR* `52D` (`6` mutant + `4` wildtype reads, `m0_itd_calr.json`);
    /// - `C08-D3 SRR15006418` *FLT3* `-3 bp` deletion (`4` mutant + `2` wildtype reads, `m0_itd_calr.json`);
    /// - `GIAB HG002 v5.0q` TRF `64 bp` truth deletion (`10` `2x250 bp` reads, `m0_sink_dup.json`).
    #[test]
    fn calr_52d_flt3_3d_and_hg002_trf_truth_sv_pass_with_somatic_normal_accounting() {
        // 1. CALR 52D (`chr19:12943750`, 53 bp REF -> `A`)
        const CALR_READS: [RawTuple; 10] = [
            RawTuple { flag: 99, mapq: 60, seq: b"GTGTGCTCTGCCTGCAGGCAGCAGAGAAACAAATGAAGGACAAACAGGACGAGGAGCAGAGGACAAGGAGGATGATGAGGACAAAGATGAGGATGAGGAGGATGAGGAGGACAAGGAGGAAGATGAGGAGGAAGATGTCCCCGGCCAGGC", qual: b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF" },
            RawTuple { flag: 99, mapq: 60, seq: b"GTGTGCTCTGCCTGCAGGCAGCAGAGAAACAAATGAAGGACAAACAGGACGAGGAGCAGAGGACAAGGAGGATGATGAGGACAAAGATGAGGATGAGGAGGATGAGGAGGACAAGGAGGAAGATGAGGAGGAAGATGTCCCCGGCCAGGC", qual: b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFAFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF" },
            RawTuple { flag: 99, mapq: 60, seq: b"GTGTGCTCTGCCTGCAGGCAGCAGAGAAACAAATGAAGGACAAACAGGACGAGGAGCAGAGGACAAGGAGGATGATGAGGACAAAGATGAGGATGAGGAGGATGAGGAGGACAAGGAGGAAGATGAGGAGGAAGATGTCCCCGGCCAGGC", qual: b"AFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFAFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF" },
            RawTuple { flag: 97, mapq: 60, seq: b"GTGTGCTCTGCCTGCAGGCAGCAGAGAAACAAATGAAGGACAAACAGGACGAGGAGCAGAGGACAAGGAGGATGATGAGGACAAAGATGAGGATGAGGAGGATGAGGAGGACAAGGAGGAAGATGAGGAGGAAGATGTCCCCGGCCAGGC", qual: b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF6FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF" },
            RawTuple { flag: 163, mapq: 60, seq: b"GTGTGCTCTGCCTGCAGGCAGCAGAGAAACAAATGAAGGACAAACAGGACGAGGAGCAGAGGACAAGGAGGATGATGAGGACAAAGATGAGGATGAGGAGGATGAGGAGGACAAGGAGGAAGATGAGGAGGAAGATGTCCCCGGCCAGGC", qual: b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF=FF=FFFF" },
            RawTuple { flag: 99, mapq: 60, seq: b"GTGTGCTCTGCCTGCAGGCAGCAGAGAAACAAATGAAGGACAAACAGGACGAGGAGCAGAGGACAAGGAGGATGATGAGGACAAAGATGAGGATGAGGAGGATGAGGAGGACAAGGAGGAAGATGAGGAGGAAGATGTCCCCGGCCAGGG", qual: b"AFFFFFFFFFFFFFFFFFFFFFFFFFF=FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFAFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF" },
            RawTuple { flag: 163, mapq: 60, seq: b"ATCACCTCTGACCATCCTTCCCATTCATCCTCCAGGTCAAGTCTGGCACCATCTTTGACAACTTCCTCATCACCAACGATGAGGCATACGCTGAGGAGTTTGGCAACGAGACGTGGGGCGTAACAAAGGTGAGGCCTGGTCCTGGTCCTGA", qual: b"=FF6FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF=" },
            RawTuple { flag: 99, mapq: 60, seq: b"GCCTGCAGGCAGCAGAGAAACAAATGAAGGACAAACAGGACGAGGAGCAGAGGCTTAAGGAGGAGGAAGAAGACAAGAAACGCAAAGAGGAGGAGGAGGCAGAGGACAAGGAGGATGATGAGGACAAAGATGAGGATGAGGAGGATGAGGA", qual: b"FAFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFAFFFFFFFFFFFFFFFFFFFFFF6FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF" },
            RawTuple { flag: 99, mapq: 60, seq: b"GCCTGCAGGCAGCAGAGAAACAAATGAAGGACAAACAGGACGAGGAGCAGAGGCTTAAGGAGGAGGAAGAAGACAAGAAACGCAAAGAGGAGGAGGAGGCAGAGGACAAGGAGGATGATGAGGACAAAGATGAGGATGAGGAGGATGAGGA", qual: b"AAFFFFFFFFFFFFFFFFFFFFFFFFFFFF6FFFFFFFF6FFFFFFFFFFFFFFAFFFFFFFFFFFFFFFFFFFFFFFF6FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFAFAFFFFFFFFFFFFFA" },
            RawTuple { flag: 99, mapq: 60, seq: b"GCCTGCAGGCAGCAGAGAAACAAATGAAGGACAAACAGGACGAGGAGCAGAGGCTTAAGGAGGAGGAAGAAGACAAGAAACGCAAAGAGGAGGAGGAGGCAGAGGACAAGGAGGATGATGAGGACAAAGATGAGGATGAGGAGGATGAGGA", qual: b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF" },
        ];

        let calr_off = (12_943_750 - CALR_REF_START1.0) as usize;
        let (calr_ref_hap, calr_alt_hap) = build_haplotype_pair(
            CALR_REF_SEQ,
            CALR_REF_START1,
            Pos1(12_943_750),
            &CALR_REF_SEQ[calr_off..calr_off + 53],
            b"A",
            300,
        )
        .expect("CALR haplotypes");

        let mut paired_calr_reads = to_score_reads(&CALR_READS, true);
        // Add the 3 breakpoint-crossing wildtype reads as matched-normal controls (`is_tumor = false`).
        paired_calr_reads.extend(to_score_reads(&CALR_READS[7..10], false));

        let calr_sup = score_reads_against_haplotypes(
            &calr_ref_hap,
            &calr_alt_hap,
            &paired_calr_reads,
            &DEFAULT_SV_SCORE_CONFIG,
        )
        .expect("CALR support");
        assert!(calr_sup.passes_margin_gate);
        assert_eq!(calr_sup.alt_vd, 6);
        assert_eq!(calr_sup.ref_rd, 3);
        assert_eq!(calr_sup.alt_fwd, 6);
        assert_eq!(calr_sup.alt_rev, 0);
        assert_eq!(calr_sup.normal_alt_vd, 0);
        assert_eq!(calr_sup.normal_ref_rd, 3);
        assert!((calr_sup.median_alt_margin - 24.0).abs() < 1e-9);

        // 2. FLT3 -3 bp deletion (`SRR15006418`, `chr13:28034137 GAAA -> G`)
        const FLT3_DEL3_READS: [RawTuple; 6] = [
            RawTuple { flag: 83, mapq: 60, seq: b"AATGCTGCAGAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGTCAACGTAG", qual: b"EEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA" },
            RawTuple { flag: 83, mapq: 60, seq: b"AATGCTGCAGAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGTCAACGTAG", qual: b"EEEEEA<AEEEE<AEAEEEEEEEE/EEEE6EEEEE<EEEEEEEEEEEEEEEEEEEAAEEEEEAEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEAAAAA" },
            RawTuple { flag: 99, mapq: 60, seq: b"ATGCTGCAGAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGTCAACGTAGA", qual: b"AAAAAEEEEEEEEEEEEEAEEEEEEEEEEEEEEEAEEEEEEEEEEEEE<EEEEEEEAEAEEE<AAEEEEEEEEEEEEEEAEEEEEEEEEEEEEEAAEEEEE" },
            RawTuple { flag: 163, mapq: 60, seq: b"TGCTGCAGAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGTCAACGTAGAA", qual: b"AAAAAEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEE" },
            RawTuple { flag: 147, mapq: 60, seq: b"CCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTG", qual: b"AEEEEEEEEEEEEEEEEEEEE<EEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA" },
            RawTuple { flag: 147, mapq: 60, seq: b"CCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTG", qual: b"EEEEEEEEAEEEEEAEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEAEEAEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA" },
        ];
        let (del3_ref_hap, del3_alt_hap) = build_haplotype_pair(
            FLT3_REF_SEQ,
            FLT3_REF_START1,
            Pos1(28_034_137),
            b"GAAA",
            b"G",
            300,
        )
        .expect("FLT3 3D haplotypes");
        let del3_sup = score_reads_against_haplotypes(
            &del3_ref_hap,
            &del3_alt_hap,
            &to_score_reads(&FLT3_DEL3_READS, true),
            &DEFAULT_SV_SCORE_CONFIG,
        )
        .expect("FLT3 3D support");
        assert!(del3_sup.passes_margin_gate);
        assert_eq!(del3_sup.alt_vd, 4);
        assert_eq!(del3_sup.ref_rd, 2);
        assert_eq!(del3_sup.alt_fwd, 2);
        assert_eq!(del3_sup.alt_rev, 2);
        assert!((del3_sup.median_alt_margin - 9.0).abs() < 1e-9);

        // 3. GIAB HG002 v5.0q TRF 64 bp deletion (`chr21:45108716`, `10` real 2x250 reads)
        const HG002_TRF_REF: &[u8] = b"CTTCCAACCACCACACCCACATCCCTAAACCTAGGGGTTTAAATTTAGGTAACACACCTAGGGCTTGTTAAATTTAGGTAGTTTCCACACTTCGACCTTTTTTCTTAGGATGGCTCTGTATTCATTATGGATTTCATAAGTCACATGGCTGGAAGGTACCTGATATTCTTAGGATGGCTCTGTATTCATTATGGATTTCATAAGTCACATGGCTGGAAGGTACCTGATACAGATTAAACACAGAATTTAGTTAGGATAGCATTCTGTCTTTGAAGGCTGTGTGATTGCAGCCCAGGCCAAG";
        const HG002_TRF_READS: [RawTuple; 10] = [
            RawTuple { flag: 99, mapq: 70, seq: b"AAATGGTGTATTAAATAAAGGTGAAGAGGCAGTTGCCTTTTCAGCTTAAAAGAGCATTAAAGTTTATGATTGTTAACTTCTAAATTTATTCTCAGTGTGCTTTGAAATAGACTTTATAACAAAAGCAGCACTAACTCTCCCTAGATTTCCTAGGAAGCAGGTACCAAATTCTTATGCACCTGCATGCACAGGCTGCCAGGATGCCCCCGCTCTACTGTGGATTATTCTAGGCTGTTTCTCCTTCCTTCC", qual: b"DDDDDGFHIHIHHIIIIIIIHIIIIIIIHHIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIHIIIIIICHIIIIIIHIIHIIIIIIIIIIIIIIIIHHIEHHIIIIHIIHIIIIIIIIIIIFHIIIEHIIHHHIIIIHHHHIIGIHIHGIHIIEHFIHIIHIIIIIIIIHIIGIHIGHHIIIIHHHHH<DHEHIIFEHHIFHHIGHCHHHHIIIIHIHFHIIHHHII" },
            RawTuple { flag: 99, mapq: 70, seq: b"TATTAAATAAAGGTGAAGAGGCAGTTGCCTTTTCAGCTTAAAAGAGCATTAAAGTTTATGATTGTTAACTTCTAAATTTATTCTCAGTGTGCTTTGAAATAGACTTTATAACAAAAGCAGCACTAACTCTCCCTAGATTTCCTAGGAAGCAGGTACCAAATTCTTATGCACCTGCATGCACAGGCTGCCAGGATGCCCCCGCTCTACTGTGGATTATTCTAGGCTGTTTCTCCTTCCTTCCAACCACCAC", qual: b"DDDDDIIIHIIIIIIIIHIHIIIIIIIIIIIIIIIGIIIHIIIHIIIIIIGIIIGHIIHGIIHIIIIIIIIIHHIIIIHIIIIIIIHIIIIHIHIIIHHIIGIIIIIIIIIIIGHGHIIIIIIIHIIHIIHHHHHIGHIHIGIIIII@HHHIIHIIGHHIGHHHIHIEEHIIIIIIIIIIIIC?HHHHIGHHHHHIHIGHHH<EHHHHIFHHHIHFHIIFHHEHHIICGHHIHIHIIHHHHA.FHCHHHH" },
            RawTuple { flag: 147, mapq: 70, seq: b"AAGAGGCAGTTGCCTTTTCAGCTTAAAAGAGCATTAAAGTTTATGATTGTTAACTTCTAAATTTATTCTCAGTGTGCTTTGAAATAGACTTTATAACAAAAGCAGCACTAACTCTCCCTAGATTTCCTAGGAAGCAGGTACCAAATTCTTATGCACCTGCATGCACAGGCTGCCAGGATGCCCCCGCTCTACTGTGGATTATTCTAGGCTGTTTCTCCTTCCTTCCAACCACCACACCCACATCCCTAAA", qual: b"FEIHEHECHHC@-H@-FHIHF6EEHGIHEHCEHHF.IHHCGHIIHIHHEHCGHHHHHHHGIHEHGHHIHHEHIIHHHIIHHIGHHHGIIHIHHEHHHHGECIIIIHHHHIIIHHHHEHIHIHFHHHIIIHHIIGIIIIHIHGHHHHHHGIHGIIHIIIIIIIIHHIHIIIIIHIIIIIIIIIIIIIIIIIHIIIIHIIIIHIIIIIIIGIIIIIIHIHIHGIIHHG@<HEDHHCHHIHEHIHGIIDDDDD" },
            RawTuple { flag: 99, mapq: 70, seq: b"AGAGGCAGTTGCCTTTTCAGCTTAAAAGAGCATTAAAGTTTATGATTGTTAACTTCTAAATTTATTCTCAGTGTGCTTTGAAATAGACTTTATAACAAAAGCAGCACTAACTCTCCCTAGATTTCCTAGGAAGCAGGTACCAAATTCTTATGCACCTGCATGCACAGGCTGCCAGGATGCCCCCGCTCTACTGTGGATTATTCTAGGCTGTTTCTCCTTCCTTCCAACCACCACACCCACATCCCTAAAC", qual: b"DDDDDIHIIIIIIIIIIIIIHIIIHIIIIIIIIIIGIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIHHHHFFHHHHHHHIIIIIIIIHIIIFHHIIHIIIIIHIIIIHHIIIHIIIIHIIIIIIIIIHIIHHIIIIIIIIIIIHIIIIIIIIIIIIIIIIIHIIIHHCHIIHIIIIDIEHIHIIIICGHHIIIGHIIIIIIIIHIIIIIIIHHIHCFCHIHHHHIHHHIIEHHIIIC?--" },
            RawTuple { flag: 137, mapq: 70, seq: b"TGAAATAGACTTTATAACAAAAGCAGCACTAACTCTCCCTAGATTTCCTAGGAAGCAGGTATCAAATTCTTATGCACCTGCATGCACAGGCTGCCAGGATGCCCCCGCTCTACTGTGGGTTATTCTAGGCTGTTTCTCCTTCCTTCCAACCACCACACCCACATCCCTAAACCTAGGGGTTTAAATTTAGGTAACACACCTAGGGCTTGTTAAATTAGGGAGGTTCCCAACTTCGGACTTTTTTCTTTGG", qual: b"DDBDDGHIIIGE1<FHH1DHHIIIHHHHG?GHHIGIIHEHGHIIHIHHHH@FHHFHHH@1F1CGHE?1@F?GHFHHHCHF?H<CGCHIHHIIHHHIIFHFHG?EEHDCCHHEHIIIHHIHHIEHHHIH11FHFHF1D?GEH?11<<DHFCCEGCGH10<GECEHH0FH/DFHHFFHI/<D<GFHIII/F/<DC@HHHF=E.DFHC.66<.B688.8.8.8.-,8B.A@8.-.86-44+5FCHED6-----" },
            RawTuple { flag: 163, mapq: 70, seq: b"GCACCTGCATGCACAGGCTGCCAGGATGCCCCCGCTCTACTGTGGATTATTCTAGGCTGTTTCTCCTTCCTTCCAACCACCACACCCACATCCCTAAACCTAGGGGTTTAAATTTAGGTAACACACCTAGGGCTTGTTAAATTTAGGTAGTTTCCACACTTCGACCTTTTTTCTTAGGATGGCTCTGTATTCATTATGGATTTCATAAGTCACATGGCTGGAAGGTACCTGATACAGATTAAACACAGA", qual: b"DBDDDIHIIIIIIIIIIIIIIIIIIIIGHIIIIIIIIIIIHHIIIHIIIIIIIHIIIIHIIIIIIIIIIHIIIIHIIHIHIIIIIIIIIIIIIIIIFHFHHHIIIIIIHHHIIGIHIIIIIHIIHIIGGHHIIHCHIHEHHHHHIGIHIHHIIIIIIIGEHHHHIIIIHHHIIIIGHCDHEEHIGGHHHFII?@GHGH.A.@BF@HII@FHGFHEHH-B-@.GH=GE6-8EEF-6-AGHHH?---8-4?" },
            RawTuple { flag: 147, mapq: 70, seq: b"GCACCTGCATGCACAGGCTGCCAGGATGCCCCCGCTCTACTGTGGATTATTCTAGGCTGTTTCTCCTTCCTTCCAACCACCACACCCACATCCCTAAACCTAGGGGTTTAAATTTAGGTAACACACCTAGGGCTTGTTAAATTTAGGTAGTTTCCACACTTCGACCTTTTTTCTTAGGATGGCTCTGTATTCATTATGGATTTCATAAGTCACATGGCTGGAAGGTACCTGATACAGATTAAACACAGAA", qual: b"-GHFEG?C@@@8-46@5@-HF@F?F-6,,,<7<EHHHGACC.:.?HC.FC.DCGIIHHHHHCHHH?CE@@?FEC<0=E@HGCE<IIHHE@?HEFHE?GIHHEIIIHEHHHFGH?HGHIIIIIHGCHHGIIIIIGIHIHHGFHEHHIHGCIGIHIIIIHHFGIHHIIIIGIIHIHIIIIIIIHIIGIIIIIIGIIIIIIIIIIIIHGIIIHIIHHHHIGIIIIIIIIIIIIIIIIIHIHIIHHHHHDCDDD" },
            RawTuple { flag: 163, mapq: 70, seq: b"GCATGCACAGGCTGCCAGGATGCCCCCGCTCTACTGTGGATTATTCTAGGCTGTTTCTCCTTCCTTCCAACCACCACACCCACATCCCTAAACCTAGGGGTTTAAATTTAGGTAACACACCTAGGGCTTGTTAAATTTAGGTAGTTTCCACACTTCGACCTTTTTTCTTAGGATGGCTCTGTATTCATTATGGATTTCATAAGTCACATGGCTGGAAGGTACCTGATACAGATTAAACACAGAATTTAGT", qual: b"DDDDDIIIIIIIGIIIIIIIIIIIIIIIIIIIGIIEGHHHGEHFHHIFHHFHEHHHHGHHCFEHHHHFHHIDHCGFHHHHHEHHEHHIHHHFHHHIIGHGE<D@<DHFHHHHIEHHHIEHIIHHIG?@FEC1F?@HHH?F?HCGHHIHHHIHHIIHIHHCEEHHDEGHFEHHIEGEHIIIIIHHHHEGGHHFE.GFHHHHFHEHIIICHICHHH=EACEH.86B.8..AAC-8F@@FG-.6A?6EEF.A8" },
            RawTuple { flag: 147, mapq: 70, seq: b"TGCACAGGCTGCCAGGATGCCCCCGCTCTACTGTGGATTATTCTAGGCTGTTTCTCCTTCCTTCCAACCACCACACCCACATCCCTAAACCTAGGGGTTTAAATTTAGGTAACACACCTAGGGCTTGTTAAATTTAGGTAGTTTCCACACTTCGACCTTTTTTCTTAGGATGGCTCTGTATTCATTATGGATTTCATAAGTCACATGGCTGGAAGGTACCTGATACAGATTAAACACAGAATTTAGTTAG", qual: b"-?HHG@-G@--G@@@@@<,<>7<DCEHHIHHFGAHFIIHHHHGHEC?HC??IHIHGHHHHHG@DHCHHHGHHED.HHC<EGCGIIHF1<HGIIHIGHIIIHIIIHIIHHHHIHHHGIGIIHGHGIIIIIIHEHG?HIIIIIIHIHIHHHGIIGIIGIIIIIIIIIGIHEIIIHIHIIHIIIIIHIIHIIIIIIIIIIIIIIIIIIIIGIIIIIIIIIIIIIIIIIIIIIIIIIHIIIIIIIIIIICDDDD" },
            RawTuple { flag: 83, mapq: 70, seq: b"GCACAGGCTGCCAGGATGCCCCCGCTCTACTGTGGATTATTCTAGGCTGTTTCTCCTTCCTTCCAACCACCACACCCACATCCCTAAACCTAGGGGTTTAAATTTAGGTAACACACCTAGGGCTTGTTAATTTTAGGTAGTTTCCACACTTCGACCTTTTTTCTTAGGATGGCTCTGTATTCATTATGGATTTCATAAGTCACATGGCTGGAAGGTACCTGATACAGATTAAACACAGAATTTAGTTAG", qual: b"EEHHGCGEFGHIFFF?DIHIHHHHIIHEHIHHIHIIIIIHIHCCHIFHFHHHIHIIIIIIHFHED/EEGHGEHCIIIHHEIIIIHHHHIIIHIIFIIIIIIIHIIIIIIHIHHIHIIIIIIIIIIIIHIHGIHIIHHHHHIHIIHHHIIIIIIIIIIIIHHEIIIIHHIIIIIIIIIIIIHIIIIIIIIIIIIIHHIIIIIIIIIIHIHIHIIIIIIIIIIIIIIIIIIIIIHIHIIIIIIIIICDDDD" },
        ];
        let (trf_ref_hap, trf_alt_hap) = build_haplotype_pair(
            HG002_TRF_REF,
            Pos1(45_108_616),
            Pos1(45_108_716),
            b"TTTCTTAGGATGGCTCTGTATTCATTATGGATTTCATAAGTCACATGGCTGGAAGGTACCTGATA",
            b"T",
            300,
        )
        .expect("HG002 TRF haplotypes");
        let trf_sup = score_reads_against_haplotypes(
            &trf_ref_hap,
            &trf_alt_hap,
            &to_score_reads(&HG002_TRF_READS, true),
            &DEFAULT_SV_SCORE_CONFIG,
        )
        .expect("HG002 TRF support");
        assert!(trf_sup.passes_margin_gate);
        assert_eq!(trf_sup.alt_vd, 5);
        assert_eq!(trf_sup.ref_rd, 0);
        assert_eq!(trf_sup.alt_fwd, 2);
        assert_eq!(trf_sup.alt_rev, 3);
        assert!((trf_sup.mean_mapq - 70.0).abs() < 1e-9);
        assert!((trf_sup.median_alt_margin - 24.0).abs() < 1e-9);
    }

    /// Real-data provenance:
    /// Verbatim `HG002.GRCh38.2x250.bam` false-positive `<DUP>` read tuples (`hg002_dup_fp_sr1`
    /// at `chr21:13014514-13016071` and `hg002_dup_fp_sr0` at `chr21:13034958-13037989`) from
    /// `m0_sink_dup.json` + `GRCh38.d1.vd1.fa` `BP2 -> BP1` tandem duplication junction slices.
    #[test]
    fn hg002_dup_fp_reads_cleanly_rejected_with_zero_alt_support() {
        // 1. `hg002_dup_fp_sr1`: `chr21:13014514-13016071` (`SPLITREAD=1, SPANPAIR=10` FP)
        const DUP_SR1_REF_BP1: &[u8] = b"CCAACACGGTGAAACCCCATCTCTACTAAAAATACAAAAAGTTAGCCGAGCATGGTGGCACACACCTGTAATCTCAGCTACTCAGGAGGCTGAGGCAAGAAAATCCCTTGATCTGGGGAGGTGGAAATTGCATGAGCTGAGATTGCACCACTGCACTCCAGCCTGGGTGACAGAGTTAGACTCCATCTCAAAAAAAAAAAAAAAGAATTTTGAAGCTTCTTAATTCCATTTATTTAAGACATTATTCTCATTGGGATTACGGGGGAATCCCTGAATTTTGGTAAAAACAAATCCAAGTCACAAAATCAGAAAAAAAAAGGGAAGATATAGGATGATGCGTTTCATTCTTCATATGAATATGCATTTTACAAATATATAACTAAGACCAATTTTGGATTTAT";
        const DUP_SR1_BP2_LEFT: &[u8] = b"TTCTACACCTGGGGCTGCCTTGCCCCCTCTTGCTAACTGCCTGGTGGTAACTTGGCACTCCACTTAGTTACTACTTAACGTTACAGCTCACCCTTTTTTACATCATATTTATGAAGCATTAAATATTCTAAAAGTGGCCGGGTGCAGTGATTCATGCCTGTAATCTCAGCACTTTGGGAGGCCAAAGCGGGCGGATCATG";
        const DUP_SR1_READS: [RawTuple; 10] = [
            RawTuple { flag: 83, mapq: 59, seq: b"GGTGACTGGGGTTCGGACGGGGGCTCTTCCGATCTTGGGGAGGTGGAAATTGCATGAGCTGGGATTGCACCACTGCACTCCAGCCTGGGTGACAGAGTTAGACTCCATCTCAAAAAAAAAAAAAAAAGAATTTTGAAGCTTCTTAATTCCATTTATTTAAGACATTATTCTCATTGGGATTACGGGGGAATCCCTGAATTTTGGTAAAAACAAATCCAAGTCACAAAATCAGAAAAAAAAAGGGAAGATA", qual: b"-8-865-@5+=675,--,,-5-8-->EB-8--B55GEGHG-EHCIIHEF8-..A8..@;.9.EGHHFAA.FEB;....EHBCB.F@ABA.A=.D.?HH@HEHE?D/=0/=?GIIIIIIHIIIIIIIIIIIHIIHHHIIHIIIIIIIHGFFHIIIIIHIHFHFIHIIIIHHEHHHIIIIIHIIHIIIIIIHEIHHGIIIIHHHHIIIIIIIIIIIIGIGIHIIIIIIIHHIHHDCHGIIIHHIIHHDDDDD" },
            RawTuple { flag: 163, mapq: 48, seq: b"TGGGGAGGTGGAAATTGCATGAGCTGAGATTGCACCACTGCACTCCAGCCTGGGTGACAGAGTTAGACTCCATCTCAAAAAAAAAAAAAAAAGAATTTTGAAGCTTCTTAATTCCATTTATTTAAAAAATAATTCACATTGGGATTACGGGGGAAACCCTGAATTTTGGTAAAAACAAATCCAAGTCAAAAAATCAGAAAAAAAAAGGAAAGAAAAGATCGGAAAAGCGACGGGAAGGGAAAGAGTGA", qual: b"DDDDAICHEEGHIIHC?EHHHIIIIIIIIIIHHFHIIEG??CGHC@C@FCHHGHH=FHH?HHHHEE@EHHEHIIIIIGEHGIIHIIHIIDHD0EH?<D11<<<?1<111<C<0<0<000D<00<F0D0<//</<///</<</</</</</<-:-7....7.9;....86886.B68AAH...8...8B.8857-8@-FH?CEHIID---6@-@--@-56---5-+---+6;+++-+-6-644-6@66-" },
            RawTuple { flag: 83, mapq: 70, seq: b"TGCACCACTGCACTCCAGCCTGGGTGACAGAGTTAGACTCCATCTCAAAAAAAAAAAAAAAAGAATTTTGAAGCTTCTTAATTCCATTTATTTAAGACATTATTCTCATTGGGATTACGGGGGAATCCCTGAATTTTGGTAAAAACAAATCCAAGTCACAAAATCAGAAAAAAAAAGGGAAGATATAGGATGATGCGTTTCATTCTT", qual: b"EHHG?HFFEB;.9.EHHGAHHHEH?HFIHEHHHGB?BBAF/://GDIIIIIIIIIIIIIIIHHHIHHIHHHHFIIIIIIIIHIHIIHIIIIIIIIHHEIIIIIIHGIIGIGIIIIIIIIIIIHIHHIIHIIHIIIIHIIIIIIIHGIIIHHIIHIHHHHGIHHFIIIIIIIIIIIIIIIIIIIIHHIIIIIIIIIIIIIIHIDDDDD" },
            RawTuple { flag: 163, mapq: 70, seq: b"TGCACCACTGCACTCCAGCCTGGGTGACAGAGTTAGACTCCATCTCAAAAAAAAAAAAAAAAGAATTTTGAAGCTTCTTAATTCCATTTATTTAAGACATTATTCACATTGGAAAAAAGGGGAAATCACTGAATTTTGGTAAAAAAAAATCCAAGTCACAAAATCAGAAAAAAAAAGGGAAGATATAGGAGAGGTGGTTGTATTCTTTGTACGAAAAAGAGCAAGGAAGGGAAAGAGTGTAAATCTAGGG", qual: b"DDDDDIIE<CFHFFHIIGHHEHGIHHHHHEHFHHG@E1FF?EHGHGFHCHEHHHHDHIHHHH01<CGHEC=1C@HH?GEF1<<@<<@FG1<<1CG1F1<11<11111<11111<11</<00//<@0<0<0/<00//////<DC@H-E--...88:F8..;@.8.9...88B8-5,--B---5--8------------88-8--------6----8-+--4--------4--6@5---------6----66" },
            RawTuple { flag: 83, mapq: 70, seq: b"CTCTTCCGATCTGAATTTTGAAGCTTCTTAATTCCATTTATTTAAGACATTATTCTCATTGGGATTACGGGGGAATCCCTGAATTTTGGTAAAAACAAATCCAAGTCACAAAATCAGAAAAAAAAAGGGAAGATATAGGATGATGCGTTTCATTCTTCATATGAATATGCATTTTACAAATATATAACTAAGACCAATTTTGGATTTATTTCCAGGCTTGGAGATAACTTATGGAAACTTTTAACATTAA", qual: b"?IIIHGHEHHIIEGHHFHIHHEEIHHFEGHFGECGHHFHH?HGHIIHIHIIIHIIGIIIGIIHEEDIIIIHEHHHHHCIIGIIIHHIIHIIIIIIIIIIIIIGHHHCGIIIIIIGIIIIIHIIHHHEHIIIIIIHHHGHHIIIIIHHHDIIIIIIIIIIIHHIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIHIIIIIIIIIIHIIIIIIIHIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIHHHDDDDD" },
            RawTuple { flag: 163, mapq: 70, seq: b"GAATTTTGAAGCTTCTTAATTCCATTTATTTAAGACATTATTCTCATTGGGATTACGGGGGAATCCCTGAATTTTGGTAAAAACAAATCCAAGTCACAAAATCAGAAAAAAAAAGGGAAGATATAGGATGATGCGTTTCATTCTTCATATGAATATGCATTTTACAAATATATAACTAAGACCAATTTTGGATTTATTTCCAGGCTTGGAGATAACTTATGGAAACTTTTAACATTAAAGATCGGAAGAG", qual: b"DDDDDIIIIIIIIIIIIIIIIIIIIIHIIIIIIIIIIIIIIIIIGIIIIIHGHIIIIIIIIIIIIHIIIIIIIIIIGIIIIIIHHHHIIGHIHIHIIIHIIFHGIIHHHHHHIIIHHIIIIGIHHHHIIHHIHIIHIIIIIHHIIIIIIGHIHIIGIIHIIIIIIGHHHIIIIIICHHIIIHIIGH?EGGHIGIIIGHHHHIHHGHHHIGFFHFC.AAGHHHGH-FH??FF?@AHEHII?66-A@C@CH-" },
            RawTuple { flag: 83, mapq: 70, seq: b"CAGACGTGTGCTCTTCCGATCTCAGACAAATAAGGTTCTATGTATTAAGGTCAATAATAGAATTTTGCTGAAGACAAAATATTATCGCAGACACAAAAAAATTAGCCAGACATGGTGGCAGGTGCCTGTAATCCAAGCTACTCAGGAGGCTAAGGAAGGAGAATAGCTTGAACCCAGGAGGCAGAGGTTGCAGTGAGCCAAGATCACATCACTGCACTCATCTTGGGCAACAGAGTGAGACTTCATCTCA", qual: b"6IIHGIIIIHFHHHHCHGIIHHHHHHHEIIHIIHHHHEIHGHIHHHIIIIIIIHIIIIHHHHEIIIIIHIIIIIHIIIHIIIIHHGIGIIIIIIIHIIIIH@IHHHHHHHHIIIIIIIIIIIIIIIHIIIIIIIIIIHIIIIHIIIIHGIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIHIIIIIIIIIIIIIIIIIIIIIHGDDDDD" },
            RawTuple { flag: 163, mapq: 70, seq: b"CAGACAAATAAGGTTCTATGTATTAAGGTCAATAATAGAATTTTGCTGAAGACAAAATATTATCGCAGACACAAAAAAATTAGCCAGACATGGTGGCAGGTGCCTGTAATCCAAGCTACTCAGGAGGCTAAGGAAGGAGAATAGCTTGAACCCAGGAGGCAGAGGTTGCAGTGAGCCAAGATCACATCACTGCACTCATCTTGGGCAACAGAGTGAGACTTCATCTCAAGATCGGAAGAGCGTCGTGTAG", qual: b"DDDDDIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIGIIIIIIIIIGIIIIIIIIIIIIIIIIIIIIIIHIIIIIIIIIIHGIGIGHICHIIIIIIIIIIIIIIIIIIIIIGIIHDFFHIHIIIIIHHHIIIHIIHIIIIGIIIIIIIIHHHHIIIGHHHHIIIGIIIIHGIGIIHIIHGIIHHIIIHIIIGHCHHIHFHHIGIHIHIIHGIIFHHICEEAH@GC?5FCHHIDHHEE" },
            RawTuple { flag: 163, mapq: 70, seq: b"ATCAATAATCTTCAGCATTAAGACCTCATGATCTCATGTTTTGAGAAGGAGAGTTGAGAAACACCTACTAGTCTTGTGATAGGTTGAGTACTTTAAAGAGTTTTGGGCCAGGTGCGGTGACTCACGCCTGTAATCCCAGAACTTTGGGAGGCTGAGGCACGTGGATCACGAGGTCAGGAGATCGAGTCCATCCTGGCCAACACGGTGAAACTCCATCTCTACTAAAAATACAAAAATTTAGCCGAGCATG", qual: b"DDADDIIHIFHHHIHCHE@CCCGH@HE?F11DEE?CF1<<FF1C1@FC111<0DFC?1<C@<<<<D@1<G?GHEHEHE1FE11DHCHCF?D?GH<GG?GE1<<C</01<DG?<GEH<</D11DGE@11<<<FF<1<<FG1D<1<1<C0FEHH?FGHGE=CCFH@00C00<DEC//CCC/@?/</@HH@<</<<@..FCE.D@G.,EEEH@C....8.6.CAF.88G.8FF.AGFFGE6AHE?-,6+,56-" },
            RawTuple { flag: 147, mapq: 70, seq: b"AATCTTCAGCATTAAGACCTCATGATCTCATGTTTTGAGAAGGAGAGTTGAGAAACACCTACTAGTCTTGTGATAGGTTGAGTACTTTAAAGAGTTTTGGGCCAGGTGCGGTGACTCACGCCTGTAATCCCAGCACTTTGGGAGGCTGAGGCACGTGGATCACGAGGTCAGGAGATCGAGTCCATCCTGGCCAACACGGTGAAACCCCATCTCTACTAAAAATACAAAAAGTTAGCCGAGCATGGTGGC", qual: b"-GFFHHFA@?HFACHGA-6-8---A?CGGEGIGHEFHHHFHCG@?IIFHHIIHHCEDCF@@@?HHGGFIIIHHE@?HIGIHHHHHEG?HHIIIHCIHIIIIIIIIIIIIIIHHHHEHIIHHIIIHIIIHHIHIIHIHIIIIIIIIHGDGIIIIHIIIIIIIIIIIIIIHIIIIIIGIIIIIIIHIHIIIIIIIIIIIIIIIIHHIIIIIIIIIIIIHIIIIIIIIIIIIIIIIIIIIIIIIIIIDDDDD" },
        ];
        let mut dup_sr1_alt = DUP_SR1_BP2_LEFT.to_vec();
        dup_sr1_alt.extend_from_slice(&DUP_SR1_REF_BP1[100..]); // [13015872..=13016071] + [13014514..=13014814]
        let sr1_reads = to_score_reads(&DUP_SR1_READS, true);
        for r in &sr1_reads {
            let s = score_single_read(DUP_SR1_REF_BP1, &dup_sr1_alt, r, &DEFAULT_SV_SCORE_CONFIG)
                .expect("sr1 single read");
            assert!(
                s.alt_score <= s.ref_score,
                "hg002_dup_fp_sr1 read must have Alt <= Ref (got alt={}, ref={})",
                s.alt_score,
                s.ref_score
            );
        }
        let sr1_sup = score_reads_against_haplotypes(
            DUP_SR1_REF_BP1,
            &dup_sr1_alt,
            &sr1_reads,
            &DEFAULT_SV_SCORE_CONFIG,
        )
        .expect("sr1 support");
        assert!(!sr1_sup.passes_margin_gate);
        assert_eq!(sr1_sup.alt_vd, 0);
        assert!(sr1_sup.ref_rd >= 2);
        assert_eq!(sr1_sup.mean_mapq, 0.0);
        assert_eq!(sr1_sup.median_alt_margin, 0.0);

        // 2. `hg002_dup_fp_sr0`: `chr21:13034958-13037989` (`SPLITREAD=0, SPANPAIR=22` FP)
        const DUP_SR0_REF_BP1: &[u8] = b"TTTTTTTTTGAGATGGAGTCTGCTCTGTCGGCCAGGCTGGAGTGCAGTGGCACGATCTCGGCTCACTGCAAGCTCTGCAACCCGGATTCACGACATTCTCACGCCTCAGCCTCCCGAGTAGCTGGGACTACAGGTGCCTGCCACCACGACAGGCTACTTTTGTTTTTGTATTTTTAGTAGAGACGGGGTTTCACCGTGTAGCCAGGATGGTCTCCATCTCCTGACCTTGTGACCTGCCCACCTCGGCCTCCCAAAGTGCTGGGATTACAGGCGTGAGCCACTGCACCCGGCCTGCGTTTGTTAAAAAACAAAGAATCTCACAGCACAAAGAGTGTCACTTAATATATGCAAATTTTAAAACAACAACAACAACAAAGTAGGTGTTCTGGGGATCCTGGGAT";
        const DUP_SR0_BP2_LEFT: &[u8] = b"GGGGCCAGGAGCGGCTCTGTCAAGCAGGCCATGTGGCAGGGAGCCCCCCACGTTCCGCTGTAAGGAGCCCTGCCAGCCCGATAGCGCCTCAGTAGCAGGTGCCACCTGCACGCCGTGCTGGGCGAAGCGCAGCCAGGGCGGTTTCCTGCCTCGCGTGCCTCCCAGGTCTGCTGAGTTGCGCATGCGCTGTTGCCTAACGG";
        const DUP_SR0_READS: [RawTuple; 10] = [
            RawTuple { flag: 83, mapq: 70, seq: b"CAGCCTCCCGAGTAGCTGGGACTACAGGTGCCTGCCACCACGACAGGCTACTTTTGTTTTTGTATTTTTAGTAGAGACGGGGTTTCACCGTGTAGCCAGGATGGTCTCCATCTCCTGACCTTGTGACCTGCCCACCTCGGCCTCCCAAAGTGCTGGGATTACAGGCGTGAGCCACTGCACCCGGCCTGCGTTTGTTAAAAAACAAAGAATCTCACAGCACAAAGAGTGTCACTTAATATAT", qual: b"HGHC>,HHIH@HHEHHHHHGHEIHEIIIGIIIIIHIHHHHCF9EGHHHHHIIHHIHIIIHIIHGIIHIIIIHHHIIIHGIHHIHIIIIIIIIGGGIHIIGIIIIHIIIIIIIIIIIIIGIIIIIIIIIIIIIHIIIIIHEHHIHHIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIHIIIIIIIIIIIIIIIIHHIIIIIIHIIHIIIIIIIIIHIIIIIIIIIIIIIIDDDDD" },
            RawTuple { flag: 163, mapq: 70, seq: b"CAGCCTCCCGAGTAGCTGGAACTACAGGTGCCTGCCACCACGACAGGCTACTTTTGTTTTTGTATTTTTAGTAGAGACGGGGTTTCACCGTGTAGCCAGGATGGTCTCCATCTCCTGACCTTGTGACCTGCCCACCTCGGCTTCCCAAAGTGCTGGGATTACAGGCGTGAGCCACTGCACCCGGCCTGCGTTTGTTAAAAAACAAAGAATCTCACAGCACAAAGAGTGTCACTTAATATAT", qual: b"DDDDDIIIIHIGHHIIIIH?GHHIHIIIIIIIIIIIIIIIIIIIHIIIHIIHIHIIIIIIIIIIIIIHIIIIHIIIIIIEHIHIIHHIIIIIIIEHHH<<<<<<FHHIIHIIIHIHIIIIIHIIIIIIIIHGHIIIIIIIIEEHHHIHC0<<<DGED?HCHIHE?HHHGHFHHIFHHIIHIIHHIGIIIIGHD@F.GF@GHHHHIIIHHHHHF.AGHHII?FH?HHH?@G-@F@-@@GHEG" },
            RawTuple { flag: 83, mapq: 70, seq: b"TCTTCCGATCTTAGTAGAGACGGGGTTTCACCGTGTAGCCAGGATGGTCTCCATCTCCTGACCTTGTGACCTGCCCACCTTGGCCTCCCAAAGTGCTGGGATTACAGGCGTGAGCCACTGCACCCGGCCTGCGTTTGTTAAAAAACAAAGAATCTCACAGCACAAAGAGTGTCACTTAATATATGCAAATTTTAAAACAACAACAACAACAAAGTAGGTGTTCTGGGGATCCTGGGATGGAATGCAGAAT", qual: b"-C8-@5?EG86HCHHHGB-8GH@A@A6.-EDEF.CHGHHHHHEHEIHHHGIIH@HGEGHEHEFCEHEHG<IHHHGFFCGIHH=DE@/HEFHHF0G0HHGCHHHIIIIIIHFGIIIIHIHIHHHHE=HCHHGEEGHG@<<DHHHHHHFC<?HHHHHHHHCGIHHHFGHHHEHFIHFIIIHHHEHFEFHFHHEHCHIHHHEHE@ECEGGCGHEEIHHFEHE@HEEGIIHCHG?GC@?IHHCHHGHIH@@CDD" },
            RawTuple { flag: 163, mapq: 70, seq: b"TAGTAGAGACGGGGTTTCACCGTGTAGCCAGGATGGTCTCCATCTCCTGACCTTGTGACCTGCCCACCTTGGCCTCCCAAAGTGCTGGGATTACAGGCGTGAGCCACTGCACCCGGCCTGCGTTTGTTAAAAAACAAAGAATCTCACAGCACAAAGAGTGTCACTTAATATATGCAAATTATAAAACAACAACAACAACAAAGTAGGTGTTCTGGGGATCCTGGGATGGAATGCAGAATAGATCGGAAGA", qual: b"DDDDDIHHEHFDHHHGIIHHHIHHHHHIIHIIIEEHEHIHHHHHIHIIFHHHHEFHHGHIFFIHHHGIIFEEH?CGEEHHGHFEHHHGIIFEHEH?HIIIHG0GHHIIHIIHHHHDHIDHHC<EHH1FHHHE@EHIEHGGHCCCFCHHHGIE?H/@FFHCFECHHIIIIEGHHG?@FCDF.DEFHIEHHHI..8FEHEFEH..A.AFE@BEHHIH.<--8@...8F8B@6AFHC?GC@@8---@?@=456" },
            RawTuple { flag: 83, mapq: 60, seq: b"ACATAAGCATCTTAGAAAATGGATGGGCCTTCTGTGGTGGCTCACACCTGTAATCCCAGCACTTTGGGAGGCCAAGGTGGGCGGATCACCTGAGGCTGGGAGTTTGAGACCAGCCTGGCCAAAATGGTGAAACCCCATCTCTACTAAAAAGACAAAAATTAGCTGGGCATGATGGCGGGTGCCTGTAATCCCAGCTACTCAG", qual: b"HHEG?HECC?IIHHHHF/HFIIIHHHEGEGIHGHGIIIIIHGEFHHHEHHCGCHGCGIHIHHGIHHG?HHF@EHHGIIIHIHHIIIIHIIIHHHGEHEHCCIIIGIIHIIIIHHHHGHE<HIHHHIHIIIHHFEG1IHIIIIIHHFHIIIIIHHHHHIIIIIIIHIIIIIHIHIHIHHHFEHIIIIIIIIIIHGHGD@@AAD" },
            RawTuple { flag: 163, mapq: 60, seq: b"ACATAAGCATCTTAGAAAATGGATGGGCCTTCTGTGGTGGCTCACACCTGTAATCCCAGCACTTTGGGAGGCCAAGGTGGGCGGATCACCTGAGGCTGGGAGTTTGAGACCAGCCTGGCCAAAATGGTGAAACCCCATCTCTACTAAAAAGACAAAAATTAGCTGGGCATGATGGCGGGTGCCTGTAATCCCAGCTACTCAG", qual: b"@DDDDHHIIIHHHHIIIIIIIIIIIIIIHIIIIIHHHIIHIIIIIIHIIIIIIHIIIIIGIIFGHHIIIHIIIIIIHHIIIHHIIIHGIHIIHIGIIIIHGCDHHHGHHIIGIGIIIIIHIIGHHIIIIIIHIIIIHIIIIIIGIIIEHHIIHHHIHIIIIIHIHIIEHIHGHIIEDHHHHGFFHHIIIH?AFHHHIIHCCH" },
            RawTuple { flag: 83, mapq: 70, seq: b"CTGTGGTGGCTCACACCTGTAATCCCAGCACTTTGGGAGGCCAAGGTGGGCGGATCACCTGAGGCTGGGAGTTTGAGACCAGCCTGGCCAAAATGGTGAAACCCCATCTCTACTAAAAAGACAAAAATTAGCTGGGCATGATGGCGGGTGCCTGTAATCCCAGCTACTCAGGAGGCTGAGGCAGGAAAATCGCTTGAACCTGGGAAGTAGAGGTTGCAGTGAGCCGAGAT", qual: b"HHG6@HHHHEHGGEF?FIHHHE?IHIIIHHHFIHIHIHHHFEHHIIHHGIHHIHFGHHIIIIIIIHHEFHHHGIIHHHFIIGIIIIIHEIHHIHHHEIHCHGGHIIIIIIIIIIIHIIIIIIIIIIIIHIIIHIIIHIIIIHIIHGIIIHHIIIGIHIGHIHIIIIIIIHHHHGIHIIHIIIIIIIHIGIHIIGIIIHIIHIIIIIIHIHIIIIIIIIIIIIIHIDDDDD" },
            RawTuple { flag: 163, mapq: 70, seq: b"CTGTGGTGGCTCACACCTGTAATCCCAGCACTTTGGGAGGCCAAGGTGGGCGGATCACCTGAGGCTGGGAGTTTGAGACCAGCCTGGCCAAAATGGTGAAACCCCATCTCTACTAAAAAGACAAAAATTAGCTGGGCATGATGGCGGGTGCCTGTAATCCCAGCTACTCAGGAGGCTGAGGCAGGAAAATCGCTTGAACCTGGGAAGTAGAGGTTGCAGTGAGCCGAGAT", qual: b"DCDDDIIHHIIIHIIIIIIIIIIIHIIIHIIGHIGIHIIHIIIIIIHIIIHIICHIIIIIIIHHIIIIHIIIIIIIIHIIIIIIIIIHIIHHIIIIIIGIHHHHIIHHHHGHIIIIIIIIHIHHIGHHGIII?HHHHGIIHHGHIIHIHHIIHHHHGHIHIIIIHIHHHIHHEGGFAHHHH@BEH=EE?FHCCEHHEHG?@CHIGCH@?GHHHHHHHH@6@F-@@DHI+@" },
            RawTuple { flag: 99, mapq: 70, seq: b"AAAAACTGTGATACGTCATATAAGGGAATATTACTTCCTAAAAAAGTAAATGATCTGGCAAAAGATTCAGTGAGGAGGTTTAATAGGTGAAGCACGTGGGCATTATTTGGACCAGTCAAAGTATTCTGCATGTTACCACAACTGTGGAATCACGATAGTATGCGTTTCCTTTTTTTTTTTTTTTTTTTGGATGGAGTCTGCTTTGTCGGCCAGGCTGGGGTGCAGGGGCCCGGTCTCGGCTCACTTGCA", qual: b"DDDDDIIIIIIIIIICHHHIIHIHIIIIIIIIIIIIIIIIIIHIIIIHHIIIIIIIIIIIIIIIHHIIIIIIIIIHHIGHHHIIIIIIIIIIIIIIIIIIICHHHIIIIIIIGIHIIIIIIIIIIHIIIIIIIIIIHIIIIIIIIIHIIHHIIIGHIIIHHHHIHHIIIIIIIIIIIIIIIIIIIII---.9.6..6-----------7=G,5E?-B@-7,6--B-,55,55,,,--85@55-8----6" },
            RawTuple { flag: 99, mapq: 70, seq: b"TGTGATACGTCATATAAGGGAATATTACTTCCTAAAAAAGTAAATGATCTGGCAAAAGATTCAGTGAGGAGGTTTAATAGGTGAAGCACGTGGGCATTATTTGGACCAGTCAAAGTATTCTGCATGTTACCACAACTGTGGAATCACGATAGTATGCGTTTCCTTTTTTTTTTTTTTTTTTTTTGAGATGGTGTTTGCTCTTTCGGCCAGGCTGGAGGGCGGTGGCACGATGTTGTCCCACTGCAACCTC", qual: b"DDDDDHHIIHIIIIIIIHHIIIIIIIIIIIIIIIIIIHIIIIIIIIIIIIIIIIIIHIIIIIHHHHIIIGHICEHHHHIIIIIIIIIIIHIIHHHIIGIIICFHIIHIIIHIHHIIIHGIHIIIGIIIFHHHIGHGHGHIIIIIHHIIHHIHIHHIIHHHDHIIIGIIIIIHHIIIIIHIHHD?-.....8..;.7..9.....8-?5,5---8A-8-7B,67,-B------8-------88-----888" },
        ];
        let mut dup_sr0_alt = DUP_SR0_BP2_LEFT.to_vec();
        dup_sr0_alt.extend_from_slice(&DUP_SR0_REF_BP1[100..]);
        let sr0_reads = to_score_reads(&DUP_SR0_READS, true);
        let sr0_sup = score_reads_against_haplotypes(
            DUP_SR0_REF_BP1,
            &dup_sr0_alt,
            &sr0_reads,
            &DEFAULT_SV_SCORE_CONFIG,
        )
        .expect("sr0 support");
        assert!(!sr0_sup.passes_margin_gate);
        assert_eq!(sr0_sup.alt_vd, 0);
        assert!(sr0_sup.ref_rd >= 2);
    }

    /// Real-data provenance:
    /// - Cis-phased germline SNVs on `HG002` `chr21:13034964` (`D00360:95:H2YWMBCXX:2:2211:17817:6619`,
    ///   `MD=19G121C99`, `G>A` at `13034983` + `C>T` at `13035105`, `m0_sink_dup.json`);
    /// - `HG002` `chr21:16828384` `TCTTTTA -> CTTTTAC` equal-length Complex haplotype (`8` verbatim
    ///   reads from `hg002_mnv_complex_true_fp`, `m0_sink_dup.json`).
    ///
    /// Verifies `sv_score` NEVER suppresses valid cis-phased MNVs / Complex haplotypes.
    #[test]
    fn cis_phased_mnvs_and_equal_len_complex_haplotypes_are_preserved() {
        // 1. Real cis-phased 2-SNV haplotype in HG002 (`chr21:13034983 G>A` + `chr21:13035105 C>T`)
        const CHR21_REF: &[u8] = b"TTTTTTTTTGAGATGGAGTCTGCTCTGTCGGCCAGGCTGGAGTGCAGTGGCACGATCTCGGCTCACTGCAAGCTCTGCAACCCGGATTCACGACATTCTCACGCCTCAGCCTCCCGAGTAGCTGGGACTACAGGTGCCTGCCACCACGACAGGCTACTTTTGTTTTTGTATTTTTAGTAGAGACGGGGTTTCACCGTGTAGCCAGGATGGTCTCCATCTCCTGACCTTGTGACCTGCCCACCTCGGCCTCCCAAAGTGCTGGGATTACAGGCGTGAGCCACTGCACCCGGCCTGCGTTTGTTAAAAAACAAAGAATCTCACAGCACAAAGAGTGTCACTTAATATATGCAAATTTTAAAACAACAACAACAACAAAGTAGGTGTTCTGGGGATCCTGGGAT";
        let mut phased_mnv_alt = CHR21_REF.to_vec();
        phased_mnv_alt[13_034_983 - 13_034_858] = b'A'; // G -> A
        phased_mnv_alt[13_035_105 - 13_034_858] = b'T'; // C -> T

        // Heterozygous pair from `m0_sink_dup.json`: haplotype-1 (`NM=0` WT) + haplotype-2 (`MD=19G121C99` cis-phased 2-SNV, x2 mates)
        let wt_read = ScoreRead {
            seq: b"CAGCCTCCCGAGTAGCTGGGACTACAGGTGCCTGCCACCACGACAGGCTACTTTTGTTTTTGTATTTTTAGTAGAGACGGGGTTTCACCGTGTAGCCAGGATGGTCTCCATCTCCTGACCTTGTGACCTGCCCACCTCGGCCTCCCAAAGTGCTGGGATTACAGGCGTGAGCCACTGCACCCGGCCTGCGTTTGTTAAAAAACAAAGAATCTCACAGCACAAAGAGTGTCACTTAATATAT",
            qual: QualSlice::Phred33(b"HGHC>,HHIH@HHEHHHHHGHEIHEIIIGIIIIIHIHHHHCF9EGHHHHHIIHHIHIIIHIIHGIIHIIIIHHHIIIHGIHHIHIIIIIIIIGGGIHIIGIIIIHIIIIIIIIIIIIIGIIIIIIIIIIIIIHIIIIIHEHHIHHIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIHIIIIIIIIIIIIIIIIHHIIIIIIHIIHIIIIIIIIIHIIIIIIIIIIIIIIDDDDD"),
            is_tumor: true,
            is_rev: true,
            mapq: 70,
        };
        let phased_alt_read = ScoreRead {
            seq: b"CAGCCTCCCGAGTAGCTGGAACTACAGGTGCCTGCCACCACGACAGGCTACTTTTGTTTTTGTATTTTTAGTAGAGACGGGGTTTCACCGTGTAGCCAGGATGGTCTCCATCTCCTGACCTTGTGACCTGCCCACCTCGGCTTCCCAAAGTGCTGGGATTACAGGCGTGAGCCACTGCACCCGGCCTGCGTTTGTTAAAAAACAAAGAATCTCACAGCACAAAGAGTGTCACTTAATATAT",
            qual: QualSlice::Phred33(b"DDDDDIIIIHIGHHIIIIH?GHHIHIIIIIIIIIIIIIIIIIIIHIIIHIIHIHIIIIIIIIIIIIIHIIIIHIIIIIIEHIHIIHHIIIIIIIEHHH<<<<<<FHHIIHIIIHIHIIIIIHIIIIIIIIHGHIIIIIIIIEEHHHIHC0<<<DGED?HCHIHE?HHHGHFHHIFHHIIHIIHHIGIIIIGHD@F.GF@GHHHHIIIHHHHHF.AGHHII?FH?HHH?@G-@F@-@@GHEG"),
            is_tumor: true,
            is_rev: false,
            mapq: 70,
        };
        let mnv_sup = score_reads_against_haplotypes(
            CHR21_REF,
            &phased_mnv_alt,
            &[wt_read, phased_alt_read, phased_alt_read],
            &DEFAULT_SV_SCORE_CONFIG,
        )
        .expect("cis-phased MNV");
        assert!(mnv_sup.passes_margin_gate, "cis-phased 2-SNV MNV must pass");
        assert_eq!(mnv_sup.alt_vd, 2);
        assert_eq!(mnv_sup.ref_rd, 1);
        assert!((mnv_sup.median_alt_margin - 12.0).abs() < 1e-9);

        // 2. Equal-length Complex `TCTTTTA -> CTTTTAC` (`chr21:16828384`, `8` verbatim HG002 reads)
        const COMPLEX_REF: &[u8] = b"ATATCCATGCTTTTCCTTCCTGCTGGCCCTCAGTCTGGTCTTCTGTGTTTTCTTTTACTCCAAACAACATCACCACGTATATGCCGATGAAAAACCCATAT";
        const COMPLEX_READS: [RawTuple; 8] = [
            RawTuple { flag: 147, mapq: 70, seq: b"GATAGCACACAAACTTCTGGTCAATTTTATCTCCTAAAAATATCTCTTTGTCCATTCTTTTCTTATGCCCTTTAATCCATACTCAAAGTTTTCATTACCACCTGTACATAGAAGACTCTCAACTTTTATTCCTAGCTCAAGATCCACATATACGATGGTGTCTTCAACATCTCCACTTAGGTAGCTCAATGTAGCAAGATTTTATATCCATGCTTTTCCTTCCTGCTGGCCCTCAGTCTGGTCTTCTGTG", qual: b"6HECHHHA8-AGHGEIHEFCHHHHHHEHHHGIFHG?HGEHCIIIHHFHHIHIHHHGG?IHGHHHHIIIIIIIIIHHGIIIHIHGHHFFHFHHHH?IIIIHIIIIIIIIIIIHHHHHFHHHIHIIHFGHIGIIHGIIHHIIIFIIIIHHDIIHIHIIIIIIIHGCIIIIIIIIIHFHIGHHHHIIIIIHHIIHIIIIIHIGIIIIIIIHHIIIIIIIIIIIHIIIIIIIIIIIIIIIHIHIIIIIIDDDDD" },
            RawTuple { flag: 163, mapq: 70, seq: b"ATAGCACAAAAACTTCTGGTCAATTTTATCTCCTAAAAATATCTCTTTGTCCATTCTTTTCTTATGCCCTTTAATCCATACTCAAAGTTTTCATTACCACCTGTACATAGAAGACTCTCAACTTTTATTCCTAGCTCAAGATCCACATATACGATGGTGTCTTCAACATCTCCACTTAGGTAGCTCAATGTAGCAAGATTTTATATCCATGCTTTTCCTTCCTGCTGGCCCTCCGTCTGGTCTTCTGTGT", qual: b"DDDDDIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIHHIIIIIIIIHHIHHHIIIIGIIIIHIIIIIIIIIHEHHGHIHIIIHHIIGIIIIIGIIIIIIIIIIFHHHFHHHIIHIIHHHHIIIHHHHIIIIIHIHHIIIIHIIHIIFHHHEHCGGF0FFHIIGEHHHIIIGH/DHHHHCEGEHFEHFHEHEGHIIHIEHH@-@DEHF-8D7-7CAADF-7-7-8" },
            RawTuple { flag: 163, mapq: 70, seq: b"ACTTCTGGTCAATTTTATCTCCTAAAAATATCTCTTTGTCCATTCTTTTCTTATGCCCTTTAATCCATACTCAAAGTTTTCATTACCGCCTGTACATAGAAGACTCTCAACTTTTATTCCTAGCTCAAGATCCACATATACGATGGTGTCTTCAACATCTCCACTTAGGTAGCTCAATGTAGCAAGATTTTATATCCATGCTTTTCCTTCCTGCTGGCCCTCAGTCTGGTCTTCTGTGTTTCTTTTACCT", qual: b"DDDDDHIIIIIIIIIIHIHHIIIGIHIIIIIIIIIIIIIIIIIIIIIIIIIIGIIIFHIIIGIIIIIIIHIHIIIIHIIIIIIIHIHHDHHIIIIIIGHHHFHFHHHHIHHIHIIHIIIGHIIGHIGIEFIIIHIIIIIIHIIIIFHHIIIIIHIIGIIIIIGHIIIH?HHHHHHFHEEGHHFHHIIHIHHHIIIHHIHHHIIGIIGHE@CGCHEH?EH?HHEEHHII?HFHCEHHIEGH-8F8EG-.--" },
            RawTuple { flag: 83, mapq: 70, seq: b"TCTGGTCAATTTTATCTCCTAAAAATATCTCTTTGTCCATTCTTTTCTTATGCCCTTTAATCCATACTCAAAGTTTTCATTACCACCTGTACATAGAAGACTCTCAACTTTTATTCCTAGCTCAAGATCCACATATACGATGGTGTCTTCAACATCTCCACTTAGGTAGCTCAATGTAGCAAGATTTTATATCCATGCTTTTCCTTCCTGCTGGCCCTCAGTCTGGTCTTCTGTGTTTCTTTTACCTCC", qual: b"5.F?HEGHIHEIHH???@?CHFHHFHIIHHHHEHG?HECIIIIGIGIHHFEIHIIIIIHHHHEEIHHHHHHHFIIHIHHHHHHFDHHGIIIIIHIIIIIIIIIIIIIIIGIIIIHIIIIHIIIIIIHHIHFIIIHIIIIHIIIIIIHEHIIIIHHHGIIIIIHIIHIIIIIIHIIIIIHIIIIIIIIIIIHIIIIIIIIIIIIHIIIIIIIIIIIIIIHIHIIIIHIIIIIIIHIIIIIIIHGHDDDDD" },
            RawTuple { flag: 83, mapq: 70, seq: b"GGTCAATTTTATCTCCTAAAAATATCTCTTTGTCCATTCTTTTCTTATGCCCTTTAATCCATACTCAAAGTTTTCATTACCACCTGTACATAGAAGACTCTCAACTTTTATTCCTAGCTCAAGATCCACATATACGATGGTGTCTTCAACATCTCCACTTAGGTAGCTCAATGTAGCAAGATTTTATATCCATGCTTTTCCTTCCTGCTGGCCCTCAGTCTGGTCTTCTGTGTTTCTTTTACCTCCAAAC", qual: b"AHHIHHIHHIHHIIHIIIHHHHGHIIIHHEIIIHIIHHIIIHEIHCHHHHIGIIIIIIIIIIHIIIHHGIIIIIIIHGIIIHIIIIIIIIIIHHIIIIIIIIIIIIIIIHHIIIIIIIIIIIIIIIIIHIIIHIIIIIIIIHIIIIIHGIIIIIIIIIIIIHIIIIIIIIIIIIIHIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIHIIIIIIIIIHIIGIIIIHHIIHHDDDDD" },
            RawTuple { flag: 99, mapq: 70, seq: b"GTCAATTTTATCTCCTAAAAATATCTCTTTGTCCATTCTTTTCTTATGCCCTTTAATCCATACTCAAAGTTTTCATTACCACCTGTACATAGAAGACTCTCAACTTTTATTCCTAGCTCAAGATCCACATATACGATGGTGTCTTCAACATCTCCACTTAGGTAGCTCAATGTAGCAAGATTTTATATCCATGCTTTTCCTTCCTGCTGGCCCTCAGTCTGGTCTTCTGTGTTTCTTTTACCTCCAAAC", qual: b"DDDDDIIHIHIIIIGIIHHHIIIIIIIIIIGIIHIIIIIIIIIIIIIIIIIIIIHHHIIIIIIIIIIHIIHIHHHHGHHHHIIIGIIIIIIIGHIIHIIIIDEHHIIIIIIGIIHGHIIIGHGHHHIIIHIHGIHIIHHGHIHIIGHIIIIHIGIIGIIGHHIIHHIIHEFHHEHHHIIHHIIIIHHIIIIIIHHHIHFHHHHCC0DGGC=CCHHF?CHEHFCHH@CHHHHHIG<CFHC@G@GHI?@FE" },
            RawTuple { flag: 99, mapq: 70, seq: b"ATTTTATCTCCTAAAAATATCTCTTTGTCCATTCTTTTCTTATGCCCTTTAATCCATACTCAAAGTTTTCATTACCACCTGTACATAGAAGACTCTCAACTTTTATTCCTAGCTCAAGATCCACATATACGATGGTGTCTTCAACATCTCCACTTAGGTAGCTCAATGTAGCAAGATTTTATATCCATGCTTTTCCTTCCTGCTGGCCCTCAGTCTGGTCTTCTGTGTTTCTTTTACCTCCACACAACAT", qual: b"DCDDDHIIIIIIIIIHIIHHIIIIIIIIIIGIIIIIIIIIIIIIIIIIIIHHIIIIIIIGIIIIHHIIIIIIHIIHIIIIIIIIIIICGHGHIIGIIIIFIGHIHIIIIIHGHIIIIHIIHHIIIIIIHG?GHCHHCGHIIIIHIHHHFHGHHHHICHIHHHHHHHHHHIHGFDFHGHIIHFFHHHH?1DCHHHHGHIHHH0@@@CHHIFHH//<D?@CFHEGH///DDFHHCCH?CCCGHE..DE-CG." },
            RawTuple { flag: 99, mapq: 70, seq: b"ATTTTATCTCCTAAAAATATCTCTTTGTCCATTCTTTTCTTATGCCCTTTAATCCATACTCAAAGTTTTCATTACCACCTGTACATAGAAGACTCTCAACTTTTATTCCTAGCTCAAGATCCACATATACGATGGTGTCTTCAACATCTCCACTTAGGTAGCTCAATGTAGCAAGATTTTATATCCATGCTTTTCCTTCCTGCTGGCCCTCAGTCTGGTCTTCTGTGTTTCTTTTACCTCCAAACCACAT", qual: b"DDDDDIGIIIHGHHIIIIIIIHFHIECGHHHIIIIIIHIIIHIIIIIIIEHHHHFIHGIGCHHHHCHHHIIIHIIHGIHIIIIIEHGCHHHHHCHHEHHFHHHIGIIIHHHEHIIIHIIHEHHIIGHIIIGEHHHHIHHEHIIIIIEHGIHHHHHHH?HFF?1FHHEGHEHIHIFHHFHIIIHHIIIIHGGHHIFHIHHII<GEEHHIICCEHCEGEH/</CGGHI/<F?8</CFFH/D7DHC.7-7C.." },
        ];
        let (comp_ref, comp_alt) = build_haplotype_pair(
            COMPLEX_REF,
            Pos1(16_828_334),
            Pos1(16_828_384),
            b"TCTTTTA",
            b"CTTTTAC",
            300,
        )
        .expect("complex haplotypes");
        let comp_sup = score_reads_against_haplotypes(
            &comp_ref,
            &comp_alt,
            &to_score_reads(&COMPLEX_READS, true),
            &DEFAULT_SV_SCORE_CONFIG,
        )
        .expect("complex support");
        assert!(comp_sup.passes_margin_gate);
        assert_eq!(comp_sup.alt_vd, 6);
        assert_eq!(comp_sup.ref_rd, 0);
        assert!((comp_sup.median_alt_margin - 16.0).abs() < 1e-9);
    }

    /// Verifies `QUAL = *` (`QualSlice::Raw(&[])` / `QualSlice::Phred33(&[])`), `Q = 14` (`'/'`)
    /// retention at `DEFAULT_MIN_BASE_Q = 10`, `Q = 2` (`'#'`) masking, truncated non-empty
    /// `QualSlice`, reverse-complement OEA read rescue, and exact equivalence between the
    /// gapless upper-bound fast-path and full 2-piece convex-affine Smith-Waterman DP.
    #[test]
    fn qual_star_q14_q2_truncated_qual_oea_revcomp_and_fastpath_equivalence() {
        // Real `SRR15006504.2540460` (`69 bp` ITD, `40S110M`) containing dense Illumina `Q = 14` (`'/'`)
        // bases across its 40 bp soft-clipped ITD junction!
        const SEQ_69: &[u8] = b"CGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTGGGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTACCATCTGTAGCTGGCTTTCATACCTAAATTGCTTCAGAGATG";
        const QUAL_69_P33: &[u8] = b"</AA//E/EEAEAE/<<///A<EEEAE//EAEAE/AA/A<EEAE/EEEEEEEEEEEEEEEEEEEAEE/EEEEEEEEAEEEEE/EEEEEEEEEEEEEE/E/EEEEEEEEEEEEEEEEE6EEEEE6EEAEEEEEEEEEEAEEEEEEEAAAAA";
        let raw_quals: Vec<u8> = QUAL_69_P33.iter().map(|&b| b - 33).collect();
        assert!(
            raw_quals[..40].iter().filter(|&&q| q == 14).count() >= 12,
            "40S junction clip contains >= 12 binned Q=14 bases"
        );

        let alt_hap = build_flt3_itd_alt_hap(28_034_116, 28_034_182, b"GG");

        // 1. `Phred33`, `Raw`, `QUAL = *` (`Raw(&[])` and `Phred33(&[])`) all retain Q=14 bases
        //    at `DEFAULT_MIN_BASE_Q = 10` and produce the exact same `+80` margin!
        for qs in [
            QualSlice::Phred33(QUAL_69_P33),
            QualSlice::Raw(&raw_quals),
            QualSlice::Raw(&[]),
            QualSlice::Phred33(&[]),
        ] {
            let rd = ScoreRead {
                seq: SEQ_69,
                qual: qs,
                is_tumor: true,
                is_rev: true,
                mapq: 60,
            };
            let s = score_single_read(FLT3_REF_SEQ, &alt_hap, &rd, &DEFAULT_SV_SCORE_CONFIG)
                .expect("Q>=10 score");
            assert_eq!(s.class, ReadSupportClass::Alt);
            assert_eq!(s.alt_margin, 80);
        }

        // 2. Raising `min_base_q = 15` masks every `Q = 14` (`'/'`) base in the 40S junction clip,
        //    dropping `alt_margin` below the unmasked `+80` score!
        let cfg_q15 = SvScoreConfig {
            min_base_q: 15,
            ..DEFAULT_SV_SCORE_CONFIG
        };
        let s_q15 = score_single_read(
            FLT3_REF_SEQ,
            &alt_hap,
            &ScoreRead {
                seq: SEQ_69,
                qual: QualSlice::Phred33(QUAL_69_P33),
                is_tumor: true,
                is_rev: true,
                mapq: 60,
            },
            &cfg_q15,
        )
        .expect("Q>=15 score");
        assert!(
            s_q15.alt_margin < 80,
            "min_base_q=15 drops Q=14 junction bases ({} < 80)",
            s_q15.alt_margin
        );

        // 3. `Q = 2` (`'#'`) on the 40S junction clip neutralizes those 40 bases to `0`, reducing
        //    the read to its 110M common flank (`alt_margin == 0` -> `Ambiguous`).
        let mut q2_clip = QUAL_69_P33.to_vec();
        q2_clip[..40].fill(b'#'); // Phred 2 < 10
        let s_q2 = score_single_read(
            FLT3_REF_SEQ,
            &alt_hap,
            &ScoreRead {
                seq: SEQ_69,
                qual: QualSlice::Phred33(&q2_clip),
                is_tumor: true,
                is_rev: true,
                mapq: 60,
            },
            &DEFAULT_SV_SCORE_CONFIG,
        )
        .expect("Q=2 clip");
        assert_eq!(s_q2.alt_margin, 0);
        assert_eq!(s_q2.class, ReadSupportClass::Ambiguous);

        // 4. Truncated non-empty `QualSlice`:
        //    - `len = 38 < 150` (before the 2 bp `"GG"` spacer): trailing 112 bases masked -> `alt_margin == 0`;
        //    - `len = 40 < 150` (includes `"GG"` spacer, masks 110M right flank): `alt_margin == 4 < 6` -> `Ambiguous`.
        let s_trunc38 = score_single_read(
            FLT3_REF_SEQ,
            &alt_hap,
            &ScoreRead {
                seq: SEQ_69,
                qual: QualSlice::Phred33(&QUAL_69_P33[..38]),
                is_tumor: true,
                is_rev: true,
                mapq: 60,
            },
            &DEFAULT_SV_SCORE_CONFIG,
        )
        .expect("truncated qual 38");
        assert_eq!(s_trunc38.alt_margin, 0);
        assert_eq!(s_trunc38.class, ReadSupportClass::Ambiguous);

        let s_trunc40 = score_single_read(
            FLT3_REF_SEQ,
            &alt_hap,
            &ScoreRead {
                seq: SEQ_69,
                qual: QualSlice::Phred33(&QUAL_69_P33[..40]),
                is_tumor: true,
                is_rev: true,
                mapq: 60,
            },
            &DEFAULT_SV_SCORE_CONFIG,
        )
        .expect("truncated qual 40");
        assert_eq!(s_trunc40.alt_margin, 4);
        assert_eq!(s_trunc40.class, ReadSupportClass::Ambiguous);

        // 5. Unmapped reverse-complemented placed OEA read is rescued cleanly via `reverse_complement`.
        let mut rc_oea_seq = SEQ_69.to_vec();
        reverse_complement(&mut rc_oea_seq);
        let mut rc_oea_qual = QUAL_69_P33.to_vec();
        rc_oea_qual.reverse();
        let s_oea = score_single_read(
            FLT3_REF_SEQ,
            &alt_hap,
            &ScoreRead {
                seq: &rc_oea_seq,
                qual: QualSlice::Phred33(&rc_oea_qual),
                is_tumor: true,
                is_rev: false,
                mapq: 0,
            },
            &DEFAULT_SV_SCORE_CONFIG,
        )
        .expect("revcomp OEA rescue");
        assert_eq!(s_oea.class, ReadSupportClass::Alt);
        assert_eq!(s_oea.alt_margin, 80);

        // 6. Verify `exact_gapless_upper_bound_hit` fast-path equals full `sw_local_2piece_dp`!
        let ref_upper: Vec<u8> = FLT3_REF_SEQ.iter().copied().map(normalize_acgt).collect();
        let alt_upper: Vec<u8> = alt_hap.iter().copied().map(normalize_acgt).collect();
        let mut scratch = SwScratch::with_capacity(SEQ_69.len());
        let cnt = scratch.prepare_active_read(
            SEQ_69,
            QualSlice::Phred33(QUAL_69_P33),
            DEFAULT_MIN_BASE_Q,
        );
        for hap in [&ref_upper, &alt_upper] {
            let fast = score_active_read_against_hap(
                hap,
                &scratch.active_read,
                cnt,
                &DEFAULT_SV_SCORE_CONFIG,
                &mut scratch.prev_h,
                &mut scratch.prev_d1,
                &mut scratch.prev_d2,
                &mut scratch.curr_h,
                &mut scratch.curr_d1,
                &mut scratch.curr_d2,
                true,
            );
            let full_dp = score_active_read_against_hap(
                hap,
                &scratch.active_read,
                cnt,
                &DEFAULT_SV_SCORE_CONFIG,
                &mut scratch.prev_h,
                &mut scratch.prev_d1,
                &mut scratch.prev_d2,
                &mut scratch.curr_h,
                &mut scratch.curr_d1,
                &mut scratch.curr_d2,
                false,
            );
            assert_eq!(fast, full_dp);
        }
    }

    #[test]
    fn validation_empty_caps_odd_median_and_low_mapq_gate_rejection() {
        // Odd count (`3` Alt reads) median + `MAPQ = 0` gate rejection (`Issue #234` defense).
        let alt_hap = build_flt3_itd_alt_hap(28_034_126, 28_034_182, b"");
        let mut_seq = b"ACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGG";
        let mq0_reads = [
            ScoreRead {
                seq: mut_seq,
                qual: QualSlice::Raw(&[]),
                is_tumor: true,
                is_rev: false,
                mapq: 0,
            },
            ScoreRead {
                seq: &mut_seq[3..],
                qual: QualSlice::Raw(&[]),
                is_tumor: true,
                is_rev: true,
                mapq: 0,
            },
            ScoreRead {
                seq: &mut_seq[5..],
                qual: QualSlice::Raw(&[]),
                is_tumor: true,
                is_rev: false,
                mapq: 0,
            },
            // Empty & oversized reads inside batch are safely skipped as Ambiguous without failing batch.
            ScoreRead {
                seq: b"",
                qual: QualSlice::Raw(&[]),
                is_tumor: true,
                is_rev: false,
                mapq: 60,
            },
        ];
        let sup_mq0 = score_reads_against_haplotypes(
            FLT3_REF_SEQ,
            &alt_hap,
            &mq0_reads,
            &DEFAULT_SV_SCORE_CONFIG,
        )
        .expect("mq0 batch");
        assert_eq!(sup_mq0.alt_vd, 3);
        assert_eq!(sup_mq0.mean_mapq, 0.0);
        assert!(
            !sup_mq0.passes_margin_gate,
            "MAPQ=0 must fail min_mean_mapq=10.0 gate"
        );

        // Empty read slice -> default HaplotypeSupport (`passes_margin_gate = false`).
        let empty_sup =
            score_reads_against_haplotypes(FLT3_REF_SEQ, &alt_hap, &[], &DEFAULT_SV_SCORE_CONFIG)
                .expect("empty reads");
        assert_eq!(empty_sup, HaplotypeSupport::default());

        // `build_haplotype_pair` error guards.
        assert!(build_haplotype_pair(FLT3_REF_SEQ, Pos1(0), Pos1(1), b"G", b"A", 50).is_none());
        assert!(build_haplotype_pair(FLT3_REF_SEQ, Pos1(10), Pos1(5), b"G", b"A", 50).is_none());
        assert!(build_haplotype_pair(FLT3_REF_SEQ, Pos1(1), Pos1(1), b"G", b"g", 50).is_none());
        assert!(build_haplotype_pair(FLT3_REF_SEQ, Pos1(1), Pos1(1), b"T", b"A", 50).is_none());

        // `score_single_read` & `score_reads_against_haplotypes` cap and config validation guards.
        let tiny_dp_cap = SvScoreConfig {
            max_dp_cells: 100,
            ..DEFAULT_SV_SCORE_CONFIG
        };
        assert!(score_single_read(FLT3_REF_SEQ, &alt_hap, &mq0_reads[0], &tiny_dp_cap).is_none());
        assert!(score_reads_against_haplotypes(
            b"",
            &alt_hap,
            &mq0_reads,
            &DEFAULT_SV_SCORE_CONFIG
        )
        .is_none());

        for bad_cfg in [
            SvScoreConfig {
                min_score_margin: 0,
                ..DEFAULT_SV_SCORE_CONFIG
            },
            SvScoreConfig {
                match_score: 0,
                ..DEFAULT_SV_SCORE_CONFIG
            },
            SvScoreConfig {
                mismatch_penalty: -1,
                ..DEFAULT_SV_SCORE_CONFIG
            },
            SvScoreConfig {
                min_mean_mapq: f64::NAN,
                ..DEFAULT_SV_SCORE_CONFIG
            },
            SvScoreConfig {
                max_haplotype_len: 0,
                ..DEFAULT_SV_SCORE_CONFIG
            },
        ] {
            assert!(bad_cfg.validate().is_err());
            assert!(
                score_reads_against_haplotypes(FLT3_REF_SEQ, &alt_hap, &mq0_reads, &bad_cfg)
                    .is_none()
            );
        }
    }
}
