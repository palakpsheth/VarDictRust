//! Bounded two-piece convex-affine local contig-to-reference aligner.
//!
//! Aligns assembled local SV contigs against a reference window under a two-piece
//! convex-affine gap penalty `gamma(L) = min(o1 + e1 * L, o2 + e2 * L)` (`ksw2` /
//! `minimap2` formulation, Li 2018), performing exact outer common prefix/suffix
//! trimming, local inversion detection via [`crate::util::reverse_complement`],
//! flanking single-base noise stripping across long exact-match spacers, and
//! `Tan et al. (2015)` parsimonious 5' left-alignment into canonical VCF
//! `(pos, ref_allele, alt_allele)` representation.
//!
//! # Safety & Determinism
//! - Pure safe Rust (`#![forbid(unsafe_code)]` at crate root).
//! - Zero `unwrap` / `expect` / `panic!` / `unreachable!` / unchecked slice indexing.
//! - Zero `HashMap` iteration.
//! - Hard sequence-length and DP-cell caps returning `None` cleanly before allocation.
//!
//! # References
//! - Tan A, Abecasis GR & Kang HM. *Unified representation of genetic variants.*
//!   Bioinformatics 31, 2202–2204 (2015). `doi:10.1093/bioinformatics/btv112`
//! - Li H. *Minimap2: pairwise alignment for nucleotide sequences.*
//!   Bioinformatics 34, 3094–3100 (2018). `doi:10.1093/bioinformatics/bty191`
//! - Marco-Sola S, Moure JC, Moreto M & Espinosa A. *Fast gap-affine pairwise alignment
//!   using the wavefront algorithm (WFA).* Bioinformatics 37, 456–463 (2021).
//!   `doi:10.1093/bioinformatics/btaa777`
//! - Marco-Sola S et al. *Optimal gap-affine alignment in O(s) space (BiWFA).*
//!   Bioinformatics 39, btad074 (2023). `doi:10.1093/bioinformatics/btad074`

use crate::reference::base_2bit;
use crate::types::{Pos1, VardictError};
use crate::util::reverse_complement;
use std::cmp::Reverse;
use std::collections::VecDeque;

/// Minimum permitted DP band half-width (`256 bp`, `PR 2a` specification).
pub const MIN_BAND_WIDTH: usize = 256;

/// Default DP band half-width (`512 bp >= MIN_BAND_WIDTH`).
pub const DEFAULT_BAND_WIDTH: usize = 512;

/// Default maximum input sequence length (`32,768 bp`) accepted by [`align_contig_to_ref`].
pub const DEFAULT_MAX_SEQ_LEN: usize = 32_768;

/// Absolute upper ceiling (`32,768 bp`) on `max_seq_len` enforced by [`SvAlignConfig::validate`].
///
/// Bounding sequence lengths at `32,768 bp` keeps worst-case 32-bit DP penalties
/// (`2 * (4,000 + 32,768 * 4,000) = 262,152,000`) more than `2x` above `NEG_INF / 2`.
pub const HARD_MAX_SEQ_LEN: usize = 32_768;

/// Default hard cap on banded DP matrix cells (`4,194,304` cells = `4 MiB` traceback bytes).
pub const DEFAULT_MAX_DP_CELLS: usize = 4_194_304;

/// Absolute upper ceiling on `max_dp_cells` (`16,777,216` cells = `16 MiB` traceback bytes).
pub const HARD_MAX_DP_CELLS: usize = 16_777_216;

/// Maximum permitted magnitude (`4,000`) for individual match, mismatch, or gap parameters.
///
/// Ensures `32-bit` DP arithmetic up to `65,536 bp` (`65,536 * 4,000 = 262,144,000`)
/// never overflows `i32::MAX` or collides with `NEG_INF / 2` (`-536,870,912`).
pub const MAX_SCORE_PARAM: i32 = 4_000;

/// Safe negative-infinity DP sentinel (`-1,073,741,824`), leaving `> 1.07e9` headroom above `i32::MIN`.
pub const NEG_INF: i32 = i32::MIN / 2;

/// Minimum contiguous exact-match run (`15 bp`) separating edit clusters inside a core alignment
/// and maximum match gap across which independent same-sign `< 200 bp` indels merge (matching
/// `crate::sv_poa::MAX_CIGAR_COALESCE_GAP_BP`).
///
/// Chosen above typical intra-complex micro-indel spacing (`<= 12 bp`, e.g., `HG002` `1D+9=+1I`)
/// so genuine compound `delins` remain one cluster while distant `> 15 bp` edits separate cleanly.
const CLUSTER_SEPARATOR_MATCH_BP: usize = crate::sv::CLUSTER_SEPARATOR_MATCH_BP;

/// Maximum intervening match span (`100 bp`) across which a single non-transitive opposite-sign
/// compound indel pair (each `>= MIN_OPPOSITE_CLUSTER_MERGE_BP`) is merged.
///
/// Chosen within one short-read span above genuine cis-linked opposite-sign compound indels
/// (e.g., `57 bp` *FLT3*-ITD + `15 bp` cis-deletion `25 bp` downstream, whose 5'-placed DP gap
/// leaves an `82 bp` match run across the duplicated unit + spacer) while forbidding transitive
/// or same-sign chain-merging across `16..=100 bp` exact-match spacers (`HG002` `45489862`,
/// `45483909`, `45987794`, `45987933`, `43057861`).
const MAX_CLUSTER_MERGE_MATCH_BP: usize = 100;

/// Minimum net length delta (`6 bp`) required on both clusters of a `> 15 bp` opposite-sign
/// compound pair so `1..=5 bp` micro-indel noise never glues onto an adjacent SV across `16..=100 bp`.
const MIN_OPPOSITE_CLUSTER_MERGE_BP: usize = 6;

/// Minimum net deletion size (`200 bp`) required on both components when bridging an internal
/// compound-deletion scar across `> 15 bp` (`gap <= (prev_del / 8).min(64)`, matching `sv_poa`).
const LARGE_DEL_MERGE_MIN_BP: usize = crate::sv::LARGE_DEL_COALESCE_MIN_BP;

/// Proportional divisor (`8`, i.e., `prev_del / 8`) for `>= 200 bp` same-kind deletion scar bridging.
const LARGE_DEL_MERGE_GAP_DIV: usize = crate::sv::LARGE_DEL_COALESCE_GAP_DIV;

/// Hard upper bound (`64 bp`) on intervening match span when coalescing two `>= 200 bp` deletions.
const MAX_LARGE_DEL_MERGE_GAP_BP: usize = crate::sv::MAX_LARGE_DEL_COALESCE_GAP_BP;

/// Maximum total internal ALT span (`100 bp`, matching `sv_poa::MAX_COALESCED_DEL_INTERNAL_QSPAN_BP`)
/// permitted across a coalesced `>= 200 bp` deletion pair.
const MAX_LARGE_DEL_INTERNAL_ALT_BP: usize = 100;

/// Minimum residual core length (`8 bp`) required to evaluate a local sequence inversion.
///
/// Shorter `< 8 bp` reverse-complement matches occur frequently by chance and represent
/// small `Complex` / `MNV` substitutions rather than structural inversions.
const MIN_INVERSION_CORE_BP: usize = 8;

/// Minimum inserted allele length (`6 bp`) required to classify [`SvEventKind::TandemDuplication`].
///
/// Short `1..5 bp` micro-insertions in homopolymers/dinucleotides are standard short indels;
/// `>= 6 bp` (`2` codons) requires `>= 5/6` (`83%`) local template homology.
const MIN_TANDEM_DUP_BP: usize = 6;

/// Maximum fraction (`1 / 4` = `25%`) of an inserted sequence attributable to a non-templated
/// TdT junction spacer (`ins_len / MAX_TANDEM_SPACER_DIVISOR`) during tandem-duplication checks.
const MAX_TANDEM_SPACER_DIVISOR: usize = 4;

/// Length threshold (`12 bp`) separating short micro-duplications (`<= 1` mismatch allowed)
/// from longer tandem duplications (`>= 75%` nucleotide identity required).
const SHORT_TANDEM_DUP_BP: usize = 12;

/// Inverse maximum divergence ratio (`4` -> `<= 25%` edit divergence) required between
/// `ref_mid` and `reverse_complement(alt_mid)` to classify a local [`SvEventKind::Inversion`].
const MAX_INVERSION_DIVERGENCE_DENOM: usize = 4;

const STATE_MASK: u8 = 0x07;
const STATE_DIAG: u8 = 0;
const STATE_D1: u8 = 1;
const STATE_D2: u8 = 2;
const STATE_I1: u8 = 3;
const STATE_I2: u8 = 4;

const BIT_EXT_D1: u8 = 1 << 3;
const BIT_EXT_D2: u8 = 1 << 4;
const BIT_EXT_I1: u8 = 1 << 5;
const BIT_EXT_I2: u8 = 1 << 6;

/// Shared two-piece convex-affine substitution and gap-penalty parameters.
///
/// Models contiguous indel length `L >= 1` via `gamma(L) = min(o1 + e1 * L, o2 + e2 * L)`
/// (`Li 2018`), reused across both [`SvAlignConfig`] and [`crate::sv_score::SvScoreConfig`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ConvexAffineScoring {
    /// Positive reward per exact nucleotide match (`1..=MAX_SCORE_PARAM`, default: `2`).
    pub match_score: i32,
    /// Non-negative penalty subtracted per nucleotide mismatch (`0..=MAX_SCORE_PARAM`, default: `4`).
    pub mismatch_penalty: i32,
    /// Piece-1 (short indel) gap-open penalty `o1` (`0..=MAX_SCORE_PARAM`, default: `6`).
    pub gap_open1: i32,
    /// Piece-1 (short indel) gap-extension penalty `e1` (`0..=MAX_SCORE_PARAM`, default: `1`).
    pub gap_extend1: i32,
    /// Piece-2 (long SV / `FLT3-ITD`) convex gap-open penalty `o2` (`0..=MAX_SCORE_PARAM`, default: `24`).
    pub gap_open2: i32,
    /// Piece-2 (long SV / `FLT3-ITD`) convex gap-extension penalty `e2` (`0..=MAX_SCORE_PARAM`, default: `0`).
    pub gap_extend2: i32,
}

/// Default `M0`-calibrated [`ConvexAffineScoring`] (`2 / -4`, `o1=6, e1=1`, `o2=24, e2=0`).
pub const DEFAULT_CONVEX_AFFINE_SCORING: ConvexAffineScoring = ConvexAffineScoring {
    match_score: 2,
    mismatch_penalty: 4,
    gap_open1: 6,
    gap_extend1: 1,
    gap_open2: 24,
    gap_extend2: 0,
};

impl Default for ConvexAffineScoring {
    #[inline]
    fn default() -> Self {
        DEFAULT_CONVEX_AFFINE_SCORING
    }
}

impl ConvexAffineScoring {
    /// Maximum permitted magnitude (`4,000`) for any single scoring parameter.
    pub const MAX_SCORE_PARAM: i32 = MAX_SCORE_PARAM;

    /// Safe negative-infinity DP sentinel (`i32::MIN / 2`).
    pub const NEG_INF: i32 = NEG_INF;

    /// Validates all six substitution and convex-affine gap parameters.
    ///
    /// # Errors
    /// Returns [`VardictError::Parse`] if `match_score` is outside `1..=MAX_SCORE_PARAM`
    /// or any penalty is outside `0..=MAX_SCORE_PARAM`.
    pub fn validate(&self) -> Result<(), VardictError> {
        if self.match_score <= 0 || self.match_score > Self::MAX_SCORE_PARAM {
            return Err(VardictError::Parse(format!(
                "ConvexAffineScoring::match_score must be in 1..={} (got {})",
                Self::MAX_SCORE_PARAM,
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
            if !(0..=Self::MAX_SCORE_PARAM).contains(&val) {
                return Err(VardictError::Parse(format!(
                    "ConvexAffineScoring::{name} must be in 0..={} (got {val})",
                    Self::MAX_SCORE_PARAM
                )));
            }
        }
        Ok(())
    }

    /// Evaluates two-piece convex-affine gap cost `min(o1 + e1 * len, o2 + e2 * len)`.
    #[inline]
    #[must_use]
    pub fn gap_penalty(&self, len: usize) -> Option<i32> {
        if len == 0 {
            return Some(0);
        }
        let len_i64 = i64::try_from(len).ok()?;
        let p1 = i64::from(self.gap_open1)
            .checked_add(i64::from(self.gap_extend1).checked_mul(len_i64)?)?;
        let p2 = i64::from(self.gap_open2)
            .checked_add(i64::from(self.gap_extend2).checked_mul(len_i64)?)?;
        i32::try_from(p1.min(p2)).ok()
    }
}

/// Structural / local variant class produced by [`align_contig_to_ref`].
#[non_exhaustive]
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum SvEventKind {
    /// Pure deletion (`ref_allele.len() > 1 && alt_allele.len() == 1`, `sv_len < 0`).
    Deletion,
    /// Pure non-tandem sequence insertion (`ref_allele.len() == 1 && alt_allele.len() > 1`, `sv_len > 0`).
    Insertion,
    /// Internal tandem duplication (`FLT3-ITD`) or tandem repeat expansion (`sv_len > 0`).
    TandemDuplication,
    /// Local inverted sequence segment (`sv_len > 0` equal to inverted reference span).
    Inversion,
    /// Complex deletion-insertion or multi-nucleotide substitution (`MNV` / `SNV`).
    Complex,
}

/// Canonicalized variant or SV event aligned from a local contig.
#[non_exhaustive]
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct AlignedSvEvent {
    /// Canonical 1-based VCF anchor coordinate (`Tan et al. 2015` 5'-left-aligned).
    pub pos: Pos1,
    /// Canonical uppercase VCF `REF` allele bytes (non-empty).
    pub ref_allele: Vec<u8>,
    /// Canonical uppercase VCF `ALT` allele bytes (non-empty, `!= ref_allele`).
    pub alt_allele: Vec<u8>,
    /// Classified event kind.
    pub kind: SvEventKind,
    /// Signed length delta (`alt_len - ref_len`, or positive inverted span for [`SvEventKind::Inversion`]).
    pub sv_len: i32,
    /// Nucleotide edit distance (mismatches + inserted + deleted bases) of the emitted event.
    pub edit_distance: u32,
    /// Full contig-to-reference two-piece convex-affine alignment score.
    pub score: i32,
}

/// Configuration for the banded two-piece convex-affine contig-to-reference aligner.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct SvAlignConfig {
    /// Two-piece convex-affine match, mismatch, and gap penalties.
    pub scoring: ConvexAffineScoring,
    /// Diagonal band margin (`>= MIN_BAND_WIDTH = 256`; `default: 512`).
    pub band_width: usize,
    /// Maximum permitted `ref_seq` or `contig` length (`1..=HARD_MAX_SEQ_LEN`, `default: 32_768`).
    pub max_seq_len: usize,
    /// Hard cap on allocated DP matrix cells (`1..=HARD_MAX_DP_CELLS`, `default: 4_194_304`).
    pub max_dp_cells: usize,
}

/// Default `M0`-calibrated [`SvAlignConfig`].
pub const DEFAULT_SV_ALIGN_CONFIG: SvAlignConfig = SvAlignConfig {
    scoring: DEFAULT_CONVEX_AFFINE_SCORING,
    band_width: DEFAULT_BAND_WIDTH,
    max_seq_len: DEFAULT_MAX_SEQ_LEN,
    max_dp_cells: DEFAULT_MAX_DP_CELLS,
};

impl Default for SvAlignConfig {
    #[inline]
    fn default() -> Self {
        DEFAULT_SV_ALIGN_CONFIG
    }
}

impl SvAlignConfig {
    /// Validates scoring parameters, band width (`>= 256`), and hard memory caps.
    ///
    /// # Errors
    /// Returns [`VardictError::Parse`] if any parameter is out of bounds.
    pub fn validate(&self) -> Result<(), VardictError> {
        self.scoring.validate()?;
        if self.band_width < MIN_BAND_WIDTH {
            return Err(VardictError::Parse(format!(
                "SvAlignConfig::band_width must be >= {MIN_BAND_WIDTH} (got {})",
                self.band_width
            )));
        }
        if self.max_seq_len == 0 || self.max_seq_len > HARD_MAX_SEQ_LEN {
            return Err(VardictError::Parse(format!(
                "SvAlignConfig::max_seq_len must be in 1..={HARD_MAX_SEQ_LEN} (got {})",
                self.max_seq_len
            )));
        }
        if self.max_dp_cells == 0 || self.max_dp_cells > HARD_MAX_DP_CELLS {
            return Err(VardictError::Parse(format!(
                "SvAlignConfig::max_dp_cells must be in 1..={HARD_MAX_DP_CELLS} (got {})",
                self.max_dp_cells
            )));
        }
        Ok(())
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum EditOp {
    Equal,
    Mismatch,
    Ins,
    Del,
}

#[derive(Clone, Debug)]
struct CoreAlignment {
    score: i32,
    edit_distance: u32,
    ops: Vec<EditOp>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum TraceMode {
    H,
    D1,
    D2,
    I1,
    I2,
}

#[inline]
pub(crate) fn acgt_upper_or_zero(b: u8) -> u8 {
    let up = b.to_ascii_uppercase();
    if base_2bit(up) < 4 {
        up
    } else {
        0
    }
}

#[inline]
fn is_valid_dna_byte(b: u8) -> bool {
    let up = b.to_ascii_uppercase();
    base_2bit(up) < 4 || up == b'N'
}

#[inline]
fn bases_match(a: u8, b: u8) -> bool {
    let ua = acgt_upper_or_zero(a);
    ua != 0 && ua == b.to_ascii_uppercase()
}

#[inline]
fn trim_common_flanks(ref_seq: &[u8], contig: &[u8]) -> (usize, usize, usize) {
    let mut prefix = 0usize;
    let mut acgt_matches = 0usize;
    for (&r, &c) in ref_seq.iter().zip(contig.iter()) {
        if !r.eq_ignore_ascii_case(&c) {
            break;
        }
        prefix = prefix.saturating_add(1);
        if acgt_upper_or_zero(r) != 0 {
            acgt_matches = acgt_matches.saturating_add(1);
        }
    }
    let ref_rem = ref_seq.get(prefix..).unwrap_or(&[]);
    let con_rem = contig.get(prefix..).unwrap_or(&[]);
    let mut suffix = 0usize;
    for (&r, &c) in ref_rem.iter().rev().zip(con_rem.iter().rev()) {
        if !r.eq_ignore_ascii_case(&c) {
            break;
        }
        suffix = suffix.saturating_add(1);
        if acgt_upper_or_zero(r) != 0 {
            acgt_matches = acgt_matches.saturating_add(1);
        }
    }
    (prefix, suffix, acgt_matches)
}

/// Runs banded 2-piece convex-affine global alignment on non-empty `(ref_mid, alt_mid)`.
fn banded_convex_affine_dp(
    ref_mid: &[u8],
    alt_mid: &[u8],
    config: &SvAlignConfig,
    sv_caps: Option<&crate::counters::SvCapTelemetry>,
    locus: Option<&str>,
) -> Option<CoreAlignment> {
    let n = ref_mid.len();
    let m = alt_mid.len();
    if n == 0 && m == 0 {
        return Some(CoreAlignment {
            score: 0,
            edit_distance: 0,
            ops: Vec::new(),
        });
    }
    if n == 0 {
        let pen = config.scoring.gap_penalty(m)?;
        let ed = u32::try_from(m).ok()?;
        return Some(CoreAlignment {
            score: pen.checked_neg()?,
            edit_distance: ed,
            ops: vec![EditOp::Ins; m],
        });
    }
    if m == 0 {
        let pen = config.scoring.gap_penalty(n)?;
        let ed = u32::try_from(n).ok()?;
        return Some(CoreAlignment {
            score: pen.checked_neg()?,
            edit_distance: ed,
            ops: vec![EditOp::Del; n],
        });
    }

    let neg_mismatch = config.scoring.mismatch_penalty.checked_neg()?;
    let o1 = config.scoring.gap_open1;
    let e1 = config.scoring.gap_extend1;
    let o2 = config.scoring.gap_open2;
    let e2 = config.scoring.gap_extend2;

    let n_isize = isize::try_from(n).ok()?;
    let m_isize = isize::try_from(m).ok()?;
    let band_isize = isize::try_from(config.band_width).ok()?;
    let diff = m_isize.checked_sub(n_isize)?;
    let d_min = diff.min(0).checked_sub(band_isize)?;
    let d_max = diff.max(0).checked_add(band_isize)?;
    let band_span = usize::try_from(d_max.checked_sub(d_min)?.checked_add(1)?).ok()?;
    let rows = n.checked_add(1)?;
    let total_cells = rows.checked_mul(band_span)?;
    let effective_cap = config.max_dp_cells.min(HARD_MAX_DP_CELLS);
    if total_cells > effective_cap {
        if let Some(tel) = sv_caps {
            tel.record(crate::counters::SvCapCategory::SvAlignScoreCapped, 1, locus);
        }
        return None;
    }

    let mut trace = vec![0u8; total_cells];
    let mut prev_h = vec![NEG_INF; band_span];
    let mut prev_d1 = vec![NEG_INF; band_span];
    let mut prev_d2 = vec![NEG_INF; band_span];
    let mut curr_h = vec![NEG_INF; band_span];
    let mut curr_d1 = vec![NEG_INF; band_span];
    let mut curr_d2 = vec![NEG_INF; band_span];

    // Row i = 0 initialization (`0..=j_hi0`).
    let col0 = usize::try_from(d_min.checked_neg()?).ok()?;
    *prev_h.get_mut(col0)? = 0;
    let j_hi0 = usize::try_from(d_max.max(0)).ok()?.min(m);
    let mut run_i1 = NEG_INF;
    let mut run_i2 = NEG_INF;
    let mut prev_j_h = 0i32;
    for j in 1..=j_hi0 {
        let j_isize = isize::try_from(j).ok()?;
        let col = usize::try_from(j_isize.checked_sub(d_min)?).ok()?;
        let mut flags = 0u8;

        let open_i1 = prev_j_h.saturating_sub(o1);
        let i1 = if run_i1 >= open_i1 {
            flags |= BIT_EXT_I1;
            run_i1.saturating_sub(e1)
        } else {
            open_i1.saturating_sub(e1)
        };
        let open_i2 = prev_j_h.saturating_sub(o2);
        let i2 = if run_i2 >= open_i2 {
            flags |= BIT_EXT_I2;
            run_i2.saturating_sub(e2)
        } else {
            open_i2.saturating_sub(e2)
        };
        run_i1 = i1;
        run_i2 = i2;

        let (h, st) = if i1 >= i2 {
            (i1, STATE_I1)
        } else {
            (i2, STATE_I2)
        };
        *prev_h.get_mut(col)? = h;
        *trace.get_mut(col)? = flags | st;
        prev_j_h = h;
    }

    let alt_acgt: Vec<u8> = alt_mid.iter().copied().map(acgt_upper_or_zero).collect();
    let max_step_pen = i64::from(config.scoring.mismatch_penalty)
        .max(i64::from(o1).saturating_add(i64::from(e1)))
        .max(i64::from(o2).saturating_add(i64::from(e2)));
    let max_neg_drift = i64::try_from(n.saturating_add(m))
        .unwrap_or(i64::MAX)
        .saturating_mul(max_step_pen);
    let max_pos_drift = i64::try_from(n.min(m))
        .unwrap_or(i64::MAX)
        .saturating_mul(i64::from(config.scoring.match_score));
    let safe_unchecked_arith = max_neg_drift < i64::from((NEG_INF / 2).unsigned_abs())
        && max_pos_drift < i64::from(i32::MAX / 2);

    // Rows i = 1..=n
    for i in 1..=n {
        let i_isize = isize::try_from(i).ok()?;
        let j_lo = usize::try_from(i_isize.checked_add(d_min)?.max(0)).ok()?;
        let j_hi = usize::try_from(i_isize.checked_add(d_max)?.max(0))
            .ok()?
            .min(m);
        if j_lo > j_hi {
            return None;
        }

        let j_lo_isize = isize::try_from(j_lo).ok()?;
        let col_lo = usize::try_from(j_lo_isize.checked_sub(i_isize)?.checked_sub(d_min)?).ok()?;
        let span_len = j_hi.checked_sub(j_lo)?.checked_add(1)?;
        let col_hi = col_lo.checked_add(span_len.saturating_sub(1))?;
        if let Some(left_pad) = col_lo.checked_sub(1) {
            *curr_h.get_mut(left_pad)? = NEG_INF;
            *curr_d1.get_mut(left_pad)? = NEG_INF;
            *curr_d2.get_mut(left_pad)? = NEG_INF;
        }
        let right_pad = col_hi.saturating_add(1);
        if right_pad < band_span {
            *curr_h.get_mut(right_pad)? = NEG_INF;
            *curr_d1.get_mut(right_pad)? = NEG_INF;
            *curr_d2.get_mut(right_pad)? = NEG_INF;
        }

        let r_acgt = acgt_upper_or_zero(*ref_mid.get(i.saturating_sub(1))?);
        let row_offset = i.checked_mul(band_span)?;
        let col_end = col_hi.checked_add(1)?;

        if safe_unchecked_arith {
            let match_s = config.scoring.match_score;
            let ph_diag_s = prev_h.get(col_lo..col_end)?;
            let ch_s = curr_h.get_mut(col_lo..col_end)?;
            let cd1_s = curr_d1.get_mut(col_lo..col_end)?;
            let cd2_s = curr_d2.get_mut(col_lo..col_end)?;
            let tr_s =
                trace.get_mut(row_offset.checked_add(col_lo)?..row_offset.checked_add(col_end)?)?;

            let up_avail = col_end
                .min(band_span.saturating_sub(1))
                .saturating_sub(col_lo);
            let ph_up_s = prev_h
                .get(col_lo.saturating_add(1)..col_lo.saturating_add(1).saturating_add(up_avail))?;
            let pd1_up_s = prev_d1
                .get(col_lo.saturating_add(1)..col_lo.saturating_add(1).saturating_add(up_avail))?;
            let pd2_up_s = prev_d2
                .get(col_lo.saturating_add(1)..col_lo.saturating_add(1).saturating_add(up_avail))?;

            run_i1 = NEG_INF;
            run_i2 = NEG_INF;
            prev_j_h = NEG_INF;

            for k in 0..span_len {
                let mut flags = 0u8;
                let (d1, d2) = if let (Some(&up_h), Some(&up_d1), Some(&up_d2)) =
                    (ph_up_s.get(k), pd1_up_s.get(k), pd2_up_s.get(k))
                {
                    let open_d1 = up_h - o1;
                    let next_d1 = if up_d1 >= open_d1 {
                        flags |= BIT_EXT_D1;
                        (up_d1 - e1).max(NEG_INF)
                    } else {
                        (open_d1 - e1).max(NEG_INF)
                    };
                    let open_d2 = up_h - o2;
                    let next_d2 = if up_d2 >= open_d2 {
                        flags |= BIT_EXT_D2;
                        (up_d2 - e2).max(NEG_INF)
                    } else {
                        (open_d2 - e2).max(NEG_INF)
                    };
                    (next_d1, next_d2)
                } else {
                    (NEG_INF, NEG_INF)
                };

                let (i1, i2) = if k > 0 {
                    let open_i1 = prev_j_h - o1;
                    let next_i1 = if run_i1 >= open_i1 {
                        flags |= BIT_EXT_I1;
                        (run_i1 - e1).max(NEG_INF)
                    } else {
                        (open_i1 - e1).max(NEG_INF)
                    };
                    let open_i2 = prev_j_h - o2;
                    let next_i2 = if run_i2 >= open_i2 {
                        flags |= BIT_EXT_I2;
                        (run_i2 - e2).max(NEG_INF)
                    } else {
                        (open_i2 - e2).max(NEG_INF)
                    };
                    (next_i1, next_i2)
                } else {
                    (NEG_INF, NEG_INF)
                };
                run_i1 = i1;
                run_i2 = i2;

                let j = j_lo + k;
                let diag = if j >= 1 {
                    let q_acgt = alt_acgt.get(j - 1).copied().unwrap_or(0);
                    let diag_prev = ph_diag_s.get(k).copied().unwrap_or(NEG_INF);
                    if diag_prev <= NEG_INF / 2 {
                        NEG_INF
                    } else {
                        let sub = if r_acgt != 0 && q_acgt != 0 {
                            if r_acgt == q_acgt {
                                match_s
                            } else {
                                neg_mismatch
                            }
                        } else {
                            0
                        };
                        diag_prev + sub
                    }
                } else {
                    NEG_INF
                };

                let mut best_h = diag;
                let mut best_state = STATE_DIAG;
                if d1 > best_h {
                    best_h = d1;
                    best_state = STATE_D1;
                }
                if d2 > best_h {
                    best_h = d2;
                    best_state = STATE_D2;
                }
                if i1 > best_h {
                    best_h = i1;
                    best_state = STATE_I1;
                }
                if i2 > best_h {
                    best_h = i2;
                    best_state = STATE_I2;
                }

                if let Some(slot) = ch_s.get_mut(k) {
                    *slot = best_h;
                }
                if let Some(slot) = cd1_s.get_mut(k) {
                    *slot = d1;
                }
                if let Some(slot) = cd2_s.get_mut(k) {
                    *slot = d2;
                }
                if let Some(slot) = tr_s.get_mut(k) {
                    *slot = flags | best_state;
                }
                prev_j_h = best_h;
            }
        } else {
            run_i1 = NEG_INF;
            run_i2 = NEG_INF;
            prev_j_h = NEG_INF;

            for j in j_lo..=j_hi {
                let j_isize = isize::try_from(j).ok()?;
                let d = j_isize.checked_sub(i_isize)?;
                let col = usize::try_from(d.checked_sub(d_min)?).ok()?;
                let mut flags = 0u8;

                // Vertical deletion transitions from `(i - 1, j)` at `col_up = col + 1`.
                let (d1, d2) = if let Some(col_up) = col.checked_add(1).filter(|&c| c < band_span) {
                    let up_h = *prev_h.get(col_up)?;
                    let up_d1 = *prev_d1.get(col_up)?;
                    let up_d2 = *prev_d2.get(col_up)?;
                    let open_d1 = up_h.saturating_sub(o1);
                    let next_d1 = if up_d1 >= open_d1 {
                        flags |= BIT_EXT_D1;
                        up_d1.saturating_sub(e1)
                    } else {
                        open_d1.saturating_sub(e1)
                    };
                    let open_d2 = up_h.saturating_sub(o2);
                    let next_d2 = if up_d2 >= open_d2 {
                        flags |= BIT_EXT_D2;
                        up_d2.saturating_sub(e2)
                    } else {
                        open_d2.saturating_sub(e2)
                    };
                    (next_d1, next_d2)
                } else {
                    (NEG_INF, NEG_INF)
                };

                // Horizontal insertion transitions from `(i, j - 1)`.
                let (i1, i2) = if j > j_lo {
                    let open_i1 = prev_j_h.saturating_sub(o1);
                    let next_i1 = if run_i1 >= open_i1 {
                        flags |= BIT_EXT_I1;
                        run_i1.saturating_sub(e1)
                    } else {
                        open_i1.saturating_sub(e1)
                    };
                    let open_i2 = prev_j_h.saturating_sub(o2);
                    let next_i2 = if run_i2 >= open_i2 {
                        flags |= BIT_EXT_I2;
                        run_i2.saturating_sub(e2)
                    } else {
                        open_i2.saturating_sub(e2)
                    };
                    (next_i1, next_i2)
                } else {
                    (NEG_INF, NEG_INF)
                };
                run_i1 = i1;
                run_i2 = i2;

                // Diagonal match/mismatch transition from `(i - 1, j - 1)` at `col` (neutral `0` on `'N'`).
                let diag = if j >= 1 {
                    let q_acgt = *alt_acgt.get(j.saturating_sub(1))?;
                    let diag_prev = *prev_h.get(col)?;
                    if diag_prev <= NEG_INF / 2 {
                        NEG_INF
                    } else {
                        let sub = if r_acgt != 0 && q_acgt != 0 {
                            if r_acgt == q_acgt {
                                config.scoring.match_score
                            } else {
                                neg_mismatch
                            }
                        } else {
                            0
                        };
                        diag_prev.saturating_add(sub)
                    }
                } else {
                    NEG_INF
                };

                // Deterministic tie-breaking: Diag >= D1 >= D2 >= I1 >= I2.
                let mut best_h = diag;
                let mut best_state = STATE_DIAG;
                if d1 > best_h {
                    best_h = d1;
                    best_state = STATE_D1;
                }
                if d2 > best_h {
                    best_h = d2;
                    best_state = STATE_D2;
                }
                if i1 > best_h {
                    best_h = i1;
                    best_state = STATE_I1;
                }
                if i2 > best_h {
                    best_h = i2;
                    best_state = STATE_I2;
                }

                *curr_h.get_mut(col)? = best_h;
                *curr_d1.get_mut(col)? = d1;
                *curr_d2.get_mut(col)? = d2;
                *trace.get_mut(row_offset.checked_add(col)?)? = flags | best_state;
                prev_j_h = best_h;
            }
        }

        std::mem::swap(&mut prev_h, &mut curr_h);
        std::mem::swap(&mut prev_d1, &mut curr_d1);
        std::mem::swap(&mut prev_d2, &mut curr_d2);
    }

    let end_col = usize::try_from(diff.checked_sub(d_min)?).ok()?;
    let final_score = *prev_h.get(end_col)?;
    if final_score <= NEG_INF / 2 {
        return None;
    }

    // 5-state Gotoh traceback from `(n, m)`.
    let mut ops = Vec::with_capacity(n.saturating_add(m));
    let mut i = n;
    let mut j = m;
    let mut mode = TraceMode::H;
    let max_steps = n.saturating_add(m).saturating_add(2);
    let mut steps = 0usize;
    let mut edit_distance = 0u32;

    while i > 0 || j > 0 {
        steps = steps.saturating_add(1);
        if steps > max_steps {
            return None;
        }
        let i_isize = isize::try_from(i).ok()?;
        let j_isize = isize::try_from(j).ok()?;
        let col = usize::try_from(j_isize.checked_sub(i_isize)?.checked_sub(d_min)?).ok()?;
        let tb = *trace.get(i.checked_mul(band_span)?.checked_add(col)?)?;

        let active_mode = match mode {
            TraceMode::H => match tb & STATE_MASK {
                STATE_DIAG => TraceMode::H,
                STATE_D1 => TraceMode::D1,
                STATE_D2 => TraceMode::D2,
                STATE_I1 => TraceMode::I1,
                STATE_I2 => TraceMode::I2,
                _ => return None,
            },
            other => other,
        };

        match active_mode {
            TraceMode::H => {
                if i == 0 || j == 0 {
                    return None;
                }
                let rb = *ref_mid.get(i.saturating_sub(1))?;
                let qb = *alt_mid.get(j.saturating_sub(1))?;
                if rb.eq_ignore_ascii_case(&qb) {
                    ops.push(EditOp::Equal);
                } else {
                    ops.push(EditOp::Mismatch);
                    edit_distance = edit_distance.saturating_add(1);
                }
                i = i.saturating_sub(1);
                j = j.saturating_sub(1);
                mode = TraceMode::H;
            }
            TraceMode::D1 => {
                if i == 0 {
                    return None;
                }
                ops.push(EditOp::Del);
                edit_distance = edit_distance.saturating_add(1);
                mode = if (tb & BIT_EXT_D1) != 0 {
                    TraceMode::D1
                } else {
                    TraceMode::H
                };
                i = i.saturating_sub(1);
            }
            TraceMode::D2 => {
                if i == 0 {
                    return None;
                }
                ops.push(EditOp::Del);
                edit_distance = edit_distance.saturating_add(1);
                mode = if (tb & BIT_EXT_D2) != 0 {
                    TraceMode::D2
                } else {
                    TraceMode::H
                };
                i = i.saturating_sub(1);
            }
            TraceMode::I1 => {
                if j == 0 {
                    return None;
                }
                ops.push(EditOp::Ins);
                edit_distance = edit_distance.saturating_add(1);
                mode = if (tb & BIT_EXT_I1) != 0 {
                    TraceMode::I1
                } else {
                    TraceMode::H
                };
                j = j.saturating_sub(1);
            }
            TraceMode::I2 => {
                if j == 0 {
                    return None;
                }
                ops.push(EditOp::Ins);
                edit_distance = edit_distance.saturating_add(1);
                mode = if (tb & BIT_EXT_I2) != 0 {
                    TraceMode::I2
                } else {
                    TraceMode::H
                };
                j = j.saturating_sub(1);
            }
        }
    }

    ops.reverse();
    Some(CoreAlignment {
        score: final_score,
        edit_distance,
        ops,
    })
}

#[derive(Clone, Copy, Debug)]
struct EditCluster {
    ref_start: usize,
    ref_end: usize,
    alt_start: usize,
    alt_end: usize,
    op_start: usize,
    op_end: usize,
}

impl EditCluster {
    #[inline]
    fn abs_len_delta(&self) -> usize {
        let r_len = self.ref_end.saturating_sub(self.ref_start);
        let a_len = self.alt_end.saturating_sub(self.alt_start);
        r_len.abs_diff(a_len)
    }

    #[inline]
    fn signed_len_delta(&self) -> isize {
        let r_len = isize::try_from(self.ref_end.saturating_sub(self.ref_start)).unwrap_or(0);
        let a_len = isize::try_from(self.alt_end.saturating_sub(self.alt_start)).unwrap_or(0);
        a_len.saturating_sub(r_len)
    }

    #[inline]
    fn total_span(&self) -> usize {
        let r_len = self.ref_end.saturating_sub(self.ref_start);
        let a_len = self.alt_end.saturating_sub(self.alt_start);
        r_len.saturating_add(a_len)
    }

    #[inline]
    fn is_isolated_1bp_mismatch(&self) -> bool {
        self.abs_len_delta() == 0 && self.total_span() == 2
    }
}

/// Splits non-equal edit clusters across `>= CLUSTER_SEPARATOR_MATCH_BP` (`15 bp`) exact-match runs,
/// capping same-sign merges at `<= 15 bp` (except `>= 200 bp` large-deletion scar pairs bounded by
/// `<= (prev_del / 8).min(64)`) and allowing `16..=100 bp` merging strictly for a single
/// non-transitive opposite-sign compound pair (`abs_len_delta >= 6` each), before selecting the
/// dominant indel/SV cluster deterministically by `(abs_len_delta, total_edit_bases, Reverse(ref_start))`.
fn extract_dominant_edit_cluster(ops: &[EditOp]) -> Option<(EditCluster, u32)> {
    let mut clusters: Vec<EditCluster> = Vec::new();
    let mut r_idx = 0usize;
    let mut a_idx = 0usize;
    let mut eq_run = 0usize;
    let mut active: Option<EditCluster> = None;

    for (op_idx, &op) in ops.iter().enumerate() {
        let (dr, da) = match op {
            EditOp::Equal => {
                eq_run = eq_run.saturating_add(1);
                r_idx = r_idx.saturating_add(1);
                a_idx = a_idx.saturating_add(1);
                if eq_run >= CLUSTER_SEPARATOR_MATCH_BP {
                    if let Some(c) = active.take() {
                        clusters.push(c);
                    }
                }
                continue;
            }
            EditOp::Mismatch => (1usize, 1usize),
            EditOp::Del => (1usize, 0usize),
            EditOp::Ins => (0usize, 1usize),
        };
        let rs = r_idx;
        let as_ = a_idx;
        r_idx = r_idx.saturating_add(dr);
        a_idx = a_idx.saturating_add(da);
        let next_op_end = op_idx.saturating_add(1);
        eq_run = 0;
        match active.as_mut() {
            Some(c) => {
                c.ref_end = r_idx;
                c.alt_end = a_idx;
                c.op_end = next_op_end;
            }
            None => {
                active = Some(EditCluster {
                    ref_start: rs,
                    ref_end: r_idx,
                    alt_start: as_,
                    alt_end: a_idx,
                    op_start: op_idx,
                    op_end: next_op_end,
                });
            }
        }
    }
    if let Some(c) = active {
        clusters.push(c);
    }

    let has_indel_or_sv = clusters.iter().any(|c| c.abs_len_delta() > 0);
    if has_indel_or_sv {
        let mut merged_clusters: Vec<(EditCluster, bool)> = Vec::new();
        for c in clusters
            .into_iter()
            .filter(|c| !c.is_isolated_1bp_mismatch())
        {
            if let Some((prev, prev_merged_long)) = merged_clusters.last_mut() {
                let ref_gap = c.ref_start.saturating_sub(prev.ref_end);
                let alt_gap = c.alt_start.saturating_sub(prev.alt_end);
                let gap = ref_gap.max(alt_gap);
                let prev_delta = prev.signed_len_delta();
                let curr_delta = c.signed_len_delta();
                let is_opposite_sign_compound = ((prev_delta > 0 && curr_delta < 0)
                    || (prev_delta < 0 && curr_delta > 0))
                    && prev.abs_len_delta() >= MIN_OPPOSITE_CLUSTER_MERGE_BP
                    && c.abs_len_delta() >= MIN_OPPOSITE_CLUSTER_MERGE_BP;
                let is_large_del_scar_pair = prev_delta < 0
                    && curr_delta < 0
                    && prev.abs_len_delta() >= LARGE_DEL_MERGE_MIN_BP
                    && c.abs_len_delta() >= LARGE_DEL_MERGE_MIN_BP
                    && gap
                        <= (prev.abs_len_delta() / LARGE_DEL_MERGE_GAP_DIV)
                            .min(MAX_LARGE_DEL_MERGE_GAP_BP)
                    && c.alt_end.saturating_sub(prev.alt_start) <= MAX_LARGE_DEL_INTERNAL_ALT_BP;
                if !*prev_merged_long && gap <= CLUSTER_SEPARATOR_MATCH_BP {
                    prev.ref_end = c.ref_end;
                    prev.alt_end = c.alt_end;
                    prev.op_end = c.op_end;
                    continue;
                }
                if !*prev_merged_long
                    && ((gap <= MAX_CLUSTER_MERGE_MATCH_BP && is_opposite_sign_compound)
                        || is_large_del_scar_pair)
                {
                    prev.ref_end = c.ref_end;
                    prev.alt_end = c.alt_end;
                    prev.op_end = c.op_end;
                    *prev_merged_long = true;
                    continue;
                }
            }
            merged_clusters.push((c, false));
        }

        let mut best: Option<(EditCluster, usize, u32)> = None;
        for (c, _) in merged_clusters {
            let edit_bases = ops
                .get(c.op_start..c.op_end)?
                .iter()
                .filter(|&&op| op != EditOp::Equal)
                .count();
            let edit_dist = u32::try_from(edit_bases).ok()?;
            let cand_key = (c.abs_len_delta(), edit_bases, Reverse(c.ref_start));
            let is_better = match best {
                None => true,
                Some((b_c, b_bases, _)) => {
                    cand_key > (b_c.abs_len_delta(), b_bases, Reverse(b_c.ref_start))
                }
            };
            if is_better {
                best = Some((c, edit_bases, edit_dist));
            }
        }
        let (dominant, _, edit_distance) = best?;
        return Some((dominant, edit_distance));
    }

    let first = *clusters.first()?;
    let last = *clusters.last()?;
    let merged = EditCluster {
        ref_start: first.ref_start,
        ref_end: last.ref_end,
        alt_start: first.alt_start,
        alt_end: last.alt_end,
        op_start: first.op_start,
        op_end: last.op_end,
    };
    let edit_count = ops
        .get(merged.op_start..merged.op_end)?
        .iter()
        .filter(|&&op| op != EditOp::Equal)
        .count();
    let edit_distance = u32::try_from(edit_count).ok()?;
    Some((merged, edit_distance))
}

/// Applies `Tan et al. (2015)` Algorithm 1 parsimonious 5' left-alignment over `full_ref_seq`
/// (`full_ref_start`), returning `(canonical_pos1, ref_allele_upper, alt_allele_upper)`.
fn canonicalize_alleles(
    full_ref_seq: &[u8],
    full_ref_start: Pos1,
    mut pos0_in_full_ref: usize,
    raw_ref: &[u8],
    raw_alt: &[u8],
) -> Option<(Pos1, Vec<u8>, Vec<u8>)> {
    let mut ref_b: VecDeque<u8> = raw_ref.iter().map(|b| b.to_ascii_uppercase()).collect();
    let mut alt_b: VecDeque<u8> = raw_alt.iter().map(|b| b.to_ascii_uppercase()).collect();

    if ref_b.is_empty() || alt_b.is_empty() {
        if pos0_in_full_ref > 0 {
            let prev_idx = pos0_in_full_ref.saturating_sub(1);
            let anchor = full_ref_seq.get(prev_idx)?.to_ascii_uppercase();
            pos0_in_full_ref = prev_idx;
            ref_b.push_front(anchor);
            alt_b.push_front(anchor);
        } else {
            let after_idx = pos0_in_full_ref.checked_add(ref_b.len())?;
            let anchor = full_ref_seq.get(after_idx)?.to_ascii_uppercase();
            ref_b.push_back(anchor);
            alt_b.push_back(anchor);
        }
    }

    // Step 1: trim shared 3' bases and roll 5' left across repeats when either allele reaches 1 bp.
    while let (Some(&r_last), Some(&a_last)) = (ref_b.back(), alt_b.back()) {
        if r_last != a_last {
            break;
        }
        if ref_b.len() == 1 || alt_b.len() == 1 {
            if pos0_in_full_ref == 0 {
                break;
            }
            let prev_idx = pos0_in_full_ref.saturating_sub(1);
            let Some(&raw_prev) = full_ref_seq.get(prev_idx) else {
                break;
            };
            let prev_up = acgt_upper_or_zero(raw_prev);
            if prev_up == 0 {
                break;
            }
            ref_b.pop_back();
            alt_b.pop_back();
            ref_b.push_front(prev_up);
            alt_b.push_front(prev_up);
            pos0_in_full_ref = prev_idx;
        } else {
            ref_b.pop_back();
            alt_b.pop_back();
        }
    }

    // Step 2: trim shared 5' bases while both alleles remain > 1 bp.
    while ref_b.len() > 1 && alt_b.len() > 1 && ref_b.front() == alt_b.front() {
        ref_b.pop_front();
        alt_b.pop_front();
        pos0_in_full_ref = pos0_in_full_ref.saturating_add(1);
    }

    let ref_vec = Vec::from(ref_b);
    let alt_vec = Vec::from(alt_b);
    if ref_vec.is_empty() || alt_vec.is_empty() || ref_vec == alt_vec {
        return None;
    }
    let off_u32 = u32::try_from(pos0_in_full_ref).ok()?;
    let pos1 = Pos1(full_ref_start.0.checked_add(off_u32)?);
    Some((pos1, ref_vec, alt_vec))
}

/// Classifies a canonicalized `(pos0, ref_allele, alt_allele)` against `full_ref_seq`,
/// distinguishing [`SvEventKind::TandemDuplication`] (with or without a short non-templated
/// junction spacer or isolated intra-copy point substitution) from novel [`SvEventKind::Insertion`].
fn classify_canonical_event(
    full_ref_seq: &[u8],
    pos0_in_full_ref: usize,
    ref_allele: &[u8],
    alt_allele: &[u8],
) -> SvEventKind {
    if ref_allele.len() > 1 && alt_allele.len() == 1 {
        return SvEventKind::Deletion;
    }
    if ref_allele.len() == 1 && alt_allele.len() > 1 {
        let ins_seq = alt_allele.get(1..).unwrap_or(&[]);
        let ins_len = ins_seq.len();
        if ins_len >= MIN_TANDEM_DUP_BP {
            let downstream = full_ref_seq
                .get(pos0_in_full_ref.saturating_add(1)..)
                .unwrap_or(&[]);
            let max_spacer = ins_len / MAX_TANDEM_SPACER_DIVISOR;

            // 1. Downstream repeat homology (`dup_unit [+ 3' spacer]` or `[5' spacer +] dup_unit`),
            //    tolerating isolated intra-copy point substitutions (`SRR15006376.1141173`).
            let mut max_dup_matches = 0usize;
            for sp in 0..=max_spacer {
                let tail = ins_seq.get(sp..).unwrap_or(&[]);
                let cmp_len = tail.len().min(downstream.len());
                if cmp_len >= MIN_TANDEM_DUP_BP {
                    let matches = tail
                        .iter()
                        .zip(downstream.iter())
                        .take(cmp_len)
                        .filter(|(&a, &b)| bases_match(a, b))
                        .count();
                    max_dup_matches = max_dup_matches.max(matches);
                }
            }

            // 2. Window-truncated or 5'-halted upstream repeat fallback (`dup_unit [+ 3' spacer]` vs `ref[..=pos0]`).
            let upstream = full_ref_seq.get(..=pos0_in_full_ref).unwrap_or(&[]);
            for sp in 0..=max_spacer {
                let head = ins_seq.get(..ins_len.saturating_sub(sp)).unwrap_or(&[]);
                let up_cmp = head.len().min(upstream.len());
                if up_cmp >= MIN_TANDEM_DUP_BP {
                    let up_matches = head
                        .iter()
                        .rev()
                        .zip(upstream.iter().rev())
                        .take(up_cmp)
                        .filter(|(&a, &b)| bases_match(a, b))
                        .count();
                    max_dup_matches = max_dup_matches.max(up_matches);
                }
            }

            let min_required = if ins_len < SHORT_TANDEM_DUP_BP {
                // Require <= 1 mismatch on short 6..11 bp micro-duplications to avoid random hits.
                ins_len.saturating_sub(1)
            } else {
                // Require >= 75% base identity across the duplicated span (`4 * matches >= 3 * ins_len`).
                (ins_len.saturating_mul(3)).div_ceil(4)
            };
            if max_dup_matches >= MIN_TANDEM_DUP_BP && max_dup_matches >= min_required {
                return SvEventKind::TandemDuplication;
            }
        }
        return SvEventKind::Insertion;
    }
    SvEventKind::Complex
}

fn align_window_with_full_ref(
    full_ref_seq: &[u8],
    full_ref_start: Pos1,
    window_offset_in_full: usize,
    window_ref_seq: &[u8],
    contig: &[u8],
    config: &SvAlignConfig,
    sv_caps: Option<&crate::counters::SvCapTelemetry>,
    locus: Option<&str>,
) -> Option<AlignedSvEvent> {
    if config.validate().is_err() {
        return None;
    }
    if full_ref_start.0 == 0
        || full_ref_seq.is_empty()
        || window_ref_seq.is_empty()
        || contig.is_empty()
    {
        return None;
    }
    if full_ref_seq.len() > config.max_seq_len
        || window_ref_seq.len() > config.max_seq_len
        || contig.len() > config.max_seq_len
    {
        if let Some(tel) = sv_caps {
            tel.record(crate::counters::SvCapCategory::SvAlignScoreCapped, 1, locus);
        }
        return None;
    }
    // Guard 1-based coordinate arithmetic across the full reference slice.
    let max_off_u32 = u32::try_from(full_ref_seq.len().saturating_sub(1)).ok()?;
    let _ = full_ref_start.0.checked_add(max_off_u32)?;

    if !full_ref_seq.iter().copied().all(is_valid_dna_byte)
        || !contig.iter().copied().all(is_valid_dna_byte)
    {
        return None;
    }

    let (prefix, suffix, acgt_flank_matches) = trim_common_flanks(window_ref_seq, contig);
    let ref_mid_end = window_ref_seq.len().checked_sub(suffix)?;
    let alt_mid_end = contig.len().checked_sub(suffix)?;
    let ref_mid = window_ref_seq.get(prefix..ref_mid_end)?;
    let alt_mid = contig.get(prefix..alt_mid_end)?;

    // Identical wildtype contig: zero variant events.
    if ref_mid.is_empty() && alt_mid.is_empty() {
        return None;
    }

    let flank_matches_i32 = i32::try_from(acgt_flank_matches).ok()?;
    let flank_score = flank_matches_i32.checked_mul(config.scoring.match_score)?;

    let fwd_core = banded_convex_affine_dp(ref_mid, alt_mid, config, sv_caps, locus)?;
    let total_fwd_score = flank_score.saturating_add(fwd_core.score);

    // Check for a local sequence inversion on non-trivial dual-sided residual cores using
    // `crate::util::reverse_complement`. Requires at least one `+`-strand ACGT flanking anchor
    // (`acgt_flank_matches > 0`) so an unoriented whole-window `-`-strand wildtype sequence is
    // never misclassified as a genomic inversion. Shared outer `'N'` bases have already been
    // trimmed neutrally by `trim_common_flanks`.
    if acgt_flank_matches > 0
        && ref_mid.len() >= MIN_INVERSION_CORE_BP
        && alt_mid.len() >= MIN_INVERSION_CORE_BP
    {
        let mut rc_alt = alt_mid.to_vec();
        reverse_complement(&mut rc_alt);
        // Exclude Watson-Crick self-palindromes (`rc_alt == alt_mid` case-insensitively).
        let is_self_palindrome = rc_alt
            .iter()
            .zip(alt_mid.iter())
            .all(|(&a, &b)| a.eq_ignore_ascii_case(&b));
        if !is_self_palindrome {
            // Note: `sv_caps` records `SvAlignScoreCapped` if this inversion probe hits DP limits
            // even when the forward alignment fallback succeeds.
            if let Some(rc_core) = banded_convex_affine_dp(ref_mid, &rc_alt, config, sv_caps, locus)
            {
                let max_core_len = ref_mid.len().max(alt_mid.len());
                let net_rc_score = rc_core.score.saturating_sub(config.scoring.gap_open2);
                if (rc_core.edit_distance as usize).saturating_mul(MAX_INVERSION_DIVERGENCE_DENOM)
                    <= max_core_len
                    && net_rc_score > fwd_core.score
                {
                    let inv_pos0 = window_offset_in_full.checked_add(prefix)?;
                    let inv_off_u32 = u32::try_from(inv_pos0).ok()?;
                    let inv_pos1 = Pos1(full_ref_start.0.checked_add(inv_off_u32)?);
                    let ref_up: Vec<u8> = ref_mid.iter().map(|b| b.to_ascii_uppercase()).collect();
                    let alt_up: Vec<u8> = alt_mid.iter().map(|b| b.to_ascii_uppercase()).collect();
                    let sv_len = i32::try_from(ref_up.len()).ok()?;
                    let inv_score = flank_score.saturating_add(net_rc_score);
                    return Some(AlignedSvEvent {
                        pos: inv_pos1,
                        ref_allele: ref_up,
                        alt_allele: alt_up,
                        kind: SvEventKind::Inversion,
                        sv_len,
                        edit_distance: fwd_core.edit_distance,
                        score: inv_score,
                    });
                }
            }
        }
    }

    let (dominant, event_edit_distance) = extract_dominant_edit_cluster(&fwd_core.ops)?;
    let raw_ref = ref_mid.get(dominant.ref_start..dominant.ref_end)?;
    let raw_alt = alt_mid.get(dominant.alt_start..dominant.alt_end)?;
    let event_pos0 = window_offset_in_full
        .checked_add(prefix)?
        .checked_add(dominant.ref_start)?;

    let (pos, ref_allele, alt_allele) =
        canonicalize_alleles(full_ref_seq, full_ref_start, event_pos0, raw_ref, raw_alt)?;
    let canonical_pos0 = usize::try_from(pos.0.checked_sub(full_ref_start.0)?).ok()?;
    let kind = classify_canonical_event(full_ref_seq, canonical_pos0, &ref_allele, &alt_allele);
    let alt_len_i64 = i64::try_from(alt_allele.len()).ok()?;
    let ref_len_i64 = i64::try_from(ref_allele.len()).ok()?;
    let sv_len = i32::try_from(alt_len_i64.checked_sub(ref_len_i64)?).ok()?;

    Some(AlignedSvEvent {
        pos,
        ref_allele,
        alt_allele,
        kind,
        sv_len,
        edit_distance: event_edit_distance,
        score: total_fwd_score,
    })
}

/// Aligns `contig` globally against `ref_seq` into a canonical [`AlignedSvEvent`].
///
/// Performs exact outer common prefix/suffix trimming, banded two-piece convex-affine DP,
/// and `Tan et al. (2015)` canonical 5' left-alignment. Returns `None` on invalid config,
/// empty/identical/non-DNA inputs, coordinate overflow, or exceeded `max_seq_len`/`max_dp_cells`.
#[must_use]
pub fn align_contig_to_ref(
    ref_seq: &[u8],
    ref_start: Pos1,
    contig: &[u8],
    config: &SvAlignConfig,
) -> Option<AlignedSvEvent> {
    align_contig_to_ref_with_caps(ref_seq, ref_start, contig, config, None, None)
}

#[must_use]
pub(crate) fn align_contig_to_ref_with_caps(
    ref_seq: &[u8],
    ref_start: Pos1,
    contig: &[u8],
    config: &SvAlignConfig,
    sv_caps: Option<&crate::counters::SvCapTelemetry>,
    locus: Option<&str>,
) -> Option<AlignedSvEvent> {
    align_window_with_full_ref(
        ref_seq, ref_start, 0, ref_seq, contig, config, sv_caps, locus,
    )
}

/// Aligns an anchored sub-window `contig` while left-aligning across `full_ref_seq`.
///
/// Aligns `contig` between 1-based inclusive bounds `[anchor_left, anchor_right_end]` inside
/// `full_ref_seq` (starting at `full_ref_start`), retaining upstream `full_ref_seq` for 5'
/// repeat roll-back. Returns `None` on out-of-bounds anchors or wildtype/invalid inputs.
#[must_use]
pub fn align_anchored_contig_to_ref(
    full_ref_seq: &[u8],
    full_ref_start: Pos1,
    contig: &[u8],
    anchor_left: Pos1,
    anchor_right_end: Pos1,
    config: &SvAlignConfig,
) -> Option<AlignedSvEvent> {
    align_anchored_contig_to_ref_with_caps(
        full_ref_seq,
        full_ref_start,
        contig,
        anchor_left,
        anchor_right_end,
        config,
        None,
        None,
    )
}

#[must_use]
pub(crate) fn align_anchored_contig_to_ref_with_caps(
    full_ref_seq: &[u8],
    full_ref_start: Pos1,
    contig: &[u8],
    anchor_left: Pos1,
    anchor_right_end: Pos1,
    config: &SvAlignConfig,
    sv_caps: Option<&crate::counters::SvCapTelemetry>,
    locus: Option<&str>,
) -> Option<AlignedSvEvent> {
    if full_ref_start.0 == 0
        || anchor_left.0 < full_ref_start.0
        || anchor_right_end.0 < anchor_left.0
    {
        return None;
    }
    let start_off = usize::try_from(anchor_left.0.checked_sub(full_ref_start.0)?).ok()?;
    let end_off_inclusive =
        usize::try_from(anchor_right_end.0.checked_sub(full_ref_start.0)?).ok()?;
    let end_off_exclusive = end_off_inclusive.checked_add(1)?;
    let window_ref = full_ref_seq.get(start_off..end_off_exclusive)?;
    align_window_with_full_ref(
        full_ref_seq,
        full_ref_start,
        start_off,
        window_ref,
        contig,
        config,
        sv_caps,
        locus,
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Verbatim `GRCh38.d1.vd1.fa` `chr13:28033853-28034320` (`468 bp`, *FLT3* exons 14-15)
    /// reference slice from `m0_itd_calr.json`.
    const FLT3_REF_START1: Pos1 = Pos1(28_033_853);
    const FLT3_REF_SEQ: &[u8] = b"GCATCTTTGTTGCTGTCCTTCCACTATACTGTACCTTTCAGCATTTTGACGGCAACCTGGATTGAGACTCCTGTTTTGCTAATTCCATAAGCTGTTGCGTTCATCACTTTTCCAAAAGCACCTGATCCTAGTACCTTCCCTGCAAAGACAAATGGTGAGTACGTGCATTTTAAAGATTTTCCAATGGAAAAGAAATGCTGCAGAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTACCATCTGTAGCTGGCTTTCATACCTAAATTGCTTCAGAGATGAAATGATGAGTCAGTTAGGAATAGGCAGTTCTGCAGATAGAGGAAAGAATAATGAATTTTTACCTTTGCTTTTACCTTTTTGTACTTGTGACAAA";

    /// Verbatim `GRCh38.d1.vd1.fa` `chr19:12943650-12943938` (`289 bp`, *CALR* exon 9)
    /// reference slice from `C06-D4 SRR30868984` (`m0_itd_calr.json`).
    const CALR_REF_START1: Pos1 = Pos1(12_943_650);
    const CALR_REF_SEQ: &[u8] = b"TGATGTCGGGGGCGGGCAGGGCTGGCAGGGGGCAAGGCCCTGAGGTGTGTGCTCTGCCTGCAGGCAGCAGAGAAACAAATGAAGGACAAACAGGACGAGGAGCAGAGGCTTAAGGAGGAGGAAGAAGACAAGAAACGCAAAGAGGAGGAGGAGGCAGAGGACAAGGAGGATGATGAGGACAAAGATGAGGATGAGGAGGATGAGGAGGACAAGGAGGAAGATGAGGAGGAAGATGTCCCCGGCCAGGCCAAGGACGAGCTGTAGAGAGGCCTGCCTCCAGGGCTGGACT";

    /// Verbatim `GRCh38.d1.vd1.fa` `chr21:45108616-45108916` (`301 bp`) reference slice and
    /// `HG002_GRCh38_v5.0q_stvar.vcf.gz` truth deletion (`chr21:45108716`, `-64 bp` in TRF)
    /// from `m0_sink_dup.json` (`hg002_trf_truth_sv_tp`).
    const HG002_TRF_START1: Pos1 = Pos1(45_108_616);
    const HG002_TRF_REF_SEQ: &[u8] = b"CTTCCAACCACCACACCCACATCCCTAAACCTAGGGGTTTAAATTTAGGTAACACACCTAGGGCTTGTTAAATTTAGGTAGTTTCCACACTTCGACCTTTTTTCTTAGGATGGCTCTGTATTCATTATGGATTTCATAAGTCACATGGCTGGAAGGTACCTGATATTCTTAGGATGGCTCTGTATTCATTATGGATTTCATAAGTCACATGGCTGGAAGGTACCTGATACAGATTAAACACAGAATTTAGTTAGGATAGCATTCTGTCTTTGAAGGCTGTGTGATTGCAGCCCAGGCCAAG";
    const HG002_TRF_TRUTH_POS1: Pos1 = Pos1(45_108_716);
    const HG002_TRF_TRUTH_REF: &[u8] =
        b"TTTCTTAGGATGGCTCTGTATTCATTATGGATTTCATAAGTCACATGGCTGGAAGGTACCTGATA";
    const HG002_TRF_TRUTH_ALT: &[u8] = b"T";

    /// Builds the exact mutant *FLT3*-ITD haplotype from `m0_itd_calr.json` molecular definition
    /// (`dup_start1..=dup_end1` + `spacer`).
    fn build_flt3_itd_contig(dup_start1: u32, dup_end1: u32, spacer: &[u8]) -> Vec<u8> {
        let ds0 = (dup_start1 - FLT3_REF_START1.0) as usize;
        let de0 = (dup_end1 - FLT3_REF_START1.0 + 1) as usize;
        let mut out = Vec::with_capacity(FLT3_REF_SEQ.len() + (de0 - ds0) + spacer.len());
        out.extend_from_slice(&FLT3_REF_SEQ[..de0]);
        out.extend_from_slice(spacer);
        out.extend_from_slice(&FLT3_REF_SEQ[ds0..de0]);
        out.extend_from_slice(&FLT3_REF_SEQ[de0..]);
        out
    }

    fn reconstruct_from_vcf_event(ref_seq: &[u8], ref_start: Pos1, ev: &AlignedSvEvent) -> Vec<u8> {
        let off = (ev.pos.0 - ref_start.0) as usize;
        let mut recon = Vec::new();
        recon.extend_from_slice(&ref_seq[..off]);
        recon.extend_from_slice(&ev.alt_allele);
        recon.extend_from_slice(&ref_seq[off + ev.ref_allele.len()..]);
        recon
    }

    /// Real-data provenance:
    /// All 5 missed clinical `C08-D3` AML *FLT3*-ITDs from `m0_itd_calr.json`:
    /// - `SRR15006484` `57 bp` (`chr13:28034126-28034182`, `0 bp` spacer, `1 bp` microhomology)
    /// - `SRR15006504` `69 bp` (`chr13:28034116-28034182` `67 bp` dup + `"GG"` spacer)
    /// - `SRR15006376` `75 bp` (`chr13:28034082-28034153` `72 bp` dup + `"CAT"` spacer)
    /// - `SRR15006376` `126 bp` (`chr13:28034055-28034179` `125 bp` dup + `"G"` spacer)
    /// - `SRR15006376` `213 bp` (`chr13:28033947-28034152` `206 bp` dup + `"CGGGGGT"` spacer)
    #[test]
    fn canonical_alignment_all_five_c08_d3_flt3_itds_full_and_anchored() {
        struct ItdAlignCase {
            label: &'static str,
            ds1: u32,
            de1: u32,
            spacer: &'static [u8],
            exp_len: i32,
            exp_pos1: u32,
            exp_ref: &'static [u8],
            verbatim_mut_read: &'static [u8],
        }

        let cases: [ItdAlignCase; 5] = [
            ItdAlignCase {
                label: "SRR15006484_57bp",
                ds1: 28_034_126,
                de1: 28_034_182,
                spacer: b"",
                exp_len: 57,
                exp_pos1: 28_034_124,
                exp_ref: b"A",
                verbatim_mut_read: b"ACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGG",
            },
            ItdAlignCase {
                label: "SRR15006504_69bp",
                ds1: 28_034_116,
                de1: 28_034_182,
                spacer: b"GG",
                exp_len: 69,
                exp_pos1: 28_034_115,
                exp_ref: b"T",
                verbatim_mut_read: b"CGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTGGGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTACCATCTGTAGCTGGCTTTCATACCTAAATTGCTTCAGAGATG",
            },
            ItdAlignCase {
                label: "SRR15006376_75bp",
                ds1: 28_034_082,
                de1: 28_034_153,
                spacer: b"CAT",
                exp_len: 75,
                exp_pos1: 28_034_081,
                exp_ref: b"C",
                verbatim_mut_read: b"AAATGCTGCAGAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTCATCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAG",
            },
            ItdAlignCase {
                label: "SRR15006376_126bp",
                ds1: 28_034_055,
                de1: 28_034_179,
                spacer: b"G",
                exp_len: 126,
                exp_pos1: 28_034_054,
                exp_ref: b"A",
                verbatim_mut_read: b"AAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCGGAAACATTTGGCACATTCCATTCTTACCA",
            },
            ItdAlignCase {
                label: "SRR15006376_213bp",
                ds1: 28_033_947,
                de1: 28_034_152,
                spacer: b"CGGGGGT",
                exp_len: 213,
                exp_pos1: 28_033_946,
                exp_ref: b"G",
                verbatim_mut_read: b"CCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGCGGGGGTTTGCGTTCATCACTTTTCCAAAAGCACCTGATCCTAGTACCTTCCCTGCAAAGACAAATGGTGAGTACGTGCATTTTAAAGATTTTCCAATGGAAAAGA",
            },
        ];

        for c in cases {
            let (label, ds1, de1, spacer, exp_len, exp_pos1, exp_ref, verbatim_mut_read) = (
                c.label,
                c.ds1,
                c.de1,
                c.spacer,
                c.exp_len,
                c.exp_pos1,
                c.exp_ref,
                c.verbatim_mut_read,
            );
            let contig = build_flt3_itd_contig(ds1, de1, spacer);
            // Confirm verbatim CRAM read is an exact substring of the mutant haplotype!
            assert!(
                contig
                    .windows(verbatim_mut_read.len())
                    .any(|w| w == verbatim_mut_read),
                "{label}: verbatim CRAM mutant read must occur inside mutant contig"
            );

            let ev = align_contig_to_ref(
                FLT3_REF_SEQ,
                FLT3_REF_START1,
                &contig,
                &DEFAULT_SV_ALIGN_CONFIG,
            )
            .expect(label);

            assert_eq!(ev.pos, Pos1(exp_pos1), "{label}: canonical Pos1");
            assert_eq!(ev.ref_allele, exp_ref, "{label}: canonical REF");
            assert_eq!(
                ev.alt_allele.len(),
                1 + (exp_len as usize),
                "{label}: canonical ALT length"
            );
            assert_eq!(ev.kind, SvEventKind::TandemDuplication, "{label}: kind");
            assert_eq!(ev.sv_len, exp_len, "{label}: sv_len");
            assert_eq!(ev.edit_distance, exp_len as u32, "{label}: edit_distance");
            assert_eq!(
                ev.score,
                (FLT3_REF_SEQ.len() as i32) * 2 - 24,
                "{label}: 2-piece convex-affine flat o2=24 score"
            );
            assert_eq!(
                reconstruct_from_vcf_event(FLT3_REF_SEQ, FLT3_REF_START1, &ev),
                contig,
                "{label}: VCF allele splicing must reconstruct exact mutant contig"
            );

            // Also verify `align_anchored_contig_to_ref` on a tight `k=31` DBG bubble sub-contig
            // whose `anchor_left` starts INSIDE the duplicated repeat (`de1 - 20`), proving 5'
            // left-alignment rolls upstream past `anchor_left` using `full_ref_seq`!
            let sub_left1 = de1 - 20;
            let sub_right1 = de1 + 31;
            let sub_start0 = (sub_left1 - FLT3_REF_START1.0) as usize;
            let sub_end0_in_contig =
                (sub_right1 - FLT3_REF_START1.0 + 1) as usize + (exp_len as usize);
            let sub_contig = &contig[sub_start0..sub_end0_in_contig];
            let sub_ev = align_anchored_contig_to_ref(
                FLT3_REF_SEQ,
                FLT3_REF_START1,
                sub_contig,
                Pos1(sub_left1),
                Pos1(sub_right1),
                &DEFAULT_SV_ALIGN_CONFIG,
            )
            .expect("anchored sub-contig");
            assert_eq!(sub_ev.pos, ev.pos, "{label}: anchored sub-contig Pos1");
            assert_eq!(
                sub_ev.ref_allele, ev.ref_allele,
                "{label}: anchored sub-contig REF"
            );
            assert_eq!(
                sub_ev.alt_allele, ev.alt_allele,
                "{label}: anchored sub-contig ALT"
            );
            assert_eq!(sub_ev.kind, SvEventKind::TandemDuplication);
        }
    }

    /// Real-data provenance:
    /// `C08-D3 SRR15006376` `126 bp` *FLT3*-ITD (`chr13:28034055-28034179` + `"G"` spacer)
    /// and verbatim intra-copy point substitution (`SRR15006376.1141173`, `chr13:28034120 T>G`)
    /// from `m0_itd_calr.json`.
    #[test]
    fn convex_affine_dp_isolates_126bp_itd_with_flanking_and_intracopy_mismatches() {
        let base_contig = build_flt3_itd_contig(28_034_055, 28_034_179, b"G");

        // Case 1: Flanking SNV 35 bp upstream (`chr13:28034020 A>G`) forces non-empty `ref_mid`
        // & `alt_mid` through 5-state Gotoh `I2` DP + `extract_dominant_edit_cluster`.
        let mut flank_snv_contig = base_contig.clone();
        let upstream_off = (28_034_020 - FLT3_REF_START1.0) as usize;
        flank_snv_contig[upstream_off] = if flank_snv_contig[upstream_off] == b'A' {
            b'G'
        } else {
            b'A'
        };
        let ev_flank = align_contig_to_ref(
            FLT3_REF_SEQ,
            FLT3_REF_START1,
            &flank_snv_contig,
            &DEFAULT_SV_ALIGN_CONFIG,
        )
        .expect("126bp ITD + upstream flanking SNV");
        assert_eq!(ev_flank.pos, Pos1(28_034_054));
        assert_eq!(ev_flank.ref_allele, b"A");
        assert_eq!(ev_flank.alt_allele.len(), 127);
        assert_eq!(ev_flank.kind, SvEventKind::TandemDuplication);
        assert_eq!(ev_flank.sv_len, 126);
        assert_eq!(ev_flank.edit_distance, 126); // recomputed on emitted 126I event (1X stripped)

        // Case 2: Verbatim intra-copy `chr13:28034120 T>G` from `SRR15006376.1141173` (`CCATTTGAGAGCATATTC`).
        let mut intracopy_contig = base_contig;
        let snv_off = (28_034_120 - FLT3_REF_START1.0) as usize;
        assert_eq!(intracopy_contig[snv_off], b'T');
        intracopy_contig[snv_off] = b'G';
        let ev_intra = align_contig_to_ref(
            FLT3_REF_SEQ,
            FLT3_REF_START1,
            &intracopy_contig,
            &DEFAULT_SV_ALIGN_CONFIG,
        )
        .expect("126bp ITD + intra-copy mismatch");
        assert_eq!(ev_intra.kind, SvEventKind::TandemDuplication);
        assert_eq!(ev_intra.sv_len, 126);
        assert_eq!(ev_intra.alt_allele.len(), 127);
    }

    /// Real-data provenance:
    /// - `C06-D4 SRR30868984` Type-1 *CALR* `52D` (`SRR30868984.322329`, `pos=12943696`, `55M52D95M`);
    /// - `C08-D3 SRR15006418` *FLT3* `-3 bp` deletion (`SRR15006418.5741329`, `chr13:28034137 GAAA>G`);
    /// - `GIAB HG002 v5.0q` tandem-repeat truth deletion (`chr21:45108716`, `-64 bp`, `m0_sink_dup.json`).
    #[test]
    fn canonical_alignment_calr_52d_flt3_3d_and_hg002_trf_64d() {
        // 1. Verbatim CALR 52D read `SRR30868984.322329` (`pos = 12943696`, `55M52D95M`, 150 bp)
        const CALR_MUT_READ: &[u8] = b"GTGTGCTCTGCCTGCAGGCAGCAGAGAAACAAATGAAGGACAAACAGGACGAGGAGCAGAGGACAAGGAGGATGATGAGGACAAAGATGAGGATGAGGAGGATGAGGAGGACAAGGAGGAAGATGAGGAGGAAGATGTCCCCGGCCAGGC";
        let calr_ev = align_anchored_contig_to_ref(
            CALR_REF_SEQ,
            CALR_REF_START1,
            CALR_MUT_READ,
            Pos1(12_943_696),
            Pos1(12_943_696 + 55 + 52 + 95 - 1),
            &DEFAULT_SV_ALIGN_CONFIG,
        )
        .expect("CALR 52D");
        assert_eq!(calr_ev.pos, Pos1(12_943_750));
        assert_eq!(calr_ev.ref_allele.len(), 53);
        assert_eq!(calr_ev.alt_allele, b"A");
        assert_eq!(calr_ev.kind, SvEventKind::Deletion);
        assert_eq!(calr_ev.sv_len, -52);
        assert_eq!(calr_ev.edit_distance, 52);

        // Also exercise 5-state DP D2 deletion traceback when a distant mismatch (`SRR30868984.972623`
        // carries trailing `...CCAGGG` vs ref `...CCAGGC` at read byte 149!) prevents outer suffix trim!
        const CALR_MUT_READ_WITH_3PRIME_SNV: &[u8] = b"GTGTGCTCTGCCTGCAGGCAGCAGAGAAACAAATGAAGGACAAACAGGACGAGGAGCAGAGGACAAGGAGGATGATGAGGACAAAGATGAGGATGAGGAGGATGAGGAGGACAAGGAGGAAGATGAGGAGGAAGATGTCCCCGGCCAGGG";
        let calr_dp_ev = align_anchored_contig_to_ref(
            CALR_REF_SEQ,
            CALR_REF_START1,
            CALR_MUT_READ_WITH_3PRIME_SNV,
            Pos1(12_943_696),
            Pos1(12_943_696 + 55 + 52 + 95 - 1),
            &DEFAULT_SV_ALIGN_CONFIG,
        )
        .expect("CALR 52D + 3' mismatch");
        assert_eq!(calr_dp_ev.pos, Pos1(12_943_750));
        assert_eq!(calr_dp_ev.ref_allele, calr_ev.ref_allele);
        assert_eq!(calr_dp_ev.alt_allele, b"A");
        assert_eq!(calr_dp_ev.kind, SvEventKind::Deletion);
        assert_eq!(calr_dp_ev.sv_len, -52);
        assert_eq!(calr_dp_ev.edit_distance, 52); // recomputed on emitted 52D event (1X stripped)

        // 2. Verbatim FLT3 -3 bp deletion read `SRR15006418.5741329` (`pos = 28034048`, `90M3D11M`)
        //    sliced inside `FLT3_REF_SEQ` (`28034050..=28034151`): Exercises piece-1 (`D1`) deletion!
        const FLT3_DEL3_READ_FROM_28034050: &[u8] =
            b"CTGCAGAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGTCAACGTAGAA";
        let del3_ev = align_anchored_contig_to_ref(
            FLT3_REF_SEQ,
            FLT3_REF_START1,
            FLT3_DEL3_READ_FROM_28034050,
            Pos1(28_034_050),
            Pos1(28_034_151),
            &DEFAULT_SV_ALIGN_CONFIG,
        )
        .expect("FLT3 3D");
        assert_eq!(del3_ev.pos, Pos1(28_034_137));
        assert_eq!(del3_ev.ref_allele, b"GAAA");
        assert_eq!(del3_ev.alt_allele, b"G");
        assert_eq!(del3_ev.kind, SvEventKind::Deletion);
        assert_eq!(del3_ev.sv_len, -3);
        assert_eq!(del3_ev.edit_distance, 3);

        // 3. GIAB HG002 v5.0q TRF 64 bp deletion (`chr21:45108716`, `m0_sink_dup.json`)
        let trf_off = (HG002_TRF_TRUTH_POS1.0 - HG002_TRF_START1.0) as usize;
        let mut trf_contig = Vec::new();
        trf_contig.extend_from_slice(&HG002_TRF_REF_SEQ[..trf_off]);
        trf_contig.extend_from_slice(HG002_TRF_TRUTH_ALT);
        trf_contig.extend_from_slice(&HG002_TRF_REF_SEQ[trf_off + HG002_TRF_TRUTH_REF.len()..]);

        let trf_ev = align_contig_to_ref(
            HG002_TRF_REF_SEQ,
            HG002_TRF_START1,
            &trf_contig,
            &DEFAULT_SV_ALIGN_CONFIG,
        )
        .expect("HG002 TRF 64D");
        assert_eq!(trf_ev.pos, HG002_TRF_TRUTH_POS1);
        assert_eq!(trf_ev.ref_allele, HG002_TRF_TRUTH_REF);
        assert_eq!(trf_ev.alt_allele, HG002_TRF_TRUTH_ALT);
        assert_eq!(trf_ev.kind, SvEventKind::Deletion);
        assert_eq!(trf_ev.sv_len, -64);
        assert_eq!(trf_ev.edit_distance, 64);
    }

    /// Real-data provenance:
    /// - `HG002` `chr21:16828334-16828434` Complex `TCTTTTA -> CTTTTAC` (`1D + 9= + 1I` in `HISEQ1:93:H2YHMBCXX:1:1202:4885:65292`, `m0_sink_dup.json`);
    /// - `Issue #234` `chr1:33944-34144` real GRCh38 subtelomeric sequence used to test local
    ///   [`SvEventKind::Inversion`] and non-tandem [`SvEventKind::Insertion`].
    #[test]
    fn complex_delins_local_inversion_and_non_tandem_insertion() {
        const HG002_COMPLEX_REF: &[u8] = b"ATATCCATGCTTTTCCTTCCTGCTGGCCCTCAGTCTGGTCTTCTGTGTTTTCTTTTACTCCAAACAACATCACCACGTATATGCCGATGAAAAACCCATAT";
        // Verbatim suffix of read `HISEQ1:93:H2YHMBCXX:1:1202:4885:65292` (`232M1D9M1I8M`, 65 bp)
        // spanning `16828334..=16828398` (`47M + 1D + 9M + 1I + 8M` -> `65 bp` read vs `65 bp` ref).
        const HG002_COMPLEX_READ_SLICE: &[u8] =
            b"ATATCCATGCTTTTCCTTCCTGCTGGCCCTCAGTCTGGTCTTCTGTGTTTCTTTTACCTCCAAAC";
        let comp_ev = align_anchored_contig_to_ref(
            HG002_COMPLEX_REF,
            Pos1(16_828_334),
            HG002_COMPLEX_READ_SLICE,
            Pos1(16_828_334),
            Pos1(16_828_398),
            &DEFAULT_SV_ALIGN_CONFIG,
        )
        .expect("HG002 Complex 1D+9M+1I");
        assert_eq!(comp_ev.pos, Pos1(16_828_384));
        assert_eq!(comp_ev.ref_allele, b"TCTTTTA");
        assert_eq!(comp_ev.alt_allele, b"CTTTTAC");
        assert_eq!(comp_ev.kind, SvEventKind::Complex);
        assert_eq!(comp_ev.sv_len, 0);
        assert_eq!(comp_ev.edit_distance, 2);

        // Local inversion inside real GRCh38 `chr1:33944-34144` (`m0_sink_dup.json`).
        // Note: `CHR1_REF[60..62] == b"TA"` and `CHR1_REF[98..100] == b"TA"` are self-reverse-complementary
        // (`revcomp("TA") == "TA"`), so inverting `[60..100]` yields the parsimonious 36 bp `[62..98]` inversion!
        const CHR1_REF: &[u8] = b"GGTTCAAAGTCTTTGCTATTGTGAATACTGCCACAATAAACATACATGTGCATGTGTCTTTATAGTAGCACGATTTATAATCCTTTGGGTATATACCCTAAGACCTGGGACGCATTTAAAGCAGTGTGTAAAGAGACATTTATAGCACTAAATGCCCACAAGAGACCTCTGCCTGAGAACGTGGGTTTCAGCCTAAGAGTT";
        let mut inv_contig = CHR1_REF.to_vec();
        reverse_complement(&mut inv_contig[60..100]);
        let inv_ev = align_contig_to_ref(
            CHR1_REF,
            Pos1(33_944),
            &inv_contig,
            &DEFAULT_SV_ALIGN_CONFIG,
        )
        .expect("local inversion");
        assert_eq!(inv_ev.kind, SvEventKind::Inversion);
        assert_eq!(inv_ev.pos, Pos1(33_944 + 62));
        assert_eq!(inv_ev.sv_len, 36);
        assert_eq!(inv_ev.ref_allele, &CHR1_REF[62..98]);
        assert_eq!(inv_ev.alt_allele, &inv_contig[62..98]);

        // Non-tandem sequence insertion: real *CALR* exon-9 25 bp slice inserted into *FLT3* exon-14
        // (with a flanking 3' substitution so `I1`/`I2` horizontal DP states are also traversed).
        let mut ins_contig = Vec::new();
        ins_contig.extend_from_slice(&FLT3_REF_SEQ[..120]);
        ins_contig.extend_from_slice(&CALR_REF_SEQ[40..65]); // 25 bp non-homologous human CALR sequence
        ins_contig.extend_from_slice(&FLT3_REF_SEQ[120..]);
        let last_idx = ins_contig.len() - 25;
        ins_contig[last_idx] = if ins_contig[last_idx] == b'A' {
            b'G'
        } else {
            b'A'
        };
        let ins_ev = align_contig_to_ref(
            FLT3_REF_SEQ,
            FLT3_REF_START1,
            &ins_contig,
            &DEFAULT_SV_ALIGN_CONFIG,
        )
        .expect("non-tandem insertion");
        assert_eq!(ins_ev.kind, SvEventKind::Insertion);
        assert_eq!(ins_ev.sv_len, 25);
        assert_eq!(ins_ev.edit_distance, 25);
    }

    /// Real-data provenance:
    /// Verbatim `GRCh38.d1.vd1.fa` *FLT3* (`chr13:28033853-28034320`) and *CALR*
    /// (`chr19:12943650-12943938`) reference slices from `m0_itd_calr.json`.
    #[test]
    fn boundary_pos1_safety_caps_and_invalid_inputs_return_none() {
        // 1. Empty, Pos1(0), identical wildtype, non-DNA byte, and coordinate overflow -> None.
        assert!(
            align_contig_to_ref(b"", Pos1(1), FLT3_REF_SEQ, &DEFAULT_SV_ALIGN_CONFIG).is_none()
        );
        assert!(
            align_contig_to_ref(FLT3_REF_SEQ, Pos1(1), b"", &DEFAULT_SV_ALIGN_CONFIG).is_none()
        );
        assert!(align_contig_to_ref(
            FLT3_REF_SEQ,
            Pos1(0),
            FLT3_REF_SEQ,
            &DEFAULT_SV_ALIGN_CONFIG
        )
        .is_none());
        assert!(align_contig_to_ref(
            FLT3_REF_SEQ,
            Pos1(1),
            FLT3_REF_SEQ,
            &DEFAULT_SV_ALIGN_CONFIG
        )
        .is_none());

        let mut bad_dna = FLT3_REF_SEQ[..80].to_vec();
        bad_dna[10] = b'X';
        assert!(align_contig_to_ref(
            &FLT3_REF_SEQ[..80],
            Pos1(1),
            &bad_dna,
            &DEFAULT_SV_ALIGN_CONFIG
        )
        .is_none());
        assert!(align_contig_to_ref(
            &FLT3_REF_SEQ[..80],
            Pos1(u32::MAX - 10),
            &FLT3_REF_SEQ[..70],
            &DEFAULT_SV_ALIGN_CONFIG
        )
        .is_none());

        // 2. Oversized `max_seq_len` and `max_dp_cells` cap-exceeded -> None without allocation panic.
        let small_seq_cap = SvAlignConfig {
            max_seq_len: 100,
            ..SvAlignConfig::default()
        };
        assert!(align_contig_to_ref(
            FLT3_REF_SEQ,
            FLT3_REF_START1,
            &FLT3_REF_SEQ[..90],
            &small_seq_cap
        )
        .is_none());

        let tight_cell_cap = SvAlignConfig {
            band_width: MIN_BAND_WIDTH,
            max_dp_cells: 512, // 200 rows * 513 cols = 102,600 > 512 -> cleanly returns None
            ..SvAlignConfig::default()
        };
        assert!(align_contig_to_ref(
            &FLT3_REF_SEQ[..200],
            Pos1(1),
            &CALR_REF_SEQ[..200],
            &tight_cell_cap
        )
        .is_none());

        // 3. Config validation edge cases.
        for bad_cfg in [
            SvAlignConfig {
                scoring: ConvexAffineScoring {
                    match_score: 0,
                    ..DEFAULT_CONVEX_AFFINE_SCORING
                },
                ..DEFAULT_SV_ALIGN_CONFIG
            },
            SvAlignConfig {
                scoring: ConvexAffineScoring {
                    mismatch_penalty: -1,
                    ..DEFAULT_CONVEX_AFFINE_SCORING
                },
                ..DEFAULT_SV_ALIGN_CONFIG
            },
            SvAlignConfig {
                scoring: ConvexAffineScoring {
                    gap_open1: MAX_SCORE_PARAM + 1,
                    ..DEFAULT_CONVEX_AFFINE_SCORING
                },
                ..DEFAULT_SV_ALIGN_CONFIG
            },
            SvAlignConfig {
                band_width: MIN_BAND_WIDTH - 1,
                ..DEFAULT_SV_ALIGN_CONFIG
            },
            SvAlignConfig {
                max_seq_len: 0,
                ..DEFAULT_SV_ALIGN_CONFIG
            },
            SvAlignConfig {
                max_seq_len: HARD_MAX_SEQ_LEN + 1,
                ..DEFAULT_SV_ALIGN_CONFIG
            },
            SvAlignConfig {
                max_dp_cells: 0,
                ..DEFAULT_SV_ALIGN_CONFIG
            },
            SvAlignConfig {
                max_dp_cells: HARD_MAX_DP_CELLS + 1,
                ..DEFAULT_SV_ALIGN_CONFIG
            },
        ] {
            assert!(bad_cfg.validate().is_err());
            assert!(align_contig_to_ref(
                &FLT3_REF_SEQ[..60],
                Pos1(1),
                &FLT3_REF_SEQ[..50],
                &bad_cfg
            )
            .is_none());
        }

        // 4. Deletion right at `off == 0` (`Pos1(1)`) uses VCF 3'-padding base cleanly, and
        //    5' left-alignment halts safely at `Pos1(1)` and at `'N'` reference bases.
        let ref_slice = &FLT3_REF_SEQ[..60];
        let del_at_start = &FLT3_REF_SEQ[5..60];
        let ev_pos1 =
            align_contig_to_ref(ref_slice, Pos1(1), del_at_start, &DEFAULT_SV_ALIGN_CONFIG)
                .expect("deletion at Pos1(1)");
        assert_eq!(ev_pos1.pos, Pos1(1));
        assert_eq!(ev_pos1.ref_allele, &FLT3_REF_SEQ[..6]);
        assert_eq!(ev_pos1.alt_allele, &FLT3_REF_SEQ[5..6]);
        assert_eq!(ev_pos1.kind, SvEventKind::Deletion);

        let mut ref_with_n = FLT3_REF_SEQ[80..180].to_vec();
        ref_with_n[20] = b'N';
        let mut contig_after_n = ref_with_n.clone();
        contig_after_n.remove(21);
        let ev_n = align_contig_to_ref(
            &ref_with_n,
            Pos1(100),
            &contig_after_n,
            &DEFAULT_SV_ALIGN_CONFIG,
        )
        .expect("N boundary");
        assert!(ev_n.pos.0 >= 120);

        // 5. Out-of-bounds anchored coordinates return None cleanly.
        assert!(align_anchored_contig_to_ref(
            FLT3_REF_SEQ,
            Pos1(100),
            &FLT3_REF_SEQ[..30],
            Pos1(99),
            Pos1(128),
            &DEFAULT_SV_ALIGN_CONFIG
        )
        .is_none());
        assert!(align_anchored_contig_to_ref(
            FLT3_REF_SEQ,
            Pos1(100),
            &FLT3_REF_SEQ[..30],
            Pos1(130),
            Pos1(120),
            &DEFAULT_SV_ALIGN_CONFIG
        )
        .is_none());
        assert!(align_anchored_contig_to_ref(
            FLT3_REF_SEQ,
            Pos1(100),
            &FLT3_REF_SEQ[..30],
            Pos1(100),
            Pos1(100 + FLT3_REF_SEQ.len() as u32),
            &DEFAULT_SV_ALIGN_CONFIG
        )
        .is_none());
    }

    /// Real-data provenance:
    /// - `GIAB HG002` cis-phased 2-SNV haplotype `chr21:13034983 G>A + 13035105 C>T` (`121 bp`
    ///   apart, `D00360:95:H2YWMBCXX:2:2211:17817:6619`, `m0_sink_dup.json`);
    /// - `C08-D3 SRR15006484` `57 bp` *FLT3*-ITD (`chr13:28034126-28034182`) and `SRR15006504`
    ///   `69 bp` *FLT3*-ITD (`67 bp` dup + `"GG"` spacer) from `m0_itd_calr.json`;
    /// - `Issue #234` `GRCh38` `chr1:33944-34144` subtelomeric reference slice (`m0_sink_dup.json`).
    #[test]
    fn cis_phased_2snv_cis_linked_itd_del_upstream_spacer_and_neutral_n_inversion() {
        // 1. MAJOR #8(a): Cis-phased 2-SNV haplotype (`chr21:13034983 G>A + 13035105 C>T`, 121 bp apart)
        //    MUST preserve both phased SNVs rather than silently dropping `C>T`.
        const CHR21_REF_START1: Pos1 = Pos1(13_034_858);
        const CHR21_REF: &[u8] = b"TTTTTTTTTGAGATGGAGTCTGCTCTGTCGGCCAGGCTGGAGTGCAGTGGCACGATCTCGGCTCACTGCAAGCTCTGCAACCCGGATTCACGACATTCTCACGCCTCAGCCTCCCGAGTAGCTGGGACTACAGGTGCCTGCCACCACGACAGGCTACTTTTGTTTTTGTATTTTTAGTAGAGACGGGGTTTCACCGTGTAGCCAGGATGGTCTCCATCTCCTGACCTTGTGACCTGCCCACCTCGGCCTCCCAAAGTGCTGGGATTACAGGCGTGAGCCACTGCACCCGGCCTGCGTTTGTTAAAAAACAAAGAATCTCACAGCACAAAGAGTGTCACTTAATATATGCAAATTTTAAAACAACAACAACAACAAAGTAGGTGTTCTGGGGATCCTGGGAT";
        let mut phased_2snv_contig = CHR21_REF.to_vec();
        phased_2snv_contig[13_034_983 - 13_034_858] = b'A';
        phased_2snv_contig[13_035_105 - 13_034_858] = b'T';

        let ev_2snv = align_contig_to_ref(
            CHR21_REF,
            CHR21_REF_START1,
            &phased_2snv_contig,
            &DEFAULT_SV_ALIGN_CONFIG,
        )
        .expect("cis-phased 2-SNV");
        assert_eq!(ev_2snv.pos, Pos1(13_034_983));
        assert_eq!(ev_2snv.ref_allele.len(), 123);
        assert_eq!(ev_2snv.alt_allele.len(), 123);
        assert_eq!(ev_2snv.kind, SvEventKind::Complex);
        assert_eq!(ev_2snv.sv_len, 0);
        assert_eq!(ev_2snv.edit_distance, 2);
        assert_eq!(
            reconstruct_from_vcf_event(CHR21_REF, CHR21_REF_START1, &ev_2snv),
            phased_2snv_contig,
            "cis-phased 2-SNV reconstruction must retain both G>A and C>T"
        );

        // 2. MAJOR #8(b): `57 bp` FLT3-ITD + `15 bp` cis-deletion `25 bp` downstream (+ isolated `1 bp`
        //    flanking mismatch `93 bp` upstream). Only the isolated `1 bp` flanking mismatch is stripped;
        //    both cis-linked indels are preserved and `edit_distance` is recomputed (`57 + 15 = 72`).
        let mut cis_itd_del = build_flt3_itd_contig(28_034_126, 28_034_182, b"");
        cis_itd_del[180] = if cis_itd_del[180] == b'A' { b'G' } else { b'A' };
        let del_start_in_contig = (28_034_182 - FLT3_REF_START1.0 + 1) as usize + 57 + 25;
        cis_itd_del.drain(del_start_in_contig..del_start_in_contig + 15);

        let ev_cis = align_contig_to_ref(
            FLT3_REF_SEQ,
            FLT3_REF_START1,
            &cis_itd_del,
            &DEFAULT_SV_ALIGN_CONFIG,
        )
        .expect("57bp ITD + 15bp cis-del");
        assert_eq!(ev_cis.kind, SvEventKind::Complex);
        assert_eq!(ev_cis.sv_len, 57 - 15);
        assert_eq!(ev_cis.edit_distance, 57 + 15);

        // 3. Upstream tandem-dup fallback (`0..=max_spacer`) on a 5'-halted 67 bp + `"GG"` 3'-spacer ITD.
        let ds0 = (28_034_116 - FLT3_REF_START1.0) as usize;
        let de0 = (28_034_182 - FLT3_REF_START1.0 + 1) as usize;
        let trunc_ref = &FLT3_REF_SEQ[ds0..];
        let mut copy2_with_5p_sub = FLT3_REF_SEQ[ds0..de0].to_vec();
        copy2_with_5p_sub[1] = if copy2_with_5p_sub[1] == b'A' {
            b'C'
        } else {
            b'A'
        };
        let mut upstream_spacer_contig = Vec::new();
        upstream_spacer_contig.extend_from_slice(&FLT3_REF_SEQ[ds0..de0]);
        upstream_spacer_contig.extend_from_slice(&copy2_with_5p_sub);
        upstream_spacer_contig.extend_from_slice(b"GG");
        upstream_spacer_contig.extend_from_slice(&FLT3_REF_SEQ[de0..]);

        let ev_up_sp = align_contig_to_ref(
            trunc_ref,
            Pos1(28_034_116),
            &upstream_spacer_contig,
            &DEFAULT_SV_ALIGN_CONFIG,
        )
        .expect("upstream 3'-spacer ITD");
        assert_eq!(ev_up_sp.kind, SvEventKind::TandemDuplication);
        assert_eq!(ev_up_sp.sv_len, 69);

        // 4. Neutral `'N'` scoring (`0`) and shared outer `'N'` trimming before emitting `Inversion`.
        const CHR1_REF: &[u8] = b"GGTTCAAAGTCTTTGCTATTGTGAATACTGCCACAATAAACATACATGTGCATGTGTCTTTATAGTAGCACGATTTATAATCCTTTGGGTATATACCCTAAGACCTGGGACGCATTTAAAGCAGTGTGTAAAGAGACATTTATAGCACTAAATGCCCACAAGAGACCTCTGCCTGAGAACGTGGGTTTCAGCCTAAGAGTT";
        let mut ref_n_inv = CHR1_REF.to_vec();
        ref_n_inv[61] = b'N';
        ref_n_inv[98] = b'N';
        // Wildtype with `'N'` produces `None`.
        assert!(align_contig_to_ref(
            &ref_n_inv,
            Pos1(33_944),
            &ref_n_inv,
            &DEFAULT_SV_ALIGN_CONFIG
        )
        .is_none());
        let mut contig_n_inv = ref_n_inv.clone();
        reverse_complement(&mut contig_n_inv[62..98]);
        let ev_n_inv = align_contig_to_ref(
            &ref_n_inv,
            Pos1(33_944),
            &contig_n_inv,
            &DEFAULT_SV_ALIGN_CONFIG,
        )
        .expect("outer-N trimmed inversion");
        assert_eq!(ev_n_inv.kind, SvEventKind::Inversion);
        assert_eq!(ev_n_inv.pos, Pos1(33_944 + 62));
        assert_eq!(ev_n_inv.sv_len, 36);
        assert!(!ev_n_inv.ref_allele.contains(&b'N'));
        assert!(!ev_n_inv.alt_allele.contains(&b'N'));
    }

    /// Real-data provenance:
    /// - Verbatim `GRCh38.d1.vd1.fa` *FLT3* (`chr13:28033853-28034320`, `468 bp`) and *CALR*
    ///   (`chr19:12943650-12943938`, `289 bp`) slices (`m0_itd_calr.json`), tiled to `~27.1 kbp`;
    /// - `Issue #234` `GRCh38` `chr1:33944-34144` subtelomeric reference slice (`m0_sink_dup.json`).
    #[test]
    fn max_score_param_27kbp_no_neg_inf_collision_and_short_inversion_gate() {
        // 1. MAJOR #9: `~27.1 kbp` divergent real human sequences at `MAX_SCORE_PARAM = 4,000`
        //    and `band_width = 256` (`~13.9M <= HARD_MAX_DP_CELLS = 16.77M` cells) stay well
        //    above `NEG_INF / 2` (`-536,870,912`) and never collide with the unreachable sentinel.
        let ref_27k = FLT3_REF_SEQ.repeat(58); // 27,144 bp
        let alt_27k = CALR_REF_SEQ.repeat(94); // 27,166 bp
        let extreme_cfg = SvAlignConfig {
            scoring: ConvexAffineScoring {
                match_score: 1,
                mismatch_penalty: ConvexAffineScoring::MAX_SCORE_PARAM,
                gap_open1: ConvexAffineScoring::MAX_SCORE_PARAM,
                gap_extend1: ConvexAffineScoring::MAX_SCORE_PARAM,
                gap_open2: ConvexAffineScoring::MAX_SCORE_PARAM,
                gap_extend2: ConvexAffineScoring::MAX_SCORE_PARAM,
            },
            band_width: MIN_BAND_WIDTH,
            max_seq_len: HARD_MAX_SEQ_LEN,
            max_dp_cells: HARD_MAX_DP_CELLS,
        };
        assert!(extreme_cfg.validate().is_ok());
        let ev_27k = align_contig_to_ref(&ref_27k, Pos1(1), &alt_27k, &extreme_cfg)
            .expect("27kbp alignment at MAX_SCORE_PARAM must not hit NEG_INF/2");
        assert!(ev_27k.score > NEG_INF / 2);

        // 2. MINOR #12: Short `10 bp` & `14 bp` inverted cores in `CHR1_REF` where subtracting
        //    `gap_open2` (`24`) leaves `rc_core.score - gap_open2 <= fwd_core.score` must NOT emit
        //    `SvEventKind::Inversion` with `score <= total_fwd_score`, whereas a `15 bp` inverted
        //    core (`CHR1_REF[16..31]`) where `rc_core.score - gap_open2 > fwd_core.score` emits
        //    `SvEventKind::Inversion` with `score > total_fwd_score`.
        const CHR1_REF: &[u8] = b"GGTTCAAAGTCTTTGCTATTGTGAATACTGCCACAATAAACATACATGTGCATGTGTCTTTATAGTAGCACGATTTATAATCCTTTGGGTATATACCCTAAGACCTGGGACGCATTTAAAGCAGTGTGTAAAGAGACATTTATAGCACTAAATGCCCACAAGAGACCTCTGCCTGAGAACGTGGGTTTCAGCCTAAGAGTT";
        let no_inv_cfg = SvAlignConfig {
            scoring: ConvexAffineScoring {
                gap_open2: 4_000,
                ..DEFAULT_CONVEX_AFFINE_SCORING
            },
            ..DEFAULT_SV_ALIGN_CONFIG
        };

        for (lo, hi) in [(41usize, 51usize), (42usize, 56usize)] {
            let mut short_inv = CHR1_REF.to_vec();
            reverse_complement(&mut short_inv[lo..hi]);
            let fwd_baseline = align_contig_to_ref(CHR1_REF, Pos1(33_944), &short_inv, &no_inv_cfg)
                .expect("forward baseline");
            let ev_short =
                align_contig_to_ref(CHR1_REF, Pos1(33_944), &short_inv, &DEFAULT_SV_ALIGN_CONFIG)
                    .expect("short under-scoring inversion candidate");
            assert_ne!(
                ev_short.kind,
                SvEventKind::Inversion,
                "short {lo}..{hi} inversion with inv_score <= total_fwd_score must not emit Inversion"
            );
            assert!(ev_short.score >= fwd_baseline.score);
        }

        let mut valid_short_inv = CHR1_REF.to_vec();
        reverse_complement(&mut valid_short_inv[16..31]);
        let fwd_15 = align_contig_to_ref(CHR1_REF, Pos1(33_944), &valid_short_inv, &no_inv_cfg)
            .expect("15bp forward baseline");
        let ev_15 = align_contig_to_ref(
            CHR1_REF,
            Pos1(33_944),
            &valid_short_inv,
            &DEFAULT_SV_ALIGN_CONFIG,
        )
        .expect("15bp valid inversion");
        assert_eq!(ev_15.kind, SvEventKind::Inversion);
        assert!(ev_15.score > fwd_15.score);
    }

    /// Real-data provenance:
    /// Verbatim `GRCh38.d1.vd1.fa` `chr21:45108616-45109250` (`635 bp`) reference slice and
    /// co-occurring homozygous (`1|1`) GIAB `HG002_GRCh38_v5.0q_stvar.vcf.gz` truth deletions:
    /// - `chr21:45108716` `-64D` (`TTTCTTAGGATGGCTCTGTATTCATTATGGATTTCATAAGTCACATGGCTGGAAGGTACCTGATA -> T`)
    /// - `chr21:45109198` `-2D` (`CGT -> C`, separated by `354 bp` of unchanged reference after
    ///   3' TRF repeat alignment of `-64D` across `45108716..=45108843`).
    ///
    /// Regression test for `#106 B1`: `extract_dominant_edit_cluster` must NOT glue `-64D` and
    /// `-2D` across `354 bp` of identical reference into a `420 -> 354` (`-66`) `Complex` call at
    /// `45108781`; it must emit the dominant `-64D` `Deletion` at canonical `Pos1(45_108_716)`,
    /// and break equal-`abs_len_delta` ties deterministically by `(abs_len_delta, total_edit_bases, Reverse(ref_start))`.
    #[test]
    fn hg002_chr21_45108716_64d_and_45109198_2d_across_354bp_ref_emits_64d_not_complex() {
        const HG002_EXT_START1: Pos1 = Pos1(45_108_616);
        const HG002_EXT_REF_SEQ: &[u8] = b"CTTCCAACCACCACACCCACATCCCTAAACCTAGGGGTTTAAATTTAGGTAACACACCTAGGGCTTGTTAAATTTAGGTAGTTTCCACACTTCGACCTTTTTTCTTAGGATGGCTCTGTATTCATTATGGATTTCATAAGTCACATGGCTGGAAGGTACCTGATATTCTTAGGATGGCTCTGTATTCATTATGGATTTCATAAGTCACATGGCTGGAAGGTACCTGATACAGATTAAACACAGAATTTAGTTAGGATAGCATTCTGTCTTTGAAGGCTGTGTGATTGCAGCCCAGGCCAAGCCAGGCAGAAGTTGGGTCACTTGAGCAGGGCCCTGCAAACACACCTGAAGGAGGTGGCATTGCTAGGACTCTACTTTTGGGGCTGAATCAGCAGAGGCAAAAGGACTGAGTAAGTCCTTGCTGAGGATGGCACAGCTCTCAGCTACAGAGCTAGGACCAGACCAGGCTCTGGGGTTCATGCGGGAATCACCAGTCTGCGCTGCTGCCTCCTCCTGTATGCGTGTGTGTGTGCGCGCGTGTGCGTATATGTGTGTGCGCGCGTGTGCGTATATGTGTGTGCACGTGTGTTTGCGCGCGTGTGTGCGCGCTTGTGTGTATATGTGTGTGCGCGCGT";
        assert_eq!(HG002_EXT_REF_SEQ.len(), 635);
        assert_eq!(&HG002_EXT_REF_SEQ[..301], HG002_TRF_REF_SEQ);

        let off_64d = (HG002_TRF_TRUTH_POS1.0 - HG002_EXT_START1.0) as usize;
        let off_2d = (45_109_198 - HG002_EXT_START1.0) as usize;
        assert_eq!(
            &HG002_EXT_REF_SEQ[off_64d..off_64d + HG002_TRF_TRUTH_REF.len()],
            HG002_TRF_TRUTH_REF
        );
        assert_eq!(&HG002_EXT_REF_SEQ[off_2d..off_2d + 3], b"CGT");

        let mut compound_contig = Vec::with_capacity(HG002_EXT_REF_SEQ.len() - 66);
        compound_contig.extend_from_slice(&HG002_EXT_REF_SEQ[..off_64d]);
        compound_contig.extend_from_slice(HG002_TRF_TRUTH_ALT);
        compound_contig
            .extend_from_slice(&HG002_EXT_REF_SEQ[off_64d + HG002_TRF_TRUTH_REF.len()..off_2d]);
        compound_contig.extend_from_slice(b"C");
        compound_contig.extend_from_slice(&HG002_EXT_REF_SEQ[off_2d + 3..]);

        let ev = align_contig_to_ref(
            HG002_EXT_REF_SEQ,
            HG002_EXT_START1,
            &compound_contig,
            &DEFAULT_SV_ALIGN_CONFIG,
        )
        .expect("HG002 64D + distant 2D");
        assert_eq!(ev.pos, HG002_TRF_TRUTH_POS1);
        assert_eq!(ev.ref_allele, HG002_TRF_TRUTH_REF);
        assert_eq!(ev.alt_allele, HG002_TRF_TRUTH_ALT);
        assert_eq!(ev.kind, SvEventKind::Deletion);
        assert_eq!(ev.sv_len, -64);
        assert_eq!(ev.edit_distance, 64);

        // Equal `abs_len_delta` tie-breakers on separated (`354 bp > MAX_CLUSTER_MERGE_MATCH_BP`)
        // clusters: higher `total_edit_bases` wins (`2D + 2X` > pure `2D`); equal
        // `(abs_len_delta, total_edit_bases)` picks earlier 5' `Reverse(ref_start)`.
        let mut equal_delta_higher_ed = HG002_EXT_REF_SEQ.to_vec();
        // Downstream at `off_2d`: 4 bp deleted -> 2 bp mismatching (`abs_len_delta = 2`, `edit_bases = 4`)
        equal_delta_higher_ed.splice(off_2d + 1..off_2d + 5, [b'A', b'A']);
        // Upstream at `100`: pure 2 bp deletion (`abs_len_delta = 2`, `edit_bases = 2`)
        equal_delta_higher_ed.drain(100..102);
        let ev_ed = align_contig_to_ref(
            HG002_EXT_REF_SEQ,
            HG002_EXT_START1,
            &equal_delta_higher_ed,
            &DEFAULT_SV_ALIGN_CONFIG,
        )
        .expect("higher total_edit_bases wins equal abs_len_delta");
        assert_eq!(ev_ed.pos, Pos1(45_109_199));
        assert_eq!(ev_ed.ref_allele, b"GTGT");
        assert_eq!(ev_ed.alt_allele, b"AA");
        assert_eq!(ev_ed.edit_distance, 4);

        let mut equal_both = HG002_EXT_REF_SEQ.to_vec();
        equal_both.drain(off_2d + 1..off_2d + 3); // downstream -2D
        equal_both.drain(80..82); // upstream -2D (`350+ bp` earlier -> wins via `Reverse(ref_start)`)
        let ev_5p = align_contig_to_ref(
            HG002_EXT_REF_SEQ,
            HG002_EXT_START1,
            &equal_both,
            &DEFAULT_SV_ALIGN_CONFIG,
        )
        .expect("5'-most cluster wins equal (abs_len_delta, total_edit_bases)");
        assert!(ev_5p.pos.0 <= HG002_EXT_START1.0 + 80);
        assert_eq!(ev_5p.sv_len, -2);
    }

    /// Real-data provenance:
    /// Verbatim `GRCh38.d1.vd1.fa` `chr21` reference windows and spurious transitive/same-sign
    /// `Complex` haplotypes observed in `HG002` `cmrg_chr21` (`rca-hg002-fn A1 P0`):
    /// - `C15-D1` HiFi / `C16-D1` ONT Wave B POA `chr21:45489862` (`136 -> 66 bp = -29D + 66= + -41D`
    ///   across `chr21:45489800-45490050`, must emit dominant `-41 bp` CMRG truth `Deletion` at
    ///   `Pos1(45_489_956)` rather than a duplicate `136 -> 66 bp` `Complex` call);
    /// - `C01-D1` AVITI `chr21:45483909` (`287 -> 140 bp` across `chr21:45483880-45484220`) and
    ///   `chr21:43057861` (`158 -> 65 bp = -62D + 65= + -31D` across `chr21:43057800-43058100`),
    ///   plus `C15-D1` Wave B POA `chr21:45987933` (`339 -> 294 bp` multi-cluster VNTR chain):
    ///   must never chain-merge across `> 15 bp` match runs via same-sign indels or `1..=5 bp`
    ///   micro-indels, while preserving a single non-transitive opposite-sign `+57 / -15`
    ///   *FLT3*-ITD compound pair without transitively absorbing a third downstream `+20 bp`
    ///   verbatim `GRCh38.d1.vd1.fa` *CALR* exon-9 (`chr19:12943650-12943669`, `CALR_REF_SEQ[..20]`) insertion.
    #[test]
    fn hg002_cmrg_blocks_transitive_and_same_sign_cluster_chaining_while_keeping_single_flt3_pair()
    {
        // 1. HG002 C15-D1 / C16-D1 `chr21:45489862` (`-29D + 66= + -41D` in `chr21:45489800-45490050`)
        //    must NOT merge `-29D` and `-41D` across `66 bp` (`> 15 bp`), emitting the canonical
        //    `-41 bp` CMRG truth deletion at `Pos1(45_489_956)`.
        const REF_45489800_START1: Pos1 = Pos1(45_489_800);
        const REF_45489800: &[u8] = b"GGCCTCCCGCCTCTCCCTCCTTTTCCCCGACTTCCCCCTCCCCCACACTGCCTCCCCCACTTGCCCCTCCCCCACACCTCCTCCCCGACTTCCCCCTCCCCCACTTCCACCTGCCCCACACCTCCTCCCCGACTTCCCCCTCCCCCACTTCCCCCTGCCCCACACCTCCTCCCCCACACCCTCCCCCACTTCCCCGTCCCCCACACCTCCTCCCCCACACCCTCCCCCACTTCCCCGTCCCCCACACCTCC";
        const POA_45489862_REF_136: &[u8] = b"GCCCCTCCCCCACACCTCCTCCCCGACTTCCCCCTCCCCCACTTCCACCTGCCCCACACCTCCTCCCCGACTTCCCCCTCCCCCACTTCCCCCTGCCCCACACCTCCTCCCCCACACCCTCCCCCACTTCCCCGTC";
        const POA_45489862_ALT_66: &[u8] =
            b"CCCCCTCCCCCACTTCCACCTGCCCCACACCTCCTCCCCGACTTCCCCCTCCCCCACTTCCCCCTG";
        let off_862 = (45_489_862 - REF_45489800_START1.0) as usize;
        assert_eq!(
            &REF_45489800[off_862..off_862 + POA_45489862_REF_136.len()],
            POA_45489862_REF_136
        );
        let mut contig_45489862 = Vec::new();
        contig_45489862.extend_from_slice(&REF_45489800[..off_862]);
        contig_45489862.extend_from_slice(POA_45489862_ALT_66);
        contig_45489862.extend_from_slice(&REF_45489800[off_862 + POA_45489862_REF_136.len()..]);

        let ev_862 = align_contig_to_ref(
            REF_45489800,
            REF_45489800_START1,
            &contig_45489862,
            &DEFAULT_SV_ALIGN_CONFIG,
        )
        .expect("HG002 45489862 dominant -41D");
        assert_eq!(ev_862.pos, Pos1(45_489_956));
        assert_eq!(ev_862.kind, SvEventKind::Deletion);
        assert_eq!(ev_862.sv_len, -41);
        assert_eq!(ev_862.ref_allele.len(), 42);
        assert_eq!(ev_862.alt_allele.len(), 1);

        // 2. HG002 C01-D1 `chr21:43057861` (`-62D + 65= + -31D` in `chr21:43057800-43058100`)
        //    must NOT chain `-62D` and `-31D` across `65 bp` into a `158 -> 65 bp` `Complex` call.
        const REF_43057800_START1: Pos1 = Pos1(43_057_800);
        const REF_43057800: &[u8] = b"GCACCCGTTTGAGCTGCCTGTAGGTGACCGGGCACCCGTTTGAGCTGCCTGTAGGTGACCGGGCACCCGTTTGAGCTGCCTGTAGGTGACTGGGCACCCGTTTGAGCTGCCTGTAGGTGACCGCGCACCCGCTTGAGCTGCCTGTAGCTGACCGCGCACCTGTTTGAGCTGCCTGTAGGTGACCGGGTACCTGTTTGAGCTGCCTGTAGGTGACCGCTCACCTGTTTGAGCTGCCTGTAGGTGACCGCGCACCTGTTTGAGCTGCGTGTAGGTGACCGGGCACCTGTTTGAGCTGCCTGTA";
        const FP_43057861_REF_158: &[u8] = b"GGCACCCGTTTGAGCTGCCTGTAGGTGACTGGGCACCCGTTTGAGCTGCCTGTAGGTGACCGCGCACCCGCTTGAGCTGCCTGTAGCTGACCGCGCACCTGTTTGAGCTGCCTGTAGGTGACCGGGTACCTGTTTGAGCTGCCTGTAGGTGACCGCTC";
        const FP_43057861_ALT_65: &[u8] =
            b"CGCACCCGCTTGAGCTGCCTGTAGCTGACCGCGCACCTGTTTGAGCTGCCTGTAGGTGACCGGGT";
        let off_861 = (43_057_861 - REF_43057800_START1.0) as usize;
        assert_eq!(
            &REF_43057800[off_861..off_861 + FP_43057861_REF_158.len()],
            FP_43057861_REF_158
        );
        let mut contig_43057861 = Vec::new();
        contig_43057861.extend_from_slice(&REF_43057800[..off_861]);
        contig_43057861.extend_from_slice(FP_43057861_ALT_65);
        contig_43057861.extend_from_slice(&REF_43057800[off_861 + FP_43057861_REF_158.len()..]);

        let ev_861 = align_contig_to_ref(
            REF_43057800,
            REF_43057800_START1,
            &contig_43057861,
            &DEFAULT_SV_ALIGN_CONFIG,
        )
        .expect("HG002 43057861 unmerged");
        assert_eq!(ev_861.kind, SvEventKind::Deletion);
        assert_eq!(ev_861.sv_len, -62);
        assert!(ev_861.ref_allele.len() < 100);

        // 3. HG002 C01-D1 `chr21:45483909` (`287 -> 140 bp` across `chr21:45483880-45484220`) and
        //    C15-D1 Wave B POA `chr21:45987933` (`339 -> 294 bp` multi-indel VNTR chain) must NOT
        //    chain-merge across `20..77 bp` spacers via `+1I`/`+2I` micro-indels into `287..339 bp`
        //    RTG-excising `Complex` spans.
        const REF_45483880_START1: Pos1 = Pos1(45_483_880);
        const REF_45483880: &[u8] = b"CTCCAGCATATGTACACATGCACACACACACCTCTCCAGCATATGTACACATGCACACACACCTCTCCAGCATATGTACACATGCACACACACACCTCTCCAGCATATGTACACATGCACACACACCTCTCCAGCATATGTACACATGCACACACACACCTCTCCAGCATATGTACACACACACACACTTCTCCAGCATATGTACACACACACACCTCTCCAGCATATGTGCACACGCACACACACCTCTCCAGCGTATGTACACACACACCTCTCCAGCATATGTACACGCGCACACACCTCTCCAGCATATGTGCACACACACATAGGCACACACATCT";
        const FP_45483909_REF_287: &[u8] = b"ACCTCTCCAGCATATGTACACATGCACACACACCTCTCCAGCATATGTACACATGCACACACACACCTCTCCAGCATATGTACACATGCACACACACCTCTCCAGCATATGTACACATGCACACACACACCTCTCCAGCATATGTACACACACACACACTTCTCCAGCATATGTACACACACACACCTCTCCAGCATATGTGCACACGCACACACACCTCTCCAGCGTATGTACACACACACCTCTCCAGCATATGTACACGCGCACACACCTCTCCAGCATATGTG";
        const FP_45483909_ALT_140: &[u8] = b"CTCTCCAGCATATGTACACATGCACACACACACCTCTCCAGCATATGTACACACACACACACCTCTCCAGCATATGTGAGCACACACACACCTCTCCAGCATGTGTGCACACACATGCACGCCTCTCCAGCATATGTGCA";
        let off_909 = (45_483_909 - REF_45483880_START1.0) as usize;
        assert_eq!(
            &REF_45483880[off_909..off_909 + FP_45483909_REF_287.len()],
            FP_45483909_REF_287
        );
        let mut contig_45483909 = Vec::new();
        contig_45483909.extend_from_slice(&REF_45483880[..off_909]);
        contig_45483909.extend_from_slice(FP_45483909_ALT_140);
        contig_45483909.extend_from_slice(&REF_45483880[off_909 + FP_45483909_REF_287.len()..]);

        let ev_909 = align_contig_to_ref(
            REF_45483880,
            REF_45483880_START1,
            &contig_45483909,
            &DEFAULT_SV_ALIGN_CONFIG,
        )
        .expect("HG002 45483909 unchained");
        assert_eq!(ev_909.kind, SvEventKind::Deletion);
        assert_eq!(ev_909.sv_len, -97);
        assert!(ev_909.ref_allele.len() <= 98);

        const POA_45987933_REF_339: &[u8] = b"GTCCAGATGGAGGGGACGGCGGGGTCCAGATGGAGGGGACGTCGGGGCTCCAGATGGAGGGGACGGCGGGAGTCCAGATGGAGGGGACGGCGGGGTCCAGATGGAGGGGACGGCGGGGTCCAGATGGAGGGGACGGCGGGGTCCAGATGGAGGGGACGTCGGGGCTCCAGATGGAGGGGACGGCGGGAGTCCAGATGGAGGGGACGGCGTGGTCCAGATGGAGGGGACGGCGGGGTCCAGATGGAGGGGACGTCGGGGCTCCAGATGGAGGGGACGGCGGGGGTCCAGATGGAGGGGACGGCGGGGTCCAGATGGAGGGGACGGCGGGGTCCAGATGGA";
        const POA_45987933_ALT_294: &[u8] = b"AGTCCAGATGGAGGGGACGGCGGGGACGGCGGGGTCCAGATGGAGGGGACGGCGGGGTCCAGATGGAGGGGACGGCGGGAGTCCAGATGGAGGGGACGGCGGGGACGGCGGGGTCCAGATGGAGGGGATGGCGGGGTCCAGATGGAGGGGACGGCGTGGTCCAGATGGAGGGGACGGCGGGGTCCAGATGGAGGGGACGGCGGGAGTCCAGATGGAGGGGACGGCGGGGTCCAGATGGAGGGGACGGCGGGGTCCAGATGGAGGGGACGGCGGGGTCCAGATGGAGGGGACGGC";
        let mut ref_933 = Vec::from(b"CAGATGGAGGGGACGGCGGG".as_slice());
        ref_933.extend_from_slice(POA_45987933_REF_339);
        ref_933.extend_from_slice(b"GGGGACGGCGGGGTCCAGAT");
        let mut alt_933 = Vec::from(b"CAGATGGAGGGGACGGCGGG".as_slice());
        alt_933.extend_from_slice(POA_45987933_ALT_294);
        alt_933.extend_from_slice(b"GGGGACGGCGGGGTCCAGAT");
        let ev_933 = align_contig_to_ref(
            &ref_933,
            Pos1(45_987_913),
            &alt_933,
            &DEFAULT_SV_ALIGN_CONFIG,
        )
        .expect("HG002 45987933 unchained");
        assert_eq!(ev_933.sv_len, -39);
        assert!(
            ev_933.ref_allele.len() <= 60,
            "45987933 ref span {} must stay localized (not 339 bp)",
            ev_933.ref_allele.len()
        );

        // 4. Non-transitivity check: `+57 bp` FLT3-ITD + `-15 bp` cis-del `25 bp` downstream +
        //    `+20 bp` insertion `30 bp` further downstream merges ONLY the single `+57 / -15`
        //    pair (`sv_len = 42`, `edit_distance = 72`), never chaining the third `+20 bp` cluster.
        let mut three_cluster = build_flt3_itd_contig(28_034_126, 28_034_182, b"");
        let del_off = (28_034_182 - FLT3_REF_START1.0 + 1) as usize + 57 + 25;
        three_cluster.drain(del_off..del_off + 15);
        let ins3_off = del_off + 30;
        three_cluster.splice(ins3_off..ins3_off, CALR_REF_SEQ[..20].iter().copied());

        let ev_non_trans = align_contig_to_ref(
            FLT3_REF_SEQ,
            FLT3_REF_START1,
            &three_cluster,
            &DEFAULT_SV_ALIGN_CONFIG,
        )
        .expect("non-transitive 3-cluster FLT3");
        assert_eq!(ev_non_trans.kind, SvEventKind::Complex);
        assert_eq!(ev_non_trans.sv_len, 57 - 15);
        assert_eq!(ev_non_trans.edit_distance, 57 + 15);
    }

    #[test]
    fn sv_align_with_caps_records_dp_limit_on_flt3_itd() {
        let alt = build_flt3_itd_contig(28_034_126, 28_034_182, b"");
        let tight_cfg = SvAlignConfig {
            max_seq_len: 64,
            ..DEFAULT_SV_ALIGN_CONFIG
        };
        let tel = crate::counters::SvCapTelemetry::default();
        assert!(align_contig_to_ref_with_caps(
            FLT3_REF_SEQ,
            FLT3_REF_START1,
            &alt,
            &tight_cfg,
            Some(&tel),
            Some("chr13:28034000-28034250"),
        )
        .is_none());
        assert_eq!(
            tel.count(crate::counters::SvCapCategory::SvAlignScoreCapped),
            1
        );
        assert_eq!(
            tel.example_loci_for(crate::counters::SvCapCategory::SvAlignScoreCapped),
            vec!["chr13:28034000-28034250".to_string()]
        );
    }
}
