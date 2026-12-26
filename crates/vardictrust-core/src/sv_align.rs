//! Bounded two-piece convex-affine local contig-to-reference aligner (`PR 2a`).
//!
//! Aligns assembled local SV contigs against a reference window under a two-piece
//! convex-affine gap penalty `gamma(L) = min(o1 + e1 * L, o2 + e2 * L)` (`ksw2` /
//! `minimap2` formulation, Li 2018), performing exact outer common prefix/suffix
//! trimming, local inversion detection via [`crate::util::reverse_complement`],
//! dominant-cluster isolation across long exact-match spacers, and `Tan et al. (2015)`
//! parsimonious 5' left-alignment into canonical VCF `(pos, ref_allele, alt_allele)`
//! representation.
//!
//! # Safety & Determinism
//! - Pure safe Rust (`#![forbid(unsafe_code)]` at crate root).
//! - Zero `unwrap` / `expect` / `panic!` / `unreachable!` / unchecked slice indexing.
//! - Zero `HashMap` iteration.
//! - Hard sequence-length and DP-cell caps returning `None` cleanly before allocation.

use crate::types::{Pos1, VardictError};
use crate::util::reverse_complement;
use std::collections::VecDeque;

/// Minimum permitted DP band half-width (`256 bp`, `PR 2a` specification).
pub const MIN_BAND_WIDTH: usize = 256;

/// Default DP band half-width (`512 bp >= MIN_BAND_WIDTH`).
pub const DEFAULT_BAND_WIDTH: usize = 512;

/// Default maximum input sequence length (`32,768 bp`) accepted by [`align_contig_to_ref`].
pub const DEFAULT_MAX_SEQ_LEN: usize = 32_768;

/// Default hard cap on banded DP matrix cells (`4,194,304` cells = `4 MiB` traceback bytes).
pub const DEFAULT_MAX_DP_CELLS: usize = 4_194_304;

/// Absolute upper ceiling on `max_dp_cells` (`16,777,216` cells = `16 MiB` traceback bytes),
/// enforced even if a caller passes a larger limit on [`SvAlignConfig`].
pub const HARD_MAX_DP_CELLS: usize = 16_777_216;

/// Maximum permitted magnitude (`10_000`) for individual match/mismatch/gap parameters so
/// 32-bit DP arithmetic against `NEG_INF` can never overflow or underflow `i32`.
const MAX_SCORE_PARAM: i32 = 10_000;

/// Safe negative-infinity sentinel (`-536_870_912`) leaving `> 1.6e9` headroom above `i32::MIN`.
const NEG_INF: i32 = i32::MIN / 4;

/// Minimum contiguous exact-match run (`15 bp`) separating an unrelated flanking SNV/error
/// from the primary SV/indel edit cluster inside a residual core alignment.
const CLUSTER_SEPARATOR_MATCH_BP: usize = 15;

/// Minimum residual core length (`8 bp`) required to evaluate a local sequence inversion.
const MIN_INVERSION_CORE_BP: usize = 8;

/// Minimum inserted allele length (`6 bp`) required to classify a pure insertion whose
/// sequence duplicates adjacent reference sequence as [`SvEventKind::TandemDuplication`].
const MIN_TANDEM_DUP_BP: usize = 6;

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

/// Structural / local variant class produced by [`align_contig_to_ref`].
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum SvEventKind {
    /// Pure deletion (`ref_allele.len() > 1 && alt_allele.len() == 1`, `sv_len < 0`).
    Deletion,
    /// Pure non-tandem sequence insertion (`ref_allele.len() == 1 && alt_allele.len() > 1`, `sv_len > 0`).
    Insertion,
    /// Internal tandem duplication (`FLT3-ITD`) or tandem repeat expansion, with or without
    /// a short non-templated junction spacer (`ref_allele.len() == 1 && alt_allele.len() > 1`, `sv_len > 0`).
    TandemDuplication,
    /// Local inverted sequence segment (`sv_len > 0` equal to inverted reference span).
    Inversion,
    /// Complex deletion-insertion or multi-nucleotide substitution (`MNV` / `SNV`).
    Complex,
}

/// Canonicalized variant / SV event aligned from a local contig against a reference window.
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
    /// Signed length delta (`alt_len - ref_len` for indels/ITDs/complex, or positive inverted
    /// span length for [`SvEventKind::Inversion`]).
    pub sv_len: i32,
    /// Full contig-to-reference nucleotide edit distance (`NM`: mismatches + inserted + deleted bases).
    pub edit_distance: u32,
    /// Full contig-to-reference two-piece convex-affine alignment score.
    pub score: i32,
}

/// Configuration for the banded two-piece convex-affine contig-to-reference aligner.
///
/// Gap penalty for a contiguous indel of length `L >= 1` is:
/// `gamma(L) = min(gap_open1 + gap_extend1 * L, gap_open2 + gap_extend2 * L)`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct SvAlignConfig {
    /// Positive reward per exact nucleotide match (`default: 2`).
    pub match_score: i32,
    /// Non-negative penalty subtracted per nucleotide mismatch (`default: 4`).
    pub mismatch_penalty: i32,
    /// Piece-1 (short indel) gap-open penalty `o1` (`default: 6`).
    pub gap_open1: i32,
    /// Piece-1 (short indel) gap-extension penalty `e1` (`default: 1`).
    pub gap_extend1: i32,
    /// Piece-2 (long SV / `FLT3-ITD`) convex gap-open penalty `o2` (`default: 24`).
    pub gap_open2: i32,
    /// Piece-2 (long SV / `FLT3-ITD`) convex gap-extension penalty `e2` (`default: 0`).
    pub gap_extend2: i32,
    /// Diagonal band margin (`>= MIN_BAND_WIDTH = 256`; `default: 512`).
    pub band_width: usize,
    /// Maximum permitted `ref_seq` or `contig` length (`default: 32_768`).
    pub max_seq_len: usize,
    /// Hard cap on allocated DP matrix cells (`default: 4_194_304`, clamped to `<= HARD_MAX_DP_CELLS`).
    pub max_dp_cells: usize,
}

/// Default `M0`-calibrated [`SvAlignConfig`] (`match = 2, mismatch = 4, o1 = 6, e1 = 1, o2 = 24, e2 = 0, band = 512`).
pub const DEFAULT_SV_ALIGN_CONFIG: SvAlignConfig = SvAlignConfig {
    match_score: 2,
    mismatch_penalty: 4,
    gap_open1: 6,
    gap_extend1: 1,
    gap_open2: 24,
    gap_extend2: 0,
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
    /// Validates all scoring parameters, band width (`>= 256`), and memory caps.
    ///
    /// # Errors
    /// Returns [`VardictError::Parse`] if any parameter is out of bounds.
    pub fn validate(&self) -> Result<(), VardictError> {
        if self.match_score <= 0 || self.match_score > MAX_SCORE_PARAM {
            return Err(VardictError::Parse(format!(
                "SvAlignConfig::match_score must be in 1..={MAX_SCORE_PARAM} (got {})",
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
                    "SvAlignConfig::{name} must be in 0..={MAX_SCORE_PARAM} (got {val})"
                )));
            }
        }
        if self.band_width < MIN_BAND_WIDTH {
            return Err(VardictError::Parse(format!(
                "SvAlignConfig::band_width must be >= {MIN_BAND_WIDTH} (got {})",
                self.band_width
            )));
        }
        if self.max_seq_len == 0 {
            return Err(VardictError::Parse(
                "SvAlignConfig::max_seq_len must be >= 1 (got 0)".to_string(),
            ));
        }
        if self.max_dp_cells == 0 {
            return Err(VardictError::Parse(
                "SvAlignConfig::max_dp_cells must be >= 1 (got 0)".to_string(),
            ));
        }
        Ok(())
    }

    #[inline]
    fn gap_penalty(&self, len: usize) -> Option<i32> {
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
fn is_valid_dna_byte(b: u8) -> bool {
    matches!(b.to_ascii_uppercase(), b'A' | b'C' | b'G' | b'T' | b'N')
}

#[inline]
fn is_acgt_byte(b: u8) -> bool {
    matches!(b.to_ascii_uppercase(), b'A' | b'C' | b'G' | b'T')
}

#[inline]
fn bases_match(a: u8, b: u8) -> bool {
    is_acgt_byte(a) && a.eq_ignore_ascii_case(&b)
}

#[inline]
fn trim_common_flanks(ref_seq: &[u8], contig: &[u8]) -> (usize, usize) {
    let prefix = ref_seq
        .iter()
        .zip(contig.iter())
        .take_while(|(&r, &c)| bases_match(r, c))
        .count();
    let ref_rem = ref_seq.get(prefix..).unwrap_or(&[]);
    let con_rem = contig.get(prefix..).unwrap_or(&[]);
    let suffix = ref_rem
        .iter()
        .rev()
        .zip(con_rem.iter().rev())
        .take_while(|(&r, &c)| bases_match(r, c))
        .count();
    (prefix, suffix)
}

/// Runs banded 2-piece convex-affine global alignment on non-empty `(ref_mid, alt_mid)`.
fn banded_convex_affine_dp(
    ref_mid: &[u8],
    alt_mid: &[u8],
    config: &SvAlignConfig,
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
        let pen = config.gap_penalty(m)?;
        let ed = u32::try_from(m).ok()?;
        return Some(CoreAlignment {
            score: -pen,
            edit_distance: ed,
            ops: vec![EditOp::Ins; m],
        });
    }
    if m == 0 {
        let pen = config.gap_penalty(n)?;
        let ed = u32::try_from(n).ok()?;
        return Some(CoreAlignment {
            score: -pen,
            edit_distance: ed,
            ops: vec![EditOp::Del; n],
        });
    }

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
    let col0 = usize::try_from(-d_min).ok()?;
    *prev_h.get_mut(col0)? = 0;
    let j_hi0 = usize::try_from(d_max.max(0)).ok()?.min(m);
    let mut run_i1 = NEG_INF;
    let mut run_i2 = NEG_INF;
    let mut prev_j_h = 0i32;
    for j in 1..=j_hi0 {
        let j_isize = isize::try_from(j).ok()?;
        let col = usize::try_from(j_isize.checked_sub(d_min)?).ok()?;
        let mut flags = 0u8;

        let open_i1 = prev_j_h.saturating_sub(config.gap_open1);
        let i1 = if run_i1 >= open_i1 {
            flags |= BIT_EXT_I1;
            run_i1.saturating_sub(config.gap_extend1)
        } else {
            open_i1.saturating_sub(config.gap_extend1)
        };
        let open_i2 = prev_j_h.saturating_sub(config.gap_open2);
        let i2 = if run_i2 >= open_i2 {
            flags |= BIT_EXT_I2;
            run_i2.saturating_sub(config.gap_extend2)
        } else {
            open_i2.saturating_sub(config.gap_extend2)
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

    // Rows i = 1..=n
    for i in 1..=n {
        curr_h.fill(NEG_INF);
        curr_d1.fill(NEG_INF);
        curr_d2.fill(NEG_INF);

        let i_isize = isize::try_from(i).ok()?;
        let j_lo = usize::try_from(i_isize.checked_add(d_min)?.max(0)).ok()?;
        let j_hi = usize::try_from(i_isize.checked_add(d_max)?.max(0))
            .ok()?
            .min(m);
        if j_lo > j_hi {
            return None;
        }

        let r_base = *ref_mid.get(i.saturating_sub(1))?;
        run_i1 = NEG_INF;
        run_i2 = NEG_INF;
        prev_j_h = NEG_INF;
        let row_offset = i.checked_mul(band_span)?;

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
                let open_d1 = up_h.saturating_sub(config.gap_open1);
                let next_d1 = if up_d1 >= open_d1 {
                    flags |= BIT_EXT_D1;
                    up_d1.saturating_sub(config.gap_extend1)
                } else {
                    open_d1.saturating_sub(config.gap_extend1)
                };
                let open_d2 = up_h.saturating_sub(config.gap_open2);
                let next_d2 = if up_d2 >= open_d2 {
                    flags |= BIT_EXT_D2;
                    up_d2.saturating_sub(config.gap_extend2)
                } else {
                    open_d2.saturating_sub(config.gap_extend2)
                };
                (next_d1, next_d2)
            } else {
                (NEG_INF, NEG_INF)
            };

            // Horizontal insertion transitions from `(i, j - 1)`.
            let (i1, i2) = if j > j_lo {
                let open_i1 = prev_j_h.saturating_sub(config.gap_open1);
                let next_i1 = if run_i1 >= open_i1 {
                    flags |= BIT_EXT_I1;
                    run_i1.saturating_sub(config.gap_extend1)
                } else {
                    open_i1.saturating_sub(config.gap_extend1)
                };
                let open_i2 = prev_j_h.saturating_sub(config.gap_open2);
                let next_i2 = if run_i2 >= open_i2 {
                    flags |= BIT_EXT_I2;
                    run_i2.saturating_sub(config.gap_extend2)
                } else {
                    open_i2.saturating_sub(config.gap_extend2)
                };
                (next_i1, next_i2)
            } else {
                (NEG_INF, NEG_INF)
            };
            run_i1 = i1;
            run_i2 = i2;

            // Diagonal match/mismatch transition from `(i - 1, j - 1)` at `col`.
            let diag = if j >= 1 {
                let q_base = *alt_mid.get(j.saturating_sub(1))?;
                let diag_prev = *prev_h.get(col)?;
                if diag_prev <= NEG_INF / 2 {
                    NEG_INF
                } else {
                    let sub = if bases_match(r_base, q_base) {
                        config.match_score
                    } else {
                        -config.mismatch_penalty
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
                if bases_match(rb, qb) {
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
}

impl EditCluster {
    #[inline]
    fn abs_len_delta(&self) -> usize {
        let r_len = self.ref_end.saturating_sub(self.ref_start);
        let a_len = self.alt_end.saturating_sub(self.alt_start);
        r_len.abs_diff(a_len)
    }

    #[inline]
    fn total_span(&self) -> usize {
        let r_len = self.ref_end.saturating_sub(self.ref_start);
        let a_len = self.alt_end.saturating_sub(self.alt_start);
        r_len.saturating_add(a_len)
    }
}

/// Splits non-equal edit clusters across long (`>= CLUSTER_SEPARATOR_MATCH_BP`) exact-match runs
/// and selects the dominant SV/indel cluster so an unrelated distant flanking SNV does not bloat
/// canonical VCF indel/ITD alleles.
fn extract_dominant_edit_cluster(ops: &[EditOp]) -> Option<EditCluster> {
    let mut clusters: Vec<EditCluster> = Vec::new();
    let mut r_idx = 0usize;
    let mut a_idx = 0usize;
    let mut eq_run = 0usize;
    let mut active: Option<EditCluster> = None;

    for &op in ops {
        match op {
            EditOp::Equal => {
                eq_run = eq_run.saturating_add(1);
                r_idx = r_idx.saturating_add(1);
                a_idx = a_idx.saturating_add(1);
                if eq_run >= CLUSTER_SEPARATOR_MATCH_BP {
                    if let Some(c) = active.take() {
                        clusters.push(c);
                    }
                }
            }
            EditOp::Mismatch => {
                let rs = r_idx;
                let as_ = a_idx;
                r_idx = r_idx.saturating_add(1);
                a_idx = a_idx.saturating_add(1);
                eq_run = 0;
                match active.as_mut() {
                    Some(c) => {
                        c.ref_end = r_idx;
                        c.alt_end = a_idx;
                    }
                    None => {
                        active = Some(EditCluster {
                            ref_start: rs,
                            ref_end: r_idx,
                            alt_start: as_,
                            alt_end: a_idx,
                        });
                    }
                }
            }
            EditOp::Del => {
                let rs = r_idx;
                let as_ = a_idx;
                r_idx = r_idx.saturating_add(1);
                eq_run = 0;
                match active.as_mut() {
                    Some(c) => {
                        c.ref_end = r_idx;
                        c.alt_end = a_idx;
                    }
                    None => {
                        active = Some(EditCluster {
                            ref_start: rs,
                            ref_end: r_idx,
                            alt_start: as_,
                            alt_end: a_idx,
                        });
                    }
                }
            }
            EditOp::Ins => {
                let rs = r_idx;
                let as_ = a_idx;
                a_idx = a_idx.saturating_add(1);
                eq_run = 0;
                match active.as_mut() {
                    Some(c) => {
                        c.ref_end = r_idx;
                        c.alt_end = a_idx;
                    }
                    None => {
                        active = Some(EditCluster {
                            ref_start: rs,
                            ref_end: r_idx,
                            alt_start: as_,
                            alt_end: a_idx,
                        });
                    }
                }
            }
        }
    }
    if let Some(c) = active {
        clusters.push(c);
    }

    let mut best: Option<EditCluster> = None;
    for c in clusters {
        best = match best {
            None => Some(c),
            Some(cur) => {
                if (c.abs_len_delta(), c.total_span()) > (cur.abs_len_delta(), cur.total_span()) {
                    Some(c)
                } else {
                    Some(cur)
                }
            }
        };
    }
    best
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
            if !is_acgt_byte(raw_prev) {
                break;
            }
            let prev_up = raw_prev.to_ascii_uppercase();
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
            let max_spacer = ins_len / 4;

            // 1. Downstream repeat homology (`dup_unit [+ 3' spacer]` or `[5' spacer +] dup_unit`),
            //    tolerating isolated intra-copy point substitutions (`SRR15006376.1141173`).
            let mut max_dup_matches = 0usize;
            for sp in 0..=max_spacer {
                let tail = ins_seq.get(sp..).unwrap_or(&[]);
                let cmp_len = tail.len().min(downstream.len());
                // Measure best prefix window `dup_len` (allowing trailing 3' spacer up to `max_spacer - sp`).
                let min_dup_len = ins_len.saturating_sub(max_spacer).min(cmp_len);
                if cmp_len >= MIN_TANDEM_DUP_BP && min_dup_len >= MIN_TANDEM_DUP_BP {
                    let mut matches = 0usize;
                    for k in 0..cmp_len {
                        if let (Some(&a), Some(&b)) = (tail.get(k), downstream.get(k)) {
                            if bases_match(a, b) {
                                matches = matches.saturating_add(1);
                            }
                        }
                        let prefix_len = k.saturating_add(1);
                        if prefix_len >= min_dup_len && matches > max_dup_matches {
                            max_dup_matches = matches;
                        }
                    }
                }
            }

            // 2. Window-truncated upstream repeat fallback: suffix of `ins_seq` vs `ref[..=pos0]`.
            let upstream = full_ref_seq.get(..=pos0_in_full_ref).unwrap_or(&[]);
            let up_cmp = ins_len.min(upstream.len());
            if up_cmp >= MIN_TANDEM_DUP_BP {
                let mut up_matches = 0usize;
                for k in 0..up_cmp {
                    let ins_i = ins_len.saturating_sub(1).saturating_sub(k);
                    let up_i = upstream.len().saturating_sub(1).saturating_sub(k);
                    if let (Some(&a), Some(&b)) = (ins_seq.get(ins_i), upstream.get(up_i)) {
                        if bases_match(a, b) {
                            up_matches = up_matches.saturating_add(1);
                        }
                    }
                }
                if up_matches > max_dup_matches {
                    max_dup_matches = up_matches;
                }
            }

            let min_required = if ins_len < 12 {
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
) -> Option<AlignedSvEvent> {
    if config.validate().is_err() {
        return None;
    }
    if full_ref_start.0 == 0
        || full_ref_seq.is_empty()
        || window_ref_seq.is_empty()
        || contig.is_empty()
        || full_ref_seq.len() > config.max_seq_len
        || window_ref_seq.len() > config.max_seq_len
        || contig.len() > config.max_seq_len
    {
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

    let (prefix, suffix) = trim_common_flanks(window_ref_seq, contig);
    let ref_mid_end = window_ref_seq.len().checked_sub(suffix)?;
    let alt_mid_end = contig.len().checked_sub(suffix)?;
    let ref_mid = window_ref_seq.get(prefix..ref_mid_end)?;
    let alt_mid = contig.get(prefix..alt_mid_end)?;

    // Identical wildtype contig: zero variant events.
    if ref_mid.is_empty() && alt_mid.is_empty() {
        return None;
    }

    let flank_matches_i32 = i32::try_from(prefix.checked_add(suffix)?).ok()?;
    let flank_score = flank_matches_i32.checked_mul(config.match_score)?;

    let fwd_core = banded_convex_affine_dp(ref_mid, alt_mid, config)?;
    let total_fwd_score = flank_score.saturating_add(fwd_core.score);

    // Check for a local sequence inversion on non-trivial dual-sided residual cores using
    // `crate::util::reverse_complement`. Requires at least one `+`-strand flanking anchor base
    // (`prefix > 0 || suffix > 0`) so an unoriented whole-window `-`-strand wildtype sequence
    // is never misclassified as a genomic inversion.
    if (prefix > 0 || suffix > 0)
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
            if let Some(rc_core) = banded_convex_affine_dp(ref_mid, &rc_alt, config) {
                let max_core_len = ref_mid.len().max(alt_mid.len());
                let min_inv_gain = config.match_score.saturating_mul(4);
                if (rc_core.edit_distance as usize).saturating_mul(4) <= max_core_len
                    && rc_core.score >= fwd_core.score.saturating_add(min_inv_gain)
                {
                    let inv_pos0 = window_offset_in_full.checked_add(prefix)?;
                    let inv_off_u32 = u32::try_from(inv_pos0).ok()?;
                    let inv_pos1 = Pos1(full_ref_start.0.checked_add(inv_off_u32)?);
                    let ref_up: Vec<u8> = ref_mid.iter().map(|b| b.to_ascii_uppercase()).collect();
                    let alt_up: Vec<u8> = alt_mid.iter().map(|b| b.to_ascii_uppercase()).collect();
                    let sv_len = i32::try_from(ref_up.len()).ok()?;
                    let inv_score = flank_score
                        .saturating_add(rc_core.score)
                        .saturating_sub(config.gap_open2);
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

    let dominant = extract_dominant_edit_cluster(&fwd_core.ops)?;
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
        edit_distance: fwd_core.edit_distance,
        score: total_fwd_score,
    })
}

/// Aligns `contig` globally against `ref_seq` (anchored at 1-based `ref_start`) using exact
/// outer common prefix/suffix trimming, banded two-piece convex-affine DP, and `Tan et al. (2015)`
/// canonical 5' left-alignment.
///
/// Returns `None` on invalid configuration, empty/identical/non-DNA inputs, coordinate overflow,
/// or when `max_seq_len` / `max_dp_cells` safety caps are exceeded.
#[must_use]
pub fn align_contig_to_ref(
    ref_seq: &[u8],
    ref_start: Pos1,
    contig: &[u8],
    config: &SvAlignConfig,
) -> Option<AlignedSvEvent> {
    align_window_with_full_ref(ref_seq, ref_start, 0, ref_seq, contig, config)
}

/// Aligns an assembled sub-window `contig` anchored between 1-based inclusive reference bounds
/// `[anchor_left, anchor_right_end]` inside `full_ref_seq` (starting at `full_ref_start`), while
/// retaining the entire upstream `full_ref_seq` for 5' canonical repeat left-alignment.
///
/// Returns `None` if `[anchor_left, anchor_right_end]` falls outside `full_ref_seq` or if
/// alignment returns `None`.
#[must_use]
pub fn align_anchored_contig_to_ref(
    full_ref_seq: &[u8],
    full_ref_start: Pos1,
    contig: &[u8],
    anchor_left: Pos1,
    anchor_right_end: Pos1,
    config: &SvAlignConfig,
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
    )
}

/// Aligns `contig` against `ref_seq` on both the forward (`+`) and reverse-complement (`-`)
/// orientations (via [`crate::util::reverse_complement`]), returning the higher-scoring event
/// (preferring `+` on ties).
#[must_use]
pub fn align_contig_either_strand(
    ref_seq: &[u8],
    ref_start: Pos1,
    contig: &[u8],
    config: &SvAlignConfig,
) -> Option<AlignedSvEvent> {
    if config.validate().is_err()
        || ref_seq.is_empty()
        || contig.is_empty()
        || ref_seq.len() > config.max_seq_len
        || contig.len() > config.max_seq_len
    {
        return None;
    }
    // If `contig` is already an exact wildtype match on `+` or `-` strand, there is no variant.
    if contig.len() == ref_seq.len() && trim_common_flanks(ref_seq, contig).0 == ref_seq.len() {
        return None;
    }
    let mut rc = contig.to_vec();
    reverse_complement(&mut rc);
    if rc.len() == ref_seq.len() && trim_common_flanks(ref_seq, &rc).0 == ref_seq.len() {
        return None;
    }

    let fwd = align_contig_to_ref(ref_seq, ref_start, contig, config);
    let rev = align_contig_to_ref(ref_seq, ref_start, &rc, config);
    match (fwd, rev) {
        (Some(f), Some(r)) => {
            if r.score > f.score {
                Some(r)
            } else {
                Some(f)
            }
        }
        (Some(f), None) => Some(f),
        (None, Some(r)) => Some(r),
        (None, None) => None,
    }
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

            // Also verify reverse-complemented contig orientation recovery via `align_contig_either_strand`.
            let mut rc_contig = contig.clone();
            reverse_complement(&mut rc_contig);
            let rc_ev = align_contig_either_strand(
                FLT3_REF_SEQ,
                FLT3_REF_START1,
                &rc_contig,
                &DEFAULT_SV_ALIGN_CONFIG,
            )
            .expect("revcomp contig");
            assert_eq!(rc_ev, ev, "{label}: reverse-complement contig recovery");
        }
    }

    /// Exercises BOTH:
    /// 1. Full 5-state banded 2-piece convex-affine DP cluster isolation when a flanking SNV sits
    ///    `35 bp` upstream (`chr13:28034020`) of the `126 bp` ITD (`1X + 34= + 126I`); and
    /// 2. Real intra-copy substitution (`SRR15006376.1141173`, `chr13:28034120 T>G` inside Copy 1
    ///    of the `126 bp` ITD), verifying it still classifies as [`SvEventKind::TandemDuplication`].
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
        assert_eq!(ev_flank.edit_distance, 127); // 1X + 126I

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
    /// - `C08-D3 SRR15006418` *FLT3* `-3 bp` deletion (`SRR15006418.14676598`, `chr13:28034137 GAAA>G`);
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
        assert_eq!(calr_dp_ev.edit_distance, 53); // 52D + 1X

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

        // Non-tandem sequence insertion: real *CALR* exon-9 20-mer inserted into *FLT3* exon-14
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
        assert_eq!(ins_ev.edit_distance, 26);
    }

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
        assert!(align_contig_either_strand(
            FLT3_REF_SEQ,
            Pos1(1),
            FLT3_REF_SEQ,
            &DEFAULT_SV_ALIGN_CONFIG
        )
        .is_none());
        let mut rc_wt = FLT3_REF_SEQ.to_vec();
        reverse_complement(&mut rc_wt);
        assert!(align_contig_either_strand(
            FLT3_REF_SEQ,
            Pos1(1),
            &rc_wt,
            &DEFAULT_SV_ALIGN_CONFIG
        )
        .is_none());
        assert!(
            align_contig_either_strand(FLT3_REF_SEQ, Pos1(1), b"", &DEFAULT_SV_ALIGN_CONFIG)
                .is_none()
        );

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
                match_score: 0,
                ..DEFAULT_SV_ALIGN_CONFIG
            },
            SvAlignConfig {
                mismatch_penalty: -1,
                ..DEFAULT_SV_ALIGN_CONFIG
            },
            SvAlignConfig {
                gap_open1: MAX_SCORE_PARAM + 1,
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
                max_dp_cells: 0,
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
}
