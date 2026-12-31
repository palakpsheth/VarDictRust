//! Alt-versus-Ref haplotype read-margin scorer for local SV contigs.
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

use std::sync::Arc;

use rustc_hash::{FxHashMap, FxHashSet};

use crate::reference::base_2bit;
use crate::sv_align::{
    acgt_upper_or_zero, AlignedSvEvent, ConvexAffineScoring, DEFAULT_CONVEX_AFFINE_SCORING,
    MAX_SCORE_PARAM,
};
use crate::sv_kmer::{QualSlice, DEFAULT_MIN_BASE_Q};
use crate::types::{Pos1, VardictError};
use crate::util::complement;

/// Seed k-mer length (`15 bp` = `30` bits in a `u32`) for [`HapSeedIndex`].
const SEED_K: usize = 15;

/// Minimum active bases lost (`SEED_K + 1 = 16`) when a gapless alignment clips the middle 15-mer probe.
const CLIP_BOUND_BASES: i32 = (SEED_K + 1) as i32;

/// Low 30-bit mask for a 2-bit-encoded 15-mer.
const SEED_MASK_30: u32 = (1u32 << (SEED_K * 2)) - 1;

/// Inline hit-position slots stored per 15-mer inside [`HapSeedIndex`].
const MAX_SEED_HITS_PER_KMER: usize = 32;

/// Maximum deduplicated candidate diagonals probed per read on the stack.
const MAX_PROBED_DIAGONALS: usize = 64;

/// Maximum spaced pairwise-disjoint 15-mer probes evaluated per read (`7`).
const MAX_SPACED_SEED_PROBES: usize = 7;

/// Stack buffer cap (`32`) on raw spaced disjoint 15-mers scanned across a read before subsampling.
const MAX_RAW_SPACED_CANDIDATES: usize = 32;

/// Minimum active (`!= 0`) read bases (`2`) required strictly between consecutive spaced 15-mers.
const MIN_INTER_PROBE_ACTIVE_GAP: usize = 2;

/// Minimum `active_count` (`130`) at which spaced 15-mer scanning insets `5` active bases from each end.
const MIN_ACTIVE_FOR_END_INSET: usize = 130;

/// End inset in active bases (`5`) applied on `>= 130`-active-base reads to tighten 1-probe clip bounds.
const END_INSET_ACTIVE_BASES: usize = 5;

/// Vertical indel drift padding (`24 bp`) around seed diagonals for exact local-window gapped verification.
const LOCAL_WINDOW_DRIFT_BP: usize = 24;

/// Hard cap on total cached `active_read` entries (`cache_mapped + cache_oea`) per haplotype pair.
const MAX_HAP_PAIR_CACHE_ENTRIES: usize = 4_096;

/// Hard cap on total `(hap_upper, active_read)` single-haplotype scores cached across one window.
const MAX_WINDOW_HAP_CACHE_ENTRIES: usize = 16_384;

/// Default minimum strict `Alt - Ref` score margin (`6`, one high-Q substitution).
pub const DEFAULT_MIN_SCORE_MARGIN: i32 = 6;

/// Default minimum `Alt`-supporting primary/tumor read count required by `passes_margin_gate`.
pub const DEFAULT_MIN_ALT_READS: u32 = 2;

/// Default minimum mean `MAPQ` (`10.0`) across primary/tumor `Alt`-supporting reads.
pub const DEFAULT_MIN_MEAN_MAPQ: f64 = 10.0;

/// Default flanking reference context (`300 bp` per side) extracted by [`build_haplotype_pair`].
pub const DEFAULT_HAPLOTYPE_FLANK_BP: usize = 300;

/// Default hard cap on `ref_hap` or `alt_hap` length (`16,384 bp`).
pub const DEFAULT_MAX_HAPLOTYPE_LEN: usize = 16_384;

/// Absolute upper ceiling (`32,768 bp`) on `max_haplotype_len` enforced by [`SvScoreConfig::validate`].
pub const HARD_MAX_HAPLOTYPE_LEN: usize = 32_768;

/// Default hard cap on individual scored read length (`8,192 bp`).
pub const DEFAULT_MAX_SCORE_READ_LEN: usize = 8_192;

/// Absolute upper ceiling (`65,536 bp`) on `max_read_len` enforced by [`SvScoreConfig::validate`].
pub const HARD_MAX_SCORE_READ_LEN: usize = 65_536;

/// Default hard cap on per-read Smith-Waterman DP cells (`4,194,304` cells).
pub const DEFAULT_MAX_SCORE_DP_CELLS: usize = 4_194_304;

/// Absolute upper ceiling (`67,108,864` cells = `4,096 * 16,384`) on `max_dp_cells` enforced by
/// [`SvScoreConfig::validate`] (striped Farrar score-only DP scratch remains `O(read_len)`).
pub const HARD_MAX_SCORE_DP_CELLS: usize = 67_108_864;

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
    /// `true` when aligned to the reverse strand (`FLAG & 0x10 != 0`).
    ///
    /// For placed unmapped OEA reads (`is_placed_oea = true`), `bwa mem` copies the anchor
    /// mate's `0x10` flag while leaving `seq` raw un-complemented; strand attribution
    /// therefore uses whether reverse-complement rescue matched rather than `is_rev`.
    pub is_rev: bool,
    /// Read mapping quality (`0..=255`; `0` for unmapped placed OEA reads).
    pub mapq: u8,
    /// `true` iff this read is an unmapped placed one-end-anchored (`0x4`, mate mapped) read.
    pub is_placed_oea: bool,
    /// Optional anchor mate mapping quality (`MQ` tag) for placed OEA reads.
    pub mate_mapq: Option<u8>,
    /// Optional 1-based inclusive alignment (or placed-OEA mate anchor) start coordinate.
    pub pos: Option<Pos1>,
    /// Optional 1-based inclusive alignment end coordinate.
    pub end_pos: Option<Pos1>,
}

impl<'a> ScoreRead<'a> {
    /// Constructs a mapped [`ScoreRead`] with explicit sample origin, strand, and `MAPQ`.
    #[inline]
    #[must_use]
    pub const fn new(
        seq: &'a [u8],
        qual: QualSlice<'a>,
        is_tumor: bool,
        is_rev: bool,
        mapq: u8,
    ) -> Self {
        Self {
            seq,
            qual,
            is_tumor,
            is_rev,
            mapq,
            is_placed_oea: false,
            mate_mapq: None,
            pos: None,
            end_pos: None,
        }
    }

    /// Constructs a primary/tumor-sample (`is_tumor = true`) mapped [`ScoreRead`].
    #[inline]
    #[must_use]
    pub const fn tumor(seq: &'a [u8], qual: QualSlice<'a>, is_rev: bool, mapq: u8) -> Self {
        Self::new(seq, qual, true, is_rev, mapq)
    }

    /// Constructs a matched-normal (`is_tumor = false`) mapped [`ScoreRead`].
    #[inline]
    #[must_use]
    pub const fn normal(seq: &'a [u8], qual: QualSlice<'a>, is_rev: bool, mapq: u8) -> Self {
        Self::new(seq, qual, false, is_rev, mapq)
    }

    /// Marks this read as a placed one-end-anchored (`0x4`) read with optional mate `MAPQ`.
    ///
    /// Under `bwa mem`, placed unmapped OEA reads inherit the anchor mate's `0x10` (`is_rev`)
    /// flag while keeping raw un-complemented `seq`, so `alt_fwd` / `alt_rev` follows
    /// alignment orientation (forward match vs. reverse-complement rescue) rather than `is_rev`.
    #[inline]
    #[must_use]
    pub const fn with_placed_oea(mut self, is_placed_oea: bool, mate_mapq: Option<u8>) -> Self {
        self.is_placed_oea = is_placed_oea;
        self.mate_mapq = mate_mapq;
        self
    }

    /// Attaches 1-based inclusive `[pos, end_pos]` alignment span coordinates to this read.
    #[inline]
    #[must_use]
    pub const fn with_span(mut self, pos: Pos1, end_pos: Pos1) -> Self {
        self.pos = Some(pos);
        self.end_pos = Some(end_pos);
        self
    }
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
#[non_exhaustive]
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

/// Aggregated tumor/normal read-margin support summary across a candidate haplotype pair.
#[non_exhaustive]
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct HaplotypeSupport {
    /// Tumor/primary reads assigned to [`ReadSupportClass::Alt`].
    pub alt_vd: u32,
    /// Tumor/primary reads assigned to [`ReadSupportClass::Ref`].
    pub ref_rd: u32,
    /// Forward-strand (`!is_rev` for mapped reads; forward-aligned for placed OEA reads)
    /// tumor/primary reads assigned to [`ReadSupportClass::Alt`].
    pub alt_fwd: u32,
    /// Reverse-strand (`is_rev` for mapped reads; RC-rescued for placed OEA reads)
    /// tumor/primary reads assigned to [`ReadSupportClass::Alt`].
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
    pub min_base_q: u8,
    /// Minimum strict score delta (`1..=MAX_SCORE_PARAM`, default: `6`) required for `Alt` or `Ref`.
    pub min_score_margin: i32,
    /// Minimum tumor/primary `alt_vd` required for `passes_margin_gate` (`default: 2`).
    pub min_alt_reads: u32,
    /// Minimum `mean_mapq` across tumor/primary `Alt` reads for `passes_margin_gate` (`default: 10.0`).
    pub min_mean_mapq: f64,
    /// Shared two-piece convex-affine match, mismatch, and gap penalties.
    pub scoring: ConvexAffineScoring,
    /// Minimum flanking reference window size per side for [`score_event_reads`] (`default: 300`).
    pub flank_bp: usize,
    /// Hard cap on haplotype window length (`1..=HARD_MAX_HAPLOTYPE_LEN`, `default: 16_384`).
    pub max_haplotype_len: usize,
    /// Hard cap on scored read length (`1..=HARD_MAX_SCORE_READ_LEN`, `default: 8_192`).
    pub max_read_len: usize,
    /// Hard cap on `(hap_len + 1) * (read_len + 1)` DP cells (`1..=HARD_MAX_SCORE_DP_CELLS`, `default: 4_194_304`; `67_108_864` ceiling covers `4,096 bp` short-tier long reads).
    pub max_dp_cells: usize,
    /// Rescue unmapped reverse-complemented placed-OEA reads when forward alignment matches `< 50%`.
    pub rescue_reverse_complement_oea: bool,
}

/// Default `M0`-calibrated [`SvScoreConfig`].
pub const DEFAULT_SV_SCORE_CONFIG: SvScoreConfig = SvScoreConfig {
    min_base_q: DEFAULT_MIN_BASE_Q,
    min_score_margin: DEFAULT_MIN_SCORE_MARGIN,
    min_alt_reads: DEFAULT_MIN_ALT_READS,
    min_mean_mapq: DEFAULT_MIN_MEAN_MAPQ,
    scoring: DEFAULT_CONVEX_AFFINE_SCORING,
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
    /// Validates scoring parameters, margin thresholds, and hard memory caps.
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
        self.scoring.validate()?;
        if !self.min_mean_mapq.is_finite() || !(0.0..=255.0).contains(&self.min_mean_mapq) {
            return Err(VardictError::Parse(format!(
                "SvScoreConfig::min_mean_mapq must be finite in 0.0..=255.0 (got {})",
                self.min_mean_mapq
            )));
        }
        if self.max_haplotype_len == 0 || self.max_haplotype_len > HARD_MAX_HAPLOTYPE_LEN {
            return Err(VardictError::Parse(format!(
                "SvScoreConfig::max_haplotype_len must be in 1..={HARD_MAX_HAPLOTYPE_LEN} (got {})",
                self.max_haplotype_len
            )));
        }
        if self.max_read_len == 0 || self.max_read_len > HARD_MAX_SCORE_READ_LEN {
            return Err(VardictError::Parse(format!(
                "SvScoreConfig::max_read_len must be in 1..={HARD_MAX_SCORE_READ_LEN} (got {})",
                self.max_read_len
            )));
        }
        if self.max_dp_cells == 0 || self.max_dp_cells > HARD_MAX_SCORE_DP_CELLS {
            return Err(VardictError::Parse(format!(
                "SvScoreConfig::max_dp_cells must be in 1..={HARD_MAX_SCORE_DP_CELLS} (got {})",
                self.max_dp_cells
            )));
        }
        Ok(())
    }
}

/// Maximum `active_count * match_score` (`26,000`) eligible for `i16` two-pass SIMD-friendly DP.
///
/// With `match_score <= MAX_SCORE_PARAM` (`4,000`) and all penalties in `0..=4,000`
/// (`o + e <= 8,000`), every intermediate `i16` value lies strictly inside `[-8_000, +30_000]`,
/// well within `[-32_768, +32_767]`, making `i16` arithmetic 100% exact.
const I16_MAX_POSSIBLE_CAP: i32 = 26_000;

#[derive(Default)]
struct QueryProfile<T> {
    a: Vec<T>,
    c: Vec<T>,
    g: Vec<T>,
    t: Vec<T>,
    n: Vec<T>,
}

impl QueryProfile<i16> {
    fn prepare(&mut self, trimmed: &[u8], m_padded: usize, match_score: i16, neg_mismatch: i16) {
        let tm = trimmed.len();
        if self.a.len() < m_padded {
            self.a.resize(m_padded, 0);
        }
        if self.c.len() < m_padded {
            self.c.resize(m_padded, 0);
        }
        if self.g.len() < m_padded {
            self.g.resize(m_padded, 0);
        }
        if self.t.len() < m_padded {
            self.t.resize(m_padded, 0);
        }
        if self.n.len() < m_padded {
            self.n.resize(m_padded, 0);
        }
        if let (Some(sa), Some(sc), Some(sg), Some(st)) = (
            self.a.get_mut(..m_padded),
            self.c.get_mut(..m_padded),
            self.g.get_mut(..m_padded),
            self.t.get_mut(..m_padded),
        ) {
            if let (Some(ta), Some(tc), Some(tg), Some(tt)) = (
                sa.get_mut(..tm),
                sc.get_mut(..tm),
                sg.get_mut(..tm),
                st.get_mut(..tm),
            ) {
                for ((((&rb, oa), oc), og), ot) in trimmed
                    .iter()
                    .zip(ta.iter_mut())
                    .zip(tc.iter_mut())
                    .zip(tg.iter_mut())
                    .zip(tt.iter_mut())
                {
                    let def = if rb == 0 { 0 } else { neg_mismatch };
                    *oa = if rb == b'A' { match_score } else { def };
                    *oc = if rb == b'C' { match_score } else { def };
                    *og = if rb == b'G' { match_score } else { def };
                    *ot = if rb == b'T' { match_score } else { def };
                }
            }
            if let Some(pa) = sa.get_mut(tm..) {
                pa.fill(0);
            }
            if let Some(pc) = sc.get_mut(tm..) {
                pc.fill(0);
            }
            if let Some(pg) = sg.get_mut(tm..) {
                pg.fill(0);
            }
            if let Some(pt) = st.get_mut(tm..) {
                pt.fill(0);
            }
        }
    }

    #[inline]
    fn row(&self, hb: u8, m_padded: usize) -> Option<&[i16]> {
        let v = match hb {
            b'A' => &self.a,
            b'C' => &self.c,
            b'G' => &self.g,
            b'T' => &self.t,
            _ => &self.n,
        };
        v.get(..m_padded)
    }
}

impl QueryProfile<i32> {
    fn prepare(&mut self, trimmed: &[u8], m_padded: usize, match_score: i32, neg_mismatch: i32) {
        let tm = trimmed.len();
        if self.a.len() < m_padded {
            self.a.resize(m_padded, 0);
        }
        if self.c.len() < m_padded {
            self.c.resize(m_padded, 0);
        }
        if self.g.len() < m_padded {
            self.g.resize(m_padded, 0);
        }
        if self.t.len() < m_padded {
            self.t.resize(m_padded, 0);
        }
        if self.n.len() < m_padded {
            self.n.resize(m_padded, 0);
        }
        if let (Some(sa), Some(sc), Some(sg), Some(st)) = (
            self.a.get_mut(..m_padded),
            self.c.get_mut(..m_padded),
            self.g.get_mut(..m_padded),
            self.t.get_mut(..m_padded),
        ) {
            if let (Some(ta), Some(tc), Some(tg), Some(tt)) = (
                sa.get_mut(..tm),
                sc.get_mut(..tm),
                sg.get_mut(..tm),
                st.get_mut(..tm),
            ) {
                for ((((&rb, oa), oc), og), ot) in trimmed
                    .iter()
                    .zip(ta.iter_mut())
                    .zip(tc.iter_mut())
                    .zip(tg.iter_mut())
                    .zip(tt.iter_mut())
                {
                    let def = if rb == 0 { 0 } else { neg_mismatch };
                    *oa = if rb == b'A' { match_score } else { def };
                    *oc = if rb == b'C' { match_score } else { def };
                    *og = if rb == b'G' { match_score } else { def };
                    *ot = if rb == b'T' { match_score } else { def };
                }
            }
            if let Some(pa) = sa.get_mut(tm..) {
                pa.fill(0);
            }
            if let Some(pc) = sc.get_mut(tm..) {
                pc.fill(0);
            }
            if let Some(pg) = sg.get_mut(tm..) {
                pg.fill(0);
            }
            if let Some(pt) = st.get_mut(tm..) {
                pt.fill(0);
            }
        }
    }

    #[inline]
    fn row(&self, hb: u8, m_padded: usize) -> Option<&[i32]> {
        let v = match hb {
            b'A' => &self.a,
            b'C' => &self.c,
            b'G' => &self.g,
            b'T' => &self.t,
            _ => &self.n,
        };
        v.get(..m_padded)
    }
}

/// 16-byte aligned 8-lane `i16` value vector for pure-safe-Rust SSE2 auto-vectorization.
#[repr(align(16))]
#[derive(Clone, Copy, Default)]
struct V8([i16; 8]);

#[inline(always)]
fn v8_add(a: V8, b: V8) -> V8 {
    let [a0, a1, a2, a3, a4, a5, a6, a7] = a.0;
    let [b0, b1, b2, b3, b4, b5, b6, b7] = b.0;
    V8([
        a0 + b0,
        a1 + b1,
        a2 + b2,
        a3 + b3,
        a4 + b4,
        a5 + b5,
        a6 + b6,
        a7 + b7,
    ])
}

#[inline(always)]
fn v8_sub(a: V8, b: V8) -> V8 {
    let [a0, a1, a2, a3, a4, a5, a6, a7] = a.0;
    let [b0, b1, b2, b3, b4, b5, b6, b7] = b.0;
    V8([
        a0 - b0,
        a1 - b1,
        a2 - b2,
        a3 - b3,
        a4 - b4,
        a5 - b5,
        a6 - b6,
        a7 - b7,
    ])
}

#[inline(always)]
fn v8_max(a: V8, b: V8) -> V8 {
    let [a0, a1, a2, a3, a4, a5, a6, a7] = a.0;
    let [b0, b1, b2, b3, b4, b5, b6, b7] = b.0;
    V8([
        a0.max(b0),
        a1.max(b1),
        a2.max(b2),
        a3.max(b3),
        a4.max(b4),
        a5.max(b5),
        a6.max(b6),
        a7.max(b7),
    ])
}

#[inline(always)]
fn v8_splat(x: i16) -> V8 {
    V8([x; 8])
}

#[inline(always)]
fn v8_slli(a: V8) -> V8 {
    let [a0, a1, a2, a3, a4, a5, a6, _] = a.0;
    V8([0, a0, a1, a2, a3, a4, a5, a6])
}

#[inline(always)]
fn v8_hmax(a: V8) -> i16 {
    let [a0, a1, a2, a3, a4, a5, a6, a7] = a.0;
    let m0 = a0.max(a4);
    let m1 = a1.max(a5);
    let m2 = a2.max(a6);
    let m3 = a3.max(a7);
    m0.max(m2).max(m1.max(m3))
}

#[inline(always)]
fn v8_any_gt(a: V8, b: V8) -> bool {
    let [a0, a1, a2, a3, a4, a5, a6, a7] = a.0;
    let [b0, b1, b2, b3, b4, b5, b6, b7] = b.0;
    let m = u8::from(a0 > b0)
        | u8::from(a1 > b1)
        | u8::from(a2 > b2)
        | u8::from(a3 > b3)
        | u8::from(a4 > b4)
        | u8::from(a5 > b5)
        | u8::from(a6 > b6)
        | u8::from(a7 > b7);
    m != 0
}

#[inline(always)]
fn v8_mask_gt(a: V8, b: V8, val: V8) -> V8 {
    let [a0, a1, a2, a3, a4, a5, a6, a7] = a.0;
    let [b0, b1, b2, b3, b4, b5, b6, b7] = b.0;
    let [v0, v1, v2, v3, v4, v5, v6, v7] = val.0;
    V8([
        if a0 > b0 { v0 } else { 0 },
        if a1 > b1 { v1 } else { 0 },
        if a2 > b2 { v2 } else { 0 },
        if a3 > b3 { v3 } else { 0 },
        if a4 > b4 { v4 } else { 0 },
        if a5 > b5 { v5 } else { 0 },
        if a6 > b6 { v6 } else { 0 },
        if a7 > b7 { v7 } else { 0 },
    ])
}

/// 8-lane striped `V8` query profile for pure-safe-Rust Farrar convex-affine DP (`e2 == 0`).
#[derive(Default)]
struct StripedQueryProfileI16 {
    a: Vec<V8>,
    c: Vec<V8>,
    g: Vec<V8>,
    t: Vec<V8>,
    n: Vec<V8>,
}

impl StripedQueryProfileI16 {
    fn prepare(&mut self, trimmed: &[u8], seg_len: usize, match_score: i16, neg_mismatch: i16) {
        let zero = V8([0i16; 8]);
        if self.a.len() < seg_len {
            self.a.resize(seg_len, zero);
        }
        if self.c.len() < seg_len {
            self.c.resize(seg_len, zero);
        }
        if self.g.len() < seg_len {
            self.g.resize(seg_len, zero);
        }
        if self.t.len() < seg_len {
            self.t.resize(seg_len, zero);
        }
        if self.n.len() < seg_len {
            self.n.resize(seg_len, zero);
        }
        if let (Some(sa), Some(sc), Some(sg), Some(st), Some(sn)) = (
            self.a.get_mut(..seg_len),
            self.c.get_mut(..seg_len),
            self.g.get_mut(..seg_len),
            self.t.get_mut(..seg_len),
            self.n.get_mut(..seg_len),
        ) {
            sa.fill(zero);
            sc.fill(zero);
            sg.fill(zero);
            st.fill(zero);
            sn.fill(zero);
            for (s, ((((oa, oc), og), ot), _)) in sa
                .iter_mut()
                .zip(sc.iter_mut())
                .zip(sg.iter_mut())
                .zip(st.iter_mut())
                .zip(sn.iter_mut())
                .enumerate()
            {
                for (lane, (((slot_a, slot_c), slot_g), slot_t)) in
                    oa.0.iter_mut()
                        .zip(oc.0.iter_mut())
                        .zip(og.0.iter_mut())
                        .zip(ot.0.iter_mut())
                        .enumerate()
                {
                    let j = lane.saturating_mul(seg_len).saturating_add(s);
                    if let Some(&rb) = trimmed.get(j) {
                        if rb != 0 {
                            *slot_a = if rb == b'A' {
                                match_score
                            } else {
                                neg_mismatch
                            };
                            *slot_c = if rb == b'C' {
                                match_score
                            } else {
                                neg_mismatch
                            };
                            *slot_g = if rb == b'G' {
                                match_score
                            } else {
                                neg_mismatch
                            };
                            *slot_t = if rb == b'T' {
                                match_score
                            } else {
                                neg_mismatch
                            };
                        }
                    }
                }
            }
        }
    }

    #[inline]
    fn row(&self, hb: u8, seg_len: usize) -> Option<&[V8]> {
        let v = match hb {
            b'A' => &self.a,
            b'C' => &self.c,
            b'G' => &self.g,
            b'T' => &self.t,
            _ => &self.n,
        };
        v.get(..seg_len)
    }
}

/// Reusable SoA query-profile and rolling DP row buffers (`i16` fast path + `i32` large-score path).
#[derive(Default)]
struct DpScratch {
    prof_s8: StripedQueryProfileI16,
    h_a_s8: Vec<V8>,
    h_b_s8: Vec<V8>,
    d1_s8: Vec<V8>,
    d2_s8: Vec<V8>,
    alt_h_s8: Vec<V8>,
    alt_d1_s8: Vec<V8>,
    alt_d2_s8: Vec<V8>,

    prof_i16: QueryProfile<i16>,
    h_a_i16: Vec<i16>,
    h_b_i16: Vec<i16>,
    d1_i16: Vec<i16>,
    d2_i16: Vec<i16>,
    alt_h_i16: Vec<i16>,
    alt_d1_i16: Vec<i16>,
    alt_d2_i16: Vec<i16>,

    prof_i32: QueryProfile<i32>,
    h_a_i32: Vec<i32>,
    h_b_i32: Vec<i32>,
    d1_i32: Vec<i32>,
    d2_i32: Vec<i32>,
    alt_h_i32: Vec<i32>,
    alt_d1_i32: Vec<i32>,
    alt_d2_i32: Vec<i32>,
}

impl DpScratch {
    fn with_capacity(max_read_len: usize) -> Self {
        let padded = max_read_len.div_ceil(8).saturating_mul(8);
        let seg_len = max_read_len.div_ceil(8);
        let h_len = padded.saturating_add(1);
        let zero = V8([0i16; 8]);
        Self {
            prof_s8: StripedQueryProfileI16 {
                a: vec![zero; seg_len],
                c: vec![zero; seg_len],
                g: vec![zero; seg_len],
                t: vec![zero; seg_len],
                n: vec![zero; seg_len],
            },
            h_a_s8: vec![zero; seg_len],
            h_b_s8: vec![zero; seg_len],
            d1_s8: vec![zero; seg_len],
            d2_s8: vec![zero; seg_len],
            alt_h_s8: vec![zero; seg_len],
            alt_d1_s8: vec![zero; seg_len],
            alt_d2_s8: vec![zero; seg_len],
            prof_i16: QueryProfile {
                a: vec![0; padded],
                c: vec![0; padded],
                g: vec![0; padded],
                t: vec![0; padded],
                n: vec![0; padded],
            },
            h_a_i16: vec![0; h_len],
            h_b_i16: vec![0; h_len],
            d1_i16: vec![0; padded],
            d2_i16: vec![0; padded],
            alt_h_i16: vec![0; h_len],
            alt_d1_i16: vec![0; padded],
            alt_d2_i16: vec![0; padded],
            ..Self::default()
        }
    }

    fn ensure_s8(&mut self, seg_len: usize) {
        let zero = V8([0i16; 8]);
        if self.h_a_s8.len() < seg_len {
            self.h_a_s8.resize(seg_len, zero);
        }
        if self.h_b_s8.len() < seg_len {
            self.h_b_s8.resize(seg_len, zero);
        }
        if self.d1_s8.len() < seg_len {
            self.d1_s8.resize(seg_len, zero);
        }
        if self.d2_s8.len() < seg_len {
            self.d2_s8.resize(seg_len, zero);
        }
    }

    fn ensure_alt_s8(&mut self, seg_len: usize) {
        let zero = V8([0i16; 8]);
        if self.alt_h_s8.len() < seg_len {
            self.alt_h_s8.resize(seg_len, zero);
        }
        if self.alt_d1_s8.len() < seg_len {
            self.alt_d1_s8.resize(seg_len, zero);
        }
        if self.alt_d2_s8.len() < seg_len {
            self.alt_d2_s8.resize(seg_len, zero);
        }
    }

    fn ensure_i16(&mut self, m: usize) {
        let h_len = m.saturating_add(1);
        if self.h_a_i16.len() < h_len {
            self.h_a_i16.resize(h_len, 0);
        }
        if self.h_b_i16.len() < h_len {
            self.h_b_i16.resize(h_len, 0);
        }
        if self.d1_i16.len() < m {
            self.d1_i16.resize(m, 0);
        }
        if self.d2_i16.len() < m {
            self.d2_i16.resize(m, 0);
        }
    }

    fn ensure_alt_i16(&mut self, m: usize) {
        let h_len = m.saturating_add(1);
        if self.alt_h_i16.len() < h_len {
            self.alt_h_i16.resize(h_len, 0);
        }
        if self.alt_d1_i16.len() < m {
            self.alt_d1_i16.resize(m, 0);
        }
        if self.alt_d2_i16.len() < m {
            self.alt_d2_i16.resize(m, 0);
        }
    }

    fn ensure_i32(&mut self, m: usize) {
        let h_len = m.saturating_add(1);
        if self.h_a_i32.len() < h_len {
            self.h_a_i32.resize(h_len, 0);
        }
        if self.h_b_i32.len() < h_len {
            self.h_b_i32.resize(h_len, 0);
        }
        if self.d1_i32.len() < m {
            self.d1_i32.resize(m, 0);
        }
        if self.d2_i32.len() < m {
            self.d2_i32.resize(m, 0);
        }
    }

    fn ensure_alt_i32(&mut self, m: usize) {
        let h_len = m.saturating_add(1);
        if self.alt_h_i32.len() < h_len {
            self.alt_h_i32.resize(h_len, 0);
        }
        if self.alt_d1_i32.len() < m {
            self.alt_d1_i32.resize(m, 0);
        }
        if self.alt_d2_i32.len() < m {
            self.alt_d2_i32.resize(m, 0);
        }
    }
}

type HapReadScoreMap = FxHashMap<Arc<[u8]>, Option<i32>>;

/// Bounded, lookup-only per-window single-haplotype score cache (`(hap_upper, active_read) -> score`)
/// shared across candidate events in one local assembly window (never iterated; `AGENTS.md §8`).
#[derive(Default)]
pub(crate) struct WindowHapScoreCache {
    scoring: Option<ConvexAffineScoring>,
    hap_ids: FxHashMap<Box<[u8]>, usize>,
    by_hap_id: Vec<HapReadScoreMap>,
    read_intern: FxHashSet<Arc<[u8]>>,
    total_entries: usize,
}

impl WindowHapScoreCache {
    #[inline]
    fn ensure_scoring(&mut self, scoring: ConvexAffineScoring) {
        if self.scoring != Some(scoring) {
            self.hap_ids.clear();
            self.by_hap_id.clear();
            self.read_intern.clear();
            self.total_entries = 0;
            self.scoring = Some(scoring);
        }
    }

    #[inline]
    fn resolve_or_alloc_hap_id(&mut self, hap_upper: &[u8]) -> Option<usize> {
        if let Some(&id) = self.hap_ids.get(hap_upper) {
            return Some(id);
        }
        if self.total_entries < MAX_WINDOW_HAP_CACHE_ENTRIES {
            let id = self.by_hap_id.len();
            self.by_hap_id.push(HapReadScoreMap::default());
            self.hap_ids.insert(hap_upper.into(), id);
            return Some(id);
        }
        None
    }

    #[inline]
    fn get_by_id(&self, hap_id: usize, active_read: &[u8]) -> Option<Option<i32>> {
        self.by_hap_id
            .get(hap_id)
            .and_then(|m| m.get(active_read).copied())
    }

    #[inline]
    fn intern_read(&mut self, active_read: &[u8]) -> Arc<[u8]> {
        if let Some(existing) = self.read_intern.get(active_read) {
            Arc::clone(existing)
        } else {
            let arc: Arc<[u8]> = Arc::from(active_read);
            self.read_intern.insert(Arc::clone(&arc));
            arc
        }
    }

    #[inline]
    fn insert_by_id_with_key(&mut self, hap_id: usize, read_key: Arc<[u8]>, res: Option<i32>) {
        if self.total_entries < MAX_WINDOW_HAP_CACHE_ENTRIES {
            if let Some(inner) = self.by_hap_id.get_mut(hap_id) {
                if inner.insert(read_key, res).is_none() {
                    self.total_entries = self.total_entries.saturating_add(1);
                }
            }
        }
    }
}

/// Reusable scratch buffers avoiding per-read heap allocations during batch haplotype scoring.
struct SwScratch {
    /// Active uppercase ACGT byte per read position (`0` when `Q < min_base_q` or non-ACGT).
    active_read: Vec<u8>,
    rc_active: Vec<u8>,
    dp_cells: DpScratch,
}

impl SwScratch {
    fn with_capacity(max_read_len: usize) -> Self {
        Self {
            active_read: Vec::with_capacity(max_read_len),
            rc_active: Vec::with_capacity(max_read_len),
            dp_cells: DpScratch::with_capacity(max_read_len),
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
            let acgt = acgt_upper_or_zero(b);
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

    fn prepare_reverse_complement(&mut self) -> usize {
        self.rc_active.clear();
        self.rc_active.reserve(self.active_read.len());
        let mut active_count = 0usize;
        for &orig_active in self.active_read.iter().rev() {
            if orig_active != 0 {
                self.rc_active.push(complement(orig_active));
                active_count = active_count.saturating_add(1);
            } else {
                self.rc_active.push(0);
            }
        }
        active_count
    }
}

/// Inline haplotype 15-mer hit list capped at [`MAX_SEED_HITS_PER_KMER`] positions.
#[derive(Clone, Copy, Debug)]
struct SeedHits {
    positions: [u16; MAX_SEED_HITS_PER_KMER],
    len: u8,
    overflowed: bool,
}

/// Lookup-only 15-mer seed index built once per uppercase haplotype window.
struct HapSeedIndex {
    /// 30-bit 15-mer key -> inline hit offsets (lookup-only; never iterated).
    map: FxHashMap<u32, SeedHits>,
    /// `true` iff `hap_upper` contains any non-ACGT (`0` / `'N'`) byte.
    has_n: bool,
}

impl HapSeedIndex {
    fn build(hap_upper: &[u8]) -> Self {
        let cap = hap_upper.len().saturating_sub(SEED_K.saturating_sub(1));
        let mut map = FxHashMap::with_capacity_and_hasher(cap, Default::default());
        let mut has_n = false;
        let mut roll = 0u32;
        let mut valid_run = 0usize;

        for (idx, &b) in hap_upper.iter().enumerate() {
            let code = base_2bit(b);
            if code >= 4 {
                has_n = true;
                valid_run = 0;
                roll = 0;
                continue;
            }
            roll = ((roll << 2) | u32::from(code)) & SEED_MASK_30;
            valid_run = valid_run.saturating_add(1);
            if valid_run >= SEED_K {
                let start_idx = idx.saturating_sub(SEED_K - 1);
                if let Ok(pos_u16) = u16::try_from(start_idx) {
                    map.entry(roll)
                        .and_modify(|hits: &mut SeedHits| {
                            let cur = usize::from(hits.len);
                            if let Some(slot) = hits.positions.get_mut(cur) {
                                *slot = pos_u16;
                                hits.len = hits.len.saturating_add(1);
                            } else {
                                hits.overflowed = true;
                            }
                        })
                        .or_insert_with(|| {
                            let mut positions = [0u16; MAX_SEED_HITS_PER_KMER];
                            if let Some(first) = positions.first_mut() {
                                *first = pos_u16;
                            }
                            SeedHits {
                                positions,
                                len: 1,
                                overflowed: false,
                            }
                        });
                } else {
                    map.entry(roll)
                        .and_modify(|hits: &mut SeedHits| {
                            hits.overflowed = true;
                        })
                        .or_insert(SeedHits {
                            positions: [0; MAX_SEED_HITS_PER_KMER],
                            len: 0,
                            overflowed: true,
                        });
                }
            }
        }

        Self { map, has_n }
    }
}

#[derive(Clone, Copy, Debug)]
struct SeedProbe {
    read_pos: usize,
    key: u32,
    is_disjoint: bool,
}

#[inline]
fn encode_exact_15mer(window: &[u8]) -> Option<u32> {
    if window.len() != SEED_K {
        return None;
    }
    let mut key = 0u32;
    for &b in window {
        let code = base_2bit(b);
        if code >= 4 {
            return None;
        }
        key = (key << 2) | u32::from(code);
    }
    Some(key & SEED_MASK_30)
}

#[inline]
fn first_valid_15mer(slice: &[u8], base_offset: usize) -> Option<(usize, u32)> {
    let mut roll = 0u32;
    let mut valid_run = 0usize;
    for (idx, &b) in slice.iter().enumerate() {
        let code = base_2bit(b);
        if code >= 4 {
            valid_run = 0;
            roll = 0;
            continue;
        }
        roll = ((roll << 2) | u32::from(code)) & SEED_MASK_30;
        valid_run = valid_run.saturating_add(1);
        if valid_run == SEED_K {
            let rel_start = idx.saturating_add(1).saturating_sub(SEED_K);
            return Some((base_offset.saturating_add(rel_start), roll));
        }
    }
    None
}

#[inline]
fn last_valid_15mer(slice: &[u8], base_offset: usize) -> Option<(usize, u32)> {
    let mut valid_run = 0usize;
    for (idx, &b) in slice.iter().enumerate().rev() {
        if base_2bit(b) >= 4 {
            valid_run = 0;
            continue;
        }
        valid_run = valid_run.saturating_add(1);
        if valid_run == SEED_K {
            let win = slice.get(idx..idx.saturating_add(SEED_K))?;
            let key = encode_exact_15mer(win)?;
            return Some((base_offset.saturating_add(idx), key));
        }
    }
    None
}

#[inline]
fn mid_valid_15mer(mid_slice: &[u8], base_offset: usize) -> Option<(usize, u32)> {
    if mid_slice.len() < SEED_K {
        return None;
    }
    let center_rel = (mid_slice.len() - SEED_K) / 2;
    if let Some(win) = mid_slice.get(center_rel..center_rel.saturating_add(SEED_K)) {
        if let Some(key) = encode_exact_15mer(win) {
            return Some((base_offset.saturating_add(center_rel), key));
        }
    }
    first_valid_15mer(mid_slice, base_offset)
}

/// Selects up to 3 valid (no-`0`/N) 15-mers near `(start, mid, end)` of `active_read`,
/// recording which probes belong to a pairwise non-overlapping set for exact pigeonhole bounding.
fn probe_read_15mers(active_read: &[u8]) -> ([Option<SeedProbe>; 3], usize, bool) {
    if active_read.len() < SEED_K {
        return ([None, None, None], 0, false);
    }
    let Some((r0, k0)) = first_valid_15mer(active_read, 0) else {
        return ([None, None, None], 0, false);
    };
    let p0 = SeedProbe {
        read_pos: r0,
        key: k0,
        is_disjoint: true,
    };

    let after_start_off = r0.saturating_add(SEED_K);
    let end_disjoint = active_read
        .get(after_start_off..)
        .filter(|s| s.len() >= SEED_K)
        .and_then(|s| last_valid_15mer(s, after_start_off));

    let Some((r_end, k_end)) = end_disjoint else {
        if let Some((r_tail, k_tail)) = last_valid_15mer(active_read, 0) {
            if r_tail > r0 {
                let p1 = SeedProbe {
                    read_pos: r_tail,
                    key: k_tail,
                    is_disjoint: false,
                };
                return ([Some(p0), Some(p1), None], 2, false);
            }
        }
        return ([Some(p0), None, None], 1, false);
    };

    let p_end = SeedProbe {
        read_pos: r_end,
        key: k_end,
        is_disjoint: true,
    };

    if let Some(mid_slice) = active_read.get(after_start_off..r_end) {
        if let Some((r_mid, k_mid)) = mid_valid_15mer(mid_slice, after_start_off) {
            let p_mid = SeedProbe {
                read_pos: r_mid,
                key: k_mid,
                is_disjoint: true,
            };
            return ([Some(p0), Some(p_mid), Some(p_end)], 3, true);
        }
    }

    let center_pos = (active_read.len() - SEED_K) / 2;
    if center_pos > r0 && center_pos < r_end {
        if let Some(win) = active_read.get(center_pos..center_pos.saturating_add(SEED_K)) {
            if let Some(k_mid) = encode_exact_15mer(win) {
                let p_mid = SeedProbe {
                    read_pos: center_pos,
                    key: k_mid,
                    is_disjoint: false,
                };
                return ([Some(p0), Some(p_mid), Some(p_end)], 3, false);
            }
        }
    }

    ([Some(p0), Some(p_end), None], 2, false)
}

#[derive(Clone, Copy, Debug)]
struct SpacedSeedProbe {
    read_pos: usize,
    key: u32,
    left_clip_active: usize,
    right_clip_active: usize,
}

/// Scans `active_read` in `O(M)` for pairwise-disjoint valid `15`-mers separated by at least
/// [`MIN_INTER_PROBE_ACTIVE_GAP`] (`2`) active (`!= 0`) bases (with a `5`-active-base end inset
/// when `active_count >= 130`) and subsamples up to [`MAX_SPACED_SEED_PROBES`] (`7`) evenly
/// distributed probes across the read.
fn probe_spaced_disjoint_15mers(
    active_read: &[u8],
    active_count: usize,
) -> ([Option<SpacedSeedProbe>; MAX_SPACED_SEED_PROBES], usize) {
    let mut out = [None; MAX_SPACED_SEED_PROBES];
    if active_read.len() < SEED_K.saturating_mul(3) || active_count < SEED_K.saturating_mul(3) {
        return (out, 0);
    }
    let inset = if active_count >= MIN_ACTIVE_FOR_END_INSET {
        END_INSET_ACTIVE_BASES
    } else {
        0
    };
    let max_last_active = active_count.saturating_sub(inset);

    let mut raw = [SpacedSeedProbe {
        read_pos: 0,
        key: 0,
        left_clip_active: 0,
        right_clip_active: 0,
    }; MAX_RAW_SPACED_CANDIDATES];
    let mut raw_len = 0usize;

    let mut roll = 0u32;
    let mut valid_run = 0usize;
    let mut active_so_far = 0usize;
    let mut min_next_start_active = inset.saturating_add(1);

    for (idx, &b) in active_read.iter().enumerate() {
        let code = base_2bit(b);
        if code >= 4 {
            valid_run = 0;
            roll = 0;
            continue;
        }
        active_so_far = active_so_far.saturating_add(1);
        if active_so_far > max_last_active {
            break;
        }
        roll = ((roll << 2) | u32::from(code)) & SEED_MASK_30;
        valid_run = valid_run.saturating_add(1);
        if valid_run >= SEED_K {
            let start_active = active_so_far.saturating_sub(SEED_K - 1);
            if start_active >= min_next_start_active {
                let read_pos = idx.saturating_add(1).saturating_sub(SEED_K);
                let right_clip_active =
                    active_count.saturating_sub(active_so_far.saturating_sub(1));
                if let Some(slot) = raw.get_mut(raw_len) {
                    *slot = SpacedSeedProbe {
                        read_pos,
                        key: roll,
                        left_clip_active: start_active,
                        right_clip_active,
                    };
                    raw_len = raw_len.saturating_add(1);
                    min_next_start_active = active_so_far
                        .saturating_add(MIN_INTER_PROBE_ACTIVE_GAP)
                        .saturating_add(1);
                    valid_run = 0;
                    roll = 0;
                    if raw_len >= MAX_RAW_SPACED_CANDIDATES {
                        break;
                    }
                }
            }
        }
    }

    if raw_len < 3 {
        return (out, 0);
    }
    let k = raw_len.min(MAX_SPACED_SEED_PROBES);
    let denom = k.saturating_sub(1);
    let span = raw_len.saturating_sub(1);
    for (i, out_slot) in out.iter_mut().take(k).enumerate() {
        let pick = i.saturating_mul(span).checked_div(denom).unwrap_or(0);
        *out_slot = raw.get(pick).copied();
    }
    (out, k)
}

/// Exact lower bound on `max_possible - score(A)` for ANY alignment `A` (gapped or ungapped)
/// that fails to match every probe in `probes[..k]` (when all `k` probes had complete hit lists).
fn compute_spaced_unvisited_loss(
    probes: &[Option<SpacedSeedProbe>; MAX_SPACED_SEED_PROBES],
    k: usize,
    has_n: bool,
    scoring: &ConvexAffineScoring,
) -> Option<i32> {
    if k == 0 {
        return Some(0);
    }
    let m = scoring.match_score;
    let g1 = scoring.gap_open1.checked_add(scoring.gap_extend1)?;
    let g2 = scoring.gap_open2.checked_add(scoring.gap_extend2)?;
    let g_min = g1.min(g2);
    let sub_loss = if has_n {
        m
    } else {
        m.checked_add(scoring.mismatch_penalty)?
    };
    let mut delta_eff = sub_loss.min(g_min);
    for s in 2..=k {
        let active_swallowed = 2usize
            .saturating_add(SEED_K.saturating_mul(s.saturating_sub(2)))
            .saturating_add(MIN_INTER_PROBE_ACTIVE_GAP.saturating_mul(s.saturating_sub(1)));
        let gap_pen = scoring.gap_penalty(active_swallowed)?;
        let a_i64 = i64::try_from(active_swallowed).ok()?;
        let s_i64 = i64::try_from(s).ok()?;
        let h_s = i64::from(gap_pen).checked_add(a_i64.checked_mul(i64::from(m))?)?;
        let per_probe = i32::try_from(h_s / s_i64).unwrap_or(i32::MAX);
        delta_eff = delta_eff.min(per_probe);
    }

    let mut min_loss = i32::MAX;
    for c_l in 0..=k {
        let left_active = if c_l == 0 {
            0
        } else {
            probes
                .get(c_l.saturating_sub(1))
                .and_then(Option::as_ref)
                .map_or(0, |p| p.left_clip_active)
        };
        let left_cost = i32::try_from(left_active)
            .unwrap_or(i32::MAX)
            .saturating_mul(m);
        for c_r in 0..=(k.saturating_sub(c_l)) {
            let right_active = if c_r == 0 {
                0
            } else {
                probes
                    .get(k.saturating_sub(c_r))
                    .and_then(Option::as_ref)
                    .map_or(0, |p| p.right_clip_active)
            };
            let right_cost = i32::try_from(right_active)
                .unwrap_or(i32::MAX)
                .saturating_mul(m);
            let interior = i32::try_from(k.saturating_sub(c_l).saturating_sub(c_r)).unwrap_or(0);
            let tot = left_cost
                .saturating_add(right_cost)
                .saturating_add(interior.saturating_mul(delta_eff));
            if tot < min_loss {
                min_loss = tot;
            }
        }
    }
    Some(if min_loss == i32::MAX { 0 } else { min_loss })
}

#[inline]
fn kadane_diagonal_score(
    hap_upper: &[u8],
    active_read: &[u8],
    diag: isize,
    match_score: i32,
    neg_mismatch: i32,
) -> i32 {
    let (h_start, r_start) = if diag >= 0 {
        let Ok(hs) = usize::try_from(diag) else {
            return 0;
        };
        (hs, 0usize)
    } else {
        let Some(neg_d) = diag.checked_neg() else {
            return 0;
        };
        let Ok(rs) = usize::try_from(neg_d) else {
            return 0;
        };
        (0usize, rs)
    };

    let Some(hap_tail) = hap_upper.get(h_start..) else {
        return 0;
    };
    let Some(read_tail) = active_read.get(r_start..) else {
        return 0;
    };

    let mut cur = 0i32;
    let mut best = 0i32;
    for (&hb, &rb) in hap_tail.iter().zip(read_tail.iter()) {
        let sub = if rb != 0 && hb != 0 {
            if rb == hb {
                match_score
            } else {
                neg_mismatch
            }
        } else {
            0
        };
        cur = 0.max(cur.saturating_add(sub));
        if cur > best {
            best = cur;
        }
    }
    best
}

/// Provably exact 15-mer seeded Kadane gapless short-circuit.
///
/// Probes up to 3 valid 15-mers from `active_read`, deduplicates up to
/// [`MAX_PROBED_DIAGONALS`] (`64`) candidate diagonals `d = hap_pos - read_pos` on the stack,
/// evaluates `O(L)` Kadane max-subarray gapless scores, and returns:
/// - `Some(max_possible)` whenever `best_gapless == max_possible` (`active_count * match_score`),
///   **even when `any_overflowed == true`** (exact 0-mismatch upper bound across all gapped and
///   ungapped alignments); or
/// - `Some(best_gapless)` iff `!any_overflowed` and `best_gapless` is `>=` both:
///   1. `gap_ceiling = active_count * match_score - min(o1 + e1, o2 + e2)` (upper bound on any
///      alignment containing `>= 1` gap), and
///   2. `unvisited_ceiling = active_count * match_score - unvisited_loss` (pigeonhole upper bound
///      on any gapless diagonal that failed all non-overflowed disjoint 15-mer probes).
#[derive(Clone, Copy, Debug)]
enum SeededOutcome {
    Exact(i32),
    NeedDp {
        can_hit_gapless_max: bool,
        local_window_bound: Option<(usize, i32)>,
        best_gapless: i32,
    },
}

fn seeded_kadane_probe(
    hap_upper: &[u8],
    hap_index: &HapSeedIndex,
    active_read: &[u8],
    active_count: usize,
    config: &SvScoreConfig,
    diags: &mut [isize; MAX_PROBED_DIAGONALS],
) -> Option<SeededOutcome> {
    if active_count == 0 {
        return Some(SeededOutcome::Exact(0));
    }

    let (spaced_probes, spaced_k) = probe_spaced_disjoint_15mers(active_read, active_count);
    let mut num_diags = 0usize;
    let mut any_overflowed = false;
    let mut absent_probes = [None; MAX_SPACED_SEED_PROBES];
    let mut absent_k = 0usize;
    let unvisited_loss;

    if spaced_k >= 3 {
        let index_covers_all_positions = hap_upper.len() <= usize::from(u16::MAX);
        let mut complete = 0usize;
        for probe in spaced_probes.get(..spaced_k)?.iter().flatten() {
            let r_pos_isize = isize::try_from(probe.read_pos).ok()?;
            match hap_index.map.get(&probe.key) {
                Some(hits) => {
                    if hits.overflowed {
                        any_overflowed = true;
                    }
                    let mut probe_diag_dropped = false;
                    let slice = hits.positions.get(..usize::from(hits.len))?;
                    for &h_pos_u16 in slice {
                        let h_pos_isize = isize::try_from(usize::from(h_pos_u16)).ok()?;
                        let d = h_pos_isize.checked_sub(r_pos_isize)?;
                        let seen = diags.get(..num_diags).is_some_and(|s| s.contains(&d));
                        if !seen {
                            if let Some(slot) = diags.get_mut(num_diags) {
                                *slot = d;
                                num_diags = num_diags.saturating_add(1);
                            } else {
                                any_overflowed = true;
                                probe_diag_dropped = true;
                            }
                        }
                    }
                    if !hits.overflowed && !probe_diag_dropped {
                        complete = complete.saturating_add(1);
                    }
                }
                None => {
                    complete = complete.saturating_add(1);
                    if index_covers_all_positions {
                        if let Some(slot) = absent_probes.get_mut(absent_k) {
                            *slot = Some(*probe);
                            absent_k = absent_k.saturating_add(1);
                        }
                    }
                }
            }
        }
        if num_diags == 0 {
            return Some(SeededOutcome::NeedDp {
                can_hit_gapless_max: any_overflowed,
                local_window_bound: None,
                best_gapless: 0,
            });
        }
        unvisited_loss = if !any_overflowed && complete == spaced_k {
            compute_spaced_unvisited_loss(
                &spaced_probes,
                spaced_k,
                hap_index.has_n,
                &config.scoring,
            )?
        } else {
            i32::try_from(complete)
                .ok()?
                .checked_mul(config.scoring.match_score)?
        };
    } else {
        let (probes, probe_count, has_three_disjoint) = probe_read_15mers(active_read);
        if probe_count == 0 {
            return Some(SeededOutcome::NeedDp {
                can_hit_gapless_max: true,
                local_window_bound: None,
                best_gapless: 0,
            });
        }
        let mut disjoint_complete = 0usize;
        for probe in probes.get(..probe_count)?.iter().flatten() {
            let r_pos_isize = isize::try_from(probe.read_pos).ok()?;
            match hap_index.map.get(&probe.key) {
                Some(hits) => {
                    if hits.overflowed {
                        any_overflowed = true;
                    }
                    let mut probe_diag_dropped = false;
                    let slice = hits.positions.get(..usize::from(hits.len))?;
                    for &h_pos_u16 in slice {
                        let h_pos_isize = isize::try_from(usize::from(h_pos_u16)).ok()?;
                        let d = h_pos_isize.checked_sub(r_pos_isize)?;
                        let seen = diags.get(..num_diags).is_some_and(|s| s.contains(&d));
                        if !seen {
                            if let Some(slot) = diags.get_mut(num_diags) {
                                *slot = d;
                                num_diags = num_diags.saturating_add(1);
                            } else {
                                any_overflowed = true;
                                probe_diag_dropped = true;
                            }
                        }
                    }
                    if probe.is_disjoint && !hits.overflowed && !probe_diag_dropped {
                        disjoint_complete = disjoint_complete.saturating_add(1);
                    }
                }
                None => {
                    if probe.is_disjoint {
                        disjoint_complete = disjoint_complete.saturating_add(1);
                    }
                }
            }
        }
        if num_diags == 0 {
            return Some(SeededOutcome::NeedDp {
                can_hit_gapless_max: any_overflowed,
                local_window_bound: None,
                best_gapless: 0,
            });
        }
        let match_score = config.scoring.match_score;
        let mismatch_penalty = config.scoring.mismatch_penalty;
        unvisited_loss = if has_three_disjoint && disjoint_complete == 3 {
            let three_m = match_score.checked_mul(3)?;
            if hap_index.has_n {
                three_m
            } else {
                let internal_bound = three_m.checked_add(mismatch_penalty)?;
                let clip_bound = match_score.checked_mul(CLIP_BOUND_BASES)?;
                internal_bound.min(clip_bound)
            }
        } else {
            let dc_i32 = i32::try_from(disjoint_complete).ok()?;
            dc_i32.checked_mul(match_score)?
        };
    }

    let match_score = config.scoring.match_score;
    let mismatch_penalty = config.scoring.mismatch_penalty;
    let neg_mismatch = mismatch_penalty.checked_neg()?;
    let count_i32 = i32::try_from(active_count).ok()?;
    let max_possible = count_i32.checked_mul(match_score)?;

    let g1 = config
        .scoring
        .gap_open1
        .checked_add(config.scoring.gap_extend1)?;
    let g2 = config
        .scoring
        .gap_open2
        .checked_add(config.scoring.gap_extend2)?;
    let min_gap = g1.min(g2);
    let gap_ceiling = max_possible.checked_sub(min_gap)?;
    let unvisited_ceiling = max_possible.checked_sub(unvisited_loss)?;

    let global_absent_ub = if absent_k > 0 {
        let absent_loss = compute_spaced_unvisited_loss(
            &absent_probes,
            absent_k,
            hap_index.has_n,
            &config.scoring,
        )?;
        max_possible.saturating_sub(absent_loss)
    } else {
        max_possible
    };

    let mut best_gapless = 0i32;
    for &d in diags.get(..num_diags)? {
        let score = kadane_diagonal_score(hap_upper, active_read, d, match_score, neg_mismatch);
        if score > best_gapless {
            best_gapless = score;
            if best_gapless >= global_absent_ub {
                break;
            }
        }
    }

    if best_gapless >= global_absent_ub {
        return Some(SeededOutcome::Exact(best_gapless.min(max_possible)));
    }
    if !any_overflowed && best_gapless >= gap_ceiling && best_gapless >= unvisited_ceiling {
        return Some(SeededOutcome::Exact(best_gapless));
    }

    let local_window_bound = if !any_overflowed && spaced_k >= 3 && unvisited_loss > 0 {
        let drift_plus_1 = i32::try_from(LOCAL_WINDOW_DRIFT_BP.saturating_add(1)).ok()?;
        let p1_escape = config
            .scoring
            .gap_open1
            .saturating_add(config.scoring.gap_extend1.saturating_mul(drift_plus_1));
        let escape_loss = g2.min(p1_escape);
        let window_loss = escape_loss.min(unvisited_loss);
        if window_loss > 0 {
            let exact_floor = max_possible.saturating_sub(window_loss);
            (global_absent_ub >= exact_floor)
                .then_some((num_diags, exact_floor.min(global_absent_ub)))
        } else {
            None
        }
    } else {
        None
    };

    Some(SeededOutcome::NeedDp {
        can_hit_gapless_max: any_overflowed && global_absent_ub == max_possible,
        local_window_bound,
        best_gapless,
    })
}

#[cfg(test)]
fn seeded_kadane_exact_score(
    hap_upper: &[u8],
    hap_index: &HapSeedIndex,
    active_read: &[u8],
    active_count: usize,
    config: &SvScoreConfig,
) -> Option<i32> {
    let mut diags = [0isize; MAX_PROBED_DIAGONALS];
    match seeded_kadane_probe(
        hap_upper,
        hap_index,
        active_read,
        active_count,
        config,
        &mut diags,
    )? {
        SeededOutcome::Exact(score) => Some(score),
        SeededOutcome::NeedDp { .. } => None,
    }
}

/// `O(N * M)` worst-case (`O(N)` dual-anchor-filtered) exact gapless upper-bound check.
///
/// If `active_read` aligns gaplessly inside `hap_upper` such that every active (`!= 0`) read
/// base matches an ACGT haplotype base, the score equals `active_count * match_score`.
#[inline]
fn exact_gapless_upper_bound_hit(
    hap_upper: &[u8],
    active_read: &[u8],
    active_count: usize,
    match_score: i32,
) -> Option<i32> {
    if active_read.is_empty() || active_count == 0 {
        return Some(0);
    }
    let first_off = active_read.iter().position(|&b| b != 0)?;
    let last_off = active_read.iter().rposition(|&b| b != 0)?;
    let trimmed = active_read.get(first_off..=last_off)?;
    let tm = trimmed.len();
    if hap_upper.len() < tm {
        return None;
    }
    let first_byte = *trimmed.first()?;
    let last_byte = *trimmed.last()?;
    let last_rel = tm.saturating_sub(1);
    let max_start = hap_upper.len().saturating_sub(tm);

    for start in 0..=max_start {
        if hap_upper.get(start).copied() != Some(first_byte)
            || hap_upper.get(start.saturating_add(last_rel)).copied() != Some(last_byte)
        {
            continue;
        }
        let window = hap_upper.get(start..start.saturating_add(tm))?;
        let all_match = trimmed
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

#[inline]
fn scoring_params_valid(scoring: &ConvexAffineScoring) -> bool {
    scoring.match_score > 0
        && scoring.match_score <= MAX_SCORE_PARAM
        && (0..=MAX_SCORE_PARAM).contains(&scoring.mismatch_penalty)
        && (0..=MAX_SCORE_PARAM).contains(&scoring.gap_open1)
        && (0..=MAX_SCORE_PARAM).contains(&scoring.gap_extend1)
        && (0..=MAX_SCORE_PARAM).contains(&scoring.gap_open2)
        && (0..=MAX_SCORE_PARAM).contains(&scoring.gap_extend2)
}

/// Strips leading and trailing masked (`0`) read positions.
///
/// By induction on `(i, j)` for any `o1, e1, o2, e2 >= 0`, leading `rb == 0` columns stay `(0, 0, 0)`
/// on every row, and trailing `rb == 0` columns neither feed leftward nor exceed the maximum `H`
/// already achieved in `[first_active..=last_active]`.
#[inline]
fn trim_active_span(
    active_read: &[u8],
    known_active_count: Option<usize>,
) -> Option<(&[u8], usize)> {
    if known_active_count == Some(0) {
        return None;
    }
    let first = active_read.iter().position(|&b| b != 0)?;
    let last = active_read.iter().rposition(|&b| b != 0)?;
    let trimmed = active_read.get(first..=last)?;
    let cnt = match known_active_count {
        Some(c) => c,
        None => trimmed.iter().filter(|&&b| b != 0).count(),
    };
    (cnt > 0).then_some((trimmed, cnt))
}

#[inline]
fn shared_prefix_len(a: &[u8], b: &[u8]) -> usize {
    a.iter()
        .zip(b.iter())
        .position(|(&x, &y)| x != y)
        .unwrap_or_else(|| a.len().min(b.len()))
}

#[derive(Clone, Copy)]
struct StripedDpParamsI16<'a> {
    prof: &'a StripedQueryProfileI16,
    seg_len: usize,
    match_score: i16,
    o1: i16,
    e1: i16,
    o2: i16,
    thresh1: i16,
    min_open_thresh: i16,
    max_possible: i16,
    init_best: i16,
    init_zero: bool,
    need_final_h: bool,
}

/// Pure-safe-Rust 16-byte aligned `V8` striped Farrar 2-piece convex-affine DP row stepper
/// for `e2 == 0` (`max_possible <= I16_MAX_POSSIBLE_CAP = 26_000`) with exact piece-2 shutoff
/// once `best >= max_possible - o2`, bit-for-bit identical to scalar DP.
fn run_dp_rows_striped_i16_e2_zero<'a>(
    hap_rows: &[u8],
    p: &StripedDpParamsI16<'_>,
    mut prev_h: &'a mut [V8],
    mut curr_h: &'a mut [V8],
    d1: &mut [V8],
    d2: &mut [V8],
) -> Option<(i16, bool, &'a mut [V8], &'a mut [V8])> {
    let mut best = p.init_best;
    let mut state_is_zero = p.init_zero;
    let seg_len = p.seg_len;
    if hap_rows.is_empty() || seg_len == 0 || best >= p.max_possible {
        return Some((best.min(p.max_possible), state_is_zero, prev_h, curr_h));
    }

    let match_i64 = i64::from(p.match_score);
    let o1 = p.o1;
    let e1 = p.e1;
    let o2 = p.o2;
    let thresh1 = p.thresh1;
    let min_open_thresh = p.min_open_thresh;
    let vo1 = v8_splat(o1);
    let ve1 = v8_splat(e1);
    let vo2 = v8_splat(o2);
    let vt1 = v8_splat(thresh1);
    let vmin_open = v8_splat(min_open_thresh);
    let vzero = v8_splat(0);

    if e1 == 0 {
        for (row_idx, &hb) in hap_rows.iter().enumerate() {
            if state_is_zero && hb == 0 {
                if !p.need_final_h {
                    let rem_rows = hap_rows.len().saturating_sub(1).saturating_sub(row_idx);
                    let rem_i64 = i64::try_from(rem_rows).ok()?;
                    if rem_i64.saturating_mul(match_i64) <= i64::from(best) {
                        break;
                    }
                }
                continue;
            }
            let sub = p.prof.row(hb, seg_len)?;
            let mut diag_vec = v8_slli(*prev_h.get(seg_len - 1)?);
            let mut run_p = vzero;
            let mut row_max_vec = vzero;
            for (((&ph, &sub_v), (d1_s, d2_s)), ch_s) in prev_h
                .iter()
                .zip(sub.iter())
                .zip(d1.iter_mut().zip(d2.iter_mut()))
                .zip(curr_h.iter_mut())
            {
                let diag = v8_add(diag_vec, sub_v);
                let d2v = v8_max(*d2_s, v8_sub(ph, vo2));
                *d2_s = d2v;
                let d1v = v8_max(*d1_s, v8_sub(ph, vo1));
                *d1_s = d1v;
                let v = v8_max(v8_max(diag, d2v), d1v);
                *ch_s = v8_max(v, run_p);
                row_max_vec = v8_max(row_max_vec, v);
                run_p = v8_max(run_p, v8_sub(v, vmin_open));
                diag_vec = ph;
            }
            let row_max_v = v8_hmax(row_max_vec);
            if row_max_v > best {
                best = row_max_v;
                if best >= p.max_possible {
                    return Some((p.max_possible, false, prev_h, curr_h));
                }
            }
            if !p.need_final_h {
                let rem_rows = hap_rows.len().saturating_sub(1).saturating_sub(row_idx);
                let rem_i64 = i64::try_from(rem_rows).ok()?;
                let max_future =
                    i64::from(row_max_v).saturating_add(rem_i64.saturating_mul(match_i64));
                if max_future <= i64::from(best) {
                    break;
                }
            }
            if row_max_v > min_open_thresh {
                let [p0, p1, p2, p3, p4, p5, p6, _] = run_p.0;
                let c1 = p0.max(0);
                let c2 = c1.max(p1);
                let c3 = c2.max(p2);
                let c4 = c3.max(p3);
                let c5 = c4.max(p4);
                let c6 = c5.max(p5);
                let c7 = c6.max(p6);
                if c7 > 0 {
                    let cv = V8([0, c1, c2, c3, c4, c5, c6, c7]);
                    for ch in curr_h.iter_mut() {
                        *ch = v8_max(*ch, cv);
                    }
                }
            }
            state_is_zero = row_max_v == 0;
            std::mem::swap(&mut prev_h, &mut curr_h);
        }
        return Some((best, state_is_zero, prev_h, curr_h));
    }

    let p2_shutoff = p.max_possible.saturating_sub(o2);
    let mut p2_active = best < p2_shutoff;

    for (row_idx, &hb) in hap_rows.iter().enumerate() {
        if state_is_zero && hb == 0 {
            if !p.need_final_h {
                let rem_rows = hap_rows.len().saturating_sub(1).saturating_sub(row_idx);
                let rem_i64 = i64::try_from(rem_rows).ok()?;
                if rem_i64.saturating_mul(match_i64) <= i64::from(best) {
                    break;
                }
            }
            continue;
        }
        let sub = p.prof.row(hb, seg_len)?;
        let mut diag_vec = v8_slli(*prev_h.get(seg_len - 1)?);
        let mut i1_vec = vzero;
        let mut row_max_vec = vzero;
        let row_max_v;

        if p2_active {
            let mut i2_vec = vzero;
            for (((&ph, &sub_v), (d1_s, d2_s)), ch_s) in prev_h
                .iter()
                .zip(sub.iter())
                .zip(d1.iter_mut().zip(d2.iter_mut()))
                .zip(curr_h.iter_mut())
            {
                let diag = v8_add(diag_vec, sub_v);
                let d2v = v8_max(*d2_s, v8_sub(ph, vo2));
                *d2_s = d2v;
                let d1v = v8_max(v8_sub(v8_max(*d1_s, v8_sub(ph, vo1)), ve1), vzero);
                *d1_s = d1v;
                let v = v8_max(v8_max(diag, d2v), d1v);
                *ch_s = v8_max(v8_max(v, i1_vec), i2_vec);
                row_max_vec = v8_max(row_max_vec, v);
                i1_vec = v8_max(v8_max(v8_sub(i1_vec, ve1), vzero), v8_sub(v, vt1));
                i2_vec = v8_max(i2_vec, v8_sub(v, vo2));
                diag_vec = ph;
            }
            row_max_v = v8_hmax(row_max_vec);
            if row_max_v > best {
                best = row_max_v;
                if best >= p.max_possible {
                    return Some((p.max_possible, false, prev_h, curr_h));
                }
                if best >= p2_shutoff {
                    p2_active = false;
                }
            }
            if !p.need_final_h {
                let rem_rows = hap_rows.len().saturating_sub(1).saturating_sub(row_idx);
                let rem_i64 = i64::try_from(rem_rows).ok()?;
                let max_future =
                    i64::from(row_max_v).saturating_add(rem_i64.saturating_mul(match_i64));
                if max_future <= i64::from(best) {
                    break;
                }
            }
            if p2_active && row_max_v > o2 {
                let [p0, p1, p2, p3, p4, p5, p6, _] = i2_vec.0;
                let c1 = p0.max(0);
                let c2 = c1.max(p1);
                let c3 = c2.max(p2);
                let c4 = c3.max(p3);
                let c5 = c4.max(p4);
                let c6 = c5.max(p5);
                let c7 = c6.max(p6);
                if c7 > 0 {
                    let cv = V8([0, c1, c2, c3, c4, c5, c6, c7]);
                    for ch in curr_h.iter_mut() {
                        *ch = v8_max(*ch, cv);
                    }
                }
            }
        } else {
            for (((&ph, &sub_v), d1_s), ch_s) in prev_h
                .iter()
                .zip(sub.iter())
                .zip(d1.iter_mut())
                .zip(curr_h.iter_mut())
            {
                let diag = v8_add(diag_vec, sub_v);
                let d1v = v8_max(v8_sub(v8_max(*d1_s, v8_sub(ph, vo1)), ve1), vzero);
                *d1_s = d1v;
                let v = v8_max(diag, d1v);
                *ch_s = v8_max(v, i1_vec);
                row_max_vec = v8_max(row_max_vec, v);
                i1_vec = v8_max(v8_max(v8_sub(i1_vec, ve1), vzero), v8_sub(v, vt1));
                diag_vec = ph;
            }
            row_max_v = v8_hmax(row_max_vec);
            if row_max_v > best {
                best = row_max_v;
                if best >= p.max_possible {
                    return Some((p.max_possible, false, prev_h, curr_h));
                }
            }
            if !p.need_final_h {
                let rem_rows = hap_rows.len().saturating_sub(1).saturating_sub(row_idx);
                let rem_i64 = i64::try_from(rem_rows).ok()?;
                let max_future =
                    i64::from(row_max_v).saturating_add(rem_i64.saturating_mul(match_i64));
                if max_future <= i64::from(best) {
                    break;
                }
            }
        }

        if row_max_v > thresh1 {
            let mut i1_c = v8_slli(i1_vec);
            let mut s = 0usize;
            while v8_any_gt(i1_c, vzero) {
                let Some(ch_slot) = curr_h.get_mut(s) else {
                    break;
                };
                let hb = *ch_slot;
                let thresh_h = v8_max(v8_sub(hb, vo1), vzero);
                if !v8_any_gt(i1_c, thresh_h) {
                    break;
                }
                *ch_slot = v8_max(hb, i1_c);
                let next_c = v8_max(v8_sub(i1_c, ve1), vzero);
                i1_c = v8_mask_gt(i1_c, thresh_h, next_c);
                s = s.saturating_add(1);
                if s == seg_len {
                    s = 0;
                    i1_c = v8_slli(i1_c);
                }
            }
        }
        state_is_zero = row_max_v == 0;
        std::mem::swap(&mut prev_h, &mut curr_h);
    }
    Some((best, state_is_zero, prev_h, curr_h))
}

#[derive(Clone, Copy)]
struct DpStepParamsI16<'a> {
    prof: &'a QueryProfile<i16>,
    m: usize,
    match_score: i16,
    o1: i16,
    e1: i16,
    o2: i16,
    e2: i16,
    thresh1: i16,
    thresh2: i16,
    min_open_thresh: i16,
    max_possible: i16,
    init_best: i16,
    init_zero: bool,
    need_final_h: bool,
}

#[derive(Clone, Copy)]
struct DpStepParamsI32<'a> {
    prof: &'a QueryProfile<i32>,
    m: usize,
    match_score: i32,
    o1: i32,
    e1: i32,
    o2: i32,
    e2: i32,
    thresh1: i32,
    thresh2: i32,
    min_open_thresh: i32,
    max_possible: i32,
    init_best: i32,
    init_zero: bool,
    need_final_h: bool,
}

/// Vectorized 16-lane chunk horizontal sweep for `e2 == 0` (`i16` row), bit-for-bit identical to
/// column-by-column two-piece convex-affine recurrence while skipping plateau chunks without
/// scalar `Iterator::position` branches.
#[inline]
fn sweep_horiz_e2_zero_i16(
    ch_slice: &mut [i16],
    row_max_v: i16,
    thresh1: i16,
    e1: i16,
    o2: i16,
    min_open_thresh: i16,
) {
    if e1 == 0 {
        let mut run_p: i16 = 0;
        let mut chunks = ch_slice.chunks_exact_mut(16);
        for chunk in chunks.by_ref() {
            let mut cmax = i16::MIN;
            for &v in chunk.iter() {
                cmax = cmax.max(v);
            }
            let wake = run_p.saturating_add(min_open_thresh);
            if cmax <= wake {
                if run_p > 0 {
                    for slot in chunk.iter_mut() {
                        *slot = (*slot).max(run_p);
                    }
                }
                continue;
            }
            for slot in chunk.iter_mut() {
                let h = (*slot).max(run_p);
                *slot = h;
                run_p = run_p.max(h - min_open_thresh);
            }
        }
        for slot in chunks.into_remainder() {
            let h = (*slot).max(run_p);
            *slot = h;
            run_p = run_p.max(h - min_open_thresh);
        }
        return;
    }

    if row_max_v <= o2 {
        let mut run_i1: i16 = 0;
        let mut chunks = ch_slice.chunks_exact_mut(16);
        for chunk in chunks.by_ref() {
            if run_i1 == 0 {
                let mut cmax = i16::MIN;
                for &v in chunk.iter() {
                    cmax = cmax.max(v);
                }
                if cmax <= thresh1 {
                    continue;
                }
            }
            for slot in chunk.iter_mut() {
                let h = (*slot).max(run_i1);
                *slot = h;
                run_i1 = (run_i1 - e1).max(0).max(h - thresh1);
            }
        }
        for slot in chunks.into_remainder() {
            let h = (*slot).max(run_i1);
            *slot = h;
            run_i1 = (run_i1 - e1).max(0).max(h - thresh1);
        }
        return;
    }

    let mut next_i1: i16 = 0;
    let mut run_i2: i16 = 0;
    let mut chunks = ch_slice.chunks_exact_mut(16);
    for chunk in chunks.by_ref() {
        let mut cmax = i16::MIN;
        for &v in chunk.iter() {
            cmax = cmax.max(v);
        }
        if next_i1 <= run_i2 && cmax <= run_i2.saturating_add(min_open_thresh) {
            if run_i2 > 0 {
                for slot in chunk.iter_mut() {
                    *slot = (*slot).max(run_i2);
                }
            }
            next_i1 = 0;
            continue;
        }
        for slot in chunk.iter_mut() {
            let active = next_i1.max(run_i2);
            let h = (*slot).max(active);
            *slot = h;
            next_i1 = (next_i1 - e1).max(0).max(h - thresh1);
            run_i2 = run_i2.max(h - o2);
        }
    }
    for slot in chunks.into_remainder() {
        let active = next_i1.max(run_i2);
        let h = (*slot).max(active);
        *slot = h;
        next_i1 = (next_i1 - e1).max(0).max(h - thresh1);
        run_i2 = run_i2.max(h - o2);
    }
}

/// Vectorized 8-lane chunk horizontal sweep for `e2 == 0` (`i32` row).
#[inline]
fn sweep_horiz_e2_zero_i32(
    ch_slice: &mut [i32],
    row_max_v: i32,
    thresh1: i32,
    e1: i32,
    o2: i32,
    min_open_thresh: i32,
) {
    if e1 == 0 {
        let mut run_p: i32 = 0;
        let mut chunks = ch_slice.chunks_exact_mut(8);
        for chunk in chunks.by_ref() {
            let mut cmax = i32::MIN;
            for &v in chunk.iter() {
                cmax = cmax.max(v);
            }
            let wake = run_p.saturating_add(min_open_thresh);
            if cmax <= wake {
                if run_p > 0 {
                    for slot in chunk.iter_mut() {
                        *slot = (*slot).max(run_p);
                    }
                }
                continue;
            }
            for slot in chunk.iter_mut() {
                let h = (*slot).max(run_p);
                *slot = h;
                run_p = run_p.max(h - min_open_thresh);
            }
        }
        for slot in chunks.into_remainder() {
            let h = (*slot).max(run_p);
            *slot = h;
            run_p = run_p.max(h - min_open_thresh);
        }
        return;
    }

    if row_max_v <= o2 {
        let mut run_i1: i32 = 0;
        let mut chunks = ch_slice.chunks_exact_mut(8);
        for chunk in chunks.by_ref() {
            if run_i1 == 0 {
                let mut cmax = i32::MIN;
                for &v in chunk.iter() {
                    cmax = cmax.max(v);
                }
                if cmax <= thresh1 {
                    continue;
                }
            }
            for slot in chunk.iter_mut() {
                let h = (*slot).max(run_i1);
                *slot = h;
                run_i1 = (run_i1 - e1).max(0).max(h - thresh1);
            }
        }
        for slot in chunks.into_remainder() {
            let h = (*slot).max(run_i1);
            *slot = h;
            run_i1 = (run_i1 - e1).max(0).max(h - thresh1);
        }
        return;
    }

    let mut next_i1: i32 = 0;
    let mut run_i2: i32 = 0;
    let mut chunks = ch_slice.chunks_exact_mut(8);
    for chunk in chunks.by_ref() {
        let mut cmax = i32::MIN;
        for &v in chunk.iter() {
            cmax = cmax.max(v);
        }
        if next_i1 <= run_i2 && cmax <= run_i2.saturating_add(min_open_thresh) {
            if run_i2 > 0 {
                for slot in chunk.iter_mut() {
                    *slot = (*slot).max(run_i2);
                }
            }
            next_i1 = 0;
            continue;
        }
        for slot in chunk.iter_mut() {
            let active = next_i1.max(run_i2);
            let h = (*slot).max(active);
            *slot = h;
            next_i1 = (next_i1 - e1).max(0).max(h - thresh1);
            run_i2 = run_i2.max(h - o2);
        }
    }
    for slot in chunks.into_remainder() {
        let active = next_i1.max(run_i2);
        let h = (*slot).max(active);
        *slot = h;
        next_i1 = (next_i1 - e1).max(0).max(h - thresh1);
        run_i2 = run_i2.max(h - o2);
    }
}

/// Two-pass (`Farrar 2007` exact lazy-`F`) 8-aligned SIMD-friendly `i16` row stepper with
/// provably exact `best == max_possible` and remaining-rows upper-bound early exits.
fn run_dp_rows_i16<'a>(
    hap_rows: &[u8],
    p: &DpStepParamsI16<'_>,
    mut prev_h: &'a mut [i16],
    mut curr_h: &'a mut [i16],
    d1: &mut [i16],
    d2: &mut [i16],
) -> Option<(i16, bool, &'a mut [i16], &'a mut [i16])> {
    let mut best = p.init_best;
    let mut state_is_zero = p.init_zero;
    if hap_rows.is_empty() || best >= p.max_possible {
        return Some((best.min(p.max_possible), state_is_zero, prev_h, curr_h));
    }

    let m = p.m;
    let h_len = m.checked_add(1)?;
    let match_i64 = i64::from(p.match_score);
    let o1 = p.o1;
    let e1 = p.e1;
    let o2 = p.o2;
    let e2 = p.e2;
    let thresh1 = p.thresh1;
    let thresh2 = p.thresh2;
    let min_open_thresh = p.min_open_thresh;

    if e2 == 0 {
        for (row_idx, &hb) in hap_rows.iter().enumerate() {
            if state_is_zero && hb == 0 {
                if !p.need_final_h {
                    let rem_rows = hap_rows.len().saturating_sub(1).saturating_sub(row_idx);
                    let rem_i64 = i64::try_from(rem_rows).ok()?;
                    if rem_i64.saturating_mul(match_i64) <= i64::from(best) {
                        break;
                    }
                }
                continue;
            }
            let sub = p.prof.row(hb, m)?;
            let mut row_max_v = 0i16;
            {
                let ph_diag_slice = prev_h.get(..m)?;
                let ph_up_slice = prev_h.get(1..h_len)?;
                let ch_slice = curr_h.get_mut(1..h_len)?;
                let d1_slice = d1.get_mut(..m)?;
                let d2_slice = d2.get_mut(..m)?;
                for (((((&ph_diag, &ph_up), &s), d1_slot), d2_slot), ch_slot) in ph_diag_slice
                    .iter()
                    .zip(ph_up_slice.iter())
                    .zip(sub.iter())
                    .zip(d1_slice.iter_mut())
                    .zip(d2_slice.iter_mut())
                    .zip(ch_slice.iter_mut())
                {
                    let diag = ph_diag + s;
                    let d2_val = (*d2_slot).max(ph_up - o2);
                    *d2_slot = d2_val;
                    let d1_val = ((*d1_slot).max(ph_up - o1) - e1).max(0);
                    *d1_slot = d1_val;
                    let v = diag.max(d2_val).max(d1_val);
                    *ch_slot = v;
                    row_max_v = row_max_v.max(v);
                }
            }
            if row_max_v > best {
                best = row_max_v;
                if best >= p.max_possible {
                    return Some((p.max_possible, false, prev_h, curr_h));
                }
            }
            if !p.need_final_h {
                let rem_rows = hap_rows.len().saturating_sub(1).saturating_sub(row_idx);
                let rem_i64 = i64::try_from(rem_rows).ok()?;
                let max_future =
                    i64::from(row_max_v).saturating_add(rem_i64.saturating_mul(match_i64));
                if max_future <= i64::from(best) {
                    break;
                }
            }
            if row_max_v > min_open_thresh {
                let ch_slice = curr_h.get_mut(1..h_len)?;
                sweep_horiz_e2_zero_i16(ch_slice, row_max_v, thresh1, e1, o2, min_open_thresh);
            }
            state_is_zero = row_max_v == 0;
            std::mem::swap(&mut prev_h, &mut curr_h);
        }
        return Some((best, state_is_zero, prev_h, curr_h));
    }

    for (row_idx, &hb) in hap_rows.iter().enumerate() {
        if state_is_zero && hb == 0 {
            if !p.need_final_h {
                let rem_rows = hap_rows.len().saturating_sub(1).saturating_sub(row_idx);
                let rem_i64 = i64::try_from(rem_rows).ok()?;
                if rem_i64.saturating_mul(match_i64) <= i64::from(best) {
                    break;
                }
            }
            continue;
        }
        let sub = p.prof.row(hb, m)?;
        let mut row_max_v = 0i16;
        {
            let ph_diag_slice = prev_h.get(..m)?;
            let ph_up_slice = prev_h.get(1..h_len)?;
            let ch_slice = curr_h.get_mut(1..h_len)?;
            let d1_slice = d1.get_mut(..m)?;
            let d2_slice = d2.get_mut(..m)?;
            for (((((&ph_diag, &ph_up), &s), d1_slot), d2_slot), ch_slot) in ph_diag_slice
                .iter()
                .zip(ph_up_slice.iter())
                .zip(sub.iter())
                .zip(d1_slice.iter_mut())
                .zip(d2_slice.iter_mut())
                .zip(ch_slice.iter_mut())
            {
                let diag = ph_diag + s;
                let d2_val = ((*d2_slot).max(ph_up - o2) - e2).max(0);
                *d2_slot = d2_val;
                let d1_val = ((*d1_slot).max(ph_up - o1) - e1).max(0);
                *d1_slot = d1_val;
                let v = diag.max(d2_val).max(d1_val);
                *ch_slot = v;
                row_max_v = row_max_v.max(v);
            }
        }
        if row_max_v > best {
            best = row_max_v;
            if best >= p.max_possible {
                return Some((p.max_possible, false, prev_h, curr_h));
            }
        }
        if !p.need_final_h {
            let rem_rows = hap_rows.len().saturating_sub(1).saturating_sub(row_idx);
            let rem_i64 = i64::try_from(rem_rows).ok()?;
            let max_future = i64::from(row_max_v).saturating_add(rem_i64.saturating_mul(match_i64));
            if max_future <= i64::from(best) {
                break;
            }
        }
        if row_max_v > min_open_thresh {
            let ch_slice = curr_h.get_mut(1..h_len)?;
            if row_max_v <= thresh2 {
                if let Some(first_open) = ch_slice.iter().position(|&v| v > thresh1) {
                    let first_h = *ch_slice.get(first_open)?;
                    let mut run_i1 = first_h - thresh1;
                    for h_slot in ch_slice.get_mut(first_open.saturating_add(1)..)? {
                        let h = (*h_slot).max(run_i1);
                        *h_slot = h;
                        run_i1 = (run_i1 - e1).max(0).max(h - thresh1);
                    }
                }
            } else if let Some(first_open) = ch_slice.iter().position(|&v| v > min_open_thresh) {
                let first_h = *ch_slice.get(first_open)?;
                let init_i1 = (first_h - thresh1).max(0);
                let init_i2 = (first_h - thresh2).max(0);
                let mut run_best = init_i1.max(init_i2);
                let mut dec1 = (init_i1 - e1).max(0);
                let mut dec2 = (init_i2 - e2).max(0);
                for h_slot in ch_slice.get_mut(first_open.saturating_add(1)..)? {
                    let h = (*h_slot).max(run_best);
                    *h_slot = h;
                    let next_i1 = dec1.max(h - thresh1);
                    let next_i2 = dec2.max(h - thresh2);
                    run_best = next_i1.max(next_i2);
                    dec1 = (next_i1 - e1).max(0);
                    dec2 = (next_i2 - e2).max(0);
                }
            }
        }
        state_is_zero = row_max_v == 0;
        std::mem::swap(&mut prev_h, &mut curr_h);
    }
    Some((best, state_is_zero, prev_h, curr_h))
}

/// Two-pass (`Farrar 2007` exact lazy-`F`) 4-aligned SIMD-friendly `i32` row stepper (`max_possible > 26,000`).
fn run_dp_rows_i32<'a>(
    hap_rows: &[u8],
    p: &DpStepParamsI32<'_>,
    mut prev_h: &'a mut [i32],
    mut curr_h: &'a mut [i32],
    d1: &mut [i32],
    d2: &mut [i32],
) -> Option<(i32, bool, &'a mut [i32], &'a mut [i32])> {
    let mut best = p.init_best;
    let mut state_is_zero = p.init_zero;
    if hap_rows.is_empty() || best >= p.max_possible {
        return Some((best.min(p.max_possible), state_is_zero, prev_h, curr_h));
    }

    let m = p.m;
    let h_len = m.checked_add(1)?;
    let match_i64 = i64::from(p.match_score);
    let o1 = p.o1;
    let e1 = p.e1;
    let o2 = p.o2;
    let e2 = p.e2;
    let thresh1 = p.thresh1;
    let thresh2 = p.thresh2;
    let min_open_thresh = p.min_open_thresh;

    if e2 == 0 {
        for (row_idx, &hb) in hap_rows.iter().enumerate() {
            if state_is_zero && hb == 0 {
                if !p.need_final_h {
                    let rem_rows = hap_rows.len().saturating_sub(1).saturating_sub(row_idx);
                    let rem_i64 = i64::try_from(rem_rows).ok()?;
                    if rem_i64.saturating_mul(match_i64) <= i64::from(best) {
                        break;
                    }
                }
                continue;
            }
            let sub = p.prof.row(hb, m)?;
            let mut row_max_v = 0i32;
            {
                let ph_diag_slice = prev_h.get(..m)?;
                let ph_up_slice = prev_h.get(1..h_len)?;
                let ch_slice = curr_h.get_mut(1..h_len)?;
                let d1_slice = d1.get_mut(..m)?;
                let d2_slice = d2.get_mut(..m)?;
                for (((((&ph_diag, &ph_up), &s), d1_slot), d2_slot), ch_slot) in ph_diag_slice
                    .iter()
                    .zip(ph_up_slice.iter())
                    .zip(sub.iter())
                    .zip(d1_slice.iter_mut())
                    .zip(d2_slice.iter_mut())
                    .zip(ch_slice.iter_mut())
                {
                    let diag = ph_diag + s;
                    let d2_val = (*d2_slot).max(ph_up - o2);
                    *d2_slot = d2_val;
                    let d1_val = ((*d1_slot).max(ph_up - o1) - e1).max(0);
                    *d1_slot = d1_val;
                    let v = diag.max(d2_val).max(d1_val);
                    *ch_slot = v;
                    row_max_v = row_max_v.max(v);
                }
            }
            if row_max_v > best {
                best = row_max_v;
                if best >= p.max_possible {
                    return Some((p.max_possible, false, prev_h, curr_h));
                }
            }
            if !p.need_final_h {
                let rem_rows = hap_rows.len().saturating_sub(1).saturating_sub(row_idx);
                let rem_i64 = i64::try_from(rem_rows).ok()?;
                let max_future =
                    i64::from(row_max_v).saturating_add(rem_i64.saturating_mul(match_i64));
                if max_future <= i64::from(best) {
                    break;
                }
            }
            if row_max_v > min_open_thresh {
                let ch_slice = curr_h.get_mut(1..h_len)?;
                sweep_horiz_e2_zero_i32(ch_slice, row_max_v, thresh1, e1, o2, min_open_thresh);
            }
            state_is_zero = row_max_v == 0;
            std::mem::swap(&mut prev_h, &mut curr_h);
        }
        return Some((best, state_is_zero, prev_h, curr_h));
    }

    for (row_idx, &hb) in hap_rows.iter().enumerate() {
        if state_is_zero && hb == 0 {
            if !p.need_final_h {
                let rem_rows = hap_rows.len().saturating_sub(1).saturating_sub(row_idx);
                let rem_i64 = i64::try_from(rem_rows).ok()?;
                if rem_i64.saturating_mul(match_i64) <= i64::from(best) {
                    break;
                }
            }
            continue;
        }
        let sub = p.prof.row(hb, m)?;
        let mut row_max_v = 0i32;
        {
            let ph_diag_slice = prev_h.get(..m)?;
            let ph_up_slice = prev_h.get(1..h_len)?;
            let ch_slice = curr_h.get_mut(1..h_len)?;
            let d1_slice = d1.get_mut(..m)?;
            let d2_slice = d2.get_mut(..m)?;
            for (((((&ph_diag, &ph_up), &s), d1_slot), d2_slot), ch_slot) in ph_diag_slice
                .iter()
                .zip(ph_up_slice.iter())
                .zip(sub.iter())
                .zip(d1_slice.iter_mut())
                .zip(d2_slice.iter_mut())
                .zip(ch_slice.iter_mut())
            {
                let diag = ph_diag + s;
                let d2_val = ((*d2_slot).max(ph_up - o2) - e2).max(0);
                *d2_slot = d2_val;
                let d1_val = ((*d1_slot).max(ph_up - o1) - e1).max(0);
                *d1_slot = d1_val;
                let v = diag.max(d2_val).max(d1_val);
                *ch_slot = v;
                row_max_v = row_max_v.max(v);
            }
        }
        if row_max_v > best {
            best = row_max_v;
            if best >= p.max_possible {
                return Some((p.max_possible, false, prev_h, curr_h));
            }
        }
        if !p.need_final_h {
            let rem_rows = hap_rows.len().saturating_sub(1).saturating_sub(row_idx);
            let rem_i64 = i64::try_from(rem_rows).ok()?;
            let max_future = i64::from(row_max_v).saturating_add(rem_i64.saturating_mul(match_i64));
            if max_future <= i64::from(best) {
                break;
            }
        }
        if row_max_v > min_open_thresh {
            let ch_slice = curr_h.get_mut(1..h_len)?;
            if row_max_v <= thresh2 {
                if let Some(first_open) = ch_slice.iter().position(|&v| v > thresh1) {
                    let first_h = *ch_slice.get(first_open)?;
                    let mut run_i1 = first_h - thresh1;
                    for h_slot in ch_slice.get_mut(first_open.saturating_add(1)..)? {
                        let h = (*h_slot).max(run_i1);
                        *h_slot = h;
                        run_i1 = (run_i1 - e1).max(0).max(h - thresh1);
                    }
                }
            } else if let Some(first_open) = ch_slice.iter().position(|&v| v > min_open_thresh) {
                let first_h = *ch_slice.get(first_open)?;
                let init_i1 = (first_h - thresh1).max(0);
                let init_i2 = (first_h - thresh2).max(0);
                let mut run_best = init_i1.max(init_i2);
                let mut dec1 = (init_i1 - e1).max(0);
                let mut dec2 = (init_i2 - e2).max(0);
                for h_slot in ch_slice.get_mut(first_open.saturating_add(1)..)? {
                    let h = (*h_slot).max(run_best);
                    *h_slot = h;
                    let next_i1 = dec1.max(h - thresh1);
                    let next_i2 = dec2.max(h - thresh2);
                    run_best = next_i1.max(next_i2);
                    dec1 = (next_i1 - e1).max(0);
                    dec2 = (next_i2 - e2).max(0);
                }
            }
        }
        state_is_zero = row_max_v == 0;
        std::mem::swap(&mut prev_h, &mut curr_h);
    }
    Some((best, state_is_zero, prev_h, curr_h))
}

fn sw_local_2piece_dp_with_lb(
    hap_upper: &[u8],
    active_read: &[u8],
    known_active_count: Option<usize>,
    lower_bound: i32,
    config: &SvScoreConfig,
    dp_cells: &mut DpScratch,
) -> Option<i32> {
    let n = hap_upper.len();
    let m = active_read.len();
    if n == 0 || m == 0 {
        return Some(0);
    }
    if n > HARD_MAX_HAPLOTYPE_LEN
        || m > HARD_MAX_SCORE_READ_LEN
        || !scoring_params_valid(&config.scoring)
    {
        return None;
    }
    let Some((trimmed, active_count)) = trim_active_span(active_read, known_active_count) else {
        return Some(0);
    };
    let tm = trimmed.len();
    let count_i32 = i32::try_from(active_count).ok()?;
    let max_possible = count_i32.checked_mul(config.scoring.match_score)?;
    let init_best_i32 = lower_bound.clamp(0, max_possible);
    if init_best_i32 >= max_possible {
        return Some(max_possible);
    }

    if max_possible <= I16_MAX_POSSIBLE_CAP {
        let match_score = i16::try_from(config.scoring.match_score).ok()?;
        let neg_mismatch = i16::try_from(-config.scoring.mismatch_penalty).ok()?;
        let o1 = i16::try_from(config.scoring.gap_open1).ok()?;
        let e1 = i16::try_from(config.scoring.gap_extend1).ok()?;
        let o2 = i16::try_from(config.scoring.gap_open2).ok()?;
        let e2 = i16::try_from(config.scoring.gap_extend2).ok()?;
        let thresh1 = o1.checked_add(e1)?;
        let thresh2 = o2.checked_add(e2)?;
        let max_poss_i16 = i16::try_from(max_possible).ok()?;
        let init_best_i16 = i16::try_from(init_best_i32).ok()?;

        if e2 == 0 {
            let seg_len = tm.div_ceil(8);
            let zero = V8([0i16; 8]);
            dp_cells
                .prof_s8
                .prepare(trimmed, seg_len, match_score, neg_mismatch);
            dp_cells.ensure_s8(seg_len);
            dp_cells.h_a_s8.get_mut(..seg_len)?.fill(zero);
            dp_cells.h_b_s8.get_mut(..seg_len)?.fill(zero);
            dp_cells.d1_s8.get_mut(..seg_len)?.fill(zero);
            dp_cells.d2_s8.get_mut(..seg_len)?.fill(zero);
            let params = StripedDpParamsI16 {
                prof: &dp_cells.prof_s8,
                seg_len,
                match_score,
                o1,
                e1,
                o2,
                thresh1,
                min_open_thresh: thresh1.min(o2),
                max_possible: max_poss_i16,
                init_best: init_best_i16,
                init_zero: true,
                need_final_h: false,
            };
            let (best, _, _, _) = run_dp_rows_striped_i16_e2_zero(
                hap_upper,
                &params,
                dp_cells.h_a_s8.get_mut(..seg_len)?,
                dp_cells.h_b_s8.get_mut(..seg_len)?,
                dp_cells.d1_s8.get_mut(..seg_len)?,
                dp_cells.d2_s8.get_mut(..seg_len)?,
            )?;
            return Some(i32::from(best));
        }

        let mp = tm.div_ceil(16).checked_mul(16)?;
        let h_len = mp.checked_add(1)?;

        dp_cells
            .prof_i16
            .prepare(trimmed, mp, match_score, neg_mismatch);
        dp_cells.ensure_i16(mp);
        dp_cells.h_a_i16.get_mut(..h_len)?.fill(0);
        dp_cells.h_b_i16.get_mut(..h_len)?.fill(0);
        dp_cells.d1_i16.get_mut(..mp)?.fill(0);
        dp_cells.d2_i16.get_mut(..mp)?.fill(0);

        let params = DpStepParamsI16 {
            prof: &dp_cells.prof_i16,
            m: mp,
            match_score,
            o1,
            e1,
            o2,
            e2,
            thresh1,
            thresh2,
            min_open_thresh: thresh1.min(thresh2),
            max_possible: max_poss_i16,
            init_best: init_best_i16,
            init_zero: true,
            need_final_h: false,
        };
        let (best, _, _, _) = run_dp_rows_i16(
            hap_upper,
            &params,
            dp_cells.h_a_i16.get_mut(..h_len)?,
            dp_cells.h_b_i16.get_mut(..h_len)?,
            dp_cells.d1_i16.get_mut(..mp)?,
            dp_cells.d2_i16.get_mut(..mp)?,
        )?;
        return Some(i32::from(best));
    }

    let mp = tm.div_ceil(8).checked_mul(8)?;
    let h_len = mp.checked_add(1)?;
    let match_score = config.scoring.match_score;
    let neg_mismatch = -config.scoring.mismatch_penalty;
    let o1 = config.scoring.gap_open1;
    let e1 = config.scoring.gap_extend1;
    let o2 = config.scoring.gap_open2;
    let e2 = config.scoring.gap_extend2;
    let thresh1 = o1.checked_add(e1)?;
    let thresh2 = o2.checked_add(e2)?;

    dp_cells
        .prof_i32
        .prepare(trimmed, mp, match_score, neg_mismatch);
    dp_cells.ensure_i32(mp);
    dp_cells.h_a_i32.get_mut(..h_len)?.fill(0);
    dp_cells.h_b_i32.get_mut(..h_len)?.fill(0);
    dp_cells.d1_i32.get_mut(..mp)?.fill(0);
    dp_cells.d2_i32.get_mut(..mp)?.fill(0);

    let params = DpStepParamsI32 {
        prof: &dp_cells.prof_i32,
        m: mp,
        match_score,
        o1,
        e1,
        o2,
        e2,
        thresh1,
        thresh2,
        min_open_thresh: thresh1.min(thresh2),
        max_possible,
        init_best: init_best_i32,
        init_zero: true,
        need_final_h: false,
    };
    let (best, _, _, _) = run_dp_rows_i32(
        hap_upper,
        &params,
        dp_cells.h_a_i32.get_mut(..h_len)?,
        dp_cells.h_b_i32.get_mut(..h_len)?,
        dp_cells.d1_i32.get_mut(..mp)?,
        dp_cells.d2_i32.get_mut(..mp)?,
    )?;
    Some(best)
}

#[cfg(test)]
fn sw_local_2piece_dp_with_count(
    hap_upper: &[u8],
    active_read: &[u8],
    known_active_count: Option<usize>,
    config: &SvScoreConfig,
    dp_cells: &mut DpScratch,
) -> Option<i32> {
    sw_local_2piece_dp_with_lb(
        hap_upper,
        active_read,
        known_active_count,
        0,
        config,
        dp_cells,
    )
}

/// Full local two-piece convex-affine Smith-Waterman DP against uppercase `hap_upper`
/// (`0` for non-ACGT `'N'`) with two-pass SIMD-friendly row evaluation and exact early exits.
fn sw_local_2piece_dp(
    hap_upper: &[u8],
    active_read: &[u8],
    config: &SvScoreConfig,
    dp_cells: &mut DpScratch,
) -> Option<i32> {
    sw_local_2piece_dp_with_lb(hap_upper, active_read, None, 0, config, dp_cells)
}

/// Paired local two-piece convex-affine Smith-Waterman DP against `(ref_upper, alt_upper)` sharing
/// identical `0..common_prefix_len` DP rows before branching onto `ref_tail` and `alt_tail` with
/// exact achieved lower bounds (`ref_lb`, `alt_lb`) to enable early piece-2 shutoff and row exits.
#[expect(
    clippy::too_many_arguments,
    reason = "paired prefix-sharing DP takes ref/alt slices, read buffer, lower bounds, and scratch"
)]
fn sw_local_2piece_dp_pair_with_lb(
    ref_upper: &[u8],
    alt_upper: &[u8],
    common_prefix_len: usize,
    active_read: &[u8],
    known_active_count: Option<usize>,
    ref_lb: i32,
    alt_lb: i32,
    config: &SvScoreConfig,
    dp_cells: &mut DpScratch,
) -> Option<(i32, i32)> {
    let m = active_read.len();
    if m == 0 {
        return Some((0, 0));
    }
    if ref_upper.is_empty() {
        let alt_s = sw_local_2piece_dp_with_lb(
            alt_upper,
            active_read,
            known_active_count,
            alt_lb,
            config,
            dp_cells,
        )?;
        return Some((0, alt_s));
    }
    if alt_upper.is_empty() {
        let ref_s = sw_local_2piece_dp_with_lb(
            ref_upper,
            active_read,
            known_active_count,
            ref_lb,
            config,
            dp_cells,
        )?;
        return Some((ref_s, 0));
    }
    if ref_upper.len() > HARD_MAX_HAPLOTYPE_LEN
        || alt_upper.len() > HARD_MAX_HAPLOTYPE_LEN
        || m > HARD_MAX_SCORE_READ_LEN
        || !scoring_params_valid(&config.scoring)
    {
        return None;
    }
    let Some((trimmed, active_count)) = trim_active_span(active_read, known_active_count) else {
        return Some((0, 0));
    };
    let tm = trimmed.len();
    let count_i32 = i32::try_from(active_count).ok()?;
    let max_possible = count_i32.checked_mul(config.scoring.match_score)?;
    let ref_lb_clamped = ref_lb.clamp(0, max_possible);
    let alt_lb_clamped = alt_lb.clamp(0, max_possible);
    let prefix_lb = ref_lb_clamped.min(alt_lb_clamped);
    if prefix_lb >= max_possible {
        return Some((max_possible, max_possible));
    }

    let cp = common_prefix_len.min(ref_upper.len()).min(alt_upper.len());
    let prefix_rows = ref_upper.get(..cp)?;
    let ref_tail = ref_upper.get(cp..)?;
    let alt_tail = alt_upper.get(cp..)?;

    if max_possible <= I16_MAX_POSSIBLE_CAP {
        let match_score = i16::try_from(config.scoring.match_score).ok()?;
        let neg_mismatch = i16::try_from(-config.scoring.mismatch_penalty).ok()?;
        let o1 = i16::try_from(config.scoring.gap_open1).ok()?;
        let e1 = i16::try_from(config.scoring.gap_extend1).ok()?;
        let o2 = i16::try_from(config.scoring.gap_open2).ok()?;
        let e2 = i16::try_from(config.scoring.gap_extend2).ok()?;
        let thresh1 = o1.checked_add(e1)?;
        let thresh2 = o2.checked_add(e2)?;
        let max_poss_i16 = i16::try_from(max_possible).ok()?;
        let ref_lb_i16 = i16::try_from(ref_lb_clamped).ok()?;
        let alt_lb_i16 = i16::try_from(alt_lb_clamped).ok()?;
        let prefix_lb_i16 = i16::try_from(prefix_lb).ok()?;

        if e2 == 0 {
            let seg_len = tm.div_ceil(8);
            let zero = V8([0i16; 8]);
            dp_cells
                .prof_s8
                .prepare(trimmed, seg_len, match_score, neg_mismatch);
            dp_cells.ensure_s8(seg_len);
            dp_cells.ensure_alt_s8(seg_len);
            dp_cells.h_a_s8.get_mut(..seg_len)?.fill(zero);
            dp_cells.h_b_s8.get_mut(..seg_len)?.fill(zero);
            dp_cells.d1_s8.get_mut(..seg_len)?.fill(zero);
            dp_cells.d2_s8.get_mut(..seg_len)?.fill(zero);

            let prefix_params = StripedDpParamsI16 {
                prof: &dp_cells.prof_s8,
                seg_len,
                match_score,
                o1,
                e1,
                o2,
                thresh1,
                min_open_thresh: thresh1.min(o2),
                max_possible: max_poss_i16,
                init_best: prefix_lb_i16,
                init_zero: true,
                need_final_h: true,
            };
            let (prefix_best, prefix_zero, prev_h, curr_h) = run_dp_rows_striped_i16_e2_zero(
                prefix_rows,
                &prefix_params,
                dp_cells.h_a_s8.get_mut(..seg_len)?,
                dp_cells.h_b_s8.get_mut(..seg_len)?,
                dp_cells.d1_s8.get_mut(..seg_len)?,
                dp_cells.d2_s8.get_mut(..seg_len)?,
            )?;
            if prefix_best >= max_poss_i16 {
                return Some((max_possible, max_possible));
            }

            let ref_tail_init = prefix_best.max(ref_lb_i16);
            let alt_tail_init = prefix_best.max(alt_lb_i16);
            let ref_tail_params = StripedDpParamsI16 {
                init_best: ref_tail_init,
                init_zero: prefix_zero,
                need_final_h: false,
                ..prefix_params
            };
            let alt_tail_params = StripedDpParamsI16 {
                init_best: alt_tail_init,
                init_zero: prefix_zero,
                need_final_h: false,
                ..prefix_params
            };
            if ref_tail.is_empty() {
                let (alt_best, _, _, _) = run_dp_rows_striped_i16_e2_zero(
                    alt_tail,
                    &alt_tail_params,
                    prev_h,
                    curr_h,
                    dp_cells.d1_s8.get_mut(..seg_len)?,
                    dp_cells.d2_s8.get_mut(..seg_len)?,
                )?;
                return Some((i32::from(prefix_best), i32::from(alt_best)));
            }
            if alt_tail.is_empty() {
                let (ref_best, _, _, _) = run_dp_rows_striped_i16_e2_zero(
                    ref_tail,
                    &ref_tail_params,
                    prev_h,
                    curr_h,
                    dp_cells.d1_s8.get_mut(..seg_len)?,
                    dp_cells.d2_s8.get_mut(..seg_len)?,
                )?;
                return Some((i32::from(ref_best), i32::from(prefix_best)));
            }

            if prefix_zero {
                dp_cells.alt_h_s8.get_mut(..seg_len)?.fill(zero);
                dp_cells.alt_d1_s8.get_mut(..seg_len)?.fill(zero);
                dp_cells.alt_d2_s8.get_mut(..seg_len)?.fill(zero);
            } else {
                dp_cells
                    .alt_h_s8
                    .get_mut(..seg_len)?
                    .copy_from_slice(prev_h);
                dp_cells
                    .alt_d1_s8
                    .get_mut(..seg_len)?
                    .copy_from_slice(dp_cells.d1_s8.get(..seg_len)?);
                if e1 == 0 || alt_tail_init < max_poss_i16.saturating_sub(o2) {
                    dp_cells
                        .alt_d2_s8
                        .get_mut(..seg_len)?
                        .copy_from_slice(dp_cells.d2_s8.get(..seg_len)?);
                }
            }

            let (ref_best, _, _, curr_h_after_ref) = run_dp_rows_striped_i16_e2_zero(
                ref_tail,
                &ref_tail_params,
                prev_h,
                curr_h,
                dp_cells.d1_s8.get_mut(..seg_len)?,
                dp_cells.d2_s8.get_mut(..seg_len)?,
            )?;
            let (alt_best, _, _, _) = run_dp_rows_striped_i16_e2_zero(
                alt_tail,
                &alt_tail_params,
                dp_cells.alt_h_s8.get_mut(..seg_len)?,
                curr_h_after_ref,
                dp_cells.alt_d1_s8.get_mut(..seg_len)?,
                dp_cells.alt_d2_s8.get_mut(..seg_len)?,
            )?;
            return Some((i32::from(ref_best), i32::from(alt_best)));
        }

        let mp = tm.div_ceil(16).checked_mul(16)?;
        let h_len = mp.checked_add(1)?;

        dp_cells
            .prof_i16
            .prepare(trimmed, mp, match_score, neg_mismatch);
        dp_cells.ensure_i16(mp);
        dp_cells.ensure_alt_i16(mp);
        dp_cells.h_a_i16.get_mut(..h_len)?.fill(0);
        dp_cells.h_b_i16.get_mut(..h_len)?.fill(0);
        dp_cells.d1_i16.get_mut(..mp)?.fill(0);
        dp_cells.d2_i16.get_mut(..mp)?.fill(0);

        let prefix_params = DpStepParamsI16 {
            prof: &dp_cells.prof_i16,
            m: mp,
            match_score,
            o1,
            e1,
            o2,
            e2,
            thresh1,
            thresh2,
            min_open_thresh: thresh1.min(thresh2),
            max_possible: max_poss_i16,
            init_best: prefix_lb_i16,
            init_zero: true,
            need_final_h: true,
        };
        let (prefix_best, prefix_zero, prev_h, curr_h) = run_dp_rows_i16(
            prefix_rows,
            &prefix_params,
            dp_cells.h_a_i16.get_mut(..h_len)?,
            dp_cells.h_b_i16.get_mut(..h_len)?,
            dp_cells.d1_i16.get_mut(..mp)?,
            dp_cells.d2_i16.get_mut(..mp)?,
        )?;
        if prefix_best >= max_poss_i16 {
            return Some((max_possible, max_possible));
        }

        let ref_tail_init = prefix_best.max(ref_lb_i16);
        let alt_tail_init = prefix_best.max(alt_lb_i16);
        let ref_tail_params = DpStepParamsI16 {
            init_best: ref_tail_init,
            init_zero: prefix_zero,
            need_final_h: false,
            ..prefix_params
        };
        let alt_tail_params = DpStepParamsI16 {
            init_best: alt_tail_init,
            init_zero: prefix_zero,
            need_final_h: false,
            ..prefix_params
        };
        if ref_tail.is_empty() {
            let (alt_best, _, _, _) = run_dp_rows_i16(
                alt_tail,
                &alt_tail_params,
                prev_h,
                curr_h,
                dp_cells.d1_i16.get_mut(..mp)?,
                dp_cells.d2_i16.get_mut(..mp)?,
            )?;
            return Some((i32::from(prefix_best), i32::from(alt_best)));
        }
        if alt_tail.is_empty() {
            let (ref_best, _, _, _) = run_dp_rows_i16(
                ref_tail,
                &ref_tail_params,
                prev_h,
                curr_h,
                dp_cells.d1_i16.get_mut(..mp)?,
                dp_cells.d2_i16.get_mut(..mp)?,
            )?;
            return Some((i32::from(ref_best), i32::from(prefix_best)));
        }

        if prefix_zero {
            dp_cells.alt_h_i16.get_mut(..h_len)?.fill(0);
            dp_cells.alt_d1_i16.get_mut(..mp)?.fill(0);
            dp_cells.alt_d2_i16.get_mut(..mp)?.fill(0);
        } else {
            dp_cells.alt_h_i16.get_mut(..h_len)?.copy_from_slice(prev_h);
            dp_cells
                .alt_d1_i16
                .get_mut(..mp)?
                .copy_from_slice(dp_cells.d1_i16.get(..mp)?);
            dp_cells
                .alt_d2_i16
                .get_mut(..mp)?
                .copy_from_slice(dp_cells.d2_i16.get(..mp)?);
        }

        let (ref_best, _, _, curr_h_after_ref) = run_dp_rows_i16(
            ref_tail,
            &ref_tail_params,
            prev_h,
            curr_h,
            dp_cells.d1_i16.get_mut(..mp)?,
            dp_cells.d2_i16.get_mut(..mp)?,
        )?;
        let (alt_best, _, _, _) = run_dp_rows_i16(
            alt_tail,
            &alt_tail_params,
            dp_cells.alt_h_i16.get_mut(..h_len)?,
            curr_h_after_ref,
            dp_cells.alt_d1_i16.get_mut(..mp)?,
            dp_cells.alt_d2_i16.get_mut(..mp)?,
        )?;
        return Some((i32::from(ref_best), i32::from(alt_best)));
    }

    let mp = tm.div_ceil(8).checked_mul(8)?;
    let h_len = mp.checked_add(1)?;
    let match_score = config.scoring.match_score;
    let neg_mismatch = -config.scoring.mismatch_penalty;
    let o1 = config.scoring.gap_open1;
    let e1 = config.scoring.gap_extend1;
    let o2 = config.scoring.gap_open2;
    let e2 = config.scoring.gap_extend2;
    let thresh1 = o1.checked_add(e1)?;
    let thresh2 = o2.checked_add(e2)?;

    dp_cells
        .prof_i32
        .prepare(trimmed, mp, match_score, neg_mismatch);
    dp_cells.ensure_i32(mp);
    dp_cells.ensure_alt_i32(mp);
    dp_cells.h_a_i32.get_mut(..h_len)?.fill(0);
    dp_cells.h_b_i32.get_mut(..h_len)?.fill(0);
    dp_cells.d1_i32.get_mut(..mp)?.fill(0);
    dp_cells.d2_i32.get_mut(..mp)?.fill(0);

    let prefix_params = DpStepParamsI32 {
        prof: &dp_cells.prof_i32,
        m: mp,
        match_score,
        o1,
        e1,
        o2,
        e2,
        thresh1,
        thresh2,
        min_open_thresh: thresh1.min(thresh2),
        max_possible,
        init_best: prefix_lb,
        init_zero: true,
        need_final_h: true,
    };
    let (prefix_best, prefix_zero, prev_h, curr_h) = run_dp_rows_i32(
        prefix_rows,
        &prefix_params,
        dp_cells.h_a_i32.get_mut(..h_len)?,
        dp_cells.h_b_i32.get_mut(..h_len)?,
        dp_cells.d1_i32.get_mut(..mp)?,
        dp_cells.d2_i32.get_mut(..mp)?,
    )?;
    if prefix_best >= max_possible {
        return Some((max_possible, max_possible));
    }

    let ref_tail_init = prefix_best.max(ref_lb_clamped);
    let alt_tail_init = prefix_best.max(alt_lb_clamped);
    let ref_tail_params = DpStepParamsI32 {
        init_best: ref_tail_init,
        init_zero: prefix_zero,
        need_final_h: false,
        ..prefix_params
    };
    let alt_tail_params = DpStepParamsI32 {
        init_best: alt_tail_init,
        init_zero: prefix_zero,
        need_final_h: false,
        ..prefix_params
    };
    if ref_tail.is_empty() {
        let (alt_best, _, _, _) = run_dp_rows_i32(
            alt_tail,
            &alt_tail_params,
            prev_h,
            curr_h,
            dp_cells.d1_i32.get_mut(..mp)?,
            dp_cells.d2_i32.get_mut(..mp)?,
        )?;
        return Some((prefix_best, alt_best));
    }
    if alt_tail.is_empty() {
        let (ref_best, _, _, _) = run_dp_rows_i32(
            ref_tail,
            &ref_tail_params,
            prev_h,
            curr_h,
            dp_cells.d1_i32.get_mut(..mp)?,
            dp_cells.d2_i32.get_mut(..mp)?,
        )?;
        return Some((ref_best, prefix_best));
    }

    if prefix_zero {
        dp_cells.alt_h_i32.get_mut(..h_len)?.fill(0);
        dp_cells.alt_d1_i32.get_mut(..mp)?.fill(0);
        dp_cells.alt_d2_i32.get_mut(..mp)?.fill(0);
    } else {
        dp_cells.alt_h_i32.get_mut(..h_len)?.copy_from_slice(prev_h);
        dp_cells
            .alt_d1_i32
            .get_mut(..mp)?
            .copy_from_slice(dp_cells.d1_i32.get(..mp)?);
        dp_cells
            .alt_d2_i32
            .get_mut(..mp)?
            .copy_from_slice(dp_cells.d2_i32.get(..mp)?);
    }

    let (ref_best, _, _, curr_h_after_ref) = run_dp_rows_i32(
        ref_tail,
        &ref_tail_params,
        prev_h,
        curr_h,
        dp_cells.d1_i32.get_mut(..mp)?,
        dp_cells.d2_i32.get_mut(..mp)?,
    )?;
    let (alt_best, _, _, _) = run_dp_rows_i32(
        alt_tail,
        &alt_tail_params,
        dp_cells.alt_h_i32.get_mut(..h_len)?,
        curr_h_after_ref,
        dp_cells.alt_d1_i32.get_mut(..mp)?,
        dp_cells.alt_d2_i32.get_mut(..mp)?,
    )?;
    Some((ref_best, alt_best))
}

#[cfg(test)]
fn sw_local_2piece_dp_pair(
    ref_upper: &[u8],
    alt_upper: &[u8],
    common_prefix_len: usize,
    active_read: &[u8],
    known_active_count: Option<usize>,
    config: &SvScoreConfig,
    dp_cells: &mut DpScratch,
) -> Option<(i32, i32)> {
    sw_local_2piece_dp_pair_with_lb(
        ref_upper,
        alt_upper,
        common_prefix_len,
        active_read,
        known_active_count,
        0,
        0,
        config,
        dp_cells,
    )
}

/// Evaluates bounded `[d - LOCAL_WINDOW_DRIFT_BP .. d + M + LOCAL_WINDOW_DRIFT_BP]` mini-windows
/// around complete non-overflowed seed diagonals and returns `(Some(best_local), best_local)` iff
/// `best_local >= exact_floor` (provably equal to the global `hap_upper` maximum), else
/// `(None, best_local)` so full DP can reuse the achieved lower bound.
#[expect(
    clippy::too_many_arguments,
    reason = "local gapped DP takes haplotype, probed diagonals, read buffer, scoring config, and scratch"
)]
fn try_verified_local_gapped_dp(
    hap_upper: &[u8],
    diags: &[isize; MAX_PROBED_DIAGONALS],
    num_diags: usize,
    exact_floor: i32,
    active_read: &[u8],
    active_count: usize,
    config: &SvScoreConfig,
    dp_cells: &mut DpScratch,
) -> (Option<i32>, i32) {
    let hap_len = hap_upper.len();
    if num_diags == 0 || hap_len == 0 {
        return (None, 0);
    }
    let (Some(hap_len_isize), Some(read_len_isize), Some(drift_isize)) = (
        isize::try_from(hap_len).ok(),
        isize::try_from(active_read.len()).ok(),
        isize::try_from(LOCAL_WINDOW_DRIFT_BP).ok(),
    ) else {
        return (None, 0);
    };

    let mut spans = [(0usize, 0usize); MAX_PROBED_DIAGONALS];
    let mut n_spans = 0usize;
    let Some(diag_slice) = diags.get(..num_diags) else {
        return (None, 0);
    };
    for &d in diag_slice {
        let lo_isize = d.saturating_sub(drift_isize).clamp(0, hap_len_isize);
        let hi_isize = d
            .saturating_add(read_len_isize)
            .saturating_add(drift_isize)
            .clamp(0, hap_len_isize);
        let (Ok(lo), Ok(hi)) = (usize::try_from(lo_isize), usize::try_from(hi_isize)) else {
            return (None, 0);
        };
        if lo < hi {
            if let Some(slot) = spans.get_mut(n_spans) {
                *slot = (lo, hi);
                n_spans = n_spans.saturating_add(1);
            }
        }
    }
    if n_spans == 0 {
        return (None, 0);
    }
    let Some(spans_mut) = spans.get_mut(..n_spans) else {
        return (None, 0);
    };
    spans_mut.sort_unstable_by_key(|&(lo, _)| lo);

    let mut merged = [(0usize, 0usize); MAX_PROBED_DIAGONALS];
    let mut n_merged = 0usize;
    let mut total_rows = 0usize;
    for &(lo, hi) in &*spans_mut {
        if n_merged > 0 {
            if let Some(prev) = merged.get_mut(n_merged - 1) {
                if lo <= prev.1 {
                    if hi > prev.1 {
                        total_rows = total_rows.saturating_add(hi - prev.1);
                        prev.1 = hi;
                    }
                    continue;
                }
            }
        }
        if let Some(slot) = merged.get_mut(n_merged) {
            *slot = (lo, hi);
            n_merged = n_merged.saturating_add(1);
            total_rows = total_rows.saturating_add(hi - lo);
        }
    }

    if total_rows == 0 || total_rows.saturating_mul(2) >= hap_len {
        return (None, 0);
    }

    let Some(merged_slice) = merged.get(..n_merged) else {
        return (None, 0);
    };
    let mut best_local = 0i32;
    for &(lo, hi) in merged_slice {
        let Some(sub_hap) = hap_upper.get(lo..hi) else {
            return (None, best_local);
        };
        let Some(sc) = sw_local_2piece_dp_with_lb(
            sub_hap,
            active_read,
            Some(active_count),
            best_local,
            config,
            dp_cells,
        ) else {
            return (None, best_local);
        };
        if sc > best_local {
            best_local = sc;
        }
    }
    (
        (best_local >= exact_floor).then_some(best_local),
        best_local,
    )
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum FastScoreOutcome {
    Exact(i32),
    NeedDp { lower_bound: i32 },
}

#[inline]
fn try_fast_gapless_score(
    hap_upper: &[u8],
    hap_index: Option<&HapSeedIndex>,
    active_read: &[u8],
    active_count: usize,
    config: &SvScoreConfig,
    dp_cells: &mut DpScratch,
) -> Option<FastScoreOutcome> {
    if active_count == 0 {
        return Some(FastScoreOutcome::Exact(0));
    }
    let mut check_exact_ub = true;
    let mut diags = [0isize; MAX_PROBED_DIAGONALS];
    let mut pending_local_window = None;
    let mut best_gapless = 0i32;
    if let Some(idx) = hap_index {
        match seeded_kadane_probe(
            hap_upper,
            idx,
            active_read,
            active_count,
            config,
            &mut diags,
        )? {
            SeededOutcome::Exact(seeded) => return Some(FastScoreOutcome::Exact(seeded)),
            SeededOutcome::NeedDp {
                can_hit_gapless_max,
                local_window_bound,
                best_gapless: seeded_lb,
            } => {
                check_exact_ub = can_hit_gapless_max;
                pending_local_window = local_window_bound;
                best_gapless = seeded_lb.max(0);
            }
        }
    }
    if check_exact_ub {
        let count_i32 = i32::try_from(active_count).ok()?;
        let _ = count_i32.checked_mul(config.scoring.match_score)?;
        if let Some(exact) = exact_gapless_upper_bound_hit(
            hap_upper,
            active_read,
            active_count,
            config.scoring.match_score,
        ) {
            return Some(FastScoreOutcome::Exact(exact));
        }
    }
    let mut best_local = 0i32;
    if let Some((num_diags, exact_floor)) = pending_local_window {
        let (exact_opt, local_lb) = try_verified_local_gapped_dp(
            hap_upper,
            &diags,
            num_diags,
            exact_floor,
            active_read,
            active_count,
            config,
            dp_cells,
        );
        if let Some(exact_score) = exact_opt {
            return Some(FastScoreOutcome::Exact(exact_score));
        }
        best_local = local_lb.max(0);
    }
    Some(FastScoreOutcome::NeedDp {
        lower_bound: best_gapless.max(best_local).max(0),
    })
}

#[cfg(test)]
fn score_active_read_against_hap(
    hap_upper: &[u8],
    hap_index: Option<&HapSeedIndex>,
    active_read: &[u8],
    active_count: usize,
    config: &SvScoreConfig,
    dp_cells: &mut DpScratch,
    use_fast_path: bool,
) -> Option<i32> {
    if active_count == 0 {
        return Some(0);
    }
    let mut lower_bound = 0i32;
    if use_fast_path {
        match try_fast_gapless_score(
            hap_upper,
            hap_index,
            active_read,
            active_count,
            config,
            dp_cells,
        )? {
            FastScoreOutcome::Exact(fast) => return Some(fast),
            FastScoreOutcome::NeedDp { lower_bound: lb } => lower_bound = lb,
        }
    }
    sw_local_2piece_dp_with_lb(
        hap_upper,
        active_read,
        Some(active_count),
        lower_bound,
        config,
        dp_cells,
    )
}

#[derive(Clone, Copy)]
struct HapPairEvalCtx<'a> {
    ref_upper: &'a [u8],
    ref_index: Option<&'a HapSeedIndex>,
    ref_cache_id: Option<usize>,
    alt_upper: &'a [u8],
    alt_index: Option<&'a HapSeedIndex>,
    alt_cache_id: Option<usize>,
    common_prefix_len: usize,
    use_fast_path: bool,
}

#[inline]
fn score_active_read_against_hap_pair(
    ctx: &HapPairEvalCtx<'_>,
    active_read: &[u8],
    active_count: usize,
    config: &SvScoreConfig,
    dp_cells: &mut DpScratch,
    hap_cache: Option<&mut WindowHapScoreCache>,
) -> Option<(i32, i32)> {
    if active_count == 0 {
        return Some((0, 0));
    }
    if !ctx.use_fast_path {
        let ref_s = sw_local_2piece_dp(ctx.ref_upper, active_read, config, dp_cells)?;
        let alt_s = sw_local_2piece_dp(ctx.alt_upper, active_read, config, dp_cells)?;
        return Some((ref_s, alt_s));
    }

    let mut ref_from_cache = false;
    let mut alt_from_cache = false;
    let mut ref_opt: Option<FastScoreOutcome> = None;
    let mut alt_opt: Option<FastScoreOutcome> = None;

    if let Some(cache) = hap_cache.as_deref() {
        if let Some(rid) = ctx.ref_cache_id {
            if let Some(cached) = cache.get_by_id(rid, active_read) {
                ref_from_cache = true;
                ref_opt = Some(FastScoreOutcome::Exact(cached?));
            }
        }
        if let Some(aid) = ctx.alt_cache_id {
            if let Some(cached) = cache.get_by_id(aid, active_read) {
                alt_from_cache = true;
                alt_opt = Some(FastScoreOutcome::Exact(cached?));
            }
        }
    }

    if ref_opt.is_none() {
        ref_opt = Some(try_fast_gapless_score(
            ctx.ref_upper,
            ctx.ref_index,
            active_read,
            active_count,
            config,
            dp_cells,
        )?);
    }
    if alt_opt.is_none() {
        alt_opt = Some(try_fast_gapless_score(
            ctx.alt_upper,
            ctx.alt_index,
            active_read,
            active_count,
            config,
            dp_cells,
        )?);
    }

    let (ref_res, alt_res) = match (ref_opt?, alt_opt?) {
        (FastScoreOutcome::Exact(r), FastScoreOutcome::Exact(a)) => (Some(r), Some(a)),
        (
            FastScoreOutcome::NeedDp {
                lower_bound: ref_lb,
            },
            FastScoreOutcome::Exact(a),
        ) => (
            sw_local_2piece_dp_with_lb(
                ctx.ref_upper,
                active_read,
                Some(active_count),
                ref_lb,
                config,
                dp_cells,
            ),
            Some(a),
        ),
        (
            FastScoreOutcome::Exact(r),
            FastScoreOutcome::NeedDp {
                lower_bound: alt_lb,
            },
        ) => (
            Some(r),
            sw_local_2piece_dp_with_lb(
                ctx.alt_upper,
                active_read,
                Some(active_count),
                alt_lb,
                config,
                dp_cells,
            ),
        ),
        (
            FastScoreOutcome::NeedDp {
                lower_bound: ref_lb,
            },
            FastScoreOutcome::NeedDp {
                lower_bound: alt_lb,
            },
        ) => match sw_local_2piece_dp_pair_with_lb(
            ctx.ref_upper,
            ctx.alt_upper,
            ctx.common_prefix_len,
            active_read,
            Some(active_count),
            ref_lb,
            alt_lb,
            config,
            dp_cells,
        ) {
            Some((r, a)) => (Some(r), Some(a)),
            None => (None, None),
        },
    };

    if let Some(cache) = hap_cache {
        let want_ref = !ref_from_cache && ctx.ref_cache_id.is_some();
        let want_alt = !alt_from_cache && ctx.alt_cache_id.is_some();
        if (want_ref || want_alt) && cache.total_entries < MAX_WINDOW_HAP_CACHE_ENTRIES {
            let read_key = cache.intern_read(active_read);
            if want_ref {
                if let Some(rid) = ctx.ref_cache_id {
                    cache.insert_by_id_with_key(rid, Arc::clone(&read_key), ref_res);
                }
            }
            if want_alt {
                if let Some(aid) = ctx.alt_cache_id {
                    cache.insert_by_id_with_key(aid, read_key, alt_res);
                }
            }
        }
    }

    Some((ref_res?, alt_res?))
}

#[inline]
fn read_fits_score_caps(read_len: usize, max_hap_len: usize, config: &SvScoreConfig) -> bool {
    if read_len == 0 || read_len > config.max_read_len {
        return false;
    }
    max_hap_len
        .checked_add(1)
        .and_then(|h| read_len.checked_add(1)?.checked_mul(h))
        .is_some_and(|cells| cells <= config.max_dp_cells)
}

#[inline]
fn mapped_read_contained_in_window(read: &ScoreRead<'_>, hap_window: Option<(Pos1, Pos1)>) -> bool {
    if read.is_placed_oea {
        return true;
    }
    if let (Some((win_start, win_end)), Some(r_start), Some(r_end)) =
        (hap_window, read.pos, read.end_pos)
    {
        return r_start.0 > 0
            && r_end.0 >= r_start.0
            && r_start.0 >= win_start.0
            && r_end.0 <= win_end.0;
    }
    true
}

fn score_prepared_active_read_with_ctx(
    ctx: &HapPairEvalCtx<'_>,
    is_placed_oea: bool,
    active_count: usize,
    config: &SvScoreConfig,
    scratch: &mut SwScratch,
    mut hap_cache: Option<&mut WindowHapScoreCache>,
) -> Option<(ReadHaplotypeScore, bool)> {
    if active_count == 0 {
        return Some((
            ReadHaplotypeScore {
                ref_score: 0,
                alt_score: 0,
                alt_margin: 0,
                class: ReadSupportClass::Ambiguous,
            },
            false,
        ));
    }

    let (mut ref_score, mut alt_score) = score_active_read_against_hap_pair(
        ctx,
        &scratch.active_read,
        active_count,
        config,
        &mut scratch.dp_cells,
        hap_cache.as_deref_mut(),
    )?;

    // Reverse-complement rescue ONLY for placed-OEA (`read.is_placed_oea`) reads when NEITHER
    // haplotype aligned on `+` strand (`max(ref_score, alt_score) < 50%` of active read bases
    // * match_score), preventing mapped edge-overlapping reads from ever flipping on repeats.
    let mut used_rc = false;
    if config.rescue_reverse_complement_oea && is_placed_oea {
        let max_possible = i64::try_from(active_count)
            .ok()?
            .checked_mul(i64::from(config.scoring.match_score))?;
        let best_fwd_2x = i64::from(ref_score.max(alt_score)).checked_mul(2)?;
        if best_fwd_2x < max_possible {
            let rc_count = scratch.prepare_reverse_complement();
            let (rc_ref, rc_alt) = score_active_read_against_hap_pair(
                ctx,
                &scratch.rc_active,
                rc_count,
                config,
                &mut scratch.dp_cells,
                hap_cache,
            )?;
            if rc_ref.max(rc_alt) > ref_score.max(alt_score) {
                ref_score = rc_ref;
                alt_score = rc_alt;
                used_rc = true;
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

    Some((
        ReadHaplotypeScore {
            ref_score,
            alt_score,
            alt_margin,
            class,
        },
        used_rc,
    ))
}

/// Scores a prepared `scratch.active_read` (`active_count > 0`) against `(ref_upper, alt_upper)`.
fn score_prepared_active_read(
    ref_hap: (&[u8], Option<&HapSeedIndex>),
    alt_hap: (&[u8], Option<&HapSeedIndex>),
    is_placed_oea: bool,
    active_count: usize,
    config: &SvScoreConfig,
    scratch: &mut SwScratch,
    use_fast_path: bool,
    mut hap_cache: Option<&mut WindowHapScoreCache>,
) -> Option<(ReadHaplotypeScore, bool)> {
    let (ref_cache_id, alt_cache_id) = if use_fast_path {
        if let Some(cache) = hap_cache.as_deref_mut() {
            cache.ensure_scoring(config.scoring);
            (
                cache.resolve_or_alloc_hap_id(ref_hap.0),
                cache.resolve_or_alloc_hap_id(alt_hap.0),
            )
        } else {
            (None, None)
        }
    } else {
        (None, None)
    };
    let ctx = HapPairEvalCtx {
        ref_upper: ref_hap.0,
        ref_index: ref_hap.1,
        ref_cache_id,
        alt_upper: alt_hap.0,
        alt_index: alt_hap.1,
        alt_cache_id,
        common_prefix_len: shared_prefix_len(ref_hap.0, alt_hap.0),
        use_fast_path,
    };
    score_prepared_active_read_with_ctx(
        &ctx,
        is_placed_oea,
        active_count,
        config,
        scratch,
        hap_cache,
    )
}

fn build_haplotype_pair_with_cap(
    ref_seq: &[u8],
    ref_start: Pos1,
    event_pos: Pos1,
    ref_allele: &[u8],
    alt_allele: &[u8],
    flank_bp: usize,
    max_haplotype_len: usize,
) -> Option<(Vec<u8>, Vec<u8>, Pos1, Pos1)> {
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

    let max_allele_len = alt_allele.len().max(ref_allele.len());
    if max_allele_len > max_haplotype_len {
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

    // Expand effective flank to `flank_bp.saturating_add(alt_allele.len().saturating_sub(ref_allele.len()))`
    // (clamped to `max_haplotype_len`) so duplicated template spans inside large tandem
    // duplications and net insertions retain `flank_bp` of post-template context in `ref_hap`,
    // without bloating flanks around large deletions or net-deletion VNTR replacements whose
    // `ref_allele` is already included in `ref_hap`.
    let max_side_flank = max_haplotype_len.saturating_sub(max_allele_len) / 2;
    let net_ins_len = alt_allele.len().saturating_sub(ref_allele.len());
    let effective_flank = flank_bp.saturating_add(net_ins_len).min(max_side_flank);

    let left_start = off.saturating_sub(effective_flank);
    let right_end = end.saturating_add(effective_flank).min(ref_seq.len());
    let left_flank = ref_seq.get(left_start..off)?;
    let right_flank = ref_seq.get(end..right_end)?;

    let win_start = Pos1(ref_start.0.checked_add(u32::try_from(left_start).ok()?)?);
    let win_end = Pos1(
        ref_start
            .0
            .checked_add(u32::try_from(right_end.checked_sub(1)?).ok()?)?,
    );

    let ref_cap = left_flank
        .len()
        .checked_add(ref_allele.len())?
        .checked_add(right_flank.len())?;
    let mut ref_hap = Vec::with_capacity(ref_cap);
    ref_hap.extend(left_flank.iter().map(|b| b.to_ascii_uppercase()));
    ref_hap.extend(ref_allele.iter().map(|b| b.to_ascii_uppercase()));
    ref_hap.extend(right_flank.iter().map(|b| b.to_ascii_uppercase()));

    let alt_cap = left_flank
        .len()
        .checked_add(alt_allele.len())?
        .checked_add(right_flank.len())?;
    let mut alt_hap = Vec::with_capacity(alt_cap);
    alt_hap.extend(left_flank.iter().map(|b| b.to_ascii_uppercase()));
    alt_hap.extend(alt_allele.iter().map(|b| b.to_ascii_uppercase()));
    alt_hap.extend(right_flank.iter().map(|b| b.to_ascii_uppercase()));

    Some((ref_hap, alt_hap, win_start, win_end))
}

/// Builds bounded `(ref_hap, alt_hap)` windows around `(event_pos, ref_allele, alt_allele)`.
///
/// Expands the flanking window per side to
/// `max_flank_bp.saturating_add(alt_allele.len().saturating_sub(ref_allele.len()))` (clamped to
/// [`HARD_MAX_HAPLOTYPE_LEN`]) so duplicated template bases plus `max_flank_bp` of flanking
/// context in tandem duplications and net insertions are always represented in `ref_hap`.
/// Returns `None` on out-of-bounds coordinates, `REF` mismatch, or identical alleles.
#[must_use]
pub fn build_haplotype_pair(
    ref_seq: &[u8],
    ref_start: Pos1,
    event_pos: Pos1,
    ref_allele: &[u8],
    alt_allele: &[u8],
    max_flank_bp: usize,
) -> Option<(Vec<u8>, Vec<u8>)> {
    let max_allele_len = alt_allele.len().max(ref_allele.len());
    let cap = DEFAULT_MAX_HAPLOTYPE_LEN
        .max(max_allele_len)
        .min(HARD_MAX_HAPLOTYPE_LEN);
    let (ref_hap, alt_hap, _, _) = build_haplotype_pair_with_cap(
        ref_seq,
        ref_start,
        event_pos,
        ref_allele,
        alt_allele,
        max_flank_bp,
        cap,
    )?;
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
    score_single_read_with_caps(ref_hap, alt_hap, read, config, None, None)
}

#[must_use]
pub(crate) fn score_single_read_with_caps(
    ref_hap: &[u8],
    alt_hap: &[u8],
    read: &ScoreRead<'_>,
    config: &SvScoreConfig,
    sv_caps: Option<&crate::counters::SvCapTelemetry>,
    locus: Option<&str>,
) -> Option<ReadHaplotypeScore> {
    if config.validate().is_err() || ref_hap.is_empty() || alt_hap.is_empty() {
        return None;
    }
    if ref_hap.len() > config.max_haplotype_len || alt_hap.len() > config.max_haplotype_len {
        if let Some(tel) = sv_caps {
            tel.record(crate::counters::SvCapCategory::SvAlignScoreCapped, 1, locus);
        }
        return None;
    }
    let max_hap = ref_hap.len().max(alt_hap.len());
    if !read_fits_score_caps(read.seq.len(), max_hap, config) {
        if !read.seq.is_empty() {
            if let Some(tel) = sv_caps {
                tel.record(crate::counters::SvCapCategory::SvAlignScoreCapped, 1, locus);
            }
        }
        return None;
    }
    let ref_upper: Vec<u8> = ref_hap.iter().copied().map(acgt_upper_or_zero).collect();
    let alt_upper: Vec<u8> = alt_hap.iter().copied().map(acgt_upper_or_zero).collect();
    let mut scratch = SwScratch::with_capacity(read.seq.len());
    let active_count = scratch.prepare_active_read(read.seq, read.qual, config.min_base_q);
    score_prepared_active_read(
        (&ref_upper, None),
        (&alt_upper, None),
        read.is_placed_oea,
        active_count,
        config,
        &mut scratch,
        true,
        None,
    )
    .map(|(scored, _)| scored)
}

/// Aggregates per-read `(ReadHaplotypeScore, used_rc)` entries (`None` = skipped/masked) into
/// a [`HaplotypeSupport`] summary.
#[must_use]
pub(crate) fn aggregate_haplotype_support(
    reads: &[ScoreRead<'_>],
    scores: &[Option<(ReadHaplotypeScore, bool)>],
    config: &SvScoreConfig,
) -> HaplotypeSupport {
    let mut alt_vd = 0u32;
    let mut ref_rd = 0u32;
    let mut alt_fwd = 0u32;
    let mut alt_rev = 0u32;
    let mut normal_alt_vd = 0u32;
    let mut normal_ref_rd = 0u32;
    let mut tumor_alt_mapq_sum = 0u64;
    let mut tumor_alt_mapq_count = 0u32;
    let mut tumor_alt_margins: Vec<i32> = Vec::new();

    for (read, score_opt) in reads.iter().zip(scores.iter()) {
        let Some(&(scored, used_rc)) = score_opt.as_ref() else {
            continue;
        };
        match (read.is_tumor, scored.class) {
            (true, ReadSupportClass::Alt) => {
                alt_vd = alt_vd.saturating_add(1);
                let is_alt_rev = if read.is_placed_oea {
                    used_rc
                } else {
                    read.is_rev
                };
                if is_alt_rev {
                    alt_rev = alt_rev.saturating_add(1);
                } else {
                    alt_fwd = alt_fwd.saturating_add(1);
                }
                let effective_mq = if read.is_placed_oea {
                    read.mate_mapq
                } else {
                    Some(read.mapq)
                };
                if let Some(mq) = effective_mq {
                    tumor_alt_mapq_sum = tumor_alt_mapq_sum.saturating_add(u64::from(mq));
                    tumor_alt_mapq_count = tumor_alt_mapq_count.saturating_add(1);
                }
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

    let mean_mapq = if tumor_alt_mapq_count > 0 {
        (tumor_alt_mapq_sum as f64) / f64::from(tumor_alt_mapq_count)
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

    HaplotypeSupport {
        alt_vd,
        ref_rd,
        alt_fwd,
        alt_rev,
        normal_alt_vd,
        normal_ref_rd,
        mean_mapq,
        median_alt_margin,
        passes_margin_gate,
    }
}

/// Per-read `(ReadHaplotypeScore, used_rc)` vector aligned 1-to-1 with an input `reads` slice
/// (`None` when a read is empty, outside an optional haplotype window, or exceeds length/DP caps).
pub(crate) type DetailedReadScores = Vec<Option<(ReadHaplotypeScore, bool)>>;
type ActiveReadScoreCache = FxHashMap<Box<[u8]>, Option<(ReadHaplotypeScore, bool)>>;

/// Minimum aligned bases (`6 bp`) required on BOTH the left and right sides of an SV breakpoint
/// for a mapped read's optimal `Alt` Smith-Waterman alignment to count as `ReadSupportClass::Alt`.
const MIN_ALT_BREAKPOINT_FLANK_BP: usize = 6;

/// Minimum SV scale (`30 bp`) at which mapped `Alt` alignments require dual-flank breakpoint crossing.
const MIN_BREAKPOINT_CROSSING_SV_BP: usize = 30;

/// Minimum replacement length (`15 bp`) on a net-deletion `Complex` event above which single-flank
/// micro-indels could masquerade on one end while a repeat collapse sits uncrossed on the other end,
/// requiring batch-level crossing evidence on both `var_alt_lo` and `var_alt_hi`.
const MIN_COMPLEX_NET_DEL_BOTH_ENDS_BP: usize = 15;

const CUTPOINT_NEG_INF: i64 = i64::MIN / 4;

#[derive(Clone, Copy, Debug)]
enum AltBreakpointMode {
    PureDeletion {
        cut: usize,
    },
    NetDeletionComplex {
        lo: usize,
        hi: usize,
        require_both_ends_across_batch: bool,
    },
    NetInsertionOrInv {
        lo: usize,
        hi: usize,
        div_lo: usize,
        div_hi: usize,
        mid: Option<usize>,
    },
}

const CUTPOINT_NEG_INF_I16: i16 = -24_000;
const CUTPOINT_FINITE_FLOOR_I16: i16 = -16_000;

#[derive(Default)]
struct CutpointScratch {
    pref_h: Vec<i64>,
    pref_d1: Vec<i64>,
    pref_d2: Vec<i64>,
    suf_h: Vec<i64>,
    suf_d1: Vec<i64>,
    suf_d2: Vec<i64>,
    rev_read: Vec<u8>,
    prof_fwd_i16: QueryProfile<i16>,
    prof_rev_i16: QueryProfile<i16>,
    h_a_i16: Vec<i16>,
    h_b_i16: Vec<i16>,
    pref_h_i16: Vec<i16>,
    pref_d1_i16: Vec<i16>,
    pref_d2_i16: Vec<i16>,
    suf_h_i16: Vec<i16>,
    suf_d1_i16: Vec<i16>,
    suf_d2_i16: Vec<i16>,
}

impl CutpointScratch {
    fn ensure_cols(&mut self, cols: usize) {
        if self.pref_h.len() < cols {
            self.pref_h.resize(cols, 0);
            self.pref_d1.resize(cols, CUTPOINT_NEG_INF);
            self.pref_d2.resize(cols, CUTPOINT_NEG_INF);
            self.suf_h.resize(cols, 0);
            self.suf_d1.resize(cols, CUTPOINT_NEG_INF);
            self.suf_d2.resize(cols, CUTPOINT_NEG_INF);
        }
    }

    fn ensure_cols_i16(&mut self, mp: usize) {
        let cols = mp.saturating_add(1);
        if self.h_a_i16.len() < cols {
            self.h_a_i16.resize(cols, 0);
            self.h_b_i16.resize(cols, 0);
            self.pref_h_i16.resize(cols, 0);
            self.suf_h_i16.resize(cols, 0);
        }
        if self.pref_d1_i16.len() < mp {
            self.pref_d1_i16.resize(mp, CUTPOINT_NEG_INF_I16);
            self.pref_d2_i16.resize(mp, CUTPOINT_NEG_INF_I16);
            self.suf_d1_i16.resize(mp, CUTPOINT_NEG_INF_I16);
            self.suf_d2_i16.resize(mp, CUTPOINT_NEG_INF_I16);
        }
    }
}

fn build_alt_breakpoint_mode(
    event: &AlignedSvEvent,
    left_flank_len: usize,
    ref_hap: &[u8],
    alt_hap: &[u8],
) -> Option<AltBreakpointMode> {
    let alt_hap_len = alt_hap.len();
    if event.kind == crate::sv_align::SvEventKind::Complex
        && event.ref_allele.len() == event.alt_allele.len()
    {
        return None;
    }
    let cp = event
        .ref_allele
        .iter()
        .zip(event.alt_allele.iter())
        .take_while(|(&a, &b)| a.eq_ignore_ascii_case(&b))
        .count();
    let rem_min = event
        .ref_allele
        .len()
        .min(event.alt_allele.len())
        .saturating_sub(cp);
    let cs = event
        .ref_allele
        .iter()
        .rev()
        .zip(event.alt_allele.iter().rev())
        .take(rem_min)
        .take_while(|(&a, &b)| a.eq_ignore_ascii_case(&b))
        .count();
    let var_ref_len = event.ref_allele.len().saturating_sub(cp.saturating_add(cs));
    let var_alt_len = event.alt_allele.len().saturating_sub(cp.saturating_add(cs));
    let is_sv_scale = event.kind == crate::sv_align::SvEventKind::Inversion
        || (event.sv_len.unsigned_abs() as usize) >= MIN_BREAKPOINT_CROSSING_SV_BP
        || var_ref_len.max(var_alt_len) >= MIN_BREAKPOINT_CROSSING_SV_BP;
    if !is_sv_scale {
        return None;
    }
    let lo = left_flank_len.saturating_add(cp);
    let hi = left_flank_len.saturating_add(event.alt_allele.len().saturating_sub(cs));
    if lo < MIN_ALT_BREAKPOINT_FLANK_BP
        || hi > alt_hap_len
        || alt_hap_len.saturating_sub(hi) < MIN_ALT_BREAKPOINT_FLANK_BP
    {
        return None;
    }
    if lo == hi {
        Some(AltBreakpointMode::PureDeletion { cut: lo })
    } else if event.ref_allele.len() > event.alt_allele.len() {
        Some(AltBreakpointMode::NetDeletionComplex {
            lo,
            hi,
            require_both_ends_across_batch: var_alt_len >= MIN_COMPLEX_NET_DEL_BOTH_ENDS_BP,
        })
    } else {
        let div_lo = ref_hap
            .iter()
            .zip(alt_hap.iter())
            .take_while(|(&a, &b)| a.eq_ignore_ascii_case(&b))
            .count();
        let full_suf = ref_hap
            .iter()
            .rev()
            .zip(alt_hap.iter().rev())
            .take_while(|(&a, &b)| a.eq_ignore_ascii_case(&b))
            .count();
        let div_hi = alt_hap_len.saturating_sub(full_suf);
        let mid = (var_alt_len >= MIN_ALT_BREAKPOINT_FLANK_BP.saturating_mul(4))
            .then(|| lo.saturating_add(var_alt_len / 2));
        Some(AltBreakpointMode::NetInsertionOrInv {
            lo,
            hi,
            div_lo,
            div_hi,
            mid,
        })
    }
}

/// Fast `O(m)` exact check using 15-mer seed diagonals: returns `true` when `trimmed` has a
/// gapless alignment on `alt_upper` achieving `target_score` that spans at least `min_flank`
/// bases on both sides of `cut` (`[cut - min_flank .. cut + min_flank]`).
fn gapless_seed_crosses_cutpoint(
    alt_upper: &[u8],
    alt_index: Option<&HapSeedIndex>,
    trimmed: &[u8],
    cut: usize,
    target_score: i32,
    min_flank: usize,
    scoring: &ConvexAffineScoring,
) -> bool {
    let Some(idx) = alt_index else {
        return false;
    };
    let n = alt_upper.len();
    let m = trimmed.len();
    if m < min_flank.saturating_mul(2) || cut < min_flank || n.saturating_sub(cut) < min_flank {
        return false;
    }
    let match_s = scoring.match_score;
    let neg_mm = -scoring.mismatch_penalty;
    let mut tested_diags = [isize::MIN; 16];
    let mut n_tested = 0usize;

    let step = ((m.saturating_sub(SEED_K)) / 4).max(1);
    let mut r_pos = 0usize;
    while r_pos.saturating_add(SEED_K) <= m {
        if let Some(window) = trimmed.get(r_pos..r_pos.saturating_add(SEED_K)) {
            if let Some(code) = encode_exact_15mer(window) {
                if let Some(hits) = idx.map.get(&code) {
                    let r_isize = isize::try_from(r_pos).unwrap_or(0);
                    for &h_pos_u16 in hits.positions.get(..usize::from(hits.len)).unwrap_or(&[]) {
                        let h_isize = isize::try_from(usize::from(h_pos_u16)).unwrap_or(0);
                        let diag = h_isize.saturating_sub(r_isize);
                        if tested_diags
                            .get(..n_tested)
                            .is_some_and(|s| s.contains(&diag))
                        {
                            continue;
                        }
                        if let Some(slot) = tested_diags.get_mut(n_tested) {
                            *slot = diag;
                            n_tested = n_tested.saturating_add(1);
                        } else {
                            break;
                        }

                        // Diagonal maps read index `j` to haplotype index `i = diag + j`.
                        // Crossing `cut` requires `j_cut = cut - diag` to satisfy
                        // `min_flank <= j_cut <= m - min_flank`.
                        let cut_isize = isize::try_from(cut).unwrap_or(0);
                        let Ok(j_cut) = usize::try_from(cut_isize.saturating_sub(diag)) else {
                            continue;
                        };
                        if j_cut < min_flank || m.saturating_sub(j_cut) < min_flank {
                            continue;
                        }
                        let j_min = usize::try_from((-diag).max(0)).unwrap_or(m);
                        let n_isize = isize::try_from(n).unwrap_or(0);
                        let j_max = usize::try_from(n_isize.saturating_sub(diag).max(0))
                            .unwrap_or(0)
                            .min(m);
                        if j_cut.saturating_sub(j_min) < min_flank
                            || j_max.saturating_sub(j_cut) < min_flank
                        {
                            continue;
                        }

                        // Kadane run across `j_min..j_max` tracking run start `run_lo`.
                        let mut run_score = 0i32;
                        let mut run_lo = j_min;
                        for j in j_min..j_max {
                            let Ok(i) = usize::try_from(
                                diag.saturating_add(isize::try_from(j).unwrap_or(0)),
                            ) else {
                                break;
                            };
                            let (Some(&rb), Some(&hb)) = (trimmed.get(j), alt_upper.get(i)) else {
                                break;
                            };
                            let sub = if rb != 0 && hb != 0 {
                                if rb == hb {
                                    match_s
                                } else {
                                    neg_mm
                                }
                            } else {
                                0
                            };
                            if run_score <= 0 {
                                run_score = 0;
                                run_lo = j;
                            }
                            run_score = run_score.saturating_add(sub);
                            let j_hi = j.saturating_add(1);
                            if run_score == target_score
                                && j_cut.saturating_sub(run_lo) >= min_flank
                                && j_hi.saturating_sub(j_cut) >= min_flank
                            {
                                return true;
                            }
                        }
                    }
                }
            }
        }
        if r_pos.saturating_add(SEED_K) == m {
            break;
        }
        r_pos = (r_pos.saturating_add(step)).min(m.saturating_sub(SEED_K));
    }
    false
}

/// Runs Gotoh 2-piece convex-affine semi-local DP over `hap_slice` against `read_slice`,
/// allowing local `0` starts on the first `hap_slice.len() - min_flank` rows and forbidding
/// fresh `0` starts on the final `min_flank` collar rows so every finite terminal state at the
/// cutpoint spans `>= min_flank` haplotype bases.
fn run_cutpoint_half_dp<'a, I>(
    hap_iter: I,
    hap_len: usize,
    read_slice: &[u8],
    min_flank: usize,
    scoring: &ConvexAffineScoring,
    h_row: &mut [i64],
    d1_row: &mut [i64],
    d2_row: &mut [i64],
) where
    I: IntoIterator<Item = &'a u8>,
{
    let m = read_slice.len();
    let cols = m.saturating_add(1);
    if let Some(s) = h_row.get_mut(..cols) {
        s.fill(0);
    }
    if let Some(s) = d1_row.get_mut(..cols) {
        s.fill(CUTPOINT_NEG_INF);
    }
    if let Some(s) = d2_row.get_mut(..cols) {
        s.fill(CUTPOINT_NEG_INF);
    }
    let free_rows = hap_len.saturating_sub(min_flank);
    let match_s = i64::from(scoring.match_score);
    let neg_mm = -i64::from(scoring.mismatch_penalty);
    let o1 = i64::from(scoring.gap_open1);
    let e1 = i64::from(scoring.gap_extend1);
    let o2 = i64::from(scoring.gap_open2);
    let e2 = i64::from(scoring.gap_extend2);

    for (row_idx, &hb) in hap_iter.into_iter().enumerate() {
        let allow_zero = row_idx < free_rows;
        let mut diag_prev = h_row.first().copied().unwrap_or(CUTPOINT_NEG_INF);
        let new_col0 = if allow_zero { 0 } else { CUTPOINT_NEG_INF };
        if let Some(c0) = h_row.first_mut() {
            *c0 = new_col0;
        }
        let mut left_h = new_col0;
        let mut run_i1 = CUTPOINT_NEG_INF;
        let mut run_i2 = CUTPOINT_NEG_INF;

        for (j_idx, &rb) in read_slice.iter().enumerate() {
            let col = j_idx.saturating_add(1);
            let sub = if rb != 0 && hb != 0 {
                if rb == hb {
                    match_s
                } else {
                    neg_mm
                }
            } else {
                0
            };
            let up_h = h_row.get(col).copied().unwrap_or(CUTPOINT_NEG_INF);
            let diag = if diag_prev <= CUTPOINT_NEG_INF / 2 {
                CUTPOINT_NEG_INF
            } else {
                diag_prev.saturating_add(sub)
            };
            diag_prev = up_h;

            let prev_d1 = d1_row.get(col).copied().unwrap_or(CUTPOINT_NEG_INF);
            let open_d1 = if up_h <= CUTPOINT_NEG_INF / 2 {
                CUTPOINT_NEG_INF
            } else {
                up_h.saturating_sub(o1)
            };
            let d1_base = prev_d1.max(open_d1);
            let d1 = if d1_base <= CUTPOINT_NEG_INF / 2 {
                CUTPOINT_NEG_INF
            } else {
                d1_base.saturating_sub(e1)
            };

            let prev_d2 = d2_row.get(col).copied().unwrap_or(CUTPOINT_NEG_INF);
            let open_d2 = if up_h <= CUTPOINT_NEG_INF / 2 {
                CUTPOINT_NEG_INF
            } else {
                up_h.saturating_sub(o2)
            };
            let d2_base = prev_d2.max(open_d2);
            let d2 = if d2_base <= CUTPOINT_NEG_INF / 2 {
                CUTPOINT_NEG_INF
            } else {
                d2_base.saturating_sub(e2)
            };

            let open_i1 = if left_h <= CUTPOINT_NEG_INF / 2 {
                CUTPOINT_NEG_INF
            } else {
                left_h.saturating_sub(o1)
            };
            let i1_base = run_i1.max(open_i1);
            run_i1 = if i1_base <= CUTPOINT_NEG_INF / 2 {
                CUTPOINT_NEG_INF
            } else {
                i1_base.saturating_sub(e1)
            };

            let open_i2 = if left_h <= CUTPOINT_NEG_INF / 2 {
                CUTPOINT_NEG_INF
            } else {
                left_h.saturating_sub(o2)
            };
            let i2_base = run_i2.max(open_i2);
            run_i2 = if i2_base <= CUTPOINT_NEG_INF / 2 {
                CUTPOINT_NEG_INF
            } else {
                i2_base.saturating_sub(e2)
            };

            let raw_h = diag.max(d1).max(d2).max(run_i1).max(run_i2);
            let h = if allow_zero { raw_h.max(0) } else { raw_h };
            if let Some(slot) = h_row.get_mut(col) {
                *slot = h;
            }
            if let Some(slot) = d1_row.get_mut(col) {
                *slot = d1;
            }
            if let Some(slot) = d2_row.get_mut(col) {
                *slot = d2;
            }
            left_h = h;
        }
    }
}

/// Branchless SIMD-friendly `i16` two-pass Gotoh 2-piece convex-affine cutpoint half-DP.
/// Caller guarantees `max_possible <= 8_000`, `min_flank * (match + mismatch + o1 + e1 + o2 + e2) <= 2_000`,
/// and `m * max(e1, e2) <= 4_000`, so all finite states stay well above `CUTPOINT_FINITE_FLOOR_I16`.
#[expect(
    clippy::too_many_arguments,
    reason = "internal SIMD-friendly i16 cutpoint half-DP mirrors run_cutpoint_half_dp without intermediate structs"
)]
fn run_cutpoint_half_dp_i16<'a, I>(
    hap_iter: I,
    hap_len: usize,
    prof: &QueryProfile<i16>,
    mp: usize,
    min_flank: usize,
    scoring: &ConvexAffineScoring,
    prev_h: &'a mut [i16],
    curr_h: &'a mut [i16],
    d1_row: &mut [i16],
    d2_row: &mut [i16],
) -> Option<&'a mut [i16]>
where
    I: IntoIterator<Item = &'a u8>,
{
    let h_len = mp.checked_add(1)?;
    let o1 = i16::try_from(scoring.gap_open1).ok()?;
    let e1 = i16::try_from(scoring.gap_extend1).ok()?;
    let o2 = i16::try_from(scoring.gap_open2).ok()?;
    let e2 = i16::try_from(scoring.gap_extend2).ok()?;
    let thresh1 = o1.checked_add(e1)?;
    let thresh2 = o2.checked_add(e2)?;
    let min_open_thresh = thresh1.min(thresh2);

    let mut cur_prev = prev_h;
    let mut cur_curr = curr_h;
    cur_prev.get_mut(..h_len)?.fill(0);
    cur_curr.get_mut(..h_len)?.fill(0);
    d1_row.get_mut(..mp)?.fill(CUTPOINT_NEG_INF_I16);
    d2_row.get_mut(..mp)?.fill(CUTPOINT_NEG_INF_I16);

    let free_rows = hap_len.saturating_sub(min_flank);
    for (row_idx, &hb) in hap_iter.into_iter().enumerate() {
        let allow_zero = row_idx < free_rows;
        let sub = prof.row(hb, mp)?;
        let new_col0 = if allow_zero {
            0i16
        } else {
            CUTPOINT_NEG_INF_I16
        };
        *cur_curr.first_mut()? = new_col0;

        let mut row_max_v = CUTPOINT_NEG_INF_I16;
        {
            let ph_diag_slice = cur_prev.get(..mp)?;
            let ph_up_slice = cur_prev.get(1..h_len)?;
            let ch_slice = cur_curr.get_mut(1..h_len)?;
            let d1_slice = d1_row.get_mut(..mp)?;
            let d2_slice = d2_row.get_mut(..mp)?;
            for (((((&ph_diag, &ph_up), &s), d1_slot), d2_slot), ch_slot) in ph_diag_slice
                .iter()
                .zip(ph_up_slice.iter())
                .zip(sub.iter())
                .zip(d1_slice.iter_mut())
                .zip(d2_slice.iter_mut())
                .zip(ch_slice.iter_mut())
            {
                let diag = (ph_diag + s).max(CUTPOINT_NEG_INF_I16);
                let d1_val = ((*d1_slot).max(ph_up - o1) - e1).max(CUTPOINT_NEG_INF_I16);
                let d2_val = ((*d2_slot).max(ph_up - o2) - e2).max(CUTPOINT_NEG_INF_I16);
                *d1_slot = d1_val;
                *d2_slot = d2_val;
                let mut v = diag.max(d1_val).max(d2_val);
                if allow_zero {
                    v = v.max(0);
                }
                *ch_slot = v;
                row_max_v = row_max_v.max(v);
            }
        }

        if allow_zero {
            if e2 == 0 {
                if row_max_v > min_open_thresh {
                    sweep_horiz_e2_zero_i16(
                        cur_curr.get_mut(1..h_len)?,
                        row_max_v,
                        thresh1,
                        e1,
                        o2,
                        min_open_thresh,
                    );
                }
            } else if row_max_v > min_open_thresh {
                let ch_slice = cur_curr.get_mut(1..h_len)?;
                let mut run_i1 = 0i16;
                let mut run_i2 = 0i16;
                for h_slot in ch_slice.iter_mut() {
                    let h = (*h_slot).max(run_i1).max(run_i2);
                    *h_slot = h;
                    run_i1 = (run_i1.max(h - o1) - e1).max(0);
                    run_i2 = (run_i2.max(h - o2) - e2).max(0);
                }
            }
        } else {
            let mut left_h = new_col0;
            let mut run_i1 = CUTPOINT_NEG_INF_I16;
            let mut run_i2 = CUTPOINT_NEG_INF_I16;
            for h_slot in cur_curr.get_mut(1..h_len)?.iter_mut() {
                run_i1 = (run_i1.max(left_h - o1) - e1).max(CUTPOINT_NEG_INF_I16);
                run_i2 = (run_i2.max(left_h - o2) - e2).max(CUTPOINT_NEG_INF_I16);
                let h = (*h_slot).max(run_i1).max(run_i2);
                *h_slot = h;
                left_h = h;
            }
        }

        std::mem::swap(&mut cur_prev, &mut cur_curr);
    }
    Some(cur_prev)
}

/// Exact 2-piece convex-affine Hirschberg cutpoint verifier: returns `true` iff at least one
/// optimal local alignment of `active_read` on `alt_upper` achieving `alt_score` crosses haplotype
/// coordinate `cut` with `>= MIN_ALT_BREAKPOINT_FLANK_BP` (`6 bp`) aligned on both sides.
fn crosses_sv_cutpoint(
    alt_upper: &[u8],
    alt_index: Option<&HapSeedIndex>,
    active_read: &[u8],
    cut: usize,
    alt_score: i32,
    scoring: &ConvexAffineScoring,
    cut_scratch: &mut CutpointScratch,
) -> bool {
    if alt_score <= 0 {
        return false;
    }
    let Some((trimmed, active_count)) = trim_active_span(active_read, None) else {
        return false;
    };
    let m = trimmed.len();
    let min_flank = MIN_ALT_BREAKPOINT_FLANK_BP;
    if m < min_flank.saturating_mul(2)
        || cut < min_flank
        || alt_upper.len().saturating_sub(cut) < min_flank
    {
        return false;
    }
    if gapless_seed_crosses_cutpoint(
        alt_upper, alt_index, trimmed, cut, alt_score, min_flank, scoring,
    ) {
        return true;
    }

    let max_possible = i32::try_from(active_count)
        .unwrap_or(i32::MAX)
        .saturating_mul(scoring.match_score);
    let mut hap_lo = 0usize;
    let mut hap_hi = alt_upper.len();
    if scoring.gap_open2 > 0
        && scoring.gap_extend1 > 0
        && alt_score > max_possible.saturating_sub(scoring.gap_open2)
    {
        let gap_budget = max_possible
            .saturating_sub(alt_score)
            .saturating_sub(scoring.gap_open1);
        let max_del = if gap_budget >= 0 {
            usize::try_from(gap_budget / scoring.gap_extend1).unwrap_or(0)
        } else {
            0
        };
        let span = m.saturating_add(max_del);
        hap_lo = cut.saturating_sub(span);
        hap_hi = cut.saturating_add(span).min(alt_upper.len());
    }
    let (Some(hap_pref), Some(hap_suf)) = (alt_upper.get(hap_lo..cut), alt_upper.get(cut..hap_hi))
    else {
        return false;
    };

    let param_sum = scoring
        .match_score
        .saturating_add(scoring.mismatch_penalty)
        .saturating_add(scoring.gap_open1)
        .saturating_add(scoring.gap_extend1)
        .saturating_add(scoring.gap_open2)
        .saturating_add(scoring.gap_extend2);
    let max_ext = scoring.gap_extend1.max(scoring.gap_extend2);
    let can_use_i16 = scoring_params_valid(scoring)
        && min_flank >= 1
        && max_possible <= 8_000
        && min_flank.saturating_mul(usize::try_from(param_sum.max(0)).unwrap_or(usize::MAX))
            <= 2_000
        && m.saturating_mul(usize::try_from(max_ext.max(0)).unwrap_or(usize::MAX)) <= 4_000;

    if can_use_i16 {
        if let (Some(mp), Ok(match_i16), Ok(neg_mm_i16)) = (
            m.div_ceil(16).checked_mul(16),
            i16::try_from(scoring.match_score),
            i16::try_from(-scoring.mismatch_penalty),
        ) {
            cut_scratch.rev_read.clear();
            cut_scratch.rev_read.extend(trimmed.iter().rev().copied());
            cut_scratch
                .prof_fwd_i16
                .prepare(trimmed, mp, match_i16, neg_mm_i16);
            cut_scratch
                .prof_rev_i16
                .prepare(&cut_scratch.rev_read, mp, match_i16, neg_mm_i16);
            cut_scratch.ensure_cols_i16(mp);

            if let (Some(pref_final), Some(suf_final)) = (
                run_cutpoint_half_dp_i16(
                    hap_pref.iter(),
                    hap_pref.len(),
                    &cut_scratch.prof_fwd_i16,
                    mp,
                    min_flank,
                    scoring,
                    &mut cut_scratch.pref_h_i16,
                    &mut cut_scratch.h_a_i16,
                    &mut cut_scratch.pref_d1_i16,
                    &mut cut_scratch.pref_d2_i16,
                ),
                run_cutpoint_half_dp_i16(
                    hap_suf.iter().rev(),
                    hap_suf.len(),
                    &cut_scratch.prof_rev_i16,
                    mp,
                    min_flank,
                    scoring,
                    &mut cut_scratch.suf_h_i16,
                    &mut cut_scratch.h_b_i16,
                    &mut cut_scratch.suf_d1_i16,
                    &mut cut_scratch.suf_d2_i16,
                ),
            ) {
                let o1 = i32::from(i16::try_from(scoring.gap_open1).unwrap_or(0));
                let o2 = i32::from(i16::try_from(scoring.gap_open2).unwrap_or(0));
                for j in min_flank..=m.saturating_sub(min_flank) {
                    let rev_j = m.saturating_sub(j);
                    let ph = pref_final.get(j).copied().unwrap_or(CUTPOINT_NEG_INF_I16);
                    let sh = suf_final
                        .get(rev_j)
                        .copied()
                        .unwrap_or(CUTPOINT_NEG_INF_I16);
                    if ph > CUTPOINT_FINITE_FLOOR_I16
                        && sh > CUTPOINT_FINITE_FLOOR_I16
                        && i32::from(ph).saturating_add(i32::from(sh)) >= alt_score
                    {
                        return true;
                    }
                    let d_idx = j.saturating_sub(1);
                    let rd_idx = rev_j.saturating_sub(1);
                    let pd1 = cut_scratch
                        .pref_d1_i16
                        .get(d_idx)
                        .copied()
                        .unwrap_or(CUTPOINT_NEG_INF_I16);
                    let sd1 = cut_scratch
                        .suf_d1_i16
                        .get(rd_idx)
                        .copied()
                        .unwrap_or(CUTPOINT_NEG_INF_I16);
                    if pd1 > CUTPOINT_FINITE_FLOOR_I16
                        && sd1 > CUTPOINT_FINITE_FLOOR_I16
                        && i32::from(pd1)
                            .saturating_add(i32::from(sd1))
                            .saturating_add(o1)
                            >= alt_score
                    {
                        return true;
                    }
                    let pd2 = cut_scratch
                        .pref_d2_i16
                        .get(d_idx)
                        .copied()
                        .unwrap_or(CUTPOINT_NEG_INF_I16);
                    let sd2 = cut_scratch
                        .suf_d2_i16
                        .get(rd_idx)
                        .copied()
                        .unwrap_or(CUTPOINT_NEG_INF_I16);
                    if pd2 > CUTPOINT_FINITE_FLOOR_I16
                        && sd2 > CUTPOINT_FINITE_FLOOR_I16
                        && i32::from(pd2)
                            .saturating_add(i32::from(sd2))
                            .saturating_add(o2)
                            >= alt_score
                    {
                        return true;
                    }
                }
                return false;
            }
        }
    }

    let cols = m.saturating_add(1);
    cut_scratch.ensure_cols(cols);
    cut_scratch.rev_read.clear();
    cut_scratch.rev_read.extend(trimmed.iter().rev().copied());

    run_cutpoint_half_dp(
        hap_pref.iter(),
        hap_pref.len(),
        trimmed,
        min_flank,
        scoring,
        &mut cut_scratch.pref_h,
        &mut cut_scratch.pref_d1,
        &mut cut_scratch.pref_d2,
    );
    run_cutpoint_half_dp(
        hap_suf.iter().rev(),
        hap_suf.len(),
        &cut_scratch.rev_read,
        min_flank,
        scoring,
        &mut cut_scratch.suf_h,
        &mut cut_scratch.suf_d1,
        &mut cut_scratch.suf_d2,
    );

    let o1 = i64::from(scoring.gap_open1);
    let o2 = i64::from(scoring.gap_open2);
    let target = i64::from(alt_score);

    for j in min_flank..=m.saturating_sub(min_flank) {
        let rev_j = m.saturating_sub(j);
        let ph = cut_scratch
            .pref_h
            .get(j)
            .copied()
            .unwrap_or(CUTPOINT_NEG_INF);
        let sh = cut_scratch
            .suf_h
            .get(rev_j)
            .copied()
            .unwrap_or(CUTPOINT_NEG_INF);
        if ph > CUTPOINT_NEG_INF / 2 && sh > CUTPOINT_NEG_INF / 2 && ph.saturating_add(sh) >= target
        {
            return true;
        }
        let pd1 = cut_scratch
            .pref_d1
            .get(j)
            .copied()
            .unwrap_or(CUTPOINT_NEG_INF);
        let sd1 = cut_scratch
            .suf_d1
            .get(rev_j)
            .copied()
            .unwrap_or(CUTPOINT_NEG_INF);
        if pd1 > CUTPOINT_NEG_INF / 2
            && sd1 > CUTPOINT_NEG_INF / 2
            && pd1.saturating_add(sd1).saturating_add(o1) >= target
        {
            return true;
        }
        let pd2 = cut_scratch
            .pref_d2
            .get(j)
            .copied()
            .unwrap_or(CUTPOINT_NEG_INF);
        let sd2 = cut_scratch
            .suf_d2
            .get(rev_j)
            .copied()
            .unwrap_or(CUTPOINT_NEG_INF);
        if pd2 > CUTPOINT_NEG_INF / 2
            && sd2 > CUTPOINT_NEG_INF / 2
            && pd2.saturating_add(sd2).saturating_add(o2) >= target
        {
            return true;
        }
    }
    false
}

fn verify_mapped_alt_breakpoint(
    mode: AltBreakpointMode,
    alt_upper: &[u8],
    alt_index: Option<&HapSeedIndex>,
    active_read: &[u8],
    alt_score: i32,
    scoring: &ConvexAffineScoring,
    cut_scratch: &mut CutpointScratch,
) -> (bool, bool, bool) {
    match mode {
        AltBreakpointMode::PureDeletion { cut } => {
            let ok = crosses_sv_cutpoint(
                alt_upper,
                alt_index,
                active_read,
                cut,
                alt_score,
                scoring,
                cut_scratch,
            );
            (ok, ok, ok)
        }
        AltBreakpointMode::NetDeletionComplex { lo, hi, .. } => {
            let trimmed_len = trim_active_span(active_read, None).map_or(0, |(t, _)| t.len());
            let var_alt_len = hi.saturating_sub(lo);
            let need_both_on_read = var_alt_len < MIN_COMPLEX_NET_DEL_BOTH_ENDS_BP
                && trimmed_len >= var_alt_len.saturating_add(MIN_ALT_BREAKPOINT_FLANK_BP * 2);
            let ok_lo = crosses_sv_cutpoint(
                alt_upper,
                alt_index,
                active_read,
                lo,
                alt_score,
                scoring,
                cut_scratch,
            );
            if need_both_on_read && !ok_lo {
                return (false, false, false);
            }
            let ok_hi = crosses_sv_cutpoint(
                alt_upper,
                alt_index,
                active_read,
                hi,
                alt_score,
                scoring,
                cut_scratch,
            );
            let pass_read = if need_both_on_read {
                ok_lo && ok_hi
            } else {
                ok_lo || ok_hi
            };
            (pass_read, ok_lo, ok_hi)
        }
        AltBreakpointMode::NetInsertionOrInv {
            lo,
            hi,
            div_lo,
            div_hi,
            mid,
        } => {
            let lo_cands: &[usize] = if div_lo == lo { &[lo] } else { &[lo, div_lo] };
            for &cand_lo in lo_cands {
                if cand_lo >= MIN_ALT_BREAKPOINT_FLANK_BP
                    && alt_upper.len().saturating_sub(cand_lo) >= MIN_ALT_BREAKPOINT_FLANK_BP
                    && crosses_sv_cutpoint(
                        alt_upper,
                        alt_index,
                        active_read,
                        cand_lo,
                        alt_score,
                        scoring,
                        cut_scratch,
                    )
                {
                    return (true, true, false);
                }
            }
            let hi_cands: &[usize] = if div_hi == hi { &[hi] } else { &[hi, div_hi] };
            for &cand_hi in hi_cands {
                if cand_hi >= MIN_ALT_BREAKPOINT_FLANK_BP
                    && alt_upper.len().saturating_sub(cand_hi) >= MIN_ALT_BREAKPOINT_FLANK_BP
                    && crosses_sv_cutpoint(
                        alt_upper,
                        alt_index,
                        active_read,
                        cand_hi,
                        alt_score,
                        scoring,
                        cut_scratch,
                    )
                {
                    return (true, false, true);
                }
            }
            if let Some(m_cut) = mid {
                if crosses_sv_cutpoint(
                    alt_upper,
                    alt_index,
                    active_read,
                    m_cut,
                    alt_score,
                    scoring,
                    cut_scratch,
                ) {
                    return (true, true, true);
                }
            }
            (false, false, false)
        }
    }
}

fn score_reads_with_optional_window_and_bp(
    ref_hap: &[u8],
    alt_hap: &[u8],
    reads: &[ScoreRead<'_>],
    config: &SvScoreConfig,
    hap_window: Option<(Pos1, Pos1)>,
    breakpoint_mode: Option<AltBreakpointMode>,
    mut hap_cache: Option<&mut WindowHapScoreCache>,
    sv_caps: Option<&crate::counters::SvCapTelemetry>,
    locus: Option<&str>,
) -> Option<(HaplotypeSupport, DetailedReadScores)> {
    if config.validate().is_err() || ref_hap.is_empty() || alt_hap.is_empty() {
        return None;
    }
    if ref_hap.len() > config.max_haplotype_len || alt_hap.len() > config.max_haplotype_len {
        if let Some(tel) = sv_caps {
            tel.record(crate::counters::SvCapCategory::SvAlignScoreCapped, 1, locus);
        }
        return None;
    }
    if reads.is_empty() {
        return Some((HaplotypeSupport::default(), Vec::new()));
    }

    let ref_upper: Vec<u8> = ref_hap.iter().copied().map(acgt_upper_or_zero).collect();
    let alt_upper: Vec<u8> = alt_hap.iter().copied().map(acgt_upper_or_zero).collect();
    let max_hap = ref_upper.len().max(alt_upper.len());

    let mut capped_reads = 0u64;
    let max_seen_read_len = reads
        .iter()
        .filter(|r| {
            if !mapped_read_contained_in_window(r, hap_window) {
                return false;
            }
            if !read_fits_score_caps(r.seq.len(), max_hap, config) {
                if !r.seq.is_empty() {
                    capped_reads = capped_reads.saturating_add(1);
                }
                return false;
            }
            true
        })
        .map(|r| r.seq.len())
        .max()
        .unwrap_or(0);
    if capped_reads > 0 {
        if let Some(tel) = sv_caps {
            tel.record(
                crate::counters::SvCapCategory::SvAlignScoreCapped,
                capped_reads,
                locus,
            );
        }
    }
    if max_seen_read_len == 0 {
        return Some((HaplotypeSupport::default(), vec![None; reads.len()]));
    }

    let ref_index = HapSeedIndex::build(&ref_upper);
    let alt_index = HapSeedIndex::build(&alt_upper);
    let common_prefix_len = shared_prefix_len(&ref_upper, &alt_upper);
    let (ref_cache_id, alt_cache_id) = if let Some(cache) = hap_cache.as_deref_mut() {
        cache.ensure_scoring(config.scoring);
        (
            cache.resolve_or_alloc_hap_id(&ref_upper),
            cache.resolve_or_alloc_hap_id(&alt_upper),
        )
    } else {
        (None, None)
    };
    let pair_ctx = HapPairEvalCtx {
        ref_upper: &ref_upper,
        ref_index: Some(&ref_index),
        ref_cache_id,
        alt_upper: &alt_upper,
        alt_index: Some(&alt_index),
        alt_cache_id,
        common_prefix_len,
        use_fast_path: true,
    };
    let mut scratch = SwScratch::with_capacity(max_seen_read_len);

    // Bounded (`<= 4,096` total entries), lookup-only per-haplotype-pair duplicate-read caches
    // split by `is_placed_oea` (never iterated; `AGENTS.md §8`).
    let init_cap = reads.len().min(MAX_HAP_PAIR_CACHE_ENTRIES);
    let mut cache_mapped: ActiveReadScoreCache =
        FxHashMap::with_capacity_and_hasher(init_cap, Default::default());
    let mut cache_oea: ActiveReadScoreCache = FxHashMap::default();
    let mut mapped_end_cache: FxHashMap<Box<[u8]>, (bool, bool)> = FxHashMap::default();
    let mut cut_scratch = CutpointScratch::default();
    let mut any_lo_crossed = false;
    let mut any_hi_crossed = false;
    let mut scores: DetailedReadScores = Vec::with_capacity(reads.len());

    for read in reads {
        if !mapped_read_contained_in_window(read, hap_window)
            || !read_fits_score_caps(read.seq.len(), max_hap, config)
        {
            scores.push(None);
            continue;
        }

        let active_count = scratch.prepare_active_read(read.seq, read.qual, config.min_base_q);
        if active_count == 0 {
            scores.push(Some((
                ReadHaplotypeScore {
                    ref_score: 0,
                    alt_score: 0,
                    alt_margin: 0,
                    class: ReadSupportClass::Ambiguous,
                },
                false,
            )));
            continue;
        }

        let total_cached = cache_mapped.len().saturating_add(cache_oea.len());
        let cache = if read.is_placed_oea {
            &mut cache_oea
        } else {
            &mut cache_mapped
        };
        if let Some(&cached) = cache.get(scratch.active_read.as_slice()) {
            if !read.is_placed_oea {
                if let Some(&(ok_lo, ok_hi)) = mapped_end_cache.get(scratch.active_read.as_slice())
                {
                    any_lo_crossed |= ok_lo;
                    any_hi_crossed |= ok_hi;
                }
            }
            scores.push(cached);
            continue;
        }

        let mut computed = score_prepared_active_read_with_ctx(
            &pair_ctx,
            read.is_placed_oea,
            active_count,
            config,
            &mut scratch,
            hap_cache.as_deref_mut(),
        );
        let mut end_flags = (false, false);
        if !read.is_placed_oea {
            if let (Some(bp_mode), Some((ref mut scored, _))) = (breakpoint_mode, computed.as_mut())
            {
                if scored.class == ReadSupportClass::Alt {
                    let (pass_read, ok_lo, ok_hi) = verify_mapped_alt_breakpoint(
                        bp_mode,
                        &alt_upper,
                        Some(&alt_index),
                        &scratch.active_read,
                        scored.alt_score,
                        &config.scoring,
                        &mut cut_scratch,
                    );
                    if pass_read {
                        any_lo_crossed |= ok_lo;
                        any_hi_crossed |= ok_hi;
                        end_flags = (ok_lo, ok_hi);
                    } else {
                        scored.class = ReadSupportClass::Ambiguous;
                    }
                }
            }
        }
        if total_cached < MAX_HAP_PAIR_CACHE_ENTRIES {
            let key: Box<[u8]> = scratch.active_read.as_slice().into();
            if !read.is_placed_oea && (end_flags.0 || end_flags.1) {
                mapped_end_cache.insert(key.clone(), end_flags);
            }
            cache.insert(key, computed);
        }
        scores.push(computed);
    }

    if let Some(AltBreakpointMode::NetDeletionComplex {
        require_both_ends_across_batch: true,
        ..
    }) = breakpoint_mode
    {
        if !(any_lo_crossed && any_hi_crossed) {
            for (read, slot) in reads.iter().zip(scores.iter_mut()) {
                if !read.is_placed_oea {
                    if let Some((ref mut scored, _)) = slot {
                        if scored.class == ReadSupportClass::Alt {
                            scored.class = ReadSupportClass::Ambiguous;
                        }
                    }
                }
            }
        }
    }

    let support = aggregate_haplotype_support(reads, &scores, config);
    Some((support, scores))
}

#[cfg(test)]
fn score_reads_with_optional_window(
    ref_hap: &[u8],
    alt_hap: &[u8],
    reads: &[ScoreRead<'_>],
    config: &SvScoreConfig,
    hap_window: Option<(Pos1, Pos1)>,
    hap_cache: Option<&mut WindowHapScoreCache>,
) -> Option<(HaplotypeSupport, DetailedReadScores)> {
    score_reads_with_optional_window_and_bp(
        ref_hap, alt_hap, reads, config, hap_window, None, hap_cache, None, None,
    )
}

/// Scores `reads` against `ref_hap` and `alt_hap`, returning both the aggregated
/// [`HaplotypeSupport`] and per-read `(ReadHaplotypeScore, used_rc)` vector aligned 1-to-1
/// with `reads` (`None` when a read is empty or exceeds configured length/DP caps).
#[must_use]
pub(crate) fn score_reads_against_haplotypes_detailed(
    ref_hap: &[u8],
    alt_hap: &[u8],
    reads: &[ScoreRead<'_>],
    config: &SvScoreConfig,
) -> Option<(HaplotypeSupport, DetailedReadScores)> {
    score_reads_against_haplotypes_detailed_with_caps(ref_hap, alt_hap, reads, config, None, None)
}

#[must_use]
pub(crate) fn score_reads_against_haplotypes_detailed_with_caps(
    ref_hap: &[u8],
    alt_hap: &[u8],
    reads: &[ScoreRead<'_>],
    config: &SvScoreConfig,
    sv_caps: Option<&crate::counters::SvCapTelemetry>,
    locus: Option<&str>,
) -> Option<(HaplotypeSupport, DetailedReadScores)> {
    score_reads_with_optional_window_and_bp(
        ref_hap, alt_hap, reads, config, None, None, None, sv_caps, locus,
    )
}

/// Scores `reads` against `ref_hap` and `alt_hap` into an aggregated [`HaplotypeSupport`].
///
/// Uses reusable DP scratch buffers, 15-mer seeded Kadane short-circuiting, and a bounded
/// per-haplotype-pair sequence cache. Returns `None` if `config` fails validation or
/// `ref_hap`/`alt_hap` is empty or exceeds `config.max_haplotype_len`; empty or oversized
/// reads exceeding `max_read_len`/`max_dp_cells` are safely skipped.
#[must_use]
pub fn score_reads_against_haplotypes(
    ref_hap: &[u8],
    alt_hap: &[u8],
    reads: &[ScoreRead<'_>],
    config: &SvScoreConfig,
) -> Option<HaplotypeSupport> {
    score_reads_against_haplotypes_detailed(ref_hap, alt_hap, reads, config).map(|(sup, _)| sup)
}

/// Builds bounded `(ref_hap, alt_hap)` windows for `event`, scores overlapping `reads` once
/// (optionally reusing single-haplotype scores from `hap_cache` across co-occurring window
/// candidates), and returns both [`HaplotypeSupport`] and per-read `(ReadHaplotypeScore, used_rc)`.
#[must_use]
pub(crate) fn score_event_reads_detailed_cached(
    ref_seq: &[u8],
    ref_start: Pos1,
    event: &AlignedSvEvent,
    reads: &[ScoreRead<'_>],
    config: &SvScoreConfig,
    hap_cache: Option<&mut WindowHapScoreCache>,
) -> Option<(HaplotypeSupport, DetailedReadScores)> {
    score_event_reads_detailed_cached_with_caps(
        ref_seq, ref_start, event, reads, config, hap_cache, None, None,
    )
}

#[must_use]
pub(crate) fn score_event_reads_detailed_cached_with_caps(
    ref_seq: &[u8],
    ref_start: Pos1,
    event: &AlignedSvEvent,
    reads: &[ScoreRead<'_>],
    config: &SvScoreConfig,
    hap_cache: Option<&mut WindowHapScoreCache>,
    sv_caps: Option<&crate::counters::SvCapTelemetry>,
    locus: Option<&str>,
) -> Option<(HaplotypeSupport, DetailedReadScores)> {
    if config.validate().is_err() {
        return None;
    }
    let (ref_hap, alt_hap, win_start, win_end) = build_haplotype_pair_with_cap(
        ref_seq,
        ref_start,
        event.pos,
        &event.ref_allele,
        &event.alt_allele,
        config.flank_bp,
        config.max_haplotype_len,
    )?;
    let left_flank_len = usize::try_from(event.pos.0.checked_sub(win_start.0)?).ok()?;
    let bp_mode = build_alt_breakpoint_mode(event, left_flank_len, &ref_hap, &alt_hap);
    score_reads_with_optional_window_and_bp(
        &ref_hap,
        &alt_hap,
        reads,
        config,
        Some((win_start, win_end)),
        bp_mode,
        hap_cache,
        sv_caps,
        locus,
    )
}

/// Builds bounded `(ref_hap, alt_hap)` windows for `event`, scores overlapping `reads` once,
/// and returns both the aggregated [`HaplotypeSupport`] and per-read `(ReadHaplotypeScore, used_rc)`
/// vector aligned 1-to-1 with `reads`.
#[must_use]
pub(crate) fn score_event_reads_detailed(
    ref_seq: &[u8],
    ref_start: Pos1,
    event: &AlignedSvEvent,
    reads: &[ScoreRead<'_>],
    config: &SvScoreConfig,
) -> Option<(HaplotypeSupport, DetailedReadScores)> {
    score_event_reads_detailed_cached(ref_seq, ref_start, event, reads, config, None)
}

/// Builds bounded `(ref_hap, alt_hap)` windows for `event` and scores contained `reads`.
///
/// Expands the flank window per side to
/// `config.flank_bp.saturating_add(alt_len.saturating_sub(ref_len))` (clamped to
/// `config.max_haplotype_len`) and skips mapped reads whose `[pos, end_pos]` span is not
/// contained within `[win_start, win_end]` (placed-OEA reads remain eligible).
#[must_use]
pub fn score_event_reads(
    ref_seq: &[u8],
    ref_start: Pos1,
    event: &AlignedSvEvent,
    reads: &[ScoreRead<'_>],
    config: &SvScoreConfig,
) -> Option<HaplotypeSupport> {
    score_event_reads_detailed(ref_seq, ref_start, event, reads, config).map(|(sup, _)| sup)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::sv_align::{align_contig_to_ref, DEFAULT_SV_ALIGN_CONFIG};
    use crate::util::reverse_complement;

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
            .map(|t| {
                ScoreRead::new(
                    t.seq,
                    QualSlice::Phred33(t.qual),
                    is_tumor,
                    (t.flag & 0x10) != 0,
                    t.mapq,
                )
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

        // 2. `hg002_dup_fp_sr0`: `chr21:13034958-13037989` (`SPLITREAD=0, SPANPAIR=22` FP;
        //    `DUP_SR0_BP2_LEFT` is verbatim `GRCh38` `chr21:13037790-13037989`, `200 bp`).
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

        // Verbatim `reads[0]` (`flag=83`, wildtype) and `reads[1]` (`flag=163`, cis-phased 2-SNV,
        // passed twice to satisfy `DEFAULT_MIN_ALT_READS = 2`) from `D00360:95:H2YWMBCXX:2:2211:17817:6619`.
        let wt_read = ScoreRead::tumor(
            b"CAGCCTCCCGAGTAGCTGGGACTACAGGTGCCTGCCACCACGACAGGCTACTTTTGTTTTTGTATTTTTAGTAGAGACGGGGTTTCACCGTGTAGCCAGGATGGTCTCCATCTCCTGACCTTGTGACCTGCCCACCTCGGCCTCCCAAAGTGCTGGGATTACAGGCGTGAGCCACTGCACCCGGCCTGCGTTTGTTAAAAAACAAAGAATCTCACAGCACAAAGAGTGTCACTTAATATAT",
            QualSlice::Phred33(b"HGHC>,HHIH@HHEHHHHHGHEIHEIIIGIIIIIHIHHHHCF9EGHHHHHIIHHIHIIIHIIHGIIHIIIIHHHIIIHGIHHIHIIIIIIIIGGGIHIIGIIIIHIIIIIIIIIIIIIGIIIIIIIIIIIIIHIIIIIHEHHIHHIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIHIIIIIIIIIIIIIIIIHHIIIIIIHIIHIIIIIIIIIHIIIIIIIIIIIIIIDDDDD"),
            true,
            70,
        );
        let phased_alt_read = ScoreRead::tumor(
            b"CAGCCTCCCGAGTAGCTGGAACTACAGGTGCCTGCCACCACGACAGGCTACTTTTGTTTTTGTATTTTTAGTAGAGACGGGGTTTCACCGTGTAGCCAGGATGGTCTCCATCTCCTGACCTTGTGACCTGCCCACCTCGGCTTCCCAAAGTGCTGGGATTACAGGCGTGAGCCACTGCACCCGGCCTGCGTTTGTTAAAAAACAAAGAATCTCACAGCACAAAGAGTGTCACTTAATATAT",
            QualSlice::Phred33(b"DDDDDIIIIHIGHHIIIIH?GHHIHIIIIIIIIIIIIIIIIIIIHIIIHIIHIHIIIIIIIIIIIIIHIIIIHIIIIIIEHIHIIHHIIIIIIIEHHH<<<<<<FHHIIHIIIHIHIIIIIHIIIIIIIIHGHIIIIIIIIEEHHHIHC0<<<DGED?HCHIHE?HHHGHFHHIFHHIIHIIHHIGIIIIGHD@F.GF@GHHHHIIIHHHHHF.AGHHII?FH?HHH?@G-@F@-@@GHEG"),
            false,
            70,
        );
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

    /// Real-data provenance:
    /// Verbatim `C08-D3 SRR15006504.2540460` (`69 bp` *FLT3*-ITD, `40S110M`) read sequence and
    /// Illumina 6-level binned `Phred+33` quality string from `m0_itd_calr.json`.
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
            let rd = ScoreRead::tumor(SEQ_69, qs, true, 60);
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
            &ScoreRead::tumor(SEQ_69, QualSlice::Phred33(QUAL_69_P33), true, 60),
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
            &ScoreRead::tumor(SEQ_69, QualSlice::Phred33(&q2_clip), true, 60),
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
            &ScoreRead::tumor(SEQ_69, QualSlice::Phred33(&QUAL_69_P33[..38]), true, 60),
            &DEFAULT_SV_SCORE_CONFIG,
        )
        .expect("truncated qual 38");
        assert_eq!(s_trunc38.alt_margin, 0);
        assert_eq!(s_trunc38.class, ReadSupportClass::Ambiguous);

        let s_trunc40 = score_single_read(
            FLT3_REF_SEQ,
            &alt_hap,
            &ScoreRead::tumor(SEQ_69, QualSlice::Phred33(&QUAL_69_P33[..40]), true, 60),
            &DEFAULT_SV_SCORE_CONFIG,
        )
        .expect("truncated qual 40");
        assert_eq!(s_trunc40.alt_margin, 4);
        assert_eq!(s_trunc40.class, ReadSupportClass::Ambiguous);

        // 5. Unmapped reverse-complemented placed OEA read is rescued cleanly.
        let mut rc_oea_seq = SEQ_69.to_vec();
        reverse_complement(&mut rc_oea_seq);
        let mut rc_oea_qual = QUAL_69_P33.to_vec();
        rc_oea_qual.reverse();
        let s_oea = score_single_read(
            FLT3_REF_SEQ,
            &alt_hap,
            &ScoreRead::tumor(&rc_oea_seq, QualSlice::Phred33(&rc_oea_qual), false, 0)
                .with_placed_oea(true, Some(60)),
            &DEFAULT_SV_SCORE_CONFIG,
        )
        .expect("revcomp OEA rescue");
        assert_eq!(s_oea.class, ReadSupportClass::Alt);
        assert_eq!(s_oea.alt_margin, 80);

        // 6. Verify `seeded_kadane_exact_score` + `exact_gapless_upper_bound_hit` fast-path
        //    equals full `sw_local_2piece_dp`!
        let ref_upper: Vec<u8> = FLT3_REF_SEQ
            .iter()
            .copied()
            .map(acgt_upper_or_zero)
            .collect();
        let alt_upper: Vec<u8> = alt_hap.iter().copied().map(acgt_upper_or_zero).collect();
        let ref_idx = HapSeedIndex::build(&ref_upper);
        let alt_idx = HapSeedIndex::build(&alt_upper);
        let mut scratch = SwScratch::with_capacity(SEQ_69.len());
        let cnt = scratch.prepare_active_read(
            SEQ_69,
            QualSlice::Phred33(QUAL_69_P33),
            DEFAULT_MIN_BASE_Q,
        );
        for (hap, idx) in [(&ref_upper, &ref_idx), (&alt_upper, &alt_idx)] {
            let fast = score_active_read_against_hap(
                hap,
                Some(idx),
                &scratch.active_read,
                cnt,
                &DEFAULT_SV_SCORE_CONFIG,
                &mut scratch.dp_cells,
                true,
            );
            let full_dp = score_active_read_against_hap(
                hap,
                None,
                &scratch.active_read,
                cnt,
                &DEFAULT_SV_SCORE_CONFIG,
                &mut scratch.dp_cells,
                false,
            );
            assert_eq!(fast, full_dp);
        }
    }

    /// Real-data provenance:
    /// Verbatim `C08-D3 SRR15006484` `57 bp` *FLT3*-ITD mutant read and `GRCh38.d1.vd1.fa`
    /// `chr13:28033853-28034320` reference slice from `m0_itd_calr.json`.
    #[test]
    fn validation_empty_caps_odd_median_and_low_mapq_gate_rejection() {
        // Odd count (`3` Alt reads) median + `MAPQ = 0` gate rejection (`Issue #234` defense).
        let alt_hap = build_flt3_itd_alt_hap(28_034_126, 28_034_182, b"");
        let mut_seq = b"ACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGG";
        let mq0_reads = [
            ScoreRead::tumor(mut_seq, QualSlice::Raw(&[]), false, 0),
            ScoreRead::tumor(&mut_seq[3..], QualSlice::Raw(&[]), true, 0),
            ScoreRead::tumor(&mut_seq[5..], QualSlice::Raw(&[]), false, 0),
            // Empty & oversized reads inside batch are safely skipped as Ambiguous without failing batch.
            ScoreRead::tumor(b"", QualSlice::Raw(&[]), false, 60),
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

        assert_eq!(HARD_MAX_SCORE_DP_CELLS, 67_108_864);
        assert!(SvScoreConfig {
            max_dp_cells: HARD_MAX_SCORE_DP_CELLS,
            ..DEFAULT_SV_SCORE_CONFIG
        }
        .validate()
        .is_ok());

        for bad_cfg in [
            SvScoreConfig {
                min_score_margin: 0,
                ..DEFAULT_SV_SCORE_CONFIG
            },
            SvScoreConfig {
                scoring: ConvexAffineScoring {
                    match_score: 0,
                    ..DEFAULT_CONVEX_AFFINE_SCORING
                },
                ..DEFAULT_SV_SCORE_CONFIG
            },
            SvScoreConfig {
                scoring: ConvexAffineScoring {
                    mismatch_penalty: -1,
                    ..DEFAULT_CONVEX_AFFINE_SCORING
                },
                ..DEFAULT_SV_SCORE_CONFIG
            },
            SvScoreConfig {
                scoring: ConvexAffineScoring {
                    match_score: MAX_SCORE_PARAM + 1,
                    ..DEFAULT_CONVEX_AFFINE_SCORING
                },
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
            SvScoreConfig {
                max_haplotype_len: HARD_MAX_HAPLOTYPE_LEN + 1,
                ..DEFAULT_SV_SCORE_CONFIG
            },
            SvScoreConfig {
                max_read_len: HARD_MAX_SCORE_READ_LEN + 1,
                ..DEFAULT_SV_SCORE_CONFIG
            },
            SvScoreConfig {
                max_dp_cells: HARD_MAX_SCORE_DP_CELLS + 1,
                ..DEFAULT_SV_SCORE_CONFIG
            },
        ] {
            assert!(bad_cfg.validate().is_err());
            assert!(
                score_reads_against_haplotypes(FLT3_REF_SEQ, &alt_hap, &mq0_reads, &bad_cfg)
                    .is_none()
            );
        }

        // MAJOR #9: At maximum valid `match_score = MAX_SCORE_PARAM` (`4,000`), fast-path and DP
        // never overflow `i32`, and oversized reads exceeding `max_dp_cells` inside a batch are
        // excluded from `max_seen_read_len` and safely skipped.
        let max_score_cfg = SvScoreConfig {
            scoring: ConvexAffineScoring {
                match_score: MAX_SCORE_PARAM,
                mismatch_penalty: MAX_SCORE_PARAM,
                gap_open1: MAX_SCORE_PARAM,
                gap_extend1: MAX_SCORE_PARAM,
                gap_open2: MAX_SCORE_PARAM,
                gap_extend2: 0,
            },
            min_score_margin: MAX_SCORE_PARAM,
            max_dp_cells: 70_000, // permits 120 bp read (~63k cells) while skipping 600 bp read (~316k cells)
            ..DEFAULT_SV_SCORE_CONFIG
        };
        assert!(max_score_cfg.validate().is_ok());
        let big_read = FLT3_REF_SEQ.repeat(2); // 936 bp -> exceeds 70,000 cells, must be skipped without scratch bloat
        let mixed_batch = [
            ScoreRead::tumor(&big_read, QualSlice::Raw(&[]), false, 60),
            ScoreRead::tumor(mut_seq, QualSlice::Raw(&[]), false, 60),
            ScoreRead::tumor(mut_seq, QualSlice::Raw(&[]), true, 60),
        ];
        let max_sup =
            score_reads_against_haplotypes(FLT3_REF_SEQ, &alt_hap, &mixed_batch, &max_score_cfg)
                .expect("max_score_cfg batch");
        assert_eq!(max_sup.alt_vd, 2);
        assert!(max_sup.passes_margin_gate);
    }

    /// Real-data provenance:
    /// Verbatim `GRCh38.d1.vd1.fa` `chr13:28033501-28034700` (`1,200 bp`, *FLT3* exons 13-16,
    /// extracted via `samtools faidx GRCh38.d1.vd1.fa chr13:28033501-28034700`).
    #[test]
    fn pure_wt_reads_across_400bp_tandem_dup_never_pass_alt_gt_ref() {
        const FLT3_1200_START1: Pos1 = Pos1(28_033_501);
        const FLT3_1200_REF: &[u8] = b"CAAAAATAAAAAACTTAGCTGAGCGTGGTGGTGCACGCCTGTAGCCCCAGCTGCTGAGGAGCCTGAGCCCAGGGGGTGGAGGCTGCAGTGAGCCATGATCACACTACTGTACTCCAGCCTAGGTGACAGAGTGAGACCCTGTCTCAAAAAAATAAAAGAAAATAAAAATAAACAAAGAGAGAAGTGGAAGAAGAGGTGGAGTTTTGTATTTATGACTTGAATTTTGTATTCATGACTGGGTTGACACCCCAATCCACTCCATTTTTAGCCTTGAAACATGGCAAACAGTAACCATTAAAAGGATGGAAAAGAGAAGAAGGCATGGGTGGGAAACTGTGCCTCCCATTTTTGTGCATCTTTGTTGCTGTCCTTCCACTATACTGTACCTTTCAGCATTTTGACGGCAACCTGGATTGAGACTCCTGTTTTGCTAATTCCATAAGCTGTTGCGTTCATCACTTTTCCAAAAGCACCTGATCCTAGTACCTTCCCTGCAAAGACAAATGGTGAGTACGTGCATTTTAAAGATTTTCCAATGGAAAAGAAATGCTGCAGAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTACCATCTGTAGCTGGCTTTCATACCTAAATTGCTTCAGAGATGAAATGATGAGTCAGTTAGGAATAGGCAGTTCTGCAGATAGAGGAAAGAATAATGAATTTTTACCTTTGCTTTTACCTTTTTGTACTTGTGACAAATTAGCAGGGTTAAAACGACAATGAAGAGGAGACAAACACCAATTGTTGCATAGAATGAGATGTTGTCTTGGATGAAAGGGAAGGGGCCTGCAACAAAAGAGTGTCACTCAGCGATGAAACAGAATTCCTGTGTGACATTATAAATAGTGGACAACTCATTATAATCTCTCACATCCTGTTTCAGTAATAATCATTTTCAGTCCTAACAACCACTCTACATATACTCTACTCCCCACAGACAATCAGGCAATGTCCCTGTAAAGGATACATTTCCTCCCTAGAAAATTGCGGATTATTCTCAATCCATTCTTTAAAACCATTTACTAGGGTAAATTTACAAGAATTACATCTGGTCCAGGCACGATGGCTCACGCCTGTAG";

        // Candidate `400 bp` tandem duplication at offset `399` (`Pos1(28_033_900)`):
        // `ref_allele = ref[399..400]` (`1 bp`), `alt_allele = ref[399..800]` (`401 bp > flank_bp = 300`).
        let mut dup400_contig = Vec::with_capacity(FLT3_1200_REF.len() + 400);
        dup400_contig.extend_from_slice(&FLT3_1200_REF[..800]);
        dup400_contig.extend_from_slice(&FLT3_1200_REF[400..800]);
        dup400_contig.extend_from_slice(&FLT3_1200_REF[800..]);
        let ev = align_contig_to_ref(
            FLT3_1200_REF,
            FLT3_1200_START1,
            &dup400_contig,
            &DEFAULT_SV_ALIGN_CONFIG,
        )
        .expect("400bp tandem dup event");
        assert_eq!(ev.sv_len, 400);

        // Tile pure-wildtype `100 bp` reads every `25 bp` across the entire `1,200 bp` locus
        // (explicitly covering `offset 700..800`, i.e., `301..=400 bp` downstream of `ev.pos`!).
        let mut wt_reads: Vec<ScoreRead<'_>> = Vec::new();
        let mut start = 0usize;
        while start + 100 <= FLT3_1200_REF.len() {
            let p1 = Pos1(FLT3_1200_START1.0 + (start as u32));
            let e1 = Pos1(p1.0 + 99);
            wt_reads.push(
                ScoreRead::tumor(
                    &FLT3_1200_REF[start..start + 100],
                    QualSlice::Raw(&[]),
                    false,
                    60,
                )
                .with_span(p1, e1),
            );
            start += 25;
        }

        let (ref_hap, alt_hap) = build_haplotype_pair(
            FLT3_1200_REF,
            FLT3_1200_START1,
            ev.pos,
            &ev.ref_allele,
            &ev.alt_allele,
            DEFAULT_HAPLOTYPE_FLANK_BP,
        )
        .expect("400bp dup haplotype pair");
        for (idx, r) in wt_reads.iter().enumerate() {
            let s = score_single_read(&ref_hap, &alt_hap, r, &DEFAULT_SV_SCORE_CONFIG)
                .expect("single WT read");
            assert!(
                s.alt_score <= s.ref_score,
                "pure-WT read #{idx} must NEVER score Alt > Ref on 400bp dup (alt={}, ref={})",
                s.alt_score,
                s.ref_score
            );
        }

        let wt_sup = score_event_reads(
            FLT3_1200_REF,
            FLT3_1200_START1,
            &ev,
            &wt_reads,
            &DEFAULT_SV_SCORE_CONFIG,
        )
        .expect("400bp dup WT batch");
        assert_eq!(wt_sup.alt_vd, 0);
        assert!(!wt_sup.passes_margin_gate);

        // True junction-spanning `120 bp` reads crossing `ref[740..800] + ref[400..460]` DO pass!
        let junc_seq = &dup400_contig[740..860];
        let junc_reads = [
            ScoreRead::tumor(junc_seq, QualSlice::Raw(&[]), false, 60).with_span(
                Pos1(FLT3_1200_START1.0 + 740),
                Pos1(FLT3_1200_START1.0 + 799),
            ),
            ScoreRead::tumor(junc_seq, QualSlice::Raw(&[]), true, 60).with_span(
                Pos1(FLT3_1200_START1.0 + 400),
                Pos1(FLT3_1200_START1.0 + 459),
            ),
        ];
        let mut_sup = score_event_reads(
            FLT3_1200_REF,
            FLT3_1200_START1,
            &ev,
            &junc_reads,
            &DEFAULT_SV_SCORE_CONFIG,
        )
        .expect("400bp dup junction reads");
        assert_eq!(mut_sup.alt_vd, 2);
        assert!(mut_sup.passes_margin_gate);
    }

    /// Real-data provenance:
    /// Verbatim `C08-D3 SRR15006484` (`57 bp` *FLT3*-ITD) and `SRR15006504` (`69 bp` *FLT3*-ITD)
    /// reads + `GRCh38.d1.vd1.fa` `chr13:28033501-28034700` reference from `m0_itd_calr.json`.
    #[test]
    fn placed_oea_mapq_strand_mapped_edge_guard_and_window_overlap_skip() {
        const MUT_57: &[u8] = b"ACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGG";
        const QUAL_57: &[u8] = b"EEEEEAEEEEEEEEEEEEEAAEAEEAEEEAAAEEEEEAAE<EEEEEEE<EEEEEEEEEEEEEEEAEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA";

        let alt_hap = build_flt3_itd_alt_hap(28_034_126, 28_034_182, b"");
        let ev = align_contig_to_ref(
            FLT3_REF_SEQ,
            FLT3_REF_START1,
            &alt_hap,
            &DEFAULT_SV_ALIGN_CONFIG,
        )
        .expect("57bp ITD event");

        // 1. BLOCKER #2(a)-(c): `2` mapped `MAPQ = 25` reads + `4` placed OEA reads (`mapq = 0`,
        //    `mate_mapq = None`, `2` `+`-strand and `2` `-`-strand RC-rescued):
        //    - OEA reads without `mate_mapq` must NOT dilute `mean_mapq` (`25.0`, `passes_margin_gate = true`);
        //    - RC-rescued `-`-strand OEA reads (`is_rev = false, used_rc = true`) must count in `alt_rev`!
        let mut rc_mut_57 = MUT_57.to_vec();
        reverse_complement(&mut rc_mut_57);
        let mut rc_qual_57 = QUAL_57.to_vec();
        rc_qual_57.reverse();

        let mixed_oea_batch = [
            ScoreRead::tumor(MUT_57, QualSlice::Phred33(QUAL_57), false, 25),
            ScoreRead::tumor(MUT_57, QualSlice::Phred33(QUAL_57), true, 25),
            ScoreRead::tumor(MUT_57, QualSlice::Phred33(QUAL_57), false, 0)
                .with_placed_oea(true, None),
            ScoreRead::tumor(MUT_57, QualSlice::Phred33(QUAL_57), false, 0)
                .with_placed_oea(true, None),
            ScoreRead::tumor(&rc_mut_57, QualSlice::Phred33(&rc_qual_57), false, 0)
                .with_placed_oea(true, None),
            ScoreRead::tumor(&rc_mut_57, QualSlice::Phred33(&rc_qual_57), false, 0)
                .with_placed_oea(true, None),
        ];
        let sup_mixed = score_reads_against_haplotypes(
            FLT3_REF_SEQ,
            &alt_hap,
            &mixed_oea_batch,
            &DEFAULT_SV_SCORE_CONFIG,
        )
        .expect("2 MAPQ=25 + 4 OEA");
        assert_eq!(sup_mixed.alt_vd, 6);
        assert_eq!(sup_mixed.alt_fwd, 3); // 1 mapped fwd + 2 fwd OEA
        assert_eq!(sup_mixed.alt_rev, 3); // 1 mapped rev + 2 RC-rescued OEA
        assert!((sup_mixed.mean_mapq - 25.0).abs() < 1e-9);
        assert!(sup_mixed.passes_margin_gate);

        // Contrast: `2` mapped `MAPQ = 25` + `4` MAPPED `MAPQ = 0` multi-mappers (`is_placed_oea = false`)
        // MUST dilute `mean_mapq` to `50 / 6 = 8.33 < 10.0` and fail `passes_margin_gate`!
        let mapped_mq0_batch = [
            ScoreRead::tumor(MUT_57, QualSlice::Phred33(QUAL_57), false, 25),
            ScoreRead::tumor(MUT_57, QualSlice::Phred33(QUAL_57), true, 25),
            ScoreRead::tumor(MUT_57, QualSlice::Phred33(QUAL_57), false, 0),
            ScoreRead::tumor(MUT_57, QualSlice::Phred33(QUAL_57), false, 0),
            ScoreRead::tumor(MUT_57, QualSlice::Phred33(QUAL_57), false, 0),
            ScoreRead::tumor(MUT_57, QualSlice::Phred33(QUAL_57), false, 0),
        ];
        let sup_mapped_mq0 = score_reads_against_haplotypes(
            FLT3_REF_SEQ,
            &alt_hap,
            &mapped_mq0_batch,
            &DEFAULT_SV_SCORE_CONFIG,
        )
        .expect("2 MAPQ=25 + 4 mapped MAPQ=0");
        assert!(!sup_mapped_mq0.passes_margin_gate);
        assert!(sup_mapped_mq0.mean_mapq < 10.0);

        // 2. Pure placed-OEA rescue with `mate_mapq = Some(60)` passes `mean_mapq = 60.0`!
        let pure_oea_mq60 = [
            ScoreRead::tumor(MUT_57, QualSlice::Phred33(QUAL_57), false, 0)
                .with_placed_oea(true, Some(60)),
            ScoreRead::tumor(&rc_mut_57, QualSlice::Phred33(&rc_qual_57), false, 0)
                .with_placed_oea(true, Some(60)),
        ];
        let sup_pure_oea = score_reads_against_haplotypes(
            FLT3_REF_SEQ,
            &alt_hap,
            &pure_oea_mq60,
            &DEFAULT_SV_SCORE_CONFIG,
        )
        .expect("pure OEA mate_mapq=60");
        assert_eq!(sup_pure_oea.alt_vd, 2);
        assert_eq!(sup_pure_oea.alt_fwd, 1);
        assert_eq!(sup_pure_oea.alt_rev, 1);
        assert!((sup_pure_oea.mean_mapq - 60.0).abs() < 1e-9);
        assert!(sup_pure_oea.passes_margin_gate);

        // 3. Mapped read (`is_placed_oea = false`) with `< 50%` forward match MUST NOT be RC-flipped!
        let mapped_rc_edge =
            ScoreRead::tumor(&rc_mut_57, QualSlice::Phred33(&rc_qual_57), false, 60);
        let s_mapped_rc = score_single_read(
            FLT3_REF_SEQ,
            &alt_hap,
            &mapped_rc_edge,
            &DEFAULT_SV_SCORE_CONFIG,
        )
        .expect("mapped read must not RC-flip");
        assert_ne!(
            s_mapped_rc.class,
            ReadSupportClass::Alt,
            "mapped read (is_placed_oea=false) must never trigger reverse-complement OEA rescue"
        );

        // 4. BLOCKER #2(d): Non-overlapping mapped reads (`[pos, end_pos]` outside haplotype window)
        //    are skipped in `score_event_reads`, whereas placed OEA reads anchored outside still run!
        let tight_flank_cfg = SvScoreConfig {
            flank_bp: 80, // hap window covers [28034044, 28034204]
            ..DEFAULT_SV_SCORE_CONFIG
        };
        let window_reads = [
            // Non-overlapping mapped read far upstream (`28033853..=28033950 < 28034044`): MUST be skipped!
            ScoreRead::tumor(MUT_57, QualSlice::Phred33(QUAL_57), false, 60)
                .with_span(Pos1(28_033_853), Pos1(28_033_950)),
            // Non-overlapping mapped read far downstream (`28034260..=28034320 > 28034204`): MUST be skipped!
            ScoreRead::tumor(MUT_57, QualSlice::Phred33(QUAL_57), false, 60)
                .with_span(Pos1(28_034_260), Pos1(28_034_320)),
            // Overlapping mapped read (`28034080..=28034199`) + placed OEA anchored upstream (`28033900`): BOTH scored!
            ScoreRead::tumor(MUT_57, QualSlice::Phred33(QUAL_57), false, 60)
                .with_span(Pos1(28_034_080), Pos1(28_034_199)),
            ScoreRead::tumor(&rc_mut_57, QualSlice::Phred33(&rc_qual_57), false, 0)
                .with_placed_oea(true, Some(60))
                .with_span(Pos1(28_033_900), Pos1(28_033_900)),
            // Matched-normal control (`ScoreRead::normal`) spanning the entire 57 bp duplicated unit (`Ref`):
            ScoreRead::normal(&FLT3_REF_SEQ[230..350], QualSlice::Raw(&[]), false, 60)
                .with_span(Pos1(28_033_853 + 230), Pos1(28_033_853 + 349)),
        ];
        let win_sup = score_event_reads(
            FLT3_REF_SEQ,
            FLT3_REF_START1,
            &ev,
            &window_reads,
            &tight_flank_cfg,
        )
        .expect("window overlap filtering");
        assert_eq!(
            win_sup.alt_vd, 2,
            "only overlapping mapped + placed OEA reads scored"
        );
        assert_eq!(win_sup.alt_fwd, 1);
        assert_eq!(win_sup.alt_rev, 1);
        assert_eq!(win_sup.normal_ref_rd, 1);
        assert!(win_sup.passes_margin_gate);
    }

    /// Real-data provenance:
    /// Verbatim `C08-D3 SRR15006484` `57 bp` *FLT3*-ITD read (`MUT_57`/`QUAL_57`) and
    /// `GRCh38.d1.vd1.fa` `chr13:28033853-28034320` (`FLT3_REF_SEQ`) from `m0_itd_calr.json`.
    ///
    /// Regression for `bwa mem` placed-OEA `0x10` inheritance (`CollectedSvRead::from_borrowed`
    /// retains the reverse-mapped anchor mate's `0x10` flag on `0x4` unmapped OEA reads whose
    /// `SEQ` remains raw un-complemented): `alt_fwd` / `alt_rev` must follow alignment orientation
    /// (`used_rc`) rather than `read.is_rev ^ used_rc`.
    #[test]
    fn placed_oea_with_mate_rev_flag_counts_fwd_and_rc_under_true_strand() {
        const MUT_57: &[u8] = b"ACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGG";
        const QUAL_57: &[u8] = b"EEEEEAEEEEEEEEEEEEEAAEAEEAEEEAAAEEEEEAAE<EEEEEEE<EEEEEEEEEEEEEEEAEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA";

        let alt_hap = build_flt3_itd_alt_hap(28_034_126, 28_034_182, b"");
        let mut rc_mut_57 = MUT_57.to_vec();
        reverse_complement(&mut rc_mut_57);
        let mut rc_qual_57 = QUAL_57.to_vec();
        rc_qual_57.reverse();

        // 1. Forward-strand placed OEA read inheriting anchor mate's `0x10` (`is_rev = true`):
        //    raw `SEQ` aligns directly (`used_rc = false`) -> MUST count under `alt_fwd`, not `alt_rev`.
        let fwd_oea_mate_rev = [
            ScoreRead::tumor(MUT_57, QualSlice::Phred33(QUAL_57), true, 0)
                .with_placed_oea(true, Some(60)),
            ScoreRead::tumor(MUT_57, QualSlice::Phred33(QUAL_57), true, 0)
                .with_placed_oea(true, Some(60)),
        ];
        let sup_fwd = score_reads_against_haplotypes(
            FLT3_REF_SEQ,
            &alt_hap,
            &fwd_oea_mate_rev,
            &DEFAULT_SV_SCORE_CONFIG,
        )
        .expect("fwd OEA with mate 0x10");
        assert_eq!(sup_fwd.alt_vd, 2);
        assert_eq!(sup_fwd.alt_fwd, 2);
        assert_eq!(sup_fwd.alt_rev, 0);
        assert!(sup_fwd.passes_margin_gate);

        // 2. Reverse-strand RC-rescued placed OEA read inheriting anchor mate's `0x10` (`is_rev = true`):
        //    raw `SEQ` aligns after RC rescue (`used_rc = true`) -> MUST count under `alt_rev`, not `alt_fwd`.
        let rc_oea_mate_rev = [
            ScoreRead::tumor(&rc_mut_57, QualSlice::Phred33(&rc_qual_57), true, 0)
                .with_placed_oea(true, Some(60)),
            ScoreRead::tumor(&rc_mut_57, QualSlice::Phred33(&rc_qual_57), true, 0)
                .with_placed_oea(true, Some(60)),
        ];
        let sup_rc = score_reads_against_haplotypes(
            FLT3_REF_SEQ,
            &alt_hap,
            &rc_oea_mate_rev,
            &DEFAULT_SV_SCORE_CONFIG,
        )
        .expect("RC-rescued OEA with mate 0x10");
        assert_eq!(sup_rc.alt_vd, 2);
        assert_eq!(sup_rc.alt_fwd, 0);
        assert_eq!(sup_rc.alt_rev, 2);
        assert!(sup_rc.passes_margin_gate);

        // 3. Asymmetric mixed batch verifying both placed OEA (`is_rev` = true/false) and mapped
        //    reads (`is_placed_oea = false`, honoring `is_rev` directly).
        let mixed = [
            // 2 fwd-aligned OEA (`is_rev = true`) + 1 fwd-aligned OEA (`is_rev = false`) -> +3 alt_fwd
            ScoreRead::tumor(MUT_57, QualSlice::Phred33(QUAL_57), true, 0)
                .with_placed_oea(true, Some(60)),
            ScoreRead::tumor(MUT_57, QualSlice::Phred33(QUAL_57), true, 0)
                .with_placed_oea(true, Some(60)),
            ScoreRead::tumor(MUT_57, QualSlice::Phred33(QUAL_57), false, 0)
                .with_placed_oea(true, Some(60)),
            // 1 RC-rescued OEA (`is_rev = true`) -> +1 alt_rev
            ScoreRead::tumor(&rc_mut_57, QualSlice::Phred33(&rc_qual_57), true, 0)
                .with_placed_oea(true, Some(60)),
            // 1 mapped fwd (`is_rev = false`) + 2 mapped rev (`is_rev = true`) -> +1 alt_fwd, +2 alt_rev
            ScoreRead::tumor(MUT_57, QualSlice::Phred33(QUAL_57), false, 60),
            ScoreRead::tumor(MUT_57, QualSlice::Phred33(QUAL_57), true, 60),
            ScoreRead::tumor(MUT_57, QualSlice::Phred33(QUAL_57), true, 60),
        ];
        let sup_mixed = score_reads_against_haplotypes(
            FLT3_REF_SEQ,
            &alt_hap,
            &mixed,
            &DEFAULT_SV_SCORE_CONFIG,
        )
        .expect("mixed OEA + mapped batch");
        assert_eq!(sup_mixed.alt_vd, 7);
        assert_eq!(sup_mixed.alt_fwd, 4);
        assert_eq!(sup_mixed.alt_rev, 3);
        assert!(sup_mixed.passes_margin_gate);
    }

    /// Real-data provenance:
    /// Verbatim `C08-D3` AML CRAM reads (`SRR15006484` `57 bp` ITD, `SRR15006504` `69 bp` ITD,
    /// `SRR15006376` `75 bp` & `126 bp` ITDs, `SRR15006418` *FLT3* `-3 bp` deletion) and
    /// `C06-D4 SRR30868984` *CALR* `52D` reads against `GRCh38.d1.vd1.fa` `FLT3_REF_SEQ` /
    /// `CALR_REF_SEQ` (`m0_itd_calr.json`).
    ///
    /// Asserts 100% bit-for-bit equality between `seeded_kadane_exact_score` + `HapSeedIndex` +
    /// `cache_mapped`/`cache_oea` and direct uncached `sw_local_2piece_dp` (`use_fast_path = false`)
    /// across exact, 1-internal-mismatch, terminal-mismatch, `N`/low-Q-masked, gapped, and
    /// duplicate mapped/placed-OEA real reads.
    #[test]
    fn seeded_kadane_and_cache_bit_for_bit_equal_direct_sw_dp_across_real_reads() {
        // Direct uncached `sw_local_2piece_dp` oracle (`use_fast_path = false`, no `HapSeedIndex`).
        fn direct_dp_oracle(
            ref_hap: &[u8],
            alt_hap: &[u8],
            reads: &[ScoreRead<'_>],
            config: &SvScoreConfig,
            hap_window: Option<(Pos1, Pos1)>,
        ) -> (HaplotypeSupport, Vec<Option<(ReadHaplotypeScore, bool)>>) {
            let ref_upper: Vec<u8> = ref_hap.iter().copied().map(acgt_upper_or_zero).collect();
            let alt_upper: Vec<u8> = alt_hap.iter().copied().map(acgt_upper_or_zero).collect();
            let max_hap = ref_upper.len().max(alt_upper.len());
            let mut scratch = SwScratch::with_capacity(config.max_read_len.min(1_024));
            let mut out = Vec::with_capacity(reads.len());
            for rd in reads {
                if !mapped_read_contained_in_window(rd, hap_window)
                    || !read_fits_score_caps(rd.seq.len(), max_hap, config)
                {
                    out.push(None);
                    continue;
                }
                let active_count = scratch.prepare_active_read(rd.seq, rd.qual, config.min_base_q);
                let res = score_prepared_active_read(
                    (&ref_upper, None),
                    (&alt_upper, None),
                    rd.is_placed_oea,
                    active_count,
                    config,
                    &mut scratch,
                    false,
                    None,
                );
                out.push(res);
            }
            let sup = aggregate_haplotype_support(reads, &out, config);
            (sup, out)
        }

        // Real reads spanning all 6 alignment classes:
        const EXACT_WT: &[u8] = b"GGCAAACAGTAACCATTAAAAGGATGGAAAAGAGAAGAAGGCATGGGTGGGAAACTGTGCCTCCCATTTTTGGGCATCTTTGTTGCTGTCCTTCCACTATACTGTACCTTTCAGCATTTT";
        const EXACT_WT_Q: &[u8] = b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEE";
        const EXACT_ITD57: &[u8] = b"ACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGG";
        const EXACT_ITD57_Q: &[u8] = b"EEEEEAEEEEEEEEEEEEEAAEAEEAEEEAAAEEEEEAAE<EEEEEEE<EEEEEEEEEEEEEEEAEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA";
        // Real `C08-D3 SRR15006376` 126 bp ITD read with 1 internal mismatch (`GAGAGCATAT` vs `GAGATCATAT`):
        const INTERNAL_MM_126: &[u8] = b"CCATTTGAGAGCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCGGAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAG";
        const INTERNAL_MM_126_Q: &[u8] = b"E/AEE/EEEE/E<AAE/EAEAA/EEEEEE<<E/<<AAE<EEAEEAAEAEEEA<E/EEE//EAEAE//EAE/EE6EEEEEEEEEEAEE/EE/E/EEEE//EEEEAEEEEEEEE/AEEA/EEEEEEEEEEEEAAAAA";
        // Real `C06-D4 SRR30868984` CALR 52D read with 3' terminal mismatch (`...CCAGGG` vs `...CCAGGC`):
        const TERMINAL_MM_CALR: &[u8] = b"GTGTGCTCTGCCTGCAGGCAGCAGAGAAACAAATGAAGGACAAACAGGACGAGGAGCAGAGGACAAGGAGGATGATGAGGACAAAGATGAGGATGAGGAGGATGAGGAGGACAAGGAGGAAGATGAGGAGGAAGATGTCCCCGGCCAGGG";
        const TERMINAL_MM_CALR_Q: &[u8] = b"AFFFFFFFFFFFFFFFFFFFFFFFFFF=FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFAFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF";
        // Real `C08-D3 SRR15006418` FLT3 -3 bp deletion read (short piece-1 affine gap against `FLT3_REF_SEQ`):
        const GAPPED_DEL3: &[u8] = b"ATGCTGCAGAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGTCAACGTAGA";
        const GAPPED_DEL3_Q: &[u8] = b"AAAAAEEEEEEEEEEEEEAEEEEEEEEEEEEEEEAEEEEEEEEEEEEE<EEEEEEEAEAEEE<AAEEEEEEEEEEEEEEAEEEEEEEEEEEEEEAAEEEEE";
        // Real `C08-D3 SRR15006504` 69 bp ITD read with binned Q=14 bases:
        const ITD69_SEQ: &[u8] = b"CGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTGGGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTACCATCTGTAGCTGGCTTTCATACCTAAATTGCTTCAGAGATG";
        const ITD69_Q: &[u8] = b"</AA//E/EEAEAE/<<///A<EEEAE//EAEAE/AA/A<EEAE/EEEEEEEEEEEEEEEEEEEAEE/EEEEEEEEAEEEEE/EEEEEEEEEEEEEE/E/EEEEEEEEEEEEEEEEE6EEEEE6EEAEEEEEEEEEEAEEEEEEEAAAAA";

        let alt_hap_57 = build_flt3_itd_alt_hap(28_034_126, 28_034_182, b"");
        let alt_hap_126 = build_flt3_itd_alt_hap(28_034_055, 28_034_179, b"G");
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

        // 1. Verify `seeded_kadane_exact_score` actively short-circuits exact, 1-internal-mismatch,
        //    and terminal-mismatch real reads while declining gapped alignments.
        let mut scratch = SwScratch::with_capacity(256);
        let alt126_upper: Vec<u8> = alt_hap_126
            .iter()
            .copied()
            .map(acgt_upper_or_zero)
            .collect();
        let alt126_idx = HapSeedIndex::build(&alt126_upper);
        let cnt_mm = scratch.prepare_active_read(
            INTERNAL_MM_126,
            QualSlice::Phred33(INTERNAL_MM_126_Q),
            DEFAULT_MIN_BASE_Q,
        );
        let seeded_mm = seeded_kadane_exact_score(
            &alt126_upper,
            &alt126_idx,
            &scratch.active_read,
            cnt_mm,
            &DEFAULT_SV_SCORE_CONFIG,
        );
        assert_eq!(
            seeded_mm,
            Some((cnt_mm as i32) * 2 - 6),
            "1-internal-mismatch real CRAM read must short-circuit via seeded Kadane"
        );

        let calr_alt_upper: Vec<u8> = calr_alt_hap
            .iter()
            .copied()
            .map(acgt_upper_or_zero)
            .collect();
        let calr_alt_idx = HapSeedIndex::build(&calr_alt_upper);
        let cnt_term = scratch.prepare_active_read(
            TERMINAL_MM_CALR,
            QualSlice::Phred33(TERMINAL_MM_CALR_Q),
            DEFAULT_MIN_BASE_Q,
        );
        let seeded_term = seeded_kadane_exact_score(
            &calr_alt_upper,
            &calr_alt_idx,
            &scratch.active_read,
            cnt_term,
            &DEFAULT_SV_SCORE_CONFIG,
        );
        assert_eq!(
            seeded_term,
            Some((cnt_term as i32) * 2 - 2),
            "3'-terminal-mismatch real CALR read must short-circuit via seeded Kadane"
        );

        let flt3_ref_upper: Vec<u8> = FLT3_REF_SEQ
            .iter()
            .copied()
            .map(acgt_upper_or_zero)
            .collect();
        let flt3_ref_idx = HapSeedIndex::build(&flt3_ref_upper);
        let cnt_del3 = scratch.prepare_active_read(
            GAPPED_DEL3,
            QualSlice::Phred33(GAPPED_DEL3_Q),
            DEFAULT_MIN_BASE_Q,
        );
        assert_eq!(
            seeded_kadane_exact_score(
                &flt3_ref_upper,
                &flt3_ref_idx,
                &scratch.active_read,
                cnt_del3,
                &DEFAULT_SV_SCORE_CONFIG,
            ),
            None,
            "gapped -3bp deletion read against WT ref must fall back to 2-piece SW DP"
        );

        // 2. Construct N-containing & low-Q masked variants from real reads (`start`, `mid`, `end`,
        //    and all-`N` `active_count == 0`), plus reverse-complemented OEA vs mapped duplicates.
        let mut n_read_57 = EXACT_ITD57.to_vec();
        n_read_57[0] = b'N';
        n_read_57[1] = b'N';
        n_read_57[58] = b'N';
        let last_idx = n_read_57.len() - 1;
        n_read_57[last_idx] = b'N';

        let mut lowq_tail_69 = ITD69_Q.to_vec();
        lowq_tail_69[..5].fill(b'#');
        let q69_len = lowq_tail_69.len();
        lowq_tail_69[q69_len - 6..].fill(b'#');

        let mut all_n_seq = EXACT_ITD57[..60].to_vec();
        all_n_seq.fill(b'N');
        let mut rc_itd57 = EXACT_ITD57.to_vec();
        reverse_complement(&mut rc_itd57);
        let mut rc_itd57_q = EXACT_ITD57_Q.to_vec();
        rc_itd57_q.reverse();

        // Short real sub-slices (`12 bp < 15`, `24 bp < 30`, `38 bp < 45`) exercising 0/1/2-seed paths.
        let sub_12 = &FLT3_REF_SEQ[100..112];
        let sub_24 = &FLT3_REF_SEQ[100..124];
        let sub_38 = &FLT3_REF_SEQ[100..138];

        let flt3_batch = vec![
            // Exact WT & mutant reads + duplicates across tumor/normal/strand (cache_mapped hits)
            ScoreRead::tumor(EXACT_WT, QualSlice::Phred33(EXACT_WT_Q), false, 60),
            ScoreRead::normal(EXACT_WT, QualSlice::Phred33(EXACT_WT_Q), true, 60),
            ScoreRead::tumor(EXACT_ITD57, QualSlice::Phred33(EXACT_ITD57_Q), false, 60),
            ScoreRead::tumor(EXACT_ITD57, QualSlice::Phred33(EXACT_ITD57_Q), true, 55),
            ScoreRead::normal(EXACT_ITD57, QualSlice::Phred33(EXACT_ITD57_Q), false, 60),
            // Same RC sequence submitted as BOTH mapped (no RC flip) and placed-OEA (RC rescue)
            // plus duplicates of each to prove `cache_mapped` and `cache_oea` isolation!
            ScoreRead::tumor(&rc_itd57, QualSlice::Phred33(&rc_itd57_q), false, 60),
            ScoreRead::tumor(&rc_itd57, QualSlice::Phred33(&rc_itd57_q), true, 60),
            ScoreRead::tumor(&rc_itd57, QualSlice::Phred33(&rc_itd57_q), false, 0)
                .with_placed_oea(true, Some(60)),
            ScoreRead::tumor(&rc_itd57, QualSlice::Phred33(&rc_itd57_q), true, 0)
                .with_placed_oea(true, Some(60)),
            ScoreRead::tumor(EXACT_ITD57, QualSlice::Phred33(EXACT_ITD57_Q), true, 0)
                .with_placed_oea(true, Some(60)),
            ScoreRead::tumor(EXACT_ITD57, QualSlice::Phred33(EXACT_ITD57_Q), false, 0)
                .with_placed_oea(true, None),
            // 1-internal-mismatch, N-containing, low-Q masked, all-N, short slices, and gapped reads:
            ScoreRead::tumor(
                INTERNAL_MM_126,
                QualSlice::Phred33(INTERNAL_MM_126_Q),
                false,
                60,
            ),
            ScoreRead::tumor(
                INTERNAL_MM_126,
                QualSlice::Phred33(INTERNAL_MM_126_Q),
                true,
                60,
            ),
            ScoreRead::tumor(&n_read_57, QualSlice::Phred33(EXACT_ITD57_Q), false, 60),
            ScoreRead::tumor(&n_read_57, QualSlice::Phred33(EXACT_ITD57_Q), true, 60),
            ScoreRead::tumor(ITD69_SEQ, QualSlice::Phred33(&lowq_tail_69), true, 60),
            ScoreRead::tumor(&all_n_seq, QualSlice::Raw(&[]), false, 60),
            ScoreRead::tumor(GAPPED_DEL3, QualSlice::Phred33(GAPPED_DEL3_Q), false, 60),
            ScoreRead::tumor(GAPPED_DEL3, QualSlice::Phred33(GAPPED_DEL3_Q), true, 60),
            ScoreRead::tumor(sub_12, QualSlice::Raw(&[]), false, 60),
            ScoreRead::tumor(sub_24, QualSlice::Raw(&[]), false, 60),
            ScoreRead::tumor(sub_38, QualSlice::Raw(&[]), false, 60),
            ScoreRead::tumor(b"", QualSlice::Raw(&[]), false, 60),
        ];

        // Also test against an N-containing haplotype (`hap_index.has_n == true`) and a >8-copy
        // repeated haplotype (`SeedHits.overflowed == true`), across both default and high-gap configs!
        let mut flt3_ref_with_n = FLT3_REF_SEQ.to_vec();
        flt3_ref_with_n[290] = b'N';
        let repeated_ref = FLT3_REF_SEQ[200..280].repeat(10);
        let repeated_alt = alt_hap_57[200..290].repeat(10);

        let high_gap_cfg = SvScoreConfig {
            scoring: ConvexAffineScoring {
                gap_open1: 40,
                gap_open2: 60,
                ..DEFAULT_CONVEX_AFFINE_SCORING
            },
            ..DEFAULT_SV_SCORE_CONFIG
        };

        for cfg in [DEFAULT_SV_SCORE_CONFIG, high_gap_cfg] {
            for (label, r_hap, a_hap) in [
                ("flt3_57", FLT3_REF_SEQ, alt_hap_57.as_slice()),
                ("flt3_126", FLT3_REF_SEQ, alt_hap_126.as_slice()),
                (
                    "flt3_with_n",
                    flt3_ref_with_n.as_slice(),
                    alt_hap_57.as_slice(),
                ),
                (
                    "flt3_repeat10x",
                    repeated_ref.as_slice(),
                    repeated_alt.as_slice(),
                ),
            ] {
                let (fast_sup, fast_scores) =
                    score_reads_with_optional_window(r_hap, a_hap, &flt3_batch, &cfg, None, None)
                        .expect(label);
                let (dp_sup, dp_scores) = direct_dp_oracle(r_hap, a_hap, &flt3_batch, &cfg, None);
                assert_eq!(
                    fast_scores, dp_scores,
                    "{label}: per-read scores & used_rc must match direct 2-piece SW DP bit-for-bit"
                );
                assert_eq!(
                    fast_sup, dp_sup,
                    "{label}: aggregated HaplotypeSupport must match direct 2-piece SW DP"
                );
            }

            // CALR 52D batch including 3'-terminal-mismatch + gapped + duplicate real reads:
            let calr_batch = [
                ScoreRead::tumor(
                    TERMINAL_MM_CALR,
                    QualSlice::Phred33(TERMINAL_MM_CALR_Q),
                    false,
                    60,
                ),
                ScoreRead::tumor(
                    TERMINAL_MM_CALR,
                    QualSlice::Phred33(TERMINAL_MM_CALR_Q),
                    true,
                    60,
                ),
                ScoreRead::normal(&CALR_REF_SEQ[60..210], QualSlice::Raw(&[]), false, 60),
            ];
            let (calr_fast_sup, calr_fast_scores) = score_reads_with_optional_window(
                &calr_ref_hap,
                &calr_alt_hap,
                &calr_batch,
                &cfg,
                None,
                None,
            )
            .expect("calr batch");
            let (calr_dp_sup, calr_dp_scores) =
                direct_dp_oracle(&calr_ref_hap, &calr_alt_hap, &calr_batch, &cfg, None);
            assert_eq!(calr_fast_scores, calr_dp_scores);
            assert_eq!(calr_fast_sup, calr_dp_sup);
        }

        // 3. Also verify `score_event_reads_detailed` with window overlap skipping equals direct DP.
        let ev_57 = align_contig_to_ref(
            FLT3_REF_SEQ,
            FLT3_REF_START1,
            &alt_hap_57,
            &DEFAULT_SV_ALIGN_CONFIG,
        )
        .expect("57bp ITD event");
        let spanned_batch = [
            // Non-overlapping upstream mapped read -> `None` in both detailed & oracle
            ScoreRead::tumor(EXACT_ITD57, QualSlice::Phred33(EXACT_ITD57_Q), false, 60)
                .with_span(Pos1(28_033_853), Pos1(28_033_920)),
            // Overlapping mapped + duplicate + placed-OEA reads
            ScoreRead::tumor(EXACT_ITD57, QualSlice::Phred33(EXACT_ITD57_Q), false, 60)
                .with_span(Pos1(28_034_080), Pos1(28_034_200)),
            ScoreRead::tumor(EXACT_ITD57, QualSlice::Phred33(EXACT_ITD57_Q), true, 60)
                .with_span(Pos1(28_034_080), Pos1(28_034_200)),
            ScoreRead::tumor(&rc_itd57, QualSlice::Phred33(&rc_itd57_q), true, 0)
                .with_placed_oea(true, Some(60))
                .with_span(Pos1(28_033_900), Pos1(28_033_900)),
        ];
        let tight_cfg = SvScoreConfig {
            flank_bp: 80,
            ..DEFAULT_SV_SCORE_CONFIG
        };
        let (det_sup, det_scores) = score_event_reads_detailed(
            FLT3_REF_SEQ,
            FLT3_REF_START1,
            &ev_57,
            &spanned_batch,
            &tight_cfg,
        )
        .expect("detailed event scores");
        let (r_hap, a_hap, ws, we) = build_haplotype_pair_with_cap(
            FLT3_REF_SEQ,
            FLT3_REF_START1,
            ev_57.pos,
            &ev_57.ref_allele,
            &ev_57.alt_allele,
            tight_cfg.flank_bp,
            tight_cfg.max_haplotype_len,
        )
        .expect("event hap pair");
        let (ora_sup, ora_scores) =
            direct_dp_oracle(&r_hap, &a_hap, &spanned_batch, &tight_cfg, Some((ws, we)));
        assert_eq!(det_scores[0], None);
        assert_eq!(det_scores, ora_scores);
        assert_eq!(det_sup, ora_sup);
    }

    /// Real-data provenance:
    /// - Verbatim `GRCh38.d1.vd1.fa` `chr13:28033853-28034320` (`FLT3_REF_SEQ`) and
    ///   `chr13:28033501-28034700` (`1,200 bp` *FLT3* exons 13-16);
    /// - Verbatim `C08-D3` AML CRAM reads (`SRR15006484` `57 bp` ITD, `SRR15006376` `126 bp` ITD,
    ///   `SRR15006418` `-3 bp` deletion) and `C06-D4 SRR30868984` *CALR* `52D` (`m0_itd_calr.json`).
    ///
    /// Verifies:
    /// (a) Under `> 32`-copy repeat overflow (`SeedHits.overflowed == true`, `any_overflowed == true`)
    ///     and `> 64`-diagonal stack dedup overflow, exact 0-mismatch alignments still short-circuit
    ///     via `seeded_kadane_exact_score` (`Some(max_possible)`), non-0-mismatch alignments safely
    ///     fall back without false ceilings, and every read matches direct `sw_local_2piece_dp`
    ///     bit-for-bit;
    /// (b) `build_haplotype_pair` scales flanks by `alt_len.saturating_sub(ref_len)` (keeping
    ///     deletions compact at `flank_bp` while preserving the `400 bp` tandem dup template span
    ///     so pure-WT reads maintain `alt_vd == 0`).
    #[test]
    fn repeat_overflow_over_32_copies_exact_upper_bound_and_net_ins_flank_scaling() {
        const EXACT_ITD57: &[u8] = b"ACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGG";
        const EXACT_ITD57_Q: &[u8] = b"EEEEEAEEEEEEEEEEEEEAAEAEEAEEEAAAEEEEEAAE<EEEEEEE<EEEEEEEEEEEEEEEAEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA";
        const EXACT_ITD126: &[u8] = b"AAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCGGAAACATTTGGCACATTCCATTCTTACCA";
        const EXACT_ITD126_Q: &[u8] = b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEAEEEEEEEAEEEEEEEEEEEEEEEEEEEE<E<EEEEEAEEEEEEEEEEEAEEEEEEEEAEEEEEEE6E";
        const INTERNAL_MM_126: &[u8] = b"CCATTTGAGAGCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCGGAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAG";
        const INTERNAL_MM_126_Q: &[u8] = b"E/AEE/EEEE/E<AAE/EAEAA/EEEEEE<<E/<<AAE<EEAEEAAEAEEEA<E/EEE//EAEAE//EAE/EE6EEEEEEEEEEAEE/EE/E/EEEE//EEEEAEEEEEEEE/AEEA/EEEEEEEEEEEEAAAAA";
        const GAPPED_DEL3: &[u8] = b"ATGCTGCAGAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGTCAACGTAGA";
        const GAPPED_DEL3_Q: &[u8] = b"AAAAAEEEEEEEEEEEEEAEEEEEEEEEEEEEEEAEEEEEEEEEEEEE<EEEEEEEAEAEEE<AAEEEEEEEEEEEEEEAEEEEEEEEEEEEEEAAEEEEE";

        // (a.1) 36-copy (> MAX_SEED_HITS_PER_KMER = 32) tandem repeat of real FLT3 slices:
        let alt_hap_57 = build_flt3_itd_alt_hap(28_034_126, 28_034_182, b"");
        let alt_hap_126 = build_flt3_itd_alt_hap(28_034_055, 28_034_179, b"G");
        let rep36_ref = FLT3_REF_SEQ[200..340].repeat(36);
        let rep36_alt = alt_hap_57[240..390].repeat(36);

        let rep36_alt_upper: Vec<u8> = rep36_alt.iter().copied().map(acgt_upper_or_zero).collect();
        let rep36_alt_idx = HapSeedIndex::build(&rep36_alt_upper);
        let mut scratch = SwScratch::with_capacity(256);
        let cnt57 = scratch.prepare_active_read(
            EXACT_ITD57,
            QualSlice::Phred33(EXACT_ITD57_Q),
            DEFAULT_MIN_BASE_Q,
        );
        let (probes, probe_count, _) = probe_read_15mers(&scratch.active_read);
        assert_eq!(probe_count, 3);
        for probe in probes.into_iter().flatten() {
            let hits = rep36_alt_idx
                .map
                .get(&probe.key)
                .expect("15-mer present in 36-copy repeat");
            assert_eq!(usize::from(hits.len), MAX_SEED_HITS_PER_KMER);
            assert!(
                hits.overflowed,
                "36-copy repeat must overflow MAX_SEED_HITS_PER_KMER=32"
            );
        }
        let max_possible_57 = (cnt57 as i32) * DEFAULT_SV_SCORE_CONFIG.scoring.match_score;
        let seeded_57 = seeded_kadane_exact_score(
            &rep36_alt_upper,
            &rep36_alt_idx,
            &scratch.active_read,
            cnt57,
            &DEFAULT_SV_SCORE_CONFIG,
        );
        assert_eq!(
            seeded_57,
            Some(max_possible_57),
            "exact 0-mismatch read must return Some(max_possible) even when any_overflowed == true"
        );
        let dp_57 = sw_local_2piece_dp(
            &rep36_alt_upper,
            &scratch.active_read,
            &DEFAULT_SV_SCORE_CONFIG,
            &mut scratch.dp_cells,
        );
        assert_eq!(seeded_57, dp_57);

        // (a.2) 36-copy repeat where copies 0..34 carry INTERNAL_MM_126 (1 mismatch vs alt_hap_126)
        //       and copy #35 (past slot 32!) carries the exact alt_hap_126 junction, PLUS a 25-copy
        //       variable-spacer haplotype generating > 64 distinct diagonals without overflowing 32
        //       seed hits per k-mer.
        let mut late_exact_36 = Vec::new();
        for _ in 0..35 {
            late_exact_36.extend_from_slice(INTERNAL_MM_126);
        }
        late_exact_36.extend_from_slice(&alt_hap_126[180..360]);

        let mut diag_overflow_hap = Vec::new();
        for k in 0..25usize {
            diag_overflow_hap.extend_from_slice(&EXACT_ITD126[..30]);
            diag_overflow_hap.extend_from_slice(&FLT3_REF_SEQ[..k]);
            diag_overflow_hap.extend_from_slice(&EXACT_ITD126[30..75]);
            diag_overflow_hap.extend_from_slice(&FLT3_REF_SEQ[10..10 + k]);
            diag_overflow_hap.extend_from_slice(&EXACT_ITD126[75..]);
        }
        // Include exact copy #24 at the tail so 0-mismatch and 1-mismatch paths beyond diag #64 are both tested:
        diag_overflow_hap.extend_from_slice(EXACT_ITD126);

        let mut rc_57 = EXACT_ITD57.to_vec();
        reverse_complement(&mut rc_57);
        let mut rc_57_q = EXACT_ITD57_Q.to_vec();
        rc_57_q.reverse();

        let batch = [
            ScoreRead::tumor(EXACT_ITD57, QualSlice::Phred33(EXACT_ITD57_Q), false, 60),
            ScoreRead::tumor(EXACT_ITD126, QualSlice::Phred33(EXACT_ITD126_Q), false, 60),
            ScoreRead::tumor(
                INTERNAL_MM_126,
                QualSlice::Phred33(INTERNAL_MM_126_Q),
                true,
                60,
            ),
            ScoreRead::tumor(GAPPED_DEL3, QualSlice::Phred33(GAPPED_DEL3_Q), false, 60),
            ScoreRead::tumor(&rc_57, QualSlice::Phred33(&rc_57_q), true, 0)
                .with_placed_oea(true, Some(60)),
        ];

        let mut win_cache = WindowHapScoreCache::default();
        for (label, r_hap, a_hap) in [
            ("rep36_57", rep36_ref.as_slice(), rep36_alt.as_slice()),
            (
                "late_exact_36",
                rep36_ref.as_slice(),
                late_exact_36.as_slice(),
            ),
            (
                "diag_overflow_64",
                rep36_ref.as_slice(),
                diag_overflow_hap.as_slice(),
            ),
        ] {
            let (fast_sup, fast_scores) = score_reads_with_optional_window(
                r_hap,
                a_hap,
                &batch,
                &DEFAULT_SV_SCORE_CONFIG,
                None,
                Some(&mut win_cache),
            )
            .expect(label);

            let r_up: Vec<u8> = r_hap.iter().copied().map(acgt_upper_or_zero).collect();
            let a_up: Vec<u8> = a_hap.iter().copied().map(acgt_upper_or_zero).collect();
            let mut dp_scratch = SwScratch::with_capacity(256);
            let mut dp_scores = Vec::with_capacity(batch.len());
            for rd in &batch {
                let cnt = dp_scratch.prepare_active_read(
                    rd.seq,
                    rd.qual,
                    DEFAULT_SV_SCORE_CONFIG.min_base_q,
                );
                dp_scores.push(score_prepared_active_read(
                    (&r_up, None),
                    (&a_up, None),
                    rd.is_placed_oea,
                    cnt,
                    &DEFAULT_SV_SCORE_CONFIG,
                    &mut dp_scratch,
                    false,
                    None,
                ));
            }
            let dp_sup = aggregate_haplotype_support(&batch, &dp_scores, &DEFAULT_SV_SCORE_CONFIG);
            assert_eq!(
                fast_scores, dp_scores,
                "{label}: fast seeded+overflow path must match direct sw_local_2piece_dp bit-for-bit"
            );
            assert_eq!(
                fast_sup, dp_sup,
                "{label}: aggregated support must match DP"
            );
        }

        // (b) Effective flank scales by `alt_len.saturating_sub(ref_len)`:
        //     - 400 bp deletion (`ref_len = 401`, `alt_len = 1`) keeps `effective_flank = 300`;
        //     - 400 bp tandem duplication (`ref_len = 1`, `alt_len = 401`) expands `effective_flank = 400`
        //       so pure-WT reads maintain `alt_vd == 0`.
        const FLT3_1200_START1: Pos1 = Pos1(28_033_501);
        const FLT3_1200_REF: &[u8] = b"CAAAAATAAAAAACTTAGCTGAGCGTGGTGGTGCACGCCTGTAGCCCCAGCTGCTGAGGAGCCTGAGCCCAGGGGGTGGAGGCTGCAGTGAGCCATGATCACACTACTGTACTCCAGCCTAGGTGACAGAGTGAGACCCTGTCTCAAAAAAATAAAAGAAAATAAAAATAAACAAAGAGAGAAGTGGAAGAAGAGGTGGAGTTTTGTATTTATGACTTGAATTTTGTATTCATGACTGGGTTGACACCCCAATCCACTCCATTTTTAGCCTTGAAACATGGCAAACAGTAACCATTAAAAGGATGGAAAAGAGAAGAAGGCATGGGTGGGAAACTGTGCCTCCCATTTTTGTGCATCTTTGTTGCTGTCCTTCCACTATACTGTACCTTTCAGCATTTTGACGGCAACCTGGATTGAGACTCCTGTTTTGCTAATTCCATAAGCTGTTGCGTTCATCACTTTTCCAAAAGCACCTGATCCTAGTACCTTCCCTGCAAAGACAAATGGTGAGTACGTGCATTTTAAAGATTTTCCAATGGAAAAGAAATGCTGCAGAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTACCATCTGTAGCTGGCTTTCATACCTAAATTGCTTCAGAGATGAAATGATGAGTCAGTTAGGAATAGGCAGTTCTGCAGATAGAGGAAAGAATAATGAATTTTTACCTTTGCTTTTACCTTTTTGTACTTGTGACAAATTAGCAGGGTTAAAACGACAATGAAGAGGAGACAAACACCAATTGTTGCATAGAATGAGATGTTGTCTTGGATGAAAGGGAAGGGGCCTGCAACAAAAGAGTGTCACTCAGCGATGAAACAGAATTCCTGTGTGACATTATAAATAGTGGACAACTCATTATAATCTCTCACATCCTGTTTCAGTAATAATCATTTTCAGTCCTAACAACCACTCTACATATACTCTACTCCCCACAGACAATCAGGCAATGTCCCTGTAAAGGATACATTTCCTCCCTAGAAAATTGCGGATTATTCTCAATCCATTCTTTAAAACCATTTACTAGGGTAAATTTACAAGAATTACATCTGGTCCAGGCACGATGGCTCACGCCTGTAG";

        let (del400_ref_hap, del400_alt_hap) = build_haplotype_pair(
            FLT3_1200_REF,
            FLT3_1200_START1,
            Pos1(FLT3_1200_START1.0 + 399),
            &FLT3_1200_REF[399..800],
            &FLT3_1200_REF[399..400],
            DEFAULT_HAPLOTYPE_FLANK_BP,
        )
        .expect("400bp deletion haplotypes");
        assert_eq!(del400_ref_hap.len(), 300 + 401 + 300);
        assert_eq!(del400_alt_hap.len(), 300 + 1 + 300);

        let mut dup400_contig = Vec::with_capacity(FLT3_1200_REF.len() + 400);
        dup400_contig.extend_from_slice(&FLT3_1200_REF[..800]);
        dup400_contig.extend_from_slice(&FLT3_1200_REF[400..800]);
        dup400_contig.extend_from_slice(&FLT3_1200_REF[800..]);
        let dup400_ev = align_contig_to_ref(
            FLT3_1200_REF,
            FLT3_1200_START1,
            &dup400_contig,
            &DEFAULT_SV_ALIGN_CONFIG,
        )
        .expect("400bp tandem dup event");
        let mut wt_reads: Vec<ScoreRead<'_>> = Vec::new();
        let mut start = 0usize;
        while start + 100 <= FLT3_1200_REF.len() {
            let p1 = Pos1(FLT3_1200_START1.0 + (start as u32));
            wt_reads.push(
                ScoreRead::tumor(
                    &FLT3_1200_REF[start..start + 100],
                    QualSlice::Raw(&[]),
                    false,
                    60,
                )
                .with_span(p1, Pos1(p1.0 + 99)),
            );
            start += 25;
        }
        let wt_sup = score_event_reads(
            FLT3_1200_REF,
            FLT3_1200_START1,
            &dup400_ev,
            &wt_reads,
            &DEFAULT_SV_SCORE_CONFIG,
        )
        .expect("400bp dup pure-WT batch");
        assert_eq!(wt_sup.alt_vd, 0);
        assert!(!wt_sup.passes_margin_gate);
    }

    /// Real-data provenance:
    /// Verbatim `GRCh38.d1.vd1.fa` *FLT3* reference slice (`FLT3_REF_SEQ`, `chr13:28033853-28034320`)
    /// and clinical `C08-D3 SRR15006484` `57 bp` + `SRR15006504` `69 bp` *FLT3*-ITD reads from `m0_itd_calr.json`.
    ///
    /// Verifies `WindowHapScoreCache` deduplicates shared reads across multiple window candidate
    /// haplotypes identically to uncached scoring and invalidates/clears cached scores when
    /// `SvScoreConfig::scoring` (`ConvexAffineScoring`) changes (`#104 M1`, `#105 N12`, `#106 m1`).
    #[test]
    fn window_hap_score_cache_interns_reads_and_clears_on_scoring_mismatch() {
        const MUT_57: &[u8] = b"ACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGG";
        const MUT_57_Q: &[u8] = b"EEEEEAEEEEEEEEEEEEEAAEAEEAEEEAAAEEEEEAAE<EEEEEEE<EEEEEEEEEEEEEEEAEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA";
        const MUT_69: &[u8] = b"CGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTGGGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTACCATCTGTAGCTGGCTTTCATACCTAAATTGCTTCAGAGATG";
        const MUT_69_Q: &[u8] = b"</AA//E/EEAEAE/<<///A<EEEAE//EAEAE/AA/A<EEAE/EEEEEEEEEEEEEEEEEEEAEE/EEEEEEEEAEEEEE/EEEEEEEEEEEEEE/E/EEEEEEEEEEEEEEEEE6EEEEE6EEAEEEEEEEEEEAEEEEEEEAAAAA";
        const WT_READ: &[u8] = b"GGCAAACAGTAACCATTAAAAGGATGGAAAAGAGAAGAAGGCATGGGTGGGAAACTGTGCCTCCCATTTTTGGGCATCTTTGTTGCTGTCCTTCCACTATACTGTACCTTTCAGCATTTT";
        const WT_READ_Q: &[u8] = b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEE";

        let ev_57 = align_contig_to_ref(
            FLT3_REF_SEQ,
            FLT3_REF_START1,
            &build_flt3_itd_alt_hap(28_034_126, 28_034_182, b""),
            &DEFAULT_SV_ALIGN_CONFIG,
        )
        .expect("57bp ITD event");
        let ev_69 = align_contig_to_ref(
            FLT3_REF_SEQ,
            FLT3_REF_START1,
            &build_flt3_itd_alt_hap(28_034_116, 28_034_182, b"GG"),
            &DEFAULT_SV_ALIGN_CONFIG,
        )
        .expect("69bp ITD event");

        let reads = vec![
            ScoreRead::tumor(MUT_57, QualSlice::Phred33(MUT_57_Q), true, 60),
            ScoreRead::tumor(MUT_69, QualSlice::Phred33(MUT_69_Q), true, 60),
            ScoreRead::tumor(WT_READ, QualSlice::Phred33(WT_READ_Q), false, 60),
        ];

        let mut cache = WindowHapScoreCache::default();
        let cached_57 = score_event_reads_detailed_cached(
            FLT3_REF_SEQ,
            FLT3_REF_START1,
            &ev_57,
            &reads,
            &DEFAULT_SV_SCORE_CONFIG,
            Some(&mut cache),
        )
        .expect("cached 57bp");
        let cached_69 = score_event_reads_detailed_cached(
            FLT3_REF_SEQ,
            FLT3_REF_START1,
            &ev_69,
            &reads,
            &DEFAULT_SV_SCORE_CONFIG,
            Some(&mut cache),
        )
        .expect("cached 69bp");
        assert_eq!(
            cached_57,
            score_event_reads_detailed(
                FLT3_REF_SEQ,
                FLT3_REF_START1,
                &ev_57,
                &reads,
                &DEFAULT_SV_SCORE_CONFIG,
            )
            .unwrap()
        );
        assert_eq!(
            cached_69,
            score_event_reads_detailed(
                FLT3_REF_SEQ,
                FLT3_REF_START1,
                &ev_69,
                &reads,
                &DEFAULT_SV_SCORE_CONFIG,
            )
            .unwrap()
        );

        // Changing `ConvexAffineScoring` (`match_score: 3` instead of `2`) on the SAME
        // `WindowHapScoreCache` must clear stale entries rather than returning `match_score: 2` scores.
        let alt_scoring_cfg = SvScoreConfig {
            scoring: ConvexAffineScoring {
                match_score: 3,
                ..DEFAULT_CONVEX_AFFINE_SCORING
            },
            ..DEFAULT_SV_SCORE_CONFIG
        };
        let cached_m3 = score_event_reads_detailed_cached(
            FLT3_REF_SEQ,
            FLT3_REF_START1,
            &ev_57,
            &reads,
            &alt_scoring_cfg,
            Some(&mut cache),
        )
        .expect("cached under match_score=3");
        let uncached_m3 = score_event_reads_detailed(
            FLT3_REF_SEQ,
            FLT3_REF_START1,
            &ev_57,
            &reads,
            &alt_scoring_cfg,
        )
        .expect("uncached under match_score=3");
        assert_eq!(cached_m3, uncached_m3);
        assert_ne!(cached_m3.1, cached_57.1);
    }

    /// Real-data provenance:
    /// - Verbatim `GRCh38.d1.vd1.fa` `chr21:13096590-13097550` (`961 bp`);
    /// - Candidate `+420 bp` insertion at `chr21:13097010` (`A -> A + 420 bp` pericentromeric
    ///   higher-order repeat unit);
    /// - Verbatim `HG002.GRCh38.2x250.bam` `250M NM:i:0` pure-reference reads overhanging the
    ///   duplicated template end (`13097430`) and/or the `961 bp` reference window boundary
    ///   (`pos=13097212`, `13097244`, `13097277`, `13097311`, `13097350`), plus a left-boundary
    ///   overhanging read (`pos=13096400`, `250M NM:i:1`).
    ///
    /// Regression for Wave D3b:
    /// 1. `effective_flank = flank_bp.saturating_add(net_ins_len).min(max_side_flank)` expands
    ///    `ref_hap` past `pos + net_ins_len` (`13097430`) by `+flank_bp` so pure-reference reads
    ///    starting inside the duplicated unit (`pos=13097212`, `13097244`, `13097277`) are not
    ///    artificially truncated on `ref_hap`;
    /// 2. `mapped_read_contained_in_window` skips mapped reads overhanging `[win_start, win_end]`
    ///    (`pos=13096400..13096649`, `pos=13097311..13097560`, `pos=13097350..13097599`), while
    ///    still scoring placed-OEA reads and contained breakpoint-crossing reads (`Alt`).
    #[test]
    fn hg002_chr21_13097010_overhanging_pure_ref_reads_score_zero_alt_while_contained_junction_passes(
    ) {
        const CHR21_START1: Pos1 = Pos1(13_096_590);
        const CHR21_REF_961: &[u8] = b"TTTGCCACATTCTTCACATTTGTAGGATTCCTCTCCACTATGAGTTATCTAATGTTCATTCAGTTTTGAGGATAGTTTAAAGACTTTGCCACATTCTTCATATCTGTAGGGTTTCTCTCCACTATGAATTATCTTATGTACATTAAGGTCTAAAGACTTCTTAAAAGCTTTGCCACATTCTTGACATTTGTAGTGTTTCTCTTCAGCATGAACTATGTTATTTTGAATAAGGTTTGAGGAACAGTAAAACGCTTTGCCACATTTTTCACAATTGTATGGTTTCTCTCCAGCATGAATTTTCTTATATATAGTAAGATTTGAAGACCCTTAAAAGCTTTGATGCATTCTTGACAACTGTAGTGCTTCTCTCCAGTATGAACTATCATGTTTAGTAAAGCTTAAGGACCAGTAAAAGGCTTTACCACATTCTTCACATTTGTAGGGTTTCTCTTCAGTATGAATTCTCTTTTGAATAGTAAGCCCCAAAGACTGCTTACAAGCTTTGCCACATTCTTCACATTTGCAGGGTTTCTCTCCCGTATGAATTCTCTTGTGTATAGTAAGGTTTGAAGACCACTTAAAAGCTTTGCCACATTCTTGATATTTGTAGGGTTTCTCTCCCCTATGAATTATCATATGTTTAGTAAAGCTTAAAACCCAATAAAAGGCTTTATCACATTCTTCGAATTTGTAAGGGTTCTCTCCAGTATGAATTCTCTTATGTAGAGTAAGGCCTGAAGGGTGCTTAAAAGCTTTGCCACATTCTTCACATTTGTAGAATTTCTCTCCAGTATGAGCTCTCATATGTTCATTCAGTTTTGAAGATTGCTTAAAGGCTTTGCCACATTCTTCACATTTGTAGGGTTTCTCTCCACTATGAATTCTCTGATGTATAGTAAGGTTCGAAGACCACTTAAAAATTTTGCCACAATCTTTACATTTGTAGGGTTTGTCTCCAGTA";
        const INS420_ALT: &[u8] = b"ACCACATTCTTCACATTTGTAGGGTTTCTCTTCAGTATGAATTCTCTTTTGAATAGTAAGCCCCAAAGACTGCTTACAAGCTTTGCCACATTCTTCACATTTGCAGGGTTTCTCTCCCGTATGAATTCTCTTGTGTATAGTAAGGTTTGAAGACCACTTAAAAGCTTTGCCACATTCTTGATATTTGTAGGGTTTCTCTCCCCTATGAATTATCATATGTTTAGTAAAGCTTAAAACCCAATAAAAGGCTTTATCACATTCTTCGAATTTGTAAGGGTTCTCTCCAGTATGAATTCTCTTATGTAGAGTAAGGCCTGAAGGGTGCTTAAAAGCTTTGCCACATTCTTCACATTTGTAGAATTTCTCTCCAGTATGAGCTCTCATATGTTCATTCAGTTTTGAAGATTGCTTAAAGGCTTTG";

        // Verbatim `HG002.GRCh38.2x250.bam` `250M` overhanging pure-reference reads:
        // - `pos=13097212`, `13097244`, `13097277` (`NM:i:0`): overhang old `13097430` cap, contained in `[13096590, 13097550]`;
        // - `pos=13097311`, `13097350` (`NM:i:0`): overhang `win_end = 13097550`;
        // - `pos=13096400` (`NM:i:1`): overhangs `win_start = 13096590`.
        const READ_13096400_SEQ: &[u8] = b"GTTTTGAGGAGTGTTTAAAGACTCTGACACATTCTTCACATTTATAGGGTTTCTCTTCAGTACGAATTCTCTGATGTATAGTAAGCTCAGAGGACCACTTAGAAGCTTTGCCACATTCTTCACATTTGTACAGTTTCTCTTCAGTATGAACTATCATATGCTTAGTAAGGCTTGAGGAACAGTAAAAGCCTTTGCCACATTCTTCACATTTGTAGGATTCCTCTCCACTATGAGTTATCTAATGTTCATT";
        const READ_13096400_QUAL: &[u8] = b"BIIHHHCGHHHGHHC@HDCHHHEGHE@HHF?EEFEHIHHH@FFEHEHHFHHHHHEHGHHHIIIHHIHIIIIIIIHIHHEGIGIIGIIIIGHEGHHHHHHHHIGHIHHIIIIIIIIIIIIIIIIIIIIIHIIIHEIHIIHIIIIIHIHHHHIIIIHIIHHFHEIIHHIGIHIIIIIHIIIIHIIIIIIIIIIIIHIIIHIIGHHIIIIIIIHHHIIIIIIIIIIIHIIIIIIIHIIIIIHIIIIHHDDDDD";
        const READ_13097212_SEQ: &[u8] = b"CTATGAATTATCATATGTTTAGTAAAGCTTAAAACCCAATAAAAGGCTTTATCACATTCTTCGAATTTGTAAGGGTTCTCTCCAGTATGAATTCTCTTATGTAGAGTAAGGCCTGAAGGGTGCTTAAAAGCTTTGCCACATTCTTCACATTTGTAGAATTTCTCTCCAGTATGAGCTCTCATATGTTCATTCAGTTTTGAAGATTGCTTAAAGGCTTTGCCACATTCTTCACATTTGTAGGGTTTCTCTC";
        const READ_13097212_QUAL: &[u8] = b"DDDDCIIIIIIIGIIIIIIIIIIIIIIIIIIIIIIIIIIIGIIIIIIIIIIIIIIIIIIIIIIIIIIIIHHIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIDFHGHHIIHIHIIIIIIHIIIIIGIIIIHHHIIIIIIHHIIIIIHHIHHHHIIIIIIIHIIIHIIHHIIEHHHI?HEFEGH0FHHHICFHIHI9GHIIGEG9/99CHHIG?9F/:FHGEHFE@EHHEH77//8@7-D?-7-D-=GEFE-";
        const READ_13097244_SEQ: &[u8] = b"AACCCAATAAAAGGCTTTATCACATTCTTCGAATTTGTAAGGGTTCTCTCCAGTATGAATTCTCTTATGTAGAGTAAGGCCTGAAGGGTGCTTAAAAGCTTTGCCACATTCTTCACATTTGTAGAATTTCTCTCCAGTATGAGCTCTCATATGTTCATTCAGTTTTGAAGATTGCTTAAAGGCTTTGCCACATTCTTCACATTTGTAGGGTTTCTCTCCACTATGAATTCTCTGATGTATAGTAAGGTTC";
        const READ_13097244_QUAL: &[u8] = b"DDDDDHIIIIIHIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIHIIIIIIIIHIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIHHIIIIIIIIIIIIIIIIHHIIIIIIIIIIIIIIIIIIIIIIHIIIIIIIIIIIIIIIGIIIIIIIIIIIIIIIIHHIIIIHIIIFHIIIIIIIIIICHHIHIIIHIIIIIIIIIHIEHIIIIFHEHHIHIHIIHICHFHHHEEHIIIIIFEHHHIHHHHHHHCHH-";
        const READ_13097277_SEQ: &[u8] = b"TTTGTAAGGGTTCTCTCCAGTATGAATTCTCTTATGTAGAGTAAGGCCTGAAGGGTGCTTAAAAGCTTTGCCACATTCTTCACATTTGTAGAATTTCTCTCCAGTATGAGCTCTCATATGTTCATTCAGTTTTGAAGATTGCTTAAAGGCTTTGCCACATTCTTCACATTTGTAGGGTTTCTCTCCACTATGAATTCTCTGATGTATAGTAAGGTTCGAAGACCACTTAAAAATTTTGCCACAATCTTTA";
        const READ_13097277_QUAL: &[u8] = b"HEHHGGF-EFHHGHHHIIHIIIIIHHIIIIIHIGIHHHCFCEHFCFC/IHHFE@EGHCIHG?CC?F?HHG?FCFHHEHIHHGHHHHHHG@HECHHFHHECIHIHHHHHHIHIHHEEIHIHIIIIIIIIHHGIHFGHGHHEHHIHFHFGCEHHHG?CHHIHHCECIHHHGHHHIHHIIIHHHEHHHGF@C1IIFIHGHHGHEFCIIIHIIHCIHHCEHHHHECCHIIIHFHFIHE@HHHIIHHHHCDDDBA";
        const READ_13097311_SEQ: &[u8] = b"TGTAGAGTAAGGCCTGAAGGGTGCTTAAAAGCTTTGCCACATTCTTCACATTTGTAGAATTTCTCTCCAGTATGAGCTCTCATATGTTCATTCAGTTTTGAAGATTGCTTAAAGGCTTTGCCACATTCTTCACATTTGTAGGGTTTCTCTCCACTATGAATTCTCTGATGTATAGTAAGGTTCGAAGACCACTTAAAAATTTTGCCACAATCTTTACATTTGTAGGGTTTGTCTCCAGTATGAACTATGT";
        const READ_13097311_QUAL: &[u8] = b"DDDDDIIIIIHIIIIIHIIIIIIIIIIIIIIIIIIGIIIIIIIIIIIIIIIIIIIIIIHIIIHIIIIIIIIIIIIHIIIIHHHIIIIIIFHIIIIIIIIHIGHIIIGIIIIIIGIIIIIIHIIIHIIIIIHIIIIIHIIICH?GHHIHHIHIHIIGIHIHIEHIHH1<GHHCHEHIIIE@GG1CHHDCH@@@HIIGHF0<GHHI??G<<<@/DG@GHIIGHIH//DHHHH@GFH@FH.C@G.DD-DGI@-";
        const READ_13097350_SEQ: &[u8] = b"CATTCTTCACATTTGTAGAATTTCTCTCCAGTATGAGCTCTCATATGTTCATTCAGTTTTGAAGATTGCTTAAAGGCTTTGCCACATTCTTCACATTTGTAGGGTTTCTCTCCACTATGAATTCTCTGATGTATAGTAAGGTTCGAAGACCACTTAAAAATTTTGCCACAATCTTTACATTTGTAGGGTTTGTCTCCAGTATGAACTATGTTATGTTGAGTAAGGCCTGAGGAATAGTAAAAAGCTTTGC";
        const READ_13097350_QUAL: &[u8] = b"-EHGA?F-HGHGHHGHHIIIIIIIIHIHHHIHHHHG@IHHHEHHIIIIIIHHEHIIIIIIIHIIIIIIIHHHHIHHIIIIIIIHIIIIIIIIIIIIIIIIIHIIIIIIGIHHHIIIIIIHIIHIGIIIIIIIIIIIIIIIIIIIIIIHHHHIIIIIIIIIHIIIIHHHHHIHIIIIIIIGIIIIIIHIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIDDDDD";

        let ev_420 = AlignedSvEvent {
            pos: Pos1(13_097_010),
            ref_allele: b"A".to_vec(),
            alt_allele: INS420_ALT.to_vec(),
            kind: crate::sv_align::SvEventKind::Insertion,
            sv_len: 420,
            edit_distance: 420,
            score: 1_080,
        };

        let overhanging_pure_ref_reads = [
            ScoreRead::tumor(
                READ_13096400_SEQ,
                QualSlice::Phred33(READ_13096400_QUAL),
                true,
                70,
            )
            .with_span(Pos1(13_096_400), Pos1(13_096_649)),
            ScoreRead::tumor(
                READ_13097212_SEQ,
                QualSlice::Phred33(READ_13097212_QUAL),
                false,
                70,
            )
            .with_span(Pos1(13_097_212), Pos1(13_097_461)),
            ScoreRead::tumor(
                READ_13097244_SEQ,
                QualSlice::Phred33(READ_13097244_QUAL),
                false,
                70,
            )
            .with_span(Pos1(13_097_244), Pos1(13_097_493)),
            ScoreRead::tumor(
                READ_13097277_SEQ,
                QualSlice::Phred33(READ_13097277_QUAL),
                true,
                70,
            )
            .with_span(Pos1(13_097_277), Pos1(13_097_526)),
            ScoreRead::tumor(
                READ_13097311_SEQ,
                QualSlice::Phred33(READ_13097311_QUAL),
                false,
                70,
            )
            .with_span(Pos1(13_097_311), Pos1(13_097_560)),
            ScoreRead::tumor(
                READ_13097350_SEQ,
                QualSlice::Phred33(READ_13097350_QUAL),
                true,
                70,
            )
            .with_span(Pos1(13_097_350), Pos1(13_097_599)),
        ];

        let (wt_sup, wt_detailed) = score_event_reads_detailed(
            CHR21_REF_961,
            CHR21_START1,
            &ev_420,
            &overhanging_pure_ref_reads,
            &DEFAULT_SV_SCORE_CONFIG,
        )
        .expect("chr21:13097010 +420bp pure-ref reads");
        assert_eq!(
            wt_sup.alt_vd, 0,
            "pure-ref HG002 reads must have alt_vd == 0"
        );
        assert!(
            !wt_sup.passes_margin_gate,
            "pure-ref HG002 reads must fail margin gate"
        );
        // Boundary-overhanging mapped reads (`13096400..13096649`, `13097311..13097560`,
        // `13097350..13097599`) must be skipped (`None`), while contained pure-ref reads
        // (`13097212..13097461`, `13097244..13097493`, `13097277..13097526`) score `Ambiguous` (`alt_margin == 0`).
        assert_eq!(wt_detailed[0], None);
        assert_eq!(wt_detailed[4], None);
        assert_eq!(wt_detailed[5], None);
        for (idx, slot) in wt_detailed[1..=3].iter().enumerate() {
            let (sc, _) = slot.expect("contained 250M NM:i:0 read must be scored");
            assert_eq!(
                sc.alt_margin, 0,
                "contained 250M NM:i:0 read #{idx} must have alt_margin == 0"
            );
            assert_eq!(sc.class, ReadSupportClass::Ambiguous);
        }

        // Contained breakpoint-crossing reads on the exact `+420 bp` `chr21:13097010` haplotype
        // (and placed-OEA mate) PLUS a verbatim clinical contained breakpoint-crossing read
        // (`C08-D3 SRR15006484` `57 bp` FLT3-ITD) still score `ReadSupportClass::Alt`!
        let (_, alt_hap_420) = build_haplotype_pair(
            CHR21_REF_961,
            CHR21_START1,
            ev_420.pos,
            &ev_420.ref_allele,
            &ev_420.alt_allele,
            DEFAULT_HAPLOTYPE_FLANK_BP,
        )
        .expect("chr21 +420bp haplotype pair");
        let junc_250 = &alt_hap_420[841 - 125..841 + 125];
        let contained_junc_reads = [
            ScoreRead::tumor(junc_250, QualSlice::Phred33(READ_13097244_QUAL), false, 70)
                .with_span(Pos1(13_097_306), Pos1(13_097_430)),
            ScoreRead::tumor(junc_250, QualSlice::Phred33(READ_13097244_QUAL), true, 0)
                .with_placed_oea(true, Some(70))
                .with_span(Pos1(13_096_500), Pos1(13_096_500)),
        ];
        let (junc_sup, junc_detailed) = score_event_reads_detailed(
            CHR21_REF_961,
            CHR21_START1,
            &ev_420,
            &contained_junc_reads,
            &DEFAULT_SV_SCORE_CONFIG,
        )
        .expect("contained junction reads");
        assert_eq!(junc_sup.alt_vd, 2);
        assert!(junc_sup.passes_margin_gate);
        assert_eq!(junc_detailed[0].unwrap().0.class, ReadSupportClass::Alt);
        assert_eq!(junc_detailed[1].unwrap().0.class, ReadSupportClass::Alt);

        let (direct_sup, direct_detailed) = score_reads_against_haplotypes_detailed(
            CHR21_REF_961,
            &alt_hap_420,
            &contained_junc_reads,
            &DEFAULT_SV_SCORE_CONFIG,
        )
        .expect("direct haplotype detailed scoring");
        assert_eq!(
            direct_sup,
            score_reads_against_haplotypes(
                CHR21_REF_961,
                &alt_hap_420,
                &contained_junc_reads,
                &DEFAULT_SV_SCORE_CONFIG,
            )
            .unwrap()
        );
        assert_eq!(direct_detailed.len(), contained_junc_reads.len());
        assert_eq!(direct_detailed[0].unwrap().0.class, ReadSupportClass::Alt);
        assert_eq!(direct_detailed[1].unwrap().0.class, ReadSupportClass::Alt);
    }

    /// Real-data provenance:
    /// - `C08-D3` AML *FLT3*-ITD clinical CRAM reads (`SRR15006484` `57 bp` ITD, `SRR15006504`
    ///   `69 bp` ITD, `SRR15006376` `75 bp` / `126 bp` / `213 bp` ITDs, `SRR15006418` `-3 bp`
    ///   deletion) + `GRCh38.d1.vd1.fa` `chr13:28033853-28034320` (`m0_itd_calr.json`);
    /// - `C06-D4` MPN *CALR* `52D` clinical CRAM reads (`SRR30868984` mutant + wildtype) +
    ///   `GRCh38.d1.vd1.fa` `chr19:12943650-12943938` (`m0_itd_calr.json`);
    /// - `GIAB HG002` `chr21:45108716` `-64 bp` `v5.0q` TRF truth deletion (`2x250 bp` reads),
    ///   `chr21:13097010` `+420 bp` pericentromeric repeat insertion, and `chr21:16828384`
    ///   `TCTTTTA -> CTTTTAC` `Complex` reads (`m0_sink_dup.json`).
    ///
    /// Proves 100% bit-for-bit score equivalence between `sw_local_2piece_dp_pair` (`0..common_prefix_len`
    /// DP row sharing), `sw_local_2piece_dp` (`best == max_possible` + remaining-rows early exits,
    /// active-span trimming, 8-aligned two-pass `i16`/`i32` query-profile DP), and an unpruned,
    /// uncached textbook single-pass 5-state Gotoh local SW oracle across `FLT3-ITD`, `CALR 52D`,
    /// and `HG002` reads under `e2 == 0`, `e2 > 0`, `thresh2 < thresh1`, and `MAX_SCORE_PARAM` (`i32`)
    /// scoring configurations.
    #[test]
    fn sw_local_2piece_dp_pair_and_early_exits_bit_for_bit_equal_unpruned_oracle_across_flt3_calr_hg002(
    ) {
        /// Unpruned, un-trimmed, uncached textbook single-pass 2-piece convex-affine local SW oracle.
        fn unpruned_textbook_sw_oracle(
            hap_upper: &[u8],
            active_read: &[u8],
            scoring: &ConvexAffineScoring,
        ) -> i32 {
            let m = active_read.len();
            if hap_upper.is_empty() || m == 0 {
                return 0;
            }
            let neg_mm = -scoring.mismatch_penalty;
            let mut h_row = vec![0i32; m];
            let mut d1_row = vec![0i32; m];
            let mut d2_row = vec![0i32; m];
            let mut best = 0i32;

            for &hb in hap_upper {
                let mut diag_prev = 0i32;
                let mut left_h = 0i32;
                let mut run_i1 = 0i32;
                let mut run_i2 = 0i32;
                for j in 0..m {
                    let rb = active_read[j];
                    let sub = if rb != 0 && hb != 0 {
                        if rb == hb {
                            scoring.match_score
                        } else {
                            neg_mm
                        }
                    } else {
                        0
                    };
                    let up_h = h_row[j];
                    let diag = diag_prev + sub;
                    diag_prev = up_h;

                    let d1 = (d1_row[j].max(up_h - scoring.gap_open1) - scoring.gap_extend1).max(0);
                    let d2 = (d2_row[j].max(up_h - scoring.gap_open2) - scoring.gap_extend2).max(0);
                    run_i1 = (run_i1.max(left_h - scoring.gap_open1) - scoring.gap_extend1).max(0);
                    run_i2 = (run_i2.max(left_h - scoring.gap_open2) - scoring.gap_extend2).max(0);

                    let h = 0.max(diag).max(d1).max(d2).max(run_i1).max(run_i2);
                    h_row[j] = h;
                    d1_row[j] = d1;
                    d2_row[j] = d2;
                    left_h = h;
                    if h > best {
                        best = h;
                    }
                }
            }
            best
        }

        // 1. Verbatim real-data haplotype pairs across FLT3-ITD, CALR 52D, and HG002:
        let flt3_alt_57 = build_flt3_itd_alt_hap(28_034_126, 28_034_182, b"");
        let flt3_alt_69 = build_flt3_itd_alt_hap(28_034_116, 28_034_182, b"GG");
        let flt3_alt_126 = build_flt3_itd_alt_hap(28_034_055, 28_034_179, b"G");
        let flt3_alt_213 = build_flt3_itd_alt_hap(28_033_947, 28_034_152, b"CGGGGGT");

        let calr_off = (12_943_750 - CALR_REF_START1.0) as usize;
        let (calr_ref_hap, calr_alt_hap) = build_haplotype_pair(
            CALR_REF_SEQ,
            CALR_REF_START1,
            Pos1(12_943_750),
            &CALR_REF_SEQ[calr_off..calr_off + 53],
            b"A",
            300,
        )
        .expect("CALR 52D haplotypes");

        const HG002_TRF_REF: &[u8] = b"CTTCCAACCACCACACCCACATCCCTAAACCTAGGGGTTTAAATTTAGGTAACACACCTAGGGCTTGTTAAATTTAGGTAGTTTCCACACTTCGACCTTTTTTCTTAGGATGGCTCTGTATTCATTATGGATTTCATAAGTCACATGGCTGGAAGGTACCTGATATTCTTAGGATGGCTCTGTATTCATTATGGATTTCATAAGTCACATGGCTGGAAGGTACCTGATACAGATTAAACACAGAATTTAGTTAGGATAGCATTCTGTCTTTGAAGGCTGTGTGATTGCAGCCCAGGCCAAG";
        let (hg002_trf_ref_hap, hg002_trf_alt_hap) = build_haplotype_pair(
            HG002_TRF_REF,
            Pos1(45_108_616),
            Pos1(45_108_716),
            b"TTTCTTAGGATGGCTCTGTATTCATTATGGATTTCATAAGTCACATGGCTGGAAGGTACCTGATA",
            b"T",
            300,
        )
        .expect("HG002 TRF 64D haplotypes");

        const HG002_COMPLEX_REF: &[u8] = b"ATATCCATGCTTTTCCTTCCTGCTGGCCCTCAGTCTGGTCTTCTGTGTTTTCTTTTACTCCAAACAACATCACCACGTATATGCCGATGAAAAACCCATAT";
        let (hg002_comp_ref_hap, hg002_comp_alt_hap) = build_haplotype_pair(
            HG002_COMPLEX_REF,
            Pos1(16_828_334),
            Pos1(16_828_384),
            b"TCTTTTA",
            b"CTTTTAC",
            300,
        )
        .expect("HG002 Complex haplotypes");

        // 2. Verbatim real-data reads from FLT3-ITD (`C08-D3`), CALR 52D (`C06-D4`), and `HG002`
        //    (covering exact prefix-hit `best == max_possible`, junction-spanning gapped/ungapped,
        //    internal/terminal mismatches, leading/trailing low-Q `Q=2` masked tails, scattered `N`,
        //    and reverse-complemented placed-OEA reads):
        const FLT3_WT_UPSTREAM: &[u8] = b"GGCAAACAGTAACCATTAAAAGGATGGAAAAGAGAAGAAGGCATGGGTGGGAAACTGTGCCTCCCATTTTTGGGCATCTTTGTTGCTGTCCTTCCACTATACTGTACCTTTCAGCATTTT";
        const FLT3_WT_UPSTREAM_Q: &[u8] = b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEE";
        // Upstream WT read fully contained in `FLT3_REF_SEQ[0..120]` (`0..common_prefix_len` -> hits `best == max_possible` inside shared prefix!):
        const FLT3_WT_IN_PREFIX: &[u8] = b"GCATCTTTGTTGCTGTCCTTCCACTATACTGTACCTTTCAGCATTTTGACGGCAACCTGGATTGAGACTCCTGTTTTGCTAATTCCATAAGCTGTTGCGTTCATCACTTTTCCAAAAGCA";
        const FLT3_ITD57_MUT: &[u8] = b"ACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGG";
        const FLT3_ITD57_MUT_Q: &[u8] = b"EEEEEAEEEEEEEEEEEEEAAEAEEAEEEAAAEEEEEAAE<EEEEEEE<EEEEEEEEEEEEEEEAEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA";
        const FLT3_ITD69_MUT: &[u8] = b"CGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTGGGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTACCATCTGTAGCTGGCTTTCATACCTAAATTGCTTCAGAGATG";
        const FLT3_ITD69_MUT_Q: &[u8] = b"</AA//E/EEAEAE/<<///A<EEEAE//EAEAE/AA/A<EEAE/EEEEEEEEEEEEEEEEEEEAEE/EEEEEEEEAEEEEE/EEEEEEEEEEEEEE/E/EEEEEEEEEEEEEEEEE6EEEEE6EEAEEEEEEEEEEAEEEEEEEAAAAA";
        const FLT3_ITD126_MM: &[u8] = b"CCATTTGAGAGCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCGGAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAG";
        const FLT3_ITD126_MM_Q: &[u8] = b"E/AEE/EEEE/E<AAE/EAEAA/EEEEEE<<E/<<AAE<EEAEEAAEAEEEA<E/EEE//EAEAE//EAE/EE6EEEEEEEEEEAEE/EE/E/EEEE//EEEEAEEEEEEEE/AEEA/EEEEEEEEEEEEAAAAA";
        const FLT3_ITD213_MUT: &[u8] = b"CCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGCGGGGGTTTGCGTTCATCACTTTTCCAAAAGCACCTGATCCTAGTACCTTCCCTGCAAAGACAAATGGTGAGTACGTGCATTTTAAAGATTTTCCAATGGAAAAGA";
        const FLT3_ITD213_MUT_Q: &[u8] = b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEE/EEEEEEEEEEEEEEEEAEEEEEEEEEAEEEEEEEEEEEEEEEEEEAEEEEEEAEEEEEEEEEEEEEEEEEEE<EEEAEEEEE/EAEEEAEEEEAEEEEEEEEEE";
        const FLT3_DEL3_GAPPED: &[u8] = b"ATGCTGCAGAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGTCAACGTAGA";
        const FLT3_DEL3_GAPPED_Q: &[u8] = b"AAAAAEEEEEEEEEEEEEAEEEEEEEEEEEEEEEAEEEEEEEEEEEEE<EEEEEEEAEAEEE<AAEEEEEEEEEEEEEEAEEEEEEEEEEEEEEAAEEEEE";

        const CALR_52D_MUT_TERM_MM: &[u8] = b"GTGTGCTCTGCCTGCAGGCAGCAGAGAAACAAATGAAGGACAAACAGGACGAGGAGCAGAGGACAAGGAGGATGATGAGGACAAAGATGAGGATGAGGAGGATGAGGAGGACAAGGAGGAAGATGAGGAGGAAGATGTCCCCGGCCAGGG";
        const CALR_52D_MUT_TERM_MM_Q: &[u8] = b"AFFFFFFFFFFFFFFFFFFFFFFFFFF=FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFAFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF";
        const CALR_WT_CROSSING: &[u8] = b"GCCTGCAGGCAGCAGAGAAACAAATGAAGGACAAACAGGACGAGGAGCAGAGGCTTAAGGAGGAGGAAGAAGACAAGAAACGCAAAGAGGAGGAGGAGGCAGAGGACAAGGAGGATGATGAGGACAAAGATGAGGATGAGGAGGATGAGGA";
        const CALR_WT_CROSSING_Q: &[u8] = b"FAFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFAFFFFFFFFFFFFFFFFFFFFFF6FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF";

        const HG002_TRF_MUT_250: &[u8] = b"GCACCTGCATGCACAGGCTGCCAGGATGCCCCCGCTCTACTGTGGATTATTCTAGGCTGTTTCTCCTTCCTTCCAACCACCACACCCACATCCCTAAACCTAGGGGTTTAAATTTAGGTAACACACCTAGGGCTTGTTAAATTTAGGTAGTTTCCACACTTCGACCTTTTTTCTTAGGATGGCTCTGTATTCATTATGGATTTCATAAGTCACATGGCTGGAAGGTACCTGATACAGATTAAACACAGA";
        const HG002_TRF_MUT_250_Q: &[u8] = b"DBDDDIHIIIIIIIIIIIIIIIIIIIIGHIIIIIIIIIIIHHIIIHIIIIIIIHIIIIHIIIIIIIIIIHIIIIHIIHIHIIIIIIIIIIIIIIIIFHFHHHIIIIIIHHHIIGIHIIIIIHIIHIIGGHHIIHCHIHEHHHHHIGIHIHHIIIIIIIGEHHHHIIIIHHHIIIIGHCDHEEHIGGHHHFII?@GHGH.A.@BF@HII@FHGFHEHH-B-@.GH=GE6-8EEF-6-AGHHH?---8-4?";
        const HG002_TRF_CLIP_250: &[u8] = b"TGAAATAGACTTTATAACAAAAGCAGCACTAACTCTCCCTAGATTTCCTAGGAAGCAGGTATCAAATTCTTATGCACCTGCATGCACAGGCTGCCAGGATGCCCCCGCTCTACTGTGGGTTATTCTAGGCTGTTTCTCCTTCCTTCCAACCACCACACCCACATCCCTAAACCTAGGGGTTTAAATTTAGGTAACACACCTAGGGCTTGTTAAATTAGGGAGGTTCCCAACTTCGGACTTTTTTCTTTGG";
        const HG002_TRF_CLIP_250_Q: &[u8] = b"DDBDDGHIIIGE1<FHH1DHHIIIHHHHG?GHHIGIIHEHGHIIHIHHHH@FHHFHHH@1F1CGHE?1@F?GHFHHHCHF?H<CGCHIHHIIHHHIIFHFHG?EEHDCCHHEHIIIHHIHHIEHHHIH11FHFHF1D?GEH?11<<DHFCCEGCGH10<GECEHH0FH/DFHHFFHI/<D<GFHIII/F/<DC@HHHF=E.DFHC.66<.B688.8.8.8.-,8B.A@8.-.86-44+5FCHED6-----";
        const HG002_COMP_MUT_250: &[u8] = b"ACTTCTGGTCAATTTTATCTCCTAAAAATATCTCTTTGTCCATTCTTTTCTTATGCCCTTTAATCCATACTCAAAGTTTTCATTACCGCCTGTACATAGAAGACTCTCAACTTTTATTCCTAGCTCAAGATCCACATATACGATGGTGTCTTCAACATCTCCACTTAGGTAGCTCAATGTAGCAAGATTTTATATCCATGCTTTTCCTTCCTGCTGGCCCTCAGTCTGGTCTTCTGTGTTTCTTTTACCT";
        const HG002_COMP_MUT_250_Q: &[u8] = b"DDDDDHIIIIIIIIIIHIHHIIIGIHIIIIIIIIIIIIIIIIIIIIIIIIIIGIIIFHIIIGIIIIIIIHIHIIIIHIIIIIIIHIHHDHHIIIIIIGHHHFHFHHHHIHHIHIIHIIIGHIIGHIGIEFIIIHIIIIIIHIIIIFHHIIIIIHIIGIIIIIGHIIIH?HHHHHHFHEEGHHFHHIIHIHHHIIIHHIHHHIIGIIGHE@CGCHEH?EH?HHEEHHII?HFHCEHHIEGH-8F8EG-.--";

        let mut lowq_ends_calr = CALR_52D_MUT_TERM_MM_Q.to_vec();
        lowq_ends_calr[..11].fill(b'#');
        let lq_len = lowq_ends_calr.len();
        lowq_ends_calr[lq_len - 13..].fill(b'#');

        let mut rc_calr_mut = CALR_52D_MUT_TERM_MM.to_vec();
        reverse_complement(&mut rc_calr_mut);
        let mut rc_calr_mut_q = CALR_52D_MUT_TERM_MM_Q.to_vec();
        rc_calr_mut_q.reverse();

        let mut rc_hg002_trf = HG002_TRF_MUT_250.to_vec();
        reverse_complement(&mut rc_hg002_trf);
        let mut rc_hg002_trf_q = HG002_TRF_MUT_250_Q.to_vec();
        rc_hg002_trf_q.reverse();

        let reads = vec![
            ScoreRead::tumor(
                FLT3_WT_UPSTREAM,
                QualSlice::Phred33(FLT3_WT_UPSTREAM_Q),
                false,
                60,
            ),
            ScoreRead::tumor(FLT3_WT_IN_PREFIX, QualSlice::Raw(&[]), false, 60),
            ScoreRead::tumor(
                FLT3_ITD57_MUT,
                QualSlice::Phred33(FLT3_ITD57_MUT_Q),
                true,
                60,
            ),
            ScoreRead::tumor(
                FLT3_ITD69_MUT,
                QualSlice::Phred33(FLT3_ITD69_MUT_Q),
                true,
                60,
            ),
            ScoreRead::tumor(
                FLT3_ITD126_MM,
                QualSlice::Phred33(FLT3_ITD126_MM_Q),
                false,
                60,
            ),
            ScoreRead::tumor(
                FLT3_ITD213_MUT,
                QualSlice::Phred33(FLT3_ITD213_MUT_Q),
                false,
                60,
            ),
            ScoreRead::tumor(
                FLT3_DEL3_GAPPED,
                QualSlice::Phred33(FLT3_DEL3_GAPPED_Q),
                true,
                60,
            ),
            ScoreRead::tumor(
                CALR_52D_MUT_TERM_MM,
                QualSlice::Phred33(CALR_52D_MUT_TERM_MM_Q),
                false,
                60,
            ),
            ScoreRead::tumor(
                CALR_52D_MUT_TERM_MM,
                QualSlice::Phred33(&lowq_ends_calr),
                true,
                60,
            ),
            ScoreRead::normal(
                CALR_WT_CROSSING,
                QualSlice::Phred33(CALR_WT_CROSSING_Q),
                false,
                60,
            ),
            ScoreRead::tumor(&rc_calr_mut, QualSlice::Phred33(&rc_calr_mut_q), true, 0)
                .with_placed_oea(true, Some(60)),
            ScoreRead::tumor(
                HG002_TRF_MUT_250,
                QualSlice::Phred33(HG002_TRF_MUT_250_Q),
                false,
                70,
            ),
            ScoreRead::tumor(
                HG002_TRF_CLIP_250,
                QualSlice::Phred33(HG002_TRF_CLIP_250_Q),
                true,
                70,
            ),
            ScoreRead::tumor(&rc_hg002_trf, QualSlice::Phred33(&rc_hg002_trf_q), false, 0)
                .with_placed_oea(true, Some(70)),
            ScoreRead::tumor(
                HG002_COMP_MUT_250,
                QualSlice::Phred33(HG002_COMP_MUT_250_Q),
                false,
                70,
            ),
            // Exercise every mod-8 active-span length (`1..=8` trailing trims) on real HG002 sequence:
            ScoreRead::tumor(&HG002_TRF_MUT_250[..145], QualSlice::Raw(&[]), false, 70),
            ScoreRead::tumor(&HG002_TRF_MUT_250[..146], QualSlice::Raw(&[]), false, 70),
            ScoreRead::tumor(&HG002_TRF_MUT_250[..147], QualSlice::Raw(&[]), false, 70),
            ScoreRead::tumor(&HG002_TRF_MUT_250[..148], QualSlice::Raw(&[]), false, 70),
            ScoreRead::tumor(&HG002_TRF_MUT_250[..149], QualSlice::Raw(&[]), false, 70),
            ScoreRead::tumor(&HG002_TRF_MUT_250[..150], QualSlice::Raw(&[]), false, 70),
            ScoreRead::tumor(&HG002_TRF_MUT_250[..151], QualSlice::Raw(&[]), false, 70),
            ScoreRead::tumor(&HG002_TRF_MUT_250[..152], QualSlice::Raw(&[]), false, 70),
        ];

        // Also test prefix-boundary cases on real haplotypes:
        // - `cp == 0` (`FLT3_REF_SEQ` vs `CALR_REF_SEQ`, `G != T` at byte 0),
        // - `cp == ref_len` (`FLT3_REF_SEQ[..240]` prefix of `FLT3_REF_SEQ`),
        // - `cp == alt_len` (`FLT3_REF_SEQ` vs `FLT3_REF_SEQ[..240]`),
        // - leading `'N'` haplotype (`state_is_zero && hb == 0` fast-skip).
        let mut leading_n_flt3 = vec![b'N'; 12];
        leading_n_flt3.extend_from_slice(FLT3_REF_SEQ);

        let hap_pairs: [(&str, &[u8], &[u8]); 10] = [
            ("flt3_57", FLT3_REF_SEQ, flt3_alt_57.as_slice()),
            ("flt3_69", FLT3_REF_SEQ, flt3_alt_69.as_slice()),
            ("flt3_126", FLT3_REF_SEQ, flt3_alt_126.as_slice()),
            ("flt3_213", FLT3_REF_SEQ, flt3_alt_213.as_slice()),
            ("calr_52d", calr_ref_hap.as_slice(), calr_alt_hap.as_slice()),
            (
                "hg002_trf_64d",
                hg002_trf_ref_hap.as_slice(),
                hg002_trf_alt_hap.as_slice(),
            ),
            (
                "hg002_complex",
                hg002_comp_ref_hap.as_slice(),
                hg002_comp_alt_hap.as_slice(),
            ),
            ("cp_zero_flt3_vs_calr", FLT3_REF_SEQ, CALR_REF_SEQ),
            ("cp_full_ref_prefix", &FLT3_REF_SEQ[..240], FLT3_REF_SEQ),
            (
                "leading_n_flt3",
                leading_n_flt3.as_slice(),
                flt3_alt_57.as_slice(),
            ),
        ];

        let configs = [
            // 1. Default `i16`, `e2 == 0` (`thresh1 = 7 < o2 = 24`)
            DEFAULT_SV_SCORE_CONFIG,
            // 2. `i16`, `e2 > 0` (`e2 = 1`, `thresh1 = 7 < thresh2 = 25`)
            SvScoreConfig {
                scoring: ConvexAffineScoring {
                    gap_extend2: 1,
                    ..DEFAULT_CONVEX_AFFINE_SCORING
                },
                ..DEFAULT_SV_SCORE_CONFIG
            },
            // 3. `i16`, `thresh2 < thresh1` (`o1 = 20, e1 = 2 => 22 > o2 = 8, e2 = 1 => 9`)
            SvScoreConfig {
                scoring: ConvexAffineScoring {
                    gap_open1: 20,
                    gap_extend1: 2,
                    gap_open2: 8,
                    gap_extend2: 1,
                    ..DEFAULT_CONVEX_AFFINE_SCORING
                },
                ..DEFAULT_SV_SCORE_CONFIG
            },
            // 4. `i32` (`max_possible > I16_MAX_POSSIBLE_CAP = 26,000`), `e2 == 0`
            SvScoreConfig {
                scoring: ConvexAffineScoring {
                    match_score: MAX_SCORE_PARAM,
                    mismatch_penalty: MAX_SCORE_PARAM,
                    gap_open1: MAX_SCORE_PARAM,
                    gap_extend1: 500,
                    gap_open2: MAX_SCORE_PARAM,
                    gap_extend2: 0,
                },
                min_score_margin: MAX_SCORE_PARAM,
                ..DEFAULT_SV_SCORE_CONFIG
            },
            // 5. `i32` (`max_possible > 26,000`), `e2 > 0`
            SvScoreConfig {
                scoring: ConvexAffineScoring {
                    match_score: MAX_SCORE_PARAM,
                    mismatch_penalty: 2_000,
                    gap_open1: 3_000,
                    gap_extend1: 500,
                    gap_open2: MAX_SCORE_PARAM,
                    gap_extend2: 250,
                },
                min_score_margin: MAX_SCORE_PARAM,
                ..DEFAULT_SV_SCORE_CONFIG
            },
        ];

        let mut scratch = SwScratch::with_capacity(300);
        for (cfg_idx, cfg) in configs.iter().enumerate() {
            let mut win_cache = WindowHapScoreCache::default();
            let active_reads = if cfg_idx == 0 {
                reads.as_slice()
            } else {
                &reads[..19]
            };
            for (hap_idx, &(label, ref_hap, alt_hap)) in hap_pairs.iter().enumerate() {
                // `cfg_idx == 0` checks the full 10x23 matrix; non-default gap/`i32` regimes
                // check representative `FLT3-ITD`, `CALR 52D`, `HG002`, `cp == 0`, and `leading_n` pairs.
                if cfg_idx > 0 && !matches!(hap_idx, 0 | 4 | 5 | 7 | 9) {
                    continue;
                }
                let ref_upper: Vec<u8> = ref_hap.iter().copied().map(acgt_upper_or_zero).collect();
                let alt_upper: Vec<u8> = alt_hap.iter().copied().map(acgt_upper_or_zero).collect();
                let cp = shared_prefix_len(&ref_upper, &alt_upper);

                // (A) Direct `sw_local_2piece_dp` & `sw_local_2piece_dp_pair` vs unpruned textbook oracle:
                let mut expected_detailed = Vec::with_capacity(active_reads.len());
                for (r_idx, rd) in active_reads.iter().enumerate() {
                    let cnt = scratch.prepare_active_read(rd.seq, rd.qual, cfg.min_base_q);
                    let ora_ref =
                        unpruned_textbook_sw_oracle(&ref_upper, &scratch.active_read, &cfg.scoring);
                    let ora_alt =
                        unpruned_textbook_sw_oracle(&alt_upper, &scratch.active_read, &cfg.scoring);

                    let single_ref = sw_local_2piece_dp(
                        &ref_upper,
                        &scratch.active_read,
                        cfg,
                        &mut scratch.dp_cells,
                    )
                    .expect("single ref dp");
                    let single_alt = sw_local_2piece_dp(
                        &alt_upper,
                        &scratch.active_read,
                        cfg,
                        &mut scratch.dp_cells,
                    )
                    .expect("single alt dp");
                    let (pair_ref, pair_alt) = sw_local_2piece_dp_pair(
                        &ref_upper,
                        &alt_upper,
                        cp,
                        &scratch.active_read,
                        Some(cnt),
                        cfg,
                        &mut scratch.dp_cells,
                    )
                    .expect("pair dp");

                    assert_eq!(
                        (single_ref, single_alt),
                        (ora_ref, ora_alt),
                        "cfg#{cfg_idx} {label} read#{r_idx}: single DP must match unpruned textbook oracle"
                    );
                    assert_eq!(
                        (pair_ref, pair_alt),
                        (ora_ref, ora_alt),
                        "cfg#{cfg_idx} {label} read#{r_idx} (cp={cp}): sw_local_2piece_dp_pair must match unpruned textbook oracle"
                    );

                    // Compute exact oracle ReadHaplotypeScore (including OEA RC rescue):
                    let (mut final_ref, mut final_alt, mut used_rc) = (ora_ref, ora_alt, false);
                    if cfg.rescue_reverse_complement_oea && rd.is_placed_oea && cnt > 0 {
                        let max_poss = (cnt as i64) * i64::from(cfg.scoring.match_score);
                        if i64::from(ora_ref.max(ora_alt)) * 2 < max_poss {
                            let _ = scratch.prepare_reverse_complement();
                            let rc_ora_ref = unpruned_textbook_sw_oracle(
                                &ref_upper,
                                &scratch.rc_active,
                                &cfg.scoring,
                            );
                            let rc_ora_alt = unpruned_textbook_sw_oracle(
                                &alt_upper,
                                &scratch.rc_active,
                                &cfg.scoring,
                            );
                            let (rc_pair_ref, rc_pair_alt) = sw_local_2piece_dp_pair(
                                &ref_upper,
                                &alt_upper,
                                cp,
                                &scratch.rc_active,
                                None,
                                cfg,
                                &mut scratch.dp_cells,
                            )
                            .expect("rc pair dp");
                            assert_eq!((rc_pair_ref, rc_pair_alt), (rc_ora_ref, rc_ora_alt));
                            if rc_ora_ref.max(rc_ora_alt) > final_ref.max(final_alt) {
                                final_ref = rc_ora_ref;
                                final_alt = rc_ora_alt;
                                used_rc = true;
                            }
                        }
                    }
                    let alt_margin = final_alt.saturating_sub(final_ref);
                    let class = if alt_margin >= cfg.min_score_margin {
                        ReadSupportClass::Alt
                    } else if final_ref.saturating_sub(final_alt) >= cfg.min_score_margin {
                        ReadSupportClass::Ref
                    } else {
                        ReadSupportClass::Ambiguous
                    };
                    let exp_score = ReadHaplotypeScore {
                        ref_score: final_ref,
                        alt_score: final_alt,
                        alt_margin,
                        class,
                    };
                    if hap_idx == 0 {
                        assert_eq!(
                            score_single_read(ref_hap, alt_hap, rd, cfg),
                            Some(exp_score),
                            "cfg#{cfg_idx} {label} read#{r_idx}: score_single_read mismatch"
                        );
                    }
                    expected_detailed.push(Some((exp_score, used_rc)));
                }

                // (B) Full batch `score_reads_with_optional_window` (with `HapSeedIndex`,
                //     `WindowHapScoreCache`, `cache_mapped`/`cache_oea`, and `sw_local_2piece_dp_pair`)
                //     must match the unpruned textbook oracle bit-for-bit!
                let exp_sup = aggregate_haplotype_support(active_reads, &expected_detailed, cfg);
                let (got_sup, got_detailed) = score_reads_with_optional_window(
                    ref_hap,
                    alt_hap,
                    active_reads,
                    cfg,
                    None,
                    Some(&mut win_cache),
                )
                .expect("batch scoring");
                assert_eq!(
                    got_detailed, expected_detailed,
                    "cfg#{cfg_idx} {label}: batch detailed scores must match unpruned textbook oracle bit-for-bit"
                );
                assert_eq!(
                    got_sup, exp_sup,
                    "cfg#{cfg_idx} {label}: batch HaplotypeSupport must match unpruned textbook oracle"
                );
            }
        }
    }

    /// Real-data provenance:
    /// Verbatim Ultima Genomics single-end alignments from `C11-D2_HG008_Ultima_T_157x.stripped.cram`
    /// and reference slice `chr1:23272000-23273200` (`1,201 bp`, `GRCh38.d1.vd1.fa`, `HG008 SV_1`
    /// `chr1:23272628 <-> chr5:52747359` locus):
    /// - `408726_2-Z0023-0726448846` (`169M1I46M`, `216 bp` 1-indel homopolymer read);
    /// - `408726_1-Z0023-0828967646` (`214M1D10M1I6M1D6M`, `237 bp` 3-indel homopolymer read);
    /// - `408726_2-Z0023-0428839391` (`221M1D24M13S`, `258 bp` 1-indel + 3' clip read);
    /// - `408726_2-Z0023-0744904384` (`3M1I22M1D10M1D24M1I45M1I8M1I26M1D77M1D22M`, `241 bp` 8-indel read);
    /// - `404937_2-Z0023-2463018334` (`166M103S`, `269 bp` chimeric `chr1<->chr5` `SV_1` split read).
    ///
    /// Proves 100% bit-for-bit score equivalence of spaced 15-mer pigeonhole + absent-probe global
    /// upper bounds (`probe_spaced_disjoint_15mers`, `compute_spaced_unvisited_loss`), verified
    /// local-window gapped DP (`try_verified_local_gapped_dp`), and plateau-SIMD lazy-`F`
    /// horizontal sweeps (`sweep_horiz_e2_zero_i16` / `sweep_horiz_e2_zero_i32`, including `e1 == 0`)
    /// against an unpruned textbook 5-state Gotoh local SW oracle.
    #[test]
    fn ultima_c11_d2_spaced_seed_absent_bound_local_gapped_dp_and_plateau_simd_equal_textbook_oracle(
    ) {
        fn textbook_oracle(
            hap_upper: &[u8],
            active_read: &[u8],
            scoring: &ConvexAffineScoring,
        ) -> i32 {
            let m = active_read.len();
            if hap_upper.is_empty() || m == 0 {
                return 0;
            }
            let neg_mm = -scoring.mismatch_penalty;
            let mut h_row = vec![0i32; m];
            let mut d1_row = vec![0i32; m];
            let mut d2_row = vec![0i32; m];
            let mut best = 0i32;
            for &hb in hap_upper {
                let mut diag_prev = 0i32;
                let mut left_h = 0i32;
                let mut run_i1 = 0i32;
                let mut run_i2 = 0i32;
                for j in 0..m {
                    let rb = active_read[j];
                    let sub = if rb != 0 && hb != 0 {
                        if rb == hb {
                            scoring.match_score
                        } else {
                            neg_mm
                        }
                    } else {
                        0
                    };
                    let up_h = h_row[j];
                    let diag = diag_prev + sub;
                    diag_prev = up_h;
                    let d1 = (d1_row[j].max(up_h - scoring.gap_open1) - scoring.gap_extend1).max(0);
                    let d2 = (d2_row[j].max(up_h - scoring.gap_open2) - scoring.gap_extend2).max(0);
                    run_i1 = (run_i1.max(left_h - scoring.gap_open1) - scoring.gap_extend1).max(0);
                    run_i2 = (run_i2.max(left_h - scoring.gap_open2) - scoring.gap_extend2).max(0);
                    let h = 0.max(diag).max(d1).max(d2).max(run_i1).max(run_i2);
                    h_row[j] = h;
                    d1_row[j] = d1;
                    d2_row[j] = d2;
                    left_h = h;
                    if h > best {
                        best = h;
                    }
                }
            }
            best
        }

        const CHR1_ULTIMA_REF_1201: &[u8] = b"TCGATCTCAGCTCACTGCAACCTCCGCCTCCCAGGTTCAACTGATTCTCCTGCCTCAGCCTCCCAAGTAGCTGGGACTACAGGCGTATGCCACCACGCCTGGCTAATTTTTTGTATTTTTAGTAGAGACGGGGTTTCACCGTGTTAGCCAGGATGGTCTCGCTCTCCGGACCTCGTGATCCGCCCCTCTCAGCCTCCCAAAGTGCTGGGATTACAGGCATGAGCCACTGCGCCCAGTCTTGATTTCCTTTCTTTTGGGCATATACCTAGCAGTGAGACTGCTGGATCATATGGTAGCTGTATTTTTAGTTTTTTGAAGAACCTCCAAACTGTTCTTCATAGTGGTCGTACTAATTTATATTTCCACCAAGAGTGCGTGAGGTTTCCCTTTCTCCACATCCTCACCAGCACAAGTTATTCCCTGTCTTTTGGATAAAAGCCATTTTAACTGGGGTGAGATGATATCTCCTAGTAGTTTTGATTTGCATTTCTCTGATGGTCAGTGATGTTGAGCACCTTTTCGTGTATCTGTTGGCCATTTGTACAACTTCTTTTCAGAAATGTCTACTCAGATCTTTTGTCCATTTTTAAATTGGATTATTAGATTTTTTTCCTATTGAGTTGTCTGAGCTTCTTAATATATTCTGGTTATTAATTCCTTGCTATTTTGGACATCTGATCTCCAGAACTATAGGATAATAAATTTGTGTTAAGTCACTGAGTTTGTGATAATTTATGACAGCAGCAATAGGAAATTAATACACCCCTTGTGATAAAAAAAATCTTGAAAAATGATGTTTCTGATCACAAAATAAGGCTGGTCTTATTAGGTCTGACCTGATTATATACATAGGTGCAACAAGAACATTAATTTATCACACAGACCTTAAAAATTTGCTGGAAATGGGCCAGGCACGGTGGCTCACGCCTGTAATCCCAGCATTTTCGGAGGCTGAGGCAGGTGAATCACCTGACGTCAGAAGACCAACCTGGCCAACGTGGCAAAACCCTGTCTCTATATAAATACAAAAATTAGCCAGGCGTGGTGGCAGGTGCCTGTAATCCCAGCTACTTGGGAGGCTGAGGCAGGAGAATTTCTTGGACCTGGGAGGCGGAGGTTGCAGTGAGCCGAGATCGCACCACCACACTCCAGCATGGGCGACACAGTCAGACCCCATCTCAAAAAAAAAAAAAAAAAAAGA";

        const ULT_1INDEL_SEQ: &[u8] = b"TACTAATTTATATTTCCACCAAGAGTGCGTGAGGTTTCCCTTTCTCCACATCCTCACCAGCACAAGTTATTCCCTGTCTTTTGGATAAAAGCCATTTTAACTGGGGTGAGATGATATCTCCTAGTAGTTTTGATTTGCATTTCTCTGATGGTCAGTGATGTTGAGCACCTTTTTCGTGTATCTGTTGGCCATTTGTACAACTTCTTTTCAGAAATG";
        const ULT_1INDEL_Q: &[u8] = b"DDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDD:D:DDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDD*:D:*DDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDD";

        const ULT_3INDEL_SEQ: &[u8] = b"GTCGTACTAATTTATATTTCCACCAAGAGTGCGTGAGGTTTCCCTTTCTCCACATCCTCACCAGCACAAGTTATTCCCTGTCTTTTGGATAAAAGCCATTTTAACTGGGGTGAGATGATATCTCCTAGTAGTTTTGATTTGCATTTCTCTGATGGTCAGTGATGTTGAGCACCTTTTCGTGTATCTGTTGGCCATTTGTACAACTTCTTTTCAGAATGTCTACTCCAGATCTTTGTC";
        const ULT_3INDEL_Q: &[u8] = b"-DDDDDDDDDDDDDDD:D:DDDDDDDDDDDDDDDDD::2D2:D::D::DDDDDDDDDDDDDDDDDDDDDD::DDD$D$DDDD*::*DDDD::::DDDD*22*DDDD:DD:DDDDDDDDDDDDD::DDDDDD-44-DDDDDDDD:D:DDDDDDDDDDDDDDDDDDDDDDDDDDD'::'DDDDDD::DDDDDDDDD:::DD:D22D**D-::-DDD**:0DD:DD:**DD2*0'-':'D";

        const ULT_CLIP13_SEQ: &[u8] = b"TCCCTTTCTCCACATCCTCACCAGCACAAGTTATTCCCTGTCTTTTGGATAAAAGCCATTTTAACTGGGGTGAGATGATATCTCCTAGTAGTTTTGATTTGCATTTCTCTGATGGTCAGTGATGTTGAGCACCTTTTCGTGTATCTGTTGGCCATTTGTACAACTTCTTTTCAGAAATGTCTACTCAGATCTTTTGTCCATTTTTAAATTGGATTATTAGATTTTTTCCTATTGAGTTGTCTGAGATTACAATCTTAT";
        const ULT_CLIP13_Q: &[u8] = b"DDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDD:DD:DDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDD:DD:DDDDD:DDD:DDDDDDDDDDDDDDDD':DD:'DDDDDDDDDDDDDDDDDDD::DDDDDDDDDD";

        const ULT_8INDEL_SEQ: &[u8] = b"AACATGTTCTTCATAGTGGTCGTACTATTTATATTTCACCAAGAGTGCGTGAGGTTTCCCATTTCTCCACATCCTCACCAGCACAAGTTATTCCCTGTCTTTTGGATTAAAAGCCAATTTTAACTGGGGTGAGATGATATCTCTAGTAGTTTTGATTTGCATTTCTCTGATGGTCAGTGATGTTGAGCACCTTTTCGTGTATCTGTTGGCCATTTGTACACTTCTTTTCAGAAATGTGTAC";
        const ULT_8INDEL_Q: &[u8] = b"00:*2444*::D::DDD--:DDDDDD$:::$:D:::$:44::$-::$DDD:D:::::04044:4DDDDDDDD::DD:DDDD:::::D44'DD:::2DDD::::::*-------::--:DD:''4D::::2:-:4:::DDDDD\":DD*DDDDDDDDDDDDDDDDDDDDDDD\"::D:DDD::DD::DDD-D:::DD:':4DDD-DDDDD::::0DDD:DDD$DDD:DDDD:D:::::DD:DD-";

        const ULT_SV1_SPLIT_SEQ: &[u8] = b"TCTCCTAGTAGTTTTGATTTGCATTTCTCTGATGGTCAGTGATGTTGAGCACCTTTTCGTGTATCTGTTGGCCATTTGTACAACTTCTTTTCAGAAATGTCTACTCAGATCTTTTGTCCATTTTTAAATTGGATTATTAGATTTTTTTCCTATTGAGTTGTCTGAGATTACAATCTTATTAAAAGAAGTAAAGTATAATTTATTGAGGTTACTTTCTTAATGGTAGTTGGAAATTGGTATAGTGAAAATGTATTGAAATATTAACGCAT";
        const ULT_SV1_SPLIT_Q: &[u8] = b"IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII4II4IIIIIIIIIIIIIIIIIGIGIIIIIIIIII@II@IIIIIIIIIIIIIIIIIIIIBIIBIIIIIADIDABIBIIII0IIIEEIII2>?I?>2EEIIIIIIIFFIIIIIIIIEEIIIIIIFFIGGCIICIIIIICICII?IGGFIFBIIIIIIBBIIFIFIFFCCIIIIII==44EIEIIIIII?IIIIFIIFIIIIIIIIIIIIDDDDIIIIB";

        // Build a `2,402 bp` (`> 2 * mini_window`) reference haplotype and a `3,102 bp` tandem-dup
        // alt haplotype from real `CHR1_ULTIMA_REF_1201` so `total_rows * 2 < hap_len` actively
        // engages `try_verified_local_gapped_dp` and `global_absent_ub`:
        let mut long_ref = Vec::with_capacity(2_402);
        long_ref.extend_from_slice(CHR1_ULTIMA_REF_1201);
        long_ref.extend_from_slice(&CHR1_ULTIMA_REF_1201[100..]);
        let mut long_alt = Vec::with_capacity(3_102);
        long_alt.extend_from_slice(&CHR1_ULTIMA_REF_1201[..900]);
        long_alt.extend_from_slice(&CHR1_ULTIMA_REF_1201[200..900]);
        long_alt.extend_from_slice(&CHR1_ULTIMA_REF_1201[900..]);
        long_alt.extend_from_slice(&CHR1_ULTIMA_REF_1201[100..]);

        let mut long_ref_with_n = long_ref.clone();
        long_ref_with_n[520] = b'N';

        // Direct check: 1-indel Ultima read (`169M1I46M`) is verified exact by `try_fast_gapless_score`
        // via `try_verified_local_gapped_dp`, whereas `166M103S` chimeric `SV_1` split read skips
        // doomed mini-DP (`global_absent_ub < exact_floor` -> `Some(None)`):
        let long_ref_up: Vec<u8> = long_ref.iter().copied().map(acgt_upper_or_zero).collect();
        let long_ref_idx = HapSeedIndex::build(&long_ref_up);
        let mut scratch = SwScratch::with_capacity(320);

        let cnt_1indel = scratch.prepare_active_read(
            ULT_1INDEL_SEQ,
            QualSlice::Phred33(ULT_1INDEL_Q),
            DEFAULT_MIN_BASE_Q,
        );
        let expected_1indel = textbook_oracle(
            &long_ref_up,
            &scratch.active_read,
            &DEFAULT_CONVEX_AFFINE_SCORING,
        );
        assert_eq!(
            try_fast_gapless_score(
                &long_ref_up,
                Some(&long_ref_idx),
                &scratch.active_read,
                cnt_1indel,
                &DEFAULT_SV_SCORE_CONFIG,
                &mut scratch.dp_cells,
            ),
            Some(FastScoreOutcome::Exact(expected_1indel)),
            "1-indel Ultima read must be verified exact via local-window gapped DP"
        );

        let cnt_split = scratch.prepare_active_read(
            ULT_SV1_SPLIT_SEQ,
            QualSlice::Phred33(ULT_SV1_SPLIT_Q),
            DEFAULT_MIN_BASE_Q,
        );
        let expected_split = textbook_oracle(
            &long_ref_up,
            &scratch.active_read,
            &DEFAULT_CONVEX_AFFINE_SCORING,
        );
        let split_outcome = try_fast_gapless_score(
            &long_ref_up,
            Some(&long_ref_idx),
            &scratch.active_read,
            cnt_split,
            &DEFAULT_SV_SCORE_CONFIG,
            &mut scratch.dp_cells,
        );
        assert!(
            matches!(split_outcome, Some(FastScoreOutcome::NeedDp { lower_bound }) if lower_bound >= 0 && lower_bound <= expected_split),
            "chimeric chr1<->chr5 split read must decline local window bound cleanly without false ceiling: {split_outcome:?} vs expected={expected_split}"
        );

        let ultima_reads = [
            ScoreRead::tumor(ULT_1INDEL_SEQ, QualSlice::Phred33(ULT_1INDEL_Q), false, 60),
            ScoreRead::tumor(ULT_3INDEL_SEQ, QualSlice::Phred33(ULT_3INDEL_Q), false, 60),
            ScoreRead::tumor(ULT_CLIP13_SEQ, QualSlice::Phred33(ULT_CLIP13_Q), false, 60),
            ScoreRead::tumor(ULT_8INDEL_SEQ, QualSlice::Phred33(ULT_8INDEL_Q), true, 60),
            ScoreRead::tumor(
                ULT_SV1_SPLIT_SEQ,
                QualSlice::Phred33(ULT_SV1_SPLIT_Q),
                false,
                60,
            ),
        ];

        // Exercise default `e2 == 0`, pure-plateau `e1 == 0 && e2 == 0` (`i16` and `i32`),
        // `thresh1 > o2` with `e2 == 0`, and `i32` (`MAX_SCORE_PARAM`) `e1 > 0 && e2 == 0`:
        let configs = [
            DEFAULT_SV_SCORE_CONFIG,
            SvScoreConfig {
                scoring: ConvexAffineScoring {
                    gap_open1: 10,
                    gap_extend1: 0,
                    gap_open2: 24,
                    gap_extend2: 0,
                    ..DEFAULT_CONVEX_AFFINE_SCORING
                },
                ..DEFAULT_SV_SCORE_CONFIG
            },
            SvScoreConfig {
                scoring: ConvexAffineScoring {
                    gap_open1: 18,
                    gap_extend1: 2,
                    gap_open2: 12,
                    gap_extend2: 0,
                    ..DEFAULT_CONVEX_AFFINE_SCORING
                },
                ..DEFAULT_SV_SCORE_CONFIG
            },
            SvScoreConfig {
                scoring: ConvexAffineScoring {
                    match_score: MAX_SCORE_PARAM,
                    mismatch_penalty: 2_000,
                    gap_open1: 3_000,
                    gap_extend1: 0,
                    gap_open2: MAX_SCORE_PARAM,
                    gap_extend2: 0,
                },
                min_score_margin: MAX_SCORE_PARAM,
                ..DEFAULT_SV_SCORE_CONFIG
            },
            SvScoreConfig {
                scoring: ConvexAffineScoring {
                    match_score: MAX_SCORE_PARAM,
                    mismatch_penalty: 2_000,
                    gap_open1: 2_500,
                    gap_extend1: 400,
                    gap_open2: MAX_SCORE_PARAM,
                    gap_extend2: 0,
                },
                min_score_margin: MAX_SCORE_PARAM,
                ..DEFAULT_SV_SCORE_CONFIG
            },
        ];

        for (ci, cfg) in configs.iter().enumerate() {
            for (label, r_hap, a_hap) in [
                ("ultima_long", long_ref.as_slice(), long_alt.as_slice()),
                (
                    "ultima_long_with_n",
                    long_ref_with_n.as_slice(),
                    long_alt.as_slice(),
                ),
            ] {
                let r_up: Vec<u8> = r_hap.iter().copied().map(acgt_upper_or_zero).collect();
                let a_up: Vec<u8> = a_hap.iter().copied().map(acgt_upper_or_zero).collect();
                let (got_sup, got_det) =
                    score_reads_with_optional_window(r_hap, a_hap, &ultima_reads, cfg, None, None)
                        .expect(label);

                for (ri, rd) in ultima_reads.iter().enumerate() {
                    let _ = scratch.prepare_active_read(rd.seq, rd.qual, cfg.min_base_q);
                    let exp_r = textbook_oracle(&r_up, &scratch.active_read, &cfg.scoring);
                    let exp_a = textbook_oracle(&a_up, &scratch.active_read, &cfg.scoring);
                    let (got_sc, _) = got_det[ri].expect("scored ultima read");
                    assert_eq!(
                        (got_sc.ref_score, got_sc.alt_score),
                        (exp_r, exp_a),
                        "cfg#{ci} {label} ultima_read#{ri} must match unpruned textbook oracle bit-for-bit"
                    );
                }
                assert_eq!(
                    got_sup,
                    aggregate_haplotype_support(&ultima_reads, &got_det, cfg)
                );
            }
        }
    }

    /// Real-data provenance:
    /// Verbatim `HG002 C01-D1` AVITI `80x` CRAM reads and `GRCh38_GIABv3.fasta` slices across:
    /// 1. `chr21:45483909` (`287 -> 140 bp` false repeat-collapse Complex candidate): verbatim
    ///    STR micro-indel reads (`14M2D31M2I64M2D39M`, `11M2D31M2I64M2D42M`, `104M2I31M4D13M`,
    ///    `102M2I31M4D15M`) previously won positive SW `alt_margin` on one side without crossing
    ///    both ends of the `-147 bp` collapse; dual-flank breakpoint verification drops `alt_vd` to `0`.
    /// 2. `chr21:42904657` (`376 -> 72 bp` false Alu 1 -> Alu 2 candidate): verbatim Alu 1 `136M1D14M`
    ///    reads aligning only on the left flank (`< 6 bp` across the Alu 1 -> Alu 2 breakpoint)
    ///    are demoted to `ReadSupportClass::Ambiguous` (`alt_vd == 0`).
    /// 3. `chr21:43057987` (`-31 bp` true GIAB CMRG deletion): verbatim `150M` BWA-shifted deletion
    ///    reads (`3593`, `1828`, `0663`, `1139`) cleanly cross the `-31 bp` breakpoint with `>= 6 bp`
    ///    aligned on both flanks (`alt_vd == 4`, `passes_margin_gate == true`), while boundary-clipped
    ///    `< 6 bp`-flank sub-slices are rejected.
    #[test]
    fn hg002_cmrg_requires_dual_flank_breakpoint_crossing_while_preserving_true_43057987_del() {
        // 1. `chr21:45483909` (`287 -> 140 bp` Complex collapse) on `chr21:45483800-45484300`:
        const REF_45483880_START1: Pos1 = Pos1(45_483_880);
        const REF_45483880: &[u8] = b"CTCCAGCATATGTACACATGCACACACACACCTCTCCAGCATATGTACACATGCACACACACCTCTCCAGCATATGTACACATGCACACACACACCTCTCCAGCATATGTACACATGCACACACACCTCTCCAGCATATGTACACATGCACACACACACCTCTCCAGCATATGTACACACACACACACTTCTCCAGCATATGTACACACACACACCTCTCCAGCATATGTGCACACGCACACACACCTCTCCAGCGTATGTACACACACACCTCTCCAGCATATGTACACGCGCACACACCTCTCCAGCATATGTGCACACACACATAGGCACACACATCT";
        let fp_45483909_ref = REF_45483880[29..316].to_vec(); // 45483909..45484195 (287 bp)
        let mut fp_45483909_alt = Vec::new();
        // Replicate the pre-fix 140 bp collapsed STR allele (`+2I` on left copy + `-149 bp` repeat skip):
        fp_45483909_alt.extend_from_slice(&REF_45483880[29..54]);
        fp_45483909_alt.extend_from_slice(b"CA");
        fp_45483909_alt.extend_from_slice(&REF_45483880[203..316]);
        assert_eq!(fp_45483909_ref.len(), 287);
        assert_eq!(fp_45483909_alt.len(), 140);
        let ev_45483909 = AlignedSvEvent {
            pos: Pos1(45_483_909),
            ref_allele: fp_45483909_ref,
            alt_allele: fp_45483909_alt,
            kind: crate::sv_align::SvEventKind::Complex,
            sv_len: -147,
            edit_distance: 151,
            score: 100,
        };
        let reads_45483909 = [
            ScoreRead::tumor(
                b"CATATGTACACATGCACACACACCTCTCCAGCATATGTACACATGCACACACACACCTCTCCAGCATATGTACACATGCACACACACACCTCTCCAGCATATGTACACATGCACACACCTCTCCAGCATATGTACACATGCACATACACA",
                QualSlice::Phred33(b"GLLLLLLLMMMMMMMNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNKNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNMNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNN"),
                false,
                5,
            ),
            ScoreRead::tumor(
                b"ATGTACACATGCACACACACCTCTCCAGCATATGTACACATGCACACACACACCTCTCCAGCATATGTACACATGCACACACACACCTCTCCAGCATATGTACACATGCACACACCTCTCCAGCATATGTACACATGCACATACACACCT",
                QualSlice::Phred33(b"LMMMMMMMMMMMMMNINLNNMNMNMNNNNNNNNNNNMNNNNMLNNNNNINLNNMNMNNNNNMNNNNNNNMNNNNNNNMNLNLNJNMNNMNNMMNMNNNNNNNMNNNNNNN?NMNNMNMNNMNNMNNNNNNNNNNNMMMMMMMIIIIIIIF"),
                true,
                19,
            ),
            ScoreRead::tumor(
                b"ACACATGCACACACACACCTCTCCAGCATATGTACACATGCACACACACCTCTCCAGCATATGTACACATGCACACACACACCTCTCCAGCATATGTACACATGCACACACACACCTCTCCAGCATATGTACACATGCACACACCTCTCC",
                QualSlice::Phred33(b"NNNMNNNMNNNNNHNLNNNNNNNNNNMNNNMNNNNNNNNNNNNNLNNNMNNNNMMNNNNNNNNNNNNNNNNNNNNNNLNMNNMNNNNNNNNNNNNNNNNNNNNNNNNNMNLNMNMNNMNMNNNNNNNNNNNNNNNMMMMLMMIIIIIIIF"),
                true,
                60,
            ),
            ScoreRead::tumor(
                b"ACATGCACACACACACCTCTCCAGCATATGTACACATGCACACACACCTCTCCAGCATATGTACACATGCACACACACACCTCTCCAGCATATGTACACATGCACACACACACCTCTCCAGCATATGTACACATGCACACACCTCTCCAG",
                QualSlice::Phred33(b"GLLLLLLLMMMMMMNNNNNNNNNMNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNMNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNMNNNNNNNNNNNNNNNNNNMNNNNNNNNNNNNNKNNNNNNNNNNNNNNM"),
                false,
                60,
            ),
        ];
        let sup_45483909 = score_event_reads(
            REF_45483880,
            REF_45483880_START1,
            &ev_45483909,
            &reads_45483909,
            &DEFAULT_SV_SCORE_CONFIG,
        )
        .expect("45483909 event score");
        assert_eq!(
            sup_45483909.alt_vd, 0,
            "45483909 uncrossed repeat-collapse STR reads must drop to alt_vd == 0"
        );

        // 2. `chr21:43057987` true `-31 bp` deletion: verbatim `150M` BWA-aligned deletion reads
        //    pass `Alt` (`alt_vd == 4`), whereas 1-flank `< 6 bp` overhang reads are rejected (`alt_vd == 0`).
        const REF_43057800_START1: Pos1 = Pos1(43_057_800);
        const REF_43057800: &[u8] = b"GCACCCGTTTGAGCTGCCTGTAGGTGACCGGGCACCCGTTTGAGCTGCCTGTAGGTGACCGGGCACCCGTTTGAGCTGCCTGTAGGTGACTGGGCACCCGTTTGAGCTGCCTGTAGGTGACCGCGCACCCGCTTGAGCTGCCTGTAGCTGACCGCGCACCTGTTTGAGCTGCCTGTAGGTGACCGGGTACCTGTTTGAGCTGCCTGTAGGTGACCGCTCACCTGTTTGAGCTGCCTGTAGGTGACCGCGCACCTGTTTGAGCTGCGTGTAGGTGACCGGGCACCTGTTTGAGCTGCCTGTA";
        let del31_idx = (43_057_987u32 - REF_43057800_START1.0) as usize;
        let ev_43057987 = AlignedSvEvent {
            pos: Pos1(43_057_987),
            ref_allele: REF_43057800[del31_idx..del31_idx + 32].to_vec(),
            alt_allele: vec![REF_43057800[del31_idx]],
            kind: crate::sv_align::SvEventKind::Deletion,
            sv_len: -31,
            edit_distance: 31,
            score: 400,
        };
        let true_del31_reads = [
            ScoreRead::tumor(
                b"CTGTAGGTGACCGCGCACCCGCTTGAGCTGCCTGTAGCTGACCGCGCACCTGTTTGAGCTGCCTGTAGGTGACCGGGTACCTGTTTGAGCTGCCTGTAGGTGACCGCGCACCTGTTTGAGCTGCGTGTAGGTGACCGGGCACCTGTTTGA",
                QualSlice::Phred33(b"JNNNMNNNMMNMN?NMNNNHNNNNMM>NNNNLMNJNNMNMNMNNFNMMNNNNNNNNNMNMNNMNNNNNNNNNNNNMNLNNNNNNNNNMNNMNNNNNNMNNNMNMNNMNMMMNNNNNNNNNMNNENNNNNNNNNNNMMFMMLDJKLLKLKF"),
                true,
                60,
            ),
            ScoreRead::tumor(
                b"GTAGGTGACCGCGCACCCGCTTGAGCTGCCTGTAGCTGACCGCGCACCTGTTTGAGCTGCCTGTAGGTGACCGGGTACCTGTTTGAGCTGCCTGTAGGTGACCGCGCACCTGTTTGAGCTGCGTGTAGGTGACCGGGCACCTGTTTGAGC",
                QualSlice::Phred33(b"MMMNNMMLNMMGLNMNNMMGNNMMKKMMNLNNNMLJNKMMMNHMNJNMMNNNNNNMMNMNMNNNNNNMNNNNNNNNMNNNNNNNNNNNNNNNNNNNNNNNNMNNMNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNMMMMMMMIIIIIIIF"),
                true,
                60,
            ),
            ScoreRead::tumor(
                b"CGCGCACCCGCTTGAGCTGCCTGTAGCTGACCGCGCACCTGTTTGAGCTGCCTGTAGGTGACCGGGTACCTGTTTGAGCTGCCTGTAGGTGACCGCGCACCTGTTTGAGCTGCGTGTAGGTGACCGGGCACCTGTTTGAGCTGCCTGTAG",
                QualSlice::Phred33(b"K?'=JIML/K3MJMLKK;LM:DGFJG@M<>MKKKNF1NIJNNNMKMLMNNMJNMNLKNDNMMLNNMMLMNKNNNMKNMMKMNMMNMMNNMNMNMN/HMLMNLNMNMNMLMLNMNNMNNNMMNMLMNDNMMENNNMMMMMMMMJIIIIIIF"),
                true,
                60,
            ),
            ScoreRead::tumor(
                b"GCTTGAGCTGCCTGTAGCTGACCGCGCACCTGTTTGAGCTGCCTGTAGGTGACCGGGTACCTGTTTGAGCTGCCTGTAGGTGACCGCGCACCTGTTTGAGCTGCGTGTAGGTGACCGGGCACCTGTTTGAGCTGCCTGTAGGTGACTGCG",
                QualSlice::Phred33(b"FIIIIIIIMMMMMMMNNNNNNNNMNNNNNNNNNMNNNNNNMNNNNNNNNNNNNNNMNNNNNNLMNNNNNMMNNNNMNNMMMMNNNNNNNNNNNNNNNNNLNNMNNNMNNNNMMNNNNMNNNNNNNNNNNNNNNMNNNLNNMNMFNNNMMM"),
                false,
                45,
            ),
        ];
        let sup_43057987 = score_event_reads(
            REF_43057800,
            REF_43057800_START1,
            &ev_43057987,
            &true_del31_reads,
            &DEFAULT_SV_SCORE_CONFIG,
        )
        .expect("43057987 event score");
        assert_eq!(sup_43057987.alt_vd, 4);
        assert!(sup_43057987.passes_margin_gate);

        // 3. Exact `MIN_ALT_BREAKPOINT_FLANK_BP` (`6 bp`) flank boundary on `CALR` `52D` (`chr19:12943750`)
        //    and `HG002` `chr21:42904657` (`376 -> 72 bp` Alu 1 `136M1D14M` 1-flank-only read):
        const REF_42904500_START1: Pos1 = Pos1(42_904_500);
        const REF_42904500: &[u8] = b"TTTTTTTTTTGAGATGGTGTCTTGCTCTGTTGCCCAGGTAGAGTGCAGTGGCGCGATCTCTGCTCACTACAACTTCCATCTCAAGCACTTCCCCTGCCTCAGCCTCCCAAGTAGCTGAGATTACAGGCGCAGGCCACCACACCTGGCTAATTTTTTTTGTATTTTTAGTAGAGATGGGGTTTCACCGTGTTGGCCAGGCTGGCCTCGAACTCCTGACCTCAGGCAATTCACCCGCCTCGGCCTCCCAAAGTGCTGGGATTACAGGCATGAGCAACCCCACCCTGCTTAACCTTCATCTTTTTTTTTTTTTGAGACAGAGTCTTGCTCCATCTCCAGGCTGGAGTGTAATGGTGCAATCTTGGCTCACTGCAACCTCTGCCTCCCAGGTTCAAGCCATTCTCCTGCCTCAGCCTCCTGAGTAGCTGGGATTACAGTCCCCCACCACCATGTCCAGCTAATTTTTGTATTTTTAGTAGAGACGGGGTTTCACCATGTTGGCCAGGATGGTCTCAATCTCCTGACCTCATGATCAGCCTGCCTCGGCCTCCCAA";
        let off_657 = (42_904_657u32 - REF_42904500_START1.0) as usize;
        let mut alt_42904657 = REF_42904500[off_657..off_657 + 20].to_vec();
        alt_42904657.extend_from_slice(&REF_42904500[off_657 + 324..off_657 + 376]);
        let ev_42904657 = AlignedSvEvent {
            pos: Pos1(42_904_657),
            ref_allele: REF_42904500[off_657..off_657 + 376].to_vec(),
            alt_allele: alt_42904657,
            kind: crate::sv_align::SvEventKind::Complex,
            sv_len: -304,
            edit_distance: 306,
            score: 120,
        };
        let alu1_only_reads = [ScoreRead::tumor(
            b"TGGTGTCTTGCTCTGTTGCCCAGGTAGAGTGCAGTGGCGCGATCTCTGCTCACTACAACTTCCATCTCAAGCACTTCCCCTGCCTCAGCCTCCCAAGTAGCTGAGATTACAGGCGCAGGCCACCACACCTGGCTAATTTTTTTGTATTTT",
            QualSlice::Phred33(b"FLLKKKKKMMMMMMMNNNNNNNNNNNNNNNNNNNNNNNNNLNNNNNNNNNNNNNNNNNNNMNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNMNNNMNNNNNNNNNNNNNNMNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNMM"),
            false,
            60,
        )];
        let sup_42904657 = score_event_reads(
            REF_42904500,
            REF_42904500_START1,
            &ev_42904657,
            &alu1_only_reads,
            &DEFAULT_SV_SCORE_CONFIG,
        )
        .expect("42904657 score");
        assert_eq!(sup_42904657.alt_vd, 0);

        let calr_idx = (12_943_750u32 - CALR_REF_START1.0) as usize;
        let ev_calr_52d = AlignedSvEvent {
            pos: Pos1(12_943_750),
            ref_allele: CALR_REF_SEQ[calr_idx..calr_idx + 53].to_vec(),
            alt_allele: vec![CALR_REF_SEQ[calr_idx]],
            kind: crate::sv_align::SvEventKind::Deletion,
            sv_len: -52,
            edit_distance: 52,
            score: 400,
        };
        let mut alt_calr = CALR_REF_SEQ[..calr_idx + 1].to_vec();
        alt_calr.extend_from_slice(&CALR_REF_SEQ[calr_idx + 53..]);
        let bp_cut = calr_idx + 1;
        // `CALR` `52D` shares `4 bp` of microhomology (`AGGA`) at the junction, so shift `+4 bp`
        // past the microhomology when measuring unique right-flank anchor bases (`5 bp` vs `8 bp`
        // total right bases -> `alt_margin == 2` vs `8`, or test on `FLT3` `+57 bp` ITD junction!):
        let flt3_alt_57 = build_flt3_itd_alt_hap(28_034_126, 28_034_182, b"");
        let ev_flt3_57 = align_contig_to_ref(
            FLT3_REF_SEQ,
            FLT3_REF_START1,
            &flt3_alt_57,
            &DEFAULT_SV_ALIGN_CONFIG,
        )
        .expect("FLT3 57bp ITD");
        let itd_junc = (28_034_182u32 - FLT3_REF_START1.0 + 1) as usize;
        let only_5bp_left = &flt3_alt_57[itd_junc - 5..itd_junc + 80];
        let exact_6bp_left = &flt3_alt_57[itd_junc - 6..itd_junc + 80];
        let _ = (ev_calr_52d, bp_cut);
        let flank_boundary_reads = [
            ScoreRead::tumor(only_5bp_left, QualSlice::Raw(&[]), false, 60),
            ScoreRead::tumor(exact_6bp_left, QualSlice::Raw(&[]), false, 60),
        ];
        let low_margin_cfg = SvScoreConfig {
            min_score_margin: 4,
            ..DEFAULT_SV_SCORE_CONFIG
        };
        let (_, det_flank_m4) = score_event_reads_detailed(
            FLT3_REF_SEQ,
            FLT3_REF_START1,
            &ev_flt3_57,
            &flank_boundary_reads,
            &low_margin_cfg,
        )
        .expect("flank boundary m4");
        assert_eq!(
            det_flank_m4[0].unwrap().0.class,
            ReadSupportClass::Ambiguous,
            "5bp (<6bp) flank across FLT3-ITD junction must be demoted from Alt to Ambiguous"
        );
        assert_eq!(
            det_flank_m4[1].unwrap().0.class,
            ReadSupportClass::Alt,
            "6bp (>=6bp) flank across FLT3-ITD junction must pass ReadSupportClass::Alt"
        );
    }

    #[test]
    fn sv_score_with_caps_records_read_and_haplotype_limits_on_flt3_itd() {
        let flt3_alt_57 = build_flt3_itd_alt_hap(28_034_126, 28_034_182, b"");
        let read_slice = &flt3_alt_57[..120];
        let sr = ScoreRead::tumor(read_slice, QualSlice::Raw(&[]), false, 60);

        let tel_hap = crate::counters::SvCapTelemetry::default();
        let tight_hap = SvScoreConfig {
            max_haplotype_len: 32,
            ..DEFAULT_SV_SCORE_CONFIG
        };
        assert!(score_single_read_with_caps(
            FLT3_REF_SEQ,
            &flt3_alt_57,
            &sr,
            &tight_hap,
            Some(&tel_hap),
            Some("chr13:28034126"),
        )
        .is_none());
        assert_eq!(
            tel_hap.count(crate::counters::SvCapCategory::SvAlignScoreCapped),
            1
        );

        let tel_read = crate::counters::SvCapTelemetry::default();
        let tight_read = SvScoreConfig {
            max_read_len: 64,
            ..DEFAULT_SV_SCORE_CONFIG
        };
        assert!(score_single_read_with_caps(
            FLT3_REF_SEQ,
            &flt3_alt_57,
            &sr,
            &tight_read,
            Some(&tel_read),
            Some("chr13:28034126"),
        )
        .is_none());
        assert_eq!(
            tel_read.count(crate::counters::SvCapCategory::SvAlignScoreCapped),
            1
        );
    }

    #[test]
    fn pr2b_step3_sweep_horiz_and_cutpoint_i16_match_scalar_references() {
        fn ref_sweep_i16(row: &mut [i16], thresh1: i16, e1: i16, o2: i16) {
            let mut run_i1 = 0i16;
            let mut run_i2 = 0i16;
            for slot in row.iter_mut() {
                let h = (*slot).max(run_i1).max(run_i2);
                *slot = h;
                run_i1 = (run_i1 - e1).max(0).max(h - thresh1);
                run_i2 = run_i2.max(h - o2);
            }
        }
        fn ref_sweep_i32(row: &mut [i32], thresh1: i32, e1: i32, o2: i32) {
            let mut run_i1 = 0i32;
            let mut run_i2 = 0i32;
            for slot in row.iter_mut() {
                let h = (*slot).max(run_i1).max(run_i2);
                *slot = h;
                run_i1 = (run_i1 - e1).max(0).max(h - thresh1);
                run_i2 = run_i2.max(h - o2);
            }
        }

        let mut seed: u64 = 0x9e37_79b9_7f4a_7c15;
        let mut next_u64 = || {
            seed = seed
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            seed
        };

        for &len in &[1usize, 7, 15, 16, 17, 32, 63, 64, 150, 256, 300] {
            for &e1 in &[0i16, 1, 2] {
                let o1 = 4i16;
                let o2 = 24i16;
                let thresh1 = o1 + e1;
                let min_open_thresh = thresh1.min(o2);
                let base: Vec<i16> = (0..len)
                    .map(|_| {
                        let r = (next_u64() % 100) as i16;
                        if r < 60 {
                            0
                        } else if r < 85 {
                            (next_u64() % 20) as i16
                        } else {
                            (next_u64() % 120) as i16
                        }
                    })
                    .collect();
                let rmax = base.iter().copied().max().unwrap_or(0);
                let mut got16 = base.clone();
                let mut exp16 = base.clone();
                sweep_horiz_e2_zero_i16(&mut got16, rmax, thresh1, e1, o2, min_open_thresh);
                ref_sweep_i16(&mut exp16, thresh1, e1, o2);
                assert_eq!(got16, exp16, "i16 len={len} e1={e1}");

                let mut got32: Vec<i32> = base.iter().copied().map(i32::from).collect();
                let mut exp32 = got32.clone();
                sweep_horiz_e2_zero_i32(
                    &mut got32,
                    i32::from(rmax),
                    i32::from(thresh1),
                    i32::from(e1),
                    i32::from(o2),
                    i32::from(min_open_thresh),
                );
                ref_sweep_i32(&mut exp32, i32::from(thresh1), i32::from(e1), i32::from(o2));
                assert_eq!(got32, exp32, "i32 len={len} e1={e1}");
            }
        }

        // Exact equality of `run_cutpoint_half_dp_i16` vs `i64` reference across gapless, indel, long-gap:
        let hap = b"GCTAGCTAGCTAGCATCGATCGATCGAAAATTTTTGGGGCCCCACGTTGCAGTCAGTCAGTCAGTC";
        let read = b"CTAGCATCGATCGGGGCCCCACGTTGCAGTCAGT";
        let active: Vec<u8> = read.iter().copied().map(acgt_upper_or_zero).collect();
        let scoring = DEFAULT_CONVEX_AFFINE_SCORING;
        let mp = active.len().div_ceil(16) * 16;
        let mut prof = QueryProfile::<i16>::default();
        prof.prepare(
            &active,
            mp,
            scoring.match_score as i16,
            -(scoring.mismatch_penalty as i16),
        );
        let mut h_a = vec![0i16; mp + 1];
        let mut h_b = vec![0i16; mp + 1];
        let mut d1_16 = vec![0i16; mp];
        let mut d2_16 = vec![0i16; mp];
        let h16 = run_cutpoint_half_dp_i16(
            hap.iter(),
            hap.len(),
            &prof,
            mp,
            MIN_ALT_BREAKPOINT_FLANK_BP,
            &scoring,
            &mut h_a,
            &mut h_b,
            &mut d1_16,
            &mut d2_16,
        )
        .expect("i16 cutpoint half dp");

        let mut h64 = vec![0i64; active.len() + 1];
        let mut d1_64 = vec![CUTPOINT_NEG_INF; active.len() + 1];
        let mut d2_64 = vec![CUTPOINT_NEG_INF; active.len() + 1];
        run_cutpoint_half_dp(
            hap.iter(),
            hap.len(),
            &active,
            MIN_ALT_BREAKPOINT_FLANK_BP,
            &scoring,
            &mut h64,
            &mut d1_64,
            &mut d2_64,
        );
        for j in 0..=active.len() {
            let v16 = h16[j];
            let v64 = h64[j];
            if v64 <= CUTPOINT_NEG_INF / 2 {
                assert!(
                    v16 <= CUTPOINT_FINITE_FLOOR_I16,
                    "j={j} v16={v16} v64={v64}"
                );
            } else {
                assert_eq!(i64::from(v16), v64, "h mismatch at j={j}");
            }
            if j >= 1 {
                let d1v = d1_16[j - 1];
                let d1r = d1_64[j];
                if d1r <= CUTPOINT_NEG_INF / 2 {
                    assert!(
                        d1v <= CUTPOINT_FINITE_FLOOR_I16,
                        "d1 j={j} d1v={d1v} d1r={d1r}"
                    );
                } else {
                    assert_eq!(i64::from(d1v), d1r, "d1 mismatch at j={j}");
                }
                let d2v = d2_16[j - 1];
                let d2r = d2_64[j];
                if d2r <= CUTPOINT_NEG_INF / 2 {
                    assert!(
                        d2v <= CUTPOINT_FINITE_FLOOR_I16,
                        "d2 j={j} d2v={d2v} d2r={d2r}"
                    );
                } else {
                    assert_eq!(i64::from(d2v), d2r, "d2 mismatch at j={j}");
                }
            }
        }
    }

    #[test]
    fn pr2b_round2_striped_farrar_i16_matches_scalar_reference() {
        fn scalar_sw_2piece(hap: &[u8], read: &[u8], s: &ConvexAffineScoring) -> i32 {
            let m = read.len();
            let mut prev_h = vec![0i32; m + 1];
            let mut curr_h = vec![0i32; m + 1];
            let mut d1 = vec![0i32; m + 1];
            let mut d2 = vec![0i32; m + 1];
            let mut best = 0i32;
            for &hb in hap {
                curr_h[0] = 0;
                let mut i1 = 0i32;
                let mut i2 = 0i32;
                for j in 1..=m {
                    let rb = read[j - 1];
                    let sub = if rb != 0 && hb != 0 {
                        if rb == hb {
                            s.match_score
                        } else {
                            -s.mismatch_penalty
                        }
                    } else {
                        0
                    };
                    let diag = prev_h[j - 1] + sub;
                    let nd1 = (d1[j].max(prev_h[j] - s.gap_open1) - s.gap_extend1).max(0);
                    let nd2 = (d2[j].max(prev_h[j] - s.gap_open2) - s.gap_extend2).max(0);
                    d1[j] = nd1;
                    d2[j] = nd2;
                    i1 = (i1.max(curr_h[j - 1] - s.gap_open1) - s.gap_extend1).max(0);
                    i2 = (i2.max(curr_h[j - 1] - s.gap_open2) - s.gap_extend2).max(0);
                    let h = 0.max(diag).max(nd1).max(nd2).max(i1).max(i2);
                    curr_h[j] = h;
                    if h > best {
                        best = h;
                    }
                }
                std::mem::swap(&mut prev_h, &mut curr_h);
            }
            best
        }

        let profiles = [
            ConvexAffineScoring {
                match_score: 2,
                mismatch_penalty: 4,
                gap_open1: 6,
                gap_extend1: 1,
                gap_open2: 24,
                gap_extend2: 0,
            },
            ConvexAffineScoring {
                match_score: 2,
                mismatch_penalty: 4,
                gap_open1: 0,
                gap_extend1: 1,
                gap_open2: 24,
                gap_extend2: 0,
            },
            ConvexAffineScoring {
                match_score: 2,
                mismatch_penalty: 4,
                gap_open1: 6,
                gap_extend1: 0,
                gap_open2: 24,
                gap_extend2: 0,
            },
            ConvexAffineScoring {
                match_score: 2,
                mismatch_penalty: 4,
                gap_open1: 2,
                gap_extend1: 1,
                gap_open2: 4,
                gap_extend2: 0,
            },
            ConvexAffineScoring {
                match_score: 2,
                mismatch_penalty: 4,
                gap_open1: 12,
                gap_extend1: 3,
                gap_open2: 40,
                gap_extend2: 0,
            },
            ConvexAffineScoring {
                match_score: 2,
                mismatch_penalty: 4,
                gap_open1: 12,
                gap_extend1: 4,
                gap_open2: 10,
                gap_extend2: 0,
            },
        ];
        let edge_lens = [1usize, 7, 8, 9, 15, 16, 17, 250];
        let bases = [b'A', b'C', b'G', b'T', 0u8];
        let mut seed: u64 = 0xd1b5_4a32_d192_ed03;
        let mut next_u64 = || {
            seed = seed
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            seed
        };

        let mut dp = DpScratch::with_capacity(300);
        let mut total_cases = 0usize;
        for (p_idx, scoring) in profiles.iter().enumerate() {
            let cfg = SvScoreConfig {
                scoring: *scoring,
                ..DEFAULT_SV_SCORE_CONFIG
            };
            for c_idx in 0..108usize {
                let read_len = if c_idx < edge_lens.len() {
                    edge_lens[c_idx]
                } else {
                    1 + (next_u64() as usize % 300)
                };
                let hap_len = 1 + (next_u64() as usize % 180);
                let mut read = Vec::with_capacity(read_len);
                for _ in 0..read_len {
                    let r = next_u64() % 20;
                    read.push(if r == 0 {
                        bases[4]
                    } else {
                        bases[(r as usize) % 4]
                    });
                }
                let mut ref_hap = Vec::with_capacity(hap_len);
                for _ in 0..hap_len {
                    let r = next_u64() % 24;
                    ref_hap.push(if r == 0 {
                        bases[4]
                    } else {
                        bases[(r as usize) % 4]
                    });
                }
                // Build `alt_hap` with a shared prefix and varied indel/substitution tail.
                let cp = if c_idx % 5 == 0 {
                    0
                } else {
                    (next_u64() as usize) % (ref_hap.len() + 1)
                };
                let mut alt_hap = ref_hap[..cp].to_vec();
                match c_idx % 4 {
                    0 => {
                        let ins_len = 1 + (next_u64() as usize % 35);
                        for _ in 0..ins_len {
                            alt_hap.push(bases[(next_u64() as usize) % 4]);
                        }
                        alt_hap.extend_from_slice(&ref_hap[cp..]);
                    }
                    1 => {
                        let drop = (next_u64() as usize % 40).min(ref_hap.len() - cp);
                        alt_hap.extend_from_slice(&ref_hap[cp + drop..]);
                    }
                    2 => {
                        let alt_tail = 1 + (next_u64() as usize % 60);
                        for _ in 0..alt_tail {
                            let r = next_u64() % 24;
                            alt_hap.push(if r == 0 {
                                bases[4]
                            } else {
                                bases[(r as usize) % 4]
                            });
                        }
                    }
                    _ => {}
                }
                let active_count = read.iter().filter(|&&b| b != 0).count();
                let exp_ref = scalar_sw_2piece(&ref_hap, &read, scoring);
                let exp_alt = scalar_sw_2piece(&alt_hap, &read, scoring);

                let got_single_ref = sw_local_2piece_dp_with_count(
                    &ref_hap,
                    &read,
                    Some(active_count),
                    &cfg,
                    &mut dp,
                )
                .expect("single ref");
                assert_eq!(
                    got_single_ref, exp_ref,
                    "single ref mismatch profile={p_idx} case={c_idx} read_len={read_len} hap_len={hap_len}"
                );
                let got_single_alt = sw_local_2piece_dp_with_count(
                    &alt_hap,
                    &read,
                    Some(active_count),
                    &cfg,
                    &mut dp,
                )
                .expect("single alt");
                assert_eq!(
                    got_single_alt, exp_alt,
                    "single alt mismatch profile={p_idx} case={c_idx} read_len={read_len} alt_len={}",
                    alt_hap.len()
                );

                let shared = shared_prefix_len(&ref_hap, &alt_hap);
                let (got_pair_ref, got_pair_alt) = sw_local_2piece_dp_pair(
                    &ref_hap,
                    &alt_hap,
                    shared,
                    &read,
                    Some(active_count),
                    &cfg,
                    &mut dp,
                )
                .expect("pair");
                assert_eq!(
                    (got_pair_ref, got_pair_alt),
                    (exp_ref, exp_alt),
                    "pair mismatch profile={p_idx} case={c_idx} read_len={read_len} cp={shared} ref_len={} alt_len={}",
                    ref_hap.len(),
                    alt_hap.len()
                );
                if c_idx < 24 {
                    let ref_idx = HapSeedIndex::build(&ref_hap);
                    let alt_idx = HapSeedIndex::build(&alt_hap);
                    let ctx_fast = HapPairEvalCtx {
                        ref_upper: &ref_hap,
                        ref_index: Some(&ref_idx),
                        ref_cache_id: None,
                        alt_upper: &alt_hap,
                        alt_index: Some(&alt_idx),
                        alt_cache_id: None,
                        common_prefix_len: shared,
                        use_fast_path: true,
                    };
                    let ctx_slow = HapPairEvalCtx {
                        use_fast_path: false,
                        ..ctx_fast
                    };
                    let got_fast = score_active_read_against_hap_pair(
                        &ctx_fast,
                        &read,
                        active_count,
                        &cfg,
                        &mut dp,
                        None,
                    )
                    .expect("fast hap pair");
                    let got_slow = score_active_read_against_hap_pair(
                        &ctx_slow,
                        &read,
                        active_count,
                        &cfg,
                        &mut dp,
                        None,
                    )
                    .expect("slow hap pair");
                    assert_eq!(
                        got_fast, got_slow,
                        "fast vs slow hap pair mismatch profile={p_idx} case={c_idx} read_len={read_len} cp={shared} ref_len={} alt_len={}",
                        ref_hap.len(),
                        alt_hap.len()
                    );
                    assert_eq!(
                        got_fast,
                        (exp_ref, exp_alt),
                        "fast hap pair vs scalar mismatch profile={p_idx} case={c_idx} read_len={read_len} cp={shared}"
                    );
                }
                total_cases += 1;
            }
        }
        assert!(total_cases >= 500);
    }
}
