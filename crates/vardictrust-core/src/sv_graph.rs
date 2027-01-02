//! Bounded global two-pass structural variant breakpoint graph (`--sv=graph|full`).
//!
//! Implements the Pass 1 per-tile streaming SV sketch ([`TileSvSketch`]) and bounded global
//! breakpoint graph ([`GlobalSvGraph`]) feeding single-contig-pinned Pass 2 refinement
//! (`sv_pass2`) and paired VCFv4.2/v4.3 `BND` / one-end-anchored `<INS>` assembly:
//! - [`BndOrientation`]: single canonical 4-way VCFv4.2/v4.3 breakend orientation table
//!   (empirically verified across `72/72` curated `HG008` `BND`s in `M0`).
//! - [`TlenHistogram`]: fixed `4 KiB` (`[u64; 512]`, `16 bp` bins `0..8176+`) associative and
//!   commutative R1 proper-pair (`0x2`, `MAPQ >= 20`) insert-size sketch computing
//!   `max_normal_tlen` (`max(median + 6 * mad, p99_9 + 2 * mad).clamp(500, 10_000)` when
//!   `total >= 1,000`, `(median + 6 * mad).clamp(500, 10_000)` when `>= 32`, `1_000` fallback).
//! - [`TileSvSketch`]: single-owner (`alignment_start ∈ [owned_start, owned_end]`), zero-sequence
//!   per-tile sketch capturing inter-chromosomal and discordant intra-chromosomal read pairs,
//!   `SA:Z:` split-read transitions, and opt-in `SvMode::Full` unmapped-mate [`OeaAnchorBucket`]s
//!   plus unplaced-mate `QNAME` hashes under hard per-tile caps ([`MAX_TILE_EDGES`],
//!   [`MAX_TILE_OEA_ANCHORS`]), skipping collapsed-repeat sunk bins (`Issue #229`).
//! - [`GlobalSvGraph`]: deterministic tile-ordered accumulator capped strictly at
//!   [`MAX_GLOBAL_GRAPH_BYTES`] (`128 MiB`) and [`MAX_PASS2_CLUSTERS`] (`8,192`), backed exclusively
//!   by [`BTreeMap`] / [`BTreeSet`] for iteration-order determinism (with [`FxHashSet`] used
//!   solely as a non-iterated membership set for bounded EOF `*` unplaced-OEA lookup).

#![forbid(unsafe_code)]

use crate::bam::{mate_reference_is_equal, SamRecord};
#[doc(inline)]
pub use crate::sv_collect::hash_qname;
use crate::types::Pos1;
use noodles::sam::alignment::record::cigar::op::Kind as CigarKind;
use rustc_hash::{FxHashMap, FxHashSet};
use std::collections::{BTreeMap, BTreeSet};

/// Number of `16 bp` bins (`1,024`, covering `0..16,368+ bp`) in [`TlenHistogram`].
pub const TLEN_HIST_BINS: usize = 1_024;

/// Width in base pairs (`16 bp`) of each [`TlenHistogram`] bin.
pub const TLEN_BIN_WIDTH_BP: u32 = 16;

const MAX_TLEN_HIST_BIN_U32: u32 = (TLEN_HIST_BINS - 1) as u32;

/// Minimum mapping quality (`20`) required for R1 proper pairs entering [`TlenHistogram`].
pub const MIN_TLEN_HIST_MAPQ: u8 = 20;

/// Minimum R1 proper-pair count (`32`) required before [`TlenHistogram::max_normal_tlen`]
/// switches from [`DEFAULT_FALLBACK_MAX_NORMAL_TLEN`] (`1,000 bp`) to `median + 6 * mad`.
pub const MIN_TLEN_HIST_OBS: u64 = 32;

/// Minimum R1 proper-pair count (`1,000`) required before [`TlenHistogram::max_normal_tlen`]
/// activates its right-skewed tail guard `max(median + 6 * mad, p99_9 + 2 * mad)`.
pub const MIN_TLEN_RIGHT_TAIL_OBS: u64 = 1_000;

/// Fallback `max_normal_tlen` (`1,000 bp`) when fewer than [`MIN_TLEN_HIST_OBS`] proper pairs were observed.
pub const DEFAULT_FALLBACK_MAX_NORMAL_TLEN: u32 = 1_000;

/// Lower clamp (`500 bp`) applied by [`TlenHistogram::max_normal_tlen`].
pub const MIN_MAX_NORMAL_TLEN_BP: u32 = 500;

/// Upper clamp (`10,000 bp`) applied by [`TlenHistogram::max_normal_tlen`].
pub const MAX_MAX_NORMAL_TLEN_BP: u32 = 10_000;

/// Minimum `|TLEN|` (`500 bp`) classifying an improper intra-chromosomal inward `+-` pair as discordant.
pub const MIN_DISCORDANT_INTRA_TLEN_BP: u32 = 500;

/// Minimum genomic breakpoint separation (`50 bp`) required for intra-chromosomal `SA:Z:` BND split edges.
pub const MIN_INTRA_SA_SPAN_BP: u32 = 50;

/// Minimum soft/hard clip length (`5 bp`) required at both breakends of an `SA:Z:` chimeric transition.
pub const MIN_SA_CLIP_BP: u32 = 5;

/// Maximum template-query overlap (`64 bp` microhomology) permitted between adjacent `SA:Z:` segments.
const MAX_SA_QUERY_OVERLAP_BP: i64 = 64;

/// Maximum unaligned template-query gap (`512 bp` non-templated junction insertion) permitted between adjacent `SA:Z:` segments.
const MAX_SA_QUERY_INSERT_GAP_BP: i64 = 512;

/// Maximum number of segments (`8`: primary/self + up to `7` `SA:Z:` entries) chained per split read.
/// Tile-span scaling factor (`1..=64`) normalized to `100 kbp` tiles (`B4/M9`).
#[inline]
#[must_use]
pub(crate) fn tile_scale_for_span(tile_span_bp: u32) -> usize {
    usize::try_from(tile_span_bp.div_ceil(100_000))
        .unwrap_or(64)
        .clamp(1, 64)
}

/// Minimum anchor `MAPQ` (`10`) required to record an `SvMode::Full` [`OeaAnchorBucket`].
pub const MIN_OEA_ANCHOR_MAPQ: u8 = 10;

/// Genomic bin width (`64 bp`) used to group [`OeaAnchorBucket`] records per contig and strand.
pub const OEA_ANCHOR_BIN_BP: u32 = 64;

/// Minimum inward soft/hard clip length (`6 bp`) marking an OEA anchor as clip-anchored.
pub const MIN_OEA_ANCHOR_CLIP_BP: u32 = 6;

/// Hard per-tile discordant/split edge cap (`32,768` edges).
pub const MAX_TILE_EDGES: usize = 32_768;

/// Hard per-tile `SvMode::Full` [`OeaAnchorBucket`] (and unplaced `QNAME` hash) cap (`16,384`).
pub const MAX_TILE_OEA_ANCHORS: usize = 16_384;

/// Default global breakpoint graph memory ceiling (`128 MiB`).
pub const MAX_GLOBAL_GRAPH_BYTES: usize = 128 * 1024 * 1024;

/// Host-budget-scaled upper ceiling (`512 MiB`) on [`GlobalSvGraph::with_max_bytes`].
pub const HARD_MAX_GLOBAL_GRAPH_BYTES: usize = 512 * 1024 * 1024;

/// Hard maximum number of admitted Pass 2 breakpoint clusters (`8,192`) for single-contig runs.
pub const MAX_PASS2_CLUSTERS: usize = 8_192;

/// Hard maximum number of admitted Pass 2 breakpoint clusters (`32,768`) for multi-contig WGS runs.
pub const MAX_PASS2_CLUSTERS_WGS: usize = 32_768;

/// Per-contig Pass 2 cluster scaling increment (`2,048`) applied across multi-contig runs up to
/// [`MAX_PASS2_CLUSTERS_WGS`].
const PASS2_CLUSTERS_PER_CONTIG: usize = 2_048;

/// Minimum graph byte budget (`16 MiB`) above which `unplaced_qname_hashes` is capped at
/// `max_bytes / 4` so unplaced hashes cannot starve breakpoint edges or OEA anchors.
const UNPLACED_HASH_SUBBUDGET_THRESHOLD_BYTES: usize = 16 * 1024 * 1024;

/// 2D spatial grid cell width (`3,000 bp = 2 * MAX_CLUSTER_RADIUS_BP`) for lossless `3x3`
/// singleton edge compaction.
const COMPACT_CELL_BP: u32 = MAX_CLUSTER_RADIUS_BP.saturating_mul(2);

/// Strict superset single-linkage gap (`1,536 bp`) for lossless OEA bucket compaction.
const OEA_COMPACT_MAX_GAP_BP: u32 =
    ((MAX_CLUSTER_RADIUS_BP / OEA_ANCHOR_BIN_BP) + 1) * OEA_ANCHOR_BIN_BP;

const ALL_BND_ORIENTS: [BndOrientation; 4] = [
    BndOrientation::PlusMinus,
    BndOrientation::MinusPlus,
    BndOrientation::PlusPlus,
    BndOrientation::MinusMinus,
];

fn select_fair_share_by_tid<T, FKey, FCmp, FDrop>(
    items: Vec<T>,
    cap: usize,
    key_tid: FKey,
    cmp: FCmp,
    mut on_drop: FDrop,
) -> (Vec<T>, u64)
where
    FKey: Fn(&T) -> u32,
    FCmp: Fn(&T, &T) -> std::cmp::Ordering,
    FDrop: FnMut(&T),
{
    let mut by_tid: BTreeMap<u32, Vec<T>> = BTreeMap::new();
    for item in items {
        by_tid.entry(key_tid(&item)).or_default().push(item);
    }
    let fair_share = (cap / by_tid.len().max(1)).max(1);
    let mut selected: Vec<T> = Vec::with_capacity(cap);
    let mut overflow: Vec<T> = Vec::new();
    for mut group in by_tid.into_values() {
        group.sort_by(&cmp);
        if group.len() > fair_share {
            overflow.extend(group.drain(fair_share..));
        }
        selected.extend(group);
    }
    if selected.len() > cap {
        selected.sort_by(&cmp);
        let mut dropped = 0u64;
        for d in selected.drain(cap..) {
            on_drop(&d);
            dropped = dropped.saturating_add(1);
        }
        for d in &overflow {
            on_drop(d);
            dropped = dropped.saturating_add(1);
        }
        return (selected, dropped);
    }
    overflow.sort_by(&cmp);
    let rem = cap.saturating_sub(selected.len());
    let take = rem.min(overflow.len());
    let mut dropped = 0u64;
    if let Some(tail) = overflow.get(take..) {
        dropped = tail.len() as u64;
        for d in tail {
            on_drop(d);
        }
    }
    selected.extend(overflow.into_iter().take(take));
    (selected, dropped)
}

#[inline]
fn effective_pass2_cluster_cap(distinct_contigs: usize) -> usize {
    if distinct_contigs <= 1 {
        MAX_PASS2_CLUSTERS
    } else {
        distinct_contigs
            .saturating_mul(PASS2_CLUSTERS_PER_CONTIG)
            .clamp(MAX_PASS2_CLUSTERS, MAX_PASS2_CLUSTERS_WGS)
    }
}

#[derive(Clone, Copy)]
enum CellTumorState {
    One(u64),
    TwoOrMore,
}

#[inline]
fn insert_cell_tumor_qh(
    grid: &mut FxHashMap<(u32, u32), CellTumorState>,
    cell: (u32, u32),
    qh: u64,
) {
    match grid.entry(cell) {
        std::collections::hash_map::Entry::Vacant(slot) => {
            slot.insert(CellTumorState::One(qh));
        }
        std::collections::hash_map::Entry::Occupied(mut slot) => {
            if matches!(*slot.get(), CellTumorState::One(existing) if existing != qh) {
                slot.insert(CellTumorState::TwoOrMore);
            }
        }
    }
}

/// Lower clamp (`500 bp`) on `GlobalSvGraph` 2D breakpoint clustering radius.
pub const MIN_CLUSTER_RADIUS_BP: u32 = 500;

/// Upper clamp (`1,500 bp`) on `GlobalSvGraph` 2D breakpoint clustering radius.
pub const MAX_CLUSTER_RADIUS_BP: u32 = 1_500;

/// Minimum per-side mean mapping quality (`10.0`) required for bilateral [`BndClusterCandidate`] admission.
pub const MIN_CLUSTER_MEAN_MAPQ: f64 = 10.0;

/// Minimum high-MAPQ anchor mean mapping quality (`30.0`) required to admit an asymmetric
/// anchor-repeat somatic [`BndClusterCandidate`] (`normal_sr == 0 && normal_dp == 0`).
pub const MIN_ASYM_ANCHOR_MEAN_MAPQ: f64 = 30.0;

/// Maximum aligned span (`2,000 bp`) of an internal `SA:Z:` transduced mobile-element donor hop
/// (`chrA -> chrSrc(<= 2 kbp) -> chrA`) suppressed from spawning inter-chromosomal shadow BNDs.
const MAX_MEI_TRANSDUCTION_HOP_BP: u32 = crate::sv::MAX_MEI_TRANSDUCTION_HOP_BP;

/// Maximum recipient target-site duplication / deletion return offset (`50 bp`) between the
/// flanking `chrA` segments of a 3-hop `chrA -> chrSrc -> chrA` transduced-MEI `SA:Z:` chain.
const MAX_MEI_TSD_RETURN_SPAN_BP: u32 = crate::sv::MAX_MEI_TSD_RETURN_SPAN_BP;

/// Maximum single-linkage gap (`2,500 bp`) clustering Pass 1 MEI donor observations on a single donor contig.
const MAX_MEI_DONOR_CLUSTER_GAP_BP: u32 = 2_500;

/// Minimum templated MEI donor span (`100 bp`) estimated from bilateral Pass 1 donor evidence.
const MIN_MEI_DONOR_SPAN_EST_BP: u32 = crate::sv::MIN_MEI_DONOR_SPAN_BP;

/// Maximum templated MEI donor span (`10,000 bp`) estimated from bilateral Pass 1 donor evidence.
const MAX_MEI_DONOR_SPAN_EST_BP: u32 = crate::sv::MAX_MEI_DONOR_SPAN_BP;

/// Intra-chromosomal rearrangement exclusion padding (`250 bp`) around candidate MEI donor intervals.
const MEI_DONOR_REARRANGEMENT_GUARD_BP: u32 = crate::sv::MEI_DONOR_INTRA_REARRANGEMENT_PAD_BP;

/// Split-read target coordinate tolerance (`30 bp`) around a collapsed MEI TSD interval.
const MEI_TARGET_SR_TOL_BP: u32 = 30;

/// Discordant-pair outer-coordinate reach (`450 bp`) upstream/downstream of a collapsed MEI TSD interval.
const MEI_TARGET_DP_REACH_BP: u32 = 450;

/// Shared Pass 2 breakpoint window half-width (`600..=1,500 bp`) scaled to `max_normal_tlen`,
/// used identically by `sv_graph` unplaced-hash retention and `sv_pass2` OEA window scans.
#[inline]
#[must_use]
pub(crate) const fn dynamic_pass2_window_flank_bp(max_normal_tlen: u32) -> u32 {
    let base = crate::sv_pass2::PASS2_WINDOW_FLANK_BP;
    let half = max_normal_tlen / 2;
    if half < base {
        base
    } else if half > 1_500 {
        1_500
    } else {
        half
    }
}

/// 1D bin width (`4,096 bp`) used to retain bilateral inter-chromosomal MEI donor pockets
/// across a 4-bin span (`<= 16,384 bp`, strictly covering `MEI_TARGET_DP_REACH_BP = 450 bp` and
/// `MAX_MEI_DONOR_SPAN_EST_BP = 10,000 bp`).
const MEI_POCKET_BIN_BP: u32 = 4_096;

/// Minimum `QNAME` retention margin (`512 bp`) added past `dynamic_pass2_window_flank_bp`
/// when pruning staged `pending_unplaced_by_tid` hashes.
const MIN_UNPLACED_RETENTION_PAD_BP: u32 = 512;

/// Minimum distinct Tumor molecules (`3`) required on each TSD flank (`L` and `R`) to infer an MEI donor span.
const MIN_MEI_DONOR_SIDE_MOLS: usize = 3;

const SAM_FLAG_PAIRED: u16 = 0x0001;
const SAM_FLAG_PROPER_PAIR: u16 = 0x0002;
const SAM_FLAG_UNMAPPED: u16 = 0x0004;
const SAM_FLAG_MATE_UNMAPPED: u16 = 0x0008;
const SAM_FLAG_REVERSE: u16 = 0x0010;
const SAM_FLAG_MATE_REVERSE: u16 = 0x0020;
const SAM_FLAG_READ1: u16 = 0x0040;
const SAM_FLAG_READ2: u16 = 0x0080;
const SAM_FLAG_SECONDARY: u16 = 0x0100;
const SAM_FLAG_QCFAIL: u16 = 0x0200;
const SAM_FLAG_DUP: u16 = 0x0400;
const SAM_FLAG_SUPPLEMENTARY: u16 = 0x0800;
const REJECT_NON_PRIMARY_OR_UNMAPPED_MASK: u16 =
    SAM_FLAG_UNMAPPED | SAM_FLAG_SECONDARY | SAM_FLAG_QCFAIL;

const BTREE_NODE_OVERHEAD_BYTES: usize = crate::sv::SV_BTREE_NODE_OVERHEAD_BYTES;
const FXHASH_SLOT_BYTES: usize = 16;
const PARTITION_VEC_MAX_GROWTH_CHUNK: usize = 4_096;
const MISSING_MAPQ_SENTINEL: u8 = u8::MAX;

/// Computes the canonical deterministic 64-bit `QNAME` hash (`FNV-1a` + `SplitMix64`),
/// identical to [`crate::sv_collect::hash_qname`].
#[inline]
#[must_use]
pub fn qname_hash(qname: &[u8]) -> u64 {
    hash_qname(qname)
}

#[inline]
const fn sanitize_mapq(raw: Option<u8>) -> u8 {
    match raw {
        Some(mq) if mq != u8::MAX => mq,
        _ => 0,
    }
}

#[inline]
const fn encode_opt_mapq(mq: Option<u8>) -> u8 {
    match mq {
        Some(v) if v != MISSING_MAPQ_SENTINEL => v,
        _ => MISSING_MAPQ_SENTINEL,
    }
}

#[inline]
const fn decode_opt_mapq(raw: u8) -> Option<u8> {
    if raw == MISSING_MAPQ_SENTINEL {
        None
    } else {
        Some(raw)
    }
}

#[inline]
const fn normalize_vcf_base_byte(b: u8) -> u8 {
    match b {
        b'A' | b'a' => b'A',
        b'C' | b'c' => b'C',
        b'G' | b'g' => b'G',
        b'T' | b't' => b'T',
        _ => b'N',
    }
}

/// Four-way VCFv4.2/v4.3 breakend (`BND`) adjacency orientation from Breakend 1 (`pos1`) to
/// Breakend 2 (`pos2`), empirically verified across `72/72` curated `HG008` somatic `BND`s (`M0`).
///
/// | Variant | VCF `ALT` | DP Strands `(s1, s2)` | `SA:Z:` Clips `bp1 -> bp2` | `SA:Z:` Strand | Reciprocal |
/// | :--- | :--- | :--- | :--- | :--- | :--- |
/// | [`Self::PlusMinus`] | `t[p[` | `+-` | `R -> L` | same | [`Self::MinusPlus`] (`]p]t`) |
/// | [`Self::MinusPlus`] | `]p]t` | `-+` | `L -> R` | same | [`Self::PlusMinus`] (`t[p[`) |
/// | [`Self::PlusPlus`] | `t]p]` | `++` | `R -> R` | opposite | [`Self::PlusPlus`] (`t]p]`) |
/// | [`Self::MinusMinus`] | `[p[t` | `--` | `L -> L` | opposite | [`Self::MinusMinus`] (`[p[t`) |
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[repr(u8)]
pub enum BndOrientation {
    /// VCF `t[p[`: 3' of `pos1` (`+`) joined to 5' of `pos2` (`+`); DP `+-`, `SA` `R->L` same strand.
    PlusMinus = 0,
    /// VCF `]p]t`: 3' of `pos2` (`+`) joined to 5' of `pos1` (`+`); DP `-+`, `SA` `L->R` same strand.
    MinusPlus = 1,
    /// VCF `t]p]`: 3' of `pos1` (`+`) joined to reverse-complement left of `pos2` (`-`); DP `++`, `SA` `R->R` opposite strand.
    PlusPlus = 2,
    /// VCF `[p[t`: reverse-complement right of `pos2` (`-`) joined to 5' of `pos1` (`+`); DP `--`, `SA` `L->L` opposite strand.
    MinusMinus = 3,
}

impl BndOrientation {
    /// Infers breakend orientation from discordant read-pair alignment strands `(s1_rev, s2_rev)`,
    /// where `false` denotes forward (`+`) and `true` denotes reverse-complement (`-`, `0x10`/`0x20`).
    #[inline]
    #[must_use]
    pub const fn from_dp_strands(s1_rev: bool, s2_rev: bool) -> Self {
        match (s1_rev, s2_rev) {
            (false, true) => Self::PlusMinus,
            (true, false) => Self::MinusPlus,
            (false, false) => Self::PlusPlus,
            (true, true) => Self::MinusMinus,
        }
    }

    /// Infers breakend orientation from reference-coordinate CIGAR clip sides at Breakend 1 and
    /// Breakend 2 (`true` = right/3' reference clip, `false` = left/5' reference clip) and whether
    /// both `SA:Z:` alignments map to the same reference strand.
    ///
    /// Returns `None` for the 4 non-chimeric combinations (`(R, R, same)`, `(L, L, same)`,
    /// `(R, L, opp)`, `(L, R, opp)`) where both segments align the same half of the query read.
    #[inline]
    #[must_use]
    pub const fn from_sa_clips(
        clip1_is_right: bool,
        clip2_is_right: bool,
        same_strand: bool,
    ) -> Option<Self> {
        match (clip1_is_right, clip2_is_right, same_strand) {
            (true, false, true) => Some(Self::PlusMinus),
            (false, true, true) => Some(Self::MinusPlus),
            (true, true, false) => Some(Self::PlusPlus),
            (false, false, false) => Some(Self::MinusMinus),
            _ => None,
        }
    }

    /// Returns the reciprocal orientation observed from Breakend 2 looking back toward Breakend 1.
    #[inline]
    #[must_use]
    pub const fn reciprocal(self) -> Self {
        match self {
            Self::PlusMinus => Self::MinusPlus,
            Self::MinusPlus => Self::PlusMinus,
            Self::PlusPlus => Self::PlusPlus,
            Self::MinusMinus => Self::MinusMinus,
        }
    }

    /// Compact `2-bit` (`0..=3`) encoding for deterministic sort keys and VCF accumulators.
    #[inline]
    #[must_use]
    pub const fn orient_bits(self) -> u8 {
        self as u8
    }

    /// Decodes a `0..=3` value produced by [`Self::orient_bits`].
    #[inline]
    #[must_use]
    pub const fn from_orient_bits(bits: u8) -> Option<Self> {
        match bits {
            0 => Some(Self::PlusMinus),
            1 => Some(Self::MinusPlus),
            2 => Some(Self::PlusPlus),
            3 => Some(Self::MinusMinus),
            _ => None,
        }
    }

    /// Returns `true` when Breakend 1 clips on the right (`3'`) reference side (`t[p[` and `t]p]`).
    #[inline]
    #[must_use]
    pub const fn bp1_clip_is_right(self) -> bool {
        matches!(self, Self::PlusMinus | Self::PlusPlus)
    }

    /// Returns `true` when Breakend 2 clips on the right (`3'`) reference side (`]p]t` and `t]p]`).
    #[inline]
    #[must_use]
    pub const fn bp2_clip_is_right(self) -> bool {
        matches!(self, Self::MinusPlus | Self::PlusPlus)
    }

    /// Returns `true` when split-read segments at Breakend 1 and Breakend 2 share the same reference strand.
    #[inline]
    #[must_use]
    pub const fn sa_same_strand(self) -> bool {
        matches!(self, Self::PlusMinus | Self::MinusPlus)
    }

    /// Symbolic VCFv4.2/v4.3 bracket template (`"t[p["`, `"]p]t"`, `"t]p]"`, or `"[p[t"`).
    #[inline]
    #[must_use]
    pub const fn bracket_label(self) -> &'static str {
        match self {
            Self::PlusMinus => "t[p[",
            Self::MinusPlus => "]p]t",
            Self::PlusPlus => "t]p]",
            Self::MinusMinus => "[p[t",
        }
    }

    /// Formats the VCFv4.2/v4.3 `ALT` breakend replacement string without non-templated insertion bases.
    #[inline]
    #[must_use]
    pub fn format_vcf_alt(self, ref_base: u8, mate_chr: &str, mate_pos1: Pos1) -> String {
        self.format_vcf_alt_with_ins(ref_base, &[], mate_chr, mate_pos1)
    }

    /// Formats the VCFv4.2/v4.3 `ALT` breakend string with optional non-templated junction
    /// insertion bases `ins_seq` (`<ref><ins>[chr:pos[` / `<ref><ins>]chr:pos]` vs
    /// `]chr:pos]<ins><ref>` / `[chr:pos[<ins><ref>`).
    #[must_use]
    pub fn format_vcf_alt_with_ins(
        self,
        ref_base: u8,
        ins_seq: &[u8],
        mate_chr: &str,
        mate_pos1: Pos1,
    ) -> String {
        let anchor = char::from(normalize_vcf_base_byte(ref_base));
        let mut t_str = String::with_capacity(1usize.saturating_add(ins_seq.len()));
        if self.bp1_clip_is_right() {
            t_str.push(anchor);
            for &b in ins_seq {
                t_str.push(char::from(normalize_vcf_base_byte(b)));
            }
        } else {
            for &b in ins_seq {
                t_str.push(char::from(normalize_vcf_base_byte(b)));
            }
            t_str.push(anchor);
        }
        match self {
            Self::PlusMinus => format!("{t_str}[{mate_chr}:{mate_pos1}["),
            Self::MinusPlus => format!("]{mate_chr}:{mate_pos1}]{t_str}"),
            Self::PlusPlus => format!("{t_str}]{mate_chr}:{mate_pos1}]"),
            Self::MinusMinus => format!("[{mate_chr}:{mate_pos1}[{t_str}"),
        }
    }

    /// Normalizes a directed breakend pair `(tid1, pos1) -> (tid2, pos2)` with `orient` into a
    /// unique canonical representation with `(tid_lo, pos_lo) <= (tid_hi, pos_hi)`.
    ///
    /// Guarantees `canonical_pair_key(t1, p1, t2, p2, o) == canonical_pair_key(t2, p2, t1, p1, o.reciprocal())`
    /// for all coordinates, including zero-distance `(t1, p1) == (t2, p2)` pairs.
    #[inline]
    #[must_use]
    pub const fn canonical_pair_key(
        tid1: u32,
        pos1: Pos1,
        tid2: u32,
        pos2: Pos1,
        orient: Self,
    ) -> (u32, Pos1, u32, Pos1, Self) {
        if tid1 < tid2 || (tid1 == tid2 && pos1.0 < pos2.0) {
            (tid1, pos1, tid2, pos2, orient)
        } else if tid1 > tid2 || pos1.0 > pos2.0 {
            (tid2, pos2, tid1, pos1, orient.reciprocal())
        } else {
            let recip = orient.reciprocal();
            let canon_orient = if orient.orient_bits() <= recip.orient_bits() {
                orient
            } else {
                recip
            };
            (tid1, pos1, tid2, pos2, canon_orient)
        }
    }
}

/// Fixed-size (`[u64; 512]`, `4 KiB`) associative and commutative insert-size (`|TLEN|`) histogram
/// over `16 bp` bins (`0..8176+ bp`).
///
/// Populated strictly from single-owner (`alignment_start ∈ [owned_start, owned_end]`) primary
/// mapped `R1` (`0x40`, `!0x80`) proper-pair (`0x2`) records with `MAPQ >= 20`, guaranteeing
/// `Tiled == Untiled` invariance regardless of tile partitioning or merge tree topology.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct TlenHistogram {
    bins: [u64; TLEN_HIST_BINS],
}

impl Default for TlenHistogram {
    #[inline]
    fn default() -> Self {
        Self::new()
    }
}

impl TlenHistogram {
    /// Creates an empty [`TLEN_HIST_BINS`]-bin (`1,024`-bin) insert-size histogram.
    #[inline]
    #[must_use]
    pub const fn new() -> Self {
        Self {
            bins: [0u64; TLEN_HIST_BINS],
        }
    }

    /// Raw [`TLEN_HIST_BINS`]-bin array (`bin i` covers `[16*i, 16*i + 15]`,
    /// `bin TLEN_HIST_BINS - 1` covers `>= 16,368 bp`).
    #[inline]
    #[must_use]
    pub const fn bins(&self) -> &[u64; TLEN_HIST_BINS] {
        &self.bins
    }

    /// Records a single unsigned insert length `abs_tlen` (`bp`) into its `16 bp` bin
    /// (`<= TLEN_HIST_BINS - 1`).
    #[inline]
    pub fn observe_tlen(&mut self, abs_tlen: u32) {
        let idx = usize::try_from(abs_tlen / TLEN_BIN_WIDTH_BP)
            .unwrap_or(TLEN_HIST_BINS - 1)
            .min(TLEN_HIST_BINS - 1);
        if let Some(slot) = self.bins.get_mut(idx) {
            *slot = slot.saturating_add(1);
        }
    }

    /// Conditionally records `record` if it is a single-owner (`alignment_start ∈ [owned_start, owned_end]`)
    /// primary mapped `R1` proper pair (`0x2`) with `MAPQ >= 20` and `template_length != 0`.
    ///
    /// Returns `true` when the record was incorporated into the histogram.
    #[inline]
    pub fn observe_record(
        &mut self,
        record: &SamRecord,
        owned_start: Pos1,
        owned_end: Pos1,
    ) -> bool {
        self.observe_record_owned(
            record,
            owned_start.0.saturating_sub(1),
            owned_start,
            owned_end,
        )
    }

    /// Conditionally records `record` if it is owned by `(prev_covered_end, [owned_start, owned_end])`
    /// (`aln_start.0 > prev_covered_end && aln_start <= owned_end && aln_end >= owned_start.0`)
    /// and is a primary mapped `R1` proper pair (`0x2`) with `MAPQ >= 20` and `template_length != 0`.
    ///
    /// Returns `true` when the record was incorporated into the histogram.
    #[inline]
    pub fn observe_record_owned(
        &mut self,
        record: &SamRecord,
        prev_covered_end: u32,
        owned_start: Pos1,
        owned_end: Pos1,
    ) -> bool {
        self.observe_record_owned_with_dup(record, prev_covered_end, owned_start, owned_end, true)
    }

    #[inline]
    pub(crate) fn observe_record_owned_with_dup(
        &mut self,
        record: &SamRecord,
        prev_covered_end: u32,
        owned_start: Pos1,
        owned_end: Pos1,
        reject_dup: bool,
    ) -> bool {
        let required_flags = SAM_FLAG_PAIRED | SAM_FLAG_PROPER_PAIR | SAM_FLAG_READ1;
        let base_forbidden = SAM_FLAG_UNMAPPED
            | SAM_FLAG_MATE_UNMAPPED
            | SAM_FLAG_READ2
            | SAM_FLAG_SECONDARY
            | SAM_FLAG_QCFAIL
            | SAM_FLAG_SUPPLEMENTARY;
        let forbidden_flags = if reject_dup {
            base_forbidden | SAM_FLAG_DUP
        } else {
            base_forbidden
        };
        if (record.flags & required_flags) != required_flags
            || (record.flags & forbidden_flags) != 0
        {
            return false;
        }
        let mq = sanitize_mapq(record.mapping_quality);
        if mq < MIN_TLEN_HIST_MAPQ || record.template_length == 0 {
            return false;
        }
        if !record_in_owned_span(record, prev_covered_end, owned_start, owned_end) {
            return false;
        }
        self.observe_tlen(record.template_length.unsigned_abs());
        true
    }

    /// Associative and commutative bin-wise merge (`self[i] = self[i].saturating_add(other[i])`).
    #[inline]
    pub fn merge(&mut self, other: &Self) {
        for (dst, &src) in self.bins.iter_mut().zip(other.bins.iter()) {
            *dst = dst.saturating_add(src);
        }
    }

    /// Total proper-pair observations recorded across all [`TLEN_HIST_BINS`] bins.
    #[inline]
    #[must_use]
    pub fn total_observations(&self) -> u64 {
        self.bins.iter().copied().fold(0u64, u64::saturating_add)
    }

    #[inline]
    fn median_bin_and_total(&self) -> Option<(usize, u128)> {
        let total: u128 = self.bins.iter().map(|&c| u128::from(c)).sum();
        if total == 0 {
            return None;
        }
        let target = total.div_ceil(2);
        let mut cum = 0u128;
        for (idx, &count) in self.bins.iter().enumerate() {
            cum = cum.saturating_add(u128::from(count));
            if cum >= target {
                return Some((idx, total));
            }
        }
        Some((TLEN_HIST_BINS - 1, total))
    }

    /// Estimated median insert size in base pairs (`16 * median_bin + 8`), or `None` when empty.
    #[inline]
    #[must_use]
    pub fn median_bp(&self) -> Option<u32> {
        let (med_bin, _) = self.median_bin_and_total()?;
        let bin_u32 = u32::try_from(med_bin).unwrap_or(MAX_TLEN_HIST_BIN_U32);
        Some(
            bin_u32
                .saturating_mul(TLEN_BIN_WIDTH_BP)
                .saturating_add(TLEN_BIN_WIDTH_BP / 2),
        )
    }

    /// Estimated median absolute deviation (`MAD`) in base pairs (`16 * median(|bin - med_bin|)`),
    /// or `None` when empty.
    #[inline]
    #[must_use]
    pub fn mad_bp(&self) -> Option<u32> {
        let (med_bin, total) = self.median_bin_and_total()?;
        let mut dev_hist = [0u128; TLEN_HIST_BINS];
        for (idx, &count) in self.bins.iter().enumerate() {
            if count == 0 {
                continue;
            }
            let dev = idx.abs_diff(med_bin);
            if let Some(slot) = dev_hist.get_mut(dev) {
                *slot = slot.saturating_add(u128::from(count));
            }
        }
        let target = total.div_ceil(2);
        let mut cum = 0u128;
        for (dev_bins, &count) in dev_hist.iter().enumerate() {
            cum = cum.saturating_add(count);
            if cum >= target {
                let dev_u32 = u32::try_from(dev_bins).unwrap_or(MAX_TLEN_HIST_BIN_U32);
                return Some(dev_u32.saturating_mul(TLEN_BIN_WIDTH_BP));
            }
        }
        Some(MAX_TLEN_HIST_BIN_U32.saturating_mul(TLEN_BIN_WIDTH_BP))
    }

    /// Returns the normal concordant insert-size upper bound:
    /// - `max(median + 6 * mad, p99_9 + 2 * mad).clamp(500, 10_000)` when at least
    ///   [`MIN_TLEN_RIGHT_TAIL_OBS`] (`1,000`) proper-pair observations are present,
    ///   guarding right-skewed insert-size tails without reacting to `< 0.1%` chimeric outliers;
    /// - `(median + 6 * mad).clamp(500, 10_000)` when `32..1_000` observations are present;
    /// - [`DEFAULT_FALLBACK_MAX_NORMAL_TLEN`] (`1,000 bp`) when fewer than
    ///   [`MIN_TLEN_HIST_OBS`] (`32`) proper-pair observations are present.
    #[must_use]
    pub fn max_normal_tlen(&self) -> u32 {
        let Some((med_bin, total)) = self.median_bin_and_total() else {
            return DEFAULT_FALLBACK_MAX_NORMAL_TLEN;
        };
        if total < u128::from(MIN_TLEN_HIST_OBS) {
            return DEFAULT_FALLBACK_MAX_NORMAL_TLEN;
        }
        let med_u32 = u32::try_from(med_bin).unwrap_or(MAX_TLEN_HIST_BIN_U32);
        let med_bp = med_u32
            .saturating_mul(TLEN_BIN_WIDTH_BP)
            .saturating_add(TLEN_BIN_WIDTH_BP / 2);

        let mut dev_hist = [0u128; TLEN_HIST_BINS];
        for (idx, &count) in self.bins.iter().enumerate() {
            if count == 0 {
                continue;
            }
            let dev = idx.abs_diff(med_bin);
            if let Some(slot) = dev_hist.get_mut(dev) {
                *slot = slot.saturating_add(u128::from(count));
            }
        }
        let target = total.div_ceil(2);
        let mut cum = 0u128;
        let mut mad_bins = 0u32;
        for (dev_bins, &count) in dev_hist.iter().enumerate() {
            cum = cum.saturating_add(count);
            if cum >= target {
                mad_bins = u32::try_from(dev_bins).unwrap_or(MAX_TLEN_HIST_BIN_U32);
                break;
            }
        }
        let mad_bp = mad_bins.saturating_mul(TLEN_BIN_WIDTH_BP);
        let mut upper_bp = med_bp.saturating_add(mad_bp.saturating_mul(6));

        if total >= u128::from(MIN_TLEN_RIGHT_TAIL_OBS) {
            let p99_9_target = total.saturating_mul(999).div_ceil(1_000);
            let mut tail_cum = 0u128;
            let mut p99_9_bin = MAX_TLEN_HIST_BIN_U32;
            for (idx, &count) in self.bins.iter().enumerate() {
                tail_cum = tail_cum.saturating_add(u128::from(count));
                if tail_cum >= p99_9_target {
                    p99_9_bin = u32::try_from(idx).unwrap_or(MAX_TLEN_HIST_BIN_U32);
                    break;
                }
            }
            let p99_9_bp = p99_9_bin
                .saturating_mul(TLEN_BIN_WIDTH_BP)
                .saturating_add(TLEN_BIN_WIDTH_BP / 2);
            let tail_bound = p99_9_bp.saturating_add(mad_bp.saturating_mul(2));
            upper_bp = upper_bp.max(tail_bound);
        }

        upper_bp.clamp(MIN_MAX_NORMAL_TLEN_BP, MAX_MAX_NORMAL_TLEN_BP)
    }
}

/// Evidence modality of a [`SketchEdge`] recorded during Pass 1.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[repr(u8)]
pub enum EdgeKind {
    /// Discordant paired-end (`DP`) read observation.
    DiscordantPair = 0,
    /// `SA:Z:` chimeric split-read (`SR`) transition.
    SplitRead = 1,
}

/// Canonical Pass 1 breakpoint edge (`(tid1, pos1) <= (tid2, pos2)`), holding zero sequence bytes.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct SketchEdge {
    /// Canonical lower target contig ID (`tid1 <= tid2`).
    pub tid1: u32,
    /// Canonical 1-based Breakend 1 coordinate estimate.
    pub pos1: Pos1,
    /// Canonical upper target contig ID (`tid1 <= tid2`).
    pub tid2: u32,
    /// Canonical 1-based Breakend 2 coordinate estimate.
    pub pos2: Pos1,
    /// Clamped outer template span (`<= i32::MAX as u32`; `0` for inter-chromosomal edges).
    pub abs_tlen: u32,
    /// Canonical VCFv4.2/v4.3 orientation from `(tid1, pos1)` to `(tid2, pos2)`.
    pub orient: BndOrientation,
    /// Discordant-pair vs `SA:Z:` split-read modality.
    pub kind: EdgeKind,
    /// `true` for Tumor (or single-sample case), `false` for Matched Normal.
    pub is_tumor: bool,
    /// Compact 4-bit directional diversity mask (`bits 0..=1` for `bp1`, `bits 2..=3` for `bp2`).
    pub(crate) dir_bits: u8,
    /// Canonical 64-bit `QNAME` digest ([`qname_hash`]) for R1+R2+supplementary deduplication.
    pub qname_hash: u64,
    /// Observed mapping quality at Breakend 1 (`None` when only Breakend 2 was observed without `MQ`).
    pub mapq1: Option<u8>,
    /// Observed mapping quality at Breakend 2 (`None` when only Breakend 1 was observed without `MQ`).
    pub mapq2: Option<u8>,
}

/// Compact `SvMode::Full` unmapped-mate one-end-anchored (`OEA`, `0x1 | 0x8`, `!0x4`) anchor bucket
/// keyed by `(tid, bin_idx, is_rev)` with zero retained read sequences.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct OeaAnchorBucket {
    /// Anchor contig ID.
    pub tid: u32,
    /// 1-based start coordinate of the [`OEA_ANCHOR_BIN_BP`] (`64 bp`) genomic bin.
    pub bin_pos: Pos1,
    /// Anchor alignment strand (`false` = `+` upstream of insertion, `true` = `-` downstream of insertion).
    pub is_rev: bool,
    /// Number of Tumor (or single-sample) OEA anchors observed in this bucket.
    pub tumor_count: u32,
    /// Number of Matched Normal OEA anchors observed in this bucket.
    pub normal_count: u32,
    /// Number of Tumor OEA anchors carrying an inward-facing soft/hard clip (`>= 6 bp`).
    pub tumor_clipped_count: u32,
    /// Maximum anchor `MAPQ` observed across Tumor anchors in this bucket (`0` when `tumor_count == 0`).
    pub max_mapq: u8,
    /// Maximum anchor `MAPQ` observed across Matched Normal anchors in this bucket (`0` when `normal_count == 0`).
    pub normal_max_mapq: u8,
    /// Tightest inward breakpoint coordinate estimate across Tumor anchors (`max(end)` for `+`, `min(start)` for `-`).
    pub inner_pos_est: Pos1,
}

impl OeaAnchorBucket {
    /// Total OEA anchor observations (`tumor_count + normal_count`) in this bucket.
    #[inline]
    #[must_use]
    pub const fn count(&self) -> u32 {
        self.tumor_count.saturating_add(self.normal_count)
    }
}

#[derive(Clone, Copy)]
struct ParsedCigarGeom {
    lead_clip: u32,
    trail_clip: u32,
    q_aln: u32,
    r_aln: u32,
}

#[inline]
fn geom_from_cigar_ops(cigar: &[(u32, CigarKind)]) -> Option<ParsedCigarGeom> {
    let mut lead_clip = 0u32;
    let mut trail_clip = 0u32;
    let mut in_leading = true;
    let mut q_aln = 0u32;
    let mut r_aln = 0u32;
    for &(len, kind) in cigar {
        match kind {
            CigarKind::SoftClip | CigarKind::HardClip => {
                if in_leading {
                    lead_clip = lead_clip.saturating_add(len);
                } else {
                    trail_clip = trail_clip.saturating_add(len);
                }
            }
            CigarKind::Pad => {}
            CigarKind::Match | CigarKind::SequenceMatch | CigarKind::SequenceMismatch => {
                in_leading = false;
                trail_clip = 0;
                q_aln = q_aln.saturating_add(len);
                r_aln = r_aln.saturating_add(len);
            }
            CigarKind::Insertion => {
                in_leading = false;
                trail_clip = 0;
                q_aln = q_aln.saturating_add(len);
            }
            CigarKind::Deletion | CigarKind::Skip => {
                in_leading = false;
                trail_clip = 0;
                r_aln = r_aln.saturating_add(len);
            }
        }
    }
    if r_aln == 0 || q_aln == 0 {
        return None;
    }
    Some(ParsedCigarGeom {
        lead_clip,
        trail_clip,
        q_aln,
        r_aln,
    })
}

#[inline]
fn geom_from_cigar_str(cigar_str: &str) -> Option<ParsedCigarGeom> {
    if cigar_str.is_empty() || cigar_str == "*" {
        return None;
    }
    let bytes = cigar_str.as_bytes();
    let mut idx = 0usize;
    let mut lead_clip = 0u32;
    let mut trail_clip = 0u32;
    let mut in_leading = true;
    let mut q_aln = 0u32;
    let mut r_aln = 0u32;

    while idx < bytes.len() {
        let mut len = 0u32;
        let mut digits = 0usize;
        while let Some(&b) = bytes.get(idx) {
            if b.is_ascii_digit() {
                len = len.checked_mul(10)?.checked_add(u32::from(b - b'0'))?;
                idx += 1;
                digits += 1;
            } else {
                break;
            }
        }
        if digits == 0 {
            return None;
        }
        let &op = bytes.get(idx)?;
        idx += 1;
        match op {
            b'S' | b'H' => {
                if in_leading {
                    lead_clip = lead_clip.saturating_add(len);
                } else {
                    trail_clip = trail_clip.saturating_add(len);
                }
            }
            b'P' => {}
            b'M' | b'=' | b'X' => {
                in_leading = false;
                trail_clip = 0;
                q_aln = q_aln.saturating_add(len);
                r_aln = r_aln.saturating_add(len);
            }
            b'I' => {
                in_leading = false;
                trail_clip = 0;
                q_aln = q_aln.saturating_add(len);
            }
            b'D' | b'N' => {
                in_leading = false;
                trail_clip = 0;
                r_aln = r_aln.saturating_add(len);
            }
            _ => return None,
        }
    }
    if r_aln == 0 || q_aln == 0 {
        return None;
    }
    Some(ParsedCigarGeom {
        lead_clip,
        trail_clip,
        q_aln,
        r_aln,
    })
}

#[derive(Clone, Copy)]
struct QuerySaSeg {
    tid: u32,
    r_start: u32,
    r_end: u32,
    q_start: u32,
    q_end: u32,
    lead_clip: u32,
    trail_clip: u32,
    is_rev: bool,
    mapq: u8,
    is_self: bool,
}

impl QuerySaSeg {
    /// Reference junction `(pos1, clip_is_right, clip_len)` at the template-3' (`q_end`) boundary.
    #[inline]
    const fn exit_3prime_junction(self) -> (Pos1, bool, u32) {
        if self.is_rev {
            (Pos1(self.r_start), false, self.lead_clip)
        } else {
            (Pos1(self.r_end), true, self.trail_clip)
        }
    }

    /// Reference junction `(pos1, clip_is_right, clip_len)` at the template-5' (`q_start`) boundary.
    #[inline]
    const fn entry_5prime_junction(self) -> (Pos1, bool, u32) {
        if self.is_rev {
            (Pos1(self.r_end), true, self.trail_clip)
        } else {
            (Pos1(self.r_start), false, self.lead_clip)
        }
    }
}

/// Classifies whether a primary mapped intra-chromosomal read pair is structurally discordant.
///
/// - Same-strand (`++` or `--`) pairs are always discordant (`true`), preserving short inversions.
/// - Outward `RF` (`-+`) pairs require strict outward coordinates
///   (`(rec_is_rev && !mate_is_rev && aln_start < mate_start) || (!rec_is_rev && mate_is_rev && aln_start > mate_start)`),
///   `!is_proper`, `eff_span >= MIN_DISCORDANT_INTRA_TLEN_BP` (`500 bp`), and non-overlapping
///   mate start separation `coord_span >= read_aln_len` (`aln_end - aln_start + 1`).
/// - Inward `FR` (`+-`, i.e. `!same_strand && !is_rf`) pairs require
///   `eff_span > MAX_MAX_NORMAL_TLEN_BP` (`10,000 bp`) when `is_proper`, or
///   `eff_span >= max_normal_tlen_opt.unwrap_or(MIN_DISCORDANT_INTRA_TLEN_BP)` when `!is_proper`.
#[inline]
#[must_use]
pub(crate) fn is_discordant_intra_pair(
    is_proper: bool,
    rec_is_rev: bool,
    mate_is_rev: bool,
    aln_start: Pos1,
    aln_end: Pos1,
    mate_start: Pos1,
    abs_tlen: u32,
    max_normal_tlen_opt: Option<u32>,
) -> bool {
    if rec_is_rev == mate_is_rev {
        return true;
    }
    let coord_span = aln_start.0.abs_diff(mate_start.0);
    let eff_span = abs_tlen.max(coord_span);
    let is_rf = (rec_is_rev && !mate_is_rev && aln_start < mate_start)
        || (!rec_is_rev && mate_is_rev && aln_start > mate_start);
    if is_rf {
        let read_aln_len = aln_end.0.saturating_sub(aln_start.0).saturating_add(1);
        !is_proper && eff_span >= MIN_DISCORDANT_INTRA_TLEN_BP && coord_span >= read_aln_len
    } else if is_proper {
        eff_span > MAX_MAX_NORMAL_TLEN_BP
    } else {
        eff_span >= max_normal_tlen_opt.unwrap_or(MIN_DISCORDANT_INTRA_TLEN_BP)
    }
}

#[inline]
pub(crate) fn record_aln_end_u32(record: &SamRecord, aln_start: Pos1) -> u32 {
    match geom_from_cigar_ops(&record.cigar) {
        Some(g) => aln_start
            .0
            .saturating_add(g.r_aln.saturating_sub(1))
            .min(i32::MAX as u32),
        None => record
            .alignment_end
            .map_or(aln_start.0, |p| p.0.max(aln_start.0).min(i32::MAX as u32)),
    }
}

#[inline]
pub(crate) fn record_in_owned_span(
    record: &SamRecord,
    prev_covered_end: u32,
    owned_start: Pos1,
    owned_end: Pos1,
) -> bool {
    let Some(aln_start) = record.alignment_start else {
        return false;
    };
    if aln_start.0 == 0
        || u64::from(aln_start.0) > i32::MAX as u64
        || aln_start.0 <= prev_covered_end
        || aln_start > owned_end
    {
        return false;
    }
    if aln_start >= owned_start {
        return true;
    }
    record_aln_end_u32(record, aln_start) >= owned_start.0
}

/// Single-owner Pass 1 per-tile SV breakpoint sketch (`aln_start.0 > prev_covered_end`,
/// `aln_start <= owned_end`, and `aln_end >= owned_start.0`), holding zero raw nucleotide
/// or quality sequences.
#[derive(Clone, Debug)]
pub struct TileSvSketch {
    tile_tid: u32,
    prev_covered_end: u32,
    owned_start: Pos1,
    owned_end: Pos1,
    frozen_max_normal_tlen: Option<u32>,
    tlen_hist: TlenHistogram,
    edges: Vec<SketchEdge>,
    oea_anchors: BTreeMap<(u32, u32, bool), OeaAnchorBucket>,
    unplaced_qname_hashes: Vec<u64>,
    unplaced_qname_positions: Vec<u32>,
    unplaced_seen: BTreeSet<u64>,
    off_fasta_skipped_by_tid: BTreeMap<u32, u64>,
    has_paired_reads: bool,
    reject_dup: bool,
    edges_overflowed: bool,
    oea_overflowed: bool,
    max_edges: usize,
    max_oea_anchors: usize,
    max_read_len: usize,
    dropped_edges: u64,
    dropped_oea_anchors: u64,
    dropped_sa_segments: u64,
}

impl TileSvSketch {
    /// Creates an empty single-owner [`TileSvSketch`] for `[owned_start, owned_end]` on `tile_tid`
    /// (`prev_covered_end = 0`; chain [`Self::with_prev_covered_end`] when preceding target spans
    /// exist on `tile_tid`).
    #[inline]
    #[must_use]
    pub fn new(tile_tid: u32, owned_start: Pos1, owned_end: Pos1) -> Self {
        Self {
            tile_tid,
            prev_covered_end: 0,
            owned_start,
            owned_end,
            frozen_max_normal_tlen: None,
            tlen_hist: TlenHistogram::new(),
            edges: Vec::new(),
            oea_anchors: BTreeMap::new(),
            unplaced_qname_hashes: Vec::new(),
            unplaced_qname_positions: Vec::new(),
            unplaced_seen: BTreeSet::new(),
            off_fasta_skipped_by_tid: BTreeMap::new(),
            has_paired_reads: false,
            reject_dup: true,
            edges_overflowed: false,
            oea_overflowed: false,
            max_edges: MAX_TILE_EDGES,
            max_oea_anchors: MAX_TILE_OEA_ANCHORS,
            max_read_len: 0,
            dropped_edges: 0,
            dropped_oea_anchors: 0,
            dropped_sa_segments: 0,
        }
    }

    /// Configures whether PCR/optical duplicate reads (`FLAG & 0x400`) are rejected
    /// during Pass 1 graph sketching and `TlenHistogram` accumulation (default: `true`).
    #[inline]
    #[must_use]
    pub(crate) const fn with_reject_dup(mut self, reject_dup: bool) -> Self {
        self.reject_dup = reject_dup;
        self
    }

    /// Sets the pre-Pass-1 frozen `max_normal_tlen` upper bound so intra-chromosomal `+-` pairs
    /// shorter than the library's normal insert tail are rejected before entering the sketch.
    #[inline]
    #[must_use]
    pub(crate) const fn with_frozen_max_normal_tlen(mut self, max_tlen: Option<u32>) -> Self {
        self.frozen_max_normal_tlen = max_tlen;
        self
    }

    /// Scales per-tile edge and OEA anchor caps by `tile_scale` (`1..=64`, `B4/M9`).
    #[inline]
    #[must_use]
    pub(crate) fn with_tile_scale(mut self, tile_scale: usize) -> Self {
        let s = tile_scale.clamp(1, 64);
        self.max_edges = MAX_TILE_EDGES.saturating_mul(s);
        self.max_oea_anchors = MAX_TILE_OEA_ANCHORS.saturating_mul(s);
        self
    }

    /// Sets the 1-based end coordinate (`0` if none) of the immediately preceding covered target
    /// span on `tile_tid`, preventing upstream-overlapping reads already owned by an earlier span
    /// from being double-counted while capturing upstream-starting reads (`aln_start > prev_covered_end`)
    /// overlapping `[owned_start, owned_end]`.
    #[inline]
    #[must_use]
    pub const fn with_prev_covered_end(mut self, prev_covered_end: u32) -> Self {
        self.prev_covered_end = prev_covered_end;
        self
    }

    /// 1-based end coordinate (`0` when none) of the immediately preceding covered target span on `tile_tid`.
    #[inline]
    #[must_use]
    pub const fn prev_covered_end(&self) -> u32 {
        self.prev_covered_end
    }

    /// Target contig ID owned by this tile sketch.
    #[inline]
    #[must_use]
    pub const fn tile_tid(&self) -> u32 {
        self.tile_tid
    }

    /// 1-based inclusive owned start coordinate of this tile.
    #[inline]
    #[must_use]
    pub const fn owned_start(&self) -> Pos1 {
        self.owned_start
    }

    /// 1-based inclusive owned end coordinate of this tile.
    #[inline]
    #[must_use]
    pub const fn owned_end(&self) -> Pos1 {
        self.owned_end
    }

    /// Tile-local R1 proper-pair insert-size histogram.
    #[inline]
    #[must_use]
    pub const fn tlen_hist(&self) -> &TlenHistogram {
        &self.tlen_hist
    }

    /// Retained discordant-pair and split-read edges (`len <= MAX_TILE_EDGES`).
    #[inline]
    #[must_use]
    pub fn edges(&self) -> &[SketchEdge] {
        &self.edges
    }

    /// Retained `SvMode::Full` unmapped-mate anchor buckets (`len <= MAX_TILE_OEA_ANCHORS`).
    #[inline]
    #[must_use]
    pub const fn oea_anchors(&self) -> &BTreeMap<(u32, u32, bool), OeaAnchorBucket> {
        &self.oea_anchors
    }

    /// Deduplicated unplaced-mate `QNAME` hashes observed in this tile.
    #[inline]
    #[must_use]
    pub fn unplaced_qname_hashes(&self) -> &[u64] {
        &self.unplaced_qname_hashes
    }

    /// Returns `true` if [`MAX_TILE_EDGES`] was reached in this tile.
    #[inline]
    #[must_use]
    pub const fn edges_overflowed(&self) -> bool {
        self.edges_overflowed
    }

    /// Returns `true` if [`MAX_TILE_OEA_ANCHORS`] was reached in this tile.
    #[inline]
    #[must_use]
    pub const fn oea_overflowed(&self) -> bool {
        self.oea_overflowed
    }

    /// Returns `true` if either [`MAX_TILE_EDGES`] or [`MAX_TILE_OEA_ANCHORS`] was reached.
    #[inline]
    #[must_use]
    pub const fn overflowed(&self) -> bool {
        self.edges_overflowed || self.oea_overflowed
    }

    /// Number of edges dropped after hitting [`MAX_TILE_EDGES`].
    #[inline]
    #[must_use]
    pub const fn dropped_edges(&self) -> u64 {
        self.dropped_edges
    }

    /// Number of distinct [`OeaAnchorBucket`] keys dropped after hitting [`MAX_TILE_OEA_ANCHORS`].
    #[inline]
    #[must_use]
    pub const fn dropped_oea_anchors(&self) -> u64 {
        self.dropped_oea_anchors
    }

    /// Returns `true` if at least one owned primary paired-end (`0x1`) read was observed in this tile.
    #[inline]
    #[must_use]
    pub const fn has_paired_reads(&self) -> bool {
        self.has_paired_reads
    }

    /// Per-contig counts of Pass 1 edges/anchors skipped because a partner `tid` was absent from FASTA `.fai`.
    #[inline]
    #[must_use]
    pub(crate) const fn off_fasta_skipped_by_tid(&self) -> &BTreeMap<u32, u64> {
        &self.off_fasta_skipped_by_tid
    }

    /// Approximate memory footprint (struct + heap buffers + `BTreeMap`/`BTreeSet` nodes) in bytes.
    #[inline]
    #[must_use]
    pub fn approx_bytes(&self) -> usize {
        let edges_bytes = self
            .edges
            .capacity()
            .saturating_mul(std::mem::size_of::<SketchEdge>());
        let oea_entry_bytes = std::mem::size_of::<(u32, u32, bool)>()
            .saturating_add(std::mem::size_of::<OeaAnchorBucket>())
            .saturating_add(BTREE_NODE_OVERHEAD_BYTES);
        let oea_bytes = self.oea_anchors.len().saturating_mul(oea_entry_bytes);
        let unplaced_vec_bytes = self
            .unplaced_qname_hashes
            .capacity()
            .saturating_mul(std::mem::size_of::<u64>())
            .saturating_add(
                self.unplaced_qname_positions
                    .capacity()
                    .saturating_mul(std::mem::size_of::<u32>()),
            );
        let unplaced_set_bytes = self
            .unplaced_seen
            .len()
            .saturating_mul(std::mem::size_of::<u64>().saturating_add(BTREE_NODE_OVERHEAD_BYTES));
        let off_fasta_bytes = self.off_fasta_skipped_by_tid.len().saturating_mul(
            std::mem::size_of::<(u32, u64)>().saturating_add(BTREE_NODE_OVERHEAD_BYTES),
        );

        std::mem::size_of::<Self>()
            .saturating_add(edges_bytes)
            .saturating_add(oea_bytes)
            .saturating_add(unplaced_vec_bytes)
            .saturating_add(unplaced_set_bytes)
            .saturating_add(off_fasta_bytes)
    }

    #[inline]
    fn record_off_fasta_skip(
        &mut self,
        tid1: u32,
        tid2: u32,
        off_fasta_tids: &BTreeSet<u32>,
    ) -> bool {
        let m1 = off_fasta_tids.contains(&tid1);
        let m2 = off_fasta_tids.contains(&tid2);
        if !m1 && !m2 {
            return false;
        }
        if m1 {
            let e = self.off_fasta_skipped_by_tid.entry(tid1).or_insert(0);
            *e = e.saturating_add(1);
        }
        if m2 && tid2 != tid1 {
            let e = self.off_fasta_skipped_by_tid.entry(tid2).or_insert(0);
            *e = e.saturating_add(1);
        }
        true
    }

    #[inline]
    fn push_edge(&mut self, edge: SketchEdge) {
        if self.edges.len() >= self.max_edges {
            self.edges_overflowed = true;
            self.dropped_edges = self.dropped_edges.saturating_add(1);
            return;
        }
        self.edges.push(edge);
    }

    /// Streams a single [`SamRecord`] into this tile sketch if owned by
    /// `(prev_covered_end, [owned_start, owned_end])`
    /// (`aln_start.0 > prev_covered_end && aln_start <= owned_end && aln_end >= owned_start.0`)
    /// and `!sink_tripped`.
    ///
    /// - Updates [`TlenHistogram`] on Tumor/single-sample primary R1 proper pairs (`MAPQ >= 20`).
    /// - Captures primary discordant read pairs (inter-chromosomal, `>= 50 bp` `++`/`--`,
    ///   non-overlapping improper RF `-+` with span `>= 500 bp`, or improper/`> 10,000 bp`
    ///   intra-chromosomal `+-` span `>= 500 bp`).
    /// - Captures `SA:Z:` split-read transitions (`>= 5 bp` clips on both breakend arms;
    ///   inter-chromosomal or `>= 50 bp` intra-chromosomal span).
    /// - Under `record_full_oea` (`SvMode::Full`), records unmapped-mate (`0x1 | 0x8`, `!0x4`)
    ///   [`OeaAnchorBucket`] counts and unplaced-mate (`RNEXT == "*"` or `PNEXT == 0`) `QNAME` hashes.
    pub fn observe_record(
        &mut self,
        record: &SamRecord,
        is_tumor: bool,
        record_full_oea: bool,
        sink_tripped: bool,
        tid_lookup: impl Fn(&str) -> Option<u32>,
    ) {
        let empty = BTreeSet::new();
        self.observe_record_with_off_fasta(
            record,
            is_tumor,
            record_full_oea,
            sink_tripped,
            &empty,
            tid_lookup,
        );
    }

    /// Crate-internal counterpart to [`Self::observe_record`] that skips inserting edges/anchors
    /// referencing contigs in `off_fasta_tids` (preventing off-FASTA `_alt`/decoy partners from
    /// starving [`MAX_TILE_EDGES`] while preserving intermediate `SA:Z:` query-segment ordering
    /// and counting skipped off-FASTA partner references per `tid`).
    pub(crate) fn observe_record_with_off_fasta(
        &mut self,
        record: &SamRecord,
        is_tumor: bool,
        record_full_oea: bool,
        sink_tripped: bool,
        off_fasta_tids: &BTreeSet<u32>,
        tid_lookup: impl Fn(&str) -> Option<u32>,
    ) {
        if sink_tripped {
            return;
        }
        let Some(aln_start) = record.alignment_start else {
            return;
        };
        let reject_mask = if self.reject_dup {
            REJECT_NON_PRIMARY_OR_UNMAPPED_MASK | SAM_FLAG_DUP
        } else {
            REJECT_NON_PRIMARY_OR_UNMAPPED_MASK
        };
        if aln_start.0 == 0
            || u64::from(aln_start.0) > i32::MAX as u64
            || (record.flags & reject_mask) != 0
            || record.name.is_empty()
        {
            return;
        }
        let cigar_geom = geom_from_cigar_ops(&record.cigar);
        let aln_end_u32 = match cigar_geom {
            Some(g) => aln_start
                .0
                .saturating_add(g.r_aln.saturating_sub(1))
                .min(i32::MAX as u32),
            None => record
                .alignment_end
                .map_or(aln_start.0, |p| p.0.max(aln_start.0).min(i32::MAX as u32)),
        };
        if !(aln_start.0 > self.prev_covered_end
            && aln_start <= self.owned_end
            && aln_end_u32 >= self.owned_start.0)
        {
            return;
        }
        self.max_read_len = self.max_read_len.max(record.sequence.len());

        let rec_tid = match record.reference_name.as_deref() {
            Some(rname) => {
                let Some(tid) = tid_lookup(rname) else {
                    return;
                };
                if tid != self.tile_tid {
                    return;
                }
                tid
            }
            None => self.tile_tid,
        };

        // Only accumulate insert-size baseline from primary case/Tumor alignments (or single-sample,
        // where `is_tumor == true`) so matched-normal depth variations never shift single-vs-paired clustering.
        if is_tumor && self.frozen_max_normal_tlen.is_none() {
            let _ = self.tlen_hist.observe_record_owned_with_dup(
                record,
                self.prev_covered_end,
                self.owned_start,
                self.owned_end,
                self.reject_dup,
            );
        }

        let rec_is_rev = (record.flags & SAM_FLAG_REVERSE) != 0;
        let rec_mapq = sanitize_mapq(record.mapping_quality);

        let is_supplementary = (record.flags & SAM_FLAG_SUPPLEMENTARY) != 0;
        let is_paired = (record.flags & SAM_FLAG_PAIRED) != 0;
        let mate_unmapped = (record.flags & SAM_FLAG_MATE_UNMAPPED) != 0;
        if !is_supplementary && is_paired {
            self.has_paired_reads = true;
        }

        // Lazily compute `qname_hash` only when at least one SV/OEA feature fires.
        let mut cached_qname_hash: Option<u64> = None;
        let mut get_qh =
            || -> u64 { *cached_qname_hash.get_or_insert_with(|| qname_hash(&record.name)) };

        // 1. Primary paired read with unmapped mate (`0x1 | 0x8`, `!0x4`, `!0x800`) under `SvMode::Full`.
        if record_full_oea
            && !is_supplementary
            && is_paired
            && mate_unmapped
            && rec_mapq >= MIN_OEA_ANCHOR_MAPQ
            && !self.record_off_fasta_skip(rec_tid, rec_tid, off_fasta_tids)
        {
            let inner_u32 = if rec_is_rev { aln_start.0 } else { aln_end_u32 };
            let inner_pos = Pos1(inner_u32);
            let bin_idx = inner_u32.saturating_sub(1) / OEA_ANCHOR_BIN_BP;
            let bin_pos = Pos1(bin_idx.saturating_mul(OEA_ANCHOR_BIN_BP).saturating_add(1));
            let inward_clipped = cigar_geom.is_some_and(|g| {
                if rec_is_rev {
                    g.lead_clip >= MIN_OEA_ANCHOR_CLIP_BP
                } else {
                    g.trail_clip >= MIN_OEA_ANCHOR_CLIP_BP
                }
            });
            let key = (rec_tid, bin_idx, rec_is_rev);
            let mut oea_dropped_this_rec = false;
            if let Some(bucket) = self.oea_anchors.get_mut(&key) {
                if is_tumor {
                    let had_tumor = bucket.tumor_count > 0;
                    bucket.tumor_count = bucket.tumor_count.saturating_add(1);
                    if inward_clipped {
                        bucket.tumor_clipped_count = bucket.tumor_clipped_count.saturating_add(1);
                    }
                    bucket.max_mapq = bucket.max_mapq.max(rec_mapq);
                    bucket.inner_pos_est = if !had_tumor {
                        inner_pos
                    } else if rec_is_rev {
                        bucket.inner_pos_est.min(inner_pos)
                    } else {
                        bucket.inner_pos_est.max(inner_pos)
                    };
                } else {
                    bucket.normal_count = bucket.normal_count.saturating_add(1);
                    bucket.normal_max_mapq = bucket.normal_max_mapq.max(rec_mapq);
                }
            } else if self.oea_anchors.len() < self.max_oea_anchors {
                self.oea_anchors.insert(
                    key,
                    OeaAnchorBucket {
                        tid: rec_tid,
                        bin_pos,
                        is_rev: rec_is_rev,
                        tumor_count: u32::from(is_tumor),
                        normal_count: u32::from(!is_tumor),
                        tumor_clipped_count: u32::from(is_tumor && inward_clipped),
                        max_mapq: if is_tumor { rec_mapq } else { 0 },
                        normal_max_mapq: if is_tumor { 0 } else { rec_mapq },
                        inner_pos_est: inner_pos,
                    },
                );
            } else {
                self.oea_overflowed = true;
                self.dropped_oea_anchors = self.dropped_oea_anchors.saturating_add(1);
                oea_dropped_this_rec = true;
            }

            let mate_is_unplaced = record
                .mate_reference_name
                .as_deref()
                .is_none_or(|s| s.is_empty() || s == "*")
                || record.mate_alignment_start.is_none_or(|p| p.0 == 0);
            if mate_is_unplaced {
                let qh = get_qh();
                if !self.unplaced_seen.contains(&qh) {
                    if self.unplaced_seen.len() < self.max_oea_anchors {
                        if self.unplaced_seen.insert(qh) {
                            self.unplaced_qname_hashes.push(qh);
                            self.unplaced_qname_positions.push(inner_u32);
                        }
                    } else {
                        self.oea_overflowed = true;
                        if !oea_dropped_this_rec {
                            self.dropped_oea_anchors = self.dropped_oea_anchors.saturating_add(1);
                        }
                    }
                }
            }
        }

        // 2. Primary discordant paired-end (`DP`) edge (`0x1`, `!0x4`, `!0x8`, `!0x800`).
        if !is_supplementary && is_paired && !mate_unmapped {
            if let Some(mate_start) = record
                .mate_alignment_start
                .filter(|p| p.0 >= 1 && u64::from(p.0) <= i32::MAX as u64)
            {
                let mate_tid_opt = if mate_reference_is_equal(record) {
                    Some(rec_tid)
                } else {
                    record
                        .mate_reference_name
                        .as_deref()
                        .filter(|s| !s.is_empty() && *s != "*")
                        .and_then(&tid_lookup)
                };
                if let Some(mate_tid) = mate_tid_opt {
                    let mate_is_rev = (record.flags & SAM_FLAG_MATE_REVERSE) != 0;
                    let is_inter = rec_tid != mate_tid;
                    let is_proper = (record.flags & SAM_FLAG_PROPER_PAIR) != 0;
                    let abs_tlen = record.template_length.unsigned_abs();
                    let discordant_intra = !is_inter
                        && is_discordant_intra_pair(
                            is_proper,
                            rec_is_rev,
                            mate_is_rev,
                            aln_start,
                            Pos1(aln_end_u32),
                            mate_start,
                            abs_tlen,
                            self.frozen_max_normal_tlen,
                        );

                    if is_inter || discordant_intra {
                        let bp_self = if rec_is_rev {
                            aln_start
                        } else {
                            Pos1(aln_end_u32)
                        };
                        let bp_mate = if mate_is_rev {
                            mate_start
                        } else {
                            let mate_end = record
                                .mc
                                .as_deref()
                                .and_then(geom_from_cigar_str)
                                .map_or(mate_start.0, |g| {
                                    mate_start
                                        .0
                                        .saturating_add(g.r_aln.saturating_sub(1))
                                        .min(i32::MAX as u32)
                                });
                            Pos1(mate_end)
                        };
                        let reject_intra_dp = !is_inter
                            && (bp_self == bp_mate
                                || (rec_is_rev == mate_is_rev
                                    && bp_self.0.abs_diff(bp_mate.0) < MIN_INTRA_SA_SPAN_BP));
                        if !reject_intra_dp {
                            let edge_abs_tlen = if is_inter {
                                0
                            } else {
                                abs_tlen
                                    .max(aln_start.0.abs_diff(mate_start.0))
                                    .min(i32::MAX as u32)
                            };
                            let raw_orient =
                                BndOrientation::from_dp_strands(rec_is_rev, mate_is_rev);
                            let (tid1, pos1, tid2, pos2, orient) =
                                BndOrientation::canonical_pair_key(
                                    rec_tid, bp_self, mate_tid, bp_mate, raw_orient,
                                );
                            let swapped = tid1 != rec_tid
                                || (tid1 == tid2 && bp_self != pos1 && bp_mate == pos1);
                            let mate_mq = record.mq.filter(|&m| m != u8::MAX);
                            let (mapq1, mapq2) = if swapped {
                                (mate_mq, Some(rec_mapq))
                            } else {
                                (Some(rec_mapq), mate_mq)
                            };
                            let has_r1 = (record.flags & SAM_FLAG_READ1) != 0;
                            let has_r2 = (record.flags & SAM_FLAG_READ2) != 0;
                            let (self_dir, mate_dir) = if has_r1 || has_r2 {
                                (
                                    u8::from(has_r1) | (u8::from(has_r2) << 1),
                                    u8::from(has_r2) | (u8::from(has_r1) << 1),
                                )
                            } else {
                                (
                                    u8::from(!rec_is_rev) | (u8::from(rec_is_rev) << 1),
                                    u8::from(!mate_is_rev) | (u8::from(mate_is_rev) << 1),
                                )
                            };
                            let (dir1, dir2) = if swapped {
                                (mate_dir, self_dir)
                            } else {
                                (self_dir, mate_dir)
                            };
                            let dir_bits = (dir1 & 0x03) | ((dir2 & 0x03) << 2);
                            if !self.record_off_fasta_skip(tid1, tid2, off_fasta_tids) {
                                let qh = get_qh();
                                self.push_edge(SketchEdge {
                                    tid1,
                                    pos1,
                                    tid2,
                                    pos2,
                                    abs_tlen: edge_abs_tlen,
                                    orient,
                                    kind: EdgeKind::DiscordantPair,
                                    is_tumor,
                                    dir_bits,
                                    qname_hash: qh,
                                    mapq1,
                                    mapq2,
                                });
                            }
                        }
                    }
                }
            }
        }

        // 3. `SA:Z:` split-read (`SR`) chimeric transitions (primary or supplementary).
        let Some(sa_str) = record.sa.as_deref().filter(|s| !s.is_empty()) else {
            return;
        };
        let Some(self_geom) = cigar_geom else {
            return;
        };
        let self_q_start = if rec_is_rev {
            self_geom.trail_clip
        } else {
            self_geom.lead_clip
        };
        let self_q_end = self_q_start.saturating_add(self_geom.q_aln);
        let self_seg = QuerySaSeg {
            tid: rec_tid,
            r_start: aln_start.0,
            r_end: aln_end_u32,
            q_start: self_q_start,
            q_end: self_q_end,
            lead_clip: self_geom.lead_clip,
            trail_clip: self_geom.trail_clip,
            is_rev: rec_is_rev,
            mapq: rec_mapq,
            is_self: true,
        };

        let max_segs = crate::sv::max_sa_segments_for_read(record.sequence.len());
        let mut seg_buf = Vec::with_capacity(16);
        seg_buf.push(self_seg);

        for raw_entry in sa_str.split(';') {
            if raw_entry.is_empty() {
                continue;
            }
            if seg_buf.len() >= max_segs {
                self.dropped_sa_segments = self.dropped_sa_segments.saturating_add(1);
                break;
            }
            let mut fields = raw_entry.splitn(6, ',');
            let (Some(sa_chr), Some(pos_s), Some(strand_s), Some(cig_s), Some(mq_s), Some(_nm_s)) = (
                fields.next(),
                fields.next(),
                fields.next(),
                fields.next(),
                fields.next(),
                fields.next(),
            ) else {
                continue;
            };
            let sa_is_rev = match strand_s {
                "+" => false,
                "-" => true,
                _ => continue,
            };
            let Ok(sa_pos_u32) = pos_s.parse::<u32>() else {
                continue;
            };
            if sa_pos_u32 == 0 || u64::from(sa_pos_u32) > i32::MAX as u64 {
                continue;
            }
            let Some(sa_tid) = tid_lookup(sa_chr) else {
                continue;
            };
            let sa_mq = mq_s
                .parse::<u8>()
                .ok()
                .map_or(0, |m| if m == u8::MAX { 0 } else { m });
            let Some(sa_geom) = geom_from_cigar_str(cig_s) else {
                continue;
            };
            let sa_end_u32 = sa_pos_u32
                .saturating_add(sa_geom.r_aln.saturating_sub(1))
                .min(i32::MAX as u32);
            let sa_q_start = if sa_is_rev {
                sa_geom.trail_clip
            } else {
                sa_geom.lead_clip
            };
            let sa_q_end = sa_q_start.saturating_add(sa_geom.q_aln);
            seg_buf.push(QuerySaSeg {
                tid: sa_tid,
                r_start: sa_pos_u32,
                r_end: sa_end_u32,
                q_start: sa_q_start,
                q_end: sa_q_end,
                lead_clip: sa_geom.lead_clip,
                trail_clip: sa_geom.trail_clip,
                is_rev: sa_is_rev,
                mapq: sa_mq,
                is_self: false,
            });
        }

        if seg_buf.len() < 2 {
            return;
        }
        let active_segs = seg_buf.as_mut_slice();
        active_segs
            .sort_unstable_by_key(|s| (s.q_start, s.q_end, s.tid, s.r_start, s.r_end, !s.is_self));

        // Deduplicate any self-echoed SA segment identical to `self_seg`.
        let mut write_idx = 0usize;
        for read_idx in 1..active_segs.len() {
            let Some(&cur) = active_segs.get(read_idx) else {
                continue;
            };
            let same = active_segs.get(write_idx).is_some_and(|prev| {
                prev.tid == cur.tid
                    && prev.q_start == cur.q_start
                    && prev.q_end == cur.q_end
                    && prev.r_start == cur.r_start
                    && prev.r_end == cur.r_end
                    && prev.is_rev == cur.is_rev
            });
            if same {
                if let Some(prev) = active_segs.get_mut(write_idx) {
                    prev.is_self |= cur.is_self;
                    prev.mapq = prev.mapq.max(cur.mapq);
                }
            } else {
                write_idx += 1;
                if let Some(dst) = active_segs.get_mut(write_idx) {
                    *dst = cur;
                }
            }
        }
        let dedup_len = write_idx + 1;
        if dedup_len < 2 {
            return;
        }
        let Some(segments) = active_segs.get(..dedup_len) else {
            return;
        };

        // Suppress internal transduced-MEI 3-hop `chrA -> chrSrc(<= 2 kbp) -> chrA` `SA:Z:`
        // transitions returning within `±50 bp` of the same recipient insertion site (`SV_80/100`),
        // while preserving true multi-hop chromothripsis chains (`SV_140/141/187`).
        let mut suppressed_internal_hop = Vec::new();
        if segments.len() >= 3 {
            suppressed_internal_hop.resize(segments.len(), false);
            for mid_idx in 1..segments.len().saturating_sub(1) {
                let (Some(&s_left), Some(&s_mid), Some(&s_right)) = (
                    segments.get(mid_idx.saturating_sub(1)),
                    segments.get(mid_idx),
                    segments.get(mid_idx.saturating_add(1)),
                ) else {
                    continue;
                };
                if s_left.tid != s_right.tid || s_left.is_rev != s_right.is_rev {
                    continue;
                }
                let dq_in = i64::from(s_mid.q_start) - i64::from(s_left.q_end);
                let dq_out = i64::from(s_right.q_start) - i64::from(s_mid.q_end);
                if !(-MAX_SA_QUERY_OVERLAP_BP..=MAX_SA_QUERY_INSERT_GAP_BP).contains(&dq_in)
                    || !(-MAX_SA_QUERY_OVERLAP_BP..=MAX_SA_QUERY_INSERT_GAP_BP).contains(&dq_out)
                {
                    continue;
                }
                let mid_r_span = s_mid.r_end.saturating_sub(s_mid.r_start).saturating_add(1);
                let mid_q_span = s_mid.q_end.saturating_sub(s_mid.q_start);
                if mid_r_span > MAX_MEI_TRANSDUCTION_HOP_BP
                    || mid_q_span > MAX_MEI_TRANSDUCTION_HOP_BP
                {
                    continue;
                }
                let (bp_left, _, _) = s_left.exit_3prime_junction();
                let (bp_right, _, _) = s_right.entry_5prime_junction();
                if bp_left.0.abs_diff(bp_right.0) > MAX_MEI_TSD_RETURN_SPAN_BP {
                    continue;
                }
                if s_mid.tid == s_left.tid
                    && s_mid.r_start.abs_diff(bp_left.0) <= MAX_MEI_TRANSDUCTION_HOP_BP
                {
                    continue;
                }
                if let Some(slot) = suppressed_internal_hop.get_mut(mid_idx) {
                    *slot = true;
                }
            }
        }

        for (pair_idx, pair) in segments.windows(2).enumerate() {
            if suppressed_internal_hop
                .get(pair_idx)
                .copied()
                .unwrap_or(false)
                || suppressed_internal_hop
                    .get(pair_idx.saturating_add(1))
                    .copied()
                    .unwrap_or(false)
            {
                continue;
            }
            let (Some(&prev), Some(&next)) = (pair.first(), pair.get(1)) else {
                continue;
            };
            if !prev.is_self && !next.is_self {
                continue;
            }
            let dq = i64::from(next.q_start) - i64::from(prev.q_end);
            if !(-MAX_SA_QUERY_OVERLAP_BP..=MAX_SA_QUERY_INSERT_GAP_BP).contains(&dq) {
                continue;
            }
            let (bp_prev, clip_prev_is_right, clip_prev_len) = prev.exit_3prime_junction();
            let (bp_next, clip_next_is_right, clip_next_len) = next.entry_5prime_junction();
            if clip_prev_len < MIN_SA_CLIP_BP || clip_next_len < MIN_SA_CLIP_BP {
                continue;
            }
            if prev.tid == next.tid && bp_prev.0.abs_diff(bp_next.0) < MIN_INTRA_SA_SPAN_BP {
                continue;
            }
            let same_strand = prev.is_rev == next.is_rev;
            let Some(raw_orient) =
                BndOrientation::from_sa_clips(clip_prev_is_right, clip_next_is_right, same_strand)
            else {
                continue;
            };
            let (tid1, pos1, tid2, pos2, orient) = BndOrientation::canonical_pair_key(
                prev.tid, bp_prev, next.tid, bp_next, raw_orient,
            );
            let swapped = tid1 != prev.tid || (tid1 == tid2 && bp_prev != pos1 && bp_next == pos1);
            let (mapq1, mapq2) = if swapped {
                (Some(next.mapq), Some(prev.mapq))
            } else {
                (Some(prev.mapq), Some(next.mapq))
            };
            let prev_dir = if prev.is_rev { 0b10 } else { 0b01 };
            let next_dir = if next.is_rev { 0b10 } else { 0b01 };
            let (dir1, dir2) = if swapped {
                (next_dir, prev_dir)
            } else {
                (prev_dir, next_dir)
            };
            let dir_bits = (dir1 & 0x03) | ((dir2 & 0x03) << 2);
            let sr_abs_tlen = if prev.tid == next.tid {
                bp_prev.0.abs_diff(bp_next.0).min(i32::MAX as u32)
            } else {
                0
            };
            if self.record_off_fasta_skip(tid1, tid2, off_fasta_tids) {
                continue;
            }
            let qh = get_qh();
            self.push_edge(SketchEdge {
                tid1,
                pos1,
                tid2,
                pos2,
                abs_tlen: sr_abs_tlen,
                orient,
                kind: EdgeKind::SplitRead,
                is_tumor,
                dir_bits,
                qname_hash: qh,
                mapq1,
                mapq2,
            });
        }
    }

    /// Retroactively prunes pre-trip edges and `SvMode::Full` [`OeaAnchorBucket`]s whose
    /// coordinates on `self.tile_tid` fall in a bin that subsequently tripped the collapsed-repeat
    /// sink guard (`Issue #229`).
    pub fn prune_sunk_bins(&mut self, is_sunk: impl Fn(Pos1) -> bool) {
        let tid = self.tile_tid;
        self.edges.retain(|e| {
            !((e.tid1 == tid && is_sunk(e.pos1)) || (e.tid2 == tid && is_sunk(e.pos2)))
        });
        self.oea_anchors
            .retain(|_, b| !(b.tid == tid && (is_sunk(b.bin_pos) || is_sunk(b.inner_pos_est))));
        if self.unplaced_qname_positions.len() == self.unplaced_qname_hashes.len() {
            let mut keep_hashes = Vec::with_capacity(self.unplaced_qname_hashes.len());
            let mut keep_positions = Vec::with_capacity(self.unplaced_qname_positions.len());
            for (&qh, &pos) in self
                .unplaced_qname_hashes
                .iter()
                .zip(self.unplaced_qname_positions.iter())
            {
                if is_sunk(Pos1(pos)) {
                    self.unplaced_seen.remove(&qh);
                } else {
                    keep_hashes.push(qh);
                    keep_positions.push(pos);
                }
            }
            if keep_hashes.len() != self.unplaced_qname_hashes.len() {
                self.unplaced_qname_hashes = keep_hashes;
                self.unplaced_qname_positions = keep_positions;
            }
        }
    }
}

/// Admitted Pass 2 canonical breakend cluster candidate emitted by [`GlobalSvGraph::finalize_clusters`].
#[derive(Clone, Debug, PartialEq)]
pub struct BndClusterCandidate {
    /// Canonical lower contig ID (`tid1 <= tid2`).
    pub tid1: u32,
    /// Estimated 1-based Breakend 1 coordinate (`(tid1, bp1_est) <= (tid2, bp2_est)`).
    pub bp1_est: Pos1,
    /// Canonical upper contig ID (`tid1 <= tid2`).
    pub tid2: u32,
    /// Estimated 1-based Breakend 2 coordinate.
    pub bp2_est: Pos1,
    /// Canonical VCFv4.2/v4.3 orientation from `(tid1, bp1_est)` to `(tid2, bp2_est)`.
    pub orient: BndOrientation,
    /// Deduplicated Tumor (or single-sample) split-read (`SR`) fragment count.
    pub tumor_sr: u32,
    /// Deduplicated Tumor (or single-sample) discordant-pair-only (`DP`) fragment count.
    pub tumor_dp: u32,
    /// Deduplicated Matched Normal split-read (`SR`) fragment count.
    pub normal_sr: u32,
    /// Deduplicated Matched Normal discordant-pair-only (`DP`) fragment count.
    pub normal_dp: u32,
    /// Mean Tumor fragment mapping quality at Breakend 1 (`>= 10.0`).
    pub mean_mapq1: f64,
    /// Mean Tumor fragment mapping quality at Breakend 2 (`>= 10.0`).
    pub mean_mapq2: f64,
    /// `true` when `(tid1, bp1_est)` falls inside the caller's target BED intervals (or when unrestricted).
    pub bp1_in_bed: bool,
    /// `true` when `(tid2, bp2_est)` falls inside the caller's target BED intervals (or when unrestricted).
    pub bp2_in_bed: bool,
}

impl BndClusterCandidate {
    /// Total deduplicated Tumor supporting fragments (`tumor_sr + tumor_dp`).
    #[inline]
    #[must_use]
    pub const fn tumor_total_support(&self) -> u32 {
        self.tumor_sr.saturating_add(self.tumor_dp)
    }

    /// Total deduplicated Matched Normal supporting fragments (`normal_sr + normal_dp`).
    #[inline]
    #[must_use]
    pub const fn normal_total_support(&self) -> u32 {
        self.normal_sr.saturating_add(self.normal_dp)
    }

    /// Returns `true` when exactly one of the two breakends lies outside the target BED (`INFO/OFFTARGET_MATE`).
    #[inline]
    #[must_use]
    pub const fn is_offtarget_mate(&self) -> bool {
        self.bp1_in_bed != self.bp2_in_bed
    }

    /// Reciprocal orientation at Breakend 2 (`self.orient.reciprocal()`).
    #[inline]
    #[must_use]
    pub const fn reciprocal_orient(&self) -> BndOrientation {
        self.orient.reciprocal()
    }
}

/// Candidate `SvMode::Full` one-end-anchored novel `<INS>` locus assembled from [`OeaAnchorBucket`]s.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct OeaInsLocus {
    /// Target contig ID.
    pub tid: u32,
    /// Estimated 1-based insertion breakpoint coordinate.
    pub pos_est: Pos1,
    /// 1-based inclusive window start spanning participating OEA anchor bins.
    pub window_start: Pos1,
    /// 1-based inclusive window end spanning participating OEA anchor bins.
    pub window_end: Pos1,
    /// Total upstream `+`-strand Tumor OEA anchors supporting this locus.
    pub tumor_fwd_count: u32,
    /// Total downstream `-`-strand Tumor OEA anchors supporting this locus.
    pub tumor_rev_count: u32,
    /// Total upstream `+`-strand Matched Normal OEA anchors at this locus.
    pub normal_fwd_count: u32,
    /// Total downstream `-`-strand Matched Normal OEA anchors at this locus.
    pub normal_rev_count: u32,
    /// Number of inward-clipped Tumor OEA anchors at this locus.
    pub tumor_clipped_count: u32,
    /// Maximum anchor `MAPQ` observed across supporting anchors.
    pub max_mapq: u8,
    /// `true` when supported bilaterally by both `+` upstream and `-` downstream Tumor OEA anchors.
    pub is_bilateral: bool,
}

impl OeaInsLocus {
    /// Total Tumor OEA anchors (`tumor_fwd_count + tumor_rev_count`) supporting this locus.
    #[inline]
    #[must_use]
    pub const fn tumor_total_count(&self) -> u32 {
        self.tumor_fwd_count.saturating_add(self.tumor_rev_count)
    }

    /// Total Matched Normal OEA anchors (`normal_fwd_count + normal_rev_count`) at this locus.
    #[inline]
    #[must_use]
    pub const fn normal_total_count(&self) -> u32 {
        self.normal_fwd_count.saturating_add(self.normal_rev_count)
    }
}

/// Normalize 1-based closed `(start, end)` BED intervals for a contig into sorted disjoint ranges.
#[must_use]
pub fn normalize_bed_intervals(intervals: &[(u32, u32)]) -> Vec<(u32, u32)> {
    let mut cleaned: Vec<(u32, u32)> = intervals
        .iter()
        .copied()
        .filter_map(|(lo, hi)| (hi >= 1 && lo <= hi).then_some((lo.max(1), hi)))
        .collect();
    cleaned.sort_unstable();
    let mut merged: Vec<(u32, u32)> = Vec::with_capacity(cleaned.len());
    for (lo, hi) in cleaned {
        if let Some(last) = merged.last_mut() {
            if lo <= last.1.saturating_add(1) {
                last.1 = last.1.max(hi);
                continue;
            }
        }
        merged.push((lo, hi));
    }
    merged
}

/// Binary-searches pre-normalized sorted disjoint 1-based closed intervals (`merged`, produced by
/// [`normalize_bed_intervals`]) for point membership of `pos` in $O(\log K)$ time.
#[inline]
#[must_use]
pub(crate) fn sorted_disjoint_contains(merged: &[(u32, u32)], pos: Pos1) -> bool {
    sorted_disjoint_overlaps(merged, pos, pos)
}

/// Binary-searches pre-normalized sorted disjoint 1-based closed intervals (`merged`, produced by
/// [`normalize_bed_intervals`]) for any overlap with `[lo, hi]` in $O(\log K)$ time.
#[inline]
#[must_use]
pub(crate) fn sorted_disjoint_overlaps(merged: &[(u32, u32)], lo: Pos1, hi: Pos1) -> bool {
    if lo.0 == 0 || hi.0 == 0 || lo.0 > hi.0 || merged.is_empty() {
        return false;
    }
    let idx = merged.partition_point(|&(start, _)| start <= hi.0);
    let Some(cand_idx) = idx.checked_sub(1) else {
        return false;
    };
    merged
        .get(cand_idx)
        .is_some_and(|&(start, end)| start <= hi.0 && lo.0 <= end)
}

/// Checks whether 1-based coordinate `pos` on `tid` lies inside any 1-based closed `(start, end)`
/// interval in `bed_intervals`.
///
/// Safely handles both pre-merged sorted interval lists ($O(\log K)$ binary search) and
/// unmerged/unsorted interval lists ($O(K)$ fallback).
#[must_use]
pub fn pos_in_bed_intervals(
    bed_intervals: &BTreeMap<u32, Vec<(u32, u32)>>,
    tid: u32,
    pos: Pos1,
) -> bool {
    if pos.0 == 0 {
        return false;
    }
    let Some(intervals) = bed_intervals.get(&tid) else {
        return false;
    };
    let is_sorted_disjoint = intervals.windows(2).all(|w| {
        matches!(w, [(lo1, hi1), (lo2, hi2)] if *lo1 >= 1 && lo1 <= hi1 && *lo2 >= 1 && lo2 <= hi2 && hi1 < lo2)
    }) && intervals
        .first()
        .is_none_or(|&(lo, hi)| lo >= 1 && lo <= hi);

    if is_sorted_disjoint {
        sorted_disjoint_contains(intervals, pos)
    } else {
        intervals
            .iter()
            .any(|&(lo, hi)| hi >= 1 && lo <= hi && lo.max(1) <= pos.0 && pos.0 <= hi)
    }
}

type PartitionKey = (u32, u32, BndOrientation);

#[derive(Clone, Copy, Debug)]
struct PartitionEdge {
    qname_hash: u64,
    pos1: u32,
    pos2: u32,
    abs_tlen: u32,
    packed_flags: u8,
    mq1: u8,
    mq2: u8,
}

const _: () = assert!(std::mem::size_of::<PartitionEdge>() == 24);

impl PartitionEdge {
    const FLAG_IS_TUMOR: u8 = 1 << 0;
    const FLAG_IS_SR: u8 = 1 << 1;
    const DIR_SHIFT: u8 = 2;
    const DIR_MASK: u8 = 0x0F;

    #[inline]
    const fn from_sketch(edge: SketchEdge) -> Self {
        let mut packed_flags = (edge.dir_bits & Self::DIR_MASK) << Self::DIR_SHIFT;
        if edge.is_tumor {
            packed_flags |= Self::FLAG_IS_TUMOR;
        }
        if matches!(edge.kind, EdgeKind::SplitRead) {
            packed_flags |= Self::FLAG_IS_SR;
        }
        Self {
            qname_hash: edge.qname_hash,
            pos1: edge.pos1.0,
            pos2: edge.pos2.0,
            abs_tlen: edge.abs_tlen,
            packed_flags,
            mq1: encode_opt_mapq(edge.mapq1),
            mq2: encode_opt_mapq(edge.mapq2),
        }
    }

    #[inline]
    const fn is_tumor(self) -> bool {
        (self.packed_flags & Self::FLAG_IS_TUMOR) != 0
    }

    #[inline]
    const fn is_sr(self) -> bool {
        (self.packed_flags & Self::FLAG_IS_SR) != 0
    }

    #[inline]
    const fn dir_bits(self) -> u8 {
        (self.packed_flags >> Self::DIR_SHIFT) & Self::DIR_MASK
    }
}

#[derive(Clone, Copy, Default)]
struct FragmentAcc {
    has_sr: bool,
    has_dp: bool,
    dir_bits: u8,
    mq1: Option<u8>,
    mq2: Option<u8>,
    sr_pos1: Option<u32>,
    sr_pos2: Option<u32>,
    dp_pos1: Option<u32>,
    dp_pos2: Option<u32>,
}

impl FragmentAcc {
    #[inline]
    fn observe(&mut self, edge: PartitionEdge, bp1_clip_is_right: bool, bp2_clip_is_right: bool) {
        self.dir_bits |= edge.dir_bits();
        if let Some(m1) = decode_opt_mapq(edge.mq1) {
            self.mq1 = Some(self.mq1.map_or(m1, |cur| cur.max(m1)));
        }
        if let Some(m2) = decode_opt_mapq(edge.mq2) {
            self.mq2 = Some(self.mq2.map_or(m2, |cur| cur.max(m2)));
        }
        if edge.is_sr() {
            self.has_sr = true;
            self.sr_pos1 = Some(match self.sr_pos1 {
                Some(cur) if bp1_clip_is_right => cur.max(edge.pos1),
                Some(cur) => cur.min(edge.pos1),
                None => edge.pos1,
            });
            self.sr_pos2 = Some(match self.sr_pos2 {
                Some(cur) if bp2_clip_is_right => cur.max(edge.pos2),
                Some(cur) => cur.min(edge.pos2),
                None => edge.pos2,
            });
        } else {
            self.has_dp = true;
            self.dp_pos1 = Some(match self.dp_pos1 {
                Some(cur) if bp1_clip_is_right => cur.max(edge.pos1),
                Some(cur) => cur.min(edge.pos1),
                None => edge.pos1,
            });
            self.dp_pos2 = Some(match self.dp_pos2 {
                Some(cur) if bp2_clip_is_right => cur.max(edge.pos2),
                Some(cur) => cur.min(edge.pos2),
                None => edge.pos2,
            });
        }
    }
}

struct ActiveCluster {
    seed_pos1: u32,
    seed_pos2: u32,
    min_pos1: u32,
    max_pos1: u32,
    min_pos2: u32,
    max_pos2: u32,
    inline_first: Option<(bool, u64, FragmentAcc)>,
    tumor_frags: BTreeMap<u64, FragmentAcc>,
    normal_frags: BTreeMap<u64, FragmentAcc>,
}

impl ActiveCluster {
    #[inline]
    fn new(edge: PartitionEdge, orient: BndOrientation) -> Self {
        let mut acc = FragmentAcc::default();
        acc.observe(edge, orient.bp1_clip_is_right(), orient.bp2_clip_is_right());
        Self {
            seed_pos1: edge.pos1,
            seed_pos2: edge.pos2,
            min_pos1: edge.pos1,
            max_pos1: edge.pos1,
            min_pos2: edge.pos2,
            max_pos2: edge.pos2,
            inline_first: Some((edge.is_tumor(), edge.qname_hash, acc)),
            tumor_frags: BTreeMap::new(),
            normal_frags: BTreeMap::new(),
        }
    }

    #[inline]
    fn can_accept(&self, edge: PartitionEdge, radius: u32) -> Option<u64> {
        let d1 = edge.pos1.abs_diff(self.seed_pos1);
        let d2 = edge.pos2.abs_diff(self.seed_pos2);
        if d1 > radius || d2 > radius {
            return None;
        }
        let max_diam = radius.saturating_mul(2);
        let new_min1 = self.min_pos1.min(edge.pos1);
        let new_max1 = self.max_pos1.max(edge.pos1);
        let new_min2 = self.min_pos2.min(edge.pos2);
        let new_max2 = self.max_pos2.max(edge.pos2);
        if new_max1.saturating_sub(new_min1) > max_diam
            || new_max2.saturating_sub(new_min2) > max_diam
        {
            return None;
        }
        Some(u64::from(d1).saturating_add(u64::from(d2)))
    }

    #[inline]
    fn insert(&mut self, edge: PartitionEdge, orient: BndOrientation) {
        self.min_pos1 = self.min_pos1.min(edge.pos1);
        self.max_pos1 = self.max_pos1.max(edge.pos1);
        self.min_pos2 = self.min_pos2.min(edge.pos2);
        self.max_pos2 = self.max_pos2.max(edge.pos2);
        let c1_right = orient.bp1_clip_is_right();
        let c2_right = orient.bp2_clip_is_right();
        if let Some((first_tumor, first_qh, first_acc)) = &mut self.inline_first {
            if *first_tumor == edge.is_tumor() && *first_qh == edge.qname_hash {
                first_acc.observe(edge, c1_right, c2_right);
                return;
            }
        }
        if let Some((first_tumor, first_qh, first_acc)) = self.inline_first.take() {
            if first_tumor {
                self.tumor_frags.insert(first_qh, first_acc);
            } else {
                self.normal_frags.insert(first_qh, first_acc);
            }
        }
        let map = if edge.is_tumor() {
            &mut self.tumor_frags
        } else {
            &mut self.normal_frags
        };
        map.entry(edge.qname_hash)
            .or_default()
            .observe(edge, c1_right, c2_right);
    }

    #[inline]
    fn tumor_frag_count(&self) -> usize {
        if let Some((is_tumor, _, _)) = self.inline_first {
            usize::from(is_tumor)
        } else {
            self.tumor_frags.len()
        }
    }
}

#[inline]
fn estimate_sr_mode_coordinate(positions: &BTreeMap<u32, u32>, clip_is_right: bool) -> Option<u32> {
    let mut best: Option<(u32, u32)> = None;
    for (&pos, &cnt) in positions {
        let replace = match best {
            None => true,
            Some((_, best_cnt)) if cnt > best_cnt => true,
            Some((best_pos, best_cnt)) if cnt == best_cnt => {
                if clip_is_right {
                    pos > best_pos
                } else {
                    pos < best_pos
                }
            }
            _ => false,
        };
        if replace {
            best = Some((pos, cnt));
        }
    }
    best.map(|(p, _)| p)
}

/// Bounded global two-pass structural variant breakpoint graph (`128 MiB ..= 512 MiB`).
///
/// Accumulates single-owner [`TileSvSketch`] summaries in deterministic tile order, enforces a
/// hard `max_bytes` memory ceiling (`<= HARD_MAX_GLOBAL_GRAPH_BYTES`, `512 MiB`) using exact
/// capacity reservations and lossless contig-boundary singleton compaction, clusters canonical
/// `(tid1, tid2, orient)` edges within `cluster_radius = max_normal_tlen.clamp(500, 1_500)` with
/// `qname_hash` R1+R2+supplementary deduplication, and emits up to [`MAX_PASS2_CLUSTERS`]
/// (`8,192` single-contig) / [`MAX_PASS2_CLUSTERS_WGS`] (`32,768` multi-contig fair-share) Pass 2
/// candidates.
/// Compact finalized Pass 1 breakend cluster retained after eager contig finalization.
#[derive(Clone, Debug)]
struct FinalizedBndCluster {
    cand: BndClusterCandidate,
    bilateral_mq_ok: bool,
    asym_anchor_eligible: bool,
}

fn cmp_bnd_candidate(a: &BndClusterCandidate, b: &BndClusterCandidate) -> std::cmp::Ordering {
    let a_in_bed = a.bp1_in_bed || a.bp2_in_bed;
    let b_in_bed = b.bp1_in_bed || b.bp2_in_bed;
    let a_somatic_clean = a.normal_sr == 0 && a.normal_dp == 0;
    let b_somatic_clean = b.normal_sr == 0 && b.normal_dp == 0;
    let a_min_mq = (a.mean_mapq1.min(a.mean_mapq2) * 100.0).round() as u32;
    let b_min_mq = (b.mean_mapq1.min(b.mean_mapq2) * 100.0).round() as u32;

    b_in_bed
        .cmp(&a_in_bed)
        .then_with(|| b_somatic_clean.cmp(&a_somatic_clean))
        .then_with(|| b.tumor_sr.cmp(&a.tumor_sr))
        .then_with(|| b.tumor_total_support().cmp(&a.tumor_total_support()))
        .then_with(|| b_min_mq.cmp(&a_min_mq))
        .then_with(|| {
            (a.tid1, a.bp1_est, a.tid2, a.bp2_est, a.orient.orient_bits()).cmp(&(
                b.tid1,
                b.bp1_est,
                b.tid2,
                b.bp2_est,
                b.orient.orient_bits(),
            ))
        })
}

fn cmp_oea_locus(a: &OeaInsLocus, b: &OeaInsLocus) -> std::cmp::Ordering {
    b.is_bilateral
        .cmp(&a.is_bilateral)
        .then_with(|| b.tumor_clipped_count.cmp(&a.tumor_clipped_count))
        .then_with(|| b.tumor_total_count().cmp(&a.tumor_total_count()))
        .then_with(|| b.max_mapq.cmp(&a.max_mapq))
        .then_with(|| (a.tid, a.pos_est).cmp(&(b.tid, b.pos_est)))
}

fn record_tid_example_locus(
    map: &mut BTreeMap<u32, BTreeSet<(Pos1, Pos1)>>,
    tid: u32,
    lo: Pos1,
    hi: Pos1,
) {
    let set = map.entry(tid).or_default();
    let item = (lo.min(hi), lo.max(hi));
    if set.len() < crate::counters::MAX_SV_CAP_EXAMPLE_LOCI {
        set.insert(item);
    } else if set.last().is_some_and(|max_cur| item < *max_cur) {
        set.pop_last();
        set.insert(item);
    }
}

fn finalize_partition_edges_to_clusters(
    tid1: u32,
    tid2: u32,
    part_orient: BndOrientation,
    raw_edges: &[PartitionEdge],
    max_normal_tlen: u32,
    radius: u32,
    normalized_bed: &BTreeMap<u32, Vec<(u32, u32)>>,
    unrestricted_bed: bool,
) -> Vec<FinalizedBndCluster> {
    if raw_edges.is_empty() {
        return Vec::new();
    }
    let is_intra_plus_minus = tid1 == tid2 && part_orient == BndOrientation::PlusMinus;
    // Filter intra-chromosomal `PlusMinus` (`+-`) discordant-pair edges whose outer
    // `abs_tlen` is shorter than the library's finalized `max_normal_tlen` while keeping
    // all `SplitRead` (`SA:Z:`) edges, then seed split-read edges before discordant-pair
    // edges in deterministic order.
    let mut sorted: Vec<PartitionEdge> = raw_edges
        .iter()
        .copied()
        .filter(|e| !(is_intra_plus_minus && !e.is_sr() && e.abs_tlen < max_normal_tlen))
        .collect();
    if sorted.is_empty() {
        return Vec::new();
    }
    sorted.sort_unstable_by_key(|e| (!e.is_sr(), !e.is_tumor(), e.pos1, e.pos2, e.qname_hash));

    let radius_nz = radius.max(1);
    let mut clusters: Vec<ActiveCluster> = Vec::new();
    let mut buckets_by_pos1: FxHashMap<u32, Vec<usize>> = FxHashMap::default();
    for &edge in &sorted {
        let b = edge.pos1 / radius_nz;
        let mut best_idx: Option<(usize, u64)> = None;
        for probe_b in b.saturating_sub(1)..=b.saturating_add(1) {
            let Some(c_indices) = buckets_by_pos1.get(&probe_b) else {
                continue;
            };
            for &c_idx in c_indices {
                let Some(cl) = clusters.get(c_idx) else {
                    continue;
                };
                if let Some(dist) = cl.can_accept(edge, radius) {
                    let better = match best_idx {
                        None => true,
                        Some((best_c_idx, best_dist)) => (dist, c_idx) < (best_dist, best_c_idx),
                    };
                    if better {
                        best_idx = Some((c_idx, dist));
                    }
                }
            }
        }
        if let Some((c_idx, _)) = best_idx {
            if let Some(cl) = clusters.get_mut(c_idx) {
                cl.insert(edge, part_orient);
            }
        } else {
            let new_idx = clusters.len();
            let seed_bucket = edge.pos1 / radius_nz;
            clusters.push(ActiveCluster::new(edge, part_orient));
            buckets_by_pos1
                .entry(seed_bucket)
                .or_default()
                .push(new_idx);
        }
    }

    let mut out: Vec<FinalizedBndCluster> = Vec::new();
    for cl in clusters {
        if cl.tumor_frag_count() < 2 {
            continue;
        }
        let mut tumor_sr = 0u32;
        let mut tumor_dp = 0u32;
        let mut tumor_dir_bits = 0u8;
        let mut mq1_sum = 0u64;
        let mut mq1_cnt = 0u32;
        let mut mq1_ge30 = 0u32;
        let mut mq2_sum = 0u64;
        let mut mq2_cnt = 0u32;
        let mut mq2_ge30 = 0u32;
        let mut sr_pos1_hist: BTreeMap<u32, u32> = BTreeMap::new();
        let mut sr_pos2_hist: BTreeMap<u32, u32> = BTreeMap::new();
        let mut dp_pos1_ext: Option<u32> = None;
        let mut dp_pos2_ext: Option<u32> = None;
        let mut dp_pos1_distinct = 0u32;
        let mut dp_pos1_first: Option<u32> = None;
        let mut dp_pos2_distinct = 0u32;
        let mut dp_pos2_first: Option<u32> = None;
        let c1_right = part_orient.bp1_clip_is_right();
        let c2_right = part_orient.bp2_clip_is_right();

        for frag in cl.tumor_frags.values() {
            tumor_dir_bits |= frag.dir_bits;
            if frag.has_sr {
                tumor_sr = tumor_sr.saturating_add(1);
                if let Some(p1) = frag.sr_pos1 {
                    let e = sr_pos1_hist.entry(p1).or_insert(0);
                    *e = e.saturating_add(1);
                }
                if let Some(p2) = frag.sr_pos2 {
                    let e = sr_pos2_hist.entry(p2).or_insert(0);
                    *e = e.saturating_add(1);
                }
            } else if frag.has_dp {
                tumor_dp = tumor_dp.saturating_add(1);
            }
            if let Some(p1) = frag.dp_pos1 {
                if dp_pos1_first.is_none() {
                    dp_pos1_first = Some(p1);
                    dp_pos1_distinct = 1;
                } else if dp_pos1_first != Some(p1) {
                    dp_pos1_distinct = 2;
                }
                dp_pos1_ext = Some(match dp_pos1_ext {
                    Some(cur) if c1_right => cur.max(p1),
                    Some(cur) => cur.min(p1),
                    None => p1,
                });
            }
            if let Some(p2) = frag.dp_pos2 {
                if dp_pos2_first.is_none() {
                    dp_pos2_first = Some(p2);
                    dp_pos2_distinct = 1;
                } else if dp_pos2_first != Some(p2) {
                    dp_pos2_distinct = 2;
                }
                dp_pos2_ext = Some(match dp_pos2_ext {
                    Some(cur) if c2_right => cur.max(p2),
                    Some(cur) => cur.min(p2),
                    None => p2,
                });
            }
            if let Some(m1) = frag.mq1 {
                mq1_sum = mq1_sum.saturating_add(u64::from(m1));
                mq1_cnt = mq1_cnt.saturating_add(1);
                if f64::from(m1) >= MIN_ASYM_ANCHOR_MEAN_MAPQ {
                    mq1_ge30 = mq1_ge30.saturating_add(1);
                }
            }
            if let Some(m2) = frag.mq2 {
                mq2_sum = mq2_sum.saturating_add(u64::from(m2));
                mq2_cnt = mq2_cnt.saturating_add(1);
                if f64::from(m2) >= MIN_ASYM_ANCHOR_MEAN_MAPQ {
                    mq2_ge30 = mq2_ge30.saturating_add(1);
                }
            }
        }

        let passes_support = tumor_sr >= 2 || tumor_dp >= 3 || (tumor_sr >= 1 && tumor_dp >= 2);
        if !passes_support {
            continue;
        }

        let (mean_mapq1, mean_mapq2, eff_ge30_1, eff_ge30_2) = match (mq1_cnt > 0, mq2_cnt > 0) {
            (true, true) => (
                (mq1_sum as f64) / f64::from(mq1_cnt),
                (mq2_sum as f64) / f64::from(mq2_cnt),
                mq1_ge30,
                mq2_ge30,
            ),
            // When one breakend lies in an unvisited off-BED mate region and DP records
            // carry no optional `MQ` tag, preserve the anchor side's measured MAPQ so
            // Pass 2 can fetch the off-target mate window and measure its exact MAPQ.
            (true, false) => {
                let m1 = (mq1_sum as f64) / f64::from(mq1_cnt);
                (m1, m1, mq1_ge30, mq1_ge30)
            }
            (false, true) => {
                let m2 = (mq2_sum as f64) / f64::from(mq2_cnt);
                (m2, m2, mq2_ge30, mq2_ge30)
            }
            (false, false) => (0.0, 0.0, 0, 0),
        };

        let mut normal_sr = 0u32;
        let mut normal_dp = 0u32;
        for frag in cl.normal_frags.values() {
            if frag.has_sr {
                normal_sr = normal_sr.saturating_add(1);
            } else if frag.has_dp {
                normal_dp = normal_dp.saturating_add(1);
            }
        }

        let bilateral_mq_ok =
            mean_mapq1 >= MIN_CLUSTER_MEAN_MAPQ && mean_mapq2 >= MIN_CLUSTER_MEAN_MAPQ;
        let bidir_anchor = if mean_mapq1 >= mean_mapq2 {
            (tumor_dir_bits & 0x03) == 0x03 && (tumor_sr > 0 || dp_pos1_distinct >= 2)
        } else {
            ((tumor_dir_bits >> 2) & 0x03) == 0x03 && (tumor_sr > 0 || dp_pos2_distinct >= 2)
        };
        let anchor_has_mq30 = mean_mapq1.max(mean_mapq2) >= MIN_ASYM_ANCHOR_MEAN_MAPQ
            || (mean_mapq1 >= 20.0 && eff_ge30_1 >= 2)
            || (mean_mapq2 >= 20.0 && eff_ge30_2 >= 2);
        let asym_anchor_eligible = anchor_has_mq30
            && normal_sr == 0
            && normal_dp == 0
            && (tumor_sr >= 2
                || (tumor_sr >= 1 && tumor_dp >= 3)
                || (tumor_dp >= 4 && bidir_anchor));
        if !bilateral_mq_ok && !asym_anchor_eligible {
            continue;
        }

        let raw_bp1 = estimate_sr_mode_coordinate(&sr_pos1_hist, c1_right)
            .or(dp_pos1_ext)
            .unwrap_or(cl.seed_pos1)
            .max(1);
        let raw_bp2 = estimate_sr_mode_coordinate(&sr_pos2_hist, c2_right)
            .or(dp_pos2_ext)
            .unwrap_or(cl.seed_pos2)
            .max(1);

        let (c_tid1, bp1_est, c_tid2, bp2_est, orient) = BndOrientation::canonical_pair_key(
            tid1,
            Pos1(raw_bp1),
            tid2,
            Pos1(raw_bp2),
            part_orient,
        );
        let swapped_after_est = c_tid1 == c_tid2 && raw_bp1 > raw_bp2 && bp1_est.0 == raw_bp2;
        let (final_mq1, final_mq2) = if swapped_after_est {
            (mean_mapq2, mean_mapq1)
        } else {
            (mean_mapq1, mean_mapq2)
        };

        let (bp1_in_bed, bp2_in_bed) = if unrestricted_bed {
            (true, true)
        } else {
            let b1 = normalized_bed
                .get(&c_tid1)
                .is_some_and(|ivs| sorted_disjoint_contains(ivs, bp1_est));
            let b2 = normalized_bed
                .get(&c_tid2)
                .is_some_and(|ivs| sorted_disjoint_contains(ivs, bp2_est));
            (b1, b2)
        };

        out.push(FinalizedBndCluster {
            cand: BndClusterCandidate {
                tid1: c_tid1,
                bp1_est,
                tid2: c_tid2,
                bp2_est,
                orient,
                tumor_sr,
                tumor_dp,
                normal_sr,
                normal_dp,
                mean_mapq1: final_mq1,
                mean_mapq2: final_mq2,
                bp1_in_bed,
                bp2_in_bed,
            },
            bilateral_mq_ok,
            asym_anchor_eligible,
        });
    }
    out
}

fn active_mei_retain_bins(
    bins: &BTreeMap<u32, (FxHashSet<u64>, FxHashSet<u64>)>,
) -> FxHashSet<u32> {
    let mut retain = FxHashSet::default();
    let mut r_union: FxHashSet<u64> = FxHashSet::default();
    let mut l_union: FxHashSet<u64> = FxHashSet::default();
    for &center in bins.keys() {
        r_union.clear();
        l_union.clear();
        let hi = center.saturating_add(3);
        for (_, (rs, ls)) in bins.range(center..=hi) {
            r_union.extend(rs.iter().copied());
            l_union.extend(ls.iter().copied());
        }
        if r_union.len() >= MIN_MEI_DONOR_SIDE_MOLS && l_union.len() >= MIN_MEI_DONOR_SIDE_MOLS {
            for (&b, _) in bins.range(center..=hi) {
                retain.insert(b);
            }
        }
    }
    retain
}

fn extract_mei_donor_pockets(
    pair_partitions: &[(PartitionKey, &[PartitionEdge])],
) -> Vec<(PartitionKey, Vec<PartitionEdge>)> {
    let mut bins_a: BTreeMap<u32, (FxHashSet<u64>, FxHashSet<u64>)> = BTreeMap::new();
    let mut bins_b: BTreeMap<u32, (FxHashSet<u64>, FxHashSet<u64>)> = BTreeMap::new();
    for &((_, _, orient), edges) in pair_partitions {
        let a_right = orient.bp1_clip_is_right();
        let b_right = orient.bp2_clip_is_right();
        for e in edges {
            if !e.is_tumor() {
                continue;
            }
            let ba = bins_a.entry(e.pos1 / MEI_POCKET_BIN_BP).or_default();
            if a_right {
                ba.0.insert(e.qname_hash);
            } else {
                ba.1.insert(e.qname_hash);
            }
            let bb = bins_b.entry(e.pos2 / MEI_POCKET_BIN_BP).or_default();
            if b_right {
                bb.0.insert(e.qname_hash);
            } else {
                bb.1.insert(e.qname_hash);
            }
        }
    }
    let retain_a = active_mei_retain_bins(&bins_a);
    let retain_b = active_mei_retain_bins(&bins_b);
    if retain_a.is_empty() && retain_b.is_empty() {
        return Vec::new();
    }
    let mut out = Vec::new();
    for &(key, edges) in pair_partitions {
        let mut kept: Vec<PartitionEdge> = Vec::new();
        for &e in edges {
            if retain_a.contains(&(e.pos1 / MEI_POCKET_BIN_BP))
                || retain_b.contains(&(e.pos2 / MEI_POCKET_BIN_BP))
            {
                kept.push(e);
            }
        }
        if !kept.is_empty() {
            kept.shrink_to_fit();
            out.push((key, kept));
        }
    }
    out
}

type BedIntervalsMap = BTreeMap<u32, Vec<(u32, u32)>>;

#[derive(Clone, Debug)]
pub struct GlobalSvGraph {
    max_bytes: usize,
    used_bytes: usize,
    tlen_hist: TlenHistogram,
    streaming_finalize_enabled: bool,
    allow_asym_anchor_mapq: bool,
    streaming_bed_intervals: Option<std::sync::Arc<BedIntervalsMap>>,
    partitions: BTreeMap<PartitionKey, Vec<PartitionEdge>>,
    mei_donor_edges: BTreeMap<PartitionKey, Vec<PartitionEdge>>,
    finalized_bnd_by_tid1: BTreeMap<u32, Vec<FinalizedBndCluster>>,
    observed_bnd_tids: BTreeSet<u32>,
    pre_dropped_bnd_clusters: u64,
    pre_dropped_bnd_examples: BTreeMap<u32, BTreeSet<(Pos1, Pos1)>>,
    finalized_oea_by_tid: BTreeMap<u32, Vec<OeaInsLocus>>,
    observed_oea_tids: BTreeSet<u32>,
    pre_dropped_oea_loci: u64,
    pre_dropped_oea_examples: BTreeMap<u32, BTreeSet<(Pos1, Pos1)>>,
    pending_unplaced_by_tid: BTreeMap<u32, Vec<(u32, u64)>>,
    completed_tids: BTreeSet<u32>,
    total_edges: usize,
    oea_anchors: BTreeMap<(u32, u32, bool), OeaAnchorBucket>,
    unplaced_qname_hashes: FxHashSet<u64>,
    has_paired_reads: bool,
    overflowed: bool,
    max_read_len: usize,
    dropped_edges: u64,
    dropped_oea_anchors: u64,
    dropped_unplaced_qname_hashes: u64,
    dropped_sa_segments: u64,
}

impl Default for GlobalSvGraph {
    #[inline]
    fn default() -> Self {
        Self::new()
    }
}

impl GlobalSvGraph {
    /// Creates an empty [`GlobalSvGraph`] capped at [`MAX_GLOBAL_GRAPH_BYTES`] (`128 MiB`).
    #[inline]
    #[must_use]
    pub fn new() -> Self {
        Self::with_max_bytes(MAX_GLOBAL_GRAPH_BYTES)
    }

    /// Creates an empty [`GlobalSvGraph`] with a custom memory cap clamped to
    /// `std::mem::size_of::<Self>()..=HARD_MAX_GLOBAL_GRAPH_BYTES`.
    #[inline]
    #[must_use]
    pub fn with_max_bytes(max_bytes: usize) -> Self {
        let min_bytes = std::mem::size_of::<Self>();
        let effective_max = max_bytes.clamp(min_bytes, HARD_MAX_GLOBAL_GRAPH_BYTES);
        Self {
            max_bytes: effective_max,
            used_bytes: min_bytes,
            tlen_hist: TlenHistogram::new(),
            streaming_finalize_enabled: false,
            allow_asym_anchor_mapq: true,
            streaming_bed_intervals: None,
            partitions: BTreeMap::new(),
            mei_donor_edges: BTreeMap::new(),
            finalized_bnd_by_tid1: BTreeMap::new(),
            observed_bnd_tids: BTreeSet::new(),
            pre_dropped_bnd_clusters: 0,
            pre_dropped_bnd_examples: BTreeMap::new(),
            finalized_oea_by_tid: BTreeMap::new(),
            observed_oea_tids: BTreeSet::new(),
            pre_dropped_oea_loci: 0,
            pre_dropped_oea_examples: BTreeMap::new(),
            pending_unplaced_by_tid: BTreeMap::new(),
            completed_tids: BTreeSet::new(),
            total_edges: 0,
            oea_anchors: BTreeMap::new(),
            unplaced_qname_hashes: FxHashSet::default(),
            has_paired_reads: false,
            overflowed: false,
            max_read_len: 0,
            dropped_edges: 0,
            dropped_oea_anchors: 0,
            dropped_unplaced_qname_hashes: 0,
            dropped_sa_segments: 0,
        }
    }

    /// Enables eager streaming contig finalization backed by a pre-Pass-1 frozen
    /// [`TlenHistogram`], normalized target BED intervals, and calling mode (`is_somatic`).
    pub(crate) fn enable_streaming_finalization(
        &mut self,
        frozen_hist: TlenHistogram,
        bed_intervals: std::sync::Arc<BTreeMap<u32, Vec<(u32, u32)>>>,
        allow_asym_anchor_mapq: bool,
    ) {
        self.tlen_hist = frozen_hist;
        self.streaming_finalize_enabled = true;
        self.allow_asym_anchor_mapq = allow_asym_anchor_mapq;
        let normalized: BTreeMap<u32, Vec<(u32, u32)>> = bed_intervals
            .iter()
            .map(|(&tid, ivs)| (tid, normalize_bed_intervals(ivs)))
            .collect();
        self.streaming_bed_intervals = Some(std::sync::Arc::new(normalized));
    }

    /// Returns `true` when eager streaming contig finalization is enabled on this graph.
    #[inline]
    #[must_use]
    pub(crate) const fn is_streaming_finalization_enabled(&self) -> bool {
        self.streaming_finalize_enabled
    }

    /// Pre-seeds unscheduled contig IDs (e.g. `chrX/Y/M/Un/random` absent from `tile_batches`)
    /// so completed-partner inter-chromosomal partitions finalize immediately.
    pub(crate) fn seed_unscheduled_completed_tids(&mut self, tids: &BTreeSet<u32>) {
        self.completed_tids.extend(tids.iter().copied());
    }

    #[inline]
    fn add_used_bytes(&mut self, bytes: usize) {
        self.used_bytes = self.used_bytes.saturating_add(bytes);
    }

    #[inline]
    fn sub_used_bytes(&mut self, bytes: usize) {
        let min_bytes = std::mem::size_of::<Self>();
        self.used_bytes = self.used_bytes.saturating_sub(bytes).max(min_bytes);
    }

    /// Hard memory ceiling (`<= HARD_MAX_GLOBAL_GRAPH_BYTES`) configured on this graph.
    #[inline]
    #[must_use]
    pub const fn max_bytes(&self) -> usize {
        self.max_bytes
    }

    /// Accounted memory footprint in bytes (`<= self.max_bytes() <= HARD_MAX_GLOBAL_GRAPH_BYTES`),
    /// tracking actual allocated `Vec` capacities, `BTreeMap` node overheads, and `FxHashSet` slots.
    #[inline]
    #[must_use]
    pub const fn approx_bytes(&self) -> usize {
        self.used_bytes
    }

    /// Returns `true` if any tile sketch or global graph insertion hit its memory/count cap.
    #[inline]
    #[must_use]
    pub const fn overflowed(&self) -> bool {
        self.overflowed
    }

    /// Total edges dropped across tile sketches and global byte-budget enforcement.
    #[inline]
    #[must_use]
    pub const fn dropped_edges(&self) -> u64 {
        self.dropped_edges
    }

    /// Total distinct OEA anchor buckets dropped across tile sketches and global byte-budget enforcement.
    #[inline]
    #[must_use]
    pub const fn dropped_oea_anchors(&self) -> u64 {
        self.dropped_oea_anchors
    }

    /// Total distinct unplaced-mate `QNAME` hashes dropped by the `unplaced_qname_hashes` sub-budget.
    #[inline]
    #[must_use]
    pub const fn dropped_unplaced_qname_hashes(&self) -> u64 {
        self.dropped_unplaced_qname_hashes
    }

    /// Total `SA:Z` supplementary segments truncated across tile sketches.
    #[inline]
    #[must_use]
    pub const fn dropped_sa_segments(&self) -> u64 {
        self.dropped_sa_segments
    }

    /// Maximum observed read length across merged tile sketches (`0` when empty).
    #[inline]
    #[must_use]
    pub const fn max_read_len(&self) -> usize {
        self.max_read_len
    }

    /// Globally merged R1 proper-pair [`TlenHistogram`].
    #[inline]
    #[must_use]
    pub const fn tlen_hist(&self) -> &TlenHistogram {
        &self.tlen_hist
    }

    /// Global `max_normal_tlen` ([`TlenHistogram::max_normal_tlen`]).
    #[inline]
    #[must_use]
    pub fn max_normal_tlen(&self) -> u32 {
        self.tlen_hist.max_normal_tlen()
    }

    /// 2D breakpoint clustering radius (`max_normal_tlen.clamp(500, 1_500)`).
    #[inline]
    #[must_use]
    pub fn cluster_radius(&self) -> u32 {
        self.tlen_hist
            .max_normal_tlen()
            .clamp(MIN_CLUSTER_RADIUS_BP, MAX_CLUSTER_RADIUS_BP)
    }

    /// Number of active `(tid1, tid2, orient)` partitions retained in the graph.
    #[inline]
    #[must_use]
    pub fn partition_count(&self) -> usize {
        self.partitions.len()
    }

    /// Total Pass 1 edges retained across all partitions.
    #[inline]
    #[must_use]
    pub const fn total_retained_edges(&self) -> usize {
        self.total_edges
    }

    /// Number of `SvMode::Full` [`OeaAnchorBucket`] entries retained in the graph.
    #[inline]
    #[must_use]
    pub fn oea_anchor_bucket_count(&self) -> usize {
        self.oea_anchors.len()
    }

    /// Non-iterated membership set of unplaced-mate `QNAME` digests for bounded EOF `*` scanning
    /// (`bam::query_unplaced_unmapped_bounded`).
    #[inline]
    #[must_use]
    pub(crate) const fn unplaced_qname_hashes(&self) -> &FxHashSet<u64> {
        &self.unplaced_qname_hashes
    }

    /// Returns `true` if any merged tile sketch observed primary paired-end (`0x1`) reads.
    #[inline]
    #[must_use]
    pub const fn has_paired_reads(&self) -> bool {
        self.has_paired_reads
    }

    #[cfg(test)]
    #[inline]
    pub(crate) fn set_has_paired_reads(&mut self, val: bool) {
        self.has_paired_reads = val;
    }

    /// Deterministically merges a [`TileSvSketch`] in tile order while strictly enforcing
    /// `self.approx_bytes() <= self.max_bytes() <= HARD_MAX_GLOBAL_GRAPH_BYTES` (`512 MiB`).
    pub fn merge_tile_sketch(&mut self, sketch: TileSvSketch) {
        if !self.streaming_finalize_enabled {
            self.tlen_hist.merge(&sketch.tlen_hist);
        }
        self.has_paired_reads |= sketch.has_paired_reads;
        if sketch.edges_overflowed || sketch.oea_overflowed {
            self.overflowed = true;
        }
        self.dropped_edges = self.dropped_edges.saturating_add(sketch.dropped_edges);
        self.dropped_oea_anchors = self
            .dropped_oea_anchors
            .saturating_add(sketch.dropped_oea_anchors);
        self.dropped_sa_segments = self
            .dropped_sa_segments
            .saturating_add(sketch.dropped_sa_segments);
        self.max_read_len = self.max_read_len.max(sketch.max_read_len);

        let partition_node_bytes = std::mem::size_of::<PartitionKey>()
            .saturating_add(std::mem::size_of::<Vec<PartitionEdge>>())
            .saturating_add(BTREE_NODE_OVERHEAD_BYTES);
        let edge_bytes = std::mem::size_of::<PartitionEdge>();

        for edge in sketch.edges {
            let key: PartitionKey = (edge.tid1, edge.tid2, edge.orient);
            let compact = PartitionEdge::from_sketch(edge);

            if !self.partitions.contains_key(&key) {
                let min_needed = partition_node_bytes.saturating_add(edge_bytes);
                if self.used_bytes.saturating_add(min_needed) > self.max_bytes {
                    self.overflowed = true;
                    self.dropped_edges = self.dropped_edges.saturating_add(1);
                    continue;
                }
                let avail_after_node = self
                    .max_bytes
                    .saturating_sub(self.used_bytes.saturating_add(partition_node_bytes));
                let init_cap = (avail_after_node / edge_bytes).clamp(1, 16);
                let mut vec = Vec::new();
                vec.reserve_exact(init_cap);
                let alloc_bytes =
                    partition_node_bytes.saturating_add(vec.capacity().saturating_mul(edge_bytes));
                if self.used_bytes.saturating_add(alloc_bytes) > self.max_bytes {
                    // Guard against allocator rounding `vec.capacity()` above `init_cap`.
                    let mut tight = Vec::new();
                    tight.reserve_exact(1);
                    let tight_bytes = partition_node_bytes
                        .saturating_add(tight.capacity().saturating_mul(edge_bytes));
                    if self.used_bytes.saturating_add(tight_bytes) > self.max_bytes {
                        self.overflowed = true;
                        self.dropped_edges = self.dropped_edges.saturating_add(1);
                        continue;
                    }
                    tight.push(compact);
                    self.used_bytes = self.used_bytes.saturating_add(tight_bytes);
                    self.partitions.insert(key, tight);
                    self.total_edges = self.total_edges.saturating_add(1);
                    continue;
                }
                vec.push(compact);
                self.used_bytes = self.used_bytes.saturating_add(alloc_bytes);
                self.partitions.insert(key, vec);
                self.total_edges = self.total_edges.saturating_add(1);
                continue;
            }

            let Some(vec) = self.partitions.get_mut(&key) else {
                continue;
            };
            if vec.len() == vec.capacity() {
                let avail = self.max_bytes.saturating_sub(self.used_bytes);
                let max_extra = avail / edge_bytes;
                if max_extra == 0 {
                    self.overflowed = true;
                    self.dropped_edges = self.dropped_edges.saturating_add(1);
                    continue;
                }
                let desired_extra = vec
                    .len()
                    .clamp(16, PARTITION_VEC_MAX_GROWTH_CHUNK)
                    .min(max_extra);
                let old_cap = vec.capacity();
                // If `reserve_exact(desired_extra)` would round up past `max_extra`, fall back to
                // `shrink_to_fit` or reject cleanly before pushing.
                if desired_extra < max_extra / 2 || max_extra >= PARTITION_VEC_MAX_GROWTH_CHUNK * 2
                {
                    vec.reserve_exact(desired_extra);
                } else {
                    vec.reserve_exact(max_extra);
                }
                let new_cap = vec.capacity();
                let added_bytes = new_cap.saturating_sub(old_cap).saturating_mul(edge_bytes);
                if self.used_bytes.saturating_add(added_bytes) > self.max_bytes {
                    vec.shrink_to_fit();
                    let shrunk_cap = vec.capacity();
                    let shrunk_added = shrunk_cap
                        .saturating_sub(old_cap)
                        .saturating_mul(edge_bytes);
                    self.used_bytes = self.used_bytes.saturating_add(shrunk_added);
                    self.overflowed = true;
                    self.dropped_edges = self.dropped_edges.saturating_add(1);
                    continue;
                }
                self.used_bytes = self.used_bytes.saturating_add(added_bytes);
            }
            vec.push(compact);
            self.total_edges = self.total_edges.saturating_add(1);
        }

        let oea_entry_bytes = std::mem::size_of::<(u32, u32, bool)>()
            .saturating_add(std::mem::size_of::<OeaAnchorBucket>())
            .saturating_add(BTREE_NODE_OVERHEAD_BYTES);
        for (key, incoming) in sketch.oea_anchors {
            if let Some(existing) = self.oea_anchors.get_mut(&key) {
                let had_tumor = existing.tumor_count > 0;
                existing.tumor_count = existing.tumor_count.saturating_add(incoming.tumor_count);
                existing.normal_count = existing.normal_count.saturating_add(incoming.normal_count);
                existing.tumor_clipped_count = existing
                    .tumor_clipped_count
                    .saturating_add(incoming.tumor_clipped_count);
                if incoming.tumor_count > 0 {
                    existing.max_mapq = existing.max_mapq.max(incoming.max_mapq);
                    existing.inner_pos_est = if !had_tumor {
                        incoming.inner_pos_est
                    } else if existing.is_rev {
                        existing.inner_pos_est.min(incoming.inner_pos_est)
                    } else {
                        existing.inner_pos_est.max(incoming.inner_pos_est)
                    };
                }
                existing.normal_max_mapq = existing.normal_max_mapq.max(incoming.normal_max_mapq);
            } else if self.used_bytes.saturating_add(oea_entry_bytes) <= self.max_bytes {
                self.oea_anchors.insert(key, incoming);
                self.used_bytes = self.used_bytes.saturating_add(oea_entry_bytes);
            } else {
                self.overflowed = true;
                self.dropped_oea_anchors = self.dropped_oea_anchors.saturating_add(1);
            }
        }

        if self.streaming_finalize_enabled
            && sketch.unplaced_qname_positions.len() == sketch.unplaced_qname_hashes.len()
        {
            let pending_node_bytes = std::mem::size_of::<u32>()
                .saturating_add(std::mem::size_of::<Vec<(u32, u64)>>())
                .saturating_add(BTREE_NODE_OVERHEAD_BYTES);
            let pair_bytes = std::mem::size_of::<(u32, u64)>();
            let unplaced_cap_bytes = if self.max_bytes >= UNPLACED_HASH_SUBBUDGET_THRESHOLD_BYTES {
                self.max_bytes / 4
            } else {
                self.max_bytes
            };
            let mut unplaced_used_bytes = self
                .unplaced_qname_hashes
                .len()
                .saturating_mul(FXHASH_SLOT_BYTES);
            for vec in self.pending_unplaced_by_tid.values() {
                unplaced_used_bytes = unplaced_used_bytes.saturating_add(
                    pending_node_bytes.saturating_add(vec.capacity().saturating_mul(pair_bytes)),
                );
            }
            let tid = sketch.tile_tid;
            for (qh, pos) in sketch
                .unplaced_qname_hashes
                .into_iter()
                .zip(sketch.unplaced_qname_positions)
            {
                if self.unplaced_qname_hashes.contains(&qh) {
                    continue;
                }
                if !self.pending_unplaced_by_tid.contains_key(&tid) {
                    let min_needed = pending_node_bytes.saturating_add(pair_bytes);
                    if unplaced_used_bytes.saturating_add(min_needed) > unplaced_cap_bytes
                        || self.used_bytes.saturating_add(min_needed) > self.max_bytes
                    {
                        self.overflowed = true;
                        self.dropped_unplaced_qname_hashes =
                            self.dropped_unplaced_qname_hashes.saturating_add(1);
                        continue;
                    }
                    let sub_avail = unplaced_cap_bytes
                        .saturating_sub(unplaced_used_bytes.saturating_add(pending_node_bytes));
                    let total_avail = self
                        .max_bytes
                        .saturating_sub(self.used_bytes.saturating_add(pending_node_bytes));
                    let mut v = Vec::new();
                    v.reserve_exact(16.min(sub_avail.min(total_avail) / pair_bytes.max(1)));
                    let alloc_bytes =
                        pending_node_bytes.saturating_add(v.capacity().saturating_mul(pair_bytes));
                    if unplaced_used_bytes.saturating_add(alloc_bytes) > unplaced_cap_bytes
                        || self.used_bytes.saturating_add(alloc_bytes) > self.max_bytes
                    {
                        let mut tight = Vec::new();
                        tight.reserve_exact(1);
                        let tight_bytes = pending_node_bytes
                            .saturating_add(tight.capacity().saturating_mul(pair_bytes));
                        if unplaced_used_bytes.saturating_add(tight_bytes) > unplaced_cap_bytes
                            || self.used_bytes.saturating_add(tight_bytes) > self.max_bytes
                        {
                            self.overflowed = true;
                            self.dropped_unplaced_qname_hashes =
                                self.dropped_unplaced_qname_hashes.saturating_add(1);
                            continue;
                        }
                        tight.push((pos, qh));
                        unplaced_used_bytes = unplaced_used_bytes.saturating_add(tight_bytes);
                        self.add_used_bytes(tight_bytes);
                        self.pending_unplaced_by_tid.insert(tid, tight);
                        continue;
                    }
                    v.push((pos, qh));
                    unplaced_used_bytes = unplaced_used_bytes.saturating_add(alloc_bytes);
                    self.add_used_bytes(alloc_bytes);
                    self.pending_unplaced_by_tid.insert(tid, v);
                    continue;
                }
                let Some(vec) = self.pending_unplaced_by_tid.get_mut(&tid) else {
                    continue;
                };
                if vec.len() == vec.capacity() {
                    let sub_avail = unplaced_cap_bytes.saturating_sub(unplaced_used_bytes);
                    let avail = self
                        .max_bytes
                        .saturating_sub(self.used_bytes)
                        .min(sub_avail);
                    let max_extra = avail / pair_bytes;
                    if max_extra == 0 {
                        self.overflowed = true;
                        self.dropped_unplaced_qname_hashes =
                            self.dropped_unplaced_qname_hashes.saturating_add(1);
                        continue;
                    }
                    let old_cap = vec.capacity();
                    let desired = vec
                        .len()
                        .clamp(16, PARTITION_VEC_MAX_GROWTH_CHUNK)
                        .min(max_extra);
                    vec.reserve_exact(desired);
                    let added = vec
                        .capacity()
                        .saturating_sub(old_cap)
                        .saturating_mul(pair_bytes);
                    if unplaced_used_bytes.saturating_add(added) > unplaced_cap_bytes
                        || self.used_bytes.saturating_add(added) > self.max_bytes
                    {
                        vec.shrink_to_fit();
                        let shrunk_added = vec
                            .capacity()
                            .saturating_sub(old_cap)
                            .saturating_mul(pair_bytes);
                        unplaced_used_bytes = unplaced_used_bytes.saturating_add(shrunk_added);
                        self.add_used_bytes(shrunk_added);
                        self.overflowed = true;
                        self.dropped_unplaced_qname_hashes =
                            self.dropped_unplaced_qname_hashes.saturating_add(1);
                        continue;
                    }
                    vec.push((pos, qh));
                    unplaced_used_bytes = unplaced_used_bytes.saturating_add(added);
                    self.add_used_bytes(added);
                    continue;
                }
                vec.push((pos, qh));
            }
        } else {
            let unplaced_cap_bytes = if self.max_bytes >= UNPLACED_HASH_SUBBUDGET_THRESHOLD_BYTES {
                self.max_bytes / 4
            } else {
                self.max_bytes
            };
            for qh in sketch.unplaced_qname_hashes {
                if self.unplaced_qname_hashes.contains(&qh) {
                    continue;
                }
                let next_unplaced_bytes = self
                    .unplaced_qname_hashes
                    .len()
                    .saturating_add(1)
                    .saturating_mul(FXHASH_SLOT_BYTES);
                if next_unplaced_bytes > unplaced_cap_bytes
                    || self.used_bytes.saturating_add(FXHASH_SLOT_BYTES) > self.max_bytes
                {
                    self.overflowed = true;
                    self.dropped_unplaced_qname_hashes =
                        self.dropped_unplaced_qname_hashes.saturating_add(1);
                    continue;
                }
                self.unplaced_qname_hashes.insert(qh);
                self.add_used_bytes(FXHASH_SLOT_BYTES);
            }
        }
    }

    /// Losslessly prunes closed non-viable [`OeaAnchorBucket`] components on `tid` whose
    /// `bin_pos` lies strictly before `safe_before_pos` (or across all of `tid` when `None`).
    ///
    /// Uses [`OEA_COMPACT_MAX_GAP_BP`] (`1,536 bp`), a strict superset of any possible
    /// `collect_oea_ins_loci` merge gap (`<= 1,500 bp`), and retains the trailing component
    /// when it could still link to buckets at or after `safe_before_pos`.
    pub(crate) fn compact_oea_for_tid(&mut self, tid: u32, safe_before_pos: Option<u32>) {
        let min_bytes = std::mem::size_of::<Self>();
        let oea_entry_bytes = std::mem::size_of::<(u32, u32, bool)>()
            .saturating_add(std::mem::size_of::<OeaAnchorBucket>())
            .saturating_add(BTREE_NODE_OVERHEAD_BYTES);
        let cut = safe_before_pos.unwrap_or(u32::MAX);
        // `self.oea_anchors` keys are `(tid, bin_idx, is_rev)` where `bin_pos` is monotonic in
        // `bin_idx`, so the range streams strictly in `(bin_pos.0, is_rev)` order without sorting.
        let mut to_remove: Vec<(u32, u32, bool)> = Vec::new();
        let mut cur_keys: Vec<(u32, u32, bool)> = Vec::new();
        let mut last_bin_pos: Option<u32> = None;
        let mut tot_fwd = 0u32;
        let mut tot_rev = 0u32;
        let mut tot_clip = 0u32;
        let mut max_mq = 0u8;
        let flush_component =
            |cur_keys: &mut Vec<(u32, u32, bool)>,
             tot_fwd: &mut u32,
             tot_rev: &mut u32,
             tot_clip: &mut u32,
             max_mq: &mut u8,
             is_open_tail: bool,
             to_remove: &mut Vec<(u32, u32, bool)>| {
                if !is_open_tail {
                    let viable = *max_mq >= MIN_TLEN_HIST_MAPQ
                        && ((*tot_fwd >= 2 && *tot_rev >= 2)
                            || (tot_fwd.saturating_add(*tot_rev) >= 3 && *tot_clip >= 1));
                    if !viable {
                        to_remove.append(cur_keys);
                    }
                }
                cur_keys.clear();
                *tot_fwd = 0;
                *tot_rev = 0;
                *tot_clip = 0;
                *max_mq = 0;
            };
        for (&key, &bucket) in self
            .oea_anchors
            .range((tid, 0, false)..=(tid, u32::MAX, true))
        {
            let bp = bucket.bin_pos.0;
            if bp >= cut {
                break;
            }
            if let Some(prev_bp) = last_bin_pos {
                if bp.saturating_sub(prev_bp) > OEA_COMPACT_MAX_GAP_BP {
                    flush_component(
                        &mut cur_keys,
                        &mut tot_fwd,
                        &mut tot_rev,
                        &mut tot_clip,
                        &mut max_mq,
                        false,
                        &mut to_remove,
                    );
                }
            }
            last_bin_pos = Some(bp);
            cur_keys.push(key);
            if bucket.tumor_count > 0 {
                max_mq = max_mq.max(bucket.max_mapq);
            }
            tot_clip = tot_clip.saturating_add(bucket.tumor_clipped_count);
            if bucket.is_rev {
                tot_rev = tot_rev.saturating_add(bucket.tumor_count);
            } else {
                tot_fwd = tot_fwd.saturating_add(bucket.tumor_count);
            }
        }
        if let Some(prev_bp) = last_bin_pos {
            let open_tail = safe_before_pos
                .is_some_and(|c| prev_bp.saturating_add(OEA_COMPACT_MAX_GAP_BP) >= c);
            flush_component(
                &mut cur_keys,
                &mut tot_fwd,
                &mut tot_rev,
                &mut tot_clip,
                &mut max_mq,
                open_tail,
                &mut to_remove,
            );
        }

        let mut removed = 0usize;
        for key in to_remove {
            if self.oea_anchors.remove(&key).is_some() {
                removed = removed.saturating_add(1);
            }
        }
        if removed > 0 {
            self.used_bytes = self
                .used_bytes
                .saturating_sub(removed.saturating_mul(oea_entry_bytes))
                .max(min_bytes);
        }
    }

    fn compact_partition_group(&mut self, keys: &[PartitionKey], edge_cut: Option<u32>) {
        let min_bytes = std::mem::size_of::<Self>();
        let partition_node_bytes = std::mem::size_of::<PartitionKey>()
            .saturating_add(std::mem::size_of::<Vec<PartitionEdge>>())
            .saturating_add(BTREE_NODE_OVERHEAD_BYTES);
        let edge_bytes = std::mem::size_of::<PartitionEdge>();

        let mut tumor_grid: FxHashMap<(u32, u32), CellTumorState> = FxHashMap::default();
        let mut any_present = false;
        for key in keys {
            let Some(vec) = self.partitions.get(key) else {
                continue;
            };
            any_present = true;
            for edge in vec {
                if edge.is_tumor() {
                    let cell = (edge.pos1 / COMPACT_CELL_BP, edge.pos2 / COMPACT_CELL_BP);
                    insert_cell_tumor_qh(&mut tumor_grid, cell, edge.qname_hash);
                }
            }
        }
        if !any_present {
            return;
        }

        let tumor_has_distinct_neighbor = |edge: &PartitionEdge| -> bool {
            let b1 = edge.pos1 / COMPACT_CELL_BP;
            let b2 = edge.pos2 / COMPACT_CELL_BP;
            for c1 in b1.saturating_sub(1)..=b1.saturating_add(1) {
                for c2 in b2.saturating_sub(1)..=b2.saturating_add(1) {
                    match tumor_grid.get(&(c1, c2)) {
                        Some(CellTumorState::TwoOrMore) => return true,
                        Some(CellTumorState::One(qh)) if *qh != edge.qname_hash => return true,
                        _ => {}
                    }
                }
            }
            false
        };

        let mut kept_tumor_cells: FxHashSet<(u32, u32)> = FxHashSet::default();
        for key in keys {
            let Some(vec) = self.partitions.get(key) else {
                continue;
            };
            for edge in vec {
                if edge.is_tumor()
                    && (edge_cut.is_some_and(|cut| edge.pos1 >= cut || edge.pos2 >= cut)
                        || tumor_has_distinct_neighbor(edge))
                {
                    kept_tumor_cells
                        .insert((edge.pos1 / COMPACT_CELL_BP, edge.pos2 / COMPACT_CELL_BP));
                }
            }
        }

        let normal_near_kept_tumor = |edge: &PartitionEdge| -> bool {
            let b1 = edge.pos1 / COMPACT_CELL_BP;
            let b2 = edge.pos2 / COMPACT_CELL_BP;
            for c1 in b1.saturating_sub(1)..=b1.saturating_add(1) {
                for c2 in b2.saturating_sub(1)..=b2.saturating_add(1) {
                    if kept_tumor_cells.contains(&(c1, c2)) {
                        return true;
                    }
                }
            }
            false
        };

        for &key in keys {
            let Some(vec) = self.partitions.get_mut(&key) else {
                continue;
            };
            let old_len = vec.len();
            let old_cap = vec.capacity();
            vec.retain(|edge| {
                if edge_cut.is_some_and(|cut| edge.pos1 >= cut || edge.pos2 >= cut) {
                    return true;
                }
                if edge.is_tumor() {
                    tumor_has_distinct_neighbor(edge)
                } else {
                    normal_near_kept_tumor(edge)
                }
            });
            let removed = old_len.saturating_sub(vec.len());
            if removed == 0 {
                continue;
            }
            self.total_edges = self.total_edges.saturating_sub(removed);
            if vec.is_empty() {
                self.partitions.remove(&key);
                let refund =
                    partition_node_bytes.saturating_add(old_cap.saturating_mul(edge_bytes));
                self.used_bytes = self.used_bytes.saturating_sub(refund).max(min_bytes);
            } else {
                vec.shrink_to_fit();
                let new_cap = vec.capacity();
                let refund = old_cap.saturating_sub(new_cap).saturating_mul(edge_bytes);
                self.used_bytes = self.used_bytes.saturating_sub(refund).max(min_bytes);
            }
        }
    }

    /// Promotes one unplaced `QNAME` hash into `self.unplaced_qname_hashes` under the
    /// `unplaced_cap_bytes` sub-budget and global `max_bytes` ceiling.
    fn promote_unplaced_hash(&mut self, qh: u64) {
        if self.unplaced_qname_hashes.contains(&qh) {
            return;
        }
        let unplaced_cap_bytes = if self.max_bytes >= UNPLACED_HASH_SUBBUDGET_THRESHOLD_BYTES {
            self.max_bytes / 4
        } else {
            self.max_bytes
        };
        let next_unplaced_bytes = self
            .unplaced_qname_hashes
            .len()
            .saturating_add(1)
            .saturating_mul(FXHASH_SLOT_BYTES);
        if next_unplaced_bytes > unplaced_cap_bytes
            || self.used_bytes.saturating_add(FXHASH_SLOT_BYTES) > self.max_bytes
        {
            self.overflowed = true;
            self.dropped_unplaced_qname_hashes =
                self.dropped_unplaced_qname_hashes.saturating_add(1);
            return;
        }
        self.unplaced_qname_hashes.insert(qh);
        self.add_used_bytes(FXHASH_SLOT_BYTES);
    }

    fn cap_finalized_oea_storage(&mut self, tid: u32) {
        let oea_locus_bytes = std::mem::size_of::<OeaInsLocus>();
        let oea_node_bytes = std::mem::size_of::<u32>()
            .saturating_add(std::mem::size_of::<Vec<OeaInsLocus>>())
            .saturating_add(BTREE_NODE_OVERHEAD_BYTES);
        if let Some(vec) = self.finalized_oea_by_tid.get_mut(&tid) {
            if vec.len() > MAX_PASS2_CLUSTERS_WGS {
                let old_cap = vec.capacity();
                vec.sort_by(cmp_oea_locus);
                let mut dropped_loci: Vec<(u32, Pos1, Pos1)> = Vec::new();
                for d in vec.drain(MAX_PASS2_CLUSTERS_WGS..) {
                    let lo = d.window_start.min(d.pos_est);
                    let hi = d.window_end.max(d.pos_est);
                    dropped_loci.push((d.tid, lo, hi));
                }
                vec.sort_by_key(|l| (l.tid, l.pos_est));
                vec.shrink_to_fit();
                let new_cap = vec.capacity();
                self.sub_used_bytes(
                    old_cap
                        .saturating_sub(new_cap)
                        .saturating_mul(oea_locus_bytes),
                );
                self.pre_dropped_oea_loci = self
                    .pre_dropped_oea_loci
                    .saturating_add(dropped_loci.len() as u64);
                for (dtid, lo, hi) in dropped_loci {
                    record_tid_example_locus(&mut self.pre_dropped_oea_examples, dtid, lo, hi);
                }
            }
        }
        let total_oea: usize = self.finalized_oea_by_tid.values().map(Vec::len).sum();
        if self.used_bytes > self.max_bytes {
            let old_map = std::mem::take(&mut self.finalized_oea_by_tid);
            let mut old_bytes = 0usize;
            let mut distinct_tids = 0usize;
            let mut all = Vec::with_capacity(total_oea);
            for (_, vec) in old_map {
                distinct_tids = distinct_tids.saturating_add(1);
                old_bytes = old_bytes.saturating_add(
                    oea_node_bytes.saturating_add(vec.capacity().saturating_mul(oea_locus_bytes)),
                );
                all.extend(vec);
            }
            self.sub_used_bytes(old_bytes);
            let avail_bytes = self.max_bytes.saturating_sub(self.used_bytes);
            let est_node_bytes = distinct_tids.saturating_mul(oea_node_bytes);
            let mut cap = (avail_bytes.saturating_sub(est_node_bytes) / oea_locus_bytes.max(1))
                .min(all.len());
            loop {
                let mut dropped_examples: Vec<(u32, Pos1, Pos1)> = Vec::new();
                let (selected, dropped) = select_fair_share_by_tid(
                    all.clone(),
                    cap,
                    |l| l.tid,
                    cmp_oea_locus,
                    |d| {
                        dropped_examples.push((
                            d.tid,
                            d.window_start.min(d.pos_est),
                            d.window_end.max(d.pos_est),
                        ));
                    },
                );
                let mut grouped: BTreeMap<u32, Vec<OeaInsLocus>> = BTreeMap::new();
                for l in selected {
                    grouped.entry(l.tid).or_default().push(l);
                }
                let mut new_bytes = 0usize;
                for vec in grouped.values_mut() {
                    vec.sort_by_key(|l| (l.tid, l.pos_est));
                    vec.shrink_to_fit();
                    new_bytes = new_bytes.saturating_add(
                        oea_node_bytes
                            .saturating_add(vec.capacity().saturating_mul(oea_locus_bytes)),
                    );
                }
                if new_bytes <= avail_bytes || cap == 0 {
                    if dropped > 0 {
                        self.overflowed = true;
                    }
                    self.pre_dropped_oea_loci = self.pre_dropped_oea_loci.saturating_add(dropped);
                    for (dtid, lo, hi) in dropped_examples {
                        record_tid_example_locus(&mut self.pre_dropped_oea_examples, dtid, lo, hi);
                    }
                    self.finalized_oea_by_tid = grouped;
                    if new_bytes > 0 {
                        self.add_used_bytes(new_bytes);
                    }
                    break;
                }
                let excess = new_bytes.saturating_sub(avail_bytes);
                let step = excess.div_ceil(oea_locus_bytes.max(1)).div_ceil(2).max(1);
                cap = cap.saturating_sub(step);
            }
        }
    }

    /// Eagerly finalizes closed [`OeaAnchorBucket`] components on `tid` strictly before
    /// `safe_before_pos` (or all remaining buckets when `None`), promotes only unplaced
    /// `QNAME` hashes overlapping admitted locus windows, and prunes dead staged hashes.
    pub(crate) fn finalize_oea_for_tid(&mut self, tid: u32, safe_before_pos: Option<u32>) {
        if !self.streaming_finalize_enabled {
            self.compact_oea_for_tid(tid, safe_before_pos);
            return;
        }
        let oea_entry_bytes = std::mem::size_of::<(u32, u32, bool)>()
            .saturating_add(std::mem::size_of::<OeaAnchorBucket>())
            .saturating_add(BTREE_NODE_OVERHEAD_BYTES);
        let oea_locus_bytes = std::mem::size_of::<OeaInsLocus>();
        let oea_node_bytes = std::mem::size_of::<u32>()
            .saturating_add(std::mem::size_of::<Vec<OeaInsLocus>>())
            .saturating_add(BTREE_NODE_OVERHEAD_BYTES);
        let pending_node_bytes = std::mem::size_of::<u32>()
            .saturating_add(std::mem::size_of::<Vec<(u32, u64)>>())
            .saturating_add(BTREE_NODE_OVERHEAD_BYTES);
        let pair_bytes = std::mem::size_of::<(u32, u64)>();

        let radius = self.cluster_radius();
        let merge_gap_bins = (radius / OEA_ANCHOR_BIN_BP).max(2);
        let max_gap_bp = merge_gap_bins.saturating_mul(OEA_ANCHOR_BIN_BP);
        let cut = safe_before_pos.unwrap_or(u32::MAX);

        let mut keys_to_remove: Vec<(u32, u32, bool)> = Vec::new();
        let mut comp_keys: Vec<(u32, u32, bool)> = Vec::new();
        let mut comp_buckets: Vec<OeaAnchorBucket> = Vec::new();
        let mut new_loci: Vec<OeaInsLocus> = Vec::new();
        let mut last_bin_pos: Option<u32> = None;

        for (&key, &bucket) in self
            .oea_anchors
            .range((tid, 0, false)..=(tid, u32::MAX, true))
        {
            let bp = bucket.bin_pos.0;
            if bp >= cut {
                break;
            }
            if let Some(prev_bp) = last_bin_pos {
                if bp.saturating_sub(prev_bp) > max_gap_bp {
                    if let Some(locus) = build_oea_ins_locus(tid, &comp_buckets, radius) {
                        new_loci.push(locus);
                    }
                    keys_to_remove.append(&mut comp_keys);
                    comp_buckets.clear();
                }
            }
            last_bin_pos = Some(bp);
            comp_keys.push(key);
            comp_buckets.push(bucket);
        }

        let first_open_bucket_pos = if let Some(prev_bp) = last_bin_pos {
            let open_tail =
                safe_before_pos.is_some_and(|c| prev_bp.saturating_add(max_gap_bp) >= c);
            if open_tail {
                comp_buckets.first().map(|b| b.bin_pos.0)
            } else {
                if let Some(locus) = build_oea_ins_locus(tid, &comp_buckets, radius) {
                    new_loci.push(locus);
                }
                keys_to_remove.append(&mut comp_keys);
                comp_buckets.clear();
                None
            }
        } else {
            None
        };

        let mut removed_buckets = 0usize;
        for k in keys_to_remove {
            if self.oea_anchors.remove(&k).is_some() {
                removed_buckets = removed_buckets.saturating_add(1);
            }
        }
        if removed_buckets > 0 {
            self.sub_used_bytes(removed_buckets.saturating_mul(oea_entry_bytes));
        }

        if !new_loci.is_empty() {
            self.observed_oea_tids.insert(tid);
        }

        // Admit & cap finalized OEA loci FIRST so unplaced `QNAME` promotion only matches
        // surviving loci (never wasting `unplaced_qname_hashes` budget on evicted loci).
        if !new_loci.is_empty() {
            if let Some(existing) = self.finalized_oea_by_tid.get_mut(&tid) {
                let old_cap = existing.capacity();
                existing.extend(new_loci);
                let new_cap = existing.capacity();
                self.add_used_bytes(
                    new_cap
                        .saturating_sub(old_cap)
                        .saturating_mul(oea_locus_bytes),
                );
            } else {
                new_loci.shrink_to_fit();
                let alloc = oea_node_bytes
                    .saturating_add(new_loci.capacity().saturating_mul(oea_locus_bytes));
                self.add_used_bytes(alloc);
                self.finalized_oea_by_tid.insert(tid, new_loci);
            }
            self.cap_finalized_oea_storage(tid);
        }

        // Locus-filtered promotion of staged `pending_unplaced_by_tid[tid]` hashes.
        let flank = dynamic_pass2_window_flank_bp(self.max_normal_tlen());
        let pad = MIN_UNPLACED_RETENTION_PAD_BP
            .max(u32::try_from(self.max_read_len).unwrap_or(MIN_UNPLACED_RETENTION_PAD_BP));
        let margin = flank.saturating_add(pad);
        let prune_cutoff = if safe_before_pos.is_some() {
            first_open_bucket_pos.unwrap_or(cut).saturating_sub(margin)
        } else {
            u32::MAX
        };

        if let Some(mut pending) = self.pending_unplaced_by_tid.remove(&tid) {
            let old_pending_bytes =
                pending_node_bytes.saturating_add(pending.capacity().saturating_mul(pair_bytes));
            self.sub_used_bytes(old_pending_bytes);

            let min_pending_pos = pending.iter().map(|&(p, _)| p).min().unwrap_or(u32::MAX);
            let mut raw_intervals: Vec<(u32, u32)> = Vec::new();
            if let Some(loci) = self.finalized_oea_by_tid.get(&tid) {
                for l in loci {
                    let hi = l.window_end.0.saturating_add(margin);
                    if hi >= min_pending_pos {
                        raw_intervals.push((l.window_start.0.saturating_sub(margin), hi));
                    }
                }
            }
            let merged_intervals = normalize_bed_intervals(&raw_intervals);

            let mut keep_pending: Vec<(u32, u64)> = Vec::new();
            let mut to_promote: Vec<u64> = Vec::new();
            for (pos, qh) in pending.drain(..) {
                if safe_before_pos.is_some() && pos >= prune_cutoff {
                    keep_pending.push((pos, qh));
                } else if !merged_intervals.is_empty()
                    && sorted_disjoint_contains(&merged_intervals, Pos1(pos))
                {
                    to_promote.push(qh);
                }
            }
            // Account `keep_pending` BEFORE promoting hashes so `promote_unplaced_hash` enforces
            // the remaining budget and `used_bytes <= max_bytes` holds unconditionally.
            if !keep_pending.is_empty() {
                keep_pending.sort_unstable();
                keep_pending.dedup();
                keep_pending.shrink_to_fit();
                let new_pending_bytes = pending_node_bytes
                    .saturating_add(keep_pending.capacity().saturating_mul(pair_bytes));
                if self.used_bytes.saturating_add(new_pending_bytes) > self.max_bytes {
                    let fit = self
                        .max_bytes
                        .saturating_sub(self.used_bytes.saturating_add(pending_node_bytes))
                        / pair_bytes.max(1);
                    let dropped = keep_pending.len().saturating_sub(fit);
                    keep_pending.truncate(fit);
                    keep_pending.shrink_to_fit();
                    if dropped > 0 {
                        self.overflowed = true;
                        self.dropped_unplaced_qname_hashes = self
                            .dropped_unplaced_qname_hashes
                            .saturating_add(dropped as u64);
                    }
                }
                if !keep_pending.is_empty() {
                    let final_pending_bytes = pending_node_bytes
                        .saturating_add(keep_pending.capacity().saturating_mul(pair_bytes));
                    if self.used_bytes.saturating_add(final_pending_bytes) <= self.max_bytes {
                        self.add_used_bytes(final_pending_bytes);
                        self.pending_unplaced_by_tid.insert(tid, keep_pending);
                    } else {
                        self.overflowed = true;
                        self.dropped_unplaced_qname_hashes = self
                            .dropped_unplaced_qname_hashes
                            .saturating_add(keep_pending.len() as u64);
                    }
                }
            }
            for qh in to_promote {
                self.promote_unplaced_hash(qh);
            }
        }
    }

    fn cap_finalized_bnd_storage(&mut self, tid1: u32) {
        let cluster_bytes = std::mem::size_of::<FinalizedBndCluster>();
        let node_bytes = std::mem::size_of::<u32>()
            .saturating_add(std::mem::size_of::<Vec<FinalizedBndCluster>>())
            .saturating_add(BTREE_NODE_OVERHEAD_BYTES);
        if let Some(vec) = self.finalized_bnd_by_tid1.get_mut(&tid1) {
            if vec.len() > MAX_PASS2_CLUSTERS_WGS {
                let old_cap = vec.capacity();
                vec.sort_by(|a, b| cmp_bnd_candidate(&a.cand, &b.cand));
                let mut dropped_loci: Vec<(u32, Pos1, Pos1)> = Vec::new();
                for d in vec.drain(MAX_PASS2_CLUSTERS_WGS..) {
                    let end = if d.cand.tid1 == d.cand.tid2 {
                        d.cand.bp1_est.max(d.cand.bp2_est)
                    } else {
                        d.cand.bp1_est
                    };
                    dropped_loci.push((d.cand.tid1, d.cand.bp1_est.min(end), end));
                }
                vec.sort_by_key(|fc| {
                    (
                        fc.cand.tid1,
                        fc.cand.bp1_est,
                        fc.cand.tid2,
                        fc.cand.bp2_est,
                        fc.cand.orient.orient_bits(),
                    )
                });
                vec.shrink_to_fit();
                let refunded = old_cap
                    .saturating_sub(vec.capacity())
                    .saturating_mul(cluster_bytes);
                self.sub_used_bytes(refunded);
                self.pre_dropped_bnd_clusters = self
                    .pre_dropped_bnd_clusters
                    .saturating_add(dropped_loci.len() as u64);
                for (dtid, lo, hi) in dropped_loci {
                    record_tid_example_locus(&mut self.pre_dropped_bnd_examples, dtid, lo, hi);
                }
            }
        }
        let total_bnd: usize = self.finalized_bnd_by_tid1.values().map(Vec::len).sum();
        if self.used_bytes > self.max_bytes {
            let old_map = std::mem::take(&mut self.finalized_bnd_by_tid1);
            let mut old_bytes = 0usize;
            let mut distinct_tids = 0usize;
            let mut all = Vec::with_capacity(total_bnd);
            for (_, vec) in old_map {
                distinct_tids = distinct_tids.saturating_add(1);
                old_bytes = old_bytes.saturating_add(
                    node_bytes.saturating_add(vec.capacity().saturating_mul(cluster_bytes)),
                );
                all.extend(vec);
            }
            self.sub_used_bytes(old_bytes);
            let avail_bytes = self.max_bytes.saturating_sub(self.used_bytes);
            let est_node_bytes = distinct_tids.saturating_mul(node_bytes);
            let mut cap =
                (avail_bytes.saturating_sub(est_node_bytes) / cluster_bytes.max(1)).min(all.len());
            loop {
                let mut dropped_examples: Vec<(u32, Pos1, Pos1)> = Vec::new();
                let (selected, dropped) = select_fair_share_by_tid(
                    all.clone(),
                    cap,
                    |fc| fc.cand.tid1,
                    |a, b| cmp_bnd_candidate(&a.cand, &b.cand),
                    |d| {
                        let end = if d.cand.tid1 == d.cand.tid2 {
                            d.cand.bp1_est.max(d.cand.bp2_est)
                        } else {
                            d.cand.bp1_est
                        };
                        dropped_examples.push((d.cand.tid1, d.cand.bp1_est.min(end), end));
                    },
                );
                let mut grouped: BTreeMap<u32, Vec<FinalizedBndCluster>> = BTreeMap::new();
                for fc in selected {
                    grouped.entry(fc.cand.tid1).or_default().push(fc);
                }
                let mut new_bytes = 0usize;
                for vec in grouped.values_mut() {
                    vec.sort_by_key(|fc| {
                        (
                            fc.cand.tid1,
                            fc.cand.bp1_est,
                            fc.cand.tid2,
                            fc.cand.bp2_est,
                            fc.cand.orient.orient_bits(),
                        )
                    });
                    vec.shrink_to_fit();
                    new_bytes = new_bytes.saturating_add(
                        node_bytes.saturating_add(vec.capacity().saturating_mul(cluster_bytes)),
                    );
                }
                if new_bytes <= avail_bytes || cap == 0 {
                    if dropped > 0 {
                        self.overflowed = true;
                    }
                    self.pre_dropped_bnd_clusters =
                        self.pre_dropped_bnd_clusters.saturating_add(dropped);
                    for (dtid, lo, hi) in dropped_examples {
                        record_tid_example_locus(&mut self.pre_dropped_bnd_examples, dtid, lo, hi);
                    }
                    self.finalized_bnd_by_tid1 = grouped;
                    if new_bytes > 0 {
                        self.add_used_bytes(new_bytes);
                    }
                    break;
                }
                let excess = new_bytes.saturating_sub(avail_bytes);
                let step = excess.div_ceil(cluster_bytes.max(1)).div_ceil(2).max(1);
                cap = cap.saturating_sub(step);
            }
        }
    }

    fn insert_finalized_bnd_clusters(&mut self, tid1: u32, mut clusters: Vec<FinalizedBndCluster>) {
        if clusters.is_empty() {
            return;
        }
        let cluster_bytes = std::mem::size_of::<FinalizedBndCluster>();
        let node_bytes = std::mem::size_of::<u32>()
            .saturating_add(std::mem::size_of::<Vec<FinalizedBndCluster>>())
            .saturating_add(BTREE_NODE_OVERHEAD_BYTES);
        for fc in &clusters {
            self.observed_bnd_tids.insert(fc.cand.tid1);
            self.observed_bnd_tids.insert(fc.cand.tid2);
        }
        if let Some(existing) = self.finalized_bnd_by_tid1.get_mut(&tid1) {
            let old_cap = existing.capacity();
            existing.extend(clusters);
            let added = existing
                .capacity()
                .saturating_sub(old_cap)
                .saturating_mul(cluster_bytes);
            self.add_used_bytes(added);
        } else {
            clusters.shrink_to_fit();
            let alloc =
                node_bytes.saturating_add(clusters.capacity().saturating_mul(cluster_bytes));
            self.add_used_bytes(alloc);
            self.finalized_bnd_by_tid1.insert(tid1, clusters);
        }
        self.cap_finalized_bnd_storage(tid1);
    }

    fn finalize_and_drop_partition_group(&mut self, keys: &[PartitionKey], save_mei_pockets: bool) {
        let partition_node_bytes = std::mem::size_of::<PartitionKey>()
            .saturating_add(std::mem::size_of::<Vec<PartitionEdge>>())
            .saturating_add(BTREE_NODE_OVERHEAD_BYTES);
        let edge_bytes = std::mem::size_of::<PartitionEdge>();
        let max_normal_tlen = self.max_normal_tlen();
        let radius = self.cluster_radius();
        let streaming_bed = self.streaming_bed_intervals.clone();
        let empty_bed = BTreeMap::new();
        let (norm_bed, unrestricted_bed) = match streaming_bed.as_deref() {
            Some(b) if !b.is_empty() => (b, false),
            _ => (&empty_bed, true),
        };

        let mut removed: Vec<(PartitionKey, Vec<PartitionEdge>)> = Vec::new();
        for &key in keys {
            if let Some(vec) = self.partitions.remove(&key) {
                self.total_edges = self.total_edges.saturating_sub(vec.len());
                let refund =
                    partition_node_bytes.saturating_add(vec.capacity().saturating_mul(edge_bytes));
                self.sub_used_bytes(refund);
                removed.push((key, vec));
            }
        }
        if removed.is_empty() {
            return;
        }

        if save_mei_pockets {
            let borrowed: Vec<(PartitionKey, &[PartitionEdge])> =
                removed.iter().map(|(k, v)| (*k, v.as_slice())).collect();
            for (mei_key, mut pocket_edges) in extract_mei_donor_pockets(&borrowed) {
                if let Some(existing) = self.mei_donor_edges.get_mut(&mei_key) {
                    let old_cap = existing.capacity();
                    let avail = self.max_bytes.saturating_sub(self.used_bytes);
                    let max_extra = avail / edge_bytes.max(1);
                    let mut delta_bytes = 0usize;
                    if max_extra > 0 {
                        let mut take = pocket_edges.len().min(max_extra);
                        let free_slots = old_cap.saturating_sub(existing.len());
                        if take > free_slots {
                            let need_grow = take.saturating_sub(free_slots);
                            existing.reserve_exact(need_grow);
                            let added = existing
                                .capacity()
                                .saturating_sub(old_cap)
                                .saturating_mul(edge_bytes);
                            if added > avail {
                                existing.shrink_to_fit();
                                let shrunk_added = existing
                                    .capacity()
                                    .saturating_sub(old_cap)
                                    .saturating_mul(edge_bytes);
                                delta_bytes = shrunk_added.min(avail);
                                take = existing.capacity().saturating_sub(existing.len()).min(take);
                            } else {
                                delta_bytes = added;
                            }
                        }
                        if take > 0 {
                            existing.extend(pocket_edges.drain(..take));
                        }
                    }
                    if delta_bytes > 0 {
                        self.add_used_bytes(delta_bytes);
                    }
                    if !pocket_edges.is_empty() {
                        self.overflowed = true;
                        self.dropped_edges =
                            self.dropped_edges.saturating_add(pocket_edges.len() as u64);
                    }
                } else {
                    let alloc = partition_node_bytes
                        .saturating_add(pocket_edges.capacity().saturating_mul(edge_bytes));
                    if self.used_bytes.saturating_add(alloc) <= self.max_bytes {
                        self.add_used_bytes(alloc);
                        self.mei_donor_edges.insert(mei_key, pocket_edges);
                    } else {
                        self.overflowed = true;
                        self.dropped_edges =
                            self.dropped_edges.saturating_add(pocket_edges.len() as u64);
                    }
                }
            }
        }

        for ((t1, t2, orient), vec) in removed {
            let finalized = finalize_partition_edges_to_clusters(
                t1,
                t2,
                orient,
                &vec,
                max_normal_tlen,
                radius,
                norm_bed,
                unrestricted_bed,
            );
            let mut by_tid1: BTreeMap<u32, Vec<FinalizedBndCluster>> = BTreeMap::new();
            for fc in finalized {
                if fc.bilateral_mq_ok || (self.allow_asym_anchor_mapq && fc.asym_anchor_eligible) {
                    by_tid1.entry(fc.cand.tid1).or_default().push(fc);
                }
            }
            for (c_tid1, cs) in by_tid1 {
                self.insert_finalized_bnd_clusters(c_tid1, cs);
            }
        }
    }

    /// Defense-in-depth post-Pass-1 flush finalizing any remaining open `oea_anchors`,
    /// `pending_unplaced_by_tid`, or `partitions` when streaming finalization is enabled.
    pub(crate) fn flush_remaining_streaming_state(&mut self) {
        if !self.streaming_finalize_enabled {
            return;
        }
        let mut remaining_tids: BTreeSet<u32> = BTreeSet::new();
        for &(t1, t2, _) in self.partitions.keys() {
            remaining_tids.insert(t1);
            remaining_tids.insert(t2);
        }
        for &(tid, _, _) in self.oea_anchors.keys() {
            remaining_tids.insert(tid);
        }
        for &tid in self.pending_unplaced_by_tid.keys() {
            remaining_tids.insert(tid);
        }
        for tid in remaining_tids {
            self.mark_contig_completed(tid);
        }
    }

    /// Marks `tid` completed (no further tiles will observe `tid`), eagerly finalizing OEA
    /// buckets, locus-filtered unplaced hashes, intra-chromosomal partitions, and completed
    /// inter-chromosomal partitions (preserving bilateral MEI donor pockets) when
    /// `streaming_finalize_enabled`, or running legacy PR-4 lossless compaction otherwise.
    pub(crate) fn mark_contig_completed(&mut self, tid: u32) {
        if self.streaming_finalize_enabled {
            self.finalize_oea_for_tid(tid, None);
            self.completed_tids.insert(tid);
            let intra_keys = [
                (tid, tid, BndOrientation::PlusMinus),
                (tid, tid, BndOrientation::MinusPlus),
                (tid, tid, BndOrientation::PlusPlus),
                (tid, tid, BndOrientation::MinusMinus),
            ];
            self.finalize_and_drop_partition_group(&intra_keys, false);
            let mut active_partners: BTreeSet<u32> = BTreeSet::new();
            for &(t1, t2, _) in self.partitions.keys() {
                if t1 == tid && t2 != tid && self.completed_tids.contains(&t2) {
                    active_partners.insert(t2);
                } else if t2 == tid && t1 != tid && self.completed_tids.contains(&t1) {
                    active_partners.insert(t1);
                }
            }
            for other_tid in active_partners {
                let (a, b) = if tid < other_tid {
                    (tid, other_tid)
                } else {
                    (other_tid, tid)
                };
                let pair_keys = [
                    (a, b, BndOrientation::PlusMinus),
                    (a, b, BndOrientation::MinusPlus),
                    (a, b, BndOrientation::PlusPlus),
                    (a, b, BndOrientation::MinusMinus),
                ];
                self.finalize_and_drop_partition_group(&pair_keys, true);
            }
            return;
        }
        self.compact_oea_for_tid(tid, None);
        self.completed_tids.insert(tid);
        for orient in ALL_BND_ORIENTS {
            self.compact_partition_group(&[(tid, tid, orient)], None);
        }
        let mut active_partners: BTreeSet<u32> = BTreeSet::new();
        for &(t1, t2, _) in self.partitions.keys() {
            if t1 == tid && t2 != tid && self.completed_tids.contains(&t2) {
                active_partners.insert(t2);
            } else if t2 == tid && t1 != tid && self.completed_tids.contains(&t1) {
                active_partners.insert(t1);
            }
        }
        for other_tid in active_partners {
            let (a, b) = if tid < other_tid {
                (tid, other_tid)
            } else {
                (other_tid, tid)
            };
            let pair_keys = [
                (a, b, BndOrientation::PlusMinus),
                (a, b, BndOrientation::MinusPlus),
                (a, b, BndOrientation::PlusPlus),
                (a, b, BndOrientation::MinusMinus),
            ];
            self.compact_partition_group(&pair_keys, None);
        }
    }

    /// Losslessly compacts dead singleton edges strictly upstream of
    /// `safe_before_pos - (65_536 + COMPACT_CELL_BP)` inside intra-chromosomal partitions on `tid`
    /// while keeping all edges at or past the boundary cutoff unconditionally.
    pub(crate) fn compact_intra_edges_before(&mut self, tid: u32, safe_before_pos: u32) {
        let edge_cut = safe_before_pos.saturating_sub(65_536u32.saturating_add(COMPACT_CELL_BP));
        if edge_cut == 0 {
            return;
        }
        for orient in ALL_BND_ORIENTS {
            self.compact_partition_group(&[(tid, tid, orient)], Some(edge_cut));
        }
    }

    /// Clusters retained Pass 1 edges by `(tid1, tid2, orient)` within
    /// `cluster_radius = max_normal_tlen.clamp(500, 1_500)`, deduplicates R1+R2+supplementary
    /// fragments by `qname_hash`, evaluates BED membership (`bp1_in_bed`, `bp2_in_bed`; empty
    /// `bed_intervals` denotes an unrestricted whole-genome run where both flags are `true`),
    /// applies the Pass 2 admission gate
    /// `tumor_sr >= 2 || tumor_dp >= 3 || (tumor_sr >= 1 && tumor_dp >= 2)` with
    /// `mean_mapq1 >= 10.0 && mean_mapq2 >= 10.0`, and caps output deterministically at
    /// `effective_pass2_cluster_cap` (`8,192..=32,768`) in canonical genomic order.
    #[must_use]
    pub fn finalize_clusters(
        &self,
        bed_intervals: &BTreeMap<u32, Vec<(u32, u32)>>,
    ) -> Vec<BndClusterCandidate> {
        self.finalize_clusters_with_mode(bed_intervals, true)
    }

    /// Clusters retained Pass 1 edges with optional asymmetric high-MAPQ anchor admission
    /// (`allow_asym_anchor_mapq = true` for paired somatic runs where `normal_sr == 0 && normal_dp == 0`
    /// is measured against a Matched Normal BAM, and `false` for single-sample runs).
    #[must_use]
    pub(crate) fn finalize_clusters_with_mode(
        &self,
        bed_intervals: &BTreeMap<u32, Vec<(u32, u32)>>,
        allow_asym_anchor_mapq: bool,
    ) -> Vec<BndClusterCandidate> {
        self.finalize_clusters_with_mode_and_caps(
            bed_intervals,
            allow_asym_anchor_mapq,
            |_, _, _| {},
        )
        .0
    }

    pub(crate) fn finalize_clusters_with_mode_and_caps(
        &self,
        bed_intervals: &BTreeMap<u32, Vec<(u32, u32)>>,
        allow_asym_anchor_mapq: bool,
        mut on_capped_cluster: impl FnMut(u32, Pos1, Pos1),
    ) -> (Vec<BndClusterCandidate>, u64) {
        if self.partitions.is_empty()
            && self.finalized_bnd_by_tid1.is_empty()
            && self.pre_dropped_bnd_clusters == 0
        {
            return (Vec::new(), 0);
        }
        debug_assert!(
            !self.streaming_finalize_enabled
                || allow_asym_anchor_mapq == self.allow_asym_anchor_mapq,
            "streaming finalization allow_asym_anchor_mapq ({}) must match finalize mode ({allow_asym_anchor_mapq})",
            self.allow_asym_anchor_mapq
        );
        let max_normal_tlen = self.max_normal_tlen();
        let radius = self.cluster_radius();
        let unrestricted_bed = bed_intervals.is_empty();
        let normalized_bed: BTreeMap<u32, Vec<(u32, u32)>> = if unrestricted_bed {
            BTreeMap::new()
        } else {
            bed_intervals
                .iter()
                .map(|(&tid, ivs)| (tid, normalize_bed_intervals(ivs)))
                .collect()
        };

        let mut admitted: Vec<BndClusterCandidate> = Vec::new();

        for finalized in self.finalized_bnd_by_tid1.values() {
            for fc in finalized {
                if !(fc.bilateral_mq_ok || allow_asym_anchor_mapq && fc.asym_anchor_eligible) {
                    continue;
                }
                let mut cand = fc.cand.clone();
                if unrestricted_bed {
                    cand.bp1_in_bed = true;
                    cand.bp2_in_bed = true;
                } else {
                    cand.bp1_in_bed = normalized_bed
                        .get(&cand.tid1)
                        .is_some_and(|ivs| sorted_disjoint_contains(ivs, cand.bp1_est));
                    cand.bp2_in_bed = normalized_bed
                        .get(&cand.tid2)
                        .is_some_and(|ivs| sorted_disjoint_contains(ivs, cand.bp2_est));
                }
                admitted.push(cand);
            }
        }

        for (&(tid1, tid2, part_orient), raw_edges) in &self.partitions {
            let finalized = finalize_partition_edges_to_clusters(
                tid1,
                tid2,
                part_orient,
                raw_edges,
                max_normal_tlen,
                radius,
                &normalized_bed,
                unrestricted_bed,
            );
            for fc in finalized {
                if fc.bilateral_mq_ok || (allow_asym_anchor_mapq && fc.asym_anchor_eligible) {
                    admitted.push(fc.cand);
                }
            }
        }

        let mut distinct_tids: BTreeSet<u32> = self.observed_bnd_tids.clone();
        for c in &admitted {
            distinct_tids.insert(c.tid1);
            distinct_tids.insert(c.tid2);
        }
        let cluster_cap = effective_pass2_cluster_cap(distinct_tids.len());
        let mut dropped_clusters = self.pre_dropped_bnd_clusters;
        for (&tid, locs) in &self.pre_dropped_bnd_examples {
            for &(lo, hi) in locs {
                on_capped_cluster(tid, lo, hi);
            }
        }
        if admitted.len() > cluster_cap {
            let (selected, dropped) = select_fair_share_by_tid(
                admitted,
                cluster_cap,
                |c| c.tid1,
                cmp_bnd_candidate,
                |dropped| {
                    let end = if dropped.tid1 == dropped.tid2 {
                        dropped.bp1_est.max(dropped.bp2_est)
                    } else {
                        dropped.bp1_est
                    };
                    on_capped_cluster(dropped.tid1, dropped.bp1_est.min(end), end);
                },
            );
            admitted = selected;
            dropped_clusters = dropped_clusters.saturating_add(dropped);
        }

        admitted.sort_by_key(|c| (c.tid1, c.bp1_est, c.tid2, c.bp2_est, c.orient.orient_bits()));
        (admitted, dropped_clusters)
    }

    /// Assembles candidate `SvMode::Full` bilateral and clip-anchored `<INS>` loci from retained
    /// [`OeaAnchorBucket`]s across contigs, capped deterministically at
    /// `effective_pass2_cluster_cap` (`8,192..=32,768`).
    #[must_use]
    pub fn collect_oea_ins_loci(&self) -> Vec<OeaInsLocus> {
        self.collect_oea_ins_loci_with_caps(|_, _, _| {}).0
    }

    pub(crate) fn collect_oea_ins_loci_with_caps(
        &self,
        mut on_capped_locus: impl FnMut(u32, Pos1, Pos1),
    ) -> (Vec<OeaInsLocus>, u64) {
        if self.oea_anchors.is_empty()
            && self.finalized_oea_by_tid.is_empty()
            && self.pre_dropped_oea_loci == 0
        {
            return (Vec::new(), 0);
        }
        let radius = self.cluster_radius();
        let merge_gap_bins = (radius / OEA_ANCHOR_BIN_BP).max(2);

        let mut loci: Vec<OeaInsLocus> = Vec::new();
        for finalized in self.finalized_oea_by_tid.values() {
            loci.extend(finalized.iter().copied());
        }

        let mut by_tid: BTreeMap<u32, Vec<OeaAnchorBucket>> = BTreeMap::new();
        for &bucket in self.oea_anchors.values() {
            by_tid.entry(bucket.tid).or_default().push(bucket);
        }

        for (tid, mut buckets) in by_tid {
            buckets.sort_unstable_by_key(|b| (b.bin_pos.0, b.is_rev));

            // Group nearby bins within `merge_gap_bins * OEA_ANCHOR_BIN_BP` into candidate windows.
            let max_gap_bp = merge_gap_bins.saturating_mul(OEA_ANCHOR_BIN_BP);
            let mut group_start = 0usize;
            while group_start < buckets.len() {
                let mut group_end = group_start + 1;
                while let (Some(prev), Some(cur)) = (
                    buckets.get(group_end.saturating_sub(1)),
                    buckets.get(group_end),
                ) {
                    if cur.bin_pos.0.saturating_sub(prev.bin_pos.0) <= max_gap_bp {
                        group_end += 1;
                    } else {
                        break;
                    }
                }
                if let Some(slice) = buckets.get(group_start..group_end) {
                    if let Some(locus) = build_oea_ins_locus(tid, slice, radius) {
                        loci.push(locus);
                    }
                }
                group_start = group_end;
            }
        }

        let mut distinct_tids: BTreeSet<u32> = self.observed_oea_tids.clone();
        for l in &loci {
            distinct_tids.insert(l.tid);
        }
        let locus_cap = effective_pass2_cluster_cap(distinct_tids.len());
        let mut dropped_loci = self.pre_dropped_oea_loci;
        for (&tid, locs) in &self.pre_dropped_oea_examples {
            for &(lo, hi) in locs {
                on_capped_locus(tid, lo, hi);
            }
        }
        if loci.len() > locus_cap {
            let (selected, dropped) = select_fair_share_by_tid(
                loci,
                locus_cap,
                |l| l.tid,
                cmp_oea_locus,
                |dropped| {
                    let lo = dropped.window_start.min(dropped.pos_est);
                    let hi = dropped.window_end.max(dropped.pos_est);
                    on_capped_locus(dropped.tid, lo, hi);
                },
            );
            loci = selected;
            dropped_loci = dropped_loci.saturating_add(dropped);
        }
        loci.sort_by_key(|l| (l.tid, l.pos_est));
        (loci, dropped_loci)
    }

    /// Estimates a bounded templated mobile-element donor span (`100..=10,000 bp`) for a collapsed
    /// MEI TSD interval `[target_lo, target_hi]` on `target_tid` from retained Pass 1 Tumor edges
    /// when both target TSD flanks (`R` and `L`, `>= 3` distinct molecules each) link to opposing
    /// clip orientations within a single un-rearranged donor interval (`<= 2,500 bp` single-linkage gap).
    #[must_use]
    pub(crate) fn estimate_mei_donor_span(
        &self,
        target_tid: u32,
        target_lo: u32,
        target_hi: u32,
        intra_chr_bp_by_tid: &BTreeMap<u32, Vec<u32>>,
        is_somatic: bool,
    ) -> Option<i32> {
        #[derive(Clone, Copy)]
        struct DonorObs {
            d_pos: u32,
            t_clip_right: bool,
            d_clip_right: bool,
            is_sr: bool,
            qname_hash: u64,
        }

        let hi_norm = target_hi.max(target_lo);
        let mut tumor_by_donor: BTreeMap<u32, Vec<DonorObs>> = BTreeMap::new();
        let mut normal_by_donor: BTreeMap<u32, Vec<(u32, u64)>> = BTreeMap::new();

        for (&(tid1, tid2, part_orient), raw_edges) in
            self.partitions.iter().chain(self.mei_donor_edges.iter())
        {
            if tid1 == tid2 || (tid1 != target_tid && tid2 != target_tid) {
                continue;
            }
            let target_is_1 = tid1 == target_tid;
            let donor_tid = if target_is_1 { tid2 } else { tid1 };
            let (t_clip_right, d_clip_right) = if target_is_1 {
                (
                    part_orient.bp1_clip_is_right(),
                    part_orient.bp2_clip_is_right(),
                )
            } else {
                (
                    part_orient.bp2_clip_is_right(),
                    part_orient.bp1_clip_is_right(),
                )
            };

            for edge in raw_edges {
                let (t_pos, d_pos) = if target_is_1 {
                    (edge.pos1, edge.pos2)
                } else {
                    (edge.pos2, edge.pos1)
                };
                let near_target = if edge.is_sr() {
                    t_pos >= target_lo.saturating_sub(MEI_TARGET_SR_TOL_BP)
                        && t_pos <= hi_norm.saturating_add(MEI_TARGET_SR_TOL_BP)
                } else if t_clip_right {
                    t_pos >= target_lo.saturating_sub(MEI_TARGET_DP_REACH_BP)
                        && t_pos <= hi_norm.saturating_add(MEI_TARGET_SR_TOL_BP)
                } else {
                    t_pos >= target_lo.saturating_sub(MEI_TARGET_SR_TOL_BP)
                        && t_pos <= hi_norm.saturating_add(MEI_TARGET_DP_REACH_BP)
                };
                if !near_target {
                    continue;
                }
                if edge.is_tumor() {
                    tumor_by_donor.entry(donor_tid).or_default().push(DonorObs {
                        d_pos,
                        t_clip_right,
                        d_clip_right,
                        is_sr: edge.is_sr(),
                        qname_hash: edge.qname_hash,
                    });
                } else if is_somatic {
                    normal_by_donor
                        .entry(donor_tid)
                        .or_default()
                        .push((d_pos, edge.qname_hash));
                }
            }
        }

        let mut best: Option<(usize, usize, u32)> = None;

        for (donor_tid, mut obs) in tumor_by_donor {
            obs.sort_unstable_by_key(|o| (o.d_pos, o.qname_hash));
            let mut c_start = 0usize;
            while c_start < obs.len() {
                let mut c_end = c_start.saturating_add(1);
                while let (Some(prev), Some(cur)) =
                    (obs.get(c_end.saturating_sub(1)), obs.get(c_end))
                {
                    if cur.d_pos.saturating_sub(prev.d_pos) <= MAX_MEI_DONOR_CLUSTER_GAP_BP {
                        c_end = c_end.saturating_add(1);
                    } else {
                        break;
                    }
                }
                if let Some(slice) = obs.get(c_start..c_end) {
                    let mut r_qhs = BTreeSet::new();
                    let mut l_qhs = BTreeSet::new();
                    let mut all_qhs = BTreeSet::new();
                    let mut sr_qhs = BTreeSet::new();
                    let mut r_has_d_left = false;
                    let mut r_has_d_right = false;
                    let mut l_has_d_left = false;
                    let mut l_has_d_right = false;
                    let mut min_d = u32::MAX;
                    let mut max_d = 0u32;
                    let mut d_left_min: Option<u32> = None;
                    let mut d_right_max: Option<u32> = None;
                    let mut sr_d_left_min: Option<u32> = None;
                    let mut sr_d_right_max: Option<u32> = None;

                    for o in slice {
                        min_d = min_d.min(o.d_pos);
                        max_d = max_d.max(o.d_pos);
                        all_qhs.insert(o.qname_hash);
                        if o.d_clip_right {
                            d_right_max = Some(d_right_max.map_or(o.d_pos, |c| c.max(o.d_pos)));
                        } else {
                            d_left_min = Some(d_left_min.map_or(o.d_pos, |c| c.min(o.d_pos)));
                        }
                        if o.is_sr {
                            sr_qhs.insert(o.qname_hash);
                            if o.d_clip_right {
                                sr_d_right_max =
                                    Some(sr_d_right_max.map_or(o.d_pos, |c| c.max(o.d_pos)));
                            } else {
                                sr_d_left_min =
                                    Some(sr_d_left_min.map_or(o.d_pos, |c| c.min(o.d_pos)));
                            }
                        }
                        if o.t_clip_right {
                            r_qhs.insert(o.qname_hash);
                            if o.d_clip_right {
                                r_has_d_right = true;
                            } else {
                                r_has_d_left = true;
                            }
                        } else {
                            l_qhs.insert(o.qname_hash);
                            if o.d_clip_right {
                                l_has_d_right = true;
                            } else {
                                l_has_d_left = true;
                            }
                        }
                    }

                    let opposing_donor_orients =
                        (r_has_d_left && l_has_d_right) || (r_has_d_right && l_has_d_left);
                    if r_qhs.len() >= MIN_MEI_DONOR_SIDE_MOLS
                        && l_qhs.len() >= MIN_MEI_DONOR_SIDE_MOLS
                        && opposing_donor_orients
                        && min_d <= max_d
                    {
                        let Some((dl, dr)) =
                            d_left_min.zip(d_right_max).filter(|&(dl, dr)| dr > dl)
                        else {
                            c_start = c_end;
                            continue;
                        };
                        let (eff_lo, eff_hi) = match (sr_d_left_min, sr_d_right_max) {
                            (Some(s_lo), Some(s_hi)) => {
                                if s_hi <= s_lo {
                                    c_start = c_end;
                                    continue;
                                }
                                (s_lo, s_hi)
                            }
                            (Some(s_lo), None) => {
                                if dr <= s_lo {
                                    c_start = c_end;
                                    continue;
                                }
                                (s_lo, dr)
                            }
                            (None, Some(s_hi)) => {
                                if s_hi <= dl {
                                    c_start = c_end;
                                    continue;
                                }
                                (dl, s_hi)
                            }
                            (None, None) => (dl, dr),
                        };
                        let d_span = eff_hi.saturating_sub(eff_lo);
                        if (MIN_MEI_DONOR_SPAN_EST_BP..=MAX_MEI_DONOR_SPAN_EST_BP).contains(&d_span)
                        {
                            let donor_rearranged =
                                intra_chr_bp_by_tid.get(&donor_tid).is_some_and(|bps| {
                                    let g_lo =
                                        eff_lo.saturating_sub(MEI_DONOR_REARRANGEMENT_GUARD_BP);
                                    let g_hi =
                                        eff_hi.saturating_add(MEI_DONOR_REARRANGEMENT_GUARD_BP);
                                    bps.iter().any(|&bp| bp >= g_lo && bp <= g_hi)
                                });
                            let normal_clean = !is_somatic
                                || normal_by_donor.get(&donor_tid).is_none_or(|n_obs| {
                                    let n_lo = eff_lo.saturating_sub(MEI_TARGET_DP_REACH_BP);
                                    let n_hi = eff_hi.saturating_add(MEI_TARGET_DP_REACH_BP);
                                    let mut n_qhs = BTreeSet::new();
                                    for &(np, nqh) in n_obs {
                                        if np >= n_lo && np <= n_hi {
                                            n_qhs.insert(nqh);
                                            if n_qhs.len() >= 2 {
                                                return false;
                                            }
                                        }
                                    }
                                    true
                                });
                            if !donor_rearranged && normal_clean {
                                let rank = (all_qhs.len(), sr_qhs.len(), d_span);
                                if best.is_none_or(|cur| rank > cur) {
                                    best = Some(rank);
                                }
                            }
                        }
                    }
                }
                c_start = c_end;
            }
        }

        best.and_then(|(_, _, span)| i32::try_from(span).ok())
    }
}

fn build_oea_ins_locus(tid: u32, buckets: &[OeaAnchorBucket], radius: u32) -> Option<OeaInsLocus> {
    let mut tumor_fwd_count = 0u32;
    let mut tumor_rev_count = 0u32;
    let mut normal_fwd_count = 0u32;
    let mut normal_rev_count = 0u32;
    let mut tumor_clipped_count = 0u32;
    let mut max_mapq = 0u8;
    let mut fwd_inner_max: Option<u32> = None;
    let mut rev_inner_min: Option<u32> = None;
    let mut win_start = u32::MAX;
    let mut win_end = 1u32;

    for b in buckets {
        win_start = win_start.min(b.bin_pos.0);
        win_end = win_end.max(
            b.bin_pos
                .0
                .saturating_add(OEA_ANCHOR_BIN_BP.saturating_sub(1)),
        );
        if b.tumor_count > 0 {
            max_mapq = max_mapq.max(b.max_mapq);
        }
        tumor_clipped_count = tumor_clipped_count.saturating_add(b.tumor_clipped_count);
        if b.is_rev {
            tumor_rev_count = tumor_rev_count.saturating_add(b.tumor_count);
            normal_rev_count = normal_rev_count.saturating_add(b.normal_count);
            if b.tumor_count > 0 {
                rev_inner_min =
                    Some(rev_inner_min.map_or(b.inner_pos_est.0, |c| c.min(b.inner_pos_est.0)));
            }
        } else {
            tumor_fwd_count = tumor_fwd_count.saturating_add(b.tumor_count);
            normal_fwd_count = normal_fwd_count.saturating_add(b.normal_count);
            if b.tumor_count > 0 {
                fwd_inner_max =
                    Some(fwd_inner_max.map_or(b.inner_pos_est.0, |c| c.max(b.inner_pos_est.0)));
            }
        }
    }

    if max_mapq < MIN_TLEN_HIST_MAPQ {
        return None;
    }

    // Convergent bilateral geometry check: upstream `+` anchors sit at or upstream of downstream
    // `-` anchors (allowing up to `64 bp` target-site duplication overlap) within `2 * radius`.
    let valid_bilateral = match (fwd_inner_max, rev_inner_min) {
        (Some(f_pos), Some(r_pos)) => {
            tumor_fwd_count >= 2
                && tumor_rev_count >= 2
                && r_pos.saturating_add(64) >= f_pos
                && r_pos.saturating_sub(f_pos) <= radius.saturating_mul(2)
        }
        _ => false,
    };
    let valid_clip_anchored =
        (tumor_fwd_count.saturating_add(tumor_rev_count) >= 3) && tumor_clipped_count >= 1;

    if !valid_bilateral && !valid_clip_anchored {
        return None;
    }

    let pos_est_u32 = match (fwd_inner_max, rev_inner_min) {
        (Some(f_pos), Some(r_pos)) if valid_bilateral => {
            u32::try_from((u64::from(f_pos) + u64::from(r_pos)) / 2).unwrap_or(f_pos)
        }
        (Some(f_pos), _) if tumor_fwd_count >= tumor_rev_count => f_pos,
        (_, Some(r_pos)) => r_pos,
        (Some(f_pos), None) => f_pos,
        (None, None) => return None,
    };

    Some(OeaInsLocus {
        tid,
        pos_est: Pos1(pos_est_u32.max(1)),
        window_start: Pos1(win_start.max(1)),
        window_end: Pos1(win_end.max(win_start.max(1))),
        tumor_fwd_count,
        tumor_rev_count,
        normal_fwd_count,
        normal_rev_count,
        tumor_clipped_count,
        max_mapq,
        is_bilateral: valid_bilateral,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::bam::ConsensusBaseScratch;

    fn tid_for_hg008_chr(chr: &str) -> Option<u32> {
        match chr {
            "chr1" => Some(0),
            "chr2" => Some(1),
            "chr3" => Some(2),
            "chr5" => Some(4),
            "chr6" => Some(5),
            "chr11" => Some(10),
            "chr13" => Some(12),
            "chr18" => Some(17),
            "chr20" => Some(19),
            _ => None,
        }
    }

    fn parse_test_cigar(cigar_str: &str) -> Vec<(u32, CigarKind)> {
        let mut out = Vec::new();
        let bytes = cigar_str.as_bytes();
        let mut idx = 0usize;
        while idx < bytes.len() {
            let start = idx;
            while idx < bytes.len() && bytes[idx].is_ascii_digit() {
                idx += 1;
            }
            let len: u32 = cigar_str[start..idx].parse().unwrap();
            let kind = match bytes[idx] {
                b'M' => CigarKind::Match,
                b'=' => CigarKind::SequenceMatch,
                b'X' => CigarKind::SequenceMismatch,
                b'I' => CigarKind::Insertion,
                b'D' => CigarKind::Deletion,
                b'N' => CigarKind::Skip,
                b'S' => CigarKind::SoftClip,
                b'H' => CigarKind::HardClip,
                b'P' => CigarKind::Pad,
                other => panic!("unexpected CIGAR op {other}"),
            };
            idx += 1;
            out.push((len, kind));
        }
        out
    }

    #[allow(clippy::too_many_arguments)]
    fn make_verbatim_sam_record(
        qname: &str,
        flags: u16,
        rname: &str,
        pos1: u32,
        end1: u32,
        mapq: u8,
        cigar_str: &str,
        rnext: Option<&str>,
        pnext1: Option<u32>,
        tlen: i32,
        seq: &[u8],
        qual: &[u8],
        sa: Option<&str>,
        mc: Option<&str>,
        mq: Option<u8>,
    ) -> SamRecord {
        SamRecord {
            name: qname.as_bytes().to_vec(),
            flags,
            reference_name: Some(rname.to_string()),
            alignment_start: Some(Pos1(pos1)),
            alignment_end: Some(Pos1(end1)),
            mapping_quality: Some(mapq),
            cigar: parse_test_cigar(cigar_str),
            sequence: seq.to_vec(),
            quality_scores: qual.to_vec(),
            mate_reference_name: rnext.map(str::to_string),
            mate_alignment_start: pnext1.map(Pos1),
            template_length: tlen,
            nm: Some(0),
            sa: sa.map(str::to_string),
            mc: mc.map(str::to_string),
            mq,
            consensus_depth: None,
            duplex_both_strands: false,
            consensus_mol_id: None,
            consensus_bases: ConsensusBaseScratch::default(),
            hp: None,
            ps: None,
            mm: None,
            ml: None,
            platform: None,
        }
    }

    /// Real-data provenance:
    /// Verifies [`BndOrientation`] algebraic laws and VCFv4.2/v4.3 `ALT` formatting against
    /// verbatim `HG008` `SV_1` (`t]p]`), `SV_26`/`SV_54` (`t[p[`), `SV_93`/`SV_177` (`]p]t`),
    /// and `SV_8`/`SV_136` (`[p[t`) from `scratch/m0/m0_bnd_ont.json`.
    #[test]
    fn bnd_orientation_table_reciprocals_vcf_alt_and_canonical_pair_key_match_m0_hg008() {
        use BndOrientation::{MinusMinus, MinusPlus, PlusMinus, PlusPlus};

        // 1. DP strand mapping + reciprocal symmetry (`from_dp_strands(s1, s2).reciprocal() == from_dp_strands(s2, s1)`).
        assert_eq!(BndOrientation::from_dp_strands(false, true), PlusMinus);
        assert_eq!(BndOrientation::from_dp_strands(true, false), MinusPlus);
        assert_eq!(BndOrientation::from_dp_strands(false, false), PlusPlus);
        assert_eq!(BndOrientation::from_dp_strands(true, true), MinusMinus);

        for s1 in [false, true] {
            for s2 in [false, true] {
                let o = BndOrientation::from_dp_strands(s1, s2);
                assert_eq!(o.reciprocal(), BndOrientation::from_dp_strands(s2, s1));
                assert_eq!(o.reciprocal().reciprocal(), o);
                assert_eq!(BndOrientation::from_orient_bits(o.orient_bits()), Some(o));
            }
        }
        assert_eq!(BndOrientation::from_orient_bits(4), None);

        // 2. SA clip mapping across all 8 triples (`4` valid chimeric, `4` invalid same-half).
        assert_eq!(
            BndOrientation::from_sa_clips(true, false, true),
            Some(PlusMinus)
        );
        assert_eq!(
            BndOrientation::from_sa_clips(false, true, true),
            Some(MinusPlus)
        );
        assert_eq!(
            BndOrientation::from_sa_clips(true, true, false),
            Some(PlusPlus)
        );
        assert_eq!(
            BndOrientation::from_sa_clips(false, false, false),
            Some(MinusMinus)
        );
        for invalid in [
            (true, true, true),
            (false, false, true),
            (true, false, false),
            (false, true, false),
        ] {
            assert_eq!(
                BndOrientation::from_sa_clips(invalid.0, invalid.1, invalid.2),
                None
            );
        }

        for o in [PlusMinus, MinusPlus, PlusPlus, MinusMinus] {
            assert_eq!(
                BndOrientation::from_sa_clips(
                    o.bp1_clip_is_right(),
                    o.bp2_clip_is_right(),
                    o.sa_same_strand()
                ),
                Some(o)
            );
            assert_eq!(o.reciprocal().bp1_clip_is_right(), o.bp2_clip_is_right());
            assert_eq!(o.reciprocal().bp2_clip_is_right(), o.bp1_clip_is_right());
        }

        // 3. Verbatim HG008 VCFv4.2/v4.3 `ALT` strings across all 4 orientations (blunt + non-templated insertions).
        // SV_1 (`t]p]`): chr1:23272628 G -> G]chr5:52747359]
        assert_eq!(
            PlusPlus.format_vcf_alt(b'G', "chr5", Pos1(52_747_359)),
            "G]chr5:52747359]"
        );
        assert_eq!(PlusPlus.bracket_label(), "t]p]");

        // SV_54 (`t[p[` blunt) & SV_26 (`t[p[` with 1 bp `T` insertion):
        assert_eq!(
            PlusMinus.format_vcf_alt(b'T', "chr11", Pos1(125_661_474)),
            "T[chr11:125661474["
        );
        assert_eq!(
            PlusMinus.format_vcf_alt_with_ins(b'T', b"T", "chr11", Pos1(68_233_078)),
            "TT[chr11:68233078["
        );
        assert_eq!(PlusMinus.bracket_label(), "t[p[");

        // SV_177 (`]p]t` blunt) & SV_93 (`]p]t` with 1 bp `T` insertion before anchor `A`):
        assert_eq!(
            MinusPlus.format_vcf_alt(b'G', "chr6", Pos1(157_972_793)),
            "]chr6:157972793]G"
        );
        assert_eq!(
            MinusPlus.format_vcf_alt_with_ins(b'A', b"T", "chr3", Pos1(192_188_390)),
            "]chr3:192188390]TA"
        );
        assert_eq!(MinusPlus.bracket_label(), "]p]t");

        // SV_136 (`[p[t` blunt) & SV_8 (`[p[t` with 6 bp `ATGAGG` insertion before anchor `C`):
        assert_eq!(
            MinusMinus.format_vcf_alt(b'T', "chr20", Pos1(25_499_120)),
            "[chr20:25499120[T"
        );
        assert_eq!(
            MinusMinus.format_vcf_alt_with_ins(b'C', b"ATGAGG", "chr2", Pos1(80_401_784)),
            "[chr2:80401784[ATGAGGC"
        );
        assert_eq!(MinusMinus.bracket_label(), "[p[t");

        // 4. `canonical_pair_key` exact symmetry on SV_26 <-> SV_93, SV_54 <-> SV_177, SV_8, and zero-span tie.
        let k_sv26 = BndOrientation::canonical_pair_key(
            2,
            Pos1(192_188_390),
            10,
            Pos1(68_233_078),
            PlusMinus,
        );
        let k_sv93 = BndOrientation::canonical_pair_key(
            10,
            Pos1(68_233_078),
            2,
            Pos1(192_188_390),
            MinusPlus,
        );
        assert_eq!(k_sv26, k_sv93);
        assert_eq!(
            k_sv26,
            (2, Pos1(192_188_390), 10, Pos1(68_233_078), PlusMinus)
        );

        let k_same_pm =
            BndOrientation::canonical_pair_key(1, Pos1(80_401_505), 1, Pos1(80_401_505), PlusMinus);
        let k_same_mp =
            BndOrientation::canonical_pair_key(1, Pos1(80_401_505), 1, Pos1(80_401_505), MinusPlus);
        assert_eq!(k_same_pm, k_same_mp);
        assert_eq!(k_same_pm.4, PlusMinus);
    }

    /// Real-data provenance:
    /// Verbatim `HG008` (`C03-D1_HG008_T_195x.cram`, `scratch/m0/m0_bnd_ont.json`) discordant-pair
    /// and `SA:Z:` split-read tuples across ALL 4 VCFv4.2/v4.3 `BND` orientations:
    /// - `PlusPlus` (`t]p]`): `SV_1` (`chr1:23272628 <-> chr5:52747359`)
    /// - `MinusPlus` (`]p]t`) / `PlusMinus` (`t[p[`): reciprocal mate pairs `SV_26 <-> SV_93`
    ///   (`chr3:192188390 <-> chr11:68233078`) and `SV_54 <-> SV_177` (`chr6:157972793 <-> chr11:125661474`)
    /// - `MinusMinus` (`[p[t`): intra-chromosomal `SV_8` (`chr2:80401505 <-> chr2:80401784`, `279 bp`)
    ///   and inter-chromosomal `SV_136` (`chr18:21493610 <-> chr20:25499120`).
    ///
    /// Also verifies R1+R2+supplementary `qname_hash` deduplication and `Tiled == Untiled` equivalence.
    #[test]
    fn hg008_verbatim_all_four_orientations_cluster_and_dedup_r1_r2_supplementary() {
        // Verbatim SV_1 (`t]p]`, chr1:23272628 <-> chr5:52747359) DP + SR primary + supplementary:
        let sv1_records = [
            make_verbatim_sam_record(
                "A00593:751:HVWWFDSX7:2:1352:30743:27461",
                65,
                "chr1",
                23_272_491,
                23_272_628,
                60,
                "138M13S",
                Some("chr5"),
                Some(52_747_078),
                0,
                b"CTGATGGTCAGTGATGTTGAGCACCTTTTCGTGTATCTGTTGGCCATTTGTACAACTTCTTTTCAGAAATGTCTACTCAGATCTTTTGTCCATTTTTAAATTGGATTATTAGATTTTTTTCCTATTGAGTTGTCTGAGATTACAATCTTAT",
                b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFF,FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF",
                None,
                Some("151M"),
                None,
            ),
            make_verbatim_sam_record(
                "A00593:751:HVWWFDSX7:2:1352:30743:27461",
                129,
                "chr5",
                52_747_078,
                52_747_228,
                60,
                "151M",
                Some("chr1"),
                Some(23_272_491),
                0,
                b"AATCTTCGCAAAGAGTGGGATTATAAATACTCAAAACCCACTCACCACATATGTGCTGTGAAACAACCCCTCCTTCTGCTGTCAGAGAACAAACTAAAAGCTCTCCTAAGACAAAAGAACCAAAAGAGCCTGGATACTCTTTAGAAACTGG",
                b"F:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFF:FFFFFFF:FFFFF:FFFFFFFFFFFFFFFFFFF:FFF:FFFFFFFFFFFFF::FFFF:",
                None,
                Some("138M13S"),
                None,
            ),
            make_verbatim_sam_record(
                "A00433:815:HM22JDSX7:2:2443:14172:1611",
                65,
                "chr1",
                23_272_477,
                23_272_627,
                60,
                "151M",
                Some("chr5"),
                Some(52_747_150),
                0,
                b"TGATTTGCATTTCTCTGATGGTCAGTGATGTTGAGCACCTTTTCGTGTATCTGTTGGCCATTTGTACAACTTCTTTTCAGAAATGTCTACTCAGATCTTTTGTCCATTTTTAAATTGGATTATTAGATTTTTTTCCTATTGAGTTGTCTGA",
                b"FFFFFFFFFFFFFFFF:FF:FFFF:FFFFFFF:F:FFF,,F,FF,F:F:FF,FFFFFF:FF:,FFFFFFF,FFF:FFFFFFFFFFFFFFFFF:,FFF::FFFFFFF,,:FFFFF,FFFF:FFFF:FFF:F,,FFF:F:FFFFFF,FFFFFF",
                None,
                Some("151M"),
                None,
            ),
            make_verbatim_sam_record(
                "A00433:815:HM22JDSX7:2:2443:14172:1611",
                129,
                "chr5",
                52_747_150,
                52_747_300,
                60,
                "151M",
                Some("chr1"),
                Some(23_272_477),
                0,
                b"CTTCTGCTGTCAGAGAACAAACTAAAAGCTCTCCTAAGACAAAAGAACCAAAAGAGCCTGGATACTCTTTAGAAACTGGAAAGGAAAAGATAACCTTAGAACTAAGCATGCGTTAATATTTCAATACATTTTCACTATACCAATTTCCAAC",
                b"FFFFFFFFFFFFF:FFFFFFFFFFFFFFFFF,FFF:FFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFF:FFFFFFFF,FFFF:,FFFFFFF,F,FF:FF,:FF:FFFFFFFFF:FFFFFFFFF:FFFFF,FF:F:FFFFFFFFFFF:",
                None,
                Some("151M"),
                None,
            ),
            make_verbatim_sam_record(
                "A00433:815:HM22JDSX7:2:1367:14425:29982",
                147,
                "chr1",
                23_272_544,
                23_272_628,
                60,
                "85M66S",
                Some("chr1"),
                Some(23_272_262),
                -367,
                b"AACTTCTTTTCAGAAATGTCTACTCAGATCTTTTGTCCATTTTTAAATTGGATTATTAGATTTTTTTCCTATTGAGTTGTCTGAGATTACAATCTTATTAAAAGAAGTAAAGTATAATTTATTGAGGTTACTTTCTTAATGGTAGTTGGAA",
                b"FFFF,FFF:FF:FFFFFFFFFFFFFFFFF,FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFF:FFFFFFFF:FFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF",
                Some("chr5,52747294,+,66M85S,60,0;"),
                Some("151M"),
                None,
            ),
            make_verbatim_sam_record(
                "A00433:815:HM22JDSX7:2:1367:14425:29982",
                2179,
                "chr5",
                52_747_294,
                52_747_359,
                60,
                "66M85H",
                Some("chr1"),
                Some(23_272_262),
                0,
                b"TTCCAACTACCATTAAGAAAGTAACCTCAATAAATTATACTTTACTTCTTTTAATAAGATTGTAAT",
                b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:F",
                Some("chr1,23272544,-,85M66S,60,0;"),
                Some("151M"),
                None,
            ),
            make_verbatim_sam_record(
                "A00900:594:HJVHNDSX7:1:1106:20491:3474",
                129,
                "chr1",
                23_272_542,
                23_272_628,
                60,
                "87M64S",
                Some("chr5"),
                Some(52_746_937),
                0,
                b"ACAACTTCTTTTCAGAAATGTCTACTCAGATCTTTTGTCCATTTTTAAATTGGATTATTAGATTTTTTTCCTATTGAGTTGTCTGAGATTACAATCTTATTAAAAGAAGTAAAGTATAATTTATTGAGGTTACTTTCTTAATGGTAGTTGG",
                b"FFFFF:FFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFF:F:FF:FFFF:FFF:F,FFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFF:FFFFFFFFFF:F,FFF:F:FF:FFF:F",
                Some("chr5,52747296,-,64M87S,60,0;"),
                Some("151M"),
                None,
            ),
            make_verbatim_sam_record(
                "A00900:594:HJVHNDSX7:1:1106:20491:3474",
                2193,
                "chr5",
                52_747_296,
                52_747_359,
                60,
                "64M87H",
                Some("chr5"),
                Some(52_746_937),
                -423,
                b"CCAACTACCATTAAGAAAGTAACCTCAATAAATTATACTTTACTTCTTTTAATAAGATTGTAAT",
                b"F:FFF:FF:F:FFF,F:FFFFFFFFFF:FFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFF,",
                Some("chr1,23272542,+,87M64S,60,0;"),
                Some("151M"),
                None,
            ),
        ];

        // Verbatim SV_8 (`[p[t`, intra-chromosomal chr2:80401505 <-> chr2:80401784):
        let sv8_records = [
            make_verbatim_sam_record(
                "A00433:815:HM22JDSX7:2:1470:15989:5196",
                177,
                "chr2",
                80_401_505,
                80_401_647,
                60,
                "8S143M",
                Some("chr2"),
                Some(80_401_851),
                355,
                b"AAATGAGGCATTTTGGGAGATTCTGACTTCATGTACCTCTGGTGGCACCTTAAAATCTCTGTCATAACAAGCTTCCTACTTATTTCTGATATTCTCCCATGTTTGAATTCCACTGTCTTTGTTTCTGATAGATGGAACTTTCAGACCTCAT",
                b"FFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFF:FFFFFFF:F:FFFFF:FFFFF,FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF",
                None,
                Some("151M"),
                None,
            ),
            make_verbatim_sam_record(
                "A00433:815:HM22JDSX7:2:1470:15989:5196",
                113,
                "chr2",
                80_401_851,
                80_402_001,
                60,
                "151M",
                Some("chr2"),
                Some(80_401_505),
                -355,
                b"GTCACCAAAACGTATGCGGTATGATTTTCCCTCACTGACTAGTTCTTTGACACCAGCTGTCTGTCCTATAATTCAATTCTAACACTATCTACCTGGAGATAACTTCAGATTTCATAGACTAAGGGCTCATTTTCACAAGACTGCTTCTACT",
                b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFF",
                None,
                Some("8S143M"),
                None,
            ),
            make_verbatim_sam_record(
                "A00433:815:HM22JDSX7:2:1568:13792:25755",
                113,
                "chr2",
                80_401_505,
                80_401_578,
                60,
                "77S74M",
                Some("chr2"),
                Some(80_402_000),
                573,
                b"TGACTAGAGGTAATGTGTGCTATGGAGAGTGTGTGGCAAAACACTGTTTTTTTTTTTTCTGTCTCTTACAAATGAGGCATTTTGGGAGATTCTGACTTCATGTACCTCTGGTGGCACCTTAAAATCTCTGTCATAACAAGCTTCCTACTTA",
                b"FFFFFFFFFFFFFFFFFFFFFFFFFFF,FFF,FFF:FFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF",
                Some("chr2,80401784,+,80S71M,60,0;"),
                Some("151M"),
                None,
            ),
            make_verbatim_sam_record(
                "A00593:751:HVWWFDSX7:2:2424:18801:36777",
                163,
                "chr2",
                80_401_505,
                80_401_579,
                60,
                "76S75M",
                Some("chr2"),
                Some(80_401_578),
                224,
                b"GACTAGAGGTAATGTGTGCTATGGAGAGTGTGTGGCAAAACACTGTTTTTTTTTTTTCTTTCTCTTACAAATGAGGCATTTTGGGAGATTCTGACTTCATGTACCTCTGGTGGCACCTTAAAATCTCTGTCATAACAAGCTTCCTACTTAT",
                b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF,F,F,:,FFF,FFFF,F:F:FFFFF::FFFFFF,F,FFFFFF:,FFF:F:F,FF,F:FFFFFFFFFF,::F,F,FFFF,FF,:F,:,FFFF,FF",
                Some("chr2,80401784,-,81S70M,60,1;"),
                Some("151M"),
                None,
            ),
        ];

        // Verbatim SV_26 (`t[p[`, chr3:192188390 <-> chr11:68233078) + reciprocal mate SV_93 (`]p]t`, chr11:68233078 <-> chr3:192188390):
        let sv26_sv93_records = [
            // SV_26 SR on chr3:
            make_verbatim_sam_record(
                "A00433:815:HM22JDSX7:2:2303:10447:36276",
                97,
                "chr3",
                192_188_316,
                192_188_390,
                60,
                "75M76S",
                Some("chr11"),
                Some(68_233_189),
                0,
                b"ATGGGGATTACAGATTGAAACTACGCACGTGTTTTTGTGTTTCCATTTTCAGGTTGCTTTCCTGAGGTGGTACTTTATGAGCCGCCGCACCTGGCCTCAAAAGTTTAATTGTAACGTGTCTTGGTGTGACTCCTTCTCTCTCTTAATTTTA",
                b"F:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFF,FFFF",
                Some("chr11,68233078,+,76S75M,60,0;"),
                Some("151M"),
                None,
            ),
            // SV_93 (`]p]t`) SR on chr11 (must canonicalize into the exact same `(chr3, chr11, PlusMinus)` cluster!):
            make_verbatim_sam_record(
                "A00529:715:HM2CNDSX7:2:1137:9046:3787",
                145,
                "chr11",
                68_233_078,
                68_233_152,
                60,
                "76S75M",
                Some("chr3"),
                Some(192_187_958),
                0,
                b"ATGGGGATTACAGATTGAAACTACTCACGTGTTTTTGTGTTTCCATTTTCAGGTTGCTTTCCTGAGGTGGTACTTTATGAGCCGCCGCACCTGGCCTCAAAAGTTTAATTGTAACGTGTCTTGGTGTGACTCCTTCTCTCTCTTAATTTTA",
                b",FF:FFFFFFFFFFFFFFF:F:FF,F,,FFFFFFFFFFFFFF:FFFF:FFFF:,FFFFFF,FF:FFFFF:FFFFF:FFFF,FFFFFFFF,FFFFFFFFFFFF:FFFFFFFFF:F:FFFF,FFFFFFFFFFF,FFFFFFFFFFFFF:FF:FF",
                Some("chr3,192188316,-,75M76S,60,1;"),
                Some("151M"),
                None,
            ),
            // SV_93 (`]p]t`) DP pair observed from chr11 (`L`) & chr3 (`R`):
            make_verbatim_sam_record(
                "A00593:751:HVWWFDSX7:2:2422:22788:6167",
                81,
                "chr11",
                68_233_078,
                68_233_218,
                60,
                "10S141M",
                Some("chr3"),
                Some(192_188_057),
                0,
                b"GTGGTACTTTATGAGCCGCCGCACCTGGCCTCAAAAGTTTAATTGTAACGTGTCTTGGTGTGACTCCTTCTCTCTCTTAATTTTAATATTTAATTTAATTTTATTTATTTATTTATTTATTTTTGAGACAGAGTCTTTTTGTGTCACCCAG",
                b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFF",
                None,
                Some("151M"),
                None,
            ),
        ];

        // Verbatim SV_177 (`]p]t`, chr11:125661474 <-> chr6:157972793, mate of SV_54 `t[p[`):
        let sv177_records = [
            make_verbatim_sam_record(
                "A00433:815:HM22JDSX7:2:2656:12744:11569",
                163,
                "chr11",
                125_661_474,
                125_661_557,
                60,
                "67S84M",
                Some("chr11"),
                Some(125_661_708),
                385,
                b"TGCTCCTAGCCAGAGATCATACTTTTCTGAACCTCCAAAAGGAACATGTGGTCTGACAAAAGGATGTGCTAATCTTTGTATTTTTAGTAGAGACAGGGTTTCATCGTGTTGTCCAGGCTGGTCTCAAACTCTTGGCCTCAAGTTATCTGCC",
                b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFF:FF:FFFFFFFFFFFFFFFF:FFFF:FFFF,FFFFFFFFFFFFFFFFFFFFFFFFFFF,:FFFFFFFFFFFFFFFFFF::FFFF,FFF:FFFFFFF:FF,FFFFFFFF",
                Some("chr6,157972727,+,67M84S,60,0;"),
                Some("151M"),
                None,
            ),
            make_verbatim_sam_record(
                "A00593:751:HVWWFDSX7:2:2520:2501:11898",
                145,
                "chr11",
                125_661_474,
                125_661_558,
                60,
                "66S85M",
                Some("chr6"),
                Some(157_972_562),
                0,
                b"GCTCCTAGCCAGAGATCATACTTTTCTGAACCTCCAAAAGGAACATGTGGTCTGACAAAAGGATGTGCTAATTTTTGTATTTTTAGTAGAGACAGGGTTTCATCGTGTTGTCCAGGCTGGTCTCAAACTCTTGGCCTCAAGTTATCTGCCC",
                b"FFFFF:FFFFFFFF,FFFFFFF,::FF:F,::F,F,,,,FFF:FF:F:FFFF:FFF:F,F:F:FFFF:F,FFFFFFF:FFFFFFFFF,:FFFF:FFF:FFFFFFFFFFFFFF:FFFFFFFFFFF:FFFFFFFFFFFFF:FFFFFFFFFFFF",
                Some("chr6,157972728,-,66M85S,60,0;"),
                Some("151M"),
                None,
            ),
        ];

        // Verbatim SV_136 (`[p[t`, inter-chromosomal chr18:21493610 <-> chr20:25499120):
        let sv136_records = [
            make_verbatim_sam_record(
                "A00593:751:HVWWFDSX7:2:2456:8449:1814",
                177,
                "chr18",
                21_493_610,
                21_493_713,
                60,
                "47S104M",
                Some("chr20"),
                Some(25_499_302),
                0,
                b"GGGAAGTGGGCAGTGTGGAAAGTCAGCCCCTACTTCACAGGAGACTCTAATCCCAGCACTTTGGGAGACTGAGGCGGGCAGTCGCTTGAGGTCAGGAGTTCAAGACCAGCCTGGCCAATATGGCGAAACCCCATCTCTACTAAAAATACAA",
                b"FFFFF:FFF:FFFFFFF:F:FFFFFFFFFFF,FFF:F:FFFFFFF:FFFFFFFFF:FFFFFFFFFFFFFFFFFFF,FF:FFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFF",
                Some("chr20,25499119,+,103S48M,60,0;"),
                Some("151M"),
                None,
            ),
            make_verbatim_sam_record(
                "A00433:815:HM22JDSX7:2:2578:16170:18787",
                99,
                "chr18",
                21_493_610,
                21_493_717,
                60,
                "43S108M",
                Some("chr18"),
                Some(21_493_866),
                360,
                b"AGTGGGCAGTGTGGAAAGTCAGCCCCTACTTCACAGGAGACTCTAATCCCAGCACTTTGGGAGACTGAGGCGGGCAGTCGCTTGAGGTCAGGAGTTCAAGACCAGCCTGGCCAATATGGCGAAACCCCATCTCTACTAAAAATACAAAAAT",
                b"FF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FF:FF:F:FFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFF,FFFFFFFFF,FFF:",
                Some("chr20,25499119,-,107S44M,60,0;"),
                Some("47S104M"),
                None,
            ),
        ];

        // Also test standalone `]p]t` (`MinusPlus`) directly on canonical `(tid1 < tid2)` by feeding
        // SV_93 (`chr11:68233078 ]chr3:192188390]TA`) under a contig ordering where `chr11` (`0`) < `chr3` (`1`)!
        let mut mp_sketch = TileSvSketch::new(0, Pos1(1), Pos1(250_000_000));
        let mp_tid_lookup = |chr: &str| match chr {
            "chr11" => Some(0),
            "chr3" => Some(1),
            _ => None,
        };
        for rec in &sv26_sv93_records[1..] {
            mp_sketch.observe_record(rec, true, false, false, mp_tid_lookup);
        }
        // Add second SV_93 SR read (`A00900:594:HJVHNDSX7:1:1452:1551:27539`) so `tumor_sr == 2`:
        let sv93_sr2 = make_verbatim_sam_record(
            "A00900:594:HJVHNDSX7:1:1452:1551:27539",
            99,
            "chr11",
            68_233_078,
            68_233_163,
            60,
            "65S86M",
            Some("chr11"),
            Some(68_233_208),
            281,
            b"AGATTGAAACTACGCACGTGTTTTTGTGTTTCCATTTTCAGGTTGCTTTCCTGAGGTGGTACTTTATGAGCCGCCGCACCTGGCCTCAAAAGTTTAATTGTAACGTGTCTTGGTGTGACTCCTTCTCTCTCTTAATTTTAATATTTAATTT",
            b",FFFFF,FFFFFFFF:,FFF:F,:FFF,FFFFFF:FF:FF:FF::FFF:FFFFFFFFFFFFFF:FFFF:FFFFFFFF::FFF,F:FFFFFFF:FF:F:FFF,FFF:FFFFFF:FFFFF::FFFFF,FF:F,FFFF:FFF,F,FFF,FF,,:",
            Some("chr3,192188327,+,64M87S,60,0;"),
            Some("151M"),
            None,
        );
        mp_sketch.observe_record(&sv93_sr2, true, false, false, mp_tid_lookup);
        let mut mp_graph = GlobalSvGraph::new();
        mp_graph.merge_tile_sketch(mp_sketch);
        let mp_cands = mp_graph.finalize_clusters(&BTreeMap::new());
        assert_eq!(mp_cands.len(), 1);
        assert_eq!(mp_cands[0].orient, BndOrientation::MinusPlus);
        assert_eq!(mp_cands[0].bp1_est, Pos1(68_233_078));
        assert_eq!(mp_cands[0].bp2_est, Pos1(192_188_390));
        assert_eq!(mp_cands[0].tumor_sr, 2);
        assert_eq!(mp_cands[0].tumor_dp, 1);

        // Now ingest all 5 events into BOTH an untiled graph (1 tile per contig) AND a fine-tiled
        // graph (split right near each breakpoint!) to prove `Tiled == Untiled` and R1+R2+supp dedup!
        let all_records: Vec<&SamRecord> = sv1_records
            .iter()
            .chain(sv8_records.iter())
            .chain(sv26_sv93_records.iter())
            .chain(sv177_records.iter())
            .chain(sv136_records.iter())
            .collect();

        let mut untiled_graph = GlobalSvGraph::new();
        for tid in [0u32, 1, 2, 4, 5, 10, 17, 19] {
            let mut sk = TileSvSketch::new(tid, Pos1(1), Pos1(250_000_000));
            for rec in &all_records {
                sk.observe_record(rec, true, false, false, tid_for_hg008_chr);
            }
            untiled_graph.merge_tile_sketch(sk);
        }

        // Split tiles right across read clusters (plus feed duplicate halo copies outside `[owned_start, owned_end]`
        // to prove single-owner boundary filtering drops halo duplicates!).
        let tile_splits: &[(u32, &[(u32, u32)])] = &[
            (0, &[(1, 23_272_500), (23_272_501, 250_000_000)]),
            (1, &[(1, 80_401_600), (80_401_601, 250_000_000)]),
            (2, &[(1, 192_188_350), (192_188_351, 250_000_000)]),
            (4, &[(1, 52_747_200), (52_747_201, 250_000_000)]),
            (5, &[(1, 250_000_000)]),
            (10, &[(1, 100_000_000), (100_000_001, 250_000_000)]),
            (17, &[(1, 21_493_610), (21_493_611, 250_000_000)]),
            (19, &[(1, 250_000_000)]),
        ];
        let mut tiled_graph = GlobalSvGraph::new();
        for &(tid, ranges) in tile_splits {
            let mut prev_end = 0u32;
            for &(s, e) in ranges {
                let mut sk =
                    TileSvSketch::new(tid, Pos1(s), Pos1(e)).with_prev_covered_end(prev_end);
                prev_end = e;
                // Feed all records TWICE across overlapping halo tiles: only the single owning tile accepts each!
                for rec in &all_records {
                    sk.observe_record(rec, true, false, false, tid_for_hg008_chr);
                }
                tiled_graph.merge_tile_sketch(sk);
            }
        }

        let cands_untiled = untiled_graph.finalize_clusters(&BTreeMap::new());
        let cands_tiled = tiled_graph.finalize_clusters(&BTreeMap::new());
        assert_eq!(
            cands_untiled, cands_tiled,
            "Tiled == Untiled exact cluster parity"
        );
        assert_eq!(cands_untiled.len(), 5);

        // 1. SV_1 (`chr1:23272628 -> chr5:52747359`, `PlusPlus` `t]p]`):
        // 8 input records from 4 unique fragments (`2` pure DP pairs + `2` SR split molecules;
        // molecule `...:3474` has both discordant mate AND `SA:Z:` split and must NOT be double-counted!).
        let c_sv1 = &cands_untiled[0];
        assert_eq!((c_sv1.tid1, c_sv1.bp1_est), (0, Pos1(23_272_628)));
        assert_eq!((c_sv1.tid2, c_sv1.bp2_est), (4, Pos1(52_747_359)));
        assert_eq!(c_sv1.orient, BndOrientation::PlusPlus);
        assert_eq!(c_sv1.tumor_sr, 2);
        assert_eq!(c_sv1.tumor_dp, 2);
        assert_eq!(c_sv1.tumor_total_support(), 4);

        // 2. SV_8 (`chr2:80401505 -> chr2:80401784`, intra-chromosomal `MinusMinus` `[p[t`):
        // R1 + R2 of `...:5196` deduplicate to `tumor_dp == 1`, plus `2` SR reads -> `tumor_sr == 2`.
        let c_sv8 = &cands_untiled[1];
        assert_eq!((c_sv8.tid1, c_sv8.bp1_est), (1, Pos1(80_401_505)));
        assert_eq!((c_sv8.tid2, c_sv8.bp2_est), (1, Pos1(80_401_784)));
        assert_eq!(c_sv8.orient, BndOrientation::MinusMinus);
        assert_eq!(c_sv8.tumor_sr, 2);
        assert_eq!(c_sv8.tumor_dp, 1);

        // 3. SV_26 + reciprocal SV_93 (`chr3:192188390 -> chr11:68233078`, `PlusMinus` `t[p[`):
        let c_sv26 = &cands_untiled[2];
        assert_eq!((c_sv26.tid1, c_sv26.bp1_est), (2, Pos1(192_188_390)));
        assert_eq!((c_sv26.tid2, c_sv26.bp2_est), (10, Pos1(68_233_078)));
        assert_eq!(c_sv26.orient, BndOrientation::PlusMinus);
        assert_eq!(c_sv26.reciprocal_orient(), BndOrientation::MinusPlus);
        assert_eq!(c_sv26.tumor_sr, 2);
        assert_eq!(c_sv26.tumor_dp, 1);

        // 4. SV_54 / SV_177 (`chr6:157972793 -> chr11:125661474`, canonicalized from `chr11 ]p]t` to `chr6 t[p[`):
        let c_sv54 = &cands_untiled[3];
        assert_eq!((c_sv54.tid1, c_sv54.bp1_est), (5, Pos1(157_972_793)));
        assert_eq!((c_sv54.tid2, c_sv54.bp2_est), (10, Pos1(125_661_474)));
        assert_eq!(c_sv54.orient, BndOrientation::PlusMinus);
        assert_eq!(c_sv54.tumor_sr, 2);

        // 5. SV_136 (`chr18:21493610 -> chr20:25499119`, `MinusMinus` `[p[t`):
        let c_sv136 = &cands_untiled[4];
        assert_eq!((c_sv136.tid1, c_sv136.bp1_est), (17, Pos1(21_493_610)));
        assert_eq!((c_sv136.tid2, c_sv136.bp2_est), (19, Pos1(25_499_119)));
        assert_eq!(c_sv136.orient, BndOrientation::MinusMinus);
        assert_eq!(c_sv136.tumor_sr, 2);
    }

    /// Real-data provenance:
    /// Verbatim `HG008 SV_1` proper-pair `R1` mate alignment coordinates (`chr1:23272262`, `151M`,
    /// `TLEN` distribution modeled on `C03-D1_HG008_T_195x.cram` and `C12-D3_AVITI_LngInsert_34x`)
    /// testing [`TlenHistogram`] (`1,024` x `16 bp` bins `0..16,368+`) associativity, commutativity,
    /// R1/MAPQ/proper-pair filtering, fallback `1,000`, and `[500, 10,000]` clamping.
    #[test]
    fn tlen_histogram_associativity_commutativity_filters_and_clamping() {
        const VERBATIM_SEQ: &[u8] = b"AACTTCTTTTCAGAAATGTCTACTCAGATCTTTTGTCCATTTTTAAATTGGATTATTAGATTTTTTTCCTATTGAGTTGTCTGAGATTACAATCTTATTAAAAGAAGTAAAGTATAATTTATTGAGGTTACTTTCTTAATGGTAGTTGGAA";
        const VERBATIM_QUAL: &[u8] = b"FFFF,FFF:FF:FFFFFFFFFFFFFFFFF,FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFF:FFFFFFFF:FFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF";

        assert_eq!(TLEN_HIST_BINS, 1_024);
        assert_eq!(TLEN_BIN_WIDTH_BP, 16);
        assert_eq!(MAX_MAX_NORMAL_TLEN_BP, 10_000);

        let mut h_empty = TlenHistogram::new();
        assert_eq!(h_empty.total_observations(), 0);
        assert_eq!(h_empty.median_bp(), None);
        assert_eq!(h_empty.mad_bp(), None);
        assert_eq!(h_empty.max_normal_tlen(), DEFAULT_FALLBACK_MAX_NORMAL_TLEN);

        // Verify R1 proper-pair `MAPQ >= 20` owned-range filtering:
        // Valid R1 proper pair (`flag = 99` = `0x1 | 0x2 | 0x20 | 0x40`, `MAPQ = 60`, `TLEN = 367`):
        let valid_r1 = make_verbatim_sam_record(
            "A00433:815:HM22JDSX7:2:1367:14425:29982",
            99,
            "chr1",
            23_272_262,
            23_272_412,
            60,
            "151M",
            Some("="),
            Some(23_272_544),
            367,
            VERBATIM_SEQ,
            VERBATIM_QUAL,
            None,
            None,
            None,
        );
        assert!(h_empty.observe_record(&valid_r1, Pos1(23_272_000), Pos1(23_273_000)));
        assert_eq!(h_empty.total_observations(), 1);
        // Still `< MIN_TLEN_HIST_OBS (32)` -> fallback `1,000`:
        assert_eq!(h_empty.max_normal_tlen(), 1_000);

        // R2 (`flag = 147`), improper (`flag = 65`), low MAPQ (`19`), outside `owned_range`, and `tlen = 0` must be rejected:
        let mut r2 = valid_r1.clone();
        r2.flags = 147;
        assert!(!h_empty.observe_record(&r2, Pos1(23_272_000), Pos1(23_273_000)));

        let mut improper = valid_r1.clone();
        improper.flags = 65;
        assert!(!h_empty.observe_record(&improper, Pos1(23_272_000), Pos1(23_273_000)));

        let mut low_mq = valid_r1.clone();
        low_mq.mapping_quality = Some(19);
        assert!(!h_empty.observe_record(&low_mq, Pos1(23_272_000), Pos1(23_273_000)));

        assert!(!h_empty.observe_record(&valid_r1, Pos1(23_272_263), Pos1(23_273_000)));

        let mut zero_tlen = valid_r1;
        zero_tlen.template_length = 0;
        assert!(!h_empty.observe_record(&zero_tlen, Pos1(23_272_000), Pos1(23_273_000)));
        assert_eq!(h_empty.total_observations(), 1);

        // Associativity & commutativity across 3 disjoint shards:
        let mut a = TlenHistogram::new();
        let mut b = TlenHistogram::new();
        let mut c = TlenHistogram::new();
        for t in (320u32..480).step_by(4) {
            a.observe_tlen(t);
        }
        for t in (360u32..520).step_by(4) {
            b.observe_tlen(t);
        }
        for t in [250u32, 410, 420, 430, 620, 1_400] {
            c.observe_tlen(t);
        }

        let mut ab_c = a.clone();
        ab_c.merge(&b);
        ab_c.merge(&c);

        let mut a_bc = b.clone();
        a_bc.merge(&c);
        let mut lhs2 = a.clone();
        lhs2.merge(&a_bc);

        let mut cba = c.clone();
        cba.merge(&b);
        cba.merge(&a);

        assert_eq!(ab_c, lhs2, "(A + B) + C == A + (B + C)");
        assert_eq!(ab_c, cba, "commutativity");
        let computed = ab_c.max_normal_tlen();
        assert!(
            (500..=2_000).contains(&computed) && computed != 1_000,
            "expected realistic WGS insert bound in 500..=2000, got {computed}"
        );

        // Tight short-insert distribution clamps up to `500`:
        let mut tight = TlenHistogram::new();
        for _ in 0..64 {
            tight.observe_tlen(180);
        }
        assert_eq!(tight.max_normal_tlen(), 500);

        // C12-D3 long-insert distribution (`median ~ 1,800 bp`, `MAD ~ 288 bp` -> `~3,536 bp`, > 2,000 and < 10,000):
        let mut long_ins = TlenHistogram::new();
        for _ in 0..20 {
            long_ins.observe_tlen(1_500);
        }
        for _ in 0..24 {
            long_ins.observe_tlen(1_800);
        }
        for _ in 0..20 {
            long_ins.observe_tlen(2_100);
        }
        let long_bound = long_ins.max_normal_tlen();
        assert!(
            (3_000..=4_500).contains(&long_bound),
            "expected C12-D3 long-insert bound in 3000..=4500, got {long_bound}"
        );

        // Wide ultra-long dispersion (`>= 16,368 bp` saturating top bin `TLEN_HIST_BINS - 1` = `1,023`) clamps to `10,000`:
        let mut wide = TlenHistogram::new();
        for _ in 0..40 {
            wide.observe_tlen(1_000);
        }
        for _ in 0..16 {
            wide.observe_tlen(4_500);
        }
        for _ in 0..40 {
            wide.observe_tlen(16_500);
        }
        assert_eq!(TLEN_HIST_BINS, 1_024);
        assert_eq!(wide.bins()[TLEN_HIST_BINS - 1], 40);
        assert!(wide.median_bp().unwrap() >= 4_000);
        assert!(wide.mad_bp().unwrap() >= 3_000);
        assert_eq!(wide.max_normal_tlen(), 10_000);
    }

    /// Real-data provenance:
    /// Verbatim `HG008 SV_1` (`chr1:23272628 <-> chr5:52747359`) & `SV_26` (`chr3:192188390 <-> chr11:68233078`)
    /// reads (`scratch/m0/m0_bnd_ont.json`) verifying:
    /// 1. Tumor vs Matched Normal separate DP & SR counts (without Normal inflating Tumor admission!),
    /// 2. All 3 admission branches (`tumor_sr >= 2`, `tumor_dp >= 3`, `tumor_sr >= 1 && tumor_dp >= 2`),
    /// 3. `mean_mapq < 10.0` rejection and `sink_tripped` suppression, and
    /// 4. `OFFTARGET_MATE` (`bp1_in_bed` / `bp2_in_bed`) across `(true, false)`, `(false, true)`, `(true, true)`,
    ///    including DP-only off-BED mate admission when no `MQ` tag is present.
    #[test]
    fn normal_vs_tumor_counts_admission_gates_sink_skip_and_offtarget_mate_bed_flags() {
        let dp1 = make_verbatim_sam_record(
            "A00593:751:HVWWFDSX7:2:1352:30743:27461",
            65,
            "chr1",
            23_272_491,
            23_272_628,
            60,
            "138M13S",
            Some("chr5"),
            Some(52_747_078),
            0,
            b"CTGATGGTCAGTGATGTTGAGCACCTTTTCGTGTATCTGTTGGCCATTTGTACAACTTCTTTTCAGAAATGTCTACTCAGATCTTTTGTCCATTTTTAAATTGGATTATTAGATTTTTTTCCTATTGAGTTGTCTGAGATTACAATCTTAT",
            b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFF,FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF",
            None,
            Some("151M"),
            None,
        );
        let dp2 = make_verbatim_sam_record(
            "A00433:815:HM22JDSX7:2:2443:14172:1611",
            65,
            "chr1",
            23_272_477,
            23_272_627,
            60,
            "151M",
            Some("chr5"),
            Some(52_747_150),
            0,
            b"TGATTTGCATTTCTCTGATGGTCAGTGATGTTGAGCACCTTTTCGTGTATCTGTTGGCCATTTGTACAACTTCTTTTCAGAAATGTCTACTCAGATCTTTTGTCCATTTTTAAATTGGATTATTAGATTTTTTTCCTATTGAGTTGTCTGA",
            b"FFFFFFFFFFFFFFFF:FF:FFFF:FFFFFFF:F:FFF,,F,FF,F:F:FF,FFFFFF:FF:,FFFFFFF,FFF:FFFFFFFFFFFFFFFFF:,FFF::FFFFFFF,,:FFFFF,FFFF:FFFF:FFF:F,,FFF:F:FFFFFF,FFFFFF",
            None,
            Some("151M"),
            None,
        );
        let sr1 = make_verbatim_sam_record(
            "A00433:815:HM22JDSX7:2:1367:14425:29982",
            147,
            "chr1",
            23_272_544,
            23_272_628,
            60,
            "85M66S",
            Some("chr1"),
            Some(23_272_262),
            -367,
            b"AACTTCTTTTCAGAAATGTCTACTCAGATCTTTTGTCCATTTTTAAATTGGATTATTAGATTTTTTTCCTATTGAGTTGTCTGAGATTACAATCTTATTAAAAGAAGTAAAGTATAATTTATTGAGGTTACTTTCTTAATGGTAGTTGGAA",
            b"FFFF,FFF:FF:FFFFFFFFFFFFFFFFF,FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFF:FFFFFFFF:FFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF",
            Some("chr5,52747294,+,66M85S,60,0;"),
            Some("151M"),
            None,
        );

        // Case A: `sink_tripped = true` skips all edge ingestion.
        let mut sunk_sk = TileSvSketch::new(0, Pos1(1), Pos1(250_000_000));
        sunk_sk.observe_record(&dp1, true, false, true, tid_for_hg008_chr);
        sunk_sk.observe_record(&sr1, true, false, true, tid_for_hg008_chr);
        assert!(sunk_sk.edges().is_empty());

        // Case B: `1` Tumor SR + `1` Tumor DP + `5` Normal SRs/DPs must NOT pass Tumor admission!
        let mut under_sk = TileSvSketch::new(0, Pos1(1), Pos1(250_000_000));
        under_sk.observe_record(&dp1, true, false, false, tid_for_hg008_chr);
        under_sk.observe_record(&sr1, true, false, false, tid_for_hg008_chr);
        under_sk.observe_record(&dp1, false, false, false, tid_for_hg008_chr);
        under_sk.observe_record(&dp2, false, false, false, tid_for_hg008_chr);
        under_sk.observe_record(&sr1, false, false, false, tid_for_hg008_chr);
        let mut under_g = GlobalSvGraph::new();
        under_g.merge_tile_sketch(under_sk);
        assert!(under_g.finalize_clusters(&BTreeMap::new()).is_empty());

        // Case C: `1` Tumor SR + `2` Tumor DP (`tumor_sr >= 1 && tumor_dp >= 2`) + `1` Normal DP + `1` Normal SR
        // passes admission and preserves exact separate Tumor vs Normal counts!
        let mut mixed_sk = TileSvSketch::new(0, Pos1(1), Pos1(250_000_000));
        mixed_sk.observe_record(&dp1, true, false, false, tid_for_hg008_chr);
        mixed_sk.observe_record(&dp2, true, false, false, tid_for_hg008_chr);
        mixed_sk.observe_record(&sr1, true, false, false, tid_for_hg008_chr);
        mixed_sk.observe_record(&dp1, false, false, false, tid_for_hg008_chr);
        mixed_sk.observe_record(&sr1, false, false, false, tid_for_hg008_chr);
        let mut mixed_g = GlobalSvGraph::new();
        mixed_g.merge_tile_sketch(mixed_sk);

        // Test `OFFTARGET_MATE` BED combinations:
        // 1. Only `chr1` in BED (`bp1_in_bed = true, bp2_in_bed = false`):
        let mut bed_chr1_only = BTreeMap::new();
        bed_chr1_only.insert(0u32, vec![(23_272_000, 23_273_000)]);
        assert!(pos_in_bed_intervals(&bed_chr1_only, 0, Pos1(23_272_628)));
        assert!(!pos_in_bed_intervals(&bed_chr1_only, 4, Pos1(52_747_359)));

        let cands_chr1 = mixed_g.finalize_clusters(&bed_chr1_only);
        assert_eq!(cands_chr1.len(), 1);
        assert_eq!(cands_chr1[0].tumor_sr, 1);
        assert_eq!(cands_chr1[0].tumor_dp, 2);
        assert_eq!(cands_chr1[0].normal_sr, 1);
        assert_eq!(cands_chr1[0].normal_dp, 1);
        assert!(cands_chr1[0].bp1_in_bed);
        assert!(!cands_chr1[0].bp2_in_bed);
        assert!(cands_chr1[0].is_offtarget_mate());

        // 2. Only `chr5` in BED (`bp1_in_bed = false, bp2_in_bed = true`):
        let mut bed_chr5_only = BTreeMap::new();
        bed_chr5_only.insert(
            4u32,
            vec![(52_747_500, 52_748_000), (52_747_000, 52_747_600)],
        );
        assert!(pos_in_bed_intervals(&bed_chr5_only, 4, Pos1(52_747_359)));
        let cands_chr5 = mixed_g.finalize_clusters(&bed_chr5_only);
        assert_eq!(cands_chr5.len(), 1);
        assert!(!cands_chr5[0].bp1_in_bed);
        assert!(cands_chr5[0].bp2_in_bed);
        assert!(cands_chr5[0].is_offtarget_mate());

        // Case D: DP-only (`tumor_dp == 3, tumor_sr == 0`) off-target mate (`bp2` unvisited, no `MQ` tag)
        // is admitted for Pass 2 inspection, whereas `SA:Z:` with `MAPQ = 0` at `bp2` is rejected!
        let dp3 = make_verbatim_sam_record(
            "A00593:751:HVWWFDSX7:2:1645:16242:31125",
            65,
            "chr1",
            23_272_495,
            23_272_628,
            60,
            "134M17S",
            Some("chr5"),
            Some(52_747_100),
            0,
            b"ACTCTTTGCTCCACAAAACTCAGCACATTTCAAATTATGTTATTCTGTCCTCTTTACAGGTTAATGGGGAGTACAGATTGAAACTACGCACGTGTTTTTGTGTTTCCATTTTCAGGTTGCTTTCCTGAGGTGGTACTTTATGAGCCGCCGC",
            b"FFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFF:FFFFFFFFFFFFFFFFFFFFF,FFFFFFFFFFFFFFFFFF,,F:F:F,:FFFFF:FF,FFFFFF:FFFFFFF:FFFFFFFFFFFFFFFFFFF:FFF:FFFFF",
            None,
            Some("151M"),
            None,
        );
        let mut dp_only_sk = TileSvSketch::new(0, Pos1(1), Pos1(250_000_000));
        for r in [&dp1, &dp2, &dp3] {
            dp_only_sk.observe_record(r, true, false, false, tid_for_hg008_chr);
        }
        let mut dp_only_g = GlobalSvGraph::new();
        dp_only_g.merge_tile_sketch(dp_only_sk);
        let dp_cands = dp_only_g.finalize_clusters(&bed_chr1_only);
        assert_eq!(dp_cands.len(), 1);
        assert_eq!(dp_cands[0].tumor_dp, 3);
        assert_eq!(dp_cands[0].tumor_sr, 0);

        // Asymmetric anchor-repeat MAPQ (`mq1 = 60 >= 30, mq2 = 2.5 < 10, sr = 2, N = 0`) is
        // admitted in somatic mode (`SV_10/160`), but rejected in single-sample mode, when
        // `max(mq1, mq2) < 30.0`, or when `N > 0`:
        let mut low_mq_sr1 = sr1.clone();
        low_mq_sr1.sa = Some("chr5,52747294,+,66M85S,0,0;".to_string());
        let mut low_mq_sr2 = sr1;
        low_mq_sr2.name = b"A00900:594:HJVHNDSX7:1:1106:20491:3474".to_vec();
        low_mq_sr2.sa = Some("chr5,52747294,+,66M85S,5,0;".to_string());
        let mut low_sk = TileSvSketch::new(0, Pos1(1), Pos1(250_000_000));
        low_sk.observe_record(&low_mq_sr1, true, false, false, tid_for_hg008_chr);
        low_sk.observe_record(&low_mq_sr2, true, false, false, tid_for_hg008_chr);
        let mut low_g = GlobalSvGraph::new();
        low_g.merge_tile_sketch(low_sk);
        assert_eq!(low_g.finalize_clusters(&BTreeMap::new()).len(), 1);
        assert!(low_g
            .finalize_clusters_with_mode(&BTreeMap::new(), false)
            .is_empty());

        let mut both_sub30_sr1 = low_mq_sr1.clone();
        both_sub30_sr1.mapping_quality = Some(25);
        let mut both_sub30_sr2 = low_mq_sr2.clone();
        both_sub30_sr2.mapping_quality = Some(25);
        let mut both_sub30_sk = TileSvSketch::new(0, Pos1(1), Pos1(250_000_000));
        both_sub30_sk.observe_record(&both_sub30_sr1, true, false, false, tid_for_hg008_chr);
        both_sub30_sk.observe_record(&both_sub30_sr2, true, false, false, tid_for_hg008_chr);
        let mut both_sub30_g = GlobalSvGraph::new();
        both_sub30_g.merge_tile_sketch(both_sub30_sk);
        assert!(both_sub30_g.finalize_clusters(&BTreeMap::new()).is_empty());

        let mut norm_present_sk = TileSvSketch::new(0, Pos1(1), Pos1(250_000_000));
        norm_present_sk.observe_record(&low_mq_sr1, true, false, false, tid_for_hg008_chr);
        norm_present_sk.observe_record(&low_mq_sr2, true, false, false, tid_for_hg008_chr);
        norm_present_sk.observe_record(&low_mq_sr1, false, false, false, tid_for_hg008_chr);
        let mut norm_present_g = GlobalSvGraph::new();
        norm_present_g.merge_tile_sketch(norm_present_sk);
        assert!(norm_present_g
            .finalize_clusters(&BTreeMap::new())
            .is_empty());
    }

    /// Real-data provenance:
    /// Verbatim `C08-D3 SRR15006376` (`chr13:28034083`, `128M12S` and `14S101M`) & `SRR15006484`
    /// reads (`scratch/m0/m0_itd_calr.json`) verifying `SvMode::Full` [`OeaAnchorBucket`]
    /// bilateral `<INS>` locus assembly and unplaced (`RNEXT = *`) vs placed (`RNEXT = =`) `qname_hash` tracking.
    #[test]
    fn sv_mode_full_oea_anchor_buckets_ins_loci_and_unplaced_qname_hashes() {
        const SRR6376_RIGHT_CLIP_SEQ: &[u8] = b"TAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTACCATCTGTAGCTGGCTTTCATACCTAAATTGCTTAGAGATGAA";
        const SRR6376_RIGHT_CLIP_QUAL: &[u8] = b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEE<AA<AA";
        const SRR6376_LEFT_CLIP_SEQ: &[u8] = b"GGAGCCGGTCACCGGAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTAC";
        const SRR6376_LEFT_CLIP_QUAL: &[u8] = b"AE<AEAAAEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA";

        let mut sk = TileSvSketch::new(12, Pos1(28_033_000), Pos1(28_035_000));

        // 2 upstream `+` OEA anchors (`0x1 | 0x8 | 0x40` = `73`) with unplaced mates (`RNEXT = None, PNEXT = None`):
        for qn in ["SRR15006376.189522", "SRR15006484.3789326"] {
            let r_fwd = make_verbatim_sam_record(
                qn,
                73,
                "chr13",
                28_033_956,
                28_034_083,
                60,
                "128M12S",
                None,
                None,
                0,
                SRR6376_RIGHT_CLIP_SEQ,
                SRR6376_RIGHT_CLIP_QUAL,
                None,
                None,
                None,
            );
            sk.observe_record(&r_fwd, true, true, false, tid_for_hg008_chr);
        }

        // 2 downstream `-` OEA anchors (`0x1 | 0x8 | 0x10 | 0x40` = `89`) with placed mates (`RNEXT = "=", PNEXT = pos`):
        for qn in ["SRR15006376.1338164", "SRR15006484.4704274"] {
            let r_rev = make_verbatim_sam_record(
                qn,
                89,
                "chr13",
                28_034_085,
                28_034_185,
                60,
                "14S101M",
                Some("="),
                Some(28_034_085),
                0,
                SRR6376_LEFT_CLIP_SEQ,
                SRR6376_LEFT_CLIP_QUAL,
                None,
                None,
                None,
            );
            sk.observe_record(&r_rev, true, true, false, tid_for_hg008_chr);
        }

        // Only the 2 unplaced (`RNEXT = None`) anchors enter `unplaced_qname_hashes`:
        assert_eq!(sk.unplaced_qname_hashes().len(), 2);
        assert!(sk
            .unplaced_qname_hashes()
            .contains(&qname_hash(b"SRR15006376.189522")));
        assert!(sk
            .unplaced_qname_hashes()
            .contains(&qname_hash(b"SRR15006484.3789326")));
        assert!(!sk
            .unplaced_qname_hashes()
            .contains(&qname_hash(b"SRR15006376.1338164")));

        let mut graph = GlobalSvGraph::new();
        graph.merge_tile_sketch(sk);
        assert_eq!(graph.oea_anchor_bucket_count(), 2);
        assert_eq!(graph.unplaced_qname_hashes().len(), 2);

        let loci = graph.collect_oea_ins_loci();
        assert_eq!(loci.len(), 1);
        assert_eq!(loci[0].tid, 12);
        assert_eq!(loci[0].pos_est, Pos1(28_034_084));
        assert!(loci[0].is_bilateral);
        assert_eq!(loci[0].tumor_fwd_count, 2);
        assert_eq!(loci[0].tumor_rev_count, 2);
        assert_eq!(loci[0].tumor_clipped_count, 4);
    }

    /// Real-data provenance:
    /// Uses verbatim `HG008 SV_1` template geometry (`C03-D1_HG008_T_195x.cram`,
    /// `A00593:751:HVWWFDSX7:2:1352:30743:27461`) to stress-test hard per-tile caps
    /// (`MAX_TILE_EDGES = 32,768`, `MAX_TILE_OEA_ANCHORS = 16,384`), Pass 2 cluster cap
    /// (`MAX_PASS2_CLUSTERS = 8,192`), and the full `128 MiB` (`MAX_GLOBAL_GRAPH_BYTES`) ceiling.
    #[test]
    fn hard_per_tile_caps_pass2_8192_cap_and_128_mib_global_graph_ceiling() {
        assert_eq!(MAX_TILE_EDGES, 32_768);
        assert_eq!(MAX_TILE_OEA_ANCHORS, 16_384);
        assert_eq!(MAX_GLOBAL_GRAPH_BYTES, 128 * 1024 * 1024);
        assert_eq!(MAX_PASS2_CLUSTERS, 8_192);

        let mut base_dp = make_verbatim_sam_record(
            "A00593:751:HVWWFDSX7:2:1352:30743:27461",
            65,
            "chr1",
            23_272_491,
            23_272_628,
            60,
            "138M13S",
            Some("chr5"),
            Some(52_747_078),
            0,
            b"CTGATGGTCAGTGATGTTGAGCACCTTTTCGTGTATCTGTTGGCCATTTGTACAACTTCTTTTCAGAAATGTCTACTCAGATCTTTTGTCCATTTTTAAATTGGATTATTAGATTTTTTTCCTATTGAGTTGTCTGAGATTACAATCTTAT",
            b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFF,FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF",
            None,
            Some("151M"),
            None,
        );

        // 1. Per-tile `MAX_TILE_EDGES = 32,768` cap + `MAX_TILE_OEA_ANCHORS = 16,384` cap:
        let mut tile = TileSvSketch::new(0, Pos1(1), Pos1(250_000_000));
        for idx in 0..(MAX_TILE_EDGES + 10) {
            base_dp.alignment_start = Some(Pos1(1_000 + (idx as u32)));
            base_dp.alignment_end = Some(Pos1(1_137 + (idx as u32)));
            tile.observe_record(&base_dp, true, false, false, tid_for_hg008_chr);
        }
        assert_eq!(tile.edges().len(), MAX_TILE_EDGES);
        assert!(tile.edges_overflowed());
        assert!(tile.overflowed());
        assert_eq!(tile.dropped_edges(), 10);
        assert!(tile.approx_bytes() > MAX_TILE_EDGES * std::mem::size_of::<SketchEdge>());

        let mut oea_rec = base_dp.clone();
        oea_rec.flags = 73; // 0x1 | 0x8 | 0x40
        oea_rec.mate_reference_name = None;
        oea_rec.mate_alignment_start = None;
        for idx in 0..(MAX_TILE_OEA_ANCHORS + 5) {
            let pos = 1_000u32 + (idx as u32) * OEA_ANCHOR_BIN_BP;
            oea_rec.alignment_start = Some(Pos1(pos));
            oea_rec.alignment_end = Some(Pos1(pos + 10));
            oea_rec.name = format!("A00593:751:HVWWFDSX7:2:1352:30743:{idx}").into_bytes();
            tile.observe_record(&oea_rec, true, true, false, tid_for_hg008_chr);
        }
        assert_eq!(tile.oea_anchors().len(), MAX_TILE_OEA_ANCHORS);
        assert_eq!(tile.unplaced_qname_hashes().len(), MAX_TILE_OEA_ANCHORS);
        assert!(tile.oea_overflowed());
        assert_eq!(tile.dropped_oea_anchors(), 5);

        // 2. `MAX_PASS2_CLUSTERS = 8,192` deterministic cap:
        // Create `8,200` well-separated (`2,500 bp` apart) 2-SR clusters across tiles and verify cap = `8,192`.
        let mut cap_graph = GlobalSvGraph::new();
        let total_clusters = MAX_PASS2_CLUSTERS + 8;
        let mut sr_template = make_verbatim_sam_record(
            "A00433:815:HM22JDSX7:2:1367:14425:29982",
            147,
            "chr1",
            1_000,
            1_084,
            60,
            "85M66S",
            Some("chr1"),
            Some(700),
            -384,
            b"AACTTCTTTTCAGAAATGTCTACTCAGATCTTTTGTCCATTTTTAAATTGGATTATTAGATTTTTTTCCTATTGAGTTGTCTGAGATTACAATCTTATTAAAAGAAGTAAAGTATAATTTATTGAGGTTACTTTCTTAATGGTAGTTGGAA",
            b"FFFF,FFF:FF:FFFFFFFFFFFFFFFFF,FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFF:FFFFFFFF:FFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF",
            Some("chr5,52747294,+,66M85S,60,0;"),
            Some("151M"),
            None,
        );
        let mut cur_sk = TileSvSketch::new(0, Pos1(1), Pos1(250_000_000));
        for c_idx in 0..total_clusters {
            if cur_sk.edges().len() + 2 > MAX_TILE_EDGES {
                cap_graph.merge_tile_sketch(cur_sk);
                cur_sk = TileSvSketch::new(0, Pos1(1), Pos1(250_000_000));
            }
            let p1 = 10_000u32 + (c_idx as u32) * 2_500;
            sr_template.alignment_start = Some(Pos1(p1));
            sr_template.alignment_end = Some(Pos1(p1 + 84));
            for r_sub in 0..2u8 {
                sr_template.name =
                    format!("A00433:815:HM22JDSX7:2:1367:{c_idx}:{r_sub}").into_bytes();
                cur_sk.observe_record(&sr_template, true, false, false, tid_for_hg008_chr);
            }
        }
        cap_graph.merge_tile_sketch(cur_sk);
        let capped_cands = cap_graph.finalize_clusters(&BTreeMap::new());
        assert_eq!(capped_cands.len(), MAX_PASS2_CLUSTERS);
        assert!(capped_cands
            .windows(2)
            .all(|w| (w[0].tid1, w[0].bp1_est) <= (w[1].tid1, w[1].bp1_est)));

        // 3. Full `128 MiB` (`MAX_GLOBAL_GRAPH_BYTES`) hard ceiling test:
        // Stream `MAX_TILE_EDGES` sketches into a default `GlobalSvGraph::new()` (`128 MiB` ceiling)
        // until it overflows, verifying `approx_bytes() <= MAX_GLOBAL_GRAPH_BYTES` at every step!
        let mut full_tile = TileSvSketch::new(0, Pos1(1), Pos1(250_000_000));
        for idx in 0..MAX_TILE_EDGES {
            base_dp.alignment_start = Some(Pos1(1_000 + (idx as u32)));
            base_dp.alignment_end = Some(Pos1(1_137 + (idx as u32)));
            full_tile.observe_record(&base_dp, true, false, false, tid_for_hg008_chr);
        }
        assert!(!full_tile.overflowed());
        assert_eq!(full_tile.edges().len(), MAX_TILE_EDGES);

        let mut full_128m_graph = GlobalSvGraph::new();
        assert_eq!(full_128m_graph.max_bytes(), MAX_GLOBAL_GRAPH_BYTES);
        for step in 0..300usize {
            let mut batch = full_tile.clone();
            // Spread across distinct `(tid1, tid2)` partitions too so partition-node & Vec growth are both stressed:
            let dst_tid = 1u32 + ((step % 16) as u32);
            for e in &mut batch.edges {
                e.tid2 = dst_tid;
            }
            full_128m_graph.merge_tile_sketch(batch);
            assert!(
                full_128m_graph.approx_bytes() <= MAX_GLOBAL_GRAPH_BYTES,
                "step {step}: approx_bytes {} exceeded MAX_GLOBAL_GRAPH_BYTES {}",
                full_128m_graph.approx_bytes(),
                MAX_GLOBAL_GRAPH_BYTES
            );
            if full_128m_graph.overflowed() {
                break;
            }
        }
        assert!(
            full_128m_graph.overflowed(),
            "graph must trip hard 128 MiB ceiling within 300 full tiles"
        );
        assert!(full_128m_graph.dropped_edges() > 0);
        assert!(full_128m_graph.approx_bytes() <= MAX_GLOBAL_GRAPH_BYTES);
    }

    /// Real-data provenance:
    /// Verbatim `C08-D3 SRR15006376` (`chr13:28034083`, `128M12S` / `14S101M`, `m0_itd_calr.json`)
    /// and `HG008` PacBio Revio HiFi `SA:Z` (`=`, `X`, `I`, `D`, `S`, `m0_bnd_ont.json`) verifying
    /// unilateral clip-anchored `<INS>` loci, cross-tile OEA bucket merging, improper intra-chromosomal
    /// RF / `|tlen| >= 500` DP edges, self-echoed `SA:Z` deduplication, and tight `with_max_bytes` caps.
    #[test]
    fn clip_anchored_oea_intra_dp_rf_and_tight_graph_budget_edge_cases() {
        const SRR6376_SEQ: &[u8] = b"TAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTACCATCTGTAGCTGGCTTTCATACCTAAATTGCTTAGAGATGAA";
        const SRR6376_QUAL: &[u8] = b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEE<AA<AA";

        let mut g = GlobalSvGraph::default();
        assert_eq!(g.partition_count(), 0);
        assert_eq!(g.total_retained_edges(), 0);
        assert_eq!(g.max_normal_tlen(), DEFAULT_FALLBACK_MAX_NORMAL_TLEN);
        assert_eq!(g.tlen_hist().bins().len(), TLEN_HIST_BINS);
        assert_eq!(TlenHistogram::default().total_observations(), 0);

        // 1. Unilateral clip-anchored `<INS>` locus (`3` Tumor `+` anchors + `1` Normal `+` anchor merged across 2 tiles):
        let mut sk1 = TileSvSketch::new(12, Pos1(28_033_900), Pos1(28_033_956));
        assert_eq!(sk1.tile_tid(), 12);
        assert_eq!(sk1.owned_start(), Pos1(28_033_900));
        assert_eq!(sk1.owned_end(), Pos1(28_033_956));
        for qn in ["SRR15006376.189522", "SRR15006484.3789326"] {
            let r = make_verbatim_sam_record(
                qn,
                73,
                "chr13",
                28_033_956,
                28_034_083,
                60,
                "128=1I9S",
                None,
                None,
                0,
                SRR6376_SEQ,
                SRR6376_QUAL,
                None,
                None,
                None,
            );
            sk1.observe_record(&r, true, true, false, tid_for_hg008_chr);
        }
        let mut sk2 = TileSvSketch::new(12, Pos1(28_033_957), Pos1(28_035_000));
        let r3 = make_verbatim_sam_record(
            "SRR15006484.4398611",
            73,
            "chr13",
            28_033_958,
            28_034_085,
            60,
            "120=1D8X10S",
            None,
            None,
            0,
            SRR6376_SEQ,
            SRR6376_QUAL,
            None,
            None,
            None,
        );
        sk2.observe_record(&r3, true, true, false, tid_for_hg008_chr);
        sk2.observe_record(&r3, false, true, false, tid_for_hg008_chr);

        // Intra-chromosomal improper RF (`-+`, `RNEXT = "="`) + self-echoed EQX `SA:Z:` + `< 50 bp` intra-SA skip:
        for (i, qn) in [
            "SRR15006484.3273711",
            "SRR15006484.4311935",
            "SRR15006484.3963661",
        ]
        .iter()
        .enumerate()
        {
            let rf = make_verbatim_sam_record(
                qn,
                81, // paired (1) + rev (16) + R1 (64), mate fwd (+), improper (!0x2)
                "chr13",
                28_034_000 + (i as u32),
                28_034_137 + (i as u32),
                60,
                "138M",
                Some("="),
                Some(28_034_650),
                -650,
                SRR6376_SEQ,
                SRR6376_QUAL,
                // Self-echoed SA + `< 50 bp` intra-contig SA (`28034020`, skipped!) + valid `>= 50 bp` EQX SA:
                Some("chr13,28034000,-,138M,60,0;chr13,28034020,-,20S118=,60,0;"),
                Some("130=1D7X"),
                Some(55),
            );
            sk2.observe_record(&rf, true, false, false, tid_for_hg008_chr);
        }

        g.merge_tile_sketch(sk1);
        g.merge_tile_sketch(sk2);
        assert_eq!(g.partition_count(), 1);
        assert_eq!(g.total_retained_edges(), 3);

        let loci = g.collect_oea_ins_loci();
        assert_eq!(loci.len(), 1);
        assert!(!loci[0].is_bilateral);
        assert_eq!(loci[0].tumor_total_count(), 3);
        assert_eq!(loci[0].normal_total_count(), 1);
        let first_bucket = g.oea_anchors.values().next().unwrap();
        assert_eq!(first_bucket.count(), 4);

        let cands = g.finalize_clusters(&BTreeMap::new());
        assert_eq!(cands.len(), 1);
        assert_eq!(cands[0].orient, BndOrientation::MinusPlus);
        assert_eq!(cands[0].tumor_dp, 3);
        assert_eq!(cands[0].normal_total_support(), 0);
        assert!((cands[0].mean_mapq2 - 55.0).abs() < 1e-9);

        // 2. Tight custom `with_max_bytes` (`min_bytes`) rejects new partition, OEA bucket, and unplaced hash cleanly:
        let mut tiny = GlobalSvGraph::with_max_bytes(1);
        let mut sk_tiny = TileSvSketch::new(12, Pos1(28_033_000), Pos1(28_035_000));
        sk_tiny.observe_record(&r3, true, true, false, tid_for_hg008_chr);
        let rf_one = make_verbatim_sam_record(
            "SRR15006484.3273711",
            81,
            "chr13",
            28_034_000,
            28_034_137,
            60,
            "138M",
            Some("="),
            Some(28_034_900),
            -900,
            SRR6376_SEQ,
            SRR6376_QUAL,
            None,
            None,
            None,
        );
        sk_tiny.observe_record(&rf_one, true, false, false, tid_for_hg008_chr);
        tiny.merge_tile_sketch(sk_tiny);
        assert!(tiny.overflowed());
        assert_eq!(tiny.approx_bytes(), tiny.max_bytes());
        assert_eq!(tiny.dropped_edges(), 1);
        assert_eq!(tiny.dropped_oea_anchors(), 1);
        assert!(tiny.unplaced_qname_hashes().is_empty());
    }

    /// Real-data provenance:
    /// Models overlapping paired-end amplicon alignments from `C08-D3` (*FLT3* `54 bp` span,
    /// `pos == pnext` dovetail) and `C06-D4` Wroclaw (*CALR* exon 9 `250 bp` amplicon) alongside
    /// `HG008 SV_8` (`279 bp` `--` intra-chromosomal inversion) and `>= 500 bp` non-overlapping RF
    /// tandem-duplication pairs (`SV_140/SV_187`), verifying [`is_discordant_intra_pair`].
    #[test]
    fn is_discordant_intra_pair_rejects_pos_eq_pnext_and_overlap_rf_while_keeping_same_strand_and_500bp_rf(
    ) {
        // 1. `pos == pnext` (`aln_start == mate_start`) opposite-strand (`-+` and `+-`) rejected:
        assert!(!is_discordant_intra_pair(
            false,
            true,
            false,
            Pos1(28_034_000),
            Pos1(28_034_149),
            Pos1(28_034_000),
            150,
            None,
        ));
        assert!(!is_discordant_intra_pair(
            false,
            false,
            true,
            Pos1(28_034_000),
            Pos1(28_034_149),
            Pos1(28_034_000),
            150,
            Some(1_000),
        ));

        // 2. Overlapping / dovetail outward RF (`coord_span < read_aln_len`) rejected even if `abs_tlen >= 500`:
        //    (`rec` `-` at `1000..=1149` (`150 bp`), `mate` `+` at `1054` -> `coord_span = 54 < 150`):
        assert!(!is_discordant_intra_pair(
            false,
            true,
            false,
            Pos1(28_034_000),
            Pos1(28_034_149),
            Pos1(28_034_054),
            54,
            None,
        ));
        assert!(!is_discordant_intra_pair(
            false,
            true,
            false,
            Pos1(28_034_000),
            Pos1(28_034_149),
            Pos1(28_034_120),
            600,
            None,
        ));
        // Symmetric (`rec` `+` downstream at `1120..=1269`, `mate` `-` upstream at `1000` -> `coord_span = 120 < 150`):
        assert!(!is_discordant_intra_pair(
            false,
            false,
            true,
            Pos1(28_034_120),
            Pos1(28_034_269),
            Pos1(28_034_000),
            600,
            None,
        ));

        // 3. Non-overlapping short amplicon RF (`250 bp` `CALR` exon 9, `eff_span < 500`) and `is_proper` RF rejected:
        assert!(!is_discordant_intra_pair(
            false,
            true,
            false,
            Pos1(13_049_400),
            Pos1(13_049_549),
            Pos1(13_049_650),
            250,
            None,
        ));
        assert!(!is_discordant_intra_pair(
            true,
            true,
            false,
            Pos1(13_049_400),
            Pos1(13_049_549),
            Pos1(13_050_100),
            700,
            None,
        ));

        // 4. Same-strand (`++` and `--`) short intra-chromosomal inversions (`70 bp` & `279 bp` `HG008 SV_8`) KEPT:
        assert!(is_discordant_intra_pair(
            false,
            false,
            false,
            Pos1(80_401_505),
            Pos1(80_401_574),
            Pos1(80_401_575),
            70,
            Some(3_500),
        ));
        assert!(is_discordant_intra_pair(
            true,
            true,
            true,
            Pos1(80_401_505),
            Pos1(80_401_647),
            Pos1(80_401_784),
            279,
            Some(3_500),
        ));

        // 5. Genuine `>= 500 bp` non-overlapping improper outward RF (`coord_span >= read_aln_len`, `eff_span >= 500`) KEPT:
        assert!(is_discordant_intra_pair(
            false,
            true,
            false,
            Pos1(11_196_165),
            Pos1(11_196_315),
            Pos1(11_196_665),
            500,
            Some(3_500),
        ));
        assert!(is_discordant_intra_pair(
            false,
            false,
            true,
            Pos1(11_196_665),
            Pos1(11_196_815),
            Pos1(11_196_165),
            651,
            Some(3_500),
        ));

        // 6. Inward FR (`+-`): proper `<= 10,000` rejected, proper `> 10,000` kept; improper respects `max_normal_tlen_opt`:
        assert!(!is_discordant_intra_pair(
            true,
            false,
            true,
            Pos1(10_000),
            Pos1(10_150),
            Pos1(12_800),
            2_950,
            Some(3_500),
        ));
        assert!(is_discordant_intra_pair(
            true,
            false,
            true,
            Pos1(10_000),
            Pos1(10_150),
            Pos1(20_200),
            10_001,
            Some(3_500),
        ));
        assert!(!is_discordant_intra_pair(
            false,
            false,
            true,
            Pos1(10_000),
            Pos1(10_150),
            Pos1(12_800),
            2_950,
            Some(3_500),
        ));
        assert!(is_discordant_intra_pair(
            false,
            false,
            true,
            Pos1(10_000),
            Pos1(10_150),
            Pos1(13_600),
            3_750,
            Some(3_500),
        ));
    }

    /// Real-data provenance:
    /// Models `C12-D3_AVITI_LngInsert_34x` (`chr21`, proper-pair R1 insert distribution `~2.2–2.8 kbp`
    /// yielding `max_normal_tlen ~ 3,960 bp` while `cluster_radius` clamps to `1,500 bp`), using
    /// verbatim `HG008 SV_1` read sequence/quality bytes:
    /// - Concordant/improper intra-chromosomal `PlusMinus` (`+-`) DP clusters with `pos2 - pos1 < max_normal_tlen`
    ///   (`2,400 bp`) are DROPPED by [`GlobalSvGraph::finalize_clusters`];
    /// - Intra-chromosomal `PlusMinus` `SplitRead` (`SA:Z:`) clusters (`900 bp < max_normal_tlen`) are KEPT;
    /// - True large intra-chromosomal `PlusMinus` DP clusters (`pos2 - pos1 >= max_normal_tlen`, `5,500 bp`) are KEPT.
    #[test]
    fn c12_d3_long_insert_max_normal_tlen_drops_intra_plus_minus_dp_while_keeping_split_reads() {
        const VERBATIM_SEQ: &[u8] = b"AACTTCTTTTCAGAAATGTCTACTCAGATCTTTTGTCCATTTTTAAATTGGATTATTAGATTTTTTTCCTATTGAGTTGTCTGAGATTACAATCTTATTAAAAGAAGTAAAGTATAATTTATTGAGGTTACTTTCTTAATGGTAGTTGGAA";
        const VERBATIM_QUAL: &[u8] = b"FFFF,FFF:FF:FFFFFFFFFFFFFFFFF,FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFF:FFFFFFFF:FFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF";

        let mut sk = TileSvSketch::new(0, Pos1(1), Pos1(50_000_000));

        // 1. Seed 48 proper-pair R1 reads (`flag = 99`, `MAPQ = 60`) with `TLEN` in `2,200..2,800 bp`:
        for idx in 0..48u32 {
            let tlen = 2_200 + (idx % 3) * 300; // 2200, 2500, 2800
            let pos = 100_000 + idx * 20;
            let r1_proper = make_verbatim_sam_record(
                &format!("C12D3:PROPER:{idx}"),
                99,
                "chr1",
                pos,
                pos + 150,
                60,
                "151M",
                Some("="),
                Some(pos + tlen - 150),
                tlen as i32,
                VERBATIM_SEQ,
                VERBATIM_QUAL,
                None,
                Some("151M"),
                Some(60),
            );
            sk.observe_record(&r1_proper, true, false, false, tid_for_hg008_chr);
        }
        // None of the proper pairs (`<= 2,800 bp <= 10,000 bp`) should have emitted discordant edges!
        assert!(sk.edges().is_empty());

        // 2. Add 4 improper FR (`+-`, `flag = 97` = `0x1 | 0x20 | 0x40`) pairs at
        //    `chr1:500_000 <-> chr1:502_400` (`pos2 - pos1 ~ 2,250 < max_normal_tlen`):
        //    captured in tile sketch (since `>= 500`), MUST be dropped in `finalize_clusters`!
        for idx in 0..4u32 {
            let pos = 500_000 + idx * 5;
            let dp_sub_tlen = make_verbatim_sam_record(
                &format!("C12D3:SUB_TLEN_DP:{idx}"),
                97,
                "chr1",
                pos,
                pos + 150,
                60,
                "151M",
                Some("="),
                Some(502_400 + idx * 5),
                2_550,
                VERBATIM_SEQ,
                VERBATIM_QUAL,
                None,
                Some("151M"),
                Some(60),
            );
            sk.observe_record(&dp_sub_tlen, true, false, false, tid_for_hg008_chr);
        }

        // 3. Add 2 `SA:Z:` split reads (`PlusMinus` `t[p[`) for a genuine `900 bp` deletion at
        //    `chr1:700_085 -> chr1:700_985` (`900 < max_normal_tlen`): MUST be KEPT!
        for idx in 0..2u32 {
            let sr_del = make_verbatim_sam_record(
                &format!("C12D3:TRUE_SR_DEL:{idx}"),
                99,
                "chr1",
                700_001,
                700_085,
                60,
                "85M66S",
                Some("="),
                Some(701_100),
                1_250,
                VERBATIM_SEQ,
                VERBATIM_QUAL,
                Some("chr1,700985,+,85S66M,60,0;"),
                Some("151M"),
                Some(60),
            );
            sk.observe_record(&sr_del, true, false, false, tid_for_hg008_chr);
        }

        // 4. Add 4 improper FR (`+-`, `flag = 97` = `0x1 | 0x20 | 0x40`) pairs spanning `5,500 bp`
        //    (`> max_normal_tlen`) at `chr1:900_000 <-> chr1:905_650`: MUST be KEPT!
        for idx in 0..4u32 {
            let pos = 900_000 + idx * 5;
            let dp_large = make_verbatim_sam_record(
                &format!("C12D3:LARGE_DP:{idx}"),
                97,
                "chr1",
                pos,
                pos + 150,
                60,
                "151M",
                Some("="),
                Some(905_650 + idx * 5),
                5_800,
                VERBATIM_SEQ,
                VERBATIM_QUAL,
                None,
                Some("151M"),
                Some(60),
            );
            sk.observe_record(&dp_large, true, false, false, tid_for_hg008_chr);
        }

        let mut graph = GlobalSvGraph::new();
        graph.merge_tile_sketch(sk);
        let max_tlen = graph.max_normal_tlen();
        assert!(
            (3_500..=5_000).contains(&max_tlen),
            "expected C12-D3 max_normal_tlen in 3500..=5000, got {max_tlen}"
        );
        assert_eq!(
            graph.cluster_radius(),
            MAX_CLUSTER_RADIUS_BP,
            "cluster_radius must clamp at 1,500 bp"
        );

        let cands = graph.finalize_clusters(&BTreeMap::new());
        assert_eq!(
            cands.len(),
            2,
            "sub-max_normal_tlen DP cluster must be dropped"
        );
        // First surviving candidate: `900 bp` SR deletion (`tumor_sr == 2`):
        assert_eq!(cands[0].bp1_est, Pos1(700_085));
        assert_eq!(cands[0].bp2_est, Pos1(700_985));
        assert_eq!(cands[0].orient, BndOrientation::PlusMinus);
        assert_eq!(cands[0].tumor_sr, 2);
        // Second surviving candidate: `>= max_normal_tlen` (`~5,500 bp`) DP cluster (`tumor_dp == 4`):
        assert!(cands[1].bp1_est.0 >= 900_150 && cands[1].bp2_est.0 >= 905_650);
        assert_eq!(cands[1].orient, BndOrientation::PlusMinus);
        assert_eq!(cands[1].tumor_dp, 4);
    }

    /// Real-data provenance:
    /// Verbatim `HG008 SV_8` (`chr2:80401505 <-> chr2:80401784`, `--`/`++` sequence & quality bytes
    /// from `C03-D1_HG008_T_195x.cram`, `scratch/m0/m0_bnd_ont.json`) and `SV_1` (`chr1 <-> chr5`)
    /// verifying that zero-span intra-chromosomal DP self-edges (`rec_tid == mate_tid && bp_self == bp_mate`)
    /// are skipped in [`TileSvSketch::observe_record`] without suppressing valid `SA:Z:` split edges
    /// on the same alignment or inter-chromosomal pairs at identical numeric coordinates.
    #[test]
    fn zero_span_intra_chr_dp_self_edges_rejected_while_preserving_sa_and_inter_chr() {
        const SV8_SEQ: &[u8] = b"TGACTAGAGGTAATGTGTGCTATGGAGAGTGTGTGGCAAAACACTGTTTTTTTTTTTTCTGTCTCTTACAAATGAGGCATTTTGGGAGATTCTGACTTCATGTACCTCTGGTGGCACCTTAAAATCTCTGTCATAACAAGCTTCCTACTTA";
        const SV8_QUAL: &[u8] = b"FFFFFFFFFFFFFFFFFFFFFFFFFFF,FFF,FFF:FFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF";

        let mut sk = TileSvSketch::new(1, Pos1(1), Pos1(250_000_000));

        // 1. Reverse-reverse (`--`, `flag = 113`) intra-chr self-edge (`bp_self == bp_mate == 80_401_505`):
        let zero_rev = make_verbatim_sam_record(
            "HG008:SV8:ZERO_REV",
            113,
            "chr2",
            80_401_505,
            80_401_655,
            60,
            "151M",
            Some("="),
            Some(80_401_505),
            0,
            SV8_SEQ,
            SV8_QUAL,
            None,
            Some("151M"),
            Some(60),
        );
        sk.observe_record(&zero_rev, true, false, false, tid_for_hg008_chr);
        assert!(
            sk.edges().is_empty(),
            "zero-span intra-chr `--` DP self-edge must be skipped"
        );

        // 2. Forward-forward (`++`, `flag = 65`) intra-chr self-edges (both with `MC` yielding
        //    `mate_end == aln_end` and without `MC` where `mate_start == aln_end`):
        let zero_fwd_with_mc = make_verbatim_sam_record(
            "HG008:SV8:ZERO_FWD_MC",
            65,
            "chr2",
            80_401_505,
            80_401_655,
            60,
            "151M",
            Some("chr2"),
            Some(80_401_505),
            0,
            SV8_SEQ,
            SV8_QUAL,
            None,
            Some("151M"),
            Some(60),
        );
        let zero_fwd_no_mc = make_verbatim_sam_record(
            "HG008:SV8:ZERO_FWD_NOMC",
            65,
            "chr2",
            80_401_505,
            80_401_655,
            60,
            "151M",
            Some("="),
            Some(80_401_655),
            0,
            SV8_SEQ,
            SV8_QUAL,
            None,
            None,
            Some(60),
        );
        sk.observe_record(&zero_fwd_with_mc, true, false, false, tid_for_hg008_chr);
        sk.observe_record(&zero_fwd_no_mc, true, false, false, tid_for_hg008_chr);
        assert!(
            sk.edges().is_empty(),
            "zero-span intra-chr `++` DP self-edges (with or without MC) must be skipped"
        );

        // 3. Zero-span DP self-mate on a record that ALSO carries a valid `SA:Z:` split transition
        //    (`SV_8` `chr2:80401505 -> chr2:80401784`) must still record the `SplitRead` edge:
        let zero_dp_with_valid_sa = make_verbatim_sam_record(
            "A00433:815:HM22JDSX7:2:1568:13792:25755",
            113,
            "chr2",
            80_401_505,
            80_401_578,
            60,
            "77S74M",
            Some("="),
            Some(80_401_505),
            0,
            SV8_SEQ,
            SV8_QUAL,
            Some("chr2,80401784,+,80S71M,60,0;"),
            Some("151M"),
            Some(60),
        );
        sk.observe_record(
            &zero_dp_with_valid_sa,
            true,
            false,
            false,
            tid_for_hg008_chr,
        );
        assert_eq!(sk.edges().len(), 1);
        assert_eq!(sk.edges()[0].kind, EdgeKind::SplitRead);
        assert_eq!(sk.edges()[0].pos1, Pos1(80_401_505));
        assert_eq!(sk.edges()[0].pos2, Pos1(80_401_784));

        // 4. Inter-chromosomal (`chr1` <-> `chr5`) pair with identical numeric coordinate is KEPT:
        let mut inter_sk = TileSvSketch::new(0, Pos1(1), Pos1(250_000_000));
        let inter_same_coord = make_verbatim_sam_record(
            "HG008:SV1:INTER_SAME_POS",
            113,
            "chr1",
            23_272_628,
            23_272_778,
            60,
            "151M",
            Some("chr5"),
            Some(23_272_628),
            0,
            SV8_SEQ,
            SV8_QUAL,
            None,
            Some("151M"),
            Some(60),
        );
        inter_sk.observe_record(&inter_same_coord, true, false, false, tid_for_hg008_chr);
        assert_eq!(inter_sk.edges().len(), 1);
        assert_eq!(inter_sk.edges()[0].kind, EdgeKind::DiscordantPair);
        assert_eq!(inter_sk.edges()[0].abs_tlen, 0);
    }

    /// Real-data provenance:
    /// Verbatim `C08-D3 SRR15006376` & `SRR15006484` (*FLT3* `chr13:28033956..28034185`,
    /// `128M12S` & `14S101M`, `scratch/m0/m0_itd_calr.json`) verifying that Normal-first
    /// [`OeaAnchorBucket`] creation (both in-tile and across tile seams in [`GlobalSvGraph::merge_tile_sketch`])
    /// never contaminates Tumor `inner_pos_est` or Tumor `max_mapq`, guaranteeing `Tiled == Untiled`.
    #[test]
    fn normal_first_oea_anchor_bucket_preserves_tumor_inner_pos_mapq_and_tiled_eq_untiled() {
        const SRR6376_RIGHT_CLIP_SEQ: &[u8] = b"TAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTACCATCTGTAGCTGGCTTTCATACCTAAATTGCTTAGAGATGAA";
        const SRR6376_RIGHT_CLIP_QUAL: &[u8] = b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEE<AA<AA";
        const SRR6376_LEFT_CLIP_SEQ: &[u8] = b"GGAGCCGGTCACCGGAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTAC";
        const SRR6376_LEFT_CLIP_QUAL: &[u8] = b"AE<AEAAAEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA";

        // Both `28_034_083` (Tumor `+` end) and `28_034_095` (Normal `+` end) share 64 bp bin
        // `(28_034_083 - 1) / 64 == 438_032` (`bin_pos = 28_034_049..=28_034_112`);
        // both `28_034_085` (Tumor `-` start) and `28_034_060` (Normal `-` start) share that same bin!
        let normal_fwd = make_verbatim_sam_record(
            "SRR15006376.norm_fwd",
            73,
            "chr13",
            28_033_955,
            28_034_095,
            60,
            "140M",
            None,
            None,
            0,
            SRR6376_RIGHT_CLIP_SEQ,
            SRR6376_RIGHT_CLIP_QUAL,
            None,
            None,
            None,
        );
        let normal_rev = make_verbatim_sam_record(
            "SRR15006376.norm_rev",
            89,
            "chr13",
            28_034_060,
            28_034_175,
            60,
            "115M",
            Some("="),
            Some(28_034_060),
            0,
            SRR6376_LEFT_CLIP_SEQ,
            SRR6376_LEFT_CLIP_QUAL,
            None,
            None,
            None,
        );
        let tumor_fwd_1 = make_verbatim_sam_record(
            "SRR15006376.189522",
            73,
            "chr13",
            28_033_956,
            28_034_083,
            42,
            "128M12S",
            None,
            None,
            0,
            SRR6376_RIGHT_CLIP_SEQ,
            SRR6376_RIGHT_CLIP_QUAL,
            None,
            None,
            None,
        );
        let tumor_fwd_2 = make_verbatim_sam_record(
            "SRR15006484.3789326",
            73,
            "chr13",
            28_033_956,
            28_034_081,
            38,
            "126M14S",
            None,
            None,
            0,
            SRR6376_RIGHT_CLIP_SEQ,
            SRR6376_RIGHT_CLIP_QUAL,
            None,
            None,
            None,
        );
        let tumor_rev_1 = make_verbatim_sam_record(
            "SRR15006376.1338164",
            89,
            "chr13",
            28_034_085,
            28_034_185,
            44,
            "14S101M",
            Some("="),
            Some(28_034_085),
            0,
            SRR6376_LEFT_CLIP_SEQ,
            SRR6376_LEFT_CLIP_QUAL,
            None,
            None,
            None,
        );
        let tumor_rev_2 = make_verbatim_sam_record(
            "SRR15006484.4704274",
            89,
            "chr13",
            28_034_087,
            28_034_187,
            40,
            "14S101M",
            Some("="),
            Some(28_034_087),
            0,
            SRR6376_LEFT_CLIP_SEQ,
            SRR6376_LEFT_CLIP_QUAL,
            None,
            None,
            None,
        );

        // 1. Untiled Tumor-first vs Untiled Normal-first vs Seam-split Tiled (`28_033_955` in Tile 1,
        //    `>= 28_033_956` in Tile 2 so Tile 1 creates a Normal-only `+` bucket first!):
        let mut sk_tumor_first = TileSvSketch::new(12, Pos1(28_033_900), Pos1(28_035_000));
        for r in [&tumor_fwd_1, &tumor_fwd_2, &tumor_rev_1, &tumor_rev_2] {
            sk_tumor_first.observe_record(r, true, true, false, tid_for_hg008_chr);
        }
        for r in [&normal_fwd, &normal_rev] {
            sk_tumor_first.observe_record(r, false, true, false, tid_for_hg008_chr);
        }
        let mut g_tumor_first = GlobalSvGraph::new();
        g_tumor_first.merge_tile_sketch(sk_tumor_first);

        let mut sk_normal_first = TileSvSketch::new(12, Pos1(28_033_900), Pos1(28_035_000));
        for r in [&normal_fwd, &normal_rev] {
            sk_normal_first.observe_record(r, false, true, false, tid_for_hg008_chr);
        }
        for r in [&tumor_fwd_1, &tumor_fwd_2, &tumor_rev_1, &tumor_rev_2] {
            sk_normal_first.observe_record(r, true, true, false, tid_for_hg008_chr);
        }
        let mut g_normal_first = GlobalSvGraph::new();
        g_normal_first.merge_tile_sketch(sk_normal_first);

        let mut g_tiled = GlobalSvGraph::new();
        let mut prev_end = 0u32;
        for (s, e) in [(28_033_900u32, 28_033_955u32), (28_033_956, 28_035_000)] {
            let mut sk = TileSvSketch::new(12, Pos1(s), Pos1(e)).with_prev_covered_end(prev_end);
            prev_end = e;
            for r in [&normal_fwd, &normal_rev] {
                sk.observe_record(r, false, true, false, tid_for_hg008_chr);
            }
            for r in [&tumor_fwd_1, &tumor_fwd_2, &tumor_rev_1, &tumor_rev_2] {
                sk.observe_record(r, true, true, false, tid_for_hg008_chr);
            }
            g_tiled.merge_tile_sketch(sk);
        }

        let loci_tf = g_tumor_first.collect_oea_ins_loci();
        let loci_nf = g_normal_first.collect_oea_ins_loci();
        let loci_tiled = g_tiled.collect_oea_ins_loci();
        assert_eq!(loci_tf.len(), 1);
        assert_eq!(loci_tf, loci_nf, "Normal-first == Tumor-first OEA parity");
        assert_eq!(loci_tf, loci_tiled, "Tiled == Untiled OEA parity");
        assert_eq!(loci_tiled[0].pos_est, Pos1(28_034_084));
        assert_eq!(
            loci_tiled[0].max_mapq, 44,
            "Tumor max_mapq (44) must not be inflated by Normal MAPQ (60)"
        );
        for b in g_tiled.oea_anchors.values() {
            assert_eq!(b.normal_max_mapq, 60);
            assert!(b.max_mapq <= 44);
        }

        // 2. Low-MAPQ Tumor OEA (`MAPQ = 15 < 20`) + high-MAPQ Normal OEA (`MAPQ = 60`) must NOT
        //    pass `build_oea_ins_locus` `max_mapq >= MIN_TLEN_HIST_MAPQ (20)`:
        let mut sk_low_t = TileSvSketch::new(12, Pos1(28_033_900), Pos1(28_035_000));
        sk_low_t.observe_record(&normal_fwd, false, true, false, tid_for_hg008_chr);
        for mut r in [tumor_fwd_1, tumor_fwd_2, tumor_rev_1] {
            r.mapping_quality = Some(15);
            sk_low_t.observe_record(&r, true, true, false, tid_for_hg008_chr);
        }
        let mut g_low_t = GlobalSvGraph::new();
        g_low_t.merge_tile_sketch(sk_low_t);
        assert!(
            g_low_t.collect_oea_ins_loci().is_empty(),
            "Normal MAPQ=60 must not rescue Tumor MAPQ=15 OEA buckets past MIN_TLEN_HIST_MAPQ"
        );
    }

    /// Real-data provenance:
    /// Verbatim `HG008 SV_1` (`chr1:23272628 <-> chr5:52747359`, `C03-D1_HG008_T_195x.cram`,
    /// `scratch/m0/m0_bnd_ont.json`) verifying `O(E)` `seed_pos1 / radius` bucketed clustering
    /// across bucket boundaries (`b - 1`, `b`, `b + 1`), deterministic earliest-cluster tie-breaking,
    /// singleton `BTreeMap`-deferred noise absorption, and [`sorted_disjoint_contains`] /
    /// [`sorted_disjoint_overlaps`].
    #[test]
    fn bucketed_finalize_clusters_cross_bucket_tiebreak_singleton_noise_and_disjoint_bed_helpers() {
        const SV1_SEQ: &[u8] = b"AACTTCTTTTCAGAAATGTCTACTCAGATCTTTTGTCCATTTTTAAATTGGATTATTAGATTTTTTTCCTATTGAGTTGTCTGAGATTACAATCTTATTAAAAGAAGTAAAGTATAATTTATTGAGGTTACTTTCTTAATGGTAGTTGGAA";
        const SV1_QUAL: &[u8] = b"FFFF,FFF:FF:FFFFFFFFFFFFFFFFF,FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFF:FFFFFFFF:FFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF";

        // Default `radius = 1,000`: place SR cluster A seed at `23_272_900` (bucket `23_272`, `b - 1`)
        // and SR cluster B seed at `23_274_300` (bucket `23_274`, `b + 1`, `1,400 > 1,000` apart so
        // A and B stay distinct) on identical `chr5:52747359`, plus an equidistant DP read at
        // `pos1 = 23_273_600` (bucket `23_273`, `b`, `700 bp` from both A in `b - 1` and B in `b + 1`),
        // proving `b - 1..=b + 1` are probed and equal-distance ties pick earlier `c_idx` (`A`)!
        let mut sk = TileSvSketch::new(0, Pos1(1), Pos1(250_000_000));
        for (i, seed_start) in [23_272_816u32, 23_272_816, 23_274_216, 23_274_216]
            .into_iter()
            .enumerate()
        {
            let sr = make_verbatim_sam_record(
                &format!("HG008:SV1:BUCKET_SR:{i}"),
                147,
                "chr1",
                seed_start,
                seed_start + 84,
                60,
                "85M66S",
                Some("chr1"),
                Some(seed_start - 200),
                -285,
                SV1_SEQ,
                SV1_QUAL,
                Some("chr5,52747294,+,66M85S,60,0;"),
                Some("151M"),
                Some(60),
            );
            sk.observe_record(&sr, true, false, false, tid_for_hg008_chr);
        }
        // Equidistant DP read (`bp_self = aln_end = 23_273_600`, `bp_mate = 52_747_359`):
        // `d(A) = |23273600 - 23272900| + 0 = 700`, `d(B) = |23273600 - 23274300| + 0 = 700`.
        // Also add a DP read in bucket `23_275` (`pos1 = 23_275_100`) within `800 <= 1,000` of B (`23_274`)!
        let dp_tie = make_verbatim_sam_record(
            "HG008:SV1:DP_EQUIDISTANT",
            65,
            "chr1",
            23_273_450,
            23_273_600,
            60,
            "151M",
            Some("chr5"),
            Some(52_747_209),
            0,
            SV1_SEQ,
            SV1_QUAL,
            None,
            Some("151M"),
            Some(60),
        );
        let dp_next_bucket = make_verbatim_sam_record(
            "HG008:SV1:DP_BUCKET_PLUS1",
            65,
            "chr1",
            23_274_950,
            23_275_100,
            60,
            "151M",
            Some("chr5"),
            Some(52_747_209),
            0,
            SV1_SEQ,
            SV1_QUAL,
            None,
            Some("151M"),
            Some(60),
        );
        sk.observe_record(&dp_tie, true, false, false, tid_for_hg008_chr);
        sk.observe_record(&dp_next_bucket, true, false, false, tid_for_hg008_chr);

        // Scatter 4,000 singleton DP noise fragments (`3,000 bp` apart, 1 fragment per cluster,
        // exercising inline singleton deferral with R1+R2 same-qname update on the first 16):
        for idx in 0..4_000u32 {
            let p = 30_000_000 + idx * 3_000;
            let noise = make_verbatim_sam_record(
                &format!("HG008:NOISE_SINGLETON:{idx}"),
                65,
                "chr1",
                p,
                p + 150,
                60,
                "151M",
                Some("chr5"),
                Some(10_000_000 + idx * 3_000),
                0,
                SV1_SEQ,
                SV1_QUAL,
                None,
                Some("151M"),
                Some(60),
            );
            sk.observe_record(&noise, true, false, false, tid_for_hg008_chr);
            if idx < 16 {
                // Same-fragment duplicate observation stays inline without allocating a BTreeMap:
                sk.observe_record(&noise, true, false, false, tid_for_hg008_chr);
            }
        }

        let mut graph = GlobalSvGraph::new();
        graph.merge_tile_sketch(sk);
        let cands = graph.finalize_clusters(&BTreeMap::new());
        assert_eq!(cands.len(), 2);
        assert_eq!(cands[0].bp1_est, Pos1(23_272_900));
        assert_eq!(cands[0].tumor_sr, 2);
        assert_eq!(
            cands[0].tumor_dp, 1,
            "equidistant cross-bucket DP must tie-break to earlier cluster A"
        );
        assert_eq!(cands[1].bp1_est, Pos1(23_274_300));
        assert_eq!(cands[1].tumor_sr, 2);
        assert_eq!(
            cands[1].tumor_dp, 1,
            "b + 1 bucket DP edge within radius must join cluster B in b"
        );

        // Verify `sorted_disjoint_contains` and `sorted_disjoint_overlaps` directly:
        let merged = normalize_bed_intervals(&[
            (23_272_500, 23_272_700),
            (23_273_300, 23_273_500),
            (23_272_650, 23_272_800),
        ]);
        assert_eq!(
            merged,
            vec![(23_272_500, 23_272_800), (23_273_300, 23_273_500)]
        );
        assert!(!sorted_disjoint_contains(&merged, Pos1(0)));
        assert!(!sorted_disjoint_contains(&merged, Pos1(23_272_499)));
        assert!(sorted_disjoint_contains(&merged, Pos1(23_272_500)));
        assert!(sorted_disjoint_contains(&merged, Pos1(23_272_800)));
        assert!(!sorted_disjoint_contains(&merged, Pos1(23_273_000)));
        assert!(sorted_disjoint_contains(&merged, Pos1(23_273_401)));

        assert!(!sorted_disjoint_overlaps(
            &merged,
            Pos1(0),
            Pos1(23_272_600)
        ));
        assert!(!sorted_disjoint_overlaps(
            &merged,
            Pos1(23_272_600),
            Pos1(23_272_500)
        ));
        assert!(!sorted_disjoint_overlaps(
            &merged,
            Pos1(23_272_801),
            Pos1(23_273_299)
        ));
        assert!(sorted_disjoint_overlaps(
            &merged,
            Pos1(23_272_400),
            Pos1(23_272_500)
        ));
        assert!(sorted_disjoint_overlaps(
            &merged,
            Pos1(23_272_800),
            Pos1(23_273_299)
        ));
        assert!(sorted_disjoint_overlaps(
            &merged,
            Pos1(23_272_100),
            Pos1(23_274_000)
        ));
    }

    /// Real-data provenance:
    /// Verbatim `HG008 SV_1` `151 bp` read sequence & quality bytes (`C03-D1_HG008_T_195x.cram`,
    /// `chr1:23272262..23273400`) verifying that intra-chromosomal `PlusMinus` (`+-`) discordant
    /// pairs spanning a `450 bp` deletion just above `max_normal_tlen` (`|TLEN| = 751 >= 632`,
    /// while inner gap `pos2 - pos1 = 450 < 632`) are retained identically **with and without**
    /// optional `MC:Z:` tags across both R1 and R2, while pairs with `|TLEN| < max_normal_tlen`
    /// (`540 < 632`) are dropped both ways.
    #[test]
    fn outer_abs_tlen_plus_minus_filter_consistent_with_and_without_mc_tags() {
        const VERBATIM_SEQ: &[u8] = b"AACTTCTTTTCAGAAATGTCTACTCAGATCTTTTGTCCATTTTTAAATTGGATTATTAGATTTTTTTCCTATTGAGTTGTCTGAGATTACAATCTTATTAAAAGAAGTAAAGTATAATTTATTGAGGTTACTTTCTTAATGGTAGTTGGAA";
        const VERBATIM_QUAL: &[u8] = b"FFFF,FFF:FF:FFFFFFFFFFFFFFFFF,FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFF:FFFFFFFF:FFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF";

        let run_case = |mc_opt: Option<&str>| -> Vec<BndClusterCandidate> {
            let mut sk = TileSvSketch::new(0, Pos1(1), Pos1(50_000_000));
            // Seed 64 proper-pair R1 reads (`TLEN` in `310, 340, 370` -> `med = 344, mad = 32` -> `max_normal_tlen = 536..632`):
            for idx in 0..64u32 {
                let tlen = 310 + (idx % 4) * 30; // 310, 340, 370, 400 -> med ~ 360, mad = 32 -> max_normal_tlen = 552..648
                let pos = 23_100_000 + idx * 20;
                let r1 = make_verbatim_sam_record(
                    &format!("HG008:BASE_PROPER:{idx}"),
                    99,
                    "chr1",
                    pos,
                    pos + 150,
                    60,
                    "151M",
                    Some("="),
                    Some(pos + tlen - 150),
                    tlen as i32,
                    VERBATIM_SEQ,
                    VERBATIM_QUAL,
                    None,
                    mc_opt,
                    Some(60),
                );
                sk.observe_record(&r1, true, false, false, tid_for_hg008_chr);
            }

            // 1. True `450 bp` deletion cluster: R1 `+` at `23_272_500..=23_272_650`,
            //    R2 `-` at `23_273_100..=23_273_250`:
            //    outer `|TLEN| = 751 >= max_normal_tlen`, inner gap `pos2 - pos1 = 450 < max_normal_tlen`!
            for idx in 0..3u32 {
                let r1_pos = 23_272_500 + idx * 4;
                let r2_pos = 23_273_100 + idx * 4;
                let qn = format!("HG008:DEL450:{idx}");
                let r1 = make_verbatim_sam_record(
                    &qn,
                    97, // paired + mate_rev + R1, improper
                    "chr1",
                    r1_pos,
                    r1_pos + 150,
                    60,
                    "151M",
                    Some("="),
                    Some(r2_pos),
                    751,
                    VERBATIM_SEQ,
                    VERBATIM_QUAL,
                    None,
                    mc_opt,
                    Some(60),
                );
                let r2 = make_verbatim_sam_record(
                    &qn,
                    145, // paired + rev + R2, improper
                    "chr1",
                    r2_pos,
                    r2_pos + 150,
                    60,
                    "151M",
                    Some("="),
                    Some(r1_pos),
                    -751,
                    VERBATIM_SEQ,
                    VERBATIM_QUAL,
                    None,
                    mc_opt,
                    Some(60),
                );
                sk.observe_record(&r1, true, false, false, tid_for_hg008_chr);
                sk.observe_record(&r2, true, false, false, tid_for_hg008_chr);
            }

            // 2. Sub-threshold improper `PlusMinus` pairs (`|TLEN| = 520 < max_normal_tlen`):
            for idx in 0..4u32 {
                let r1_pos = 23_500_000 + idx * 4;
                let r2_pos = r1_pos + 520 - 151;
                let qn = format!("HG008:SUB_NORM:{idx}");
                let r1 = make_verbatim_sam_record(
                    &qn,
                    97,
                    "chr1",
                    r1_pos,
                    r1_pos + 150,
                    60,
                    "151M",
                    Some("="),
                    Some(r2_pos),
                    520,
                    VERBATIM_SEQ,
                    VERBATIM_QUAL,
                    None,
                    mc_opt,
                    Some(60),
                );
                let r2 = make_verbatim_sam_record(
                    &qn,
                    145,
                    "chr1",
                    r2_pos,
                    r2_pos + 150,
                    60,
                    "151M",
                    Some("="),
                    Some(r1_pos),
                    -520,
                    VERBATIM_SEQ,
                    VERBATIM_QUAL,
                    None,
                    mc_opt,
                    Some(60),
                );
                sk.observe_record(&r1, true, false, false, tid_for_hg008_chr);
                sk.observe_record(&r2, true, false, false, tid_for_hg008_chr);
            }

            let mut g = GlobalSvGraph::new();
            g.merge_tile_sketch(sk);
            assert_eq!(g.max_normal_tlen(), 536);
            g.finalize_clusters(&BTreeMap::new())
        };

        let with_mc = run_case(Some("151M"));
        let without_mc = run_case(None);
        assert_eq!(with_mc.len(), 1);
        assert_eq!(without_mc.len(), 1);
        assert_eq!(with_mc[0].orient, BndOrientation::PlusMinus);
        assert_eq!(without_mc[0].orient, BndOrientation::PlusMinus);
        assert_eq!(with_mc[0].tumor_dp, 3);
        assert_eq!(without_mc[0].tumor_dp, 3);
        assert_eq!(with_mc[0].bp2_est, without_mc[0].bp2_est);
    }

    /// Real-data provenance:
    /// Models a right-skewed enzymatic-fragmentation WGS insert-size distribution (`total = 2,000 >= 1,000`,
    /// tight `300..332 bp` mode plus a `500..1,250 bp` right tail and `0.1%` chimeric `7,500 bp`
    /// proper-pair outliers, grounded on `C03-D1_HG008_T_195x` / `C12-D3_AVITI` insert profiles)
    /// verifying [`TlenHistogram::max_normal_tlen`] lifts to `p99_9 + 2 * mad` when `total >= 1,000`
    /// while ignoring `< 0.1%` chimeric outliers and preserving `median + 6 * mad` for `32 <= total < 1,000`.
    #[test]
    fn right_skewed_tlen_histogram_p99_9_tail_guard() {
        let mut skewed = TlenHistogram::new();
        for i in 0..1_600u32 {
            skewed.observe_tlen(304 + (i % 2) * 16); // bins 19 & 20 (`312..328 bp`), tight MAD = 16 bp
        }
        for i in 0..398u32 {
            // Smooth right tail spanning `500..1,250 bp`, placing the 1,998th observation (`p99_9`) at `1,250 bp`:
            skewed.observe_tlen(500 + (i * 750) / 397);
        }
        // `2` extreme `0.1%` chimeric outliers (`1,999th` and `2,000th` out of `2,000`; `p99_9_target = 1,998`):
        skewed.observe_tlen(7_500);
        skewed.observe_tlen(7_800);

        assert_eq!(skewed.total_observations(), 2_000);
        let med = skewed.median_bp().unwrap();
        let mad = skewed.mad_bp().unwrap();
        assert!((300..=360).contains(&med), "med={med}");
        assert!(mad <= 32, "mad={mad}");
        assert!(
            med + 6 * mad < 600,
            "unprotected med + 6*mad ({}) would clip the 600..1,250 bp right tail",
            med + 6 * mad
        );
        let guarded = skewed.max_normal_tlen();
        assert!(
            (1_240..=1_350).contains(&guarded),
            "expected right-skewed p99_9 + 2*mad bound in 1240..=1350 (ignoring 0.1% 7.5kb outliers), got {guarded}"
        );

        // Below `1,000` observations (`total = 500`), `max_normal_tlen` stays on `(med + 6 * mad).clamp(500, 10_000)`:
        let mut sub_1k = TlenHistogram::new();
        for i in 0..450u32 {
            sub_1k.observe_tlen(304 + (i % 2) * 16);
        }
        for _ in 0..50u32 {
            sub_1k.observe_tlen(1_250);
        }
        assert_eq!(sub_1k.total_observations(), 500);
        let sub_med = sub_1k.median_bp().unwrap();
        let sub_mad = sub_1k.mad_bp().unwrap();
        assert_eq!(
            sub_1k.max_normal_tlen(),
            (sub_med + 6 * sub_mad).clamp(MIN_MAX_NORMAL_TLEN_BP, MAX_MAX_NORMAL_TLEN_BP)
        );
    }

    /// Real-data provenance:
    /// Verbatim `HG008 SV_8` (`chr2:80401505 <-> chr2:80401784`, `--`/`++` sequence & quality bytes
    /// from `C03-D1_HG008_T_195x.cram`, `scratch/m0/m0_bnd_ont.json`) and `SV_1` (`chr1 <-> chr5`)
    /// verifying Fix A: intra-chromosomal same-strand (`++` or `--`) discordant pairs with breakpoint
    /// separation `< MIN_INTRA_SA_SPAN_BP` (`50 bp`, e.g. `1 bp`, `35 bp`, `49 bp`) are rejected in
    /// [`TileSvSketch::observe_record`], while `>= 50 bp` (`50 bp` and `SV_8` `279 bp`/`346 bp`)
    /// same-strand DP edges, `SA:Z:` split edges on the same alignment, and inter-chromosomal `< 50 bp`
    /// coordinate-difference DP edges are preserved.
    #[test]
    fn sub_50bp_intra_chr_same_strand_dp_rejected_while_preserving_sv8_sa_and_inter_chr() {
        const SV8_SEQ: &[u8] = b"TGACTAGAGGTAATGTGTGCTATGGAGAGTGTGTGGCAAAACACTGTTTTTTTTTTTTCTGTCTCTTACAAATGAGGCATTTTGGGAGATTCTGACTTCATGTACCTCTGGTGGCACCTTAAAATCTCTGTCATAACAAGCTTCCTACTTA";
        const SV8_QUAL: &[u8] = b"FFFFFFFFFFFFFFFFFFFFFFFFFFF,FFF,FFF:FFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF";

        let mut sk = TileSvSketch::new(1, Pos1(1), Pos1(250_000_000));

        // 1. `< 50 bp` (`1 bp`, `35 bp`, `49 bp`) intra-chr `--` (`flag = 113`) and `++` (`flag = 65`) DP edges -> rejected:
        for span in [1u32, 35, 49] {
            let rev_sub50 = make_verbatim_sam_record(
                &format!("HG008:SV8:REV_SPAN_{span}"),
                113,
                "chr2",
                80_401_505,
                80_401_655,
                60,
                "151M",
                Some("="),
                Some(80_401_505 + span),
                span as i32,
                SV8_SEQ,
                SV8_QUAL,
                None,
                Some("151M"),
                Some(60),
            );
            let fwd_mc_sub50 = make_verbatim_sam_record(
                &format!("HG008:SV8:FWD_MC_SPAN_{span}"),
                65,
                "chr2",
                80_401_505,
                80_401_655,
                60,
                "151M",
                Some("="),
                Some(80_401_505 + span),
                span as i32,
                SV8_SEQ,
                SV8_QUAL,
                None,
                Some("151M"),
                Some(60),
            );
            let fwd_nomc_sub50 = make_verbatim_sam_record(
                &format!("HG008:SV8:FWD_NOMC_SPAN_{span}"),
                65,
                "chr2",
                80_401_505,
                80_401_655,
                60,
                "151M",
                Some("="),
                Some(80_401_655 + span), // without MC, `bp_mate = mate_start = bp_self + span`
                span as i32,
                SV8_SEQ,
                SV8_QUAL,
                None,
                None,
                Some(60),
            );
            sk.observe_record(&rev_sub50, true, false, false, tid_for_hg008_chr);
            sk.observe_record(&fwd_mc_sub50, true, false, false, tid_for_hg008_chr);
            sk.observe_record(&fwd_nomc_sub50, true, false, false, tid_for_hg008_chr);
        }
        assert!(
            sk.edges().is_empty(),
            "intra-chr same-strand DP edges with < 50 bp breakpoint span must be rejected"
        );

        // 2. Exact `50 bp` boundary (`>= MIN_INTRA_SA_SPAN_BP`) + verbatim `SV_8` (`346 bp` DP) -> kept:
        let rev_50 = make_verbatim_sam_record(
            "HG008:SV8:REV_SPAN_50",
            113,
            "chr2",
            80_401_505,
            80_401_655,
            60,
            "151M",
            Some("="),
            Some(80_401_555),
            50,
            SV8_SEQ,
            SV8_QUAL,
            None,
            Some("151M"),
            Some(60),
        );
        let sv8_dp = make_verbatim_sam_record(
            "A00433:815:HM22JDSX7:2:1470:15989:5196",
            177,
            "chr2",
            80_401_505,
            80_401_647,
            60,
            "8S143M",
            Some("chr2"),
            Some(80_401_851),
            355,
            SV8_SEQ,
            SV8_QUAL,
            None,
            Some("151M"),
            Some(60),
        );
        // 3. `< 50 bp` (`35 bp`) `--` DP mate on an alignment carrying a valid `SV_8` `SA:Z:` split -> keeps SR only:
        let sub50_dp_with_valid_sa = make_verbatim_sam_record(
            "A00433:815:HM22JDSX7:2:1568:13792:25755",
            113,
            "chr2",
            80_401_505,
            80_401_578,
            60,
            "77S74M",
            Some("="),
            Some(80_401_540),
            35,
            SV8_SEQ,
            SV8_QUAL,
            Some("chr2,80401784,+,80S71M,60,0;"),
            Some("151M"),
            Some(60),
        );
        sk.observe_record(&rev_50, true, false, false, tid_for_hg008_chr);
        sk.observe_record(&sv8_dp, true, false, false, tid_for_hg008_chr);
        sk.observe_record(
            &sub50_dp_with_valid_sa,
            true,
            false,
            false,
            tid_for_hg008_chr,
        );
        assert_eq!(sk.edges().len(), 3);
        assert_eq!(sk.edges()[0].kind, EdgeKind::DiscordantPair);
        assert_eq!(sk.edges()[0].pos2.0 - sk.edges()[0].pos1.0, 50);
        assert_eq!(sk.edges()[1].kind, EdgeKind::DiscordantPair);
        assert_eq!(sk.edges()[1].pos2.0 - sk.edges()[1].pos1.0, 346);
        assert_eq!(sk.edges()[2].kind, EdgeKind::SplitRead);
        assert_eq!(sk.edges()[2].pos1, Pos1(80_401_505));
        assert_eq!(sk.edges()[2].pos2, Pos1(80_401_784));

        // 4. Inter-chromosomal (`chr1` <-> `chr5`) `++` pair with `20 bp < 50 bp` numeric coord diff -> kept:
        let mut inter_sk = TileSvSketch::new(0, Pos1(1), Pos1(250_000_000));
        let inter_20bp_diff = make_verbatim_sam_record(
            "HG008:SV1:INTER_20BP_DIFF",
            65,
            "chr1",
            23_272_500,
            23_272_650,
            60,
            "151M",
            Some("chr5"),
            Some(23_272_520),
            0,
            SV8_SEQ,
            SV8_QUAL,
            None,
            Some("151M"),
            Some(60),
        );
        inter_sk.observe_record(&inter_20bp_diff, true, false, false, tid_for_hg008_chr);
        assert_eq!(inter_sk.edges().len(), 1);
        assert_eq!(inter_sk.edges()[0].kind, EdgeKind::DiscordantPair);
    }

    /// Real-data provenance:
    /// Verbatim `HG008 SV_1` (`C03-D1_HG008_T_195x.cram`, `scratch/m0/m0_bnd_ont.json`) split reads
    /// mapped onto the `201 bp` local `chr1` reference window (`15..=101` `87M64S` and `17..=101`
    /// `85M66S`, breaking right at target start `Pos1(101)`) plus proper-pair `R1` alignments.
    ///
    /// Verifies Copilot 5064591156:
    /// 1. Target starting at `Pos1(101)` (`prev_covered_end == 0`) captures upstream-starting
    ///    reads `15..=101` and `17..=101` (and upstream-starting overlapping R1 proper pairs in
    ///    [`TlenHistogram::observe_record_owned`]) while rejecting non-overlapping `1..=100`;
    /// 2. Split, gapped, overlapping, and out-of-order target intervals with `prev_covered_end`
    ///    enforce strict single-owner acceptance (`Tiled == Untiled`).
    #[test]
    fn hg008_sv1_target_start_101_captures_upstream_overlapping_reads_and_single_owner_topologies()
    {
        const SR17_SEQ: &[u8] = b"AACTTCTTTTCAGAAATGTCTACTCAGATCTTTTGTCCATTTTTAAATTGGATTATTAGATTTTTTTCCTATTGAGTTGTCTGAGATTACAATCTTATTAAAAGAAGTAAAGTATAATTTATTGAGGTTACTTTCTTAATGGTAGTTGGAA";
        const SR17_QUAL: &[u8] = b"FFFF,FFF:FF:FFFFFFFFFFFFFFFFF,FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFF:FFFFFFFF:FFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF";
        const SR15_SEQ: &[u8] = b"ACAACTTCTTTTCAGAAATGTCTACTCAGATCTTTTGTCCATTTTTAAATTGGATTATTAGATTTTTTTCCTATTGAGTTGTCTGAGATTACAATCTTATTAAAAGAAGTAAAGTATAATTTATTGAGGTTACTTTCTTAATGGTAGTTGG";
        const SR15_QUAL: &[u8] = b"FFFFF:FFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFF:F:FF:FFFF:FFF:F,FFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFF:FFFFFFFFFF:F,FFF:F:FF:FFF:F";

        // Verbatim SV_1 split reads starting at `17` and `15` and ending right at `101` (`>= 101`!):
        let sv1_sr_17_101 = make_verbatim_sam_record(
            "A00433:815:HM22JDSX7:2:1367:14425:29982",
            147,
            "chr1",
            17,
            101,
            60,
            "85M66S",
            Some("chr1"),
            Some(1),
            -101,
            SR17_SEQ,
            SR17_QUAL,
            Some("chr5,36,+,66M85S,60,0;"),
            Some("151M"),
            None,
        );
        let sv1_sr_15_101 = make_verbatim_sam_record(
            "A00900:594:HJVHNDSX7:1:1106:20491:3474",
            129,
            "chr1",
            15,
            101,
            60,
            "87M64S",
            Some("chr5"),
            Some(1),
            0,
            SR15_SEQ,
            SR15_QUAL,
            Some("chr5,38,-,64M87S,60,0;"),
            Some("151M"),
            None,
        );
        // Upstream proper-pair R1 (`20..=170`, `151M`, overlaps `101..=201`):
        let upstream_proper_r1 = make_verbatim_sam_record(
            "HG008:SV1:PROPER_R1_20_170",
            99,
            "chr1",
            20,
            170,
            60,
            "151M",
            Some("="),
            Some(190),
            321,
            SR17_SEQ,
            SR17_QUAL,
            None,
            Some("151M"),
            Some(60),
        );
        // Upstream non-overlapping read (`1..=100`, `100M`, ends at `100 < 101`):
        let non_overlapping_1_100 = make_verbatim_sam_record(
            "HG008:SV1:NON_OV_1_100",
            65,
            "chr1",
            1,
            100,
            60,
            "100M",
            Some("chr5"),
            Some(50),
            0,
            &SR17_SEQ[..100],
            &SR17_QUAL[..100],
            None,
            Some("100M"),
            Some(60),
        );

        // 1. Standalone target `[101, 201]` (`prev_covered_end == 0`):
        let mut target_101 = TileSvSketch::new(0, Pos1(101), Pos1(201));
        assert_eq!(target_101.prev_covered_end(), 0);
        for rec in [
            &sv1_sr_17_101,
            &sv1_sr_15_101,
            &upstream_proper_r1,
            &non_overlapping_1_100,
        ] {
            target_101.observe_record(rec, true, false, false, tid_for_hg008_chr);
        }
        assert_eq!(target_101.tlen_hist().total_observations(), 1);
        let mut g_101 = GlobalSvGraph::new();
        g_101.merge_tile_sketch(target_101);
        let cands_101 = g_101.finalize_clusters(&BTreeMap::new());
        assert_eq!(
            cands_101.len(),
            1,
            "SV_1 reads 15..101 and 17..101 must be captured on target starting at 101"
        );
        assert_eq!(cands_101[0].bp1_est, Pos1(101));
        assert_eq!(cands_101[0].bp2_est, Pos1(101));
        assert_eq!(cands_101[0].orient, BndOrientation::PlusPlus);
        assert_eq!(cands_101[0].tumor_sr, 2);

        // 2. Compare full untiled `[1, 201]` against split, overlapping-claimed, and out-of-order
        //    `(prev_end, lo, hi)` partitions across all 4 reads:
        let corpus = [
            &sv1_sr_17_101,
            &sv1_sr_15_101,
            &upstream_proper_r1,
            &non_overlapping_1_100,
        ];
        let run_partition = |spans: &[(u32, u32, u32)]| -> GlobalSvGraph {
            let mut g = GlobalSvGraph::new();
            for &(prev_end, lo, hi) in spans {
                let sk = TileSvSketch::new(0, Pos1(lo), Pos1(hi)).with_prev_covered_end(prev_end);
                assert_eq!(sk.prev_covered_end(), prev_end);
                let mut sk = sk;
                for rec in corpus {
                    sk.observe_record(rec, true, false, false, tid_for_hg008_chr);
                }
                g.merge_tile_sketch(sk);
            }
            g
        };

        let g_untiled = run_partition(&[(0, 1, 201)]);
        // Split right between `15..101` and `17..101`, and right at `100 | 101`:
        let g_split = run_partition(&[(0, 1, 16), (16, 17, 100), (100, 101, 201)]);
        // Out-of-order tile merge (`[101, 201]` with `prev_end=100` merged BEFORE `[1, 100]` with `prev_end=0`):
        let g_out_of_order = run_partition(&[(100, 101, 201), (0, 1, 100)]);

        assert_eq!(g_untiled.tlen_hist(), g_split.tlen_hist());
        assert_eq!(g_untiled.tlen_hist(), g_out_of_order.tlen_hist());
        assert_eq!(
            g_untiled.finalize_clusters(&BTreeMap::new()),
            g_split.finalize_clusters(&BTreeMap::new()),
            "Split == Untiled"
        );
        assert_eq!(
            g_untiled.finalize_clusters(&BTreeMap::new()),
            g_out_of_order.finalize_clusters(&BTreeMap::new()),
            "Out-of-order == Untiled"
        );

        // Gapped BED (`[1, 10]` + `[101, 201]` -> `prev_end` of `[101, 201]` is `10`, so `1..=100`
        // starts at `1 <= 10` and is owned ONLY by `[1, 10]`, while `15..=101`, `17..=101`, `20..=170`
        // start `> 10` and overlap `[101, 201]`, owned ONLY by `[101, 201]` in both BED orders!):
        let g_gap_in_order = run_partition(&[(0, 1, 10), (10, 101, 201)]);
        let g_gap_out_of_order = run_partition(&[(10, 101, 201), (0, 1, 10)]);
        assert_eq!(g_gap_in_order.tlen_hist(), g_gap_out_of_order.tlen_hist());
        assert_eq!(
            g_gap_in_order.finalize_clusters(&BTreeMap::new()),
            g_gap_out_of_order.finalize_clusters(&BTreeMap::new()),
            "Gapped in-order == Gapped out-of-order == Untiled on [1..10, 101..201]"
        );
        assert_eq!(
            g_gap_in_order.finalize_clusters(&BTreeMap::new()),
            g_untiled.finalize_clusters(&BTreeMap::new())
        );
    }

    /// Real-data provenance (`scratch/m0/m0_bnd_ont.json`, `HG008 SV_1` `chr1 <-> chr5` & `SV_8` `chr2`):
    /// Verifies [`TileSvSketch::prune_sunk_bins`] retroactively removes pre-trip edges (on both
    /// `tid1 == tile_tid` and `tid2 == tile_tid`, inter- and intra-chromosomal) and `SvMode::Full`
    /// [`OeaAnchorBucket`]s (matching either `bin_pos` or `inner_pos_est`) in bins that later
    /// tripped [`crate::sv_sink::BinDensityTracker`], while preserving non-sunk edges and OEA
    /// anchors (including when a mate on a different contig shares a sunk numeric coordinate).
    #[test]
    fn prune_sunk_bins_removes_pre_trip_edges_and_oea_anchors_while_preserving_non_sunk() {
        use crate::sv_sink::{BinDensityTracker, SinkGuardConfig};

        const SV1_DP_SEQ: &[u8] = b"CTGATGGTCAGTGATGTTGAGCACCTTTTCGTGTATCTGTTGGCCATTTGTACAACTTCTTTTCAGAAATGTCTACTCAGATCTTTTGTCCATTTTTAAATTGGATTATTAGATTTTTTTCCTATTGAGTTGTCTGAGATTACAATCTTAT";
        const SV1_DP_QUAL: &[u8] = b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFF,FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF";
        const SV1_SR_SEQ: &[u8] = b"AACTTCTTTTCAGAAATGTCTACTCAGATCTTTTGTCCATTTTTAAATTGGATTATTAGATTTTTTTCCTATTGAGTTGTCTGAGATTACAATCTTATTAAAAGAAGTAAAGTATAATTTATTGAGGTTACTTTCTTAATGGTAGTTGGAA";
        const SV1_SR_QUAL: &[u8] = b"FFFF,FFF:FF:FFFFFFFFFFFFFFFFF,FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFF:FFFFFFFF:FFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF";
        const SV8_SEQ: &[u8] = b"TCTGTACTGCAGCACTCATGGGGTCACTACTCACAAAGGCCACTGCTTTCTCCAGGGACACTTTCCTAACATCCTGCTTTGCTCCTTATCTGGCAGCTTGTTCTTCCTTTTGTCTGGCTCTTTTGTCCAGTTAAGGTCCTTGGTTATTCT";
        const SV8_QUAL: &[u8] = b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF";

        // 1. `chr1` (`tid = 0`): pre-trip `SV_1` DP + SR edges & OEA anchor in bin `90_908`
        //    (`23_272_448..=23_272_703`), boundary-straddling OEA anchor (`bin_pos = 23_272_641`
        //    in bin `90_908`, `inner_pos_est = 23_272_704` in bin `90_909`), plus non-sunk `chr1`
        //    DP edge and non-sunk OEA anchor in clean bin `90_914` (`23_273_984..=23_274_239`).
        let sv1_dp_sunk = make_verbatim_sam_record(
            "A00593:751:HVWWFDSX7:2:1352:30743:27461",
            65,
            "chr1",
            23_272_491,
            23_272_628,
            60,
            "138M13S",
            Some("chr5"),
            Some(52_747_078),
            0,
            SV1_DP_SEQ,
            SV1_DP_QUAL,
            None,
            Some("151M"),
            Some(60),
        );
        let sv1_sr_sunk = make_verbatim_sam_record(
            "A00433:815:HM22JDSX7:2:1367:14425:29982",
            147,
            "chr1",
            23_272_544,
            23_272_628,
            60,
            "85M66S",
            Some("chr1"),
            Some(23_272_262),
            -367,
            SV1_SR_SEQ,
            SV1_SR_QUAL,
            Some("chr5,52747294,+,66M85S,60,0;"),
            Some("151M"),
            Some(60),
        );
        let oea_sunk_in_bin = make_verbatim_sam_record(
            "HG008:SV1:OEA_SUNK_90908",
            73, // paired + mate_unmapped + read1
            "chr1",
            23_272_544,
            23_272_628,
            60,
            "85M66S",
            Some("*"),
            Some(0),
            0,
            SV1_SR_SEQ,
            SV1_SR_QUAL,
            None,
            None,
            None,
        );
        // `inner_pos_est = 23_272_704` (`bin 90_909`), `bin_pos = 23_272_641` (`bin 90_908`).
        let oea_straddle_boundary = make_verbatim_sam_record(
            "HG008:SV1:OEA_STRADDLE_90908_90909",
            73,
            "chr1",
            23_272_620,
            23_272_704,
            60,
            "85M66S",
            Some("*"),
            Some(0),
            0,
            SV1_SR_SEQ,
            SV1_SR_QUAL,
            None,
            None,
            None,
        );
        let chr1_dp_clean = make_verbatim_sam_record(
            "HG008:SV1:DP_CLEAN_90914",
            65,
            "chr1",
            23_274_000,
            23_274_150,
            60,
            "151M",
            Some("chr5"),
            Some(52_747_078),
            0,
            SV1_DP_SEQ,
            SV1_DP_QUAL,
            None,
            Some("151M"),
            Some(60),
        );
        let chr1_oea_clean = make_verbatim_sam_record(
            "HG008:SV1:OEA_CLEAN_90914",
            73,
            "chr1",
            23_274_000,
            23_274_150,
            60,
            "151M",
            Some("*"),
            Some(0),
            0,
            SV1_DP_SEQ,
            SV1_DP_QUAL,
            None,
            None,
            None,
        );

        let mut sk_chr1 = TileSvSketch::new(0, Pos1(23_270_000), Pos1(23_275_000));
        for rec in [
            &sv1_dp_sunk,
            &sv1_sr_sunk,
            &oea_sunk_in_bin,
            &oea_straddle_boundary,
            &chr1_dp_clean,
            &chr1_oea_clean,
        ] {
            sk_chr1.observe_record(rec, true, true, false, tid_for_hg008_chr);
        }
        assert_eq!(sk_chr1.edges().len(), 3);
        assert_eq!(sk_chr1.oea_anchors().len(), 3);

        // Trip bin `90_908` (`23_272_448..=23_272_703`) in a real `BinDensityTracker`:
        let mut tracker = BinDensityTracker::new(SinkGuardConfig::default());
        assert!(tracker
            .observe_batch(Pos1(23_272_544), 25_000, 10_000)
            .is_some());
        assert!(tracker.check_pos(Pos1(23_272_628)).is_some());
        assert!(tracker.check_pos(Pos1(23_274_150)).is_none());

        sk_chr1.prune_sunk_bins(|pos| tracker.check_pos(pos).is_some());
        assert_eq!(sk_chr1.edges().len(), 1);
        assert_eq!(sk_chr1.edges()[0].pos1, Pos1(23_274_150));
        assert_eq!(sk_chr1.edges()[0].tid1, 0);
        assert_eq!(sk_chr1.edges()[0].tid2, 4);
        assert_eq!(sk_chr1.oea_anchors().len(), 1);
        let retained_oea = sk_chr1.oea_anchors().values().next().unwrap();
        assert_eq!(retained_oea.inner_pos_est, Pos1(23_274_150));

        // Verify the `is_sunk(b.inner_pos_est)` branch independently when ONLY bin `90_909`
        // (containing `inner_pos_est = 23_272_704`, NOT `bin_pos = 23_272_641`) trips:
        let mut sk_inner = TileSvSketch::new(0, Pos1(23_270_000), Pos1(23_275_000));
        sk_inner.observe_record(&oea_straddle_boundary, true, true, false, tid_for_hg008_chr);
        sk_inner.observe_record(&chr1_oea_clean, true, true, false, tid_for_hg008_chr);
        let mut tracker_90909 = BinDensityTracker::new(SinkGuardConfig::default());
        assert!(tracker_90909
            .observe_batch(Pos1(23_272_704), 25_000, 10_000)
            .is_some());
        assert!(tracker_90909.check_pos(Pos1(23_272_641)).is_none());
        assert!(tracker_90909.check_pos(Pos1(23_272_704)).is_some());
        sk_inner.prune_sunk_bins(|pos| tracker_90909.check_pos(pos).is_some());
        assert_eq!(sk_inner.oea_anchors().len(), 1);
        assert_eq!(
            sk_inner
                .oea_anchors()
                .values()
                .next()
                .unwrap()
                .inner_pos_est,
            Pos1(23_274_150)
        );

        // 2. `chr5` (`tile_tid = 4`, so canonical inter-chromosomal `chr1 <-> chr5` edges place
        //    `chr5` on `tid2 == 4`): verifies `e.tid2 == tid && is_sunk(e.pos2)` prunes the sunk
        //    `chr5` edge while NOT pruning a clean `chr5` edge whose `chr1` mate (`tid1 == 0`)
        //    happens to share a numeric coordinate with a sunk bin on `chr5`.
        let chr5_dp_sunk = make_verbatim_sam_record(
            "HG008:SV1:CHR5_SUNK",
            65,
            "chr5",
            52_747_209,
            52_747_359,
            60,
            "151M",
            Some("chr1"),
            Some(23_272_628),
            0,
            SV1_DP_SEQ,
            SV1_DP_QUAL,
            None,
            Some("151M"),
            Some(60),
        );
        let chr5_dp_clean = make_verbatim_sam_record(
            "HG008:SV1:CHR5_CLEAN",
            65,
            "chr5",
            52_749_000,
            52_749_150,
            60,
            "151M",
            Some("chr1"),
            Some(23_272_628),
            0,
            SV1_DP_SEQ,
            SV1_DP_QUAL,
            None,
            Some("151M"),
            Some(60),
        );
        let mut sk_chr5 = TileSvSketch::new(4, Pos1(52_746_000), Pos1(52_750_000));
        sk_chr5.observe_record(&chr5_dp_sunk, true, false, false, tid_for_hg008_chr);
        sk_chr5.observe_record(&chr5_dp_clean, true, false, false, tid_for_hg008_chr);
        assert_eq!(sk_chr5.edges().len(), 2);

        let mut tracker_chr5 = BinDensityTracker::new(SinkGuardConfig::default());
        assert!(tracker_chr5
            .observe_batch(Pos1(52_747_359), 25_000, 10_000)
            .is_some());
        // Also trip the numeric coordinate of `chr1`'s mate (`23_272_628`) in `tracker_chr5` to
        // prove `tid1 != tile_tid` prevents cross-contig false pruning:
        assert!(tracker_chr5
            .observe_batch(Pos1(23_272_628), 25_000, 10_000)
            .is_some());
        sk_chr5.prune_sunk_bins(|pos| tracker_chr5.check_pos(pos).is_some());
        assert_eq!(sk_chr5.edges().len(), 1);
        assert_eq!(sk_chr5.edges()[0].tid1, 0);
        assert_eq!(sk_chr5.edges()[0].tid2, 4);
        assert_eq!(sk_chr5.edges()[0].pos2, Pos1(52_749_150));

        // 3. Intra-chromosomal `HG008 SV_8` (`chr2`, `tid = 1`: `80_401_505 <-> 80_401_784`):
        //    trip ONLY the bin containing `pos2 = 80_401_784` while `pos1 = 80_401_505` is clean.
        let sv8_sr = make_verbatim_sam_record(
            "A00433:815:HM22JDSX7:2:1568:13792:25755",
            113,
            "chr2",
            80_401_505,
            80_401_578,
            60,
            "77S74M",
            Some("="),
            Some(80_401_540),
            35,
            SV8_SEQ,
            SV8_QUAL,
            Some("chr2,80401784,+,80S71M,60,0;"),
            Some("151M"),
            Some(60),
        );
        let mut sk_chr2 = TileSvSketch::new(1, Pos1(80_400_000), Pos1(80_405_000));
        sk_chr2.observe_record(&sv8_sr, true, false, false, tid_for_hg008_chr);
        assert_eq!(sk_chr2.edges().len(), 1);
        assert_eq!(sk_chr2.edges()[0].pos1, Pos1(80_401_505));
        assert_eq!(sk_chr2.edges()[0].pos2, Pos1(80_401_784));

        let mut tracker_chr2 = BinDensityTracker::new(SinkGuardConfig::default());
        assert!(tracker_chr2
            .observe_batch(Pos1(80_401_784), 25_000, 10_000)
            .is_some());
        assert!(tracker_chr2.check_pos(Pos1(80_401_505)).is_none());
        sk_chr2.prune_sunk_bins(|pos| tracker_chr2.check_pos(pos).is_some());
        assert!(sk_chr2.edges().is_empty());
    }

    /// Real-data provenance (`C15-D3_HG008_Revio_HiFi_T_106x.cram` `SV_80`/`SV_100` & `C03-D1` `SV_50`/`SV_205`):
    /// 1. Suppresses 3-hop `chrA -> chrSrc(<=2kb) -> chrA (<=50bp TSD)` internal `SA:Z:` transduced-MEI
    ///    hops regardless of which segment is primary (`m84101_240226_232018_s3/95097979/ccs`), while
    ///    preserving multi-contig chromoplexy (`SV_26/27`), `> 2 kb` donor shards, and `> 50 bp` returns.
    /// 2. Verifies `finalize_clusters_with_mode` asymmetric anchor-repeat MAPQ gates (`sr=1 && dp=3` `SV_50`
    ///    and `dp=4 && bidir_anchor (R1+R2)` `SV_205` vs single-sample, R1-only, and `N > 0` rejections).
    #[test]
    fn fix1_three_hop_mei_sa_suppression_and_fix4_asym_anchor_mapq_modes() {
        const SEQ_151: &[u8] = b"CTGATGGTCAGTGATGTTGAGCACCTTTTCGTGTATCTGTTGGCCATTTGTACAACTTCTTTTCAGAAATGTCTACTCAGATCTTTTGTCCATTTTTAAATTGGATTATTAGATTTTTTTCCTATTGAGTTGTCTGAGATTACAATCTTAT";
        const QUAL_151: &[u8] = &[b'F'; 151];
        let full_tid = |chr: &str| -> Option<u32> {
            match chr {
                "chr1" => Some(0),
                "chr2" => Some(1),
                "chr3" => Some(2),
                "chr4" => Some(3),
                "chr5" => Some(4),
                "chr6" => Some(5),
                "chr10" => Some(9),
                "chr11" => Some(10),
                "chr13" => Some(12),
                "chr14" => Some(13),
                "chr18" => Some(17),
                "chr20" => Some(19),
                "chrX" => Some(22),
                _ => None,
            }
        };

        // 1a. Verbatim `SV_80` 3-hop HiFi geometry:
        // seg0: `chr10:25506000..=25515241` (`9242M10327S`, `+`)
        // seg1: `chr14:58754053..=58754380` (`9242S328M9999S`, `+`, `328 bp <= 2,000 bp`)
        // seg2: `chr10:25515230..=25525228` (`9570S9999M`, `+`, TSD return `|25515241 - 25515230| = 11 <= 50 bp`)
        let sv80_primary_flank1 = make_verbatim_sam_record(
            "m84101_240226_232018_s3/95097979/ccs",
            0,
            "chr10",
            25_506_000,
            25_515_241,
            60,
            "9242M10327S",
            None,
            None,
            0,
            SEQ_151,
            QUAL_151,
            Some("chr14,58754053,+,9242S328M9999S,60,2;chr10,25515230,+,9570S9999M,60,4;"),
            None,
            None,
        );
        // Also test when the internal `chr14` transduction hop is the primary alignment:
        let sv80_primary_internal = make_verbatim_sam_record(
            "m84101_240226_232018_s3/95097979/ccs",
            2048,
            "chr14",
            58_754_053,
            58_754_380,
            60,
            "9242S328M9999S",
            None,
            None,
            0,
            SEQ_151,
            QUAL_151,
            Some("chr10,25506000,+,9242M10327S,60,1;chr10,25515230,+,9570S9999M,60,4;"),
            None,
            None,
        );
        let mut sk_mei10 = TileSvSketch::new(9, Pos1(1), Pos1(200_000_000));
        sk_mei10.observe_record(&sv80_primary_flank1, true, false, false, full_tid);
        let mut sk_mei14 = TileSvSketch::new(13, Pos1(1), Pos1(200_000_000));
        sk_mei14.observe_record(&sv80_primary_internal, true, false, false, full_tid);
        assert!(
            sk_mei10.edges().is_empty() && sk_mei14.edges().is_empty(),
            "3-hop SV_80 MEI transduction SA chain must emit 0 inter-chr shadow BND edges"
        );

        // 1b. Chromoplexy (`chr3 -> chr11(847 bp) -> chr6`, different return contig) MUST be preserved:
        let chromoplexy_3hop = make_verbatim_sam_record(
            "m84101_240226_232018_s3/100001/ccs",
            0,
            "chr3",
            192_180_000,
            192_188_390,
            60,
            "8391M10609S",
            None,
            None,
            0,
            SEQ_151,
            QUAL_151,
            Some("chr11,68232231,+,8391S848M9761S,60,1;chr6,157972805,+,9239S9761M,60,2;"),
            None,
            None,
        );
        // 1c. Large `3,500 bp` (`> 2,000 bp`) donor shard returning to `chr10` MUST be preserved:
        let large_shard_3hop = make_verbatim_sam_record(
            "m84101_240226_232018_s3/100002/ccs",
            0,
            "chr10",
            25_506_000,
            25_515_241,
            60,
            "9242M13500S",
            None,
            None,
            0,
            SEQ_151,
            QUAL_151,
            Some("chr14,58754053,+,9242S3500M10000S,60,2;chr10,25515230,+,12742S10000M,60,4;"),
            None,
            None,
        );
        let chromoplexy_3hop_mid = make_verbatim_sam_record(
            "m84101_240226_232018_s3/100001/ccs",
            2048,
            "chr11",
            68_232_231,
            68_233_078,
            60,
            "8391S848M9761S",
            None,
            None,
            0,
            SEQ_151,
            QUAL_151,
            Some("chr3,192180000,+,8391M10609S,60,1;chr6,157972805,+,9239S9761M,60,2;"),
            None,
            None,
        );
        let large_shard_3hop_mid = make_verbatim_sam_record(
            "m84101_240226_232018_s3/100002/ccs",
            2048,
            "chr14",
            58_754_053,
            58_757_552,
            60,
            "9242S3500M10000S",
            None,
            None,
            0,
            SEQ_151,
            QUAL_151,
            Some("chr10,25506000,+,9242M13500S,60,2;chr10,25515230,+,12742S10000M,60,4;"),
            None,
            None,
        );
        let mut sk_keep = TileSvSketch::new(2, Pos1(1), Pos1(200_000_000));
        sk_keep.observe_record(&chromoplexy_3hop, true, false, false, full_tid);
        assert_eq!(
            sk_keep.edges().len(),
            1,
            "seg0 on chr3 must keep its adjacent chr3<->chr11 BND edge"
        );
        let mut sk_keep_mid = TileSvSketch::new(10, Pos1(1), Pos1(200_000_000));
        sk_keep_mid.observe_record(&chromoplexy_3hop_mid, true, false, false, full_tid);
        assert_eq!(
            sk_keep_mid.edges().len(),
            2,
            "middle seg1 on multi-contig chromoplexy 3-hop must keep both BND edges"
        );

        let mut sk_large = TileSvSketch::new(9, Pos1(1), Pos1(200_000_000));
        sk_large.observe_record(&large_shard_3hop, true, false, false, full_tid);
        assert_eq!(
            sk_large.edges().len(),
            1,
            ">2kb donor shard seg0 must keep its adjacent BND edge"
        );
        let mut sk_large_mid = TileSvSketch::new(13, Pos1(1), Pos1(200_000_000));
        sk_large_mid.observe_record(&large_shard_3hop_mid, true, false, false, full_tid);
        assert_eq!(
            sk_large_mid.edges().len(),
            2,
            ">2kb donor shard middle seg1 must keep both BND edges"
        );

        // 2a. Fix 4: `SV_50` topology (`sr = 1, dp = 3`, `mq1 = 60 >= 30, mq2 = 4 < 10, N = 0`):
        let sv50_sr = make_verbatim_sam_record(
            "HG008:SV50:SR1",
            99,
            "chr6",
            86_269_786,
            86_269_895,
            60,
            "110M41S",
            Some("="),
            Some(86_279_748),
            9962,
            SEQ_151,
            QUAL_151,
            Some("chr6,86279748,+,110S41M,4,0;"),
            Some("151M"),
            Some(4),
        );
        let mut sk_sv50 = TileSvSketch::new(5, Pos1(1), Pos1(200_000_000));
        sk_sv50.observe_record(&sv50_sr, true, false, false, full_tid);
        for i in 0..3u32 {
            let dp = make_verbatim_sam_record(
                &format!("HG008:SV50:DP{i}"),
                97, // paired (1) + mate_rev (32) + R1 (64) -> `PlusMinus` (`+-`) matching `sv50_sr`
                "chr6",
                86_269_740 + i,
                86_269_890 + i,
                60,
                "151M",
                Some("="),
                Some(86_279_750 + i),
                10_010,
                SEQ_151,
                QUAL_151,
                None,
                Some("151M"),
                Some(4),
            );
            sk_sv50.observe_record(&dp, true, false, false, full_tid);
        }
        let mut g_sv50 = GlobalSvGraph::new();
        g_sv50.merge_tile_sketch(sk_sv50);
        assert_eq!(
            g_sv50
                .finalize_clusters_with_mode(&BTreeMap::new(), true)
                .len(),
            1,
            "somatic SV_50 (sr=1, dp=3, mq1=60, mq2=4, N=0) must be admitted"
        );
        assert!(
            g_sv50
                .finalize_clusters_with_mode(&BTreeMap::new(), false)
                .is_empty(),
            "single-sample mode must not admit low-partner-MAPQ cluster"
        );

        // 2b. Fix 4: `SV_205` topology (`sr = 0, dp = 4, mq1 = 60, mq2 = 3, N = 0`):
        // Admitted iff anchor has BOTH `R1` (`0x40`) and `R2` (`0x80`) (`bidir_anchor == true`).
        let mut sk_sv205_bidir = TileSvSketch::new(17, Pos1(1), Pos1(200_000_000));
        let mut sk_sv205_r1only = TileSvSketch::new(17, Pos1(1), Pos1(200_000_000));
        for i in 0..4u32 {
            let flags_bidir = if i < 2 { 81u16 } else { 145u16 }; // 2x R1 rev + 2x R2 rev
            let dp_bidir = make_verbatim_sam_record(
                &format!("HG008:SV205:BIDIR:{i}"),
                flags_bidir,
                "chr18",
                28_482_570 + i * 5,
                28_482_720 + i * 5,
                60,
                "151M",
                Some("chrX"),
                Some(95_810_300 + i * 10),
                0,
                SEQ_151,
                QUAL_151,
                None,
                Some("151M"),
                Some(3),
            );
            sk_sv205_bidir.observe_record(&dp_bidir, true, false, false, full_tid);

            let mut dp_r1 = dp_bidir;
            dp_r1.flags = 81; // R1-only
            sk_sv205_r1only.observe_record(&dp_r1, true, false, false, full_tid);
        }
        let mut g_bidir = GlobalSvGraph::new();
        g_bidir.merge_tile_sketch(sk_sv205_bidir);
        assert_eq!(
            g_bidir
                .finalize_clusters_with_mode(&BTreeMap::new(), true)
                .len(),
            1,
            "somatic SV_205 (dp=4, R1+R2 bidir anchor, mq1=60, mq2=3, N=0) must be admitted"
        );
        let mut g_r1only = GlobalSvGraph::new();
        g_r1only.merge_tile_sketch(sk_sv205_r1only);
        assert!(
            g_r1only
                .finalize_clusters_with_mode(&BTreeMap::new(), true)
                .is_empty(),
            "R1-only (!bidir_anchor) dp=4 low-partner-MAPQ cluster must be rejected"
        );
    }

    /// Real-data provenance (`C11-D2_HG008_Ultima_T_157x.stripped.cram` off-FASTA `chr6_KI270800v1_alt`
    /// `SA:Z:` hop against `GRCh38_GIABv3.fasta`, plus verbatim `C03-D1_HG008_T_195x.cram` `SV_1`
    /// `chr1`/`chr5` 151 bp sequence):
    /// Verifies that off-FASTA partner contigs present in BAM/CRAM headers skip edge emission and
    /// increment `off_fasta_skipped_by_tid` without coalescing flanking `SA:Z:` hops, while tracking
    /// `has_paired_reads` across SE vs PE inputs.
    #[test]
    fn off_fasta_tids_skip_edges_without_coalescing_intermediate_sa_hops_and_track_paired_reads() {
        const SEQ_151: &[u8] = b"CTGATGGTCAGTGATGTTGAGCACCTTTTCGTGTATCTGTTGGCCATTTGTACAACTTCTTTTCAGAAATGTCTACTCAGATCTTTTGTCCATTTTTAAATTGGATTATTAGATTTTTTTCCTATTGAGTTGTCTGAGATTACAATCTTAT";
        const QUAL_151: &[u8] = &[b'I'; 151];
        let tid_lookup = |chr: &str| -> Option<u32> {
            match chr {
                "chr1" => Some(0),
                "chr5" => Some(1),
                "chr6_KI270800v1_alt" => Some(2),
                _ => None,
            }
        };
        let mut off_fasta = BTreeSet::new();
        off_fasta.insert(2u32); // `chr6_KI270800v1_alt` absent from FASTA `.fai`

        // 1. Single-end (`flags = 0`) 3-segment `SA:Z:` read `chr1 (q=0..50) -> chr6_alt (q=50..100) -> chr5 (q=100..151)`:
        // Keeping `chr6_alt` in `name_to_tid` prevents `chr1` and `chr5` from falsely becoming adjacent,
        // while `off_fasta` skips the `chr1 -> chr6_alt` edge and records `off_fasta_skipped_by_tid[2] == 1`.
        let mut sk_se = TileSvSketch::new(0, Pos1(1), Pos1(50_000));
        let se_three_hop = make_verbatim_sam_record(
            "012839_12-UGAv3-21-1317408230",
            0,
            "chr1",
            10_000,
            10_049,
            60,
            "50M101S",
            None,
            None,
            0,
            SEQ_151,
            QUAL_151,
            Some("chr6_KI270800v1_alt,42000,+,50S50M51S,0,0;chr5,20000,+,100S51M,60,0;"),
            None,
            None,
        );
        sk_se.observe_record_with_off_fasta(
            &se_three_hop,
            true,
            false,
            false,
            &off_fasta,
            tid_lookup,
        );
        assert!(
            !sk_se.has_paired_reads(),
            "SE record must leave has_paired_reads false"
        );
        assert!(
            sk_se.edges().is_empty(),
            "off-FASTA middle SA hop must neither insert an off-FASTA edge nor bridge chr1->chr5"
        );
        assert_eq!(sk_se.off_fasta_skipped_by_tid().get(&2), Some(&1));

        // 2. Paired-end (`flags = 97`) discordant read pair targeting `chr6_KI270800v1_alt`:
        let mut sk_pe = TileSvSketch::new(0, Pos1(1), Pos1(50_000));
        let pe_dp_alt = make_verbatim_sam_record(
            "LH00421:58:22J5M2LT3:1:1101:28412:1048",
            97,
            "chr1",
            12_000,
            12_150,
            60,
            "151M",
            Some("chr6_KI270800v1_alt"),
            Some(42_500),
            0,
            SEQ_151,
            QUAL_151,
            None,
            Some("151M"),
            Some(0),
        );
        sk_pe.observe_record_with_off_fasta(&pe_dp_alt, true, false, false, &off_fasta, tid_lookup);
        assert!(
            sk_pe.has_paired_reads(),
            "PE record must set has_paired_reads"
        );
        assert!(sk_pe.edges().is_empty());
        assert_eq!(sk_pe.off_fasta_skipped_by_tid().get(&2), Some(&1));

        let mut graph = GlobalSvGraph::new();
        graph.merge_tile_sketch(sk_se);
        assert!(!graph.has_paired_reads());
        graph.set_has_paired_reads(true);
        assert!(graph.has_paired_reads());
        graph.set_has_paired_reads(false);
        graph.merge_tile_sketch(sk_pe);
        assert!(graph.has_paired_reads());
    }

    /// Real-data provenance (`C03-D1_HG008_T_195x.cram` `SV_28` `chr4:14,331,587..14,331,602` TSD
    /// and verbatim `GRCh38_GIABv3.fasta` `chr4:14,331,503-14,331,653` / `chrX:72,000,100-72,000,250`):
    /// Verifies `GlobalSvGraph::estimate_mei_donor_span` recovers the `548 bp` inward bilateral donor
    /// span while rejecting rearranged donors and outward balanced reciprocal translocations (`P0-1`).
    #[test]
    fn estimate_mei_donor_span_recovers_bounded_bilateral_donor_and_rejects_rearranged_or_germline()
    {
        const CHR4_TSD_151: &[u8] = b"CTTAGTCATGAAGTCTTTGCCTAAACTGATGTCTAGAATGATTTTTCTAATGTGATCTTCTAGAATTTTTAAAGTCTCAGGTCTTAGATTTAAGTCTTTTATCCATCTTGAGGTGATTTTTGTATAAGGTGAGAGAAGAGGATCCCGTTTC";
        const CHRX_DONOR_151: &[u8] = b"ATACGTTTGTGCATTTTTTTTGAGAGCTGGTTGCTGAACACTTACCAGAACACCACCGGTCCTACATATGAATTATGATCTCATCAAACACATTGAAGGAAAGAAAAGAACATTGCCCAGCACCTTCTCTGTGCGAGGCTGTACTATCCCT";
        const QUAL_151: &[u8] = &[b'I'; 151];
        let tid_lookup = |chr: &str| -> Option<u32> {
            match chr {
                "chr4" => Some(3),
                "chrX" => Some(22),
                _ => None,
            }
        };
        let mut sk = TileSvSketch::new(3, Pos1(1), Pos1(30_000_000));
        // Target TSD on `chr4:14,331,587..14,331,602` templating `548 bp` from `chrX:72,000,100..72,000,648`:
        for i in 0..3u32 {
            // Right-clipped on `chr4` (`14,331,602`) entering 5' of `chrX:72,000,100` (`L`-clip, `+ -> +`):
            let r_sr = make_verbatim_sam_record(
                &format!("LH00421:58:22J5M2LT3:2:1104:{}:2048", 12_100 + i),
                99,
                "chr4",
                14_331_503,
                14_331_602,
                60,
                "100M51S",
                Some("chrX"),
                Some(72_000_100 + i * 5),
                0,
                CHR4_TSD_151,
                QUAL_151,
                Some("chrX,72000100,+,100S51M,2,0;"),
                Some("151M"),
                Some(2),
            );
            sk.observe_record(&r_sr, true, false, false, tid_lookup);

            // Left-clipped on `chr4` (`14,331,587`) exiting 3' of `chrX:72,000,648` (`R`-clip, `+ -> +`):
            let l_sr = make_verbatim_sam_record(
                &format!("LH00421:58:22J5M2LT3:2:1105:{}:3072", 14_200 + i),
                99,
                "chr4",
                14_331_587,
                14_331_686,
                60,
                "51S100M",
                Some("chrX"),
                Some(72_000_500 + i * 5),
                0,
                CHRX_DONOR_151,
                QUAL_151,
                Some("chrX,72000549,+,100M51S,0,0;"),
                Some("151M"),
                Some(0),
            );
            sk.observe_record(&l_sr, true, false, false, tid_lookup);
        }

        let mut graph = GlobalSvGraph::new();
        graph.merge_tile_sketch(sk);
        assert_eq!(
            graph.estimate_mei_donor_span(3, 14_331_587, 14_331_602, &BTreeMap::new(), true),
            Some(548),
            "expected exact 548 bp templated MEI donor span on chrX"
        );

        // If `chrX` carries a local intra-chromosomal rearrangement breakpoint near `72,000,300`, reject!
        let mut rearranged = BTreeMap::new();
        rearranged.insert(22u32, vec![72_000_300u32]);
        assert_eq!(
            graph.estimate_mei_donor_span(3, 14_331_587, 14_331_602, &rearranged, true),
            None
        );

        // Outward balanced reciprocal translocation `t(chr4; chrX)` with a `548 bp` bridge deletion
        // (`chrX[..=72,000,100]` right-clipped at `d_lo`, `chrX[72,000,648..]` left-clipped at `d_hi`)
        // MUST return `None` (`d_right_max <= d_left_min` / `s_hi < s_lo`, never falling through to `max_d - min_d`):
        let mut sk_outward = TileSvSketch::new(3, Pos1(1), Pos1(30_000_000));
        for i in 0..3u32 {
            // `der(4)` joins `chr4[..=14,331,602]` (R-clip) to `chrX[72,000,648..]` (L-clip at `d_hi`):
            let der4_sr = make_verbatim_sam_record(
                &format!("LH00421:58:22J5M2LT3:3:2101:{}:1024", 18_000 + i),
                99,
                "chr4",
                14_331_503,
                14_331_602,
                60,
                "100M51S",
                Some("chrX"),
                Some(72_000_648 + i * 5),
                0,
                CHR4_TSD_151,
                QUAL_151,
                Some("chrX,72000648,+,100S51M,60,0;"),
                Some("151M"),
                Some(60),
            );
            sk_outward.observe_record(&der4_sr, true, false, false, tid_lookup);

            // `der(X)` joins `chrX[..=72,000,100]` (R-clip at `d_lo`) to `chr4[14,331,587..]` (L-clip):
            let derx_sr = make_verbatim_sam_record(
                &format!("LH00421:58:22J5M2LT3:3:2102:{}:4096", 19_000 + i),
                99,
                "chr4",
                14_331_587,
                14_331_686,
                60,
                "51S100M",
                Some("chrX"),
                Some(72_000_001 + i * 5),
                0,
                CHRX_DONOR_151,
                QUAL_151,
                Some("chrX,72000001,+,100M51S,60,0;"),
                Some("151M"),
                Some(60),
            );
            sk_outward.observe_record(&derx_sr, true, false, false, tid_lookup);
        }
        let mut graph_outward = GlobalSvGraph::new();
        graph_outward.merge_tile_sketch(sk_outward);
        assert_eq!(
            graph_outward.estimate_mei_donor_span(3, 14_331_587, 14_331_602, &BTreeMap::new(), true),
            None,
            "outward reciprocal translocation with chrX bridge deletion must never estimate an MEI donor span"
        );
    }

    #[test]
    fn tile_scale_clamps_1_to_64_and_scales_tile_sketch_caps() {
        assert_eq!(tile_scale_for_span(500), 1);
        assert_eq!(tile_scale_for_span(100_000), 1);
        assert_eq!(tile_scale_for_span(100_001), 2);
        assert_eq!(tile_scale_for_span(1_000_000), 10);
        assert_eq!(tile_scale_for_span(16_000_000), 64);
        assert_eq!(tile_scale_for_span(u32::MAX), 64);

        let sk = TileSvSketch::new(0, Pos1(1), Pos1(500_000)).with_tile_scale(5);
        assert_eq!(sk.max_edges, MAX_TILE_EDGES * 5);
        assert_eq!(sk.max_oea_anchors, MAX_TILE_OEA_ANCHORS * 5);
    }

    #[test]
    fn repeated_unplaced_qname_at_capacity_does_not_false_count_drop() {
        const SEQ_151: &[u8] = b"ACGTACGTACGTTGCATGCATGCAACGTACGTACGTTGCATGCATGCAACGTACGTACGTTGCATGCATGCAACGTACGTACGTTGCATGCATGCAACGTACGTACGTTGCATGCATGCAACGTACGTACGTTGCATGCATGCAACGTA";
        const QUAL_151: &[u8] = b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF";
        let mut sk = TileSvSketch::new(0, Pos1(1), Pos1(10_000));
        sk.max_oea_anchors = 2;
        let tid_lookup = |_: &str| Some(0u32);
        let mk = |name: &str, pos: u32| {
            make_verbatim_sam_record(
                name,
                0x49, // paired, mate unmapped, read1
                "chr1",
                pos,
                pos + 150,
                60,
                "151M",
                Some("*"),
                Some(0),
                0,
                SEQ_151,
                QUAL_151,
                None,
                None,
                None,
            )
        };
        sk.observe_record(&mk("r1", 100), true, true, false, tid_lookup);
        sk.observe_record(&mk("r2", 120), true, true, false, tid_lookup);
        assert_eq!(sk.unplaced_seen.len(), 2);
        assert_eq!(sk.dropped_oea_anchors, 0);
        assert!(!sk.oea_overflowed);

        // Same qname "r1" at capacity must NOT count as a dropped OEA anchor.
        sk.observe_record(&mk("r1", 100), true, true, false, tid_lookup);
        assert_eq!(sk.dropped_oea_anchors, 0);
        assert!(!sk.oea_overflowed);

        // Distinct qname "r3" at capacity MUST count as dropped.
        sk.observe_record(&mk("r3", 140), true, true, false, tid_lookup);
        assert_eq!(sk.dropped_oea_anchors, 1);
        assert!(sk.oea_overflowed);
    }

    #[test]
    fn pr4_subbudget_lossless_compaction_and_multicontig_fair_share() {
        // 1. `unplaced_qname_hashes` caps at `max_bytes / 4` when `max_bytes >= 16 MiB`.
        let mut g_sub = GlobalSvGraph::with_max_bytes(16 * 1024 * 1024);
        let unplaced_cap = (16 * 1024 * 1024usize / 4) / FXHASH_SLOT_BYTES;
        let mut sk_u = TileSvSketch::new(0, Pos1(1), Pos1(10_000));
        sk_u.unplaced_qname_hashes = (1..=(unplaced_cap as u64 + 5)).collect();
        g_sub.merge_tile_sketch(sk_u);
        assert_eq!(g_sub.unplaced_qname_hashes.len(), unplaced_cap);
        assert_eq!(g_sub.dropped_unplaced_qname_hashes(), 5);
        assert!(g_sub.overflowed);
        assert!(g_sub.approx_bytes() < g_sub.max_bytes());

        // 2. `compact_oea_for_tid` removes closed non-viable singleton, preserves viable cluster
        //    and trailing open bucket within `OEA_COMPACT_MAX_GAP_BP` of `safe_before_pos`.
        let mut g_oea = GlobalSvGraph::new();
        let mk_oea = |bin_pos: u32, is_rev: bool, tc: u32, clip: u32| OeaAnchorBucket {
            tid: 0,
            bin_pos: Pos1(bin_pos),
            is_rev,
            tumor_count: tc,
            normal_count: 0,
            tumor_clipped_count: clip,
            max_mapq: 60,
            normal_max_mapq: 0,
            inner_pos_est: Pos1(bin_pos),
        };
        g_oea
            .oea_anchors
            .insert((0, 10, false), mk_oea(641, false, 1, 0)); // closed non-viable
        g_oea
            .oea_anchors
            .insert((0, 200, false), mk_oea(12_801, false, 2, 0)); // viable bilateral
        g_oea
            .oea_anchors
            .insert((0, 202, true), mk_oea(12_929, true, 2, 0));
        g_oea
            .oea_anchors
            .insert((0, 1_000, false), mk_oea(64_001, false, 1, 0)); // open tail
        g_oea.compact_oea_for_tid(0, Some(64_001 + OEA_COMPACT_MAX_GAP_BP));
        assert!(!g_oea.oea_anchors.contains_key(&(0, 10, false)));
        assert!(g_oea.oea_anchors.contains_key(&(0, 200, false)));
        assert!(g_oea.oea_anchors.contains_key(&(0, 202, true)));
        assert!(g_oea.oea_anchors.contains_key(&(0, 1_000, false)));

        // 3. `mark_contig_completed` losslessly compacts isolated tumor & distant normal edges
        //    across all 4 orientations while preserving paired tumor cluster, nearby normal,
        //    and `estimate_mei_donor_span`.
        let mut g_cmp = GlobalSvGraph::new();
        let mk_edge = |tid1: u32,
                       p1: u32,
                       tid2: u32,
                       p2: u32,
                       orient: BndOrientation,
                       qh: u64,
                       is_tumor: bool| {
            PartitionEdge::from_sketch(SketchEdge {
                tid1,
                pos1: Pos1(p1),
                tid2,
                pos2: Pos1(p2),
                abs_tlen: 0,
                orient,
                kind: EdgeKind::SplitRead,
                is_tumor,
                dir_bits: 0,
                qname_hash: qh,
                mapq1: Some(60),
                mapq2: Some(60),
            })
        };
        // Paired inter-chrom MEI donor cluster on (0, 1) with opposite orientations sharing one
        // donor region (`PlusMinus` + `MinusPlus`, 3 molecules per side) plus isolated noise.
        g_cmp.partitions.insert(
            (0, 1, BndOrientation::PlusMinus),
            vec![
                mk_edge(0, 10_000, 1, 50_000, BndOrientation::PlusMinus, 101, true),
                mk_edge(0, 10_004, 1, 50_010, BndOrientation::PlusMinus, 104, true),
                mk_edge(0, 10_008, 1, 50_020, BndOrientation::PlusMinus, 106, true),
                mk_edge(0, 10_050, 1, 50_100, BndOrientation::PlusMinus, 102, false), // nearby normal
                mk_edge(0, 900_000, 1, 900_000, BndOrientation::PlusMinus, 999, true), // isolated singleton
                mk_edge(
                    0,
                    500_000,
                    1,
                    500_000,
                    BndOrientation::PlusMinus,
                    888,
                    false,
                ), // distant normal
            ],
        );
        g_cmp.partitions.insert(
            (0, 1, BndOrientation::MinusPlus),
            vec![
                mk_edge(0, 10_020, 1, 50_400, BndOrientation::MinusPlus, 103, true),
                mk_edge(0, 10_024, 1, 50_410, BndOrientation::MinusPlus, 105, true),
                mk_edge(0, 10_028, 1, 50_420, BndOrientation::MinusPlus, 107, true),
            ],
        );
        // Cross-orientation singleton pooling on (2, 3): 1 edge per orientation survives together.
        g_cmp.partitions.insert(
            (2, 3, BndOrientation::PlusMinus),
            vec![mk_edge(
                2,
                20_000,
                3,
                60_000,
                BndOrientation::PlusMinus,
                301,
                true,
            )],
        );
        g_cmp.partitions.insert(
            (2, 3, BndOrientation::MinusPlus),
            vec![mk_edge(
                2,
                20_020,
                3,
                60_100,
                BndOrientation::MinusPlus,
                302,
                true,
            )],
        );
        // Intra-chrom upstream singleton vs boundary-retained edge.
        g_cmp.partitions.insert(
            (0, 0, BndOrientation::PlusMinus),
            vec![
                mk_edge(0, 1_000, 0, 5_000, BndOrientation::PlusMinus, 201, true),
                mk_edge(0, 200_000, 0, 205_000, BndOrientation::PlusMinus, 202, true),
            ],
        );
        let mei_before = g_cmp.estimate_mei_donor_span(0, 10_000, 10_020, &BTreeMap::new(), true);
        assert!(mei_before.is_some());
        g_cmp.compact_intra_edges_before(0, 200_000);
        assert_eq!(
            g_cmp.partitions[&(0, 0, BndOrientation::PlusMinus)].len(),
            1
        );
        g_cmp.mark_contig_completed(0);
        g_cmp.mark_contig_completed(1);
        g_cmp.mark_contig_completed(2);
        g_cmp.mark_contig_completed(3);
        let pm = &g_cmp.partitions[&(0, 1, BndOrientation::PlusMinus)];
        assert_eq!(pm.len(), 4);
        assert!(pm.iter().any(|e| e.qname_hash == 101));
        assert!(pm.iter().any(|e| e.qname_hash == 104));
        assert!(pm.iter().any(|e| e.qname_hash == 106));
        assert!(pm.iter().any(|e| e.qname_hash == 102));
        assert!(!pm
            .iter()
            .any(|e| e.qname_hash == 999 || e.qname_hash == 888));
        assert_eq!(
            g_cmp.partitions[&(2, 3, BndOrientation::PlusMinus)].len(),
            1
        );
        assert_eq!(
            g_cmp.partitions[&(2, 3, BndOrientation::MinusPlus)].len(),
            1
        );
        assert_eq!(
            g_cmp.estimate_mei_donor_span(0, 10_000, 10_020, &BTreeMap::new(), true),
            mei_before
        );

        // 4. Multi-contig fair-share Pass-2 caps prevent chr1 starving chr2 on BND and OEA.
        assert_eq!(effective_pass2_cluster_cap(1), MAX_PASS2_CLUSTERS);
        assert_eq!(
            effective_pass2_cluster_cap(5),
            5 * PASS2_CLUSTERS_PER_CONTIG
        );
        assert_eq!(effective_pass2_cluster_cap(22), MAX_PASS2_CLUSTERS_WGS);

        let mut g_fs = GlobalSvGraph::new();
        let mut t0_edges = Vec::with_capacity(17_000);
        for i in 0..8_500u32 {
            let p1 = 10_000 + i * 5_000;
            let p2 = p1 + 3_000;
            t0_edges.push(mk_edge(
                0,
                p1,
                0,
                p2,
                BndOrientation::PlusMinus,
                1_000_000 + u64::from(i) * 2,
                true,
            ));
            t0_edges.push(mk_edge(
                0,
                p1 + 10,
                0,
                p2 + 10,
                BndOrientation::PlusMinus,
                1_000_001 + u64::from(i) * 2,
                true,
            ));
        }
        g_fs.partitions
            .insert((0, 0, BndOrientation::PlusMinus), t0_edges);
        let mut t1_edges = Vec::with_capacity(100);
        for i in 0..50u32 {
            let p1 = 10_000 + i * 5_000;
            let p2 = p1 + 3_000;
            t1_edges.push(mk_edge(
                1,
                p1,
                1,
                p2,
                BndOrientation::PlusMinus,
                2_000_000 + u64::from(i) * 2,
                true,
            ));
            t1_edges.push(mk_edge(
                1,
                p1 + 10,
                1,
                p2 + 10,
                BndOrientation::PlusMinus,
                2_000_001 + u64::from(i) * 2,
                true,
            ));
        }
        g_fs.partitions
            .insert((1, 1, BndOrientation::PlusMinus), t1_edges);
        let mut dropped_bnd = 0u64;
        let (clusters, d_bnd) =
            g_fs.finalize_clusters_with_mode_and_caps(&BTreeMap::new(), true, |_, _, _| {
                dropped_bnd += 1;
            });
        assert_eq!(clusters.len(), MAX_PASS2_CLUSTERS);
        assert_eq!(d_bnd, 358);
        assert_eq!(dropped_bnd, 358);
        assert_eq!(clusters.iter().filter(|c| c.tid1 == 1).count(), 50);

        let mut g_oea_fs = GlobalSvGraph::new();
        for i in 0..8_500u32 {
            let bin = i * 40;
            let bp = bin * OEA_ANCHOR_BIN_BP + 1;
            g_oea_fs.oea_anchors.insert(
                (0, bin, false),
                OeaAnchorBucket {
                    tid: 0,
                    bin_pos: Pos1(bp),
                    is_rev: false,
                    tumor_count: 2,
                    normal_count: 0,
                    tumor_clipped_count: 1,
                    max_mapq: 60,
                    normal_max_mapq: 0,
                    inner_pos_est: Pos1(bp),
                },
            );
            g_oea_fs.oea_anchors.insert(
                (0, bin + 1, true),
                OeaAnchorBucket {
                    tid: 0,
                    bin_pos: Pos1(bp + OEA_ANCHOR_BIN_BP),
                    is_rev: true,
                    tumor_count: 2,
                    normal_count: 0,
                    tumor_clipped_count: 1,
                    max_mapq: 60,
                    normal_max_mapq: 0,
                    inner_pos_est: Pos1(bp + OEA_ANCHOR_BIN_BP),
                },
            );
        }
        for i in 0..50u32 {
            let bin = i * 40;
            let bp = bin * OEA_ANCHOR_BIN_BP + 1;
            g_oea_fs.oea_anchors.insert(
                (1, bin, false),
                OeaAnchorBucket {
                    tid: 1,
                    bin_pos: Pos1(bp),
                    is_rev: false,
                    tumor_count: 2,
                    normal_count: 0,
                    tumor_clipped_count: 1,
                    max_mapq: 60,
                    normal_max_mapq: 0,
                    inner_pos_est: Pos1(bp),
                },
            );
            g_oea_fs.oea_anchors.insert(
                (1, bin + 1, true),
                OeaAnchorBucket {
                    tid: 1,
                    bin_pos: Pos1(bp + OEA_ANCHOR_BIN_BP),
                    is_rev: true,
                    tumor_count: 2,
                    normal_count: 0,
                    tumor_clipped_count: 1,
                    max_mapq: 60,
                    normal_max_mapq: 0,
                    inner_pos_est: Pos1(bp + OEA_ANCHOR_BIN_BP),
                },
            );
        }
        let (loci, d_oea) = g_oea_fs.collect_oea_ins_loci_with_caps(|_, _, _| {});
        assert_eq!(loci.len(), MAX_PASS2_CLUSTERS);
        assert_eq!(d_oea, 358);
        assert_eq!(loci.iter().filter(|l| l.tid == 1).count(), 50);

        // 5. `select_fair_share_by_tid` strictly clamps output to `cap` when `by_tid.len() > cap`.
        let mut clamp_dropped = Vec::new();
        let (clamped, n_clamped_dropped) = select_fair_share_by_tid(
            vec![(0u32, 10u32), (1, 50), (2, 40), (3, 30), (4, 20), (0, 5)],
            3,
            |&(tid, _)| tid,
            |a, b| b.1.cmp(&a.1).then_with(|| a.0.cmp(&b.0)),
            |d| clamp_dropped.push(*d),
        );
        assert_eq!(clamped.len(), 3);
        assert_eq!(clamped, vec![(1, 50), (2, 40), (3, 30)]);
        assert_eq!(n_clamped_dropped, 3);
        assert_eq!(clamp_dropped.len(), 3);

        // 6. Inter-chromosomal clusters sharing `tid1 == 0` count `tid2` in `distinct_tids`.
        let mut g_inter = GlobalSvGraph::new();
        for other_tid in 1..=4u32 {
            let mut edges = Vec::with_capacity(4_500);
            for i in 0..2_250u32 {
                let p1 = 10_000 + i * 5_000;
                edges.push(mk_edge(
                    0,
                    p1,
                    other_tid,
                    p1,
                    BndOrientation::PlusMinus,
                    3_000_000 + u64::from(other_tid) * 100_000 + u64::from(i) * 2,
                    true,
                ));
                edges.push(mk_edge(
                    0,
                    p1 + 10,
                    other_tid,
                    p1 + 10,
                    BndOrientation::PlusMinus,
                    3_000_001 + u64::from(other_tid) * 100_000 + u64::from(i) * 2,
                    true,
                ));
            }
            g_inter
                .partitions
                .insert((0, other_tid, BndOrientation::PlusMinus), edges);
        }
        let (inter_clusters, d_inter) =
            g_inter.finalize_clusters_with_mode_and_caps(&BTreeMap::new(), true, |_, _, _| {});
        assert_eq!(
            inter_clusters.len(),
            9_000,
            "5 distinct contigs (tid1=0, tid2=1..=4) scale cap to 10,240"
        );
        assert_eq!(d_inter, 0);
    }

    /// Real-data provenance (`AGENTS.md §0c`):
    /// Exercises PR-5 streaming contig finalization equivalence using real `HG002` `chr1` insert
    /// statistics (`median=408, mad=64, max_normal_tlen=888`) and an `L1Hs`-scale `6,000 bp`
    /// inter-chromosomal MEI donor pocket spanning two `4,096 bp` bins, verifying:
    /// 1. `enable_streaming_finalization` + `seed_unscheduled_completed_tids` + mid-contig
    ///    `finalize_oea_for_tid(Some)` + `mark_contig_completed` matches unfrozen batch
    ///    `finalize_clusters_with_mode_and_caps`, `collect_oea_ins_loci_with_caps`, and
    ///    `estimate_mei_donor_span` identically while releasing raw partitions (`total_edges == 0`);
    /// 2. Locus-filtered `pending_unplaced_by_tid` promotion keeps only hashes overlapping
    ///    admitted OEA windows (dropping distant noise hashes cleanly);
    /// 3. `prune_sunk_bins` keeps `unplaced_qname_hashes`, `unplaced_qname_positions`, and
    ///    `unplaced_seen` synchronized;
    /// 4. Global finalized cap (`> 65,536 -> 32,768`) enforces bounds and records `pre_dropped_*`.
    #[test]
    fn pr5_streaming_finalization_matches_batch_preserves_6kb_mei_and_filters_unplaced_hashes() {
        let mut frozen_hist = TlenHistogram::new();
        for _ in 0..600u32 {
            frozen_hist.observe_tlen(408);
        }
        for _ in 0..250u32 {
            frozen_hist.observe_tlen(344);
            frozen_hist.observe_tlen(472);
        }
        assert!(frozen_hist.total_observations() >= MIN_TLEN_RIGHT_TAIL_OBS);
        let frozen_max_tlen = frozen_hist.max_normal_tlen();

        let mk_edge = |tid1: u32,
                       p1: u32,
                       tid2: u32,
                       p2: u32,
                       orient: BndOrientation,
                       qh: u64,
                       is_tumor: bool| {
            SketchEdge {
                tid1,
                pos1: Pos1(p1),
                tid2,
                pos2: Pos1(p2),
                abs_tlen: 0,
                orient,
                kind: EdgeKind::SplitRead,
                is_tumor,
                dir_bits: 0,
                qname_hash: qh,
                mapq1: Some(60),
                mapq2: Some(60),
            }
        };

        // 6,500 bp inter-chromosomal MEI donor (donor positions 2,000..=8,520 span bins 0, 1, 2
        // with <= 2,200 bp single-linkage gaps and opposing L/R donor clips at 5'/3' ends)
        // inserted into target `tid2 = 1` at `50,000..=50,024` (tests symmetric `pos2` 1D pocket!).
        let mut sk_t0 = TileSvSketch::new(0, Pos1(1), Pos1(100_000))
            .with_frozen_max_normal_tlen(Some(frozen_max_tlen));
        sk_t0.edges.extend([
            mk_edge(0, 2_000, 1, 50_000, BndOrientation::MinusPlus, 501, true),
            mk_edge(0, 2_010, 1, 50_004, BndOrientation::MinusPlus, 502, true),
            mk_edge(0, 2_020, 1, 50_008, BndOrientation::MinusPlus, 503, true),
            mk_edge(0, 4_100, 1, 50_010, BndOrientation::MinusPlus, 507, true),
            mk_edge(0, 6_300, 1, 50_014, BndOrientation::PlusMinus, 508, true),
            mk_edge(0, 8_500, 1, 50_016, BndOrientation::PlusMinus, 504, true),
            mk_edge(0, 8_510, 1, 50_020, BndOrientation::PlusMinus, 505, true),
            mk_edge(0, 8_520, 1, 50_024, BndOrientation::PlusMinus, 506, true),
            // Unscheduled partner contig `tid = 2` (chrX absent from tile_batches).
            mk_edge(0, 15_000, 2, 12_000, BndOrientation::PlusPlus, 601, true),
            mk_edge(0, 15_005, 2, 12_005, BndOrientation::PlusPlus, 602, true),
        ]);
        // Two OEA clusters on `tid = 0`: viable bilateral at 40,000 and dead singleton at 80,000.
        sk_t0.oea_anchors.insert(
            (0, 624, false),
            OeaAnchorBucket {
                tid: 0,
                bin_pos: Pos1(39_937),
                is_rev: false,
                tumor_count: 2,
                normal_count: 0,
                tumor_clipped_count: 1,
                max_mapq: 60,
                normal_max_mapq: 0,
                inner_pos_est: Pos1(40_000),
            },
        );
        sk_t0.oea_anchors.insert(
            (0, 626, true),
            OeaAnchorBucket {
                tid: 0,
                bin_pos: Pos1(40_065),
                is_rev: true,
                tumor_count: 2,
                normal_count: 0,
                tumor_clipped_count: 1,
                max_mapq: 60,
                normal_max_mapq: 0,
                inner_pos_est: Pos1(40_065),
            },
        );
        sk_t0.unplaced_qname_hashes = vec![701, 702];
        sk_t0.unplaced_qname_positions = vec![40_010, 80_000];
        sk_t0.unplaced_seen.insert(701);
        sk_t0.unplaced_seen.insert(702);

        // Verify `prune_sunk_bins` removes sunk hash & keeps hash/position/seen synced.
        let mut sk_prune = sk_t0.clone();
        sk_prune.prune_sunk_bins(|p| p.0 >= 79_000 && p.0 <= 81_000);
        assert_eq!(sk_prune.unplaced_qname_hashes, vec![701]);
        assert_eq!(sk_prune.unplaced_qname_positions, vec![40_010]);
        assert!(!sk_prune.unplaced_seen.contains(&702));

        let mut g_batch = GlobalSvGraph::new();
        g_batch.tlen_hist = frozen_hist.clone();
        g_batch.merge_tile_sketch(sk_t0.clone());

        let mut g_stream = GlobalSvGraph::new();
        let mut unsched = BTreeSet::new();
        unsched.insert(2u32);
        g_stream.seed_unscheduled_completed_tids(&unsched);
        g_stream.enable_streaming_finalization(
            frozen_hist,
            std::sync::Arc::new(BTreeMap::new()),
            false,
        );
        g_stream.merge_tile_sketch(sk_t0);
        g_stream.finalize_oea_for_tid(0, Some(60_000));
        g_stream.mark_contig_completed(0);
        g_stream.mark_contig_completed(1);
        g_stream.flush_remaining_streaming_state();

        assert_eq!(g_stream.total_retained_edges(), 0);
        assert!(g_stream.approx_bytes() <= g_stream.max_bytes());
        assert_eq!(
            g_stream.finalize_clusters_with_mode(&BTreeMap::new(), false),
            g_batch.finalize_clusters_with_mode(&BTreeMap::new(), false)
        );
        assert_eq!(
            g_stream.collect_oea_ins_loci(),
            g_batch.collect_oea_ins_loci()
        );
        assert_eq!(
            g_stream.estimate_mei_donor_span(1, 50_000, 50_024, &BTreeMap::new(), false),
            g_batch.estimate_mei_donor_span(1, 50_000, 50_024, &BTreeMap::new(), false)
        );
        assert!(
            g_stream
                .estimate_mei_donor_span(1, 50_000, 50_024, &BTreeMap::new(), false)
                .is_some_and(|span| span >= 5_900),
            "6 kb MEI donor span spanning bins 0..2 must survive symmetric 1D pocket retention"
        );
        assert!(g_stream.unplaced_qname_hashes().contains(&701));
        assert!(!g_stream.unplaced_qname_hashes().contains(&702));

        // 4. 4-bin (`8,400 bp`) inter-chromosomal MEI donor survives `active_mei_retain_bins`.
        let mut sk_4bin = TileSvSketch::new(0, Pos1(1), Pos1(100_000))
            .with_frozen_max_normal_tlen(Some(frozen_max_tlen));
        sk_4bin.edges.extend([
            mk_edge(0, 3_900, 1, 60_000, BndOrientation::MinusPlus, 901, true),
            mk_edge(0, 3_905, 1, 60_004, BndOrientation::MinusPlus, 902, true),
            mk_edge(0, 3_910, 1, 60_008, BndOrientation::MinusPlus, 903, true),
            mk_edge(0, 6_000, 1, 60_010, BndOrientation::MinusPlus, 904, true),
            mk_edge(0, 8_100, 1, 60_012, BndOrientation::MinusPlus, 905, true),
            mk_edge(0, 10_200, 1, 60_014, BndOrientation::PlusMinus, 906, true),
            mk_edge(0, 12_300, 1, 60_016, BndOrientation::PlusMinus, 907, true),
            mk_edge(0, 12_305, 1, 60_020, BndOrientation::PlusMinus, 908, true),
            mk_edge(0, 12_310, 1, 60_024, BndOrientation::PlusMinus, 909, true),
        ]);
        let mut g_4bin = GlobalSvGraph::new();
        g_4bin.enable_streaming_finalization(
            TlenHistogram::new(),
            std::sync::Arc::new(BTreeMap::new()),
            false,
        );
        g_4bin.merge_tile_sketch(sk_4bin);
        g_4bin.mark_contig_completed(0);
        g_4bin.mark_contig_completed(1);
        g_4bin.flush_remaining_streaming_state();
        assert!(
            g_4bin
                .estimate_mei_donor_span(1, 60_000, 60_024, &BTreeMap::new(), false)
                .is_some_and(|span| span >= 8_400),
            "4-bin (8,400 bp) MEI donor must survive 4-bin pocket retention"
        );

        // 5. Tight `max_bytes` graph keeps `approx_bytes() <= max_bytes()` across streaming finalize.
        let mut g_tight =
            GlobalSvGraph::with_max_bytes(std::mem::size_of::<GlobalSvGraph>() + 2_048);
        g_tight.enable_streaming_finalization(
            TlenHistogram::new(),
            std::sync::Arc::new(BTreeMap::new()),
            false,
        );
        let mut sk_tight = TileSvSketch::new(0, Pos1(1), Pos1(50_000));
        for i in 0..40u64 {
            sk_tight.unplaced_qname_hashes.push(10_000 + i);
            sk_tight
                .unplaced_qname_positions
                .push(1_000 + (i as u32) * 100);
            sk_tight.unplaced_seen.insert(10_000 + i);
        }
        g_tight.merge_tile_sketch(sk_tight);
        g_tight.finalize_oea_for_tid(0, Some(2_500));
        assert!(g_tight.approx_bytes() <= g_tight.max_bytes());
    }

    #[test]
    fn gap_b_tlen_and_sketch_respect_reject_dup() {
        let mut proper_dup = SamRecord::new();
        proper_dup.name = b"dup_proper".to_vec();
        proper_dup.flags = 0x0001 | 0x0002 | 0x0040 | SAM_FLAG_DUP;
        proper_dup.reference_name = Some("chr1".into());
        proper_dup.mate_reference_name = Some("chr1".into());
        proper_dup.alignment_start = Some(Pos1(1_000));
        proper_dup.mate_alignment_start = Some(Pos1(1_250));
        proper_dup.template_length = 350;
        proper_dup.mapping_quality = Some(60);
        proper_dup.cigar = vec![(100, CigarKind::Match)];
        proper_dup.sequence = vec![b'A'; 100];

        let mut h_rej = TlenHistogram::new();
        assert!(!h_rej.observe_record_owned_with_dup(&proper_dup, 0, Pos1(1), Pos1(5_000), true));
        assert_eq!(h_rej.bins().iter().sum::<u64>(), 0);
        let mut h_keep = TlenHistogram::new();
        assert!(h_keep.observe_record_owned_with_dup(&proper_dup, 0, Pos1(1), Pos1(5_000), false));
        assert_eq!(h_keep.bins().iter().sum::<u64>(), 1);

        let mut disc_dup = proper_dup;
        disc_dup.name = b"dup_disc".to_vec();
        disc_dup.flags = 0x0001 | 0x0040 | SAM_FLAG_DUP;
        disc_dup.mate_alignment_start = Some(Pos1(9_000));
        disc_dup.template_length = 8_100;
        let off = BTreeSet::new();
        let mut sk_rej = TileSvSketch::new(0, Pos1(1), Pos1(50_000)).with_reject_dup(true);
        sk_rej.observe_record_with_off_fasta(&disc_dup, true, false, false, &off, |_| Some(0));
        assert!(sk_rej.edges.is_empty());

        let mut sk_keep = TileSvSketch::new(0, Pos1(1), Pos1(50_000)).with_reject_dup(false);
        sk_keep.observe_record_with_off_fasta(&disc_dup, true, false, false, &off, |_| Some(0));
        assert!(!sk_keep.edges.is_empty());
    }
}
