//! Banded affine Partial-Order Alignment (`POA`) and bounded long-read SV collector.
//!
//! Powers `--preset hifi|ont --sv=local|graph|full` by reconstructing multi-kilobase insertion and
//! deletion breakpoint consensus sequences from
//! noisy long reads (`PacBio HiFi` and `Oxford Nanopore R10.4.1`) via a bounded, quality-weighted
//! directed acyclic graph (`SPOA`-inspired banded Gotoh affine alignment + cut-flow heaviest-bundle
//! consensus; Vaser et al. 2017, Lee et al. 2002) coupled with an `O(|cigar|)` gap-coalescing
//! per-allele cluster collector.
//!
//! # Empirical Invariants (`M0` `HG002` ONT R10.4.1 SUP & `HG008` PacBio Revio HiFi)
//! 1. **Per-allele `<= 24`-read downsampling (never per-locus):** `LongReadSvCollector` and
//!    [`cluster_long_read_sv_obs`] cluster observations by `(kind, pos_tol = 150, len_ratio >= 0.70)`
//!    *before* capping POA payloads to [`MAX_POA_CLUSTER_READS`] (`24`), preserving both alleles at
//!    compound-heterozygous VNTR loci (such as `HG008` `chr1:224013772` `SV_242` `2,410 bp` +
//!    `SV_219` `4,775 bp` `INS`) while retaining full deduplicated Tumor/Normal read counts.
//! 2. **Zero prefix truncation above `3,596 bp`:** Deletions slice `<= 500 bp` across the ALT
//!    junction (`2 * DEFAULT_POA_FLANK_BP`); insertions up to [`MAX_EXPLICIT_POA_INS_BP`]
//!    (`3,596 bp`) fit inside [`MAX_POA_WINDOW_BP`] (`4,096 bp`) with full `250 bp` flanks;
//!    insertions exceeding `3,596 bp` store paired `(left <= 500 bp, right <= 500 bp, ins_len)`
//!    slices routed to [`run_split_junction_poa`] so the right flanking reference anchor is never
//!    prefix-truncated.
//! 3. **Bounded memory & DAG vertices:** Single-cluster POA DAGs enforce a graceful
//!    [`MAX_POA_DAG_NODES`] (`12,000`) ceiling (`2.356x` worst-case ONT VNTR inflation at
//!    `4,096 bp` = `9,650 < 12,000`), and [`LongReadSvCollector`] enforces hard per-tile caps of
//!    [`MAX_LONG_READ_CLUSTERS`] (`1,024`), [`MAX_LONG_READ_TILE_SPANS`] (`8,192`), and
//!    [`MAX_LONG_READ_TILE_BYTES`] (`16 MiB`).
//!
//! # References
//! - Vaser R, Sović I, Nagarajan N & Šikić M. *Fast and accurate de novo genome assembly from
//!   long uncorrected reads.* Genome Research 27, 737–746 (2017). `doi:10.1101/gr.214270.116`
//! - Lee C, Grasso C & Sharlow MF. *Multiple sequence alignment using partial order graphs.*
//!   Bioinformatics 18, 452–464 (2002). `doi:10.1093/bioinformatics/18.3.452`
//! - Lee C. *Generating consensus sequences from partial order multiple sequence alignment graphs.*
//!   Bioinformatics 19, 999–1008 (2003). `doi:10.1093/bioinformatics/btg109`

use crate::bam::SamRecord;
use crate::sv_collect::{hash_qname, SampleColor, DEFAULT_RESERVOIR_SEED};
use crate::sv_kmer::QualSlice;
use crate::types::{Pos1, VardictError};
use crate::variations::PhaseSetCounts;
use noodles::sam::alignment::record::cigar::op::Kind as CigarKind;
use std::cmp::{Ordering, Reverse};
use std::collections::{BTreeMap, VecDeque};

// ---------------------------------------------------------------------------
// Calibrated POA & Long-Read Collector Constants
// ---------------------------------------------------------------------------

/// Maximum reads integrated into a single per-allele POA DAG (`M0`-calibrated cap).
pub const MAX_POA_CLUSTER_READS: usize = 24;

/// Maximum explicit single-window POA sequence length in base pairs (`4,096 bp`).
pub const MAX_POA_WINDOW_BP: usize = 4_096;

/// Default symmetric reference flanking anchor length (`250 bp`) extracted around SV breakpoints.
pub const DEFAULT_POA_FLANK_BP: usize = 250;

/// Maximum explicit insertion length (`MAX_POA_WINDOW_BP - 2 * DEFAULT_POA_FLANK_BP = 3,596 bp`)
/// eligible for single-window POA without truncating either `250 bp` flanking reference anchor.
pub const MAX_EXPLICIT_POA_INS_BP: usize = MAX_POA_WINDOW_BP - 2 * DEFAULT_POA_FLANK_BP;

/// Hard ceiling on total vertices in a single POA DAG (`12,000` nodes).
pub const MAX_POA_DAG_NODES: usize = 12_000;

/// Inner 5'/3' insertion prefix/suffix length (`250 bp`) paired with [`DEFAULT_POA_FLANK_BP`]
/// (`<= 500 bp` per side) for split-junction POA on insertions exceeding [`MAX_EXPLICIT_POA_INS_BP`].
pub const SPLIT_JUNCTION_INNER_BP: usize = 250;

/// Default base POA DP band half-width (`128`; dynamically scaled within `[64, 512]`).
pub const DEFAULT_POA_BAND_WIDTH: usize = 128;

/// Minimum permitted dynamic POA DP band half-width (`64`).
pub const MIN_POA_BAND_WIDTH: usize = 64;

/// Maximum permitted dynamic POA DP band half-width (`512`).
pub const MAX_POA_BAND_WIDTH: usize = 512;

/// Maximum extracted deletion POA window length (`2 * DEFAULT_POA_FLANK_BP = 500 bp`).
pub const MAX_DEL_POA_WINDOW_BP: usize = 2 * DEFAULT_POA_FLANK_BP;

/// Maximum extracted split-junction single-side window length (`250 + 250 = 500 bp`).
pub const MAX_SPLIT_JUNCTION_WINDOW_BP: usize = DEFAULT_POA_FLANK_BP + SPLIT_JUNCTION_INNER_BP;

/// Default POA nucleotide match reward (`+2`).
pub const DEFAULT_POA_MATCH_SCORE: i32 = 2;

/// Default POA nucleotide mismatch penalty (`4`, applied as `-4`).
pub const DEFAULT_POA_MISMATCH_PENALTY: i32 = 4;

/// Default POA affine gap-open penalty (`4`; gap of length `L >= 1` costs `-(4 + 2 * L)`).
pub const DEFAULT_POA_GAP_OPEN: i32 = 4;

/// Default POA affine gap-extension penalty (`2`).
pub const DEFAULT_POA_GAP_EXTEND: i32 = 2;

/// Maximum magnitude (`4,000`) permitted for individual POA match, mismatch, or gap parameters.
pub const MAX_POA_SCORE_PARAM: i32 = 4_000;

/// Phred base-quality threshold (`Q >= 10`) separating high-weight (`2`) from low-weight (`1`) bases.
pub const POA_HIGH_QUAL_THRESHOLD: u8 = 10;

/// POA node/edge weight assigned to bases with `Q >= high_qual_threshold` (or missing `QUAL = *`).
pub const POA_HIGH_QUAL_WEIGHT: u32 = 2;

/// POA node/edge weight assigned to bases with `Q < high_qual_threshold`.
pub const POA_LOW_QUAL_WEIGHT: u32 = 1;

/// Hard ceiling on distinct SV allele clusters retained per tile (`1,024`).
pub const MAX_LONG_READ_CLUSTERS: usize = 1_024;
/// Absolute upper bound (`64 * MAX_LONG_READ_CLUSTERS`) for tile-scaled `max_clusters`.
pub const HARD_MAX_LONG_READ_CLUSTERS: usize = MAX_LONG_READ_CLUSTERS * 64;

/// Hard ceiling on retained heap memory across [`LongReadSvCollector`] per tile (`16 MiB`).
pub const MAX_LONG_READ_TILE_BYTES: usize = 16 * 1024 * 1024;

/// Hard ceiling on 1-D primary alignment spans retained in the tile span reservoir (`8,192`).
pub const MAX_LONG_READ_TILE_SPANS: usize = 8_192;

/// Default minimum coalesced CIGAR insertion or deletion net length (`30 bp`).
pub const MIN_LONG_READ_SV_BP: u32 = 30;

/// Default maximum intervening gap (`15 bp`) across which fragmented same-kind CIGAR indels coalesce.
pub const MAX_CIGAR_COALESCE_GAP_BP: u32 = 15;

/// Default genomic breakpoint clustering tolerance (`150 bp`).
pub const DEFAULT_CLUSTER_POS_TOL_BP: u32 = 150;

/// Default minimum SV length similarity ratio (`0.70` = `min(a, b) / max(a, b) >= 0.70`).
pub const DEFAULT_CLUSTER_MIN_LEN_RATIO: f64 = 0.70;

/// Default Phred base quality (`20`) threshold used for `high_qual_count` (`hicnt`) tracking.
pub const DEFAULT_CLUSTER_HIGH_QUAL: u8 = 20;

/// Default maximum banded POA dynamic-programming cells per alignment (`8,388,608` cells = `96 MiB`
/// across `h`/`e`/`f`, comfortably accommodating `len_diff + 64` bands up to `3,596 bp` VNTRs).
pub const DEFAULT_POA_MAX_DP_CELLS: usize = 8_388_608;

/// Hard ceiling on banded POA dynamic-programming cells per alignment (`16,777_216` cells).
pub const HARD_MAX_POA_DP_CELLS: usize = 16_777_216;

/// Unreachable Gotoh DP sentinel (`i32::MIN / 2`) leaving saturation headroom against underflow.
const POA_NEG_INF: i32 = i32::MIN / 2;
/// Default Phred base quality (`Q30`) assumed when a SAM record carries missing `QUAL = *`.
const MISSING_QUAL_DEFAULT_PHRED_U8: u8 = crate::sv::SAM_MISSING_QUAL_FALLBACK_PHRED;
/// Fixed-point (`* 1,000`) Phred quality (`30,000`) assumed when `QUAL = *`.
const MISSING_QUAL_DEFAULT_X1000: u32 = (crate::sv::SAM_MISSING_QUAL_FALLBACK_PHRED as u32) * 1_000;
/// Minimum CIGAR indel length (`4 bp`) starting or extending a coalesced SV component directly;
/// shorter `1..=3 bp` indels accumulate in `pending_*_micro` and merge only across bridged gaps.
const MIN_COALESCE_COMPONENT_BP: u32 = 4;
/// Minimum deletion size (`200 bp`) eligible for proportional scar bridging (`gap <= min(len/8, 64)`).
const LARGE_DEL_COALESCE_MIN_BP: u32 = crate::sv::LARGE_DEL_COALESCE_MIN_BP as u32;
/// Proportional scar-bridging divisor (`len / 8`) for `>= 200 bp` fragmented long-read deletions.
const LARGE_DEL_COALESCE_GAP_DIV: u32 = crate::sv::LARGE_DEL_COALESCE_GAP_DIV as u32;
/// Hard ceiling (`64 bp`) on intervening alignment scars bridged between `>= 200 bp` deletions.
const MAX_LARGE_DEL_COALESCE_GAP_BP: u32 = crate::sv::MAX_LARGE_DEL_COALESCE_GAP_BP as u32;
/// Maximum internal query scar bases (`100 bp`) permitted inside a coalesced deletion component.
const MAX_COALESCED_DEL_INTERNAL_QSPAN_BP: usize = 100;
/// SAM flag mask (`0x4 | 0x100 | 0x200`) rejecting unmapped, secondary, and QC-fail reads.
const REJECT_UNMAPPED_NONPRIMARY_QC_MASK: u16 = 0x0004 | 0x0100 | 0x0200;
/// SAM duplicate flag (`0x400`), rejected when [`LongReadCollectorConfig::reject_dup`] is `true`.
const SAM_FLAG_DUP: u16 = 0x0400;

/// Struct footprint of [`LongReadCluster`] inside [`LongReadSvCollector`]'s `Vec` buffer.
const CLUSTER_BASE_OVERHEAD_BYTES: usize = std::mem::size_of::<LongReadCluster>();
/// Accounted `BTreeMap<u64, DedupObsMeta>` node footprint (`2x` fill factor + header) per distinct molecule.
const DEDUP_QNAME_ENTRY_BYTES: usize =
    (std::mem::size_of::<u64>() + std::mem::size_of::<DedupObsMeta>()) * 2 + 16;
/// Accounted `BTreeMap<PoaReservoirKey, RetainedPoaEntry>` node + slice header footprint (`2x` fill factor + header).
const POA_RESERVOIR_ENTRY_OVERHEAD_BYTES: usize =
    (std::mem::size_of::<PoaReservoirKey>() + std::mem::size_of::<RetainedPoaEntry>()) * 2 + 32;
/// Accounted `BTreeMap<SpanReservoirKey, LongReadSpan>` node footprint (`2x` fill factor + header) per retained 1-D span.
const SPAN_RESERVOIR_ENTRY_BYTES: usize =
    (std::mem::size_of::<SpanReservoirKey>() + std::mem::size_of::<LongReadSpan>()) * 2 + 16;
/// Fixed-point multiplier (`4,096`) prioritizing column net base support `(weight - del_weight)` over tie-break edge weight.
const CONSENSUS_NODE_GAIN_SCALE: i64 = 4_096;

/// `SplitMix64` domain separator for deterministic 24-read per-cluster POA reservoir keys.
const DOMAIN_POA_RESERVOIR: u64 = 0x9e37_79b9_7f4a_7c15;
/// `SplitMix64` domain separator for deterministic 8,192-span per-tile depth reservoir keys.
const DOMAIN_SPAN_RESERVOIR: u64 = 0xd1b5_4a32_d192_ed03;

#[inline]
const fn mix64(mut z: u64) -> u64 {
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    z ^ (z >> 31)
}

#[inline]
const fn encode_poa_base(b: u8) -> (u8, u8) {
    let up = b.to_ascii_uppercase();
    match up {
        b'A' => (b'A', 0),
        b'C' => (b'C', 1),
        b'G' => (b'G', 2),
        b'T' => (b'T', 3),
        _ => (b'N', 4),
    }
}

#[inline]
fn slice_qual<'a>(qual: QualSlice<'a>, lo: usize, hi: usize) -> QualSlice<'a> {
    if qual.is_empty() || lo >= hi {
        return QualSlice::Raw(&[]);
    }
    match qual {
        QualSlice::Raw(q) => QualSlice::Raw(q.get(lo..hi.min(q.len())).unwrap_or(&[])),
        QualSlice::Phred33(q) => QualSlice::Phred33(q.get(lo..hi.min(q.len())).unwrap_or(&[])),
    }
}

#[inline]
fn decode_qual_range_to_raw(qual: QualSlice<'_>, lo: usize, hi: usize) -> Box<[u8]> {
    if qual.is_empty() || lo >= hi {
        return Box::new([]);
    }
    let mut out = Vec::with_capacity(hi.saturating_sub(lo));
    for idx in lo..hi {
        out.push(qual.phred_at(idx).unwrap_or(0));
    }
    out.into_boxed_slice()
}

#[inline]
fn compute_mean_qual_x1000(qual: QualSlice<'_>, lo: usize, hi: usize) -> u32 {
    let len = hi.saturating_sub(lo);
    if len == 0 || qual.is_empty() {
        return MISSING_QUAL_DEFAULT_X1000;
    }
    let mut sum_q = 0u64;
    for idx in lo..hi {
        sum_q = sum_q.saturating_add(u64::from(qual.phred_at(idx).unwrap_or(0)));
    }
    let len_u64 = len as u64;
    let scaled = sum_q
        .saturating_mul(1_000)
        .saturating_add(len_u64 / 2)
        .checked_div(len_u64)
        .unwrap_or(u64::from(MISSING_QUAL_DEFAULT_X1000));
    u32::try_from(scaled).unwrap_or(u32::MAX)
}

/// Returns the quality-calibrated POA node weight (`2` for `Q >= high_qual_threshold` or empty
/// `QUAL = *`, `1` for `Q < high_qual_threshold`).
#[inline]
#[must_use]
pub fn poa_base_weight(qual: QualSlice<'_>, idx: usize, high_qual_threshold: u8) -> u32 {
    if qual.is_empty() {
        return POA_HIGH_QUAL_WEIGHT;
    }
    match qual.phred_at(idx) {
        Some(q) if q >= high_qual_threshold => POA_HIGH_QUAL_WEIGHT,
        _ => POA_LOW_QUAL_WEIGHT,
    }
}

// ---------------------------------------------------------------------------
// Banded Affine POA Public Configuration & Types
// ---------------------------------------------------------------------------

/// Configuration for cleanroom banded Gotoh affine Partial-Order Alignment (`POA`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct PoaConfig {
    /// Maximum reads aligned into one POA DAG (`1..=MAX_POA_CLUSTER_READS`, default: `24`).
    pub max_reads: usize,
    /// Maximum input read window length in bp (`1..=MAX_POA_WINDOW_BP`, default: `4,096`).
    pub max_window_bp: usize,
    /// Hard ceiling on total vertices in one POA DAG (`1..=MAX_POA_DAG_NODES`, default: `12,000`).
    pub max_dag_nodes: usize,
    /// Hard ceiling on banded DP matrix cells per read alignment
    /// (`1..=HARD_MAX_POA_DP_CELLS`, default: [`DEFAULT_POA_MAX_DP_CELLS`] = `8,388,608`).
    pub max_dp_cells: usize,
    /// Base DP band half-width (`MIN_POA_BAND_WIDTH..=MAX_POA_BAND_WIDTH`, default: `128`).
    pub band_width: usize,
    /// Positive reward per nucleotide match (`1..=MAX_POA_SCORE_PARAM`, default: `2`).
    pub match_score: i32,
    /// Positive penalty subtracted per nucleotide mismatch (`1..=MAX_POA_SCORE_PARAM`, default: `4`).
    pub mismatch_penalty: i32,
    /// Non-negative affine gap-open penalty (`0..=MAX_POA_SCORE_PARAM`, default: `4`).
    pub gap_open: i32,
    /// Positive affine gap-extension penalty (`1..=MAX_POA_SCORE_PARAM`, default: `2`).
    pub gap_extend: i32,
    /// Phred base quality floor receiving [`POA_HIGH_QUAL_WEIGHT`] (`2`; default: `10`).
    pub high_qual_threshold: u8,
}

/// Default `M0`-calibrated [`PoaConfig`].
pub const DEFAULT_POA_CONFIG: PoaConfig = PoaConfig {
    max_reads: MAX_POA_CLUSTER_READS,
    max_window_bp: MAX_POA_WINDOW_BP,
    max_dag_nodes: MAX_POA_DAG_NODES,
    max_dp_cells: DEFAULT_POA_MAX_DP_CELLS,
    band_width: DEFAULT_POA_BAND_WIDTH,
    match_score: DEFAULT_POA_MATCH_SCORE,
    mismatch_penalty: DEFAULT_POA_MISMATCH_PENALTY,
    gap_open: DEFAULT_POA_GAP_OPEN,
    gap_extend: DEFAULT_POA_GAP_EXTEND,
    high_qual_threshold: POA_HIGH_QUAL_THRESHOLD,
};

impl Default for PoaConfig {
    #[inline]
    fn default() -> Self {
        DEFAULT_POA_CONFIG
    }
}

impl PoaConfig {
    /// Validates all POA capacity bounds, dynamic band limits, and affine scoring parameters.
    ///
    /// # Errors
    /// Returns [`VardictError::Parse`] if any parameter lies outside its safe operating range.
    pub fn validate(&self) -> Result<(), VardictError> {
        if self.max_reads == 0 || self.max_reads > MAX_POA_CLUSTER_READS {
            return Err(VardictError::Parse(format!(
                "PoaConfig::max_reads must be in 1..={MAX_POA_CLUSTER_READS} (got {})",
                self.max_reads
            )));
        }
        if self.max_window_bp == 0 || self.max_window_bp > MAX_POA_WINDOW_BP {
            return Err(VardictError::Parse(format!(
                "PoaConfig::max_window_bp must be in 1..={MAX_POA_WINDOW_BP} (got {})",
                self.max_window_bp
            )));
        }
        if self.max_dag_nodes == 0 || self.max_dag_nodes > MAX_POA_DAG_NODES {
            return Err(VardictError::Parse(format!(
                "PoaConfig::max_dag_nodes must be in 1..={MAX_POA_DAG_NODES} (got {})",
                self.max_dag_nodes
            )));
        }
        if self.max_dp_cells == 0 || self.max_dp_cells > HARD_MAX_POA_DP_CELLS {
            return Err(VardictError::Parse(format!(
                "PoaConfig::max_dp_cells must be in 1..={HARD_MAX_POA_DP_CELLS} (got {})",
                self.max_dp_cells
            )));
        }
        if self.band_width < MIN_POA_BAND_WIDTH || self.band_width > MAX_POA_BAND_WIDTH {
            return Err(VardictError::Parse(format!(
                "PoaConfig::band_width must be in {MIN_POA_BAND_WIDTH}..={MAX_POA_BAND_WIDTH} (got {})",
                self.band_width
            )));
        }
        if self.match_score <= 0 || self.match_score > MAX_POA_SCORE_PARAM {
            return Err(VardictError::Parse(format!(
                "PoaConfig::match_score must be in 1..={MAX_POA_SCORE_PARAM} (got {})",
                self.match_score
            )));
        }
        if self.mismatch_penalty <= 0 || self.mismatch_penalty > MAX_POA_SCORE_PARAM {
            return Err(VardictError::Parse(format!(
                "PoaConfig::mismatch_penalty must be in 1..={MAX_POA_SCORE_PARAM} (got {})",
                self.mismatch_penalty
            )));
        }
        if self.gap_open < 0 || self.gap_open > MAX_POA_SCORE_PARAM {
            return Err(VardictError::Parse(format!(
                "PoaConfig::gap_open must be in 0..={MAX_POA_SCORE_PARAM} (got {})",
                self.gap_open
            )));
        }
        if self.gap_extend <= 0 || self.gap_extend > MAX_POA_SCORE_PARAM {
            return Err(VardictError::Parse(format!(
                "PoaConfig::gap_extend must be in 1..={MAX_POA_SCORE_PARAM} (got {})",
                self.gap_extend
            )));
        }
        Ok(())
    }
}

/// Borrowed read window passed into [`run_poa_consensus`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct PoaRead<'a> {
    /// ASCII nucleotide window (`A/C/G/T/N`, case-insensitive) in forward `+` reference strand.
    pub seq: &'a [u8],
    /// Zero-allocation base-quality view ([`QualSlice::Raw`] or [`QualSlice::Phred33`];
    /// empty `&[]` represents missing `QUAL = *`).
    pub qual: QualSlice<'a>,
    /// Deterministic 64-bit `QNAME` hash used for permutation-invariant backbone tie-breaking.
    pub qname_hash: u64,
}

impl<'a> PoaRead<'a> {
    /// Creates a [`PoaRead`] from pre-hashed `qname_hash`, `seq`, and `qual`.
    #[inline]
    #[must_use]
    pub const fn new(seq: &'a [u8], qual: QualSlice<'a>, qname_hash: u64) -> Self {
        Self {
            seq,
            qual,
            qname_hash,
        }
    }

    /// Creates a [`PoaRead`] from raw `qname` bytes and ASCII Phred+33 quality scores (`'!'..='~'`).
    #[inline]
    #[must_use]
    pub fn from_phred33(qname: &[u8], seq: &'a [u8], qual_ascii: &'a [u8]) -> Self {
        Self {
            seq,
            qual: QualSlice::Phred33(qual_ascii),
            qname_hash: hash_qname(qname),
        }
    }

    /// Creates a [`PoaRead`] from raw `qname` bytes and numeric Phred scores (`0..=93`).
    #[inline]
    #[must_use]
    pub fn from_raw_qual(qname: &[u8], seq: &'a [u8], qual_raw: &'a [u8]) -> Self {
        Self {
            seq,
            qual: QualSlice::Raw(qual_raw),
            qname_hash: hash_qname(qname),
        }
    }

    /// Computes mean decoded Phred base quality (`30.0` when `qual` is empty / `QUAL = *`).
    #[inline]
    #[must_use]
    pub fn mean_phred(&self) -> f64 {
        if self.seq.is_empty() || self.qual.is_empty() {
            return f64::from(MISSING_QUAL_DEFAULT_PHRED_U8);
        }
        let mut sum = 0u64;
        for idx in 0..self.seq.len() {
            sum = sum.saturating_add(u64::from(self.qual.phred_at(idx).unwrap_or(0)));
        }
        (sum as f64) / (self.seq.len() as f64)
    }
}

/// Per-read integration outcome inside [`run_poa_consensus`].
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum PoaIntegrateOutcome {
    /// Read aligned and integrated into the POA DAG.
    Integrated,
    /// Skipped gracefully because integration or DP cells exceeded `max_dag_nodes` / `max_dp_cells`.
    CappedByNodes,
    /// Skipped gracefully because the banded DP sink or traceback was unreachable.
    BandUnreachable,
}

/// Consensus sequence and graph telemetry produced by [`run_poa_consensus`].
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PoaConsensus {
    /// Reconstructed uppercase ASCII consensus sequence (`A/C/G/T`).
    pub seq: Vec<u8>,
    /// Per-base accumulated quality weight (`2` for `Q >= 10`, `1` for `Q < 10`) along `seq`.
    pub base_weights: Vec<u32>,
    /// Per-base integrated read support count along `seq`.
    pub base_read_counts: Vec<u32>,
    /// Number of reads integrated into the POA DAG (`1..=MAX_POA_CLUSTER_READS`).
    pub reads_integrated: usize,
    /// Number of candidate reads skipped gracefully due to `max_dag_nodes` or `max_dp_cells`.
    pub reads_capped_by_nodes: usize,
    /// Number of candidate reads skipped gracefully because the DP band/traceback was unreachable.
    pub reads_band_skipped: usize,
    /// Total vertices allocated in the POA DAG (`<= config.max_dag_nodes <= MAX_POA_DAG_NODES`).
    pub dag_nodes: usize,
    /// Total directed edges in the POA DAG.
    pub dag_edges: usize,
    /// Sum of quality weights across all consensus bases on the winning heaviest-bundle path.
    pub total_weight: u64,
}

impl PoaConsensus {
    /// Total candidate reads skipped across node/DP-cell caps and band unreachability (`0` silent drops).
    #[inline]
    #[must_use]
    pub const fn total_reads_dropped(&self) -> usize {
        self.reads_capped_by_nodes
            .saturating_add(self.reads_band_skipped)
    }
}

/// Paired left-junction and right-junction read slices for insertions exceeding
/// [`MAX_EXPLICIT_POA_INS_BP`] (`3,596 bp`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct SplitJunctionRead<'a> {
    /// Left junction window (`<= 250 bp` upstream ref flank + `<= 250 bp` 5' insertion prefix).
    pub left: PoaRead<'a>,
    /// Right junction window (`<= 250 bp` 3' insertion suffix + `<= 250 bp` downstream ref flank).
    pub right: PoaRead<'a>,
    /// Full un-truncated CIGAR/coalesced insertion length in base pairs.
    pub ins_len: u32,
}

impl<'a> SplitJunctionRead<'a> {
    /// Constructs a [`SplitJunctionRead`] from pre-sliced `left` and `right` junction reads.
    #[inline]
    #[must_use]
    pub const fn new(left: PoaRead<'a>, right: PoaRead<'a>, ins_len: u32) -> Self {
        Self {
            left,
            right,
            ins_len,
        }
    }

    /// Slices a full window read into paired `left` and `right` junction slices.
    ///
    /// Preserves both flanking anchors (`<= flank_bp + inner_bp` per side) without losing the
    /// 3' right flanking anchor when `left_flank == right_flank == flank_bp`.
    #[must_use]
    pub fn from_full_window(
        read: PoaRead<'a>,
        ins_len: u32,
        flank_bp: usize,
        inner_bp: usize,
    ) -> Option<Self> {
        let flank_u16 = u16::try_from(flank_bp.min(usize::from(u16::MAX))).unwrap_or(u16::MAX);
        Self::from_explicit_window(read, ins_len, flank_u16, flank_u16, inner_bp)
    }

    /// Slices an [`LongReadPoaPayload::Explicit`] window using its actual captured
    /// `(left_flank_bp, right_flank_bp)` offsets plus `inner_bp` of 5'/3' insertion sequence.
    ///
    /// Prevents partial-flank reads in mixed `Explicit` + `SplitJunction` clusters from shifting
    /// the breakpoint diagonal or splicing interior insertion bases into junction consensus.
    #[must_use]
    pub fn from_explicit_window(
        read: PoaRead<'a>,
        ins_len: u32,
        left_flank_bp: u16,
        right_flank_bp: u16,
        inner_bp: usize,
    ) -> Option<Self> {
        let total_len = read.seq.len();
        if total_len == 0 {
            return None;
        }
        let lf = usize::from(left_flank_bp).min(total_len);
        let rf = usize::from(right_flank_bp).min(total_len.saturating_sub(lf));
        let ins_end_in_win = total_len.saturating_sub(rf);

        let left_side_cap = lf.saturating_add(inner_bp).clamp(1, MAX_POA_WINDOW_BP);
        let mut left_hi = left_side_cap.min(ins_end_in_win).min(total_len);
        if left_hi == 0 {
            left_hi = left_side_cap.min(total_len);
        }

        let right_side_cap = rf.saturating_add(inner_bp).clamp(1, MAX_POA_WINDOW_BP);
        let mut right_lo = total_len.saturating_sub(right_side_cap).max(lf);
        if right_lo >= total_len {
            right_lo = total_len.saturating_sub(right_side_cap.min(total_len));
        }

        let left_seq = read.seq.get(..left_hi)?;
        let right_seq = read.seq.get(right_lo..total_len)?;
        Some(Self {
            left: PoaRead {
                seq: left_seq,
                qual: slice_qual(read.qual, 0, left_hi),
                qname_hash: read.qname_hash,
            },
            right: PoaRead {
                seq: right_seq,
                qual: slice_qual(read.qual, right_lo, total_len),
                qname_hash: read.qname_hash,
            },
            ins_len,
        })
    }
}

/// Dual-junction consensus produced by [`run_split_junction_poa`] for large insertions
/// (`ins_len > MAX_EXPLICIT_POA_INS_BP = 3,596 bp`).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SplitJunctionConsensus {
    /// Left breakpoint POA consensus (`upstream ref flank + 5' insertion prefix`).
    pub left: PoaConsensus,
    /// Right breakpoint POA consensus (`3' insertion suffix + downstream ref flank`).
    pub right: PoaConsensus,
    /// Median insertion length in bp across the selected cluster reads (`SVLEN`).
    pub consensus_ins_len: u32,
    /// Minimum insertion length in bp across the selected cluster reads.
    pub min_ins_len: u32,
    /// Maximum insertion length in bp across the selected cluster reads.
    pub max_ins_len: u32,
}

// ---------------------------------------------------------------------------
// Deterministic Rational Mean-Quality & Backbone Ordering
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
struct ExactMeanQual {
    sum_q: u64,
    len: u64,
}

impl ExactMeanQual {
    #[inline]
    fn from_read(seq_len: usize, qual: QualSlice<'_>) -> Self {
        let len_u64 = (seq_len as u64).max(1);
        if seq_len == 0 || qual.is_empty() {
            return Self {
                sum_q: u64::from(MISSING_QUAL_DEFAULT_PHRED_U8).saturating_mul(len_u64),
                len: len_u64,
            };
        }
        let mut sum_q = 0u64;
        for idx in 0..seq_len {
            sum_q = sum_q.saturating_add(u64::from(qual.phred_at(idx).unwrap_or(0)));
        }
        Self {
            sum_q,
            len: len_u64,
        }
    }

    #[inline]
    fn combine(self, other: Self) -> Self {
        Self {
            sum_q: self.sum_q.saturating_add(other.sum_q),
            len: self.len.saturating_add(other.len).max(1),
        }
    }
}

impl Ord for ExactMeanQual {
    #[inline]
    fn cmp(&self, other: &Self) -> Ordering {
        let lhs = u128::from(self.sum_q).saturating_mul(u128::from(other.len));
        let rhs = u128::from(other.sum_q).saturating_mul(u128::from(self.len));
        lhs.cmp(&rhs)
    }
}

impl PartialOrd for ExactMeanQual {
    #[inline]
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

#[inline]
fn cmp_uppercase_seq_and_qual(a: &PoaRead<'_>, b: &PoaRead<'_>) -> Ordering {
    for (&ba, &bb) in a.seq.iter().zip(b.seq.iter()) {
        let ord = ba.to_ascii_uppercase().cmp(&bb.to_ascii_uppercase());
        if ord != Ordering::Equal {
            return ord;
        }
    }
    let len_ord = a.seq.len().cmp(&b.seq.len());
    if len_ord != Ordering::Equal {
        return len_ord;
    }
    let q_len = a.qual.len().min(b.qual.len());
    for idx in 0..q_len {
        let qa = a.qual.phred_at(idx).unwrap_or(0);
        let qb = b.qual.phred_at(idx).unwrap_or(0);
        let ord = qa.cmp(&qb);
        if ord != Ordering::Equal {
            return ord;
        }
    }
    a.qual.len().cmp(&b.qual.len())
}

#[inline]
fn median_usize_sorted(sorted_lens: &[usize]) -> usize {
    let n = sorted_lens.len();
    if n == 0 {
        return 0;
    }
    let mid = n / 2;
    if n % 2 == 1 {
        sorted_lens.get(mid).copied().unwrap_or(0)
    } else {
        let lo = mid
            .checked_sub(1)
            .and_then(|i| sorted_lens.get(i).copied())
            .unwrap_or(0);
        let hi = sorted_lens.get(mid).copied().unwrap_or(lo);
        lo.saturating_add(hi) / 2
    }
}

#[inline]
fn median_u32_sorted(sorted_vals: &[u32]) -> u32 {
    let n = sorted_vals.len();
    if n == 0 {
        return 0;
    }
    let mid = n / 2;
    if n % 2 == 1 {
        sorted_vals.get(mid).copied().unwrap_or(0)
    } else {
        let lo = mid
            .checked_sub(1)
            .and_then(|i| sorted_vals.get(i).copied())
            .unwrap_or(0);
        let hi = sorted_vals.get(mid).copied().unwrap_or(lo);
        u32::try_from((u64::from(lo) + u64::from(hi)) / 2).unwrap_or(hi)
    }
}

#[inline]
fn has_acgt_base(seq: &[u8]) -> bool {
    seq.iter().any(|&b| encode_poa_base(b).1 < 4)
}

fn order_poa_reads<'a>(reads: &[PoaRead<'a>], max_reads: usize) -> Vec<PoaRead<'a>> {
    let valid: Vec<PoaRead<'a>> = reads
        .iter()
        .copied()
        .filter(|r| !r.seq.is_empty() && has_acgt_base(r.seq))
        .collect();
    if valid.is_empty() {
        return Vec::new();
    }
    let mut lens: Vec<usize> = valid.iter().map(|r| r.seq.len()).collect();
    lens.sort_unstable();
    let median = median_usize_sorted(&lens);

    let mut annotated: Vec<(usize, ExactMeanQual, PoaRead<'a>)> = valid
        .into_iter()
        .map(|r| {
            let diff = r.seq.len().abs_diff(median);
            let mq = ExactMeanQual::from_read(r.seq.len(), r.qual);
            (diff, mq, r)
        })
        .collect();

    annotated.sort_by(|(da, mqa, ra), (db, mqb, rb)| {
        da.cmp(db)
            .then_with(|| Reverse(*mqa).cmp(&Reverse(*mqb)))
            .then_with(|| ra.qname_hash.cmp(&rb.qname_hash))
            .then_with(|| cmp_uppercase_seq_and_qual(ra, rb))
    });

    annotated
        .into_iter()
        .take(max_reads)
        .map(|(_, _, r)| r)
        .collect()
}

// ---------------------------------------------------------------------------
// Cleanroom Banded Gotoh Affine POA DAG Engine
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct PoaEdge {
    peer: usize,
    weight: u32,
}

#[derive(Clone, Debug)]
struct PoaNode {
    base: u8,
    base_code: u8,
    weight: u32,
    read_count: u32,
    start_weight: u32,
    end_weight: u32,
    aligned_ring: usize,
    in_edges: Vec<PoaEdge>,
    out_edges: Vec<PoaEdge>,
}

impl PoaNode {
    #[inline]
    fn new(node_id: usize, raw_base: u8, weight: u32) -> Self {
        let (base, base_code) = encode_poa_base(raw_base);
        Self {
            base,
            base_code,
            weight,
            read_count: 1,
            start_weight: 0,
            end_weight: 0,
            aligned_ring: node_id,
            in_edges: Vec::new(),
            out_edges: Vec::new(),
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum TraceState {
    Best,
    InsQuery,
    DelGraph,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum NodePlan {
    Existing(usize),
    New {
        raw_base: u8,
        ring_anchor: Option<usize>,
    },
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum BandedDpOutcome {
    SinkRow(usize),
    ExceededMaxDpCells,
    SinkUnreachable,
}

/// Reusable dynamic-programming scratch buffers for [`run_poa_consensus_with_scratch`] and
/// [`run_split_junction_poa_with_scratch`].
#[derive(Clone, Debug, Default)]
pub struct PoaDpScratch {
    topo: Vec<usize>,
    topo_rank: Vec<usize>,
    in_deg: Vec<usize>,
    coord: Vec<f64>,
    row_offsets: Vec<usize>,
    col_lo: Vec<usize>,
    col_hi: Vec<usize>,
    h: Vec<i32>,
    e: Vec<i32>,
    f: Vec<i32>,
    cur_h: Vec<i32>,
    cur_e: Vec<i32>,
    cur_f: Vec<i32>,
    q_codes: Vec<u8>,
    aligned: Vec<Option<usize>>,
    next_min_rank: Vec<Option<usize>>,
    preds_buf: Vec<usize>,
}

impl PoaDpScratch {
    /// Creates an empty reusable POA DP scratch workspace.
    #[inline]
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    #[inline]
    fn cell_index(&self, row: usize, col: usize) -> Option<usize> {
        let lo = *self.col_lo.get(row)?;
        let hi = *self.col_hi.get(row)?;
        if col < lo || col > hi {
            return None;
        }
        self.row_offsets.get(row)?.checked_add(col - lo)
    }

    #[inline]
    fn h_at(&self, row: usize, col: usize) -> i32 {
        self.cell_index(row, col)
            .and_then(|idx| self.h.get(idx).copied())
            .unwrap_or(POA_NEG_INF)
    }

    #[inline]
    fn e_at(&self, row: usize, col: usize) -> i32 {
        self.cell_index(row, col)
            .and_then(|idx| self.e.get(idx).copied())
            .unwrap_or(POA_NEG_INF)
    }

    #[inline]
    fn f_at(&self, row: usize, col: usize) -> i32 {
        self.cell_index(row, col)
            .and_then(|idx| self.f.get(idx).copied())
            .unwrap_or(POA_NEG_INF)
    }
}

struct PoaGraph {
    nodes: Vec<PoaNode>,
}

impl PoaGraph {
    #[inline]
    fn with_capacity(cap: usize) -> Self {
        Self {
            nodes: Vec::with_capacity(cap),
        }
    }

    #[inline]
    fn edge_count(&self) -> usize {
        self.nodes.iter().map(|n| n.out_edges.len()).sum()
    }

    #[inline]
    fn push_node(&mut self, raw_base: u8, weight: u32) -> usize {
        let id = self.nodes.len();
        self.nodes.push(PoaNode::new(id, raw_base, weight));
        id
    }

    #[inline]
    fn splice_ring(&mut self, anchor: usize, new_id: usize) {
        let Some(anchor_next) = self.nodes.get(anchor).map(|n| n.aligned_ring) else {
            return;
        };
        if let Some(new_node) = self.nodes.get_mut(new_id) {
            new_node.aligned_ring = anchor_next;
        }
        if let Some(anchor_node) = self.nodes.get_mut(anchor) {
            anchor_node.aligned_ring = new_id;
        }
    }

    #[inline]
    fn add_edge(&mut self, from: usize, to: usize, weight: u32) {
        if let Some(u_node) = self.nodes.get_mut(from) {
            match u_node.out_edges.binary_search_by_key(&to, |e| e.peer) {
                Ok(pos) => {
                    if let Some(edge) = u_node.out_edges.get_mut(pos) {
                        edge.weight = edge.weight.saturating_add(weight);
                    }
                }
                Err(pos) => {
                    u_node.out_edges.insert(pos, PoaEdge { peer: to, weight });
                }
            }
        }
        if let Some(v_node) = self.nodes.get_mut(to) {
            match v_node.in_edges.binary_search_by_key(&from, |e| e.peer) {
                Ok(pos) => {
                    if let Some(edge) = v_node.in_edges.get_mut(pos) {
                        edge.weight = edge.weight.saturating_add(weight);
                    }
                }
                Err(pos) => {
                    v_node.in_edges.insert(pos, PoaEdge { peer: from, weight });
                }
            }
        }
    }

    #[inline]
    fn seed_backbone(&mut self, read: &PoaRead<'_>, high_qual_threshold: u8) {
        let mut prev_opt: Option<(usize, u32)> = None;
        let len = read.seq.len();
        for (idx, &raw_base) in read.seq.iter().enumerate() {
            let bw = poa_base_weight(read.qual, idx, high_qual_threshold);
            let u = self.push_node(raw_base, bw);
            if idx == 0 {
                if let Some(node) = self.nodes.get_mut(u) {
                    node.start_weight = node.start_weight.saturating_add(bw);
                }
            }
            if idx + 1 == len {
                if let Some(node) = self.nodes.get_mut(u) {
                    node.end_weight = node.end_weight.saturating_add(bw);
                }
            }
            if let Some((prev_u, prev_w)) = prev_opt {
                self.add_edge(prev_u, u, prev_w.min(bw));
            }
            prev_opt = Some((u, bw));
        }
    }

    /// Runs Kahn's `O(V + E)` deterministic topological sort and computes edge-weighted
    /// projected sequence coordinates `coord[u]` for bubble-inflation-proof diagonal banding.
    fn compute_kahn_topo_and_coords(&self, scratch: &mut PoaDpScratch) -> Option<usize> {
        let v_count = self.nodes.len();
        if v_count == 0 {
            return None;
        }
        scratch.topo.clear();
        scratch.in_deg.clear();
        scratch.in_deg.reserve(v_count);
        let mut queue = VecDeque::with_capacity(v_count);

        for (u, node) in self.nodes.iter().enumerate() {
            let deg = node.in_edges.len();
            scratch.in_deg.push(deg);
            if deg == 0 {
                queue.push_back(u);
            }
        }

        while let Some(u) = queue.pop_front() {
            scratch.topo.push(u);
            if let Some(node) = self.nodes.get(u) {
                for edge in &node.out_edges {
                    if let Some(deg_slot) = scratch.in_deg.get_mut(edge.peer) {
                        *deg_slot = deg_slot.saturating_sub(1);
                        if *deg_slot == 0 {
                            queue.push_back(edge.peer);
                        }
                    }
                }
            }
        }

        if scratch.topo.len() != v_count {
            return None;
        }

        scratch.topo_rank.clear();
        scratch.topo_rank.resize(v_count, 0);
        for (rank, &u) in scratch.topo.iter().enumerate() {
            if let Some(slot) = scratch.topo_rank.get_mut(u) {
                *slot = rank;
            }
        }

        scratch.coord.clear();
        scratch.coord.resize(v_count, 0.0);
        let mut max_coord = 0.0_f64;
        for &u in &scratch.topo {
            let c_val = match self.nodes.get(u) {
                Some(node) if !node.in_edges.is_empty() => {
                    let mut num = 0.0_f64;
                    let mut den = 0.0_f64;
                    for edge in &node.in_edges {
                        let pc = scratch.coord.get(edge.peer).copied().unwrap_or(0.0);
                        let wt = f64::from(edge.weight);
                        num += wt * (pc + 1.0);
                        den += wt;
                    }
                    if den > 0.0 {
                        num / den
                    } else {
                        0.0
                    }
                }
                _ => 0.0,
            };
            if let Some(slot) = scratch.coord.get_mut(u) {
                *slot = c_val;
            }
            if c_val > max_coord {
                max_coord = c_val;
            }
        }

        // Anchor non-zero source tips (`in_edges.is_empty() && u != 0`) one step upstream of their child.
        for &u in scratch.topo.iter().rev() {
            if u == 0 {
                continue;
            }
            let Some(node) = self.nodes.get(u) else {
                continue;
            };
            if node.in_edges.is_empty() && !node.out_edges.is_empty() {
                let mut min_child = f64::MAX;
                for edge in &node.out_edges {
                    let cc = scratch.coord.get(edge.peer).copied().unwrap_or(0.0);
                    if cc < min_child {
                        min_child = cc;
                    }
                }
                if min_child.is_finite() {
                    if let Some(slot) = scratch.coord.get_mut(u) {
                        *slot = (min_child - 1.0).max(0.0);
                    }
                }
            }
        }

        let span = (max_coord.round() as usize).saturating_add(1).max(1);
        Some(span)
    }

    #[inline]
    fn min_ring_topo_rank(&self, start_u: usize, topo_rank: &[usize]) -> usize {
        let mut best = topo_rank.get(start_u).copied().unwrap_or(usize::MAX);
        let mut cur = self.nodes.get(start_u).map_or(start_u, |n| n.aligned_ring);
        let mut guard = 0usize;
        while cur != start_u && guard < MAX_POA_CLUSTER_READS {
            if let Some(&r) = topo_rank.get(cur) {
                if r < best {
                    best = r;
                }
            }
            cur = self.nodes.get(cur).map_or(start_u, |n| n.aligned_ring);
            guard += 1;
        }
        best
    }

    #[inline]
    fn find_ring_partner_safe(
        &self,
        start_u: usize,
        target_base: u8,
        prev_rank: Option<usize>,
        next_min_rank: Option<usize>,
        topo_rank: &[usize],
    ) -> Option<(usize, usize)> {
        let mut cur = self.nodes.get(start_u).map_or(start_u, |n| n.aligned_ring);
        let mut guard = 0usize;
        while cur != start_u && guard < MAX_POA_CLUSTER_READS {
            if let Some(node) = self.nodes.get(cur) {
                if node.base == target_base {
                    let rk = topo_rank.get(cur).copied().unwrap_or(usize::MAX);
                    let after_prev = prev_rank.is_none_or(|pr| rk > pr);
                    let before_next = next_min_rank.is_none_or(|nr| rk < nr);
                    if after_prev && before_next {
                        return Some((cur, rk));
                    }
                }
            }
            cur = self.nodes.get(cur).map_or(start_u, |n| n.aligned_ring);
            guard += 1;
        }
        None
    }

    fn run_banded_dp_pass(
        &self,
        read_len: usize,
        graph_span: usize,
        eff_band: usize,
        config: &PoaConfig,
        scratch: &mut PoaDpScratch,
    ) -> BandedDpOutcome {
        let v_count = self.nodes.len();
        let rows = v_count.saturating_add(1);
        scratch.row_offsets.clear();
        scratch.col_lo.clear();
        scratch.col_hi.clear();
        scratch.row_offsets.resize(rows, 0);
        scratch.col_lo.resize(rows, 0);
        scratch.col_hi.resize(rows, 0);

        let root_hi = read_len.min(eff_band);
        if let Some(slot) = scratch.col_hi.get_mut(0) {
            *slot = root_hi;
        }
        let mut total_cells = root_hi.saturating_add(1);
        if total_cells > config.max_dp_cells {
            return BandedDpOutcome::ExceededMaxDpCells;
        }

        let graph_span_f64 = (graph_span.max(1)) as f64;
        let read_len_f64 = read_len as f64;
        for &u in &scratch.topo {
            let row = u.saturating_add(1);
            let c_u = scratch.coord.get(u).copied().unwrap_or(0.0);
            let scaled = ((c_u * read_len_f64) / graph_span_f64).floor();
            let center = 1usize.saturating_add(if scaled > 0.0 { scaled as usize } else { 0 });
            let lo = center.saturating_sub(eff_band).min(read_len);
            let hi = center.saturating_add(eff_band).min(read_len).max(lo);
            if let Some(off_slot) = scratch.row_offsets.get_mut(row) {
                *off_slot = total_cells;
            }
            if let Some(lo_slot) = scratch.col_lo.get_mut(row) {
                *lo_slot = lo;
            }
            if let Some(hi_slot) = scratch.col_hi.get_mut(row) {
                *hi_slot = hi;
            }
            let Some(next_total) = total_cells.checked_add(hi.saturating_sub(lo).saturating_add(1))
            else {
                return BandedDpOutcome::ExceededMaxDpCells;
            };
            if next_total > config.max_dp_cells {
                return BandedDpOutcome::ExceededMaxDpCells;
            }
            total_cells = next_total;
        }

        scratch.h.clear();
        scratch.e.clear();
        scratch.f.clear();
        scratch.h.resize(total_cells, POA_NEG_INF);
        scratch.e.resize(total_cells, POA_NEG_INF);
        scratch.f.resize(total_cells, POA_NEG_INF);

        if let Some(h00) = scratch.h.get_mut(0) {
            *h00 = 0;
        }
        for j in 1..=root_hi {
            let pen = i64::from(config.gap_open)
                .saturating_add(i64::from(config.gap_extend).saturating_mul(j as i64));
            let val = i32::try_from(-pen).unwrap_or(POA_NEG_INF);
            if let Some(e_slot) = scratch.e.get_mut(j) {
                *e_slot = val;
            }
            if let Some(h_slot) = scratch.h.get_mut(j) {
                *h_slot = val;
            }
        }

        let go_ge = config.gap_open.saturating_add(config.gap_extend);
        let ge = config.gap_extend;
        let match_sc = config.match_score;
        let mismatch_pen = config.mismatch_penalty;

        for idx_t in 0..scratch.topo.len() {
            let Some(&u) = scratch.topo.get(idx_t) else {
                continue;
            };
            let Some(u_node) = self.nodes.get(u) else {
                continue;
            };
            let row = u.saturating_add(1);
            let lo = scratch.col_lo.get(row).copied().unwrap_or(0);
            let hi = scratch.col_hi.get(row).copied().unwrap_or(0);
            let r_off = scratch.row_offsets.get(row).copied().unwrap_or(0);
            let width = hi.saturating_sub(lo).saturating_add(1);

            scratch.cur_h.clear();
            scratch.cur_e.clear();
            scratch.cur_f.clear();
            scratch.cur_h.resize(width, POA_NEG_INF);
            scratch.cur_e.resize(width, POA_NEG_INF);
            scratch.cur_f.resize(width, POA_NEG_INF);

            scratch.preds_buf.clear();
            if u_node.in_edges.is_empty() {
                scratch.preds_buf.push(0);
            } else {
                for edge in &u_node.in_edges {
                    scratch.preds_buf.push(edge.peer.saturating_add(1));
                }
            }

            let uc = u_node.base_code;
            for p_idx in 0..scratch.preds_buf.len() {
                let Some(&p_row) = scratch.preds_buf.get(p_idx) else {
                    continue;
                };
                let plo = scratch.col_lo.get(p_row).copied().unwrap_or(0);
                let phi = scratch.col_hi.get(p_row).copied().unwrap_or(0);
                let p_off = scratch.row_offsets.get(p_row).copied().unwrap_or(0);
                let p_width = phi.saturating_sub(plo).saturating_add(1);
                let Some(hp_slice) = scratch.h.get(p_off..p_off.saturating_add(p_width)) else {
                    continue;
                };
                let Some(fp_slice) = scratch.f.get(p_off..p_off.saturating_add(p_width)) else {
                    continue;
                };

                // 1. Vertical deletion transitions F(row, j) for j in max(lo, plo)..=min(hi, phi).
                let f_start = lo.max(plo);
                let f_end = hi.min(phi);
                if f_start <= f_end {
                    let p_sub_start = f_start - plo;
                    let p_sub_len = f_end - f_start + 1;
                    let r_sub_start = f_start - lo;
                    if let (Some(hp_sub), Some(fp_sub), Some(fr_sub)) = (
                        hp_slice.get(p_sub_start..p_sub_start + p_sub_len),
                        fp_slice.get(p_sub_start..p_sub_start + p_sub_len),
                        scratch.cur_f.get_mut(r_sub_start..r_sub_start + p_sub_len),
                    ) {
                        for ((&hp_v, &fp_v), fr_v) in hp_sub.iter().zip(fp_sub.iter()).zip(fr_sub) {
                            let open_v = if hp_v > POA_NEG_INF / 2 {
                                hp_v.saturating_sub(go_ge)
                            } else {
                                POA_NEG_INF
                            };
                            let ext_v = if fp_v > POA_NEG_INF / 2 {
                                fp_v.saturating_sub(ge)
                            } else {
                                POA_NEG_INF
                            };
                            let cand = open_v.max(ext_v);
                            if cand > *fr_v {
                                *fr_v = cand;
                            }
                        }
                    }
                }

                // 2. Diagonal match/mismatch M(row, j) from H(p_row, j - 1).
                let m_start = lo.max(1).max(plo.saturating_add(1));
                let m_end = hi.min(phi.saturating_add(1));
                if m_start <= m_end {
                    let p_sub_start = (m_start - 1) - plo;
                    let m_len = m_end - m_start + 1;
                    let r_sub_start = m_start - lo;
                    let q_sub_start = m_start - 1;
                    if let (Some(hp_sub), Some(q_sub), Some(hr_sub)) = (
                        hp_slice.get(p_sub_start..p_sub_start + m_len),
                        scratch.q_codes.get(q_sub_start..q_sub_start + m_len),
                        scratch.cur_h.get_mut(r_sub_start..r_sub_start + m_len),
                    ) {
                        for ((&hp_prev, &qc), hr_v) in hp_sub.iter().zip(q_sub.iter()).zip(hr_sub) {
                            if hp_prev > POA_NEG_INF / 2 {
                                let sub = if uc < 4 && uc == qc {
                                    match_sc
                                } else {
                                    -mismatch_pen
                                };
                                let cand = hp_prev.saturating_add(sub);
                                if cand > *hr_v {
                                    *hr_v = cand;
                                }
                            }
                        }
                    }
                }
            }

            // 3. Merge F into H and sweep horizontal query insertions E(row, j).
            let mut prev_h = POA_NEG_INF;
            let mut prev_e = POA_NEG_INF;
            for idx_j in 0..width {
                let j = lo + idx_j;
                let fv = scratch.cur_f.get(idx_j).copied().unwrap_or(POA_NEG_INF);
                let mut hv = scratch
                    .cur_h
                    .get(idx_j)
                    .copied()
                    .unwrap_or(POA_NEG_INF)
                    .max(fv);
                let mut ev = POA_NEG_INF;
                if j >= 1 && idx_j >= 1 {
                    let open_e = if prev_h > POA_NEG_INF / 2 {
                        prev_h.saturating_sub(go_ge)
                    } else {
                        POA_NEG_INF
                    };
                    let ext_e = if prev_e > POA_NEG_INF / 2 {
                        prev_e.saturating_sub(ge)
                    } else {
                        POA_NEG_INF
                    };
                    ev = open_e.max(ext_e);
                    if ev > hv {
                        hv = ev;
                    }
                }
                if let Some(e_slot) = scratch.cur_e.get_mut(idx_j) {
                    *e_slot = ev;
                }
                if let Some(h_slot) = scratch.cur_h.get_mut(idx_j) {
                    *h_slot = hv;
                }
                prev_h = hv;
                prev_e = ev;
            }

            if let Some(dst_h) = scratch.h.get_mut(r_off..r_off.saturating_add(width)) {
                dst_h.copy_from_slice(&scratch.cur_h);
            }
            if let Some(dst_e) = scratch.e.get_mut(r_off..r_off.saturating_add(width)) {
                dst_e.copy_from_slice(&scratch.cur_e);
            }
            if let Some(dst_f) = scratch.f.get_mut(r_off..r_off.saturating_add(width)) {
                dst_f.copy_from_slice(&scratch.cur_f);
            }
        }

        // Select optimal terminal DAG sink at j == read_len.
        let mut best_sink_row: Option<usize> = None;
        let mut best_key: (i32, u32, Reverse<usize>) = (POA_NEG_INF, 0, Reverse(usize::MAX));
        for (rank_idx, &u) in scratch.topo.iter().enumerate() {
            let Some(node) = self.nodes.get(u) else {
                continue;
            };
            if !node.out_edges.is_empty() {
                continue;
            }
            let row = u.saturating_add(1);
            let sc = scratch.h_at(row, read_len);
            if sc <= POA_NEG_INF / 2 {
                continue;
            }
            let cand_key = (sc, node.weight, Reverse(rank_idx));
            if best_sink_row.is_none() || cand_key > best_key {
                best_key = cand_key;
                best_sink_row = Some(row);
            }
        }
        match best_sink_row {
            Some(row) => BandedDpOutcome::SinkRow(row),
            None => BandedDpOutcome::SinkUnreachable,
        }
    }

    fn traceback_alignment(
        &self,
        best_sink_row: usize,
        read_len: usize,
        config: &PoaConfig,
        scratch: &mut PoaDpScratch,
    ) -> bool {
        scratch.aligned.clear();
        scratch.aligned.resize(read_len, None);

        let go_ge = config.gap_open.saturating_add(config.gap_extend);
        let ge = config.gap_extend;
        let match_sc = config.match_score;
        let mismatch_pen = config.mismatch_penalty;

        let mut curr_r = best_sink_row;
        let mut curr_j = read_len;
        let mut state = TraceState::Best;
        let max_steps = read_len
            .saturating_add(self.nodes.len())
            .saturating_mul(3)
            .saturating_add(4);
        let mut steps = 0usize;

        while curr_r > 0 || curr_j > 0 {
            steps += 1;
            if steps > max_steps {
                return false;
            }
            if curr_r == 0 {
                curr_j = curr_j.saturating_sub(1);
                continue;
            }
            let u = curr_r - 1;
            let Some(u_node) = self.nodes.get(u) else {
                return false;
            };

            scratch.preds_buf.clear();
            if u_node.in_edges.is_empty() {
                scratch.preds_buf.push(0);
            } else if u_node.in_edges.len() == 1 {
                if let Some(e0) = u_node.in_edges.first() {
                    scratch.preds_buf.push(e0.peer.saturating_add(1));
                }
            } else {
                let mut ordered: Vec<(u32, usize, usize)> = u_node
                    .in_edges
                    .iter()
                    .map(|e| {
                        let rk = scratch.topo_rank.get(e.peer).copied().unwrap_or(usize::MAX);
                        (e.weight, rk, e.peer.saturating_add(1))
                    })
                    .collect();
                ordered
                    .sort_unstable_by(|a, b| Reverse(a.0).cmp(&Reverse(b.0)).then(a.1.cmp(&b.1)));
                for (_, _, p_row) in ordered {
                    scratch.preds_buf.push(p_row);
                }
            }

            match state {
                TraceState::InsQuery => {
                    if curr_j == 0 {
                        return false;
                    }
                    let cur_e = scratch.e_at(curr_r, curr_j);
                    let prev_e = scratch.e_at(curr_r, curr_j - 1);
                    state = if prev_e > POA_NEG_INF / 2 && prev_e.saturating_sub(ge) == cur_e {
                        TraceState::InsQuery
                    } else {
                        TraceState::Best
                    };
                    curr_j -= 1;
                }
                TraceState::DelGraph => {
                    let cur_f = scratch.f_at(curr_r, curr_j);
                    let mut next_step: Option<(usize, TraceState)> = None;
                    for &p_row in &scratch.preds_buf {
                        let pf = scratch.f_at(p_row, curr_j);
                        if pf > POA_NEG_INF / 2 && pf.saturating_sub(ge) == cur_f {
                            next_step = Some((p_row, TraceState::DelGraph));
                            break;
                        }
                        let ph = scratch.h_at(p_row, curr_j);
                        if ph > POA_NEG_INF / 2 && ph.saturating_sub(go_ge) == cur_f {
                            next_step = Some((p_row, TraceState::Best));
                            break;
                        }
                    }
                    let Some((nr, ns)) = next_step else {
                        return false;
                    };
                    curr_r = nr;
                    state = ns;
                }
                TraceState::Best => {
                    let cur_h = scratch.h_at(curr_r, curr_j);
                    let mut matched_pred: Option<usize> = None;
                    if curr_j >= 1 {
                        let qc = scratch.q_codes.get(curr_j - 1).copied().unwrap_or(4);
                        let sub = if u_node.base_code < 4 && u_node.base_code == qc {
                            match_sc
                        } else {
                            -mismatch_pen
                        };
                        for &p_row in &scratch.preds_buf {
                            let ph = scratch.h_at(p_row, curr_j - 1);
                            if ph > POA_NEG_INF / 2 && ph.saturating_add(sub) == cur_h {
                                matched_pred = Some(p_row);
                                break;
                            }
                        }
                    }
                    if let Some(p_row) = matched_pred {
                        if let Some(slot) = scratch.aligned.get_mut(curr_j - 1) {
                            *slot = Some(u);
                        }
                        curr_r = p_row;
                        curr_j -= 1;
                        state = TraceState::Best;
                    } else if scratch.f_at(curr_r, curr_j) == cur_h {
                        state = TraceState::DelGraph;
                    } else if curr_j >= 1 && scratch.e_at(curr_r, curr_j) == cur_h {
                        state = TraceState::InsQuery;
                    } else {
                        return false;
                    }
                }
            }
        }
        true
    }

    /// Aligns `read` to `self` and atomically integrates it within `max_dag_nodes` and `max_dp_cells`.
    fn align_and_integrate_read(
        &mut self,
        read: &PoaRead<'_>,
        config: &PoaConfig,
        scratch: &mut PoaDpScratch,
    ) -> PoaIntegrateOutcome {
        let Some(graph_span) = self.compute_kahn_topo_and_coords(scratch) else {
            return PoaIntegrateOutcome::BandUnreachable;
        };
        let read_len = read.seq.len();
        if read_len == 0 {
            return PoaIntegrateOutcome::BandUnreachable;
        }

        scratch.q_codes.clear();
        scratch
            .q_codes
            .extend(read.seq.iter().map(|&b| encode_poa_base(b).1));

        let len_diff = read_len.abs_diff(graph_span);
        let needed_for_diff = len_diff.saturating_add(MIN_POA_BAND_WIDTH);
        let max_allowed_band = MAX_POA_BAND_WIDTH.max(needed_for_diff);
        let rows = self.nodes.len().saturating_add(1).max(1);
        let max_band_by_cells =
            if rows.saturating_mul(read_len.saturating_add(1)) <= config.max_dp_cells {
                max_allowed_band
            } else {
                (config.max_dp_cells / rows).saturating_sub(1) / 2
            };
        let desired_band = config
            .band_width
            .max(needed_for_diff)
            .max(read_len / 16)
            .clamp(MIN_POA_BAND_WIDTH, max_allowed_band);
        let eff_band = if max_band_by_cells >= MIN_POA_BAND_WIDTH {
            desired_band.min(max_band_by_cells)
        } else {
            MIN_POA_BAND_WIDTH
        };

        let mut dp_out = self.run_banded_dp_pass(read_len, graph_span, eff_band, config, scratch);
        if matches!(dp_out, BandedDpOutcome::ExceededMaxDpCells) && eff_band > MIN_POA_BAND_WIDTH {
            dp_out = self.run_banded_dp_pass(
                read_len,
                graph_span,
                MIN_POA_BAND_WIDTH.max(max_band_by_cells),
                config,
                scratch,
            );
        }
        if matches!(dp_out, BandedDpOutcome::SinkUnreachable) && eff_band < max_allowed_band {
            dp_out =
                self.run_banded_dp_pass(read_len, graph_span, max_allowed_band, config, scratch);
        }
        let best_sink_row = match dp_out {
            BandedDpOutcome::SinkRow(row) => row,
            BandedDpOutcome::ExceededMaxDpCells => return PoaIntegrateOutcome::CappedByNodes,
            BandedDpOutcome::SinkUnreachable => return PoaIntegrateOutcome::BandUnreachable,
        };
        if !self.traceback_alignment(best_sink_row, read_len, config, scratch) {
            return PoaIntegrateOutcome::BandUnreachable;
        }

        // Precompute suffix minimum ring topological rank for cycle-free mismatch-ring reuse.
        scratch.next_min_rank.clear();
        scratch.next_min_rank.resize(read_len, None);
        let mut running_min: Option<usize> = None;
        for idx in (0..read_len).rev() {
            if let Some(slot) = scratch.next_min_rank.get_mut(idx) {
                *slot = running_min;
            }
            if let Some(Some(v)) = scratch.aligned.get(idx).copied() {
                let mr = self.min_ring_topo_rank(v, &scratch.topo_rank);
                running_min = Some(running_min.map_or(mr, |cur| cur.min(mr)));
            }
        }

        // Dry-run plan so `max_dag_nodes` is checked atomically before any graph mutation.
        let mut plans: Vec<NodePlan> = Vec::with_capacity(read_len);
        let mut new_nodes_needed = 0usize;
        let mut prev_rank: Option<usize> = None;

        for (idx, &raw_b) in read.seq.iter().enumerate() {
            let (norm_b, _) = encode_poa_base(raw_b);
            let aligned_v = scratch.aligned.get(idx).copied().flatten();
            let next_mr = scratch.next_min_rank.get(idx).copied().flatten();
            if let Some(v) = aligned_v {
                let same_base = self.nodes.get(v).is_some_and(|n| n.base == norm_b);
                if same_base {
                    prev_rank = scratch.topo_rank.get(v).copied();
                    plans.push(NodePlan::Existing(v));
                } else if let Some((partner, prk)) =
                    self.find_ring_partner_safe(v, norm_b, prev_rank, next_mr, &scratch.topo_rank)
                {
                    prev_rank = Some(prk);
                    plans.push(NodePlan::Existing(partner));
                } else {
                    new_nodes_needed += 1;
                    plans.push(NodePlan::New {
                        raw_base: norm_b,
                        ring_anchor: Some(v),
                    });
                }
            } else {
                new_nodes_needed += 1;
                plans.push(NodePlan::New {
                    raw_base: norm_b,
                    ring_anchor: None,
                });
            }
        }

        if self.nodes.len().saturating_add(new_nodes_needed) > config.max_dag_nodes {
            return PoaIntegrateOutcome::CappedByNodes;
        }

        let mut prev_node_and_w: Option<(usize, u32)> = None;
        for (idx, plan) in plans.into_iter().enumerate() {
            let bw = poa_base_weight(read.qual, idx, config.high_qual_threshold);
            let u = match plan {
                NodePlan::Existing(existing_u) => {
                    if let Some(node) = self.nodes.get_mut(existing_u) {
                        node.weight = node.weight.saturating_add(bw);
                        node.read_count = node.read_count.saturating_add(1);
                    }
                    existing_u
                }
                NodePlan::New {
                    raw_base,
                    ring_anchor,
                } => {
                    let created = self.push_node(raw_base, bw);
                    if let Some(anchor) = ring_anchor {
                        self.splice_ring(anchor, created);
                    }
                    created
                }
            };

            if idx == 0 {
                if let Some(node) = self.nodes.get_mut(u) {
                    node.start_weight = node.start_weight.saturating_add(bw);
                }
            }
            if idx + 1 == read_len {
                if let Some(node) = self.nodes.get_mut(u) {
                    node.end_weight = node.end_weight.saturating_add(bw);
                }
            }
            if let Some((prev_u, prev_w)) = prev_node_and_w {
                self.add_edge(prev_u, u, prev_w.min(bw));
            }
            prev_node_and_w = Some((u, bw));
        }

        PoaIntegrateOutcome::Integrated
    }

    /// Extracts the cut-flow column-majority heaviest-bundle consensus path (`SPOA` / Lee 2003).
    fn extract_heaviest_bundle_consensus(
        &self,
        reads_integrated: usize,
        reads_capped_by_nodes: usize,
        reads_band_skipped: usize,
        scratch: &mut PoaDpScratch,
    ) -> Option<PoaConsensus> {
        self.compute_kahn_topo_and_coords(scratch)?;
        let v_count = self.nodes.len();

        // Augmented topological ranks: S_START = 0, topo[r] = r + 1 (1..=V), S_END = V + 1.
        let diff_len = v_count.saturating_add(3);
        let mut bypass_diff: Vec<i64> = vec![0; diff_len];
        let mut record_bypass = |rx: usize, ry: usize, ew: u32| {
            let start = rx.saturating_add(1);
            if start < ry {
                let w64 = i64::from(ew);
                if let Some(s_slot) = bypass_diff.get_mut(start) {
                    *s_slot = s_slot.saturating_add(w64);
                }
                if let Some(e_slot) = bypass_diff.get_mut(ry) {
                    *e_slot = e_slot.saturating_sub(w64);
                }
            }
        };

        let sink_aug_rank = v_count.saturating_add(1);
        for (u, node) in self.nodes.iter().enumerate() {
            let ru = scratch
                .topo_rank
                .get(u)
                .copied()
                .unwrap_or(0)
                .saturating_add(1);
            if node.start_weight > 0 {
                record_bypass(0, ru, node.start_weight);
            }
            if node.end_weight > 0 {
                record_bypass(ru, sink_aug_rank, node.end_weight);
            }
            for edge in &node.out_edges {
                let rv = scratch
                    .topo_rank
                    .get(edge.peer)
                    .copied()
                    .unwrap_or(0)
                    .saturating_add(1);
                record_bypass(ru, rv, edge.weight);
            }
        }

        let mut bypass_at_aug_rank: Vec<i64> = vec![0; v_count.saturating_add(2)];
        let mut running = 0i64;
        for (r, slot) in bypass_at_aug_rank.iter_mut().enumerate() {
            running = running.saturating_add(bypass_diff.get(r).copied().unwrap_or(0));
            *slot = running;
        }

        let mut del_weight: Vec<i64> = vec![0; v_count];
        for (u, node) in self.nodes.iter().enumerate() {
            let mut sibling_w = 0i64;
            let mut cur = node.aligned_ring;
            let mut guard = 0usize;
            while cur != u && guard < MAX_POA_CLUSTER_READS {
                if let Some(sib) = self.nodes.get(cur) {
                    sibling_w = sibling_w.saturating_add(i64::from(sib.weight));
                    cur = sib.aligned_ring;
                } else {
                    break;
                }
                guard += 1;
            }
            let ru = scratch
                .topo_rank
                .get(u)
                .copied()
                .unwrap_or(0)
                .saturating_add(1);
            let bw = bypass_at_aug_rank.get(ru).copied().unwrap_or(0);
            if let Some(dw_slot) = del_weight.get_mut(u) {
                *dw_slot = bw.saturating_sub(sibling_w).max(0);
            }
        }

        const NEG64: i64 = i64::MIN / 4;
        let mut dp: Vec<i64> = vec![NEG64; v_count];
        let mut best_pred: Vec<Option<usize>> = vec![None; v_count];

        for &u in &scratch.topo {
            let Some(node) = self.nodes.get(u) else {
                continue;
            };
            let dw = del_weight.get(u).copied().unwrap_or(0);
            let gain = i64::from(node.weight)
                .saturating_sub(dw)
                .saturating_mul(CONSENSUS_NODE_GAIN_SCALE);

            let mut best_val = NEG64;
            let mut best_edge_w = 0u32;
            let mut bp: Option<usize> = None;

            if node.start_weight > 0 {
                best_val = gain.saturating_add(i64::from(node.start_weight));
                best_edge_w = node.start_weight;
                bp = None;
            }

            for edge in &node.in_edges {
                let p = edge.peer;
                let dp_p = dp.get(p).copied().unwrap_or(NEG64);
                if dp_p <= NEG64 / 2 {
                    continue;
                }
                let cand = dp_p
                    .saturating_add(gain)
                    .saturating_add(i64::from(edge.weight));
                let better = match cand.cmp(&best_val) {
                    Ordering::Greater => true,
                    Ordering::Equal => {
                        edge.weight > best_edge_w
                            || (edge.weight == best_edge_w && bp.is_some_and(|cur_p| p < cur_p))
                    }
                    Ordering::Less => false,
                };
                if better {
                    best_val = cand;
                    best_edge_w = edge.weight;
                    bp = Some(p);
                }
            }

            if let Some(dp_slot) = dp.get_mut(u) {
                *dp_slot = best_val;
            }
            if let Some(bp_slot) = best_pred.get_mut(u) {
                *bp_slot = bp;
            }
        }

        let mut best_end: Option<usize> = None;
        let mut best_end_key: (i64, u32, Reverse<usize>) = (NEG64, 0, Reverse(usize::MAX));
        for &u in &scratch.topo {
            let Some(node) = self.nodes.get(u) else {
                continue;
            };
            if node.end_weight == 0 {
                continue;
            }
            let dp_u = dp.get(u).copied().unwrap_or(NEG64);
            if dp_u <= NEG64 / 2 {
                continue;
            }
            let ck = (
                dp_u.saturating_add(i64::from(node.end_weight)),
                node.end_weight,
                Reverse(u),
            );
            if best_end.is_none() || ck > best_end_key {
                best_end_key = ck;
                best_end = Some(u);
            }
        }

        let mut path_nodes: Vec<usize> = Vec::new();
        let mut cur_opt = best_end;
        let mut guard = 0usize;
        while let Some(u) = cur_opt {
            guard += 1;
            if guard > v_count {
                return None;
            }
            path_nodes.push(u);
            cur_opt = best_pred.get(u).copied().flatten();
        }
        path_nodes.reverse();
        if path_nodes.is_empty() {
            return None;
        }

        let mut seq = Vec::with_capacity(path_nodes.len());
        let mut base_weights = Vec::with_capacity(path_nodes.len());
        let mut base_read_counts = Vec::with_capacity(path_nodes.len());
        let mut total_weight = 0u64;

        for u in path_nodes {
            if let Some(node) = self.nodes.get(u) {
                if node.base_code < 4 {
                    seq.push(node.base);
                    base_weights.push(node.weight);
                    base_read_counts.push(node.read_count);
                    total_weight = total_weight.saturating_add(u64::from(node.weight));
                }
            }
        }

        if seq.is_empty() {
            return None;
        }

        Some(PoaConsensus {
            seq,
            base_weights,
            base_read_counts,
            reads_integrated,
            reads_capped_by_nodes,
            reads_band_skipped,
            dag_nodes: v_count,
            dag_edges: self.edge_count(),
            total_weight,
        })
    }
}

/// Runs cleanroom banded Gotoh affine Partial-Order Alignment (`POA`) over `reads`.
///
/// Candidate reads are canonically ordered by `(abs_diff(len, median), Reverse(mean_q), qname_hash)`
/// before selecting up to `config.max_reads` (`<= 24`), guaranteeing 100% arrival-order-independent
/// consensus generation. Any read whose integration would push the DAG past `config.max_dag_nodes`
/// (`<= 12,000`) or `config.max_dp_cells` is skipped gracefully without aborting consensus extraction.
///
/// # Errors
/// Returns [`VardictError::Parse`] if `config.validate()` fails or if any input read exceeds
/// `config.max_window_bp` (preventing silent prefix truncation of `> 3,596 bp` insertions; route
/// oversized insertions to [`run_split_junction_poa`]).
pub fn run_poa_consensus(
    reads: &[PoaRead<'_>],
    config: &PoaConfig,
) -> Result<Option<PoaConsensus>, VardictError> {
    let mut scratch = PoaDpScratch::new();
    run_poa_consensus_with_scratch(reads, config, &mut scratch)
}

/// Runs [`run_poa_consensus`] reusing an existing [`PoaDpScratch`] workspace across calls.
///
/// # Errors
/// Propagates [`VardictError::Parse`] if `config.validate()` fails or any read exceeds `config.max_window_bp`.
pub fn run_poa_consensus_with_scratch(
    reads: &[PoaRead<'_>],
    config: &PoaConfig,
    scratch: &mut PoaDpScratch,
) -> Result<Option<PoaConsensus>, VardictError> {
    config.validate()?;
    for (idx, r) in reads.iter().enumerate() {
        if r.seq.len() > config.max_window_bp {
            return Err(VardictError::Parse(format!(
                "run_poa_consensus: read[{idx}] length {} exceeds PoaConfig::max_window_bp {} (use run_split_junction_poa; never prefix-truncate)",
                r.seq.len(),
                config.max_window_bp
            )));
        }
    }

    let ordered = order_poa_reads(reads, config.max_reads);
    if ordered.is_empty() {
        return Ok(None);
    }

    // Pick the highest-ranked read fitting within `config.max_dag_nodes` as the DAG backbone.
    let Some(backbone_pos) = ordered
        .iter()
        .position(|r| r.seq.len() <= config.max_dag_nodes)
    else {
        return Ok(None);
    };

    let Some(backbone) = ordered.get(backbone_pos) else {
        return Ok(None);
    };
    let init_cap = backbone
        .seq
        .len()
        .saturating_mul(2)
        .min(config.max_dag_nodes);
    let mut graph = PoaGraph::with_capacity(init_cap);
    graph.seed_backbone(backbone, config.high_qual_threshold);

    let mut reads_integrated = 1usize;
    let mut reads_capped_by_nodes = backbone_pos;
    let mut reads_band_skipped = 0usize;

    for (idx, read) in ordered.iter().enumerate() {
        if idx <= backbone_pos {
            continue;
        }
        match graph.align_and_integrate_read(read, config, scratch) {
            PoaIntegrateOutcome::Integrated => {
                reads_integrated += 1;
            }
            PoaIntegrateOutcome::CappedByNodes => {
                reads_capped_by_nodes += 1;
            }
            PoaIntegrateOutcome::BandUnreachable => {
                reads_band_skipped += 1;
            }
        }
    }

    Ok(graph.extract_heaviest_bundle_consensus(
        reads_integrated,
        reads_capped_by_nodes,
        reads_band_skipped,
        scratch,
    ))
}

/// Runs paired left-junction and right-junction POA consensus for insertions above `3,596 bp`.
///
/// Preserves both `250 bp` reference flanks without prefix truncation.
///
/// # Errors
/// Propagates [`VardictError::Parse`] if `config.validate()` fails or any junction slice exceeds
/// `config.max_window_bp`.
pub fn run_split_junction_poa(
    reads: &[SplitJunctionRead<'_>],
    config: &PoaConfig,
) -> Result<Option<SplitJunctionConsensus>, VardictError> {
    let mut scratch = PoaDpScratch::new();
    run_split_junction_poa_with_scratch(reads, config, &mut scratch)
}

/// Runs [`run_split_junction_poa`] reusing a single [`PoaDpScratch`] across both breakpoint halves.
///
/// # Errors
/// Propagates [`VardictError::Parse`] if `config.validate()` fails or any junction slice exceeds
/// `config.max_window_bp`.
pub fn run_split_junction_poa_with_scratch(
    reads: &[SplitJunctionRead<'_>],
    config: &PoaConfig,
    scratch: &mut PoaDpScratch,
) -> Result<Option<SplitJunctionConsensus>, VardictError> {
    config.validate()?;
    for (idx, r) in reads.iter().enumerate() {
        if r.left.seq.len() > config.max_window_bp || r.right.seq.len() > config.max_window_bp {
            return Err(VardictError::Parse(format!(
                "run_split_junction_poa: read[{idx}] junction length ({}, {}) exceeds PoaConfig::max_window_bp {}",
                r.left.seq.len(),
                r.right.seq.len(),
                config.max_window_bp
            )));
        }
    }

    let valid: Vec<SplitJunctionRead<'_>> = reads
        .iter()
        .copied()
        .filter(|r| {
            !r.left.seq.is_empty()
                && !r.right.seq.is_empty()
                && has_acgt_base(r.left.seq)
                && has_acgt_base(r.right.seq)
        })
        .collect();
    if valid.is_empty() {
        return Ok(None);
    }

    let mut ins_lens: Vec<u32> = valid.iter().map(|r| r.ins_len).collect();
    ins_lens.sort_unstable();
    let median_ins = median_u32_sorted(&ins_lens);

    let mut annotated: Vec<(u32, ExactMeanQual, u64, SplitJunctionRead<'_>)> = valid
        .into_iter()
        .map(|r| {
            let diff = r.ins_len.abs_diff(median_ins);
            let mq_l = ExactMeanQual::from_read(r.left.seq.len(), r.left.qual);
            let mq_r = ExactMeanQual::from_read(r.right.seq.len(), r.right.qual);
            let qh = r.left.qname_hash ^ r.right.qname_hash.rotate_left(13);
            (diff, mq_l.combine(mq_r), qh, r)
        })
        .collect();

    annotated.sort_by(|a, b| {
        a.0.cmp(&b.0)
            .then_with(|| Reverse(a.1).cmp(&Reverse(b.1)))
            .then_with(|| a.2.cmp(&b.2))
            .then_with(|| cmp_uppercase_seq_and_qual(&a.3.left, &b.3.left))
            .then_with(|| cmp_uppercase_seq_and_qual(&a.3.right, &b.3.right))
    });

    let selected: Vec<SplitJunctionRead<'_>> = annotated
        .into_iter()
        .take(config.max_reads)
        .map(|(_, _, _, r)| r)
        .collect();

    let mut sel_ins_lens: Vec<u32> = selected.iter().map(|r| r.ins_len).collect();
    sel_ins_lens.sort_unstable();
    let consensus_ins_len = median_u32_sorted(&sel_ins_lens);
    let min_ins_len = sel_ins_lens.first().copied().unwrap_or(consensus_ins_len);
    let max_ins_len = sel_ins_lens.last().copied().unwrap_or(consensus_ins_len);

    let left_reads: Vec<PoaRead<'_>> = selected.iter().map(|r| r.left).collect();
    let right_reads: Vec<PoaRead<'_>> = selected.iter().map(|r| r.right).collect();

    let Some(left) = run_poa_consensus_with_scratch(&left_reads, config, scratch)? else {
        return Ok(None);
    };
    let Some(right) = run_poa_consensus_with_scratch(&right_reads, config, scratch)? else {
        return Ok(None);
    };

    Ok(Some(SplitJunctionConsensus {
        left,
        right,
        consensus_ins_len,
        min_ins_len,
        max_ins_len,
    }))
}

// ---------------------------------------------------------------------------
// Long-Read CIGAR Coalescing, SV Clustering, and Bounded Tile Collector
// ---------------------------------------------------------------------------

/// Structural indel kind extracted from long-read CIGAR alignments.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum LongReadSvKind {
    /// Net sequence insertion (`>= 30 bp`).
    Insertion,
    /// Net reference deletion (`>= 30 bp`).
    Deletion,
}

/// Bounded sequence and raw numeric Phred payload stored per [`LongReadSvObs`].
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum LongReadPoaPayload {
    /// Single contiguous window (`<= 500 bp` for [`LongReadSvKind::Deletion`],
    /// `<= 4,096 bp` for [`LongReadSvKind::Insertion`] with `sv_len <= 3,596`).
    Explicit {
        /// Uppercase ASCII DNA window (`A/C/G/T/N`).
        seq: Box<[u8]>,
        /// Raw numeric Phred scores (`0..=93`), or empty `&[]` when `QUAL = *`.
        qual_raw: Box<[u8]>,
    },
    /// Dual-junction window (`left <= 500 bp`, `right <= 500 bp`) for large insertions
    /// (`sv_len > MAX_EXPLICIT_POA_INS_BP = 3,596`), never prefix-truncated.
    SplitJunction {
        /// Left breakpoint window (`<= 250 bp` upstream ref flank + `<= 250 bp` 5' insertion prefix).
        left_seq: Box<[u8]>,
        /// Raw numeric Phred scores for `left_seq` (or empty when `QUAL = *`).
        left_qual_raw: Box<[u8]>,
        /// Right breakpoint window (`<= 250 bp` 3' insertion suffix + `<= 250 bp` downstream ref flank).
        right_seq: Box<[u8]>,
        /// Raw numeric Phred scores for `right_seq` (or empty when `QUAL = *`).
        right_qual_raw: Box<[u8]>,
        /// Full un-truncated insertion length in base pairs.
        ins_len: u32,
    },
}

impl LongReadPoaPayload {
    /// Heap byte footprint of this payload inside [`LongReadCluster`]'s `BTreeMap` reservoir.
    #[inline]
    #[must_use]
    pub fn byte_footprint(&self) -> usize {
        let data_bytes = match self {
            Self::Explicit { seq, qual_raw } => seq.len().saturating_add(qual_raw.len()),
            Self::SplitJunction {
                left_seq,
                left_qual_raw,
                right_seq,
                right_qual_raw,
                ..
            } => left_seq
                .len()
                .saturating_add(left_qual_raw.len())
                .saturating_add(right_seq.len())
                .saturating_add(right_qual_raw.len()),
        };
        POA_RESERVOIR_ENTRY_OVERHEAD_BYTES.saturating_add(data_bytes)
    }

    /// Returns `true` when stored in dual-junction [`Self::SplitJunction`] representation.
    #[inline]
    #[must_use]
    pub const fn is_split_junction(&self) -> bool {
        matches!(self, Self::SplitJunction { .. })
    }
}

/// Single `>= 30 bp` structural insertion or deletion observation extracted from a long read.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct LongReadSvObs {
    /// Insertion or Deletion.
    pub kind: LongReadSvKind,
    /// 1-based VCF-style upstream reference anchor coordinate of the SV.
    pub pos: Pos1,
    /// 1-based inclusive reference end coordinate (`== pos` for pure `I`, `pos + del_len` for pure `D`).
    pub end_pos: Pos1,
    /// Coalesced net SV length in base pairs (`>= 30`).
    pub sv_len: u32,
    /// Sample provenance (`Tumor` or `Normal`).
    pub color: SampleColor,
    /// Deterministic 64-bit `QNAME` hash.
    pub qname_hash: u64,
    /// `true` when aligned on the reverse (`-`) reference strand (`FLAG & 0x10 != 0`).
    pub is_rev: bool,
    /// Read mapping quality (`0..=255`).
    pub mapq: u8,
    /// Mean Phred base quality across the extracted SV window (`scaled * 1,000` integer).
    pub mean_qual_x1000: u32,
    /// Distance in bp from the SV query span to the nearest end of the full read (`PMEAN`).
    pub min_dist_from_read_end: u32,
    /// Number of upstream query flank bases captured before the SV (`<= 250`).
    pub left_flank_bp: u16,
    /// Number of downstream query flank bases captured after the SV (`<= 250`).
    pub right_flank_bp: u16,
    /// Optional `HP:i` haplotype tag (`1` or `2`; `0` when absent).
    pub hp: u8,
    /// Optional `PS:i` phase-set identifier (`0` when absent).
    pub ps: u32,
    /// Optional sequencing platform tag (`Some` strictly when `config.hybrid_active()`).
    pub platform: Option<crate::hybrid::PlatformTag>,
    /// 1-based genomic coordinate of the first base of the extracted POA window.
    pub ref_window_start: Pos1,
    /// 1-based genomic coordinate of the last base of the extracted POA window.
    pub ref_window_end: Pos1,
    /// Bounded POA sequence + quality payload (`<= 500 bp` DEL, `<= 4,096 bp` INS, or split-junction).
    pub payload: LongReadPoaPayload,
}

/// Lightweight 1-D genomic alignment span of a primary mapped long read.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct LongReadSpan {
    /// 1-based inclusive alignment start on the tile's contig.
    pub start: Pos1,
    /// 1-based inclusive alignment end on the tile's contig.
    pub end: Pos1,
    /// Sample provenance (`Tumor` or `Normal`).
    pub color: SampleColor,
    /// `true` when aligned on the reverse (`-`) reference strand (`FLAG & 0x10 != 0`).
    pub is_rev: bool,
    /// Mapping quality (`0..=255`).
    pub mapq: u8,
}

/// Per-sample 1-D long-read span depth summary at a candidate SV locus.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct SampleSpanCounts {
    /// Primary reads overlapping `[locus_start, locus_end]`.
    pub overlapping: u32,
    /// Overlapping forward-strand (`+`) primary reads.
    pub overlapping_fwd: u32,
    /// Overlapping reverse-strand (`-`) primary reads.
    pub overlapping_rev: u32,
    /// Primary reads spanning `[locus_start - min_flank_bp, locus_end + min_flank_bp]`.
    pub spanning: u32,
    /// Spanning forward-strand (`+`) primary reads.
    pub spanning_fwd: u32,
    /// Spanning reverse-strand (`-`) primary reads.
    pub spanning_rev: u32,
    /// Sum of `MAPQ` values across overlapping primary reads.
    pub overlapping_mapq_sum: u64,
}

impl SampleSpanCounts {
    /// Mean `MAPQ` across overlapping primary reads (`0.0` when `overlapping == 0`).
    #[inline]
    #[must_use]
    pub fn mean_overlapping_mapq(&self) -> f64 {
        if self.overlapping == 0 {
            0.0
        } else {
            (self.overlapping_mapq_sum as f64) / f64::from(self.overlapping)
        }
    }
}

/// Combined Tumor and Normal 1-D read-span depth summary produced by [`summarize_locus_spans`].
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct LocusSpanSummary {
    /// Tumor (or single-sample primary) span depth statistics.
    pub tumor: SampleSpanCounts,
    /// Matched-normal span depth statistics.
    pub normal: SampleSpanCounts,
}

/// Summarizes overlapping and flank-spanning Tumor/Normal primary read depth across
/// 1-based inclusive `[locus_start, locus_end]`.
#[must_use]
pub fn summarize_locus_spans(
    spans: &[LongReadSpan],
    locus_start: Pos1,
    locus_end: Pos1,
    min_flank_bp: u32,
) -> LocusSpanSummary {
    summarize_locus_spans_with_totals(spans.iter(), locus_start, locus_end, min_flank_bp).0
}

fn summarize_locus_spans_with_totals<'a>(
    spans: impl IntoIterator<Item = &'a LongReadSpan>,
    locus_start: Pos1,
    locus_end: Pos1,
    min_flank_bp: u32,
) -> (LocusSpanSummary, u64, u64) {
    let eff_start = locus_start.min(locus_end);
    let eff_end = locus_start.max(locus_end);
    let req_left = eff_start.0.saturating_sub(min_flank_bp).max(1);
    let req_right = eff_end.0.saturating_add(min_flank_bp);

    let mut out = LocusSpanSummary::default();
    let mut retained_t = 0u64;
    let mut retained_n = 0u64;
    for sp in spans {
        match sp.color {
            SampleColor::Tumor => retained_t = retained_t.saturating_add(1),
            SampleColor::Normal => retained_n = retained_n.saturating_add(1),
        }
        if sp.end < eff_start || sp.start > eff_end {
            continue;
        }
        let dst = match sp.color {
            SampleColor::Tumor => &mut out.tumor,
            SampleColor::Normal => &mut out.normal,
        };
        dst.overlapping = dst.overlapping.saturating_add(1);
        dst.overlapping_mapq_sum = dst.overlapping_mapq_sum.saturating_add(u64::from(sp.mapq));
        if sp.is_rev {
            dst.overlapping_rev = dst.overlapping_rev.saturating_add(1);
        } else {
            dst.overlapping_fwd = dst.overlapping_fwd.saturating_add(1);
        }
        if sp.start.0 <= req_left && sp.end.0 >= req_right {
            dst.spanning = dst.spanning.saturating_add(1);
            if sp.is_rev {
                dst.spanning_rev = dst.spanning_rev.saturating_add(1);
            } else {
                dst.spanning_fwd = dst.spanning_fwd.saturating_add(1);
            }
        }
    }
    (out, retained_t, retained_n)
}

/// Zero-copy borrowed long-read view accepted by [`LongReadSvCollector::observe_long_read`]
/// and [`extract_long_read_sv_obs`].
#[derive(Clone, Copy, Debug)]
pub struct BorrowedLongRead<'a> {
    /// Raw `QNAME` bytes.
    pub qname: &'a [u8],
    /// 16-bit SAM bitwise `FLAG`.
    pub flags: u16,
    /// 1-based alignment start coordinate on the reference contig.
    pub pos: Pos1,
    /// Mapping quality (`0..=255`).
    pub mapq: u8,
    /// Parsed CIGAR `(op_len, CigarKind)` operations.
    pub cigar: &'a [(u32, CigarKind)],
    /// Read sequence bytes in `+` reference strand orientation.
    pub seq: &'a [u8],
    /// Zero-allocation quality slice (`Raw` or `Phred33`; `&[]` for missing `QUAL = *`).
    pub qual: QualSlice<'a>,
    /// Sample origin (`Tumor` or `Normal`).
    pub color: SampleColor,
}

#[derive(Clone, Copy, Debug)]
struct RawIndelComponent {
    kind: LongReadSvKind,
    ref_start: u32,
    ref_end_excl: u32,
    q_start: usize,
    q_end: usize,
    ins_bp: u32,
    del_bp: u32,
}

impl RawIndelComponent {
    #[inline]
    fn net_len(&self) -> u32 {
        match self.kind {
            LongReadSvKind::Insertion => self.ins_bp.saturating_sub(self.del_bp),
            LongReadSvKind::Deletion => self.del_bp.saturating_sub(self.ins_bp),
        }
    }

    #[inline]
    fn intervening_span(&self) -> u32 {
        match self.kind {
            LongReadSvKind::Insertion => self.ref_end_excl.saturating_sub(self.ref_start),
            LongReadSvKind::Deletion => {
                u32::try_from(self.q_end.saturating_sub(self.q_start)).unwrap_or(u32::MAX)
            }
        }
    }
}

#[derive(Clone, Copy, Debug)]
struct AlignedReadBounds {
    aln_end: Pos1,
    aligned_q_start: usize,
    aligned_q_end: usize,
}

fn validate_long_read_cigar(
    pos: Pos1,
    cigar: &[(u32, CigarKind)],
    seq_len: usize,
) -> Option<AlignedReadBounds> {
    if pos.0 == 0 || u64::from(pos.0) > i32::MAX as u64 || cigar.is_empty() || seq_len == 0 {
        return None;
    }
    let mut ref_span = 0u64;
    let mut q_total = 0usize;
    let mut lead_soft = 0usize;
    let mut trail_soft = 0usize;
    let mut saw_aligned = false;

    for &(op_len, kind) in cigar {
        if op_len == 0 {
            return None;
        }
        let len_usize = usize::try_from(op_len).ok()?;
        match kind {
            CigarKind::Match | CigarKind::SequenceMatch | CigarKind::SequenceMismatch => {
                saw_aligned = true;
                trail_soft = 0;
                ref_span = ref_span.checked_add(u64::from(op_len))?;
                q_total = q_total.checked_add(len_usize)?;
            }
            CigarKind::Insertion => {
                saw_aligned = true;
                trail_soft = 0;
                q_total = q_total.checked_add(len_usize)?;
            }
            CigarKind::Deletion | CigarKind::Skip => {
                saw_aligned = true;
                ref_span = ref_span.checked_add(u64::from(op_len))?;
            }
            CigarKind::SoftClip => {
                if !saw_aligned {
                    lead_soft = lead_soft.checked_add(len_usize)?;
                } else {
                    trail_soft = trail_soft.checked_add(len_usize)?;
                }
                q_total = q_total.checked_add(len_usize)?;
            }
            CigarKind::HardClip | CigarKind::Pad => {}
        }
    }

    if q_total != seq_len || ref_span == 0 {
        return None;
    }
    let aligned_q_end = seq_len.checked_sub(trail_soft)?;
    if lead_soft >= aligned_q_end {
        return None;
    }
    let end_u64 = u64::from(pos.0).checked_add(ref_span - 1)?;
    if end_u64 > i32::MAX as u64 {
        return None;
    }
    let aln_end = Pos1(u32::try_from(end_u64).ok()?);
    Some(AlignedReadBounds {
        aln_end,
        aligned_q_start: lead_soft,
        aligned_q_end,
    })
}

/// Maps aligned query slice boundaries `[win_lo, win_hi)` to 1-based inclusive genomic
/// `[ref_window_start, ref_window_end]` in a single linear scan over `cigar`.
fn map_query_window_to_ref_bounds(
    aln_start: Pos1,
    aln_end: Pos1,
    cigar: &[(u32, CigarKind)],
    win_lo: usize,
    win_hi: usize,
) -> (Pos1, Pos1) {
    if win_lo >= win_hi {
        return (aln_start, aln_start);
    }
    let last_q = win_hi - 1;
    let mut ref_cur = aln_start.0;
    let mut q_cur = 0usize;
    let mut start_ref: Option<u32> = None;
    let mut end_ref: Option<u32> = None;

    for &(op_len, kind) in cigar {
        let len_usize = op_len as usize;
        match kind {
            CigarKind::Match | CigarKind::SequenceMatch | CigarKind::SequenceMismatch => {
                let q_next = q_cur.saturating_add(len_usize);
                if start_ref.is_none() && win_lo < q_next {
                    let delta = u32::try_from(win_lo.saturating_sub(q_cur)).unwrap_or(0);
                    start_ref = Some(ref_cur.saturating_add(delta));
                }
                if end_ref.is_none() && last_q < q_next {
                    let delta = u32::try_from(last_q.saturating_sub(q_cur)).unwrap_or(0);
                    end_ref = Some(ref_cur.saturating_add(delta));
                    break;
                }
                q_cur = q_next;
                ref_cur = ref_cur.saturating_add(op_len);
            }
            CigarKind::Insertion | CigarKind::SoftClip => {
                let q_next = q_cur.saturating_add(len_usize);
                if start_ref.is_none() && win_lo < q_next {
                    start_ref = Some(ref_cur.saturating_sub(1).max(aln_start.0));
                }
                if end_ref.is_none() && last_q < q_next {
                    end_ref = Some(ref_cur.min(aln_end.0).max(aln_start.0));
                    break;
                }
                q_cur = q_next;
            }
            CigarKind::Deletion | CigarKind::Skip => {
                ref_cur = ref_cur.saturating_add(op_len);
            }
            CigarKind::HardClip | CigarKind::Pad => {}
        }
    }

    let s = start_ref
        .unwrap_or(aln_start.0)
        .clamp(aln_start.0, aln_end.0);
    let e = end_ref.unwrap_or(aln_end.0).clamp(s, aln_end.0);
    (Pos1(s), Pos1(e))
}

/// Extracts `>= min_sv_bp` CIGAR insertions and deletions from `read` in `O(|cigar|)`.
///
/// Coalesces fragmented same-kind indels across `<= max_coalesce_gap_bp` (`15 bp`) gaps and
/// slices bounded POA windows (`<= 500 bp` DEL, `<= 4,096 bp` INS `<= 3,596`, or split-junction
/// `(left <= 500, right <= 500, ins_len)` for INS `> 3,596`).
#[must_use]
pub fn extract_long_read_sv_obs(
    read: &BorrowedLongRead<'_>,
    min_sv_bp: u32,
    max_coalesce_gap_bp: u32,
    flank_bp: usize,
) -> Vec<LongReadSvObs> {
    extract_long_read_sv_obs_phased(read, min_sv_bp, max_coalesce_gap_bp, flank_bp, 0, 0, None)
}

fn extract_long_read_sv_obs_phased(
    read: &BorrowedLongRead<'_>,
    min_sv_bp: u32,
    max_coalesce_gap_bp: u32,
    flank_bp: usize,
    hp: u8,
    ps: u32,
    platform: Option<crate::hybrid::PlatformTag>,
) -> Vec<LongReadSvObs> {
    if read.seq.is_empty()
        || read.seq == b"*"
        || (!read.qual.is_empty() && read.qual.len() != read.seq.len())
    {
        return Vec::new();
    }
    let Some(bounds) = validate_long_read_cigar(read.pos, read.cigar, read.seq.len()) else {
        return Vec::new();
    };

    let eff_flank = flank_bp.clamp(1, DEFAULT_POA_FLANK_BP);
    let mut coalesced: Vec<RawIndelComponent> = Vec::new();
    let mut active: Option<RawIndelComponent> = None;
    let mut pending_ins_micro = 0u32;
    let mut pending_del_micro = 0u32;

    let mut ref_cur = read.pos.0;
    let mut q_cur = 0usize;

    let flush_active = |act: &mut Option<RawIndelComponent>, out: &mut Vec<RawIndelComponent>| {
        if let Some(comp) = act.take() {
            if comp.net_len() >= min_sv_bp && comp.net_len() > comp.intervening_span() {
                out.push(comp);
            }
        }
    };

    for &(op_len, kind) in read.cigar {
        let len_usize = op_len as usize;
        match kind {
            CigarKind::Match | CigarKind::SequenceMatch | CigarKind::SequenceMismatch => {
                q_cur = q_cur.saturating_add(len_usize);
                ref_cur = ref_cur.saturating_add(op_len);
                if let Some(cur) = active.as_ref() {
                    let raw_q_gap =
                        u32::try_from(q_cur.saturating_sub(cur.q_end)).unwrap_or(u32::MAX);
                    let eff_q_gap = if cur.kind == LongReadSvKind::Insertion {
                        raw_q_gap.saturating_sub(pending_ins_micro)
                    } else {
                        raw_q_gap
                    };
                    let raw_ref_gap = ref_cur.saturating_sub(cur.ref_end_excl);
                    let eff_ref_gap = if cur.kind == LongReadSvKind::Deletion {
                        raw_ref_gap.saturating_sub(pending_del_micro)
                    } else {
                        raw_ref_gap
                    };
                    let hold_gap = if cur.kind == LongReadSvKind::Deletion
                        && cur.net_len() >= LARGE_DEL_COALESCE_MIN_BP
                    {
                        max_coalesce_gap_bp.max(
                            (cur.net_len() / LARGE_DEL_COALESCE_GAP_DIV)
                                .min(MAX_LARGE_DEL_COALESCE_GAP_BP),
                        )
                    } else {
                        max_coalesce_gap_bp
                    };
                    if eff_ref_gap > hold_gap || eff_q_gap > hold_gap {
                        flush_active(&mut active, &mut coalesced);
                        pending_ins_micro = 0;
                        pending_del_micro = 0;
                    }
                }
            }
            CigarKind::Skip => {
                // RNA-seq `N` splice introns are never genomic deletions and break indel coalescing.
                flush_active(&mut active, &mut coalesced);
                pending_ins_micro = 0;
                pending_del_micro = 0;
                ref_cur = ref_cur.saturating_add(op_len);
            }
            CigarKind::Insertion => {
                let op_q_start = q_cur;
                let op_q_end = q_cur.saturating_add(len_usize);
                q_cur = op_q_end;

                if op_len < MIN_COALESCE_COMPONENT_BP {
                    if active.is_some() {
                        pending_ins_micro = pending_ins_micro.saturating_add(op_len);
                    }
                    continue;
                }

                let merged = if let Some(cur) = active.as_mut() {
                    let ref_gap = ref_cur.saturating_sub(cur.ref_end_excl);
                    let non_ins_q_gap = u32::try_from(
                        op_q_start
                            .saturating_sub(cur.q_end)
                            .saturating_sub(pending_ins_micro as usize),
                    )
                    .unwrap_or(u32::MAX);
                    if cur.kind == LongReadSvKind::Insertion
                        && ref_gap <= max_coalesce_gap_bp
                        && non_ins_q_gap <= max_coalesce_gap_bp
                    {
                        cur.ref_end_excl = ref_cur;
                        cur.q_end = op_q_end;
                        cur.ins_bp = cur
                            .ins_bp
                            .saturating_add(pending_ins_micro)
                            .saturating_add(op_len);
                        cur.del_bp = cur.del_bp.saturating_add(pending_del_micro);
                        pending_ins_micro = 0;
                        pending_del_micro = 0;
                        true
                    } else {
                        false
                    }
                } else {
                    false
                };

                if !merged {
                    flush_active(&mut active, &mut coalesced);
                    pending_ins_micro = 0;
                    pending_del_micro = 0;
                    active = Some(RawIndelComponent {
                        kind: LongReadSvKind::Insertion,
                        ref_start: ref_cur,
                        ref_end_excl: ref_cur,
                        q_start: op_q_start,
                        q_end: op_q_end,
                        ins_bp: op_len,
                        del_bp: 0,
                    });
                }
            }
            CigarKind::Deletion => {
                let op_ref_start = ref_cur;
                let op_ref_end = ref_cur.saturating_add(op_len);
                ref_cur = op_ref_end;

                if op_len < MIN_COALESCE_COMPONENT_BP {
                    if active.is_some() {
                        pending_del_micro = pending_del_micro.saturating_add(op_len);
                    }
                    continue;
                }

                let merged = if let Some(cur) = active.as_mut() {
                    let non_del_ref_gap = op_ref_start
                        .saturating_sub(cur.ref_end_excl)
                        .saturating_sub(pending_del_micro);
                    let q_gap = u32::try_from(q_cur.saturating_sub(cur.q_end)).unwrap_or(u32::MAX);
                    let new_q_span = q_cur.saturating_sub(cur.q_start);
                    let eff_gap = if cur.kind == LongReadSvKind::Deletion
                        && cur.net_len() >= LARGE_DEL_COALESCE_MIN_BP
                        && op_len >= LARGE_DEL_COALESCE_MIN_BP
                    {
                        max_coalesce_gap_bp.max(
                            (cur.net_len() / LARGE_DEL_COALESCE_GAP_DIV)
                                .min(MAX_LARGE_DEL_COALESCE_GAP_BP),
                        )
                    } else {
                        max_coalesce_gap_bp
                    };
                    if cur.kind == LongReadSvKind::Deletion
                        && non_del_ref_gap <= eff_gap
                        && q_gap <= eff_gap
                        && new_q_span <= MAX_COALESCED_DEL_INTERNAL_QSPAN_BP
                    {
                        cur.ref_end_excl = op_ref_end;
                        cur.q_end = q_cur;
                        cur.del_bp = cur
                            .del_bp
                            .saturating_add(pending_del_micro)
                            .saturating_add(op_len);
                        cur.ins_bp = cur.ins_bp.saturating_add(pending_ins_micro);
                        pending_ins_micro = 0;
                        pending_del_micro = 0;
                        true
                    } else {
                        false
                    }
                } else {
                    false
                };

                if !merged {
                    flush_active(&mut active, &mut coalesced);
                    pending_ins_micro = 0;
                    pending_del_micro = 0;
                    active = Some(RawIndelComponent {
                        kind: LongReadSvKind::Deletion,
                        ref_start: op_ref_start,
                        ref_end_excl: op_ref_end,
                        q_start: q_cur,
                        q_end: q_cur,
                        ins_bp: 0,
                        del_bp: op_len,
                    });
                }
            }
            CigarKind::SoftClip => {
                flush_active(&mut active, &mut coalesced);
                pending_ins_micro = 0;
                pending_del_micro = 0;
                q_cur = q_cur.saturating_add(len_usize);
            }
            CigarKind::HardClip | CigarKind::Pad => {}
        }
    }
    flush_active(&mut active, &mut coalesced);

    if coalesced.is_empty() {
        return Vec::new();
    }

    let qname_hash = hash_qname(read.qname);
    let is_rev = (read.flags & 0x0010) != 0;
    let seq_len = read.seq.len();
    let mut out = Vec::with_capacity(coalesced.len());

    for comp in coalesced {
        let sv_len = comp.net_len();
        let anchor_pos = Pos1(comp.ref_start.saturating_sub(1).max(1));
        let end_pos = Pos1(comp.ref_end_excl.saturating_sub(1).max(anchor_pos.0));
        let q_span = comp.q_end.saturating_sub(comp.q_start);

        let dist_left = comp.q_start;
        let dist_right = seq_len.saturating_sub(comp.q_end);
        let min_dist_from_read_end = u32::try_from(dist_left.min(dist_right)).unwrap_or(u32::MAX);

        match comp.kind {
            LongReadSvKind::Deletion => {
                // Enforce `<= 500 bp` DEL window centered symmetrically across `[q_start, q_end)`.
                let rem_budget = MAX_DEL_POA_WINDOW_BP.saturating_sub(q_span);
                let side_flank = eff_flank.min(rem_budget / 2);
                let win_lo = comp
                    .q_start
                    .saturating_sub(side_flank)
                    .max(bounds.aligned_q_start);
                let win_hi = comp
                    .q_end
                    .saturating_add(side_flank)
                    .min(bounds.aligned_q_end);
                let Some(raw_slice) = read.seq.get(win_lo..win_hi) else {
                    continue;
                };
                if raw_slice.is_empty() {
                    continue;
                }
                let seq_up: Box<[u8]> = raw_slice
                    .iter()
                    .map(u8::to_ascii_uppercase)
                    .collect::<Vec<u8>>()
                    .into_boxed_slice();
                let qual_raw = decode_qual_range_to_raw(read.qual, win_lo, win_hi);
                let mean_qual_x1000 = compute_mean_qual_x1000(read.qual, win_lo, win_hi);
                let (ref_window_start, ref_window_end) = map_query_window_to_ref_bounds(
                    read.pos,
                    bounds.aln_end,
                    read.cigar,
                    win_lo,
                    win_hi,
                );
                let left_flank_bp =
                    u16::try_from(comp.q_start.saturating_sub(win_lo)).unwrap_or(u16::MAX);
                let right_flank_bp =
                    u16::try_from(win_hi.saturating_sub(comp.q_end)).unwrap_or(u16::MAX);

                out.push(LongReadSvObs {
                    kind: LongReadSvKind::Deletion,
                    pos: anchor_pos,
                    end_pos,
                    sv_len,
                    color: read.color,
                    qname_hash,
                    is_rev,
                    mapq: read.mapq,
                    mean_qual_x1000,
                    min_dist_from_read_end,
                    left_flank_bp,
                    right_flank_bp,
                    hp,
                    ps,
                    platform,
                    ref_window_start,
                    ref_window_end,
                    payload: LongReadPoaPayload::Explicit {
                        seq: seq_up,
                        qual_raw,
                    },
                });
            }
            LongReadSvKind::Insertion => {
                // Explicit `<= 4,096 bp` window when `sv_len <= 3,596` and `q_span` leaves `>= 200 bp` flank/side.
                let min_explicit_flank = eff_flank.saturating_sub(50).max(1);
                let fits_explicit = (sv_len as usize) <= MAX_EXPLICIT_POA_INS_BP
                    && q_span.saturating_add(min_explicit_flank.saturating_mul(2))
                        <= MAX_POA_WINDOW_BP;

                if fits_explicit {
                    let rem_budget = MAX_POA_WINDOW_BP.saturating_sub(q_span);
                    let side_flank = eff_flank.min(rem_budget / 2);
                    let win_lo = comp
                        .q_start
                        .saturating_sub(side_flank)
                        .max(bounds.aligned_q_start);
                    let win_hi = comp
                        .q_end
                        .saturating_add(side_flank)
                        .min(bounds.aligned_q_end);
                    let Some(raw_slice) = read.seq.get(win_lo..win_hi) else {
                        continue;
                    };
                    if raw_slice.is_empty() {
                        continue;
                    }
                    let seq_up: Box<[u8]> = raw_slice
                        .iter()
                        .map(u8::to_ascii_uppercase)
                        .collect::<Vec<u8>>()
                        .into_boxed_slice();
                    let qual_raw = decode_qual_range_to_raw(read.qual, win_lo, win_hi);
                    let mean_qual_x1000 = compute_mean_qual_x1000(read.qual, win_lo, win_hi);
                    let (ref_window_start, ref_window_end) = map_query_window_to_ref_bounds(
                        read.pos,
                        bounds.aln_end,
                        read.cigar,
                        win_lo,
                        win_hi,
                    );
                    let left_flank_bp =
                        u16::try_from(comp.q_start.saturating_sub(win_lo)).unwrap_or(u16::MAX);
                    let right_flank_bp =
                        u16::try_from(win_hi.saturating_sub(comp.q_end)).unwrap_or(u16::MAX);

                    out.push(LongReadSvObs {
                        kind: LongReadSvKind::Insertion,
                        pos: anchor_pos,
                        end_pos,
                        sv_len,
                        color: read.color,
                        qname_hash,
                        is_rev,
                        mapq: read.mapq,
                        mean_qual_x1000,
                        min_dist_from_read_end,
                        left_flank_bp,
                        right_flank_bp,
                        hp,
                        ps,
                        platform,
                        ref_window_start,
                        ref_window_end,
                        payload: LongReadPoaPayload::Explicit {
                            seq: seq_up,
                            qual_raw,
                        },
                    });
                } else {
                    // Split-junction `(left <= 500 bp, right <= 500 bp, ins_len)` — NEVER prefix-truncate!
                    let left_lo = comp
                        .q_start
                        .saturating_sub(eff_flank)
                        .max(bounds.aligned_q_start);
                    let left_inner = SPLIT_JUNCTION_INNER_BP
                        .min(MAX_SPLIT_JUNCTION_WINDOW_BP.saturating_sub(comp.q_start - left_lo));
                    let left_hi = comp
                        .q_start
                        .saturating_add(left_inner)
                        .min(comp.q_end)
                        .min(bounds.aligned_q_end);

                    let right_hi = comp
                        .q_end
                        .saturating_add(eff_flank)
                        .min(bounds.aligned_q_end);
                    let right_inner = SPLIT_JUNCTION_INNER_BP
                        .min(MAX_SPLIT_JUNCTION_WINDOW_BP.saturating_sub(right_hi - comp.q_end));
                    let right_lo = comp
                        .q_end
                        .saturating_sub(right_inner)
                        .max(comp.q_start)
                        .max(bounds.aligned_q_start);

                    let (Some(raw_left), Some(raw_right)) = (
                        read.seq.get(left_lo..left_hi),
                        read.seq.get(right_lo..right_hi),
                    ) else {
                        continue;
                    };
                    if raw_left.is_empty() || raw_right.is_empty() {
                        continue;
                    }

                    let left_seq: Box<[u8]> = raw_left
                        .iter()
                        .map(u8::to_ascii_uppercase)
                        .collect::<Vec<u8>>()
                        .into_boxed_slice();
                    let right_seq: Box<[u8]> = raw_right
                        .iter()
                        .map(u8::to_ascii_uppercase)
                        .collect::<Vec<u8>>()
                        .into_boxed_slice();
                    let left_qual_raw = decode_qual_range_to_raw(read.qual, left_lo, left_hi);
                    let right_qual_raw = decode_qual_range_to_raw(read.qual, right_lo, right_hi);

                    let q_l = compute_mean_qual_x1000(read.qual, left_lo, left_hi);
                    let q_r = compute_mean_qual_x1000(read.qual, right_lo, right_hi);
                    let mean_qual_x1000 =
                        u32::try_from((u64::from(q_l) + u64::from(q_r)) / 2).unwrap_or(q_l);
                    let (ref_window_start, ref_window_end) = map_query_window_to_ref_bounds(
                        read.pos,
                        bounds.aln_end,
                        read.cigar,
                        left_lo,
                        right_hi,
                    );
                    let left_flank_bp =
                        u16::try_from(comp.q_start.saturating_sub(left_lo)).unwrap_or(u16::MAX);
                    let right_flank_bp =
                        u16::try_from(right_hi.saturating_sub(comp.q_end)).unwrap_or(u16::MAX);

                    out.push(LongReadSvObs {
                        kind: LongReadSvKind::Insertion,
                        pos: anchor_pos,
                        end_pos,
                        sv_len,
                        color: read.color,
                        qname_hash,
                        is_rev,
                        mapq: read.mapq,
                        mean_qual_x1000,
                        min_dist_from_read_end,
                        left_flank_bp,
                        right_flank_bp,
                        hp,
                        ps,
                        platform,
                        ref_window_start,
                        ref_window_end,
                        payload: LongReadPoaPayload::SplitJunction {
                            left_seq,
                            left_qual_raw,
                            right_seq,
                            right_qual_raw,
                            ins_len: sv_len,
                        },
                    });
                }
            }
        }
    }

    out
}

// ---------------------------------------------------------------------------
// Cluster Statistics, Per-Cluster <=24 POA Downsampling & Consensus Dispatch
// ---------------------------------------------------------------------------

/// Full deduplicated per-sample read support statistics for a [`LongReadCluster`].
///
/// Tracks **all** distinct molecules (`qname_hash`) supporting the allele cluster even when
/// read depth exceeds [`MAX_POA_CLUSTER_READS`] (`24`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct ClusterSampleStats {
    /// Total distinct (`qname_hash`-deduplicated) supporting reads.
    pub read_count: u32,
    /// Distinct supporting reads with mean base quality `>= high_qual_threshold` (`hicnt`).
    pub high_qual_count: u32,
    /// Forward-strand (`+`) distinct supporting reads.
    pub fwd_count: u32,
    /// Reverse-strand (`-`) distinct supporting reads.
    pub rev_count: u32,
    /// Exact integer sum of `MAPQ` across distinct supporting reads.
    pub mapq_sum: u64,
    /// Exact integer sum of `mean_qual_x1000` across distinct supporting reads.
    pub mean_qual_x1000_sum: u64,
    /// Exact integer sum of `min_dist_from_read_end` across distinct supporting reads (`PMEAN`).
    pub dist_from_end_sum: u64,
    /// Distinct supporting molecules carrying `HP:i:1`.
    pub hp1: u32,
    /// Distinct supporting molecules carrying `HP:i:2`.
    pub hp2: u32,
    /// Bounded 3-slot `PS:i` phase-set summary across distinct supporting molecules.
    pub ps: PhaseSetCounts,
}

impl ClusterSampleStats {
    /// Mean `MAPQ` across deduplicated supporting reads (`0.0` when `read_count == 0`).
    #[inline]
    #[must_use]
    pub fn mean_mapq(&self) -> f64 {
        if self.read_count == 0 {
            0.0
        } else {
            (self.mapq_sum as f64) / f64::from(self.read_count)
        }
    }

    /// Mean Phred base quality across deduplicated supporting reads (`0.0` when `read_count == 0`).
    #[inline]
    #[must_use]
    pub fn mean_base_qual(&self) -> f64 {
        if self.read_count == 0 {
            0.0
        } else {
            (self.mean_qual_x1000_sum as f64) / (f64::from(self.read_count) * 1_000.0)
        }
    }

    /// Mean distance from nearest read end (`PMEAN`, `0.0` when `read_count == 0`).
    #[inline]
    #[must_use]
    pub fn mean_pos_from_end(&self) -> f64 {
        if self.read_count == 0 {
            0.0
        } else {
            (self.dist_from_end_sum as f64) / f64::from(self.read_count)
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct DedupObsMeta {
    is_rev: bool,
    is_high_qual: bool,
    mapq: u8,
    recorded_hp: u8,
    recorded_ps: bool,
    mean_qual_x1000: u32,
    min_dist_from_read_end: u32,
}

impl DedupObsMeta {
    #[inline]
    fn rank_key(&self) -> (u8, u8, u32, u32, bool) {
        (
            u8::from(self.is_high_qual),
            self.mapq,
            self.mean_qual_x1000,
            self.min_dist_from_read_end,
            !self.is_rev,
        )
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
struct PoaReservoirKey {
    /// Prefer Tumor (`0`) over Normal (`1`) for allele consensus reconstruction.
    color_rank: u8,
    /// Prefer full-flank observations (`0`) over partial-flank (`1`).
    partial_flank_rank: u8,
    /// Deterministic 64-bit hash priority.
    hash_priority: u64,
    /// Final tie-breaker on `qname_hash`.
    qname_hash: u64,
}

impl PoaReservoirKey {
    #[inline]
    fn compute(seed: u64, obs: &LongReadSvObs, min_full_flank: u16) -> Self {
        let color_rank = match obs.color {
            SampleColor::Tumor => 0,
            SampleColor::Normal => 1,
        };
        let partial_flank_rank =
            u8::from(obs.left_flank_bp < min_full_flank || obs.right_flank_bp < min_full_flank);
        let z = seed
            ^ DOMAIN_POA_RESERVOIR
            ^ obs.qname_hash
            ^ (u64::from(obs.pos.0) << 32)
            ^ u64::from(obs.sv_len);
        Self {
            color_rank,
            partial_flank_rank,
            hash_priority: mix64(z),
            qname_hash: obs.qname_hash,
        }
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
struct RetainedPoaEntry {
    color: SampleColor,
    left_flank_bp: u16,
    right_flank_bp: u16,
    qname_hash: u64,
    sv_len: u32,
    payload: LongReadPoaPayload,
}

/// Consensus output dispatched from [`LongReadCluster::run_consensus`].
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum ClusterConsensus {
    /// Single explicit window consensus (`DEL` or `INS <= 3,596 bp`).
    Explicit(PoaConsensus),
    /// Dual-junction split consensus (`INS > 3,596 bp`).
    SplitJunction(SplitJunctionConsensus),
}

/// Clustered long-read SV allele holding full deduplicated Tumor/Normal counts and a bounded
/// `<= 24`-read POA sequence reservoir.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct LongReadCluster {
    /// Insertion or Deletion.
    pub kind: LongReadSvKind,
    /// Representative 1-based VCF anchor coordinate (`round(pos_sum / obs_count)`).
    pub anchor_pos: Pos1,
    /// Representative 1-based inclusive reference end coordinate.
    pub anchor_end_pos: Pos1,
    /// Representative (mean) coalesced SV length in bp.
    pub mean_sv_len: u32,
    /// Minimum SV length in bp observed in this cluster.
    pub min_sv_len: u32,
    /// Maximum SV length in bp observed in this cluster.
    pub max_sv_len: u32,
    /// Minimum 1-based left reference window coordinate across cluster observations.
    pub ref_window_start: Pos1,
    /// Maximum 1-based right reference window coordinate across cluster observations.
    pub ref_window_end: Pos1,
    /// Full `qname_hash`-deduplicated Tumor (or single-sample) read statistics.
    pub tumor_stats: ClusterSampleStats,
    /// Full `qname_hash`-deduplicated Normal read statistics.
    pub normal_stats: ClusterSampleStats,
    /// Per-platform Tumor supporting read counts (`Some` strictly when `obs.platform.is_some()`).
    pub tumor_plat_counts: Option<Box<crate::hybrid::PlatformCounts>>,
    /// Per-platform Normal supporting read counts (`Some` strictly when `obs.platform.is_some()`).
    pub normal_plat_counts: Option<Box<crate::hybrid::PlatformCounts>>,
    pos_sum: u64,
    end_pos_sum: u64,
    sv_len_sum: u64,
    obs_count: u64,
    seed_pos: Pos1,
    tumor_seen: BTreeMap<u64, DedupObsMeta>,
    normal_seen: BTreeMap<u64, DedupObsMeta>,
    poa_reads: BTreeMap<PoaReservoirKey, RetainedPoaEntry>,
    poa_bytes: usize,
}

impl LongReadCluster {
    fn new_from_obs(obs: &LongReadSvObs) -> Self {
        Self {
            kind: obs.kind,
            anchor_pos: obs.pos,
            anchor_end_pos: obs.end_pos,
            mean_sv_len: obs.sv_len,
            min_sv_len: obs.sv_len,
            max_sv_len: obs.sv_len,
            ref_window_start: obs.ref_window_start,
            ref_window_end: obs.ref_window_end,
            tumor_stats: ClusterSampleStats::default(),
            normal_stats: ClusterSampleStats::default(),
            tumor_plat_counts: None,
            normal_plat_counts: None,
            pos_sum: 0,
            end_pos_sum: 0,
            sv_len_sum: 0,
            obs_count: 0,
            seed_pos: obs.pos,
            tumor_seen: BTreeMap::new(),
            normal_seen: BTreeMap::new(),
            poa_reads: BTreeMap::new(),
            poa_bytes: 0,
        }
    }

    #[inline]
    fn accounted_heap_bytes(&self) -> usize {
        let dedup_entries = self.tumor_seen.len().saturating_add(self.normal_seen.len());
        dedup_entries
            .saturating_mul(DEDUP_QNAME_ENTRY_BYTES)
            .saturating_add(self.poa_bytes)
    }

    #[inline]
    fn add_meta_to_stats(stats: &mut ClusterSampleStats, meta: &DedupObsMeta) {
        stats.read_count = stats.read_count.saturating_add(1);
        if meta.is_high_qual {
            stats.high_qual_count = stats.high_qual_count.saturating_add(1);
        }
        if meta.is_rev {
            stats.rev_count = stats.rev_count.saturating_add(1);
        } else {
            stats.fwd_count = stats.fwd_count.saturating_add(1);
        }
        stats.mapq_sum = stats.mapq_sum.saturating_add(u64::from(meta.mapq));
        stats.mean_qual_x1000_sum = stats
            .mean_qual_x1000_sum
            .saturating_add(u64::from(meta.mean_qual_x1000));
        stats.dist_from_end_sum = stats
            .dist_from_end_sum
            .saturating_add(u64::from(meta.min_dist_from_read_end));
    }

    #[inline]
    fn sub_meta_from_stats(stats: &mut ClusterSampleStats, meta: &DedupObsMeta) {
        stats.read_count = stats.read_count.saturating_sub(1);
        if meta.is_high_qual {
            stats.high_qual_count = stats.high_qual_count.saturating_sub(1);
        }
        if meta.is_rev {
            stats.rev_count = stats.rev_count.saturating_sub(1);
        } else {
            stats.fwd_count = stats.fwd_count.saturating_sub(1);
        }
        stats.mapq_sum = stats.mapq_sum.saturating_sub(u64::from(meta.mapq));
        stats.mean_qual_x1000_sum = stats
            .mean_qual_x1000_sum
            .saturating_sub(u64::from(meta.mean_qual_x1000));
        stats.dist_from_end_sum = stats
            .dist_from_end_sum
            .saturating_sub(u64::from(meta.min_dist_from_read_end));
    }

    #[inline]
    fn record_phasing_once(
        stats: &mut ClusterSampleStats,
        recorded_hp: &mut u8,
        recorded_ps: &mut bool,
        hp: u8,
        ps: u32,
    ) {
        if *recorded_hp == 0 && (hp == 1 || hp == 2) {
            *recorded_hp = hp;
            if hp == 1 {
                stats.hp1 = stats.hp1.saturating_add(1);
            } else {
                stats.hp2 = stats.hp2.saturating_add(1);
            }
        }
        if !*recorded_ps && ps > 0 {
            *recorded_ps = true;
            stats.ps.observe(ps);
        }
    }

    fn update_centroid(&mut self, obs: &LongReadSvObs) {
        self.obs_count = self.obs_count.saturating_add(1);
        self.pos_sum = self.pos_sum.saturating_add(u64::from(obs.pos.0));
        self.end_pos_sum = self.end_pos_sum.saturating_add(u64::from(obs.end_pos.0));
        self.sv_len_sum = self.sv_len_sum.saturating_add(u64::from(obs.sv_len));

        let half = self.obs_count / 2;
        self.anchor_pos = Pos1(
            u32::try_from((self.pos_sum.saturating_add(half)) / self.obs_count)
                .unwrap_or(obs.pos.0)
                .max(1),
        );
        self.anchor_end_pos = Pos1(
            u32::try_from((self.end_pos_sum.saturating_add(half)) / self.obs_count)
                .unwrap_or(obs.end_pos.0)
                .max(self.anchor_pos.0),
        );
        self.mean_sv_len = u32::try_from((self.sv_len_sum.saturating_add(half)) / self.obs_count)
            .unwrap_or(obs.sv_len)
            .max(1);
        self.min_sv_len = self.min_sv_len.min(obs.sv_len);
        self.max_sv_len = self.max_sv_len.max(obs.sv_len);
        self.ref_window_start = self.ref_window_start.min(obs.ref_window_start);
        self.ref_window_end = self.ref_window_end.max(obs.ref_window_end);
    }

    /// Total deduplicated supporting reads across Tumor + Normal.
    #[inline]
    #[must_use]
    pub const fn total_read_count(&self) -> u32 {
        self.tumor_stats
            .read_count
            .saturating_add(self.normal_stats.read_count)
    }

    /// Deduplicated `(hp1, hp2, ps)` phasing tags observed across Tumor reads in this cluster.
    #[inline]
    #[must_use]
    pub const fn tumor_phasing(&self) -> (u32, u32, PhaseSetCounts) {
        (
            self.tumor_stats.hp1,
            self.tumor_stats.hp2,
            self.tumor_stats.ps,
        )
    }

    /// Deduplicated `(hp1, hp2, ps)` phasing tags observed across Normal reads in this cluster.
    #[inline]
    #[must_use]
    pub const fn normal_phasing(&self) -> (u32, u32, PhaseSetCounts) {
        (
            self.normal_stats.hp1,
            self.normal_stats.hp2,
            self.normal_stats.ps,
        )
    }

    /// Deterministically ordered distinct `qname_hash` keys supporting this cluster in Tumor.
    #[inline]
    #[must_use]
    pub fn tumor_qname_hashes(&self) -> impl ExactSizeIterator<Item = u64> + '_ {
        self.tumor_seen.keys().copied()
    }

    /// Deterministically ordered distinct `qname_hash` keys supporting this cluster in Normal.
    #[inline]
    #[must_use]
    pub fn normal_qname_hashes(&self) -> impl ExactSizeIterator<Item = u64> + '_ {
        self.normal_seen.keys().copied()
    }

    /// Number of retained POA sequence payloads in this cluster (`<= MAX_POA_CLUSTER_READS = 24`).
    #[inline]
    #[must_use]
    pub fn retained_poa_read_count(&self) -> usize {
        self.poa_reads.len()
    }

    /// Returns `true` when this cluster requires dual-junction [`run_split_junction_poa`]
    /// (`kind == Insertion` and `mean_sv_len > MAX_EXPLICIT_POA_INS_BP` or any retained
    /// [`LongReadPoaPayload::SplitJunction`] entry).
    #[inline]
    #[must_use]
    pub fn uses_split_junction(&self) -> bool {
        self.kind == LongReadSvKind::Insertion
            && ((self.mean_sv_len as usize) > MAX_EXPLICIT_POA_INS_BP
                || self
                    .poa_reads
                    .values()
                    .any(|e| e.payload.is_split_junction()))
    }

    /// Reconstructs the allele consensus for this cluster using [`run_poa_consensus`]
    /// (`DEL` and `INS <= 3,596 bp`) or [`run_split_junction_poa`] (`INS > 3,596 bp`).
    ///
    /// # Errors
    /// Propagates [`VardictError::Parse`] if `config.validate()` fails.
    pub fn run_consensus(
        &self,
        config: &PoaConfig,
    ) -> Result<Option<ClusterConsensus>, VardictError> {
        let mut scratch = PoaDpScratch::new();
        self.run_consensus_with_scratch(config, &mut scratch)
    }

    /// Reconstructs the allele consensus reusing an existing [`PoaDpScratch`] workspace.
    ///
    /// # Errors
    /// Propagates [`VardictError::Parse`] if `config.validate()` fails.
    pub fn run_consensus_with_scratch(
        &self,
        config: &PoaConfig,
        scratch: &mut PoaDpScratch,
    ) -> Result<Option<ClusterConsensus>, VardictError> {
        config.validate()?;
        if self.poa_reads.is_empty() {
            return Ok(None);
        }
        if self.uses_split_junction() {
            let mut split_reads: Vec<SplitJunctionRead<'_>> =
                Vec::with_capacity(self.poa_reads.len());
            for entry in self.poa_reads.values() {
                match &entry.payload {
                    LongReadPoaPayload::SplitJunction {
                        left_seq,
                        left_qual_raw,
                        right_seq,
                        right_qual_raw,
                        ins_len,
                    } => {
                        split_reads.push(SplitJunctionRead {
                            left: PoaRead::new(
                                left_seq,
                                QualSlice::Raw(left_qual_raw),
                                entry.qname_hash,
                            ),
                            right: PoaRead::new(
                                right_seq,
                                QualSlice::Raw(right_qual_raw),
                                entry.qname_hash,
                            ),
                            ins_len: *ins_len,
                        });
                    }
                    LongReadPoaPayload::Explicit { seq, qual_raw } => {
                        let full = PoaRead::new(seq, QualSlice::Raw(qual_raw), entry.qname_hash);
                        if let Some(sj) = SplitJunctionRead::from_explicit_window(
                            full,
                            entry.sv_len,
                            entry.left_flank_bp,
                            entry.right_flank_bp,
                            SPLIT_JUNCTION_INNER_BP,
                        ) {
                            split_reads.push(sj);
                        }
                    }
                }
            }
            Ok(
                run_split_junction_poa_with_scratch(&split_reads, config, scratch)?
                    .map(ClusterConsensus::SplitJunction),
            )
        } else {
            let mut poa_reads: Vec<PoaRead<'_>> = Vec::with_capacity(self.poa_reads.len());
            for entry in self.poa_reads.values() {
                if let LongReadPoaPayload::Explicit { seq, qual_raw } = &entry.payload {
                    if seq.len() <= config.max_window_bp {
                        poa_reads.push(PoaRead::new(
                            seq,
                            QualSlice::Raw(qual_raw),
                            entry.qname_hash,
                        ));
                    }
                }
            }
            Ok(run_poa_consensus_with_scratch(&poa_reads, config, scratch)?
                .map(ClusterConsensus::Explicit))
        }
    }
}

#[inline]
fn sv_lengths_match_ratio(len_a: u32, len_b: u32, min_len_ratio: f64) -> bool {
    let lo = len_a.min(len_b);
    let hi = len_a.max(len_b);
    if hi == 0 {
        return false;
    }
    (f64::from(lo) + 1e-9) >= min_len_ratio * f64::from(hi)
}

#[inline]
fn find_best_matching_cluster(
    clusters: &[LongReadCluster],
    obs: &LongReadSvObs,
    pos_tol_bp: u32,
    min_len_ratio: f64,
    trf_intervals: Option<&[(u32, u32)]>,
) -> Option<usize> {
    let mut best_idx: Option<usize> = None;
    let mut best_key: (u32, u32, usize) = (u32::MAX, u32::MAX, usize::MAX);

    for (idx, cl) in clusters.iter().enumerate() {
        if cl.kind != obs.kind {
            continue;
        }
        let pos_diff = cl.anchor_pos.0.abs_diff(obs.pos.0);
        let in_same_trf = trf_intervals.is_some_and(|trf| {
            crate::sv_tracks::same_trf_cluster_interval(trf, cl.seed_pos.0, obs.pos.0)
        });
        if pos_diff > pos_tol_bp && !in_same_trf {
            continue;
        }
        if !sv_lengths_match_ratio(cl.mean_sv_len, obs.sv_len, min_len_ratio) {
            continue;
        }
        let len_diff = cl.mean_sv_len.abs_diff(obs.sv_len);
        let cand_key = (len_diff, pos_diff, idx);
        if cand_key < best_key {
            best_key = cand_key;
            best_idx = Some(idx);
        }
    }
    best_idx
}

#[inline]
fn canonical_cluster_sort_key(c: &LongReadCluster) -> (Pos1, Pos1, LongReadSvKind, u32, u32, u32) {
    (
        c.anchor_pos,
        c.anchor_end_pos,
        c.kind,
        c.mean_sv_len,
        c.min_sv_len,
        c.max_sv_len,
    )
}

/// Clusters a batch of [`LongReadSvObs`] records in canonical arrival-order-independent order.
///
/// Groups alleles by `(kind, pos_tol_bp, len_ratio >= min_len_ratio)` while tracking full
/// deduplicated Tumor/Normal support counts and downsampling retained POA sequences to `<= 24` per cluster.
///
/// Note: this standalone batch helper retains at most [`MAX_LONG_READ_CLUSTERS`] (`1,024`)
/// clusters; the production [`LongReadSvCollector`] scales `config.max_clusters` dynamically
/// (`1..=HARD_MAX_LONG_READ_CLUSTERS`) and records drops in `sv_obs_dropped_cluster_cap`.
///
/// # Errors
/// Returns [`VardictError::Parse`] if `min_len_ratio` is not in `(0.0, 1.0]`.
pub fn cluster_long_read_sv_obs(
    observations: &[LongReadSvObs],
    pos_tol_bp: u32,
    min_len_ratio: f64,
    high_qual_threshold: u8,
) -> Result<Vec<LongReadCluster>, VardictError> {
    cluster_long_read_sv_obs_with_trf(
        observations,
        pos_tol_bp,
        min_len_ratio,
        high_qual_threshold,
        None,
    )
}

/// Clusters a batch of [`LongReadSvObs`] records with optional repeat-bounded tandem-repeat
/// intervals (`<= 10 kbp`, `#241`).
///
/// # Errors
/// Returns [`VardictError::Parse`] if `min_len_ratio` is not in `(0.0, 1.0]`.
pub fn cluster_long_read_sv_obs_with_trf(
    observations: &[LongReadSvObs],
    pos_tol_bp: u32,
    min_len_ratio: f64,
    high_qual_threshold: u8,
    trf_intervals: Option<&[(u32, u32)]>,
) -> Result<Vec<LongReadCluster>, VardictError> {
    if !min_len_ratio.is_finite() || min_len_ratio <= 0.0 || min_len_ratio > 1.0 {
        return Err(VardictError::Parse(format!(
            "cluster_long_read_sv_obs: min_len_ratio must be in (0.0, 1.0] (got {min_len_ratio})"
        )));
    }
    if observations.is_empty() {
        return Ok(Vec::new());
    }

    let mut order: Vec<usize> = (0..observations.len()).collect();
    order.sort_by(|&ia, &ib| {
        let (Some(a), Some(b)) = (observations.get(ia), observations.get(ib)) else {
            return ia.cmp(&ib);
        };
        a.kind
            .cmp(&b.kind)
            .then_with(|| a.pos.cmp(&b.pos))
            .then_with(|| a.sv_len.cmp(&b.sv_len))
            .then_with(|| a.end_pos.cmp(&b.end_pos))
            .then_with(|| a.color.cmp(&b.color))
            .then_with(|| a.qname_hash.cmp(&b.qname_hash))
            .then_with(|| a.mapq.cmp(&b.mapq))
            .then_with(|| a.mean_qual_x1000.cmp(&b.mean_qual_x1000))
    });

    let high_q_x1000 = u32::from(high_qual_threshold).saturating_mul(1_000);
    let min_full_flank = u16::try_from(DEFAULT_POA_FLANK_BP / 2).unwrap_or(125);
    let mut clusters: Vec<LongReadCluster> = Vec::new();

    for idx in order {
        let Some(obs) = observations.get(idx) else {
            continue;
        };
        let c_idx = match find_best_matching_cluster(
            &clusters,
            obs,
            pos_tol_bp,
            min_len_ratio,
            trf_intervals,
        ) {
            Some(existing) => existing,
            None => {
                if clusters.len() >= MAX_LONG_READ_CLUSTERS {
                    continue;
                }
                clusters.push(LongReadCluster::new_from_obs(obs));
                clusters.len() - 1
            }
        };

        let Some(cl) = clusters.get_mut(c_idx) else {
            continue;
        };
        let mut meta = DedupObsMeta {
            is_rev: obs.is_rev,
            is_high_qual: obs.mean_qual_x1000 >= high_q_x1000,
            mapq: obs.mapq,
            recorded_hp: 0,
            recorded_ps: false,
            mean_qual_x1000: obs.mean_qual_x1000,
            min_dist_from_read_end: obs.min_dist_from_read_end,
        };

        let (seen_map, stats_ref, plat_slot) = match obs.color {
            SampleColor::Tumor => (
                &mut cl.tumor_seen,
                &mut cl.tumor_stats,
                &mut cl.tumor_plat_counts,
            ),
            SampleColor::Normal => (
                &mut cl.normal_seen,
                &mut cl.normal_stats,
                &mut cl.normal_plat_counts,
            ),
        };

        let mut is_first_for_qname = false;
        match seen_map.entry(obs.qname_hash) {
            std::collections::btree_map::Entry::Vacant(vac) => {
                LongReadCluster::add_meta_to_stats(stats_ref, &meta);
                if let Some(tag) = obs.platform {
                    let pc = plat_slot.get_or_insert_with(Box::default);
                    let idx = tag.idx();
                    if let Some(v) = pc.vd.get_mut(idx) {
                        *v = v.saturating_add(1);
                    }
                    if let Some(m) = pc.alt_mq_sum.get_mut(idx) {
                        *m = m.saturating_add(u64::from(obs.mapq));
                    }
                }
                LongReadCluster::record_phasing_once(
                    stats_ref,
                    &mut meta.recorded_hp,
                    &mut meta.recorded_ps,
                    obs.hp,
                    obs.ps,
                );
                vac.insert(meta);
                is_first_for_qname = true;
            }
            std::collections::btree_map::Entry::Occupied(mut occ) => {
                let mut cur_hp = occ.get().recorded_hp;
                let mut cur_ps = occ.get().recorded_ps;
                LongReadCluster::record_phasing_once(
                    stats_ref,
                    &mut cur_hp,
                    &mut cur_ps,
                    obs.hp,
                    obs.ps,
                );
                if meta.rank_key() > occ.get().rank_key() {
                    LongReadCluster::sub_meta_from_stats(stats_ref, occ.get());
                    LongReadCluster::add_meta_to_stats(stats_ref, &meta);
                    meta.recorded_hp = cur_hp;
                    meta.recorded_ps = cur_ps;
                    occ.insert(meta);
                } else {
                    occ.get_mut().recorded_hp = cur_hp;
                    occ.get_mut().recorded_ps = cur_ps;
                }
            }
        }

        if is_first_for_qname {
            cl.update_centroid(obs);
        }

        // Deduplicate POA sequence reservoir by `(color, qname_hash)` (`<= 24` distinct reads).
        let key = PoaReservoirKey::compute(DEFAULT_RESERVOIR_SEED, obs, min_full_flank);
        let existing_dup_key = cl
            .poa_reads
            .iter()
            .find(|(_, e)| e.color == obs.color && e.qname_hash == obs.qname_hash)
            .map(|(k, _)| *k);

        if let Some(old_k) = existing_dup_key {
            if key < old_k {
                if let Some(old_entry) = cl.poa_reads.remove(&old_k) {
                    cl.poa_bytes = cl
                        .poa_bytes
                        .saturating_sub(old_entry.payload.byte_footprint());
                }
                let new_bytes = obs.payload.byte_footprint();
                cl.poa_reads.insert(
                    key,
                    RetainedPoaEntry {
                        color: obs.color,
                        left_flank_bp: obs.left_flank_bp,
                        right_flank_bp: obs.right_flank_bp,
                        qname_hash: obs.qname_hash,
                        sv_len: obs.sv_len,
                        payload: obs.payload.clone(),
                    },
                );
                cl.poa_bytes = cl.poa_bytes.saturating_add(new_bytes);
            }
        } else {
            let new_bytes = obs.payload.byte_footprint();
            if cl.poa_reads.len() < MAX_POA_CLUSTER_READS {
                cl.poa_reads.insert(
                    key,
                    RetainedPoaEntry {
                        color: obs.color,
                        left_flank_bp: obs.left_flank_bp,
                        right_flank_bp: obs.right_flank_bp,
                        qname_hash: obs.qname_hash,
                        sv_len: obs.sv_len,
                        payload: obs.payload.clone(),
                    },
                );
                cl.poa_bytes = cl.poa_bytes.saturating_add(new_bytes);
            } else if cl
                .poa_reads
                .last_key_value()
                .is_some_and(|(lk, _)| key < *lk)
            {
                if let Some((_, evicted)) = cl.poa_reads.pop_last() {
                    cl.poa_bytes = cl
                        .poa_bytes
                        .saturating_sub(evicted.payload.byte_footprint());
                }
                cl.poa_reads.insert(
                    key,
                    RetainedPoaEntry {
                        color: obs.color,
                        left_flank_bp: obs.left_flank_bp,
                        right_flank_bp: obs.right_flank_bp,
                        qname_hash: obs.qname_hash,
                        sv_len: obs.sv_len,
                        payload: obs.payload.clone(),
                    },
                );
                cl.poa_bytes = cl.poa_bytes.saturating_add(new_bytes);
            }
        }
    }

    clusters.sort_by_key(canonical_cluster_sort_key);
    Ok(clusters)
}

// ---------------------------------------------------------------------------
// Bounded Per-Tile LongReadSvCollector
// ---------------------------------------------------------------------------

/// Configuration for [`LongReadSvCollector`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LongReadCollectorConfig {
    /// Minimum coalesced SV indel length (`>= 1`, default: [`MIN_LONG_READ_SV_BP`] = `30`).
    pub min_sv_bp: u32,
    /// Maximum intervening CIGAR gap coalesced between same-kind indels (default: `15`).
    pub max_coalesce_gap_bp: u32,
    /// Reference flanking anchor length extracted on each side (`1..=250`, default: `250`).
    pub flank_bp: usize,
    /// Genomic breakpoint clustering tolerance (`default: 150`).
    pub cluster_pos_tol_bp: u32,
    /// Minimum SV length similarity ratio in `(0.0, 1.0]` (`default: 0.70`).
    pub cluster_min_len_ratio: f64,
    /// Minimum mapping quality for long-read ingestion (`default: 10`).
    pub min_mapq: u8,
    /// Base quality threshold for `high_qual_count` (`hicnt`) tracking (`default: 20`).
    pub high_qual_threshold: u8,
    /// Whether supplementary (`0x800`) split alignments contribute inline CIGAR `>= 30 bp` indels
    /// (deduplicated by `qname_hash` per cluster; never counted twice in 1-D `read_spans`).
    pub allow_supplementary_cigar: bool,
    /// Maximum SV allele clusters retained per tile (`1..=HARD_MAX_LONG_READ_CLUSTERS`, default: `1,024`).
    pub max_clusters: usize,
    /// Maximum accounted heap bytes across the tile (`1..=MAX_LONG_READ_TILE_BYTES`, default: `16 MiB`).
    pub max_tile_bytes: usize,
    /// Maximum 1-D primary alignment spans retained (`1..=MAX_LONG_READ_TILE_SPANS`, default: `8,192`).
    pub max_spans: usize,
    /// Fixed 64-bit deterministic hash reservoir seed.
    pub reservoir_seed: u64,
    /// Whether to reject PCR/optical duplicate reads (`FLAG & 0x400`, default: `true`).
    /// Pipeline callers set `(config.flag_filter & 0x400) != 0` so `-F 0x104` / `-F 0`
    /// rescue `0x400`-marked alignments consistently on long-read POA paths.
    pub reject_dup: bool,
}

/// Default `M0`-calibrated [`LongReadCollectorConfig`].
pub const DEFAULT_LONG_READ_COLLECTOR_CONFIG: LongReadCollectorConfig = LongReadCollectorConfig {
    min_sv_bp: MIN_LONG_READ_SV_BP,
    max_coalesce_gap_bp: MAX_CIGAR_COALESCE_GAP_BP,
    flank_bp: DEFAULT_POA_FLANK_BP,
    cluster_pos_tol_bp: DEFAULT_CLUSTER_POS_TOL_BP,
    cluster_min_len_ratio: DEFAULT_CLUSTER_MIN_LEN_RATIO,
    min_mapq: 10,
    high_qual_threshold: DEFAULT_CLUSTER_HIGH_QUAL,
    allow_supplementary_cigar: true,
    max_clusters: MAX_LONG_READ_CLUSTERS,
    max_tile_bytes: MAX_LONG_READ_TILE_BYTES,
    max_spans: MAX_LONG_READ_TILE_SPANS,
    reservoir_seed: DEFAULT_RESERVOIR_SEED,
    reject_dup: true,
};

impl Default for LongReadCollectorConfig {
    #[inline]
    fn default() -> Self {
        DEFAULT_LONG_READ_COLLECTOR_CONFIG
    }
}

impl LongReadCollectorConfig {
    /// Validates all capacity ceilings, clustering ratios, and flank bounds.
    ///
    /// # Errors
    /// Returns [`VardictError::Parse`] if any limit exceeds hard architectural caps.
    pub fn validate(&self) -> Result<(), VardictError> {
        if self.min_sv_bp == 0 {
            return Err(VardictError::Parse(
                "LongReadCollectorConfig::min_sv_bp must be >= 1".to_string(),
            ));
        }
        if self.flank_bp == 0 || self.flank_bp > DEFAULT_POA_FLANK_BP {
            return Err(VardictError::Parse(format!(
                "LongReadCollectorConfig::flank_bp must be in 1..={DEFAULT_POA_FLANK_BP} (got {})",
                self.flank_bp
            )));
        }
        if !self.cluster_min_len_ratio.is_finite()
            || self.cluster_min_len_ratio <= 0.0
            || self.cluster_min_len_ratio > 1.0
        {
            return Err(VardictError::Parse(format!(
                "LongReadCollectorConfig::cluster_min_len_ratio must be in (0.0, 1.0] (got {})",
                self.cluster_min_len_ratio
            )));
        }
        if self.max_clusters == 0 || self.max_clusters > HARD_MAX_LONG_READ_CLUSTERS {
            return Err(VardictError::Parse(format!(
                "LongReadCollectorConfig::max_clusters must be in 1..={HARD_MAX_LONG_READ_CLUSTERS} (got {})",
                self.max_clusters
            )));
        }
        let min_init_clusters = 8usize.min(self.max_clusters);
        let min_tile_bytes = min_init_clusters
            .saturating_mul(CLUSTER_BASE_OVERHEAD_BYTES)
            .saturating_add(DEDUP_QNAME_ENTRY_BYTES)
            .saturating_add(SPAN_RESERVOIR_ENTRY_BYTES);
        if self.max_tile_bytes < min_tile_bytes || self.max_tile_bytes > MAX_LONG_READ_TILE_BYTES {
            return Err(VardictError::Parse(format!(
                "LongReadCollectorConfig::max_tile_bytes must be in {min_tile_bytes}..={MAX_LONG_READ_TILE_BYTES} (got {})",
                self.max_tile_bytes
            )));
        }
        if self.max_spans == 0 || self.max_spans > MAX_LONG_READ_TILE_SPANS {
            return Err(VardictError::Parse(format!(
                "LongReadCollectorConfig::max_spans must be in 1..={MAX_LONG_READ_TILE_SPANS} (got {})",
                self.max_spans
            )));
        }
        Ok(())
    }
}

/// Outcome returned when observing a single long read in [`LongReadSvCollector`].
#[non_exhaustive]
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum LongReadObserveOutcome {
    /// Accepted mapping; `sv_events_recorded` inline `>= 30 bp` SV observations fell in tile bounds.
    Accepted { sv_events_recorded: u32 },
    /// Rejected due to SAM flags (`0x4`/`0x100`/`0x200`, `0x400` when `reject_dup == true`, or `0x800` when disabled).
    FilteredFlagsOrUnmapped,
    /// Rejected because `mapq < config.min_mapq`.
    FilteredLowMapq,
    /// Rejected due to empty/`*` `SEQ`, invalid coordinates, or inconsistent CIGAR/QUAL lengths.
    RejectedInvalidRecord,
    /// Read alignment span does not overlap `[tile_start, tile_end]`.
    OutsideTile,
}

/// Diagnostic counters accumulated by [`LongReadSvCollector`].
#[non_exhaustive]
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct LongReadCollectorStats {
    /// Total records inspected.
    pub records_observed: u64,
    /// Valid primary alignments overlapping `[tile_start, tile_end]` seen for Tumor.
    pub primary_spans_seen_tumor: u64,
    /// Valid primary alignments overlapping `[tile_start, tile_end]` seen for Normal.
    pub primary_spans_seen_normal: u64,
    /// Inline `>= min_sv_bp` SV observations extracted within tile bounds.
    pub sv_obs_seen: u64,
    /// SV observations dropped because `clusters.len() == max_clusters` (`1,024`).
    pub sv_obs_dropped_cluster_cap: u64,
    /// POA payloads or metadata entries skipped/evicted to honor `max_tile_bytes` (`16 MiB`).
    pub byte_cap_evictions_or_skips: u64,
    /// Primary 1-D read spans evicted or skipped to honor `max_spans` (`8,192`).
    pub span_cap_evictions_or_skips: u64,
    /// Records rejected by flags, `MAPQ`, invalid CIGAR/coordinates, or outside tile.
    pub records_filtered_or_outside: u64,
}

impl LongReadCollectorStats {
    /// Total long-read collector evictions/skips across `MAX_LONG_READ_TILE_BYTES` (`16 MiB`),
    /// `MAX_LONG_READ_CLUSTERS` (`1,024`), and `MAX_LONG_READ_TILE_SPANS` (`8,192`).
    #[inline]
    #[must_use]
    pub const fn total_tile_cap_evictions(&self) -> u64 {
        self.byte_cap_evictions_or_skips
            .saturating_add(self.sv_obs_dropped_cluster_cap)
            .saturating_add(self.span_cap_evictions_or_skips)
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
struct SpanReservoirKey {
    hash_priority: u64,
    qname_hash: u64,
    start: Pos1,
    end: Pos1,
    color: SampleColor,
}

impl SpanReservoirKey {
    #[inline]
    fn compute(seed: u64, qname_hash: u64, span: &LongReadSpan) -> Self {
        let color_tag = match span.color {
            SampleColor::Tumor => 1u64,
            SampleColor::Normal => 2u64,
        };
        let z = seed
            ^ DOMAIN_SPAN_RESERVOIR
            ^ qname_hash
            ^ (u64::from(span.start.0) << 32)
            ^ u64::from(span.end.0)
            ^ (color_tag << 60);
        Self {
            hash_priority: mix64(z),
            qname_hash,
            start: span.start,
            end: span.end,
            color: span.color,
        }
    }
}

/// Bounded per-tile long-read SV collector (`<= 16 MiB` total tile memory).
///
/// Combines `O(|cigar|)` gap-coalescing extraction, per-allele `<= 24`-read POA downsampling,
/// full deduplicated Tumor/Normal statistics (including `HP`/`PS` phasing), and a `<= 8,192`-entry
/// 1-D read-span depth reservoir.
#[derive(Debug)]
pub struct LongReadSvCollector {
    chr: String,
    tile_start: Pos1,
    tile_end: Pos1,
    config: LongReadCollectorConfig,
    clusters: Vec<LongReadCluster>,
    read_spans: BTreeMap<SpanReservoirKey, LongReadSpan>,
    used_tile_bytes: usize,
    stats: LongReadCollectorStats,
    sv_tracks: Option<std::sync::Arc<crate::sv_tracks::SvTracks>>,
}

impl Clone for LongReadSvCollector {
    fn clone(&self) -> Self {
        let mut cloned = Self {
            chr: self.chr.clone(),
            tile_start: self.tile_start,
            tile_end: self.tile_end,
            config: self.config,
            clusters: self.clusters.clone(),
            read_spans: self.read_spans.clone(),
            used_tile_bytes: 0,
            stats: self.stats,
            sv_tracks: self.sv_tracks.clone(),
        };
        cloned.used_tile_bytes = cloned.recompute_tile_bytes();
        cloned
    }
}

impl LongReadSvCollector {
    /// Creates a bounded long-read SV collector over 1-based inclusive `[tile_start, tile_end]`.
    ///
    /// # Errors
    /// Returns [`VardictError::Parse`] if `chr` is empty, `tile_start.0 == 0`,
    /// `tile_start > tile_end`, `tile_end.0 > i32::MAX as u32`, or `config.validate()` fails.
    pub fn new(
        chr: impl Into<String>,
        tile_start: Pos1,
        tile_end: Pos1,
        config: LongReadCollectorConfig,
    ) -> Result<Self, VardictError> {
        let chr = chr.into();
        if chr.is_empty() {
            return Err(VardictError::Parse(
                "LongReadSvCollector::new: chr must not be empty".to_string(),
            ));
        }
        if tile_start.0 == 0 || tile_start > tile_end || u64::from(tile_end.0) > i32::MAX as u64 {
            return Err(VardictError::Parse(format!(
                "LongReadSvCollector::new: invalid tile bounds [{}..={}]",
                tile_start.0, tile_end.0
            )));
        }
        config.validate()?;
        Ok(Self {
            chr,
            tile_start,
            tile_end,
            config,
            clusters: Vec::new(),
            read_spans: BTreeMap::new(),
            used_tile_bytes: 0,
            stats: LongReadCollectorStats::default(),
            sv_tracks: None,
        })
    }

    /// Attach shared opt-in [`crate::sv_tracks::SvTracks`] for repeat-bounded tandem-repeat
    /// clustering (`#241`).
    #[must_use]
    pub fn with_sv_tracks(
        mut self,
        sv_tracks: Option<std::sync::Arc<crate::sv_tracks::SvTracks>>,
    ) -> Self {
        self.sv_tracks = sv_tracks;
        self
    }

    /// Reference contig name owned by this collector.
    #[inline]
    #[must_use]
    pub fn chr(&self) -> &str {
        &self.chr
    }

    /// 1-based inclusive tile start coordinate.
    #[inline]
    #[must_use]
    pub const fn tile_start(&self) -> Pos1 {
        self.tile_start
    }

    /// 1-based inclusive tile end coordinate.
    #[inline]
    #[must_use]
    pub const fn tile_end(&self) -> Pos1 {
        self.tile_end
    }

    /// Active collector configuration.
    #[inline]
    #[must_use]
    pub const fn config(&self) -> &LongReadCollectorConfig {
        &self.config
    }

    /// Diagnostic stream counters.
    #[inline]
    #[must_use]
    pub const fn stats(&self) -> &LongReadCollectorStats {
        &self.stats
    }

    /// Accounted heap memory currently held by clusters, dedup tables, POA sequences, and spans
    /// (`<= config.max_tile_bytes <= MAX_LONG_READ_TILE_BYTES = 16 MiB`).
    #[inline]
    #[must_use]
    pub const fn used_tile_bytes(&self) -> usize {
        self.used_tile_bytes
    }

    /// Exact bottom-up recomputation of accounted heap bytes across the `clusters` buffer,
    /// per-cluster dedup/POA maps, and `read_spans`.
    #[must_use]
    pub fn recompute_tile_bytes(&self) -> usize {
        let vec_bytes = self
            .clusters
            .capacity()
            .saturating_mul(std::mem::size_of::<LongReadCluster>());
        let cluster_heap_bytes: usize = self
            .clusters
            .iter()
            .map(LongReadCluster::accounted_heap_bytes)
            .sum();
        let span_bytes = self
            .read_spans
            .len()
            .saturating_mul(SPAN_RESERVOIR_ENTRY_BYTES);
        vec_bytes
            .saturating_add(cluster_heap_bytes)
            .saturating_add(span_bytes)
    }

    /// Number of active SV allele clusters (`<= config.max_clusters <= MAX_LONG_READ_CLUSTERS`).
    #[inline]
    #[must_use]
    pub fn cluster_count(&self) -> usize {
        self.clusters.len()
    }

    /// Number of retained 1-D primary read spans (`<= config.max_spans <= MAX_LONG_READ_TILE_SPANS`).
    #[inline]
    #[must_use]
    pub fn span_count(&self) -> usize {
        self.read_spans.len()
    }

    /// Returns all retained 1-D primary alignment spans in canonical coordinate order.
    #[must_use]
    pub fn read_spans(&self) -> Vec<LongReadSpan> {
        let mut out: Vec<LongReadSpan> = self.read_spans.values().copied().collect();
        out.sort_unstable();
        out
    }

    /// Returns a zero-allocation slice of active SV allele clusters in arrival order.
    #[inline]
    #[must_use]
    pub fn clusters_slice(&self) -> &[LongReadCluster] {
        &self.clusters
    }

    /// Returns references to all active SV allele clusters sorted in canonical coordinate/allele
    /// order without cloning cluster maps or POA sequence buffers.
    #[must_use]
    pub fn sorted_cluster_refs(&self) -> Vec<&LongReadCluster> {
        let mut out: Vec<&LongReadCluster> = self.clusters.iter().collect();
        out.sort_by_key(|c| canonical_cluster_sort_key(c));
        out
    }

    /// Counts active SV allele clusters whose total deduplicated read count exceeds
    /// [`MAX_POA_CLUSTER_READS`] (`24`) without cloning cluster state.
    #[inline]
    #[must_use]
    pub fn subsampled_cluster_count(&self) -> usize {
        self.clusters
            .iter()
            .filter(|c| (c.total_read_count() as usize) > MAX_POA_CLUSTER_READS)
            .count()
    }

    /// Returns all active SV allele clusters sorted in canonical coordinate/allele order.
    #[must_use]
    pub fn clusters(&self) -> Vec<LongReadCluster> {
        let mut out = self.clusters.clone();
        out.sort_by_key(canonical_cluster_sort_key);
        out
    }

    /// Summarizes 1-D Tumor/Normal primary read depth across `[locus_start, locus_end]`.
    ///
    /// Scales deterministically by `(spans_seen / spans_retained)` per sample whenever the
    /// `<= 8,192`-span reservoir downsampled an ultra-deep tile.
    #[must_use]
    pub fn summarize_locus(
        &self,
        locus_start: Pos1,
        locus_end: Pos1,
        min_flank_bp: u32,
    ) -> LocusSpanSummary {
        let (mut summary, retained_t, retained_n) = summarize_locus_spans_with_totals(
            self.read_spans.values(),
            locus_start,
            locus_end,
            min_flank_bp,
        );

        Self::scale_sample_span_counts(
            &mut summary.tumor,
            self.stats.primary_spans_seen_tumor,
            retained_t,
        );
        Self::scale_sample_span_counts(
            &mut summary.normal,
            self.stats.primary_spans_seen_normal,
            retained_n,
        );
        summary
    }

    #[inline]
    fn scale_sample_span_counts(counts: &mut SampleSpanCounts, seen: u64, retained: u64) {
        if retained == 0 || seen <= retained {
            return;
        }
        let scale_u32 = |v: u32| -> u32 {
            let num = u64::from(v)
                .saturating_mul(seen)
                .saturating_add(retained / 2);
            u32::try_from(num / retained).unwrap_or(u32::MAX)
        };
        counts.overlapping = scale_u32(counts.overlapping);
        counts.overlapping_fwd = scale_u32(counts.overlapping_fwd);
        counts.overlapping_rev = scale_u32(counts.overlapping_rev);
        counts.spanning = scale_u32(counts.spanning);
        counts.spanning_fwd = scale_u32(counts.spanning_fwd);
        counts.spanning_rev = scale_u32(counts.spanning_rev);
        counts.overlapping_mapq_sum = counts
            .overlapping_mapq_sum
            .saturating_mul(seen)
            .saturating_add(retained / 2)
            / retained;
    }

    /// Attempts to free up to `needed_bytes` by evicting lowest-priority POA payloads from
    /// clusters holding `> 2` POA reads, pre-checking total reclaimable bytes before mutating
    /// any donor so failed insertions never drain healthy clusters.
    fn try_reclaim_poa_bytes(&mut self, needed_bytes: usize) -> bool {
        self.try_reclaim_poa_bytes_for(needed_bytes, None)
    }

    fn try_reclaim_poa_bytes_for(
        &mut self,
        needed_bytes: usize,
        target_guard: Option<(usize, PoaReservoirKey)>,
    ) -> bool {
        if needed_bytes > self.config.max_tile_bytes {
            return false;
        }
        let total_needed = self.used_tile_bytes.saturating_add(needed_bytes);
        if total_needed <= self.config.max_tile_bytes {
            return true;
        }
        let deficit = total_needed - self.config.max_tile_bytes;
        let mut reclaimable = 0usize;
        for (idx, cl) in self.clusters.iter().enumerate() {
            if cl.poa_reads.len() <= 2 {
                continue;
            }
            for (k, entry) in cl.poa_reads.iter().skip(2) {
                if let Some((t_idx, incoming_k)) = target_guard {
                    if idx == t_idx && *k <= incoming_k {
                        continue;
                    }
                }
                reclaimable = reclaimable.saturating_add(entry.payload.byte_footprint());
                if reclaimable >= deficit {
                    break;
                }
            }
            if reclaimable >= deficit {
                break;
            }
        }
        if reclaimable < deficit {
            return false;
        }

        while self.used_tile_bytes.saturating_add(needed_bytes) > self.config.max_tile_bytes {
            let mut donor_idx: Option<usize> = None;
            let mut donor_max_len = 2usize;
            for (idx, cl) in self.clusters.iter().enumerate() {
                if cl.poa_reads.len() <= donor_max_len {
                    continue;
                }
                if let Some((t_idx, incoming_k)) = target_guard {
                    if idx == t_idx
                        && cl
                            .poa_reads
                            .last_key_value()
                            .is_none_or(|(lk, _)| incoming_k >= *lk)
                    {
                        continue;
                    }
                }
                donor_max_len = cl.poa_reads.len();
                donor_idx = Some(idx);
            }
            let Some(d_idx) = donor_idx else {
                return false;
            };
            let Some(donor) = self.clusters.get_mut(d_idx) else {
                return false;
            };
            let Some((_, evicted)) = donor.poa_reads.pop_last() else {
                return false;
            };
            let freed = evicted.payload.byte_footprint();
            donor.poa_bytes = donor.poa_bytes.saturating_sub(freed);
            self.used_tile_bytes = self.used_tile_bytes.saturating_sub(freed);
            self.stats.byte_cap_evictions_or_skips =
                self.stats.byte_cap_evictions_or_skips.saturating_add(1);
        }
        true
    }

    fn record_primary_span(&mut self, qname_hash: u64, span: LongReadSpan) {
        match span.color {
            SampleColor::Tumor => {
                self.stats.primary_spans_seen_tumor =
                    self.stats.primary_spans_seen_tumor.saturating_add(1);
            }
            SampleColor::Normal => {
                self.stats.primary_spans_seen_normal =
                    self.stats.primary_spans_seen_normal.saturating_add(1);
            }
        }

        let key = SpanReservoirKey::compute(self.config.reservoir_seed, qname_hash, &span);
        if self.read_spans.contains_key(&key) {
            return;
        }

        if self.read_spans.len() < self.config.max_spans {
            if self.try_reclaim_poa_bytes(SPAN_RESERVOIR_ENTRY_BYTES) {
                self.read_spans.insert(key, span);
                self.used_tile_bytes = self
                    .used_tile_bytes
                    .saturating_add(SPAN_RESERVOIR_ENTRY_BYTES);
            } else {
                self.stats.byte_cap_evictions_or_skips =
                    self.stats.byte_cap_evictions_or_skips.saturating_add(1);
            }
        } else {
            self.stats.span_cap_evictions_or_skips =
                self.stats.span_cap_evictions_or_skips.saturating_add(1);
            if self
                .read_spans
                .last_key_value()
                .is_some_and(|(lk, _)| key < *lk)
            {
                self.read_spans.pop_last();
                self.read_spans.insert(key, span);
            }
        }
    }

    fn ingest_sv_observation(&mut self, obs: LongReadSvObs) {
        self.stats.sv_obs_seen = self.stats.sv_obs_seen.saturating_add(1);

        let trf_intervals = self
            .sv_tracks
            .as_deref()
            .and_then(|t| t.trf_intervals_for_chr(&self.chr));
        let c_idx = match find_best_matching_cluster(
            &self.clusters,
            &obs,
            self.config.cluster_pos_tol_bp,
            self.config.cluster_min_len_ratio,
            trf_intervals,
        ) {
            Some(existing) => existing,
            None => {
                if self.clusters.len() >= self.config.max_clusters {
                    self.stats.sv_obs_dropped_cluster_cap =
                        self.stats.sv_obs_dropped_cluster_cap.saturating_add(1);
                    return;
                }
                let cap = self.clusters.capacity();
                let extra_slots = if self.clusters.len() == cap {
                    let next_cap = cap.max(4).saturating_mul(2).min(self.config.max_clusters);
                    next_cap.saturating_sub(cap)
                } else {
                    0
                };
                let extra_vec_bytes =
                    extra_slots.saturating_mul(std::mem::size_of::<LongReadCluster>());
                let init_need = extra_vec_bytes.saturating_add(DEDUP_QNAME_ENTRY_BYTES);
                if !self.try_reclaim_poa_bytes(init_need) {
                    self.stats.byte_cap_evictions_or_skips =
                        self.stats.byte_cap_evictions_or_skips.saturating_add(1);
                    return;
                }
                if extra_slots > 0 {
                    self.clusters.reserve_exact(extra_slots);
                    let actual_extra_vec_bytes = self
                        .clusters
                        .capacity()
                        .saturating_sub(cap)
                        .saturating_mul(std::mem::size_of::<LongReadCluster>());
                    self.used_tile_bytes =
                        self.used_tile_bytes.saturating_add(actual_extra_vec_bytes);
                }
                self.clusters.push(LongReadCluster::new_from_obs(&obs));
                self.clusters.len() - 1
            }
        };

        let high_q_x1000 = u32::from(self.config.high_qual_threshold).saturating_mul(1_000);
        let mut meta = DedupObsMeta {
            is_rev: obs.is_rev,
            is_high_qual: obs.mean_qual_x1000 >= high_q_x1000,
            mapq: obs.mapq,
            recorded_hp: 0,
            recorded_ps: false,
            mean_qual_x1000: obs.mean_qual_x1000,
            min_dist_from_read_end: obs.min_dist_from_read_end,
        };

        let already_seen_qname = self.clusters.get(c_idx).is_some_and(|cl| match obs.color {
            SampleColor::Tumor => cl.tumor_seen.contains_key(&obs.qname_hash),
            SampleColor::Normal => cl.normal_seen.contains_key(&obs.qname_hash),
        });

        if !already_seen_qname && !self.try_reclaim_poa_bytes(DEDUP_QNAME_ENTRY_BYTES) {
            self.stats.byte_cap_evictions_or_skips =
                self.stats.byte_cap_evictions_or_skips.saturating_add(1);
            return;
        }

        if let Some(cl) = self.clusters.get_mut(c_idx) {
            let (seen_map, stats_ref, plat_slot) = match obs.color {
                SampleColor::Tumor => (
                    &mut cl.tumor_seen,
                    &mut cl.tumor_stats,
                    &mut cl.tumor_plat_counts,
                ),
                SampleColor::Normal => (
                    &mut cl.normal_seen,
                    &mut cl.normal_stats,
                    &mut cl.normal_plat_counts,
                ),
            };
            match seen_map.entry(obs.qname_hash) {
                std::collections::btree_map::Entry::Vacant(vac) => {
                    LongReadCluster::add_meta_to_stats(stats_ref, &meta);
                    if let Some(tag) = obs.platform {
                        let pc = plat_slot.get_or_insert_with(Box::default);
                        let idx = tag.idx();
                        if let Some(v) = pc.vd.get_mut(idx) {
                            *v = v.saturating_add(1);
                        }
                        if let Some(m) = pc.alt_mq_sum.get_mut(idx) {
                            *m = m.saturating_add(u64::from(obs.mapq));
                        }
                    }
                    LongReadCluster::record_phasing_once(
                        stats_ref,
                        &mut meta.recorded_hp,
                        &mut meta.recorded_ps,
                        obs.hp,
                        obs.ps,
                    );
                    vac.insert(meta);
                    self.used_tile_bytes =
                        self.used_tile_bytes.saturating_add(DEDUP_QNAME_ENTRY_BYTES);
                    cl.update_centroid(&obs);
                }
                std::collections::btree_map::Entry::Occupied(mut occ) => {
                    let mut cur_hp = occ.get().recorded_hp;
                    let mut cur_ps = occ.get().recorded_ps;
                    LongReadCluster::record_phasing_once(
                        stats_ref,
                        &mut cur_hp,
                        &mut cur_ps,
                        obs.hp,
                        obs.ps,
                    );
                    if meta.rank_key() > occ.get().rank_key() {
                        LongReadCluster::sub_meta_from_stats(stats_ref, occ.get());
                        LongReadCluster::add_meta_to_stats(stats_ref, &meta);
                        meta.recorded_hp = cur_hp;
                        meta.recorded_ps = cur_ps;
                        occ.insert(meta);
                    } else {
                        occ.get_mut().recorded_hp = cur_hp;
                        occ.get_mut().recorded_ps = cur_ps;
                    }
                }
            }
        }

        // Now handle per-cluster `<= 24` POA sequence reservoir within `max_tile_bytes`.
        let min_full_flank = u16::try_from(self.config.flank_bp / 2).unwrap_or(125);
        let key = PoaReservoirKey::compute(self.config.reservoir_seed, &obs, min_full_flank);
        let new_bytes = obs.payload.byte_footprint();

        let (existing_dup_k, poa_len, qualifies_tail_replace) = match self.clusters.get(c_idx) {
            Some(cl) => {
                let dup = cl
                    .poa_reads
                    .iter()
                    .find(|(_, e)| e.color == obs.color && e.qname_hash == obs.qname_hash)
                    .map(|(k, _)| *k);
                let tail_replace = cl.poa_reads.len() >= MAX_POA_CLUSTER_READS
                    && cl
                        .poa_reads
                        .last_key_value()
                        .is_some_and(|(lk, _)| key < *lk);
                (dup, cl.poa_reads.len(), tail_replace)
            }
            None => return,
        };

        if let Some(old_k) = existing_dup_k {
            if key >= old_k {
                return;
            }
            let displaced = self.clusters.get_mut(c_idx).and_then(|cl| {
                let removed = cl.poa_reads.remove(&old_k)?;
                let freed = removed.payload.byte_footprint();
                cl.poa_bytes = cl.poa_bytes.saturating_sub(freed);
                self.used_tile_bytes = self.used_tile_bytes.saturating_sub(freed);
                Some((old_k, removed, freed))
            });
            if !self.try_reclaim_poa_bytes_for(new_bytes, Some((c_idx, key))) {
                if let (Some(cl), Some((rk, rentry, rbytes))) =
                    (self.clusters.get_mut(c_idx), displaced)
                {
                    cl.poa_reads.insert(rk, rentry);
                    cl.poa_bytes = cl.poa_bytes.saturating_add(rbytes);
                    self.used_tile_bytes = self.used_tile_bytes.saturating_add(rbytes);
                }
                self.stats.byte_cap_evictions_or_skips =
                    self.stats.byte_cap_evictions_or_skips.saturating_add(1);
                return;
            }
            if let Some(cl) = self.clusters.get_mut(c_idx) {
                cl.poa_reads.insert(
                    key,
                    RetainedPoaEntry {
                        color: obs.color,
                        left_flank_bp: obs.left_flank_bp,
                        right_flank_bp: obs.right_flank_bp,
                        qname_hash: obs.qname_hash,
                        sv_len: obs.sv_len,
                        payload: obs.payload,
                    },
                );
                cl.poa_bytes = cl.poa_bytes.saturating_add(new_bytes);
                self.used_tile_bytes = self.used_tile_bytes.saturating_add(new_bytes);
            }
            return;
        }

        if poa_len < MAX_POA_CLUSTER_READS {
            if !self.try_reclaim_poa_bytes_for(new_bytes, Some((c_idx, key))) {
                self.stats.byte_cap_evictions_or_skips =
                    self.stats.byte_cap_evictions_or_skips.saturating_add(1);
                return;
            }
            if let Some(cl) = self.clusters.get_mut(c_idx) {
                cl.poa_reads.insert(
                    key,
                    RetainedPoaEntry {
                        color: obs.color,
                        left_flank_bp: obs.left_flank_bp,
                        right_flank_bp: obs.right_flank_bp,
                        qname_hash: obs.qname_hash,
                        sv_len: obs.sv_len,
                        payload: obs.payload,
                    },
                );
                cl.poa_bytes = cl.poa_bytes.saturating_add(new_bytes);
                self.used_tile_bytes = self.used_tile_bytes.saturating_add(new_bytes);
            }
        } else if qualifies_tail_replace {
            let displaced = self.clusters.get_mut(c_idx).and_then(|cl| {
                let (ev_k, ev_entry) = cl.poa_reads.pop_last()?;
                let freed = ev_entry.payload.byte_footprint();
                cl.poa_bytes = cl.poa_bytes.saturating_sub(freed);
                self.used_tile_bytes = self.used_tile_bytes.saturating_sub(freed);
                Some((ev_k, ev_entry, freed))
            });
            if !self.try_reclaim_poa_bytes_for(new_bytes, Some((c_idx, key))) {
                if let (Some(cl), Some((rk, rentry, rbytes))) =
                    (self.clusters.get_mut(c_idx), displaced)
                {
                    cl.poa_reads.insert(rk, rentry);
                    cl.poa_bytes = cl.poa_bytes.saturating_add(rbytes);
                    self.used_tile_bytes = self.used_tile_bytes.saturating_add(rbytes);
                }
                self.stats.byte_cap_evictions_or_skips =
                    self.stats.byte_cap_evictions_or_skips.saturating_add(1);
                return;
            }
            if let Some(cl) = self.clusters.get_mut(c_idx) {
                cl.poa_reads.insert(
                    key,
                    RetainedPoaEntry {
                        color: obs.color,
                        left_flank_bp: obs.left_flank_bp,
                        right_flank_bp: obs.right_flank_bp,
                        qname_hash: obs.qname_hash,
                        sv_len: obs.sv_len,
                        payload: obs.payload,
                    },
                );
                cl.poa_bytes = cl.poa_bytes.saturating_add(new_bytes);
                self.used_tile_bytes = self.used_tile_bytes.saturating_add(new_bytes);
            }
        }
    }

    /// Observes a single decoded [`SamRecord`] on `self.chr()`.
    pub fn observe_sam_record(
        &mut self,
        record: &SamRecord,
        color: SampleColor,
    ) -> LongReadObserveOutcome {
        if record.reference_name.as_deref() != Some(self.chr.as_str()) {
            self.stats.records_observed = self.stats.records_observed.saturating_add(1);
            self.stats.records_filtered_or_outside =
                self.stats.records_filtered_or_outside.saturating_add(1);
            return LongReadObserveOutcome::OutsideTile;
        }
        let Some(pos) = record.alignment_start else {
            self.stats.records_observed = self.stats.records_observed.saturating_add(1);
            self.stats.records_filtered_or_outside =
                self.stats.records_filtered_or_outside.saturating_add(1);
            return LongReadObserveOutcome::RejectedInvalidRecord;
        };
        let qual = if record.quality_scores.is_empty()
            || (record.sequence.len() != 1 && record.quality_scores.as_slice() == b"*")
        {
            QualSlice::Phred33(&[])
        } else {
            QualSlice::Phred33(&record.quality_scores)
        };
        let mapq = if (record.flags & 0x0004) != 0 {
            0
        } else {
            record.mapping_quality.unwrap_or(255)
        };
        let hp = match record.hp {
            Some(1) => 1u8,
            Some(2) => 2u8,
            _ => 0u8,
        };
        let ps = record.ps.unwrap_or(0);
        self.observe_long_read_inner(
            BorrowedLongRead {
                qname: &record.name,
                flags: record.flags,
                pos,
                mapq,
                cigar: &record.cigar,
                seq: &record.sequence,
                qual,
                color,
            },
            hp,
            ps,
            record.platform,
        )
    }

    /// Observes a borrowed long read, recording its 1-D primary alignment span in `read_spans`
    /// and clustering any inline `>= min_sv_bp` coalesced CIGAR insertions/deletions overlapping
    /// `[tile_start, tile_end]` (with `cluster_pos_tol_bp` seam margin).
    pub fn observe_long_read(&mut self, read: BorrowedLongRead<'_>) -> LongReadObserveOutcome {
        self.observe_long_read_inner(read, 0, 0, None)
    }

    fn observe_long_read_inner(
        &mut self,
        read: BorrowedLongRead<'_>,
        hp: u8,
        ps: u32,
        platform: Option<crate::hybrid::PlatformTag>,
    ) -> LongReadObserveOutcome {
        self.stats.records_observed = self.stats.records_observed.saturating_add(1);

        let reject_mask = if self.config.reject_dup {
            REJECT_UNMAPPED_NONPRIMARY_QC_MASK | SAM_FLAG_DUP
        } else {
            REJECT_UNMAPPED_NONPRIMARY_QC_MASK
        };
        if (read.flags & reject_mask) != 0 {
            self.stats.records_filtered_or_outside =
                self.stats.records_filtered_or_outside.saturating_add(1);
            return LongReadObserveOutcome::FilteredFlagsOrUnmapped;
        }
        let is_supplementary = (read.flags & 0x0800) != 0;
        if is_supplementary && !self.config.allow_supplementary_cigar {
            self.stats.records_filtered_or_outside =
                self.stats.records_filtered_or_outside.saturating_add(1);
            return LongReadObserveOutcome::FilteredFlagsOrUnmapped;
        }
        if read.mapq < self.config.min_mapq {
            self.stats.records_filtered_or_outside =
                self.stats.records_filtered_or_outside.saturating_add(1);
            return LongReadObserveOutcome::FilteredLowMapq;
        }
        if read.seq.is_empty()
            || read.seq == b"*"
            || (!read.qual.is_empty() && read.qual.len() != read.seq.len())
        {
            self.stats.records_filtered_or_outside =
                self.stats.records_filtered_or_outside.saturating_add(1);
            return LongReadObserveOutcome::RejectedInvalidRecord;
        }
        let Some(bounds) = validate_long_read_cigar(read.pos, read.cigar, read.seq.len()) else {
            self.stats.records_filtered_or_outside =
                self.stats.records_filtered_or_outside.saturating_add(1);
            return LongReadObserveOutcome::RejectedInvalidRecord;
        };

        if bounds.aln_end < self.tile_start || read.pos > self.tile_end {
            self.stats.records_filtered_or_outside =
                self.stats.records_filtered_or_outside.saturating_add(1);
            return LongReadObserveOutcome::OutsideTile;
        }

        if !is_supplementary {
            let qname_hash = hash_qname(read.qname);
            self.record_primary_span(
                qname_hash,
                LongReadSpan {
                    start: read.pos,
                    end: bounds.aln_end,
                    color: read.color,
                    is_rev: (read.flags & 0x0010) != 0,
                    mapq: read.mapq,
                },
            );
        }

        let obs_list = extract_long_read_sv_obs_phased(
            &read,
            self.config.min_sv_bp,
            self.config.max_coalesce_gap_bp,
            self.config.flank_bp,
            hp,
            ps,
            platform,
        );

        let raw_capture_lo = self
            .tile_start
            .0
            .saturating_sub(self.config.cluster_pos_tol_bp)
            .max(1);
        let raw_capture_hi = self
            .tile_end
            .0
            .saturating_add(self.config.cluster_pos_tol_bp);
        let (capture_lo, capture_hi) = self
            .sv_tracks
            .as_deref()
            .and_then(|t| t.trf_intervals_for_chr(&self.chr))
            .map_or((raw_capture_lo, raw_capture_hi), |trf| {
                crate::sv_tracks::expand_capture_bounds_for_trf(trf, raw_capture_lo, raw_capture_hi)
            });

        let mut sv_events_recorded = 0u32;
        for obs in obs_list {
            if obs.end_pos.0 < capture_lo || obs.pos.0 > capture_hi {
                continue;
            }
            self.ingest_sv_observation(obs);
            sv_events_recorded = sv_events_recorded.saturating_add(1);
        }

        LongReadObserveOutcome::Accepted { sv_events_recorded }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[derive(Clone, Copy, Debug)]
    struct VerbatimReadWindow {
        qname: &'static str,
        flag: u16,
        read_pos1: u32,
        read_end1: u32,
        mapq: u8,
        window_cigar: &'static str,
        sum_ins_ge20: u32,
        sum_del_ge20: u32,
        seq_window: &'static [u8],
        qual_window: &'static [u8],
    }

    #[derive(Clone, Copy, Debug)]
    struct VerbatimSvCluster {
        id: &'static str,
        chrom: &'static str,
        pos1: u32,
        end1: u32,
        svtype: &'static str,
        truth_svlen: u32,
        flank_bp: usize,
        ref_left_anchor_250bp: &'static [u8],
        ref_right_anchor_250bp: &'static [u8],
        ref_window_seq: Option<&'static [u8]>,
        expected_head60: &'static [u8],
        expected_tail60: &'static [u8],
        reads: &'static [VerbatimReadWindow],
    }

    const ONT_INS200_READS: &[VerbatimReadWindow] = &[
    VerbatimReadWindow {
        qname: "064ffe14-995d-4989-a25b-64ed7abd0d5a",
        flag: 16,
        read_pos1: 14991090,
        read_end1: 15031821,
        mapq: 60,
        window_cigar: "174M2I77M200I250M",
        sum_ins_ge20: 200,
        sum_del_ge20: 0,
        seq_window: b"ACTACCTTCCCCTTCTATGTGTGTACACTCTGGAAGGCGCTCGGAGGATCACCACATTCCCTTTCTATGTGTGTACACTCTGGAAGGCGCTCGGAGGATCACCACATTCCCTTTCTATGTGTATACACTCTGGAAGGCGCTCGGAGGATCACCACATTCCCTTTCTATGTGTATACACTCTGGAAGGCGCTCGGAGGATCACCACATTCCCTTTCTATGTGTGTACACTCTGGAAGGCGCTCGGAGGATCACCACATTCCCTTTCTATGTGTGTACACTCTGGAAGGCGCTCGGAGGGTCACTACATTCCCTTTCTATGTGTGTACACTCTGGAAGGCACTCAGAGGATCACCACATTCCCTTTCTATGTGTATACACTCTGGAAGGTGTTCAGAGGTTCACCACATTCCCTTTCTATGTGTATACACTCTGGAAGGCGGTTGGAGGTTCACTACATTCCCTTTCTATGTGTATACACTCTGGAAGGCGCACGGAGGATCACCACATTCCCTTTCTATGTGTGTACACTCTGGAAGGCGTTCAGAGGTTCACCACATTCCCTTTCTATGTGTATACACTCTGGAAGGTGGTTGGAGGTTCACCACATTCCCTTTCTATGTGTATACACTCTGGAAGGCGGTTGGAGGTTCACCACATTCCCTTTCTATGTGTATACACTCTGGAAGGCGCTCGGAGGATCACC",
        qual_window: b"SSQLLSMSSI+*:;?DMLSSJMGJHJJMSOOKMOJSRMJP7(&&&&(1?DEFFSSKLPSNSRLJNOSSSSSQSLSESSNQRSSJOSSSSSSPSMMSRLOLSSISSJMSRSONGINNSQSOSJOLSOJLSSSSQSNNOHSSSJILJSQPSMNLKSNLPMPSMSSMPNSMSOLSSSSKSMSOSKNSSKOSIIEGJESLNINNJMSSKKSROPLLSOSNSSSMSMSSSQSSSLMSNSSLSILSKPKISSQJKNNLNSPNSMSSQSLSISSOSQSRMNJMSSSSPSSKNSSQSSSRSSSSSPSNLOSJNIPPSSSMSPOLSQSRJLSSSPJMSSSSNSSSSSSSQNSMSSSJMRSSSMLSSOLNHSSLOSKMSSSSMIJMMIKSSLKHJGGBLJKMSSSSNSSSORQLSSPOSSNSRSKNSPSOQKDBDIFGINLLSNNLMIHGJHOOOSSSSOKMOQSSMPPPSOSKKMLQJJJEFEEJCEDSOSMLSSMKIIHKNRLOSRSSSOOLMNQSRSRSRSKNKLGKKIDEEKSJSQOJH)))))QMNSMPSSIOSOSFSNSSSMSSSSPOISOOKNKLHFGLIRKMSLMHJJKKQMMSPNSSSKNNSJSSMPORSSNLMMELSOSPKLSGLQJNSRSOSNOLNPKNRKMOMRNLMNQORSSLPNOPNSOONKSSSPLNMPSONIMFGNQSDSNLOKSDC:CDSFFEEFS",
    },
    VerbatimReadWindow {
        qname: "bc410f3c-4c42-4b2c-b863-26bf8b78fe54",
        flag: 0,
        read_pos1: 14994752,
        read_end1: 15036414,
        mapq: 60,
        window_cigar: "174M2I77M200I250M",
        sum_ins_ge20: 200,
        sum_del_ge20: 0,
        seq_window: b"ACTACCTTCCCCTTCTATGTGTGTACACTCTGGAAGGCGCTCGGAGGATCACCACATTCCCTTTCTATGTGTGTACACTCTGGAAGGCGCTCGGAGGATCACCACATTCCCTTTCTATGTGTATACACTCTGGAAGGCGCTCGGAGGATCACCACATTCCCTTTCTATGTGTATACACTCTGGAAGGCGCTCGGAGGATCACCACATTCCCTTTCTATGTGTGTACACTCTGGAAGGCGCTCGGAGGATCACCACATTCCCTTTCTATGTGTGTACACTCTGGAAGGCGCTCGGAGGGTCACTACATTCCCTTTCTATGTGTGTACACTCTGGAAGGCACTCAGAGGATCACCACATTCCCTTTCTATGTGTATACACTCTGGAAGGTGTTCAGAGGTTCACCACATTCCCTTTCTATGTGTATACACTCTGGAAGGCGGTTGGAGGTTCACTACATTCCCTTTCTATGTGTATACACTCTGGAAGGCGCACGGAGGATCACCACATTCCCTTTCTATGTGTGTACACTCTGGAAGGCGTTCAGAGGTTCACCACATTCCCTTTCTATGTGTATACACTCTGGAAGGTGGTTGGAGGTTCACCACATTCCCTTTCTATGTGTATACACTCTGGAAGGCGGTTGGAGGTTCACCACATTCCCTTTCTATGTGTATACACTCTGGAAGGCGCTCGGAGGATCACC",
        qual_window: b"DCB???=<;;;DKO@ALNHFIH@GLICSSOMSID:D=;5-----/0BCEGAEC@@ADHHKDCHHHIGJILNMCIFGMJPSMSG;?DKSJIGCBCDCCDDCABB>>>@@?@?@CCDDBCDEJFA=::<IIKLRNNMIJJHHGFF>AGIISJIIG?:>AABEHLLMKNGNJIJHA@::;IKGG==CHHII-----@@APMSSMHEA@DDFFGGIFJMOJJKILOHSMMNPNSNPHDFJHFFBA<==>?FGHHFFD==>DEGGEGKIKJFEEELGCIIKCHSSPPIBELMOPDD<=<==BBBBBB@@@@ABDEBBGIQSHILHKHCIPNJIMKPEEJHGEG9999;GHHMLHEBB@:::BACECCEFGGDEDDGEFCBAAIE@DGGIFHHAB?@AFEEDEFELMGGEEEFED@@?<;B>62/>JOINHGGJNHKPJQMSQSPHEEFEECEGDD:76544444678:;<<<=>>>>><;<=EGGHG<A@DDE?77778AEKJLHHFD>>@HD=?2/4B=JJGGJNSFHMJHII5EJLKSRSSLKSPJHFFGHFA;87777777;;;>>>>=?@ABBDB?@AHOKGHGA?>?:9888===@CJHJ?<;;:::7:@?@DFFGEDBA@@A>=>?FFLMSK@DHIJGFEB@=46:>?B>99999999;::>?@@>>??BBBBCFGKJKMOJ?BDKKF?C>==>?GEA@DCE",
    },
    VerbatimReadWindow {
        qname: "9d8a90a1-dcf0-4195-864c-cd22e5a6c3e6",
        flag: 0,
        read_pos1: 14996026,
        read_end1: 15036308,
        mapq: 60,
        window_cigar: "174M2I77M200I250M",
        sum_ins_ge20: 200,
        sum_del_ge20: 0,
        seq_window: b"ACTTCCTTCCCCTTCTATGTGTGTACACTCTGGAAGGCGCTCGGAGGATCACCACATTCCCTTTCTATGTGTGTACACTCTGGAAGGCGCTCGGAGGATCACCACATTCCCTTTCTATGTGTATACACTCTGGAAGGCGCTCGGAGGATCACCACATTCCCTTTCTATGTGTATACACTCTGGAAGGCGCTCGGAGGATCACCACATTCCCTTTCTATGTGTGTACACTCTGGAAGGCGCTCGGAGGATCACCACATTCCCTTTCTATGTGTGTACACTCTGGAAGGCGCTCGGAGGGTCACTACATTCCCTTTCTATGTGTGTACACTCTGGAAGGCACTCAGAGGATCACCACATTCCCTTTCTATGTGTATACACTCTGGAAGGTGTTCAGAGGTTCACCACATTCCCTTTCTATGTGTATACACTCTGGAAGGCGGTTGGAGGTTCACTACATTCCCTTTCTATGTGTATACACTCTGGAAGGCGCACGGAGGATCACCACATTCCCTTTCTATGTGTGTACACTCTGGAAGGCGTTCAGAGGTTCACCACATTCCCTTTCTATGTGTATACACTCTGGAAGGTGGTTGGAGGTTCACCACATTCCCTTTCTATGTGTATACACTCTGGAAGGCGGTTGGAGGTTCACCACATTCCCTTTCTATGTGTATACACTCTGGAAGGCGCTCGGAGGATCACC",
        qual_window: b">>3,((--BBG7GS88EDDEFMMLIICFHJJEJJKKOLSMLA?@@AMMMIFFFDEEEFFFIKNJIQIMJIILOMKNLKJJKHEKHILNKIKBBFFFGLKLDMHHFEDCAE??KSKLECDDISGEEDBCD=FDFHJKLK>>D;CEFJNNPQEEECBB>AAADEKMMKEDDEGH>=<<<GGGJIILINMS???<>AA@BBDCCDCBBBBBAB@?6<JMFHJGKKHNGEFHFLHIAGEGLIIJGC?>>?BHHJCBC@@@@@@BCCKL>PGNMKLLGJIJNLHMNLIKHJLH55555FFCCAA@AA>>>>>ECHMOLJIIEGIHSKJSSFCIMLJSHHIHMP?>>==FHFGHGNEGHA@ACECFCCMIGHEDEEFGA@===AAIKKMKIOSBAABBECCDEHHOFKIHDCCDEHFFJIHH@BAAFE@><<=?ACGGCGADSI<:966666<ACACD=<<;<AAC@@GJSNFFCEEGEB?ACFHJLIIIHIKJ@;8888:BDCCC?@AABCBAA@DFNQSQFFGFNSIMGFFFGNLLSFLNLKJKHGEEBBCEEJEEFDDA;????>FGKJIGHGDCB=::;CDGIHJHDBC::999=>>>BABBABAAA=9<==<;DFHGCIHILHG@><?DDJKHAEFNQL43333@@>?=?@>>==;8778:?BEHGGDCB@@??<;;<>?DCC@CBGLIHDE55555IJHF>BC",
    },
    VerbatimReadWindow {
        qname: "1980d48c-91ba-43cd-ae19-6df4aea0dd31",
        flag: 16,
        read_pos1: 15000762,
        read_end1: 15044489,
        mapq: 60,
        window_cigar: "174M2I77M200I250M",
        sum_ins_ge20: 200,
        sum_del_ge20: 0,
        seq_window: b"ACTACCTTCCCCTTCTATGTGTGTACACTCTGGAAGGCGCTCGGAGGATCACCACATTCCCTTTCTATGTGTGTACACTCTGGAAGGCGCTCGGAGGATCACCACATTCCCTTTCTATGTGTATACACTCTGGAAGGCGCTCGGAGGATCACCACATTCCCTTTCTATGTGTATACACTCTGGAAGGCGCTCGGAGGATCACCACATTCCCTTTCTATGTGTGTACACTCTGGAAGGCGCTCGGAGGATCACCACATTCCCTTTCTATGTGTGTACACTCTGGAAGGCGCTCGGAGGGTCACTACATTCCCTTTCTATGTGTGTACACTCTGGAAGGCACTCAGAGGATCACCACATTCCCTTTCTATGTGTATACACTCTGGAAGGTGTTCAGAGGTTCACCACATTCCCTTTCTATGTGTATACACTCTGGAAGGCGGTTGGAGGTTCACTACATTCCCTTTCTATGTGTATACACTCTGGAAGGCGCACGGAGGATCACCACATTCCCTTTCTATGTGTGTACACTCTGGAAGGCGTTCAGAGGTTCACCACATTCCCTTTCTATGTGTATACACTCTGGAAGGTGGTTGGAGGTTCACCACATTCCCTTTCTATGTGTATACACTCTGGAAGGCGGTTGGAGGTTCACCACATTCCCTTTCTATGTGTATACACTCTGGAAGGCGCTCGGAGGATCACC",
        qual_window: b"SPSLLRMSSSNLMJLQSSSSLRHISOIOMSSSJSPLSCHSHISIC@SKKSHNSISMKIMSMSIQ?SSPSSSRSLSQNSSLLISSSSGHQJKLSRSKMSSMSKSJSSSKNSRLGQHNSSFHSHGHHSSSSIJIQPIHSBSMJNJKKONILNNJSSPSSQSSPMKPLKSSFFMBPIP?SSMLISSSKJSHSSSMOSSPSMRSIHQSSMLNSLJLHMDPJPSNSQSNFC@@@ADGHMMHSSSSSHD:GCA@=<<<CHSSOSMRJNSLSIKLSNSQSGL?HLJKLPMSJLIEJLLSSSSOQMSSSKKIISMPMSMSQSLRSSSOJQHHKOSSJNSMOSSOMSJMQMIFRMSJISSMLJSNSPMQLJONLOJNSPKSSSSKLNJLNSQ)))))SMMSSOOPSSSSSMJNPSSSOSMSSSPNJJSLSSSMLSIHSSNSSSQJSSJMJHSSJMJPLPSPNSSSLSMSSMMRMPSSSOMJOMPSSSSSPSLLSSSPSSLPJJSPOKKIILMKLSSSSSSJJKRLSSSPSSSLMMSSSSKSSSSSNP33334<FF<OSSQSNSSLSSSSSKPNKPSSSSJPSMLLISKOJSSSPKLKQSNPSSSSSSSSSSSSSOSPSSJSNSLNSNSSSQSILSSKSRSSSSSLSNSRSSMSKLJMJSJJSJNKSSSSJLSSQSSLSNSSSSSSSSOOLKSSFKNIKSSGSISLSNSPSOP",
    },
    VerbatimReadWindow {
        qname: "dbea930f-69f3-49c0-8e17-0ee820a33f69",
        flag: 0,
        read_pos1: 15000903,
        read_end1: 15046180,
        mapq: 60,
        window_cigar: "174M2I77M200I250M",
        sum_ins_ge20: 200,
        sum_del_ge20: 0,
        seq_window: b"ACTACCTTCCCCTTCTATGTGTGTACACTCTGGAAGGCGCTCGGAGGATCACCACATTCCCTTTCTATGTGTGTACACTCTGGAAGGCGCTCGGAGGATCACCACATTCCCTTTCTATGTGTATACACTCTGGAAGGCGCTCGGAGGATCACCACATTCCCTTTCTATGTGTATACACTCTGGAAGGCGCTCGGAGGATCACCACATTCCCTTTCTATGTGTGTACACTCTGGAAGGCGCTCGGAGGATCACCACATTCCCTTTCTATGTGTGTACACTCTGGAAGGCGCTCGGAGGGTCACTACATTCCCTTTCTATGTGTGTACACTCTGGAAGGCACTCAGAGGATCACCACATTCCCTTTCTATGTGTATACACTCTGGAAGGTGTTCAGAGGTTCACCACATTCCCTTTCTATGTGTATACACTCTGGAAGGCGGTTGGAGGTTCACTACATTCCCTTTCTATGTGTATACACTCTGGAAGGCGCACGGAGGATCACCACATTCCCTTTCTATGTGTGTACACTCTGGAAGGCGTTCAGAGGTTCACCACATTCCCTTTCTATGTGTATACACTCTGGAAGGTGGTTGGAGGTTCACCACATTCCCTTTCTATGTGTATACACTCTGGAAGGCGGTTGGAGGTTCACCACATTCCCTTTCTATGTGTATACACTCTGGAAGGCGCTCGGAGGATCACC",
        qual_window: b"SIF??A@AAAJ?LN??FJGGJKIQLFGGGKSLCGHSISJJJGFBHIFJEFFCC??=>>>@ABBFGKHNISSSPJGGFHLSQJCIHJNKEF;>????HIHFILIISIJJDGLOPKLGJGGKKSGGGFGPSPISDJKKOSSPSISJIOSSSIED>BBACDC?DDOSSSHSHJLS@?@?@SIJSNELJPQSIMSGEFFESMSSJJKIQNBLJFGGQSOSHKKRMKSSIGGISKNSRMSMRHJNHSHJMJKNHIIJSGSJKJKMIMSPIJNMNKNLNSPIKMHHKJOMIRMSSJRLSLJSSSSSSMIGHGKOMOSPKKMSKMKSSSSSMSSSLSSPSSLMMO98888PJSSLILIISMSKLSNQKLSIKOLIKLSSLSMIKQSSSSSPSSSSKIHFFEGGFSSSSOHSSKKHSQSKSSKSLHISLKSSOQOSSNSLISMJSSJE>88888IISSJLNHJIGRSJSJKSLSJSNSJKLKJLKLSONSSQNMQMI;8888:DHFEGEFPOIJKSJJOKSNMOMSOSSSMKMKIQSQSPGQOSSSOQMMHIGGHMKSRLKLLOOKPQFFONLNMMLLMSIHFFGOKSSMLKJPKECACCIIJJJKLHEKRMMJKKKGGGSSLSJMMOJJIMJJKSLONNELSOSJHDCCEFA?CKGKQLJLNIGJGIHGSSLKJKIIMSNPJMLMSMLNRIJKSSISKSSNKKHGSIEFF",
    },
    VerbatimReadWindow {
        qname: "6fbe36f2-d59f-4472-9627-c74f1b7819eb",
        flag: 0,
        read_pos1: 15001039,
        read_end1: 15037091,
        mapq: 60,
        window_cigar: "174M2I77M200I168M2D80M",
        sum_ins_ge20: 200,
        sum_del_ge20: 0,
        seq_window: b"ACTACCTTCCCCTTCTATGTGTGTACACTCTGGAAGGCGCTCGGAGGATCACCACATTCCCTTTCTATGTGTGTACACTCTGGAAGGCGCTCGGAGGATCACCACATTCCCTTTCTATGTGTATACACTCTGGAAGGCGCTCGGAGGATCACCACATTCCCTTTCTATGTGTATACACTCTGGAAGGCGCTCGGAGGATCACCACATTCCCTTTCTATGTGTGTACACTCTGGAAGGCGCTCGGAGGATCACCACATTCCCTTTCTATGTGTGTACACTCTGGAAGGCGCTCGGAGGGTCACTACATTCCCTTTCTATGTGTGTACACTCTGGAAGGCACTCAGAGGATCACCACATTCCCTTTCTATGTGTATACACTCTGGAAGGTGTTCAGAGGTTCACCACATTCCCTTTCTATGTGTATACACTCTGGAAGGCGGTTGGAGGTTCACTACATTCCCTTTCTATGTGTATACACTCTGGAAGGCGCACGGAGGATCACCACATTCCCTTTCTATGTGTGTACACTCTGGAAGGCGTTCAGAGGTTCACCACATTCCCTTTCTATGTGTATACACTCTGGAAGGTGGTTGGAGGTTCACCACATTCCCTTTCTATGTGTACACTCTGGAGGGCATTAGGAGGTTCACCACATTCCCTTTCTATGTGTATACACTCTGGAAGGCACTCGGAGGATCACC",
        qual_window: b">=;65557::I?IH>>=ABANIGKGFSPKKIIHBGIGN<B@?@BHHKJHKIIKEECSJE=7587-+-6<@FKFGFEBFLJQSKSOSSPK?;:?AEFSNSJGED::;DFFC<=AA?CHIIGIG><998:>@@8A;17AF?>@??BDDGGHQDAB;:<AA@?:9=>6@@AABCEA=;<<IISSPSSLKSSEFECDCDEFECB>><888:::;9::;;FEEKSSSGSDCSSSRIFGDED@A@=<;99757HGHGIF==ABBDF88HG8HFDDFLGIGA@CGMGSGD:?:??89999EEFH997545445578<>?DEGICEDEHSPJFFJMOSHSSGCSLF<=<=>AB@@@<<==>;;;===>99>?@IEFFIHH><:;<FGNLSGIGCG>::;;>>>=>>>?@BCAAABB@;@>A@EGIFKGIQB;::<>?><7333322100/('((3334333111122789<=@DEFIINGF?>=@BGIIFD46:<<;:33334BHEA87<><<=>>>?????@A?BDGNICFFKGFE@DFDE88>>;:::;@@====?@?><;:::9766229A====??<4113357:<=?12584111354=AGE<776666665532668>??BDEB@3331001+)(())+(('')),177899=?AA@=<;=;AADE@===C@98227;AEFEDB6542,,,,-346?@@@?>=",
    },
];
    const ONT_INS200: VerbatimSvCluster = VerbatimSvCluster {
    id: "ONT_INS200",
    chrom: "chr21",
    pos1: 15031103,
    end1: 15031103,
    svtype: "INS",
    truth_svlen: 200,
    flank_bp: 250,
    ref_left_anchor_250bp: b"ACTACCTTCCCCTTCTATGTGTGTACACTCTGGAAGGCGCTCGGAGGATCACCACATTCCCTTTCTATGTGTGTACACTCTGGAAGGCACTCAGAGGATCACCACATTCCCTTTCTATGTGTGTACACTCTGGAAGGTGTTCAGAGGTTCACCACATTCCCTTTCTATGTGTATACTCTGGAAGGCGGTTGGAGGTTCACTACATTCCCTTTCTATGTGTGTACACTCTGGAAGGCGCTCGGAGGATCAC",
    ref_right_anchor_250bp: b"ACATTCCCTTTCTATGTGTATACACTCTGGAAGGCGCACGGAGGATCACCACATTCCCTTTCTATGTGTGTACACTCTGGAAGGCGTTCAGAGGTTCACCACATTCCCTTTCTATGTGTATACACTCTGGAAGGTGGTTGGAGGTTCACCACATTCCCTTTCTATGTGTATACACTCTGGAAGGCGGTTGGAGGTTCACCACATTCCCTTTCTATGTGTATACACTCTGGAAGGCGCTCGGAGGATCACC",
    ref_window_seq: Some(b"ACTACCTTCCCCTTCTATGTGTGTACACTCTGGAAGGCGCTCGGAGGATCACCACATTCCCTTTCTATGTGTGTACACTCTGGAAGGCACTCAGAGGATCACCACATTCCCTTTCTATGTGTGTACACTCTGGAAGGTGTTCAGAGGTTCACCACATTCCCTTTCTATGTGTATACTCTGGAAGGCGGTTGGAGGTTCACTACATTCCCTTTCTATGTGTGTACACTCTGGAAGGCGCTCGGAGGATCACCACATTCCCTTTCTATGTGTATACACTCTGGAAGGCGCACGGAGGATCACCACATTCCCTTTCTATGTGTGTACACTCTGGAAGGCGTTCAGAGGTTCACCACATTCCCTTTCTATGTGTATACACTCTGGAAGGTGGTTGGAGGTTCACCACATTCCCTTTCTATGTGTATACACTCTGGAAGGCGGTTGGAGGTTCACCACATTCCCTTTCTATGTGTATACACTCTGGAAGGCGCTCGGAGGATCACC"),
    expected_head60: b"ACTACCTTCCCCTTCTATGTGTGTACACTCTGGAAGGCGCTCGGAGGATCACCACATTCC",
    expected_tail60: b"GAGGTTCACCACATTCCCTTTCTATGTGTATACACTCTGGAAGGCGCTCGGAGGATCACC",
    reads: ONT_INS200_READS,
};

    const ONT_DEL189_READS: &[VerbatimReadWindow] = &[
    VerbatimReadWindow {
        qname: "024aca01-df97-49eb-9a25-21e63e8d68b4",
        flag: 16,
        read_pos1: 13897334,
        read_end1: 13942656,
        mapq: 60,
        window_cigar: "251M189D250M",
        sum_ins_ge20: 0,
        sum_del_ge20: 189,
        seq_window: b"CGTGGTTGGGGGTAAGGTTATAGATTAACAGCATCCCAAGGCAGAAGAATTTTTCTAAGTGCAGAACAAAATGGAGTCTCCTATGTCTACTTCTTTCTACACAGACACAGTAACAATCTGATCGCTCTTTCTTTTCCCCACATTTCCCCCTTTTCTTTTGAACAAATCCGCCATCGTCATCATGGCCCGTTCTCGATGGTTGCTGTCTCTTTGGAGCTGTTGGGTACACCTCCCAGATGGGGCGGCCGGGTAGAGGCGCTCCTCACTTCCCAGACAGGGCGGCGGGGCAGAGGCGCTTCTCACATCCCAGACGATGGGTGGCCGGGCAGAAACGCTCCTCACTTCCCAGACGGGGCGGCCAGGCAGAGACGCTCCTCACTTCCCAGATGGGGCGGCTGGGCAGAGGCACTCCCCACTTCCCAGATGGGGTGGCCGGGCAGAGGCGCTCCTCACTTCCCAGATGGAGCGGCCGGGGAGAGGCACTCCCCACTTCCCAGACTA",
        qual_window: b"SSSKNSSMMKL@IILSSSSSSSSSSMPPSSSSSSSSSSSSSSSSSSSSSSJFCEHSNSSSHHSNJNOSSSSSSPSSSSSSSSSOSSSSSSSROSSSSSSSSNSSSSSSSSSSSSSSSSSSSSSSSSSSSSSSSSSQSSQSSSSSSSSSSSSSSSSHLJIJJKISNSSPMJNSSNOSSSSSSSRSSSSQSSSSRSSSNSSSSSSSLOSSMS00EFSPPSSSMSQJOMNSSSSSSSSPSSIMKPSMPMSSSMNPSSMQSSSSQOSPHJSSSSSSPSNISSSQSSSSONSNRSSNRSSSSSSSSSSSSSSNSSSOKSOSSSNKNSSSPSSSSJKRPKOQNSOSSOSSSNNMPSMOSKJOSSSSPSSSSQSMMMQSROSIJSLIJMOLJNSGJIJSKONNSSSOSSKSLOOSSSSRSJSHPLSPSSMSOSSSMPSOMIIMSSSSPSSSSSKKKPSSMRSSSSSKKPSJHISLRRSSSSSSSSOMOMOSSSSPSSSLSLOJNSSNS",
    },
    VerbatimReadWindow {
        qname: "a427251f-383f-44f7-bd5e-fb031e7cb904",
        flag: 0,
        read_pos1: 13900121,
        read_end1: 13935704,
        mapq: 60,
        window_cigar: "251M189D250M",
        sum_ins_ge20: 0,
        sum_del_ge20: 189,
        seq_window: b"CGTGGTTGGGGGTAAGGTTATAGATTAACAGCATCCCAAGGCAGAAGAATTTTTCTAAGTGCAGAACAAAATGGAGTCTCCTATGTCTACTTCTTTCTACACAGACACAGTAACAATCTGATCGCTCTTTCTTTTCCCCACATTTCCCCCTTTTCTTTTGAACAAATCCGCCATCGTCATCATGGCCCGTTCTCGATGGTTGCTGTCTCTTTGGAGCTGTTGGGTACACCTCCCAGATGGGGCGGCCAGGTAGAGGCGCTCCTCACTTCCCAGACAGGGCGGCGGGGCAGAGGCGCTTCTCACATCCCAGACGATGGGTGGCCGGGCAGAAACGCTCCTCACTTCCCAGACGGGGCGGCCAGGCAGAGACGCTCCTCACTTCCCAGATGGGGCGGCTGGGCAGAGGCACTCCCCACTTCCCAGATGGGGTGGCCGGGCAGAGGCGCTCCTCACTTCCCAGATGGAGCGGCCGGGGAGAGGCACTCCCCACTTCCCAGACTA",
        qual_window: b"?<334555666JSHFMSSSSSQSSSSSSSSSSQSSSSRSSSSOOSSSSSSMSSSSSSSSSSSQSSSSSSSSSSSSPLSSSSSSSSSSSSSSSSSSSSSMSOSSSSSQSPSSPSSOSSOSSSSRSSSSSSSGGSMJOSSSSSMPIM*32555KPO9@CBSJHJSNSSSLSPSSSSNLJSSSSSSSSSSSRMJOSMRSSSLIFJDDFFEFBCB?44CBFGKSSEC>88878RPIILSMSGEEFESIH65)**)*EDDKSSGIKJSSLMQKMMSNJHF<>?@>8RQFPMJIRPKSSSSQJGHIFKKSSSSSPSSSSMSKFLIKKQPSNSNSIKIHIIJJSOSNJSLSKIRJPSNSJLLSOSDCAAA@ASLSLNLMKSJSQPKKHPOSSLNRSSSSJJJFABB??LSKSSSSOISIOSOKKLPSSSSNKSSSRNMHNKPMSONNKMJSJOQKLLNSRMOLLOSSSSSSNJSJLLILHNKHSSSRMMMSSNNSSMMSPQSMMNJJJ",
    },
    VerbatimReadWindow {
        qname: "d8fcf983-8ed7-4c79-807e-8be02c680885",
        flag: 0,
        read_pos1: 13910439,
        read_end1: 13942185,
        mapq: 60,
        window_cigar: "251M189D250M",
        sum_ins_ge20: 0,
        sum_del_ge20: 189,
        seq_window: b"CGTGGTTGGGGGTAAGGTTATAGATTAACAGCATCCCAAGGCAGAAGAATTTTTCTAAGTGCAGAACAAAATGGAGTCTCCTATGTCTACTTCTTTCTACACAGACACAGTAACAATCTGATCGCTCTTTCTTTTCCCCACATTTCCCCCTTTTCTTTTGAACAAATCCGCCATCGTCATCATGGCCCGTTCTCGATGGTTGCTGTCTCTTTGGAGCTGTTGGGTACACCTCCCAGATGGGGCGGCCGGGTAGAGGCGCTCCTCACTTCCCAGACAGGGCGGCGGGGCAGAGGCGCTTCTCACATCCCAGACGATGGGTGGCCGGGCAGAAACGCTCCTCACTTCCCAGACGGGGCGGCCAGGCAGAGACGCTCCTCACTTCCCAGATGGGGCGGCTGGGCAGAGGCACTCCCCACTTCCCAGATGGGGTGGCCGGGCAGAGGCGCTCCTCACTTCCCAGATGGAGCGGCCGGGGAGAGGCACTCCCCACTTCCCAGACTA",
        qual_window: b"SQSSSSSSSSSSSSSSSSSSSSSSSSSSSRSSSSRSSRSSSSJMSSSSSSSSSSSSSSSSSSKNSSSMPSSSSSSSSSSSSSSSSSSSQSSSSSSSNSPSSSQSSSSSSSSSSSLSSSSQSSSSSNHJIIGOKMOSSSSSJQSSSLSSSSPROGBSSSSSSSSJMSSSSSMISSSSSSSSSSSSSSSSSSSQSSSSSSSLISSSSSSSSSSSSSSSSSSSSSSSSPSMQSSPSKSSSSQOSMJLPMMPJSHJHKHSSSSKNSKSMMRHSSSSSSSLSSSSOSSMSSSSSKSSSSSMMLMSOSSSSSSSSMSSSSSMPSSNQJHOSSSSGF87778B??@NMKLSSSSMLRSKSSSSPMMSSSSSNRSSSSSSSNQRLSSNSLLMPSSSSRPSSMLLGSOSSPSNSSSSKINPSSSSLISOJSSSSNSSSSPPKLSPSSSPSSSSJSSJOSSILPMQSSPSSSOSSNKLKNNISMLSSSSSSMLSLSLSSPQJMNRMQSMJK",
    },
    VerbatimReadWindow {
        qname: "9be4a498-ac7d-45f4-a719-080dd4406bba",
        flag: 16,
        read_pos1: 13910439,
        read_end1: 13942185,
        mapq: 60,
        window_cigar: "251M189D250M",
        sum_ins_ge20: 0,
        sum_del_ge20: 189,
        seq_window: b"CGTGGTTGGGGGTAAGGTTATAGATTAACAGCATCCCAAGGCAGAAGAATTTTTCTAAGTGCAGAACAAAATGGAGTCTCCTATGTCTACTTCTTTCTACACAGACACAGTAACAATCTGATCGCTCTTTCTTTTCCCCACATTTCCCCCTTTTCTTTTGAACAAATCCGCCATCGTCATCATGGCCCGTTCTCGATGGTTGCTGTCTCTTTGGAGCTGTTGGGTACACCTCCCAGATGGGGCGGCCGGGTAGAGGCGCTCCTCACTTCCCAGACAGGGCGGCGGGGCAGAGGCGCTTCTCACATCCCAGACGATGGGTGGCCGGGCAGAAACGCTCCTCACTTCCCAGACGGGGCGGCCAGGCAGAGACGCTCCTCACTTCCCAGATGGGGCGGCTGGGCAGAGGCACTCCCCACTTCCCAGATGGGGTGGCCGGGCAGAGGCGCTCCTCACTTCCCAGATGGAGCGGCCGGGGAGAGGCACTCCCCACTTCCCAGACTA",
        qual_window: b"JMMFFSSSSKGSSSSSSSSSSSP<<</)))))),*++>DEFKKJSSLSSSSSSSSSGJSSSSSMSSNSSSSSSSSSSSSSSSSOSSJGORSKDEBCABGJSSSNSSSSSSSSSSSSSSSSSSQSSSSSSSSSSSOSSMHSMSSSSSSSSSSSNSSPSSSMSSLSIRKSSSSKSSRSSSSSLSSSSSSOSMFEFDBSLOPRKSSRSNKSSSPMSSIMNNSSSSSSRSQSSKNSNJSQSSSRMLMSSSPILLLSJKJSSMQSSQJOSROSSSNPSSPQPQLSSKFQSSCESPSRSPSSSSSSSJNSSSSKMPSMLI7SNLSGKSSLKSSSNSSSMMMJNSRNJNSSNOSSMSSSLONSSHSPSLMSSSGKOMOSONOMSSSMSSLRSQIDSKOMMJNPPNNQRSNNQLOSSOKMOKISRSQMSSOSNSSQMMSQMMSLOLSSSSKHIKSISKMSMSSSSSQL4446=MLSSSDDDFDSPMIHKSRIQOHJSSJSSSSOSSQSS",
    },
    VerbatimReadWindow {
        qname: "f85d0e55-35e2-4c2c-b4d0-8838615f4c3d",
        flag: 0,
        read_pos1: 13910570,
        read_end1: 13950040,
        mapq: 60,
        window_cigar: "87M4D160M189D250M",
        sum_ins_ge20: 0,
        sum_del_ge20: 189,
        seq_window: b"CGTGGTTGGGGGTAAGGTTATAGATTAACAGCATCCCAAGGCAGAAGAATTTTTCTAAGTGCAGAACAAAATGGAGTCTCCTATGTCTCTTTCTACACAGACACAGTAACAATCTGATCGCTCTTTCTTTTCCCCACATTTCCCCCTTTTCTTTTGAACAAATCCGCCATCGTCATCATGGCCCGTTCTCGATGGTTGCTGTCTCTTTGGAGCTGTTGGGTACACCTCCCAGATGGGGCGGCCGGGTAGAGGCGCTCCTCACTTCCCAGACAGGGCGGCGGGGCAGAGGCGCTTCTCACATCCCAGACGATGGGTGGCCGGGCAGAAACGCTCCTCACTTCCCAGACGGGGCGGCCAGGCAGAGACGCTCCTCACTTCCCAGATGGGGCGGCTGGGCAGAGGCACTCCCCACTTCCCAGATGGGGTGGCCGGGCAGAGGCGCTCCTCACTTCCCAGATGGAGCGGCCGGGGAGAGGCACTCCCCACTTCCCAGACTA",
        qual_window: b"SSSOOSSSILHSSRSSJMSSSOSSSSSSSSSSSSQSSPSSSSSSOLKGMSSDSSSHGFGSNSLLSSSIPMSSSSJIIMMIII>=>=86*)*+*+5;=ABCLLHHHHGHLISSSSSJMFOJFJFKSSBS><ESNKJLKKSLLSKSQSJJO:7SSKIEEFGGIHDIJHGMKSKISLKSKSSSSSSSQSSKKSKSSSMLINOLJIKSIEA53111ISJSSKNSSNSQSOLLKIKMSIMSSSSNSKKSSNAAAAASKKKSPSKMSRNSOKIKNSSSSSSSPSSSSSSSSSSSSSLJLSJJSQIHPGIGPJMSMLHSSSSLLOLSLIJKSJSSSJNSSSKSISQSPRSMSMSSMNROOQKLSOMKPSSSSKSSSSNNQROGMSKSSKFDDECCHSMEDKMHGQSSLMKKJNGMSSLMOSPQSSSNISJMSSJKNJPMPKSPSSSSSSSMSIQNPLLOKOSSSSSNLLHKLHJPMSOSSQJSSSNSOSSSSLOLKQSSNSJLS",
    },
    VerbatimReadWindow {
        qname: "aad0a9f6-51f4-495c-b127-2163b91a90b8",
        flag: 0,
        read_pos1: 13910813,
        read_end1: 13955956,
        mapq: 60,
        window_cigar: "209M1D41M189D46M2D172M1D29M",
        sum_ins_ge20: 0,
        sum_del_ge20: 189,
        seq_window: b"CGTGGTTGGGGGTAAGGTTATAGATTAACAGCATCCCAAGGCAGAAGAATTTTTCTAAGTGCAGAACAAAATGGAGTCTCCTATGTCTACTTCTTTCTACACAGACACAGTAACAATCTGATCGCTCTTTCTTTTCCCCACATTTCCCCCTTTTCTTTTGAACAAATCCGCCATCGTCATCATGGCCCGTTCTCGATGGTTGCTGTCTCTTGGAGCTGTTGGGTACACCTCCCAGATGGGGCGGCCGGGTAGAGGCGCTCCTCACTTCCCAGACAGGGCGGCGGGGCAGAGGCGCTTCACATCCCAGACGATGGGTGGCCGGGCAGAAACGCTCCTCACTTCCCAGACGGGGCGGCCAGGCAGAGACGCTCCTCACTTCCCAGATGGGGCGGCTGGGCAGAGGCACTCCCCACTTCCCAGATGGGGTGGCCGGGCAGAGGCGCTCCTCACTTCCCAGATGGAGCGGCCGGGAGAGGCACTCCCCACTTCCCAGACTA",
        qual_window: b"SNSJLIISMJJSSJJJSSPSSG;;;KDDILHHSSIFG;KSSSRLKP;;MSILSSKLSSSSSSOSKIJSSSMJPLISSSSMLHGSSSRMHGEE?<<;;;:ACSMPSSSSNMSNSSSSSSSSSSNSNJGIKI<FSJ>-SJSGSSSPMKKSSPLQJSDLKFFDGGHMPSSSFIHEDGCCCA@AAABJKIFEE52550***+AEHH<::99B<:966;>IHIJKSSSSSSKSJSLLSSSSSIPJSSQSGHQSSSMIKISSLSSMMSQSSRSQOKSSSRSQLSSSSSSMSSSQSOKSSMJ?<=33FHGSSSSSSOSSLSSPSSSSOSOJJPSSSSSIISSKPSNSSSMSJSMSPRNKJJJDHKOLKSSMNLSSSJSSSJSJINSJNHPQKNMSSSLLLNGGHIQSOMSISSSIPSSOLKSSNISLKKKLPRNIB@?=6=>BMRSLSRKSSNRSSSQRSMLMSSSPNHB<<<<<?<=)@@@AGSLSMSRSSKSOSGSKLS9BF",
    },
];
    const ONT_DEL189: VerbatimSvCluster = VerbatimSvCluster {
    id: "ONT_DEL189",
    chrom: "chr21",
    pos1: 13934784,
    end1: 13934973,
    svtype: "DEL",
    truth_svlen: 189,
    flank_bp: 250,
    ref_left_anchor_250bp: b"CGTGGTTGGGGGTAAGGTTATAGATTAACAGCATCCCAAGGCAGAAGAATTTTTCTAAGTGCAGAACAAAATGGAGTCTCCTATGTCTACTTCTTTCTACACAGACACAGTAACAATCTGATCGCTCTTTCTTTTCCCCACATTTCCCCCTTTTCTTTTGAACAAATCCGCCATCGTCATCATGGCCCGTTCTCGATGGTTGCTGTCTCTTTGGAGCTGTTGGGTACACCTCCCAGATGGGGCGGCCGGG",
    ref_right_anchor_250bp: b"AGAGGCGCTCCTCACTTCCCAGACAGGGCGGCGGGGCAGAGGCGCTTCTCACATCCCAGACGATGGGTGGCCGGGCAGAAACGCTCCTCACTTCCCAGACGGGGCGGCCAGGCAGAGACGCTCCTCACTTCCCAGATGGTGCGGCTGGGCAGAGGCACTCCCCACTTCCCAGATGGGGTGGCCGGGCAGAGGCGCTCCTCACTTCCCAGATGGGGCAGCCGGGGAGAGGCACTCCCCACTTCCCAGACTA",
    ref_window_seq: Some(b"CGTGGTTGGGGGTAAGGTTATAGATTAACAGCATCCCAAGGCAGAAGAATTTTTCTAAGTGCAGAACAAAATGGAGTCTCCTATGTCTACTTCTTTCTACACAGACACAGTAACAATCTGATCGCTCTTTCTTTTCCCCACATTTCCCCCTTTTCTTTTGAACAAATCCGCCATCGTCATCATGGCCCGTTCTCGATGGTTGCTGTCTCTTTGGAGCTGTTGGGTACACCTCCCAGATGGGGCGGCCGGGTAGAGGCGCTCCTCTCTTCCCAGACAGGGTGGTGGGGCAGAGGCACTCCTCACATCCCAGACGATGGGTGGCTGGGCAGAGGCGCTCCTCACTTCCCAGACGGGGTGGCCGGGCAGAGGTGCTCCCCACTTCCCAGATGATGGGCGGCCAGGCAGAGGCACTCCCCACATCCCAGATGGGGTGGCCGGGCAGAGGCGCTCCTCACTTCCCAGACAGGGCGGCGGGGCAGAGGCGCTTCTCACATCCCAGACGATGGGTGGCCGGGCAGAAACGCTCCTCACTTCCCAGACGGGGCGGCCAGGCAGAGACGCTCCTCACTTCCCAGATGGTGCGGCTGGGCAGAGGCACTCCCCACTTCCCAGATGGGGTGGCCGGGCAGAGGCGCTCCTCACTTCCCAGATGGGGCAGCCGGGGAGAGGCACTCCCCACTTCCCAGACTA"),
    expected_head60: b"CGTGGTTGGGGGTAAGGTTATAGATTAACAGCATCCCAAGGCAGAAGAATTTTTCTAAGT",
    expected_tail60: b"GGCGCTCCTCACTTCCCAGATGGAGCGGCCGGGGAGAGGCACTCCCCACTTCCCAGACTA",
    reads: ONT_DEL189_READS,
};

    const ONT_INS3979_READS: &[VerbatimReadWindow] = &[
    VerbatimReadWindow {
        qname: "4eafea4a-ac5f-4e30-8637-437894011f41",
        flag: 0,
        read_pos1: 17693094,
        read_end1: 17738627,
        mapq: 60,
        window_cigar: "251M3963I239M5I11M",
        sum_ins_ge20: 3963,
        sum_del_ge20: 0,
        seq_window: b"TGGCAGTGTTCTTTAATTCAAATATGTTCTATTGCATGTATCAAAATCAGTTCGATTTAGTAAATGTTCACGTTTATTTCTGAGCAAGGGCCTTGGGTAATTTTATCTCTGCATGACTCAGTTTCCTTATTTGAAAAGTTGGTATAATAGATGTTGTTTATTTATTTATTTACTGTTAAAACCAATTCGGCCAGGCGCGGTGGCTCACGCCTGTAATCCCACCACTTTGGGAGGCCGAGGCAGGTGGATCCCGAGGTCAGGAGATCGAGACCATCCTGGCTAACACGGAGAAACCCCGTCTCTACTAAAAATACAAAAAAATTAGCCGGGGGTAGTGGCGGGCACCTGTAGTCCCAGCTACTTGGGAGGCTGAGGCAGGAGAATGGCGTGAACCCGGGAAGCGGAGCTGGCAGTGAGCCGAGACGGCGCCACTGCACTCCAGCCTGGAATTCCAACAAACTTAAATGTGGCAGTGAGAACCGCTTAGGAGATACATGTGGCCTTCTGAAATATGCTGAGTGGGGAACACTGAGCTGTATCACCGCTGTGCTATAGTTGATTCACTTATTTGGTCCTGTGGGTGCAATCTGCTGTTCTGAACACTAGCCCTTGTACCGTTGTCAATATCTTTGCTGGCCCAGTTCCCCGTTATGTATCGTGCTGGCTGAAATTTTATCTACCCTTTAAAGTTGATTCCAAATACTACCTGCTCCATAAAACCTTTCTTCCATCCCAGCCCCCTGCCAGCCTTGCATGTTGTTTTGAAGTTGGATAACATATTGCAGCAGGCAAAGTAGAAATAGCAATGGGCTGGGGACCACACCAAGCTCCAGTTCTGTGCAAACCAATAGCATCGGAGCATGTATACTCATAATGAGTTTGTTGAATGGCTGCATGACTGACTAAATGGATGAATCGGTTGCCTTGGACGAGAAACTTTTGGAGCCTTAATATCTTTATCTGTGGAATAAGGTCATTATAAAGAACTTCCTTTCCCTAAAAGTGGTCCTTGAAATACCTGGTTCTTGTTTAATGGTGAGTCTCATCCTTCTATCGGAACCAGAATCACTGGGGGCCTAAGAATCTGTGTTTAACATATACCGTTGGTGATCATTATACTCAATAAAATTGGAAAAGCATTGAACTGGTGGTTATCTGTTCAATCAAAGCAATGTGATGGCAGATGCAAATATGACCTTGTATGGTAGGAAATTCCTTTTTTTTTTTTTTTTTTTTGAGATGTTGTCTCACTGTTTTGCCCAGGCTGGAATGCAGTGGTGCAATCTCAGCTCACTGCAACCTCTGCCTCCCAGGTTCAAGTGATTCTCCTGCCTTACCCTCCCGAGTAGCTGGGATTATAGGTGTGTGCCACCATGCCCAGCTAATTTTTGTATTTTTAGTAGAGACGAGGTTTCATCATGTTGGCCAGGCTGGTCTCGAACTCCTGACCGCAAGTGATCCGCTCACCTTGGCCTCCCAAAGAGCTGGGATTCCAGGCGTGAGCCACCACACCCAACCAGAGAAATTCTTTTTGTTAAAGGAACGTGGAAGAAATCTCCTGGTTGAAAAAACATGTAAGTAGTGGAAGAAGTTTGAAATACTCCAGGAATATTAGGATTGTCTCCAGGTAGAGTTAAGTTGGGGCAGAGTGAGAATGACACATATGAATATCATTAATTATTCACATATCCTTCCCCTTTACAGTCAATGATTATGCATTAATTACCTGGTCATCTGGCTAAGCCAAGCACTGAGGATAAAGGAATGATTTTTGCCATAACCTTTTTATGTAGATGTGGCCTTTATTATTATTCATCCTTGATGATGTCAGCCCCAGAACCAGGAACAGAAGCCCTCGGATGTAATTGAGTCCTATTTCCAAAATACTCCACTGTCCCACTGTCTTCTTACAGAGTCTGGAACTATGAATTGGAACTTCTTGCCTGCCTGCCTGCCTGCCTGCCTGCTTTCTTTCCTCCCTCCCTCCCTCCCTCCCTCCCTCCCTCCCTCCCTCCCTCCCTTCCTTCCTTCCTTCCTTCCTTCCTTCCTTCCTTCCTCCCTTTCTTTCTTTCTTTTTTTCTGATGGGGTCTTGCTCTGTTGCCTAGGCTGGAGTGCAGTGGTGTGATCATAGCTCATTGTAGCCTTGACCTTCTGGGCTCAAGAGATCCTCCCAGCCCACCCTCCCAAGTAGCTAGAGCTATAGGTGCATGCCACCATACCAGCTAGCTACGTATTGTTTAATTGGGATCTATGGATTCTGTTTTCCATAGGAACAACTCTCTGAATTTTATAAATGAGATCGGTGGGGAAGAATGAGATTTTCTTTATAGGGTTTTTTTTTTTTAAGCTATCTTTGCTGTAATGTACCAAATCTAAGGGAGGATTACAAGTTATGTTACAGGTTTTTGGACTGAAAATCTTCTAAAGATAATAAGTCACCAGCCATGAAGACTTTATTCCTTCCCAAATCAGTATTCAACTTCAGACGAATTTTCTAGTCATCAAAGAAAGAGTGGACTTGCTGTGTTTCTGATTAATTTTCAGTGGCTTTCTTGTTAGAGAAAAGACATTCTATTTCTGACTGTATCACTGAGCCACCGTGTGACCTTAAGTATGTTAAAACGCTTTGGGATATCTTGGTTTCACATTCTGTAAAGTGGAGATAAAACATATTGCATACATCTTTCAGAAACAACATGAGGATTAATGAGATAATGTTATTAGGCATATTAAAGTCACTCAACTTTTTTCATACTTAGATTTCTAAATCATTTCCTAATACTAAAATAGGGTCAGGTATTAAAATAGAAAGCAAACGACTATGGAGGATTAAGATTATAGTGAGCTGTCATAGTTATTTCCCAAAAAGAATGAACAGATGACAAATAGGATTATGAAGCTTCTATATATAAATCCTATATATAAATCTTTCATTTTACTTTAATTCTATGTTTCACTAATACTTTGGAAGAGAGAATCTTTTAGAGTTCAAGGAATCTTGATCCATATGCCAGGCTGTCTGCTTAATTTAAAAATTACCGAAAGGAACTAAAACCTTACATTGTCAATAATAATTTGCTTTACTGGGTAATGAGGGTGTTATCCCTAAGCAAGCATTCAGCCCAGAGCCAGCCGCTGGTAGAGTGTTATCTCTGGGACAACTCAGTCCTTGCTGGAGGAAACCCATGAACCAAAATTCAGAGGGGCTATCCATCACTGCTGGCCCATCCATCATGCTGTTGCTCCACCTTGAACAGGGAATTTGCCTGCCATGAATTTCATCATTGGCTGTATTTCCTAAGTCGAGGCTGGTAATCAGACAACATACCTGCAATCCCTTCTGGTGAGTGAGGCATCACGCGGCTGCATTTCTCTTCTGGATTGATGGCATTTCCCAGCATCTGGAGGTTTTAAAGGTATGAAAAGCAGCTTAGAAAAGGCCAAGGGAGCAGCTCTGCTAGCACATACGTGGACACAAACAATAGGAATTGGAGATTGGGTGGGAGGAGAGGGGCTGGAGGGTGGAAAAAGAGGGAAGAGGAAAAGCAGAAAATAAAAAGAAAAAATATAAGTCAGGTGGGAGGAAGGAGATCACAGAATTCTACATAAAAGTAGGGATAAAGGCCAGGCACGGTGGCTTGTGCCTGTAATCTCAGCACTCTGGGGCCAAGGGGGGGATCACGAGGTCAGGAGATCGAGATTATTCTGGCCAACGTGGTGAAACCCTGTCTCTACTAAAAATACAAAAATTAGCCTGGTGGCAGTGGCACGTGCCTGTAATCCCAGCTACTCAGGAGGCTGAGGCAGGAGAATCGCTTGAACCCGGGAAGCAGAGGTTGCAGTGAGCCGAGATCACGCCACTGCACTCCAGCCTGGGCAACAGAGCAAGACTCTGTCTCAAAAAAAAAAAAAAAAAAAAAAAGTGGGGATAAAAGGAAAACAGCACAGATGGTGTGATAAACCAGAAAGTTACAGAAAGTTACTTACGTTTATATTTACTGAGATGATAGGTTTGGGAGGTGGCAAGTCGACCTGTACCTATTTTCTCAAGAGTGTTTCATTTTCAAGCTGTTTACTTATATGCACCCCATTGGAGCCTTTCCATAAGATAGGCCAATATTATCCCTTTTTCATATGTTAAAATAAAAGAGGCCGGGCGCGATGGCTCACGCCTGTAATCCCAGCACTTTGGGAGGCCGATACGGGCGGATCACGAGGTCAGGAGATGGAGACCATCCTGGCTAACACGGTGAAACCCCGTCTCTACTAAAAAATACAAAAAATGAGCCTAGCGTGGTGGCGGGCGCCTGTAGTCCCAGCTACTCAGGAGGCTGAGGCAGGAGAATGGCGTGAACCCGGGAGGCTGGAGCTTGCAGTGAGCCGAGATCGCGCCACTGTACTCCAGCCTGGGCAACAGAGTGAGACTCCGTCTCAAACAAAAAAAAAAAAAAAGAGAGAGAGAGAGAGA",
        qual_window: b"SSSSJLQINLMPKMASSSSSSSSSSRSSSSPSSSSPSSSSSSSSSMJOORSSSSSSSSLSSSSSSSSSMOSSSSSSSSSPSNSSSILSSSSSSSSSSSNSSSSSKSDDFEESSSOSSSSSSSSSSSSSMSSSSSSSSSSSSSSSSOSSOSSSOSSSMMSSSSSNMSSSSSSLSSOSSOSSSSSMSSSSSSSSRSSSPSMSSSSSSSSSSSSSPJSSSLSSRSSQSSSSSSSSSSSSNLSSSLPSSKSSSOSLNLSSSSSSSSSSSSRSSSMJNSSRKOSSSSSSSSOSSJNSSSSSSSSOSSSSSSOSSSSSPSSSSSSSSSSSSSSSSSSSSSNOSSSPSSSDCDEDSSSSMLSSSNPNLLIKOSSSSQMQSSPSSSILSSSSSSSSSNSSSSSPSSSSSSNSSSSSPSSSMJQSSSSSSSSSLMSSOLSSSQSOSSSSMNKKJSSSSROSSRSSSSSSSSPSSSSSLMSPSSSSSSSSSPS;GOIISLOOSSMSSSONSSSSLSSSSSSSSSSSSSSSSSSSSSSSSSPSSSSSSRSSSSSLSSSSSSSSSMPKJ88888MSSSSSSSSSSSSSNSSSSSOSRSSSSSSSSSQSSJMSSSSSSSSRSSSSSSSSJNSKLKMKISSNSSSMQSSRKJJSSSSPSSSSSSSSSSSSPSSSSSNM@@LMGA:????SJJKONSISSMQSSSSSNNSSSNLJFIGEKEGJJSGAA@ASSSSMMSSSG;9)(((()***0048AACEELSSSSSSSKSSSSNSSSSSSSJMSSSSSSPLFILFG:575344-,,**((**/08..GHHGFMSSSSLMSSSPMKSIJCDDD75<<**AKNSSSOSOSSNKOMLSIJKIMSLKSSJIA<OINGFGFD000//3-++*AB@ASSSSLKSSOSSSSSSSSSJNSSSSSSOSSSKOSSSSSSIJJMKSSNSSSSSSOLH=OOSSSDF88889CAAGGSRSSSSSSSSSSSSSSSSRSSJIRLKMHLS@CEDE<BC,GGFSSSMQSSSSSSSSSSRSSSSSSSSSSSSSSSSSSSSSSSSMSLSSQSSSNSMSJHGGGSSSSSSSSSMJSSSGKB@>+)'%'''***+44444>FFFC?>=;<DILSSSSSSSRLLMA@?@@SPSSSSSNSSSSSSSOSSSSSSSSSSSMMSSSSSSSSOSSSSSSSSSKKINMFGG:(''''***..-/))(**-499.))(&&&&''''()''(()3/48;?GNSSSSSSSSHB>:310*(*..5::9;9:::989KSFLSSSPSSSSNSMSSSSSSSSMJSSMNSSSSSSSSSJMSSSPSSSOLLSSRSSSSSSSSSSSSSSSKLSSSSSSSSSSSOSSQSSSQSSSSSSSSSQSSSSSNSNSSNKMSSRSOMHHLSSSOSSKLSSSSSSSSSSSSSLOSSSSSSSMIIILQSSSSSNKSSSSSSSSSIJJSSSSSSSSSSSSSSRSSKNSSSSSSSOMEHEEEKILOSKSNSSSSSSSSSSQSMMNKSSNJHIEG*))))IMSSSSISSSSQNPMJSSSSMJSSSSSSHPKBCCSSSPSSSKIJSSSSGS<<;<<OKIHHPOKNSSSSSQJSMMSKH@0/)*.--**+-,,,,.IKHJRJRSSMIQLGAAASSSSSSSMSSSSSSSSSSSSSSSSSSSSSSQNSSJMSSSSSSSSSSSSSOSSSSSOSSSSSNKSSSPSSSSOSQLJLKJGDQKKCSSSSSSSSSSMLSSSSLSSRSMJSSSSSSSSSSPSSSNKSSSSSSSSSSSSPSSSSSOSSSSSSSSSSSSSSSSSSSSRMJKCEDFDSLSDDDCMSSSFAACSBCMSNSNKKOMJEECDDFGILSLJJMOLRSSSSSSSSSSSSSSKNSSSSSSSSSSSSSSRSSSNSSSSSSOSSSSSKSSNKISKED++ISSKRSSSSSSSSSOSSNSSHSSSSSSSSSOLLSLSSSSSSSSNNSSLILMKIHKQNIFISJFPGOLCAGGFKJQHKIIKIIFHKFHFFHBCALRNLKHEDCDGIHHHHIDGFGHJGOSKQHKLSSJHFFFGKKMK??BBFHFCGFA@CB@AA@?@?=@HLLJJKJKJJKMIOMMLMNOLFC@LQSSJDDDDSOSSSSSSMSSOSSSSNSSSSSSSQOSSSSSSPSSQSSNSSSSQSSSSSSSSSSSSILSSSSNSSSPLOSOSSLISMJPLMOSHSKSJSGMOLMSSNNNSSSSSSSSSSSSSSSKHIJJMOKSSSSSLISQNKLLIJJHSSJMSSSSMSSLINHIJJSSSMSSSSQSMSSSNJSIHGI@>SLMIJSSSSSSSSSSPSSSSSSSSNSNSSSSSNSSSSLSJJA@HLKIKEDA)))))12;:212-0LPSSSC>81LSSSSSSLSSJSSSSSSSPSSSSSSSRSRPNQSSSOSSSSSSSSG>=?>>>SSSSSSSSSSSLOSSSSSSSSSSSSSSSSSSNJSSILSSSSSSSSSSSSSSSSSNKSSIJMLOSSSSRSSQSLJQMG::MIAA@A@SSSSSSSSSSSSISSSSSSSSSN<<<SSOSPQLSSSSSSSSSSSSSSSSSSSSSSPSSSLILSSSSSNQSSSSSSSSSSSNKG8450..:668++++++4,,,,.0;=SQSSSILSSSSSSSSSSQSRSSSSPKPNSSSSSSSSSSSSSNSSSSPSSSSSSSSSSSSSSSSSSSSSSSSQSSSSNSSSSSSSSSSSSSSSSSSSSSPSFINN<SSSSSSOSSQSSROSSSSSSSSSSSSSSSSSSNSSLOSSSSQSSSSSSSLLSSSSSMQHSSSSSSSSSSSSSSOOSOOLOSSRPJSSMPSSSSSKFEFSSSSSSSSNSSSSSSSQSSSSSSSSSSSSSSSPSPLMSOSSSSSSPOQSSSSLSSSSSSSSSSSLOSSSMJRNKHCLFAASSSSSSSSSSSLSSSQMJRSSSSSSSSSSSSSSSSSSRMRSNSSSOSPLSSSSSLOSSCCCSPONMDGFFSSKKPSSSSSSSSSSSSSSMRSSSSSSSSSSSMMCGF-NRSROILSSSSLISSSIPRNSSSSSSSSSSQSPSSSSSSSSSSSQSSSSSSSSSSSSPSSSSSSPSSRSSSSSSSSSPSSSSSSSRSOSSSSSSSSSSSSSSSSOSSSSLMSLSSSSSSSSSSSSSNSSSSSSSPSSSSSSSNOSCDEEDFHDGH95--9=FFSSMISSSSSOSSNNQLSSFEEFSSSSSSSSSNSSSSSSSSSSSSSSRSSNSSSORSSSSSSSLSSSSSSSSSSSPSOSQSSSSSSSLINSSSSSSSSSSSSSQSSSSSPSPSSSSOSSSSSSSSOKRSQSSSPSSSSPSSSSSOSSSSSSSSSSSSOSSSOSSSSSSSNSSSSSIMSLHG--+++.&%%%%&&(*,1BLSSSSSQSSSSNSSSSSSSSPSSSSSSSSSSSSSSSSNSNLNHGGMJNKSSSSOLSSSSSMS<SSNSSSMSSSOLSSSSSSSSSMSLNJQSSSSSSNJQSSSSSSSSSMQSSSSSSSSSSSSOJSLKSJSSSSSSSSSSSSSMSSSMSSSSSSSSSOSSSPPSLSSSSSJMSSKLISSSSSSKGDBNIH75542*-9//////333==CSSSSMNSSSSSPSSSSSSSNOSROHGIIIISLISSSLPHGLIIKSSKNSSSSRSSLOSOSSSSSSSSSSSPSSSSSSSSSSSSSSSSSSSSSSSSSSSSRSSSONSSSSSOSPMNQSMSDGGD?JSBHMHSHSHLLJHSSSSMQSPMNSSLISNKSNLLSPHFSSSSSILSNSRSSSSSSSSSSNSMSSSPRNSSSSSSPSNSQSSSSQRSSSNSSSSSNSSMSSPSSSSSSSQJLNKSSSPQSSSSSILNSSSSSSSSSSSLOMSOSSSSSSSSOSSSSSNSSSSSSOSSSSSSPSLSSSSSSSNSSOLNRSQSSNMPSSOSSSSQSSSSPSMJSNJSSSSSSLIOSSOSPSKSIC955.3<@FOSSSSSSSSSSSSSSSJPOQPMLSSSSSSSSSSONKKSMPLSLOSSSLSSSSSSSSSSSSSSSSSSSSSSSSSNPMOISSHIISSSSSSSSSSSSSSSSSSSSPSSSSSSSSSSMMSSOLJLNKOHFFKNRSEJHF90KCC???CE@>>-'(-.FSOSSSSSSSSSOSMISSSSSSNNNSSSSSLOSSSSSQSMSSSSSSSSRSSPMNMSSMSSSKLLHSKLSHLSPSSSSSSSSSISSSSSSSMJNSSSSSORSSSSSOSSSSOSJILSSSMSPSSSSSSSSSSSSSLLMSSNSLSSSOSNSSSSSSSSSPSSSSSSSSSSSSSSOSSSSOSMIOLISSKNSSQMSSSSSNSSSNSPSSPSSSSSSPSKNSSSSSSSSSSSSSSSSNSSSSSSSSSOSSSSSSMJPSSSSSSSNKSRSSSSSSSPSSMIQOSSSSSSLSSRSNSSSSSSSSSSSSSOSSSSSSSSSSSSSSSSSSSSSOSSSSSSSSSSSSSNSOSSSSKSOLMQNOSSSSSSSSOKSSRSOKPSMMSNE@<4<@PSSSSSKJ?:7<8G@HESKISPNS",
    },
    VerbatimReadWindow {
        qname: "2d07a2df-7524-479e-a91a-4641e4b5e2dc",
        flag: 16,
        read_pos1: 17695067,
        read_end1: 17753746,
        mapq: 60,
        window_cigar: "251M3983I250M",
        sum_ins_ge20: 3983,
        sum_del_ge20: 0,
        seq_window: b"TGGCAGTGTTCTTTAATTCAAATATGTTCTATTGCATGTATCAAAATCAGTTCGATTTAGTAAATGTTCACGTTTATTTCTGAGCAAGGGCCTTGGGTAATTTTATCTCTGCATGACTCAGTTTCCTTATTTGAAAAGTTGGTATAATAGATGTTGTTTATTTATTTATTTACTGTTAAAACCAATTCGGCCAGGCGCGGTGGCTCACGCCTGTAATCCCACCACTTTGGGAGGCCGAGGCAGGTGGATCCCGAGGTCAGGAGATCGAGACCATCCTGGCTAACACGGAGAAACCCCGTCTCTACTAAAAATACAAAAAAATTAGCCGGGGGTAGTGGCGGGCACCTGTAGTCCCAGCTACTTGGGAGGCTGAGGCAGGAGAATGGCGTGAACCCGGGAAGCGGAGCTGGCAGTGAGCCGAGACGGCGCCACTGCACTCCAGCCTGGAATTCCAACAAACTTAAATGTGGCAGTGAGAACCGCTTAGGAGATACATGTGGCCTTCTGAAATATGCTGAGTGGGGAACACTGAGCTGTATCACCGCTGTGCTATAGTTGATTCACTTATTTGGTCCTGTGGGTGCAATCTGCTGTTCTGAACACTAGCCCTTGTACCGTTGTCAATATCTTTGCTGGCCCAGTTCCCCGTTATGTATCGTGCTGGCTGAAATTTTATCTACCCTTTAAAGTTGATTCCAAATACTACCTGCTCCATAAAACCTTTCTTAAGTCCACCCCCTGCCAGCCTTGCATGTTGTTTTGAAGTTGGATAACATATTGCAGCAGGCAAAGTAGAAATAGCAATGGGCTGGGGACCACACCAAGCTCCAGTTCTGTGCAAACCAATAGCATCGGAGCATGTATACTCATAATCAGTTTTTGTTGAATGGCTGCATGACTGACTAAATGGATGAATCGGTTGCCTTGGACGAGAAACTTTTGGAGCCTTAATATCTTTATCTGTGGAATAAGGTCATTATAAAGAACTTCCTTTCCCTAAAAGTGGTCCTTGAAATACCTGGTTCTTGTTTAATGGTGAGTCTCATCCTTCTATCGGAACCAGAATCACTGGGGGCCTGAGAATCTGTGTTTAACATATACCGTTGGTGATCATTATACTCAATAAAATTGGAAAAGCATTGAACTGGTGGTTATCTGTTCAATCAAAGCAATGTGATGGCAGTTGCAAATGTATGACCTTGTTTATAAAGATGAGAAATTCCTTTTTTTTTTTTTTTTTTTTGAGATGTTGTCTCACTGTTTTGCCCAGGCTGGAATGCAGTGGTGCAATCTCAGCTCACTGCAACCTCTGCCTCCCAGGTTCAAGTGATTCTCCTGCCTTACCCTCCCGAGTAGCTGGGATTATAGGTGTGTGCCACCATGCCCAGCTAATTTTTGTATTTTTAGTAGAGACGAGGTTTCATCATGTTGGCCAGGCTGGTCTCGAACTCCTGACCGCAAGTGATCCGCTCACCTTGGCCTCCCAAAGAGCTGGGATTCCAGGCGTGAGCCACCACACCCAACCAGAGAAATTCTTTTTGTTAAAGGAACGTGGAAGAAATCTCCTGGTTGAAAAAACATGTAAGTAGTGGGAAAAACCTGAAATACTCCAGGAATATTAGGATTGTCTCCAGGTAGAGTTAAGTTGGGGCAGAGTGAGAATGACACATATGAATATCATTAATTATTCACATATCCTTCCCCTTTACAGTCAATGATTATGCATTAATTACCTGGTCATCTGGCTAAGCCAAGCACTGAGGATAAAGGAATGATTTTTGCCATAACCTTTTTATGTAGATGTGGCCTTTATTATTATTCATCCTTGATGATGTCAGCCCCAGAACCAGGAACAGAAGCCCTCGGATGTAATTGAGTCCTATTTCCAAAATACTCCACTGTCCCACTGTCTTCTTACAGAGTCTGGAACTATGAATTGGAACTTCTTGCCTGCCTGCCTGCCTGCCTGCCTGCTTTCTCTTCCTCCCTCCCTCCCTCCCTCCCTCCCTCCCTCCCTCCCTCCCTCCCTCCCTCCCTTCCTTCCTTCCTTCCTTCCTTCCTTCCTTCCTTCCTCCCTTTCTTTCTTTCTTTCTTTCTTTTTTTCTGATGGGGTCTTGCTCTGTTGCCTAGGCTGGAGTGCAGTGGTGTGATCATAGCTCATTGTAGCCTTGACCTTCTGGGCTCAAGAGATCCTCCCAGCCCACCCTCCCAAGTAGCTAGAGCTATAGGTGCATGCCACCATACCAGCTAGCTACGTATTGTTTAATTGGGATCTATGGATTCTGTTTTCCATAGGAACAACTCTCTGAATTTTATAAATGAGATCGGTGGGGAAGAATGAGATTTTCTTTATAGGGTTTTTTTTTTTTAAGCTATCTTTGCTGTAATGTACCAAATCTAAGGGAGGATTACAAGTTATGTTACAGGTTTTTGGACTGAAAATCTTCTAAAGATAATAAGTCACCAGCCATGAAGACTTTATTCCTTCCCAAATCAGTATTCAACTTCAGACGAATTTTCTAGTCATCAAAGAAAGAGTGGACTTGCTGTGTTTCTGATTAATTTTCAGTGGCTTTCTTGTTAGAAAAACTAGCTTCTATTTCTGACTGTATCACTGAGCCACCGTGTGACCTTAAGTATGTTAAAACGCTTTGGGATATCTTGGTTTCACATTCTGTAAAGTGGAGATAAAACATATTGCATACATCTTTCAGAAACAACATGAGGATTAATGAGATAATGTTATTAGGCATATTAAAGTCACTCAACTTTTTTCATACTTAGATTTCTAAATCATTTCCTAATACTAAAATAGGGTCAGGTATTAAAATAGAAAGCAAACGACTATGGAGGATTAAGATTATAGTGAGCTGTCATAGTTATTTCCCAAAAAGAATGAACAGATGACAAATAGGATTATGAAGCTTCTATATATAAATCCTATATATAAATCTTTCATTTTACTTTAATTCTATGTTTCACTAATACTTTGGAAGAGAGAATCTTTTAGAGTTCAAGGAATCTTGATCCATATGCCAGGCTGTCTGCTTAATTTAAAAATTACCGAAAGGAACTAAAACCTTACATTGTCAATAATAATTTGCTTTACTGGGTAATGAGGGTGTTATCCCTAAGCAAGCATTCAGCCCAGAGCCCAGCCGCTGGTAGAGTGTTATCTCTGGGACAACTCAGTCCTTGCTGGAGGAAACCCATGAACCAAAATTCAGAGGGGCTATCCATCACTGCTGGCCCATCCATCATGCTGTTGCTCCACCTTGAACAGGGAATTTGCCTGCCATGAATTTCATCATTGGCTGTATTTCCTAAGTCGAGGCTGGTAATCAGACAGGGTCACCCTGCAATCCCTTCTGGTGAGTGAGGCATCACGCGGCTGCATTTCTCTTCTGGATTGATGGCATTTCCCAGCATCTGGAGGTTTTAAAGGTATGAAAAGCAGCTTAGAAAAGGCCAAGGGAGCAGCTCTGCTAGCACATACGTGGACACAAACAATAGGAATTGGAGATTGGGTGGGAGGAGAGGGGCTGGAGGGTGGAAAAAAGAGGGAAGAGGAAAAGCAGAAAATAAAAAGAAAAATATAAGTCAGGTGGGAGGAAAGGAAGATCCTAATTCTACATAAAAGTAGGGATAAAGGCCAGGCACGGTGGCTTGTGCCTGTAATCTCAGCACTCTGGGGCCAAGGGGGGATCACGAGGTCAGGAGATCGAGATTATTCTGGCCAACGTGGTGAAACCCTGTCTCTACTAAAAATACAAAAATTAGCCTGGTGGCAGTGGCACGTGCCTGTAATCCCAGCTACTCAGGAGGCTGAGGCAGGAGAATCGCTTGAACCCGGGAAGCAGAGGTTGCAGTGAGCCGAGATCACGCCACTGCACTCCAGCCTGGGCAACAGAGCAAGACTCTGTCTCAAAAAAAAAAAAAAAAAGTGGGGATAAAAGGAAAACAGCACAGATGGTGTGATAAACCAGAAAGTTACAGAAAGTTACTTACGTTTATATTTACTGAGATGATAGGTTTGGGAGGTGGCAAGTCGACCTGTACCTATTTTCTCAAGAGTGTTTCATTTTCAAGCTGTTTACTTATATGCACCCCATTGGAGCCTTTCCATAAGATAGGCCAATATTATCCCTTTTTCATATGTTAAAATAAAAGAGGCCGGGCGCGATGGCTCACGCCTGTAATCCCAGCACTTTGGGAGGCCGATACGGGCGGATCACGAGGTCAGGAGATGGAGACCATCCTGGCTAACACGGTGAAACCCCGTCTCTACTAAAAAATACAAAAAATGAGCCTAGCGTGGTGGCGGGCGCCTGTAGTCCCAGCTACTCAGGAGGCTGAGGCAGGAGAATGGCGTGAACCCGGGAGGCTGGAGCTTGCAGTGAGCCGAGATCGCGCCACTGTACTCCAGCCTGGGCAACAGAGTGAGACTCCGTCTCAAACAAAAAAAAAAAAAAAAGAGAGAGAGA",
        qual_window: b"NINSSSPSSSSSRLRSSMHSSSSSRSSSSMSSKSOSMKKSSQSPKNSODFEEFNSSSMSSPSSSSSSSNSOSSSSSSSSSSPSSSSSSSSSSSOSSSLSSSSSSSSILKSSSSSSSSSQSSSSSSSSMSSSSOSSSSFGHGGSSSKNPSPSLIJJILSSSNNJSSSSLHFHFIMSSSSMJHIOIEED?GEIJGSSMKJSSPSSSSSSMSSSOSQSRSFGJGHMPMSSSSQMILSSLIDEFCBFHHGCCBBBNNIISSSSNLGFFEGSSSKOSSSPPSMRSOSSMEFMGENSSSCBBCPPSSMSMPSSSSSQSSSSSSMLSILQSSJGGGEHAESLLIILSSSGMPSHSQMPSSSSKNSHHGFGSQJSMSSSLSIJKSSSSSSIISSSSSSJMSSSSSSHKKISKSSNSMNLSSSSSSSOSSSFGSMSKLSLPMSKKNSSLIRSSLGIQNOSGIRKJSKSSSNSSSNSSKNSSSSSSLSSLIFFCGLMKJKHHSSSSSSNQSSSSF::::;HGKKNSSSSJSSLSMMSSSNKSKJKGJHKKSSSAA?GFHHJSSSRSSRSSSNSSSSSSSNILSSSOSNSSSMSKSSSSRSSNSSSSSOSSOSSLSSSSSSMSJSSOSLNRKKJJMSSSSSPSOKPRSSRNPSSSSSMSSSSMSLSSLSPSSLSSSSSSSSSSSLSSSLSSSSSSNSSSSSSNSSSSOSSSNSSQSSSMSJKSOSMSSSSSSSMKNFFJLSLNPRSSSNNLSPOSSSSSKSJSLSSMSSSSSNSSSSMSSSMSSRSNSSPSSSSSSSSOSSSSQSSSSSNHLMSSSSSSSMIMNMSKHFIGHGHKSSSSNSSSLSSININLLLQMSPSSSKSSNFISPHDDAA?=@DCD98NSSQSSSSSLMHLSSSSLSSSQSOSSSSSSQSSSSSSRSSHIMSSSJSSOKSSSSNSSSSSSQSSSSSSSSSQSSSSSRSSRSRMIMRSSSMSSSNSSOSSSSSSSSNSOSSSLJKSSSSSSSSSSSNSSIJMQRSLGB6+***.0/4?FKKSSSSNSSSLIPSSSSQSSSSSSSSSSSSSPIMOSNSSSPSSMPSSSSFQJGHGSSSKSLSMJSOSRSSSRSSSSNSLSMJSSOSSSMSSSSSQSJSSSSSSSSSSSFGSNIFFJSNSSPOSKSPSSMSSSOSSSPSSSSSSSSSSSSPSSOSSSSLLNOSSSRSMSLKMPLSSOSSSSSSSSSSOSSSSSSSSOSSSSSMNSSSSSSSSSSSSSSI8:;;@FSSSSSSSJMSSSSSSSSSJJKNSQSSSSOSSRSSSSSLPQNOHNQSSSOPHIPSSSSRSSSSSSSSMILSSSSQSSSSSOSSSSLSSMQSSSNIJSSKKNSMLNLLJSSSJNSQSSSSSSSSSSSQSSJNILJFGGFGORSQJNSPSSSSSLLLMSSNPMNSSNJKSSSIJSSSSSSSSSPSSILSSSSSSSSLNKKJJINKSSSSPMPOSMIKLKMSSSSSSKSSSLSSSKLLPSSSSSNSSSMJMSOSSSSSSSISSSJSOMHLOSSSNSPSSSSSSSPSRSMSOISSSMSMEPPNCSSSSNSMF::::=GGBBOKKMMSSSSSSSSSSSSSSSNSSSSSOSF@SSMOLLLSSSSOSSSLSSSS33JMSSOSSMSSRSSMSSSSSSSSSNSPSSSSSSSSSSSSSOSLSSJHSSSSSPSSSSSNSSQSSNSSNSSLSSSSSSSNSSSMGKSSSSSSSSSSSSNSSSMSSSSSSSSMSQSSLSSSPSSSOHKSMSSSPSSSPSSSSQSSSSSSSRSSSSSSSSSNSSSSSSSSSSSSRSOSSSSSSSSGGMSNSNSOSOSSSSSSPSSQSSSSSSSSSSSSSRSSNSOSSESSSSSPSQSMSNSSKOJJSSSSSSSSSMSPSSSRIKSSOSSSSSNJMSSSMSLLJMSSSSPSSMMLSSNSSOSSSSSSPMSNSPSSSSPSLSSSMSSJSSSKHJKNSSSSSMPSLQSSMQSPRJEFEA@DFC>;89836)(/()--79F@FJ9>AB@AA>CCA7/112565345556283-.0;8>-4?CD9;:96=>@@@BB@??=;;>ABA=@?@ABCBABEBB=<@>AB<9;;;;=;9,+-6<<:=9=AFKLLGECMSOC16:;<?LIQSSSSSSSSJNSSQNPPSSSRSSSQMLOSSPSQLOQNQPSNKJJJJKIMMSNSSMSRSSSSJLOSSSSSSSSNMSSOS=BIKSSSKKKIFG5GJCKPSSSSNIMLPQSOSKSSMQSPSQPSSPSPSQKQSSSLSNKORSSSOLOJLJLSSSSOSSSSSSSPSONSSPMSOLNKNSSQNSSSSSRSOSSROMNSSSQNROOOSMMPQSSNSSSSOSQSSRSSJHJJKSNLSSSSSSSSSSSIHKLSSJKMNSSSSSSSS<:.,++,0=HGGGGIIIFDAAEGFMSSOSKDA@@<;@AAC=76568987<EFPOSSJSSSSSSSSMMSNSSSNSSSSSSSSE?KKMMIRSSMSLNSSSSSSSSSSSMSSSSSSSNSSSSSSSSSSSSSSSSSPSSSSIMSSSSSQSSOSSSSSSSSKQSOSSRSSSRSSSSSSNSSSSSSSSQSSSSSSSSSSSOSSSSSSNSSPSSSSSSSSOSSSSSSSNPSSSSSSSSSOSSSSSSLSSLSOSSNSLKJLNILSSNSSSSOSSSSSSSSOSPSSRSSSSSSSSSOSSSSPSSSSQSSSSSSSSSSSORSNSSOSSSOKPSSSSSSSSSSSQSSSQSSSSSSSSSSMSSMQSSSSSNSSSSSRSSSPSSSMSSMSSSSSSSSSQSSSSPSSSSSSSSSOSSSSSSSMLPHMSPSOSSSSSSSPSSSSNSSSSSNIGJJSSNSSSSMSSSSSMSSSNSSSSSSSSSSSSSSKFFGFGSSRSSSLSKISGGIIHNJKFGHGFHGGFKFJISMSSSOSKSIFSSSSSSSRPOSMSSRSRSSPSQSSSJSMISSNFGGFEHIKSSSSSSSSOLMMSSSSSRSNSOSPMSSSSSSSSSQPSSSSLSSSSSNSSSSSSSSSMSSOSSSSSSSSSSSRSOSSSSSSSOSNSSSSIFFGJSSSSSSOSSSSSSSSSSSSSSSSSSSSSSSQSSSSSSSSSSSSSS<<HSOOPNQSSSSSSSSSOSSSSSSSSSSRSSSSSSSOSSSSSSSNSSSRSSSNSRROKGMISSSSLSKNSOSSSSSSSSSSSSPSNSSSSMSSSNSSOSSOSSSSQSSQSSSSNJSNSSJSSSSJSSSSSSMSPLSSSSSSSSSSSSSOSSSSSSSSSSOSSSSSSSSQSSSSSSNSSMSSPSSSSKGHSLSSOSMIKJSSJJHGFFGGHJSSSSSSSMLHIKSSHKSNSSNSSOSSSSSSSSRSSNSSLHSSSSSSSSLHKLSSNSSSSMSSOSSSNINSOLOSSSKSSIIGIIMQSSSSSSSPSPLLM?PMRSSSSSSSSSRSSSQSRSSSSPFOSSSOSOSSSMSNSMPSSSSSSRSSMSNROSPSMSSSSIPOSSSOSSOSSSSSNSSSSPSRSSSSSSSKSSSHJILMSSSSFFGFGJSSSPSNSKSNSNSSSSSSSPSSPSSPSSLLSSSSSSNSSSMSSNSPMGISSSSGDAD;9:8**10/--.7>?BF>>FG??I>CFJFDNLLNKINDCD,,.HFMBLKKIISSSSKSJD;=;0-*)+0.))**)(())-22233DSRPPDFILJNRSSOSSSSSSSSSSSSSSSSLKNQSSSSOILSNSSSSJGGIGGEG98838<==DGGEGHKINPQHJIJIJJSSOSSRSPMKLJSSSMJSSSSOSSSNNQPSNSSOLSSSSSSMSSSSPOJMSSSSSSMSSSSSMSSOSSSSSSSQILSSSOLPMSNSSJMQOPPIJNSNKLOSQSSSOSSOPRLPSSMPSSSPKSPSRSQS@MSNSSSSLSSSIKLOSSSSSOLSPMPSOSSSMLSOSSSSSSSSMKLSOSSSSPJMSSSSSSSSSSSSSMJSLMMKLI@?>95PSSSSSSHIHB?+%'+6?LLSSMMS9IHEEQSIJKSSPSSSSSSSQSSQSSSSPSSSSQSSSSSSSRSSSSSSSSSSSSSPSSSSSQSSSSSSSSSSSSSSRSQSSSSSQSSOSSSOSSSSMSSSQSSOPSSISSLSSSSSSSKLOPSSRSSSSSSSSSSRSSSSSSSSNSSSSSPSSSSSSSSSSSOMMSSSSSSSSPSOLPSSQSSSSPSSSSSQSSSSSSSSSSOSNSSSSMSQEF>CBEOMSSSSQMSSQSSNSMJMSSOSQSSSKSSSSSSSOMSQSSSSSSSOSSSSMJSLSSSSSSSRSSSSSMSNSSOSSPSNSSSSSPSSSSSSSSQSSNSSPSPJMSPSSSSSRPSSSSSKQJLSOSMLRQMSSSSPOSSMSSSSLSSSSNQMLHH8DHIJLOSJHNILSS=>?>CIIIHFIJKKNSSSPJJLNSPLKMSMJSSSSSSSSSSSSMIBB??@ADDDJOSHHILSLSJJJMSOHKMSPSSSSSOSPSE;@JLKQSPSSSMSSOSSSSSSSSJMSNKKNSSISMJISSSSDEC=730*+166EIMKLMJOMS",
    },
    VerbatimReadWindow {
        qname: "369f7bdc-fd8f-4171-a9c0-c8baf4aa77fd",
        flag: 0,
        read_pos1: 17702548,
        read_end1: 17731832,
        mapq: 60,
        window_cigar: "251M3977I239M2D9M",
        sum_ins_ge20: 3977,
        sum_del_ge20: 0,
        seq_window: b"TGGCAGTGTTCTTTAATTCAAATATGTTCTATTGCATGTATCAAAATCAGTTCGATTTAGTAAATGTTCACGTTTATTTCTGAGCAAGGGCCTTGGGTAATTTTATCTCTGCATGACTCAGTTTCCTTATTTGAAAAGTTGGTATAATAGATGTTGTTTATTTATTTATTTACTGTTAAAACCAATTCGGCCAGGCGCGGTGGCTCACGCCTGTAATCCCACCACTTTGGGAGGCCGAGGCAGGTGGATCCCGAGGTCAGGAGATCGAGACCATCCTGGCTAACACGGAGAAACCCCGTCTCTACTAAAAATACAAAAAAATTAGCCGGGGGTAGTGGCGGGCACCTGTAGTCCCAGCTACTTGGGAGGCTGAGGCAGGAGAATGGCGTGAACCCGGGAAGCGGAGCTGGCAGTGAGCCGAGACGGCGCCACTGCACTCCAGCCTGGAATTCCAACAAACTTAAATGTGGCAGTGAGAACCGCTTAGGAGATACATGTGGCCTTCTGAAATATGCTGAGTGGGGAACACTGAGCTGTATCACCGCTGTGCTATAGTTGATTCACTTATTTGGTCCTGTGGGTGCAATCTGCTGTTCTGAACACTAGCCCTTGTACCGTTGTCAATATCTTTGCTGGCCCAGTTCCCCGTTATGTATCGTGCTGGCTGAAATTTTATCTACCCTTTAAAGTTGATTCCAAATACTACCTGCTCCATAAAACCTTTCTTAAGTCCACCCCCTGCCAGCCTTGCATGTTGTTTTGAAGTTGGATAACATATTGCAGCAGGCAAAGTAGAAATAGCAATGGGCTGGGGACCACACCAAGCTCCAGTTCTGTGCAAACCAATAGCATCGGAGCATGTATACTCATAATCAGTTTTTGTTGAATGGCTGCATGACTGACTAAATGGATGAATCGGTTGCCTTGGACGAGAAACTTTTGGAGCCTTAATATCTTTATCTGTGGAATAAGGTCATTATAAAGAACTTCCTTTCCCTAAAAGTGGTCCTTGAAATACCTGGTTCTTGTTTAATGGTGAGTCTCATCCTTCTATCGGAACCAGAATCACTGGGGGCCTGAGAATCTGTGTTTAACATATACCGTTGGTGATCATTATACTCAATAAAATTGGAAAAGCATTGAACTGGTGGTTATCTGTTCAATCAAAGCAATGTGATGGCAGTTGCAAATGTATGACCTTGTTTATAAAGATGAGAAATTCCTTTTTTTTTTTTTTTTTTTTGAGATGTTGTCTCACTGTTTTGCCCAGGCTGGAATGCAGTGGTGCAATCTCAGCTCACTGCAACCTCTGCCTCCCAGGTTCAAGTGATTCTCCTGCCTTACCCTCCCGAGTAGCTGGGATTATAGGTGTGTGCCACCATGCCCAGCTAATTTTTGTATTTTTAGTAGAGACGAGGTTTCATCATGTTGGCCAGGCTGGTCTCGAACTCCTGACCGCAAGTGATCCGCTCACCTTGGCCTCCCAAAGAGCTGGGATTCCAGGCGTGAGCCACCACACCCAACCAGAGAAATTCTTTTTGTTAAAGGAACGTGGAAGAAATCTCCTGGTTGAAAAAACATGTAAGTAGTGGGAAAAACCTGAAATACTCCAGGAATATTAGGATTGTCTCCAGGTAGAGTTAAGTTGGGGCAGAGTGAGAATGACACATATGAATATCATTAATTATTCACATATCCTTCCCCTTTACAGTCAATGATTATGCATTAATTACCTGGTCATCTGGCTAAGCCAAGCACTGAGGATAAAGGAATGATTTTTGCCATAACCTTTTTATGTAGATGTGGCCTTTATTATTATTCATCCTTGATGATGTCAGCCCCAGAACCAGGAACAGAAGCCCTCGGATGTAATTGAGTCCTATTTCCAAAATACTCCACTGTCCCACTGTCTTCTTACAGAGTCTGGAACTATGAATTGGAACTTCTTGCCTGCCTGCCTGCCTGCCTGCCTGCTTTCTTTCCTCCCTCCCTCCCTCCCTCCCTCCCTCCCTCCCTCCCTCCCTCCCTTCCTTCCTTCCTTCCTTCCTTCCTTCCTTCCTTCCTCCCTTTCTTTCTTTCTTTTTTTCTGATGGGGTCTTGCTCTGTTGCCTAGGCTGGAGTGCAGTGGTGTGATCATAGCTCATTGTAGCCTTGACCTTCTGGGCTCAAGAGATCCTCCCAGCCCACCCTCCCAAGTAGCTAGAGCTATAGGTGCATGCCACCATACCAGCTAGCTACGTATTGTTTAATTGGGATCTATGGATTCTGTTTTCCATAGGAACAACTCTCTGAATTTTATAAATGAGATCGGTGGGGAAGAATGAGATTTTCTTTATAGGGTTTTTTTTTTTTAAGCTATCTTTGCTGTAATGTACCAAATCTAAGGGAGGATTACAAGTTATGTTACAGGTTTTTGGACTGAAAATCTTCTAAAGATAATAAGTCACCAGCCATGAAGACTTTATTCCTTCCCAAATCAGTATTCAACTTCAGACGAATTTTCTAGTCATCAAAGAAAGAGTGGACTTGCTGTGTTTCTGATTAATTTTCAGTGGCTTTCTTGTTAGAAAAACTAGCTTCTATTTCTGACTGTATCACTGAGCCACCGTGTGACCTTAAGTATGTTAAAACGCTTTGGGATATCTTGGTTTCACATTCTGTAAAGTGGAGATAAAACATATTGCATACATCTTTCAGAAACAACATGAGGATTAATGAGATAATGTTATTAGGCATATTAAAGTCACTCAACTTTTTTCATACTTAGATTTCTAAATCATTTCCTAATACTAAAATAGGGTCAGGTATTAAAATAGAAAGCAAACGACTATGGAGGATTAAGATTATAGTGAGCTGTCATAGTTATTTCCCAAAAAGAATGAACAGATGACAAATAGGATTATGAAGCTTCTATATATAAATCCTATATATAAATCTTTCATTTTACTTTTAATTCTATGTTTCACTAATACTTTGGAAGAGAGAATCTTTTAGAGTTCAAGGAATCTTGATCCATATGCCAGGCTGTCTGCTTAATTTAAAAATTACCGAAAGGAACTAAAACCTTACATTGTCAATAATAATTTGCTTTACTGGGTAATGAGGGTGTTATCCCTAAGCAAGCATTCAGCCCAGAGCCCAGCCGCTGGTAGAGTGTTATCTCTGGGACAACTCAGTCCTTGCTGGAGGAAACCCATGAACCAAAATTCAGAGGGGCTATCCATCACTGCTGGCCCATCCATCATGCTGTTGCTCCACCTTGAACAGGGAATTTGCCTGCCATGAATTTCATCATTGGCTGTATTTCCTAAGTCGAGGCTGGTAATCAGACAGGGTCACCCTGCAATCCCTTCTGGTGAGTGAGGCATCACGCGGCTGCATTTCTCTTCTGGATTGATGGCATTTCCCAGCATCTGGAGGTTTTAAAGGTATGAAAAGCAGCTTAGAAAAGGCCAAGGGAGCAGCTCTGCTAGCACATACGTGGACACAAACAATAGGAATTGGAGATTGGGTGGGAGGAGAGGGGCTGGAGGGTGGAAAAAAGAGGGAAGAGGAAAAGCAGAAAATAAAAAGAAAAAATATAAGTCAGGTGGGAGGAAGGAGATCACAGAATTCTACATAAAAGTAGGGATAAAGGCCAGGCACGGTGGCTTGTGCCTGTAATCTCAGCACTCTGGGGCCAAGGGGGGGATCACGAGGTCAGGAGATCGAGATTATTCTGGCCAACGTGGTGAAACCCTGTCTCTACTAAAAATACAAAAATTAGCCTGGTGGCAGTGGCACGTGCCTGTAATCCCAGCTACTCAGGAGGCTGAGGCAGGAGAATCGCTTGAACCCGGGAAGCAGAGGTTGCAGTGAGCCGAGATCACGCCACTGCACTCCAGCCTGGGCAACAGAGCAAGACTCTGTCTCAAAAAAAAAAAAAAAAAAAAAAAAAGTGGGGATAAAAGGAAAACAGCACAGATGGTGTGATAAACCAGAAAGTTACAGAAAGTTACTTACGTTTATATTTACTGAGATGATAGGTTTGGGAGGTGGCAAGTCGACCTGTACCTATTTTCTCAAGAGTGTTTCATTTTCAAGCTGTTTACTTATATGCACCCCATTGGAGCCTTTCCATAAGATAGGCCAATATTATCCCTTTTTCATATGTTAAAATAAAAGAGGCCGGGCGCGATGGCTCACGCCTGTAATCCCAGCACTTTGGGAGGCCGATACGGGCGGATCACGAGGTCAGGAGATGGAGACCATCCTGGCTAACACGGTGAAACCCCGTCTCTACTAAAAAATACAAAAAATGAGCCTAGCGTGGTGGCGGGCGCCTGTAGTCCCAGCTACTCAGGAGGCTGAGGCAGGAGAATGGCGTGAACCCGGGAGGCTGGAGCTTGCAGTGAGCCGAGATCGCGCCACTGTACTCCAGCCTGGGCAACAGAGTGAGACTCCGTCTCAAACAAAAAAAAAAAAAAAAGAGAGAGA",
        qual_window: b"SLLSOSSKPS?>=<:;?EIJSLSSSRSSPJS@@@@@SIHPKLSSSSSJPSSSQSSSSSSSSQSSSSSSSSSLSSSNEGB897679:AASSSSSSRSSSSSSSSSSSNSSSNSLSSSNPSSSSSSISSSPSSSNSSSSSMIEDBDCDEFJGGGMIIKHMJHIJKLSMOMSSSKHGKLLLKGHFD4KLJLJMJSSSSSSSMSSSSSPSOSLSSSKJSQSQSSNSSNSSSSOSSSSSSSMQSSSSSSSOSSSQSSMSSSSIPSPKKKKJQSSSOLPSRSSOSMJSMJSSMSSSSSSSSSSKSMKSSSMJSSSSSSNSQOSLSSSSSNSSSRSSSSSSQNSSNSSSSRSSSMSSNKSSSSSRSPSSSQSSSSSQNPSSOKPOSSSSSSSSSOSPSSSSSQSSSSSSMSSSSSOSSSSSNSSNKLSSSGLLIKJLSRKOSSSSSSKKLSSSSSSSSSSNSSSSSSSSSSSSSSSNSKNSPSSSSSSOSJFHKKSSLIOSSSSSRSSSSSSSNSSSSSSRSSGFFFFSSSSSSROLLRSSSNSPSPSSSPSSRSKSSQSOSSSSSSSOSSOSKNLQKMIPSSSSQSSSSSNSSNSSSSSSNNSSSSSLSSLSSSSSSSSSSSNSSSSOSSSSJOLFFIHJQSQSSPSHSMSKJSSSSSPSQSOSSQSSSSSSQSSSSSSSSSSSOSSOLSSSQSSSSPSSSQSOSSSSSSRSSSSSSLJNJSSSSSSPKKGHIIMKJJHFCHGSPSSLMMSSSSSSSSSNOKOSSSSSSSSSSPSSSOSSQSQSSSSQSSSSSSSSLROMGHFSSOSSSSSSSSSSSSSSSSSSSMPSIKSSSNSSQSSQSRSSSSSSSSOSSSSSQSNOSSSSNSSSSSNMJORSSSSSSSSSSSSPLNJSSSSSSSNSSSSSSSSSSSSSSSRSSSSSSSSSSSSSSSSSOSSSOSSSSSSSSSSSSSSSSSSRSSSSQSSSSSSSSSSSSSSSSSSSSSNKSSSSSSSSSSSRSSSSJNSFSSSSSSPSSSSSSSSSSSSSSSSSSSRSSSSSSPSSLFEDB@>><788ILSSSSRSPSSSSSSQSSSSSSSSSSSSSSNKSSMPSSPSMSSSSSSSSSSSSSSSSSSSSSSSSSSSSRSSSSSSSSSSSSSSSSSSSSSSOSSSSSSSSSSSSSSSSSSSSSNSSSSSSSSSSSSSSSSSSSSQSSSPSQSSSSSQSSSSSSSSSSSOSSSSSSSSSSSSSSSMO753/.9=CFLISSSSSSSSSSJPJJSSSMSSSKNSSSSSSSSQSSSSSSSRSSSSSSMSSOSSPSPSSSSMSSSSSSSSQNSSSSSSSPSSSPSSOSSSSSSSSSNSSSOOKNSSSSSSQSSSSRSSSSSSNSSSRSSSSSSSKSSSLSPSSSSRSSSSRSSSSSSSSSSIMSSSSMSRSSSSSSQQSJMSLNSSSSSILSPSSSMJJNSSKSSSSSMJSSNOSSSSQSSSSSQPSSSSSRSSSSOSSSSSKNSPSSSSPSSSSSSSSSSIPLSIIHDILSSSSSSSSSNNSPSSSSSNSKJSSSSSSSSSPSSSSSSLISSSSSSSSNSSSSSSSSSSOSOSSOSOJNOKSASSSQSMOOSSSQIHPMSSSSSSSSSPSSSSRSIOJKKSSSSNMJSSSSSSPSNSSSSSSSSSSSSSRSSSSQSSSSSSSSSSSSSSSSSSSSOSSSSSSSOSPLIP:NPMSNLSSSSSSSSSSSSKPGNKKJSSSSSSSSSSSSQSNSPSSSSSSSSSSSSSRSSSSSSSSSSSSSNSSSSSSSSSSSSNSSSSSSSSSSSSSSSSSPSSSSSSSSSSSSSSRSSSSSSSSSSSSSSSSNKQSSQSSSSSSOSSSSSSSRSSSOQSSSSSSSSSSSSSONSSSSSSSSSSSSSSSSSSMSSSNSSRSSSSSOSSSSKKIGJGFSSSLSSSSSSSSQOSSSSSSSSSSSSOSSSSSSSPSSSSSSSSPPSSSSSSMJNMJPKPMNSHIILNPMLSGDK=>EF>=>=:?00KH==>>=IPOIKFB66KKFINIMNKLSSJJGHGHMHIMHJ;=;<FDFLIEIF<=BDBABB@EGDBGIIIKJFGKGDIKIBAA?@SKJMMIOSSD?C9FEFFFNSSSSSSSSLSSNPMNSSOLMSSSOSSSSNLJKKOSQSSSSSOSSSSPSSSSSSSSSSOSQSSSSSSSSSSSOSSSLKMSLSIOSSSOIIIPSFSKHIJSSSSSSSSSSSSSLSSSSSSSJHNSLISSSSNSSMSSSSQPMMPMJPSSSMSLSSSSSSSSOSSSMSSSSRSOSSSSSSOSNSMIKQSSSSSSSSSSSSSPSQSSSSSSSSLSSSSSSSSSSSSSSSMQRSSSSSSSSSSSMSSRMLN:SSSSSG@<F?RSSSSSSSSSSSSSSSSSSSSSSSSSSSQSSSSSSSSSSSSSSSSSNKRSSSSSSSSSSSSSMSSSSSSSSSSSSOSSSSSSSSRSSSSMQSSSSSSSSNSSSLSSSOSSSQNSSLOSSSSSSSSONJJNSSJJSSJSSSSSSSSLRSSSSSSSSSSSSSSSQSSSSSRSSNJDGSSQSSSSSOSSSSSSSSOSOSSSSSSSSSSSSSSSSSSSRSSSSSIBKDRSSNSHJQHKHSLSSSSSSSSSOSSSRSSSSSSSSSSSOSSSSSSSMJSSSSFGSN>333SSSSSSSMSSSSSSSSSNSSSSSSSSSSSSSSSSSSSSSSSSSSSSSSSSSSSSSPSSSMSISPD<@AKOSSSSSQSSSSSSSSSSSSSSSSRSSSSSOSSSSSSPSSSSPSSSSSSSSSSSSSMQSSSSSSJMSSPSSSSSSSSSSSSSSSSSSSSSSRSSSSSSSSSSSSSSSSSSOSNSSSSSSSSSSSQSSSOSSSSSSSSSSSSSMSSSSSSSSSSSSSSSRSMQSSSSSOSSSGII<SSSSSSSSQSSSOSSSSSSSSSSSSSSNKMSMQSSSSSKJLSSSSSSSSSSSKSSPSSSSSSSLSQMQ=:?>?CFDDA<2=FDKIFSHEGFFSSSSSSPSSSSSNNSNSNSSNLMPKHSSNSSSSSSSSSSSSSOSSOSSLSSSSSSSSSNKOSS@SSE;::::PSSRSSSSSSMSSQSSSSSSSSSSSSSSSSSNSSLSSSSSSSSSSSSSSSSSSSSQSSSSSSSQSSSSSSSPPLNJSSSSSSSSPSSSRSSSSSSSSNSSSSSSSSSSSSSSSSSSSSSSSSOJSSSSSSSSSSSSSSSSSSSSSSSSSSK=BJQSSSSSSSSSSSMSSSSSSSSNJSSSSSSSSSPSSSSSSSSSSSSSRSSSQSSSSSSSSSSPSSQSSMLJSLSLISSSSSSSQSSSNKSSSMSSSSSSSSSSSSSSSSSSSSSRQSRNLNSOMINLSSSSSSSSSSSSSSSOSSSSSSSSSSSSRSSRSSSSSSSSSSSSSSSSSSSSSSSSSSSSSSSKJNJFSSSSQSSSSSSSSSSSSSSSSNSSSSSOSSSSSSSSPSSSSSSSSSSSMSSSSSSMSSSSSSSSSSSSRNLMSMPSSSSSSSSSSSSSSSSSQSSSOSSSLLSSORLSML?>ISMKJGGIGISSSSSSSSNA:A@7:-,,EKGFCEGGSSSSPJ;@GHEIISNSSSSSSSSSSSRSNOSSSSSQSSSSSSSSSSSSSSNSSSNLOSSSSSSSSSNKSSSSSSSSSSSSSSPSPSSSSSSSSSNSSSSSSSSSOLINLGGEDDHFGSJGGGIGHIJSSMOQPKLJDHA><.,,--?BDB?=;>CJSSHIIQSNSSNIKSSSSSSIRSSSSSSLPSRSSSQSOSSLSPSSSSSSSSSSSSMSSSONKSSSSSSSSMMSSSSSNSSSSPSSSONSSSSSSNSSSSSSSSSMSSPSSLSPMQPMSSSSSSSSSOSSSSOSSSPNSSQSSSSSSSSSSQSSSSSSNSSSSSSRSOSSOSSSSSSSSSRSSSSSSSSSSPPISSSSSSSNSNKGHJKSSSSSSSSSSSSQSQSSD8530:?DGIISSSSSSSSSSSSSLLSSSSSSSJPSSSSSSSSSRSSOSSSSSSSSSSSSSSSSMMQSSSSSSSSSMSSSSSSSNSSSOSOSSSOSSSSSSSSSSSSSSSSRSSSSSPSSSSSSSSSSSSSSSSSSSSSSSMJKNQSSPSSSSSSSSSSI?????SSSSSSSSLSSSNQSSSSNSSSPNSSSSSSSSSSSSSJINSSSQSSSSSOLLKISSJJJSSNSNLSSSSSSSNSSSSOSSSSSSSSSSSSSSQSSSPSOSSSSSSQSSSMLSISSSSNSSNSSKMSSSSSSSSSRJQLISSMSSSMSLIQSSNSSSSSSSOLKMPSSSSSSSSSSSSMSOLSSSSSSSSOSSSSSSSRSSSSSSPMMGHLSSSRSIJSSSSSRSSSNJLSSSSSSSSSSPSSISSSSGQNSSNSSOSSSNNSQSSSRNSSJQSSLMNKMMSSSSQSSOSSSSSSSPSSSSSSSMSSSSSSMSOSSPSSSSLSSSSSSSSSSLSSSSOSSPSSSSSSQSSSSOLSSSSSNSSSSSSSNSQSOSSSSC=:94>EMSSSSSSOGA>?@;LJM",
    },
    VerbatimReadWindow {
        qname: "fde8e06c-5da4-48e2-842f-0fefddb9e337",
        flag: 0,
        read_pos1: 17704748,
        read_end1: 17756106,
        mapq: 60,
        window_cigar: "251M3979I224M2I26M",
        sum_ins_ge20: 3979,
        sum_del_ge20: 0,
        seq_window: b"TGGCAGTGTTCTTTAATTCAAATATGTTCTATTGCATGTATCAAAATCAGTTCGATTTAGTAAATGTTCACGTTTATTTCTGAGCAAGGGCCTTGGGTAATTTTATCTCTGCATGACTCAGTTTCCTTATTTGAAAAGTTGGTATAATAGATGTTGTTTATTTATTTATTTACTGTTAAAACCAATTCGGCCAGGCGCGGTGGCTCACGCCTGTAATCCCACCACTTTGGGAGGCCGAGGCAGGTGGATCCCGAGGTCAGGAGATCGAGACCATCCTGGCTAACACGGAGAAACCCCGTCTCTACTAAAAATACAAAAAAATTAGCCGGGGGTAGTGGCGGGCACCTGTAGTCCCAGCTACTTGGGAGGCTGAGGCAGGAGAATGGCGTGAACCCGGGAAGCGGAGCTGGCAGTGAGCCGAGACGGCGCCACTGCACTCCAGCCTGGAATTCCAACAAACTTAAATGTGGCAGTGAGAACCGCTTAGGAGATACATGTGGCCTTCTGAAATATGCTGAGTGGGGAACACTGAGCTGTCTGGCAGGTGCTATAGTTGATTCACTTATTTGGTCCTGTGGGTGCAATCTGCTGTTCTGAACACTAGCCCTTGTACCGTTGTCAATATCTTTGCTGGCCCAGTTCCCCGTTATGTATCGTGCTGGCTGAAATTTTATCTACCCTTTAAAGTTGATTCCAAATACTACCTGCTCCATAAAACCTTTCTTAAGTCCACCCCCTGCCAGCCTTGCATGTTGTTTTGAAGTTGGATAACATATTGCAGCAGGCAAAGTAGAAATAGCAATGGGCTGGGGACCACACCAAGCTCCAGTTCTGTGCAAACCAATAGCATCGGAGCATGTATACTCATAATCAGTTTTTGTTGAATGGCTGCATGACTGACTAAATGGATGAATCGGTTGCCTTGGACGAGAAACTTTTGGAGCCTTAATATCTTTATCTGTGGAATAAGGTCATTATAAAGAACTTCCTTCCCCTAAAAGTGGTCCTTGAAATACCTGGTTCTTGTTTAATGGTGAGTCTCATCCTTCTATCGGAACCAGAATCACTGGGGGCCTGAGAATCTGTGTTTAACATATACCGTTGGTGATCATTATACTCAATAAAATTGGAAAAGCATTGAACTGGTGGTTATCTGTTCAATCAAAGCAATGTGATGGCAGTTGCAAATGTATGACCTTGTTTATAAAGATGAGAAATTCCTTTTTTTTTTTTTTTTTTTGAGATGTTGTCTCACTGTTTTGCCCAGGCTGGAATGCAGTGGTGCAATCTCAGCTCACTGCAACCTCTGCCTCCCAGGTTCAAGTGATTCTCCTGCCTTACCCTCCCGAGTAGCTGGGATTATAGGTGTGTGCCACCATGCCCAGCTAATTTTTGTATTTTTAGTAGAGACGAGGTTTCATCATGTTGGCCAGGCTGGTCTCGAACTCCTGACCGCAAGTGATCCGCTCACCTTGGCCTCCCAAAGAGCTGGGATTCCAGGCGTGAGCCACCACACCCAACCAGAGAAATTCTTTTTGTTAAAGGAACGTGGAAGAAATCTCCTGGTTGAAAAAACATGTAAGTAGTGGGAAAAACCTGAAATACTCCAGGAATATTAGGATTGTCTCCAGGTAGAGTTAAGTTGGGGCAGAGTGAGAATGACACATATGAATATCATTAATTATTCACATATCCTTCCCCCTTTTACAGTCAATGATTATGCATTAATTACCTGGTCATCTGGCTAAGCCAAGCACTGAGGATAAAGGAATGATTTTTGCCATAACCTTTTTATGTAGATGTGGCCTTTATTATTATTCATCCTTGATGATGTCAGCCCCAGAACCAGGAACAGAAGCCCTCGGATGTAATTCAGTCCTATTTCCAAAATACTCCACTGTCCCACTGTCTTCTTACAGAGTCTGGAACTATGAATTGGAACTTCTTGCCTGCCTGCCTGCCTGCCTGCCTGCTTTCTTTCCTCCCTCCCTCCCTCCCTCCCTCCCTCCCTCCCTCCCTCCCTCCCTTCCTTCCTTCCTTCCTTCCTTCCTTCCTTCCTTCCTCCCTTTCTTTCTTTCTTTTTTTTTTTTGATGGGGTCTTGCTCTGTTGCCTAGGCTGGAGTGCAGTGGTGTGATCATAGCTCATTGTAGCCTTGACCTTCTGGGCTCAAGAGATCCTCCCAGCCCACCCTCCCAAGTAGCTAGAGCTATAGGTGCATGCCACCATACCAGCTAGCTACGTATTGTTTAATTGGGATCTATGGATTCTGTTTTCCATAGGAACAACTCTCTGAATTTTATAAATGAGATCGGTGGGGAAGAATGAGATTTTCTTTATAGGGTTTTTTTTTTTAAGCTATCTTTGCTGTAATGTACCAAATCTAAGGGAGGATTACAAGTTATGTTACAGGTTTTTGGACTGAAAATCTTCTAAAGATAATAAGTCACCAGCCATGAAGACTTTATTCCTTCCCAAATCAGTATTCAACTTCAGACGAATTTTCTAGTCATCAAAGAAAGAGTGGACTTGCTGTGTTTCTGATTAACTTTCAGTGGCTTTCTTGTTTAGAAAAACTAGCTTCTATTTCTGACTGTATCACTGAGCCACCGTGTGACCTTAAGTATGTTAAAACGCTTTGGGATATCTTGGTTTCACATTCTGTAAAGTGGAGATAAAACATATTGCATACATCTTTCAGAAACAACATGAGGATTAATGAGATAATGTTATTAGGCATATTAAAGTCACTCAATTTTTTTCATACTTAGATTTCTAAATCATTTCCTAATACTAAAATAGGGTCAGGTATTAAAATAGAAAGCAAACGACTATGGAGGATTAAGATTATAGTGAGCTGTCATAGTTATTTCCCAAAAAGAATGAACAGATGACAAATAGGATTATGAAGCTTCTATATATAAATCCTATATATAAATCTTTCATTTTACTTTAATTCTATGTTTCACTAATACTTTGGAAGAGAGAATCTTTTAGAGTTCAAGGAATCTTGATCCATATGCCAGGCTGTCTGCTTAATTTAAAAATTACCGAAAGGAACTAAAACCTTACATTGTCAATAATAATTTGCTTTACTGGGTAATGAGGGTGTTATCCCTAAGCAAGCATTCAGCCCAGAGCCCAGCCGCTGGTAGAGTGTTATCTCTGGGACAACTCAGTGCCTGCTGGAGGAAACCCATGAACCAAAATTCAGAGGGGCTATCCATCACTGCTGGCCCATCCATCATGCTGTTGCTCCACCTTGAACAGGGAATTTGCCTGCCATGAATTTCATCATTGGCTGTATTTCCTAAGTCGAGGCTGGTAATCAGACAGGGTCACCCTGCAATCCCTTCTGGTGAGTGAGGCATCACGCGGCTGCATTTCTCTTCTGGATTGATGGCATTTCCCAGCATCTGGAGGTTTTAAAGGTATGAAAAGCAGCTTAGAAAAGGCCAAGGGAGCAGCTCTGCTAGCACATACGTGGACACAAACAATAGGAATTGGAGATTGGGTGGGAGGAAGGGGCTGGAGGGTGGAAAAAAGAGGGAAGAGGAAAAGCAGAAAATAAAAAGAAAAAATATAAGTCAGGTGGGAGGAAGGAGATCACAGAATTCTACATAAAAGTAGGGATAAAGGCCAGGCACGGTGGCTTGTGCCTGTAATCTCAGCACTCTGGGGCCAAGGGGGGGATCACGAGGTCAGGAGATCGAGATTATTCTGGCCAACGTGGTGAAACCCTGTCTCTACTAAAAATACAAAAATTAGCCTGGTGGCAGTGGCACGTGCCTGTAATCCCAGCTACTCAGGAGGCTGAGGCAGGAGAATCGCTTGAACCCGGGAAGCAGAGGTTGCAGTGAGCCGAGATCACGCCACTGCACTCCAGCCTGGGCAACAGAGCAAGACTCTGTCTCAAAAAAAAAAAAAAAAAAAAAAAAAAGTGGGGATAAAAGGAAAACAGCACAGATGGTGTGATAAACCAGAAAGTTACAGAAAGTTACTTACGTTTATATTTACTGAGATGATAGGTTTGGGAGGTGGCAAGTCGACCTGTACCTATTTTCTCAAGAGTGTTTCATTTTCAAGCTGTTTACTTATATGCACCCCATTGGAGCCTTTCCCATAAGATAGGCCAATATTATCCCTTTTTCATATGTTAAAATAAAAGAGGCCGGGCGCGATGGCTCACGCCTGTAATCCCAGCACTTTGGGAGGCCGATACGGGCGGATCACGAGGTCAGGAGATGGAGACCATCCTGGCTAACACGGTGAAACCCCGTCTCTACTAAAAAATACAAAAAATGAGCCTAGCGTGGTGGCGGGCGCCTGTAGTCCCAGCTACTCAGGAGGCTGAGGCAGGAGAATGGCGTGAACCCGGGAGGCTGGAGCTTGCAGTGAGCCGAGATCGCGCCACTGTACTCCAGCCTGGGCAACAGAGTGAGACTCCGTCTCAAACAAAAAAAAAAAAAAAAAAGAGAGAGAGA",
        qual_window: b"SSRSSSSQSSPLNSIMSSSSSSSQSRSSNSSOLOSKIKHFD?==AAACCDFGGELJHEDDSPSSSSQMSOSIMHICNSSCE:::KNSSSSSSSSSSSSKLS<::::SSSSSSPSSSOLSSSSSSKM><..BB@BLLSSSSLSSOSPSSSSSSSSSSSSSPSSSQSSSORMKSPSPLLSSSSSSSSSSSSSSSLJSSNSSSSSSOLSSSSSSSOJNSSSSSSSSSSSSSNSSSSSMNSSSSSOSSSOSPMNSSRSSSSQSSSSSSSOMSKNSSSSSSSRSSSSSSNSNSSKSSSSSSSSSKOSSJMSKQSSSSLKIMSSSSSSSNSSSOSSSSSSSSSSSSSSSOSSSSSQSSSSSOSNSJMLSGGSSSSMJPSSMJMNSSSSNKSSSNSKSSSSSRSSSSSSOSSSSSSSSSPINSSSSSSSSSSSSSSSSSSSSOMISSKSSSSSSSSPSSSQSSPSSSSSORSSSSRPSSSSSSSSSSSSRLPSLSSSSSQSSSPSOPNPSSHGPGLKIMSPMJCBAADSSSSSSJOJ4----,,'&&&''&&&&'08;<BEDBDGFDFGGSSSSSSSSSSSSSSSSSSSJMSSSSSSSSSOSPKLSSSS======SSSORMKLNLIHGOSISQMJGJ>;;<=QSLBIFFJMF?LNRSSSSSPSSSSSSSSSSSSSPSSSPSSSPSKDDHH=BDDNS22222HNQLSQKIPKSSPSSSSSRSMRIMKMSGKHECFGSNSOKQSSSSSSSPSSSSSSSSSSLLMCLGJCI;;;;IGFJEDECHB>>=@CMSSSSSPSSSSSSSSSSQSSSSSSSSSSSSSSSLLSSCAE;;DJISSSSSSSSSSSSPSSSSRSSSSSSSNSSSSSNSRLKSNKLHISPSSSSSSSSSSQSSQSSSPKSSINKIPSSSSSSSSSSSSSSSSSSSSSSSSSSSSSKSSSNPKGGHGMSQ87777KPKE:::JMKKJH@@KSSSSSSNKMPNMIJHSK@?>??EGSSNSONFB**7?*<<<@SSHHHEEFGLSSSSQSSSSSSSSSSSSSSSSSSSSSSSSMMJSSOSSSSSSSDCDEFSSSSSSSSSMISSSSSSSSQPMQSSNLMSPSMMOSSSSNSSSSMSSQSSSSSHHGFIIHMJOSSSNSRNFSPSSSSSSSRSSSSSSSOMIMOSONJ>=;<<43333AAABJJNSJSJSSNSSQSLIRSOSSSSSNSRSSSSSNSSSSSSSSSSSMOOPSQRSJC@C51-./29FHGSSSSSSJKIGPPSMJSSKJJNSSLMJLHISSSMSSROSSSSSKJSMJSSSSSSNKSSPKMMSQOJIQSSSSSSSSPSSOMMSQSSSSKOSSSRSSSLJSSSSSSOLNQSSSPSSLMSSILSSPSSSSSSSSSSSNSPSSKKRSSSSPSSSSSROSSSSSSSSSNSPSSSQMIMLSSSSILSSSSSKNSMSSPMJSSSSSMPOSPIREBECCGEDFFFSSPMSSSSSSSSSSSSSSJMSSSSMSSROMSSSSSSSSSSSSSSLISSSSSSSSPSSSSSSSSSPSSSNSSSJPLSSSSSSSSSSSSSSSPSSSSSPO@@@?BCSRQKCCCCCCSSSSQSSMQSSSOSMSSSSSSSSSSSQQSSSSSSQSSSSPRSDC**PSKKIOLILSSSSRSSSSSSRRORPSSSSNMSSSOSSSSQSSSSSSSSSSSSSSSLSSSQSSPOSSSMJLSSSIIJSMJSSSSHIFGFC@@>?CEB*GJMSSSSSSSSSOSQSSMJSSSSSSSSSSSMSSJHGF>?@@?@KIMLISSSSMPSLHMSSSSSSSMSSSSSSSSSSSSSSSOSLSSSSSSIPSSSSSSSSSOMSSSJNSPSSLRSSOQSPSSSSSSSONPMEFA;HEGGSKMGGFFHKSSKGHJJHGEECDDCAA>+**)())3>?;:@55ESSLOSQSHKSSSSSSSSSQSPMJEESGFDDCCCFSHKSHIJQSAAAAASSSSLKSIHGGDFIJPGNJJINJGHKLI??GHJF886568:=>5<99EC:BEGESFFBFDGBFCHFLDDAFFGEDDGDSKPJHHMIMKFBCEDBCIFDJEF;@??ABBBBACGCB@CCBBELIHHDAFD9>>9FHHEKHF624.+*+,089?B+++DGGHSIPPKSS77777LSSSSSSNKNSSSSLKSSSSSSSSKNSSSSSSSSNSSSNSSSSSSSSSSIMSSSMSSSSRLSSSSSSSQOQNGAFLNMSSSSSOSSILLIJMQMIOSNQSSSSSSSSSOSSSSPSSNKIFFPSSSIJMJLSHSJJM=@<87:45PKOSSMKOSSSKKLNSLK@=HKSKSISSSSSSSNKSSNSSSSSSSSNS888779:9:999/++/04=66666;:;<BBH3212,1EIGFGM><4OSSSILHGILSSSLSSSJMSSSRSSOSQSSSSSSSSNSSSSSOJSMJQSSSSSSSSSNMQMJMSSSSSSSSQMLICEGA8IIF::JSSSSSSSSSSSSMSSSQSSSSSNSIFLOSJHBHSPSSSMLOISSSHGJFGA@@@@HFCCDCHFE@@A?B?32222FGGFGGDDLFSRSSSOSSSSSPSSNSOSSGEEJGHGAB88888FSSMSSSSSSSMIH3+++JJHKNSSBBA@IDDGSSSSSRSSSSSMSPSSSSSSSSSSSSSNSSSSSSSOSSSPSESEABASSNJSSSSSSSSSSISHBBEGCBACBSSSSQSNSSSSOSSSSSSSSSSSSSSSSSSSSSPSOMMMHSSSSSSRSSQSNOJLSSSPSSSSSSSSSSSSSSLSQSMJSSSKLSGDCC2/.,(&'&&))/=>?JHKSSSJNSSSSSSQSSSRSSSSRSSSSSSSSNSSSSSSSSSOSSSSRMINMHLHQSSSSSSRSSSFFGGFL=<??BBCBBC@KMISSSSSSSSSSSSJMSHHJLIOSSBNKJGMMSSSSSNSSSOSSSSSSSSSSQSSSSSSSSPROPPSSSRSMKSSSSSSSSSOSSSSSSSSSQSOSPSSSSSSLRLSILSSSSOSSNKKSNKLMHJKISCC@@A<@?;@AADGBCCCCELSSSSJSMJSSSSQSSOSSSSOSSSSSSRSSSSOSSSSSSSSSSSSMMSSSSSRMJSSKNSSSSSSNSSSSSSSSSSSSSSSSSSSSSSSSSSSSSSSQSSSSSSSSSSSSSSSSSSNSSSSSSSMJSSSSLSSILMGSSHSSSSSSKSSSMSSSPLSNKSSSSSRSRSRSOSSSSCA@A;=?@1000011555KSGFSSSSOSSSSLIRSSRMK?>>::FPLDSKJ@@@@@SSSRNLIBABBACQSEFSKJPKSRLNKOKBBAAE76,,,?CSSSSSSSSOSSSSSSNSSSSSSSNMSSSSSSSSSSSNSSSSSSSSSSSSSSSSSNSSPOLGFGEHKPSOHH@@@@@IHMLILSSSSSSSSSSSSSSSSSSNKP;FSFIHMGGA;BBLCSRSSOSOSSSSOSSNNKPSGFGJMHHSNSSSSSSSNJIJKSSSSSSSSNSSSSSSNSSOSQSSRRQSSSSLSSSSSSSKSSSSSQSSQSSQSMSSSSSSSSSRSQSSSONHHOSSSMJPSSSSSSOSSSNOI@D@:****8388878777754447>AA77663666556COSSSMOSSSSSOSSSSSSSSSSSSKSOSSSIGFFGHJJJHG====;;899:;<DDIHI>=>AAECEFF@G>763----1*;BRMSSSSSSLSNSSSSLSSSSSQLMSPLSKLSSNSSSSNSSSSSIIGB?JSSSSSQSSLSSSSSSSSSSNJRSSSKNSOSSSSOSSSQSSPSSSSSMJSSSSSSSSSSSSSSMSSSSSJJFFFFSSSSSSSSSSSNSSOSSRSSSSLSPSSSRSSSSSSSPSSSSSSRPSSSSSSSSSSSOKSJSRSSSRSSSSSSSSSSSSSSSSSLSSSSSSSSOSSRSSSSSSSSSSSSSSSNQSMSLSSRSOSSSSSSSSRSSNSSSSIISLRSKSMINSSR<863;>AJKRHSSSSSSSSSSSSSSMSSSSSSSOSSSSSSSSSSSSSOSPSSSOPSLSNLSJGG?FDFHGSSSSLSKNSSSSSSMQSSSSOSSSMSSSSSSSSSSSSSSSSSSSSSSOSSSSSSSSSHB=;;:8::::????HGG;E:2ICBADCFSMSPMHJHGSSSSSSSSQOMOSSOKLSSSSSRSSLSSSSSFFGHKIGMHG;++LJGHHILSSPSMJSSSOSOJJICBABBBSSSSOILSSSSNSSNQSSSSSNSSSSSSSSRSPMSSSPSSSOSQSSNSSSSSPSSSSLSSSSSQSNHSGHHJHG?SMIOPQLSSSSSSSSSSSSSSSSSKGLSJSSSSSSSNJSSLNSNSSSSSSSPSNSQSSSSRPSSSSSNSNRSSSSSRSSSSSSSSPSSSSJSSSSMJLSSSSSQPSSSSNSNLRKLKQQMSSSMKOSSSSSSSSSSSSSSSSSMSNKSSLMSSSSMJLSSSSSSSSRSSMSSLKNSSSSPSSNSSMSSSSSSSNSSSSSSMSSSPMJSSSSSSSSSSSSSSSRSSSSQMH>;3/CGSJSSSSSSSKB?<<=8S@SGO",
    },
];
    const ONT_INS3979: VerbatimSvCluster = VerbatimSvCluster {
    id: "ONT_INS3979",
    chrom: "chr21",
    pos1: 17730247,
    end1: 17730247,
    svtype: "INS",
    truth_svlen: 3979,
    flank_bp: 250,
    ref_left_anchor_250bp: b"TGGCAGTGTTCTTTAATTCAAATATGTTCTATTGCATGTATCAAAATCAGTTCGATTTAGTAAATGTTCACGTTTATTTCTGAGCAAGGGCCTTGGGTAATTTTATCTCTGCATGACTCAGTTTCCTTATTTGAAAAGTTGGTATAATAGATGTTGTTTATTTATTTATTTACTGTTAAAACCAATTCGGCCAGGCGCGGTGGCTCACGCCTGTAATCCCACCACTTTGGGAGGCCGAGGCAGGTGGATC",
    ref_right_anchor_250bp: b"CGAGGTCAGGAGATGGAGACCATCCTGGCTAACACGGAGAAACCCCGTCTCTACTAAAAAATACAAAAAATGAGCCTAGCGTGGTGGCGGGCGCCTGTAGTCCCAGCTACTCAGGAGGCTGAGGCAGGAGAATGGCGTGAACCCGGGAGGCTGGAGCTTGCAGTGAGCCGAGATCGCGCCACTGTACTCCAGCCTGGGCAACAGAGTGAGACTCCGTCTCAAACAAAAAAAAAAAAAAAAGAGAGAGAGA",
    ref_window_seq: Some(b"TGGCAGTGTTCTTTAATTCAAATATGTTCTATTGCATGTATCAAAATCAGTTCGATTTAGTAAATGTTCACGTTTATTTCTGAGCAAGGGCCTTGGGTAATTTTATCTCTGCATGACTCAGTTTCCTTATTTGAAAAGTTGGTATAATAGATGTTGTTTATTTATTTATTTACTGTTAAAACCAATTCGGCCAGGCGCGGTGGCTCACGCCTGTAATCCCACCACTTTGGGAGGCCGAGGCAGGTGGATCCCGAGGTCAGGAGATGGAGACCATCCTGGCTAACACGGAGAAACCCCGTCTCTACTAAAAAATACAAAAAATGAGCCTAGCGTGGTGGCGGGCGCCTGTAGTCCCAGCTACTCAGGAGGCTGAGGCAGGAGAATGGCGTGAACCCGGGAGGCTGGAGCTTGCAGTGAGCCGAGATCGCGCCACTGTACTCCAGCCTGGGCAACAGAGTGAGACTCCGTCTCAAACAAAAAAAAAAAAAAAAGAGAGAGAGA"),
    expected_head60: b"TGGCAGTGTTCTTTAATTCAAATATGTTCTATTGCATGTATCAAAATCAGTTCGATTTAG",
    expected_tail60: b"AGCCTGGGCAACAGAGTGAGACTCCGTCTCAAACAAAAAAAAAAAAAAAAGAGAGAGAGA",
    reads: ONT_INS3979_READS,
};

    const HIFI_SV88_READS: &[VerbatimReadWindow] = &[
    VerbatimReadWindow {
        qname: "m84101_240226_232018_s3/77663424/ccs",
        flag: 0,
        read_pos1: 42898912,
        read_end1: 42926767,
        mapq: 60,
        window_cigar: "251M1396I250M",
        sum_ins_ge20: 1396,
        sum_del_ge20: 0,
        seq_window: b"GATTTTGTATCCTGAAACTTTGCTGAAGTTGTTTATCAACTGAAGGACCTTTTGGGCCAAGACTATGGGGTTTTCTAGATATAGAATCGTGTCATCTACAAATAGAGATAGTTTCACTTCCTCTCTTCGTATCTGAATGGGCTTTATTTCTTTCTCTTGCCTGATTGCTCTGGCTAGGACTTCAATGCTATGTTGAATAGGAATGGTGATGGCATTCGTGTCTTGACACCACTTAATTTGATCCTCCCAACATTCTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTCCTGGATTCAGTCATTTATTCATAAAGGTTAAGATTTGTATTTGCAATTATCAAATGTAGTTAAAAATAGAGCAACAAGCATTTAAAAATAACTTTTAAAAGCAACATAGTAAGTGGTTACATTTTGATGATCACAAATATATGCCTACATGACAATGAGAAGCCAACCACCTAATGTTGGCCAAATAAGTCCTTCTGGCCTGGCACAGCAGTTCCTGTTATCACATTGAACAGGGATTCAAAACAGTGCTTCCCAAACAACTTGGAAGTGAGTCGAATGAGCCTAGAAAGCCATGTTAGGTGATTCAAATAGAAGTCAAGAAAAAATACATGTAAAGTGTTTGAATAAAATCATTTCAGGAAACAGAGTGGAAAAAATAATATTTTAATATTAAGATGTTATTTTAAATATAAATGAGTACCTGTATTAATAAATTAAATATCTGTTGACATTTGAATATCTCATCTATATTTCTAAAATATATAGAGATATAAAGAATTTTCAAATTGGCCAAACATATTTTTTGCTCTTAGTTGTCTTTTATTTAGGTATATGTGGTATATAGTATTATAAACATAATGGGGCATCACTTAAAAAGCAAAGACAAATAAATCATTCATAGCCTTTCAAAAGAAAGAAAAAAAAACACAGAGGCAGCCTGAATAGAATGGAGGAGGAGCCTGAAAAGCAACAGCCCATTTGCTGGAGCACTCATGGCAGATGAGCACGGTGTCTGGGATCTCAAGCTGTCCTGGTTCCAGCATCCTCCCAGAACTCCCCTTGGGAACACGTTTTACACAAAGACCTTGTTTTCCCAATGTTATAGGTGCCCAATTCTTAATTAAATCATCTCTCACCCACAATAGCCTGTGGAGACCAATGATGCCTGTGGAGAAAGAACACTTTGTTGTGTCATGTTTTGTTTTGAACATCCCTGAAAGTCTAAAAAGAAGGCACCTGACAATCATTGTAAACTGGAAAAGCCAGAAAGAGGAAAAATGGGCTCTTCAGATTCTGACTCTGTGTTTCAGGCTAAAGATTTCATTTCTACCTGAGATCATAGCATTTTGGAGCAAGGGGAATTCCTAGGATTGTCTAGGATACACTTCTGGTTCAATACAGAAAAATAGGACGATATCCCTTTACACATTTTTTACTTGTGTTCCCAATAAGAGATATTTTCCTAGAAAAGCTTATCAGGCATTTTACCCAGGCTAAGTAGAACCAAAAGTTCTATTCTATTAATGTTAACATAAAGTTAAGTTTAGAGCTCTTATTCTTAAGAGACAATATGGAGGTGGTTGCCATCTAGGAAATGAAGAAATGTAACAAGAGGTTATGTATGCAGAAGAAGCTTAAAATTCTGAGGATTTTAATGTCATTGAGATAAGCAGCAGTTGTTGTCCTTACAGAGTAGAAGGTCCAAGGTCATTCTGTACTAGGCTGCTGTCCCTCTTTTTTGTTTCCCATGATGCTGTTATCAATCTAATATGTTTCCCATTCTTTCATGATACATTACCTTCTT",
        qual_window: b"DI<IIIDIII<IIDDIIDDIIDD7DDI+DIDDII22D7IDIDDI<IIII+III7ID+IDIDIDD2D7II72IIIDIIDIIIIIDDIIDDDDDDIIDIID<IIIIDIDIDDD<<I2D2+$+DD+<D2$$D+$DDIDDII7IIDDIII2IID7DD7I+DID<II<I2ID+IDI<IDII+I7DDIDD77DDIIIDDIDDIII<IDII2ID<DD<ID<DID7D7IDDIDIDI<IIDDI+2<DIDII+ID7II7IDIDI22222222222IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIDDDDIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIDDIIIIIIIIIID<II7D+7DDIDI2I<IIIDIDIIDII+D<D2<+IDIIDD77IIDDDIDIII+D<ID7IIDDI2IIIIIIDD2D7IDDIDDI7II2IIIIIDID+III<IIIDDDIDDDDDIDIDI+IDIIDD7IIIDIIDIIDID2IIIIIIDD7DDIDIIDIDDIIDDDDID<IDD7I77DDDIIDDI<I<I7II7DIDI<IDIDI<D2II<<DIDIDDIDII<IIDIIIIDDDIDIDDIDI7IIIDID+IDIDIDIDD2I7II$IDDDDDDI<IDIDI7+7IDDDIIDID<ID7D7DDD7I7ID2I77IDDI<ID7IIIIDDI<DDDID2IIIIIIIDIIDI7IID$D22IDDII7IIDD<D2IIDI<I2IIDD+IDI<I2IIIDIDDIII<III<DDDDI7IDIIDDII<IIIDIIDII2IID2IDD77IIDI7DIDII2IIDIDIIIIIDID7IDIDDIIID<IIII+IDIIDDDII2II277I<IIIIIDD<IDIIIIDIIDDI2IIIDDIIDI<I+I7IDDIII<IIIIDDDIDDIIDDIDID<IIII7III<II7I7IDI<I<IIIIIDII+DII7IIDIIDII2IIIDDDDDDDI7IIIID27IIDIDDIIIDIIIDIDI<IIID<I<IID7IIDD<IID+IIIIIIID7IDIDI<I2ID<IIDDIIID7I77II<II<IID<IID7IIDDDII<<D2ID2+IIDD77IIDD7DIDID<ID27+ID7IDID<IIDIDI7IIII2IDDIDDIDD<ID7III<IIDDII+II+IIID<I<I7DDIDI7II7IDDD+$<DI7<ID2IIDI<IDIDDIII7IIDIIDDIII7<ID+2IIDIDID7I<IDIDIIIDIIDIDID<+IIIDDII7D<IDDI<IIDI<IDI<DIID<IIDI<IID2ID+<IDID7IIDDID7$2DD77+III2<IIIDIIDII<IDDDDIIDIDI+IIIIDDI<ID77IID7DDIIDIDID7DIDDI+D7<7ID<I<+27DDI7IDIIIII7II22DDIDID7DIDIDIDIDIDID2IIDI<IDIDIIDIDIIDIDIIDII<IDDIDIIDIIIDDI2<II<IIDDDI$IIIDI7I<ID7+IIDDDI2II+IIIIDIDDID7<I77DDIIIDID7IIIIII<IIDDIIII7II2IIIDIDI2IIIIIIDDIDIDDD2II+DI<IDIDDID+III<IIID<IIIDDDI7DDI<IDI<IIID+<II7I+IDIDIID2I<I2III<<IDII7IDIDDI<I2<DI+IDII<IIDDIDID2IIIDIDDID<D<DIDDI2D2IDIDDIIII<II<II+IDID<IIIDII<IDIIIDDDDDIIIDI<IDDID7<IDIIIDIIIDDID2IDDIDDDI2IIIDDDI+I<I$$<IIDIIDIDIDIDID7DDIDDIDDI+2ID2DDI<IDIIDIDIDIIDDI<II<IDI<IIDIDIDIDIIDII<IDIDDIDI7IIID2DDIIID<II7IIIIDIIDDD+DIIIDDIIDIDIIIIDDII7IIIDIDDIIDIIDDIIDID7+7IDIDDI",
    },
    VerbatimReadWindow {
        qname: "m84101_240226_232018_s3/201856588/ccs",
        flag: 0,
        read_pos1: 42903316,
        read_end1: 42929401,
        mapq: 60,
        window_cigar: "47M1D22M1I113M1I18M1I50M1375I250M",
        sum_ins_ge20: 1375,
        sum_del_ge20: 0,
        seq_window: b"GATTTTGTATCCTGAAACTTTGCTGAAGTTGTTTATCAACTGAAGGACTTTTGGGCCAAGACTATGGGGTTTTTCTAGATATAGAATCGTGTCATCTACAAATAGAGATAGTTTCACTTCCTCTCTTCGTATCTGAATGGGCTTTATTTCTTTCTCTTGCCTGATTGCTCTGGCTAGGACTTCAAATGCTATGTTGAATAGGAAATGGTGATGGCATTCGTGTCTTGACACCACTTAATTTGATCCTCCCAACATTCTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTCCTGGATTCAGTCATTTATTCATAAAGGTTAAGATTTGTATTTGCAATTATCAAATGTAGTTAAAAATAGAGCAACAAGCATTTAAAAATAACTTTTTAAAAGCAACATAGTAAGTGGTTACATTTTGATGATCACAAATATATGCCTACATGACAATGAGAAGCCAACCACCTAATGTTGGCCAAATAAGTCCTTCTGGCCTGGCACAGCAGTTCCTGTTATCACATTGAACAGGGATTCAAAAACAGTGCTTCCCAAACAACTTGGAAGTGAGTCGAATGAGCCTAGAAAGCCATGTTAGGTGATTCAAATAGAAGTCAAGAAAAATACATGTTAAAGTGTTTGAATAAAATCATTTCAGGAAACAGAGTGGAAAAAAATAATATTTTAATATTAAGATGTTATTTTAAATATAAATGAGTACCTGTATTAATAAATTAAATATCTGTTGACATTTGAATATCTCATCTATATTTCTAAAATATATAGAGATATAAAGAATTTTCAAATTGGCCAAACATATTTTTTTGCTCTTAGTTGTCTTTTATTTAGGTATATGTGGTATATAGTATTATAAACATAATGGGGCATCACTTAAAAAGCAAAGACAAATAAATCATTCATAGCCTTTCAAAAGAAAGAAAAAAAAACACAGAGGCAGCCTGAATAGAATGGAGGAGGAGCCTGAAAAGCAACAGCCCATTTGCTGGAGCACTCATGGCAGATGAGCACGGTGTCTGGATCTCAAGCTGTCCTGGTTCCAGCATCCCTCCCAGAACTCCCCTTGGGAACACGTTTTACACAAAGACCTTGTTTTCCCAATGTTATAGGTGCCCAATTCTTAATTAAATCATCTCTCACCCACAATAGCCTGTGGAGACCAATGATGCCTGTGGAGAAAGAACACTTTGTTGTGTCATGTTTTGTTTTGAACATCCCTGAAAGTCTAAAAAGAAGGCACCTGACAATCATTGTAAACTGGAAAAGCCAGAAAGAGGAAAAAATGGGCTCTTCAGATTCTGACTCTGTGTTTCAGGCTAAAGATTTCATTTCTACCTGAGATCATAGCATTTTGGAGCAAGGGGAATTCCTAGGGATTGTCTAGGATACACTTCTGGTTCAATACAGAAAAATAGGACGATATCCCTTTACACATTTTTTACTTGTGTTCCCAATAAGAGATATTTCCTAGAAAAGCTTATCAGGCATTTTACCCAGGCTAAGTAGAACCAAAAGTTCTATTCTATTAATGTTAACATAAAGTTAAGTTTAGAGCTCTTATTCTTAAGAGACAATATGGAGGTGGTTGCCATCTAGGAAATGAAGAAATGTAACAAGAGGTTATGTATGCAGAAGAAGCTTAAAATTCTGAGGATTTTAATGTCATTGAGATAAGCAGCAGTTGTTGTCCTTACAGAGTAGAAGGTCCAAGGTCATTCTGTACTAGGCTGCTGTCCCTCTTTTTTGTTTCCCATGATGCTGTTATCAATCTAATATGTTTCCCATTCTTTCATGATACATTACCTTCTT",
        qual_window: b"DD7IID+DDD7I2D+II77II7<DDDIDDID+IIDD<DI<D+<D72<+7III+ID7I<I+D<DDD2IID+DDDD<+DD<D<D<<+ID<DD+D<DD<DD<+727DDDDDDDD<II7+7DI7ID<D<DI<D<+<+DDDID2II<+IID<II<<II<D<+DD7IDDDDID<D<D7I+DD$I<I7<$+IDDD<<DDDDIDDID<7I+IDD7IDDDD7I<DDI<DDDD<DIDD<D7ID<+I2<+DDDDD7ID7I++22DDI<$DDDDDDDDDDDDDDDDDDDIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIID<22DIIIIIIIIIIIIIIIIIIIIIIIIIIID2<D7ID+D<DDD<D+77DDI<DD<II7IDI<IDD<IIDDD<IID<<I+DD+<7IIDDD+DDI2III<+DD<D+2<<<ID<D+II2IIIIDDI<+III7+IIID<2D<D+D<+7I<+7IDID<D+IID++<DDD<D<2I222222<2D+D<DDD72<IDDDDDID2D7I2ID7D22<DDDI7I27+7<D<IDD7I2D<D$I2DD7I<D7+<<D7+$+IDD7<$7<7<DDID+I<D+IIDDI<+IIII<7<DD<DI+ID$D$72D<2<2+DD27+++2<DDIDDDD7IDDD2II<+I+7DDID7IDDDDI<7IIDDDDIDD<<ID$II7++<+<D<$++DDDDD++DDDID7IIID<D<II<D7I<II<DD+<<+2$DI<+777+IDD+III<IDDDI<ID<D<+D<+DII+DDDDD+IIDDDD7D7ID<2DDI2DD+IDDI<IIDDD<DDDIDD<<+II<DIDDD<D<7D<DDDD+ID<77<+++2772DDDDDDDD+IID727DII7$D2+I7I+I+<2272+$DIID2227D<+DDD2DDD<7IIID+DDD7D777DDDD7IDD<<+DDDDDIDD+I2++7DI2+IID7+<<D<<I+IIIID<+IDDD<7IID<IID<DDI<7D2D+D<II<$DDDD7IID+IIIID2DI<D<2+7$7<DD2IDD227DD2DD7I27ID$IDD7IDD+IIDD<<I<D$2DID<IID<D7I72+2+7<DD2I<7<+<DDD<D<7IDDD<D+IDD<D<<ID<D<22ID7IDI2DDD<DD2IID2IIDD<D+D$D27<2$IIDI<7<<+III7<D<7ID+D7I2DD+III2II<IDDDI7DD7IDD2II<IDI<DIDI<I+I2+<D+<D<D<D+<2772+D+27IDDD7IDDD2D7I2D27D7IDDD2IDD+IIDDI<D<<IID+DDDDD<27D7IIID7IIIDDI<DD2IIDD+IDDD<2D+<DD<DI7I<D$ID<2<<ID<DDID72II<D$I7IIID7ID++DDDD7I$IIIIID2II<D7<I<DD+<I<DDD<D<DDDD<II<77I<D7IIDD<II<D+II+DD7IDDDDDD<D<DD<D$DD<+ID+<<I2II<7IDI777D2II22IDD+DD7IDDD<D<2D<D7I+I<<IDD<D++<DIDDD7ID<DD+<+2II+IID7+7D2D7DIID<+27DDDI2ID2D++I7<72$77+2+7DD7+DIID<DIDD<D7I<D7IIID2IID7I<D27+77+277I2IIID2I<<<DI<DDDI2DDDDIDI<DD7IIDDI2DD<IIDDDD<D<DIDDI<DI<IDD7D<2DDDD7ID$ID7IDID7I<+<DD+I7IIDDDID7ID+<DDI<<IDD7I+IDDDDDDD<DDDD<<ID<2D2III2D<DD++<D7IID72DDD<DDIDDDD+<ID<DD+DDDID<2DD7I+ID<7+7+77++27DD7I<I7ID$DDI<DDDD<DD7I<DD+DDD2IID<+D27IID+D<2DI<+<DDD<DD2D7D<<27<DDIDDD72+D2IID+D<+II<DDD2DD<DDID7IDI<DI",
    },
    VerbatimReadWindow {
        qname: "m84101_240226_212100_s2/16583243/ccs",
        flag: 16,
        read_pos1: 42904984,
        read_end1: 42927440,
        mapq: 60,
        window_cigar: "251M1343I250M",
        sum_ins_ge20: 1343,
        sum_del_ge20: 0,
        seq_window: b"GATTTTGTATCCTGAAACTTTGCTGAAGTTGTTTATCAACTGAAGGACCTTTTGGGCCAAGACTATGGGGTTTTCTAGATATAGAATCGTGTCATCTACAAATAGAGATAGTTTCACTTCCTCTCTTCGTATCTGAATGGGCTTTATTTCTTTCTCTTGCCTGATTGCTCTGGCTAGGACTTCAATGCTATGTTGAATAGGAATGGTGATGGCATTCGTGTCTTGACACCACTTAATTTGATCCTCCCAACATTCTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTCCTGGATTCAGTCATTTATTCATAAAGGTTAAGATTTGTATTTGCAATTATCAAATGTAGTTAAAAATAGAGCAACAAGCATTTAAAAATAACTTTTAAAAGCAACATAGTAAGTGGTTACATTTTGATGATCACAAATATATGCCTACATGACAATGAGAAGCCAACCACCTAATGTTGGCCAAATAAGTCCTTCTGGCCTGGCACAGCAGTTCCTGTTATCACATTGAACAGGGATTCAAAAACAGTGCTTCCCAAACAACTTGGAAGTGAGTCGAATGAGCCTAGAAAGCCATGTTAGGTGATTCAAATAGAAGTCAAGAAAAAATACATGTAAAGTGTTTGAATAAAATCATTTCAGGAAACAGAGTGGAAAAAATAATATTTTAATATTAAGATGTTATTTTAAATATAAATGAGTACCTGTATTAATAAATTAAATATCTGTTGACATTTGAATATCTCATCTATATTTCTAAAATATATAGAGATATAAAGAATTTTCAAATTGGCCAAACATATTTTTTGCTCTTAGTTGTCTTTTATTTAGGTATATGTGGTATATAGTATTATAAACATAATGGGGCATCACTTAAAAAGCAAAGACAAATAAATCATTCATAGCCTTTCAAAAGAAAGAAAAAAAAACACAGAGGCAGCCTGAATAGAATGGAGGAGGAGCCTGAAAAGCAACAGCCCATTTGCTGGAGCACTCATGGCAGATGAGCACGGTGTCTGGGATCTCAAGCTGTCCTGGTTCCAGCATCCCTCCCAGAACTCCCCTTGGGAACACGTTTTACACAAAGACCTTGTTTTCCCAATGTTATAGGTGCCCAATTCTTAATTAAATCATCTCTCACCCACAATAGCCTGTGGAGACCAATGATGCCTGTGGAGAAAGAACACTTTGTTGTGTCATGTTTTGTTTTGAACATCCCTGAAAGTCTAAAAAGAAGGCACCTGACAATCATTGTAAACTGGAAAAGCCAGAAAGAGGAAAAATGGGCTCTTCAGATTCTGACTCTGTGTTTCAGGCTAAAGATTTCATTTCTACCTGAGATCATAGCATTTTGGAGCAAGGGGAATTCCTAGGGATTGTCTAGGATACACTTCTGGTTCAATACAGAAAAATAGGACGATATCCCTTTACACATTTTTTACTTGTGTTCCAATAAGAGATATTTTCCTAGAAAAGCTTATCAGGCATTTTACCCAGGCTAAGTAGAACCAAAAGTTCTATTCTATTAATGTTAACATAAAGTTAAGTTTAGAGCTCTTATTCTTAAGAGACAATATGGAGGTGGTTGCCATCTAGGAAATGAAGAAATGTAACAAGAGGTTATGTATGCAGAAGAAGCTTAAAATTCTGAGGATTTTAATGTCATTGAGATAAGCAGCAGTTGTTGTCCTTACAGAGTAGAAGGTCCAAGGTCATTCTGTACTAGGCTGCTGTCCCTCTTTTTTGTTTCCCATGATGCTGTTATCAATCTAATATGTTTCCCATTCTTTCATGATACATTACCTTCTT",
        qual_window: b"IIIII2DII<IDDDIIDIIID7IIIIIIII2IIDIIDIIIIIIII<IIDIII<II7IDIIIIIIIIII2$III7IIIIIIIIIIIIII2IIIIIIIIIIIIIIIIIIIIIIII<IIIIII<DIIDID<IIIIIIIIIIII7<IIDIII<III+IIIIIIIDIIIIIDIIIIIDIIIIDIIIIIIIII<IIIIIIIIIIIIDIIIIDII<2IDIII<IIIII7IIIIIIIDIIIIIIIIDIIIIDIII<IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII$IDII<IIIIIIIIIIIDII<IIIIIDIDIIII7III<IIIIIIIII<IIDIIIIIIIII7IIIIII<IIII7III7II7IIIIIIIIIDDIIIIIIDIII<DIIDIDIIIIIIIIIDIIDIIIIIDIIIIIIDIIIIDDIIIDDIDDIIIIIIIIDIIIIIIIIDIDID<I+IIIIDI<I2IDIIIDIIIIIDIIIII2IDIIDIIIII7IIIDIDIIIIII<IIIIIIIIIIII+IIIIIIIIDIIIIIIIIII<II<IIIIIIIDIIIIIDIIIIIDDIIIIDIIIII7IIDIDDIIIIDIIIIIIIIDIDIIIDDIII2<IIII+IIIIIIDIIDIIIIIIIIIIIII2IIIIIIIII2IIIIIIIIIIDIIIII7IIDIIIIIDIIIIIIIIIIIIIIIIII7II7IIIIIDDIIIDDIDIIIIIIIDIIIIIIIIDIIIIIIIIIIIIII7IIIIIIIDIIIIIIIIIIII<III+IIIII7IIIDIIIII<IIIIII7<IIDIIIDI<II<IIIIIIIII77<IIIIIII2IIIIIIDIIIIIIDIIDIIIIIDIIIIDDIIIIIIIII<IIIIDIIID2IIIIIIIIIIID2DDIIDIIDD2+D2D<DIIIIIIIIIIDID2IIII2III<IIIIIIIII$IIIIDDIDIIIIDIIIIIIIIIIIDIIDII<IDIDIIIII<DII<IIIII+DII7DIIIDI$<IIIIIII7II7IIIIIIIII7DIIIIII2II<IIIIDIIIII7II<IIIDIIIIIIIDIII<I2IIIIIII7IIII7IIIIIIIII<IDIDI27DIIDIIIIIIDII<IIIIIIIIII7I<II<IIIIIIIIIIIIIIIIIIDIIIIIIIDIIIIIIIIDIIIIDIIIIDIDDIII7IDIDIDIDIII<II<D2DIIDII7IIIIII7IIII7IIII+IIDIIIII+IIIIDIIIDIIII7IIIIDIIIDIIIIIIIIIIIIIIIDIIIDIIID2IDIIIIIIIIDIIIIIIII<IIIIIIIIIIII<2IIDIIIIIIIIIIIDIIIIDIIIIDDDIIDIIII+IIIIIIIIII7IIIII<D+I7IIIIII+IIIIIDIIII<III<IIIII$DIID<IIIIIIDIIIIIII<IIIIII<DIIDIIIIIIIII<IIDD2IIIIIIII<IIIIDDIIIIDIDIIIIDIIIIIIIDIDIIIIIID2IIIIIIII2IIIII7III<II<<IIIIIIIIIIDIIIDIIDIIIII<IIIIIIIIIIIIIIIII<II2IIIII$7IIIIIIIDIIIIIIIIIDIIIIDDIIIDIIDIIDIIIIDIIIIII<IIDI<ID<II2<IIIDIIDDIIDIIIIIII7$IIIIIII++IIIIIIDIIII<IID+<II<IIIIIIIIDIIIIIIIIII$IIIIIIIIIII2IIIIIIIIIDIII<7IIDIIIDIIIIIIIIIIIIIIDIIIIIIIII<IIIIIII2D<IDII<IIIIIIIIIIIIIIIIDIII+IIIIII7II<IIIIIIDIIIIIDIIIIIIIDIIIII",
    },
    VerbatimReadWindow {
        qname: "m84101_240226_212100_s2/7275863/ccs",
        flag: 0,
        read_pos1: 42905104,
        read_end1: 42927517,
        mapq: 60,
        window_cigar: "251M1342I250M",
        sum_ins_ge20: 1342,
        sum_del_ge20: 0,
        seq_window: b"GATTTTGTATCCTGAAACTTTGCTGAAGTTGTTTATCAACTGAAGGACCTTTTGGGCCAAGACTATGGGGTTTTCTAGATATAGAATCGTGTCATCTACAAATAGAGATAGTTTCACTTCCTCTCTTCGTATCTGAATGGGCTTTATTTCTTTCTCTTGCCTGATTGCTCTGGCTAGGACTTCAATGCTATGTTGAATAGGAATGGTGATGGCATTCGTGTCTTGACACCACTTAATTTGATCCTCCCAACATTCTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTCCTGGATTCAGTCATTTATTCATAAAGGTTAAGATTTGTATTTGCAATTATCAAATGTAGTTAAAAATAGAGCAACAAGCATTTAAAAATAACTTTTAAAAGCAACATAGTAAGTGGTTACATTTTGATGATCACAAATATATGCCTACATGACAATGAGAAGCCAACCACCTAATGTTGGCCAAATAAGTCCTTCTGGCCTGGCACAGCAGTTCCTGTTATCACATTGAACAGGGATTCAAAAACAGTGCTTCCCAAACAACTTGGAAGTGAGTCGAATGAGCCTAGAAAGCCATGTTAGGTGATTCAAATAGAAGTCAAGAAAAAATACATGTAAAGTGTTTGAATAAAATCATTTCAGGAAACAGAGTGGAAAAAATAATATTTTAATATTAAGATGTTATTTTAAATATAAATGAGTACCTGTATTAATAAATTAAATATCTGTTGACATTTGAATATCTCATCTATATTTCTAAAATATATAGAGATATAAAGAATTTTCAAATTGGCCAAACATATTTTTTGCTCTTAGTTGTCTTTTATTTAGGTATATGTGGTATATAGTATTATAAACATAATGGGGCATCACTTAAAAAGCAAAGACAAATAAATCATTCATAGCCTTTCAAAAGAAAGAAAAAAAAACACAGAGGCAGCCTGAATAGAATGGAGGAGGAGCCTGAAAAGCAACAGCCCATTTGCTGGAGCACTCATGGCAGATGAGCACGGTGTCTGGGATCTCAAGCTGTCCTGGTTCCAGCATCCCTCCCAGAACTCCCCTTGGGAACACGTTTTACACAAAGACCTTGTTTTCCCAATGTTATAGGTGCCCAATTCTTAATTAAATCATCTCTCACCCACAATAGCCTGTGGAGACCAATGATGCCTGTGGAGAAAGAACACTTTGTTGTGTCATGTTTTGTTTTGAACATCCCTGAAAGTCTAAAAAGAAGGCACCTGACAATCATTGTAAACTGGAAAAGCCAGAAAGAGGAAAAAATGGGCTCTTCAGATTCTGACTCTGTGTTTCAGGCTAAAGATTTCATTTCTACCTGAGATCATAGCATTTTGGAGCAAGGGGAATTCCTAGGGATTGTCTAGGATACACTTCTGGTTCAATACAGAAAAATAGGACGATATCCCTTTACACATTTTTTACTTGTGTTCCCAATAAGAGATATTTTCCTAGAAAAGCTTATCAGGCATTTTACCCAGGCTAAGTAGAACCAAAAGTTCTATTCTATTAATGTTAACATAAAGTTAAGTTTAGAGCTCTTATTCTTAAGAGACAATATGGAGGTGGTTGCCATCTAGGAAATGAAGAAATGTAACAAGAGGTTATGTATGCAGAAGAAGCTTAAAATTCTGAGGATTTTAATGTCATTGAGATAAGCAGCAGTTGTTGTCCTTACAGAGTAGAAGGTCCAAGGTCATTCTGTACTAGGCTGCTGTCCCTCTTTTTTGTTTCCCATGATGCTGTTATCAATCTAATATGTTTCCCATTCTTTCATGATACATTACCTTCTT",
        qual_window: b"II7IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII7IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIDIIIIIIIIIIIIIIIIIIIIIIIIIIIII2IIIIIIIIIIIIIIIIIIIIIIIIIIDIIIIIIIIIIIIIIIIIIIIII+IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII2IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIDI7IIIIIIIIIIIIIIIIIIIIIDIIIIIIIIDIIIIIIIIIIIIIIIIIIIIIDIIIIIIDIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIDIIIIIIIIIIIIDIIIIIIDIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIDIIIIIIIIIIIIIIIIIIIIIDIIIIIIIIIIIIIIIIIIIIIIIII<IIIIIIIIIIIII7IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIDIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII+IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII<IIIIIIIIIII2IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIDIIIDIIIIDIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII<IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIDIIIIIIIIIIIIIIIIIIIIIIIIIIIIDIIIIIIIIIIIIDIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII+IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII<IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIDIIIIIIIIIIIIIIIDIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIDIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIDIIIIIIIIIIIIIIIDIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIDIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIDIIIIIIIIIIIIIIIIIIIIIIDIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIDIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII",
    },
    VerbatimReadWindow {
        qname: "m84101_240226_232018_s3/158403646/ccs",
        flag: 0,
        read_pos1: 42906084,
        read_end1: 42926625,
        mapq: 60,
        window_cigar: "251M1313I250M",
        sum_ins_ge20: 1313,
        sum_del_ge20: 0,
        seq_window: b"GATTTTGTATCCTGAAACTTTGCTGAAGTTGTTTATCAACTGAAGGACCTTTTGGGCCAAGACTATGGGGTTTTCTAGATATAGAATCGTGTCATCTACAAATAGAGATAGTTTCACTTCCTCTCTTCGTATCTGAATGGGCTTTATTTCTTTCTCTTGCCTGATTGCTCTGGCTAGGACTTCAATGCTATGTTGAATAGGAATGGTGAAGGCATTCGTGTCTTGACACCACTTAATTTGATCCTCCCAACATTCTTTTTTTTTTTTTTTTTTTTTTTTTTTTCCTGGATTCAGTCATTTATTCATAAAGGTTAAGATTTGTATTTGCAATTATCAAATGTAGTTAAAAATAGAGCAACAAGCATTTAAAAATAACTTTTAAAAGCAACATAGTAAGTGGTTACATTTTGATGATCACAAATATATGCCTACATGACAATGAGAAGCCAACCACCTAATGTTGGCCAAATAAGTCCTTCTGGCCTGGCACAGCAGTTCCTGTTATCACATTGAACAGGGATTCAAAAACAGTGCTTCCCAAACAACTTGGAAGTGAGTCGAATGAGCCTAGAAAGCCATGTTAGGTGATTCAAATAGAAGTCAAGAAAAAATACATGTAAAGTGTTTGAATAAAATCATTTCAGGAAACAGAGTGGAAAAAATAATATTTTAATATTAAGATGTTATTTTAAATATAAATGAGTACCTGTATTAATAAATTAAATATCTGTTGACATTTGAATATCTCATCTATATTTCTAAAATATATAGAGATATAAAGAATTTTCAAATTGGCCAAACATATTTTTTGCTCTTAGTTGTCTTTTATTTAGGTATATGTGGTATATAGTATTATAAACATAATGGGGCATCACTTAAAAAGCAAAGACAAATAAATCATTCATAGCCTTTCAAAAGAAAGAAAAAAAAACACAGAGGCAGCCTGAATAGAATGGAGGAGGAGCCTGAAAAGCAACAGCCCATTTGCTGGAGCACTCATGGCAGATGAGCACGGTGTCTGGGATCTCAAGCTGTCCTGGTTCCAGCATCCCTCCCAGAACTCCCCTTGGGAACACGTTTTACACAAAGACCTTGTTTTCCCAATGTTATAGGTGCCCAATTCTTAATTAAATCATCTCTCACCCACAATAGCCTGTGGAGACCAATGATGCCTGTGGAGAAAGAACACTTTGTTGTGTCATGTTTTGTTTTGAACATCCCTGAAAGTCTAAAAAGAAGGCACCTGACAATCATTGTAAACTGGAAAAGCCAGAAAGAGGAAAAAAATGGGCTCTTCAGATTCTGACTCTGTGTTTCAGGCTAAAGATTTCATTTCTACCTGAGATCATAGCATTTTGGAGCAAGGGGAATTCCTAGGGATTGTCTAGGATACACTTCTGGTTCAATACAGAAAAATAGGACGATATCCCTTTACACATTTTTTACTTGTGTTCCCAATAAGAGATATTTTCCTAGAAAAGCTTATCAGGCATTTTACCCAGGCTAAGTAGAACCAAAAGTTCTATTCTATTAATGTTAACATAAAGTTAAGTTTAGAGCTCTTATTCTTAAGAGACAATATGGAGGTGGTTGCCATCTAGGAAATGAAGAAATGTAACAAGAGGTTATGTATGCAGAAGAAGCTTAAAATTCTGAGGATTTTAATGTCATTGAGATAAGCAGCAGTTGTTGTCCTTACAGAGTAGAAGGTCCAAGGTCATTCTGTACTAGGCTGCTGTCCCTCTTTTTTGTTTCCCATGATGCTGTTATCAATCTAATATGTTTCCCATTCTTTCATGATACATTACCTTCTT",
        qual_window: b"IIDIIIIIIIDIII<IIIIIIIDIIIIIIIIIIIIIIIIDIIII$IIIIDIIIDIIIIIIDIIIII<IIIIIIIIIIIIIIIIIIIIIIIIIDIIIIIIIIIII+IIIIIIIIIIIIIIIIIDIIIIIDIIIIIIIII7IIIDIIIDIIIIIIDIIIIIIIIIIIIIIIIIDIIIIIII7IIIIIIIIIIIIIIIDIIIIIIIIDIIIID+I+IIIIIIIIDIIIIII+IIIII<I<IIIIIDII<II<IIIIII$IIIIIIIIIIIIIIIIIIIIIIIIIIIDIIIIIIIIIIIIIIIIIIIIIIIIIDIIIIIIIDIIDIIDIIIIIIIIIIIIIIIIIIIIIDIIIIIIIII7IIIIIIIIDII2IIIIIIIIDIIIDIIIIIIIIIIIII<IIIIIIIIII<III2IIIIIDII2IIIIIIIIIIIIIIIIIIIIIIIIIII<IIIDII+IIIIIIIIII7IIIIIIIIIDIDIIIDIDIIDIIIIIIDIIIIIIIIIIIIIIDIIIIIIII<IIIIII7IIIIDIIIIIII2IIIIIIDIIIIIIIIIIIII7$IDIIIIIIIIIIIIIIDI<7IIIIIIIIIIII2IIIIIIIIIIIII<IIIIIIIIIIIIDIIIIIDIIIIIIDIIIIIIIIIIIII7IIIIIIII7I7IIIIII<III+IIIIIIIIIIIIIIIIIIDIIIDIIIII2IIIIIIIIDIIIIIIIIIIIIIIIIIIIIIIIIIIDIII7IIIII22IIIDIIIIIIIIIIII<IIIDIIIIIIIIIIIIDIIIII<IIII2IIIIIIDIDIIIIIIDIIIIIIIIIIIIIIIIID+IIIDDIII7IIIIIIIIIIIIIDIIIIIIIIIDIIIIIIII2IIIIIIIIIII+IIIIIIDIIDIIIIIIIIIIIIIIIIIDI7IDIII7IIIDIIID$IIIIIIIIIIIII7$IIIIDIIIIIIIIIIIDIIIIIIIIIDIIIDIIIII7IIIIDIIIDIIIII<IIIIIIIIII7IIID<IIIIIIIIIDDIII<IIIIIIIIIIII+IIII<IIIDIIIIII7III<IIIIIII$7IIIIIDIIIIIIID2IIIIIIIDIIII7IIIIDIIIDIIIIIIIIIII$IID<IIIIIIIIIIIII<IIIIIIIIIIIIDIIIIIIIIIIIIII+IIDIIIIIIIDID<IIII7IIDIIIDIIIIIIIIIIIIIIIDIIIIIIIIDIIIIIIIIIDIIIIIIIIIII7IIIIIDIIIIIDIIIIIIIIIIIIDIIIIIIIIIIIIIDII$<IIII<I$IIIIIIIDIIIIIIIIIIIIIIIDIIIIIIIIIIIIIIIII7IIIIIIIIIDIIIIIIIIIIIIIIIIIIIIDIII<IIIIDI7IIIIIIIIIIIDIIIIIIIIII<IIIIIIIIIII7IDIIIIIIIII+III2<D+IIIIIIII2IIIIIDID+<<IIIIIIDIIIIIIIDIIIIIIIIIIIII2IIIDIIIDIIIIIIIIIIIIIIID<IIII2IIIIIIIIIIIID2IDIDIIIIIIDIIIIIIIII7III7I2IIIIIIII2IIIIDIIIIIIIIIII2IIIIIDIIIII2DIIDIIII<IIDIIIIDIIIIIIDI<IIII<II<IIIIIDIIIIIIIIIIIIIDDIIIIIIIDDIIIII7III7IIIIIIII2IIIIIIIIII7IIIIIDIII<IIIIIIIIIIIIIIIIIIIIIIIIIIIDII2IIIDII7IIIIIIIIIIIDIIIIDIIIDIIII2IIIIII<II7IIIIIIIDIIIDIIIIIIDII2IIIIIDII<II7DI7DIIIII<IIIIIDIIDIDIIII",
    },
    VerbatimReadWindow {
        qname: "m84101_240226_232018_s3/218433378/ccs",
        flag: 16,
        read_pos1: 42906195,
        read_end1: 42935973,
        mapq: 60,
        window_cigar: "251M1345I250M",
        sum_ins_ge20: 1345,
        sum_del_ge20: 0,
        seq_window: b"GATTTTGTATCCTGAAACTTTGCTGAAGTTGTTTATCAACTGAAGGACCTTTTGGGCCAAGACTATGGGGTTTTCTAGATATAGAATCGTGTCATCTACAAATAGAGATAGTTTCACTTCCTCTCTTCGTATCTGAATGGGCTTTATTTCTTTCTCTTGCCTGATTGCTCTGGCTAGGACTTCAATGCTATGTTGAATAGGAATGGTGATGGCATTCGTGTCTTGACACCACTTAATTTGATCCTCCCAACATTCTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTCCTGGATTCAGTCATTTATTCATAAAGGTTAAGATTTGTATTTGCAATTATCAAATGTAGTTAAAAATAGAGCAACAAGCATTTAAAAATAACTTTTAAAAGCAACATAGTAAGTGGTTACATTTTGATGATCACAAATATATGCCTACATGACAATGAGAAGCCAACCACCTAATGTTGGCCAAATAAGTCCTTCTGGCCTGGCACAGCAGTTCCTGTTATCACATTGAACAGGGATTCAAAAACAGTGCTTCCCAAACAACTTGGAAGTGAGTCGAATGAGCCTAGAAAGCCATGTTAGGTGATTCAAATAGAAGTCAAGAAAAAATACATGTAAAGTGTTTGAATAAAATCATTTCAGGAAACAGAGTGGAAAAATAATATTTTAATATTAAGATGTTATTTTAAATATAAATGAGTACCTGTATTAATAAATTAAATATCTGTTGACATTTGAATATCTCATCTATATTTCTAAAATATATAGAGATATAAAGAATTTTCAAATTGGCCAAACATATTTTTTGCTCTTAGTTGTCTTTTATTTAGGTATATGTGGTATATAGTATTATAAACATAATGGGGCATCACTTAAAAAGCAAAGACAAATAAATCATTCATAGCCTTTCAAAAGAAAGAAAAAAAAACACAGAGGCAGCCTGAATAGAATGGAGGAGGAGCCTGAAAAGCAACAGCCCATTTGCTGGAGCACTCATGGCAGATGAGCACGGTGTCTGGGATCTCAAGCTGTCCTGGTTCCAGCATCCCTCCCAGAACTCCCCTTGGGAACACGTTTTACACAAAGACCTTGTTTTCCCAATGTTATAGGTGCCCAATTCTTAATTAAATCATCTCTCACCCACAATAGCCTGTGGAGACCAATGATGCCTGTGGAGAAAGAACACTTTGTTGTGTCATGTTTTGTTTTGAACATCCCTGAAAGTCTAAAAAGAAGGCACCTGACAATCATTGTAAACTGGAAAAGCCAGAAAGAGGAAAAAATGGGCTCTTCAGATTCTGACTCTGTGTTTCAGGCTAAAGATTTCATTTCTACCTGAGATCATAGCATTTTGGAGCAAGGGGAATTCCTAGGGATTGTCTAGGATACACTTCTGGTTCAATACAGAAAAATAGGACGATATCCCTTTACACATTTTTTACTTGTGTTCCCAATAAGAGATATTTTCCTAGAAAAGCTTATCAGGCATTTTACCCAGGCTAAGTAGAACCAAAAGTTCTATTCTATTAATGTTAACATAAAGTTAAGTTTAGAGCTCTTATTCTTAAGAGACAATATGGAGGTGGTTGCCATCTAGGAAATGAAGAAATGTAACAAGAGGTTATGTATGCAGAAGAAGCTTAAAATTCTGAGGATTTTAATGTCATTGAGATAAGCAGCAGTTGTTGTCCTTACAGAGTAGAAGGTCCAAGGTCATTCTGTACTAGGCTGCTGTCCCTCTTTTTTGTTTCCCATGATGCTGTTATCAATCTAATATGTTTCCCATTCTTTCATGATACATTACCTTCTT",
        qual_window: b"IIIIIIIIIIIDIIIIDIIIIIDIIIIIIIIIIIIIIIIIIIIIIDIIIIIIIIIDIIIDIIIIIIIIIDIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIDIII<IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIDIIIDIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII+IDIIIIIIIIIIIIIIIIIIIIIIIDIIIIIIIIII<IIIIIIIIIIIIIIIII<IIIIIIIIIIIDIIIIIIIIIIIIIIIIIIIIIDIIIIIIIIIIIDIIIIIIIIIIIIIIIDIIIIIIIIIIIIIIIIIIII7IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIDIIIIIIIIIDIIIIIIIIIIDIIII<IIIIIIIIIIIIIIIIIIIIIDIIIIDIIIIIIIIIIIIIIIIIII7IIIIIIIIIIDIIIIIIIIIIIIIIIIIDIIIIIIIIIIIIIIIIIIIIIIIIIIIIII<IIIIIIIIIII<IIIIIIIIIIIIIIIIIIIIIIIDIIIIIDIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIDIIIIIDIIIIIIIIIIDIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII<IIIIIDIIIIIIIIIIIIIIIIIIIIII<IIIIIIIIIIIIDIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII2IIIIIIIII7IIIIIIIIIIII<IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIDIIIIIIIII$IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIDIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII<II2IIIIIIIIIIIIIIIIIIIIIIIII<IIIIDIIIIIIIIIDIIDIIIIIIIIIIIIII<IIIIIIIIDIIIIIIIII7IIIIIIIIIIIIIIIIIIIIIIIIIIDIIIIIIIIIIIIIIIIIIIIIIIIIIIDIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIDIIIIIIIIIIIIDIIIIIIIIIIIII2IIII<IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIDIIIIDIIIIIIIII+IIIDIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII2IIII7IIIIIIIIIDIIIIIIIIIIIIIIIIDIDIIDIIIII7IIIIIIIIIIIIIIIIIIIIIIIIIIIII2IIII<IIIIIIIIIIIIDIIIDIIIIIIIII<IIIIIIIIIIIIIDIIIIIIIIIIIDIIII7IIIIIIIIIIIIIIIIIIDIIIIIIIIIIIIIIIIIIIDIIIIIIIIIIIIIIDIIIIIIIIIIIIIIIIDIIIIDIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII<IIIIIIIIIIIIIIIIIIIIIIIIIIIIIII7IIIIIIIIIIIIIIDIIIIDIDIIIIIIIIIIIIIIIIIIIIIIDIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIDIIIIIII7IIIIIIDIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIDIIIII",
    },
];
    const HIFI_SV88: VerbatimSvCluster = VerbatimSvCluster {
    id: "HIFI_SV88",
    chrom: "chr11",
    pos1: 42923973,
    end1: 42923973,
    svtype: "INS",
    truth_svlen: 1333,
    flank_bp: 250,
    ref_left_anchor_250bp: b"GATTTTGTATCCTGAAACTTTGCTGAAGTTGTTTATCAACTGAAGGACCTTTTGGGCCAAGACTATGGGGTTTTCTAGATATAGAATCGTGTCATCTACAAATAGAGATAGTTTCACTTCCTCTCTTCGTATCTGAATGGGCTTTATTTCTTTCTCTTGCCTGATTGCTCTGGCTAGGACTTCAATGCTATGTTGAATAGGAATGGTGATGGCATTCGTGTCTTGACACCACTTAATTTGATCCTCCCAA",
    ref_right_anchor_250bp: b"ATTCTTAAGAGACAATATGGAGGTGGTTGCCATCTAGGAAATGAAGAAATGTAACAAGAGGTTATGTATGCAGAAGAAGCTTAAAATTCTGAGGATTTTAATGTCATTGAGATAAGCAGCAGTTGTTGTCCTTACAGAGTAGAAGGTCCAAGGTCATTCTGTACTAGGCTGCTGTCCCTCTTTTTTGTTTCCCATGATGCTGTTATCAATCTAATATGTTTCCCATTCTTTCATGATACATTACCTTCTT",
    ref_window_seq: Some(b"GATTTTGTATCCTGAAACTTTGCTGAAGTTGTTTATCAACTGAAGGACCTTTTGGGCCAAGACTATGGGGTTTTCTAGATATAGAATCGTGTCATCTACAAATAGAGATAGTTTCACTTCCTCTCTTCGTATCTGAATGGGCTTTATTTCTTTCTCTTGCCTGATTGCTCTGGCTAGGACTTCAATGCTATGTTGAATAGGAATGGTGATGGCATTCGTGTCTTGACACCACTTAATTTGATCCTCCCAACATTCTTAAGAGACAATATGGAGGTGGTTGCCATCTAGGAAATGAAGAAATGTAACAAGAGGTTATGTATGCAGAAGAAGCTTAAAATTCTGAGGATTTTAATGTCATTGAGATAAGCAGCAGTTGTTGTCCTTACAGAGTAGAAGGTCCAAGGTCATTCTGTACTAGGCTGCTGTCCCTCTTTTTTGTTTCCCATGATGCTGTTATCAATCTAATATGTTTCCCATTCTTTCATGATACATTACCTTCTT"),
    expected_head60: b"GATTTTGTATCCTGAAACTTTGCTGAAGTTGTTTATCAACTGAAGGACCTTTTGGGCCAA",
    expected_tail60: b"CCCATGATGCTGTTATCAATCTAATATGTTTCCCATTCTTTCATGATACATTACCTTCTT",
    reads: HIFI_SV88_READS,
};

    const HIFI_SV19_READS: &[VerbatimReadWindow] = &[
    VerbatimReadWindow {
        qname: "m84101_240226_232018_s3/46534097/ccs",
        flag: 16,
        read_pos1: 101674481,
        read_end1: 101710415,
        mapq: 60,
        window_cigar: "251M3190D186M1D63M",
        sum_ins_ge20: 0,
        sum_del_ge20: 3190,
        seq_window: b"TTGCTTGAACCCAGGAAGTGGAAGTTGCAGTGAGCCGTGATCACGCCATTGTACTCCAGCCTGGGCAACAAGAGAAATTCTGTCTCAAAAAAAAAAAAAAGAAATAACATATTTAAGATTTGCTTTAAAATAATCTGAAGGCAGAGTTAGTGGTTGTGATAATTAATATTAGATATCAAATTGATTGGATTGACAGATGCCTAGATGCTGAATCATTGTTTCTAGGTGTGTCTGTGAGGGTGTTTCCGGAGGAGATGTACTTGTCCACTAAAAACATCGTGGGCCCAGTGTGGTGCCTCACACTTCTAATCCCAGCAGTTTGGGAGGCTGAGGTGGGCGGATGGCTTGAGTCCAGTAGCTGGAGACCAGCCTGAGGAACATGATGAAACCTTATGTCTACAAAAAATACAAAAATTAGCCAGGTGTGGTAGTGTATACTATAGTCCCAGCTACTTGGGAGGCTGAGGTGGGAGGATGGCTTGAGCCCAGAGGAGGAGGTT",
        qual_window: b"IDD$I7DI7DI2II<IDD<I$IDDIDDDIDIDIDI<2ID++<IDDI<IIDD27DDI<IDI<DII+DI<DDDDD<ID2I2DIDIDIDDIIIIIIIIIIII2DIIDIIDDIIIIIDD+<D<D7DDII+III<II<7DD27DI$7DDIDID7DII+77++2IIIDIDIDDDD<IDIIII7DIDIDDIIDI<II7D77IDIIDI<IIDIIDDIDID7DIIDDII7DIII+IDIDI<DDIDIII7IDIIDI7I<II<ID72DIIDIDDII<IDIIIDI++2IDDIII+II7I<7DII<IDI<IDI7<7IDDIIDIII+D2DID<D7DI+D+D+IDII7DDI2DI<D7I7DIDDIDDD<IDIDD2II<IDI<2IDI<<DII<I<DIID7D+IIDI<IDIDDDDIDDIIIII7IIDIIII7IDI<I7II+DDII<D7DDDDDDD7+7<D<DII2D<7+D7<$+I++D7DDDDI<III7II<77D7D++DDDII+IDII<ID7II<ID",
    },
    VerbatimReadWindow {
        qname: "m84101_240226_232018_s3/202642559/ccs",
        flag: 16,
        read_pos1: 101679474,
        read_end1: 101716546,
        mapq: 60,
        window_cigar: "86M1D155M1I9M3190D28M1I222M",
        sum_ins_ge20: 0,
        sum_del_ge20: 3190,
        seq_window: b"TTGCTTGAACCCAGGAAGTGGAAGTTGCAGTGAGCCGTGATCACGCCATTGTACTCCAGCCTGGGCAACAAGAGAAATTCTGTCTCAAAAAAAAAAAAAGAAATAACATATTTAAGATTTGCTTTAAAATAATCTGAAGGCAGAGTTAGTGGGTGTGATAATTAATATTAGATATCAAATTGATTGGATTGACAGATGCCTAGATGCTGAATCATTGTTTCTAGGTGTGTCTGTGAGGGTGTTTTCCGGAGGAGATGTACTTGTCCACTAAAAACATCGTTGGGCCCAGTGTGGTGCCTCACACTTCTAATCCCAGCAGTTTGGGAGGCTGAGGTGGGCGGATGGCTTGAGTCCAGTAGCTGGAGACCAGCCTGAGGAACATGATGAAACCTTATGTCTACAAAAAATACAAAAATTAGCCAGGTGTGGTAGTGTATACCTATAGTCCCAGCTACTTGGGAGGCTGAGGTGGGAGGATGGCTTGAGCCCAGAGGAGGAGGTT",
        qual_window: b"D2D<IDDI+7I+2I7I+DDI<ID+2+<D2DDDDDI2DDDDI<7<DI72I2<2<+DI7DDD$D2I2<7$DI<++DII7D2<22D<IDIIIIIIIIIIII$DII<DIDDDIDII<IDDDII<D<II+<II7D7<I<DDID7$72+2+D+DDDII27<+<DDD+D+IDIDIDDD+2+<<II+D<DDIDI<DIDDDDDD7D2D2IDDDDD<DDID7DDIDDII<<IDI7+<DDI<DDD<7II$DDDID+I+D7D2277<7<2D<IDDII$D<DIIII+<DIDDD+DI+II$DDDDDI<DDI7IDDDD<ID<IIDIII$2D<DDDD+II7DI7+22DI7DII2<I$DDI<<I<+DDII2DDID++DI<D+DD2D<72+<+I7IDDDDD<DDII<I7IDDDDI<IDDIIIII2D$$7III+22DDI7DI2$IDI<IDDDDD7IDD2DDIDDIII$DD<<+7D2II2+I7<DDDI7DII$2I7DDI+<I+<DDID+++2D7D222I7I<",
    },
    VerbatimReadWindow {
        qname: "m84101_240226_212100_s2/231346766/ccs",
        flag: 16,
        read_pos1: 101681608,
        read_end1: 101710946,
        mapq: 60,
        window_cigar: "251M3190D250M",
        sum_ins_ge20: 0,
        sum_del_ge20: 3190,
        seq_window: b"TTGCTTGAACCCAGGAAGTGGAAGTTGCAGTGAGCCGTGATCACGCCATTGTACTCCAGCCTGGGCAACAAGAGAAATTCTGTCTCAAAAAAAAAAAAAAGAAATAACATATTTAAGATTTGCTTTAAAATAATCTGAAGGCAGAGTTAGTGGGTGTGATAATTAATATTAGATATCAAATTGATTGGATTGACAGATGCCTAGATGCTGAATCATTGTTTCTAGGTGTGTCTGTGAGGGTGTTTCCGGAGGAGATGTACTTGTCCACTAAAAACATCGTGGGCCCAGTGTGGTGCCTCACACTTCTAATCCCAGCAGTTTGGGAGGCTGAGGTGGGCGGATGGCTTGAGTCCAGTAGCTGGAGACCAGCCTGAGGAACATGATGAAACCTTATGTCTACAAAAAATACAAAAATTAGCCAGGTGTGGTAGTGTATACCTATAGTCCCAGCTACTTGGGAGGCTGAGGTGGGAGGATGGCTTGAGCCCAGAGGAGGAGGTT",
        qual_window: b"I7IIIDIIDII7II<IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIDIIIDII<II+IIIIIII2IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII$IIIDIIII222II<IIIIIIDIIIIDIIIIIIDIIIIIIID<DIIIIDIIIII7II<$III<IIIIIIIIIIIIIIIIIIIIIIIIIDIIIIIIIDIIIIDIIIIIIIIIIII2DIDIII<IIIIDIII<I<IIIIIIIDIDIIDIDI7II+IIIIIIIIIIIIIDIIIIIII2III<IIII2IIDIIIIIIDIIIDIIIDIDIIIIIIIII$IIIIIIIDDI$IIDIIIDIDIIIDIIDIII7IIIIIIIIDIIIIIIIIDIIIIDIIIDIIIIDIDIIIIIIIIIDIDIIIIIIIIIIIIIII+IIIIIIIDIIIIIDIIDIIII7IIIIIIDIIIDIIIIIIII<ID7IIIIIII2IIDIIIIIDIIIDIIDIIID<IIIIIII2IIIIDII+IIDII",
    },
    VerbatimReadWindow {
        qname: "m84101_240226_232018_s3/261227999/ccs",
        flag: 16,
        read_pos1: 101682937,
        read_end1: 101712746,
        mapq: 60,
        window_cigar: "86M1D164M3190D250M",
        sum_ins_ge20: 0,
        sum_del_ge20: 3190,
        seq_window: b"TTGCTTGAACCCAGGAAGTGGAAGTTGCAGTGAGCCGTGATCACGCCATTGTACTCCAGCCTGGGCAACAAGAGAAATTCTGTCTCAAAAAAAAAAAAAGAAATAACATATTTAAGATTTGCTTTAAAATAATCTGAAGGCAGAGTTAGTGGGTGTGATAATTAATATTAGATATCAAATTGATTGGATTGACAGATGCCTAGATGCTGAATCATTGTTTCTAGGTGTGTCTGTGAGGGTGTTTCCGGAGGAGATGTACTTGTCCACTAAAAACATCGTGGGCCCAGTGTGGTGCCTCACACTTCTAATCCCAGCAGTTTGGGAGGCTGAGGTGGGCGGATGGCTTGAGTCCAGTAGCTGGAGACCAGCCTGAGGAACATGATGAAACCTTATGTCTACAAAAAATACAAAAATTAGCCAGGTGTGGTAGTGTATACCTATAGTCCCAGCTACTTGGGAGGCTGAGGTGGGAGGATGGCTTGAGCCCAGAGGAGGAGGTT",
        qual_window: b"I2DDIDDIDII7II<IDDID7IDDI2DDIDIDDDI2DIDDDDIDDI<IIDDIID7I<7DI+<DI2DI22I2DIDIDDID+IDIDIDIIIIIIIIIIII22IIDII7DDDIIIDIDDIIIDDDDI$III2IIDIDIDI2I<<7<77DDIDIII7DDID7IIDIDI27ID<IDIIIIDDIDIDDIIDD+IID<DDDDI7DI<IIDIIDDIDIDIDIIDDII<D7II<I<2+IDD+2D<II2DDII2I<I<I7$IDDDDIIDID2II<IDIIIDI$DIIDDIII7DD2IDIDII7<DI<IDIDIDIDDII2III+$DDIDII<II7II<DI<II<III2DI++DI<DIDDIDII+D<2DDDII<IDII+IDI<I<II<I22IIDIIDII2I7IDIIDIDIIDIDDII+II++<DD+I77DI<II<ID<I<IID7DIIIII<IIIIDIII$IDDII<IDII+DI<<D<DI2+DI+DI<D7<7DI2DI<7I2IDII<DI<II<ID",
    },
    VerbatimReadWindow {
        qname: "m84101_240226_232018_s3/158532942/ccs",
        flag: 0,
        read_pos1: 101684860,
        read_end1: 101709761,
        mapq: 60,
        window_cigar: "251M3190D149M1I101M",
        sum_ins_ge20: 0,
        sum_del_ge20: 3190,
        seq_window: b"TTGCTTGAACCCAGGAAGTGGAAGTTGCAGTGAGCCGTGATCACGCCATTGTACTCCAGCCTGGGCAACAAGAGAAATTCTGTCTCAAAAAAAAAAAAAAGAAATAACATATTTAAGATTTGCTTTAAAATAATCTGAAGGCAGAGTTAGTGGGTGTGATAATTAATATTAGATATCAAATTGATTGGATTGACAGATGCCTAGATGCTGAATCATTGTTTCTAGGTGTGTCTGTGAGGGTGTTTCCGGAGGAGATGTACTTGTCCACTAAAAACATCGTGGGCCCAGTGTGGTGCCTCACACTTCTAATCCCAGCAGTTTGGGAGGCTGAGGTGGGCGGATGGCTTGAGTCCAGTAGCTGGAGACCAGCCTGAGGAACATGATGAAACCTTATGTCTACAAAAAAATACAAAAATTAGCCAGGTGTGGTAGTGTATACCTATAGTCCCAGCTACTTGGGAGGCTGAGGTGGGAGGATGGCTTGAGCCCAGAGGAGGAGGTT",
        qual_window: b"IIIIIIIII<IIIDIDIIIIIIIIIIIIIIIIII2III<IIIIIIIIIIIIIIIIDIIIDII<IIIIIIIIIII2II<IDIIIIII$IIIIIIIIIIIIIIIIIIDIIIIIDIIIIIIDIIIIIIIIIIIIIIID<IIIII7I<I<DII7I2IIIDIDIDIIIIIIIIIIIIIIIIIDIIDIIIIIDIIDIIIIIIIIIDIIIIIIIIIIIII<IIII<IIIII2IIIIDIIIII<I<III<7II2IDIIDIIIIIIIIIII2IDIIIIDIIIIIIIIIIDIIDIIIIIIIDIIIDIDIIIIIDIIIIII+IIIIDII7II+III2DDIDI7II<IIIDIIIDIIIIIIIIDIIIIIIII2I<IIDIIIDIIIIDIIIIIIIIIIDIIDIIIIIII7II7+IIIII<DID2IIIIIIIIDII2I7<I<IIIIIIIIIIDIDDIDID2I772IIIIII<IIIDIIIDIDII<IIIDIII<II7IIIIDIIIIIDIIDII7IDI",
    },
    VerbatimReadWindow {
        qname: "m84101_240226_232018_s3/62260071/ccs",
        flag: 16,
        read_pos1: 101686139,
        read_end1: 101710527,
        mapq: 60,
        window_cigar: "86M1I165M3190D250M",
        sum_ins_ge20: 0,
        sum_del_ge20: 3190,
        seq_window: b"TTGCTTGAACCCAGGAAGTGGAAGTTGCAGTGAGCCGTGATCACGCCATTGTACTCCAGCCTGGGCAACAAGAGAAATTCTGTCTCAAAAAAAAAAAAAAAGAAATAACATATTTAAGATTTGCTTTAAAATAATCTGAAGGCAGAGTTAGTGGGTGTGATAATTAATATTAGATATCAAATTGATTGGATTGACAGATGCCTAGATGCTGAATCATTGTTTCTAGGTGTGTCTGTGAGGGTGTTTCCGGAGGAGATGTACTTGTCCACTAAAAACATCGTGGGCCCAGTGTGGTGCCTCACACTTCTAATCCCAGCAGTTTGGGAGGCTGAGGTGGGCGGATGGCTTGAGTCCAGTAGCTGGAGACCAGCCTGAGGAACATGATGAAACCTTATGTCTACAAAAAATACAAAAATTAGCCAGGTGTGGTAGTGTATACCTATAGTCCCAGCTACTTGGGAGGCTGAGGTGGGAGGATGGCTTGAGCCCAGAGGAGGAGGTT",
        qual_window: b"IIIIIIIIIIIDIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIDIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII+IIIIIIIIIIIII2IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII7IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIDIIIIIIIIIII7IIIIIIIIII<IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIDIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIDIIIIIIIDDIIIIIIIIIIIIIIIIIIIIIIDIIDIIIDIIIIIIIIDIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIDIIIIII7IIIIIIIIIIIIIIIIIIIIIDIIIIIIIIIIIIIIIIIII+IIIIIIIIIIDIIIIIIIIIIIIIIIIIII<IIIIIIIIDIIIIDIIIIIIII",
    },
];
    const HIFI_SV19: VerbatimSvCluster = VerbatimSvCluster {
    id: "HIFI_SV19",
    chrom: "chr3",
    pos1: 101703348,
    end1: 101706538,
    svtype: "DEL",
    truth_svlen: 3190,
    flank_bp: 250,
    ref_left_anchor_250bp: b"TTGCTTGAACCCAGGAAGTGGAAGTTGCAGTGAGCCGTGATCACGCCATTGTACTCCAGCCTGGGCAACAAGAGAAATTCTGTCTCAAAAAAAAAAAAAAGAAATAACATATTTAAGATTTGCTTTAAAATAATCTGAAGGCAGAGTTAGTGGGTGTGATAATTAATATTAGATATCAAATTGATTGGATTGACAGATGCCTAGATGCTGAATCATTGTTTCTAGGTGTGTCTGTGAGGGTGTTTCCGGA",
    ref_right_anchor_250bp: b"GAGATGTACTTGTCCACTAAAAACATCGTGGGCCCAGTGTGGTGCCTCACACTTCTAATCCCAGCAGTTTGGGAGGCTGAGGTGGGCGGATGGCTTGAGTCCAGGAGCTGGAGACCAGCCTGAGGAACATGATGAAACCTTATGTCTACAAAAAATACAAAAATTAGCCAGGTGTGGTAGTGTATACCTATAGTCCCAGCTACTTGGGAGGCTGAGGTGGGAGGATGGCTTGAGCCCAGAGGAGGAGGTT",
    ref_window_seq: None,
    expected_head60: b"TTGCTTGAACCCAGGAAGTGGAAGTTGCAGTGAGCCGTGATCACGCCATTGTACTCCAGC",
    expected_tail60: b"TAGTCCCAGCTACTTGGGAGGCTGAGGTGGGAGGATGGCTTGAGCCCAGAGGAGGAGGTT",
    reads: HIFI_SV19_READS,
};

    const HIFI_SV242_READS: &[VerbatimReadWindow] = &[
    VerbatimReadWindow {
        qname: "m84101_240226_232018_s3/4784967/ccs",
        flag: 16,
        read_pos1: 223992212,
        read_end1: 224020307,
        mapq: 60,
        window_cigar: "28M4D156M1D43M1D27M2432I112M11D118M",
        sum_ins_ge20: 2432,
        sum_del_ge20: 0,
        seq_window: b"AGTTGAATTGAATGGACCCGAAAGCAATGGAATGGAATGGAACGGATTGGAAGGGAATGGAATGGAATGAAATGGAAAAGACTGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAAGGAATGGAATGGAATGGAATGAATGGAATGGAGGAATGGAATGGAATGGAAGGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAGTATGGAATGGAATGGAATTGGAATGGAATGGAATGGAATGGAATGGAAGGAATGGAATGGAATGGAATGGAATGAATGGAATGGAATGGAAAGGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAAAGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAAGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGAATGGAAAGGAATGGAATGAATGGAATGGAATGGAATGGATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGAATGAATGGAATGGAATGGATGGAATGGAATGGAATGGAATGGAATGGAATTGAAATGGAAATGAATGGAATGGGGAATGGAATGGAATGGAATGGAATGGAATGGAAGGAATGGATGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAAAGGAATGGAATGGAAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGAATGGATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGTGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAAGGAATGGAATGGAATGGATGGAATGGAATGGAATGAATGGAATGGAAGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGAGGAATGGAATGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGATGGAATGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGATGGAATGGAATGGAATGGAATGGAATGAATGGATGGAATGGAATGGATGGATGGAATGGAATGGAATGGAATGGAATGGAATGGATGAATGGAATGGAATGGAATGGATGGAATGGAATGGAATGGAATGGAAGGAATGGAATGGAATGGAATGGAATGAATGGATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGATGGACTCGAATGGAATGGAATGGACTGGAATGGATGGAATGGAATCGACTCGAGTGGAATGGAATGGACTCGAAAGAAATGGAATGCAGTGGAATGGACTCGAATGGAATGCAATGGAATGGAATAGACTCGAACGGAATGGAATGAATGGAATGGAACGGAATGGACGCGAATGAAATGGAATGGACCGGAATGGACTCGGATGGAACGGAACGGAATGGAACGGAATGGAATGGAATTTACTCGAATGGGATGGAATGGAA",
        qual_window: b"IIIIIIIIIIIIIIIIII7III2IIIIII7IIII+IIIIIIIII<IIIIIIIIIDIIIIIIIIIIIIIIII2IIDIIIDIIIIIDIIIIIIIIIDIIIIII+<III7IIDIIII7IIII7IIIIDIIII7IDIIIIIIIIIIIIIID+IIID2I2IIIIDDDII+IIIIDIIDIDDD7IDIII2II7III<$IDI7DI7IDDIDIIIIIIIIIDIDIIIIIIIDIDIIIIIIIIIIIDIIIIDIIIIDIIIIDIIIIDIIIIII2IIIIIIIDIDIIDIDIIDIIIIDI<IIIIDIIIIIIIIIIIIDI<<IDIIIIDIDIIIIIIIDI<II7IDIIDIIIIDIIIIDIIII+IIIIDI<DI2IIIIDIIIIDIDIIDIIIIDI2+IDI2II<I<II<IDIIII<IIIIDIDDIIII$IIII2III<IIIII7<+IIDIDII7IDIIIIIII<IIIIDIDIIDIDII<IDIIDIDIIDIIII+I2DI$IIIIDI<IIDIIIIDIIIIDI<IIDIIII<IIIIDIIIIDI<IIDIIIIDIIDD7IIIIDIDIIDIIIIIID7I<IIIIDIIIIIIIIIIII7I7IIIIII++I2IIIIDIIIIDIIII<IIDIDIIII<DDI7+2$IIIIII<IDIIDIIII7ID+I<IIIIIIIII<IIII7I<IIDIDIIDIDIIDIIIIDIDDIIIIIIIII7I$IIIIIIIIIIIIIIIIIIIDIIIIIIIIIIIIII<II<IDIIII<IIII2<27D7I7DI7I7IIDIII22+++2$DDID2+$IIIIIIIII<IDDD2ID+IDIIDI<D++DI+7IIDIDIIDIID$$DD<IDIIDI7IDDI<IIIIDIIIIDIID$IIIIDIIIIDIID+$$D+7<22I<IIII+I2+IIII2I$D$<$++$I2<I$$727I+IDII2IDIIDID7IDII$IDIDDD2<IIIDIIIIDIIIIDIIII2I<<I<IIII<D++I2D2IIDIIII2I<II7IIIDIIII<IDDI2I<II2IIIIDIDII2I<IIDIIIID+$$I<IDIDDIDIDII<D+2$D<I<7++IDDI<D$<I27DII7I7II<I2D27$IIDIIIIIIIIIIIIIIDID<+IIIIDIIIIDI<IIDID$II$+<II7D2IIIIIIIIIIIIDIIIIDIIIIDIDIIDI2DIDIDII77+DI<7I2ID<DDD+I7<I<DDDI7DD2I<D<DI<IDDI<IDII<I++I2IIIIDD$<+<I<DI<I2+2<I<DI<IIDIDIIII7+DD7+ID<I2D<+22IIII7IDD27IIDI<IDDI2D<DI<D<DI2I+II$I7IIDID7IDD++I+D<2IDDIIIIIIIIDIIIIII7<IDIIII++2II<IDIIDI<DIDIDD+7D<DD$77I<I<<D2I7DIDIDDD7ID72$IDDI<I$+I<IDIIDIDIIDIDII+D2IIDI72I<DDI777++I++272+2+$2I77I7I72+$+IIDD$II+IDII+2<I<$$D7<D$222D2II<IDD7+IDDIDI<7<+DDDI<I7DIDI+$IIDDDDDDIDI2IDD<7DI2D2D7I<7I2D++++IDII7I<272D++<2D7$+<D7D+D2DI22D7+2D7D<I7+++I+II2+7DD7I7DIDIDDD7IDI<7D<DI$I7+7I2D2$D+2ID7I27277+IDDIDI2II<ID7I<++DIDI<72+I$IIDIDIIDI7<D7DDDIDI<2D72+2I7D7+<<DDDI<D$+I+I<$I7IDII<IDDIDI++D2+D7IDIDDIDI<<<27ID7IDI2+<+I<D<<7+<+2D2DI<I272+IDDI2I<DI2I<DI2I<7<2+2II<IDDI7IDDI2I77I<DDDD<IDDIDIDIIIDI<7+<I7D2DI7I<DI$I<DIDIDDI<IDDD<IDDD2D<IIDI<DIDD+DIDIDDI2DDIIDI+7DDIDII$<<<22+DI7I<DI2I<DI7I<DI2I+II+IDIIDIDDI<I2DI<IDI++II<<I7IDII<I+DI<IDIIDI2II<I2II<IDIID22<7+D7DI7IDD<2D7$I<I2II<I$D7IDIIDIDDI$DDDD$D2I2<+2D7<2IIDIDDII+<I<D<DI<I2D2D<<I$+2DIDI2I<777<I2D7I77DD7I<IDII7I<ID+I$DI2IDIID+2DI7<7<I<DDD7+$2II+DDI77I+72$ID+III22I2D7DD<D7IID7+IIDI<<D+$2I<<DDDDDII2<DDI2II7727D27++<+$+<$+IDDI<D+DI<I<DD<7++$$D7DI2I<DDDD7II<IDIID$+2D277DD+<7DI<IDDD+77DIDD7II<I<DI<I<DD$I27I<I<DI<I<DI<I<DI2D2DI<I<DI<$2I<I<<ID<DI<I<DI<I2DI<I<DI<I<DI<I27I<I<DI<I<DI<I<DD+I7+D7I7+D7I<DI<I7277D22D<I<DI<I<+D7I<DI2I<DI<+<I<<2DI7I2<I2I77I2I77I2D2<+727I2DDI<I<DI2I<DI772D27<D+I<D+<I<DI<I<DI<I<DI<D+DI<D2$I+2$++$DI<I<DI2I+2<2I++D7+<D2<2DI<I<DI<<2DI<I<DI<7$$7I<DI<I<DI<I<DI<I2DI<I<D2727<22DI<I<DI2I<DI<I<DI<I<DI77<II+27D+$22DI<I<DI<I<DI<I<DI<I<2D++2D277I7DD$DI<I<DI<<2DI<D7DI<I727+$$D+I<DI<I<I7DD727I2IID<7+II<D2IDD<7IDIID<I777II22<<I7DIII2$DD77I<DID++2+$2DII<22II+2$I22+7<+7++DD+$$I$7IDII+I<D22DII7$27++ID+DDI7DD+IIIIIIIIID<7IIII$II<++<IIIIIIDIIIIIII<IIID<I<IIIIIIIIDDIDIIIIDIIIIIIIDIIIIIIIIIIIDIIIIIII7IIIIDI7",
    },
    VerbatimReadWindow {
        qname: "m84101_240226_212100_s2/200020773/ccs",
        flag: 16,
        read_pos1: 223997417,
        read_end1: 224024549,
        mapq: 60,
        window_cigar: "28M4D236M2434I24M1D74M11D123M",
        sum_ins_ge20: 2434,
        sum_del_ge20: 0,
        seq_window: b"AGTTGAATTGAATGGACCCGAAAGCAATGGAATGGAATGGAACGGATTGGAAGGGAATGGAATGGAATGAAATGGAAAAGACTGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGAATGAATGGATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGATGGAATGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGAATGGAATGGAATGGAATGGAATGAATGGAATGGAATGGAATGGAATGGAATGGAATGAATGGAATGGAATGGAATGGAATGGAATGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGAATGGAATGGAATGGAATGGATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGATGGATGGATGAATGGAATGAATGGAATGGAATGGAATGGAATGGAATGGAATGGATGGAATGGAATGGAATGGAATGGAATGAATGGAATGGAATGGAATGGATAGGAATGAATGGAATGGAATGGAATGGAATGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGATGGAATGGAATGGATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGATGGAATGGAATGGAATGGAATGGAAATGGAATGGAATGAATGGAATGGAATGGAATGGAATGGAATGAATGGATGGAATGGAATGGAATGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGAATGGAATGGAATGGAATGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGAATGGAAATGGAATGGAATGAATGGAATGGAATGGAATGGAATGGATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGATGGAATGGAATGGATGGAATGGAATGGAATGGAATGGAATGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGAATGGAATGGAATGGGAATGGAATGGAATGGAATGGAATGGAATGGAATGAATGGAATGGAATGGACATGGAATGGAATGGAATGGAATGGAAGATGGATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGATGGATGGATGGAATGGAATGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGGAATGGATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAGATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGATGGATGGAATGGAATGGACTCGAATGGAATGGAATGGACTGGAATGGAATGGAATGAATCGACTCGAGTGGAATGGAATGACTCGAAAGAAATGGAATGCAGTGGAATGGACTCGAATGGAATGCAATGGAATGGAATAGACTCGAACGGAATGAATGGAATGGAATGGAACGGAATGGACGCGAATGAAATGGAATGGAACGGAATGGACTCGGATGGAACGGAACGGAATGGAACGGAATGGAATGGAATTTACTCGAATGGGATGGAATGGAA",
        qual_window: b"IIIIIIIDDIIIII<IIIDIIIIIIIIIIIIIIIDIIDIIIIIIII2IIIIIIIDIIIIIIDIIDIIIIIIIIIIIIIDIIIIIIIIIIIIIIIDIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIDIIIIDIIII<IDIIIIIIIIIIII2IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII7IIIIIIIIIIIIIIIIIIIIIIIIII<IIDIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII<IIIIIIIIIIIIII2IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII<IIIIIIIIIIIIIIIIIIIIIIIIIII+I+DDIIIIIIIIIIIIIIIIDIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIDIIIIIIIIIIIIIIIIIIIIII<IIIIII7IIIIDIIIIII+IIIIIIIIII<IIIIIIIIIIIIIIIIIIIIIIIIIIDIIIIDIIIIDIIIIIIIIIIIIIIIIIIIDIDIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIDI2IIIIIIIIIDIIDIIIIIIIIIIIIIIIIIIIIIIIIDIIII<I7IIIIIIIIIIIIDIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIDIIIIIIIIIIIIIIII<IIIIIDIIIIIIIIIIIDIIIIIIIIIIIIIIIIIII<IIIIIIIIIIIIIIIII7IIDIDIDIIIDIIIIIIIIIIIIIIIDIII+IIII<IIIIIIIIIIIIIIDIIIIIIIIIDIIII2IIIIIIIIIIIIDIIIIIIIIIIIIIIDI7II2IDDI+IIIIII<IIIIIIIIIDIIIIDIIIIIIIDIDIIII<II7IIIDDI$II7IIIIIIIIIIIIII7IDIIII<DDDIIII<IIIIIIIIIII+IIDIIIIIIIIIIIIIIDI<IIIID7I7IDII7I7IIIIIIIIIIIIIIIIIIIIIIDIIIIIIIII2DDIDIDI<IIII7I<IIIIDIIDD7IIIDD7IDIDIIDID<I2IDII2IDID+IDII<ID<$DDIIDIDII<IDIIDIDIIDIDIIIDII2IDII<I+DIDIDIIII<IIIDDII<7$$+7$+IDIDII2IIDI$IDII<DDIIDII<I$+IIII<IIDIDI<<IDID7IDII2IDIIDI2II<IDII<IDIIDI+7ID772DD<DIIDIDII2IDII<7<IIDDDIIDI2IIDI<DIDIDID+IDII<IDIIDIDIIDIDII<IDIIDI<IID<7$I7IDIIIDIIDIDIIDI2IIDIDII$7<IDIDIIDIDII<IDIIDIDIIDIDII<I2DI+I2II+272++++$+2$$$7D27$72IDII<IDII2IDII<D2IIDIDIIDIDIIDIDIID+<I<I<IIDIDIIDIDD72IDID<ID7I+7DI7ID+<DDDDI+DDDD$7$$I2DD<D77DI7IDI<DIDIIDIDIIDI2I7IDII<I<IIDIDII2IDIIDIDIIDI<IIDIDII2ID<IDI7DD<<++I$I<IIDID<IDI<IIDI2IID7+$2+DI<IDIIDIDIID$DI<IDDI7IDIIDIDIIDIDIIDIDII$IDII+IDII<2$D$IDIIDIDIIDIDID<IDII22I$IIDID<IDI<D7IDIIDIDIIDIDIIDIDIIDIDII22D2DDDID++<2$I7II7777+72+$+I+DIDIDIIDIDIIDIDIIDID<I2IDIIDIDII<IDIIDI<D7<I<IIDD2DIDIDIIDI<DD<IDIIDD<DI<I+DI7I<II2IDIIDIDIIDIDII<I2II22$$2D2+D<IDIIDIDII2ID+D+DIIDDDD<+I<IIDIDIIDI27I7I<IIDIDID+I2II<ID<II$D<DII7II<IDI<2I7DIDDIIDIDDIDIDII<I7IIIIDIID2DD+IDIIDIDIIDID<IDI27IDI2II<IDID<IDIIDIDIIDIDII2$7D$IDID2I2II22<D7IDDI2D+7D$IDII7D<II<I7D2IDIIDIDII$IDII2IDDIDD22I<IDIIDIDII7I$DIDIDIIDIDIIDIDII<I+II<IDIDDD7DD2IDIIDI2IIDIDIIDIDIIDIDDIDIDIIDIDIIDI++I<DIIDIDIIDIDID22I2II2IDIIDIDIIDIDII<IDII<IDII7DDD$+DII72DII<D2IID<+2IIDIDIIDIDIIDD277+I2IID<++<<I$7II<IDII2I$2IDIDIIDIDIIDIDIIDI<DIDIDIIDIDIID<$D$277++$D+I<DI<I2DII<II<IDII<I+IIDID7IDI2IIDIDIIDIDIIDIDIIDIDII<IDIIDIDI<DIDIDD7I7$<<22I<IDII<I27I2IDII<ID<I<I<DI2IDIIDIDII+D2$I2IDIIDIDIIDIDIIDI2IIDIDIIDI2II<ID7IDI<DI2+$<<I<ID7IDID<IDIDII<IDII<IDII<IDIIDI7<I2I2II<IDIIDIDIIDI2D<DID+D$7+D$2+D$<<7I$IDII<D<IDII2II<IDII2I2IIDIDIIDIDII<I2$+$<D<++2I+2I7I+IIIII<DD<I<I27$D+<+DII<III<IIDI2D2DID$IDIDII<I<IDIIDII<IDDDI+<IIDI+IIDD2<IID<IIID<DDI<7I7+DIID227D<77IIIIIIDD7IIIDI2ID<D2IIIIDIII<2II<+$+IIIIIIII<III2<IIIIIDIDIIIIII7IIIIIII<IIIIIIIIIDIIIIIDIIIIIIII777IIDIIIIIII",
    },
];
    const HIFI_SV242: VerbatimSvCluster = VerbatimSvCluster {
    id: "HIFI_SV242",
    chrom: "chr1",
    pos1: 224013772,
    end1: 224013772,
    svtype: "INS",
    truth_svlen: 2410,
    flank_bp: 250,
    ref_left_anchor_250bp: b"AGTTGAATTGAATGGACCCGAAAGCAATGGAAGGAATGGAATGGAACGGATTGGAAGGGAATGGAATGGAATGAAATGGAAAAGACTCGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGACTCGAATGAAATGGAATGGACTCGAATGAAATGGAATGGACTAGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGA",
    ref_right_anchor_250bp: b"TGGAATGGAATGGAATGGAATCGACTCGAGTGGAATGGAATGGACTCGAAAGAAATGGAATGCAGTGGAATGGACTCGAATGGAATGCAATGGAATGGAATAGACTCGAACGGAATGGAATGGAATGGAATGGAATGGAATGGAACGGAATGGACGCGAATGAAATGGAATGGAACGGAATGGACTCGGATGGAACGGAACGGAATGGAACGGAATGGAATGGAATTTACTCGAATGGGATGGAATGGAA",
    ref_window_seq: Some(b"AGTTGAATTGAATGGACCCGAAAGCAATGGAAGGAATGGAATGGAACGGATTGGAAGGGAATGGAATGGAATGAAATGGAAAAGACTCGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGACTCGAATGAAATGGAATGGACTCGAATGAAATGGAATGGACTAGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATCGACTCGAGTGGAATGGAATGGACTCGAAAGAAATGGAATGCAGTGGAATGGACTCGAATGGAATGCAATGGAATGGAATAGACTCGAACGGAATGGAATGGAATGGAATGGAATGGAATGGAACGGAATGGACGCGAATGAAATGGAATGGAACGGAATGGACTCGGATGGAACGGAACGGAATGGAACGGAATGGAATGGAATTTACTCGAATGGGATGGAATGGAA"),
    expected_head60: b"AGTTGAATTGAATGGACCCGAAAGCAATGGAATGGAATGGAACGGATTGGAAGGGAATGG",
    expected_tail60: b"TGGAACGGAACGGAATGGAACGGAATGGAATGGAATTTACTCGAATGGGATGGAATGGAA",
    reads: HIFI_SV242_READS,
};

    const HIFI_SV219_READS: &[VerbatimReadWindow] = &[
    VerbatimReadWindow {
        qname: "m84101_240226_232018_s3/53739982/ccs",
        flag: 16,
        read_pos1: 224001628,
        read_end1: 224021330,
        mapq: 60,
        window_cigar: "28M4D231M4785I14M1I85M10D129M",
        sum_ins_ge20: 4785,
        sum_del_ge20: 0,
        seq_window: b"AGTTGAATTGAATGGACCCGAAAGCAATGGAATGGAATGGAACGGATTGGAAGGGAATGGAATGGAATGAAATGGAAAAGACTGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGACTGGAATGGAATGGACTGGAATGGAATGGAATGGAATGGATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGAATGGAATTGGAATGGAATGAATGGATGGAATGGAATGGAATGGAATGGAATGGAATGGATGGAATGGATGGATGGATGGAAGGAAGAGTGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAAGGGAATGGAATGGAATGGAATGGAATGGAATGAATGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGATTGGAATGGAATGGAATGGAATGGAATGGAATGGATGAATGGAATGGAATGAATGGAAGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGAATGGAATGGAATGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGATTGGAATGGAATGAATGGAATGGAATGGAATGGAATGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGAATGGATGAATGGAATGGAATGGAATGGAATGGACTGGAATGGAATGGAATGGGATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAAAGGAATGGAATGGAATGGAATGGAATGGAATGGATGGAATGGAATGGAATGGAAATGGAATGGAATGGAATGGAATGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAAGGAATGGAATGGATGGATGGAATGGAATGGAATGGAAGATGGAATGGAATGGATGAATGGAATGGAATGGAAATGGAATGGAATGGAATGGAATGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAAGGAATGGAATGGAATGGAATGAATGAATGGAAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAAATGGAATGGAATGGAATGGAATGGAATGGAATGGATTGGAATGGAATGATGGAATGGAATGGAATGGAATGAATGGAATGGAATGAATGGAATGGAATGGAATGGATGGAAATGGATGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAAGGGAATTCCAGGTAATTAATGGAATGGAATGGAATGGAATGGAATGGATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGAATGGAATGGAATGGAATGGATGGATGGAATGGAATGGAATTGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGAATGGATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAGGAAGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGAATGGAATGGAATGGAATGGAATGAATGGAATGGAATGGAATGGTGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGATGAATGGAATGGAATGGAATGGAATGGAATGGAATGGATGGAATGGAATGGAATGGAATGGAATGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATTGGAATGGAAGGAATGGAATGGAATGGATGGAATGGATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGAATGGAATGGAATGGAATGGAATGGAATGGATGGCATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGAATGGAATGGAATGGAATGGAATGGAATGGAATGGATGGATGGAAAGGAATGGAATGGAATGGAATGGAATGGATGGAATGGAATGGAATGGAATGGAATGGAATGAATGGAATGGAATGGAATGGAATGAGAATGGAGAATGGAATGGAATGGAATGGAATGGAATGGAATGGATGGAATGGAATGGATGGAATGGAATGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGATGAATGGAATGGAATGGATGAAGAATGGAATGGAATGGAATGGAATGGAATGAATGGAATGGATGATGGAATGGATGAAATGGAATGGAATGAATGGAATGGAATGGAATGAATGGAATGGAATGGAATGGAATGGAATGGATGGAATGGAATGGAATGGATGGAATGGAATGGAATGGAATGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGAATGGAATGGAATGGATGGAATGGAATGGAATGAATGGATGGAATGGAATGATGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAAATGGAATGGAATGGAATGGAAGGATGGAATTGGAATGGATGAATGGAATGGAATGGAATGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGAATGGAATGGATGGAATGGAATGGAATGGAATGGAATGGAATGAATGGAATGACTGGAATGGAATGGAATGGAATGGAATGAATGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATTGGAATGGAATGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGAATGGAATGGAATGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGAATGGAATGGAAGGGAATGAAGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGAATGGAATGGAATGGAATGGAATGGACTCGAATGGAATGGAATGGACTGGAATGGAATGAATGGAATCGACTCCGAGTGGAATGGAATGGACTCGAAAGAAATGGAATGCAGTGGAATGGACTCGAATGGAATGCAATGGAATGGAATAGACTCGAACGGAATGGAATGGAATGGAATGGAACGGAATGGACGCGAATGAAATGGAATGGAACGGAATGGACTCGGATGGAACGGAACGGAATGGAACGGAATGGAATGGAATTTACTCGAATGGGATGGAATGGAA",
        qual_window: b"IIIIIIIIIIIIIIDIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII<IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIDI7IIDIIIIII<<IDIIIIIIIIIIIIIIIIIIIIIIIIIIIIIDIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIDIIIIDIIIIDIIIIIIIIIDIIIIIIIIIII<7IDIIIIIIIIIIIIIIDIIIIIIIIIDIIIIIIIIIIIIIIDIIIIIIDIIIIIIIDIIIIIIIIIIIIIIIIIIIIIIIIDIIIIDIIIIDIDIIIIIIIIIIII<IIIIIIIIIIIIIIIIIIIDIIIIIIIIIIIIIIDIIIIIIIIID+IIIIIIIIIIIIIIIDIIIIIIIIIIIIIIDIIIIIIIIIII2II2IIIIIIIIIDII7I2IIIIIIIIIIIIIIDIIIIIIIIIIIIIIIIIIIIIIII<IIIIIIIIIDIIIIIIIIIIIIIDIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIDIIIIIIIIIIIIIIIIIDIIIIIIIIIIIIIIIIIIIIID<IIIIIIIIIIIIIDDIIIIIIIIIIIII7II7IIIIIIIIIII<IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII<IIDIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII<<IIIIIIIIIDIIIIIIIIIII2IIDIIIIDIIIIDI7272D2I7IIIIII7IIIIIIIIIIIIIIIII2IIIIDI+IIIIIDIIIIIIIIIIIII7II7I<IIIIIIIIIIII+IIIIIIIIIIIIIIID<IIDIII7IIIIDIDIIIIIIIDI<IIIIIIIDIIII+IDDIIIIII<ID<I$+DI<ID<IIIIIIIIIII<IIII<IIIIIIIIIIIIII<IIIIDIIIIIIDIIDIIIIIDDI7IIII7IDIIIIIIIIIIDIIIIIIIIIIIIIDII<I7IIDIIIIIIIIIDIDIIIIIIIIIIIIII7IIDIIIIIIIIIDIIIIIIIIIIIIII<IIIIIIIIIIIDIIIIDIIIIIIIIII7I2IIIIIIIIIIIIIIII2IIIIDIIIIIIIIIIIIIIDIIIIIIIIIIIIIIIIIII2$I7IDD$D+<II<IIIIDIIIIDIDIIDIIIID7DDIDIDIIDIDIIDIIIIIIIIIDIDI72D+DIDI2IIDIDDID72DIDI7II7I$II$77III<7IIIIIII+2D<IDDDII<7$I<IDIIDIDII<D<IIDD<DI$D+7I2+27I<I77+<$2II7<7II$I+<I7D<I<++2DIDD<IIDD2<IDI<<I<I<DIDI<D7I<IIDD22+IDD$$D2722ID7+<<++D<D7+I2IDIIDI2<IDIDIID<27I2D7DI2+DIDIDII7$2D22+++2IIDI$$7D2$$D$D+<2<IDIDIIDI2<D+D+<<+<<DI<ID<D7<7+I2I<DIDIDDD+D+DI<DDIID++D+27<2+2D2DD<I7DD727DD<D2<I<I72I7I<<I<I2DI2I222D27I7+2ID$<<II2IDIIDIDD72D27IDDDIIDD+2I2IDII+D+2I$I72I2IDIIDIIDI<7+22D+$+D<2I$DDIIDI<DIDD7<IDI2<DDIDII<I+<IDI2IIDDIDI7IDDI2IDIIDIDIIDI7DD+I<DIDI<DI<+++D7DI7<7<IDID2$ID7I2$$2D22I7D<IIDD7DIDI<<I+I2IIDI+<IDIDDIDI<DI7D<DIDIDII<D<D<+D<DIDIDDIDD2IIDD27<7IDD<+I<DIDI7<D+22I2IDDI7D2<I<DIIDIDDI<I2IIDI<DIDI<DII<2DI<I2IIDD+DI7I<DI2DDIIDDDII2IDI7DI+II227<D7I<IIDDD7$IDIID<<DI<IDII<D2IIDIDD<IDIIDI+II+27II<D<+I2DDI<7IDIIDI2$IDIDI7IDI<$+2I<72DIIDIIDI+I<+IDID7IDIIDD7IIDIDIIDIDII<DD<$$7<7D<DD<IDIIII++DIIDI27I<D<ID<77I7+I<DI<D<DIDID$I7IDID<D<II<IDII<I+IIDID7IDI<2I$I7IDIDDIDIDIIDDDII$7D2D<+2$<7277II<D7<IDD22I+DIIDI<2I7IDII$I2II$$2DI+27II<I2IIDIDII$I+<D$IDII<I2II<I2IIDID7I2$+2<+<2II<IDII2D<<<2I<D2+727D2DDII<72+I+7<II27+II+D7<I+<227<I<DIDD<2I2I2DI<D+2I7<2D7<2DD<D<I<+<+I2$DDDDDDI7I77I7D2<I7722227+IDI<DDDIID+2+$2+D+<+2D+2+<I2II<IDDID7<7DDI<+++22<<2<2IDDI7IDIIDD2<I7I+$IDIDI7+7<II2$2DIDI<DIDI<2I7I+II2I+<ID7+D<+D2DD<I2+I<77IIDI<D<+I<DI+DDID7D<+<$I7DI<I2<72D$<$2$+I7D++7<ID<7772IDD<D7IDIIDDD<II<DDII277II272DIDI22D<ID<I27$DD<D2DI2DI+277I7DD<I77D7I77I<7<II<IDII<<+<D++2$D<I<7D2D+D2++D2I$IIDI7DI<IIII++$$D27DD727DD<D2++I7DD72+7I2+$2D7D2D<$7$D2<7+2D7++722DI<I+<7277DD<I77D7D2DD<22DD<I7DD<I2DD<I7+I7D+++$+2+++$$<2<2<I27$II<7++<<2+DD22<IIDI7DID2DID<<DIDDDII7<2DIDI2D2+D2DD<IDIIDI<$7IDIIDI+DI7DDDI$D<<2+$$$+D+D2I7DD<I7DD+IDIII+$+7$DIDIIDIDIIDIDIIDIDID+D2D<2IDII2I2IIDIDII<777I<+<<2D<D<+IDIIDDDDDDI<IDDIDIIDI<IIDI7I<7I<II2<$II<DD+I2IDIIDI7DIDIDII7D<IIDIDII<7+IIDIDII<IDII<I2IIDIDIIDIDIIDD<IIDIDI7D2DI+$DIDIDII+I<D7DI+7I<77IIDIDDI<<+DI<I7IIDIDII<IDIIDIDII<IDIIDI<DDDI272277<I<DDIIDDDID+7$$I7D+I+DI7D+IIDIDDD+IDDI<IDII$I<IIDI2IIDIDII2IDIID77IIDIDI7<IDI2D<<I<D<IIDI<7I<I2<I$I<+I<I22I7I<IIDIDII<IDIIDI<$I2IDIIDD7IIDI+27I+IIDIDIIDD<DID7<IIDIII<DD+<7<<DIDDDII7IDDI$27D7DDDDDIIDI2$IDI<DI<I<DD2I7IIDID7IDIDID277DD7+DDIDI<+D2IIDD+D+I$2I++I+IIDIDID+D<IDI<DIDI++7II+2I<D<IIDIDD+IDII<IDII$I27ID7+IIDIDII<I+IIDI<DI<I2II<I<DI<IDIIDIIII22IID2IDI27I+D2I<IDI$2I$++I<IIDI<DI<I2DI2<722I<DID<<IDIDII<IDIIDIDII<I2IIDIDIIDIDDIDI2IIDIDIIDIDII<7+<IDIDIIDI2D7D+II+I2IIDI7D<IIDIIDI<7I<I<<$++2D$2DDI7D<2I<D2D<<I<2<2$<$D$I72I<I2IIDI7++I2DI<IDII<IDIIDIDII<I2IIDIDIIDI2IIDIDII<IDI7IDIIDIDIIDIDIIDIDII<IDIIDDDIIDIDI72+$D$72IDII2I2IDIIDIDIIDI2II<IDIIDIDI<+<DIDIDIIDIDIIDID<DD2<ID<DDDIDIDIID2ID7<$7D2D7IIDIDIID77I<+<I2II2++I<IIDIDII<I<DIDIDII2IDIIIIDIIDIDII7$2I7I<DD+I+D7$2$<DDD<DDIDII<DII2D<IDDD<DIDI+7IDI2IIDIDDI2D27I+I<II2IDII<IDIID7++DDIIID+2+777IDII<I2+IDDDIDDDDIIDIIIIDI<<<+I<$+$I2+I7IDDI2<77DDD7II<<7<I$<2D+2D<DI++27D+DI7I2II$I+<I$7+II$I7<<IDIDDI7IDII<ID7I<IDIIDI<<22DIID<<II+2$++DI<IDIID+<2+D++I2I+<I<IDI7I22I<IDII<D+7$DI$D7I2II<IDII+D7IIDD<DI<DDI<DIDII++IIDIDIIDI<II<72II+22I2IDIIDI+ID<I<DIDID7II<DI<<DDIDID<I7IDDDDDDIIDIDII<<$II<IDIIDD<2D7I<IIDI2$I2<IIII+D<ID++7D2IDIIDIDIIDDDII<I2IDIDII+<2+I7IDII<<7IIDIDIIDIDII2I++2IDIIDI2IIDIDID2<<7<D77I2I2IIDIDII<2II7DDIDI7II2<$22$I2I++I+++7I2I<+I$I+DIDIDI7DD<IIDIDII7I7IIDIDII<D<7I<I2II<I<DD$27<I2IDDIDII+II<IDD<+ID7I<D2<I7<2I7$7I<2<++IDIIIIDD+<2+7I2D2+<DIDI<<I2D2IDII7D<DI$22IID<7+I2DDII2IDID<I2D<+7<IIDIDII<III$DDID2727D7III7I2DIDIDIID772<$IDII<IDII<I+DIIDIID<+II$7IIDIDIIDI2I<DIID22IDIIDIDID$77DIDII2D+I<2I27I<IDII+I2II<IDIIDIDII$IDIIDID72I<IDD<+IDI7<7I7DI<<I<IDII<I+II<I<7I<I<DIDD77I+IDIIDID<ID2DI2<+DI<I<+<IDII<<<II<IDII<I2DI$I<+<7I7+IDIDIIDIDD7<7II<IDII72++D7IDI$+$I7277<+2IIDIDII2ID7<2I<DI2DDIIDIDII<IDIIDD<IIDIDII7I<IIDID7D2D+IIDIDII<I<7I<IDIIDDDII<I<22IDII<IDII$IDII<IDIIDD+ID<D+I<<D2IIDI<7I<IDDIDI<IIDIDDI<IDDII2IIDI+I<IIDI<DIIIII+DIDI<IIII7I<I<IIIDDDD2IIDID+I+IIIIID2<DDIII7IIIIID<+IID<DII+<+II22DII<ID7<ID+II+2$II<IDIID$$DI7<DIIIIIDII+++III7IIII7II+I2<IDD$DI2+I+IIIIIIIDIIIIIDDD<IIIIDII<I<I<IIIIIII<IIIIIIIII<DIIIIIIIIIIIIIIDIIIIIIIIII2",
    },
    VerbatimReadWindow {
        qname: "m84101_240226_232018_s3/205195797/ccs",
        flag: 16,
        read_pos1: 224007748,
        read_end1: 224021053,
        mapq: 59,
        window_cigar: "28M4D219M4749I111M10D100M1D28M",
        sum_ins_ge20: 4749,
        sum_del_ge20: 0,
        seq_window: b"AGTTGAATTGAATGGACCCGAAAGCAATGGAATGGAATGGAACGGATTGGAAGGGAATGGAATGGAATGAAATGGAAAAGACTGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAAAAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGAATGGATGGAATGGAATGGAATGAATAATGATGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGATGGAATGGAATGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGAATGGAATGGAAAGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGAATGAATGGAATGGAATGGAATGAATGGAATGGAATGGAATGGAATGGAAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGAATGGAATGGAATGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGATGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGACTCGAATGGAATGGAATGGACTGGAATGGAATGGAATGGAATCGACTCGAGTGGAATGGAATGGACTCGAAAGAAATGGAATGCAGTGGAATGGACTCGAATGGAATGCAATGGAATGGAATAGACTCGAACGGAATGGAATGGAATGGAATGGAACGGAATGGACGCGAATGAAATGGAATGGAACGGAATGGACTCGGATGGAACGGAACGGAATGGAACGGAATGGAATGAATTTACTCGAATGGGATGGAATGGAA",
        qual_window: b"IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIDIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII<IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII$IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII<I7IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII7IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIDIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII<IIIIIIIIIIIIIIIIDIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII2IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIDIIIIDIIDIIIIIIIIIIIIIIIIIIIIIIII<IIIDDD+$IDIIIIIIIIIIIII<IIIIDIIII7IIIIDIIIIIIIIIIIIIIIIIIIIIIIII<IDIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII+IIIIIIDIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIDIIIIDIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIDIIIIIIIIIIIIIIIIIIIIIIDIDIIIIIIIIIIIIIIIIIIIIIIII7IIIIDIIIIIIIDIIIIIID7+IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII7IIIIIIIIIIIIIIIII2IDIIIIIII+I7IIIIIIIIIIIIIIIIIIIDI+IIIIDIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIDIIIIIIIIIDIIII2IIIIIIIIIIIIIIIIDIIIIIIIDIIIIIIIIII7IIIIIIIIIIIIIIIIIIIIIIDDDIII7IIIIIDIIII+IIID7IIIIIIIIIIIII7IIIIIIIIIIIIIIIIIIIIIIIIIIIII<IIIIIIIIIIIIIIIDIIIIIIIIIIIIIIIIIIDIIIIIIIIIIIIIIIIIIIIIIIIIIIIDIIII2IIII7IIDIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII+IIIIIIIIIIIIIIII7II<IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIDIIIIIIIIIIIIIIDI<IIIIIIIIII<IIID+IIIIIIIIIIIDDIIIIIII$IIIIIIIIIIIIIIIIIIIDIIIIIIIII7IDIIDIIIIIIDIIIIIIIIIDIIIIIIIIIIIIIIDIIII2IDDIIDIIIDIDIIIIIIIIIIIIIIIIDIIIIIIIII7II7IIIIIIIII<IDIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII2IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII7IDII<IIIIIIIIIIIIIIIIIIIDI+DIDIIIIIDIIII<IIIIDIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII<IIIIIIIIIIIDIIIIIIIDIIIIII<IIIIIIIIIIIIIIIIIIIIIIIIIIDIIIIIIIII2IIIIIIIIIIIIIIIIIIIIIIIIIIDII2IIIIII$$IIIIDIII<DI7IIIIIIIIIIIIIIDIIIIIIIIIIIII$IIIIIIIIIIIIIIIIIIIIIIIIDIIII7I7IIIIIIIDIIIIIIIIIIIIIIIIDIIIIIIIIIIIIIIIII$IIIIIIIIIIIIII2IIIIIIIIIIIIII<I<II<IIIIIIDII2<7IDIIIIIIIIIIIIIIII<IIIIIIIIDIIIIIIIIIIDIIIIIIIIIIIIIIIIIII$2IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIDIIIIIIIIII2$<III7IIDI<IIIIII<IIIIIIIIIIIIIII7IIII7IIIIDIIIIDIIIIIIIIIIIDIIIIIIIDIIII2IIIIIIIII7+IIIIIIIIIIIIIIIIIIIIIDIDIIIIIIIDIIIIDI7II<IIIIII2IIDIIIIIIDIIIIIII<IIIIIIIIIIIIIIII+II2IIIIIIIIIIIIIIIIIIIIIIIIIIIIIII+IIIIIIIIIIIIIIIIIIIIIIIIII<IDID<IIIIIIIIIIIIIII<<IIIIIIIIIIIIIIIIIIIIIIII7IIIIIIIIIIIIII2IIDIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIDIIIIIIIII7I<IIII2II7IDIIIIIIIIIIIIIIIIII2IIIIIIIIIIIIIIIIIDIDII<DIIIIIIIIIIIIIIIIIIIDIIIIIIIIIIIIIID7DDI$7IIIIIIIIIIIIIIIIIIDIIIIIIIIIIIIIIIIIIIIIIIIDIIDIIIIDII7IIIIIIIIIIIIIIIIIIIIIIDIIIIII<IIIIIIIIIIIIIIIIII+IDIIIIDIIIII2IDIDIIIIIII7IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIDIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIDIIIIIIIIIIIIIIIIIIIIIIIIIIIDI2IIDIIIIIIIIIIIII2<2IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIDIIIIIIIIIIIIDI<IIIIIIIIIIIIIIIIIIIIIIIIIIIII<IIIIIII+IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIDIIDIIIIIIIII+IDIIIIIII7IIIIIIIIIIIIII<IIIIIIDIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII+IIIIIIIIIIIIIIIIIII2IDIIIIIIIIIIII2IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIDIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIDIIIIIIIIIDIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIDIIIIIIIIIIIIIDDIIIII<IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIDIIIIIIIIIIIIIIIIIIIIIIIIDIIIIIIIIIIID2<IIIIIIIIII<IIIIDIIIIIIIIIIIIIIIII7IIIIII7IIIIIIIIIDIIIIIIIIIIIIIIDIIDIDIIIIIIIIIIIIIIIIIIIIIIDIIIIIIIIIIIIIIIIIIIIIIIIDIIIIIIIIIIIIIIDDIII7IIIIIIIIIIIIDIIIIIIIIIII<IIIIDIIIIIIDIIIIIIIIIIIIIIIIIIIIIIIIDIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIDDIIIIIIIIIIIDIIIIIIIIII7IIIIIIIIIIIIIIIIDIIIIIIIIIIIIIIIIIIIIIIDIIIIIIIIIIIII<IIIIIIIIIIIDIII2<IIIIIIIIII",
    },
];
    const HIFI_SV219: VerbatimSvCluster = VerbatimSvCluster {
    id: "HIFI_SV219",
    chrom: "chr1",
    pos1: 224013772,
    end1: 224013772,
    svtype: "INS",
    truth_svlen: 4775,
    flank_bp: 250,
    ref_left_anchor_250bp: b"AGTTGAATTGAATGGACCCGAAAGCAATGGAAGGAATGGAATGGAACGGATTGGAAGGGAATGGAATGGAATGAAATGGAAAAGACTCGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGACTCGAATGAAATGGAATGGACTCGAATGAAATGGAATGGACTAGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGA",
    ref_right_anchor_250bp: b"TGGAATGGAATGGAATGGAATCGACTCGAGTGGAATGGAATGGACTCGAAAGAAATGGAATGCAGTGGAATGGACTCGAATGGAATGCAATGGAATGGAATAGACTCGAACGGAATGGAATGGAATGGAATGGAATGGAATGGAACGGAATGGACGCGAATGAAATGGAATGGAACGGAATGGACTCGGATGGAACGGAACGGAATGGAACGGAATGGAATGGAATTTACTCGAATGGGATGGAATGGAA",
    ref_window_seq: Some(b"AGTTGAATTGAATGGACCCGAAAGCAATGGAAGGAATGGAATGGAACGGATTGGAAGGGAATGGAATGGAATGAAATGGAAAAGACTCGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGACTCGAATGAAATGGAATGGACTCGAATGAAATGGAATGGACTAGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATGGAATCGACTCGAGTGGAATGGAATGGACTCGAAAGAAATGGAATGCAGTGGAATGGACTCGAATGGAATGCAATGGAATGGAATAGACTCGAACGGAATGGAATGGAATGGAATGGAATGGAATGGAACGGAATGGACGCGAATGAAATGGAATGGAACGGAATGGACTCGGATGGAACGGAACGGAATGGAACGGAATGGAATGGAATTTACTCGAATGGGATGGAATGGAA"),
    expected_head60: b"AGTTGAATTGAATGGACCCGAAAGCAATGGAATGGAATGGAACGGATTGGAAGGGAATGG",
    expected_tail60: b"TGGAACGGAACGGAATGGAACGGAATGGAATGGAATTTACTCGAATGGGATGGAATGGAA",
    reads: HIFI_SV219_READS,
};

    fn parse_cigar_str(cigar_str: &str) -> Vec<(u32, CigarKind)> {
        let mut out = Vec::new();
        let mut num = 0u32;
        for b in cigar_str.bytes() {
            if b.is_ascii_digit() {
                num = num * 10 + u32::from(b - b'0');
            } else {
                let kind = match b {
                    b'M' => CigarKind::Match,
                    b'=' => CigarKind::SequenceMatch,
                    b'X' => CigarKind::SequenceMismatch,
                    b'I' => CigarKind::Insertion,
                    b'D' => CigarKind::Deletion,
                    b'N' => CigarKind::Skip,
                    b'S' => CigarKind::SoftClip,
                    b'H' => CigarKind::HardClip,
                    b'P' => CigarKind::Pad,
                    other => panic!("unexpected CIGAR op byte: {other}"),
                };
                out.push((num, kind));
                num = 0;
            }
        }
        out
    }

    fn shuffle_slice<T>(items: &mut [T], seed: u64) {
        let mut state = seed;
        let n = items.len();
        if n <= 1 {
            return;
        }
        for i in (1..n).rev() {
            state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
            let j = (mix64(state) as usize) % (i + 1);
            items.swap(i, j);
        }
    }

    fn cluster_to_poa_reads(cluster: &VerbatimSvCluster) -> Vec<PoaRead<'static>> {
        cluster
            .reads
            .iter()
            .map(|rw| PoaRead::from_phred33(rw.qname.as_bytes(), rw.seq_window, rw.qual_window))
            .collect()
    }

    /// Real-data provenance:
    /// Verbatim `HG002` ONT R10.4.1 SUP (`ONT_INS200`, `ONT_DEL189`) and `HG008` PacBio Revio HiFi
    /// (`HIFI_SV88`, `HIFI_SV19`, `HIFI_SV242`) read windows from `scratch/m0/m0_bnd_ont.json`.
    #[test]
    fn explicit_poa_consensus_accuracy_and_12k_node_bound_across_5_clusters() {
        use crate::sv_align::{align_contig_to_ref, SvEventKind, DEFAULT_SV_ALIGN_CONFIG};

        for cluster in [
            &ONT_INS200,
            &ONT_DEL189,
            &ONT_INS3979,
            &HIFI_SV88,
            &HIFI_SV19,
            &HIFI_SV242,
            &HIFI_SV219,
        ] {
            assert!(cluster.end1 >= cluster.pos1, "{}", cluster.id);
            assert!(matches!(cluster.svtype, "INS" | "DEL"), "{}", cluster.id);
            assert_eq!(cluster.flank_bp, DEFAULT_POA_FLANK_BP, "{}", cluster.id);
            for rw in cluster.reads {
                assert!(rw.read_pos1 < rw.read_end1, "{}", rw.qname);
            }
        }

        for cluster in [
            &ONT_INS200,
            &ONT_DEL189,
            &HIFI_SV88,
            &HIFI_SV19,
            &HIFI_SV242,
        ] {
            let reads = cluster_to_poa_reads(cluster);
            let cons = run_poa_consensus(&reads, &DEFAULT_POA_CONFIG)
                .expect("valid explicit POA config")
                .expect("non-empty consensus");

            assert_eq!(cons.reads_integrated, reads.len(), "{}", cluster.id);
            assert_eq!(cons.reads_capped_by_nodes, 0, "{}", cluster.id);
            assert!(
                cons.dag_nodes <= MAX_POA_DAG_NODES,
                "{}: dag_nodes {} > {}",
                cluster.id,
                cons.dag_nodes,
                MAX_POA_DAG_NODES
            );
            assert_eq!(cons.seq.len(), cons.base_weights.len(), "{}", cluster.id);
            assert_eq!(
                cons.seq.len(),
                cons.base_read_counts.len(),
                "{}",
                cluster.id
            );
            assert!(cons.total_weight > 0, "{}", cluster.id);

            // Exact 60-bp left/right flank agreement with M0 pyabpoa calibration & reference anchors.
            assert_eq!(
                &cons.seq[..60],
                cluster.expected_head60,
                "{}: head60 mismatch",
                cluster.id
            );
            assert_eq!(
                &cons.seq[cons.seq.len() - 60..],
                cluster.expected_tail60,
                "{}: tail60 mismatch",
                cluster.id
            );
            assert_eq!(
                &cons.seq[..30],
                &cluster.ref_left_anchor_250bp[..30],
                "{}: left 30bp ref anchor mismatch",
                cluster.id
            );
            assert_eq!(
                &cons.seq[cons.seq.len() - 30..],
                &cluster.ref_right_anchor_250bp[220..],
                "{}: right 30bp ref anchor mismatch",
                cluster.id
            );
        }

        // Verify exact contig-to-reference SV event reconstruction on all clusters with `ref_window_seq`.
        // `ONT_INS200` carries a cis-phased germline `2I` `77 bp` upstream (`174M2I77M200I250M` -> `703 bp`
        // consensus on `501 bp` reference); `<= 15 bp` same-sign cluster separation isolates the `+200 bp`
        // pure SV insertion without merging the `77 bp`-distant `2I` micro-indel.
        let ont_ins_cons =
            run_poa_consensus(&cluster_to_poa_reads(&ONT_INS200), &DEFAULT_POA_CONFIG)
                .unwrap()
                .unwrap();
        assert_eq!(ont_ins_cons.seq.len(), 703);
        let ont_ref = ONT_INS200.ref_window_seq.unwrap();
        let ev_ins200_full = align_contig_to_ref(
            ont_ref,
            Pos1(ONT_INS200.pos1 - 250),
            &ont_ins_cons.seq,
            &DEFAULT_SV_ALIGN_CONFIG,
        )
        .expect("ONT_INS200 full-window aligned event");
        assert_eq!(ev_ins200_full.sv_len, 200);
        let ev_ins200_core = align_contig_to_ref(
            &ont_ref[198..],
            Pos1(ONT_INS200.pos1 - 250 + 198),
            &ont_ins_cons.seq[200..],
            &DEFAULT_SV_ALIGN_CONFIG,
        )
        .expect("ONT_INS200 core SV aligned event");
        assert_eq!(ev_ins200_core.sv_len, 200);
        assert!(matches!(
            ev_ins200_core.kind,
            SvEventKind::Insertion | SvEventKind::TandemDuplication
        ));

        let ont_del_cons =
            run_poa_consensus(&cluster_to_poa_reads(&ONT_DEL189), &DEFAULT_POA_CONFIG)
                .unwrap()
                .unwrap();
        let ev_del189 = align_contig_to_ref(
            ONT_DEL189.ref_window_seq.unwrap(),
            Pos1(ONT_DEL189.pos1 - 250),
            &ont_del_cons.seq,
            &DEFAULT_SV_ALIGN_CONFIG,
        )
        .expect("ONT_DEL189 aligned event");
        assert_eq!(ev_del189.kind, SvEventKind::Deletion);
        assert_eq!(ev_del189.sv_len, -189);

        let hifi_sv88_cons =
            run_poa_consensus(&cluster_to_poa_reads(&HIFI_SV88), &DEFAULT_POA_CONFIG)
                .unwrap()
                .unwrap();
        let ev_sv88 = align_contig_to_ref(
            HIFI_SV88.ref_window_seq.unwrap(),
            Pos1(HIFI_SV88.pos1 - 250),
            &hifi_sv88_cons.seq,
            &DEFAULT_SV_ALIGN_CONFIG,
        )
        .expect("HIFI_SV88 aligned event");
        assert!(
            (1_330..=1_355).contains(&ev_sv88.sv_len),
            "unexpected HIFI_SV88 sv_len={}",
            ev_sv88.sv_len
        );

        let hifi_sv242_cons =
            run_poa_consensus(&cluster_to_poa_reads(&HIFI_SV242), &DEFAULT_POA_CONFIG)
                .unwrap()
                .unwrap();
        let ev_sv242 = align_contig_to_ref(
            HIFI_SV242.ref_window_seq.unwrap(),
            Pos1(HIFI_SV242.pos1 - 250),
            &hifi_sv242_cons.seq,
            &DEFAULT_SV_ALIGN_CONFIG,
        )
        .expect("HIFI_SV242 aligned event");
        assert!(
            (2_410..=2_475).contains(&ev_sv242.sv_len),
            "unexpected HIFI_SV242 sv_len={}",
            ev_sv242.sv_len
        );

        // HIFI_SV19 (3,190 bp DEL): 501 bp ALT consensus preserves full 250 bp left + 1 bp anchor + 250 bp right
        // (with the single cis-phased germline `G -> T` SNP at right-flank offset 104 present on all HG008 DEL reads).
        let hifi_sv19_cons =
            run_poa_consensus(&cluster_to_poa_reads(&HIFI_SV19), &DEFAULT_POA_CONFIG)
                .unwrap()
                .unwrap();
        assert_eq!(hifi_sv19_cons.seq.len(), 501);
        assert_eq!(&hifi_sv19_cons.seq[..250], HIFI_SV19.ref_left_anchor_250bp);
        let right_mismatches = hifi_sv19_cons.seq[251..]
            .iter()
            .zip(HIFI_SV19.ref_right_anchor_250bp.iter())
            .filter(|(a, b)| a != b)
            .count();
        assert_eq!(right_mismatches, 1);
    }

    /// Real-data provenance:
    /// Verbatim `HG002` ONT `chr21:17730247` `3,979 bp` insertion (`ONT_INS3979`, `4,469..4,484 bp`
    /// windows) and `HG008` Revio HiFi `chr1:224013772` `SV_219` `4,775 bp` insertion (`HIFI_SV219`,
    /// `5,235..5,273 bp` windows) proving split-junction POA preserves the 3' right flanking anchor
    /// without prefix truncation.
    #[test]
    fn split_junction_poa_preserves_right_anchor_on_ont_ins3979_and_hifi_sv219() {
        for cluster in [&ONT_INS3979, &HIFI_SV219] {
            let raw_reads = cluster_to_poa_reads(cluster);
            // `run_poa_consensus` must reject oversized (> 4,096 bp) unsplit windows rather than truncating.
            assert!(
                run_poa_consensus(&raw_reads, &DEFAULT_POA_CONFIG).is_err(),
                "{}: expected run_poa_consensus to reject >4,096 bp unsplit window",
                cluster.id
            );

            let split_reads: Vec<SplitJunctionRead<'_>> = cluster
                .reads
                .iter()
                .map(|rw| {
                    let pr =
                        PoaRead::from_phred33(rw.qname.as_bytes(), rw.seq_window, rw.qual_window);
                    SplitJunctionRead::from_full_window(
                        pr,
                        rw.sum_ins_ge20,
                        DEFAULT_POA_FLANK_BP,
                        SPLIT_JUNCTION_INNER_BP,
                    )
                    .expect("split junction slice")
                })
                .collect();

            for sr in &split_reads {
                assert!(sr.left.seq.len() <= MAX_SPLIT_JUNCTION_WINDOW_BP);
                assert!(sr.right.seq.len() <= MAX_SPLIT_JUNCTION_WINDOW_BP);
            }

            let sj = run_split_junction_poa(&split_reads, &DEFAULT_POA_CONFIG)
                .expect("valid split POA")
                .expect("non-empty split consensus");

            assert!(sj.left.dag_nodes <= MAX_POA_DAG_NODES);
            assert!(sj.right.dag_nodes <= MAX_POA_DAG_NODES);
            assert_eq!(&sj.left.seq[..60], cluster.expected_head60);
            assert_eq!(
                &sj.right.seq[sj.right.seq.len() - 60..],
                cluster.expected_tail60
            );
            assert_eq!(
                &sj.right.seq[sj.right.seq.len() - 30..],
                &cluster.ref_right_anchor_250bp[220..],
                "{}: split-junction must preserve right 30bp reference anchor",
                cluster.id
            );

            // Also verify end-to-end through `LongReadSvCollector` CIGAR extraction (`INS > 3,596 bp`).
            let win_start = Pos1(cluster.pos1 - 250);
            let mut collector = LongReadSvCollector::new(
                cluster.chrom,
                Pos1(cluster.pos1 - 1_000),
                Pos1(cluster.pos1 + 1_000),
                DEFAULT_LONG_READ_COLLECTOR_CONFIG,
            )
            .unwrap();

            for rw in cluster.reads {
                let cig = parse_cigar_str(rw.window_cigar);
                let outcome = collector.observe_long_read(BorrowedLongRead {
                    qname: rw.qname.as_bytes(),
                    flags: rw.flag,
                    pos: win_start,
                    mapq: rw.mapq,
                    cigar: &cig,
                    seq: rw.seq_window,
                    qual: QualSlice::Phred33(rw.qual_window),
                    color: SampleColor::Tumor,
                });
                assert_eq!(
                    outcome,
                    LongReadObserveOutcome::Accepted {
                        sv_events_recorded: 1
                    }
                );
            }

            let clusters = collector.clusters();
            assert_eq!(clusters.len(), 1);
            assert!(clusters[0].uses_split_junction());
            match clusters[0].run_consensus(&DEFAULT_POA_CONFIG).unwrap() {
                Some(ClusterConsensus::SplitJunction(csj)) => {
                    assert_eq!(
                        &csj.right.seq[csj.right.seq.len() - 30..],
                        &cluster.ref_right_anchor_250bp[220..],
                        "{}: collector SplitJunction right anchor mismatch",
                        cluster.id
                    );
                    let ratio = (csj.consensus_ins_len.min(cluster.truth_svlen) as f64)
                        / (csj.consensus_ins_len.max(cluster.truth_svlen) as f64);
                    assert!(ratio >= 0.99, "{}: ratio={ratio}", cluster.id);
                }
                other => panic!("expected SplitJunction consensus, got {other:?}"),
            }
        }
    }

    /// Real-data provenance:
    /// Verbatim `HG008` Revio HiFi compound-heterozygous VNTR insertions at `chr1:224013772`:
    /// `SV_242` (`2,410 bp` INS, explicit `<= 4,096 bp`) and `SV_219` (`4,775 bp` INS, split-junction
    /// `> 3,596 bp`). Verifies allele separation (`len_ratio = 0.51 < 0.70`), full deduplicated
    /// `Tumor`/`Normal` statistics above `24` reads, and per-cluster `<= 24` POA downsampling.
    #[test]
    fn compound_het_separation_dedup_stats_and_per_cluster_24_cap() {
        let locus = HIFI_SV242.pos1;
        assert_eq!(locus, HIFI_SV219.pos1);
        let win_start = Pos1(locus - 250);

        let mut collector = LongReadSvCollector::new(
            "chr1",
            Pos1(locus - 2_000),
            Pos1(locus + 2_000),
            DEFAULT_LONG_READ_COLLECTOR_CONFIG,
        )
        .unwrap();

        // Feed 32 distinct Tumor molecules for allele 1 (`HIFI_SV242`, > 24 POA cap!) plus 4 duplicate
        // supplementary alignments of molecules 0..4 and 3 Normal molecules.
        let cig_242_0 = parse_cigar_str(HIFI_SV242.reads[0].window_cigar);
        let cig_242_1 = parse_cigar_str(HIFI_SV242.reads[1].window_cigar);

        for idx in 0..32u32 {
            let rw = &HIFI_SV242.reads[(idx as usize) % 2];
            let cig = if idx % 2 == 0 { &cig_242_0 } else { &cig_242_1 };
            let qn = format!("{}:mol:{idx}", rw.qname);
            let flags = if idx % 3 == 0 { 0 } else { 16 };
            let out = collector.observe_long_read(BorrowedLongRead {
                qname: qn.as_bytes(),
                flags,
                pos: win_start,
                mapq: rw.mapq,
                cigar: cig,
                seq: rw.seq_window,
                qual: QualSlice::Phred33(rw.qual_window),
                color: SampleColor::Tumor,
            });
            assert_eq!(
                out,
                LongReadObserveOutcome::Accepted {
                    sv_events_recorded: 1
                }
            );

            if idx < 4 {
                // Supplementary (`0x800`) duplicate observation of the exact same Tumor molecule `qn`:
                let dup_out = collector.observe_long_read(BorrowedLongRead {
                    qname: qn.as_bytes(),
                    flags: flags | 0x0800,
                    pos: win_start,
                    mapq: rw.mapq.saturating_sub(5),
                    cigar: cig,
                    seq: rw.seq_window,
                    qual: QualSlice::Phred33(rw.qual_window),
                    color: SampleColor::Tumor,
                });
                assert_eq!(
                    dup_out,
                    LongReadObserveOutcome::Accepted {
                        sv_events_recorded: 1
                    }
                );
            }
        }

        for n_idx in 0..3u32 {
            let rw = &HIFI_SV242.reads[(n_idx as usize) % 2];
            let cig = if n_idx % 2 == 0 {
                &cig_242_0
            } else {
                &cig_242_1
            };
            let qn = format!("{}:norm:{n_idx}", rw.qname);
            collector.observe_long_read(BorrowedLongRead {
                qname: qn.as_bytes(),
                flags: 0,
                pos: win_start,
                mapq: 60,
                cigar: cig,
                seq: rw.seq_window,
                qual: QualSlice::Phred33(rw.qual_window),
                color: SampleColor::Normal,
            });
        }

        // Feed only 2 Tumor molecules for allele 2 (`HIFI_SV219`, 4,775 bp INS) at the SAME locus.
        for rw in HIFI_SV219.reads {
            let cig = parse_cigar_str(rw.window_cigar);
            collector.observe_long_read(BorrowedLongRead {
                qname: rw.qname.as_bytes(),
                flags: rw.flag,
                pos: win_start,
                mapq: rw.mapq,
                cigar: &cig,
                seq: rw.seq_window,
                qual: QualSlice::Phred33(rw.qual_window),
                color: SampleColor::Tumor,
            });
        }

        assert_eq!(
            collector.used_tile_bytes(),
            collector.recompute_tile_bytes()
        );
        assert!(
            collector.used_tile_bytes()
                >= collector.clusters.capacity() * std::mem::size_of::<LongReadCluster>()
        );
        assert!(collector.used_tile_bytes() <= collector.config().max_tile_bytes);
        let clusters = collector.clusters();
        assert_eq!(
            clusters.len(),
            2,
            "compound-het alleles at chr1:224013772 must stay separated"
        );

        let c_short = clusters
            .iter()
            .find(|c| c.mean_sv_len < 3_000)
            .expect("SV_242 (~2,410 bp) cluster");
        let c_long = clusters
            .iter()
            .find(|c| c.mean_sv_len > 4_500)
            .expect("SV_219 (~4,775 bp) cluster");

        // Allele 1: full deduped Tumor count = 32 (4 supplementary duplicates collapsed!), Normal = 3,
        // while retained POA sequences are capped strictly at `MAX_POA_CLUSTER_READS = 24`.
        assert_eq!(c_short.tumor_stats.read_count, 32);
        assert_eq!(c_short.normal_stats.read_count, 3);
        assert_eq!(c_short.total_read_count(), 35);
        assert_eq!(
            c_short.tumor_stats.fwd_count + c_short.tumor_stats.rev_count,
            32
        );
        assert!(c_short.tumor_stats.mean_mapq() >= 59.0);
        assert!(c_short.tumor_stats.mean_base_qual() > 25.0);
        assert!(c_short.tumor_stats.mean_pos_from_end() > 200.0);
        assert_eq!(c_short.retained_poa_read_count(), MAX_POA_CLUSTER_READS);
        assert!(!c_short.uses_split_junction());

        // Allele 2: NOT starved by Allele 1's 32 reads; keeps both reads and runs SplitJunction POA.
        assert_eq!(c_long.tumor_stats.read_count, 2);
        assert_eq!(c_long.normal_stats.read_count, 0);
        assert_eq!(c_long.retained_poa_read_count(), 2);
        assert!(c_long.uses_split_junction());

        match c_short.run_consensus(&DEFAULT_POA_CONFIG).unwrap() {
            Some(ClusterConsensus::Explicit(cons1)) => {
                assert_eq!(cons1.reads_integrated, MAX_POA_CLUSTER_READS);
                // `HIFI_SV242` read 0 has `q_start = 254` (`28M4D156M1D43M1D27M`), so 250-bp query
                // flank slicing starts at `q = 4` (`expected_head60[4..]`) and `ref_window_start = win_start + 4`.
                assert!(cons1.seq.starts_with(&HIFI_SV242.expected_head60[4..]));
                assert_eq!(
                    &cons1.seq[cons1.seq.len() - 60..],
                    HIFI_SV242.expected_tail60
                );
            }
            other => panic!("expected Explicit consensus for SV_242, got {other:?}"),
        }
        match c_long.run_consensus(&DEFAULT_POA_CONFIG).unwrap() {
            Some(ClusterConsensus::SplitJunction(cons2)) => {
                // `HIFI_SV219` read 0 has `q_start = 259` (`28M4D231M`) and read 1 has `q_start = 247`,
                // so the 500-bp left consensus overlaps `expected_head60[9..60]` and the right consensus
                // preserves the exact 3' reference anchor.
                assert!(cons2
                    .left
                    .seq
                    .windows(51)
                    .any(|w| w == &HIFI_SV219.expected_head60[9..60]));
                assert_eq!(
                    &cons2.right.seq[cons2.right.seq.len() - 30..],
                    &HIFI_SV219.ref_right_anchor_250bp[220..]
                );
            }
            other => panic!("expected SplitJunction consensus for SV_219, got {other:?}"),
        }

        // Primary span summary excludes the 4 supplementary (`0x800`) duplicates: 32 + 2 = 34 Tumor, 3 Normal.
        let span_sum = collector.summarize_locus(Pos1(locus), Pos1(locus), 200);
        assert_eq!(span_sum.tumor.overlapping, 34);
        assert_eq!(span_sum.normal.overlapping, 3);
        assert_eq!(span_sum.tumor.spanning, 34);
    }

    /// Real-data provenance:
    /// Verbatim `HG002` ONT `ONT_INS200` (`703 bp`), `ONT_DEL189` (`501 bp`), and `HG008` HiFi
    /// `HIFI_SV19` (`502 bp`) read sequences/qualities testing `<= 15 bp` vs `16 bp` CIGAR gap
    /// coalescing, `<= 500 bp` DEL window bounding, `Skip` (`N`) splice immunity, and scattered
    /// `1-bp` homopolymer error rejection.
    #[test]
    fn cigar_indel_coalescing_15bp_boundary_del_500bp_window_and_noise_filter() {
        let r_ins = &ONT_INS200.reads[0]; // len = 703
        let r_del = &ONT_DEL189.reads[0]; // len = 501
        let r_sv19 = &HIFI_SV19.reads[1]; // len = 502 (`86M1D155M1I9M3190D28M1I222M`)

        // 1. Verbatim `ONT_DEL189` (501 bp) and `HIFI_SV19` (502 bp) extract strictly `<= 500 bp` DEL windows.
        for (rw, pos1) in [
            (r_del, ONT_DEL189.pos1 - 250),
            (r_sv19, HIFI_SV19.pos1 - 250),
        ] {
            let cig = parse_cigar_str(rw.window_cigar);
            let obs = extract_long_read_sv_obs(
                &BorrowedLongRead {
                    qname: rw.qname.as_bytes(),
                    flags: rw.flag,
                    pos: Pos1(pos1),
                    mapq: rw.mapq,
                    cigar: &cig,
                    seq: rw.seq_window,
                    qual: QualSlice::Phred33(rw.qual_window),
                    color: SampleColor::Tumor,
                },
                MIN_LONG_READ_SV_BP,
                MAX_CIGAR_COALESCE_GAP_BP,
                DEFAULT_POA_FLANK_BP,
            );
            assert_eq!(obs.len(), 1);
            assert_eq!(obs[0].kind, LongReadSvKind::Deletion);
            assert_eq!(obs[0].sv_len, rw.sum_del_ge20);
            match &obs[0].payload {
                LongReadPoaPayload::Explicit { seq, qual_raw } => {
                    assert!(
                        seq.len() <= MAX_DEL_POA_WINDOW_BP,
                        "DEL window {} exceeded 500 bp",
                        seq.len()
                    );
                    assert_eq!(seq.len(), qual_raw.len());
                }
                other => panic!("expected Explicit DEL payload, got {other:?}"),
            }
        }

        // 2. Fragmented insertion coalescing at exact `15 bp` boundary (`20I + 15M + 18I` -> `38 bp >= 30`),
        //    including an absorbed `2I` micro-indel (`18I + 7M + 2I + 6M + 16I` -> `36 bp >= 30`),
        //    versus `16 bp` gap (`20I + 16M + 18I` -> unmerged, `< 30 bp` each -> empty).
        let cig_ins_15 = parse_cigar_str("251M20I15M18I399M"); // 251+20+15+18+399 = 703
        let obs_ins_15 = extract_long_read_sv_obs(
            &BorrowedLongRead {
                qname: r_ins.qname.as_bytes(),
                flags: 0,
                pos: Pos1(15_030_853),
                mapq: 60,
                cigar: &cig_ins_15,
                seq: r_ins.seq_window,
                qual: QualSlice::Phred33(r_ins.qual_window),
                color: SampleColor::Tumor,
            },
            MIN_LONG_READ_SV_BP,
            MAX_CIGAR_COALESCE_GAP_BP,
            DEFAULT_POA_FLANK_BP,
        );
        assert_eq!(obs_ins_15.len(), 1);
        assert_eq!(obs_ins_15[0].kind, LongReadSvKind::Insertion);
        assert_eq!(obs_ins_15[0].sv_len, 38);

        let cig_ins_micro = parse_cigar_str("251M18I7M2I6M16I403M"); // 251+18+7+2+6+16+403 = 703
        let obs_ins_micro = extract_long_read_sv_obs(
            &BorrowedLongRead {
                qname: r_ins.qname.as_bytes(),
                flags: 0,
                pos: Pos1(15_030_853),
                mapq: 60,
                cigar: &cig_ins_micro,
                seq: r_ins.seq_window,
                qual: QualSlice::Phred33(r_ins.qual_window),
                color: SampleColor::Tumor,
            },
            MIN_LONG_READ_SV_BP,
            MAX_CIGAR_COALESCE_GAP_BP,
            DEFAULT_POA_FLANK_BP,
        );
        assert_eq!(obs_ins_micro.len(), 1);
        assert_eq!(obs_ins_micro[0].sv_len, 36);

        let cig_ins_16 = parse_cigar_str("251M20I16M18I398M"); // 16M > 15 -> not coalesced!
        let obs_ins_16 = extract_long_read_sv_obs(
            &BorrowedLongRead {
                qname: r_ins.qname.as_bytes(),
                flags: 0,
                pos: Pos1(15_030_853),
                mapq: 60,
                cigar: &cig_ins_16,
                seq: r_ins.seq_window,
                qual: QualSlice::Phred33(r_ins.qual_window),
                color: SampleColor::Tumor,
            },
            MIN_LONG_READ_SV_BP,
            MAX_CIGAR_COALESCE_GAP_BP,
            DEFAULT_POA_FLANK_BP,
        );
        assert!(obs_ins_16.is_empty());

        // 3. Fragmented deletion coalescing (`20D + 15M + 18D` -> `38 bp` DEL, `<= 500 bp` window) vs `16M` vs `189N`.
        let cig_del_15 = parse_cigar_str("245M20D15M18D241M"); // 245+15+241 = 501
        let obs_del_15 = extract_long_read_sv_obs(
            &BorrowedLongRead {
                qname: r_del.qname.as_bytes(),
                flags: 0,
                pos: Pos1(13_934_534),
                mapq: 60,
                cigar: &cig_del_15,
                seq: r_del.seq_window,
                qual: QualSlice::Phred33(r_del.qual_window),
                color: SampleColor::Tumor,
            },
            MIN_LONG_READ_SV_BP,
            MAX_CIGAR_COALESCE_GAP_BP,
            DEFAULT_POA_FLANK_BP,
        );
        assert_eq!(obs_del_15.len(), 1);
        assert_eq!(obs_del_15[0].kind, LongReadSvKind::Deletion);
        assert_eq!(obs_del_15[0].sv_len, 38);
        if let LongReadPoaPayload::Explicit { seq, .. } = &obs_del_15[0].payload {
            assert!(seq.len() <= MAX_DEL_POA_WINDOW_BP);
        }

        let cig_del_16 = parse_cigar_str("245M20D16M18D240M"); // 16M > 15 -> not coalesced!
        assert!(extract_long_read_sv_obs(
            &BorrowedLongRead {
                qname: r_del.qname.as_bytes(),
                flags: 0,
                pos: Pos1(13_934_534),
                mapq: 60,
                cigar: &cig_del_16,
                seq: r_del.seq_window,
                qual: QualSlice::Phred33(r_del.qual_window),
                color: SampleColor::Tumor,
            },
            MIN_LONG_READ_SV_BP,
            MAX_CIGAR_COALESCE_GAP_BP,
            DEFAULT_POA_FLANK_BP,
        )
        .is_empty());

        // RNA-seq `N` splice skip must never produce a genomic deletion SV.
        let cig_splice = parse_cigar_str("251M189N250M");
        assert!(extract_long_read_sv_obs(
            &BorrowedLongRead {
                qname: r_del.qname.as_bytes(),
                flags: 0,
                pos: Pos1(13_934_534),
                mapq: 60,
                cigar: &cig_splice,
                seq: r_del.seq_window,
                qual: QualSlice::Phred33(r_del.qual_window),
                color: SampleColor::Tumor,
            },
            MIN_LONG_READ_SV_BP,
            MAX_CIGAR_COALESCE_GAP_BP,
            DEFAULT_POA_FLANK_BP,
        )
        .is_empty());

        // 4. Scattered `1I 12M` homopolymer error chain (`30 * (1I + 12M) + 111M = 501 bp`) -> 0 SVs!
        let mut noisy_cigar = Vec::new();
        for _ in 0..30 {
            noisy_cigar.push((1, CigarKind::Insertion));
            noisy_cigar.push((12, CigarKind::Match));
        }
        noisy_cigar.push((111, CigarKind::Match));
        assert!(extract_long_read_sv_obs(
            &BorrowedLongRead {
                qname: r_del.qname.as_bytes(),
                flags: 0,
                pos: Pos1(13_934_534),
                mapq: 60,
                cigar: &noisy_cigar,
                seq: r_del.seq_window,
                qual: QualSlice::Phred33(r_del.qual_window),
                color: SampleColor::Tumor,
            },
            MIN_LONG_READ_SV_BP,
            MAX_CIGAR_COALESCE_GAP_BP,
            DEFAULT_POA_FLANK_BP,
        )
        .is_empty());
    }

    /// Real-data provenance:
    /// Verbatim `HG002` ONT `chr21` (`ONT_INS200`, `ONT_DEL189`, `ONT_INS3979`) and `HG008` HiFi
    /// (`HIFI_SV88`) clusters verifying 100% arrival-order-independent bit-for-bit determinism across
    /// `run_poa_consensus`, `run_split_junction_poa`, `cluster_long_read_sv_obs`, and `LongReadSvCollector`.
    #[test]
    fn shuffled_determinism_across_poa_split_junction_clustering_and_collector() {
        // 1. `run_poa_consensus` (> 24 read pool built from verbatim `HIFI_SV88` windows).
        let mut sv88_pool: Vec<(Vec<u8>, &'static [u8], &'static [u8])> = Vec::new();
        for rep in 0..5u32 {
            for rw in HIFI_SV88.reads {
                sv88_pool.push((
                    format!("{}:rep:{rep}", rw.qname).into_bytes(),
                    rw.seq_window,
                    rw.qual_window,
                ));
            }
        }
        assert_eq!(sv88_pool.len(), 30); // > 24!
        let base_reads: Vec<PoaRead<'_>> = sv88_pool
            .iter()
            .map(|(qn, s, q)| PoaRead::from_phred33(qn, s, q))
            .collect();
        let expected_poa = run_poa_consensus(&base_reads, &DEFAULT_POA_CONFIG)
            .unwrap()
            .unwrap();

        for perm in 1..=10u64 {
            let mut perm_reads = base_reads.clone();
            shuffle_slice(&mut perm_reads, 0xA5A5_5A5A_0000_0000 ^ perm);
            let got = run_poa_consensus(&perm_reads, &DEFAULT_POA_CONFIG)
                .unwrap()
                .unwrap();
            assert_eq!(got, expected_poa, "run_poa_consensus drift on perm {perm}");
        }

        // 2. `run_split_junction_poa` on `ONT_INS3979`.
        let base_split: Vec<SplitJunctionRead<'_>> = ONT_INS3979
            .reads
            .iter()
            .map(|rw| {
                SplitJunctionRead::from_full_window(
                    PoaRead::from_phred33(rw.qname.as_bytes(), rw.seq_window, rw.qual_window),
                    rw.sum_ins_ge20,
                    DEFAULT_POA_FLANK_BP,
                    SPLIT_JUNCTION_INNER_BP,
                )
                .unwrap()
            })
            .collect();
        let expected_split = run_split_junction_poa(&base_split, &DEFAULT_POA_CONFIG)
            .unwrap()
            .unwrap();
        for perm in 1..=10u64 {
            let mut perm_split = base_split.clone();
            shuffle_slice(&mut perm_split, 0x1234_5678_9ABC_DEF0 ^ perm);
            let got = run_split_junction_poa(&perm_split, &DEFAULT_POA_CONFIG)
                .unwrap()
                .unwrap();
            assert_eq!(
                got, expected_split,
                "run_split_junction_poa drift on perm {perm}"
            );
        }

        // 3. `LongReadSvCollector` & `cluster_long_read_sv_obs` across all 3 `chr21` ONT clusters.
        struct StreamTestRecord {
            qname: Vec<u8>,
            flags: u16,
            pos: Pos1,
            mapq: u8,
            cigar: Vec<(u32, CigarKind)>,
            seq: &'static [u8],
            qual: &'static [u8],
            color: SampleColor,
        }

        let mut chr21_records: Vec<StreamTestRecord> = Vec::new();
        for cluster in [&ONT_INS200, &ONT_DEL189, &ONT_INS3979] {
            let win_pos = Pos1(cluster.pos1 - 250);
            for (idx, rw) in cluster.reads.iter().enumerate() {
                let color = if idx % 3 == 2 {
                    SampleColor::Normal
                } else {
                    SampleColor::Tumor
                };
                chr21_records.push(StreamTestRecord {
                    qname: rw.qname.as_bytes().to_vec(),
                    flags: rw.flag,
                    pos: win_pos,
                    mapq: rw.mapq,
                    cigar: parse_cigar_str(rw.window_cigar),
                    seq: rw.seq_window,
                    qual: rw.qual_window,
                    color,
                });
            }
        }

        let run_stream =
            |order: &[usize]| -> (Vec<LongReadCluster>, Vec<LongReadSvObs>, LocusSpanSummary) {
                let mut col = LongReadSvCollector::new(
                    "chr21",
                    Pos1(13_900_000),
                    Pos1(17_800_000),
                    DEFAULT_LONG_READ_COLLECTOR_CONFIG,
                )
                .unwrap();
                let mut raw_obs = Vec::new();
                for &i in order {
                    let rec = &chr21_records[i];
                    let br = BorrowedLongRead {
                        qname: &rec.qname,
                        flags: rec.flags,
                        pos: rec.pos,
                        mapq: rec.mapq,
                        cigar: &rec.cigar,
                        seq: rec.seq,
                        qual: QualSlice::Phred33(rec.qual),
                        color: rec.color,
                    };
                    raw_obs.extend(extract_long_read_sv_obs(
                        &br,
                        MIN_LONG_READ_SV_BP,
                        MAX_CIGAR_COALESCE_GAP_BP,
                        DEFAULT_POA_FLANK_BP,
                    ));
                    col.observe_long_read(br);
                }
                let span_sum =
                    col.summarize_locus(Pos1(ONT_INS200.pos1), Pos1(ONT_INS200.pos1), 100);
                (col.clusters(), raw_obs, span_sum)
            };

        let base_idx: Vec<usize> = (0..chr21_records.len()).collect();
        let (exp_stream_clusters, base_obs, exp_span_sum) = run_stream(&base_idx);
        assert_eq!(exp_stream_clusters.len(), 3);
        let exp_batch_clusters = cluster_long_read_sv_obs(
            &base_obs,
            DEFAULT_CLUSTER_POS_TOL_BP,
            DEFAULT_CLUSTER_MIN_LEN_RATIO,
            DEFAULT_CLUSTER_HIGH_QUAL,
        )
        .unwrap();
        assert_eq!(exp_stream_clusters, exp_batch_clusters);

        for perm in 1..=10u64 {
            let mut perm_idx = base_idx.clone();
            shuffle_slice(&mut perm_idx, 0xCAFE_BABE_DEAD_BEEF ^ perm);
            let (got_stream, perm_obs, got_span_sum) = run_stream(&perm_idx);
            let got_batch = cluster_long_read_sv_obs(
                &perm_obs,
                DEFAULT_CLUSTER_POS_TOL_BP,
                DEFAULT_CLUSTER_MIN_LEN_RATIO,
                DEFAULT_CLUSTER_HIGH_QUAL,
            )
            .unwrap();
            assert_eq!(got_stream, exp_stream_clusters, "stream drift perm {perm}");
            assert_eq!(got_batch, exp_batch_clusters, "batch drift perm {perm}");
            assert_eq!(got_span_sum, exp_span_sum, "span summary drift perm {perm}");
        }
    }

    /// Real-data provenance:
    /// Verbatim `HIFI_SV88`, `ONT_DEL189`, and `ONT_INS3979` windows verifying:
    /// 1. Graceful `max_dag_nodes` ceiling in `run_poa_consensus` (zero panic/error when subsequent
    ///    reads would exceed `max_dag_nodes`);
    /// 2. Hard `MAX_LONG_READ_CLUSTERS = 1,024`, `MAX_LONG_READ_TILE_SPANS = 8,192`, and
    ///    `max_tile_bytes <= MAX_LONG_READ_TILE_BYTES = 16 MiB` enforcement in `LongReadSvCollector`.
    #[test]
    fn graceful_12k_dag_node_cap_and_16mib_tile_memory_cap_with_span_reservoir() {
        // 1. Tight `max_dag_nodes = 1_855` on `HIFI_SV88` (backbone = `1,846 bp`; extra bubble nodes > 9
        //    are gracefully skipped without error, returning a valid 1,846 bp consensus).
        let sv88_reads = cluster_to_poa_reads(&HIFI_SV88);
        let tight_poa_cfg = PoaConfig {
            max_dag_nodes: 1_855,
            ..DEFAULT_POA_CONFIG
        };
        let capped_cons = run_poa_consensus(&sv88_reads, &tight_poa_cfg)
            .expect("graceful node cap must not error")
            .expect("backbone fits 1,855 nodes");
        assert!(capped_cons.dag_nodes <= 1_855);
        assert!(capped_cons.reads_integrated >= 1);
        assert!(capped_cons.reads_capped_by_nodes >= 1);
        assert_eq!(
            capped_cons.reads_integrated + capped_cons.reads_capped_by_nodes,
            sv88_reads.len()
        );

        // If `max_dag_nodes` is smaller than every read in the cluster, returns `Ok(None)` cleanly.
        let tiny_poa_cfg = PoaConfig {
            max_dag_nodes: 100,
            ..DEFAULT_POA_CONFIG
        };
        assert_eq!(run_poa_consensus(&sv88_reads, &tiny_poa_cfg).unwrap(), None);

        // 2. Collector cluster cap (`MAX_LONG_READ_CLUSTERS = 1,024`), span cap (`8,192`), and byte cap.
        let tight_byte_cap = 512 * 1024; // 512 KiB <= 16 MiB to force active byte reclamation & capping!
        let col_cfg = LongReadCollectorConfig {
            max_tile_bytes: tight_byte_cap,
            max_clusters: MAX_LONG_READ_CLUSTERS,
            max_spans: MAX_LONG_READ_TILE_SPANS,
            ..DEFAULT_LONG_READ_COLLECTOR_CONFIG
        };
        let mut collector =
            LongReadSvCollector::new("chr21", Pos1(1), Pos1(50_000_000), col_cfg).unwrap();

        let rw_del = &ONT_DEL189.reads[0];
        let cig_del = parse_cigar_str(rw_del.window_cigar);
        let cig_wt = [(501u32, CigarKind::Match)];

        // Stream 1,100 distinct SV loci (> 1,024!) with 4 reads each + 9,000 WT spans (> 8,192!).
        for locus_idx in 0..1_100u32 {
            let base_pos = Pos1(10_000 + locus_idx * 2_000);
            for r_idx in 0..4u32 {
                let qn = format!("ont_stress:{locus_idx}:{r_idx}");
                collector.observe_long_read(BorrowedLongRead {
                    qname: qn.as_bytes(),
                    flags: if r_idx % 2 == 0 { 0 } else { 16 },
                    pos: base_pos,
                    mapq: 60,
                    cigar: &cig_del,
                    seq: rw_del.seq_window,
                    qual: QualSlice::Phred33(rw_del.qual_window),
                    color: SampleColor::Tumor,
                });
            }
        }
        for wt_idx in 0..5_000u32 {
            let qn = format!("ont_wt:{wt_idx}");
            collector.observe_long_read(BorrowedLongRead {
                qname: qn.as_bytes(),
                flags: if wt_idx % 2 == 0 { 0 } else { 16 },
                pos: Pos1(10_000),
                mapq: 60,
                cigar: &cig_wt,
                seq: rw_del.seq_window,
                qual: QualSlice::Phred33(rw_del.qual_window),
                color: if wt_idx % 5 == 0 {
                    SampleColor::Normal
                } else {
                    SampleColor::Tumor
                },
            });
        }

        assert!(collector.cluster_count() <= MAX_LONG_READ_CLUSTERS);
        assert!(collector.span_count() <= MAX_LONG_READ_TILE_SPANS);
        assert_eq!(
            collector.used_tile_bytes(),
            collector.recompute_tile_bytes()
        );
        assert!(
            collector.used_tile_bytes()
                >= collector.clusters.capacity() * std::mem::size_of::<LongReadCluster>()
        );
        assert!(collector.used_tile_bytes() <= tight_byte_cap);
        assert!(collector.used_tile_bytes() <= MAX_LONG_READ_TILE_BYTES);
        assert!(collector.stats().byte_cap_evictions_or_skips > 0);

        // Verify reservoir scaling in `summarize_locus` when `primary_spans_seen > MAX_LONG_READ_TILE_SPANS`.
        let default_col_cfg = DEFAULT_LONG_READ_COLLECTOR_CONFIG;
        let mut span_col =
            LongReadSvCollector::new("chr21", Pos1(1), Pos1(100_000), default_col_cfg).unwrap();
        for i in 0..9_000u32 {
            let qn = format!("deep_wt:{i}");
            span_col.observe_long_read(BorrowedLongRead {
                qname: qn.as_bytes(),
                flags: if i % 2 == 0 { 0 } else { 16 },
                pos: Pos1(1_000),
                mapq: 60,
                cigar: &cig_wt,
                seq: rw_del.seq_window,
                qual: QualSlice::Phred33(rw_del.qual_window),
                color: SampleColor::Tumor,
            });
        }
        assert_eq!(span_col.span_count(), MAX_LONG_READ_TILE_SPANS);
        assert!(span_col.used_tile_bytes() <= MAX_LONG_READ_TILE_BYTES);
        let scaled_sum = span_col.summarize_locus(Pos1(1_250), Pos1(1_250), 100);
        assert_eq!(scaled_sum.tumor.overlapping, 9_000);
        assert!((scaled_sum.tumor.mean_overlapping_mapq() - 60.0).abs() < 1e-6);
    }

    /// Real-data provenance:
    /// Verbatim `ONT_INS200` slices verifying quality weighting (`Q >= 10 -> 2`, `Q < 10 -> 1`),
    /// `SamRecord` ingestion, filter rejection outcomes, and configuration validation guards.
    #[test]
    fn quality_weights_sam_record_ingestion_and_config_validation() {
        let rw0 = &ONT_INS200.reads[0];
        let slice_80 = &rw0.seq_window[..80];

        // Construct a 2-read disagreement at position 40 using verbatim `ONT_INS200` sequence:
        // Read A has `Q = 40 >= 10` (`weight = 2`), Read B has mutated base with `Q = 5 < 10` (`weight = 1`).
        let mut seq_low_q = slice_80.to_vec();
        seq_low_q[40] = match slice_80[40] {
            b'A' => b'G',
            _ => b'A',
        };
        let qual_hi = vec![40u8; 80];
        let mut qual_lo = vec![40u8; 80];
        qual_lo[40] = 5; // Q = 5 < 10 -> weight 1!

        let two_reads = [
            PoaRead::from_raw_qual(b"ont_hi_q", slice_80, &qual_hi),
            PoaRead::from_raw_qual(b"ont_lo_q", &seq_low_q, &qual_lo),
        ];
        assert!((two_reads[0].mean_phred() - 40.0).abs() < 1e-9);
        let cons = run_poa_consensus(&two_reads, &DEFAULT_POA_CONFIG)
            .unwrap()
            .unwrap();
        assert_eq!(
            cons.seq.as_slice(),
            slice_80,
            "Q>=10 (weight=2) base must defeat Q<10 (weight=1) base"
        );

        // Empty slice & all-N read return `Ok(None)`.
        assert_eq!(run_poa_consensus(&[], &DEFAULT_POA_CONFIG).unwrap(), None);
        let all_n = [PoaRead::new(b"NNNNNN", QualSlice::Raw(&[]), 1)];
        assert_eq!(
            run_poa_consensus(&all_n, &DEFAULT_POA_CONFIG).unwrap(),
            None
        );

        // `SamRecord` ingestion & filter branches.
        let mut col = LongReadSvCollector::new(
            "chr21",
            Pos1(15_000_000),
            Pos1(15_050_000),
            DEFAULT_LONG_READ_COLLECTOR_CONFIG,
        )
        .unwrap();
        assert_eq!(col.chr(), "chr21");
        assert_eq!(col.tile_start(), Pos1(15_000_000));
        assert_eq!(col.tile_end(), Pos1(15_050_000));

        let mut rec = SamRecord::new();
        rec.name = rw0.qname.as_bytes().to_vec();
        rec.flags = rw0.flag;
        rec.reference_name = Some("chr21".to_string());
        rec.alignment_start = Some(Pos1(ONT_INS200.pos1 - 250));
        rec.mapping_quality = Some(rw0.mapq);
        rec.cigar = parse_cigar_str(rw0.window_cigar);
        rec.sequence = rw0.seq_window.to_vec();
        rec.quality_scores = b"*".to_vec(); // Missing QUAL = *
        assert_eq!(
            col.observe_sam_record(&rec, SampleColor::Tumor),
            LongReadObserveOutcome::Accepted {
                sv_events_recorded: 1
            }
        );
        assert_eq!(col.read_spans().len(), 1);

        // Wrong contig -> OutsideTile.
        let mut wrong_chr = rec.clone();
        wrong_chr.reference_name = Some("chr1".to_string());
        assert_eq!(
            col.observe_sam_record(&wrong_chr, SampleColor::Tumor),
            LongReadObserveOutcome::OutsideTile
        );

        // Secondary / duplicate / unmapped flags -> FilteredFlagsOrUnmapped.
        let mut dup_rec = rec.clone();
        dup_rec.flags = 0x0400;
        assert_eq!(
            col.observe_sam_record(&dup_rec, SampleColor::Tumor),
            LongReadObserveOutcome::FilteredFlagsOrUnmapped
        );
        let mut col_keep_dup = LongReadSvCollector::new(
            "chr1",
            Pos1(1),
            Pos1(50_000),
            LongReadCollectorConfig {
                reject_dup: false,
                ..DEFAULT_LONG_READ_COLLECTOR_CONFIG
            },
        )
        .expect("keep-dup long-read collector");
        assert_ne!(
            col_keep_dup.observe_sam_record(&dup_rec, SampleColor::Tumor),
            LongReadObserveOutcome::FilteredFlagsOrUnmapped
        );

        // Low MAPQ -> FilteredLowMapq.
        let mut low_mq = rec.clone();
        low_mq.mapping_quality = Some(2);
        assert_eq!(
            col.observe_sam_record(&low_mq, SampleColor::Tumor),
            LongReadObserveOutcome::FilteredLowMapq
        );

        // Invalid CIGAR length -> RejectedInvalidRecord.
        let mut bad_cig = rec;
        bad_cig.cigar = vec![(10, CigarKind::Match)];
        assert_eq!(
            col.observe_sam_record(&bad_cig, SampleColor::Tumor),
            LongReadObserveOutcome::RejectedInvalidRecord
        );

        // Configuration validation checks.
        assert!(PoaConfig {
            max_reads: 0,
            ..DEFAULT_POA_CONFIG
        }
        .validate()
        .is_err());
        assert!(PoaConfig {
            max_window_bp: MAX_POA_WINDOW_BP + 1,
            ..DEFAULT_POA_CONFIG
        }
        .validate()
        .is_err());
        assert!(PoaConfig {
            max_dag_nodes: MAX_POA_DAG_NODES + 1,
            ..DEFAULT_POA_CONFIG
        }
        .validate()
        .is_err());
        assert!(PoaConfig {
            band_width: MIN_POA_BAND_WIDTH - 1,
            ..DEFAULT_POA_CONFIG
        }
        .validate()
        .is_err());
        assert!(PoaConfig {
            match_score: 0,
            ..DEFAULT_POA_CONFIG
        }
        .validate()
        .is_err());
        assert!(LongReadCollectorConfig {
            cluster_min_len_ratio: 0.0,
            ..DEFAULT_LONG_READ_COLLECTOR_CONFIG
        }
        .validate()
        .is_err());
        assert!(LongReadSvCollector::new(
            "",
            Pos1(1),
            Pos1(100),
            DEFAULT_LONG_READ_COLLECTOR_CONFIG
        )
        .is_err());
        assert!(LongReadSvCollector::new(
            "chr1",
            Pos1(200),
            Pos1(100),
            DEFAULT_LONG_READ_COLLECTOR_CONFIG
        )
        .is_err());
        assert!(cluster_long_read_sv_obs(&[], 150, 1.5, 20).is_err());
    }

    /// Real-data provenance:
    /// Verbatim `HG008 C15-D3` PacBio HiFi CCS Tumor read `m84101_240226_212100_s2/54267952/ccs`
    /// (`flag = 0`, `mapq = 60`, `chr19:53167530` sub-window across `SV_150` `chr19:53167789-53169190`
    /// `-1,401 bp` somatic `DEL`), where minimap2 splits the deletion into `594D@53167795` +
    /// `4M 2I 2M 1D 10M 3D 27M` (`43 bp` non-del ref / `45 bp` query scar) + `749D@53168436` + `6M` + `5D`.
    ///
    /// Verifies that proportional scar bridging (`<= (cur.net_len() / 8).min(64)`) coalesces
    /// two `>= 200 bp` `Deletion` ops into a single `-1,350 bp` (`0.964 >= 0.70`) observation while
    /// keeping `< 200 bp` deletions, `>= 200 bp` insertions, and `> 64 bp` gaps unmerged.
    #[test]
    fn hg008_c15_d3_sv150_coalesces_scar_split_large_deletions_without_widening_short_indels() {
        const SV150_QNAME: &[u8] = b"m84101_240226_212100_s2/54267952/ccs";
        const SV150_POS1: Pos1 = Pos1(53_167_530);
        const SV150_CIGAR: &str = "255M1I5M594D4M2I2M1D10M3D27M749D6M5D34M1I157M1I65M";
        const SV150_SEQ: &[u8] = b"TCCCGGGTTCCCGCCATTCTCCTGCCTCAGCCTCCCGAGTAGCTGGGACCACAGGCGCCCGCCACCGCGCCCGGCTAATTTTTTGTATTTTTAGTAGAGACGGGGTTTCACCGTGTTAGCCAGGATGGTCTCGATCTCCTGACCTCGTGATCCACCCACCTCGGCCTCCTAAAGTGCTGGGATTACAGGCGTAAGCCAGGGTGCTTGGCCAACAATTTCTCTTGAGAAAAGAGGAGTCTGCCGGGCGCCGGTGGACTCTCAAAGTTCAATATTAAGAAAAATATTAAAAATTAAAAAATATTAAAAATATAAACTCTCAAAGTTCAATATTAAGAAAACAAAAAGCCCCAATTTTAAACATTGGAAAATGATTTGAACATACACTGCACAAAAGAAAATATTAATATATATAGATAATAAGCACATTAAAAGATATTCAACATCATAGTCATTAGGAAAATACAAATTAAACTACTAAATGTTGATTAGAAAGGCTGGAATTTAAAAACTAGCAATACCAAGTGTTAACAAGGATGTGAAAAAACTAAAATTCTCACACACTGGTAGTGG";
        const SV150_QUAL: &[u8] = b"I7II7ID+I+IIIDIDIIII2III<IIIII+ID7III7IIIIID2IID7IIDIDI772III2II$IDDD7II<I<IIIIIIIIIIIIDIIIIIIIIIII<22III<DIIIDI2<D<III<II2I22+IIIIDIIIDI+IIII<IIIIIIIIDII7III2IIIDI<IIDIIDIIIIIIIDIIIII<<I<II+<DII$I2<III<7IIDIDIIID<I<IIIIIIIIIIDIIIIIDIIIIIIIDI2II7I2I<IDDIIDIII7DIII<IIDIDIIIII27IIIIIIII<IIIIII$IIIIIIIII2IIIDDII7IIIIIIIDIII<ID+I7<II7II+III77IIIII+IID<I+III+II222IDI2IIIII<DII<II<III27DII7DD7IIII2IIIIIII7IIDIIIIIIIIIDIDIIIIIIII2DIIIIIIIIIIII<DIIIIIIDIIIIDDIDIIIII22DIIIIIIDIIII<II$DIIII<III<IIDIDDDIID+II+III77III<IIIDDIIIIII<I7IIII7IIIII7+IIIIIID7IIIII7IIIDD7<DI<IIIID<I";

        let cig_sv150 = parse_cigar_str(SV150_CIGAR);
        let obs = extract_long_read_sv_obs(
            &BorrowedLongRead {
                qname: SV150_QNAME,
                flags: 0,
                pos: SV150_POS1,
                mapq: 60,
                cigar: &cig_sv150,
                seq: SV150_SEQ,
                qual: QualSlice::Phred33(SV150_QUAL),
                color: SampleColor::Tumor,
            },
            MIN_LONG_READ_SV_BP,
            MAX_CIGAR_COALESCE_GAP_BP,
            DEFAULT_POA_FLANK_BP,
        );
        assert_eq!(
            obs.len(),
            1,
            "SV_150 scar-split deletion must coalesce into 1 SV"
        );
        assert_eq!(obs[0].kind, LongReadSvKind::Deletion);
        assert_eq!(obs[0].sv_len, 1_350);
        assert_eq!(obs[0].pos, Pos1(53_167_789));
        match &obs[0].payload {
            LongReadPoaPayload::Explicit { seq, qual_raw } => {
                assert!(seq.len() <= MAX_DEL_POA_WINDOW_BP);
                assert_eq!(seq.len(), qual_raw.len());
            }
            other => panic!("expected Explicit DEL payload for SV_150, got {other:?}"),
        }

        // Negative boundary 1: first component `< 200 bp` (`199D + 25M + 300D`) must NOT coalesce across `25 bp`.
        let cig_199_300 = parse_cigar_str("250M199D25M300D295M"); // 250 + 25 + 295 = 570
        let obs_199_300 = extract_long_read_sv_obs(
            &BorrowedLongRead {
                qname: SV150_QNAME,
                flags: 0,
                pos: SV150_POS1,
                mapq: 60,
                cigar: &cig_199_300,
                seq: SV150_SEQ,
                qual: QualSlice::Phred33(SV150_QUAL),
                color: SampleColor::Tumor,
            },
            MIN_LONG_READ_SV_BP,
            MAX_CIGAR_COALESCE_GAP_BP,
            DEFAULT_POA_FLANK_BP,
        );
        assert_eq!(obs_199_300.len(), 2);
        assert_eq!((obs_199_300[0].sv_len, obs_199_300[1].sv_len), (199, 300));

        // Negative boundary 2: second component `< 200 bp` (`300D + 25M + 199D`) must NOT coalesce across `25 bp`.
        let cig_300_199 = parse_cigar_str("250M300D25M199D295M");
        let obs_300_199 = extract_long_read_sv_obs(
            &BorrowedLongRead {
                qname: SV150_QNAME,
                flags: 0,
                pos: SV150_POS1,
                mapq: 60,
                cigar: &cig_300_199,
                seq: SV150_SEQ,
                qual: QualSlice::Phred33(SV150_QUAL),
                color: SampleColor::Tumor,
            },
            MIN_LONG_READ_SV_BP,
            MAX_CIGAR_COALESCE_GAP_BP,
            DEFAULT_POA_FLANK_BP,
        );
        assert_eq!(obs_300_199.len(), 2);
        assert_eq!((obs_300_199[0].sv_len, obs_300_199[1].sv_len), (300, 199));

        // Negative boundary 3: `>= 200 bp` Insertions (`200I + 25M + 200I`) stay capped at `15 bp`.
        let cig_ins_200 = parse_cigar_str("70M200I25M200I75M"); // 70 + 200 + 25 + 200 + 75 = 570
        let obs_ins_200 = extract_long_read_sv_obs(
            &BorrowedLongRead {
                qname: SV150_QNAME,
                flags: 0,
                pos: SV150_POS1,
                mapq: 60,
                cigar: &cig_ins_200,
                seq: SV150_SEQ,
                qual: QualSlice::Phred33(SV150_QUAL),
                color: SampleColor::Tumor,
            },
            MIN_LONG_READ_SV_BP,
            MAX_CIGAR_COALESCE_GAP_BP,
            DEFAULT_POA_FLANK_BP,
        );
        assert_eq!(obs_ins_200.len(), 2);
        assert_eq!((obs_ins_200[0].sv_len, obs_ins_200[1].sv_len), (200, 200));

        // Negative boundary 4: `> 64 bp` gap (`594D + 65M + 749D`) exceeds `min(594 / 8, 64) == 64`.
        let cig_gap_65 = parse_cigar_str("250M594D65M749D255M"); // 250 + 65 + 255 = 570
        let obs_gap_65 = extract_long_read_sv_obs(
            &BorrowedLongRead {
                qname: SV150_QNAME,
                flags: 0,
                pos: SV150_POS1,
                mapq: 60,
                cigar: &cig_gap_65,
                seq: SV150_SEQ,
                qual: QualSlice::Phred33(SV150_QUAL),
                color: SampleColor::Tumor,
            },
            MIN_LONG_READ_SV_BP,
            MAX_CIGAR_COALESCE_GAP_BP,
            DEFAULT_POA_FLANK_BP,
        );
        assert_eq!(obs_gap_65.len(), 2);
        assert_eq!((obs_gap_65[0].sv_len, obs_gap_65[1].sv_len), (594, 749));

        // Verify `span_cap_evictions_or_skips` and `total_tile_cap_evictions` on `max_spans = 2`.
        let mut tiny_span_col = LongReadSvCollector::new(
            "chr21",
            Pos1(1),
            Pos1(100_000),
            LongReadCollectorConfig {
                max_spans: 2,
                ..DEFAULT_LONG_READ_COLLECTOR_CONFIG
            },
        )
        .unwrap();
        let wt_cigar = [(570u32, CigarKind::Match)];
        for i in 0..5u32 {
            let qn = format!("wt_span_{i}");
            let _ = tiny_span_col.observe_long_read(BorrowedLongRead {
                qname: qn.as_bytes(),
                flags: 0,
                pos: Pos1(1_000 + i * 10),
                mapq: 60,
                cigar: &wt_cigar,
                seq: SV150_SEQ,
                qual: QualSlice::Phred33(SV150_QUAL),
                color: SampleColor::Tumor,
            });
        }
        assert_eq!(tiny_span_col.span_count(), 2);
        assert_eq!(tiny_span_col.stats().span_cap_evictions_or_skips, 3);
        assert_eq!(tiny_span_col.stats().total_tile_cap_evictions(), 3);
    }

    /// Real-data provenance:
    /// Verbatim `GIAB HG002 ONT_INS200` (`chr21:15014933`, `064ffe14-995d-4989-a25b-64ed7abd0d5a`),
    /// `ONT_DEL189`, and `GIAB HG008 PacBio HiFi HIFI_SV88` / `SV_150` sequences verifying Wave D1 fixes:
    /// 1. `extract_long_read_sv_obs` `CigarKind::Match` flush check subtracts `pending_ins_micro` /
    ///    `pending_del_micro` so `20I 8M 2I 7M 20I` and `20D 8M 2D 7M 20D` (`15 bp` match gap) coalesce;
    /// 2. Mixed `Explicit` (`<= 3,596 bp`) + `SplitJunction` (`> 3,596 bp`) cluster with partial
    ///    `left_flank_bp = 30` slices `Explicit` reads at `actual_flank + 250 bp` without interior spill;
    /// 3. Single 24-read cluster at `used_tile_bytes == max_tile_bytes` restores displaced victim and
    ///    increments `byte_cap_evictions_or_skips` on failed larger replacement (without draining unrelated donors);
    /// 4. Localized 3' VNTR copy difference (`len_diff = 1,000 > MAX_POA_BAND_WIDTH = 512`) integrates
    ///    via widened `eff_band <= len_diff + 64` within `PoaConfig::max_dp_cells`, while `max_dp_cells`
    ///    overflow gracefully increments `reads_capped_by_nodes`.
    #[test]
    fn wave_d2_micro_gap_mixed_flank_self_evict_restore_and_wide_band_dp_cap() {
        let rw0 = &ONT_INS200.reads[0];

        // 1. `20I 8M 2I 7M 20I` (`42 bp` net INS across `15 bp` match gap) and `20D 8M 2D 7M 20D` (`42 bp` DEL):
        let cig_frag_ins = parse_cigar_str("100M20I8M2I7M20I100M"); // q_len = 100+20+8+2+7+20+100 = 257
        let obs_frag_ins = extract_long_read_sv_obs(
            &BorrowedLongRead {
                qname: rw0.qname.as_bytes(),
                flags: 0,
                pos: Pos1(15_014_800),
                mapq: 60,
                cigar: &cig_frag_ins,
                seq: &rw0.seq_window[..257],
                qual: QualSlice::Phred33(&rw0.qual_window[..257]),
                color: SampleColor::Tumor,
            },
            MIN_LONG_READ_SV_BP,
            MAX_CIGAR_COALESCE_GAP_BP,
            DEFAULT_POA_FLANK_BP,
        );
        assert_eq!(obs_frag_ins.len(), 1, "20I+8M+2I+7M+20I must coalesce");
        assert_eq!(obs_frag_ins[0].kind, LongReadSvKind::Insertion);
        assert_eq!(obs_frag_ins[0].sv_len, 42);

        let cig_frag_del = parse_cigar_str("100M20D8M2D7M20D100M"); // q_len = 100+8+7+100 = 215
        let obs_frag_del = extract_long_read_sv_obs(
            &BorrowedLongRead {
                qname: rw0.qname.as_bytes(),
                flags: 0,
                pos: Pos1(15_014_800),
                mapq: 60,
                cigar: &cig_frag_del,
                seq: &rw0.seq_window[..215],
                qual: QualSlice::Phred33(&rw0.qual_window[..215]),
                color: SampleColor::Tumor,
            },
            MIN_LONG_READ_SV_BP,
            MAX_CIGAR_COALESCE_GAP_BP,
            DEFAULT_POA_FLANK_BP,
        );
        assert_eq!(obs_frag_del.len(), 1, "20D+8M+2D+7M+20D must coalesce");
        assert_eq!(obs_frag_del[0].kind, LongReadSvKind::Deletion);
        assert_eq!(obs_frag_del[0].sv_len, 42);

        // 2. Mixed `SplitJunction` (`3,700 bp`) + partial-flank `Explicit` (`3,500 bp`, `left_flank_bp = 30`):
        let base_block = rw0.seq_window; // 701 bp real ONT sequence
        let mut real_5k = Vec::with_capacity(4_907);
        for _ in 0..7 {
            real_5k.extend_from_slice(base_block);
        }
        let left_flank_250 = &real_5k[0..250];
        let ins_3700 = &real_5k[250..3_950];
        let right_flank_250 = &real_5k[3_950..4_200];

        let mut seq_3700 = Vec::with_capacity(4_200);
        seq_3700.extend_from_slice(left_flank_250);
        seq_3700.extend_from_slice(ins_3700);
        seq_3700.extend_from_slice(right_flank_250);
        let cig_3700 = parse_cigar_str("250M3700I250M");

        // Partial 30-bp left flank (`left_flank_250[220..250]`) + `3,500 bp` prefix/suffix of `ins_3700`:
        let mut seq_3500_partial = Vec::with_capacity(3_780);
        seq_3500_partial.extend_from_slice(&left_flank_250[220..250]);
        seq_3500_partial.extend_from_slice(&ins_3700[..1_750]);
        seq_3500_partial.extend_from_slice(&ins_3700[3_700 - 1_750..]);
        seq_3500_partial.extend_from_slice(right_flank_250);
        let cig_3500_partial = parse_cigar_str("30M3500I250M");

        let mut mixed_col = LongReadSvCollector::new(
            String::from("chr21"),
            Pos1(15_000_000),
            Pos1(15_050_000),
            DEFAULT_LONG_READ_COLLECTOR_CONFIG,
        )
        .unwrap();
        let _ = mixed_col.observe_long_read(BorrowedLongRead {
            qname: b"sj_3700_a",
            flags: 0,
            pos: Pos1(15_014_684),
            mapq: 60,
            cigar: &cig_3700,
            seq: &seq_3700,
            qual: QualSlice::Raw(&[]),
            color: SampleColor::Tumor,
        });
        for qn in [b"exp_3500_p1".as_slice(), b"exp_3500_p2".as_slice()] {
            let _ = mixed_col.observe_long_read(BorrowedLongRead {
                qname: qn,
                flags: 0,
                pos: Pos1(15_014_904),
                mapq: 60,
                cigar: &cig_3500_partial,
                seq: &seq_3500_partial,
                qual: QualSlice::Raw(&[]),
                color: SampleColor::Tumor,
            });
        }
        assert_eq!(mixed_col.cluster_count(), 1);
        let mixed_cl = &mixed_col.clusters_slice()[0];
        assert!(mixed_cl.uses_split_junction());
        let mut reuse_scratch = PoaDpScratch::new();
        let sj_cons = match mixed_cl
            .run_consensus_with_scratch(&DEFAULT_POA_CONFIG, &mut reuse_scratch)
            .unwrap()
            .unwrap()
        {
            ClusterConsensus::SplitJunction(sj) => sj,
            other => panic!("expected SplitJunction consensus, got {other:?}"),
        };
        assert_eq!(sj_cons.left.reads_integrated, 3);
        assert_eq!(sj_cons.left.total_reads_dropped(), 0);
        assert!(
            sj_cons.left.seq.ends_with(&ins_3700[..250]),
            "left junction consensus must end with exact 250bp 5' insertion prefix without interior bases"
        );

        // 3. Single 24-read cluster at exact `max_tile_bytes` + oversized higher-priority replacement:
        let rw_del = &ONT_DEL189.reads[0];
        let cig_del_part = parse_cigar_str("100M189D100M"); // 200 bp (`left_flank = 100 < 125` -> rank 1)
        let part_b = POA_RESERVOIR_ENTRY_OVERHEAD_BYTES + 200 + 200;
        let init_vec_cap = 8usize.min(DEFAULT_LONG_READ_COLLECTOR_CONFIG.max_clusters);
        let tight_24_bytes = init_vec_cap * std::mem::size_of::<LongReadCluster>()
            + 25 * DEDUP_QNAME_ENTRY_BYTES
            + 24 * part_b
            + 25 * SPAN_RESERVOIR_ENTRY_BYTES
            + 50; // < +200 B delta needed for `110M189D190M` unless a 2nd read is popped!
        let mut cap24_col = LongReadSvCollector::new(
            "chr21",
            Pos1(1),
            Pos1(100_000),
            LongReadCollectorConfig {
                max_tile_bytes: tight_24_bytes,
                ..DEFAULT_LONG_READ_COLLECTOR_CONFIG
            },
        )
        .unwrap();
        for i in 0..24u32 {
            let qn = format!("part24_{i}");
            let _ = cap24_col.observe_long_read(BorrowedLongRead {
                qname: qn.as_bytes(),
                flags: 0,
                pos: Pos1(20_000),
                mapq: 60,
                cigar: &cig_del_part,
                seq: &rw_del.seq_window[..200],
                qual: QualSlice::Phred33(&rw_del.qual_window[..200]),
                color: SampleColor::Tumor,
            });
        }
        assert_eq!(cap24_col.clusters_slice()[0].retained_poa_read_count(), 24);
        assert_eq!(cap24_col.subsampled_cluster_count(), 0);

        // Now find a partial-flank read `between_23_and_24` whose `PoaReservoirKey` sits strictly
        // BETWEEN the 23rd and 24th retained keys (`k_23 < key < k_24`) and carries a larger `300 bp`
        // (`110M189D190M`, `left_flank = 110 < 125` so still `partial_flank_rank == 1`, `+200 B > 50 B`!).
        // Because `k_23 < key`, `c_idx` MUST NOT evict `k_23` to fit `key`; it must restore `k_24`
        // (keeping all 24 reads intact) and increment `byte_cap_evictions_or_skips`!
        let keys_before: Vec<PoaReservoirKey> = cap24_col.clusters_slice()[0]
            .poa_reads
            .keys()
            .copied()
            .collect();
        let (k23, k24) = (keys_before[22], keys_before[23]);
        let cig_del_110_190 = parse_cigar_str("110M189D190M"); // 300 bp (+200 B > 50 B headroom)
        let mut mid_qn = Vec::new();
        for probe in 0..100_000u32 {
            let cand_qn = format!("mid_probe_{probe}");
            let dummy_obs = extract_long_read_sv_obs(
                &BorrowedLongRead {
                    qname: cand_qn.as_bytes(),
                    flags: 0,
                    pos: Pos1(19_990),
                    mapq: 60,
                    cigar: &cig_del_110_190,
                    seq: &rw_del.seq_window[..300],
                    qual: QualSlice::Phred33(&rw_del.qual_window[..300]),
                    color: SampleColor::Tumor,
                },
                MIN_LONG_READ_SV_BP,
                MAX_CIGAR_COALESCE_GAP_BP,
                DEFAULT_POA_FLANK_BP,
            );
            let ck = PoaReservoirKey::compute(DEFAULT_RESERVOIR_SEED, &dummy_obs[0], 125);
            if ck > k23 && ck < k24 {
                mid_qn = cand_qn.into_bytes();
                break;
            }
        }
        assert!(!mid_qn.is_empty(), "found probe with k23 < ck < k24");
        let _ = cap24_col.observe_long_read(BorrowedLongRead {
            qname: &mid_qn,
            flags: 0,
            pos: Pos1(19_990),
            mapq: 60,
            cigar: &cig_del_110_190,
            seq: &rw_del.seq_window[..300],
            qual: QualSlice::Phred33(&rw_del.qual_window[..300]),
            color: SampleColor::Tumor,
        });
        assert_eq!(cap24_col.subsampled_cluster_count(), 1);
        assert_eq!(
            cap24_col.clusters_slice()[0].retained_poa_read_count(),
            24,
            "failed replacement must restore k24 rather than leaving cluster at 23 reads"
        );
        assert_eq!(cap24_col.stats().byte_cap_evictions_or_skips, 1);
        assert_eq!(
            cap24_col.used_tile_bytes(),
            cap24_col.recompute_tile_bytes()
        );
        assert!(
            cap24_col.used_tile_bytes()
                >= cap24_col.clusters.capacity() * std::mem::size_of::<LongReadCluster>()
        );
        assert!(cap24_col.used_tile_bytes() <= tight_24_bytes);

        // 4. Localized 3' VNTR copy difference (`4,000 bp` backbone vs `3,000 bp` read, `len_diff = 1,000 > 512`):
        let vntr_4000 = &real_5k[..4_000];
        let mut vntr_3000 = Vec::with_capacity(3_000);
        vntr_3000.extend_from_slice(&vntr_4000[..2_750]);
        vntr_3000.extend_from_slice(&vntr_4000[3_750..4_000]);
        let wide_reads = [
            PoaRead::new(vntr_4000, QualSlice::Raw(&[]), 11),
            PoaRead::new(vntr_4000, QualSlice::Raw(&[]), 12),
            PoaRead::new(&vntr_3000, QualSlice::Raw(&[]), 13),
        ];
        let wide_cons =
            run_poa_consensus_with_scratch(&wide_reads, &DEFAULT_POA_CONFIG, &mut reuse_scratch)
                .unwrap()
                .unwrap();
        assert_eq!(
            wide_cons.reads_integrated, 3,
            "localized 3' 1,000bp VNTR diff must integrate via widened eff_band <= len_diff + 64"
        );
        assert_eq!(wide_cons.total_reads_dropped(), 0);

        // Tight `max_dp_cells` cap gracefully counts skipped reads in `reads_capped_by_nodes` and validates bounds.
        assert!(PoaConfig {
            max_dp_cells: 0,
            ..DEFAULT_POA_CONFIG
        }
        .validate()
        .is_err());
        assert!(PoaConfig {
            max_dp_cells: HARD_MAX_POA_DP_CELLS + 1,
            ..DEFAULT_POA_CONFIG
        }
        .validate()
        .is_err());
        let tiny_dp_cfg = PoaConfig {
            max_dp_cells: 100_000, // 4,000 rows * 129 cols = 516,000 > 100,000 -> CappedByNodes!
            ..DEFAULT_POA_CONFIG
        };
        let dp_capped_cons =
            run_poa_consensus_with_scratch(&wide_reads, &tiny_dp_cfg, &mut reuse_scratch)
                .unwrap()
                .unwrap();
        assert_eq!(dp_capped_cons.reads_integrated, 1);
        assert_eq!(dp_capped_cons.reads_capped_by_nodes, 2);
        assert_eq!(dp_capped_cons.reads_band_skipped, 0);
        assert_eq!(dp_capped_cons.total_reads_dropped(), 2);
    }

    /// Pure interval-geometry test (zero DNA sequences) verifying repeat-bounded clustering
    /// (`<= MAX_TRF_CLUSTER_SPAN_BP = 10,000 bp`) merges shifted observations inside one short TRF
    /// block while keeping observations outside or inside giant `> 10 kbp` repeats separate.
    #[test]
    fn cluster_long_read_sv_obs_with_trf_bounds_repeat_merging() {
        let mk_obs = |pos: u32, hash: u64| LongReadSvObs {
            kind: LongReadSvKind::Insertion,
            pos: Pos1(pos),
            end_pos: Pos1(pos),
            sv_len: 120,
            color: SampleColor::Tumor,
            qname_hash: hash,
            is_rev: false,
            mapq: 60,
            mean_qual_x1000: 30_000,
            min_dist_from_read_end: 500,
            left_flank_bp: 125,
            right_flank_bp: 125,
            hp: 0,
            ps: 0,
            platform: None,
            ref_window_start: Pos1(pos.saturating_sub(125)),
            ref_window_end: Pos1(pos.saturating_add(125)),
            payload: LongReadPoaPayload::Explicit {
                seq: Box::new([]),
                qual_raw: Box::new([]),
            },
        };
        // 300 bp apart (> default pos_tol_bp = 150) inside [1000, 2000] (span = 1000 <= 10 kb).
        let in_trf = [mk_obs(1_200, 1), mk_obs(1_500, 2)];
        assert_eq!(
            cluster_long_read_sv_obs(&in_trf, 150, 0.70, 20)
                .unwrap()
                .len(),
            2
        );
        let trf_small = [(1_000u32, 2_000u32)];
        assert_eq!(
            cluster_long_read_sv_obs_with_trf(&in_trf, 150, 0.70, 20, Some(&trf_small))
                .unwrap()
                .len(),
            1
        );
        // Outside TRF -> stays separate.
        let out_trf = [mk_obs(3_200, 3), mk_obs(3_500, 4)];
        assert_eq!(
            cluster_long_read_sv_obs_with_trf(&out_trf, 150, 0.70, 20, Some(&trf_small))
                .unwrap()
                .len(),
            2
        );
        // Inside giant 20 kbp repeat (> MAX_TRF_CLUSTER_SPAN_BP = 10_000) -> stays separate.
        let trf_giant = [(10_000u32, 30_000u32)];
        let in_giant = [mk_obs(11_200, 5), mk_obs(11_500, 6)];
        assert_eq!(
            cluster_long_read_sv_obs_with_trf(&in_giant, 150, 0.70, 20, Some(&trf_giant))
                .unwrap()
                .len(),
            2
        );
    }
}
