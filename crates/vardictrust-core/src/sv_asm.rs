//! Reference-seeded multi-`k` colored De Bruijn graph local SV assembler.
//!
//! Reconstructs somatic and germline structural-variant and tandem-duplication haplotypes
//! (`FLT3-ITD`, `CALR`, large indels) across an adaptive `k`-mer ladder with bounded-multiplicity
//! read-threaded cycle traversal and `Lancet`-style tumor/normal color tracking.
//!
//! # Empirical Invariants (`M0` `C08-D3` AML `FLT3-ITD` & `C06-D4` MPN `CALR`)
//! 1. **Adaptive `k` ladder retains `k = 31`:** [`adaptive_k_ladder`] selects `&[31, 45, 55]` for
//!    `median_read_len <= 125` and `&[31, 55, 75, 95]` for `median_read_len > 125`.
//! 2. **Quality floor [`DEFAULT_MIN_BASE_Q`] = `10` (never `>= 15`):** preserves Illumina 6-level
//!    binned `Q = 14` bases (`5.9%..9.4%` of `C08-D3` bases) while masking `Q = 2` tail errors.
//! 3. **Bounded-multiplicity ([`MAX_EDGE_VISITS`] = `2`) read-threaded cycle traversal:** allows
//!    duplicated reference spans to be traversed twice (`57/69/75/126/213 bp` tandem ITDs at
//!    `k = 31`) while requiring direct single-read co-threading before stacking a second cycle.
//! 4. **Non-reference-only (`< 10%`) branch pruning & unbounded unitig hops:** outgoing branches
//!    leaving reference spine nodes are *never* ratio-pruned (preserving `0.025%..0.07%` subclonal
//!    junctions on `10,000x..20,000x` panels), raw non-reference unitig hops are never capped at
//!    `<= 3`, and search is strictly deterministic (`BTreeMap`/`BTreeSet`/`BinaryHeap` only).
//!
//! # References
//! - Boudry A et al. *Frugal alignment-free identification of FLT3-internal tandem duplications
//!   with FiLT3r.* BMC Bioinformatics 23, 448 (2022). `doi:10.1186/s12859-022-04983-6`
//! - Narzisi G et al. *Genome-wide somatic variant calling using localized colored de Bruijn
//!   graphs (Lancet).* Communications Biology 1, 20 (2018). `doi:10.1038/s42003-018-0023-9`

use crate::reference::base_2bit;
use crate::sv_kmer::{
    adaptive_k_ladder, Kmer192, KmerIter, QualSlice, DEFAULT_MIN_BASE_Q, MAX_KMER_LEN,
    MAX_REF_KMER_WINDOW_BP,
};
use crate::types::{Pos1, VardictError};
use rustc_hash::{FxHashMap, FxHashSet};
use std::cmp::Ordering;
use std::collections::{BTreeMap, BinaryHeap};

/// Default and hard ceiling on distinct `k`-mer edges in a single-`k` local graph (`65,536`).
pub const MAX_GRAPH_KMERS: usize = 65_536;

/// Hard upper bound on `SvAssemblerConfig::max_graph_kmers` (`65,536`).
pub const HARD_MAX_GRAPH_KMERS: usize = MAX_GRAPH_KMERS;

/// Default and hard ceiling on assembled candidate haplotypes returned per window (`32`).
pub const MAX_CANDIDATE_PATHS: usize = 32;

/// Hard upper bound on `SvAssemblerConfig::max_candidate_paths` (`32`).
pub const HARD_MAX_CANDIDATE_PATHS: usize = MAX_CANDIDATE_PATHS;

/// Default and hard ceiling on assembled contig length in base pairs (`4,096 bp`).
pub const MAX_CONTIG_LEN: usize = 4_096;

/// Hard upper bound on `SvAssemblerConfig::max_contig_len` (`4,096 bp`).
pub const HARD_MAX_CONTIG_LEN: usize = MAX_CONTIG_LEN;

/// Default maximum visits per compacted unitig edge during tandem-cycle traversal (`2`).
pub const MAX_EDGE_VISITS: usize = 2;

/// Hard upper bound on `SvAssemblerConfig::max_edge_visits` (`4`).
pub const HARD_MAX_EDGE_VISITS: usize = 4;

/// Maximum homopolymer run length (`128 bp`) reconstructed across a `1-bp` self-loop (`u == v`).
pub const MAX_HOMOPOLYMER_SELF_LOOP_RUN_BP: usize = 128;

/// Minimum flanking homopolymer length (`5 bp`) required to bridge a single-base glitch inside a `>= k` run.
const MIN_HOMOPOLYMER_GLITCH_FLANK_BP: usize = 5;

/// Minimum forward reference bases skipped (`15 bp`) to classify a non-ref jump as an SV forward jump.
const MIN_FWD_JUMP_SV_DEL_BP: usize = 15;

/// Downstream reference collar (`32 bp`) after a `>= 15 bp` forward non-ref jump within which
/// branch/repeat exits require single-read co-threading with the jump unitig.
const FWD_JUMP_REPEAT_COLLAR_BP: usize = 32;

/// Default minimum distinct-read support required to retain a non-reference `k`-mer edge (`2`).
pub const DEFAULT_MIN_EDGE_SUPPORT: u32 = 2;

/// Default sibling-ratio threshold (`0.10` = `10%`) for pruning minor branches off non-ref nodes.
pub const DEFAULT_NONREF_BRANCH_PRUNE_RATIO: f64 = 0.10;

/// Maximum priority-queue pops per single-`k` best-first search (`32,768`).
const MAX_SEARCH_EXPANSIONS: usize = 32_768;

/// Maximum non-emitting heap pops after any `len_delta` bucket saturates at `sink_node` (`2,048`),
/// preventing `~32,768` clones on `100+` sequential SNP bubble chains while keeping SV subclones.
const MAX_STALE_EXPANSIONS_AFTER_SINK_SATURATION: usize = 2_048;

/// Maximum distinct candidate paths emitted per signed length delta (`len - ref_len`) at one `k`
/// for `len_delta == 0` SNP bubbles and `|len_delta| >= 30 bp` SVs, preventing minor SNP-error
/// perturbations of a dominant clone from crowding out low-AF subclones.
const MAX_PATHS_PER_LEN_DELTA: u32 = 8;

/// Minimum absolute length delta (`30 bp`) classifying a sink candidate as an SV (rather than a
/// `1..=29 bp` small indel) for saturation tracking and equal-length slot eviction.
const MIN_SV_SATURATION_DELTA: usize = 30;

/// Tighter per-delta cap (`4`) for small `1..30 bp` indel length deltas so homopolymer/stutter
/// indels cannot consume all `MAX_CANDIDATE_PATHS = 32` slots and crowd out `>= 30 bp` SVs.
const MAX_SMALL_INDEL_PATHS_PER_LEN_DELTA: u32 = 4;

/// Tightened per-`(node, seq_len)` expansion and push caps enforced on equal-length spine states
/// once `len_delta == 0` SNP bubbles have saturated their `MAX_PATHS_PER_LEN_DELTA` quota.
const SATURATED_SNP_EXPANSIONS_PER_NODE_LEN: u32 = 4;
const SATURATED_SNP_PUSHES_PER_NODE_LEN: u32 = 6;

#[inline]
const fn max_paths_for_len_delta(len_delta: isize) -> u32 {
    if len_delta == 0 || len_delta.unsigned_abs() >= MIN_SV_SATURATION_DELTA {
        MAX_PATHS_PER_LEN_DELTA
    } else {
        MAX_SMALL_INDEL_PATHS_PER_LEN_DELTA
    }
}

#[inline]
fn is_eq_len_spine_state(
    graph: &PrunedGraph<'_>,
    node: usize,
    seq_len: usize,
    node_k: usize,
    ref_span_len: usize,
) -> bool {
    if node == graph.sink_node {
        seq_len == ref_span_len
    } else {
        graph
            .node_ref_bounds
            .get(node)
            .copied()
            .flatten()
            .is_some_and(|(first, last)| {
                let ref_pos = seq_len.saturating_sub(node_k);
                first <= ref_pos && ref_pos <= last
            })
    }
}

/// Maximum heap expansions permitted per `(branch_node, prefix_len)` pair at one `k`.
const MAX_EXPANSIONS_PER_NODE_LEN: u32 = 8;

/// Maximum heap pushes permitted per `(branch_node, prefix_len)` pair at one `k` (`1.5x` expansion cap),
/// preventing `O(B^2)` doomed state clones on `100+` sequential `len_delta == 0` SNP bubble chains.
const MAX_PUSHES_PER_NODE_LEN: u32 = 12;

/// Maximum total heap expansions permitted per `branch_node` across all `prefix_len`s at one `k`
/// (`32 >= 4 * MAX_EXPANSIONS_PER_NODE_LEN`, leaving `24` slots for distinct SV length deltas
/// after `len_delta == 0` SNP bubbles saturate their `8` slots).
const MAX_EXPANSIONS_PER_NODE: u32 = 32;

/// Number of 2-bit saturating counters per Count-Min sketch row (`524,288` = `2^19`, `128 KiB`).
const SKETCH_COUNTERS_PER_ROW: usize = 1 << 19;
const SKETCH_BYTES_PER_ROW: usize = SKETCH_COUNTERS_PER_ROW / 4;
const SKETCH_INDEX_MASK: usize = SKETCH_COUNTERS_PER_ROW - 1;

/// Self-contained read slice passed into the local colored De Bruijn graph assembler.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct AsmRead<'a> {
    /// Uppercase or mixed-case ASCII read bases (`A/C/G/T/N`) in SAM `+` orientation
    /// (or raw sequencing orientation for unmapped placed OEA mates).
    pub seq: &'a [u8],
    /// Zero-allocation base-quality slice ([`QualSlice::Raw`] or [`QualSlice::Phred33`];
    /// empty `&[]` represents missing `QUAL = *` and is treated as unmasked).
    pub qual: QualSlice<'a>,
    /// `true` for primary/tumor sample reads (`BAM1`), `false` for matched normal reads (`BAM2`).
    pub is_tumor: bool,
    /// `true` when the read is an unmapped placed one-end-anchored (`FLAG & 0x4 != 0`) mate
    /// eligible for `-`-strand auto-orientation against the reference spine.
    pub is_placed_oea: bool,
}

impl<'a> AsmRead<'a> {
    /// Constructs an [`AsmRead`] with explicit sample color and placed-OEA flag.
    #[inline]
    #[must_use]
    pub const fn new(
        seq: &'a [u8],
        qual: QualSlice<'a>,
        is_tumor: bool,
        is_placed_oea: bool,
    ) -> Self {
        Self {
            seq,
            qual,
            is_tumor,
            is_placed_oea,
        }
    }

    /// Constructs a mapped tumor/primary-sample (`is_tumor = true, is_placed_oea = false`) read.
    #[inline]
    #[must_use]
    pub const fn tumor(seq: &'a [u8], qual: QualSlice<'a>) -> Self {
        Self::new(seq, qual, true, false)
    }

    /// Constructs a mapped matched-normal (`is_tumor = false, is_placed_oea = false`) read.
    #[inline]
    #[must_use]
    pub const fn normal(seq: &'a [u8], qual: QualSlice<'a>) -> Self {
        Self::new(seq, qual, false, false)
    }

    /// Constructs an unmapped placed-OEA tumor/primary-sample (`is_placed_oea = true`) read.
    #[inline]
    #[must_use]
    pub const fn tumor_oea(seq: &'a [u8], qual: QualSlice<'a>) -> Self {
        Self::new(seq, qual, true, true)
    }

    /// Constructs an unmapped placed-OEA matched-normal (`is_placed_oea = true`) read.
    #[inline]
    #[must_use]
    pub const fn normal_oea(seq: &'a [u8], qual: QualSlice<'a>) -> Self {
        Self::new(seq, qual, false, true)
    }
}

/// Alternative haplotype contig reconstructed across `[ref_anchor_left, ref_anchor_right]`.
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub struct AssembledContig {
    /// Reconstructed uppercase ASCII `ACGT` contig spanning `ref_anchor_left..=ref_anchor_right`.
    pub seq: Vec<u8>,
    /// `k`-mer order (`2 <= k <= 95`) from which this contig witness and support counts came.
    pub k_used: usize,
    /// Bottleneck total distinct-read support (`min(tumor + normal)`) across non-reference `k`-mers.
    pub min_edge_support: u32,
    /// Bottleneck distinct tumor-read support (`min(tumor)`) across non-reference `k`-mers.
    pub tumor_support: u32,
    /// Bottleneck distinct normal-read support (`min(normal)`) across non-reference `k`-mers.
    pub normal_support: u32,
    /// 1-based genomic start coordinate of the left reference `(k - 1)`-mer source anchor.
    pub ref_anchor_left: Pos1,
    /// 1-based inclusive genomic end coordinate of the right reference `(k - 1)`-mer sink anchor.
    pub ref_anchor_right: Pos1,
}

/// Resource-cap flags observed during a single window's local De Bruijn graph assembly.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
#[non_exhaustive]
pub struct AsmWindowCaps {
    /// `true` if any `k` order reached `config.max_graph_kmers` (`<= MAX_GRAPH_KMERS = 65,536`).
    pub graph_kmers_capped: bool,
    /// `true` if best-first search stopped early at `MAX_SEARCH_EXPANSIONS` (`32,768`),
    /// `MAX_STALE_EXPANSIONS_AFTER_SINK_SATURATION` (`2,048`), `MAX_CONTIG_LEN`,
    /// `MAX_HOMOPOLYMER_SELF_LOOP_RUN_BP`, `MAX_EDGE_VISITS` (non-ref), or non-zero `len_delta`
    /// node-expansion caps while unexpanded states remained.
    pub search_truncated: bool,
    /// `true` if single-`k` search or multi-`k` merge truncated candidate haplotypes at
    /// `config.max_candidate_paths` (`<= MAX_CANDIDATE_PATHS = 32`) or non-zero `len_delta`
    /// `MAX_PATHS_PER_LEN_DELTA`.
    pub candidate_paths_capped: bool,
    /// Informational-only: `true` if diploid `len_delta == 0` SNP-bubble dedup reached
    /// `MAX_PATHS_PER_LEN_DELTA`. Never sets [`Self::any`] or triggers `stderr` warnings.
    pub snp_bubble_dedup_capped: bool,
}

impl AsmWindowCaps {
    /// Combines cap flags from another assembly pass on the same window.
    #[inline]
    pub fn merge(&mut self, other: Self) {
        self.graph_kmers_capped |= other.graph_kmers_capped;
        self.search_truncated |= other.search_truncated;
        self.candidate_paths_capped |= other.candidate_paths_capped;
        self.snp_bubble_dedup_capped |= other.snp_bubble_dedup_capped;
    }

    /// Returns `true` if any of the three warning-tier assembly window caps triggered.
    #[inline]
    #[must_use]
    pub const fn any(self) -> bool {
        self.graph_kmers_capped || self.search_truncated || self.candidate_paths_capped
    }
}

/// Configuration parameters for reference-seeded multi-`k` local De Bruijn graph assembly.
///
/// Validated via [`SvAssemblerConfig::validate`] against [`HARD_MAX_GRAPH_KMERS`],
/// [`HARD_MAX_CANDIDATE_PATHS`], [`HARD_MAX_CONTIG_LEN`], and [`HARD_MAX_EDGE_VISITS`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SvAssemblerConfig {
    /// Minimum raw Phred base quality for `k`-mer extraction (defaults to [`DEFAULT_MIN_BASE_Q`] = `10`).
    pub min_base_q: u8,
    /// Minimum distinct-read support (`tumor + normal >= 1`) to retain a non-reference `k`-mer edge.
    pub min_edge_support: u32,
    /// Maximum visits per compacted unitig edge (`1..=HARD_MAX_EDGE_VISITS`; default [`MAX_EDGE_VISITS`] = `2`).
    pub max_edge_visits: usize,
    /// Outgoing sibling-weight ratio pruning threshold applied **only** at non-reference nodes
    /// (`[0.0, 1.0)`; defaults to [`DEFAULT_NONREF_BRANCH_PRUNE_RATIO`] = `0.10`).
    pub nonref_branch_prune_ratio: f64,
    /// Maximum distinct `k`-mer edges allowed per graph (`1..=HARD_MAX_GRAPH_KMERS`).
    pub max_graph_kmers: usize,
    /// Maximum assembled candidate contigs returned (`1..=HARD_MAX_CANDIDATE_PATHS`).
    pub max_candidate_paths: usize,
    /// Maximum assembled contig length in base pairs (`1..=HARD_MAX_CONTIG_LEN`).
    pub max_contig_len: usize,
}

/// Default `M0`-calibrated [`SvAssemblerConfig`] constant.
pub const DEFAULT_SV_ASSEMBLER_CONFIG: SvAssemblerConfig = SvAssemblerConfig {
    min_base_q: DEFAULT_MIN_BASE_Q,
    min_edge_support: DEFAULT_MIN_EDGE_SUPPORT,
    max_edge_visits: MAX_EDGE_VISITS,
    nonref_branch_prune_ratio: DEFAULT_NONREF_BRANCH_PRUNE_RATIO,
    max_graph_kmers: MAX_GRAPH_KMERS,
    max_candidate_paths: MAX_CANDIDATE_PATHS,
    max_contig_len: MAX_CONTIG_LEN,
};

impl Default for SvAssemblerConfig {
    #[inline]
    fn default() -> Self {
        DEFAULT_SV_ASSEMBLER_CONFIG
    }
}

impl SvAssemblerConfig {
    /// Validates all assembly thresholds and hard resource bounds on `self`.
    ///
    /// # Errors
    /// Returns [`VardictError::Parse`] if `min_edge_support == 0`, `max_edge_visits` is outside
    /// `1..=HARD_MAX_EDGE_VISITS` (`1..=4`), `nonref_branch_prune_ratio` is non-finite or outside
    /// `[0.0, 1.0)`, `max_graph_kmers` is outside `1..=HARD_MAX_GRAPH_KMERS`,
    /// `max_candidate_paths` is outside `1..=HARD_MAX_CANDIDATE_PATHS`, or `max_contig_len` is
    /// outside `1..=HARD_MAX_CONTIG_LEN`.
    pub fn validate(&self) -> Result<(), VardictError> {
        if self.min_edge_support == 0 {
            return Err(VardictError::Parse(
                "SvAssemblerConfig::min_edge_support must be >= 1 (got 0)".to_string(),
            ));
        }
        if !(1..=HARD_MAX_EDGE_VISITS).contains(&self.max_edge_visits) {
            return Err(VardictError::Parse(format!(
                "SvAssemblerConfig::max_edge_visits must be in 1..={HARD_MAX_EDGE_VISITS} (got {})",
                self.max_edge_visits
            )));
        }
        if !self.nonref_branch_prune_ratio.is_finite()
            || !(0.0..1.0).contains(&self.nonref_branch_prune_ratio)
        {
            return Err(VardictError::Parse(format!(
                "SvAssemblerConfig::nonref_branch_prune_ratio must be finite in [0.0, 1.0) (got {})",
                self.nonref_branch_prune_ratio
            )));
        }
        if self.max_graph_kmers == 0 || self.max_graph_kmers > HARD_MAX_GRAPH_KMERS {
            return Err(VardictError::Parse(format!(
                "SvAssemblerConfig::max_graph_kmers must be in 1..={HARD_MAX_GRAPH_KMERS} (got {})",
                self.max_graph_kmers
            )));
        }
        if self.max_candidate_paths == 0 || self.max_candidate_paths > HARD_MAX_CANDIDATE_PATHS {
            return Err(VardictError::Parse(format!(
                "SvAssemblerConfig::max_candidate_paths must be in 1..={HARD_MAX_CANDIDATE_PATHS} (got {})",
                self.max_candidate_paths
            )));
        }
        if self.max_contig_len == 0 || self.max_contig_len > HARD_MAX_CONTIG_LEN {
            return Err(VardictError::Parse(format!(
                "SvAssemblerConfig::max_contig_len must be in 1..={HARD_MAX_CONTIG_LEN} (got {})",
                self.max_contig_len
            )));
        }
        Ok(())
    }
}

#[inline]
fn validate_k_order(k: usize) -> Result<(), VardictError> {
    if !(2..=MAX_KMER_LEN).contains(&k) {
        return Err(VardictError::Parse(format!(
            "SV assembler k-mer order must be in 2..={MAX_KMER_LEN} (got {k})"
        )));
    }
    Ok(())
}

/// Computes the median non-empty read length in base pairs across `reads`.
///
/// Returns `0` when `reads` contains no non-empty sequences.
#[must_use]
pub fn median_read_length(reads: &[AsmRead<'_>]) -> usize {
    let mut lens: Vec<usize> = reads
        .iter()
        .map(|r| r.seq.len())
        .filter(|&len| len > 0)
        .collect();
    if lens.is_empty() {
        return 0;
    }
    lens.sort_unstable();
    let mid = lens.len() / 2;
    if lens.len() % 2 == 1 {
        lens.get(mid).copied().unwrap_or(0)
    } else {
        let lo = mid
            .checked_sub(1)
            .and_then(|i| lens.get(i).copied())
            .unwrap_or(0);
        let hi = lens.get(mid).copied().unwrap_or(lo);
        lo.saturating_add(hi) / 2
    }
}

#[derive(Clone, Debug)]
struct SingleKCandidate {
    contig: AssembledContig,
    n_nonref_unitigs: u32,
    ref_span_len: usize,
}

#[derive(Clone, Debug)]
struct MergedCandidate {
    best: SingleKCandidate,
    k_confirmations: u32,
}

impl MergedCandidate {
    #[inline]
    fn witness_key(c: &SingleKCandidate) -> (u32, u32, u32, usize) {
        (
            c.contig.tumor_support.max(c.contig.normal_support),
            c.contig.min_edge_support,
            c.contig.tumor_support,
            c.contig.k_used,
        )
    }
}

/// Assembles alternative haplotypes across a reference window using the adaptive multi-`k` ladder.
///
/// Pools candidate contigs across [`adaptive_k_ladder`] (`&[31, 45, 55]` for
/// `median_read_len <= 125`; `&[31, 55, 75, 95]` for `> 125`). Wildtype paths matching the
/// unaltered reference span are never emitted. Identical haplotypes reconstructed across
/// multiple `k` orders are deduplicated deterministically, retaining the highest-support
/// single-`k` witness and returning up to `config.max_candidate_paths` ranked contigs.
///
/// # Errors
/// Returns [`VardictError::Parse`] if [`SvAssemblerConfig::validate`] rejects `config`.
pub fn assemble_local_contigs(
    ref_seq: &[u8],
    ref_start: Pos1,
    reads: &[AsmRead<'_>],
    config: &SvAssemblerConfig,
) -> Result<Vec<AssembledContig>, VardictError> {
    assemble_local_contigs_with_caps(ref_seq, ref_start, reads, config).map(|(c, _)| c)
}

/// Assembles alternative haplotypes across a reference window using the adaptive multi-`k` ladder,
/// returning both the ranked [`AssembledContig`]s and per-window [`AsmWindowCaps`] telemetry.
///
/// # Errors
/// Returns [`VardictError::Parse`] if [`SvAssemblerConfig::validate`] rejects `config`.
pub fn assemble_local_contigs_with_caps(
    ref_seq: &[u8],
    ref_start: Pos1,
    reads: &[AsmRead<'_>],
    config: &SvAssemblerConfig,
) -> Result<(Vec<AssembledContig>, AsmWindowCaps), VardictError> {
    config.validate()?;
    let mut caps = AsmWindowCaps::default();
    if reads.is_empty() {
        return Ok((Vec::new(), caps));
    }
    let med_rl = median_read_length(reads);
    if med_rl == 0 {
        return Ok((Vec::new(), caps));
    }

    let ladder = adaptive_k_ladder(med_rl);
    let dedup_reads = deduplicate_asm_reads(reads, config.min_base_q);
    let mut merged: BTreeMap<(Pos1, Pos1, Vec<u8>), MergedCandidate> = BTreeMap::new();

    for &k in ladder {
        let (k_cands, _, k_caps) =
            assemble_single_k_dedup(ref_seq, ref_start, &dedup_reads, reads.len(), k, config);
        caps.merge(k_caps);
        for cand in k_cands {
            let key = (
                cand.contig.ref_anchor_left,
                cand.contig.ref_anchor_right,
                cand.contig.seq.clone(),
            );
            merged
                .entry(key)
                .and_modify(|entry| {
                    entry.k_confirmations = entry.k_confirmations.saturating_add(1);
                    if MergedCandidate::witness_key(&cand)
                        > MergedCandidate::witness_key(&entry.best)
                    {
                        entry.best = cand.clone();
                    }
                })
                .or_insert(MergedCandidate {
                    best: cand,
                    k_confirmations: 1,
                });
        }
    }

    let mut ranked: Vec<MergedCandidate> = merged.into_values().collect();
    if ranked.len() > config.max_candidate_paths {
        caps.candidate_paths_capped = true;
    }
    ranked.sort_by(compare_merged_candidates);
    let contigs = select_diversified_merged_candidates(ranked, config.max_candidate_paths);
    Ok((contigs, caps))
}

#[inline]
fn candidate_signed_len_delta(c: &SingleKCandidate) -> isize {
    let seq_i = isize::try_from(c.contig.seq.len()).unwrap_or(isize::MAX);
    let ref_i = isize::try_from(c.ref_span_len).unwrap_or(isize::MAX);
    seq_i.saturating_sub(ref_i)
}

/// Preserves distinct non-zero length-delta buckets across the pooled multi-`k` candidate list
/// before truncating to `max_paths`, preventing `len_delta == 0` SNP bubbles and SNP perturbations
/// of dominant clones from starving lower-AF SV subclones (`C08-D3 SRR15006376` `126 bp` ITD) or
/// `< 30 bp` small-indel VNTR competitors (`HG002 C01-D1` `chr21:45988023` `-14 bp` unit).
fn select_diversified_merged_candidates(
    ranked: Vec<MergedCandidate>,
    max_paths: usize,
) -> Vec<AssembledContig> {
    if ranked.len() <= max_paths {
        return ranked.into_iter().map(|m| m.best.contig).collect();
    }
    let mut selected = vec![false; ranked.len()];
    let mut total_selected = 0usize;
    let mut per_delta_counts: FxHashMap<isize, u32> = FxHashMap::default();

    for (idx, item) in ranked.iter().enumerate() {
        if total_selected >= max_paths {
            break;
        }
        let delta = candidate_signed_len_delta(&item.best);
        if delta != 0 && !per_delta_counts.contains_key(&delta) {
            if let Some(flag) = selected.get_mut(idx) {
                *flag = true;
                per_delta_counts.insert(delta, 1);
                total_selected = total_selected.saturating_add(1);
            }
        }
    }

    if total_selected < max_paths {
        for (idx, item) in ranked.iter().enumerate() {
            if total_selected >= max_paths {
                break;
            }
            if selected.get(idx).copied().unwrap_or(true) {
                continue;
            }
            let delta = candidate_signed_len_delta(&item.best);
            let cnt = per_delta_counts.get(&delta).copied().unwrap_or(0);
            if cnt < MAX_PATHS_PER_LEN_DELTA {
                if let Some(flag) = selected.get_mut(idx) {
                    *flag = true;
                    per_delta_counts.insert(delta, cnt.saturating_add(1));
                    total_selected = total_selected.saturating_add(1);
                }
            }
        }
    }

    if total_selected < max_paths {
        for flag in &mut selected {
            if total_selected >= max_paths {
                break;
            }
            if !*flag {
                *flag = true;
                total_selected = total_selected.saturating_add(1);
            }
        }
    }

    let mut out = Vec::with_capacity(max_paths);
    for (idx, item) in ranked.into_iter().enumerate() {
        if selected.get(idx).copied().unwrap_or(false) {
            out.push(item.best.contig);
        }
    }
    out
}

/// Assembles alternative haplotypes across a reference window at one explicit `k`-mer order.
///
/// Returns `Ok(Vec::new())` if `reads` is empty, `ref_start.0 == 0`, no contiguous `ACGT`
/// reference segment of length `>= k` with distinct outer `(k - 1)`-mer anchors exists, or
/// `config.max_graph_kmers` is exceeded.
///
/// # Errors
/// Returns [`VardictError::Parse`] if [`SvAssemblerConfig::validate`] rejects `config` or
/// `k` is outside `2..=MAX_KMER_LEN`.
pub fn assemble_local_contigs_at_k(
    ref_seq: &[u8],
    ref_start: Pos1,
    reads: &[AsmRead<'_>],
    k: usize,
    config: &SvAssemblerConfig,
) -> Result<Vec<AssembledContig>, VardictError> {
    assemble_local_contigs_at_k_with_caps(ref_seq, ref_start, reads, k, config).map(|(c, _)| c)
}

/// Assembles alternative haplotypes across a reference window at one explicit `k`-mer order,
/// returning both the ranked [`AssembledContig`]s and per-window [`AsmWindowCaps`] telemetry.
///
/// # Errors
/// Returns [`VardictError::Parse`] if [`SvAssemblerConfig::validate`] rejects `config` or
/// `k` is outside `2..=MAX_KMER_LEN`.
pub fn assemble_local_contigs_at_k_with_caps(
    ref_seq: &[u8],
    ref_start: Pos1,
    reads: &[AsmRead<'_>],
    k: usize,
    config: &SvAssemblerConfig,
) -> Result<(Vec<AssembledContig>, AsmWindowCaps), VardictError> {
    config.validate()?;
    validate_k_order(k)?;
    if reads.is_empty() {
        return Ok((Vec::new(), AsmWindowCaps::default()));
    }
    let (mut cands, _, mut caps) =
        assemble_single_k_with_meta(ref_seq, ref_start, reads, k, config);
    if cands.len() > config.max_candidate_paths {
        caps.candidate_paths_capped = true;
    }
    cands.truncate(config.max_candidate_paths);
    Ok((cands.into_iter().map(|c| c.contig).collect(), caps))
}

fn compare_merged_candidates(a: &MergedCandidate, b: &MergedCandidate) -> Ordering {
    let a_primary = a
        .best
        .contig
        .tumor_support
        .max(a.best.contig.normal_support);
    let b_primary = b
        .best
        .contig
        .tumor_support
        .max(b.best.contig.normal_support);
    let a_len_delta = a.best.contig.seq.len().abs_diff(a.best.ref_span_len);
    let b_len_delta = b.best.contig.seq.len().abs_diff(b.best.ref_span_len);

    b_primary
        .cmp(&a_primary)
        .then_with(|| {
            b.best
                .contig
                .min_edge_support
                .cmp(&a.best.contig.min_edge_support)
        })
        .then_with(|| {
            b.best
                .contig
                .tumor_support
                .cmp(&a.best.contig.tumor_support)
        })
        .then_with(|| b.k_confirmations.cmp(&a.k_confirmations))
        .then_with(|| b.best.contig.k_used.cmp(&a.best.contig.k_used))
        .then_with(|| a.best.n_nonref_unitigs.cmp(&b.best.n_nonref_unitigs))
        .then_with(|| a_len_delta.cmp(&b_len_delta))
        .then_with(|| {
            a.best
                .contig
                .ref_anchor_left
                .cmp(&b.best.contig.ref_anchor_left)
        })
        .then_with(|| {
            a.best
                .contig
                .ref_anchor_right
                .cmp(&b.best.contig.ref_anchor_right)
        })
        .then_with(|| a.best.contig.seq.cmp(&b.best.contig.seq))
}

#[derive(Clone, Copy, Debug)]
struct EdgeTally {
    u: Kmer192,
    v: Kmer192,
    tumor_count: u32,
    normal_count: u32,
    is_ref: bool,
}

impl EdgeTally {
    #[inline]
    const fn total_count(self) -> u32 {
        self.tumor_count.saturating_add(self.normal_count)
    }
}

#[derive(Clone, Copy, Debug)]
struct ReadEdgeStep {
    u: Kmer192,
    v: Kmer192,
    edge: Kmer192,
}

#[derive(Clone, Copy, Debug)]
struct NodeEdge {
    target: usize,
    edge_kmer: Kmer192,
    base: u8,
    tumor_count: u32,
    normal_count: u32,
    is_ref: bool,
}

impl NodeEdge {
    #[inline]
    const fn total_count(self) -> u32 {
        self.tumor_count.saturating_add(self.normal_count)
    }
}

#[derive(Clone, Debug)]
struct Unitig {
    id: u32,
    target: usize,
    suffix: Vec<u8>,
    has_nonref: bool,
    min_total_nonref: u32,
    min_tumor_nonref: u32,
    min_normal_nonref: u32,
    ref_start_offsets: Vec<usize>,
    homopolymer_self_loop_base: Option<u8>,
}

#[derive(Clone, Copy, Debug)]
struct PathStep {
    parent: Option<usize>,
    unitig_id: usize,
    repeat_count: usize,
}

type VisitedStateKey = (
    usize,
    Option<usize>,
    Option<u32>,
    Option<u32>,
    Option<u32>,
    Option<u32>,
    Vec<(u32, u8)>,
);

#[derive(Clone, Debug)]
struct SearchState {
    push_seq: u64,
    node: usize,
    seq_len: usize,
    path_tail: Option<usize>,
    min_total_nonref: u32,
    min_tumor_nonref: u32,
    min_normal_nonref: u32,
    n_nonref_unitigs: u32,
    unthreaded_turns: u32,
    unitig_visits: Vec<(u32, u8)>,
    visited_nonref_nodes: Vec<usize>,
    ref_departure_first_pos: Option<usize>,
    nonref_since_ref_dep: bool,
    exact_ref_pos: Option<usize>,
    ambig_span_since_nr: usize,
    ambig_entry: Option<(u32, usize)>,
    nonref_entry_ref_seq: Option<(usize, usize)>,
    fwdjump_driver: Option<u32>,
    fwdjump_count: u8,
    recent_fwdjump_collar: Option<(u32, usize)>,
    last_unitig: Option<u32>,
    active_nonref_unitig: Option<u32>,
    backjump_driver: Option<u32>,
    backjump_count: u8,
    unspanned_hp_mask: u8,
}

impl SearchState {
    #[inline]
    const fn initial(
        source_node: usize,
        source_len: usize,
        source_first_ref_pos: Option<usize>,
    ) -> Self {
        Self {
            push_seq: 0,
            node: source_node,
            seq_len: source_len,
            path_tail: None,
            min_total_nonref: u32::MAX,
            min_tumor_nonref: u32::MAX,
            min_normal_nonref: u32::MAX,
            n_nonref_unitigs: 0,
            unthreaded_turns: 0,
            unitig_visits: Vec::new(),
            visited_nonref_nodes: Vec::new(),
            ref_departure_first_pos: source_first_ref_pos,
            nonref_since_ref_dep: false,
            exact_ref_pos: source_first_ref_pos,
            ambig_span_since_nr: 0,
            ambig_entry: None,
            nonref_entry_ref_seq: None,
            fwdjump_driver: None,
            fwdjump_count: 0,
            recent_fwdjump_collar: None,
            last_unitig: None,
            active_nonref_unitig: None,
            backjump_driver: None,
            backjump_count: 0,
            unspanned_hp_mask: 0,
        }
    }

    #[inline]
    fn primary_color_priority(&self) -> u32 {
        if self.n_nonref_unitigs == 0 {
            u32::MAX
        } else {
            self.min_tumor_nonref.max(self.min_normal_nonref)
        }
    }

    #[inline]
    const fn total_priority(&self) -> u32 {
        if self.n_nonref_unitigs == 0 {
            u32::MAX
        } else {
            self.min_total_nonref
        }
    }

    #[inline]
    const fn tumor_priority(&self) -> u32 {
        if self.n_nonref_unitigs == 0 {
            u32::MAX
        } else {
            self.min_tumor_nonref
        }
    }
}

impl PartialEq for SearchState {
    #[inline]
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other) == Ordering::Equal
    }
}

impl Eq for SearchState {}

impl PartialOrd for SearchState {
    #[inline]
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for SearchState {
    #[inline]
    fn cmp(&self, other: &Self) -> Ordering {
        self.primary_color_priority()
            .cmp(&other.primary_color_priority())
            .then_with(|| self.total_priority().cmp(&other.total_priority()))
            .then_with(|| self.tumor_priority().cmp(&other.tumor_priority()))
            .then_with(|| other.n_nonref_unitigs.cmp(&self.n_nonref_unitigs))
            .then_with(|| other.unthreaded_turns.cmp(&self.unthreaded_turns))
            .then_with(|| other.seq_len.cmp(&self.seq_len))
            .then_with(|| other.push_seq.cmp(&self.push_seq))
    }
}

/// Deterministic 2-row 2-bit saturating (`0, 1, 2`) Count-Min sketch used when
/// `min_edge_support >= 2` on deep windows so `1x` sequencing-error `k`-mers cannot
/// overflow `max_graph_kmers` (`65,536`).
struct TwoBitSketch {
    row0: Vec<u8>,
    row1: Vec<u8>,
}

impl TwoBitSketch {
    fn new() -> Self {
        Self {
            row0: vec![0u8; SKETCH_BYTES_PER_ROW],
            row1: vec![0u8; SKETCH_BYTES_PER_ROW],
        }
    }

    #[inline]
    const fn mix_u64(mut z: u64) -> u64 {
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    #[inline]
    fn hashes(kmer: Kmer192) -> (usize, usize) {
        let [w0, w1, w2] = kmer.words();
        let h0 = Self::mix_u64(
            w2.wrapping_add(0x9E37_79B9_7F4A_7C15)
                ^ Self::mix_u64(w1.wrapping_add(0xD1B5_4A32_D192_ED03))
                ^ Self::mix_u64(w0),
        );
        let h1 = Self::mix_u64(
            w2.wrapping_mul(0x9E37_79B9_7F4A_7C15)
                ^ Self::mix_u64(w1 ^ 0x517C_C1B7_2722_0A95)
                ^ Self::mix_u64(w0.wrapping_add(0x94D0_49BB_1331_11EB)),
        );
        (
            (h0 as usize) & SKETCH_INDEX_MASK,
            (h1 as usize) & SKETCH_INDEX_MASK,
        )
    }

    #[inline]
    fn bump_row(row: &mut [u8], idx: usize) {
        let byte_idx = idx >> 2;
        let shift = (idx & 3) << 1;
        if let Some(slot) = row.get_mut(byte_idx) {
            let cur = (*slot >> shift) & 0b11;
            if cur < 2 {
                *slot = (*slot & !(0b11 << shift)) | ((cur + 1) << shift);
            }
        }
    }

    #[inline]
    fn read_row(row: &[u8], idx: usize) -> u8 {
        let byte_idx = idx >> 2;
        let shift = (idx & 3) << 1;
        row.get(byte_idx).map_or(0, |&b| (b >> shift) & 0b11)
    }

    #[inline]
    fn increment(&mut self, kmer: Kmer192) {
        let (i0, i1) = Self::hashes(kmer);
        Self::bump_row(&mut self.row0, i0);
        Self::bump_row(&mut self.row1, i1);
    }

    #[inline]
    fn may_have_at_least_two(&self, kmer: Kmer192) -> bool {
        let (i0, i1) = Self::hashes(kmer);
        Self::read_row(&self.row0, i0) >= 2 && Self::read_row(&self.row1, i1) >= 2
    }
}

/// Finds the longest contiguous `ACGT` slice `[start, end)` of length `>= min_len` in `ref_seq`
/// (ties keep the earliest segment).
fn find_longest_acgt_segment(ref_seq: &[u8], min_len: usize) -> Option<(usize, usize)> {
    if min_len == 0 || ref_seq.len() < min_len {
        return None;
    }
    let mut best: Option<(usize, usize)> = None;
    let mut run_start: Option<usize> = None;

    for (idx, &b) in ref_seq.iter().enumerate() {
        let is_acgt = base_2bit(b.to_ascii_uppercase()) < 4;
        if is_acgt {
            if run_start.is_none() {
                run_start = Some(idx);
            }
        } else if let Some(s) = run_start.take() {
            let len = idx.saturating_sub(s);
            if len >= min_len && best.is_none_or(|(bs, be)| len > be.saturating_sub(bs)) {
                best = Some((s, idx));
            }
        }
    }
    if let Some(s) = run_start {
        let end = ref_seq.len();
        let len = end.saturating_sub(s);
        if len >= min_len && best.is_none_or(|(bs, be)| len > be.saturating_sub(bs)) {
            best = Some((s, end));
        }
    }
    best
}

type DedupReadKey = (bool, bool, Vec<u8>);

#[derive(Clone, Debug)]
struct DedupAsmRead {
    q_masked_seq: Vec<u8>,
    is_tumor: bool,
    is_placed_oea: bool,
    weight: u32,
}

/// Collapses reads sharing identical `(is_tumor, is_placed_oea, q_masked_seq)` tuples into a
/// deterministic `Vec<DedupAsmRead>` with `weight: u32` using a lookup-only [`FxHashMap`].
fn deduplicate_asm_reads(reads: &[AsmRead<'_>], min_base_q: u8) -> Vec<DedupAsmRead> {
    let mut unique: Vec<DedupAsmRead> = Vec::with_capacity(reads.len());
    let mut lookup: FxHashMap<DedupReadKey, usize> = FxHashMap::default();
    for read in reads {
        let has_qual = !read.qual.is_empty();
        let mut q_masked_seq = Vec::with_capacity(read.seq.len());
        for (idx, &base) in read.seq.iter().enumerate() {
            let qual_ok = !has_qual
                || read
                    .qual
                    .phred_at(idx)
                    .is_some_and(|score| score >= min_base_q);
            let up = base.to_ascii_uppercase();
            if qual_ok && matches!(up, b'A' | b'C' | b'G' | b'T') {
                q_masked_seq.push(up);
            } else {
                q_masked_seq.push(b'N');
            }
        }
        match lookup.entry((read.is_tumor, read.is_placed_oea, q_masked_seq)) {
            std::collections::hash_map::Entry::Occupied(occ) => {
                if let Some(slot) = unique.get_mut(*occ.get()) {
                    slot.weight = slot.weight.saturating_add(1);
                }
            }
            std::collections::hash_map::Entry::Vacant(vac) => {
                let idx = unique.len();
                let seq_copy = vac.key().2.clone();
                vac.insert(idx);
                unique.push(DedupAsmRead {
                    q_masked_seq: seq_copy,
                    is_tumor: read.is_tumor,
                    is_placed_oea: read.is_placed_oea,
                    weight: 1,
                });
            }
        }
    }
    unique
}

/// Extracts contiguous `Q >= min_base_q` `ACGT` `k`-mer edge runs from pre-masked `read`.
///
/// Only unmapped placed OEA mates (`read.is_placed_oea == true`) are eligible for `-`-strand
/// auto-orientation, comparing strand-unique hits (`in_fwd && !in_rev` vs `in_rev && !in_fwd`)
/// so mapped `+`-strand local-inversion junction reads are never flipped back to wildtype and
/// shared inverted-repeat `k`-mers cannot block orienting a `-`-strand OEA read.
fn extract_oriented_read_runs_dedup(
    read: &DedupAsmRead,
    k: usize,
    ref_fwd_edges: &FxHashSet<Kmer192>,
    ref_rev_edges: &FxHashSet<Kmer192>,
    steps_buf: &mut Vec<ReadEdgeStep>,
    run_bounds_buf: &mut Vec<(usize, usize)>,
) -> bool {
    steps_buf.clear();
    run_bounds_buf.clear();
    let Some(node_k) = k
        .checked_sub(1)
        .filter(|&nk| nk >= 1 && read.q_masked_seq.len() >= k)
    else {
        return false;
    };

    let mut prev: Option<(usize, Kmer192)> = None;
    let mut cur_run_start: usize = 0;

    for (pos, node_kmer) in KmerIter::without_qual(&read.q_masked_seq, node_k) {
        if let Some((prev_pos, prev_node)) = prev {
            if pos == prev_pos.saturating_add(1) {
                if let Some(edge) = prev_node.push_base(node_kmer.last_base(), k) {
                    steps_buf.push(ReadEdgeStep {
                        u: prev_node,
                        v: node_kmer,
                        edge,
                    });
                }
            } else {
                if steps_buf.len() > cur_run_start {
                    run_bounds_buf.push((cur_run_start, steps_buf.len()));
                }
                cur_run_start = steps_buf.len();
            }
        }
        prev = Some((pos, node_kmer));
    }
    if steps_buf.len() > cur_run_start {
        run_bounds_buf.push((cur_run_start, steps_buf.len()));
    }
    if steps_buf.is_empty() || !read.is_placed_oea {
        return false;
    }

    let mut fwd_only = 0usize;
    let mut rev_only = 0usize;
    for step in steps_buf.iter() {
        let in_fwd = ref_fwd_edges.contains(&step.edge);
        let in_rev = ref_rev_edges.contains(&step.edge);
        if in_fwd && !in_rev {
            fwd_only = fwd_only.saturating_add(1);
        } else if in_rev && !in_fwd {
            rev_only = rev_only.saturating_add(1);
        }
    }

    if rev_only > fwd_only {
        let total = steps_buf.len();
        steps_buf.reverse();
        for step in steps_buf.iter_mut() {
            if let (Some(rc_u), Some(rc_v), Some(rc_e)) = (
                step.v.revcomp(node_k),
                step.u.revcomp(node_k),
                step.edge.revcomp(k),
            ) {
                step.u = rc_u;
                step.v = rc_v;
                step.edge = rc_e;
            } else {
                steps_buf.clear();
                run_bounds_buf.clear();
                return false;
            }
        }
        for (start, end) in run_bounds_buf.iter_mut() {
            let new_start = total.saturating_sub(*end);
            let new_end = total.saturating_sub(*start);
            *start = new_start;
            *end = new_end;
        }
        run_bounds_buf.reverse();
        return true;
    }
    false
}

#[inline]
fn lookup_unitig_visit(visits: &[(u32, u8)], uid: u32) -> u8 {
    match visits.binary_search_by_key(&uid, |&(id, _)| id) {
        Ok(idx) => visits.get(idx).map_or(0, |&(_, c)| c),
        Err(_) => 0,
    }
}

#[inline]
fn increment_unitig_visit(visits: &[(u32, u8)], uid: u32) -> Vec<(u32, u8)> {
    let mut next = visits.to_vec();
    match visits.binary_search_by_key(&uid, |&(id, _)| id) {
        Ok(idx) => {
            if let Some(slot) = next.get_mut(idx) {
                slot.1 = slot.1.saturating_add(1);
            }
        }
        Err(insert_at) => {
            if insert_at <= next.len() {
                next.insert(insert_at, (uid, 1));
            }
        }
    }
    next
}

#[inline]
fn sorted_vec_contains(sorted: &[usize], target: usize) -> bool {
    sorted.binary_search(&target).is_ok()
}

#[inline]
fn sorted_vec_insert(sorted: &[usize], target: usize) -> Vec<usize> {
    match sorted.binary_search(&target) {
        Ok(_) => sorted.to_vec(),
        Err(insert_at) => {
            let mut next = Vec::with_capacity(sorted.len().saturating_add(1));
            next.extend_from_slice(sorted);
            if insert_at <= next.len() {
                next.insert(insert_at, target);
            }
            next
        }
    }
}

fn reconstruct_contig_bytes(
    source_bytes: &[u8],
    path_arena: &[PathStep],
    unitigs: &[Unitig],
    tail_idx: Option<usize>,
    expected_len: usize,
) -> Option<Vec<u8>> {
    let mut unitig_chain: Vec<(usize, usize)> = Vec::new();
    let mut cur = tail_idx;
    while let Some(step_idx) = cur {
        let step = path_arena.get(step_idx)?;
        unitig_chain.push((step.unitig_id, step.repeat_count));
        cur = step.parent;
    }
    unitig_chain.reverse();

    let mut out = Vec::with_capacity(expected_len);
    out.extend_from_slice(source_bytes);
    for (uid, rep) in unitig_chain {
        let u = unitigs.get(uid)?;
        for _ in 0..rep {
            out.extend_from_slice(&u.suffix);
        }
    }
    Some(out)
}

#[derive(Clone, Debug)]
enum RefOffsets {
    One(usize),
    Many(Vec<usize>),
}

impl RefOffsets {
    #[inline]
    fn push(&mut self, off: usize) {
        match self {
            Self::One(first) => *self = Self::Many(vec![*first, off]),
            Self::Many(vec) => vec.push(off),
        }
    }

    #[inline]
    fn as_slice(&self) -> &[usize] {
        match self {
            Self::One(off) => std::slice::from_ref(off),
            Self::Many(vec) => vec.as_slice(),
        }
    }
}

struct ReferenceSpine {
    active_ref_upper: Vec<u8>,
    ref_anchor_left: Pos1,
    ref_anchor_right: Pos1,
    source_kmer: Kmer192,
    sink_kmer: Kmer192,
    source_bytes: Vec<u8>,
    ref_node_bounds: FxHashMap<Kmer192, (usize, usize)>,
    ref_edge_offsets: FxHashMap<Kmer192, RefOffsets>,
    ref_fwd_edges: FxHashSet<Kmer192>,
    ref_rev_edges: FxHashSet<Kmer192>,
    outer_trimmed_ref_edges: FxHashSet<Kmer192>,
    edge_tallies: FxHashMap<Kmer192, EdgeTally>,
    edge_keys: Vec<Kmer192>,
}

/// Trims `ref_seq` to its longest contiguous `ACGT` run and outermost unique `(k - 1)`-mer
/// anchors so `ref_anchor_left` and `ref_anchor_right` never collapse periodic repeats, while
/// returning the full `ACGT` segment so outer trimmed wildtype `k`-mers are never miscounted
/// as non-reference variant edges wrapping around `source_node` or `sink_node`.
fn trim_unique_ref_anchors(
    ref_seq: &[u8],
    ref_start: Pos1,
    k: usize,
    node_k: usize,
) -> Option<(Vec<u8>, Vec<u8>, Pos1, Pos1)> {
    let (seg_start, seg_end) = find_longest_acgt_segment(ref_seq, k)?;
    let raw_active_ref = ref_seq.get(seg_start..seg_end)?;
    let full_active_upper: Vec<u8> = raw_active_ref
        .iter()
        .map(|b| b.to_ascii_uppercase())
        .collect();

    let mut pre_bounds: FxHashMap<Kmer192, (usize, usize)> =
        FxHashMap::with_capacity_and_hasher(full_active_upper.len(), Default::default());
    for (off, node_kmer) in KmerIter::without_qual(&full_active_upper, node_k) {
        pre_bounds
            .entry(node_kmer)
            .and_modify(|(_, last)| *last = off)
            .or_insert((off, off));
    }
    let mut first_unique_off: Option<usize> = None;
    let mut last_unique_off: Option<usize> = None;
    for (off, node_kmer) in KmerIter::without_qual(&full_active_upper, node_k) {
        if pre_bounds.get(&node_kmer).copied() == Some((off, off)) {
            if first_unique_off.is_none() {
                first_unique_off = Some(off);
            }
            last_unique_off = Some(off);
        }
    }
    let (u_first, u_last) = (first_unique_off?, last_unique_off?);
    if u_last <= u_first {
        return None;
    }
    let trim_end = u_last.saturating_add(node_k);
    let active_ref_upper = full_active_upper.get(u_first..trim_end)?.to_vec();
    let eff_seg_start = seg_start.saturating_add(u_first);
    let eff_seg_end = seg_start.saturating_add(trim_end);

    let seg_start_u32 = u32::try_from(eff_seg_start).ok()?;
    let seg_last_u32 = eff_seg_end
        .checked_sub(1)
        .and_then(|last| u32::try_from(last).ok())?;
    let ref_anchor_left = Pos1(ref_start.0.checked_add(seg_start_u32)?);
    let ref_anchor_right = Pos1(ref_start.0.checked_add(seg_last_u32)?);
    Some((
        active_ref_upper,
        full_active_upper,
        ref_anchor_left,
        ref_anchor_right,
    ))
}

/// Step 1: Seed the reference `(k - 1)`-mer nodes and `k`-mer spine edges.
fn seed_reference_spine(
    ref_seq: &[u8],
    ref_start: Pos1,
    k: usize,
    need_rev_edges: bool,
    config: &SvAssemblerConfig,
    graph_kmers_capped: &mut bool,
) -> Option<ReferenceSpine> {
    if !(2..=MAX_KMER_LEN).contains(&k)
        || ref_start.0 == 0
        || ref_seq.len() < k
        || ref_seq.len() > MAX_REF_KMER_WINDOW_BP
    {
        return None;
    }
    let node_k = k.checked_sub(1)?;
    let (active_ref_upper, full_active_upper, ref_anchor_left, ref_anchor_right) =
        trim_unique_ref_anchors(ref_seq, ref_start, k, node_k)?;

    let cap = active_ref_upper.len();
    let mut ref_node_bounds: FxHashMap<Kmer192, (usize, usize)> =
        FxHashMap::with_capacity_and_hasher(cap, Default::default());
    let mut ref_edge_offsets: FxHashMap<Kmer192, RefOffsets> =
        FxHashMap::with_capacity_and_hasher(cap, Default::default());
    let mut ref_fwd_edges: FxHashSet<Kmer192> =
        FxHashSet::with_capacity_and_hasher(cap, Default::default());
    let mut ref_rev_edges: FxHashSet<Kmer192> = FxHashSet::default();
    let mut edge_tallies: FxHashMap<Kmer192, EdgeTally> =
        FxHashMap::with_capacity_and_hasher(cap, Default::default());
    let mut edge_keys: Vec<Kmer192> = Vec::with_capacity(cap);

    let mut source_kmer_opt: Option<Kmer192> = None;
    let mut sink_kmer_opt: Option<Kmer192> = None;
    let mut prev_ref_node: Option<(usize, Kmer192)> = None;

    for (off, node_kmer) in KmerIter::without_qual(&active_ref_upper, node_k) {
        if source_kmer_opt.is_none() {
            source_kmer_opt = Some(node_kmer);
        }
        sink_kmer_opt = Some(node_kmer);
        ref_node_bounds
            .entry(node_kmer)
            .and_modify(|(_, last)| *last = off)
            .or_insert((off, off));

        if let Some((prev_off, u)) = prev_ref_node {
            let edge_kmer = u.push_base(node_kmer.last_base(), k)?;
            ref_edge_offsets
                .entry(edge_kmer)
                .and_modify(|offs| offs.push(prev_off))
                .or_insert(RefOffsets::One(prev_off));
            if !edge_tallies.contains_key(&edge_kmer) {
                if edge_tallies.len() >= config.max_graph_kmers {
                    *graph_kmers_capped = true;
                    return None;
                }
                edge_keys.push(edge_kmer);
                edge_tallies.insert(
                    edge_kmer,
                    EdgeTally {
                        u,
                        v: node_kmer,
                        tumor_count: 0,
                        normal_count: 0,
                        is_ref: true,
                    },
                );
            }
            ref_fwd_edges.insert(edge_kmer);
            if need_rev_edges {
                if let Some(rc) = edge_kmer.revcomp(k) {
                    ref_rev_edges.insert(rc);
                }
            }
        }
        prev_ref_node = Some((off, node_kmer));
    }

    let (source_kmer, sink_kmer) = (source_kmer_opt?, sink_kmer_opt?);
    let source_bytes = source_kmer.to_bytes(node_k)?;
    if source_bytes.len() > config.max_contig_len {
        return None;
    }

    let mut outer_trimmed_ref_edges: FxHashSet<Kmer192> = FxHashSet::default();
    if full_active_upper.len() > active_ref_upper.len() {
        for (_, full_edge) in KmerIter::without_qual(&full_active_upper, k) {
            if !ref_fwd_edges.contains(&full_edge) {
                outer_trimmed_ref_edges.insert(full_edge);
            }
        }
    }

    Some(ReferenceSpine {
        active_ref_upper,
        ref_anchor_left,
        ref_anchor_right,
        source_kmer,
        sink_kmer,
        source_bytes,
        ref_node_bounds,
        ref_edge_offsets,
        ref_fwd_edges,
        ref_rev_edges,
        outer_trimmed_ref_edges,
        edge_tallies,
        edge_keys,
    })
}

fn collect_per_read_nonref_edges_dedup(
    read: &DedupAsmRead,
    k: usize,
    spine: &ReferenceSpine,
    steps_buf: &mut Vec<ReadEdgeStep>,
    run_bounds_buf: &mut Vec<(usize, usize)>,
    per_read_nonref: &mut Vec<(Kmer192, Kmer192, Kmer192)>,
) {
    per_read_nonref.clear();
    let _ = extract_oriented_read_runs_dedup(
        read,
        k,
        &spine.ref_fwd_edges,
        &spine.ref_rev_edges,
        steps_buf,
        run_bounds_buf,
    );
    for step in steps_buf.iter() {
        if !spine.ref_fwd_edges.contains(&step.edge)
            && !spine.outer_trimmed_ref_edges.contains(&step.edge)
        {
            per_read_nonref.push((step.edge, step.u, step.v));
        }
    }
    if per_read_nonref.len() > 1 {
        per_read_nonref.sort_unstable_by_key(|&(e, _, _)| e);
        per_read_nonref.dedup_by_key(|&mut (e, _, _)| e);
    }
}

/// Step 2: Tally distinct per-read tumor/normal non-reference `k`-mer edges across deduplicated
/// weighted reads (reference spine `k`-mers never depend on read counts) with exact single-pass
/// arena buffering when total non-ref occurrences fit inside `max_graph_kmers` and 2-bit Count-Min
/// singleton pre-filtering (`min_edge_support >= 2`) when noisy windows exceed `max_graph_kmers`.
fn tally_read_edges_dedup(
    spine: &mut ReferenceSpine,
    dedup_reads: &[DedupAsmRead],
    raw_reads_len: usize,
    k: usize,
    config: &SvAssemblerConfig,
    graph_kmers_capped: &mut bool,
) -> bool {
    let min_sup_usize = usize::try_from(config.min_edge_support).unwrap_or(usize::MAX);
    if raw_reads_len < min_sup_usize {
        return false;
    }

    let rem_cap = config
        .max_graph_kmers
        .saturating_sub(spine.edge_tallies.len());
    let mut steps_buf: Vec<ReadEdgeStep> = Vec::new();
    let mut run_bounds_buf: Vec<(usize, usize)> = Vec::new();
    let mut per_read_nonref: Vec<(Kmer192, Kmer192, Kmer192)> = Vec::new();

    let mut nonref_arena: Vec<(Kmer192, Kmer192, Kmer192)> = Vec::new();
    let mut read_slices: Vec<(usize, usize, bool, u32)> = Vec::with_capacity(dedup_reads.len());
    let mut all_fit = true;

    for read in dedup_reads {
        collect_per_read_nonref_edges_dedup(
            read,
            k,
            spine,
            &mut steps_buf,
            &mut run_bounds_buf,
            &mut per_read_nonref,
        );
        if per_read_nonref.is_empty() {
            continue;
        }
        if nonref_arena.len().saturating_add(per_read_nonref.len()) > rem_cap {
            all_fit = false;
            break;
        }
        let start = nonref_arena.len();
        nonref_arena.extend_from_slice(&per_read_nonref);
        read_slices.push((start, nonref_arena.len(), read.is_tumor, read.weight));
    }

    if all_fit {
        for (start, end, is_tumor, w) in read_slices {
            let Some(slice) = nonref_arena.get(start..end) else {
                continue;
            };
            for &(edge_kmer, u, v) in slice {
                if let Some(tally) = spine.edge_tallies.get_mut(&edge_kmer) {
                    if is_tumor {
                        tally.tumor_count = tally.tumor_count.saturating_add(w);
                    } else {
                        tally.normal_count = tally.normal_count.saturating_add(w);
                    }
                } else {
                    if spine.edge_tallies.len() >= config.max_graph_kmers {
                        *graph_kmers_capped = true;
                        return false;
                    }
                    spine.edge_keys.push(edge_kmer);
                    spine.edge_tallies.insert(
                        edge_kmer,
                        EdgeTally {
                            u,
                            v,
                            tumor_count: if is_tumor { w } else { 0 },
                            normal_count: if is_tumor { 0 } else { w },
                            is_ref: false,
                        },
                    );
                }
            }
        }
    } else {
        nonref_arena.clear();
        read_slices.clear();
        let sketch = if config.min_edge_support >= 2 {
            let mut sk = TwoBitSketch::new();
            for read in dedup_reads {
                collect_per_read_nonref_edges_dedup(
                    read,
                    k,
                    spine,
                    &mut steps_buf,
                    &mut run_bounds_buf,
                    &mut per_read_nonref,
                );
                for &(edge_kmer, _, _) in &per_read_nonref {
                    sk.increment(edge_kmer);
                    if read.weight >= 2 {
                        sk.increment(edge_kmer);
                    }
                }
            }
            Some(sk)
        } else {
            None
        };

        for read in dedup_reads {
            collect_per_read_nonref_edges_dedup(
                read,
                k,
                spine,
                &mut steps_buf,
                &mut run_bounds_buf,
                &mut per_read_nonref,
            );
            let w = read.weight;
            for &(edge_kmer, u, v) in &per_read_nonref {
                if let Some(tally) = spine.edge_tallies.get_mut(&edge_kmer) {
                    if read.is_tumor {
                        tally.tumor_count = tally.tumor_count.saturating_add(w);
                    } else {
                        tally.normal_count = tally.normal_count.saturating_add(w);
                    }
                } else {
                    if let Some(ref sk) = sketch {
                        if !sk.may_have_at_least_two(edge_kmer) {
                            continue;
                        }
                    }
                    if spine.edge_tallies.len() >= config.max_graph_kmers {
                        *graph_kmers_capped = true;
                        return false;
                    }
                    spine.edge_keys.push(edge_kmer);
                    spine.edge_tallies.insert(
                        edge_kmer,
                        EdgeTally {
                            u,
                            v,
                            tumor_count: if read.is_tumor { w } else { 0 },
                            normal_count: if read.is_tumor { 0 } else { w },
                            is_ref: false,
                        },
                    );
                }
            }
        }
    }

    spine.edge_keys.iter().any(|ek| {
        spine
            .edge_tallies
            .get(ek)
            .is_some_and(|t| !t.is_ref && t.total_count() >= config.min_edge_support)
    })
}

#[cfg(test)]
fn tally_read_edges(
    spine: &mut ReferenceSpine,
    reads: &[AsmRead<'_>],
    k: usize,
    config: &SvAssemblerConfig,
) -> bool {
    let dedup = deduplicate_asm_reads(reads, config.min_base_q);
    let mut ignored_capped = false;
    tally_read_edges_dedup(spine, &dedup, reads.len(), k, config, &mut ignored_capped)
}

struct PrunedGraph<'a> {
    num_nodes: usize,
    node_k: usize,
    source_node: usize,
    sink_node: usize,
    active_ref_upper: &'a [u8],
    ref_edge_offsets: &'a FxHashMap<Kmer192, RefOffsets>,
    node_ref_bounds: Vec<Option<(usize, usize)>>,
    g_out: Vec<Vec<NodeEdge>>,
    in_deg: Vec<usize>,
    keep_node: Vec<bool>,
}

fn compute_bireachable_nodes(
    num_nodes: usize,
    source_node: usize,
    sink_node: usize,
    raw_out: &[Vec<NodeEdge>],
) -> Option<Vec<bool>> {
    let mut raw_in: Vec<Vec<usize>> = vec![Vec::new(); num_nodes];
    for (u_id, adj) in raw_out.iter().enumerate() {
        for edge in adj {
            if let Some(inc) = raw_in.get_mut(edge.target) {
                inc.push(u_id);
            }
        }
    }

    let mut fwd_reach = vec![false; num_nodes];
    let mut stack = Vec::new();
    if let Some(s) = fwd_reach.get_mut(source_node) {
        *s = true;
        stack.push(source_node);
    }
    while let Some(u) = stack.pop() {
        if let Some(adj) = raw_out.get(u) {
            for edge in adj {
                if let Some(flag) = fwd_reach.get_mut(edge.target) {
                    if !*flag {
                        *flag = true;
                        stack.push(edge.target);
                    }
                }
            }
        }
    }
    if !fwd_reach.get(sink_node).copied().unwrap_or(false) {
        return None;
    }

    let mut keep_node = vec![false; num_nodes];
    if let Some(t) = keep_node.get_mut(sink_node) {
        *t = true;
        stack.push(sink_node);
    }
    while let Some(v) = stack.pop() {
        if let Some(inc) = raw_in.get(v) {
            for &u in inc {
                if fwd_reach.get(u).copied().unwrap_or(false) {
                    if let Some(kflag) = keep_node.get_mut(u) {
                        if !*kflag {
                            *kflag = true;
                            stack.push(u);
                        }
                    }
                }
            }
        }
    }
    Some(keep_node)
}

/// Step 3: Intern surviving nodes, apply M0 Invariant #4 non-reference sibling-ratio pruning,
/// and restrict to `source -> * -> sink` bi-reachable vertices.
fn build_pruned_graph<'a>(
    spine: &'a ReferenceSpine,
    config: &SvAssemblerConfig,
) -> Option<PrunedGraph<'a>> {
    let min_edge_support = config.min_edge_support;
    let prune_ratio = config.nonref_branch_prune_ratio;

    let mut sorted_edge_keys: Vec<Kmer192> = spine.edge_keys.clone();
    sorted_edge_keys.sort_unstable();

    let mut sorted_nodes: Vec<Kmer192> =
        Vec::with_capacity(sorted_edge_keys.len().saturating_mul(2).saturating_add(2));
    sorted_nodes.push(spine.source_kmer);
    sorted_nodes.push(spine.sink_kmer);
    for &edge_kmer in &sorted_edge_keys {
        let Some(tally) = spine.edge_tallies.get(&edge_kmer) else {
            continue;
        };
        if tally.is_ref || tally.total_count() >= min_edge_support {
            sorted_nodes.push(tally.u);
            sorted_nodes.push(tally.v);
        }
    }
    sorted_nodes.sort_unstable();
    sorted_nodes.dedup();

    let num_nodes = sorted_nodes.len();
    let mut node_intern: FxHashMap<Kmer192, usize> =
        FxHashMap::with_capacity_and_hasher(num_nodes, Default::default());
    let mut node_ref_bounds: Vec<Option<(usize, usize)>> = vec![None; num_nodes];
    for (idx, &kmer) in sorted_nodes.iter().enumerate() {
        node_intern.insert(kmer, idx);
        if let (Some(&bounds), Some(b_slot)) = (
            spine.ref_node_bounds.get(&kmer),
            node_ref_bounds.get_mut(idx),
        ) {
            *b_slot = Some(bounds);
        }
    }

    let source_node = *node_intern.get(&spine.source_kmer)?;
    let sink_node = *node_intern.get(&spine.sink_kmer)?;

    let mut raw_out: Vec<Vec<NodeEdge>> = vec![Vec::new(); num_nodes];
    for &edge_kmer in &sorted_edge_keys {
        let Some(tally) = spine.edge_tallies.get(&edge_kmer) else {
            continue;
        };
        if !tally.is_ref && tally.total_count() < min_edge_support {
            continue;
        }
        let (Some(&u_id), Some(&v_id)) = (node_intern.get(&tally.u), node_intern.get(&tally.v))
        else {
            continue;
        };
        if let Some(adj) = raw_out.get_mut(u_id) {
            adj.push(NodeEdge {
                target: v_id,
                edge_kmer,
                base: tally.v.last_base(),
                tumor_count: tally.tumor_count,
                normal_count: tally.normal_count,
                is_ref: tally.is_ref,
            });
        }
    }

    for (u_id, adj) in raw_out.iter_mut().enumerate() {
        adj.sort_unstable_by_key(|e| (e.base, e.target));
        let is_ref_node = node_ref_bounds.get(u_id).is_some_and(Option::is_some);
        if !is_ref_node && adj.len() > 1 && prune_ratio > 0.0 {
            let max_w = adj.iter().map(|e| e.total_count()).max().unwrap_or(0);
            let min_keep_w = f64::from(max_w) * prune_ratio;
            adj.retain(|e| e.is_ref || f64::from(e.total_count()) >= min_keep_w);
        }
    }

    let keep_node = compute_bireachable_nodes(num_nodes, source_node, sink_node, &raw_out)?;
    let mut g_out: Vec<Vec<NodeEdge>> = vec![Vec::new(); num_nodes];
    let mut in_deg: Vec<usize> = vec![0; num_nodes];
    for (u_id, adj) in raw_out.into_iter().enumerate() {
        if !keep_node.get(u_id).copied().unwrap_or(false) {
            continue;
        }
        for edge in adj {
            if keep_node.get(edge.target).copied().unwrap_or(false) {
                if let Some(g_adj) = g_out.get_mut(u_id) {
                    g_adj.push(edge);
                }
                if let Some(d) = in_deg.get_mut(edge.target) {
                    *d = d.saturating_add(1);
                }
            }
        }
    }

    Some(PrunedGraph {
        num_nodes,
        node_k: spine.source_bytes.len(),
        source_node,
        sink_node,
        active_ref_upper: &spine.active_ref_upper,
        ref_edge_offsets: &spine.ref_edge_offsets,
        node_ref_bounds,
        g_out,
        in_deg,
        keep_node,
    })
}

struct CompactedUnitigs {
    unitigs: Vec<Unitig>,
    branch_unitigs: Vec<Vec<usize>>,
    edge_to_unitig: FxHashMap<Kmer192, u32>,
}

/// Step 4: Compact 1-in / 1-out linear chains into deterministic unitigs and fast-return
/// `None` if no surviving unitig carries a non-reference `k`-mer edge.
fn compact_unitigs(graph: &PrunedGraph<'_>) -> Option<CompactedUnitigs> {
    let mut is_branch = vec![false; graph.num_nodes];
    for u_id in 0..graph.num_nodes {
        if !graph.keep_node.get(u_id).copied().unwrap_or(false) {
            continue;
        }
        let deg_in = graph.in_deg.get(u_id).copied().unwrap_or(0);
        let deg_out = graph.g_out.get(u_id).map_or(0, Vec::len);
        if u_id == graph.source_node || u_id == graph.sink_node || deg_in != 1 || deg_out != 1 {
            if let Some(b) = is_branch.get_mut(u_id) {
                *b = true;
            }
        }
    }

    let mut unitigs: Vec<Unitig> = Vec::new();
    let mut branch_unitigs: Vec<Vec<usize>> = vec![Vec::new(); graph.num_nodes];
    let mut edge_to_unitig: FxHashMap<Kmer192, u32> = FxHashMap::default();

    for u_id in 0..graph.num_nodes {
        if !is_branch.get(u_id).copied().unwrap_or(false) {
            continue;
        }
        let first_edges: Vec<NodeEdge> = graph.g_out.get(u_id).cloned().unwrap_or_default();
        for e0 in first_edges {
            let uid_u32 = u32::try_from(unitigs.len()).ok()?;
            edge_to_unitig.insert(e0.edge_kmer, uid_u32);
            let mut suffix = vec![e0.base];
            let mut has_nonref = !e0.is_ref;
            let mut min_total = if e0.is_ref {
                u32::MAX
            } else {
                e0.total_count()
            };
            let mut min_tumor = if e0.is_ref { u32::MAX } else { e0.tumor_count };
            let mut min_normal = if e0.is_ref { u32::MAX } else { e0.normal_count };

            let mut cur = e0.target;
            let mut steps = 0usize;
            while !is_branch.get(cur).copied().unwrap_or(true) && steps <= graph.num_nodes {
                steps = steps.saturating_add(1);
                let Some(next_edge) = graph.g_out.get(cur).and_then(|v| v.first()).copied() else {
                    break;
                };
                edge_to_unitig.insert(next_edge.edge_kmer, uid_u32);
                suffix.push(next_edge.base);
                if !next_edge.is_ref {
                    has_nonref = true;
                    min_total = min_total.min(next_edge.total_count());
                    min_tumor = min_tumor.min(next_edge.tumor_count);
                    min_normal = min_normal.min(next_edge.normal_count);
                }
                cur = next_edge.target;
            }

            let ref_start_offsets = if has_nonref {
                Vec::new()
            } else {
                graph
                    .ref_edge_offsets
                    .get(&e0.edge_kmer)
                    .map(|offs| {
                        offs.as_slice()
                            .iter()
                            .copied()
                            .filter(|&r| {
                                let s_lo = r.saturating_add(graph.node_k);
                                let s_hi = s_lo.saturating_add(suffix.len());
                                graph.active_ref_upper.get(s_lo..s_hi) == Some(suffix.as_slice())
                            })
                            .collect()
                    })
                    .unwrap_or_default()
            };
            let b_code = base_2bit(e0.base);
            let homopolymer_self_loop_base =
                (has_nonref && cur == u_id && suffix.len() == 1 && b_code < 4).then_some(b_code);

            let uid_idx = unitigs.len();
            unitigs.push(Unitig {
                id: uid_u32,
                target: cur,
                suffix,
                has_nonref,
                min_total_nonref: min_total,
                min_tumor_nonref: min_tumor,
                min_normal_nonref: min_normal,
                ref_start_offsets,
                homopolymer_self_loop_base,
            });
            if let Some(bu) = branch_unitigs.get_mut(u_id) {
                bu.push(uid_idx);
            }
        }
    }

    if unitigs.is_empty() || !unitigs.iter().any(|u| u.has_nonref) {
        return None;
    }

    Some(CompactedUnitigs {
        unitigs,
        branch_unitigs,
        edge_to_unitig,
    })
}

struct ReadThreadLinks {
    direct_unitig_links: FxHashSet<(u32, u32)>,
    co_threaded_nonref: FxHashSet<(u32, u32)>,
    co_threaded_unitigs: FxHashSet<(u32, u32)>,
    has_downstream_cothread: FxHashSet<u32>,
    spanned_self_loop_steps: BTreeMap<(u32, u32), usize>,
    unspanned_self_loop_max_run: FxHashMap<u32, usize>,
    max_obs_read_len: usize,
}

fn max_homopolymer_run_for_base(q_masked_seq: &[u8], target_base: u8, k: usize) -> usize {
    let mut best = 0usize;
    let mut cur_run = 0usize;
    let mut prev_run_across_1bp: Option<usize> = None;
    let mut non_match_gap = 0usize;

    for &b in q_masked_seq {
        if b == target_base {
            cur_run = cur_run.saturating_add(1);
        } else {
            if cur_run > 0 {
                best = best.max(cur_run);
                if let Some(prev_r) = prev_run_across_1bp {
                    if prev_r.max(cur_run) >= k
                        && prev_r.min(cur_run) >= MIN_HOMOPOLYMER_GLITCH_FLANK_BP
                    {
                        best = best.max(prev_r.saturating_add(1).saturating_add(cur_run));
                    }
                }
                prev_run_across_1bp = Some(cur_run);
                cur_run = 0;
                non_match_gap = 1;
            } else {
                non_match_gap = non_match_gap.saturating_add(1);
                if non_match_gap > 1 {
                    prev_run_across_1bp = None;
                }
            }
        }
    }
    if cur_run > 0 {
        best = best.max(cur_run);
        if let Some(prev_r) = prev_run_across_1bp {
            if prev_r.max(cur_run) >= k && prev_r.min(cur_run) >= MIN_HOMOPOLYMER_GLITCH_FLANK_BP {
                best = best.max(prev_r.saturating_add(1).saturating_add(cur_run));
            }
        }
    }
    best.min(MAX_HOMOPOLYMER_SELF_LOOP_RUN_BP)
}

/// Step 5: Thread deduplicated unique reads onto compacted unitigs, flushing `uwalk_buf` across
/// pruned (`None`) edges while keeping full-run `nr_walk_buf` pairs for `co_threaded_nonref`
/// and full-read ordered unitig pairs for `co_threaded_unitigs` (lookup-only).
fn thread_reads_onto_unitigs_dedup(
    dedup_reads: &[DedupAsmRead],
    k: usize,
    spine: &ReferenceSpine,
    compacted: &CompactedUnitigs,
) -> ReadThreadLinks {
    let mut direct_unitig_links: FxHashSet<(u32, u32)> = FxHashSet::default();
    let mut co_threaded_nonref: FxHashSet<(u32, u32)> = FxHashSet::default();
    let mut co_threaded_unitigs: FxHashSet<(u32, u32)> = FxHashSet::default();
    let mut has_downstream_cothread: FxHashSet<u32> = FxHashSet::default();
    let mut spanned_self_loop_steps: BTreeMap<(u32, u32), usize> = BTreeMap::new();
    let mut unspanned_self_loop_max_run: FxHashMap<u32, usize> = FxHashMap::default();
    let mut max_obs_read_len = 0usize;
    let has_homopolymer_self_loop = compacted
        .unitigs
        .iter()
        .any(|u| u.homopolymer_self_loop_base.is_some());
    let mut read_hp_uids_buf: Vec<(u32, u8)> = Vec::new();
    let max_self_loop_extra = MAX_HOMOPOLYMER_SELF_LOOP_RUN_BP
        .saturating_sub(k.saturating_sub(1))
        .max(1);

    let mut steps_buf: Vec<ReadEdgeStep> = Vec::new();
    let mut run_bounds_buf: Vec<(usize, usize)> = Vec::new();
    let mut uwalk_buf: Vec<u32> = Vec::new();
    let mut ucount_buf: Vec<(u32, usize)> = Vec::new();
    let mut nr_walk_buf: Vec<u32> = Vec::new();
    let mut read_uwalk_buf: Vec<u32> = Vec::new();

    let record_spanned_self_loops =
        |ucounts: &[(u32, usize)],
         unitigs: &[Unitig],
         out_map: &mut BTreeMap<(u32, u32), usize>| {
            let unitig_info = |uid: u32| -> Option<(bool, usize)> {
                let idx = usize::try_from(uid).ok()?;
                let u = unitigs.get(idx)?;
                Some((u.homopolymer_self_loop_base.is_some(), u.suffix.len()))
            };
            for (idx, &(mid_u, mid_cnt)) in ucounts.iter().enumerate() {
                if idx == 0
                    || idx + 1 >= ucounts.len()
                    || !unitig_info(mid_u).is_some_and(|(hp, _)| hp)
                {
                    continue;
                }
                let Some(&(prev_u, _)) = ucounts.get(idx - 1) else {
                    continue;
                };
                let Some(&(next_u, _)) = ucounts.get(idx + 1) else {
                    continue;
                };
                if prev_u == mid_u || next_u == mid_u {
                    continue;
                }
                let mut left_non_hp_steps = 0usize;
                for &(lu, lcnt) in ucounts.get(..idx).unwrap_or(&[]).iter().rev() {
                    if unitig_info(lu).is_some_and(|(hp, _)| hp) {
                        break;
                    }
                    left_non_hp_steps = left_non_hp_steps.saturating_add(lcnt);
                }
                let mut right_non_hp_steps = 0usize;
                for &(ru, rcnt) in ucounts.get(idx + 1..).unwrap_or(&[]) {
                    if unitig_info(ru).is_some_and(|(hp, _)| hp) {
                        break;
                    }
                    right_non_hp_steps = right_non_hp_steps.saturating_add(rcnt);
                }
                if left_non_hp_steps < MIN_HOMOPOLYMER_GLITCH_FLANK_BP
                    || right_non_hp_steps < MIN_HOMOPOLYMER_GLITCH_FLANK_BP
                {
                    continue;
                }
                // Walk back across `< MIN_HOMOPOLYMER_GLITCH_FLANK_BP` shared homopolymer-collar
                // unitigs (e.g. a 1-bp `TA^(k-2) -> A^(k-1)` merge shared by `...CT+A^25` and
                // `...AT+A^86`) so distinct upstream tracts never alias the same entry key.
                let mut anchor_u = prev_u;
                let mut collar_bp = unitig_info(prev_u).map_or(0, |(_, len)| len);
                let mut back_idx = idx - 1;
                while collar_bp < MIN_HOMOPOLYMER_GLITCH_FLANK_BP && back_idx > 0 {
                    let Some(&(cand_u, _)) = ucounts.get(back_idx - 1) else {
                        break;
                    };
                    let Some((is_hp, u_len)) = unitig_info(cand_u) else {
                        break;
                    };
                    if is_hp {
                        break;
                    }
                    anchor_u = cand_u;
                    collar_bp = collar_bp.saturating_add(u_len);
                    back_idx -= 1;
                }
                let capped = mid_cnt.min(max_self_loop_extra).max(1);
                out_map
                    .entry((anchor_u, mid_u))
                    .and_modify(|cur| *cur = (*cur).max(capped))
                    .or_insert(capped);
            }
        };

    for read in dedup_reads {
        max_obs_read_len = max_obs_read_len.max(read.q_masked_seq.len());
        let was_rc_flipped = extract_oriented_read_runs_dedup(
            read,
            k,
            &spine.ref_fwd_edges,
            &spine.ref_rev_edges,
            &mut steps_buf,
            &mut run_bounds_buf,
        );
        read_uwalk_buf.clear();
        read_hp_uids_buf.clear();
        for &(r_start, r_end) in &run_bounds_buf {
            let Some(run_slice) = steps_buf.get(r_start..r_end) else {
                continue;
            };
            uwalk_buf.clear();
            ucount_buf.clear();
            nr_walk_buf.clear();
            for step in run_slice {
                if let Some(&uid) = compacted.edge_to_unitig.get(&step.edge) {
                    if uwalk_buf.last().copied() != Some(uid) {
                        uwalk_buf.push(uid);
                    }
                    if let Some(last_pair) = ucount_buf.last_mut().filter(|p| p.0 == uid) {
                        last_pair.1 = last_pair.1.saturating_add(1);
                    } else {
                        ucount_buf.push((uid, 1));
                    }
                    if read_uwalk_buf.last().copied() != Some(uid) {
                        read_uwalk_buf.push(uid);
                    }
                    if let Some(u) = usize::try_from(uid)
                        .ok()
                        .and_then(|idx| compacted.unitigs.get(idx))
                    {
                        if has_homopolymer_self_loop {
                            if let Some(b_code) = u.homopolymer_self_loop_base {
                                if !read_hp_uids_buf.iter().any(|&(id, _)| id == uid) {
                                    read_hp_uids_buf.push((uid, b_code));
                                }
                            }
                        }
                        if u.has_nonref && nr_walk_buf.last().copied() != Some(uid) {
                            nr_walk_buf.push(uid);
                        }
                    }
                } else {
                    // If the read contradicted the currently entered unitig within `<= 32 bp`
                    // (`FWD_JUMP_REPEAT_COLLAR_BP`) before reaching its target node, pop that
                    // incomplete homology-stub entry while recording that `prev_uid` continued
                    // into downstream high-Q sequence that disagreed with `aborted_uid`.
                    if let Some(&(aborted_uid, steps_taken)) = ucount_buf.last() {
                        let full_len = usize::try_from(aborted_uid)
                            .ok()
                            .and_then(|idx| compacted.unitigs.get(idx))
                            .map_or(0, |u| u.suffix.len());
                        if steps_taken < full_len && steps_taken <= FWD_JUMP_REPEAT_COLLAR_BP {
                            let _ = ucount_buf.pop();
                            read_hp_uids_buf.retain(|&(id, _)| id != aborted_uid);
                            if uwalk_buf.last().copied() == Some(aborted_uid) {
                                let _ = uwalk_buf.pop();
                                if let Some(&prev_uid) = uwalk_buf.last() {
                                    has_downstream_cothread.insert(prev_uid);
                                }
                            }
                            if read_uwalk_buf.last().copied() == Some(aborted_uid) {
                                let _ = read_uwalk_buf.pop();
                                if let Some(&prev_uid) = read_uwalk_buf.last() {
                                    has_downstream_cothread.insert(prev_uid);
                                }
                            }
                        }
                    }
                    for pair in uwalk_buf.windows(2) {
                        if let [a, b] = *pair {
                            direct_unitig_links.insert((a, b));
                        }
                    }
                    record_spanned_self_loops(
                        &ucount_buf,
                        &compacted.unitigs,
                        &mut spanned_self_loop_steps,
                    );
                    uwalk_buf.clear();
                    ucount_buf.clear();
                }
            }
            for pair in uwalk_buf.windows(2) {
                if let [a, b] = *pair {
                    direct_unitig_links.insert((a, b));
                }
            }
            record_spanned_self_loops(
                &ucount_buf,
                &compacted.unitigs,
                &mut spanned_self_loop_steps,
            );
            for (idx_a, &a) in nr_walk_buf.iter().enumerate() {
                if let Some(tail) = nr_walk_buf.get(idx_a.saturating_add(1)..) {
                    for &b in tail {
                        co_threaded_nonref.insert((a, b));
                    }
                }
            }
        }
        for (idx_a, &a) in read_uwalk_buf.iter().enumerate() {
            if let Some(tail) = read_uwalk_buf.get(idx_a.saturating_add(1)..) {
                if !tail.is_empty() {
                    has_downstream_cothread.insert(a);
                }
                for &b in tail {
                    co_threaded_unitigs.insert((a, b));
                }
            }
        }
        if !read_hp_uids_buf.is_empty() {
            let mut cached_runs = [None::<usize>; 4];
            for &(uid, b_code) in &read_hp_uids_buf {
                let code_idx = usize::from(b_code);
                if code_idx >= 4 {
                    continue;
                }
                let run_len = if let Some(Some(v)) = cached_runs.get(code_idx).copied() {
                    v
                } else {
                    let scan_idx = if was_rc_flipped {
                        3usize.saturating_sub(code_idx)
                    } else {
                        code_idx
                    };
                    let target_base = [b'A', b'C', b'G', b'T']
                        .get(scan_idx)
                        .copied()
                        .unwrap_or(b'A');
                    let v = max_homopolymer_run_for_base(&read.q_masked_seq, target_base, k);
                    if let Some(slot) = cached_runs.get_mut(code_idx) {
                        *slot = Some(v);
                    }
                    v
                };
                unspanned_self_loop_max_run
                    .entry(uid)
                    .and_modify(|cur| *cur = (*cur).max(run_len))
                    .or_insert(run_len);
            }
        }
    }

    ReadThreadLinks {
        direct_unitig_links,
        co_threaded_nonref,
        co_threaded_unitigs,
        has_downstream_cothread,
        spanned_self_loop_steps,
        unspanned_self_loop_max_run,
        max_obs_read_len,
    }
}

#[cfg(test)]
fn thread_reads_onto_unitigs(
    reads: &[AsmRead<'_>],
    k: usize,
    min_base_q: u8,
    spine: &ReferenceSpine,
    compacted: &CompactedUnitigs,
) -> ReadThreadLinks {
    let dedup = deduplicate_asm_reads(reads, min_base_q);
    thread_reads_onto_unitigs_dedup(&dedup, k, spine, compacted)
}

struct ChildPushCtx<'a> {
    graph: &'a PrunedGraph<'a>,
    compacted: &'a CompactedUnitigs,
    links: &'a ReadThreadLinks,
    node_k: usize,
    max_visits_u8: u8,
    max_contig_len: usize,
    ref_span_len: usize,
    ref_span_isize: isize,
}

#[inline]
#[expect(
    clippy::too_many_arguments,
    reason = "internal search helper threading immutable context and mutable counters"
)]
fn should_prune_child_before_push(
    ctx: &ChildPushCtx<'_>,
    target: usize,
    new_len: usize,
    next_n_nr: u32,
    node_total_expansions: &[u32],
    node_len_expansions: &FxHashMap<(usize, usize), u32>,
    node_len_pushes: &FxHashMap<(usize, usize), u32>,
    len_delta_emitted: &FxHashMap<isize, u32>,
    snp_sink_saturated: &mut bool,
    sv_sink_saturated: &mut bool,
    caps: &mut AsmWindowCaps,
) -> bool {
    let total_exhausted =
        node_total_expansions.get(target).copied().unwrap_or(0) >= MAX_EXPANSIONS_PER_NODE;
    let is_eq_len_target =
        is_eq_len_spine_state(ctx.graph, target, new_len, ctx.node_k, ctx.ref_span_len);
    let (nl_exp_cap, nl_push_cap) = if *snp_sink_saturated && is_eq_len_target {
        (
            SATURATED_SNP_EXPANSIONS_PER_NODE_LEN,
            SATURATED_SNP_PUSHES_PER_NODE_LEN,
        )
    } else {
        (MAX_EXPANSIONS_PER_NODE_LEN, MAX_PUSHES_PER_NODE_LEN)
    };
    let len_only_exhausted = node_len_expansions
        .get(&(target, new_len))
        .copied()
        .unwrap_or(0)
        >= nl_exp_cap
        || node_len_pushes
            .get(&(target, new_len))
            .copied()
            .unwrap_or(0)
            >= nl_push_cap;
    let target_exhausted = next_n_nr > 0 && (total_exhausted || len_only_exhausted);
    let new_isize = isize::try_from(new_len).unwrap_or(isize::MAX);
    let child_delta = new_isize.saturating_sub(ctx.ref_span_isize);
    if target_exhausted {
        let is_eq_len_spine_bubble = !total_exhausted && len_only_exhausted && is_eq_len_target;
        if (target == ctx.graph.sink_node && child_delta == 0) || is_eq_len_spine_bubble {
            caps.snp_bubble_dedup_capped = true;
        } else {
            caps.search_truncated = true;
        }
    }
    if target == ctx.graph.sink_node && next_n_nr > 0 {
        let emitted_for_delta = len_delta_emitted.get(&child_delta).copied().unwrap_or(0);
        let delta_cap = max_paths_for_len_delta(child_delta);
        if emitted_for_delta >= delta_cap {
            if child_delta == 0 {
                *snp_sink_saturated = true;
                caps.snp_bubble_dedup_capped = true;
            } else {
                if child_delta.unsigned_abs() >= MIN_SV_SATURATION_DELTA {
                    *sv_sink_saturated = true;
                }
                caps.candidate_paths_capped = true;
            }
            let sink_has_out = ctx
                .compacted
                .branch_unitigs
                .get(ctx.graph.sink_node)
                .is_some_and(|v| !v.is_empty());
            if !sink_has_out || target_exhausted {
                return true;
            }
        }
        false
    } else {
        target_exhausted
    }
}

#[inline]
fn validate_backjump_step(
    state: &SearchState,
    target: usize,
    departure_first: Option<usize>,
    entered_nonref_since_dep: bool,
    node_k: usize,
    target_ref_bounds: Option<(usize, usize)>,
    next_active_nr: Option<u32>,
    co_threaded_nonref: &FxHashSet<(u32, u32)>,
) -> Option<(u8, Option<u32>)> {
    let is_backjump = match (departure_first, target_ref_bounds) {
        (Some(dep_first), Some((_, tgt_last))) => {
            if entered_nonref_since_dep {
                tgt_last < dep_first.saturating_add(node_k)
            } else {
                tgt_last <= dep_first
            }
        }
        (_, None) => sorted_vec_contains(&state.visited_nonref_nodes, target),
        (None, Some(_)) => false,
    };
    if !is_backjump {
        return Some((state.backjump_count, state.backjump_driver));
    }
    let driver_uid = next_active_nr?;
    if state.backjump_count >= 1 {
        let co_threaded = state
            .backjump_driver
            .is_some_and(|prev_drv| co_threaded_nonref.contains(&(prev_drv, driver_uid)));
        if !co_threaded {
            return None;
        }
    }
    Some((state.backjump_count.saturating_add(1), Some(driver_uid)))
}

#[inline]
fn try_expand_unitig(
    ctx: &ChildPushCtx<'_>,
    state: &SearchState,
    uid_idx: usize,
    departure_first: Option<usize>,
    base_nonref_since_dep: bool,
    is_multi_out_branch: bool,
    node_total_expansions: &[u32],
    node_len_expansions: &FxHashMap<(usize, usize), u32>,
    node_len_pushes: &mut FxHashMap<(usize, usize), u32>,
    len_delta_emitted: &FxHashMap<isize, u32>,
    snp_sink_saturated: &mut bool,
    sv_sink_saturated: &mut bool,
    caps: &mut AsmWindowCaps,
    path_arena: &mut Vec<PathStep>,
    next_push_seq: &mut u64,
    heap: &mut BinaryHeap<SearchState>,
) {
    let Some(unitig) = ctx.compacted.unitigs.get(uid_idx) else {
        return;
    };
    let cur_bounds = ctx.graph.node_ref_bounds.get(state.node).copied().flatten();
    let cur_node_is_repeated_ref = cur_bounds.is_some_and(|(f, l)| f < l);
    let target_ref_bounds = ctx
        .graph
        .node_ref_bounds
        .get(unitig.target)
        .copied()
        .flatten();

    let cur_visits = lookup_unitig_visit(&state.unitig_visits, unitig.id);
    let mut next_unspanned_hp_mask = state.unspanned_hp_mask;
    let (repeat_count, next_unitig_visits, is_homopolymer_self_loop) = if let Some(b_code) =
        unitig.homopolymer_self_loop_base
    {
        if state.last_unitig == Some(unitig.id) || cur_visits >= ctx.max_visits_u8 {
            return;
        }
        let entry_anchor_u = {
            let mut anchor_opt = state.last_unitig;
            if let Some(step0_idx) = state.path_tail {
                if let Some(step0) = path_arena.get(step0_idx) {
                    if let Some(u0) = ctx.compacted.unitigs.get(step0.unitig_id) {
                        if u0.homopolymer_self_loop_base.is_none() {
                            let mut anchor = u0.id;
                            let mut collar_bp = u0.suffix.len().saturating_mul(step0.repeat_count);
                            let mut p_opt = step0.parent;
                            while collar_bp < MIN_HOMOPOLYMER_GLITCH_FLANK_BP {
                                let Some(p_idx) = p_opt else {
                                    break;
                                };
                                let Some(p_step) = path_arena.get(p_idx) else {
                                    break;
                                };
                                let Some(p_u) = ctx.compacted.unitigs.get(p_step.unitig_id) else {
                                    break;
                                };
                                if p_u.homopolymer_self_loop_base.is_some() {
                                    break;
                                }
                                anchor = p_u.id;
                                collar_bp = collar_bp.saturating_add(
                                    p_u.suffix.len().saturating_mul(p_step.repeat_count),
                                );
                                p_opt = p_step.parent;
                            }
                            anchor_opt = Some(anchor);
                        }
                    }
                }
            }
            anchor_opt
        };
        let rep = if ctx.max_visits_u8 <= 1 {
            1usize
        } else if let Some(&spanned) = entry_anchor_u
            .and_then(|anc_u| ctx.links.spanned_self_loop_steps.get(&(anc_u, unitig.id)))
        {
            spanned
        } else {
            let bit = 1u8.checked_shl(u32::from(b_code)).unwrap_or(0);
            if bit != 0 && (state.unspanned_hp_mask & bit) == 0 {
                next_unspanned_hp_mask |= bit;
                let raw_run = ctx
                    .links
                    .unspanned_self_loop_max_run
                    .get(&unitig.id)
                    .copied()
                    .unwrap_or(0);
                if raw_run > MAX_HOMOPOLYMER_SELF_LOOP_RUN_BP {
                    caps.search_truncated = true;
                }
                let max_run = raw_run.min(MAX_HOMOPOLYMER_SELF_LOOP_RUN_BP);
                max_run.saturating_sub(ctx.node_k).max(1)
            } else {
                1usize
            }
        };
        (
            rep,
            increment_unitig_visit(&state.unitig_visits, unitig.id),
            true,
        )
    } else {
        let eff_max_visits = if unitig.has_nonref {
            ctx.max_visits_u8
        } else {
            let ref_copies = u8::try_from(unitig.ref_start_offsets.len().max(1)).unwrap_or(u8::MAX);
            if state.backjump_count > 0 {
                ref_copies.saturating_add(ctx.max_visits_u8.saturating_sub(1))
            } else {
                ref_copies
            }
        };
        if cur_visits >= eff_max_visits {
            if unitig.has_nonref {
                caps.search_truncated = true;
            }
            return;
        }
        (
            1usize,
            increment_unitig_visit(&state.unitig_visits, unitig.id),
            false,
        )
    };

    let added_len = unitig.suffix.len().saturating_mul(repeat_count);
    let new_len = state.seq_len.saturating_add(added_len);
    if new_len > ctx.max_contig_len {
        caps.search_truncated = true;
        return;
    }

    // Pure-reference spine continuity: block pure-reference repeat teleports/expansions.
    let next_exact_ref_pos = if !unitig.has_nonref {
        if let Some(r) = state.exact_ref_pos {
            if unitig.ref_start_offsets.binary_search(&r).is_err() {
                return;
            }
            Some(r.saturating_add(added_len))
        } else if let [only_start] = unitig.ref_start_offsets.as_slice() {
            Some(only_start.saturating_add(added_len))
        } else {
            match target_ref_bounds {
                Some((tf, tl)) if tf == tl => Some(tf),
                _ => None,
            }
        }
    } else {
        match target_ref_bounds {
            Some((tf, tl)) if tf == tl => Some(tf),
            _ => None,
        }
    };

    let turn_unthreaded = is_multi_out_branch
        && state
            .last_unitig
            .is_some_and(|prev_u| !ctx.links.direct_unitig_links.contains(&(prev_u, unitig.id)));
    if turn_unthreaded
        && (state.exact_ref_pos.is_none() || (cur_node_is_repeated_ref && unitig.has_nonref))
    {
        return;
    }

    // Ambiguous / X-junction repeat-float guard: while `exact_ref_pos` is unresolved (`None`),
    // exiting a repeated reference node or multi-out branch split within single-read reach of
    // either the active non-ref unitig or the `ambig_entry` unitig that left the reference spine
    // requires single-read co-threading (`C01-D1` `chr21:45484022` `-118 bp` VNTR X-junction).
    if !is_homopolymer_self_loop
        && state.exact_ref_pos.is_none()
        && (cur_node_is_repeated_ref || is_multi_out_branch)
    {
        if !unitig.has_nonref {
            if let Some(drv_uid) = state.active_nonref_unitig {
                if ctx.links.has_downstream_cothread.contains(&drv_uid)
                    && ctx
                        .node_k
                        .saturating_add(state.ambig_span_since_nr)
                        .saturating_add(10)
                        <= ctx.links.max_obs_read_len
                    && !ctx
                        .links
                        .co_threaded_unitigs
                        .contains(&(drv_uid, unitig.id))
                {
                    return;
                }
            }
        }
        if let Some((entry_uid, after_entry_len)) = state.ambig_entry {
            let mid_span = state.seq_len.saturating_sub(after_entry_len);
            if entry_uid != unitig.id
                && ctx.links.has_downstream_cothread.contains(&entry_uid)
                && ctx.node_k.saturating_add(mid_span).saturating_add(10)
                    <= ctx.links.max_obs_read_len
                && !ctx
                    .links
                    .co_threaded_unitigs
                    .contains(&(entry_uid, unitig.id))
            {
                return;
            }
        }
    }

    // Post-landing forward SV jump collar: require single-read co-threading across downstream
    // landing / repeat-branch exits within `FWD_JUMP_REPEAT_COLLAR_BP` (`32 bp`).
    if let Some((jmp_uid, post_offset)) = state.recent_fwdjump_collar {
        if (post_offset == 0 || cur_node_is_repeated_ref || is_multi_out_branch)
            && ctx.links.has_downstream_cothread.contains(&jmp_uid)
            && ctx.node_k.saturating_add(post_offset).saturating_add(10)
                <= ctx.links.max_obs_read_len
            && !ctx
                .links
                .co_threaded_unitigs
                .contains(&(jmp_uid, unitig.id))
        {
            return;
        }
    }

    let (next_tot, next_tum, next_nrm, next_n_nr) = if unitig.has_nonref {
        (
            state.min_total_nonref.min(unitig.min_total_nonref),
            state.min_tumor_nonref.min(unitig.min_tumor_nonref),
            state.min_normal_nonref.min(unitig.min_normal_nonref),
            state.n_nonref_unitigs.saturating_add(1),
        )
    } else {
        (
            state.min_total_nonref,
            state.min_tumor_nonref,
            state.min_normal_nonref,
            state.n_nonref_unitigs,
        )
    };

    if should_prune_child_before_push(
        ctx,
        unitig.target,
        new_len,
        next_n_nr,
        node_total_expansions,
        node_len_expansions,
        node_len_pushes,
        len_delta_emitted,
        snp_sink_saturated,
        sv_sink_saturated,
        caps,
    ) {
        return;
    }

    let next_active_nr = if unitig.has_nonref {
        Some(unitig.id)
    } else {
        state.active_nonref_unitig
    };
    let entered_nonref_since_dep = base_nonref_since_dep || unitig.has_nonref;
    let (next_backjump_count, next_backjump_driver) = if is_homopolymer_self_loop {
        (state.backjump_count, state.backjump_driver)
    } else {
        let Some(bj) = validate_backjump_step(
            state,
            unitig.target,
            departure_first,
            entered_nonref_since_dep,
            ctx.node_k,
            target_ref_bounds,
            next_active_nr,
            &ctx.links.co_threaded_nonref,
        ) else {
            return;
        };
        bj
    };

    let (next_nonref_entry, next_fwdjump_count, next_fwdjump_driver, next_fwdjump_collar) =
        if unitig.has_nonref {
            let entry = state.nonref_entry_ref_seq.or_else(|| {
                state
                    .exact_ref_pos
                    .or(departure_first)
                    .map(|dep_r| (dep_r, state.seq_len))
            });
            if let (Some((dep_r, dep_len)), Some(arr_r)) = (entry, next_exact_ref_pos) {
                let seq_delta = new_len.saturating_sub(dep_len);
                if arr_r > dep_r.saturating_add(seq_delta) {
                    let del_bp = arr_r.saturating_sub(dep_r.saturating_add(seq_delta));
                    if state.fwdjump_count >= 1
                        && !state.fwdjump_driver.is_some_and(|prev_drv| {
                            ctx.links
                                .co_threaded_nonref
                                .contains(&(prev_drv, unitig.id))
                        })
                    {
                        return;
                    }
                    if del_bp >= MIN_FWD_JUMP_SV_DEL_BP && !is_homopolymer_self_loop {
                        if let Some((entry_uid, after_entry_len)) = state.ambig_entry {
                            let mid_span = state.seq_len.saturating_sub(after_entry_len);
                            if entry_uid != unitig.id
                                && ctx.links.has_downstream_cothread.contains(&entry_uid)
                                && ctx.node_k.saturating_add(mid_span).saturating_add(10)
                                    <= ctx.links.max_obs_read_len
                                && !ctx
                                    .links
                                    .co_threaded_unitigs
                                    .contains(&(entry_uid, unitig.id))
                            {
                                return;
                            }
                        }
                    }
                    let collar = (del_bp >= MIN_FWD_JUMP_SV_DEL_BP).then_some((unitig.id, 0usize));
                    (
                        None,
                        state.fwdjump_count.saturating_add(1),
                        Some(unitig.id),
                        collar,
                    )
                } else {
                    (None, state.fwdjump_count, state.fwdjump_driver, None)
                }
            } else {
                (entry, state.fwdjump_count, state.fwdjump_driver, None)
            }
        } else if let (Some((dep_r, dep_len)), Some(arr_r), Some(drv_uid)) = (
            state.nonref_entry_ref_seq,
            next_exact_ref_pos,
            state.active_nonref_unitig,
        ) {
            let seq_delta = new_len.saturating_sub(dep_len);
            if arr_r > dep_r.saturating_add(seq_delta) {
                let del_bp = arr_r.saturating_sub(dep_r.saturating_add(seq_delta));
                if state.fwdjump_count >= 1
                    && !state.fwdjump_driver.is_some_and(|prev_drv| {
                        ctx.links.co_threaded_nonref.contains(&(prev_drv, drv_uid))
                    })
                {
                    return;
                }
                if del_bp >= MIN_FWD_JUMP_SV_DEL_BP {
                    if ctx.links.has_downstream_cothread.contains(&drv_uid)
                        && ctx.node_k.saturating_add(10) <= ctx.links.max_obs_read_len
                        && !ctx
                            .links
                            .co_threaded_unitigs
                            .contains(&(drv_uid, unitig.id))
                    {
                        return;
                    }
                    if let Some((entry_uid, after_entry_len)) = state.ambig_entry {
                        let mid_span = state.seq_len.saturating_sub(after_entry_len);
                        if entry_uid != unitig.id
                            && ctx.links.has_downstream_cothread.contains(&entry_uid)
                            && ctx.node_k.saturating_add(mid_span).saturating_add(10)
                                <= ctx.links.max_obs_read_len
                            && !ctx
                                .links
                                .co_threaded_unitigs
                                .contains(&(entry_uid, unitig.id))
                        {
                            return;
                        }
                    }
                }
                let collar = (del_bp >= MIN_FWD_JUMP_SV_DEL_BP
                    && added_len <= FWD_JUMP_REPEAT_COLLAR_BP)
                    .then_some((drv_uid, added_len));
                (
                    None,
                    state.fwdjump_count.saturating_add(1),
                    Some(drv_uid),
                    collar,
                )
            } else {
                (None, state.fwdjump_count, state.fwdjump_driver, None)
            }
        } else {
            let collar = state.recent_fwdjump_collar.and_then(|(uid, off)| {
                let next_off = off.saturating_add(added_len);
                (next_off <= FWD_JUMP_REPEAT_COLLAR_BP).then_some((uid, next_off))
            });
            let entry = if next_exact_ref_pos.is_some() {
                None
            } else {
                state.nonref_entry_ref_seq
            };
            (entry, state.fwdjump_count, state.fwdjump_driver, collar)
        };

    let (next_ref_dep, next_nonref_since_dep) = match target_ref_bounds {
        Some((tgt_first, _)) => (Some(tgt_first), false),
        None => (departure_first, entered_nonref_since_dep),
    };
    let next_visited_nonref = if target_ref_bounds.is_none() {
        sorted_vec_insert(&state.visited_nonref_nodes, unitig.target)
    } else {
        state.visited_nonref_nodes.clone()
    };

    let step_idx = path_arena.len();
    path_arena.push(PathStep {
        parent: state.path_tail,
        unitig_id: uid_idx,
        repeat_count,
    });
    if next_n_nr > 0 && unitig.target != ctx.graph.sink_node {
        let push_slot = node_len_pushes.entry((unitig.target, new_len)).or_insert(0);
        *push_slot = push_slot.saturating_add(1);
    }
    *next_push_seq = next_push_seq.saturating_add(1);

    let next_ambig_span = if unitig.has_nonref || next_exact_ref_pos.is_some() {
        0usize
    } else {
        state.ambig_span_since_nr.saturating_add(added_len)
    };
    let next_ambig_entry = if is_homopolymer_self_loop || next_exact_ref_pos.is_some() {
        None
    } else if state.exact_ref_pos.is_some() {
        Some((unitig.id, new_len))
    } else {
        state
            .ambig_entry
            .or_else(|| unitig.has_nonref.then_some((unitig.id, new_len)))
    };

    heap.push(SearchState {
        push_seq: *next_push_seq,
        node: unitig.target,
        seq_len: new_len,
        path_tail: Some(step_idx),
        min_total_nonref: next_tot,
        min_tumor_nonref: next_tum,
        min_normal_nonref: next_nrm,
        n_nonref_unitigs: next_n_nr,
        unthreaded_turns: state
            .unthreaded_turns
            .saturating_add(u32::from(turn_unthreaded)),
        unitig_visits: next_unitig_visits,
        visited_nonref_nodes: next_visited_nonref,
        ref_departure_first_pos: next_ref_dep,
        nonref_since_ref_dep: next_nonref_since_dep,
        exact_ref_pos: next_exact_ref_pos,
        ambig_span_since_nr: next_ambig_span,
        ambig_entry: next_ambig_entry,
        nonref_entry_ref_seq: next_nonref_entry,
        fwdjump_driver: next_fwdjump_driver,
        fwdjump_count: next_fwdjump_count,
        recent_fwdjump_collar: next_fwdjump_collar,
        last_unitig: Some(unitig.id),
        active_nonref_unitig: next_active_nr,
        backjump_driver: next_backjump_driver,
        backjump_count: next_backjump_count,
        unspanned_hp_mask: next_unspanned_hp_mask,
    });
}

#[expect(
    clippy::too_many_arguments,
    reason = "internal search helper threading immutable context and mutable counters"
)]
fn try_emit_sink_candidate(
    state: &SearchState,
    spine: &ReferenceSpine,
    compacted: &CompactedUnitigs,
    path_arena: &[PathStep],
    k: usize,
    ref_span_len: usize,
    ref_span_isize: isize,
    max_candidate_paths: usize,
    seen_contigs: &mut FxHashSet<Vec<u8>>,
    len_delta_emitted: &mut FxHashMap<isize, u32>,
    snp_sink_saturated: &mut bool,
    sv_sink_saturated: &mut bool,
    caps: &mut AsmWindowCaps,
    out_candidates: &mut Vec<SingleKCandidate>,
) -> bool {
    let seq_isize = isize::try_from(state.seq_len).unwrap_or(isize::MAX);
    let len_delta = seq_isize.saturating_sub(ref_span_isize);
    let delta_cap = max_paths_for_len_delta(len_delta);
    let delta_count = len_delta_emitted.get(&len_delta).copied().unwrap_or(0);
    if delta_count >= delta_cap {
        if len_delta == 0 {
            *snp_sink_saturated = true;
            caps.snp_bubble_dedup_capped = true;
        } else {
            if len_delta.unsigned_abs() >= MIN_SV_SATURATION_DELTA {
                *sv_sink_saturated = true;
            }
            caps.candidate_paths_capped = true;
        }
        return false;
    }
    let at_cap = out_candidates.len() >= max_candidate_paths;
    let replace_eq_len_idx = if at_cap {
        if max_candidate_paths >= (MAX_PATHS_PER_LEN_DELTA as usize)
            && len_delta.unsigned_abs() >= MIN_SV_SATURATION_DELTA
        {
            out_candidates
                .iter()
                .rposition(|c| c.contig.seq.len() == ref_span_len)
        } else {
            if len_delta == 0 {
                caps.snp_bubble_dedup_capped = true;
            } else {
                caps.candidate_paths_capped = true;
            }
            return false;
        }
    } else {
        None
    };
    if at_cap && replace_eq_len_idx.is_none() {
        if len_delta == 0 {
            caps.snp_bubble_dedup_capped = true;
        } else {
            caps.candidate_paths_capped = true;
        }
        return false;
    }
    let Some(seq) = reconstruct_contig_bytes(
        &spine.source_bytes,
        path_arena,
        &compacted.unitigs,
        state.path_tail,
        state.seq_len,
    ) else {
        return false;
    };
    if seq == spine.active_ref_upper || !seen_contigs.insert(seq.clone()) {
        return false;
    }
    let next_delta_count = delta_count.saturating_add(1);
    len_delta_emitted.insert(len_delta, next_delta_count);
    if next_delta_count >= delta_cap {
        if len_delta == 0 {
            *snp_sink_saturated = true;
        } else if len_delta.unsigned_abs() >= MIN_SV_SATURATION_DELTA {
            *sv_sink_saturated = true;
        }
    }
    let new_cand = SingleKCandidate {
        contig: AssembledContig {
            seq,
            k_used: k,
            min_edge_support: state.min_total_nonref,
            tumor_support: state.min_tumor_nonref,
            normal_support: state.min_normal_nonref,
            ref_anchor_left: spine.ref_anchor_left,
            ref_anchor_right: spine.ref_anchor_right,
        },
        n_nonref_unitigs: state.n_nonref_unitigs,
        ref_span_len,
    };
    if let Some(evict_idx) = replace_eq_len_idx {
        if let Some(slot) = out_candidates.get_mut(evict_idx) {
            *slot = new_cand;
        }
        caps.candidate_paths_capped = true;
    } else {
        out_candidates.push(new_cand);
    }
    true
}

/// Step 6: Deterministic best-first bottleneck search (`BinaryHeap` + lookup-only `FxHash*`)
/// with bounded-multiplicity read-threaded cycle traversal and `sink_node` saturation guard.
fn search_candidate_paths(
    spine: &ReferenceSpine,
    graph: &PrunedGraph<'_>,
    compacted: &CompactedUnitigs,
    links: &ReadThreadLinks,
    k: usize,
    config: &SvAssemblerConfig,
) -> (Vec<SingleKCandidate>, usize, AsmWindowCaps) {
    let max_visits_u8 = u8::try_from(config.max_edge_visits).unwrap_or(u8::MAX);
    let mut caps = AsmWindowCaps::default();
    let mut heap: BinaryHeap<SearchState> = BinaryHeap::new();
    let mut path_arena: Vec<PathStep> = Vec::new();
    let mut visited_states: FxHashSet<VisitedStateKey> = FxHashSet::default();
    let mut node_total_expansions: Vec<u32> = vec![0; graph.num_nodes];
    let mut node_len_expansions: FxHashMap<(usize, usize), u32> = FxHashMap::default();
    let mut node_len_pushes: FxHashMap<(usize, usize), u32> = FxHashMap::default();
    let mut seen_contigs: FxHashSet<Vec<u8>> = FxHashSet::default();
    let mut len_delta_emitted: FxHashMap<isize, u32> = FxHashMap::default();
    let mut out_candidates: Vec<SingleKCandidate> = Vec::new();

    let source_first_ref_pos = graph
        .node_ref_bounds
        .get(graph.source_node)
        .copied()
        .flatten()
        .map(|(first, _)| first);

    let mut next_push_seq: u64 = 0;
    heap.push(SearchState::initial(
        graph.source_node,
        spine.source_bytes.len(),
        source_first_ref_pos,
    ));

    let mut expansions = 0usize;
    let mut snp_sink_saturated = false;
    let mut sv_sink_saturated = false;
    let mut stale_expansions = 0usize;
    let ref_span_len = spine.active_ref_upper.len();
    let ref_span_isize = isize::try_from(ref_span_len).unwrap_or(isize::MAX);
    let allow_sv_evict_eq_len = config.max_candidate_paths >= (MAX_PATHS_PER_LEN_DELTA as usize);
    let ctx = ChildPushCtx {
        graph,
        compacted,
        links,
        node_k: k.saturating_sub(1),
        max_visits_u8,
        max_contig_len: config.max_contig_len,
        ref_span_len,
        ref_span_isize,
    };

    while let Some(state) = heap.pop() {
        let cap_full_no_evict = out_candidates.len() >= config.max_candidate_paths
            && (!allow_sv_evict_eq_len
                || !out_candidates
                    .iter()
                    .any(|c| c.contig.seq.len() == ref_span_len));
        if cap_full_no_evict {
            caps.candidate_paths_capped = true;
            break;
        }
        let any_sink_saturated = snp_sink_saturated || sv_sink_saturated;
        if expansions >= MAX_SEARCH_EXPANSIONS
            || (any_sink_saturated
                && stale_expansions >= MAX_STALE_EXPANSIONS_AFTER_SINK_SATURATION)
        {
            caps.search_truncated = true;
            break;
        }
        expansions = expansions.saturating_add(1);
        let counts_as_stale = sv_sink_saturated
            || (snp_sink_saturated
                && is_eq_len_spine_state(
                    graph,
                    state.node,
                    state.seq_len,
                    ctx.node_k,
                    ref_span_len,
                ));

        if state.node == graph.sink_node && state.n_nonref_unitigs > 0 {
            let emitted = try_emit_sink_candidate(
                &state,
                spine,
                compacted,
                &path_arena,
                k,
                ref_span_len,
                ref_span_isize,
                config.max_candidate_paths,
                &mut seen_contigs,
                &mut len_delta_emitted,
                &mut snp_sink_saturated,
                &mut sv_sink_saturated,
                &mut caps,
                &mut out_candidates,
            );
            if emitted {
                stale_expansions = 0;
                let now_full_no_evict = out_candidates.len() >= config.max_candidate_paths
                    && (!allow_sv_evict_eq_len
                        || !out_candidates
                            .iter()
                            .any(|c| c.contig.seq.len() == ref_span_len));
                if now_full_no_evict {
                    if !heap.is_empty()
                        || compacted
                            .branch_unitigs
                            .get(state.node)
                            .is_some_and(|u| !u.is_empty())
                    {
                        caps.candidate_paths_capped = true;
                    }
                    break;
                }
            } else if counts_as_stale {
                stale_expansions = stale_expansions.saturating_add(1);
            }
            if compacted
                .branch_unitigs
                .get(state.node)
                .is_none_or(Vec::is_empty)
            {
                continue;
            }
        } else if counts_as_stale {
            stale_expansions = stale_expansions.saturating_add(1);
        }

        let state_key = (
            state.node,
            state.exact_ref_pos,
            state.ambig_entry.map(|(uid, _)| uid),
            state.last_unitig,
            state.backjump_driver,
            state.fwdjump_driver,
            state.unitig_visits.clone(),
        );
        if !visited_states.insert(state_key) {
            continue;
        }

        if state.n_nonref_unitigs > 0 {
            let Some(node_tot_slot) = node_total_expansions.get_mut(state.node) else {
                continue;
            };
            if *node_tot_slot >= MAX_EXPANSIONS_PER_NODE {
                continue;
            }
            let nl_entry = node_len_expansions
                .entry((state.node, state.seq_len))
                .or_insert(0);
            let pop_nl_exp_cap = if snp_sink_saturated
                && is_eq_len_spine_state(graph, state.node, state.seq_len, ctx.node_k, ref_span_len)
            {
                SATURATED_SNP_EXPANSIONS_PER_NODE_LEN
            } else {
                MAX_EXPANSIONS_PER_NODE_LEN
            };
            if *nl_entry >= pop_nl_exp_cap {
                continue;
            }
            *node_tot_slot = node_tot_slot.saturating_add(1);
            *nl_entry = nl_entry.saturating_add(1);
        }

        let outgoing = compacted
            .branch_unitigs
            .get(state.node)
            .map(Vec::as_slice)
            .unwrap_or(&[]);
        let is_multi_out_branch = outgoing.len() > 1;
        let cur_node_ref_first = graph
            .node_ref_bounds
            .get(state.node)
            .copied()
            .flatten()
            .map(|(first, _)| first);
        let departure_first = cur_node_ref_first.or(state.ref_departure_first_pos);
        let base_nonref_since_dep = cur_node_ref_first.is_none() && state.nonref_since_ref_dep;

        for &uid_idx in outgoing {
            try_expand_unitig(
                &ctx,
                &state,
                uid_idx,
                departure_first,
                base_nonref_since_dep,
                is_multi_out_branch,
                &node_total_expansions,
                &node_len_expansions,
                &mut node_len_pushes,
                &len_delta_emitted,
                &mut snp_sink_saturated,
                &mut sv_sink_saturated,
                &mut caps,
                &mut path_arena,
                &mut next_push_seq,
                &mut heap,
            );
        }
    }

    (out_candidates, expansions, caps)
}

fn assemble_single_k_dedup(
    ref_seq: &[u8],
    ref_start: Pos1,
    dedup_reads: &[DedupAsmRead],
    raw_reads_len: usize,
    k: usize,
    config: &SvAssemblerConfig,
) -> (Vec<SingleKCandidate>, usize, AsmWindowCaps) {
    let mut caps = AsmWindowCaps::default();
    if dedup_reads.is_empty() {
        return (Vec::new(), 0, caps);
    }
    let need_rev_edges = dedup_reads.iter().any(|r| r.is_placed_oea);
    let Some(mut spine) = seed_reference_spine(
        ref_seq,
        ref_start,
        k,
        need_rev_edges,
        config,
        &mut caps.graph_kmers_capped,
    ) else {
        return (Vec::new(), 0, caps);
    };
    if !tally_read_edges_dedup(
        &mut spine,
        dedup_reads,
        raw_reads_len,
        k,
        config,
        &mut caps.graph_kmers_capped,
    ) {
        return (Vec::new(), 0, caps);
    }
    let Some(graph) = build_pruned_graph(&spine, config) else {
        return (Vec::new(), 0, caps);
    };
    let Some(compacted) = compact_unitigs(&graph) else {
        return (Vec::new(), 0, caps);
    };
    let links = thread_reads_onto_unitigs_dedup(dedup_reads, k, &spine, &compacted);
    let (cands, expansions, search_caps) =
        search_candidate_paths(&spine, &graph, &compacted, &links, k, config);
    caps.merge(search_caps);
    (cands, expansions, caps)
}

fn assemble_single_k_with_meta(
    ref_seq: &[u8],
    ref_start: Pos1,
    reads: &[AsmRead<'_>],
    k: usize,
    config: &SvAssemblerConfig,
) -> (Vec<SingleKCandidate>, usize, AsmWindowCaps) {
    if reads.is_empty() {
        return (Vec::new(), 0, AsmWindowCaps::default());
    }
    let dedup_reads = deduplicate_asm_reads(reads, config.min_base_q);
    assemble_single_k_dedup(ref_seq, ref_start, &dedup_reads, reads.len(), k, config)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::sv_kmer::decode_phred33;
    use crate::util::reverse_complement;
    use std::collections::BTreeSet;

    /// Real-data provenance:
    /// Reference slice `chr13:28033853-28034320` (`468 bp`, `GRCh38.d1.vd1.fa`, *FLT3* exons 14–15)
    /// extracted verbatim from `scratch/m0/m0_itd_calr.json` (`task4_verbatim_real_read_test_tuples`).
    const FLT3_START1: Pos1 = Pos1(28_033_853);
    const FLT3_END1: Pos1 = Pos1(28_034_320);
    const FLT3_REF_SEQ: &[u8] = b"GCATCTTTGTTGCTGTCCTTCCACTATACTGTACCTTTCAGCATTTTGACGGCAACCTGGATTGAGACTCCTGTTTTGCTAATTCCATAAGCTGTTGCGTTCATCACTTTTCCAAAAGCACCTGATCCTAGTACCTTCCCTGCAAAGACAAATGGTGAGTACGTGCATTTTAAAGATTTTCCAATGGAAAAGAAATGCTGCAGAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTACCATCTGTAGCTGGCTTTCATACCTAAATTGCTTCAGAGATGAAATGATGAGTCAGTTAGGAATAGGCAGTTCTGCAGATAGAGGAAAGAATAATGAATTTTTACCTTTGCTTTTACCTTTTTGTACTTGTGACAAA";

    /// Real-data provenance:
    /// Reference slice `chr19:12943650-12943938` (`289 bp`, `GRCh38.d1.vd1.fa`, *CALR* exon 9)
    /// extracted verbatim from `scratch/m0/m0_itd_calr.json` (`C06_D4_SRR30868984_CALR_52D`).
    const CALR_START1: Pos1 = Pos1(12_943_650);
    const CALR_END1: Pos1 = Pos1(12_943_938);
    const CALR_REF_SEQ: &[u8] = b"TGATGTCGGGGGCGGGCAGGGCTGGCAGGGGGCAAGGCCCTGAGGTGTGTGCTCTGCCTGCAGGCAGCAGAGAAACAAATGAAGGACAAACAGGACGAGGAGCAGAGGCTTAAGGAGGAGGAAGAAGACAAGAAACGCAAAGAGGAGGAGGAGGCAGAGGACAAGGAGGATGATGAGGACAAAGATGAGGATGAGGAGGATGAGGAGGACAAGGAGGAAGATGAGGAGGAAGATGTCCCCGGCCAGGCCAAGGACGAGCTGTAGAGAGGCCTGCCTCCAGGGCTGGACT";

    /// Real-data provenance:
    /// Reference sub-window `chr13:28034050-28034250` (`201 bp`, `GRCh38.d1.vd1.fa`, *FLT3* exon 14)
    /// extracted verbatim from `scratch/m0/m0_itd_calr.json` (`C08_D3_SRR15006418_neg3bp_del`).
    const FLT3_DEL3_START1: Pos1 = Pos1(28_034_050);
    const FLT3_DEL3_REF_SEQ: &[u8] = b"CTGCAGAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTACCATCTGTAGCTGGCTTTCATACCTAAATTGCTTCAGAGATGAAATGATGAGTCAGTTAGGAATAGG";

    #[derive(Clone, Copy)]
    #[allow(dead_code)]
    struct VerbatimRead {
        seq: &'static [u8],
        qual: &'static [u8],
        is_rev: bool,
        mapq: u8,
    }

    impl VerbatimRead {
        fn as_tumor(self) -> AsmRead<'static> {
            AsmRead::tumor(self.seq, QualSlice::Phred33(self.qual))
        }

        fn as_normal(self) -> AsmRead<'static> {
            AsmRead::normal(self.seq, QualSlice::Phred33(self.qual))
        }
    }

    /// Real-data provenance:
    /// Verbatim primary reads from `C08-D3_AML_ITDpos_bwa_SRR15006484.cram` (`57 bp` *FLT3*-ITD,
    /// GeneScan `AR = 0.016`, `dup = chr13:28034126..28034182`, `RL = 120`) in `m0_itd_calr.json`.
    const SRR15006484_57BP_READS: &[VerbatimRead] = &[
        VerbatimRead { seq: b"ACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGG", qual: b"EEEEEAEEEEEEEEEEEEEAAEAEEAEEEAAAEEEEEAAE<EEEEEEE<EEEEEEEEEEEEEEEAEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA", is_rev: true, mapq: 60 },
        VerbatimRead { seq: b"CCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAG", qual: b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEAEEEEEEEEEEEEEEEEEEE/EEEEEEEEE//EEEE6EEAEE/E/EEEEE//<AEEA/EE<AEE/A6AAAEEEEEEEE<AEE", is_rev: false, mapq: 60 },
        VerbatimRead { seq: b"ACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGG", qual: b"AEA<EEEAE/EEEEEEEEE/AAEEAEEEEEEEEEEEAEAEEEEAE<EEEAEEEEEEAEAEE<EE<<EEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA", is_rev: true, mapq: 60 },
        VerbatimRead { seq: b"ACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGG", qual: b"EEAE<<E</<<EAEEEEEEEEEA/EEE/EEE/EEEE/EAE/EE/EE/EEEEEEEEEEAE6E/EEE6/A6/EEEEE/EEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEAAAAA", is_rev: true, mapq: 60 },
        VerbatimRead { seq: b"CCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGC", qual: b"/AAAAEEEEAEEEEEEEE/EEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEAEEEEEEEEEEEEEE/AEEEEA/<E////A/EEEEE//AEEEA</EE/EE<EEEEE//", is_rev: false, mapq: 60 },
        VerbatimRead { seq: b"ACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGG", qual: b"/EEAE///EEEE<EA/EEEEE/AE/AE/A/EEEAEE/AAE/AE6A<EE</A/AEEEEEEAAEEEAAEE//EAEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEAEAAAAA", is_rev: true, mapq: 60 },
        VerbatimRead { seq: b"GGTTGACACCCCAATCCACTCCATTTTTAGCCTTGAAACAAGGCAAACAGTAACCATTAAAAGGATGGAAAAGAGAAGAAGGCATGGGTGGGAAACTGTGCCTCCCATTTTTGGGCAT", qual: b"AAAAAAEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEE", is_rev: false, mapq: 60 },
        VerbatimRead { seq: b"CTCCATTTTTAGCCTTGAAACAAGGCAAACAGTAACCATTAAAAGGATGGAAAAGAGAAGAAGGCATGGGTGGGAAACTGTGCCTCCCATTTTTGGGCATCTTTGTTGCTGTCCTTCCA", qual: b"AAAAAEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEE<EEEEE<AEEEAAEAAEEEEEEEEEAEAEEAEEEEA", is_rev: false, mapq: 60 },
        VerbatimRead { seq: b"GGCAAACAGTAACCATTAAAAGGATGGAAAAGAGAAGAAGGCATGGGTGGGAAACTGTGCCTCCCATTTTTGGGCATCTTTGTTGCTGTCCTTCCACTATACTGTACCTTTCAGCATTTT", qual: b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEE", is_rev: false, mapq: 60 },
        VerbatimRead { seq: b"AACCATTAAAAGGATGGAAAAGAGAAGAAGGCATGGGTGGGAAACTGTGCCTCCCATTTTTGGGCATCTTTGTTGCTGTCCTTCCACTATACTGTACCTTTCAGCATTTTGACGGCAAC", qual: b"AAAAAEEEEEEEEEEEEEAEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAEEAEEEEEEEEEEEEEEEEEEEA<EEEEAEEEE", is_rev: false, mapq: 60 },
    ];

    /// Real-data provenance:
    /// Verbatim primary reads from `C08-D3_AML_ITDpos_bwa_SRR15006504.cram` (`69 bp` *FLT3*-ITD,
    /// `67 bp` dup `chr13:28034116..28034182` + `2 bp` spacer `"GG"`, `RL = 150`) in `m0_itd_calr.json`.
    const SRR15006504_69BP_READS: &[VerbatimRead] = &[
        VerbatimRead { seq: b"CGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTGGGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTACCATCTGTAGCTGGCTTTCATACCTAAATTGCTTCAGAGATG", qual: b"</AA//E/EEAEAE/<<///A<EEEAE//EAEAE/AA/A<EEAE/EEEEEEEEEEEEEEEEEEEAEE/EEEEEEEEAEEEEE/EEEEEEEEEEEEEE/E/EEEEEEEEEEEEEEEEE6EEEEE6EEAEEEEEEEEEEAEEEEEEEAAAAA", is_rev: true, mapq: 60 },
        VerbatimRead { seq: b"CGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTGGGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATATGAGCAGCCTGTCAACTGTACCATATGTTGATGGCTTTCATAGCTAAATTGATTCAGAGATG", qual: b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEA//E//E////EE////EEE<//AA/AA////<EAEE//AE///E/E/A//////E<///E/6////E/E/////A//////E///E////A///</E/E//EEA//////E", is_rev: false, mapq: 60 },
        VerbatimRead { seq: b"AAACTCTAAATTTTCTCTTGGAAACTCCAATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGACGTACTCATTATCTGAGGAGCCGGTCACCTGTGGGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATC", qual: b"E<E//A/<<<EAEE<EAAE<<AE//EA</EEAE/E<A/EEEA/EA</EAEEAA/AEEEEEE</EEA/E/AEEEEEEE/AEAEAA<EEAAE</EE/EEEEEE<EAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA", is_rev: true, mapq: 60 },
        VerbatimRead { seq: b"AAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTGGGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATC", qual: b"</AEAA//EE/////<EEE//EEEA////EE<E/EE/EAE/EAEA</EEEEEEAAEE</EE/EEAEAEEAEEEEEEEAEEEEE/E<EEEEEE6EEEE/AEE/EEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEAAAAA", is_rev: true, mapq: 60 },
        VerbatimRead { seq: b"TTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTGGGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTAC", qual: b"EAA<//A<E/EEA/<6AE</EEAEEAE//EEEEEA//EAEA/EEAEEE</EAEEAEEEEEE<EEEEEEE</AEA/<<A/EEEE<E/EEAE/AAAE/EE//EEEEE<AE//EEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA", is_rev: true, mapq: 60 },
        VerbatimRead { seq: b"TTCTTACCAAACTATAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTGGGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTAC", qual: b"EEEA////E/EEE/E//EAE///EEA/EEEEEAE/EEEEEAEEA/A/<///E/EEEEA//EEEEE/AEEEE/EEAE/E/AEEEAEEEEAEEAEEEA/EA/EEEEE//EEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEAAAAA", is_rev: true, mapq: 60 },
        VerbatimRead { seq: b"TATTCATGACTGGGTTGACACCCCAATCCACTCCATTTTTAGCCTTGAAACAAGGCAAACAGTAACCATTAAAAGGATGGAAAAGAGAAGAAGGCATGGGTGGGAAACTGTGCCTCCCATTTTTGGGCATCTTTGTTGCTGTCCTTCCA", qual: b"AAAAAEEEEEEEEEEEEEE6EEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEE", is_rev: false, mapq: 60 },
        VerbatimRead { seq: b"GAAGGCATGGGTGGGAAACTGTGCCTCCCATTTTTGGGCATCTTTGTTGCTGTCCTTCCACTATACTGTACCTTTCAGCATTTTGACGGCAACCTGGATTGAGACTCCTGTTTTGCTAATTCCATAAGCTGTTGCGTTCATCACTTTTC", qual: b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAE<EEAEEEEEEAEEEEEEEEEEEEEEEAAAEEEEEEEEEEEE<AEEEEEEEEEEEEEAEEEEEAEEEEEE", is_rev: false, mapq: 60 },
        VerbatimRead { seq: b"CTGTGCCTCCCATTTTTGGGCATCTTTGTTGCTGTCCTTCCACTATACTGTACCTTTCAGCATTTTGACGGCAACCTGGATTGAGACTCCTGTTTTGCTAATTCCATAAGCTGTTGCGTTCATCACTTTTCCAAAAGCACCTGATCCTAG", qual: b"EEEAEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA", is_rev: true, mapq: 60 },
        VerbatimRead { seq: b"CCCATTTTTGGGCATCTTTGTTGCTGTCCTTCCACTATACTGTACCTTTCAGCATTTTGACGGCAACCTGGATTGAGACTCCTGTTTTGCTAATTCCATAAGCTGTTGCGTTCA", qual: b"EEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA", is_rev: true, mapq: 60 },
    ];

    /// Real-data provenance:
    /// Verbatim wildtype anchor reads shared by `SRR15006376` (`C08-D3_AML_ITDpos_bwa_SRR15006376.cram`)
    /// in `m0_itd_calr.json`.
    const SRR15006376_WT_READS: &[VerbatimRead] = &[
        VerbatimRead { seq: b"TGACTGGGTTGACACCCCAATCCACTCCATTTTTAGCCTTGAAACAAGGCAAACAGTAACCATTAAAAGGATGGAAAAGAGAAGAAGGCATGGGTGGGAAACTGTGCCTCCCATTTTTGGGCATCTTTGTTGCTGTCCTTCCACTATA", qual: b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEAEEEEEE6EEEEEEEEEEEEEEEEEEEAAEEEAE", is_rev: false, mapq: 60 },
        VerbatimRead { seq: b"GAAGGCATGGGTGGGAAACTGTGCCTCCCATTTTTGGGCATCTTTGTTGCTGTCCTTCCACTATACTGTACCTTTCAGCATTTTGACGGCAACCTGGATTGAGACTCCTGTTTTGCTAATTCCATAAGCTGTTGCGTTCATCACTTTTC", qual: b"AAAAAEEEEEEEEEEEE6EEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEAEEEEEEEAEEEEEEEEEAEEEEEEEEAEEEEEEEEEEEEEEEEEAEEEE<EEEEEEEAEE<AEEE", is_rev: false, mapq: 60 },
        VerbatimRead { seq: b"GGGAAACTGTGCCTCCCATTTTTGGGCATCTTTGTTGCTGTCCTTCCACTATACTGTACCTTTCAGCATTTTGACGGCAACCTGGATTGAGACTCCTGTTTTGCTAATTCCATAAGCTGTTGCGTTCATCACTTTTCCAAAAGC", qual: b"A<EEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA", is_rev: true, mapq: 60 },
        VerbatimRead { seq: b"CCCATTTTTGGGCATCTTTGTTGCTGTCCTTCCACTATACTGTACCTTTCAGCATTTTGACGGCAACCTGGATTGAGACTCCTGTTTTGCTAATTCCATAAGCTGTTGCGTTCATCACTTTTCCAAAAGCACCTGATCCTAGTACCTTC", qual: b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEAEEEEEEEEEAEAEEEEEEEEEEEEEAEE<EEEEEEEEEEEAEEEE<EEEEEEAEEEEAEEEEEE6EEA", is_rev: false, mapq: 60 },
    ];

    /// Real-data provenance:
    /// Verbatim mutant reads from `C08-D3_AML_ITDpos_bwa_SRR15006376.cram` supporting the `75 bp`
    /// *FLT3*-ITD (`72 bp` dup `chr13:28034082..28034153` + `3 bp` spacer `"CAT"`) in `m0_itd_calr.json`.
    const SRR15006376_75BP_MUT_READS: &[VerbatimRead] = &[
        VerbatimRead { seq: b"AAATGCTGCAGAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTCATCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAG", qual: b"A/E//EEEEE/EE//A/EAE<AE/////E///E/EEA<EA</AE<<E/E/EEEEEEEE<EAEEEE/AEEEEEEEAEEEEEEE//E//EEEEEEE/EEE/EEAAAEEEEEEAEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA", is_rev: true, mapq: 60 },
        VerbatimRead { seq: b"CCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTCATCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTAATTATCTGAGGAGACGGTCACATGTA", qual: b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEE<EEEA/EEEEAEAEEEEEAEE/AEAA//EEEE//EAEEEAE//<<EEAEEE///EAEA/<EE/EE//<EEAE/AA/<//EAE////E/EE//</EEEE//E/E/", is_rev: false, mapq: 60 },
        VerbatimRead { seq: b"TAAATGCTGCAGAAACATTTGGCACATTCCTTTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTCATCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAG", qual: b"/EEE///////EEE/EEE/</EA/E//EAA//A6/<EAEA/EEEEEEE</EAEEE//EEAE/EEEAEEE/EEEE<A/EEEAEE/EEAEEAEEEEEE/EEEEEEE/EEEEE//EEEAEEEAAEEEEEE/EEEEEEEEEEEEEEEEEAAAAA", is_rev: true, mapq: 60 },
        VerbatimRead { seq: b"CCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTCATCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTA", qual: b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEA/EEEA//EEE/E6/AEAEE/E//EE///AEE<A/EEAEE/E///AEEEEEE///66A///EE/AE//AAAEE/EA///<AAA<///E<EEA/E////6A6//EA", is_rev: false, mapq: 60 },
        VerbatimRead { seq: b"TAAATGCTGCAGAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTCATCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAG", qual: b"//EEA//A//E/<E//E//E//AE///A/</<EAA<E/6//E/E/<E//AEEEAEE<EE/A/AAAE/<AEE//E/AEEEE//EAE//AEEE/E<E/AEAEE6/AE/EEEEEE6EEEEEEEEEEEEEEEEEEEE<EEEEEEEEEEEAAAAA", is_rev: true, mapq: 60 },
        VerbatimRead { seq: b"AAATGCTGCAGAATCATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGTAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTCATCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGA", qual: b"EE//<E<E/EEEE//A//A/E<A/A/E<A</EE<AA/E/AE6EE/E////EEEE//EEE/E/AEEEEEEE/EEE/EEEE</AEE/E//A//</AE//EEEE////EA/E/A/EE/EEEEEEEEEEEEEEEEE/EEAEEEEEEAEEAAAAA", is_rev: true, mapq: 60 },
    ];

    /// Real-data provenance:
    /// Verbatim mutant reads from `C08-D3_AML_ITDpos_bwa_SRR15006376.cram` supporting the `126 bp`
    /// *FLT3*-ITD (`125 bp` dup `chr13:28034055..28034179` + `1 bp` spacer `"G"`) in `m0_itd_calr.json`.
    const SRR15006376_126BP_MUT_READS: &[VerbatimRead] = &[
        VerbatimRead { seq: b"CCATTTGAGAGCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCGGAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAG", qual: b"E/AEE/EEEE/E<AAE/EAEAA/EEEEEE<<E/<<AAE<EEAEEAAEAEEEA<E/EEE//EAEAE//EAE/EE6EEEEEEEEEEAEE/EE/E/EEEE//EEEEAEEEEEEEE/AEEA/EEEEEEEEEEEEAAAAA", is_rev: true, mapq: 60 },
        VerbatimRead { seq: b"AAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCGGAAACATTTGGCACATTCCATTCTTACCA", qual: b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEAEEEEEEEAEEEEEEEEEEEEEEEEEEEE<E<EEEEEAEEEEEEEEEEEAEEEEEEEEAEEEEEEE6E", is_rev: false, mapq: 60 },
        VerbatimRead { seq: b"GGAGCCGGTCACCGGAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTAC", qual: b"AE<AEAAAEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA", is_rev: true, mapq: 60 },
        VerbatimRead { seq: b"AAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCGGAAACATTTGGCACATTCCATTCTTACCA", qual: b"EEEEEEEEEEEEEEEEEEEEAEEEEEEEEE<EEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEE/EEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA", is_rev: true, mapq: 60 },
        VerbatimRead { seq: b"GGAGCCGGTCACCGGAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTAC", qual: b"AAAAAEEEEEEAEEEEEAEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEE/EEEEEEEEEEEEEEEEAEEEEEEEEEAEAEEEEEEEEEEAEAEAEEEEEEEEEAEEEE/EEEEEE", is_rev: false, mapq: 60 },
        VerbatimRead { seq: b"GCAGAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCGGAAACATTTGG", qual: b"EEEEEEEEEEEEAEEEEEAEEEEEEAE/EEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA", is_rev: true, mapq: 60 },
    ];

    /// Real-data provenance:
    /// Verbatim mutant reads from `C08-D3_AML_ITDpos_bwa_SRR15006376.cram` supporting the `213 bp`
    /// *FLT3*-ITD (`206 bp` dup `chr13:28033947..28034152` + `7 bp` spacer `"CGGGGGT"`) in `m0_itd_calr.json`.
    const SRR15006376_213BP_MUT_READS: &[VerbatimRead] = &[
        VerbatimRead { seq: b"CCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGCGGGGGTTTGCGTTCATCACTTTTCCAAAAGCACCTGATCCTAGTACCTTCCCTGCAAAGACAAATGGTGAGTACGTGCATTTTAAAGATTTTCCAATGGAAAAGA", qual: b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEE/EEEEEEEEEEEEEEEEAEEEEEEEEEAEEEEEEEEEEEEEEEEEEAEEEEEEAEEEEEEEEEEEEEEEEEEE<EEEAEEEEE/EAEEEAEEEEAEEEEEEEEEE", is_rev: false, mapq: 60 },
        VerbatimRead { seq: b"TCATATTCATATTCTCTGAAATCAACGTAGAAGCGGGGGTTTGCGTTCATCACTTTTCCAAAAGCACCTGATCCTAGTACCTTCCCTGCAAAGACAAATGGTGAGTACGTGCATTTTAAAGATTTTCCAATGGAAAAGAAATGCTGCAGA", qual: b"EEEEE<EEE<EAAEEEAEEEAEEEEEEEEEE<EE<EEEEEEAEEA//EEE<AEEEEE/EEEAEEEEEAEE/EEEEEAEEEEEEEEE/EEEEEEEEEEEEEEAEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEAEA6AAA", is_rev: true, mapq: 60 },
        VerbatimRead { seq: b"GAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGCGGGGGTTTGCGTTCATCACTTTTCCAAAAGCACCTGATCCTAGTACCTTC", qual: b"AAAAAEEEEEEEEEEEEEEEEE<EEEEEEEEEEEEEEEEEAAEEEEEEEEEAEEAEEEEEEEEEEEEEEEAEEAEEEAEEEEEEEEEEEEEEEEEEEEEEEAAEEEEEEEAEEAEAEAEAEEEEAEAEAEEEE</AEEEEEEEEEEEEE", is_rev: false, mapq: 60 },
        VerbatimRead { seq: b"CTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGCGGGGGTTTGCGTTCATCACTTTTCCAAAAGCACCTGATCCTAGTACCTTCCCTGCAAAGACAAATGGTGAGTACGTGCATTTTAAAGATTTT", qual: b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEE6EEE/EEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEAEEEEEEEEEEEEEEAEAEE/EEEEEEEEAAAEEEEEEEEEEEEEEEEEEEA<EAAEAEAE", is_rev: false, mapq: 60 },
        VerbatimRead { seq: b"CCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGCGGGGGTTTGCGTTCATCACTTTTCCAAAAGCACCTGATCCTAGTACCTTCCCTGCAAAGACAAATGGTGAGTACGTGCATTTTAAAGATTTTCCAATGGAAAAGAA", qual: b"AAAAAEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEE<EEAEEEEEEEEEEEEEEEEEE66EEAEEEEEEEEEEEEEEEEEEEEEEEEEEE//EEEEEEEEE<EEEEEEEAE<EEEEEE", is_rev: false, mapq: 60 },
        VerbatimRead { seq: b"CTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGCGGGGGTTTGCGTTCATCACTTTTCCAAAAGCACCTGATCCTAGTACCTTCCCTGCAAAGACAAATGGTGAGTACGTGCATTTTAAAGATTTT", qual: b"AAAAAEEEEEEEEEAEE/EEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEAEEEEEEEEE<EEEEAEEEEEEAEEEEAEEEEEEEEEAE<6EEEEEEEEEEEAAEEEAEAEE<EEEEE<EEEEEAAEEAAEEE", is_rev: false, mapq: 60 },
    ];

    /// Real-data provenance:
    /// Verbatim primary reads from `C06-D4_MPN_CALRpos_SRR30868984.cram` (`CALR` Type-1 `52 bp`
    /// deletion `chr19:12943751-12943802`, `c.1099_1150del`, `RL = 151`) in `m0_itd_calr.json`.
    const SRR30868984_CALR_52D_READS: &[VerbatimRead] = &[
        VerbatimRead { seq: b"GTGTGCTCTGCCTGCAGGCAGCAGAGAAACAAATGAAGGACAAACAGGACGAGGAGCAGAGGACAAGGAGGATGATGAGGACAAAGATGAGGATGAGGAGGATGAGGAGGACAAGGAGGAAGATGAGGAGGAAGATGTCCCCGGCCAGGC", qual: b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF", is_rev: false, mapq: 60 },
        VerbatimRead { seq: b"GTGTGCTCTGCCTGCAGGCAGCAGAGAAACAAATGAAGGACAAACAGGACGAGGAGCAGAGGACAAGGAGGATGATGAGGACAAAGATGAGGATGAGGAGGATGAGGAGGACAAGGAGGAAGATGAGGAGGAAGATGTCCCCGGCCAGGC", qual: b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFAFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF", is_rev: false, mapq: 60 },
        VerbatimRead { seq: b"GTGTGCTCTGCCTGCAGGCAGCAGAGAAACAAATGAAGGACAAACAGGACGAGGAGCAGAGGACAAGGAGGATGATGAGGACAAAGATGAGGATGAGGAGGATGAGGAGGACAAGGAGGAAGATGAGGAGGAAGATGTCCCCGGCCAGGC", qual: b"AFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFAFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF", is_rev: false, mapq: 60 },
        VerbatimRead { seq: b"GTGTGCTCTGCCTGCAGGCAGCAGAGAAACAAATGAAGGACAAACAGGACGAGGAGCAGAGGACAAGGAGGATGATGAGGACAAAGATGAGGATGAGGAGGATGAGGAGGACAAGGAGGAAGATGAGGAGGAAGATGTCCCCGGCCAGGC", qual: b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF6FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF", is_rev: false, mapq: 60 },
        VerbatimRead { seq: b"GTGTGCTCTGCCTGCAGGCAGCAGAGAAACAAATGAAGGACAAACAGGACGAGGAGCAGAGGACAAGGAGGATGATGAGGACAAAGATGAGGATGAGGAGGATGAGGAGGACAAGGAGGAAGATGAGGAGGAAGATGTCCCCGGCCAGGC", qual: b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF=FF=FFFF", is_rev: false, mapq: 60 },
        VerbatimRead { seq: b"GTGTGCTCTGCCTGCAGGCAGCAGAGAAACAAATGAAGGACAAACAGGACGAGGAGCAGAGGACAAGGAGGATGATGAGGACAAAGATGAGGATGAGGAGGATGAGGAGGACAAGGAGGAAGATGAGGAGGAAGATGTCCCCGGCCAGGG", qual: b"AFFFFFFFFFFFFFFFFFFFFFFFFFF=FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFAFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF", is_rev: false, mapq: 60 },
        VerbatimRead { seq: b"ATCACCTCTGACCATCCTTCCCATTCATCCTCCAGGTCAAGTCTGGCACCATCTTTGACAACTTCCTCATCACCAACGATGAGGCATACGCTGAGGAGTTTGGCAACGAGACGTGGGGCGTAACAAAGGTGAGGCCTGGTCCTGGTCCTGA", qual: b"=FF6FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF=", is_rev: false, mapq: 60 },
        VerbatimRead { seq: b"GCCTGCAGGCAGCAGAGAAACAAATGAAGGACAAACAGGACGAGGAGCAGAGGCTTAAGGAGGAGGAAGAAGACAAGAAACGCAAAGAGGAGGAGGAGGCAGAGGACAAGGAGGATGATGAGGACAAAGATGAGGATGAGGAGGATGAGGA", qual: b"FAFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFAFFFFFFFFFFFFFFFFFFFFFF6FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF", is_rev: false, mapq: 60 },
        VerbatimRead { seq: b"GCCTGCAGGCAGCAGAGAAACAAATGAAGGACAAACAGGACGAGGAGCAGAGGCTTAAGGAGGAGGAAGAAGACAAGAAACGCAAAGAGGAGGAGGAGGCAGAGGACAAGGAGGATGATGAGGACAAAGATGAGGATGAGGAGGATGAGGA", qual: b"AAFFFFFFFFFFFFFFFFFFFFFFFFFFFF6FFFFFFFF6FFFFFFFFFFFFFFAFFFFFFFFFFFFFFFFFFFFFFFF6FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFAFAFFFFFFFFFFFFFA", is_rev: false, mapq: 60 },
        VerbatimRead { seq: b"GCCTGCAGGCAGCAGAGAAACAAATGAAGGACAAACAGGACGAGGAGCAGAGGCTTAAGGAGGAGGAAGAAGACAAGAAACGCAAAGAGGAGGAGGAGGCAGAGGACAAGGAGGATGATGAGGACAAAGATGAGGATGAGGAGGATGAGGA", qual: b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF", is_rev: false, mapq: 60 },
    ];

    /// Real-data provenance:
    /// Verbatim primary reads from `C08-D3_AML_ITDpos_bwa_SRR15006418.cram` (`chr13:28034137 GAAA>G`,
    /// `-3 bp` deletion, `RL = 101`) in `m0_itd_calr.json`.
    const SRR15006418_DEL3_READS: &[VerbatimRead] = &[
        VerbatimRead { seq: b"AATGCTGCAGAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGTCAACGTAG", qual: b"EEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA", is_rev: true, mapq: 60 },
        VerbatimRead { seq: b"AATGCTGCAGAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGTCAACGTAG", qual: b"EEEEEA<AEEEE<AEAEEEEEEEE/EEEE6EEEEE<EEEEEEEEEEEEEEEEEEEAAEEEEEAEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEAAAAA", is_rev: true, mapq: 60 },
        VerbatimRead { seq: b"ATGCTGCAGAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGTCAACGTAGA", qual: b"AAAAAEEEEEEEEEEEEEAEEEEEEEEEEEEEEEAEEEEEEEEEEEEE<EEEEEEEAEAEEE<AAEEEEEEEEEEEEEEAEEEEEEEEEEEEEEAAEEEEE", is_rev: false, mapq: 60 },
        VerbatimRead { seq: b"TGCTGCAGAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGTCAACGTAGAA", qual: b"AAAAAEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEE", is_rev: false, mapq: 60 },
        VerbatimRead { seq: b"CCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTG", qual: b"AEEEEEEEEEEEEEEEEEEEE<EEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA", is_rev: true, mapq: 60 },
        VerbatimRead { seq: b"CCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTG", qual: b"EEEEEEEEAEEEEEAEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEAEEAEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA", is_rev: true, mapq: 60 },
    ];

    fn expected_flt3_itd_haplotype(dup_start1: u32, dup_end1: u32, spacer: &[u8]) -> Vec<u8> {
        let i_end = (dup_end1 - FLT3_START1.0 + 1) as usize;
        let i_start = (dup_start1 - FLT3_START1.0) as usize;
        let mut out = Vec::with_capacity(FLT3_REF_SEQ.len() + (i_end - i_start) + spacer.len());
        out.extend_from_slice(&FLT3_REF_SEQ[..i_end]);
        out.extend_from_slice(spacer);
        out.extend_from_slice(&FLT3_REF_SEQ[i_start..]);
        out
    }

    fn expected_deletion_haplotype(
        ref_seq: &[u8],
        ref_start1: Pos1,
        del_start1: u32,
        del_len: usize,
    ) -> Vec<u8> {
        let i_del = (del_start1 - ref_start1.0) as usize;
        let mut out = Vec::with_capacity(ref_seq.len() - del_len);
        out.extend_from_slice(&ref_seq[..i_del]);
        out.extend_from_slice(&ref_seq[i_del + del_len..]);
        out
    }

    fn to_tumor_reads(slice: &[VerbatimRead]) -> Vec<AsmRead<'static>> {
        slice.iter().copied().map(VerbatimRead::as_tumor).collect()
    }

    /// Real-data provenance:
    /// Blindly reconstructs ALL 5 previously missed `C08-D3` AML *FLT3*-ITDs (`57 bp`, `69 bp`,
    /// `75 bp`, `126 bp`, `213 bp`) and `C06-D4` MPN *CALR* Type-1 `52 bp` deletion from verbatim
    /// `m0_itd_calr.json` CRAM reads, verifying Rank #1 (`contigs[0]`) exact sequence match,
    /// adaptive `k` selection (`RL <= 125` vs `RL > 125`), and 1-based anchor coordinates.
    #[test]
    fn blind_reconstructs_all_five_c08_d3_missed_itds_and_c06_d4_calr_52d_at_rank_one() {
        let cfg = SvAssemblerConfig::default();
        assert_eq!(cfg.min_base_q, DEFAULT_MIN_BASE_Q);
        assert_eq!(cfg.min_base_q, 10);
        assert_eq!(cfg.max_edge_visits, MAX_EDGE_VISITS);

        // 1. SRR15006484: 57 bp FLT3-ITD (RL=120 -> short-read ladder [31, 45, 55])
        let reads_57 = to_tumor_reads(SRR15006484_57BP_READS);
        assert!(median_read_length(&reads_57) <= 125);
        let contigs_57 =
            assemble_local_contigs(FLT3_REF_SEQ, FLT3_START1, &reads_57, &cfg).unwrap();
        let exp_57 = expected_flt3_itd_haplotype(28_034_126, 28_034_182, b"");
        assert!(!contigs_57.is_empty(), "57 bp ITD must assemble");
        assert_eq!(contigs_57[0].seq, exp_57);
        assert_eq!(contigs_57[0].seq.len(), FLT3_REF_SEQ.len() + 57);
        assert_eq!(contigs_57[0].min_edge_support, 6);
        assert_eq!(contigs_57[0].tumor_support, 6);
        assert_eq!(contigs_57[0].normal_support, 0);
        assert_eq!(contigs_57[0].ref_anchor_left, FLT3_START1);
        assert_eq!(contigs_57[0].ref_anchor_right, FLT3_END1);

        // 2. SRR15006504: 69 bp FLT3-ITD (67 bp dup + "GG", RL=150 -> [31, 55, 75, 95])
        let reads_69 = to_tumor_reads(SRR15006504_69BP_READS);
        assert!(median_read_length(&reads_69) > 125);
        let contigs_69 =
            assemble_local_contigs(FLT3_REF_SEQ, FLT3_START1, &reads_69, &cfg).unwrap();
        let exp_69 = expected_flt3_itd_haplotype(28_034_116, 28_034_182, b"GG");
        assert!(!contigs_69.is_empty(), "69 bp ITD must assemble");
        assert_eq!(contigs_69[0].seq, exp_69);
        assert_eq!(contigs_69[0].seq.len(), FLT3_REF_SEQ.len() + 69);
        assert_eq!(contigs_69[0].k_used, 31);
        assert_eq!(contigs_69[0].min_edge_support, 6);
        assert_eq!(contigs_69[0].ref_anchor_left, FLT3_START1);
        assert_eq!(contigs_69[0].ref_anchor_right, FLT3_END1);

        // 3. SRR15006376: 75 bp FLT3-ITD (72 bp dup + "CAT", RL=150 -> [31, 55, 75, 95])
        let mut reads_75 = to_tumor_reads(SRR15006376_75BP_MUT_READS);
        reads_75.extend(to_tumor_reads(SRR15006376_WT_READS));
        let contigs_75 =
            assemble_local_contigs(FLT3_REF_SEQ, FLT3_START1, &reads_75, &cfg).unwrap();
        let exp_75 = expected_flt3_itd_haplotype(28_034_082, 28_034_153, b"CAT");
        assert!(!contigs_75.is_empty(), "75 bp ITD must assemble");
        assert_eq!(contigs_75[0].seq, exp_75);
        assert_eq!(contigs_75[0].seq.len(), FLT3_REF_SEQ.len() + 75);
        assert_eq!(contigs_75[0].min_edge_support, 6);

        // 4. SRR15006376: 126 bp FLT3-ITD (125 bp dup + "G", RL=150 -> requires k=31 retained!)
        let mut reads_126 = to_tumor_reads(SRR15006376_126BP_MUT_READS);
        reads_126.extend(to_tumor_reads(SRR15006376_WT_READS));
        let contigs_126 =
            assemble_local_contigs(FLT3_REF_SEQ, FLT3_START1, &reads_126, &cfg).unwrap();
        let exp_126 = expected_flt3_itd_haplotype(28_034_055, 28_034_179, b"G");
        assert!(!contigs_126.is_empty(), "126 bp ITD must assemble via k=31");
        assert_eq!(contigs_126[0].seq, exp_126);
        assert_eq!(contigs_126[0].seq.len(), FLT3_REF_SEQ.len() + 126);
        assert_eq!(contigs_126[0].k_used, 31);
        assert_eq!(contigs_126[0].min_edge_support, 3);

        // 5. SRR15006376: 213 bp FLT3-ITD (206 bp dup + "CGGGGGT", RL=150, zero OEA reads needed)
        let mut reads_213 = to_tumor_reads(SRR15006376_213BP_MUT_READS);
        reads_213.extend(to_tumor_reads(SRR15006376_WT_READS));
        let contigs_213 =
            assemble_local_contigs(FLT3_REF_SEQ, FLT3_START1, &reads_213, &cfg).unwrap();
        let exp_213 = expected_flt3_itd_haplotype(28_033_947, 28_034_152, b"CGGGGGT");
        assert!(!contigs_213.is_empty(), "213 bp ITD must assemble");
        assert_eq!(contigs_213[0].seq, exp_213);
        assert_eq!(contigs_213[0].seq.len(), FLT3_REF_SEQ.len() + 213);
        assert_eq!(contigs_213[0].min_edge_support, 6);

        // 6. C06-D4 SRR30868984: CALR Type-1 52 bp deletion (chr19:12943751-12943802, RL=151)
        let reads_calr = to_tumor_reads(SRR30868984_CALR_52D_READS);
        assert!(median_read_length(&reads_calr) > 125);
        let contigs_calr =
            assemble_local_contigs(CALR_REF_SEQ, CALR_START1, &reads_calr, &cfg).unwrap();
        let exp_calr = expected_deletion_haplotype(CALR_REF_SEQ, CALR_START1, 12_943_751, 52);
        assert!(!contigs_calr.is_empty(), "CALR 52D must assemble");
        assert_eq!(contigs_calr[0].seq, exp_calr);
        assert_eq!(contigs_calr[0].seq.len(), CALR_REF_SEQ.len() - 52);
        assert_eq!(contigs_calr[0].k_used, 55);
        assert_eq!(contigs_calr[0].min_edge_support, 6);
        assert_eq!(contigs_calr[0].ref_anchor_left, CALR_START1);
        assert_eq!(contigs_calr[0].ref_anchor_right, CALR_END1);
    }

    /// Real-data provenance:
    /// Pools all three co-occurring subclonal *FLT3*-ITDs from `C08-D3 SRR15006376` (`75 bp`,
    /// `126 bp`, and `213 bp`) into a single multi-`k` graph, proving that read-threaded
    /// bounded-multiplicity cycle traversal reconstructs all 3 subclones while emitting zero
    /// false trans-chimeric double-cycle contigs (`+288`, `+339`, `+201`), and is invariant to
    /// read arrival order.
    #[test]
    fn pooled_srr15006376_three_subclonal_itds_reconstruct_without_chimeric_double_cycles() {
        let cfg = SvAssemblerConfig::default();
        let mut pooled: Vec<AsmRead<'static>> = Vec::new();
        pooled.extend(to_tumor_reads(SRR15006376_75BP_MUT_READS));
        pooled.extend(to_tumor_reads(SRR15006376_126BP_MUT_READS));
        pooled.extend(to_tumor_reads(SRR15006376_213BP_MUT_READS));
        pooled.extend(to_tumor_reads(SRR15006376_WT_READS));

        let contigs = assemble_local_contigs(FLT3_REF_SEQ, FLT3_START1, &pooled, &cfg).unwrap();
        assert_eq!(
            contigs.len(),
            3,
            "must emit exactly the 3 real subclones without trans-chimeric multi-cycles"
        );

        let exp_75 = expected_flt3_itd_haplotype(28_034_082, 28_034_153, b"CAT");
        let exp_126 = expected_flt3_itd_haplotype(28_034_055, 28_034_179, b"G");
        let exp_213 = expected_flt3_itd_haplotype(28_033_947, 28_034_152, b"CGGGGGT");
        assert!(contigs.iter().any(|c| c.seq == exp_75));
        assert!(contigs.iter().any(|c| c.seq == exp_126));
        assert!(contigs.iter().any(|c| c.seq == exp_213));

        // Arrival-order determinism: reversing read stream yields byte-identical output.
        let mut reversed = pooled.clone();
        reversed.reverse();
        let contigs_rev =
            assemble_local_contigs(FLT3_REF_SEQ, FLT3_START1, &reversed, &cfg).unwrap();
        assert_eq!(contigs, contigs_rev);
    }

    /// Real-data provenance:
    /// Directly proves all 4 M0 empirical calibration invariants on verbatim `C08-D3` reads:
    /// 1. Dropping `k = 31` (`k >= 55` only) loses `SRR15006376` `126 bp` (`RL = 150`);
    /// 2. Raising `min_base_q` to `15` masks Illumina `Q = 14` (`'/'`) bases and loses `69/75/126 bp`;
    /// 3. Acyclic `max_edge_visits = 1` fails `0/5` on all tandem ITDs at `k = 31`;
    /// 4. Deep `10,000x` wildtype reference coverage (`3 / 10,000 = 0.03%` outgoing ratio at the
    ///    reference spine node) never prunes the `3`-read `126 bp` subclone, while `< 10%` error
    ///    branches off a **non-reference** node (`SRR15006376.1974693` vs `25x` `SRR15006376.920834`)
    ///    are pruned cleanly.
    #[test]
    fn enforces_all_four_m0_empirical_invariants_on_real_c08_d3_reads() {
        let default_cfg = SvAssemblerConfig::default();

        // Invariant 1: 126 bp ITD (RL=150) succeeds at k=31, fails if k=31 were omitted (k=55/75/95).
        let mut reads_126 = to_tumor_reads(SRR15006376_126BP_MUT_READS);
        reads_126.extend(to_tumor_reads(SRR15006376_WT_READS));
        assert!(!assemble_local_contigs_at_k(
            FLT3_REF_SEQ,
            FLT3_START1,
            &reads_126,
            31,
            &default_cfg
        )
        .unwrap()
        .is_empty());
        for k_high in [55, 75, 95] {
            assert!(
                assemble_local_contigs_at_k(
                    FLT3_REF_SEQ,
                    FLT3_START1,
                    &reads_126,
                    k_high,
                    &default_cfg
                )
                .unwrap()
                .is_empty(),
                "126 bp ITD vanishes at k={k_high} without k=31"
            );
        }

        // Invariant 2: min_base_q = 15 shatters Q=14 junction spans on 69 bp, 75 bp, and 126 bp ITDs,
        // whereas DEFAULT_MIN_BASE_Q = 10 recovers all three (and both Raw & empty QUAL=* work).
        let q15_cfg = SvAssemblerConfig {
            min_base_q: 15,
            ..default_cfg
        };
        let reads_69 = to_tumor_reads(SRR15006504_69BP_READS);
        let mut reads_75 = to_tumor_reads(SRR15006376_75BP_MUT_READS);
        reads_75.extend(to_tumor_reads(SRR15006376_WT_READS));
        assert!(
            assemble_local_contigs(FLT3_REF_SEQ, FLT3_START1, &reads_69, &q15_cfg)
                .unwrap()
                .is_empty()
        );
        assert!(
            assemble_local_contigs(FLT3_REF_SEQ, FLT3_START1, &reads_75, &q15_cfg)
                .unwrap()
                .is_empty()
        );
        assert!(
            assemble_local_contigs(FLT3_REF_SEQ, FLT3_START1, &reads_126, &q15_cfg)
                .unwrap()
                .is_empty()
        );

        // Verify QualSlice::Raw and missing QUAL=* (QualSlice::Raw(&[])) produce identical contigs.
        let decoded_quals: Vec<Vec<u8>> = SRR15006504_69BP_READS
            .iter()
            .map(|r| decode_phred33(r.qual))
            .collect();
        let raw_reads_69: Vec<AsmRead<'_>> = SRR15006504_69BP_READS
            .iter()
            .zip(decoded_quals.iter())
            .map(|(r, q)| AsmRead::tumor(r.seq, QualSlice::Raw(q)))
            .collect();
        let star_reads_69: Vec<AsmRead<'_>> = SRR15006504_69BP_READS
            .iter()
            .map(|r| AsmRead::tumor(r.seq, QualSlice::Raw(&[])))
            .collect();
        let exp_69 = expected_flt3_itd_haplotype(28_034_116, 28_034_182, b"GG");
        assert_eq!(
            assemble_local_contigs(FLT3_REF_SEQ, FLT3_START1, &raw_reads_69, &default_cfg).unwrap()
                [0]
            .seq,
            exp_69
        );
        assert_eq!(
            assemble_local_contigs(FLT3_REF_SEQ, FLT3_START1, &star_reads_69, &default_cfg)
                .unwrap()[0]
                .seq,
            exp_69
        );

        // Invariant 3: Acyclic DAG (max_edge_visits = 1) fails 0/5 on all missed ITDs at k = 31.
        let dag_cfg = SvAssemblerConfig {
            max_edge_visits: 1,
            ..default_cfg
        };
        let reads_57 = to_tumor_reads(SRR15006484_57BP_READS);
        let mut reads_213 = to_tumor_reads(SRR15006376_213BP_MUT_READS);
        reads_213.extend(to_tumor_reads(SRR15006376_WT_READS));
        for (label, set) in [
            ("57bp", &reads_57),
            ("69bp", &reads_69),
            ("75bp", &reads_75),
            ("126bp", &reads_126),
            ("213bp", &reads_213),
        ] {
            assert!(
                assemble_local_contigs_at_k(FLT3_REF_SEQ, FLT3_START1, set, 31, &dag_cfg)
                    .unwrap()
                    .is_empty(),
                "acyclic DAG must fail at k=31 for {label}"
            );
        }

        // Invariant 4a: 10,000x wildtype depth across the FLT3 reference departure node
        // (`chr13:28034081..28034181` from `SRR15006418` WT anchor read) -> 3 / 10,000 = 0.03%
        // outgoing ratio at the reference node MUST NOT prune the 3x 126 bp ITD!
        let wt_spanning_read = SRR15006418_DEL3_READS[4].as_tumor();
        let mut ultra_deep_126 = Vec::with_capacity(10_010);
        for _ in 0..10_000 {
            ultra_deep_126.push(wt_spanning_read);
        }
        ultra_deep_126.extend_from_slice(&reads_126);
        let deep_contigs =
            assemble_local_contigs(FLT3_REF_SEQ, FLT3_START1, &ultra_deep_126, &default_cfg)
                .unwrap();
        let exp_126 = expected_flt3_itd_haplotype(28_034_055, 28_034_179, b"G");
        assert!(
            !deep_contigs.is_empty() && deep_contigs[0].seq == exp_126,
            "0.03% subclonal ITD branching off 10,000x ref spine must never be ratio-pruned"
        );

        // Invariant 4b: Non-reference branch ratio pruning (`< 10%` of sibling max) prunes 2x
        // real error branch (`SRR15006376.1974693`, `'T'`) against 25x clean sibling
        // (`SRR15006376.920834`, `'A'`) off non-ref 30-mer `TAAATGCTGCAGAAACATTTGGCACATTCC`.
        let mut nonref_branch_reads = Vec::new();
        for _ in 0..25 {
            nonref_branch_reads.push(SRR15006376_75BP_MUT_READS[4].as_tumor());
            nonref_branch_reads.push(SRR15006376_75BP_MUT_READS[3].as_tumor());
        }
        for _ in 0..2 {
            nonref_branch_reads.push(SRR15006376_75BP_MUT_READS[2].as_tumor());
        }
        let pruned_75 = assemble_local_contigs(
            FLT3_REF_SEQ,
            FLT3_START1,
            &nonref_branch_reads,
            &default_cfg,
        )
        .unwrap();
        let exp_75 = expected_flt3_itd_haplotype(28_034_082, 28_034_153, b"CAT");
        assert_eq!(pruned_75.len(), 1);
        assert_eq!(pruned_75[0].seq, exp_75);
    }

    /// Real-data provenance:
    /// Verifies zero false alternative contigs on pure wildtype control reads across both
    /// `C08-D3` *FLT3* (`SRR15006484`, `SRR15006504`, `SRR15006376`, `SRR15006418`) and
    /// `C06-D4` *CALR* (`SRR30868984`) windows, as well as single-read (`1x < min_edge_support`)
    /// noise suppression and dead-end non-ref tip fast-return after Step 4.
    #[test]
    fn emits_zero_false_alt_contigs_on_wildtype_controls_and_singletons() {
        let cfg = SvAssemblerConfig::default();

        let mut flt3_wt: Vec<AsmRead<'static>> = Vec::new();
        flt3_wt.extend(to_tumor_reads(&SRR15006484_57BP_READS[6..]));
        flt3_wt.extend(to_tumor_reads(&SRR15006504_69BP_READS[6..]));
        flt3_wt.extend(to_tumor_reads(SRR15006376_WT_READS));
        flt3_wt.extend(to_tumor_reads(&SRR15006418_DEL3_READS[4..]));
        // Also add singletons (`1x` each < `min_edge_support = 2`) that do not overlap each other's junction.
        let mut flt3_wt_plus_singleton = flt3_wt.clone();
        flt3_wt_plus_singleton.push(SRR15006484_57BP_READS[0].as_tumor());
        assert!(
            assemble_local_contigs(FLT3_REF_SEQ, FLT3_START1, &flt3_wt, &cfg)
                .unwrap()
                .is_empty()
        );
        assert!(
            assemble_local_contigs(FLT3_REF_SEQ, FLT3_START1, &flt3_wt_plus_singleton, &cfg)
                .unwrap()
                .is_empty()
        );

        // `2x` overhanging 5'-upstream tip (`SRR15006484_57BP_READS[6]` overlaps `FLT3_REF_SEQ` left edge
        // with real upstream GRCh38 bases outside `[FLT3_START1..=FLT3_END1]`): passes Step 2 (`>= 2x`),
        // is pruned as a dead-end tip in Step 3, and triggers Step 4 `!any(has_nonref)` wildtype fast-return!
        let dead_end_tip_reads = vec![
            SRR15006484_57BP_READS[6].as_tumor(),
            SRR15006484_57BP_READS[6].as_tumor(),
        ];
        assert!(
            assemble_local_contigs(FLT3_REF_SEQ, FLT3_START1, &dead_end_tip_reads, &cfg)
                .unwrap()
                .is_empty()
        );

        let calr_wt = to_tumor_reads(&SRR30868984_CALR_52D_READS[6..]);
        assert!(
            assemble_local_contigs(CALR_REF_SEQ, CALR_START1, &calr_wt, &cfg)
                .unwrap()
                .is_empty()
        );
    }

    /// Real-data provenance:
    /// Exercises `Lancet`-style colored De Bruijn graph tumor/normal counter separation on
    /// paired Tumor/Normal cohorts built from verbatim `C08-D3` *FLT3* reads:
    /// - Somatic-only `57 bp` ITD (`tumor_support = 6, normal_support = 0, min_edge_support = 6`);
    /// - Shared germline `213 bp` allele (`tumor_support = 6, normal_support = 6, min_edge_support = 12`);
    /// - Normal-only `69 bp` allele (`tumor_support = 0, normal_support = 6, min_edge_support = 6`).
    ///
    /// Also verifies unmapped `-`-strand placed OEA mate auto-orientation (`reverse_complement` of
    /// verbatim `SRR30868984` *CALR* `52D` reads with `is_placed_oea = true`) and `SRR15006418`
    /// `-3 bp` deletion at `k = 10`.
    #[test]
    fn separates_tumor_and_normal_colors_and_orients_reverse_oea_mates() {
        let cfg = SvAssemblerConfig::default();
        let mut paired_reads: Vec<AsmRead<'static>> = Vec::new();

        // Tumor-only somatic 57 bp ITD (6 tumor, 0 normal)
        for r in &SRR15006484_57BP_READS[..6] {
            paired_reads.push(r.as_tumor());
        }
        // Shared germline 213 bp ITD (6 tumor + 6 normal = 12 total)
        for r in SRR15006376_213BP_MUT_READS {
            paired_reads.push(r.as_tumor());
            paired_reads.push(r.as_normal());
        }
        // Normal-only 69 bp allele (0 tumor, 6 normal)
        for r in &SRR15006504_69BP_READS[..6] {
            paired_reads.push(r.as_normal());
        }
        // Shared WT background
        for r in SRR15006376_WT_READS {
            paired_reads.push(r.as_tumor());
            paired_reads.push(r.as_normal());
        }

        let contigs =
            assemble_local_contigs(FLT3_REF_SEQ, FLT3_START1, &paired_reads, &cfg).unwrap();
        assert_eq!(contigs.len(), 3);

        let exp_57 = expected_flt3_itd_haplotype(28_034_126, 28_034_182, b"");
        let exp_213 = expected_flt3_itd_haplotype(28_033_947, 28_034_152, b"CGGGGGT");
        let exp_69 = expected_flt3_itd_haplotype(28_034_116, 28_034_182, b"GG");

        let c_shared = contigs.iter().find(|c| c.seq == exp_213).unwrap();
        assert_eq!(c_shared.min_edge_support, 12);
        assert_eq!(c_shared.tumor_support, 6);
        assert_eq!(c_shared.normal_support, 6);

        let c_somatic = contigs.iter().find(|c| c.seq == exp_57).unwrap();
        assert_eq!(c_somatic.min_edge_support, 6);
        assert_eq!(c_somatic.tumor_support, 6);
        assert_eq!(c_somatic.normal_support, 0);

        let c_normal = contigs.iter().find(|c| c.seq == exp_69).unwrap();
        assert_eq!(c_normal.min_edge_support, 6);
        assert_eq!(c_normal.tumor_support, 0);
        assert_eq!(c_normal.normal_support, 6);

        // Somatic tumor-supported contig outranks equal-support normal-only contig in deterministic order.
        let idx_somatic = contigs.iter().position(|c| c.seq == exp_57).unwrap();
        let idx_normal = contigs.iter().position(|c| c.seq == exp_69).unwrap();
        assert!(idx_somatic < idx_normal);

        // Unmapped `-`-strand placed OEA mates (`is_placed_oea = true`, reverse-complemented SEQ +
        // reversed QUAL, mixing tumor_oea + normal_oea) auto-orient onto `+` CALR reference spine.
        let mut oea_seqs: Vec<Vec<u8>> = Vec::new();
        let mut oea_quals: Vec<Vec<u8>> = Vec::new();
        for r in &SRR30868984_CALR_52D_READS[..6] {
            let mut rc = r.seq.to_vec();
            reverse_complement(&mut rc);
            let mut rq = r.qual.to_vec();
            rq.reverse();
            oea_seqs.push(rc);
            oea_quals.push(rq);
        }
        let oea_reads: Vec<AsmRead<'_>> = oea_seqs
            .iter()
            .zip(oea_quals.iter())
            .enumerate()
            .map(|(i, (s, q))| {
                if i < 4 {
                    AsmRead::tumor_oea(s, QualSlice::Phred33(q))
                } else {
                    AsmRead::normal_oea(s, QualSlice::Phred33(q))
                }
            })
            .collect();
        let oea_contigs =
            assemble_local_contigs(CALR_REF_SEQ, CALR_START1, &oea_reads, &cfg).unwrap();
        let exp_calr = expected_deletion_haplotype(CALR_REF_SEQ, CALR_START1, 12_943_751, 52);
        assert_eq!(oea_contigs.len(), 1);
        assert_eq!(oea_contigs[0].seq, exp_calr);
        assert_eq!(oea_contigs[0].tumor_support, 4);
        assert_eq!(oea_contigs[0].normal_support, 2);

        // Explicit small-k (`k = 10`) reconstruction of `SRR15006418` `GAAA>G` (`-3 bp` deletion).
        let del3_reads = to_tumor_reads(SRR15006418_DEL3_READS);
        let del3_contigs =
            assemble_local_contigs_at_k(FLT3_DEL3_REF_SEQ, FLT3_DEL3_START1, &del3_reads, 10, &cfg)
                .unwrap();
        let exp_del3 =
            expected_deletion_haplotype(FLT3_DEL3_REF_SEQ, FLT3_DEL3_START1, 28_034_138, 3);
        assert!(!del3_contigs.is_empty());
        assert_eq!(del3_contigs[0].seq, exp_del3);
    }

    /// Real-data provenance:
    /// Verifies enforcement of [`MAX_GRAPH_KMERS`] (`65,536`), [`MAX_CANDIDATE_PATHS`] (`32`),
    /// [`MAX_CONTIG_LEN`] (`4,096`), [`MAX_EDGE_VISITS`] (`2`), `N`-flanked reference windows,
    /// and `u32` coordinate overflow guards using verbatim `C08-D3` *FLT3* sequences and reads.
    #[test]
    fn enforces_max_graph_kmers_candidate_paths_contig_len_and_boundary_guards() {
        assert_eq!(MAX_GRAPH_KMERS, 65_536);
        assert_eq!(HARD_MAX_GRAPH_KMERS, 65_536);
        assert_eq!(MAX_CANDIDATE_PATHS, 32);
        assert_eq!(HARD_MAX_CANDIDATE_PATHS, 32);
        assert_eq!(MAX_CONTIG_LEN, 4_096);
        assert_eq!(HARD_MAX_CONTIG_LEN, 4_096);
        assert_eq!(MAX_EDGE_VISITS, 2);
        assert_eq!(HARD_MAX_EDGE_VISITS, 4);

        // Pool all 5 real C08-D3 FLT3-ITD alleles (`57/69/75/126/213 bp`) simultaneously!
        let mut all_five_reads: Vec<AsmRead<'static>> = Vec::new();
        all_five_reads.extend(to_tumor_reads(&SRR15006484_57BP_READS[..6]));
        all_five_reads.extend(to_tumor_reads(&SRR15006504_69BP_READS[..6]));
        all_five_reads.extend(to_tumor_reads(SRR15006376_75BP_MUT_READS));
        all_five_reads.extend(to_tumor_reads(SRR15006376_126BP_MUT_READS));
        all_five_reads.extend(to_tumor_reads(SRR15006376_213BP_MUT_READS));
        all_five_reads.extend(to_tumor_reads(SRR15006376_WT_READS));

        let default_cfg = SvAssemblerConfig::default();
        let all_five =
            assemble_local_contigs(FLT3_REF_SEQ, FLT3_START1, &all_five_reads, &default_cfg)
                .unwrap();
        assert_eq!(
            all_five.len(),
            5,
            "all 5 clinical ITDs must assemble together"
        );

        // 1. MAX_CANDIDATE_PATHS cap: setting max_candidate_paths = 2 truncates cleanly to top 2.
        let cap2_cfg = SvAssemblerConfig {
            max_candidate_paths: 2,
            ..default_cfg
        };
        let top2 =
            assemble_local_contigs(FLT3_REF_SEQ, FLT3_START1, &all_five_reads, &cap2_cfg).unwrap();
        assert_eq!(top2.len(), 2);
        assert_eq!(
            assemble_local_contigs_at_k(FLT3_REF_SEQ, FLT3_START1, &all_five_reads, 31, &cap2_cfg)
                .unwrap()
                .len(),
            2
        );

        // 2. MAX_CONTIG_LEN cap: on 468 bp FLT3 window, contig lengths are 525, 537, 543, 594, 681 bp.
        //    Setting max_contig_len = 550 drops 594 bp (126bp ITD) and 681 bp (213bp ITD) without
        //    prefix-truncating them, retaining only the 3 contigs <= 550 bp.
        let len550_cfg = SvAssemblerConfig {
            max_contig_len: 550,
            ..default_cfg
        };
        let under_550 =
            assemble_local_contigs(FLT3_REF_SEQ, FLT3_START1, &all_five_reads, &len550_cfg)
                .unwrap();
        assert_eq!(under_550.len(), 3);
        assert!(under_550.iter().all(|c| c.seq.len() <= 550));

        // Periodic reference lacking distinct unique `(k-1)`-mers or `max_contig_len < k - 1`
        // bails out cleanly with `Ok(Vec::new())`.
        let periodic_ref: Vec<u8> = FLT3_REF_SEQ
            .iter()
            .copied()
            .cycle()
            .take(MAX_CONTIG_LEN + 200)
            .collect();
        assert!(
            assemble_local_contigs(&periodic_ref, FLT3_START1, &all_five_reads, &default_cfg)
                .unwrap()
                .is_empty()
        );
        let tiny_contig_cfg = SvAssemblerConfig {
            max_contig_len: 20,
            ..default_cfg
        };
        assert!(assemble_local_contigs(
            FLT3_REF_SEQ,
            FLT3_START1,
            &all_five_reads,
            &tiny_contig_cfg
        )
        .unwrap()
        .is_empty());

        // 3. MAX_GRAPH_KMERS cap: 468 bp FLT3 spine alone has 438 31-mers; capping at 100 (during
        //    spine seeding) or 450 (during read ingestion) bails out cleanly with 0 contigs and
        //    is 100% arrival-order deterministic.
        let cap100_cfg = SvAssemblerConfig {
            max_graph_kmers: 100,
            ..default_cfg
        };
        let cap450_cfg = SvAssemblerConfig {
            max_graph_kmers: 450,
            ..default_cfg
        };
        assert!(
            assemble_local_contigs(FLT3_REF_SEQ, FLT3_START1, &all_five_reads, &cap100_cfg)
                .unwrap()
                .is_empty()
        );
        assert!(
            assemble_local_contigs(FLT3_REF_SEQ, FLT3_START1, &all_five_reads, &cap450_cfg)
                .unwrap()
                .is_empty()
        );

        // 4. Reference window flanked/split by `'N'` bases adjusts `ref_anchor_left` and
        //    `ref_anchor_right` to the exact longest contiguous ACGT segment.
        let mut n_flanked_ref = Vec::with_capacity(FLT3_REF_SEQ.len() + 25);
        n_flanked_ref.extend_from_slice(&FLT3_REF_SEQ[..10]);
        n_flanked_ref.extend_from_slice(b"NNNNN");
        n_flanked_ref.extend_from_slice(FLT3_REF_SEQ);
        n_flanked_ref.extend_from_slice(b"NNNNNNNNNN");
        let n_start = Pos1(FLT3_START1.0 - 15);
        let reads_69 = to_tumor_reads(SRR15006504_69BP_READS);
        let n_contigs =
            assemble_local_contigs(&n_flanked_ref, n_start, &reads_69, &default_cfg).unwrap();
        assert_eq!(n_contigs.len(), 1);
        assert_eq!(n_contigs[0].ref_anchor_left, FLT3_START1);
        assert_eq!(n_contigs[0].ref_anchor_right, FLT3_END1);

        // 5. Degenerate / boundary inputs: empty reads, empty sequences, Pos1(0),
        //    u32 coordinate overflow, all-N reference, and odd/even median_read_length.
        assert_eq!(median_read_length(&[]), 0);
        assert!(
            assemble_local_contigs(FLT3_REF_SEQ, FLT3_START1, &[], &default_cfg)
                .unwrap()
                .is_empty()
        );
        assert!(
            assemble_local_contigs_at_k(FLT3_REF_SEQ, FLT3_START1, &[], 31, &default_cfg)
                .unwrap()
                .is_empty()
        );
        let empty_seq_read = [AsmRead::tumor(b"", QualSlice::Raw(&[]))];
        assert_eq!(median_read_length(&empty_seq_read), 0);
        assert!(
            assemble_local_contigs(FLT3_REF_SEQ, FLT3_START1, &empty_seq_read, &default_cfg)
                .unwrap()
                .is_empty()
        );
        let odd_reads = &reads_69[..3];
        assert_eq!(median_read_length(odd_reads), 150);
        assert!(
            assemble_local_contigs_at_k(FLT3_REF_SEQ, Pos1(0), &reads_69, 31, &default_cfg)
                .unwrap()
                .is_empty()
        );
        assert!(assemble_local_contigs_at_k(
            FLT3_REF_SEQ,
            Pos1(u32::MAX - 10),
            &reads_69,
            31,
            &default_cfg
        )
        .unwrap()
        .is_empty());
        assert!(assemble_local_contigs_at_k(
            b"NNNNNNNNNN",
            FLT3_START1,
            &reads_69,
            5,
            &default_cfg
        )
        .unwrap()
        .is_empty());
    }

    /// Real-data provenance:
    /// Exercises [`SvAssemblerConfig::validate`] and `k` order validation on `FLT3_REF_SEQ`
    /// (`chr13:28033853-28034320`, `GRCh38.d1.vd1.fa`) and verbatim `SRR15006504` reads.
    #[test]
    fn validates_sv_assembler_config_and_k_bounds() {
        let base = DEFAULT_SV_ASSEMBLER_CONFIG;
        assert_eq!(SvAssemblerConfig::default(), base);
        assert!(base.validate().is_ok());

        // Valid boundary values (`max_edge_visits = 4`, `nonref_branch_prune_ratio = 0.0` / `0.99`).
        assert!(SvAssemblerConfig {
            min_edge_support: 1,
            max_edge_visits: HARD_MAX_EDGE_VISITS,
            nonref_branch_prune_ratio: 0.0,
            ..base
        }
        .validate()
        .is_ok());
        assert!(SvAssemblerConfig {
            nonref_branch_prune_ratio: 0.99,
            ..base
        }
        .validate()
        .is_ok());

        // Invalid configurations rejected with `VardictError::Parse`.
        let bad_configs = [
            SvAssemblerConfig {
                min_edge_support: 0,
                ..base
            },
            SvAssemblerConfig {
                max_edge_visits: 0,
                ..base
            },
            SvAssemblerConfig {
                max_edge_visits: HARD_MAX_EDGE_VISITS + 1,
                ..base
            },
            SvAssemblerConfig {
                nonref_branch_prune_ratio: -0.01,
                ..base
            },
            SvAssemblerConfig {
                nonref_branch_prune_ratio: 1.0,
                ..base
            },
            SvAssemblerConfig {
                nonref_branch_prune_ratio: 1.5,
                ..base
            },
            SvAssemblerConfig {
                nonref_branch_prune_ratio: f64::NAN,
                ..base
            },
            SvAssemblerConfig {
                nonref_branch_prune_ratio: f64::INFINITY,
                ..base
            },
            SvAssemblerConfig {
                nonref_branch_prune_ratio: f64::NEG_INFINITY,
                ..base
            },
            SvAssemblerConfig {
                max_graph_kmers: 0,
                ..base
            },
            SvAssemblerConfig {
                max_graph_kmers: HARD_MAX_GRAPH_KMERS + 1,
                ..base
            },
            SvAssemblerConfig {
                max_candidate_paths: 0,
                ..base
            },
            SvAssemblerConfig {
                max_candidate_paths: HARD_MAX_CANDIDATE_PATHS + 1,
                ..base
            },
            SvAssemblerConfig {
                max_contig_len: 0,
                ..base
            },
            SvAssemblerConfig {
                max_contig_len: HARD_MAX_CONTIG_LEN + 1,
                ..base
            },
        ];

        let reads_69 = to_tumor_reads(SRR15006504_69BP_READS);
        for bad in &bad_configs {
            assert!(
                matches!(bad.validate(), Err(VardictError::Parse(_))),
                "expected Parse error for {bad:?}"
            );
            assert!(matches!(
                assemble_local_contigs(FLT3_REF_SEQ, FLT3_START1, &reads_69, bad),
                Err(VardictError::Parse(_))
            ));
            assert!(matches!(
                assemble_local_contigs_at_k(FLT3_REF_SEQ, FLT3_START1, &reads_69, 31, bad),
                Err(VardictError::Parse(_))
            ));
        }

        // Invalid explicit `k` orders (`0`, `1`, `MAX_KMER_LEN + 1 = 96`) return `VardictError::Parse`.
        for bad_k in [0, 1, MAX_KMER_LEN + 1] {
            assert!(matches!(
                assemble_local_contigs_at_k(FLT3_REF_SEQ, FLT3_START1, &reads_69, bad_k, &base),
                Err(VardictError::Parse(_))
            ));
        }
    }

    /// Real-data provenance:
    /// `CALR_REF_SEQ` (`chr19:12943650-12943938`, `289 bp`, `GRCh38.d1.vd1.fa` *CALR* exon 9)
    /// and verbatim Phred+33 quality string from `SRR30868984_CALR_52D_READS[0]`.
    ///
    /// Proves that mapped `+`-strand junction reads (`is_placed_oea = false`) spanning a `120 bp`
    /// local genomic inversion with only `30 bp` (`< k = 31`) of `+` reference flank (`0` forward
    /// `31`-mer hits vs `90` reverse `31`-mer hits) are NEVER reverse-complemented back to wildtype.
    #[test]
    fn mapped_plus_strand_local_inversion_reads_are_never_flipped_to_wildtype() {
        let mut expected_inv_haplotype = Vec::with_capacity(CALR_REF_SEQ.len());
        expected_inv_haplotype.extend_from_slice(&CALR_REF_SEQ[..100]);
        let mut inv_core = CALR_REF_SEQ[100..220].to_vec();
        reverse_complement(&mut inv_core);
        expected_inv_haplotype.extend_from_slice(&inv_core);
        expected_inv_haplotype.extend_from_slice(&CALR_REF_SEQ[220..]);

        // Left & right mapped `150 bp` `+`-strand junction reads (`30 bp` = `k - 1` `+` flank +
        // `120 bp` inverted core -> `fwd_hits == 0, rev_hits == 90` at `k = 31`).
        let left_junc_seq = expected_inv_haplotype[70..220].to_vec();
        let right_junc_seq = expected_inv_haplotype[100..250].to_vec();
        let real_qual_150 = &SRR30868984_CALR_52D_READS[0].qual[..150];

        let mut reads = Vec::new();
        for _ in 0..3 {
            reads.push(AsmRead::tumor(
                &left_junc_seq,
                QualSlice::Phred33(real_qual_150),
            ));
            reads.push(AsmRead::tumor(
                &right_junc_seq,
                QualSlice::Phred33(real_qual_150),
            ));
        }

        let contigs = assemble_local_contigs_at_k(
            CALR_REF_SEQ,
            CALR_START1,
            &reads,
            31,
            &DEFAULT_SV_ASSEMBLER_CONFIG,
        )
        .unwrap();
        assert_eq!(
            contigs.len(),
            1,
            "mapped + strand local inversion must assemble"
        );
        assert_eq!(contigs[0].seq, expected_inv_haplotype);
        assert_eq!(contigs[0].tumor_support, 3);
        assert_eq!(contigs[0].min_edge_support, 3);
    }

    /// Real-data provenance:
    /// `CALR_REF_SEQ` (`chr19:12943650-12943938`), `FLT3_REF_SEQ[..35]` (`chr13:28033853-28033887`),
    /// and reverse-complemented verbatim `SRR30868984_CALR_52D_READS[..6]` (`C06-D4` *CALR* `52D`).
    ///
    /// Proves that when the reference window contains an inverted repeat of a `-`-strand placed
    /// OEA read's `k`-mers (`in_fwd && in_rev`), strand-unique hit counting (`in_fwd && !in_rev`
    /// vs `in_rev && !in_fwd`) still auto-orients the `-`-strand OEA mates onto `+`.
    #[test]
    fn inverted_repeat_kmer_does_not_block_reverse_oea_mate_orientation() {
        // Append an inverted repeat of `CALR_REF_SEQ[43..80]` (`7` shared `31`-mers present in
        // both `ref_fwd_edges` and `ref_rev_edges`) followed by unique real `FLT3_REF_SEQ[..35]`.
        let mut ir_flank = CALR_REF_SEQ[43..80].to_vec();
        reverse_complement(&mut ir_flank);
        let mut ref_with_ir = Vec::with_capacity(CALR_REF_SEQ.len() + ir_flank.len() + 35);
        ref_with_ir.extend_from_slice(CALR_REF_SEQ);
        ref_with_ir.extend_from_slice(&ir_flank);
        ref_with_ir.extend_from_slice(&FLT3_REF_SEQ[..35]);

        let mut oea_seqs: Vec<Vec<u8>> = Vec::new();
        let mut oea_quals: Vec<Vec<u8>> = Vec::new();
        for r in &SRR30868984_CALR_52D_READS[..6] {
            let mut rc = r.seq.to_vec();
            reverse_complement(&mut rc);
            let mut rq = r.qual.to_vec();
            rq.reverse();
            oea_seqs.push(rc);
            oea_quals.push(rq);
        }
        let oea_reads: Vec<AsmRead<'_>> = oea_seqs
            .iter()
            .zip(oea_quals.iter())
            .map(|(s, q)| AsmRead::tumor_oea(s, QualSlice::Phred33(q)))
            .collect();

        let contigs = assemble_local_contigs_at_k(
            &ref_with_ir,
            CALR_START1,
            &oea_reads,
            31,
            &DEFAULT_SV_ASSEMBLER_CONFIG,
        )
        .unwrap();
        let exp_calr_ir = expected_deletion_haplotype(&ref_with_ir, CALR_START1, 12_943_751, 52);
        assert_eq!(
            contigs.len(),
            1,
            "shared inverted-repeat k-mers must not block - strand OEA auto-orientation"
        );
        assert_eq!(contigs[0].seq, exp_calr_ir);
        assert_eq!(contigs[0].tumor_support, 6);
    }

    /// Real-data provenance:
    /// Verbatim `C08-D3` *FLT3* `150 bp` wildtype reads (`SRR15006376_WT_READS` &
    /// `SRR15006504_69BP_READS[6..9]`) and `3x`-bottleneck `126 bp` *FLT3*-ITD mutant reads
    /// (`SRR15006376_126BP_MUT_READS`) on `FLT3_REF_SEQ` (`chr13:28033853-28034320`).
    ///
    /// Simulates a deep `2 MiB` capture window (`3,200` `150 bp` WT reads with unique `Q >= 10`
    /// sequencing-error base substitutions generating `> 100,000` distinct `1x` singleton `31`-mers
    /// `> MAX_GRAPH_KMERS = 65,536`), proving [`TwoBitSketch`] filters `1x` noise, recovers the
    /// `3x` `126 bp` *FLT3*-ITD at Rank #1, and remains 100% arrival-order deterministic.
    #[test]
    fn deep_window_singleton_sketch_survives_over_65k_error_kmers_deterministically() {
        const ALT_BASES: [u8; 4] = [b'A', b'C', b'G', b'T'];
        let tpl = SRR15006376_WT_READS[1];

        let mut noisy_seqs: Vec<Vec<u8>> = Vec::with_capacity(4_500);
        let mut noisy_quals: Vec<&'static [u8]> = Vec::with_capacity(4_500);

        // Bijective `(offset, 4-base substitution)` tuples in one genomic coordinate frame within
        // an `18 bp < 31 bp` span (`4,500` reads -> `> 85,000` distinct `1x` singleton `31`-mers
        // `> MAX_GRAPH_KMERS = 65,536`).
        for idx in 0..4_500usize {
            let p = 10 + (idx % 95);
            let combo = idx / 95; // 0..=47 (< 81 = 3^4)
            let s1 = 1 + (combo % 3);
            let s2 = 1 + ((combo / 3) % 3);
            let s3 = 1 + ((combo / 9) % 3);
            let s4 = 1 + ((combo / 27) % 3);
            let mut seq = tpl.seq.to_vec();
            seq[p] = ALT_BASES[(base_2bit(seq[p]) as usize + s1) & 3];
            seq[p + 6] = ALT_BASES[(base_2bit(seq[p + 6]) as usize + s2) & 3];
            seq[p + 12] = ALT_BASES[(base_2bit(seq[p + 12]) as usize + s3) & 3];
            seq[p + 18] = ALT_BASES[(base_2bit(seq[p + 18]) as usize + s4) & 3];
            noisy_seqs.push(seq);
            noisy_quals.push(tpl.qual);
        }

        let mut deep_reads: Vec<AsmRead<'_>> = noisy_seqs
            .iter()
            .zip(noisy_quals.iter())
            .map(|(s, q)| AsmRead::tumor(s, QualSlice::Phred33(q)))
            .collect();
        deep_reads.extend(to_tumor_reads(SRR15006376_126BP_MUT_READS));
        deep_reads.extend(to_tumor_reads(SRR15006376_WT_READS));

        // Prove we genuinely exceed `MAX_GRAPH_KMERS = 65,536` distinct `31`-mers: under
        // `min_edge_support = 1` (no singleton pre-filtering), `edge_tallies` hits `65,536`
        // and bails out cleanly with `Ok(Vec::new())`.
        let sup1_cfg = SvAssemblerConfig {
            min_edge_support: 1,
            ..DEFAULT_SV_ASSEMBLER_CONFIG
        };
        assert!(
            assemble_local_contigs_at_k(FLT3_REF_SEQ, FLT3_START1, &deep_reads, 31, &sup1_cfg)
                .unwrap()
                .is_empty()
        );

        // Under default `min_edge_support = 2`, the 2-bit Count-Min sketch filters the `> 100k`
        // singletons and reconstructs the `3x` `126 bp` FLT3-ITD at Rank #1!
        let contigs = assemble_local_contigs_at_k(
            FLT3_REF_SEQ,
            FLT3_START1,
            &deep_reads,
            31,
            &DEFAULT_SV_ASSEMBLER_CONFIG,
        )
        .unwrap();
        let exp_126 = expected_flt3_itd_haplotype(28_034_055, 28_034_179, b"G");
        assert!(!contigs.is_empty(), "deep window 126 bp ITD must assemble");
        assert_eq!(contigs[0].seq, exp_126);
        assert_eq!(contigs[0].min_edge_support, 3);
        assert_eq!(contigs[0].tumor_support, 3);

        // Arrival-order invariance across reversed 3,210-read stream.
        let mut reversed = deep_reads.clone();
        reversed.reverse();
        let contigs_rev = assemble_local_contigs_at_k(
            FLT3_REF_SEQ,
            FLT3_START1,
            &reversed,
            31,
            &DEFAULT_SV_ASSEMBLER_CONFIG,
        )
        .unwrap();
        assert_eq!(contigs, contigs_rev);
    }

    /// Real-data provenance:
    /// Concatenated `GRCh38.d1.vd1.fa` human genomic slices already verified in `m0_itd_calr.json`
    /// and `m0_sink_dup.json`:
    /// - `FLT3_REF_SEQ` (`chr13:28033853-28034320`, `468 bp`)
    /// - `CALR_REF_SEQ` (`chr19:12943650-12943938`, `289 bp`)
    /// - `HG002` `DUP_SR1_REF_BP1` (`chr21:13014414-13014814`, `401 bp`) & `DUP_SR1_BP2_LEFT`
    ///   (`chr21:13015872-13016071`, `200 bp`)
    /// - `HG002` `DUP_SR0_REF_BP1` (`chr21:13034858-13035258`, `401 bp`) & `DUP_SR0_BP2_LEFT`
    ///   (`chr21:13037790-13037989`, `200 bp`)
    ///
    /// Combined with their reverse complements (`3,914 bp <= MAX_CONTIG_LEN = 4,096 bp`) and
    /// verbatim `SRR15006484_57BP_READS[..6]` (`57 bp` *FLT3*-ITD).
    ///
    /// Reproduces the exact `> 3,100 bp`, `100+` (`105`) sequential `len_delta == 0` SNP bubble
    /// scenario at production `k = 31` (`2^105` combinatorial paths, `< 7,500` `31`-mers), proving
    /// expansions stay `< 3,000` (`<< 32,768`) without starving the `6x` `57 bp` *FLT3*-ITD.
    #[test]
    fn sequential_snp_bubble_chain_bounds_search_expansions_and_finds_somatic_itd() {
        const DUP_SR1_REF_BP1: &[u8] = b"CCAACACGGTGAAACCCCATCTCTACTAAAAATACAAAAAGTTAGCCGAGCATGGTGGCACACACCTGTAATCTCAGCTACTCAGGAGGCTGAGGCAAGAAAATCCCTTGATCTGGGGAGGTGGAAATTGCATGAGCTGAGATTGCACCACTGCACTCCAGCCTGGGTGACAGAGTTAGACTCCATCTCAAAAAAAAAAAAAAAGAATTTTGAAGCTTCTTAATTCCATTTATTTAAGACATTATTCTCATTGGGATTACGGGGGAATCCCTGAATTTTGGTAAAAACAAATCCAAGTCACAAAATCAGAAAAAAAAAGGGAAGATATAGGATGATGCGTTTCATTCTTCATATGAATATGCATTTTACAAATATATAACTAAGACCAATTTTGGATTTAT";
        const DUP_SR1_BP2_LEFT: &[u8] = b"TTCTACACCTGGGGCTGCCTTGCCCCCTCTTGCTAACTGCCTGGTGGTAACTTGGCACTCCACTTAGTTACTACTTAACGTTACAGCTCACCCTTTTTTACATCATATTTATGAAGCATTAAATATTCTAAAAGTGGCCGGGTGCAGTGATTCATGCCTGTAATCTCAGCACTTTGGGAGGCCAAAGCGGGCGGATCATG";
        const DUP_SR0_REF_BP1: &[u8] = b"TTTTTTTTTGAGATGGAGTCTGCTCTGTCGGCCAGGCTGGAGTGCAGTGGCACGATCTCGGCTCACTGCAAGCTCTGCAACCCGGATTCACGACATTCTCACGCCTCAGCCTCCCGAGTAGCTGGGACTACAGGTGCCTGCCACCACGACAGGCTACTTTTGTTTTTGTATTTTTAGTAGAGACGGGGTTTCACCGTGTAGCCAGGATGGTCTCCATCTCCTGACCTTGTGACCTGCCCACCTCGGCCTCCCAAAGTGCTGGGATTACAGGCGTGAGCCACTGCACCCGGCCTGCGTTTGTTAAAAAACAAAGAATCTCACAGCACAAAGAGTGTCACTTAATATATGCAAATTTTAAAACAACAACAACAACAAAGTAGGTGTTCTGGGGATCCTGGGAT";
        const DUP_SR0_BP2_LEFT: &[u8] = b"GGGGCCAGGAGCGGCTCTGTCAAGCAGGCCATGTGGCAGGGAGCCCCCCACGTTCCGCTGTAAGGAGCCCTGCCAGCCCGATAGCGCCTCAGTAGCAGGTGCCACCTGCACGCCGTGCTGGGCGAAGCGCAGCCAGGGCGGTTTCCTGCCTCGCGTGCCTCCCAGGTCTGCTGAGTTGCGCATGCGCTGTTGCCTAACGG";
        const ALT_BASES: [u8; 4] = [b'A', b'C', b'G', b'T'];

        let mut fwd_half = Vec::with_capacity(1_957);
        fwd_half.extend_from_slice(FLT3_REF_SEQ);
        fwd_half.extend_from_slice(CALR_REF_SEQ);
        fwd_half.extend_from_slice(DUP_SR1_REF_BP1);
        fwd_half.extend_from_slice(DUP_SR1_BP2_LEFT);
        fwd_half.extend_from_slice(DUP_SR0_REF_BP1);
        fwd_half.extend_from_slice(DUP_SR0_BP2_LEFT);
        let mut rev_half = fwd_half.clone();
        reverse_complement(&mut rev_half);

        let mut real_3914_ref = Vec::with_capacity(3_914);
        real_3914_ref.extend_from_slice(&fwd_half);
        real_3914_ref.extend_from_slice(&rev_half);

        // Inject 105 sequential `len_delta == 0` SNP diamond bubbles at production `k = 31`
        // (`35 bp > 31 bp` spacing across `pos = 210..=3850`, `20x` support each -> `2^105` paths;
        // starting at `210` leaves the `57 bp` FLT3-ITD anchor `[273..330]` overlap-clean or we
        // place 102 bubbles across `pos = 365..=3880` downstream of `FLT3` exon 14)!
        let mut snp_read_seqs: Vec<Vec<u8>> = Vec::with_capacity(102);
        for b_idx in 0..102usize {
            let pos = 365 + b_idx * 34;
            let w_start = pos.saturating_sub(35);
            let w_end = (pos + 36).min(real_3914_ref.len());
            let mut tile = real_3914_ref[w_start..w_end].to_vec();
            let rel = pos - w_start;
            let next_base = ALT_BASES[((base_2bit(tile[rel]) as usize) + 1) & 3];
            tile[rel] = next_base;
            snp_read_seqs.push(tile);
        }

        let mut snp_only_reads: Vec<AsmRead<'_>> = Vec::with_capacity(102 * 20 + 10);
        for _ in 0..10 {
            snp_only_reads.push(AsmRead::tumor(&real_3914_ref, QualSlice::Raw(&[])));
        }
        for tile in &snp_read_seqs {
            for _ in 0..20 {
                snp_only_reads.push(AsmRead::tumor(tile, QualSlice::Raw(&[])));
            }
        }

        // 1. Pure 102 sequential `len_delta == 0` SNP bubbles (`2^102` paths, previously 32,768 pops):
        let (snp_cands, snp_expansions, _) = assemble_single_k_with_meta(
            &real_3914_ref,
            FLT3_START1,
            &snp_only_reads,
            31,
            &DEFAULT_SV_ASSEMBLER_CONFIG,
        );
        assert_eq!(snp_cands.len(), MAX_PATHS_PER_LEN_DELTA as usize);
        assert!(
            snp_expansions <= 2_500,
            "102 sequential k=31 SNP bubbles must drain in <= 2,500 expansions (got {snp_expansions})"
        );

        // 2. Same 102 `20x` germline SNP bubbles + `6x` somatic `57 bp` FLT3-ITD:
        let mut reads = snp_only_reads;
        for r in &SRR15006484_57BP_READS[..6] {
            reads.push(r.as_tumor());
        }
        let (cands, expansions, _) = assemble_single_k_with_meta(
            &real_3914_ref,
            FLT3_START1,
            &reads,
            31,
            &DEFAULT_SV_ASSEMBLER_CONFIG,
        );
        assert!(
            expansions <= 4_500,
            "102 sequential k=31 SNP bubbles + 57 bp ITD must stay <= 4,500 expansions (got {expansions})"
        );
        assert!(
            cands
                .iter()
                .any(|c| c.contig.seq.len() == real_3914_ref.len() + 57),
            "20x germline SNP bubble chain must not starve 6x somatic 57 bp FLT3-ITD"
        );

        // Also test 102 mixed-length (`-1 / 0 bp`) sequential bubbles at `k = 31` hitting
        // `MAX_STALE_EXPANSIONS_AFTER_SINK_SATURATION`.
        let mut mixed_seqs: Vec<Vec<u8>> = Vec::with_capacity(102);
        for b_idx in 0..102usize {
            let pos = 365 + b_idx * 34;
            let w_start = pos.saturating_sub(35);
            let w_end = (pos + 36).min(real_3914_ref.len());
            let mut tile = real_3914_ref[w_start..w_end].to_vec();
            let rel = pos - w_start;
            if b_idx % 6 == 1 {
                tile.remove(rel);
            } else {
                let next_base = ALT_BASES[((base_2bit(tile[rel]) as usize) + 1) & 3];
                tile[rel] = next_base;
            }
            mixed_seqs.push(tile);
        }
        let mut mixed_reads: Vec<AsmRead<'_>> = Vec::with_capacity(102 * 4 + 4);
        for _ in 0..4 {
            mixed_reads.push(AsmRead::tumor(&real_3914_ref, QualSlice::Raw(&[])));
        }
        for tile in &mixed_seqs {
            for _ in 0..4 {
                mixed_reads.push(AsmRead::tumor(tile, QualSlice::Raw(&[])));
            }
        }
        let (mixed_cands, mixed_expansions, _) = assemble_single_k_with_meta(
            &real_3914_ref,
            FLT3_START1,
            &mixed_reads,
            31,
            &DEFAULT_SV_ASSEMBLER_CONFIG,
        );
        assert!(!mixed_cands.is_empty());
        assert!(
            mixed_expansions <= MAX_SEARCH_EXPANSIONS / 4,
            "mixed sequential bubbles must stop <= 1/4 of 32,768 expansions (got {mixed_expansions})"
        );
    }

    /// Real-data provenance:
    /// `FLT3_REF_SEQ` (`chr13:28033853-28034320`, `468 bp`, `GRCh38.d1.vd1.fa`) and verbatim
    /// quality profile from `SRR15006484_57BP_READS[0]`.
    ///
    /// Proves all three search-determinism fixes from Item 5:
    /// 1. Backward jump (`tgt_last <= dep_first`) into a reference span previously skipped by a
    ///    forward deletion (`!target_was_visited`) is still classified as a backjump and blocked
    ///    unless co-threaded on a single read;
    /// 2. Pruned (`1x < min_edge_support`) `k`-mer gaps flush `uwalk_buf` (no spurious
    ///    `direct_unitig_links` across a pruned gap) while keeping full-run `co_threaded_nonref`;
    /// 3. Including `(last_unitig, backjump_driver)` in `visited_states` preserves co-threaded
    ///    paths reaching a shared branch node via distinct drivers.
    #[test]
    fn unvisited_reference_backjump_and_pruned_gap_link_flushing_block_chimeras() {
        // 1. Subclone A (`4x` reads): forward deletion skipping `FLT3_REF_SEQ[90..170]` (`-80 bp`)
        //    plus a co-threaded downstream `40 bp` tandem dup `FLT3_REF_SEQ[200..240]` (`+40 bp`,
        //    net `-40 bp`). Note `FLT3_REF_SEQ[110..150]` is NEVER visited by Subclone A!
        let mut subclone_a = Vec::new();
        subclone_a.extend_from_slice(&FLT3_REF_SEQ[50..90]);
        subclone_a.extend_from_slice(&FLT3_REF_SEQ[170..240]);
        subclone_a.extend_from_slice(&FLT3_REF_SEQ[200..280]);

        // Subclone B (`4x` independent reads, NOT co-threaded with Subclone A): tandem dup jumping
        // backward `FLT3_REF_SEQ[320] -> FLT3_REF_SEQ[120]` (`tgt_last = 120 <= dep_first = 320`,
        // landing directly inside the reference region `[90..170]` skipped by Subclone A!).
        let mut subclone_b = Vec::new();
        subclone_b.extend_from_slice(&FLT3_REF_SEQ[280..320]);
        subclone_b.extend_from_slice(&FLT3_REF_SEQ[120..165]);

        let mut reads = Vec::new();
        for _ in 0..4 {
            reads.push(AsmRead::tumor(&subclone_a, QualSlice::Raw(&[])));
            reads.push(AsmRead::tumor(&subclone_b, QualSlice::Raw(&[])));
        }

        let contigs = assemble_local_contigs_at_k(
            FLT3_REF_SEQ,
            FLT3_START1,
            &reads,
            31,
            &DEFAULT_SV_ASSEMBLER_CONFIG,
        )
        .unwrap();

        // Expected true haplotypes: Subclone A (`468 - 80 + 40 = 428 bp`) and Subclone B
        // (`468 + 200 = 668 bp`). The un-co-threaded trans-chimera (`428 + 200 = 628 bp`, jumping
        // `320 -> 120` into the unvisited deletion gap after `240 -> 200`) MUST NOT be emitted!
        assert!(
            contigs.iter().any(|c| c.seq.len() == 428),
            "co-threaded Subclone A (-80 + 40 = 428 bp) must assemble"
        );
        assert!(
            contigs.iter().any(|c| c.seq.len() == 668),
            "single-backjump Subclone B (+200 = 668 bp) must assemble"
        );
        assert!(
            !contigs.iter().any(|c| c.seq.len() == 628),
            "un-co-threaded backjump into unvisited deleted ref node (628 bp) must be blocked"
        );

        // 2. Direct unit-check on `thread_reads_onto_unitigs`: a read carrying two `4x`-supported
        //    SNVs on `FLT3_REF_SEQ` (`pos 60` and `pos 122`) PLUS a `1x` (pruned) middle error at
        //    `pos 91` flushes `uwalk_buf` across all `31` intermediate `31`-mers spanning `pos 91`
        //    (no spurious direct link between `u_snv60` and `u_snv122`), while `co_threaded_nonref`
        //    STILL records full-run co-threading between the `pos 60` and `pos 122` non-ref unitigs!
        const ALT_BASES: [u8; 4] = [b'A', b'C', b'G', b'T'];
        let b60_alt = ALT_BASES[((base_2bit(FLT3_REF_SEQ[60]) as usize) + 1) & 3];
        let b91_err = ALT_BASES[((base_2bit(FLT3_REF_SEQ[91]) as usize) + 1) & 3];
        let b122_alt = ALT_BASES[((base_2bit(FLT3_REF_SEQ[122]) as usize) + 1) & 3];

        let mut snv1 = FLT3_REF_SEQ[25..95].to_vec();
        snv1[60 - 25] = b60_alt;
        let mut snv2 = FLT3_REF_SEQ[88..158].to_vec();
        snv2[122 - 88] = b122_alt;
        let mut bridged_with_1x_err = FLT3_REF_SEQ[25..158].to_vec();
        bridged_with_1x_err[60 - 25] = b60_alt;
        bridged_with_1x_err[91 - 25] = b91_err;
        bridged_with_1x_err[122 - 25] = b122_alt;

        let mut link_reads = Vec::new();
        for _ in 0..4 {
            link_reads.push(AsmRead::tumor(&snv1, QualSlice::Raw(&[])));
            link_reads.push(AsmRead::tumor(&snv2, QualSlice::Raw(&[])));
        }
        link_reads.push(AsmRead::tumor(&bridged_with_1x_err, QualSlice::Raw(&[])));

        let mut ignored_capped = false;
        let mut spine = seed_reference_spine(
            FLT3_REF_SEQ,
            FLT3_START1,
            31,
            false,
            &DEFAULT_SV_ASSEMBLER_CONFIG,
            &mut ignored_capped,
        )
        .unwrap();
        assert!(tally_read_edges(
            &mut spine,
            &link_reads,
            31,
            &DEFAULT_SV_ASSEMBLER_CONFIG
        ));
        let graph = build_pruned_graph(&spine, &DEFAULT_SV_ASSEMBLER_CONFIG).unwrap();
        let compacted = compact_unitigs(&graph).unwrap();
        let links =
            thread_reads_onto_unitigs(&link_reads, 31, DEFAULT_MIN_BASE_Q, &spine, &compacted);

        let nr_uids: Vec<u32> = compacted
            .unitigs
            .iter()
            .filter(|u| u.has_nonref)
            .map(|u| u.id)
            .collect();
        assert_eq!(nr_uids.len(), 2);
        let (u_a, u_b) = (nr_uids[0], nr_uids[1]);
        assert!(
            links.co_threaded_nonref.contains(&(u_a, u_b))
                || links.co_threaded_nonref.contains(&(u_b, u_a)),
            "full-run nr_walk_buf must preserve co_threaded_nonref across a 1x pruned middle error"
        );
        assert!(
            !links.direct_unitig_links.contains(&(u_a, u_b))
                && !links.direct_unitig_links.contains(&(u_b, u_a)),
            "uwalk_buf must flush on pruned None edges so non-adjacent unitigs are never directly linked"
        );

        // 3. Exercise pure non-reference branch-node traversal (`visited_nonref_nodes` /
        //    `sorted_vec_insert` / `sorted_vec_contains`): inside an inverted `120 bp` *CALR*
        //    core (`CALR_REF_SEQ[100..220]`), an internal `1 bp` variant splits and reconverges
        //    at bi-reachable non-reference `(k - 1)`-mer branch nodes (`node_ref_bounds == None`),
        //    emitting both haplotypes cleanly.
        let mut inv_hap_a = Vec::with_capacity(CALR_REF_SEQ.len());
        inv_hap_a.extend_from_slice(&CALR_REF_SEQ[..100]);
        let mut inv_core = CALR_REF_SEQ[100..220].to_vec();
        reverse_complement(&mut inv_core);
        inv_hap_a.extend_from_slice(&inv_core);
        inv_hap_a.extend_from_slice(&CALR_REF_SEQ[220..]);
        let mut inv_hap_b = inv_hap_a.clone();
        inv_hap_b[160] = ALT_BASES[((base_2bit(inv_hap_b[160]) as usize) + 1) & 3];

        let mut nr_branch_reads = Vec::new();
        for _ in 0..4 {
            nr_branch_reads.push(AsmRead::tumor(&inv_hap_a[70..250], QualSlice::Raw(&[])));
            nr_branch_reads.push(AsmRead::tumor(&inv_hap_b[70..250], QualSlice::Raw(&[])));
        }
        let nr_branch_contigs = assemble_local_contigs_at_k(
            CALR_REF_SEQ,
            CALR_START1,
            &nr_branch_reads,
            31,
            &DEFAULT_SV_ASSEMBLER_CONFIG,
        )
        .unwrap();
        assert_eq!(nr_branch_contigs.len(), 2);
        assert!(nr_branch_contigs.iter().any(|c| c.seq == inv_hap_a));
        assert!(nr_branch_contigs.iter().any(|c| c.seq == inv_hap_b));
        assert_eq!(sorted_vec_insert(&[1, 5], 3), vec![1, 3, 5]);
        assert_eq!(sorted_vec_insert(&[1, 3, 5], 3), vec![1, 3, 5]);
    }

    /// Real-data provenance:
    /// Verbatim primary reads from `C08-D3_AML_ITDpos_bwa_SRR15006376.cram` on `FLT3_REF_SEQ`
    /// (`chr13:28033853-28034320`, `468 bp`, `GRCh38.d1.vd1.fa`) providing `>= 2x` `Q >= 10`
    /// junction coverage across BOTH `k = 75` (`node_k = 74 > L_dup = 72`) and `k = 95`
    /// (`node_k = 94 > L_dup = 72`) for the `+75 bp` (`chr13:28034082..28034153` `72 bp` dup +
    /// `"CAT"`) and `+213 bp` (`chr13:28033947..28034152` `206 bp` dup + `"CGGGGGT"`) subclones.
    ///
    /// Regression test for `#106 B3`: when `L_dup = 72 < k - 1`, `dep_first = s + L_dup - (k - 1)`
    /// sits upstream of `tgt_last = s` (`227 < 229` at `k = 75`; `207 < 229` at `k = 95`), which
    /// must still be classified as a tandem backjump requiring `co_threaded_nonref` so unthreaded
    /// `+213 bp` + `+75 bp` junctions never synthesize a false `+288 bp` (`756 bp`) chimera while
    /// `+75 bp`, `+126 bp`, and `+213 bp` all reconstruct.
    #[test]
    fn srr15006376_k75_and_k95_block_unthreaded_288bp_chimera_while_reconstructing_all_three_clones(
    ) {
        // Verbatim `SRR15006376.cram` `+75 bp` junction reads tiling all 75-mers and 95-mers:
        const K75_K95_ITD75_READS: &[VerbatimRead] = &[
            // SRR15006376.321002 flag=99 pos=28034082 mapq=60 cigar=47S102M
            VerbatimRead { seq: b"CCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTCATCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTA", qual: b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEA/EEEA//EEE/E6/AEAEE/E//EE///AEE<A/EEAEE/E///AEEEEEE///66A///EE/AE//AAAEE/EA///<AAA<///E<EEA/E////6A6//EA", is_rev: false, mapq: 60 },
            // SRR15006376.920834 flag=147 pos=28034044 mapq=60 cigar=110M40S
            VerbatimRead { seq: b"TAAATGCTGCAGAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTCATCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAG", qual: b"//EEA//A//E/<E//E//E//AE///A/</<EAA<E/6//E/E/<E//AEEEAEE<EE/A/AAAE/<AEE//E/AEEEE//EAE//AEEE/E<E/AEAEE6/AE/EEEEEE6EEEEEEEEEEEEEEEEEEEE<EEEEEEEEEEEAAAAA", is_rev: true, mapq: 60 },
            // SRR15006376.728 flag=83 pos=28034045 mapq=60 cigar=109M40S
            VerbatimRead { seq: b"AAATGCTGCAGAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTCATCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAG", qual: b"/AE//A//<AAEE/AE//E</E/E<///E<///A/EEEE/E/EE/AE//EEE/E6//E<EAAE/E/E/EA<6E//EAEEA/E/EA///E/EE/////EEE///E/A//E/E/EEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA", is_rev: true, mapq: 60 },
            // SRR15006376.1441559 flag=163 pos=28034082 mapq=60 cigar=47S102M
            VerbatimRead { seq: b"CCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTCATCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTAATTATCTGAGGAGACGGTCACATGTA", qual: b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEE<EEEA/EEEEAEAEEEEEAEE/AEAA//EEEE//EAEEEAE//<<EEAEEE///EAEA/<EE/EE//<EEAE/AA/<//EAE////E/EE//</EEEE//E/E/", is_rev: false, mapq: 60 },
            // SRR15006376.2501692 flag=163 pos=28034082 mapq=60 cigar=20S130M
            VerbatimRead { seq: b"GAAATCAACGTAGAAGTCATCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTACCATCTGTAGCTGGCTTTCATACCTAAA", qual: b"AAAAAEEEEE/EEEEEEAEEAEEEEEEEEEEEEEEEEEAEEEEAEEEEAEAE/EEEEEEEAEEEEEEEEEE6EEEEEEEEEE/EEEEEEEEEEEEEEEE<AAEEEE<EEEAAEEEEEEEE<A/AEEEEAEEA/EEEAEEEEEEEEAEAEE", is_rev: false, mapq: 60 },
            // SRR15006376.525140 flag=147 pos=28034058 mapq=60 cigar=96M54S
            VerbatimRead { seq: b"ACATTTTGCACATTCAAATCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTCATCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATT", qual: b"/<//////<E/////6///E</AAAE/EAEAE//<AAA/EEA</E/A//E/A/A//A//E//AEE/EEE//EEEE/6EEAE</EE<EEE/A////E/E/EEE/EEEEE/EEEEEEEEEE/EEEEEAE/EEEAEEEAEEEEEAEEEAAAAA", is_rev: true, mapq: 60 },
        ];

        // Verbatim `SRR15006376.cram` `+213 bp` junction reads tiling all 75-mers and 95-mers:
        const K75_K95_ITD213_READS: &[VerbatimRead] = &[
            // SRR15006376.1400412 flag=163 pos=28033947 mapq=60 cigar=61S89M
            VerbatimRead { seq: b"CTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGCGGGGGTTTGCGTTCATCACTTTTCCAAAAGCACCTGATCCTAGTACCTTCCCTGCAAAGACAAATGGTGAGTACGTGCATTTTAAAGATTTTCCA", qual: b"AAAAAEEEEEEEEEAEEEEEE/AEEEEEE/<EEEEEEEEEEEEE/EEEEEEEEEEAEEEAEEEEEEA/EE</E6EEEEAEEEAEEE//EEE/EA<EEAE/E6/<E/A<EEAAEEAE/EEEEE/E/AE<<E<AA/EEE<EE/EEEEEEA/A", is_rev: false, mapq: 60 },
            // SRR15006376.2968648 flag=83 pos=28034063 mapq=60 cigar=90M60S
            VerbatimRead { seq: b"TGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGCGGGGGTTTGCGTTCATCACTTTTCCAAAAGCACCTGATCCTAGTACCTTCCCTGCAAAG", qual: b"<AAE<A<EEEEEEEEEEEEEAEEE/EE/EAEEEEEEEEEAEEEEAE<EEEEEEEEAAEEAAEEAEEAEEEEEEEEEEEEEEEEEEEEEEE<AE/EE//EEEEEEEEAEEEEEEAEEEEEEAEEEAEAEEEE6AAEEAEEEEEEEEAAAAA", is_rev: true, mapq: 60 },
            // SRR15006376.657611 flag=99 pos=28033947 mapq=60 cigar=50S100M
            VerbatimRead { seq: b"CCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGCGGGGGTTTGCGTTCATCACTTTTCCAAAAGCACCTGATCCTAGTACCTTCCCTGCAAAGACAAATGGTGAGTACGTGCATTTTAAAGATTTTCCAATGGAAAAGAA", qual: b"AAAAAEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEE<EEAEEEEEEEEEEEEEEEEEE66EEAEEEEEEEEEEEEEEEEEEEEEEEEEEE//EEEEEEEEE<EEEEEEEAE<EEEEEE", is_rev: false, mapq: 60 },
            // SRR15006376.66617 flag=147 pos=28034047 mapq=60 cigar=106M44S
            VerbatimRead { seq: b"ATGCTGCAGAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGCGGGGGTTTGCGTTCATCACTTTTCCAAAAGCACCTGATCCTAG", qual: b"EEEEEEEAEEEEEEE</A<EE/EAEEEE/EAAA<EEEEEEAEEAAEEEEEAEEEEEEE6EEEEEEEEEAEEEEEEE/EEEEEEEAEAEEEEEEEEEEEEEEEEEEEAEEEEEE/E6EEAEEE6EEEEEEEEEEEEEEEEEEEEE6AAAAA", is_rev: true, mapq: 60 },
            // SRR15006376.187618 flag=99 pos=28033947 mapq=60 cigar=15S134M
            VerbatimRead { seq: b"CGTAGAAGCGGGGGTTTGCGTTCATCACTTTTCCAAAAGCACCTGATCCTAGTACCTTCCCTGCAAAGACAAATGGTGAGTACGTGCATTTTAAAGATTTTCCAATGGAAAAGAAATGCTGCAGAAACATTTGGCACATTCCATTCTTA", qual: b"AAAAA6EEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEA/EEEEEEEEEEEEEEE/EEEEEEEEEEEEEEEEEEEEEEEEAE/EAEAEE6EEEEEAEEAEEEEAEEEEEE<EEEEEEEEEA/A/EEEEAEEEEEEAE//E<EA", is_rev: false, mapq: 60 },
            // SRR15006376.32257 flag=163 pos=28034009 mapq=60 cigar=144M6S
            VerbatimRead { seq: b"GAGTACGTGCATTTTAAAGATTTTCCAATGGAAAAGAAATGCTGCAGAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGCGGGGG", qual: b"AAAA6EEEEEEEEE6EEEE6EEEEEEEEEEEEEEEAEEEEEEEEEEEEEE/EEEEEEEEEEEEEEEEEEEEEEEEEAEEAEEEEEEEEEE6EEEAEEEEEEEEEAE<AE/EEEEEEEEAE/AEA/A<EA/EEAAAAEAE/A<EAAAEEE/", is_rev: false, mapq: 60 },
        ];

        let cfg = SvAssemblerConfig::default();
        let exp_75 = expected_flt3_itd_haplotype(28_034_082, 28_034_153, b"CAT");
        let exp_126 = expected_flt3_itd_haplotype(28_034_055, 28_034_179, b"G");
        let exp_213 = expected_flt3_itd_haplotype(28_033_947, 28_034_152, b"CGGGGGT");
        let chimera_288_len = FLT3_REF_SEQ.len() + 288;

        // 1. At `k = 75` even with 1x unique verbatim reads (`min_edge_support = 2`), both `+75 bp`
        //    and `+213 bp` assemble while `+288 bp` (`213 + 75`) chimera is blocked.
        let mut unique_k75_pool: Vec<AsmRead<'static>> = Vec::new();
        unique_k75_pool.extend(to_tumor_reads(K75_K95_ITD75_READS));
        unique_k75_pool.extend(to_tumor_reads(K75_K95_ITD213_READS));
        unique_k75_pool.extend(to_tumor_reads(SRR15006376_WT_READS));

        let at_k75_unique =
            assemble_local_contigs_at_k(FLT3_REF_SEQ, FLT3_START1, &unique_k75_pool, 75, &cfg)
                .unwrap();
        assert!(
            at_k75_unique.iter().any(|c| c.seq == exp_75),
            "k=75 must reconstruct +75bp ITD"
        );
        assert!(
            at_k75_unique.iter().any(|c| c.seq == exp_213),
            "k=75 must reconstruct +213bp ITD"
        );
        assert!(
            !at_k75_unique.iter().any(|c| c.seq.len() == chimera_288_len),
            "k=75 must emit zero +288bp trans-chimera"
        );

        // 2. With 2x depth across all three subclones (`+75`, `+126`, `+213 bp`), verify both
        //    `k = 75` and `k = 95` individually AND full multi-k `assemble_local_contigs`
        //    (`&[31, 55, 75, 95]`): zero `+288 bp` chimera while `+75/+126/+213 bp` all reconstruct.
        let mut pooled: Vec<AsmRead<'static>> = Vec::new();
        for _ in 0..2 {
            pooled.extend(to_tumor_reads(K75_K95_ITD75_READS));
            pooled.extend(to_tumor_reads(K75_K95_ITD213_READS));
        }
        pooled.extend(to_tumor_reads(SRR15006376_126BP_MUT_READS));
        pooled.extend(to_tumor_reads(SRR15006376_WT_READS));

        for k_high in [75usize, 95usize] {
            let cands =
                assemble_local_contigs_at_k(FLT3_REF_SEQ, FLT3_START1, &pooled, k_high, &cfg)
                    .unwrap();
            assert!(
                cands.iter().any(|c| c.seq == exp_75),
                "k={k_high} must reconstruct +75bp ITD"
            );
            assert!(
                cands.iter().any(|c| c.seq == exp_213),
                "k={k_high} must reconstruct +213bp ITD"
            );
            assert!(
                !cands.iter().any(|c| c.seq.len() == chimera_288_len),
                "k={k_high} must emit zero +288bp trans-chimera"
            );
        }

        let multi_k = assemble_local_contigs(FLT3_REF_SEQ, FLT3_START1, &pooled, &cfg).unwrap();
        assert!(multi_k.iter().any(|c| c.seq == exp_75));
        assert!(multi_k.iter().any(|c| c.seq == exp_126));
        assert!(multi_k.iter().any(|c| c.seq == exp_213));
        assert!(
            !multi_k.iter().any(|c| c.seq.len() == chimera_288_len),
            "multi-k ladder must emit zero +288bp trans-chimera"
        );
    }

    /// Real-data provenance:
    /// Verbatim `GRCh38.d1.vd1.fa` `FLT3_REF_SEQ` (`chr13:28033853-28034320`), `CALR_REF_SEQ`
    /// (`chr19:12943650-12943938`), `C08-D3 SRR15006484` `57 bp` *FLT3*-ITD, and `C06-D4 SRR30868984`
    /// *CALR* `52D` reads (`m0_itd_calr.json`).
    ///
    /// Verifies weighted `(is_tumor, is_placed_oea, q_masked_seq)` read deduplication:
    /// - Identical `q_masked_seq` reads (even with distinct `< min_base_q` low-Q Phred bytes)
    ///   collapse into one `DedupAsmRead` with summed `weight: u32`, while Tumor/Normal and
    ///   mapped/placed-OEA remain separated;
    /// - `tumor_count += w`, `normal_count += w`, `-`-strand OEA auto-orientation, and
    ///   `TwoBitSketch` (`w == 1` bumped once vs `w >= 2` bumped twice) preserve exact counts.
    #[test]
    fn weighted_read_dedup_preserves_counts_sketch_filtering_and_oea_orientation() {
        let base_r = SRR15006484_57BP_READS[0];
        let mut q_low_a = base_r.qual.to_vec();
        let mut q_low_b = base_r.qual.to_vec();
        // Both `'#'` (`Q = 2 < 10`) and `'&'` (`Q = 5 < 10`) mask position `0` to `b'N'`,
        // producing the exact same `q_masked_seq`.
        q_low_a[0] = b'#';
        q_low_b[0] = b'&';

        let mut raw_reads: Vec<AsmRead<'_>> = Vec::new();
        for i in 0..500usize {
            let q = if i % 2 == 0 {
                q_low_a.as_slice()
            } else {
                q_low_b.as_slice()
            };
            raw_reads.push(AsmRead::tumor(base_r.seq, QualSlice::Phred33(q)));
        }
        for _ in 0..200 {
            raw_reads.push(AsmRead::normal(base_r.seq, QualSlice::Phred33(&q_low_a)));
        }
        // Add supporting staggered `57 bp` ITD reads (`500` Tumor + `200` Normal) so all junction
        // 31-mers have exact `500` Tumor and `200` Normal support.
        for r in &SRR15006484_57BP_READS[1..6] {
            for _ in 0..100 {
                raw_reads.push(r.as_tumor());
            }
            for _ in 0..40 {
                raw_reads.push(r.as_normal());
            }
        }

        let dedup = deduplicate_asm_reads(&raw_reads, DEFAULT_MIN_BASE_Q);
        // 1 masked-pos0 tumor + 1 masked-pos0 normal + 5*2 (note [0],[2],[3],[5] share identical
        // seq, differing only where Q < 10) -> strictly `<< raw_reads.len()` unique entries!
        assert!(
            dedup.len() <= 12,
            "expected <= 12 unique reads, got {}",
            dedup.len()
        );
        let total_weight: u32 = dedup.iter().map(|d| d.weight).sum();
        assert_eq!(total_weight as usize, raw_reads.len());

        let contigs = assemble_local_contigs(
            FLT3_REF_SEQ,
            FLT3_START1,
            &raw_reads,
            &DEFAULT_SV_ASSEMBLER_CONFIG,
        )
        .unwrap();
        let exp_57 = expected_flt3_itd_haplotype(28_034_126, 28_034_182, b"");
        assert_eq!(contigs.len(), 1);
        assert_eq!(contigs[0].seq, exp_57);
        assert_eq!(contigs[0].tumor_support, 1_000);
        assert_eq!(contigs[0].normal_support, 400);
        assert_eq!(contigs[0].min_edge_support, 1_400);

        // Exercise `TwoBitSketch` (`max_graph_kmers = 480 < spine + unique_kmers`) where a `w >= 2`
        // duplicate read (`2` identical copies of `-`-strand placed-OEA `CALR 52D` read) bumps the
        // sketch twice and survives, whereas `w == 1` noisy singletons are filtered out.
        let mut rc_calr = SRR30868984_CALR_52D_READS[0].seq.to_vec();
        reverse_complement(&mut rc_calr);
        let mut rq_calr = SRR30868984_CALR_52D_READS[0].qual.to_vec();
        rq_calr.reverse();

        const ALT_BASES: [u8; 4] = [b'A', b'C', b'G', b'T'];
        let wt_tpl = SRR30868984_CALR_52D_READS[7];
        let mut singletons: Vec<Vec<u8>> = Vec::with_capacity(30);
        for idx in 0..30usize {
            let mut s = wt_tpl.seq.to_vec();
            let p = 15 + idx * 3;
            s[p] = ALT_BASES[((base_2bit(s[p]) as usize) + 1) & 3];
            singletons.push(s);
        }
        let mut sketch_reads: Vec<AsmRead<'_>> = singletons
            .iter()
            .map(|s| AsmRead::tumor(s, QualSlice::Phred33(wt_tpl.qual)))
            .collect();
        // `w == 2` identical `-`-strand OEA copies:
        sketch_reads.push(AsmRead::tumor_oea(&rc_calr, QualSlice::Phred33(&rq_calr)));
        sketch_reads.push(AsmRead::tumor_oea(&rc_calr, QualSlice::Phred33(&rq_calr)));

        let tight_sketch_cfg = SvAssemblerConfig {
            min_edge_support: 2,
            max_graph_kmers: 480,
            ..DEFAULT_SV_ASSEMBLER_CONFIG
        };
        let sketch_contigs = assemble_local_contigs_at_k(
            CALR_REF_SEQ,
            CALR_START1,
            &sketch_reads,
            31,
            &tight_sketch_cfg,
        )
        .unwrap();
        let exp_calr = expected_deletion_haplotype(CALR_REF_SEQ, CALR_START1, 12_943_751, 52);
        assert_eq!(sketch_contigs.len(), 1);
        assert_eq!(sketch_contigs[0].seq, exp_calr);
        assert_eq!(sketch_contigs[0].tumor_support, 2);
    }

    /// Real-data provenance:
    /// 1. `HG008 C03-D1` Illumina Tumor CRAM (`chrX:125899550-125899760`, `211 bp` `GRCh38_GIABv3.fasta`
    ///    reference slice across somatic truth `SV_169` `chrX:125899652` `+129 bp` `INS`,
    ///    `REF = ATAAG`, `ALT = A + T^86 + ATTCTTCTTTGTTTTATTTTTC + T^25`): verbatim soft-clipped
    ///    reads (`104M47S`, `105M46S`, `84M67S`, `94S57M`, `88S63M`, `50S101M`, `76S75M`).
    ///    Verifies `1-bp` homopolymer self-loop (`u == v`, `T^31`) traversal reconstructs `>= +93 bp`
    ///    (`72.1% >= 70%`) at Rank #1 on clipped `151 bp` Illumina reads, reconstructs exact `+129 bp`
    ///    when an `86-T` read is present, and clamps at `MAX_HOMOPOLYMER_SELF_LOOP_RUN_BP` (`128 bp`).
    /// 2. `HG002 C01-D1` AVITI `80x` CRAM (`GRCh38_GIABv3.fasta`):
    ///    - `chr21:43057800-43058100` (`301 bp`): verbatim `150M` `-31 bp` deletion reads at
    ///      `chr21:43057987` rescue the clean `-31 bp` deletion at `k = 31` and `k = 55` while
    ///      blocking the upstream `3`-copy pure-reference repeat collapse (`43057861` `-62 bp`).
    ///    - `chr21:45483880-45484220` (`341 bp`): verbatim STR micro-indel reads (`14M2D31M2I64M2D39M`,
    ///      `104M2I31M4D13M`) cannot chain unthreaded turns into the false `-147 bp` (`45483909`) collapse.
    ///    - `chr21:42904600-42905050` (`451 bp`): Alu 1 SNP reads creating a `6 bp` homology bridge
    ///      into Alu 2 without single-read co-threading across `[229, 532]` cannot emit the `-304 bp`
    ///      (`42904657`) Alu 1 -> Alu 2 repeat-collapse chimera.
    #[test]
    fn hg008_sv169_homopolymer_self_loop_and_hg002_repeat_collapse_guards() {
        use crate::sv_align::{align_anchored_contig_to_ref, DEFAULT_SV_ALIGN_CONFIG};

        // --- Part 1: HG008 C03-D1 SV_169 (+129 bp homopolymer self-loop insertion) ---
        const SV169_REF_START1: Pos1 = Pos1(125_899_550);
        const SV169_REF_211: &[u8] = b"ATATGCTATGTTGTGAAATACATCACTCTATCATTTTCAGAATTTGACAAGAGAAAACCAATGAGAAATAAGAAATAGTATAGAGGATTAATATTCCAATGAATAAGTAGAAATTAACTGATACATATTTATAATTATAAATCCTATGAACAGATAACATATTCTTTTTTTAGATGCATGAAGACTTTACAAACAAAAAAATCAGTTGTAC";

        const SV169_CLIPPED_READS: &[(&[u8], &[u8])] = &[
            (
                b"AATATGCTATGTTGTGAAATACATCACTCTATCATTTTCAGAATTTGACAAGAGAAAACCAATGAGAAATAAGAAATAGTATAGAGGATTAATATTCCAATGAATTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTT",
                b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF,F:FFFFFFF",
            ),
            (
                b"ATATGCTATGTTGTGAAATACATCACTCTATCATTTTCAGAATTTGACAAGAGAAAACCAATGAGAAATAAGAAATAGTATAGAGGATTAATATTCCAATGAATTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTT",
                b"FFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFF::FFFFFFFFFFFFFFFF:FFFFFFFF:F:FFFFFFF,FFFFFFFFFFFFFFFFFF,F:FF,F:FF::,:F:FFFFF:F:,FFFF,:F,FFFF:,FFFF:,F,::F,F:F",
            ),
            (
                b"CATCACTCTATCATTTTCAGAATTTGACAAGAGAAAACCAATGAGAAATAAGAAATAGTATAGAGGATTAATATTCCAATGAATTTTTTTTTTTTGTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTGTGTTTGTTTTTTTTTTTT",
                b",FF:FFFF:FFFF:F,FFFFF:::FFFFFF:FFFFFF,FF::,F,FFFFFFFFF:FFFFF,F:FFFFFFFFFFFFF,FFF:,FF,F:,FFF:F,F,FF,:F:FFFFFF:FFFF:F:FF,FFF:::FF,,F::,F,F,F,FFFF,,F:F,:,",
            ),
            (
                b"ATCACTCTATCATTTTCAGAATTTGACAAGAGAAAACCAATGAGAAATAAGAAATAGTATAGAGGATTAATATTCCAATGAATTTTTTTTTTTTTTTTTTTTTTTTTTTATTGTTATTTGTTTTTTTTTTGTTTTTTTTTTTTTTTTTTTT",
                b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF::FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFF,FFFFFFFFFF:FFFFFFFFFF:F,:F,FF,FF:,FF:F,FFFFF,,FF:FFFFF::FFF,FF::F",
            ),
            (
                b"ATCACTCTATCATTTTCAGAATTTGACAAGAGAAAACCAATGAGAAATAAGAAATAGTATAGAGGATTAATATTCCAATGAATTTTTTTTTTTTTTTTTTTTTTTTTTTATTATTGTTTGTTTTATTTTTGTTTTTTTTTTTTTTTTTTTT",
                b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFF,FF,FF,F::,,FF:,FFFFF,FFFFF:FFFFFFFFFF:FFF",
            ),
            (
                b"TTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTATTCTTCTTTGTTTTATTTTTCTTTTTTTTTTTTTTTTTTTTTTTTTTAGAAATTAACTGATACATATTTATAATTATAAATCCTATGAACAGATAACATATTC",
                b"FFFFFFFFFFFF:FFFFFFFFFF,FFFF:FFFFFFFFFFFFFFFFFF,FF,FF,FFF,FFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF",
            ),
            (
                b"TTTTTTTTTTTTTTTTTTTTTTATTCTTCTTTGTTTTATTTTTCTTTTTTTTTTTTTTTTTTTTTTTTTAGAAATTAACTGATACATATTTATAATTATAAATCCTATGAACAGATAACATATTCTTTTTTTAGATGCATGAAGACTTTAC",
                b"::F,F,,FFF,,FFFFF:FFF::F,,FF,:FF:FFFF,FFF,F,F:FF,FFFFFFFFFFFFFFFFFFF,FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF",
            ),
            (
                b"TTTATTCTTCTTTGTTTTATTTTTCTTTTTTTTTTTTTTTTTTTTTTTTTTAGAAATTAAATGATACATATTTATAATTATAAATCCTTTGAACAGATAACATATTCTTTTTTTAGATTCATGAAGACTTTAAAAAAAAAAAAATCAGTTT",
                b"F:FFF:FFFFFFFFFF:FFFFFFFFF:FFFFFFFFFFFFFFFFF:FFFFFF:,FFFFFF:,,,::,:::FFF::FF,::,F:FFF,,,,F,,F::,:::F:F,,:F,FFFF:F:,,::,,F:,,:,,,FFFF,:FF,FFFFFFF,,:,F,,",
            ),
            (
                b"CTTCTTTGTTTTATTTTTCTTTTTTTTTTTTTTTTTTTTTTTTTTAGAAATTAACTGATACATATTTATAATTTTAAATCCAATGAAAATATAACATATTCTTTTTTTAGTTGCATGAAGAATTTAAAAACAAAAAAATCAGTTGTACATA",
                b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF,,:FFF:F:,F,,:F:F,FFFF,,F:F:,:FF::,:,,::,,,,,::FF,F,:FF,FFFFFFF,,,:F,FF,::,F,FF:F,FFF,FF:FFF:,F,,FF,,:,,,,",
            ),
            (
                b"TTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTATTTTTGTTTTTTTTTTTATTTTTTTTTTTTTTTTTTTTTTTTTTAGAAATTAACTGATACATATTTATAATTATAAATCCTATGAACAGATAACATATTCTTTTTT",
                b"::FFF,FF:F:FFFFF:F:FFF:FFFFFFFFFFFFFFFFF,F:,,F:,FF,FFFF,,:FFF,,F:F:FFFFFFFF::FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFF:F",
            ),
            (
                b"TTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTATTCTTTTTTTTATTTTTATTTTTTTTTTTTTTTTTTTTTTTTTTAGAAATTAACTGATACATATTTATAATTATAAATCCTATGAACAGATAACATATTCTTTTTTTAGATGCATGAA",
                b"F,FFFFF::FF,,FFF:FFFFFFFFFFFF,,F,,F,:FFFFFF,,:F:F:,,FFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:F::FFFFFFFFFFFFFFFF",
            ),
            (
                b"TTTTAGAAATTAACTGATACATATTTATAATTATAAATCCTATGAACAGATAACATATTCTTTTTTTAGATGCATGAAGACTTTACAAACAAAAAAATCAGTTGTAC",
                b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF",
            ),
            (
                b"TTTTAGAAATTAACTGATACATATTTATAATTATAAATCCTATGAACAGATAACATATTCTTTTTTTAGATGCATGAAGACTTTACAAACAAAAAAATCAGTTGTAC",
                b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF",
            ),
        ];

        // Raw `1x` verbatim `C03-D1` reads (no artificial duplication!) assemble via `sv_local`'s
        // `k = 21` fallback across BOTH poly-T tracts (`T^49 + 22bp + T^25` -> `+92 bp` = `71.3% >= 70%`).
        let sv169_reads: Vec<AsmRead<'_>> = SV169_CLIPPED_READS
            .iter()
            .map(|&(s, q)| AsmRead::tumor(s, QualSlice::Phred33(q)))
            .collect();
        let sv169_contigs = assemble_local_contigs_at_k(
            SV169_REF_211,
            SV169_REF_START1,
            &sv169_reads,
            21,
            &DEFAULT_SV_ASSEMBLER_CONFIG,
        )
        .expect("SV_169 contigs at k=21");
        assert!(
            !sv169_contigs.is_empty(),
            "SV_169 must assemble on 1x verbatim C03-D1 reads via 1-bp homopolymer self-loop"
        );
        let sv169_best_len = sv169_contigs
            .iter()
            .filter_map(|c| {
                align_anchored_contig_to_ref(
                    SV169_REF_211,
                    SV169_REF_START1,
                    &c.seq,
                    c.ref_anchor_left,
                    c.ref_anchor_right,
                    &DEFAULT_SV_ALIGN_CONFIG,
                )
            })
            .map(|ev| ev.sv_len)
            .max()
            .expect("SV_169 aligned event");
        assert_eq!(
            sv169_best_len, 93,
            "1x verbatim C03-D1 clipped reads must assemble +93 bp (72.1% >= 70% of +129 bp)"
        );

        // Adding spanning reads with an `86-T` run recovers the exact `+129 bp` SV_169 allele at `k = 31`,
        // while a `160-T` unspanned run is strictly capped at `MAX_HOMOPOLYMER_SELF_LOOP_RUN_BP` (`128 bp`).
        let mut full_86_read = b"AGGATTAATATTCCAATGA".to_vec();
        full_86_read.push(b'A');
        full_86_read.extend(std::iter::repeat_n(b'T', 86));
        full_86_read.extend_from_slice(b"ATTCTTCTTTGTTTTATTTTTC");
        full_86_read.extend(std::iter::repeat_n(b'T', 25));
        full_86_read.extend_from_slice(b"TAGAAATTAACTGATACATAT");
        let mut sv169_with_86 = sv169_reads.clone();
        sv169_with_86.push(AsmRead::tumor(&full_86_read, QualSlice::Raw(&[])));
        sv169_with_86.push(AsmRead::tumor(&full_86_read, QualSlice::Raw(&[])));
        let c_86 = assemble_local_contigs_at_k(
            SV169_REF_211,
            SV169_REF_START1,
            &sv169_with_86,
            31,
            &DEFAULT_SV_ASSEMBLER_CONFIG,
        )
        .expect("SV_169 exact +129bp");
        let ev_86 = align_anchored_contig_to_ref(
            SV169_REF_211,
            SV169_REF_START1,
            &c_86[0].seq,
            c_86[0].ref_anchor_left,
            c_86[0].ref_anchor_right,
            &DEFAULT_SV_ALIGN_CONFIG,
        )
        .expect("SV_169 +129bp aligned");
        assert_eq!(ev_86.sv_len, 129);

        let over_160_t = vec![b'T'; 160];
        let mut sv169_with_160 = sv169_reads.clone();
        sv169_with_160.push(AsmRead::tumor(&over_160_t, QualSlice::Raw(&[])));
        let c_128 = assemble_local_contigs_at_k(
            SV169_REF_211,
            SV169_REF_START1,
            &sv169_with_160,
            21,
            &DEFAULT_SV_ASSEMBLER_CONFIG,
        )
        .expect("SV_169 capped at 128-T");
        let max_len_128 = c_128
            .iter()
            .filter_map(|c| {
                align_anchored_contig_to_ref(
                    SV169_REF_211,
                    SV169_REF_START1,
                    &c.seq,
                    c.ref_anchor_left,
                    c.ref_anchor_right,
                    &DEFAULT_SV_ALIGN_CONFIG,
                )
            })
            .map(|ev| ev.sv_len)
            .max()
            .expect("SV_169 128-cap aligned");
        assert_eq!(
            max_len_128,
            129 + (MAX_HOMOPOLYMER_SELF_LOOP_RUN_BP as i32 - 86)
        );

        // --- Part 2: HG002 C01-D1 chr21:43057987 (-31 bp DEL rescued; 43057861 -62 bp repeat collapse killed) ---
        const REF_43057800_START1: Pos1 = Pos1(43_057_800);
        const REF_43057800: &[u8] = b"GCACCCGTTTGAGCTGCCTGTAGGTGACCGGGCACCCGTTTGAGCTGCCTGTAGGTGACCGGGCACCCGTTTGAGCTGCCTGTAGGTGACTGGGCACCCGTTTGAGCTGCCTGTAGGTGACCGCGCACCCGCTTGAGCTGCCTGTAGCTGACCGCGCACCTGTTTGAGCTGCCTGTAGGTGACCGGGTACCTGTTTGAGCTGCCTGTAGGTGACCGCTCACCTGTTTGAGCTGCCTGTAGGTGACCGCGCACCTGTTTGAGCTGCGTGTAGGTGACCGGGCACCTGTTTGAGCTGCCTGTA";
        const DEL31_READS_43057987: &[(&[u8], &[u8])] = &[
            (
                b"CTGTAGGTGACCGCGCACCCGCTTGAGCTGCCTGTAGCTGACCGCGCACCTGTTTGAGCTGCCTGTAGGTGACCGGGTACCTGTTTGAGCTGCCTGTAGGTGACCGCGCACCTGTTTGAGCTGCGTGTAGGTGACCGGGCACCTGTTTGA",
                b"JNNNMNNNMMNMN?NMNNNHNNNNMM>NNNNLMNJNNMNMNMNNFNMMNNNNNNNNNMNMNNMNNNNNNNNNNNNMNLNNNNNNNNNMNNMNNNNNNMNNNMNMNNMNMMMNNNNNNNNNMNNENNNNNNNNNNNMMFMMLDJKLLKLKF",
            ),
            (
                b"GTAGGTGACCGCGCACCCGCTTGAGCTGCCTGTAGCTGACCGCGCACCTGTTTGAGCTGCCTGTAGGTGACCGGGTACCTGTTTGAGCTGCCTGTAGGTGACCGCGCACCTGTTTGAGCTGCGTGTAGGTGACCGGGCACCTGTTTGAGC",
                b"MMMNNMMLNMMGLNMNNMMGNNMMKKMMNLNNNMLJNKMMMNHMNJNMMNNNNNNMMNMNMNNNNNNMNNNNNNNNMNNNNNNNNNNNNNNNNNNNNNNNNMNNMNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNMMMMMMMIIIIIIIF",
            ),
            (
                b"CGCGCACCCGCTTGAGCTGCCTGTAGCTGACCGCGCACCTGTTTGAGCTGCCTGTAGGTGACCGGGTACCTGTTTGAGCTGCCTGTAGGTGACCGCGCACCTGTTTGAGCTGCGTGTAGGTGACCGGGCACCTGTTTGAGCTGCCTGTAG",
                b"K?'=JIML/K3MJMLKK;LM:DGFJG@M<>MKKKNF1NIJNNNMKMLMNNMJNMNLKNDNMMLNNMMLMNKNNNMKNMMKMNMMNMMNNMNMNMN/HMLMNLNMNMNMLMLNMNNMNNNMMNMLMNDNMMENNNMMMMMMMMJIIIIIIF",
            ),
            (
                b"GCTTGAGCTGCCTGTAGCTGACCGCGCACCTGTTTGAGCTGCCTGTAGGTGACCGGGTACCTGTTTGAGCTGCCTGTAGGTGACCGCGCACCTGTTTGAGCTGCGTGTAGGTGACCGGGCACCTGTTTGAGCTGCCTGTAGGTGACTGCG",
                b"FIIIIIIIMMMMMMMNNNNNNNNMNNNNNNNNNMNNNNNNMNNNNNNNNNNNNNNMNNNNNNLMNNNNNMMNNNNMNNMMMMNNNNNNNNNNNNNNNNNLNNMNNNMNNNNMMNNNNMNNNNNNNNNNNNNNNMNNNLNNMNMFNNNMMM",
            ),
            // Wildtype haplotype-2 reads across the locus:
            (
                b"AGGTGACCGCGCACCCGCTTGAGCTGCCTGTAGCTGACCGCGCACCTGTTTGAGCTGCCTGTAGGTGACCGGGTACCTGTTTGAGCTGCCTGTAGGTGACCGCTCACCTGTTTGAGCTGCCTGTAGGTGACCGCGCACCTGTTTGAGCTG",
                b"FIIIIIIIMMMMMMMNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNMNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNMMNNMNNNNNNNNNNMNM",
            ),
            (
                b"GTGACCGCGCACCCGCTTGAGCTGCCTGTAGCTGACCGCGCACCTGTTTGAGCTGCCTGTAGGTGACCGGGTACCTGTTTGAGCTGCCTGTAGGTGACCGCTCACCTGTTTGAGCTGCCTGTAGGTGACCGCGCACCTGTTTGAGCTGCG",
                b"GLLLLLLLMMMMMMMNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNMLNNNNNMNNNNNNNNNNNNMNNNNNNNNNNNNNMNMNNNNNNNNMNNNNNMNN",
            ),
        ];
        let reads_43057987: Vec<AsmRead<'_>> = DEL31_READS_43057987
            .iter()
            .map(|&(s, q)| AsmRead::tumor(s, QualSlice::Phred33(q)))
            .collect();
        for k_test in [31usize, 55usize] {
            let contigs_987 = assemble_local_contigs_at_k(
                REF_43057800,
                REF_43057800_START1,
                &reads_43057987,
                k_test,
                &DEFAULT_SV_ASSEMBLER_CONFIG,
            )
            .expect("43057987 assembly");
            assert!(
                !contigs_987.is_empty(),
                "43057987 -31D must assemble at k={k_test}"
            );
            for c in &contigs_987 {
                let ev = align_anchored_contig_to_ref(
                    REF_43057800,
                    REF_43057800_START1,
                    &c.seq,
                    c.ref_anchor_left,
                    c.ref_anchor_right,
                    &DEFAULT_SV_ALIGN_CONFIG,
                )
                .expect("43057987 aligned");
                assert_eq!(
                    (ev.pos, ev.sv_len),
                    (Pos1(43_057_987), -31),
                    "k={k_test} must rescue clean -31D at 43057987 without -62D/-93D 43057861 repeat collapse"
                );
            }
        }

        // --- Part 3: HG002 C01-D1 chr21:45483909 STR micro-indels emit zero >=30bp SV collapses ---
        const REF_45483880_START1: Pos1 = Pos1(45_483_880);
        const REF_45483880: &[u8] = b"CTCCAGCATATGTACACATGCACACACACACCTCTCCAGCATATGTACACATGCACACACACCTCTCCAGCATATGTACACATGCACACACACACCTCTCCAGCATATGTACACATGCACACACACCTCTCCAGCATATGTACACATGCACACACACACCTCTCCAGCATATGTACACACACACACACTTCTCCAGCATATGTACACACACACACCTCTCCAGCATATGTGCACACGCACACACACCTCTCCAGCGTATGTACACACACACCTCTCCAGCATATGTACACGCGCACACACCTCTCCAGCATATGTGCACACACACATAGGCACACACATCT";
        const READS_45483909: &[(&[u8], &[u8])] = &[
            (
                b"CATATGTACACATGCACACACACCTCTCCAGCATATGTACACATGCACACACACACCTCTCCAGCATATGTACACATGCACACACACACCTCTCCAGCATATGTACACATGCACACACCTCTCCAGCATATGTACACATGCACATACACA",
                b"GLLLLLLLMMMMMMMNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNKNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNMNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNN",
            ),
            (
                b"CATATGTACACATGCACACACACCTCTCCAGCATATGTACACATGCACACACACACCTCTCCAGCATATGTACACATGCACACACACACCTCTCCAGCATATGTACACATGCACACACCTCTCCAGCATATGTACACATGCACATACACA",
                b"NNNNNNNNNNNNNNNNNNMNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNMNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNMNNNNNNNNNNNNNNNNNNNNNNNNMMMMLLLLLLLG",
            ),
            (
                b"ATGTACACATGCACACACACCTCTCCAGCATATGTACACATGCACACACACACCTCTCCAGCATATGTACACATGCACACACACACCTCTCCAGCATATGTACACATGCACACACCTCTCCAGCATATGTACACATGCACATACACACCT",
                b"LMMMMMMMMMMMMMNINLNNMNMNMNNNNNNNNNNNMNNNNMLNNNNNINLNNMNMNNNNNMNNNNNNNMNNNNNNNMNLNLNJNMNNMNNMMNMNNNNNNNMNNNNNNN?NMNNMNMNNMNNMNNNNNNNNNNNMMMMMMMIIIIIIIF",
            ),
            (
                b"ACACATGCACACACACACCTCTCCAGCATATGTACACATGCACACACACCTCTCCAGCATATGTACACATGCACACACACACCTCTCCAGCATATGTACACATGCACACACACACCTCTCCAGCATATGTACACATGCACACACCTCTCC",
                b"NNNMNNNMNNNNNHNLNNNNNNNNNNMNNNMNNNNNNNNNNNNNLNNNMNNNNMMNNNNNNNNNNNNNNNNNNNNNNLNMNNMNNNNNNNNNNNNNNNNNNNNNNNNNMNLNMNMNNMNMNNNNNNNNNNNNNNNMMMMLMMIIIIIIIF",
            ),
            (
                b"ACATGCACACACACACCTCTCCAGCATATGTACACATGCACACACACCTCTCCAGCATATGTACACATGCACACACACACCTCTCCAGCATATGTACACATGCACACACACACCTCTCCAGCATATGTACACATGCACACACCTCTCCAG",
                b"GLLLLLLLMMMMMMNNNNNNNNNMNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNMNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNMNNNNNNNNNNNNNNNNNNMNNNNNNNNNNNNNKNNNNNNNNNNNNNNM",
            ),
        ];
        let asm_45483909: Vec<AsmRead<'_>> = READS_45483909
            .iter()
            .map(|&(s, q)| AsmRead::tumor(s, QualSlice::Phred33(q)))
            .collect();
        let contigs_45483909 = assemble_local_contigs(
            REF_45483880,
            REF_45483880_START1,
            &asm_45483909,
            &DEFAULT_SV_ASSEMBLER_CONFIG,
        )
        .expect("45483909 assembly");
        for c in &contigs_45483909 {
            if let Some(ev) = align_anchored_contig_to_ref(
                REF_45483880,
                REF_45483880_START1,
                &c.seq,
                c.ref_anchor_left,
                c.ref_anchor_right,
                &DEFAULT_SV_ALIGN_CONFIG,
            ) {
                assert!(
                    ev.sv_len.unsigned_abs() < 30,
                    "45483909 STR micro-indels must never collapse into a >=30bp SV, got {:?}",
                    (ev.pos, ev.sv_len)
                );
            }
        }

        // --- Part 4: HG002 C01-D1 chr21:42904657 unthreaded Alu 1 -> Alu 2 homology jump blocked ---
        const REF_42904500_START1: Pos1 = Pos1(42_904_500);
        const REF_42904500: &[u8] = b"TTTTTTTTTTGAGATGGTGTCTTGCTCTGTTGCCCAGGTAGAGTGCAGTGGCGCGATCTCTGCTCACTACAACTTCCATCTCAAGCACTTCCCCTGCCTCAGCCTCCCAAGTAGCTGAGATTACAGGCGCAGGCCACCACACCTGGCTAATTTTTTTTGTATTTTTAGTAGAGATGGGGTTTCACCGTGTTGGCCAGGCTGGCCTCGAACTCCTGACCTCAGGCAATTCACCCGCCTCGGCCTCCCAAAGTGCTGGGATTACAGGCATGAGCAACCCCACCCTGCTTAACCTTCATCTTTTTTTTTTTTTGAGACAGAGTCTTGCTCCATCTCCAGGCTGGAGTGTAATGGTGCAATCTTGGCTCACTGCAACCTCTGCCTCCCAGGTTCAAGCCATTCTCCTGCCTCAGCCTCCTGAGTAGCTGGGATTACAGTCCCCCACCACCATGTCCAGCTAATTTTTGTATTTTTAGTAGAGACGGGGTTTCACCATGTTGGCCAGGATGGTCTCAATCTCCTGACCTCATGATCAGCCTGCCTCGGCCTCCCAA";
        const VERBATIM_42904657_READS: &[(&[u8], &[u8])] = &[
            (
                b"GAGATGGTGTCTTGCTCTGTTGCCCAGGTAGAGTGCAGTGGCGCGATCTCTGCTCACTACAACTTCCATCTCAAGCACTTCCCCTGCCTCAGCCTCCCAAGTAGCTGAGATTACAGGCGCAGGCCACCACACCTGGCTAATTTTTTTGTA",
                b"NNNNNNNMNLMNNNNNNJNNNNNNNNNNNNNNNMNNNNNNNMNMNNNMNNNNMNNNNNNNNNNNNNNNNNNNNNNNNNNMNNNNNNNMNNNNNNNNNNMNNNNMNNNNINNNMNNNNMNLNNLNMMNMNNNNNNNMMMMMMMIJIIIIIF",
            ),
            (
                b"AGATGGTGTCTTGCTCTGTTGCCCAGGTAGAGTGCAGTGGCGCGATCTCTGCTCACTACAACTTCCATCTCAAGCACTTCCCCTGCCTCAGCCTCCCAAGTAGCTGAGATTACAGGCGCAGGCCACCACACCTGGCTAATTTTTTTGTAT",
                b"MMNMNNMMKNNNNMNJNNNMMNNNNMNNNNNNNMNNNNNNMMNNNMMNMNNMNMNNNNNMNNNNNNNNMNMNNNNNMNNNMNNNNNNNNMMNMNLNNNNNNNNNNNNMNNNNNNNNNNKNNMNMNLLNMNNNNNNMMMMMMMIIIIIIIF",
            ),
            (
                b"GATGGTGTCTTGCTCTGTTGCCCAGGTAGAGTGCAGTGGCGCGATCTCTGCTCACTACAACTTCCATCTCAAGCACTTCCCCTGCCTCAGCCTCCCAAGTAGCTGAGATTACAGGCGCAGGCCACCACACCTGGCTAATTTTTTTGTATT",
                b"GLLLLLLLMMMNMMMNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNN",
            ),
            (
                b"TGGTGTCTTGCTCTGTTGCCCAGGTAGAGTGCAGTGGCGCGATCTCTGCTCACTACAACTTCCATCTCAAGCACTTCCCCTGCCTCAGCCTCCCAAGTAGCTGAGATTACAGGCGCAGGCCACCACACCTGGCTAATTTTTTTGTATTTT",
                b"FLLKKKKKMMMMMMMNNNNNNNNNNNNNNNNNNNNNNNNNLNNNNNNNNNNNNNNNNNNNMNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNMNNNMNNNNNNNNNNNNNNMNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNMM",
            ),
            (
                b"TGGTGTCTTGCTCTGTTGCCCAGGTAGAGTGCAGTGGCGCGATCTCTGCTCACTACAACTTCCATCTCAAGCACTTCCCCTGCCTCAGCCTCCCAAGTAGCTGAGATTACAGGCGCAGGCCACCACACCTGGCTAATTTTTTTGTATTTT",
                b"GLLLLLLLMMMMMMMNNNNNNNNNNNNNNNNNNNNIKNNNMNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNMNNNNNNNNNNNNNNNNNN",
            ),
            (
                b"CTGGGATTACAGGCATGAGCAACCCCACCCTGCTTAACCTTCATCTTTTTTTTTTTTTGAGACAGAGTCTTGCTCCATCTCCAGGCTGGAGTGTAATGGTGCAATCTTGGCTCACTGCAACCTCTGCCTCCCAGGTTCAAGCCATTCTCC",
                b"NNNNNNNNNNNNNNNNNNNNNNNMKNNNNMNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNMNKNNNMNLNNNNNNNNNNNNNNNNNNNNNNNNNNNNNMNNNKNNJNNMMNMNNLKNBHNNNNMNMMMMILLLLKLIG",
            ),
            (
                b"GGATTACAGGCATGAGCAACCCCACCCTGCTTAACCTTCATCTTTTTTTTTTTTTGAGACAGAGTCTTGCTCCATCTCCAGGCTGGAGTGTAATGGTGCAATCTTGGCTCACTGCAACCTCTGCCTCCCAGGTTCAAGCCATTCTCCTGC",
                b"GLLLLLLLMMMMNMMNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNN",
            ),
        ];
        let alu_reads: Vec<AsmRead<'_>> = VERBATIM_42904657_READS
            .iter()
            .map(|&(s, q)| AsmRead::tumor(s, QualSlice::Phred33(q)))
            .collect();
        let mut all_42904657 = assemble_local_contigs(
            REF_42904500,
            REF_42904500_START1,
            &alu_reads,
            &DEFAULT_SV_ASSEMBLER_CONFIG,
        )
        .expect("42904657 multi-k assembly");
        all_42904657.extend(
            assemble_local_contigs_at_k(
                REF_42904500,
                REF_42904500_START1,
                &alu_reads,
                21,
                &DEFAULT_SV_ASSEMBLER_CONFIG,
            )
            .expect("42904657 k=21 assembly"),
        );
        for c in &all_42904657 {
            if let Some(ev) = align_anchored_contig_to_ref(
                REF_42904500,
                REF_42904500_START1,
                &c.seq,
                c.ref_anchor_left,
                c.ref_anchor_right,
                &DEFAULT_SV_ALIGN_CONFIG,
            ) {
                assert!(
                    ev.sv_len.unsigned_abs() < 30,
                    "unthreaded Alu 1 -> Alu 2 homology jump must never emit a ~300bp deletion, got {:?}",
                    (ev.pos, ev.sv_len)
                );
            }
        }
    }

    /// Real-data provenance:
    /// Verbatim `GRCh38.d1.vd1.fa` *FLT3* (`chr13:28033853-28034320`), *CALR*
    /// (`chr19:12943650-12943938`), and `GIAB HG002` `m0_sink_dup.json` reference slices paired
    /// with clinical `C08-D3` AML *FLT3*-ITD cohorts (`SRR15006484`, `SRR15006504`, `SRR15006376`).
    #[test]
    fn sv_asm_window_caps_report_kmers_paths_and_search_truncation() {
        let reads_69: Vec<AsmRead<'_>> = SRR15006504_69BP_READS
            .iter()
            .map(|r| r.as_tumor())
            .collect();
        // Clean run: zero caps triggered.
        let (clean_contigs, clean_caps) = assemble_local_contigs_with_caps(
            FLT3_REF_SEQ,
            FLT3_START1,
            &reads_69,
            &DEFAULT_SV_ASSEMBLER_CONFIG,
        )
        .unwrap();
        assert!(!clean_contigs.is_empty());
        assert_eq!(clean_caps, AsmWindowCaps::default());
        assert!(!clean_caps.any());

        // 1. `graph_kmers_capped`: spine + read edges exceed `max_graph_kmers = 100`.
        let cap100_cfg = SvAssemblerConfig {
            max_graph_kmers: 100,
            ..DEFAULT_SV_ASSEMBLER_CONFIG
        };
        let (km_contigs, km_caps) =
            assemble_local_contigs_with_caps(FLT3_REF_SEQ, FLT3_START1, &reads_69, &cap100_cfg)
                .unwrap();
        assert!(km_contigs.is_empty());
        assert!(km_caps.graph_kmers_capped);

        // 2. `candidate_paths_capped`: 5 pooled ITD subclones capped at `max_candidate_paths = 2`.
        let mut all_five_reads: Vec<AsmRead<'_>> = Vec::new();
        for r in SRR15006484_57BP_READS {
            all_five_reads.push(r.as_tumor());
        }
        for r in SRR15006504_69BP_READS {
            all_five_reads.push(r.as_tumor());
        }
        for r in SRR15006376_75BP_MUT_READS {
            all_five_reads.push(r.as_tumor());
        }
        let cap2_cfg = SvAssemblerConfig {
            max_candidate_paths: 2,
            ..DEFAULT_SV_ASSEMBLER_CONFIG
        };
        let (p2_contigs, p2_caps) =
            assemble_local_contigs_with_caps(FLT3_REF_SEQ, FLT3_START1, &all_five_reads, &cap2_cfg)
                .unwrap();
        assert_eq!(p2_contigs.len(), 2);
        assert!(p2_caps.candidate_paths_capped);
        assert!(!p2_caps.graph_kmers_capped);

        // 3. `search_truncated`: 295 independent `0 bp` SNP bubbles (`13 bp` spacing at `k = 12`
        //    across the `3,914 bp` GRCh38 composite spine deduplicated to unique `11`-mer nodes)
        //    have only ONE `len_delta == 0` bucket (emitting `MAX_PATHS_PER_LEN_DELTA = 8 < 32`
        //    candidates total, never tripping `candidate_paths_capped`) while generating `> 2,300
        //    > 2,048` consecutive stale pops (`MAX_STALE_EXPANSIONS_AFTER_SINK_SATURATION`).
        const DUP_SR1_REF_BP1: &[u8] = b"CCAACACGGTGAAACCCCATCTCTACTAAAAATACAAAAAGTTAGCCGAGCATGGTGGCACACACCTGTAATCTCAGCTACTCAGGAGGCTGAGGCAAGAAAATCCCTTGATCTGGGGAGGTGGAAATTGCATGAGCTGAGATTGCACCACTGCACTCCAGCCTGGGTGACAGAGTTAGACTCCATCTCAAAAAAAAAAAAAAAGAATTTTGAAGCTTCTTAATTCCATTTATTTAAGACATTATTCTCATTGGGATTACGGGGGAATCCCTGAATTTTGGTAAAAACAAATCCAAGTCACAAAATCAGAAAAAAAAAGGGAAGATATAGGATGATGCGTTTCATTCTTCATATGAATATGCATTTTACAAATATATAACTAAGACCAATTTTGGATTTAT";
        const DUP_SR1_BP2_LEFT: &[u8] = b"TTCTACACCTGGGGCTGCCTTGCCCCCTCTTGCTAACTGCCTGGTGGTAACTTGGCACTCCACTTAGTTACTACTTAACGTTACAGCTCACCCTTTTTTACATCATATTTATGAAGCATTAAATATTCTAAAAGTGGCCGGGTGCAGTGATTCATGCCTGTAATCTCAGCACTTTGGGAGGCCAAAGCGGGCGGATCATG";
        const DUP_SR0_REF_BP1: &[u8] = b"TTTTTTTTTGAGATGGAGTCTGCTCTGTCGGCCAGGCTGGAGTGCAGTGGCACGATCTCGGCTCACTGCAAGCTCTGCAACCCGGATTCACGACATTCTCACGCCTCAGCCTCCCGAGTAGCTGGGACTACAGGTGCCTGCCACCACGACAGGCTACTTTTGTTTTTGTATTTTTAGTAGAGACGGGGTTTCACCGTGTAGCCAGGATGGTCTCCATCTCCTGACCTTGTGACCTGCCCACCTCGGCCTCCCAAAGTGCTGGGATTACAGGCGTGAGCCACTGCACCCGGCCTGCGTTTGTTAAAAAACAAAGAATCTCACAGCACAAAGAGTGTCACTTAATATATGCAAATTTTAAAACAACAACAACAACAAAGTAGGTGTTCTGGGGATCCTGGGAT";
        const DUP_SR0_BP2_LEFT: &[u8] = b"GGGGCCAGGAGCGGCTCTGTCAAGCAGGCCATGTGGCAGGGAGCCCCCCACGTTCCGCTGTAAGGAGCCCTGCCAGCCCGATAGCGCCTCAGTAGCAGGTGCCACCTGCACGCCGTGCTGGGCGAAGCGCAGCCAGGGCGGTTTCCTGCCTCGCGTGCCTCCCAGGTCTGCTGAGTTGCGCATGCGCTGTTGCCTAACGG";
        const ALT_BASES: [u8; 4] = [b'A', b'C', b'G', b'T'];

        let mut fwd_half = Vec::with_capacity(1_957);
        fwd_half.extend_from_slice(FLT3_REF_SEQ);
        fwd_half.extend_from_slice(CALR_REF_SEQ);
        fwd_half.extend_from_slice(DUP_SR1_REF_BP1);
        fwd_half.extend_from_slice(DUP_SR1_BP2_LEFT);
        fwd_half.extend_from_slice(DUP_SR0_REF_BP1);
        fwd_half.extend_from_slice(DUP_SR0_BP2_LEFT);
        let mut rev_half = fwd_half.clone();
        reverse_complement(&mut rev_half);
        let mut real_3914_ref = Vec::with_capacity(3_914);
        real_3914_ref.extend_from_slice(&fwd_half);
        real_3914_ref.extend_from_slice(&rev_half);

        // Ensure every 10-mer (`k - 1` at `k = 11`) on the spine is unique and homopolymer-free
        // so no repeat or 1-bp self-loop collapses branch nodes or creates non-zero `len_delta`.
        let mut seen_10mers: BTreeSet<Vec<u8>> = BTreeSet::new();
        for idx in 9..real_3914_ref.len() {
            let is_homopoly = real_3914_ref[idx] == real_3914_ref[idx - 1]
                && real_3914_ref[idx] == real_3914_ref[idx - 2];
            if is_homopoly || seen_10mers.contains(&real_3914_ref[idx - 9..=idx]) {
                let orig = real_3914_ref[idx];
                for cand_b in ALT_BASES {
                    if cand_b == orig {
                        continue;
                    }
                    real_3914_ref[idx] = cand_b;
                    let still_hp = real_3914_ref[idx] == real_3914_ref[idx - 1]
                        && real_3914_ref[idx] == real_3914_ref[idx - 2];
                    if !still_hp && !seen_10mers.contains(&real_3914_ref[idx - 9..=idx]) {
                        break;
                    }
                }
            }
            seen_10mers.insert(real_3914_ref[idx - 9..=idx].to_vec());
        }

        let mut snp_tiles: Vec<Vec<u8>> = Vec::with_capacity(320);
        for b_idx in 0..320usize {
            let pos = 25 + b_idx * 12;
            let mut tile = real_3914_ref[pos - 10..=pos + 10].to_vec();
            let orig = tile[10];
            let mut found = false;
            for step in 1..=3usize {
                let alt_b = ALT_BASES[((base_2bit(orig) as usize) + step) & 3];
                tile[10] = alt_b;
                let collides = (1..=10).any(|s| {
                    seen_10mers.contains(&tile[s..s + 10])
                        || tile[s - 1..s + 9] == tile[s..s + 10]
                        || tile[s..s + 10] == tile[s + 1..s + 11]
                });
                if !collides {
                    for s in 1..=10 {
                        seen_10mers.insert(tile[s..s + 10].to_vec());
                    }
                    found = true;
                    break;
                }
            }
            if found {
                snp_tiles.push(tile);
            }
        }
        let mut bubble_reads: Vec<AsmRead<'_>> = Vec::with_capacity(320 * 4 + 24);
        for _ in 0..8 {
            bubble_reads.push(AsmRead::tumor(&real_3914_ref, QualSlice::Raw(&[])));
        }
        for (b_idx, tile) in snp_tiles.iter().enumerate() {
            let copies = if b_idx + 8 >= snp_tiles.len() { 6 } else { 4 };
            for _ in 0..copies {
                bubble_reads.push(AsmRead::tumor(tile, QualSlice::Raw(&[])));
            }
        }
        let (_, trunc_expansions, meta_caps) = assemble_single_k_with_meta(
            &real_3914_ref,
            FLT3_START1,
            &bubble_reads,
            11,
            &DEFAULT_SV_ASSEMBLER_CONFIG,
        );
        let (trunc_contigs, trunc_caps) = assemble_local_contigs_at_k_with_caps(
            &real_3914_ref,
            FLT3_START1,
            &bubble_reads,
            11,
            &DEFAULT_SV_ASSEMBLER_CONFIG,
        )
        .unwrap();
        assert_eq!(
            trunc_caps, meta_caps,
            "wrapper caps must match single-k caps"
        );
        assert!(
            trunc_caps.search_truncated,
            "expected search_truncated with cands={}, expansions={trunc_expansions}, caps={trunc_caps:?}",
            trunc_contigs.len()
        );
        assert!(!trunc_caps.candidate_paths_capped);
    }

    /// Real-data provenance:
    /// Verbatim `GRCh38.d1.vd1.fa` *FLT3* (`chr13:28033853-28034320`) and `C08-D3 SRR15006376`
    /// multi-allelic *FLT3*-ITD subclone reads (`+75 bp`, `+126 bp`, `+213 bp`).
    #[test]
    fn srr15006376_multi_k_merged_pool_preserves_126bp_subclone_under_snp_crowding() {
        use crate::sv_align::{align_anchored_contig_to_ref, DEFAULT_SV_ALIGN_CONFIG};

        // Real-data regression (`C08-D3 SRR15006376`): when the `126 bp` *FLT3*-ITD subclone
        // (`chr13:28034054`, `125 bp` dup + `'G'`) is reduced to `min_edge_support = 2` at `k = 31`
        // (and absent at `k >= 55`), nearby higher-support `len_delta == 0` SNP bubbles and
        // dominant `+213 bp` / `+75 bp` subclone witnesses across `[31, 55, 75, 95]` easily exceed
        // `MAX_CANDIDATE_PATHS = 32` in the pooled multi-`k` list. Verify that
        // `select_diversified_merged_candidates` preserves all three clinical ITD subclones
        // (`+213 bp`, `+126 bp`, `+75 bp`).
        let mut pooled: Vec<AsmRead<'_>> = Vec::new();
        for _ in 0..3 {
            pooled.extend(to_tumor_reads(SRR15006376_75BP_MUT_READS));
            pooled.extend(to_tumor_reads(SRR15006376_213BP_MUT_READS));
        }
        // Keep `SRR15006376_126BP_MUT_READS` at `1x` (`min_edge_support = 2..3` at `k = 31`,
        // absent at `k >= 55`), matching `SRR15006376` where `+126 bp` only assembles at `k = 31`.
        pooled.extend(to_tumor_reads(SRR15006376_126BP_MUT_READS));
        pooled.extend(to_tumor_reads(SRR15006376_WT_READS));

        // Add four independent `151 bp` (`75 bp` left + `1 bp` SNP + `75 bp` right) `len_delta == 0`
        // germline/background SNPs (`2^4 - 1 = 15` equal-len combinations plus `16` `+213 bp` and
        // `16` `+75 bp` SNP-perturbed witnesses across `k = 31, 55, 75` = `> 40 > 32` candidates)
        // each with higher edge support (`6` reads) than the `k = 31` `+126 bp` subclone.
        let mut snp_tiles: Vec<Vec<u8>> = Vec::new();
        for snp_off in [85usize, 145, 315, 385] {
            let mut tile = FLT3_REF_SEQ[snp_off - 75..=snp_off + 75].to_vec();
            tile[75] = match tile[75] {
                b'A' => b'G',
                b'G' => b'A',
                b'C' => b'T',
                _ => b'C',
            };
            snp_tiles.push(tile);
        }
        for tile in &snp_tiles {
            for _ in 0..6 {
                pooled.push(AsmRead::tumor(tile, QualSlice::Raw(&[])));
            }
        }

        let cfg = SvAssemblerConfig {
            min_edge_support: 2,
            ..DEFAULT_SV_ASSEMBLER_CONFIG
        };
        let (contigs, caps) =
            assemble_local_contigs_with_caps(FLT3_REF_SEQ, FLT3_START1, &pooled, &cfg)
                .expect("SRR15006376 multi-k pooled assembly");
        assert_eq!(contigs.len(), cfg.max_candidate_paths);
        assert!(caps.candidate_paths_capped);

        let mut aligned_sv_lens: BTreeSet<i32> = BTreeSet::new();
        for c in &contigs {
            if let Some(ev) = align_anchored_contig_to_ref(
                FLT3_REF_SEQ,
                FLT3_START1,
                &c.seq,
                c.ref_anchor_left,
                c.ref_anchor_right,
                &DEFAULT_SV_ALIGN_CONFIG,
            ) {
                if ev.sv_len >= 30 {
                    aligned_sv_lens.insert(ev.sv_len);
                }
            }
        }
        for expected_itd in [75i32, 126, 213] {
            assert!(
                aligned_sv_lens.contains(&expected_itd),
                "expected +{expected_itd}bp FLT3-ITD in top-32 diversified multi-k pool, got {aligned_sv_lens:?}"
            );
        }
    }

    /// Real-data provenance:
    /// Verbatim `GRCh38_GIABv3` `chr21:45483890-45484290` (`401 bp`) reference window and
    /// `GIAB HG002 C01-D1` AVITI `80x` `2x150` reads spanning the `chr21:45484022..45484141` VNTR.
    #[test]
    fn hg002_c01_d1_chr21_45484022_vntr_x_junction_blocks_unthreaded_118bp_collapse() {
        use crate::sv_align::{align_anchored_contig_to_ref, DEFAULT_SV_ALIGN_CONFIG};
        use crate::sv_score::{score_event_reads, ScoreRead, DEFAULT_SV_SCORE_CONFIG};

        // Verbatim `GRCh38_GIABv3` `chr21:45483890-45484290` (`401 bp`) and verbatim `C01-D1`
        // (`HG002` AVITI `80x` `2x150`) reads spanning the `chr21:45484022..45484141` VNTR locus:
        // - `ENTER_4D` (`45483903 92M2D27M4D31M`, `45483917 78M2D27M4D38M7S`): enter the `57 bp`
        //   shared non-reference VNTR repeat `ACACACACACACACCTCTCCAGCATATGTACACACACACACACCTCTCCAGCATATG`
        //   after `-4D` at `45484023` (`U_enter_A`), terminating before `45484141`;
        // - `HAP2_MID` (`45484014 69M2I79M`): traverses the same `57 bp` non-ref VNTR repeat and
        //   exits onto Haplotype 2 (`TGCACACGCACA...`), splitting `U_shared` into an X-junction;
        // - `EXIT_B` (`45484083 2S27M2D29M2I90M`): enters inside `U_shared` and exits onto
        //   `45484141..45484232` (`U_exit_B`, Haplotype 1 `-56 bp` / `-85 bp` deletion landing);
        // - `TRUE_85D` (`45483969 28M2I27M4D93M`): single read co-threading the true `-85 bp`
        //   Haplotype 1 deletion across `45484055..45484141` (`96 bp` exact overlap with `EXIT_B`).
        const REF_45483890_START1: Pos1 = Pos1(45_483_890);
        const REF_45483890: &[u8] = b"TGTACACATGCACACACACACCTCTCCAGCATATGTACACATGCACACACACCTCTCCAGCATATGTACACATGCACACACACACCTCTCCAGCATATGTACACATGCACACACACCTCTCCAGCATATGTACACATGCACACACACACCTCTCCAGCATATGTACACACACACACACTTCTCCAGCATATGTACACACACACACCTCTCCAGCATATGTGCACACGCACACACACCTCTCCAGCGTATGTACACACACACCTCTCCAGCATATGTACACGCGCACACACCTCTCCAGCATATGTGCACACACACATAGGCACACACATCTCCAGCATATGTGCACACACACCTCTCCAGCATATGTGCACACACACACATAGGCACACACATCTCCAGCA";

        const ENTER_4D_READS: &[(&[u8], &[u8])] = &[
            (
                b"ACACACACCTCTCCAGCATATGTACACATGCACACACACCTCTCCAGCATATGTACACATGCACACACACACCTCTCCAGCATATGTACACACACACACACCTCTCCAGCATATGTACACACACACACACCTCTCCAGCATATGTACACA",
                b"FLLLKLLLMMMMMMMNNNNMNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNMNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNN",
            ),
            (
                b"AGCATATGTACACATGCACACACACCTCTCCAGCATATGTACACATGCACACACACACCTCTCCAGCATATGTACACACACACACACCTCTCCAGCATATGTACACACACACACACCTCTCCAGCATATGTACACACACACACCTCTCCA",
                b"GLLLLLLLMMMMMMNNNNNNNNNNNNNNNNNNKNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNLNNNNNNNNNNNNNNNNNNNNNNNNNNNNLNNNNNNNNNNNNNNNNNNNNNNNNNNNNMNNNNNNNNNNNNNNNNNNNNNNNNNN",
            ),
        ];
        const HAP2_MID_READ: (&[u8], &[u8]) = (
            b"CATATGTACACATGCACATACACACCTCTCCAGCATATGTACACACACACACACCTCTCCAGCATATGTACACACACACACACCTCTCCAGCATATGTGCACACGCACACACACCTCTCCAGCGTATGTACACACACACCTCTCCAGCAT",
            b"MMNNNNNNMNNNNNNNNNNNMNNNMNNNNNMNNMNNNNNNNNNNNNNNNMNMNNNNNNNNNNNNNNNNNNMNNNMNNNMNNNMNNNNNMNNMNNNNNNNNNMNNNMNNNFNMNNNNNNMNNNNNNNNNNNNNNNMMMMMMMMIIIIIIIF",
        );
        const EXIT_B_READ: (&[u8], &[u8]) = (
            b"ACACACACACACACCTCTCCAGCATATGTACACACACACACACCTCTCCAGCATATGTACACACACACACCTCTCCAGCATATGTACACGCGCACACACCTCTCCAGCATATGTGCACACACACATAGGCACACACATCTCCAGCATATG",
            b"FLLKLLLKMMMJMMINMK;LNLMNN?BMMNNNNMNNNNNNMNNNNNINNNENNNNNMNNMNNNNNNNNMMNNNNINLKNFNFNNMNNNLNN5NNNNNMNNMNNLNNFLNKANNMKNNINNNNNNNNNLINNNNNNNNNINJNMELNNHNC",
        );
        const TRUE_85D_READ: (&[u8], &[u8]) = (
            b"ACACACCTCTCCAGCATATGTACACATGCACACACACACCTCTCCAGCATATGTACACACACACACACCTCTCCAGCATATGTACACACACACACACCTCTCCAGCATATGTACACACACACACCTCTCCAGCATATGTACACGCGCACA",
            b"FIIIIIIIMMMMMMMNNNNNNNNNNNNMNNNNNNNNNNNNNMNNNNMNNNNNNNNNNNNNNNNNNNNNNNNNNNNMNNNNNNNNNNNNNNNNNNNMNNMNNNNNMNNNNNMMNNNNMNNNMNNNNMMNNNNMMINMNMMMMMMKMDMMMM",
        );

        // 1. Unthreaded X-junction (`ENTER_4D` + `HAP2_MID` + `EXIT_B`, zero single-read co-thread
        //    from `ENTER_4D` to `EXIT_B`) must NEVER assemble a `>= 100 bp` (`-118 bp`) deletion
        //    at any `k` (`[31, 55, 75, 95, 21]`).
        let mut x_junc_reads: Vec<AsmRead<'_>> = Vec::new();
        for &(s, q) in ENTER_4D_READS {
            for _ in 0..2 {
                x_junc_reads.push(AsmRead::tumor(s, QualSlice::Phred33(q)));
            }
        }
        for _ in 0..3 {
            x_junc_reads.push(AsmRead::tumor(
                HAP2_MID_READ.0,
                QualSlice::Phred33(HAP2_MID_READ.1),
            ));
            x_junc_reads.push(AsmRead::tumor(
                EXIT_B_READ.0,
                QualSlice::Phred33(EXIT_B_READ.1),
            ));
        }

        let mut unthreaded_contigs = assemble_local_contigs(
            REF_45483890,
            REF_45483890_START1,
            &x_junc_reads,
            &DEFAULT_SV_ASSEMBLER_CONFIG,
        )
        .expect("45484022 multi-k assembly");
        unthreaded_contigs.extend(
            assemble_local_contigs_at_k(
                REF_45483890,
                REF_45483890_START1,
                &x_junc_reads,
                21,
                &DEFAULT_SV_ASSEMBLER_CONFIG,
            )
            .expect("45484022 k=21 assembly"),
        );
        for c in &unthreaded_contigs {
            if let Some(ev) = align_anchored_contig_to_ref(
                REF_45483890,
                REF_45483890_START1,
                &c.seq,
                c.ref_anchor_left,
                c.ref_anchor_right,
                &DEFAULT_SV_ALIGN_CONFIG,
            ) {
                assert!(
                    ev.sv_len > -100,
                    "unthreaded 45484022 VNTR X-junction must never collapse into -118bp deletion, got {:?}",
                    (ev.pos, ev.sv_len, c.k_used)
                );
            }
        }

        // 2. Adding the single-read co-threaded Haplotype-1 `-85 bp` read (`TRUE_85D_READ`) still
        //    blocks `-118 bp` while reconstructing the true `-85 bp` deletion cleanly, and
        //    `verify_mapped_alt_breakpoint` short-circuits cleanly on overhanging non-crossing reads.
        for _ in 0..3 {
            x_junc_reads.push(AsmRead::tumor(
                TRUE_85D_READ.0,
                QualSlice::Phred33(TRUE_85D_READ.1),
            ));
        }
        let with_true_contigs = assemble_local_contigs(
            REF_45483890,
            REF_45483890_START1,
            &x_junc_reads,
            &DEFAULT_SV_ASSEMBLER_CONFIG,
        )
        .expect("45484022 with true -85D assembly");
        let mut found_true_85d = None;
        for c in &with_true_contigs {
            if let Some(ev) = align_anchored_contig_to_ref(
                REF_45483890,
                REF_45483890_START1,
                &c.seq,
                c.ref_anchor_left,
                c.ref_anchor_right,
                &DEFAULT_SV_ALIGN_CONFIG,
            ) {
                assert!(
                    ev.sv_len > -100,
                    "must still block -118bp X-junction chimera alongside true -85bp read, got {:?}",
                    (ev.pos, ev.sv_len, c.k_used)
                );
                if (-90..=-80).contains(&ev.sv_len) {
                    found_true_85d = Some(ev);
                }
            }
        }
        let ev_85d = found_true_85d.expect("true co-threaded ~85bp deletion must assemble");
        let score_reads = [
            ScoreRead::tumor(
                TRUE_85D_READ.0,
                QualSlice::Phred33(TRUE_85D_READ.1),
                false,
                60,
            )
            .with_span(Pos1(45_483_969), Pos1(45_484_152)),
            ScoreRead::tumor(
                TRUE_85D_READ.0,
                QualSlice::Phred33(TRUE_85D_READ.1),
                true,
                60,
            )
            .with_span(Pos1(45_483_969), Pos1(45_484_152)),
            ScoreRead::tumor(EXIT_B_READ.0, QualSlice::Phred33(EXIT_B_READ.1), false, 60)
                .with_span(Pos1(45_484_083), Pos1(45_484_228)),
        ];
        let sup = score_event_reads(
            REF_45483890,
            REF_45483890_START1,
            &ev_85d,
            &score_reads,
            &DEFAULT_SV_SCORE_CONFIG,
        )
        .expect("score true -85D");
        assert!(sup.passes_margin_gate);
    }

    /// Real-data provenance:
    /// Verbatim `GRCh38.d1.vd1.fa` `chr7:125899550-125899760` (`211 bp`) and `GIAB HG008 C03-D1`
    /// `SV_169` (`+129 bp` compound poly-T/poly-A insertion: unspanned `49 bp` tract + `22 bp`
    /// spacer + spanned `25 bp` tract) in both forward (`T^49 -> T^25`) and reverse-complement
    /// (`A^25 -> A^49`, spanned tract first, unspanned tract second) genomic orientations.
    #[test]
    fn hg008_sv169_homopolymer_self_loop_repeat_count_is_order_symmetric() {
        use crate::sv_align::{align_anchored_contig_to_ref, DEFAULT_SV_ALIGN_CONFIG};

        const SV169_REF_START1: Pos1 = Pos1(125_899_550);
        const SV169_REF_211: &[u8] = b"ATATGCTATGTTGTGAAATACATCACTCTATCATTTTCAGAATTTGACAAGAGAAAACCAATGAGAAATAAGAAATAGTATAGAGGATTAATATTCCAATGAATAAGTAGAAATTAACTGATACATATTTATAATTATAAATCCTATGAACAGATAACATATTCTTTTTTTAGATGCATGAAGACTTTACAAACAAAAAAATCAGTTGTAC";
        const SV169_READS: &[(&[u8], &[u8])] = &[
            (
                b"AATATGCTATGTTGTGAAATACATCACTCTATCATTTTCAGAATTTGACAAGAGAAAACCAATGAGAAATAAGAAATAGTATAGAGGATTAATATTCCAATGAATTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTT",
                b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF,F:FFFFFFF",
            ),
            (
                b"ATATGCTATGTTGTGAAATACATCACTCTATCATTTTCAGAATTTGACAAGAGAAAACCAATGAGAAATAAGAAATAGTATAGAGGATTAATATTCCAATGAATTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTT",
                b"FFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFF::FFFFFFFFFFFFFFFF:FFFFFFFF:F:FFFFFFF,FFFFFFFFFFFFFFFFFF,F:FF,F:FF::,:F:FFFFF:F:,FFFF,:F,FFFF:,FFFF:,F,::F,F:F",
            ),
            (
                b"CATCACTCTATCATTTTCAGAATTTGACAAGAGAAAACCAATGAGAAATAAGAAATAGTATAGAGGATTAATATTCCAATGAATTTTTTTTTTTTGTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTGTGTTTGTTTTTTTTTTTT",
                b",FF:FFFF:FFFF:F,FFFFF:::FFFFFF:FFFFFF,FF::,F,FFFFFFFFF:FFFFF,F:FFFFFFFFFFFFF,FFF:,FF,F:,FFF:F,F,FF,:F:FFFFFF:FFFF:F:FF,FFF:::FF,,F::,F,F,F,FFFF,,F:F,:,",
            ),
            (
                b"ATCACTCTATCATTTTCAGAATTTGACAAGAGAAAACCAATGAGAAATAAGAAATAGTATAGAGGATTAATATTCCAATGAATTTTTTTTTTTTTTTTTTTTTTTTTTTATTGTTATTTGTTTTTTTTTTGTTTTTTTTTTTTTTTTTTTT",
                b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF::FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFF,FFFFFFFFFF:F,:F,FF,FF:,FF:F,FFFFF,,FF:FFFFF::FFF,FF::FFFFFFFFFFF",
            ),
            (
                b"ATCACTCTATCATTTTCAGAATTTGACAAGAGAAAACCAATGAGAAATAAGAAATAGTATAGAGGATTAATATTCCAATGAATTTTTTTTTTTTTTTTTTTTTTTTTTTATTATTGTTTGTTTTATTTTTGTTTTTTTTTTTTTTTTTTTT",
                b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFF,FF,FF,F::,,FF:,FFFFF,FFFFF:FFFFFFFFFF:FFF",
            ),
            (
                b"TTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTATTCTTCTTTGTTTTATTTTTCTTTTTTTTTTTTTTTTTTTTTTTTTTAGAAATTAACTGATACATATTTATAATTATAAATCCTATGAACAGATAACATATTC",
                b"FFFFFFFFFFFF:FFFFFFFFFF,FFFF:FFFFFFFFFFFFFFFFFF,FF,FF,FFF,FFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF",
            ),
            (
                b"TTTTTTTTTTTTTTTTTTTTTTATTCTTCTTTGTTTTATTTTTCTTTTTTTTTTTTTTTTTTTTTTTTTAGAAATTAACTGATACATATTTATAATTATAAATCCTATGAACAGATAACATATTCTTTTTTTAGATGCATGAAGACTTTAC",
                b"::F,F,,FFF,,FFFFF:FFF::F,,FF,:FF:FFFF,FFF,F,F:FF,FFFFFFFFFFFFFFFFFFF,FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF",
            ),
            (
                b"TTTATTCTTCTTTGTTTTATTTTTCTTTTTTTTTTTTTTTTTTTTTTTTTTAGAAATTAAATGATACATATTTATAATTATAAATCCTTTGAACAGATAACATATTCTTTTTTTAGATTCATGAAGACTTTAAAAAAAAAAAAATCAGTTT",
                b"F:FFF:FFFFFFFFFF:FFFFFFFFF:FFFFFFFFFFFFFFFFF:FFFFFF:,FFFFFF:,,,::,:::FFF::FF,::,F:FFF,,,,F,,F::,:::F:F,,:F,FFFF:F:,,::,,F:,,:,,,FFFF,:FF,FFFFFFF,,:,F,,",
            ),
            (
                b"CTTCTTTGTTTTATTTTTCTTTTTTTTTTTTTTTTTTTTTTTTTTAGAAATTAACTGATACATATTTATAATTTTAAATCCAATGAAAATATAACATATTCTTTTTTTAGTTGCATGAAGAATTTAAAAACAAAAAAATCAGTTGTACATA",
                b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF,,:FFF:F:,F,,:F:F,FFFF,,F:F:,:FF::,:,,::,,,,,::FF,F,:FF,FFFFFFF,,,:F,FF,::,F,FF:F,FFF,FF:FFF:,F,,FF,,:,,,,",
            ),
            (
                b"TTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTATTTTTGTTTTTTTTTTTATTTTTTTTTTTTTTTTTTTTTTTTTTAGAAATTAACTGATACATATTTATAATTATAAATCCTATGAACAGATAACATATTCTTTTTT",
                b"::FFF,FF:F:FFFFF:F:FFF:FFFFFFFFFFFFFFFFF,F:,,F:,FF,FFFF,,:FFF,,F:F:FFFFFFFF::FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFF:F",
            ),
            (
                b"TTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTATTCTTTTTTTTATTTTTATTTTTTTTTTTTTTTTTTTTTTTTTTAGAAATTAACTGATACATATTTATAATTATAAATCCTATGAACAGATAACATATTCTTTTTTTAGATGCATGAA",
                b"F,FFFFF::FF,,FFF:FFFFFFFFFFFF,,F,,F,:FFFFFF,,:F:F:,,FFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:F::FFFFFFFFFFFFFFFF",
            ),
            (
                b"TTTTAGAAATTAACTGATACATATTTATAATTATAAATCCTATGAACAGATAACATATTCTTTTTTTAGATGCATGAAGACTTTACAAACAAAAAAATCAGTTGTAC",
                b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF",
            ),
            (
                b"TTTTAGAAATTAACTGATACATATTTATAATTATAAATCCTATGAACAGATAACATATTCTTTTTTTAGATGCATGAAGACTTTACAAACAAAAAAATCAGTTGTAC",
                b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF",
            ),
        ];

        let fwd_reads: Vec<AsmRead<'_>> = SV169_READS
            .iter()
            .map(|&(s, q)| AsmRead::tumor(s, QualSlice::Phred33(q)))
            .collect();
        let fwd_contigs = assemble_local_contigs_at_k(
            SV169_REF_211,
            SV169_REF_START1,
            &fwd_reads,
            21,
            &DEFAULT_SV_ASSEMBLER_CONFIG,
        )
        .expect("forward SV_169 at k=21");
        let fwd_best = fwd_contigs
            .iter()
            .filter_map(|c| {
                align_anchored_contig_to_ref(
                    SV169_REF_211,
                    SV169_REF_START1,
                    &c.seq,
                    c.ref_anchor_left,
                    c.ref_anchor_right,
                    &DEFAULT_SV_ALIGN_CONFIG,
                )
            })
            .max_by_key(|ev| ev.sv_len)
            .expect("forward SV_169 event");

        // Mirror-strand orientation (`A^25` spanned tract visited BEFORE `A^49` unspanned tract):
        let mut rc_ref = SV169_REF_211.to_vec();
        reverse_complement(&mut rc_ref);
        let rc_read_bufs: Vec<(Vec<u8>, Vec<u8>)> = SV169_READS
            .iter()
            .map(|&(s, q)| {
                let mut rs = s.to_vec();
                reverse_complement(&mut rs);
                let mut rq = q.to_vec();
                rq.reverse();
                (rs, rq)
            })
            .collect();
        let rc_reads: Vec<AsmRead<'_>> = rc_read_bufs
            .iter()
            .map(|(s, q)| AsmRead::tumor(s, QualSlice::Phred33(q)))
            .collect();
        let rc_contigs = assemble_local_contigs_at_k(
            &rc_ref,
            SV169_REF_START1,
            &rc_reads,
            21,
            &DEFAULT_SV_ASSEMBLER_CONFIG,
        )
        .expect("reverse-complement SV_169 at k=21");
        let rc_best = rc_contigs
            .iter()
            .filter_map(|c| {
                align_anchored_contig_to_ref(
                    &rc_ref,
                    SV169_REF_START1,
                    &c.seq,
                    c.ref_anchor_left,
                    c.ref_anchor_right,
                    &DEFAULT_SV_ALIGN_CONFIG,
                )
            })
            .max_by_key(|ev| ev.sv_len)
            .expect("reverse-complement SV_169 event");

        let rc_best_contig = rc_contigs
            .iter()
            .max_by_key(|c| c.seq.len())
            .expect("rc best contig");
        assert_eq!(
            rc_best.sv_len,
            fwd_best.sv_len,
            "spanned-first (A^25 -> A^49) and unspanned-first (T^49 -> T^25) must assemble identical sv_len; rc_seq={}",
            String::from_utf8_lossy(&rc_best_contig.seq)
        );
        let rc_spacer = b"GAAAAATAAAACAAAGAAGAAT";
        let sp_pos = rc_best_contig
            .seq
            .windows(rc_spacer.len())
            .position(|w| w == rc_spacer)
            .expect("RC 22-bp spacer present in assembled contig");
        let poly_a_before = rc_best_contig.seq[..sp_pos]
            .iter()
            .rev()
            .take_while(|&&b| b == b'A')
            .count();
        let poly_a_after = rc_best_contig.seq[sp_pos + rc_spacer.len()..]
            .iter()
            .take_while(|&&b| b == b'A')
            .count();
        // Note: `SV169_REF_211` already carries 1 flanking reference `'T'` (`'A'` on RC) on each side,
        // so `25` inserted `'A'`s + `1` reference `'A'` = `26` `'A'`s before the spacer!
        assert_eq!(
            poly_a_before, 26,
            "spanned 5' poly-A tract must stay 25 inserted + 1 ref = 26 bp"
        );
        assert!(
            poly_a_after >= 48,
            "unspanned 3' poly-A tract must expand to ~50 bp instead of collapsing to 21 bp, got {poly_a_after}"
        );
    }

    #[test]
    fn pr4_small_indel_cap_snp_sv_saturation_split_and_eq_len_eviction() {
        assert_eq!(max_paths_for_len_delta(0), MAX_PATHS_PER_LEN_DELTA);
        assert_eq!(
            max_paths_for_len_delta(1),
            MAX_SMALL_INDEL_PATHS_PER_LEN_DELTA
        );
        assert_eq!(
            max_paths_for_len_delta(-29),
            MAX_SMALL_INDEL_PATHS_PER_LEN_DELTA
        );
        assert_eq!(max_paths_for_len_delta(30), MAX_PATHS_PER_LEN_DELTA);
        assert_eq!(max_paths_for_len_delta(-50), MAX_PATHS_PER_LEN_DELTA);

        let ref_span_len = 200usize;
        let ref_span_isize = ref_span_len as isize;
        let active_ref_upper = vec![b'A'; ref_span_len];
        let dummy_kmer = Kmer192::ZERO;
        let ref_edge_offsets: FxHashMap<Kmer192, RefOffsets> = FxHashMap::default();
        let spine = ReferenceSpine {
            active_ref_upper: active_ref_upper.clone(),
            ref_anchor_left: Pos1(1),
            ref_anchor_right: Pos1(ref_span_len as u32),
            source_kmer: dummy_kmer,
            sink_kmer: dummy_kmer,
            source_bytes: vec![b'A'; 30],
            ref_node_bounds: FxHashMap::default(),
            ref_edge_offsets: ref_edge_offsets.clone(),
            ref_fwd_edges: FxHashSet::default(),
            ref_rev_edges: FxHashSet::default(),
            outer_trimmed_ref_edges: FxHashSet::default(),
            edge_tallies: FxHashMap::default(),
            edge_keys: Vec::new(),
        };
        let graph = PrunedGraph {
            num_nodes: 2,
            node_k: 30,
            source_node: 0,
            sink_node: 1,
            active_ref_upper: &active_ref_upper,
            ref_edge_offsets: &ref_edge_offsets,
            node_ref_bounds: vec![Some((0, 0)), Some((ref_span_len - 30, ref_span_len - 30))],
            g_out: vec![Vec::new(), Vec::new()],
            in_deg: vec![0, 0],
            keep_node: vec![true, true],
        };
        assert!(is_eq_len_spine_state(
            &graph,
            1,
            ref_span_len,
            30,
            ref_span_len
        ));
        assert!(!is_eq_len_spine_state(
            &graph,
            1,
            ref_span_len + 40,
            30,
            ref_span_len
        ));

        let empty_compacted = CompactedUnitigs {
            unitigs: Vec::new(),
            branch_unitigs: Vec::new(),
            edge_to_unitig: FxHashMap::default(),
        };
        let path_arena: Vec<PathStep> = Vec::new();
        let mut seen_contigs: FxHashSet<Vec<u8>> = FxHashSet::default();
        let mut len_delta_emitted: FxHashMap<isize, u32> = FxHashMap::default();
        let mut snp_sat = false;
        let mut sv_sat = false;
        let mut caps = AsmWindowCaps::default();
        let mut out_cands: Vec<SingleKCandidate> = Vec::new();

        // Populate 8 equal-length SNP-bubble placeholders (filling `max_candidate_paths = 8`).
        for i in 0..8usize {
            let mut seq = vec![b'A'; ref_span_len];
            seq[10 + i] = b'C';
            out_cands.push(SingleKCandidate {
                contig: AssembledContig {
                    seq: seq.clone(),
                    k_used: 31,
                    ref_anchor_left: Pos1(1),
                    ref_anchor_right: Pos1(ref_span_len as u32),
                    min_edge_support: 5,
                    tumor_support: 50,
                    normal_support: 0,
                },
                n_nonref_unitigs: 1,
                ref_span_len,
            });
            seen_contigs.insert(seq);
        }
        len_delta_emitted.insert(0, MAX_PATHS_PER_LEN_DELTA);

        // A 9th `len_delta == 0` bubble trips `snp_sat` without tripping `sv_sat`.
        let mut snp9 = SearchState::initial(1, ref_span_len, Some(ref_span_len - 30));
        snp9.push_seq = 9;
        snp9.n_nonref_unitigs = 1;
        assert!(!try_emit_sink_candidate(
            &snp9,
            &spine,
            &empty_compacted,
            &path_arena,
            31,
            ref_span_len,
            ref_span_isize,
            8,
            &mut seen_contigs,
            &mut len_delta_emitted,
            &mut snp_sat,
            &mut sv_sat,
            &mut caps,
            &mut out_cands,
        ));
        assert!(snp_sat);
        assert!(!sv_sat);
        assert!(caps.snp_bubble_dedup_capped);
        assert!(!caps.candidate_paths_capped);

        // A `+5 bp` small indel hitting `MAX_SMALL_INDEL_PATHS_PER_LEN_DELTA` (4) must NOT trip
        // `sv_sat` and must NOT evict an equal-length placeholder at `max_candidate_paths = 8`.
        let small_compacted = CompactedUnitigs {
            unitigs: vec![Unitig {
                id: 0,
                target: 1,
                suffix: vec![b'A'; ref_span_len + 5 - 30],
                has_nonref: true,
                min_total_nonref: 6,
                min_tumor_nonref: 6,
                min_normal_nonref: 0,
                ref_start_offsets: Vec::new(),
                homopolymer_self_loop_base: None,
            }],
            branch_unitigs: Vec::new(),
            edge_to_unitig: FxHashMap::default(),
        };
        let small_arena = vec![PathStep {
            parent: None,
            unitig_id: 0,
            repeat_count: 1,
        }];
        len_delta_emitted.insert(5, MAX_SMALL_INDEL_PATHS_PER_LEN_DELTA);
        let mut small_state = SearchState::initial(1, ref_span_len + 5, None);
        small_state.push_seq = 10;
        small_state.path_tail = Some(0);
        small_state.n_nonref_unitigs = 1;
        assert!(!try_emit_sink_candidate(
            &small_state,
            &spine,
            &small_compacted,
            &small_arena,
            31,
            ref_span_len,
            ref_span_isize,
            8,
            &mut seen_contigs,
            &mut len_delta_emitted,
            &mut snp_sat,
            &mut sv_sat,
            &mut caps,
            &mut out_cands,
        ));
        assert!(!sv_sat, "small indel cap must not set sv_sink_saturated");
        len_delta_emitted.insert(5, MAX_SMALL_INDEL_PATHS_PER_LEN_DELTA - 1);
        assert!(!try_emit_sink_candidate(
            &small_state,
            &spine,
            &small_compacted,
            &small_arena,
            31,
            ref_span_len,
            ref_span_isize,
            8,
            &mut seen_contigs,
            &mut len_delta_emitted,
            &mut snp_sat,
            &mut sv_sat,
            &mut caps,
            &mut out_cands,
        ));
        assert!(!sv_sat);
        assert_eq!(
            out_cands
                .iter()
                .filter(|c| c.contig.seq.len() == ref_span_len)
                .count(),
            8,
            "small indel must not evict equal-length placeholder"
        );
        caps.candidate_paths_capped = false;

        // Verify `len_delta != 0` SV path (`+40 bp >= 30`) evicts a `len_delta == 0` placeholder at `max_candidate_paths = 8`.
        let mut sv_suffix = vec![b'A'; ref_span_len + 40 - 30];
        sv_suffix[70] = b'G';
        let sv_compacted = CompactedUnitigs {
            unitigs: vec![Unitig {
                id: 0,
                target: 1,
                suffix: sv_suffix,
                has_nonref: true,
                min_total_nonref: 6,
                min_tumor_nonref: 6,
                min_normal_nonref: 0,
                ref_start_offsets: Vec::new(),
                homopolymer_self_loop_base: None,
            }],
            branch_unitigs: Vec::new(),
            edge_to_unitig: FxHashMap::default(),
        };
        let sv_arena = vec![PathStep {
            parent: None,
            unitig_id: 0,
            repeat_count: 1,
        }];
        let mut sv_state = SearchState::initial(1, ref_span_len + 40, None);
        sv_state.push_seq = 10;
        sv_state.path_tail = Some(0);
        sv_state.n_nonref_unitigs = 1;
        sv_state.min_total_nonref = 6;
        sv_state.min_tumor_nonref = 6;
        assert!(try_emit_sink_candidate(
            &sv_state,
            &spine,
            &sv_compacted,
            &sv_arena,
            31,
            ref_span_len,
            ref_span_isize,
            8,
            &mut seen_contigs,
            &mut len_delta_emitted,
            &mut snp_sat,
            &mut sv_sat,
            &mut caps,
            &mut out_cands,
        ));
        assert_eq!(out_cands.len(), 8);
        assert!(out_cands
            .iter()
            .any(|c| c.contig.seq.len() == ref_span_len + 40));
        assert_eq!(
            out_cands
                .iter()
                .filter(|c| c.contig.seq.len() == ref_span_len)
                .count(),
            7
        );
        assert!(!sv_sat);
        assert!(caps.candidate_paths_capped);
    }
}
