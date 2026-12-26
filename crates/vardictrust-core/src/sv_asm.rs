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
use crate::types::Pos1;
use std::cmp::Ordering;
use std::collections::{BTreeMap, BTreeSet, BinaryHeap};

/// Hard ceiling on distinct `k`-mer edges stored in a single-`k` local graph (`65,536`).
pub const MAX_GRAPH_KMERS: usize = 65_536;

/// Hard ceiling on assembled alternative candidate haplotypes returned per window (`32`).
pub const MAX_CANDIDATE_PATHS: usize = 32;

/// Hard ceiling on assembled contig sequence length in base pairs (`4,096 bp`).
pub const MAX_CONTIG_LEN: usize = 4_096;

/// Maximum visits permitted per compacted unitig edge during tandem-cycle traversal (`2`).
pub const MAX_EDGE_VISITS: usize = 2;

/// Default minimum distinct-read support required to retain a non-reference `k`-mer edge (`2`).
pub const DEFAULT_MIN_EDGE_SUPPORT: u32 = 2;

/// Default sibling-ratio threshold (`0.10` = `10%`) for pruning minor error branches leaving
/// **non-reference** nodes only (never applied to reference spine nodes).
pub const DEFAULT_NONREF_BRANCH_PRUNE_RATIO: f64 = 0.10;

/// Maximum priority-queue pops per single-`k` best-first search (`32,768`).
const MAX_SEARCH_EXPANSIONS: usize = 32_768;

/// Maximum distinct candidate paths emitted per signed length delta (`len - ref_len`) at one `k`,
/// preventing minor SNP-error perturbations of a dominant clone from crowding out low-AF subclones.
const MAX_PATHS_PER_LEN_DELTA: u32 = 8;

/// Maximum heap expansions permitted per `(branch_node, prefix_len)` pair at one `k`.
const MAX_EXPANSIONS_PER_NODE_LEN: u32 = 8;

/// Self-contained read slice passed into the local colored De Bruijn graph assembler.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct AsmRead<'a> {
    /// Uppercase or mixed-case ASCII read bases (`A/C/G/T/N`) in SAM forward orientation
    /// (or raw sequencing orientation for unmapped OEA mates, auto-oriented against reference).
    pub seq: &'a [u8],
    /// Zero-allocation base-quality slice ([`QualSlice::Raw`] or [`QualSlice::Phred33`];
    /// empty `&[]` represents missing `QUAL = *` and is treated as unmasked).
    pub qual: QualSlice<'a>,
    /// `true` for primary/tumor sample reads (`BAM1`), `false` for matched normal reads (`BAM2`).
    pub is_tumor: bool,
    /// `true` when the originating alignment was reverse-complemented (`SAM FLAG & 0x10 != 0`).
    pub is_rev: bool,
    /// Mapping quality (`0..=255`) of the originating alignment (`0` for unmapped OEA reads).
    pub mapq: u8,
}

impl<'a> AsmRead<'a> {
    /// Constructs an [`AsmRead`] with explicit sample color, strand flag, and mapping quality.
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
        }
    }

    /// Constructs a tumor/primary-sample (`is_tumor = true`) [`AsmRead`].
    #[inline]
    #[must_use]
    pub const fn tumor(seq: &'a [u8], qual: QualSlice<'a>, is_rev: bool, mapq: u8) -> Self {
        Self::new(seq, qual, true, is_rev, mapq)
    }

    /// Constructs a matched-normal (`is_tumor = false`) [`AsmRead`].
    #[inline]
    #[must_use]
    pub const fn normal(seq: &'a [u8], qual: QualSlice<'a>, is_rev: bool, mapq: u8) -> Self {
        Self::new(seq, qual, false, is_rev, mapq)
    }
}

/// Alternative haplotype contig reconstructed across `[ref_anchor_left, ref_anchor_right]`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct AssembledContig {
    /// Reconstructed uppercase ASCII `ACGT` contig spanning `ref_anchor_left..=ref_anchor_right`.
    pub seq: Vec<u8>,
    /// `k`-mer order (`1 < k <= 95`) from which this contig witness and support counts were measured.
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

/// Configuration parameters for reference-seeded multi-`k` local De Bruijn graph assembly.
///
/// All hard resource ceilings ([`MAX_GRAPH_KMERS`], [`MAX_CANDIDATE_PATHS`], [`MAX_CONTIG_LEN`],
/// [`MAX_EDGE_VISITS`]) are strictly enforced even if larger values are supplied.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SvAssemblerConfig {
    /// Minimum raw Phred base quality for `k`-mer extraction (defaults to [`DEFAULT_MIN_BASE_Q`] = `10`).
    pub min_base_q: u8,
    /// Minimum distinct-read support (`tumor + normal`) to retain a non-reference `k`-mer edge.
    pub min_edge_support: u32,
    /// Maximum visits per compacted unitig edge (`1..=MAX_EDGE_VISITS`; defaults to [`MAX_EDGE_VISITS`] = `2`).
    pub max_edge_visits: usize,
    /// Outgoing sibling-weight ratio pruning threshold applied **only** at non-reference nodes
    /// (`0.0..=1.0`; defaults to [`DEFAULT_NONREF_BRANCH_PRUNE_RATIO`] = `0.10`).
    pub nonref_branch_prune_ratio: f64,
    /// Maximum distinct `k`-mer edges allowed per graph (`<= MAX_GRAPH_KMERS`).
    pub max_graph_kmers: usize,
    /// Maximum assembled candidate contigs returned (`<= MAX_CANDIDATE_PATHS`).
    pub max_candidate_paths: usize,
    /// Maximum assembled contig length in base pairs (`<= MAX_CONTIG_LEN`).
    pub max_contig_len: usize,
}

impl Default for SvAssemblerConfig {
    #[inline]
    fn default() -> Self {
        Self {
            min_base_q: DEFAULT_MIN_BASE_Q,
            min_edge_support: DEFAULT_MIN_EDGE_SUPPORT,
            max_edge_visits: MAX_EDGE_VISITS,
            nonref_branch_prune_ratio: DEFAULT_NONREF_BRANCH_PRUNE_RATIO,
            max_graph_kmers: MAX_GRAPH_KMERS,
            max_candidate_paths: MAX_CANDIDATE_PATHS,
            max_contig_len: MAX_CONTIG_LEN,
        }
    }
}

impl SvAssemblerConfig {
    #[inline]
    fn sanitized_prune_ratio(&self) -> f64 {
        if !self.nonref_branch_prune_ratio.is_finite() || self.nonref_branch_prune_ratio <= 0.0 {
            0.0
        } else {
            self.nonref_branch_prune_ratio.min(1.0)
        }
    }
}

/// Computes the statistical median non-empty read length in base pairs across `reads`.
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

/// Assembles alternative haplotypes across `ref_seq` (1-based `ref_start`) by pooling across
/// [`adaptive_k_ladder`] (`&[31, 45, 55]` for `median_read_len <= 125`; `&[31, 55, 75, 95]` for `> 125`).
///
/// Wildtype paths matching the unaltered reference span are never emitted. Identical haplotypes
/// reconstructed across multiple `k` orders are deduplicated deterministically, retaining the
/// highest-support consistent single-`k` witness and ranking up to `config.max_candidate_paths`
/// (`<= MAX_CANDIDATE_PATHS` = `32`).
#[must_use]
pub fn assemble_local_contigs(
    ref_seq: &[u8],
    ref_start: Pos1,
    reads: &[AsmRead<'_>],
    config: &SvAssemblerConfig,
) -> Vec<AssembledContig> {
    let max_paths = config.max_candidate_paths.min(MAX_CANDIDATE_PATHS);
    if max_paths == 0
        || config.max_graph_kmers == 0
        || config.max_contig_len == 0
        || config.max_edge_visits == 0
        || reads.is_empty()
    {
        return Vec::new();
    }
    let med_rl = median_read_length(reads);
    if med_rl == 0 {
        return Vec::new();
    }

    let ladder = adaptive_k_ladder(med_rl);
    let mut merged: BTreeMap<(Pos1, Pos1, Vec<u8>), MergedCandidate> = BTreeMap::new();

    for &k in ladder {
        for cand in assemble_single_k_with_meta(ref_seq, ref_start, reads, k, config) {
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
    ranked.sort_by(compare_merged_candidates);
    ranked
        .into_iter()
        .take(max_paths)
        .map(|m| m.best.contig)
        .collect()
}

/// Assembles alternative haplotypes across `ref_seq` (1-based `ref_start`) at a single explicit
/// `k`-mer order (`2 <= k <= MAX_KMER_LEN`).
///
/// Returns an empty `Vec` if `k < 2`, `k > MAX_KMER_LEN`, `ref_start.0 == 0`, no contiguous
/// `ACGT` reference segment of length `>= k` exists, or any hard resource cap is exceeded.
#[must_use]
pub fn assemble_local_contigs_at_k(
    ref_seq: &[u8],
    ref_start: Pos1,
    reads: &[AsmRead<'_>],
    k: usize,
    config: &SvAssemblerConfig,
) -> Vec<AssembledContig> {
    let max_paths = config.max_candidate_paths.min(MAX_CANDIDATE_PATHS);
    if max_paths == 0 {
        return Vec::new();
    }
    let mut cands = assemble_single_k_with_meta(ref_seq, ref_start, reads, k, config);
    cands.truncate(max_paths);
    cands.into_iter().map(|c| c.contig).collect()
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
}

#[derive(Clone, Copy, Debug)]
struct PathStep {
    parent: Option<usize>,
    unitig_id: usize,
}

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
    visited_nodes: Vec<usize>,
    ref_departure_first_pos: Option<usize>,
    last_unitig: Option<u32>,
    active_nonref_unitig: Option<u32>,
    backjump_driver: Option<u32>,
    backjump_count: u8,
}

impl SearchState {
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

/// Extracts contiguous `Q >= min_base_q` `ACGT` `k`-mer edge runs from `read`, automatically
/// orienting unmapped `-`-strand OEA mates (`fwd_hits == 0 && rev_hits > 0`) onto `+` reference
/// orientation in-place with zero intermediate `seq`/`qual` buffer allocation.
fn extract_oriented_read_runs(
    read: &AsmRead<'_>,
    k: usize,
    min_base_q: u8,
    ref_fwd_edges: &BTreeSet<Kmer192>,
    ref_rev_edges: &BTreeSet<Kmer192>,
    steps_buf: &mut Vec<ReadEdgeStep>,
    run_bounds_buf: &mut Vec<(usize, usize)>,
) {
    steps_buf.clear();
    run_bounds_buf.clear();
    let Some(node_k) = k
        .checked_sub(1)
        .filter(|&nk| nk >= 1 && read.seq.len() >= k)
    else {
        return;
    };

    let mut prev: Option<(usize, Kmer192)> = None;
    let mut cur_run_start: usize = 0;

    for (pos, node_kmer) in KmerIter::new(read.seq, Some(read.qual), node_k, min_base_q) {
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
    if steps_buf.is_empty() {
        return;
    }

    let mut fwd_hits = 0usize;
    let mut rev_hits = 0usize;
    for step in steps_buf.iter() {
        if ref_fwd_edges.contains(&step.edge) {
            fwd_hits = fwd_hits.saturating_add(1);
        } else if ref_rev_edges.contains(&step.edge) {
            rev_hits = rev_hits.saturating_add(1);
        }
    }

    if fwd_hits == 0 && rev_hits > 0 {
        let total = steps_buf.len();
        steps_buf.reverse();
        let mut rc_ok = true;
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
                rc_ok = false;
                break;
            }
        }
        if !rc_ok {
            steps_buf.clear();
            run_bounds_buf.clear();
            return;
        }
        for (start, end) in run_bounds_buf.iter_mut() {
            let new_start = total.saturating_sub(*end);
            let new_end = total.saturating_sub(*start);
            *start = new_start;
            *end = new_end;
        }
        run_bounds_buf.reverse();
    }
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
    match visits.binary_search_by_key(&uid, |&(id, _)| id) {
        Ok(idx) => {
            let mut next = visits.to_vec();
            if let Some(slot) = next.get_mut(idx) {
                slot.1 = slot.1.saturating_add(1);
            }
            next
        }
        Err(insert_at) => {
            let mut next = Vec::with_capacity(visits.len().saturating_add(1));
            if let Some(prefix) = visits.get(..insert_at) {
                next.extend_from_slice(prefix);
            }
            next.push((uid, 1));
            if let Some(suffix) = visits.get(insert_at..) {
                next.extend_from_slice(suffix);
            }
            next
        }
    }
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
            if let Some(prefix) = sorted.get(..insert_at) {
                next.extend_from_slice(prefix);
            }
            next.push(target);
            if let Some(suffix) = sorted.get(insert_at..) {
                next.extend_from_slice(suffix);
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
    let mut unitig_chain: Vec<usize> = Vec::new();
    let mut cur = tail_idx;
    while let Some(step_idx) = cur {
        let step = path_arena.get(step_idx)?;
        unitig_chain.push(step.unitig_id);
        cur = step.parent;
    }
    unitig_chain.reverse();

    let mut out = Vec::with_capacity(expected_len);
    out.extend_from_slice(source_bytes);
    for uid in unitig_chain {
        let u = unitigs.get(uid)?;
        out.extend_from_slice(&u.suffix);
    }
    Some(out)
}

#[allow(clippy::too_many_lines)]
fn assemble_single_k_with_meta(
    ref_seq: &[u8],
    ref_start: Pos1,
    reads: &[AsmRead<'_>],
    k: usize,
    config: &SvAssemblerConfig,
) -> Vec<SingleKCandidate> {
    let max_graph_kmers = config.max_graph_kmers.min(MAX_GRAPH_KMERS);
    let max_paths = config.max_candidate_paths.min(MAX_CANDIDATE_PATHS);
    let max_contig_len = config.max_contig_len.min(MAX_CONTIG_LEN);
    let max_edge_visits = config.max_edge_visits.min(MAX_EDGE_VISITS);
    let min_edge_support = config.min_edge_support.max(1);
    let prune_ratio = config.sanitized_prune_ratio();

    if !(2..=MAX_KMER_LEN).contains(&k)
        || ref_start.0 == 0
        || ref_seq.len() < k
        || ref_seq.len() > MAX_REF_KMER_WINDOW_BP
        || max_graph_kmers == 0
        || max_paths == 0
        || max_contig_len == 0
        || max_edge_visits == 0
        || reads.is_empty()
    {
        return Vec::new();
    }
    let Some(node_k) = k.checked_sub(1) else {
        return Vec::new();
    };

    let Some((seg_start, seg_end)) = find_longest_acgt_segment(ref_seq, k) else {
        return Vec::new();
    };
    let Some(raw_active_ref) = ref_seq.get(seg_start..seg_end) else {
        return Vec::new();
    };
    let full_active_upper: Vec<u8> = raw_active_ref
        .iter()
        .map(|b| b.to_ascii_uppercase())
        .collect();

    // Trim reference span endpoints to the outermost unique `(k - 1)`-mer anchors so
    // `ref_anchor_left` and `ref_anchor_right` never collapse ambiguous periodic repeats.
    let mut pre_bounds: BTreeMap<Kmer192, (usize, usize)> = BTreeMap::new();
    for (off, node_kmer) in KmerIter::without_qual(&full_active_upper, node_k) {
        pre_bounds
            .entry(node_kmer)
            .and_modify(|(_, last)| *last = off)
            .or_insert((off, off));
    }
    let mut first_unique_off: Option<usize> = None;
    let mut last_unique_off: Option<usize> = None;
    for &(first, last) in pre_bounds.values() {
        if first == last {
            first_unique_off = Some(first_unique_off.map_or(first, |cur| cur.min(first)));
            last_unique_off = Some(last_unique_off.map_or(first, |cur| cur.max(first)));
        }
    }
    let (Some(u_first), Some(u_last)) = (first_unique_off, last_unique_off) else {
        return Vec::new();
    };
    if u_last <= u_first {
        return Vec::new();
    }
    let trim_end = u_last.saturating_add(node_k);
    let Some(active_ref_upper) = full_active_upper.get(u_first..trim_end) else {
        return Vec::new();
    };
    let eff_seg_start = seg_start.saturating_add(u_first);
    let eff_seg_end = seg_start.saturating_add(trim_end);

    let Some(seg_start_u32) = u32::try_from(eff_seg_start).ok() else {
        return Vec::new();
    };
    let Some(seg_last_u32) = eff_seg_end
        .checked_sub(1)
        .and_then(|last| u32::try_from(last).ok())
    else {
        return Vec::new();
    };
    let Some(anchor_left_u32) = ref_start.0.checked_add(seg_start_u32) else {
        return Vec::new();
    };
    let Some(anchor_right_u32) = ref_start.0.checked_add(seg_last_u32) else {
        return Vec::new();
    };
    let ref_anchor_left = Pos1(anchor_left_u32);
    let ref_anchor_right = Pos1(anchor_right_u32);

    // Step 1: Seed the reference `(k - 1)`-mer nodes and `k`-mer spine edges.
    let mut ref_node_bounds: BTreeMap<Kmer192, (usize, usize)> = BTreeMap::new();
    let mut ref_fwd_edges: BTreeSet<Kmer192> = BTreeSet::new();
    let mut ref_rev_edges: BTreeSet<Kmer192> = BTreeSet::new();
    let mut edge_tallies: BTreeMap<Kmer192, EdgeTally> = BTreeMap::new();

    let mut source_kmer_opt: Option<Kmer192> = None;
    let mut sink_kmer_opt: Option<Kmer192> = None;
    let mut prev_ref_node: Option<Kmer192> = None;

    for (off, node_kmer) in KmerIter::without_qual(active_ref_upper, node_k) {
        if source_kmer_opt.is_none() {
            source_kmer_opt = Some(node_kmer);
        }
        sink_kmer_opt = Some(node_kmer);
        ref_node_bounds
            .entry(node_kmer)
            .and_modify(|(_, last)| *last = off)
            .or_insert((off, off));

        if let Some(u) = prev_ref_node {
            let Some(edge_kmer) = u.push_base(node_kmer.last_base(), k) else {
                return Vec::new();
            };
            if !edge_tallies.contains_key(&edge_kmer) && edge_tallies.len() >= max_graph_kmers {
                return Vec::new();
            }
            edge_tallies.entry(edge_kmer).or_insert(EdgeTally {
                u,
                v: node_kmer,
                tumor_count: 0,
                normal_count: 0,
                is_ref: true,
            });
            ref_fwd_edges.insert(edge_kmer);
            if let Some(rc) = edge_kmer.revcomp(k) {
                ref_rev_edges.insert(rc);
            }
        }
        prev_ref_node = Some(node_kmer);
    }

    let (Some(source_kmer), Some(sink_kmer)) = (source_kmer_opt, sink_kmer_opt) else {
        return Vec::new();
    };
    let Some(source_bytes) = source_kmer.to_bytes(node_k) else {
        return Vec::new();
    };
    if source_bytes.len() > max_contig_len {
        return Vec::new();
    }

    // Step 2: Stream reads, tallying per-read distinct `Lancet`-style tumor/normal edge colors
    // while strictly enforcing `max_graph_kmers` (100% arrival-order deterministic bailout).
    let mut steps_buf: Vec<ReadEdgeStep> = Vec::new();
    let mut run_bounds_buf: Vec<(usize, usize)> = Vec::new();
    let mut per_read_distinct: Vec<(Kmer192, Kmer192, Kmer192)> = Vec::new();

    for read in reads {
        extract_oriented_read_runs(
            read,
            k,
            config.min_base_q,
            &ref_fwd_edges,
            &ref_rev_edges,
            &mut steps_buf,
            &mut run_bounds_buf,
        );
        if steps_buf.is_empty() {
            continue;
        }
        per_read_distinct.clear();
        for step in &steps_buf {
            per_read_distinct.push((step.edge, step.u, step.v));
        }
        per_read_distinct.sort_unstable_by_key(|&(e, _, _)| e);
        per_read_distinct.dedup_by_key(|&mut (e, _, _)| e);

        for &(edge_kmer, u, v) in &per_read_distinct {
            if let Some(tally) = edge_tallies.get_mut(&edge_kmer) {
                if read.is_tumor {
                    tally.tumor_count = tally.tumor_count.saturating_add(1);
                } else {
                    tally.normal_count = tally.normal_count.saturating_add(1);
                }
            } else {
                if edge_tallies.len() >= max_graph_kmers {
                    return Vec::new();
                }
                edge_tallies.insert(
                    edge_kmer,
                    EdgeTally {
                        u,
                        v,
                        tumor_count: u32::from(read.is_tumor),
                        normal_count: u32::from(!read.is_tumor),
                        is_ref: false,
                    },
                );
            }
        }
    }

    // Step 3: Retain reference spine + non-ref edges with `total_count >= min_edge_support`,
    // assign compact lexicographical `NodeId`s, and apply M0 Invariant #4 non-ref branch pruning.
    let mut node_intern: BTreeMap<Kmer192, usize> = BTreeMap::new();
    node_intern.insert(source_kmer, 0);
    node_intern.insert(sink_kmer, 0);
    for tally in edge_tallies.values() {
        if tally.is_ref || tally.total_count() >= min_edge_support {
            node_intern.insert(tally.u, 0);
            node_intern.insert(tally.v, 0);
        }
    }

    let num_nodes = node_intern.len();
    let mut node_ref_bounds: Vec<Option<(usize, usize)>> = vec![None; num_nodes];
    for (idx, (kmer, slot_id)) in node_intern.iter_mut().enumerate() {
        *slot_id = idx;
        if let (Some(&bounds), Some(b_slot)) =
            (ref_node_bounds.get(kmer), node_ref_bounds.get_mut(idx))
        {
            *b_slot = Some(bounds);
        }
    }

    let (Some(&source_node), Some(&sink_node)) =
        (node_intern.get(&source_kmer), node_intern.get(&sink_kmer))
    else {
        return Vec::new();
    };

    let mut raw_out: Vec<Vec<NodeEdge>> = vec![Vec::new(); num_nodes];
    for (&edge_kmer, tally) in &edge_tallies {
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
        // M0 Invariant #4: NEVER ratio-prune branches leaving reference nodes; prune low-ratio
        // (`< prune_ratio` of sibling max) error branches ONLY off non-reference nodes.
        let is_ref_node = node_ref_bounds.get(u_id).is_some_and(Option::is_some);
        if !is_ref_node && adj.len() > 1 && prune_ratio > 0.0 {
            let max_w = adj.iter().map(|e| e.total_count()).max().unwrap_or(0);
            let min_keep_w = (f64::from(max_w)) * prune_ratio;
            adj.retain(|e| e.is_ref || (f64::from(e.total_count())) >= min_keep_w);
        }
    }

    // Forward (`source -> *`) and backward (`* -> sink`) reachability pruning.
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
        return Vec::new();
    }

    let mut keep_node = vec![false; num_nodes];
    if let Some(t) = keep_node.get_mut(sink_node) {
        *t = true;
        stack.push(sink_node);
    }
    while let Some(v) = stack.pop() {
        if let Some(inc) = raw_in.get(v) {
            for &u in inc {
                let is_fwd = fwd_reach.get(u).copied().unwrap_or(false);
                if is_fwd {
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

    // Step 4: Compact 1-in / 1-out linear chains into deterministic unitigs.
    let mut is_branch = vec![false; num_nodes];
    for u_id in 0..num_nodes {
        if !keep_node.get(u_id).copied().unwrap_or(false) {
            continue;
        }
        let deg_in = in_deg.get(u_id).copied().unwrap_or(0);
        let deg_out = g_out.get(u_id).map_or(0, Vec::len);
        if u_id == source_node || u_id == sink_node || deg_in != 1 || deg_out != 1 {
            if let Some(b) = is_branch.get_mut(u_id) {
                *b = true;
            }
        }
    }

    let mut unitigs: Vec<Unitig> = Vec::new();
    let mut branch_unitigs: Vec<Vec<usize>> = vec![Vec::new(); num_nodes];
    let mut edge_to_unitig: BTreeMap<Kmer192, u32> = BTreeMap::new();

    for u_id in 0..num_nodes {
        if !is_branch.get(u_id).copied().unwrap_or(false) {
            continue;
        }
        let first_edges: Vec<NodeEdge> = g_out.get(u_id).cloned().unwrap_or_default();
        for e0 in first_edges {
            let Some(uid_u32) = u32::try_from(unitigs.len()).ok() else {
                return Vec::new();
            };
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
            while !is_branch.get(cur).copied().unwrap_or(true) && steps <= num_nodes {
                steps = steps.saturating_add(1);
                let Some(next_edge) = g_out.get(cur).and_then(|v| v.first()).copied() else {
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

            let uid_idx = unitigs.len();
            unitigs.push(Unitig {
                id: uid_u32,
                target: cur,
                suffix,
                has_nonref,
                min_total_nonref: min_total,
                min_tumor_nonref: min_tumor,
                min_normal_nonref: min_normal,
            });
            if let Some(bu) = branch_unitigs.get_mut(u_id) {
                bu.push(uid_idx);
            }
        }
    }

    if unitigs.is_empty() {
        return Vec::new();
    }

    // Step 5: Stream reads onto compacted unitigs to record direct branch transitions and
    // co-threaded non-reference cycle drivers (M0 Invariant #3 read-threaded cycle traversal).
    let mut direct_unitig_links: BTreeSet<(u32, u32)> = BTreeSet::new();
    let mut co_threaded_nonref: BTreeSet<(u32, u32)> = BTreeSet::new();
    let mut uwalk_buf: Vec<u32> = Vec::new();
    let mut nr_walk_buf: Vec<u32> = Vec::new();

    for read in reads {
        extract_oriented_read_runs(
            read,
            k,
            config.min_base_q,
            &ref_fwd_edges,
            &ref_rev_edges,
            &mut steps_buf,
            &mut run_bounds_buf,
        );
        for &(r_start, r_end) in &run_bounds_buf {
            let Some(run_slice) = steps_buf.get(r_start..r_end) else {
                continue;
            };
            uwalk_buf.clear();
            for step in run_slice {
                if let Some(&uid) = edge_to_unitig.get(&step.edge) {
                    if uwalk_buf.last().copied() != Some(uid) {
                        uwalk_buf.push(uid);
                    }
                }
            }
            for pair in uwalk_buf.windows(2) {
                if let [a, b] = *pair {
                    direct_unitig_links.insert((a, b));
                }
            }
            nr_walk_buf.clear();
            for &uid in &uwalk_buf {
                let is_nr = usize::try_from(uid)
                    .ok()
                    .and_then(|idx| unitigs.get(idx))
                    .is_some_and(|u| u.has_nonref);
                if is_nr {
                    nr_walk_buf.push(uid);
                }
            }
            for (idx_a, &a) in nr_walk_buf.iter().enumerate() {
                if let Some(tail) = nr_walk_buf.get(idx_a.saturating_add(1)..) {
                    for &b in tail {
                        co_threaded_nonref.insert((a, b));
                    }
                }
            }
        }
    }

    // Step 6: Deterministic best-first bottleneck search (`BinaryHeap` + `BTreeMap`/`BTreeSet`)
    // with bounded-multiplicity (`<= max_edge_visits` = `2`) read-threaded cycle traversal.
    let max_visits_u8 = u8::try_from(max_edge_visits).unwrap_or(u8::MAX);
    let mut heap: BinaryHeap<SearchState> = BinaryHeap::new();
    let mut path_arena: Vec<PathStep> = Vec::new();
    let mut visited_states: BTreeSet<(usize, Vec<(u32, u8)>)> = BTreeSet::new();
    let mut node_len_expansions: BTreeMap<(usize, usize), u32> = BTreeMap::new();
    let mut seen_contigs: BTreeSet<Vec<u8>> = BTreeSet::new();
    let mut len_delta_emitted: BTreeMap<isize, u32> = BTreeMap::new();
    let mut out_candidates: Vec<SingleKCandidate> = Vec::new();

    let source_first_ref_pos = node_ref_bounds
        .get(source_node)
        .copied()
        .flatten()
        .map(|(first, _)| first);

    let mut next_push_seq: u64 = 0;
    heap.push(SearchState {
        push_seq: next_push_seq,
        node: source_node,
        seq_len: source_bytes.len(),
        path_tail: None,
        min_total_nonref: u32::MAX,
        min_tumor_nonref: u32::MAX,
        min_normal_nonref: u32::MAX,
        n_nonref_unitigs: 0,
        unthreaded_turns: 0,
        unitig_visits: Vec::new(),
        visited_nodes: vec![source_node],
        ref_departure_first_pos: source_first_ref_pos,
        last_unitig: None,
        active_nonref_unitig: None,
        backjump_driver: None,
        backjump_count: 0,
    });

    let mut expansions = 0usize;
    let ref_span_len = active_ref_upper.len();
    let ref_span_isize = isize::try_from(ref_span_len).unwrap_or(isize::MAX);

    while let Some(state) = heap.pop() {
        if out_candidates.len() >= max_paths || expansions >= MAX_SEARCH_EXPANSIONS {
            break;
        }
        expansions = expansions.saturating_add(1);

        if state.node == sink_node && state.n_nonref_unitigs > 0 {
            let seq_isize = isize::try_from(state.seq_len).unwrap_or(isize::MAX);
            let len_delta = seq_isize.saturating_sub(ref_span_isize);
            let delta_count = len_delta_emitted.get(&len_delta).copied().unwrap_or(0);
            if delta_count < MAX_PATHS_PER_LEN_DELTA {
                if let Some(seq) = reconstruct_contig_bytes(
                    &source_bytes,
                    &path_arena,
                    &unitigs,
                    state.path_tail,
                    state.seq_len,
                ) {
                    if seq != active_ref_upper && seen_contigs.insert(seq.clone()) {
                        len_delta_emitted.insert(len_delta, delta_count.saturating_add(1));
                        out_candidates.push(SingleKCandidate {
                            contig: AssembledContig {
                                seq,
                                k_used: k,
                                min_edge_support: state.min_total_nonref,
                                tumor_support: state.min_tumor_nonref,
                                normal_support: state.min_normal_nonref,
                                ref_anchor_left,
                                ref_anchor_right,
                            },
                            n_nonref_unitigs: state.n_nonref_unitigs,
                            ref_span_len,
                        });
                        if out_candidates.len() >= max_paths {
                            break;
                        }
                    }
                }
            }
            if branch_unitigs.get(state.node).is_none_or(Vec::is_empty) {
                continue;
            }
        }

        let state_key = (state.node, state.unitig_visits.clone());
        if !visited_states.insert(state_key) {
            continue;
        }

        let nl_entry = node_len_expansions
            .entry((state.node, state.seq_len))
            .or_insert(0);
        if *nl_entry >= MAX_EXPANSIONS_PER_NODE_LEN {
            continue;
        }
        *nl_entry = nl_entry.saturating_add(1);

        let outgoing = branch_unitigs
            .get(state.node)
            .map(Vec::as_slice)
            .unwrap_or(&[]);
        let is_multi_out_branch = outgoing.len() > 1;
        let cur_node_ref_first = node_ref_bounds
            .get(state.node)
            .copied()
            .flatten()
            .map(|(first, _)| first);
        let departure_first = cur_node_ref_first.or(state.ref_departure_first_pos);

        for &uid_idx in outgoing {
            let Some(unitig) = unitigs.get(uid_idx) else {
                continue;
            };
            let prev_visits = lookup_unitig_visit(&state.unitig_visits, unitig.id);
            if prev_visits >= max_visits_u8 {
                continue;
            }
            let new_len = state.seq_len.saturating_add(unitig.suffix.len());
            if new_len > max_contig_len {
                continue;
            }

            let next_active_nr = if unitig.has_nonref {
                Some(unitig.id)
            } else {
                state.active_nonref_unitig
            };

            let target_ref_bounds = node_ref_bounds.get(unitig.target).copied().flatten();
            let target_was_visited = sorted_vec_contains(&state.visited_nodes, unitig.target);

            // Detect backward reference jump (tandem duplication back-edge) or pure non-ref loop.
            let is_backjump = match (departure_first, target_ref_bounds) {
                (Some(dep_first), Some((_, tgt_last))) => {
                    target_was_visited && tgt_last <= dep_first
                }
                (_, None) => target_was_visited,
                (None, Some(_)) => false,
            };

            let mut next_backjump_count = state.backjump_count;
            let mut next_backjump_driver = state.backjump_driver;
            if is_backjump {
                let Some(driver_uid) = next_active_nr else {
                    // Forbid pure reference loops that traverse zero non-reference edges.
                    continue;
                };
                if next_backjump_count >= 1 {
                    let co_threaded = state.backjump_driver.is_some_and(|prev_drv| {
                        co_threaded_nonref.contains(&(prev_drv, driver_uid))
                    });
                    if !co_threaded {
                        continue;
                    }
                }
                next_backjump_count = next_backjump_count.saturating_add(1);
                next_backjump_driver = Some(driver_uid);
            }

            let next_ref_dep = match target_ref_bounds {
                Some((tgt_first, _)) => Some(tgt_first),
                None => departure_first,
            };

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

            let turn_unthreaded = is_multi_out_branch
                && state
                    .last_unitig
                    .is_some_and(|prev_u| !direct_unitig_links.contains(&(prev_u, unitig.id)));
            let next_unthreaded = state
                .unthreaded_turns
                .saturating_add(u32::from(turn_unthreaded));

            let step_idx = path_arena.len();
            path_arena.push(PathStep {
                parent: state.path_tail,
                unitig_id: uid_idx,
            });
            next_push_seq = next_push_seq.saturating_add(1);

            heap.push(SearchState {
                push_seq: next_push_seq,
                node: unitig.target,
                seq_len: new_len,
                path_tail: Some(step_idx),
                min_total_nonref: next_tot,
                min_tumor_nonref: next_tum,
                min_normal_nonref: next_nrm,
                n_nonref_unitigs: next_n_nr,
                unthreaded_turns: next_unthreaded,
                unitig_visits: increment_unitig_visit(&state.unitig_visits, unitig.id),
                visited_nodes: sorted_vec_insert(&state.visited_nodes, unitig.target),
                ref_departure_first_pos: next_ref_dep,
                last_unitig: Some(unitig.id),
                active_nonref_unitig: next_active_nr,
                backjump_driver: next_backjump_driver,
                backjump_count: next_backjump_count,
            });
        }
    }

    out_candidates
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::sv_kmer::decode_phred33;
    use crate::util::reverse_complement;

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
    struct VerbatimRead {
        seq: &'static [u8],
        qual: &'static [u8],
        is_rev: bool,
        mapq: u8,
    }

    impl VerbatimRead {
        fn as_tumor(self) -> AsmRead<'static> {
            AsmRead::tumor(
                self.seq,
                QualSlice::Phred33(self.qual),
                self.is_rev,
                self.mapq,
            )
        }

        fn as_normal(self) -> AsmRead<'static> {
            AsmRead::normal(
                self.seq,
                QualSlice::Phred33(self.qual),
                self.is_rev,
                self.mapq,
            )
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
        let contigs_57 = assemble_local_contigs(FLT3_REF_SEQ, FLT3_START1, &reads_57, &cfg);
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
        let contigs_69 = assemble_local_contigs(FLT3_REF_SEQ, FLT3_START1, &reads_69, &cfg);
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
        let contigs_75 = assemble_local_contigs(FLT3_REF_SEQ, FLT3_START1, &reads_75, &cfg);
        let exp_75 = expected_flt3_itd_haplotype(28_034_082, 28_034_153, b"CAT");
        assert!(!contigs_75.is_empty(), "75 bp ITD must assemble");
        assert_eq!(contigs_75[0].seq, exp_75);
        assert_eq!(contigs_75[0].seq.len(), FLT3_REF_SEQ.len() + 75);
        assert_eq!(contigs_75[0].min_edge_support, 6);

        // 4. SRR15006376: 126 bp FLT3-ITD (125 bp dup + "G", RL=150 -> requires k=31 retained!)
        let mut reads_126 = to_tumor_reads(SRR15006376_126BP_MUT_READS);
        reads_126.extend(to_tumor_reads(SRR15006376_WT_READS));
        let contigs_126 = assemble_local_contigs(FLT3_REF_SEQ, FLT3_START1, &reads_126, &cfg);
        let exp_126 = expected_flt3_itd_haplotype(28_034_055, 28_034_179, b"G");
        assert!(!contigs_126.is_empty(), "126 bp ITD must assemble via k=31");
        assert_eq!(contigs_126[0].seq, exp_126);
        assert_eq!(contigs_126[0].seq.len(), FLT3_REF_SEQ.len() + 126);
        assert_eq!(contigs_126[0].k_used, 31);
        assert_eq!(contigs_126[0].min_edge_support, 3);

        // 5. SRR15006376: 213 bp FLT3-ITD (206 bp dup + "CGGGGGT", RL=150, zero OEA reads needed)
        let mut reads_213 = to_tumor_reads(SRR15006376_213BP_MUT_READS);
        reads_213.extend(to_tumor_reads(SRR15006376_WT_READS));
        let contigs_213 = assemble_local_contigs(FLT3_REF_SEQ, FLT3_START1, &reads_213, &cfg);
        let exp_213 = expected_flt3_itd_haplotype(28_033_947, 28_034_152, b"CGGGGGT");
        assert!(!contigs_213.is_empty(), "213 bp ITD must assemble");
        assert_eq!(contigs_213[0].seq, exp_213);
        assert_eq!(contigs_213[0].seq.len(), FLT3_REF_SEQ.len() + 213);
        assert_eq!(contigs_213[0].min_edge_support, 6);

        // 6. C06-D4 SRR30868984: CALR Type-1 52 bp deletion (chr19:12943751-12943802, RL=151)
        let reads_calr = to_tumor_reads(SRR30868984_CALR_52D_READS);
        assert!(median_read_length(&reads_calr) > 125);
        let contigs_calr = assemble_local_contigs(CALR_REF_SEQ, CALR_START1, &reads_calr, &cfg);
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

        let contigs = assemble_local_contigs(FLT3_REF_SEQ, FLT3_START1, &pooled, &cfg);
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
        let contigs_rev = assemble_local_contigs(FLT3_REF_SEQ, FLT3_START1, &reversed, &cfg);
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
        assert!(assemble_local_contigs(FLT3_REF_SEQ, FLT3_START1, &reads_69, &q15_cfg).is_empty());
        assert!(assemble_local_contigs(FLT3_REF_SEQ, FLT3_START1, &reads_75, &q15_cfg).is_empty());
        assert!(assemble_local_contigs(FLT3_REF_SEQ, FLT3_START1, &reads_126, &q15_cfg).is_empty());

        // Verify QualSlice::Raw and missing QUAL=* (QualSlice::Raw(&[])) produce identical contigs.
        let decoded_quals: Vec<Vec<u8>> = SRR15006504_69BP_READS
            .iter()
            .map(|r| decode_phred33(r.qual))
            .collect();
        let raw_reads_69: Vec<AsmRead<'_>> = SRR15006504_69BP_READS
            .iter()
            .zip(decoded_quals.iter())
            .map(|(r, q)| AsmRead::tumor(r.seq, QualSlice::Raw(q), r.is_rev, r.mapq))
            .collect();
        let star_reads_69: Vec<AsmRead<'_>> = SRR15006504_69BP_READS
            .iter()
            .map(|r| AsmRead::tumor(r.seq, QualSlice::Raw(&[]), r.is_rev, r.mapq))
            .collect();
        let exp_69 = expected_flt3_itd_haplotype(28_034_116, 28_034_182, b"GG");
        assert_eq!(
            assemble_local_contigs(FLT3_REF_SEQ, FLT3_START1, &raw_reads_69, &default_cfg)[0].seq,
            exp_69
        );
        assert_eq!(
            assemble_local_contigs(FLT3_REF_SEQ, FLT3_START1, &star_reads_69, &default_cfg)[0].seq,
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
            assemble_local_contigs(FLT3_REF_SEQ, FLT3_START1, &ultra_deep_126, &default_cfg);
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
        );
        let exp_75 = expected_flt3_itd_haplotype(28_034_082, 28_034_153, b"CAT");
        assert_eq!(pruned_75.len(), 1);
        assert_eq!(pruned_75[0].seq, exp_75);
    }

    /// Real-data provenance:
    /// Verifies zero false alternative contigs on pure wildtype control reads across both
    /// `C08-D3` *FLT3* (`SRR15006484`, `SRR15006504`, `SRR15006376`, `SRR15006418`) and
    /// `C06-D4` *CALR* (`SRR30868984`) windows, as well as single-read (`1x < min_edge_support`)
    /// noise suppression.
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
        assert!(assemble_local_contigs(FLT3_REF_SEQ, FLT3_START1, &flt3_wt, &cfg).is_empty());
        assert!(
            assemble_local_contigs(FLT3_REF_SEQ, FLT3_START1, &flt3_wt_plus_singleton, &cfg)
                .is_empty()
        );

        let calr_wt = to_tumor_reads(&SRR30868984_CALR_52D_READS[6..]);
        assert!(assemble_local_contigs(CALR_REF_SEQ, CALR_START1, &calr_wt, &cfg).is_empty());
    }

    /// Real-data provenance:
    /// Exercises `Lancet`-style colored De Bruijn graph tumor/normal counter separation on
    /// paired Tumor/Normal cohorts built from verbatim `C08-D3` *FLT3* reads:
    /// - Somatic-only `57 bp` ITD (`tumor_support = 6, normal_support = 0, min_edge_support = 6`);
    /// - Shared germline `213 bp` allele (`tumor_support = 6, normal_support = 6, min_edge_support = 12`);
    /// - Normal-only `69 bp` allele (`tumor_support = 0, normal_support = 6, min_edge_support = 6`).
    ///
    /// Also verifies unmapped `-`-strand OEA mate auto-orientation (`reverse_complement` of verbatim
    /// `SRR30868984` *CALR* `52D` reads with `mapq = 0`) and `SRR15006418` `-3 bp` deletion at `k = 10`.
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

        let contigs = assemble_local_contigs(FLT3_REF_SEQ, FLT3_START1, &paired_reads, &cfg);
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

        // Unmapped `-`-strand placed OEA mates (`mapq = 0`, reverse-complemented SEQ + reversed QUAL)
        // must auto-orient onto `+` CALR reference spine and reconstruct CALR 52D cleanly.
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
            .map(|(s, q)| AsmRead::new(s, QualSlice::Phred33(q), true, false, 0))
            .collect();
        let oea_contigs = assemble_local_contigs(CALR_REF_SEQ, CALR_START1, &oea_reads, &cfg);
        let exp_calr = expected_deletion_haplotype(CALR_REF_SEQ, CALR_START1, 12_943_751, 52);
        assert_eq!(oea_contigs.len(), 1);
        assert_eq!(oea_contigs[0].seq, exp_calr);

        // Explicit small-k (`k = 10`) reconstruction of `SRR15006418` `GAAA>G` (`-3 bp` deletion).
        let del3_reads = to_tumor_reads(SRR15006418_DEL3_READS);
        let del3_contigs =
            assemble_local_contigs_at_k(FLT3_DEL3_REF_SEQ, FLT3_DEL3_START1, &del3_reads, 10, &cfg);
        let exp_del3 =
            expected_deletion_haplotype(FLT3_DEL3_REF_SEQ, FLT3_DEL3_START1, 28_034_138, 3);
        assert!(!del3_contigs.is_empty());
        assert_eq!(del3_contigs[0].seq, exp_del3);
    }

    /// Real-data provenance:
    /// Verifies enforcement of [`MAX_GRAPH_KMERS`] (`65,536`), [`MAX_CANDIDATE_PATHS`] (`32`),
    /// [`MAX_CONTIG_LEN`] (`4,096`), [`MAX_EDGE_VISITS`] (`2`), `N`-flanked reference windows,
    /// `u32` coordinate overflow guards, and invalid/NaN configuration sanitization using
    /// verbatim `C08-D3` *FLT3* sequences and reads.
    #[test]
    fn enforces_max_graph_kmers_candidate_paths_contig_len_and_boundary_guards() {
        assert_eq!(MAX_GRAPH_KMERS, 65_536);
        assert_eq!(MAX_CANDIDATE_PATHS, 32);
        assert_eq!(MAX_CONTIG_LEN, 4_096);
        assert_eq!(MAX_EDGE_VISITS, 2);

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
            assemble_local_contigs(FLT3_REF_SEQ, FLT3_START1, &all_five_reads, &default_cfg);
        assert_eq!(
            all_five.len(),
            5,
            "all 5 clinical ITDs must assemble together"
        );

        // 1. MAX_CANDIDATE_PATHS cap: setting max_candidate_paths = 2 truncates cleanly to top 2;
        //    setting > MAX_CANDIDATE_PATHS clamps to MAX_CANDIDATE_PATHS; 0 returns empty.
        let cap2_cfg = SvAssemblerConfig {
            max_candidate_paths: 2,
            ..default_cfg
        };
        let top2 = assemble_local_contigs(FLT3_REF_SEQ, FLT3_START1, &all_five_reads, &cap2_cfg);
        assert_eq!(top2.len(), 2);
        assert_eq!(
            assemble_local_contigs_at_k(FLT3_REF_SEQ, FLT3_START1, &all_five_reads, 31, &cap2_cfg)
                .len(),
            2
        );
        let zero_paths_cfg = SvAssemblerConfig {
            max_candidate_paths: 0,
            ..default_cfg
        };
        assert!(assemble_local_contigs(
            FLT3_REF_SEQ,
            FLT3_START1,
            &all_five_reads,
            &zero_paths_cfg
        )
        .is_empty());
        assert!(assemble_local_contigs_at_k(
            FLT3_REF_SEQ,
            FLT3_START1,
            &all_five_reads,
            31,
            &zero_paths_cfg
        )
        .is_empty());

        // 2. MAX_CONTIG_LEN cap: on 468 bp FLT3 window, contig lengths are 525, 537, 543, 594, 681 bp.
        //    Setting max_contig_len = 550 drops 594 bp (126bp ITD) and 681 bp (213bp ITD) without
        //    prefix-truncating them, retaining only the 3 contigs <= 550 bp.
        let len550_cfg = SvAssemblerConfig {
            max_contig_len: 550,
            ..default_cfg
        };
        let under_550 =
            assemble_local_contigs(FLT3_REF_SEQ, FLT3_START1, &all_five_reads, &len550_cfg);
        assert_eq!(under_550.len(), 3);
        assert!(under_550.iter().all(|c| c.seq.len() <= 550));

        // Oversized reference (> MAX_CONTIG_LEN = 4,096 bp) cannot bypass MAX_CONTIG_LEN even if
        // caller passes `max_contig_len = 99_999`.
        let oversized_ref: Vec<u8> = FLT3_REF_SEQ
            .iter()
            .copied()
            .cycle()
            .take(MAX_CONTIG_LEN + 200)
            .collect();
        let un_clamped_cfg = SvAssemblerConfig {
            max_contig_len: 99_999,
            max_candidate_paths: 999,
            max_graph_kmers: 999_999,
            max_edge_visits: 99,
            nonref_branch_prune_ratio: f64::NAN,
            ..default_cfg
        };
        assert_eq!(un_clamped_cfg.sanitized_prune_ratio(), 0.0);
        assert!(assemble_local_contigs(
            &oversized_ref,
            FLT3_START1,
            &all_five_reads,
            &un_clamped_cfg
        )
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
                .is_empty()
        );
        assert!(
            assemble_local_contigs(FLT3_REF_SEQ, FLT3_START1, &all_five_reads, &cap450_cfg)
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
        let n_contigs = assemble_local_contigs(&n_flanked_ref, n_start, &reads_69, &default_cfg);
        assert_eq!(n_contigs.len(), 1);
        assert_eq!(n_contigs[0].ref_anchor_left, FLT3_START1);
        assert_eq!(n_contigs[0].ref_anchor_right, FLT3_END1);

        // 5. Degenerate / boundary inputs: empty reads, empty sequences, k < 2, k > 95, Pos1(0),
        //    u32 coordinate overflow, and even-count median_read_length.
        assert_eq!(median_read_length(&[]), 0);
        let empty_seq_read = [AsmRead::tumor(b"", QualSlice::Raw(&[]), false, 0)];
        assert_eq!(median_read_length(&empty_seq_read), 0);
        assert!(
            assemble_local_contigs(FLT3_REF_SEQ, FLT3_START1, &empty_seq_read, &default_cfg)
                .is_empty()
        );
        let odd_reads = &reads_69[..3];
        assert_eq!(median_read_length(odd_reads), 150);
        assert!(
            assemble_local_contigs_at_k(FLT3_REF_SEQ, FLT3_START1, &reads_69, 1, &default_cfg)
                .is_empty()
        );
        assert!(assemble_local_contigs_at_k(
            FLT3_REF_SEQ,
            FLT3_START1,
            &reads_69,
            96,
            &default_cfg
        )
        .is_empty());
        assert!(
            assemble_local_contigs_at_k(FLT3_REF_SEQ, Pos1(0), &reads_69, 31, &default_cfg)
                .is_empty()
        );
        assert!(assemble_local_contigs_at_k(
            FLT3_REF_SEQ,
            Pos1(u32::MAX - 10),
            &reads_69,
            31,
            &default_cfg
        )
        .is_empty());
        assert!(assemble_local_contigs_at_k(
            b"NNNNNNNNNN",
            FLT3_START1,
            &reads_69,
            5,
            &default_cfg
        )
        .is_empty());
    }
}
