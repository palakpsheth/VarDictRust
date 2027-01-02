//! Opt-in per-thread work counters for profiling data-dependent complexity drivers.
//!
//! When compiled with `--features profile-counters`, each thread accumulates
//! counts into a thread-local `[Cell<u64>; NUM_COUNTERS]` array without atomic
//! cache-line contention on hot paths. When `profile-counters` is disabled (the
//! default for all release/dist builds), [`add`], [`inc`], and `count!`
//! compile down to zero-cost no-ops.

#[cfg(any(feature = "profile-counters", test))]
use std::cell::Cell;
use std::collections::{BTreeMap, BTreeSet};
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::Mutex;

/// Total number of registered work counters.
pub const NUM_COUNTERS: usize = 20;

/// Work counter identifiers keyed by engine mechanism.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[repr(usize)]
pub enum Ctr {
    /// Calls to `sv::partial_pipeline`.
    SvPartialPipeline = 0,
    /// Position keys snapshotted into `BTreeSet`s inside `sv::partial_pipeline`.
    SvSnapshotKeys = 1,
    /// Calls to `realign::partial_pipeline`.
    RealignPartialPipeline = 2,
    /// `loaded_regions` entries scanned in `Reference::get_base`.
    RefRegionsScanned = 3,
    /// `.crai` index entries examined during CRAM region queries.
    CraiRowsExamined = 4,
    /// `.crai` index entries matched during CRAM region queries.
    CraiRowsMatched = 5,
    /// CRAM container records visited during slice decode.
    CramRecordsVisited = 6,
    /// CRAM container records yielded after alignment-span filtering.
    CramRecordsYielded = 7,
    /// CRAM data containers decoded.
    CramContainerDecodes = 8,
    /// Calls to `sv::is_best_sv_used`.
    SvBestUsedCalls = 9,
    /// Soft-clip clusters visited inside `sv::is_best_sv_used`.
    SvSclipsVisited = 10,
    /// Candidate pairs visited in `realignlgins30`.
    Lgins30PairsVisited = 11,
    /// In-window candidate pairs evaluated in `realignlgins30`.
    Lgins30PairsInWindow = 12,
    /// Calls to `bam::query_region_iter`.
    QueryRegionCalls = 13,
    /// BAM/CRAM reader opens.
    ReaderOpens = 14,
    /// BAI/CRAI index bytes read.
    IndexBytesRead = 15,
    /// Variant description comparisons in `Vars::variant_by_desc` / `update_variant_by_desc`.
    VarDescComparisons = 16,
    /// CRAM slices decoded (blocks decompressed and records unpacked).
    CramSlicesDecoded = 17,
    /// CRAM records rejected before full field materialization on the direct fast path.
    CramRecordsSkippedPreMaterialize = 18,
    /// Legacy `sv.rs` remote mate/endpoint re-scans vetoed by the index collapsed-repeat sink guard.
    SvMateWindowSinkVetoed = 19,
}

impl Ctr {
    /// All counter variants in index order.
    pub const ALL: [Self; NUM_COUNTERS] = [
        Self::SvPartialPipeline,
        Self::SvSnapshotKeys,
        Self::RealignPartialPipeline,
        Self::RefRegionsScanned,
        Self::CraiRowsExamined,
        Self::CraiRowsMatched,
        Self::CramRecordsVisited,
        Self::CramRecordsYielded,
        Self::CramContainerDecodes,
        Self::SvBestUsedCalls,
        Self::SvSclipsVisited,
        Self::Lgins30PairsVisited,
        Self::Lgins30PairsInWindow,
        Self::QueryRegionCalls,
        Self::ReaderOpens,
        Self::IndexBytesRead,
        Self::VarDescComparisons,
        Self::CramSlicesDecoded,
        Self::CramRecordsSkippedPreMaterialize,
        Self::SvMateWindowSinkVetoed,
    ];

    /// Stable snake_case key used in JSON reports.
    #[inline]
    pub const fn name(self) -> &'static str {
        match self {
            Self::SvPartialPipeline => "sv_partial_pipeline",
            Self::SvSnapshotKeys => "sv_snapshot_keys",
            Self::RealignPartialPipeline => "realign_partial_pipeline",
            Self::RefRegionsScanned => "ref_regions_scanned",
            Self::CraiRowsExamined => "crai_rows_examined",
            Self::CraiRowsMatched => "crai_rows_matched",
            Self::CramRecordsVisited => "cram_records_visited",
            Self::CramRecordsYielded => "cram_records_yielded",
            Self::CramContainerDecodes => "cram_container_decodes",
            Self::SvBestUsedCalls => "sv_best_used_calls",
            Self::SvSclipsVisited => "sv_sclips_visited",
            Self::Lgins30PairsVisited => "lgins30_pairs_visited",
            Self::Lgins30PairsInWindow => "lgins30_pairs_in_window",
            Self::QueryRegionCalls => "query_region_calls",
            Self::ReaderOpens => "reader_opens",
            Self::IndexBytesRead => "index_bytes_read",
            Self::VarDescComparisons => "var_desc_comparisons",
            Self::CramSlicesDecoded => "cram_slices_decoded",
            Self::CramRecordsSkippedPreMaterialize => "cram_records_skipped_pre_materialize",
            Self::SvMateWindowSinkVetoed => "sv_mate_window_sink_vetoed",
        }
    }

    /// Numeric index into the counter array.
    #[inline(always)]
    pub const fn index(self) -> usize {
        self as usize
    }
}

/// Immutable snapshot of counter values.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CounterSnapshot {
    values: [u64; NUM_COUNTERS],
}

impl Default for CounterSnapshot {
    fn default() -> Self {
        Self::new()
    }
}

impl CounterSnapshot {
    /// Creates a zero-initialized counter snapshot.
    #[inline]
    pub const fn new() -> Self {
        Self {
            values: [0u64; NUM_COUNTERS],
        }
    }

    /// Returns the recorded count for `counter`.
    #[inline]
    pub fn get(&self, counter: Ctr) -> u64 {
        self.values.get(counter.index()).copied().unwrap_or(0)
    }

    /// Returns the raw counter slice in [`Ctr::ALL`] order.
    #[inline]
    pub fn as_slice(&self) -> &[u64; NUM_COUNTERS] {
        &self.values
    }

    /// Serializes the snapshot as a deterministic JSON object string.
    pub fn to_json(&self) -> String {
        use std::fmt::Write;
        let mut out = String::with_capacity(512);
        out.push_str("{\n");
        for (i, ctr) in Ctr::ALL.iter().enumerate() {
            let val = self.get(*ctr);
            let _ = write!(out, "  \"{}\": {}", ctr.name(), val);
            if i + 1 < NUM_COUNTERS {
                out.push(',');
            }
            out.push('\n');
        }
        out.push('}');
        out
    }
}

#[cfg(feature = "profile-counters")]
thread_local! {
    static LOCAL: [Cell<u64>; NUM_COUNTERS] = const { [const { Cell::new(0) }; NUM_COUNTERS] };
}

#[cfg(feature = "profile-counters")]
static SHARDS: Mutex<[u64; NUM_COUNTERS]> = Mutex::new([0u64; NUM_COUNTERS]);

// Test-only per-thread fallback so complexity assertions stay meaningful under
// plain `cargo test`: with `profile-counters` off (the default build), the
// `test_inc` hook records here instead of compiling to a no-op. Never present in
// production builds, and the process-wide `snapshot` stays zero.
#[cfg(all(test, not(feature = "profile-counters")))]
thread_local! {
    static TEST_LOCAL: [Cell<u64>; NUM_COUNTERS] = const { [const { Cell::new(0) }; NUM_COUNTERS] };
}

/// Records one `counter` increment for the `#[cfg(test)]` fallback used by default
/// test builds; compiled out everywhere else.
#[cfg(all(test, not(feature = "profile-counters")))]
#[inline(always)]
pub fn test_inc(counter: Ctr) {
    TEST_LOCAL.with(|cells| {
        if let Some(cell) = cells.get(counter.index()) {
            cell.set(cell.get().saturating_add(1));
        }
    });
}

/// Returns `true` when `profile-counters` instrumentation is compiled in.
#[inline(always)]
pub const fn is_enabled() -> bool {
    cfg!(feature = "profile-counters")
}

/// Adds `delta` to `counter` on the current thread when `profile-counters` is enabled.
/// Compiles to a no-op when `profile-counters` is disabled.
#[cfg(feature = "profile-counters")]
#[inline(always)]
pub fn add(counter: Ctr, delta: u64) {
    LOCAL.with(|cells| {
        if let Some(cell) = cells.get(counter.index()) {
            cell.set(cell.get().saturating_add(delta));
        }
    });
}

/// Adds `delta` to `counter` on the current thread when `profile-counters` is enabled.
/// Compiles to a no-op when `profile-counters` is disabled.
#[cfg(not(feature = "profile-counters"))]
#[inline(always)]
pub fn add(_counter: Ctr, _delta: u64) {}

/// Increments `counter` by 1 on the current thread when `profile-counters` is enabled.
/// Compiles to a no-op when `profile-counters` is disabled.
#[inline(always)]
pub fn inc(counter: Ctr) {
    add(counter, 1);
}

/// Reads the current thread's local counter value (0 when `profile-counters` is disabled).
#[cfg(feature = "profile-counters")]
#[inline]
pub fn get_local(counter: Ctr) -> u64 {
    LOCAL.with(|cells| cells.get(counter.index()).map(Cell::get).unwrap_or(0))
}

/// Reads the current thread's local counter value (0 when `profile-counters` is disabled).
#[cfg(not(feature = "profile-counters"))]
#[inline(always)]
pub fn get_local(counter: Ctr) -> u64 {
    #[cfg(test)]
    {
        TEST_LOCAL.with(|cells| cells.get(counter.index()).map(Cell::get).unwrap_or(0))
    }
    #[cfg(not(test))]
    {
        let _ = counter;
        0
    }
}

/// Flushes the current thread's local counters into the process-wide shard accumulator
/// and resets the thread-local cells to zero.
#[cfg(feature = "profile-counters")]
pub fn flush_thread_local() {
    let mut local_vals = [0u64; NUM_COUNTERS];
    let mut any_nonzero = false;
    LOCAL.with(|cells| {
        for (dst, cell) in local_vals.iter_mut().zip(cells.iter()) {
            let v = cell.replace(0);
            *dst = v;
            if v != 0 {
                any_nonzero = true;
            }
        }
    });
    if any_nonzero {
        if let Ok(mut totals) = SHARDS.lock() {
            for (tot, v) in totals.iter_mut().zip(local_vals.iter()) {
                *tot = tot.saturating_add(*v);
            }
        }
    }
}

/// Flushes the current thread's local counters into the process-wide shard accumulator.
/// Compiles to a no-op when `profile-counters` is disabled.
#[cfg(not(feature = "profile-counters"))]
#[inline(always)]
pub fn flush_thread_local() {}

/// Returns a snapshot of the current thread's counters without touching process-wide totals.
#[cfg(feature = "profile-counters")]
pub fn snapshot_local() -> CounterSnapshot {
    let mut values = [0u64; NUM_COUNTERS];
    LOCAL.with(|cells| {
        for (dst, cell) in values.iter_mut().zip(cells.iter()) {
            *dst = cell.get();
        }
    });
    CounterSnapshot { values }
}

/// Returns a snapshot of the current thread's counters (all zeros when disabled).
#[cfg(not(feature = "profile-counters"))]
#[inline(always)]
pub fn snapshot_local() -> CounterSnapshot {
    CounterSnapshot::new()
}

/// Returns a combined snapshot of flushed worker totals plus the current thread's
/// unflushed counters.
#[cfg(feature = "profile-counters")]
pub fn snapshot() -> CounterSnapshot {
    let mut values = [0u64; NUM_COUNTERS];
    if let Ok(totals) = SHARDS.lock() {
        values = *totals;
    }
    LOCAL.with(|cells| {
        for (dst, cell) in values.iter_mut().zip(cells.iter()) {
            *dst = dst.saturating_add(cell.get());
        }
    });
    CounterSnapshot { values }
}

/// Returns a combined snapshot of counters (all zeros when `profile-counters` is disabled).
#[cfg(not(feature = "profile-counters"))]
#[inline(always)]
pub fn snapshot() -> CounterSnapshot {
    CounterSnapshot::new()
}

/// Resets the current thread's local counters to zero.
#[cfg(feature = "profile-counters")]
pub fn reset_local() {
    LOCAL.with(|cells| {
        for cell in cells.iter() {
            cell.set(0);
        }
    });
}

/// Resets the current thread's local counters to zero (no-op when disabled).
#[cfg(not(feature = "profile-counters"))]
#[inline(always)]
pub fn reset_local() {
    #[cfg(test)]
    TEST_LOCAL.with(|cells| {
        for cell in cells.iter() {
            cell.set(0);
        }
    });
}

/// Resets both the current thread's local counters and the process-wide accumulator.
#[cfg(feature = "profile-counters")]
pub fn reset_all() {
    reset_local();
    if let Ok(mut totals) = SHARDS.lock() {
        *totals = [0u64; NUM_COUNTERS];
    }
}

/// Resets all counters (no-op when `profile-counters` is disabled).
#[cfg(not(feature = "profile-counters"))]
#[inline(always)]
pub fn reset_all() {}

/// Zero-default-cost work counter macro (enabled when `vardictrust-core/profile-counters` is active).
#[cfg(feature = "profile-counters")]
#[macro_export]
macro_rules! count {
    ($c:ident, $n:expr) => {{
        $crate::counters::add($crate::counters::Ctr::$c, $n as u64);
    }};
    ($c:ident) => {{
        $crate::counters::inc($crate::counters::Ctr::$c);
    }};
}

/// Zero-default-cost work counter macro.
///
/// Expands to nothing when the `profile-counters` feature on `vardictrust-core` is disabled,
/// so arguments are not evaluated and no code is emitted in default builds.
#[cfg(not(feature = "profile-counters"))]
#[macro_export]
macro_rules! count {
    ($c:ident, $n:expr) => {{}};
    ($c:ident) => {{}};
}

// ---------------------------------------------------------------------------
// Always-On Thread-Safe `--sv` Resource-Cap Transparency Telemetry
// ---------------------------------------------------------------------------

/// Maximum number of lexicographically-smallest `chrom:start-end` (or missing partner contig)
/// example loci retained per evidence-limiting `--sv` cap category in [`SvCapTelemetry`].
pub const MAX_SV_CAP_EXAMPLE_LOCI: usize = 3;

/// Total number of evidence-limiting `--sv` / auxiliary-tag / audit resource cap categories.
pub const NUM_SV_EVIDENCE_CAPS: usize = 23;

/// Evidence-limiting `--sv` resource cap categories tracked by [`SvCapTelemetry`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[non_exhaustive]
#[repr(usize)]
pub enum SvCapCategory {
    /// Local SV windows or long-read clusters skipped by the 3-tier collapsed-repeat sink guard.
    SinkGuardLocalWindows = 0,
    /// Pass 2 BND/OEA windows skipped by the Tier-1 CRAI collapsed-repeat sink guard.
    SinkGuardPass2Windows = 1,
    /// `ReadStratum::SvCandidate` reads evicted or skipped by window/tile byte reservoirs.
    LocalSvReadsEvicted = 2,
    /// Tile/amplicon SV collector intervals clamped by `MAX_LOGICAL_WINDOWS = 16,384`.
    LocalLogicalWindowsCapped = 3,
    /// Local assembly windows where any `k` order reached `MAX_GRAPH_KMERS = 65,536`.
    AsmGraphKmersCappedWindows = 4,
    /// Local assembly windows where best-first search truncated at `MAX_SEARCH_EXPANSIONS = 32,768`
    /// or `MAX_STALE_EXPANSIONS_AFTER_SINK_SATURATION = 2,048`.
    AsmSearchTruncatedWindows = 5,
    /// Local assembly windows where candidate haplotypes were capped at `MAX_CANDIDATE_PATHS = 32`.
    AsmCandidatePathsCappedWindows = 6,
    /// Local SV windows where eligible SV events exceeded `MAX_SCORED_EVENTS_PER_WINDOW = 8`.
    LocalScoredEventsCappedWindows = 7,
    /// Local SV windows whose reference slice was clamped to `MAX_ASM_WINDOW_REF_SPAN_BP = 3,072`.
    LocalWindowSpanClampedWindows = 8,
    /// Long-read POA consensus reads skipped to honor `MAX_POA_DAG_NODES = 12,000`,
    /// `max_dp_cells`, or bounded DP band limits.
    PoaReadsCappedByNodes = 9,
    /// Long-read tile collector evictions/skips across `MAX_LONG_READ_TILE_BYTES = 16 MiB`,
    /// `MAX_LONG_READ_CLUSTERS = 1,024`, and `MAX_LONG_READ_TILE_SPANS = 8,192`.
    PoaTileCapEvictions = 10,
    /// Breakpoint-graph edges dropped at `MAX_TILE_EDGES = 32,768..2,097,152` or
    /// `MAX_GLOBAL_GRAPH_BYTES = 128 MiB..512 MiB`.
    GraphDroppedEdges = 11,
    /// Breakpoint-graph OEA anchor bins dropped at `MAX_TILE_OEA_ANCHORS = 16,384..1,048,576` or
    /// `MAX_GLOBAL_GRAPH_BYTES = 128 MiB..512 MiB`.
    GraphDroppedOeaAnchors = 12,
    /// Pass 2 BND/OEA candidate clusters truncated at `MAX_PASS2_CLUSTERS = 8,192..32,768`.
    Pass2ClustersCapped = 13,
    /// Pass 2 windows whose BAM/CRAM stream hit `MAX_PASS2_SCAN_READS = 16,384` (or EOF
    /// unplaced-unmapped `UnplacedScanBudget`).
    Pass2ScanTruncatedWindows = 14,
    /// Pass 2 windows where SV junction/OEA reads or fragments hit `MAX_PASS2_WINDOW_READS = 256`
    /// or `MAX_PASS2_FRAGS_PER_SIDE = 4,096`.
    Pass2WindowReadsCappedWindows = 15,
    /// Pass 1/Pass 2 SV partner contigs present in BAM/CRAM headers (`SA:Z:`/`RNEXT`) but absent
    /// from the `-G` reference FASTA `.fai` index.
    Pass2OffFastaPartnersSkipped = 16,
    /// SV contig alignment or haplotype scoring drops caused by `max_seq_len`, `max_dp_cells`,
    /// `max_haplotype_len`, or `max_read_len` caps (`sv_align` / `sv_score`).
    SvAlignScoreCapped = 17,
    /// BAM/CRAM auxiliary tag (`SA:Z:`/`MM`/`ML`), placed-OEA read-length, `UnplacedScanBudget`,
    /// or `SA:Z` vote-filter cap drops (recorded only when the corresponding consumer is active).
    BamAuxTagOrOeaCapped = 18,
    /// Tripped collapsed-repeat sink-bin evictions, `MAX_SPAN_WINDOWS` trailing-window drops,
    /// or `sv_collect` oversized/empty read rejections.
    SvCollectorOrSinkEvicted = 19,
    /// Legacy `sv.rs` remote mate/endpoint re-scans skipped by the index collapsed-repeat sink guard (`Issue #229`, Switch `#64`).
    SinkGuardLegacyRescanWindows = 20,
    /// Pre-VCF soft-filter audit records dropped after reaching `MAX_AUDIT_RECORDS_TOTAL = 200,000` (`Issue #185`, Switch `#67`).
    PreVcfDropAuditCapped = 21,
    /// SV records tagged with soft `FILTER=Blacklist` via user-supplied `--sv-blacklist` (`Issue #241`).
    SvBlacklistFiltered = 22,
}

impl SvCapCategory {
    /// All 23 evidence-limiting resource cap categories in canonical index order.
    pub const ALL: [Self; NUM_SV_EVIDENCE_CAPS] = [
        Self::SinkGuardLocalWindows,
        Self::SinkGuardPass2Windows,
        Self::LocalSvReadsEvicted,
        Self::LocalLogicalWindowsCapped,
        Self::AsmGraphKmersCappedWindows,
        Self::AsmSearchTruncatedWindows,
        Self::AsmCandidatePathsCappedWindows,
        Self::LocalScoredEventsCappedWindows,
        Self::LocalWindowSpanClampedWindows,
        Self::PoaReadsCappedByNodes,
        Self::PoaTileCapEvictions,
        Self::GraphDroppedEdges,
        Self::GraphDroppedOeaAnchors,
        Self::Pass2ClustersCapped,
        Self::Pass2ScanTruncatedWindows,
        Self::Pass2WindowReadsCappedWindows,
        Self::Pass2OffFastaPartnersSkipped,
        Self::SvAlignScoreCapped,
        Self::BamAuxTagOrOeaCapped,
        Self::SvCollectorOrSinkEvicted,
        Self::SinkGuardLegacyRescanWindows,
        Self::PreVcfDropAuditCapped,
        Self::SvBlacklistFiltered,
    ];

    /// Stable snake_case category key used in `stderr` warnings and `--stats-json` `"sv_caps"`.
    #[inline]
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::SinkGuardLocalWindows => "sink_guard_local_windows",
            Self::SinkGuardPass2Windows => "sink_guard_pass2_windows",
            Self::LocalSvReadsEvicted => "local_sv_reads_evicted",
            Self::LocalLogicalWindowsCapped => "local_logical_windows_capped",
            Self::AsmGraphKmersCappedWindows => "asm_graph_kmers_capped_windows",
            Self::AsmSearchTruncatedWindows => "asm_search_truncated_windows",
            Self::AsmCandidatePathsCappedWindows => "asm_candidate_paths_capped_windows",
            Self::LocalScoredEventsCappedWindows => "local_scored_events_capped_windows",
            Self::LocalWindowSpanClampedWindows => "local_window_span_clamped_windows",
            Self::PoaReadsCappedByNodes => "poa_reads_capped_by_nodes",
            Self::PoaTileCapEvictions => "poa_tile_cap_evictions",
            Self::GraphDroppedEdges => "graph_dropped_edges",
            Self::GraphDroppedOeaAnchors => "graph_dropped_oea_anchors",
            Self::Pass2ClustersCapped => "pass2_clusters_capped",
            Self::Pass2ScanTruncatedWindows => "pass2_scan_truncated_windows",
            Self::Pass2WindowReadsCappedWindows => "pass2_window_reads_capped_windows",
            Self::Pass2OffFastaPartnersSkipped => "pass2_off_fasta_partners_skipped",
            Self::SvAlignScoreCapped => "sv_align_score_capped",
            Self::BamAuxTagOrOeaCapped => "bam_aux_tag_or_oea_capped",
            Self::SvCollectorOrSinkEvicted => "sv_collector_or_sink_evicted",
            Self::SinkGuardLegacyRescanWindows => "sink_guard_legacy_rescan_windows",
            Self::PreVcfDropAuditCapped => "pre_vcf_drop_audit_capped",
            Self::SvBlacklistFiltered => "sv_blacklist_filtered",
        }
    }

    /// Human-readable `<cap_name>=<limit>` descriptor printed in deterministic `stderr` warnings.
    #[inline]
    #[must_use]
    pub const fn cap_limit_label(self) -> &'static str {
        match self {
            Self::SinkGuardLocalWindows => "tier2_min_raw_reads=25000/tier3_min_raw_reads=250000",
            Self::SinkGuardPass2Windows => "crai_max_ov_slices_1kb=128/crai_max_bytes_1kb=32MiB",
            Self::LocalSvReadsEvicted => "MAX_WINDOW_BYTES=2MiB/MAX_TILE_BYTES=16MiB",
            Self::LocalLogicalWindowsCapped => "MAX_LOGICAL_WINDOWS=16384",
            Self::AsmGraphKmersCappedWindows => "MAX_GRAPH_KMERS=65536",
            Self::AsmSearchTruncatedWindows => {
                "MAX_SEARCH_EXPANSIONS=32768/MAX_STALE_EXPANSIONS_AFTER_SINK_SATURATION=2048"
            }
            Self::AsmCandidatePathsCappedWindows => "MAX_CANDIDATE_PATHS=32",
            Self::LocalScoredEventsCappedWindows => "MAX_SCORED_EVENTS_PER_WINDOW=8",
            Self::LocalWindowSpanClampedWindows => "MAX_ASM_WINDOW_REF_SPAN_BP=3072",
            Self::PoaReadsCappedByNodes => "MAX_POA_DAG_NODES=12000",
            Self::PoaTileCapEvictions => {
                "MAX_LONG_READ_TILE_BYTES=16MiB/MAX_LONG_READ_CLUSTERS=1024..65536/MAX_LONG_READ_TILE_SPANS=8192"
            }
            Self::GraphDroppedEdges => {
                "MAX_TILE_EDGES=32768..2097152/MAX_GLOBAL_GRAPH_BYTES=128MiB..512MiB"
            }
            Self::GraphDroppedOeaAnchors => {
                "MAX_TILE_OEA_ANCHORS=16384..1048576/MAX_GLOBAL_GRAPH_BYTES=128MiB..512MiB"
            }
            Self::Pass2ClustersCapped => "MAX_PASS2_CLUSTERS=8192..32768",
            Self::Pass2ScanTruncatedWindows => "MAX_PASS2_SCAN_READS=16384",
            Self::Pass2WindowReadsCappedWindows => {
                "MAX_PASS2_WINDOW_READS=256/MAX_PASS2_FRAGS_PER_SIDE=4096/MAX_OEA_SPAN=dynamic"
            }
            Self::Pass2OffFastaPartnersSkipped => "fasta_fai_missing_contig=skip",
            Self::SvAlignScoreCapped => {
                "MAX_SEQ_LEN=32768/MAX_DP_CELLS=4194304..67108864/MAX_HAP_LEN=16384/MAX_SCORE_READ=8192"
            }
            Self::BamAuxTagOrOeaCapped => {
                "SA_TAG_BYTES=dynamic/MM_ML_TAG_BYTES=dynamic/OEA_READ_LEN=dynamic/SA_SEGMENTS=dynamic"
            }
            Self::SvCollectorOrSinkEvicted => {
                "SINK_TRIPPED_BIN_EVICTED=dynamic/MAX_SPAN_WINDOWS=68/SV_COLLECT_OVERSIZED=4096"
            }
            Self::SinkGuardLegacyRescanWindows => {
                "crai_sv_rescan_hard_skip_slices_1kb=64/bam_pass2_sink=dynamic"
            }
            Self::PreVcfDropAuditCapped => "MAX_AUDIT_RECORDS_TOTAL=200000",
            Self::SvBlacklistFiltered => "--sv-blacklist soft FILTER=Blacklist",
        }
    }

    /// Numeric index into the 23-element [`SvCapTelemetry`] counter array.
    #[inline(always)]
    #[must_use]
    pub const fn index(self) -> usize {
        self as usize
    }
}

impl std::fmt::Display for SvCapCategory {
    #[inline]
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(self.name())
    }
}

#[inline]
fn atomic_saturating_add(slot: &AtomicU64, delta: u64) {
    if delta == 0 {
        return;
    }
    let _ = slot.fetch_update(Ordering::Relaxed, Ordering::Relaxed, |cur| {
        Some(cur.saturating_add(delta))
    });
}

#[inline]
fn insert_bounded_smallest_locus(set: &mut BTreeSet<String>, locus: &str) {
    if locus.is_empty() || set.contains(locus) {
        return;
    }
    if set.len() < MAX_SV_CAP_EXAMPLE_LOCI {
        set.insert(locus.to_string());
    } else if set.last().is_some_and(|max_cur| locus < max_cur.as_str()) {
        set.pop_last();
        set.insert(locus.to_string());
    }
}

fn sanitize_locus_for_terminal(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for c in s.chars() {
        let code = c as u32;
        if code < 0x20 || c == '\x7f' || (0x80..=0x9f).contains(&code) {
            for esc in c.escape_default() {
                out.push(esc);
            }
        } else {
            out.push(c);
        }
    }
    out
}

fn push_json_escaped_str(out: &mut String, s: &str) {
    use std::fmt::Write as _;
    out.push('"');
    for c in s.chars() {
        match c {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\x08' => out.push_str("\\b"),
            '\x0c' => out.push_str("\\f"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            c if (c as u32) < 0x20 => {
                let _ = write!(out, "\\u{:04x}", c as u32);
            }
            c => out.push(c),
        }
    }
    out.push('"');
}

/// Thread-safe, deterministic resource-cap telemetry for `--sv=local|graph|full`.
///
/// Tracks all 20 evidence-limiting `--sv` / auxiliary-tag caps via lock-free [`AtomicU64`] counters
/// alongside up to [`MAX_SV_CAP_EXAMPLE_LOCI`] (`3`) lexicographically-smallest `chrom:start-end`
/// (or missing partner contig) example loci per category (guaranteeing arrival-order and `-th`
/// thread-count invariance), plus 4 informational counters (`local_wt_reads_downsampled`,
/// `poa_clusters_subsampled`, `sink_untripped_bins_evicted`, `asm_snp_bubble_dedup_capped_windows`)
/// reported exclusively in `--stats-json`.
#[derive(Debug)]
pub struct SvCapTelemetry {
    counts: [AtomicU64; NUM_SV_EVIDENCE_CAPS],
    local_wt_reads_downsampled: AtomicU64,
    poa_clusters_subsampled: AtomicU64,
    sink_untripped_bins_evicted: AtomicU64,
    asm_snp_bubble_dedup_capped_windows: AtomicU64,
    example_loci: Mutex<BTreeMap<&'static str, BTreeSet<String>>>,
}

impl Default for SvCapTelemetry {
    #[inline]
    fn default() -> Self {
        Self::new()
    }
}

impl SvCapTelemetry {
    /// Creates a zero-initialized [`SvCapTelemetry`].
    #[must_use]
    pub const fn new() -> Self {
        Self {
            counts: [const { AtomicU64::new(0) }; NUM_SV_EVIDENCE_CAPS],
            local_wt_reads_downsampled: AtomicU64::new(0),
            poa_clusters_subsampled: AtomicU64::new(0),
            sink_untripped_bins_evicted: AtomicU64::new(0),
            asm_snp_bubble_dedup_capped_windows: AtomicU64::new(0),
            example_loci: Mutex::new(BTreeMap::new()),
        }
    }

    /// Records `delta` occurrences of `category` and optionally merges `locus` (`chrom:start-end`)
    /// into the 3 lexicographically-smallest example loci for `category`.
    ///
    /// No-op when `delta == 0`.
    pub fn record(&self, category: SvCapCategory, delta: u64, locus: Option<&str>) {
        if delta == 0 {
            return;
        }
        if let Some(slot) = self.counts.get(category.index()) {
            atomic_saturating_add(slot, delta);
        }
        if let Some(loc) = locus.filter(|s| !s.is_empty()) {
            let mut map = self.example_loci.lock().unwrap_or_else(|e| e.into_inner());
            let set = map.entry(category.name()).or_default();
            insert_bounded_smallest_locus(set, loc);
        }
    }

    /// Records `delta` occurrences of `category` and merges all non-empty `loci` into the 3
    /// lexicographically-smallest example loci under a single mutex acquisition.
    ///
    /// No-op when `delta == 0`.
    pub fn record_loci<'a, I>(&self, category: SvCapCategory, delta: u64, loci: I)
    where
        I: IntoIterator<Item = &'a str>,
    {
        if delta == 0 {
            return;
        }
        if let Some(slot) = self.counts.get(category.index()) {
            atomic_saturating_add(slot, delta);
        }
        let mut iter = loci.into_iter().filter(|s| !s.is_empty()).peekable();
        if iter.peek().is_some() {
            let mut map = self.example_loci.lock().unwrap_or_else(|e| e.into_inner());
            let set = map.entry(category.name()).or_default();
            for loc in iter {
                insert_bounded_smallest_locus(set, loc);
            }
        }
    }

    /// Increments the informational `local_wt_reads_downsampled` counter (`--stats-json` only).
    #[inline]
    pub fn record_local_wt_reads_downsampled(&self, delta: u64) {
        atomic_saturating_add(&self.local_wt_reads_downsampled, delta);
    }

    /// Increments the informational `poa_clusters_subsampled` counter (`--stats-json` only).
    #[inline]
    pub fn record_poa_clusters_subsampled(&self, delta: u64) {
        atomic_saturating_add(&self.poa_clusters_subsampled, delta);
    }

    /// Increments the informational `sink_untripped_bins_evicted` counter (`--stats-json` only).
    #[inline]
    pub fn record_sink_untripped_bins_evicted(&self, delta: u64) {
        atomic_saturating_add(&self.sink_untripped_bins_evicted, delta);
    }

    /// Increments the informational `asm_snp_bubble_dedup_capped_windows` counter (`--stats-json` only).
    #[inline]
    pub fn record_asm_snp_bubble_dedup_capped_windows(&self, delta: u64) {
        atomic_saturating_add(&self.asm_snp_bubble_dedup_capped_windows, delta);
    }

    /// Returns the accumulated count for `category`.
    #[inline]
    #[must_use]
    pub fn count(&self, category: SvCapCategory) -> u64 {
        self.counts
            .get(category.index())
            .map_or(0, |s| s.load(Ordering::Relaxed))
    }

    /// Returns the informational `local_wt_reads_downsampled` count.
    #[inline]
    #[must_use]
    pub fn local_wt_reads_downsampled(&self) -> u64 {
        self.local_wt_reads_downsampled.load(Ordering::Relaxed)
    }

    /// Returns the informational `poa_clusters_subsampled` count.
    #[inline]
    #[must_use]
    pub fn poa_clusters_subsampled(&self) -> u64 {
        self.poa_clusters_subsampled.load(Ordering::Relaxed)
    }

    /// Returns the informational `sink_untripped_bins_evicted` count.
    #[inline]
    #[must_use]
    pub fn sink_untripped_bins_evicted(&self) -> u64 {
        self.sink_untripped_bins_evicted.load(Ordering::Relaxed)
    }

    /// Returns the informational `asm_snp_bubble_dedup_capped_windows` count.
    #[inline]
    #[must_use]
    pub fn asm_snp_bubble_dedup_capped_windows(&self) -> u64 {
        self.asm_snp_bubble_dedup_capped_windows
            .load(Ordering::Relaxed)
    }

    /// Returns `true` iff any of the 23 tracked categories (22 evidence-limiting resource caps +
    /// soft `sv_blacklist_filtered`) has count `> 0`.
    ///
    /// Informational counters (`local_wt_reads_downsampled`, `poa_clusters_subsampled`,
    /// `sink_untripped_bins_evicted`, `asm_snp_bubble_dedup_capped_windows`) never set `any_triggered`.
    #[inline]
    #[must_use]
    pub fn any_triggered(&self) -> bool {
        self.counts.iter().any(|c| c.load(Ordering::Relaxed) > 0)
    }

    /// Returns a cloned sorted list (`len <= 3`) of the lexicographically-smallest example loci
    /// recorded for `category`.
    #[must_use]
    pub fn example_loci_for(&self, category: SvCapCategory) -> Vec<String> {
        let map = self.example_loci.lock().unwrap_or_else(|e| e.into_inner());
        map.get(category.name())
            .map(|s| s.iter().cloned().collect())
            .unwrap_or_default()
    }

    /// Formats the deterministic multi-line `stderr` warning block when [`Self::any_triggered`] is
    /// `true`, or returns `None` when no evidence-limiting cap was reached.
    #[must_use]
    pub fn format_stderr_warning(&self) -> Option<String> {
        use std::fmt::Write as _;
        if !self.any_triggered() {
            return None;
        }
        let map = self.example_loci.lock().unwrap_or_else(|e| e.into_inner());
        let only_blacklist = SvCapCategory::ALL
            .iter()
            .copied()
            .all(|cat| cat == SvCapCategory::SvBlacklistFiltered || self.count(cat) == 0);
        let mut out = String::with_capacity(256);
        if only_blacklist {
            out.push_str(
                "vardictrust: info: --sv-blacklist soft-filtered SV record(s) with FILTER=Blacklist (use --stats-json <path> for full machine-readable counts):\n",
            );
        } else {
            out.push_str(
                "vardictrust: warning: --sv resource cap(s) reached; SV sensitivity may be reduced in affected loci (use --stats-json <path> for full machine-readable counts):\n",
            );
        }
        for cat in SvCapCategory::ALL {
            let cnt = self.count(cat);
            if cnt == 0 {
                continue;
            }
            let _ = write!(
                out,
                "  - {}: {} ({}",
                cat.name(),
                cnt,
                cat.cap_limit_label()
            );
            if let Some(loci) = map.get(cat.name()).filter(|s| !s.is_empty()) {
                out.push_str("; e.g. ");
                for (idx, loc) in loci.iter().enumerate() {
                    if idx > 0 {
                        out.push_str(", ");
                    }
                    out.push_str(&sanitize_locus_for_terminal(loc));
                }
            }
            out.push_str(")\n");
        }
        Some(out)
    }

    /// Serializes `self` as a deterministic JSON object suitable for embedding at `base_indent`
    /// inside `--stats-json` under `"sv_caps"`.
    #[must_use]
    pub fn to_json_indented(&self, base_indent: &str) -> String {
        use std::fmt::Write as _;
        let any = self.any_triggered();
        let map = self.example_loci.lock().unwrap_or_else(|e| e.into_inner());
        let mut out = String::with_capacity(1024);
        let field_indent = format!("{base_indent}  ");
        let inner_indent = format!("{base_indent}    ");
        let elem_indent = format!("{base_indent}      ");

        out.push_str("{\n");
        let _ = writeln!(out, "{field_indent}\"any_triggered\": {any},");
        for cat in SvCapCategory::ALL {
            let _ = writeln!(
                out,
                "{field_indent}\"{}\": {},",
                cat.name(),
                self.count(cat)
            );
        }
        let _ = writeln!(
            out,
            "{field_indent}\"local_wt_reads_downsampled\": {},",
            self.local_wt_reads_downsampled()
        );
        let _ = writeln!(
            out,
            "{field_indent}\"poa_clusters_subsampled\": {},",
            self.poa_clusters_subsampled()
        );
        let _ = writeln!(
            out,
            "{field_indent}\"sink_untripped_bins_evicted\": {},",
            self.sink_untripped_bins_evicted()
        );
        let _ = writeln!(
            out,
            "{field_indent}\"asm_snp_bubble_dedup_capped_windows\": {},",
            self.asm_snp_bubble_dedup_capped_windows()
        );

        let active_loci: Vec<(&'static str, &BTreeSet<String>)> = map
            .iter()
            .filter(|(_, s)| !s.is_empty())
            .map(|(&k, s)| (k, s))
            .collect();
        if active_loci.is_empty() {
            let _ = writeln!(out, "{field_indent}\"example_loci\": {{}}");
        } else {
            let _ = writeln!(out, "{field_indent}\"example_loci\": {{");
            for (idx, (cat_name, loci)) in active_loci.iter().enumerate() {
                let _ = writeln!(out, "{inner_indent}\"{cat_name}\": [");
                let loci_len = loci.len();
                for (l_idx, loc) in loci.iter().enumerate() {
                    out.push_str(&elem_indent);
                    push_json_escaped_str(&mut out, loc);
                    if l_idx + 1 < loci_len {
                        out.push(',');
                    }
                    out.push('\n');
                }
                out.push_str(&inner_indent);
                out.push(']');
                if idx + 1 < active_loci.len() {
                    out.push(',');
                }
                out.push('\n');
            }
            let _ = writeln!(out, "{field_indent}}}");
        }
        out.push_str(base_indent);
        out.push('}');
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn counter_names_and_indices_are_bijective() {
        for (idx, ctr) in Ctr::ALL.iter().copied().enumerate() {
            assert_eq!(ctr.index(), idx);
            assert!(!ctr.name().is_empty());
        }
    }

    #[cfg(feature = "profile-counters")]
    #[test]
    fn counters_increment_and_snapshot_when_enabled() {
        assert!(is_enabled());
        reset_local();
        let before = snapshot_local();
        assert_eq!(before.get(Ctr::SvPartialPipeline), 0);

        inc(Ctr::SvPartialPipeline);
        add(Ctr::SvSnapshotKeys, 42);
        crate::count!(RealignPartialPipeline);
        crate::count!(RefRegionsScanned, 7usize);

        let after_local = snapshot_local();
        assert_eq!(after_local.get(Ctr::SvPartialPipeline), 1);
        assert_eq!(after_local.get(Ctr::SvSnapshotKeys), 42);
        assert_eq!(after_local.get(Ctr::RealignPartialPipeline), 1);
        assert_eq!(after_local.get(Ctr::RefRegionsScanned), 7);
        assert_eq!(get_local(Ctr::SvSnapshotKeys), 42);

        let before_global = snapshot();
        flush_thread_local();
        assert_eq!(get_local(Ctr::SvSnapshotKeys), 0);
        let after_flush = snapshot();
        assert!(
            after_flush.get(Ctr::SvSnapshotKeys) >= before_global.get(Ctr::SvSnapshotKeys),
            "flushed snapshot must preserve thread-local increments"
        );
        assert!(after_flush.to_json().contains("\"sv_snapshot_keys\": "));
    }

    #[cfg(not(feature = "profile-counters"))]
    #[test]
    fn counters_are_zero_cost_noop_when_disabled() {
        assert!(!is_enabled());
        reset_local();
        inc(Ctr::SvPartialPipeline);
        add(Ctr::SvSnapshotKeys, 999);
        let side_effect_evaluated = std::cell::Cell::new(false);
        crate::count!(RefRegionsScanned, {
            side_effect_evaluated.set(true);
            123usize
        });
        assert!(
            !side_effect_evaluated.get(),
            "count! macro must not evaluate expression when profile-counters is disabled"
        );
        assert_eq!(get_local(Ctr::SvPartialPipeline), 0);
        assert_eq!(get_local(Ctr::SvSnapshotKeys), 0);
        let snap = snapshot();
        for ctr in Ctr::ALL {
            assert_eq!(snap.get(ctr), 0);
        }
    }

    #[test]
    fn sv_cap_telemetry_categories_smallest_loci_and_formatting() {
        assert_eq!(NUM_SV_EVIDENCE_CAPS, 23);
        assert_eq!(SvCapCategory::Pass2OffFastaPartnersSkipped.index(), 16);
        assert_eq!(
            SvCapCategory::Pass2OffFastaPartnersSkipped.name(),
            "pass2_off_fasta_partners_skipped"
        );
        assert_eq!(SvCapCategory::SvAlignScoreCapped.index(), 17);
        assert_eq!(SvCapCategory::BamAuxTagOrOeaCapped.index(), 18);
        assert_eq!(SvCapCategory::SvCollectorOrSinkEvicted.index(), 19);
        assert_eq!(SvCapCategory::SinkGuardLegacyRescanWindows.index(), 20);
        assert_eq!(
            SvCapCategory::SinkGuardLegacyRescanWindows.name(),
            "sink_guard_legacy_rescan_windows"
        );
        assert_eq!(SvCapCategory::PreVcfDropAuditCapped.index(), 21);
        assert_eq!(
            SvCapCategory::PreVcfDropAuditCapped.name(),
            "pre_vcf_drop_audit_capped"
        );
        assert_eq!(
            SvCapCategory::PreVcfDropAuditCapped.cap_limit_label(),
            "MAX_AUDIT_RECORDS_TOTAL=200000"
        );
        assert_eq!(SvCapCategory::SvBlacklistFiltered.index(), 22);
        assert_eq!(
            SvCapCategory::SvBlacklistFiltered.name(),
            "sv_blacklist_filtered"
        );
        for (idx, cat) in SvCapCategory::ALL.iter().copied().enumerate() {
            assert_eq!(cat.index(), idx);
            assert!(!cat.name().is_empty());
            assert_eq!(cat.to_string(), cat.name());
            assert!(cat.cap_limit_label().contains('='));
        }

        let tel = std::sync::Arc::new(SvCapTelemetry::new());
        assert!(!tel.any_triggered());
        assert_eq!(tel.format_stderr_warning(), None);

        // Informational counters MUST NOT trigger `any_triggered` or stderr warning.
        tel.record_local_wt_reads_downsampled(120);
        tel.record_poa_clusters_subsampled(3);
        tel.record_sink_untripped_bins_evicted(7);
        tel.record_asm_snp_bubble_dedup_capped_windows(2);
        assert!(!tel.any_triggered());
        assert_eq!(tel.format_stderr_warning(), None);
        let clean_json = tel.to_json_indented("  ");
        assert!(clean_json.contains("\"any_triggered\": false"));
        assert!(clean_json.contains("\"local_wt_reads_downsampled\": 120"));
        assert!(clean_json.contains("\"poa_clusters_subsampled\": 3"));
        assert!(clean_json.contains("\"sink_untripped_bins_evicted\": 7"));
        assert!(clean_json.contains("\"asm_snp_bubble_dedup_capped_windows\": 2"));
        assert!(clean_json.contains("\"example_loci\": {}"));

        // Out-of-order multi-threaded locus recording retains the exact 3 lexicographically-smallest loci.
        let candidates = [
            "chr9:900-1900",
            "chr2:2000-3000",
            "chr10:1000-2000",
            "chr1:5000-6000",
            "chr1:1000-2000",
            "chr2:2000-3000", // duplicate locus still increments count
            "chr1:3000-4000",
        ];
        std::thread::scope(|s| {
            for loc in candidates {
                let t = std::sync::Arc::clone(&tel);
                s.spawn(move || {
                    t.record(SvCapCategory::LocalSvReadsEvicted, 2, Some(loc));
                });
            }
        });

        assert!(tel.any_triggered());
        assert_eq!(
            tel.count(SvCapCategory::LocalSvReadsEvicted),
            (candidates.len() as u64) * 2
        );
        assert_eq!(
            tel.example_loci_for(SvCapCategory::LocalSvReadsEvicted),
            vec![
                "chr10:1000-2000".to_string(),
                "chr1:1000-2000".to_string(),
                "chr1:3000-4000".to_string(),
            ]
        );

        let warn = tel.format_stderr_warning().expect("warning present");
        assert!(warn.starts_with(
            "vardictrust: warning: --sv resource cap(s) reached; SV sensitivity may be reduced in affected loci (use --stats-json <path> for full machine-readable counts):\n"
        ));
        assert!(
            warn.contains(
                "  - local_sv_reads_evicted: 14 (MAX_WINDOW_BYTES=2MiB/MAX_TILE_BYTES=16MiB; e.g. chr10:1000-2000, chr1:1000-2000, chr1:3000-4000)\n"
            ),
            "unexpected warning format:\n{warn}"
        );

        // Terminal control characters in contig names are escaped safely on stderr and in JSON.
        tel.record(
            SvCapCategory::SinkGuardLocalWindows,
            1,
            Some("chr\x1b[31m1:1-1024"),
        );
        let warn_esc = tel.format_stderr_warning().expect("escaped warning");
        assert!(!warn_esc.contains('\x1b'));
        assert!(warn_esc.contains("chr\\u{1b}[31m1:1-1024"));
        let json_esc = tel.to_json_indented("  ");
        assert!(json_esc.contains("\"any_triggered\": true"));
        assert!(json_esc.contains("\"chr\\u001b[31m1:1-1024\""));

        // Off-FASTA partner skips retain the 3 lexicographically-smallest missing contig names.
        for ctg in [
            "chrUn_KI270442v1",
            "chr6_KI270800v1_alt",
            "HLA-A*01:01:01:01",
            "chr14_GL000009v2_random",
        ] {
            tel.record(SvCapCategory::Pass2OffFastaPartnersSkipped, 3, Some(ctg));
        }
        assert_eq!(tel.count(SvCapCategory::Pass2OffFastaPartnersSkipped), 12);
        assert_eq!(
            tel.example_loci_for(SvCapCategory::Pass2OffFastaPartnersSkipped),
            vec![
                "HLA-A*01:01:01:01".to_string(),
                "chr14_GL000009v2_random".to_string(),
                "chr6_KI270800v1_alt".to_string(),
            ]
        );
        let warn_off = tel.format_stderr_warning().expect("off-fasta warning");
        assert!(warn_off.contains(
            "  - pass2_off_fasta_partners_skipped: 12 (fasta_fai_missing_contig=skip; e.g. HLA-A*01:01:01:01, chr14_GL000009v2_random, chr6_KI270800v1_alt)\n"
        ));
    }
}
