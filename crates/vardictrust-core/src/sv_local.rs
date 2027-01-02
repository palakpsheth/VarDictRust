//! Opt-in local structural variant orchestration (`--sv=local|graph|full`).
//!
//! Coordinates [`crate::sv_sink::BinDensityTracker`], [`crate::sv_collect::LocalSvCollector`],
//! [`crate::sv_poa::LongReadSvCollector`], [`crate::sv_asm::assemble_local_contigs`],
//! [`crate::sv_align::align_contig_to_ref`], and [`crate::sv_score::score_event_reads`] behind
//! the opt-in `--sv=local` pipeline hook without perturbing default `--compat=vardictjava`
//! calling behavior.

use std::borrow::Cow;
use std::cmp::Reverse;
use std::collections::{BTreeMap, BTreeSet, HashMap, VecDeque};

use noodles::sam::alignment::record::cigar::op::Kind as CigarKind;

use crate::bam::{is_placed_oea_flags_with_dup, mate_reference_is_equal, SamRecord};
use crate::config::Config;
use crate::counters::{SvCapCategory, SvCapTelemetry};
use crate::javamap::JavaHashMap;
use crate::reference::{ensure_overhang_reference_loaded, Reference};
use crate::regions::Region;
use crate::sv::MAX_EXPLICIT_SV_SEQ_BP;
#[cfg(test)]
use crate::sv_align::align_contig_to_ref;
use crate::sv_align::{
    align_anchored_contig_to_ref_with_caps, AlignedSvEvent, SvAlignConfig, SvEventKind,
    DEFAULT_SV_ALIGN_CONFIG, MIN_BAND_WIDTH,
};
use crate::sv_asm::{
    assemble_local_contigs_at_k_with_caps, assemble_local_contigs_with_caps, median_read_length,
    AsmRead, AsmWindowCaps, AssembledContig, SvAssemblerConfig, DEFAULT_MIN_EDGE_SUPPORT,
    DEFAULT_SV_ASSEMBLER_CONFIG,
};
use crate::sv_collect::{
    CollectedSvRead, CollectorConfig, LocalSvCollector, ReadStratum, SampleColor, SvWindow,
    DEFAULT_MIN_CLIP_BP, DEFAULT_RECOUNT_MIN_CLIP_BP, MAX_READ_LEN_BP,
};
#[cfg(test)]
use crate::sv_kmer::QualSlice;
use crate::sv_poa::{
    ClusterConsensus, ClusterSampleStats, LongReadCluster, LongReadCollectorConfig,
    LongReadObserveOutcome, LongReadSvCollector, LongReadSvKind, PoaDpScratch, SampleSpanCounts,
    DEFAULT_CLUSTER_MIN_LEN_RATIO, DEFAULT_CLUSTER_POS_TOL_BP, DEFAULT_LONG_READ_COLLECTOR_CONFIG,
    DEFAULT_POA_CONFIG, DEFAULT_POA_FLANK_BP,
};
use crate::sv_score::{
    aggregate_haplotype_support, HaplotypeSupport, ReadHaplotypeScore, ReadSupportClass, ScoreRead,
    SvScoreConfig, WindowHapScoreCache, DEFAULT_HAPLOTYPE_FLANK_BP, DEFAULT_SV_SCORE_CONFIG,
};
use crate::sv_sink::{BinDensityTracker, DEFAULT_SINK_GUARD_CONFIG};
use crate::tovars::{CompactRefSite, RefSiteMode, ToVarsBuilder};
use crate::types::{Pos1, VardictError};
use crate::variations::{
    canonical_left_align_enabled, get_variation, normalize_fasta_anchor_byte, PhaseSetCounts,
    Variant, Variation, VariationData, VariationMap, Vars,
};

/// Flanking reference margin (`384 bp`) loaded around each active window's capture span for
/// local De Bruijn graph spine seeding (keeping `1,280 + 2 * 384 = 2,048 bp` well below
/// [`crate::sv_asm::MAX_CONTIG_LEN`] = `4,096 bp` so `+1,500 bp` insertions/ITDs fit cleanly).
const ASM_WINDOW_REF_FLANK_BP: u32 = 384;

/// Maximum reference slice length (`3,072 bp < MAX_CONTIG_LEN = 4,096 bp`) passed into
/// [`assemble_local_contigs`] so assembled contigs have `>= 1,024 bp` of insertion headroom.
const MAX_ASM_WINDOW_REF_SPAN_BP: u32 = 3_072;

/// Upstream FASTA fetch step (`4,096 bp`) used when `Switch 35` 5' parsimonious left-alignment
/// rolls an indel across a tandem repeat extending past the currently loaded reference window.
const LEFT_ALIGN_FETCH_CHUNK_BP: u32 = 4_096;

/// Flanking reference padding (`32 bp`) loaded around planted SV breakpoints for `LSEQ`/`RSEQ`.
const PLANT_ANCHOR_FLANK_BP: i32 = 32;

/// Maximum coordinate neighborhood (`256 bp`) scanned around a candidate breakpoint when
/// deduplicating against pre-existing un-left-aligned inline CIGAR / realigned variants.
const MAX_INLINE_DEDUP_SCAN_BP: i32 = 256;

/// Extra repeat-anchor margin (`32 bp`) added onto [`MAX_INLINE_DEDUP_SCAN_BP`].
const INLINE_DEDUP_SCAN_PAD_BP: i32 = 32;

/// Fallback Phred base quality (`30.0`, shared [`crate::sv::SAM_MISSING_QUAL_FALLBACK_PHRED_F64`]) when `QUAL = *`.
const MISSING_QUAL_DEFAULT_PHRED: f64 = crate::sv::SAM_MISSING_QUAL_FALLBACK_PHRED_F64;

/// Extra Phred quality cushion (`+5.0`) above `config.base_qual` for fallback synthetic reference counts.
const DEFAULT_SYNTHETIC_REF_QUAL_PAD: f64 = 5.0;

/// Fallback mean read position (`25.0 bp`) for synthetic reference counts when no `Ref` reads exist.
const DEFAULT_SYNTHETIC_REF_POS: f64 = 25.0;

/// Fallback mapping quality (`60.0`) for synthetic reference counts when no `Ref` reads exist.
const DEFAULT_SYNTHETIC_REF_MAPQ: f64 = 60.0;

/// Integer fallback mapping quality (`60`) for placed-OEA reads lacking an `MQ` tag.
const DEFAULT_FALLBACK_MAPQ_I32: i32 = 60;

/// Minimum indel / duplication / complex net-length threshold (`30 bp`) eligible for `--sv=local`
/// assembly planting (leaving `< 30 bp` indels to inline CIGAR / Smith-Waterman realignment).
pub(crate) const MIN_LOCAL_SV_INDEL_BP: u32 = 30;

/// Minimum CIGAR `I`/`D` length (`15 bp`) promoting a read to [`ReadStratum::SvCandidate`] in
/// [`new_local_sv_context`] while keeping [`crate::sv_collect::DEFAULT_MIN_INDEL_BP`] (`3 bp`) intact.
const LOCAL_SV_COLLECT_MIN_INDEL_BP: u32 = 15;

/// Minimum strict `Alt - Ref` haplotype score margin (`12`, equivalent to two high-Q substitutions
/// or a `>= 6 bp` exact junction overhang) required in `--sv=local` discovery and normal gating.
const LOCAL_SV_MIN_SCORE_MARGIN: i32 = 12;

/// Minimum `Alt - Ref` haplotype score margin (`6`, equivalent to a `>= 3 bp` exact junction
/// overhang) required during post-confirmation short-overhang recounting (`C08-A2`).
const LOCAL_SV_SHORT_RECOUNT_MIN_MARGIN: i32 = 6;

/// Minimum confirmed high-margin (`>= 12`) supporting reads (`2`) required in the same sample
/// before admitting `>= 3 bp` exact-junction short-overhang recounts (`C08-A2`).
const LOCAL_SV_RECOUNT_MIN_HIGH_MARGIN_READS: u32 = 2;

/// Minimum aligned body bases (`12 bp`) adjacent to the soft-clip breakpoint required on a
/// short-overhang exact-junction recount read (`C08-A2`).
const MIN_RECOUNT_BODY_ANCHOR_BP: usize = 12;

/// Strict zero-mismatch aligned body prefix (`6 bp`) immediately abutting the soft-clip
/// breakpoint required on a short-overhang exact-junction recount read (`C08-A2`).
const STRICT_RECOUNT_JUNCTION_BODY_BP: usize = 6;

/// Maximum `diff35 / max_read_length` ratio (`0.75`, matching `realign.rs:3261` /
/// `VariationRealigner.java:921`) for local tandem-duplication partial-span observability
/// adjustment (`C08-A1`).
const TANDEM_DUP_OBS_MAX_RL_RATIO: f64 = 0.75;

/// Minimum local inversion length (`8 bp`, matching `sv_align::MIN_INVERSION_CORE_BP`).
const MIN_ELIGIBLE_INVERSION_LEN_BP: i32 = 8;

/// Read-length threshold (`125 bp`, matching `sv_kmer::adaptive_k_ladder`) separating short/long ladders.
const SHORT_READ_K_MAX_MEDIAN_RL: usize = 125;

/// Extra large-`k` orders (`75, 95`) probed when short-median windows also hold `> 125 bp` reads.
const MIXED_RL_EXTRA_K_ORDERS: [usize; 2] = [75, 95];

/// Fallback `k`-mer order (`21`) rescuing soft-clipped `30–49 bp` indels with `20..29 bp` clip overlap.
const FALLBACK_CLIP_K_ORDER: usize = 21;

/// Length-bucket divisor (`8 bp`) reserving distinct `|sv_len| / 8` slots before scoring truncation.
const SV_LEN_DIVERSITY_BIN_BP: u32 = 8;

/// Maximum scoring haplotype flank (`8,192 bp`) loaded around large insertions/duplications.
const MAX_SCORE_FLANK_BP: usize = 8_192;

/// Maximum `win_max_rl` clamp (`4,096 bp`, matching [`MAX_READ_LEN_BP`]) applied when sizing
/// per-window [`SvScoreConfig::flank_bp`] for short-tier window haplotype scoring so `50 kbp`
/// long-read `max_read_length` tiles never inflate short-read scoring flanks.
const MAX_SHORT_READ_SCORE_FLANK_BP: usize = 4_096;
const _: () = assert!(MAX_SHORT_READ_SCORE_FLANK_BP == MAX_READ_LEN_BP);

/// Per-window `Wildtype` retained byte cap (`48 KiB` single-sample with `sv_budget_percent = 65`
/// -> `~5.4 MiB` WT tile budget in `16 MiB` tiles, fitting `115` full windows > `106`-window
/// `100 kb` + halo WGS tiles so normal WGS tiles never trigger cross-window WT eviction,
/// `Tiled == Untiled`; `96 KiB` paired somatic with `sv_budget_percent = 50` -> `~82` full
/// windows at `50%` of `~15.5 MiB` tile budget so `100x|100x` Tumor+Normal windows retain WT).
const LOCAL_SV_MAX_WINDOW_WT_BYTES: usize = 48 * 1024;
const LOCAL_SV_BUDGET_PERCENT: u8 = 65;
const LOCAL_SV_MAX_WINDOW_WT_BYTES_SOMATIC: usize = 96 * 1024;
const LOCAL_SV_BUDGET_PERCENT_SOMATIC: u8 = 50;

/// Placed one-end-anchored (`0x4`, mate mapped) read capture halo (`512 bp`) capturing
/// `300..583 bp` anchor-offset insertion mates across canonical `1,024 bp` window seams without
/// widening mapped reference alignment bounds.
const LOCAL_SV_OEA_WINDOW_HALO_BP: u32 = 512;

/// Flanking reference window (`20 bp`, matching VCF `LSEQ`/`RSEQ`) inspected for unilateral
/// homopolymer-slippage artifacts on short-read local-SV calls.
/// Empirical provenance: `1,571:1` FP:TP on 22-autosome `HG002` WGS (`10,416` TP / `34,179` FP);
/// `0` `HG008` V0.6 TPs lost.
const UNILAT_HP_FLANK_BP: u32 = 20;
const UNILAT_HP_MIN_OPP_REF: i32 = 3;
const UNILAT_HP_HARD_RUN_BP: usize = 10;
const UNILAT_HP_SBF_RUN_BP: usize = 8;
const UNILAT_HP_SBF_MAX_P: f64 = 0.01;

/// Maximum long-read POA deletion length (`3,072 bp`) aligned directly against a single
/// contiguous reference span (`band_span * len < HARD_MAX_DP_CELLS = 16,777,216`); larger
/// deletions (`> 3,072 bp`) align `~500 bp` POA junction consensus halves across stitched
/// breakpoint reference blocks in `O(1)` memory.
const MAX_POA_DIRECT_DEL_BP: u32 = 3_072;

/// Flanking reference margin (`320 bp > DEFAULT_POA_FLANK_BP = 250 bp`) loaded around direct
/// POA consensus alignments (`INS <= 3,596 bp` and `DEL <= 3,072 bp`).
const POA_DIRECT_REF_PAD_BP: u32 = 320;

/// Outer reference margin (`512 bp`) loaded outside each breakpoint of a `> 3,072 bp` POA deletion.
const POA_SPLIT_DEL_OUTER_PAD_BP: u32 = 512;

/// Interior reference margin (`128 bp`) retained inside each breakpoint of a `> 3,072 bp` POA
/// deletion before excising the interior deleted span.
const POA_SPLIT_DEL_INNER_CUT_BP: u32 = 128;

/// Minimum `anchor_end_pos - anchor_pos` span (`640 bp > 2 * POA_SPLIT_DEL_INNER_CUT_BP`)
/// required before excising the interior of a `> 3,072 bp` POA deletion.
const POA_SPLIT_DEL_MIN_SPAN_BP: u32 = 640;

/// Flanking reference margin (`384 bp`) loaded around `INS > 3,596 bp` split-junction POA anchors.
const POA_SPLIT_INS_REF_PAD_BP: u32 = 384;

/// Outer ungapped probe coordinate search radius (`96 bp`) around expected POA consensus ends.
const POA_OUTER_PROBE_SEARCH_TOL_BP: u32 = 96;

/// Tight inner breakpoint flank (`48 bp`) used to isolate pure 1-bp-anchored indels when an
/// outer `250 bp` POA flank contains an unrelated `> 48 bp`-distant germline SNV/MNV/micro-indel.
const POA_INNER_REFINE_FLANK_BP: u32 = 48;

/// Probe length (`24 bp`) used for fixed-reference inner `48 bp` POA flank refinement.
const POA_INNER_PROBE_LEN: usize = 24;

/// Query-offset search tolerance (`12 bp`) accommodating outer-flank small indels without
/// jumping across `>= 50 bp` VNTR repeat periods during inner `48 bp` POA flank refinement.
const POA_INNER_PROBE_QUERY_TOL: usize = 12;

/// Maximum mismatches (`2`) tolerated on a `24 bp` inner refinement anchor probe.
const POA_INNER_PROBE_MAX_MM: usize = 2;

/// Minimum contiguous exact-match run (`15 bp`, matching `sv_align::CLUSTER_SEPARATOR_MATCH_BP`)
/// separating independent mismatch clusters on an equal-length contig.
const CLUSTER_SEPARATOR_MATCH_BP: usize = crate::sv::CLUSTER_SEPARATOR_MATCH_BP;

/// Minimum exact-match separation minus one (`14 bp = CLUSTER_SEPARATOR_MATCH_BP - 1`) below which events conflict.
const MIN_CIS_EVENT_GAP_BP: u32 = 14;

/// Legacy VarDict `2 * SV_FLANK_BP` (`100 bp`) symbolic `<dupN>` / `<invN>` length offset.
const SV_SYMBOLIC_FLANK_OFFSET_BP: i32 = 100;

/// Minimum estimated distance (`8 bp`) from nearest read end for mapped `PMEAN` estimation.
const MIN_EST_READ_VAR_OFFSET: usize = 8;

/// Minimum estimated distance (`12 bp`) from nearest read end for placed-OEA `PMEAN` estimation.
const MIN_OEA_READ_VAR_OFFSET: usize = 12;

/// Fallback `i32` read-end offset (`20 bp`) if `usize -> i32` conversion ever overflows.
const FALLBACK_READ_VAR_OFFSET: i32 = 20;

/// Maximum mismatches (`3`) on an equal-length ACGT contig guaranteed ineligible for indels/inversions.
const MAX_FEW_SNP_EQUAL_LEN_MISMATCHES: usize = 3;

/// Minimum retained `SV`-stratum reads (`64`) required before extrapolating `sv_seen / sv_retained` scaling.
const MIN_SV_RETAINED_FOR_EVICTION_SCALE: usize = 64;

/// Maximum deduplicated candidate SV events scored via Smith-Waterman per active window (`8`),
/// ranked deterministically with `|sv_len| / 8` length-bucket diversity before scoring.
const MAX_SCORED_EVENTS_PER_WINDOW: usize = 8;

/// Maximum conflicting `< 30 bp` indel/complex read-claiming competitors scored alongside
/// `ranked_events` per active window (`4`).
const MAX_SMALL_COMPETITORS_PER_WINDOW: usize = 4;

/// Maximum combined `ranked_events` + conflicting `small_competitors` scored per window (`12`).
const MAX_COMPETITIVE_EVENTS_PER_WINDOW: usize =
    MAX_SCORED_EVENTS_PER_WINDOW + MAX_SMALL_COMPETITORS_PER_WINDOW;

/// Banded contig-to-reference aligner configuration (`band_width = MIN_BAND_WIDTH = 256 bp`
/// opposite-direction slack on top of `|contig_len - ref_len|`).
const SV_LOCAL_ALIGN_CONFIG: SvAlignConfig = SvAlignConfig {
    band_width: MIN_BAND_WIDTH,
    ..DEFAULT_SV_ALIGN_CONFIG
};

/// Banded aligner configuration for POA consensus sequences up to `INS <= 3,596 bp` and
/// `DEL <= 3,072 bp` (`max_dp_cells = HARD_MAX_DP_CELLS = 16,777,216`).
const POA_SV_ALIGN_CONFIG: SvAlignConfig = SvAlignConfig {
    band_width: MIN_BAND_WIDTH,
    max_dp_cells: crate::sv_align::HARD_MAX_DP_CELLS,
    ..DEFAULT_SV_ALIGN_CONFIG
};

/// Per-tile state carried across record streaming for opt-in `--sv=local|graph|full`.
#[derive(Debug)]
pub(crate) struct LocalSvContext {
    pub(crate) collector: LocalSvCollector,
    pub(crate) sink_tracker: BinDensityTracker,
    pub(crate) long_read_collector: Option<LongReadSvCollector>,
    pub(crate) sv_caps: Option<std::sync::Arc<SvCapTelemetry>>,
}

impl LocalSvContext {
    #[inline]
    pub(crate) fn with_sv_caps(mut self, sv_caps: Option<std::sync::Arc<SvCapTelemetry>>) -> Self {
        self.sv_caps = sv_caps;
        self
    }
}

fn record_collector_caps_once(ctx: &LocalSvContext) {
    let Some(ref tel) = ctx.sv_caps else {
        return;
    };
    let col_stats = ctx.collector.stats();
    let sink_tripped_ev = ctx.sink_tracker.tripped_evicted_bins();
    let sink_untripped_ev = ctx.sink_tracker.untripped_evicted_bins();
    if sink_untripped_ev > 0 {
        tel.record_sink_untripped_bins_evicted(sink_untripped_ev);
    }
    let col_ev = sink_tripped_ev
        .saturating_add(col_stats.rejected_empty_or_oversized)
        .saturating_add(col_stats.span_windows_truncated);
    if col_ev > 0 {
        let loc = format!(
            "{}:{}-{}",
            ctx.collector.chr(),
            ctx.collector.tile_start().0,
            ctx.collector.tile_end().0
        );
        tel.record(SvCapCategory::SvCollectorOrSinkEvicted, col_ev, Some(&loc));
    }
    if col_stats.sv_evicted_or_skipped > 0 {
        let loci = ctx.collector.sv_evicted_example_loci();
        tel.record_loci(
            SvCapCategory::LocalSvReadsEvicted,
            col_stats.sv_evicted_or_skipped,
            loci.iter().map(String::as_str),
        );
    }
    if col_stats.wt_evicted_or_skipped > 0 {
        tel.record_local_wt_reads_downsampled(col_stats.wt_evicted_or_skipped);
    }
    if let Some(ref lr_col) = ctx.long_read_collector {
        let lr_evictions = lr_col.stats().total_tile_cap_evictions();
        if lr_evictions > 0 {
            let loc = format!(
                "{}:{}-{}",
                lr_col.chr(),
                lr_col.tile_start().0,
                lr_col.tile_end().0
            );
            tel.record(SvCapCategory::PoaTileCapEvictions, lr_evictions, Some(&loc));
        }
        let subsampled_clusters = lr_col.subsampled_cluster_count() as u64;
        if subsampled_clusters > 0 {
            tel.record_poa_clusters_subsampled(subsampled_clusters);
        }
    }
}

/// Window and candidate counters collected during a local SV calling pass.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct LocalSvSummary {
    /// Non-empty genomic windows inspected.
    pub windows_visited: usize,
    /// Active windows that passed the sink guard and invoked local assembly.
    pub windows_assembled: usize,
    /// Active windows skipped because the 3-tier sink guard tripped.
    pub windows_sunk: usize,
    /// Aligned candidate SV events scored against window reads.
    pub events_scored: usize,
    /// Passing tumor / single-sample SV events planted into output state.
    pub events_planted_tumor: usize,
    /// Passing matched-normal SV counts planted into `var_data2`.
    pub events_planted_normal: usize,
}

fn build_long_read_collector(
    chr: &str,
    tile_start: Pos1,
    tile_end: Pos1,
    config: &Config,
) -> Result<LongReadSvCollector, VardictError> {
    let min_mapq = config
        .map_qual
        .map_or(DEFAULT_LONG_READ_COLLECTOR_CONFIG.min_mapq, |mq| {
            u8::try_from(mq).unwrap_or(u8::MAX)
        });
    let high_qual_threshold = if config.base_qual.is_finite() {
        (config.base_qual.clamp(0.0, 93.0).round()) as u8
    } else {
        DEFAULT_LONG_READ_COLLECTOR_CONFIG.high_qual_threshold
    };
    let tile_span_bp = tile_end.0.saturating_sub(tile_start.0).saturating_add(1);
    let tile_scale = crate::sv_graph::tile_scale_for_span(tile_span_bp);
    let lr_cfg = LongReadCollectorConfig {
        min_mapq,
        high_qual_threshold,
        allow_supplementary_cigar: false,
        max_clusters: DEFAULT_LONG_READ_COLLECTOR_CONFIG
            .max_clusters
            .saturating_mul(tile_scale),
        reject_dup: (config.flag_filter & 0x0400) != 0,
        ..DEFAULT_LONG_READ_COLLECTOR_CONFIG
    };
    LongReadSvCollector::new(chr, tile_start, tile_end, lr_cfg)
        .map(|col| col.with_sv_tracks(config.sv_tracks.clone()))
}

/// Builds a bounded [`LocalSvContext`] for `[tile_start, tile_end]` with placed OEA enabled.
///
/// Initializes `long_read_collector` eagerly when [`Config::is_long_read_preset`] is active and
/// leaves it `None` (`0` short-read overhead) otherwise, activating lazily on the first primary
/// mapped alignment with `seq.len() > MAX_READ_LEN_BP` (`4,096 bp`).
///
/// # Errors
/// Returns [`VardictError::Parse`] if tile coordinates or collector bounds are invalid.
pub(crate) fn new_local_sv_context(
    chr: &str,
    tile_start: Pos1,
    tile_end: Pos1,
    config: &Config,
) -> Result<LocalSvContext, VardictError> {
    let min_mapq = config
        .map_qual
        .map_or(0, |mq| u8::try_from(mq).unwrap_or(u8::MAX));
    let is_somatic_cfg = config.bam.contains('|');
    let collector_cfg = CollectorConfig {
        sv_budget_percent: if is_somatic_cfg {
            LOCAL_SV_BUDGET_PERCENT_SOMATIC
        } else {
            LOCAL_SV_BUDGET_PERCENT
        },
        max_window_wt_bytes: Some(if is_somatic_cfg {
            LOCAL_SV_MAX_WINDOW_WT_BYTES_SOMATIC
        } else {
            LOCAL_SV_MAX_WINDOW_WT_BYTES
        }),
        oea_window_halo_bp: Some(LOCAL_SV_OEA_WINDOW_HALO_BP),
        recount_min_clip_bp: DEFAULT_RECOUNT_MIN_CLIP_BP,
        min_indel_bp: LOCAL_SV_COLLECT_MIN_INDEL_BP,
        allow_placed_oea: true,
        min_mapq,
        reject_dup: (config.flag_filter & 0x0400) != 0,
        ..CollectorConfig::default()
    };
    let collector = LocalSvCollector::new(chr, tile_start, tile_end, collector_cfg)?;
    let sink_tracker = BinDensityTracker::new(DEFAULT_SINK_GUARD_CONFIG);
    let long_read_collector = if config.effective_long_read_mode() {
        Some(build_long_read_collector(
            chr, tile_start, tile_end, config,
        )?)
    } else {
        None
    };
    Ok(LocalSvContext {
        collector,
        sink_tracker,
        long_read_collector,
        sv_caps: None,
    })
}

/// Identifies proper-pair short-insert adapter read-through alignments (`0 < |TLEN| < seq.len()`,
/// `|POS - PNEXT| <= 4`, `|r_aln - |TLEN|| <= 4`, 3'-only soft/hard clip `>= min_clip`, no `SA:Z`,
/// and no internal CIGAR `I`/`D` `>= 15 bp`) so universal sequencing adapter tails cannot bridge
/// unrelated short fragments in the local `k`-mer De Bruijn graph.
fn is_short_insert_adapter_readthrough(record: &SamRecord, min_clip: u32) -> bool {
    if record.sequence.is_empty()
        || record.sequence.len() > MAX_READ_LEN_BP
        || record.sequence.as_slice() == b"*"
    {
        return false;
    }
    if (record.flags & 0x0003) != 0x0003 || (record.flags & 0x080C) != 0 {
        return false;
    }
    let is_rev = (record.flags & 0x0010) != 0;
    let mate_is_rev = (record.flags & 0x0020) != 0;
    if is_rev == mate_is_rev {
        return false;
    }
    if !record
        .reference_name
        .as_deref()
        .is_some_and(|r| !r.is_empty() && r != "*")
        || !mate_reference_is_equal(record)
    {
        return false;
    }
    if record.sa.as_deref().is_some_and(|s| !s.is_empty()) {
        return false;
    }
    let Ok(seq_len_u32) = u32::try_from(record.sequence.len()) else {
        return false;
    };
    let tlen_abs = record.template_length.unsigned_abs();
    if tlen_abs == 0 || tlen_abs >= seq_len_u32 {
        return false;
    }
    let (Some(aln_start), Some(mate_start)) = (record.alignment_start, record.mate_alignment_start)
    else {
        return false;
    };
    if aln_start.0 == 0 || mate_start.0 == 0 || aln_start.0.abs_diff(mate_start.0) > 4 {
        return false;
    }

    let mut r_aln = 0u32;
    for &(op_len, kind) in &record.cigar {
        if matches!(kind, CigarKind::Insertion | CigarKind::Deletion)
            && op_len >= LOCAL_SV_COLLECT_MIN_INDEL_BP
        {
            return false;
        }
        if kind.consumes_reference() {
            r_aln = r_aln.saturating_add(op_len);
        }
    }
    if r_aln == 0 || r_aln.abs_diff(tlen_abs) > 4 {
        return false;
    }

    let mut lead = 0u32;
    for &(op_len, kind) in &record.cigar {
        if matches!(kind, CigarKind::SoftClip | CigarKind::HardClip) {
            lead = lead.saturating_add(op_len);
        } else {
            break;
        }
    }
    let mut trail = 0u32;
    for &(op_len, kind) in record.cigar.iter().rev() {
        if matches!(kind, CigarKind::SoftClip | CigarKind::HardClip) {
            trail = trail.saturating_add(op_len);
        } else {
            break;
        }
    }

    (!is_rev && trail >= min_clip && lead < min_clip)
        || (is_rev && lead >= min_clip && trail < min_clip)
}

/// Streams a single mapped or placed-OEA alignment record into `ctx`.
pub(crate) fn observe_record_for_local_sv(
    ctx: &mut LocalSvContext,
    record: &SamRecord,
    color: SampleColor,
    config: &Config,
) {
    if record.reference_name.as_deref() != Some(ctx.collector.chr()) {
        return;
    }
    let Some(pos) = record.alignment_start else {
        return;
    };
    if pos.0 == 0 || u64::from(pos.0) > i32::MAX as u64 {
        return;
    }
    if record.sequence.is_empty() || record.sequence.as_slice() == b"*" {
        return;
    }
    if config.hybrid_active() && record.platform == Some(crate::hybrid::PlatformTag::Rna) {
        return;
    }
    let reject_mask = if (config.flag_filter & 0x0400) != 0 {
        0x0100 | 0x0200 | 0x0400
    } else {
        0x0100 | 0x0200
    };
    if (record.flags & reject_mask) != 0 {
        return;
    }
    if config.skip_secondary_and_supplementary() && (record.flags & 0x0800) != 0 {
        return;
    }

    let is_lr_record = if config.hybrid_active() {
        record
            .platform
            .map_or_else(|| config.is_long_read_preset(), |p| p.is_long_read())
    } else {
        config.is_long_read_preset()
    };
    let is_unmapped = (record.flags & 0x0004) != 0;
    if is_unmapped {
        if is_lr_record {
            return;
        }
        if !is_placed_oea_flags_with_dup(record.flags, (config.flag_filter & 0x0400) != 0) {
            return;
        }
        let oea_flag_mask = config.flag_filter & !0x0004;
        if oea_flag_mask != 0 && (u32::from(record.flags) & oea_flag_mask) != 0 {
            return;
        }
    } else {
        let raw_mapq = record.mapping_quality.unwrap_or(255);
        // Record raw streaming bin density BEFORE any user `-Q` (`config.map_qual`) filter so
        // `MAPQ <= 5` collapsed-repeat pileups (`Issue #229`) always trip the sink guard.
        let _ = ctx.sink_tracker.observe_read(pos, raw_mapq);
        if config.flag_filter != 0 && (u32::from(record.flags) & config.flag_filter) != 0 {
            return;
        }
        if let Some(min_mq) = config.map_qual {
            if u32::from(raw_mapq) < min_mq {
                return;
            }
        }
        if (record.flags & 0x0800) == 0 {
            if record.sequence.len() <= MAX_READ_LEN_BP
                && is_short_insert_adapter_readthrough(record, DEFAULT_MIN_CLIP_BP)
            {
                // Short `< 21 bp` (`< FALLBACK_CLIP_K_ORDER`) clips on overlapping junction-clipped
                // amplicon pairs (e.g. `SRR15006401` `6S114M` with `25S95M` mate at the identical
                // breakpoint) cannot bridge De Bruijn `k`-mers, so retain them strictly in the
                // recount-only tier (`is_short_clip_recount_only = true`) while dropping `>= 21 bp`
                // adapter read-throughs completely.
                let mut lead_sc = 0u32;
                let mut has_hc = false;
                for &(op_len, kind) in &record.cigar {
                    match kind {
                        CigarKind::SoftClip => lead_sc = lead_sc.saturating_add(op_len),
                        CigarKind::HardClip => {
                            has_hc = true;
                        }
                        CigarKind::Pad => {}
                        _ => break,
                    }
                }
                let mut trail_sc = 0u32;
                for &(op_len, kind) in record.cigar.iter().rev() {
                    match kind {
                        CigarKind::SoftClip => trail_sc = trail_sc.saturating_add(op_len),
                        CigarKind::HardClip => {
                            has_hc = true;
                        }
                        CigarKind::Pad => {}
                        _ => break,
                    }
                }
                let max_sc = lead_sc.max(trail_sc);
                let k21_u32 = u32::try_from(FALLBACK_CLIP_K_ORDER).unwrap_or(21);
                if !has_hc && max_sc >= DEFAULT_RECOUNT_MIN_CLIP_BP && max_sc < k21_u32 {
                    let _ = ctx.collector.observe_sam_record_recount_only(record, color);
                }
                return;
            }
            if config.hybrid_active() {
                if is_lr_record {
                    if let Some(ref mut lr_collector) = ctx.long_read_collector {
                        let _ = lr_collector.observe_sam_record(record, color);
                    }
                    return;
                }
            } else {
                if ctx.long_read_collector.is_none() && record.sequence.len() > MAX_READ_LEN_BP {
                    ctx.long_read_collector = build_long_read_collector(
                        ctx.collector.chr(),
                        ctx.collector.tile_start(),
                        ctx.collector.tile_end(),
                        config,
                    )
                    .ok();
                }
                if let Some(ref mut lr_collector) = ctx.long_read_collector {
                    if let LongReadObserveOutcome::Accepted { sv_events_recorded } =
                        lr_collector.observe_sam_record(record, color)
                    {
                        let has_soft_clip = record.cigar.iter().any(|&(len, kind)| {
                            kind == CigarKind::SoftClip && len >= DEFAULT_MIN_CLIP_BP
                        });
                        if sv_events_recorded > 0 && !has_soft_clip {
                            return;
                        }
                    }
                }
            }
        }
        if config.is_long_read_preset() && !config.hybrid_active() {
            // Long-read presets (`--preset ont` / `--preset hifi`) eagerly ingest every primary
            // mapped read of any length via `LongReadSvCollector` (POA) alongside `sink_tracker`
            // and `GlobalSvGraph` (`SA:Z:` Pass-2); never feed noisy `<= 4,096 bp` tail fragments
            // into the short-read DBG collector (which also rejected `> MAX_READ_LEN_BP`).
            return;
        }
        if config.hybrid_active() && is_lr_record {
            if (record.flags & 0x0800) == 0 || record.sequence.len() > MAX_READ_LEN_BP {
                if let Some(ref mut lr_collector) = ctx.long_read_collector {
                    let _ = lr_collector.observe_sam_record(record, color);
                }
            }
            return;
        }
        if config.hybrid_active() && record.sequence.len() > MAX_READ_LEN_BP {
            if let Some(ref mut lr_collector) = ctx.long_read_collector {
                let _ = lr_collector.observe_sam_record(record, color);
            }
            return;
        }
    }

    let _ = ctx
        .collector
        .observe_sam_record_with_index(record, color, None);
}

/// Default minimum supporting read count (`3`) required for low-VAF (`AF < 0.20`) `--sv=local`
/// assembly calls when `-r` / `config.min_reads` is left at its default `2`.
pub(crate) const LOCAL_SV_DEFAULT_MIN_VD: i32 = 3;

/// Minimum allele frequency (`0.20`) required to emit a `2`-read (`cnt < 3 || hicnt < 3`)
/// `--sv=local` call when `-r` / `config.min_reads == 2`.
pub(crate) const LOCAL_SV_TWO_READ_MIN_AF: f64 = 0.20;

#[inline]
fn max_acgt_homopolymer_run(seq: &[u8]) -> usize {
    let mut best = 0usize;
    let mut cur = 0usize;
    let mut prev = 0u8;
    for &b in seq {
        let u = b.to_ascii_uppercase();
        if matches!(u, b'A' | b'C' | b'G' | b'T') {
            if u == prev {
                cur = cur.saturating_add(1);
            } else {
                prev = u;
                cur = 1;
            }
            best = best.max(cur);
        } else {
            prev = 0;
            cur = 0;
        }
    }
    best
}

#[inline]
fn lookup_pileup_ref_fwd_rev(
    var_data: &VariationData,
    plant_pos: i32,
    reference: &Reference,
    chr: &str,
) -> Option<(i32, i32)> {
    let rb = u32::try_from(plant_pos)
        .ok()
        .and_then(|pu| reference.get_base(chr, pu))?;
    let buf = [rb.to_ascii_uppercase()];
    let key = std::str::from_utf8(&buf).ok()?;
    let rv = var_data
        .non_insertion_variants
        .get(&plant_pos)
        .and_then(|vm| vm.map.get(key))?;
    if rv.cnt <= 0 {
        return None;
    }
    let mut fwd = rv.fwd.max(0);
    let mut rev = rv.rev.max(0);
    if !var_data.overlap_strand_rebalanced && rv.overlap_agreed_pairs >= 2 && rev > 0 {
        let shift = (rv.overlap_agreed_pairs.min(rev as u32) / 2) as i32;
        rev = rev.saturating_sub(shift);
        fwd = fwd.saturating_add(shift);
    }
    Some((fwd, rev))
}

#[inline]
fn lookup_somatic_tumor_ref_fwd_rev(
    pos: i32,
    ref_sites1: &rustc_hash::FxHashMap<i32, CompactRefSite>,
    aligned1: &JavaHashMap<i32, Vars>,
) -> Option<(i32, i32)> {
    if let Some(site) = ref_sites1.get(&pos) {
        return (site.cnt.cnt > 0).then_some((site.cnt.fwd.max(0), site.cnt.rev.max(0)));
    }
    let vs = aligned1.get(&pos)?;
    let rv = vs.ref_variant.as_ref()?;
    let fwd = rv.ref_fwd_cov.max(0);
    let rev = rv.ref_rev_cov.max(0);
    (fwd.saturating_add(rev) > 0).then_some((fwd, rev))
}

/// Suppresses short-read local-SV calls driven by strictly unilateral homopolymer slippage:
/// `(alt_fwd == 0) ^ (alt_rev == 0)`, `>= 3` reference reads on the missing alt strand using
/// raw BAM pileup `RD` (with `scored_ref_var` fallback when no pileup ref exists), and either a
/// `>= 10 bp` flanking homopolymer run or a `>= 8 bp` run with Fisher strand bias `p < 0.01`.
/// Never applied to long-read POA candidates or legacy pileup calls.
fn is_unilateral_homopolymer_slippage_fp(
    cand: &DiscoveredCandidate,
    alt_accum: &SampleAltAccum,
    scored_ref_var: &Variation,
    pileup_ref_fwd_rev: Option<(i32, i32)>,
    reference: &mut Reference,
    chr: &str,
    chr_len: u32,
    config: &Config,
) -> Result<bool, VardictError> {
    if cand.from_long_read_poa {
        return Ok(false);
    }
    let alt_fwd = alt_accum.variation.fwd;
    let alt_rev = alt_accum.variation.rev;
    if alt_fwd < 0 || alt_rev < 0 || (alt_fwd == 0) == (alt_rev == 0) {
        return Ok(false);
    }
    // Use raw pileup ref counts directly without subtracting `mapped_alt_cnt` (conservative:
    // avoids distorting Fisher strand bias when alt reads were assembled/soft-clipped).
    let (ref_fwd, ref_rev) = match pileup_ref_fwd_rev {
        Some((pf, pr)) if config.unique_mode_alignment_enabled => {
            let (pf, pr) = (pf.max(0), pr.max(0));
            let (sf, sr) = (scored_ref_var.fwd.max(0), scored_ref_var.rev.max(0));
            let pileup_opp = if alt_rev == 0 { pr } else { pf };
            let scored_opp = if alt_rev == 0 { sr } else { sf };
            // Keep one coherent `(fwd, rev)` source tuple rather than elementwise `max`
            // so Fisher's exact test total is never artificially inflated under `-u`.
            if scored_opp > pileup_opp {
                (sf, sr)
            } else {
                (pf, pr)
            }
        }
        Some((pf, pr)) => (pf.max(0), pr.max(0)),
        None => (scored_ref_var.fwd.max(0), scored_ref_var.rev.max(0)),
    };
    let opp_ref = if alt_rev == 0 { ref_rev } else { ref_fwd };
    if opp_ref < UNILAT_HP_MIN_OPP_REF {
        return Ok(false);
    }
    let ev_start = cand.event.pos.0.max(1);
    let ev_end = if cand.event.alt_allele.as_slice() == b"<DEL>" && cand.event.sv_len < 0 {
        ev_start.saturating_add(cand.event.sv_len.unsigned_abs())
    } else {
        ev_start.saturating_add(
            u32::try_from(cand.event.ref_allele.len().saturating_sub(1)).unwrap_or(0),
        )
    };
    // Load the left and right `<= 20 bp` flanks independently so large `<DEL>` calls never
    // materialize the interior span while keeping `ev_end` aligned with VCF `LSEQ`/`RSEQ`.
    let mut loaded_any = false;
    let left_hp = if ev_start > 1 {
        let l_lo = ev_start.saturating_sub(UNILAT_HP_FLANK_BP).max(1);
        let l_hi = ev_start.saturating_sub(1);
        match load_contiguous_reference_span(
            reference, chr, chr_len, l_lo, l_hi, l_lo, l_hi, config,
        )? {
            Some((l_seq, _)) => {
                loaded_any = true;
                max_acgt_homopolymer_run(&l_seq)
            }
            None => 0,
        }
    } else {
        0
    };
    let r_lo = ev_end.saturating_add(1);
    let right_hp = if chr_len == 0 || r_lo <= chr_len {
        let r_hi_raw = ev_end.saturating_add(UNILAT_HP_FLANK_BP);
        let r_hi = if chr_len > 0 {
            r_hi_raw.min(chr_len)
        } else {
            r_hi_raw
        };
        match load_contiguous_reference_span(
            reference, chr, chr_len, r_lo, r_hi, r_lo, r_hi, config,
        )? {
            Some((r_seq, _)) => {
                loaded_any = true;
                max_acgt_homopolymer_run(&r_seq)
            }
            None => 0,
        }
    } else {
        0
    };
    if !loaded_any {
        return Ok(false);
    }
    let max_hp = left_hp.max(right_hp);
    if max_hp >= UNILAT_HP_HARD_RUN_BP {
        return Ok(true);
    }
    if max_hp >= UNILAT_HP_SBF_RUN_BP {
        let p = crate::stats::fisher::FisherExact::new(ref_fwd, ref_rev, alt_fwd, alt_rev)
            .get_p_value();
        return Ok(p < UNILAT_HP_SBF_MAX_P);
    }
    Ok(false)
}

#[inline]
fn passes_local_sv_vd_af_gate(
    cnt: i32,
    hicnt: i32,
    af: f64,
    min_reads_i32: i32,
    eff_min_af: f64,
) -> bool {
    if cnt < min_reads_i32 || hicnt < min_reads_i32 || af < eff_min_af {
        return false;
    }
    if min_reads_i32 == 2
        && (cnt < LOCAL_SV_DEFAULT_MIN_VD || hicnt < LOCAL_SV_DEFAULT_MIN_VD)
        && af < LOCAL_SV_TWO_READ_MIN_AF
    {
        return false;
    }
    true
}

/// Default minimum mean mapping quality (`20.0`) enforced on short-read `--sv=local` / `--sv=full`
/// calls when `config.map_qual` is unset (`None`), keeping HiFi/ONT presets (`Some(10)`) at `10.0`.
pub(crate) const SHORT_READ_DEFAULT_MIN_MEAN_MAPQ: f64 = 20.0;

#[inline]
fn is_non_dom_acgt(b: u8, dom_upper: u8) -> bool {
    let u = b.to_ascii_uppercase();
    matches!(u, b'A' | b'C' | b'G' | b'T') && u != dom_upper
}

const HP_MIN_FLANK: usize = 6;

fn has_bilateral_hp_span(seq: &[u8], dom_upper: u8, is_ins: bool, target_run: usize) -> bool {
    const MIN_NON_DOM_IN_FLANK: usize = 4;
    let n = seq.len();
    if n < HP_MIN_FLANK.saturating_mul(2) {
        return false;
    }
    let mut i = 0usize;
    while i < n {
        let Some(&b) = seq.get(i) else {
            break;
        };
        if !b.eq_ignore_ascii_case(&dom_upper) {
            i = i.saturating_add(1);
            continue;
        }
        let run_start = i;
        while let Some(&rb) = seq.get(i) {
            if !rb.eq_ignore_ascii_case(&dom_upper) {
                break;
            }
            i = i.saturating_add(1);
        }
        let run_len = i.saturating_sub(run_start);
        let len_ok = if is_ins {
            run_len >= target_run.saturating_sub(2)
        } else {
            run_len >= target_run.saturating_sub(2) && run_len <= target_run.saturating_add(2)
        };
        if !len_ok || run_start < HP_MIN_FLANK || n.saturating_sub(i) < HP_MIN_FLANK {
            continue;
        }
        let Some(left_win) = seq.get(run_start - HP_MIN_FLANK..run_start) else {
            continue;
        };
        let Some(right_win) = seq.get(i..i + HP_MIN_FLANK) else {
            continue;
        };
        let left_ok = left_win
            .iter()
            .filter(|&&lb| is_non_dom_acgt(lb, dom_upper))
            .count();
        let right_ok = right_win
            .iter()
            .filter(|&&rb| is_non_dom_acgt(rb, dom_upper))
            .count();
        if left_ok >= MIN_NON_DOM_IN_FLANK && right_ok >= MIN_NON_DOM_IN_FLANK {
            return true;
        }
    }
    false
}

fn has_complete_hp_del_junction_span(seq: &[u8], junc: &[u8]) -> bool {
    seq.windows(junc.len()).any(|w| {
        w.iter()
            .zip(junc.iter())
            .filter(|(&a, &b)| !a.eq_ignore_ascii_case(&b))
            .count()
            <= 1
    })
}

/// Returns `true` when `event` is a `>= 30 bp` net-indel non-symbolic pure homopolymer
/// (`>= 80%` single base `B`) expanding/contracting a pre-existing reference homopolymer
/// (`ref_hp_run >= 12` of base `B`) without `>= 2` mapped `Alt` reads spanning both non-`B`
/// flanks across the full allele run.
pub(crate) fn is_unspanned_ref_homopolymer_expansion<'a>(
    event: &AlignedSvEvent,
    ref_seq: &[u8],
    ref_start: Pos1,
    mapped_alt_seqs: impl IntoIterator<Item = &'a [u8]>,
) -> bool {
    if event.alt_allele.contains(&b'<') || event.ref_allele.len() == event.alt_allele.len() {
        return false;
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
    let ref_end = event.ref_allele.len().saturating_sub(cs);
    let alt_end = event.alt_allele.len().saturating_sub(cs);
    let (Some(net_ref), Some(net_alt)) = (
        event.ref_allele.get(cp..ref_end),
        event.alt_allele.get(cp..alt_end),
    ) else {
        return false;
    };
    let net_delta = net_alt.len().abs_diff(net_ref.len());
    if net_delta < (MIN_LOCAL_SV_INDEL_BP as usize) {
        return false;
    }
    let is_ins = net_alt.len() > net_ref.len();
    let payload = if is_ins { net_alt } else { net_ref };
    let mut counts = [0usize; 4];
    for &b in payload {
        match b.to_ascii_uppercase() {
            b'A' => counts[0] = counts[0].saturating_add(1),
            b'C' => counts[1] = counts[1].saturating_add(1),
            b'G' => counts[2] = counts[2].saturating_add(1),
            b'T' => counts[3] = counts[3].saturating_add(1),
            _ => {}
        }
    }
    let (dom_idx, dom_cnt) = counts
        .iter()
        .copied()
        .enumerate()
        .max_by_key(|&(_, c)| c)
        .unwrap_or((0, 0));
    if dom_cnt.saturating_mul(100) < payload.len().saturating_mul(80) {
        return false;
    }
    let dom_upper = [b'A', b'C', b'G', b'T']
        .get(dom_idx)
        .copied()
        .unwrap_or(b'A');
    let Ok(off_raw) = event
        .pos
        .0
        .saturating_add(u32::try_from(cp).unwrap_or(0))
        .checked_sub(ref_start.0)
        .ok_or(())
        .and_then(|d| usize::try_from(d).map_err(|_| ()))
    else {
        return false;
    };
    let anchor_off = if ref_seq
        .get(off_raw)
        .is_some_and(|&b| b.eq_ignore_ascii_case(&dom_upper))
    {
        off_raw
    } else if ref_seq
        .get(off_raw.saturating_add(1))
        .is_some_and(|&b| b.eq_ignore_ascii_case(&dom_upper))
    {
        off_raw.saturating_add(1)
    } else if off_raw > 0
        && ref_seq
            .get(off_raw - 1)
            .is_some_and(|&b| b.eq_ignore_ascii_case(&dom_upper))
    {
        off_raw - 1
    } else {
        return false;
    };
    let mut l = anchor_off;
    while l > 0
        && ref_seq
            .get(l - 1)
            .is_some_and(|&b| b.eq_ignore_ascii_case(&dom_upper))
    {
        l -= 1;
    }
    let mut r = anchor_off;
    while ref_seq
        .get(r)
        .is_some_and(|&b| b.eq_ignore_ascii_case(&dom_upper))
    {
        r = r.saturating_add(1);
    }
    let ref_hp_run = r.saturating_sub(l);
    if ref_hp_run < 12 {
        return false;
    }
    let target_run = if is_ins {
        ref_hp_run.saturating_add(net_delta)
    } else {
        ref_hp_run.saturating_sub(net_delta)
    };
    if !is_ins && target_run == 0 {
        let (Some(left_flank), Some(right_flank)) = (
            l.checked_sub(HP_MIN_FLANK).and_then(|s| ref_seq.get(s..l)),
            ref_seq.get(r..r.saturating_add(HP_MIN_FLANK)),
        ) else {
            return false;
        };
        let mut junc = [0u8; HP_MIN_FLANK * 2];
        let (jl, jr) = junc.split_at_mut(HP_MIN_FLANK);
        jl.copy_from_slice(left_flank);
        jr.copy_from_slice(right_flank);
        let mut spanning = 0usize;
        for seq in mapped_alt_seqs {
            if has_complete_hp_del_junction_span(seq, &junc) {
                spanning += 1;
                if spanning >= 2 {
                    return false;
                }
            }
        }
        return true;
    }
    let mut spanning = 0usize;
    for seq in mapped_alt_seqs {
        if has_bilateral_hp_span(seq, dom_upper, is_ins, target_run) {
            spanning += 1;
            if spanning >= 2 {
                return false;
            }
        }
    }
    true
}

fn encode_sorted_11mers(seq: &[u8]) -> Option<Vec<u32>> {
    const K: usize = 11;
    if seq.len() < K {
        return None;
    }
    let mask = (1u32 << (2 * K)) - 1;
    let mut out = Vec::with_capacity(seq.len().saturating_sub(K - 1));
    let mut cur = 0u32;
    let mut valid_run = 0usize;
    for &b in seq {
        let code = match b.to_ascii_uppercase() {
            b'A' => 0u32,
            b'C' => 1u32,
            b'G' => 2u32,
            b'T' => 3u32,
            _ => {
                valid_run = 0;
                cur = 0;
                continue;
            }
        };
        cur = ((cur << 2) | code) & mask;
        valid_run = valid_run.saturating_add(1);
        if valid_run >= K {
            out.push(cur);
        }
    }
    if out.is_empty() {
        return None;
    }
    out.sort_unstable();
    out.dedup();
    Some(out)
}

fn payload_kmer_jaccard_ge_half(a: &[u8], b: &[u8]) -> bool {
    let (Some(ka), Some(kb)) = (encode_sorted_11mers(a), encode_sorted_11mers(b)) else {
        return false;
    };
    let (mut i, mut j, mut inter) = (0usize, 0usize, 0usize);
    while let (Some(&va), Some(&vb)) = (ka.get(i), kb.get(j)) {
        match va.cmp(&vb) {
            std::cmp::Ordering::Less => i += 1,
            std::cmp::Ordering::Greater => j += 1,
            std::cmp::Ordering::Equal => {
                inter += 1;
                i += 1;
                j += 1;
            }
        }
    }
    let union = ka.len().saturating_add(kb.len()).saturating_sub(inter);
    union > 0 && inter.saturating_mul(2) >= union
}

fn dedup_symbolic_same_pos_candidates(
    items: Vec<(DiscoveredCandidate, PlantSpec)>,
    trf_intervals: Option<&[(u32, u32)]>,
) -> Vec<(DiscoveredCandidate, PlantSpec)> {
    const MAX_SYM_LEN_DIFF_BP: u32 = 16;
    let mut kept: Vec<(DiscoveredCandidate, PlantSpec)> = Vec::with_capacity(items.len());
    for (cand, spec) in items {
        if spec.desc_key.contains('<') {
            let cand_len = cand.event.sv_len.unsigned_abs();
            if let Some(pos_idx) = kept.iter().position(|(k_cand, k_spec)| {
                k_spec.desc_key.contains('<')
                    && (k_spec.target_pos == spec.target_pos
                        || trf_intervals.is_some_and(|trf| {
                            crate::sv_tracks::same_trf_cluster_interval(
                                trf,
                                u32::try_from(k_spec.target_pos.max(0)).unwrap_or(0),
                                u32::try_from(spec.target_pos.max(0)).unwrap_or(0),
                            )
                        }))
                    && k_spec.sv_tag == spec.sv_tag
                    && k_cand.event.sv_len.unsigned_abs().abs_diff(cand_len) <= MAX_SYM_LEN_DIFF_BP
            }) {
                let replace = kept
                    .get(pos_idx)
                    .is_some_and(|(k_cand, _)| cand.strength_key() > k_cand.strength_key());
                if replace {
                    if let Some(slot) = kept.get_mut(pos_idx) {
                        *slot = (cand, spec);
                    }
                }
                continue;
            }
        }
        kept.push((cand, spec));
    }
    kept
}

/// Runs single-sample local assembly, alignment, scoring, and planting into `var_data`.
///
/// # Errors
/// Propagates reference-loading, assembly, alignment, or scoring errors.
pub(crate) fn run_local_sv_single(
    ctx: &LocalSvContext,
    var_data: &mut VariationData,
    reference: &mut Reference,
    chr: &str,
    chr_len: u32,
    config: &Config,
) -> Result<LocalSvSummary, VardictError> {
    if config.no_sv {
        return Ok(LocalSvSummary::default());
    }
    record_collector_caps_once(ctx);
    let has_lr_clusters = ctx
        .long_read_collector
        .as_ref()
        .is_some_and(|lr| lr.cluster_count() > 0);
    if ctx.collector.windows().is_empty() && !has_lr_clusters {
        return Ok(LocalSvSummary::default());
    }

    let tile_bounds = TileDiscoveryBounds {
        tile_max_rl: usize::try_from(var_data.max_read_length.max(0)).unwrap_or(0),
        min_owned_pos: min_owned_target_pos(
            var_data.owning_range,
            var_data.split_parent_start,
            ctx.collector.tile_start(),
        ),
    };
    let (poa_summary, poa_deduped) = if has_lr_clusters {
        discover_long_read_poa_candidates(ctx, reference, chr, chr_len, false, config)?
    } else {
        (LocalSvSummary::default(), BTreeMap::new())
    };
    let (mut summary, mut deduped) = if ctx.collector.windows().is_empty() {
        (LocalSvSummary::default(), BTreeMap::new())
    } else {
        discover_candidates_with_poa(
            ctx,
            reference,
            chr,
            chr_len,
            tile_bounds,
            false,
            &poa_deduped,
            config,
        )?
    };
    let trf_intervals = config
        .sv_tracks
        .as_deref()
        .and_then(|t| t.trf_intervals_for_chr(chr));
    if has_lr_clusters {
        merge_local_sv_summaries(&mut summary, &poa_summary);
        merge_poa_into_deduped(
            &mut deduped,
            poa_deduped,
            config.has_hybrid_long_read(),
            trf_intervals,
        );
    }

    let eff_min_af = config.freq.max(0.0);
    let min_reads_i32 = i32::try_from(config.min_reads.max(1)).unwrap_or(i32::MAX);
    let sv_min_cap = i32::try_from(config.sv_min_len)
        .unwrap_or(i32::MAX)
        .min(MAX_EXPLICIT_SV_SEQ_BP);
    let mut pos_tracker = PlantPosTracker::default();

    let mut resolved_cands: Vec<(DiscoveredCandidate, PlantSpec)> =
        Vec::with_capacity(deduped.len());
    for cand in deduped.into_values() {
        if !cand.tumor_passes_intrinsic(min_reads_i32, config) {
            continue;
        }
        let Some(spec) = resolve_plant_spec(&cand.event, reference, chr, chr_len, config)? else {
            continue;
        };
        resolved_cands.push((cand, spec));
    }
    for (cand, spec) in dedup_symbolic_same_pos_candidates(resolved_cands, trf_intervals) {
        let owning_range = var_data.owning_range;
        let split_parent_start = var_data.split_parent_start;
        let col_start = ctx.collector.tile_start();
        let col_end = ctx.collector.tile_end();
        let owns_pos = move |pos: i32, pre_anchored_dup: bool| {
            tile_owns_local_sv_pos(
                owning_range,
                split_parent_start,
                col_start,
                col_end,
                pos,
                pre_anchored_dup,
            )
        };

        if cand.from_long_read_poa {
            let poa_matches = find_poa_locus_matches_in_var_data(
                var_data,
                &cand.event,
                &spec,
                cand.poa_cluster_anchor_pos,
                sv_min_cap,
            );
            let poa_cnt = cand.tumor_accum.variation.cnt;
            let best_covering = poa_matches
                .iter()
                .filter(|m| {
                    !m.is_misclassified_dup
                        && (m.cnt > poa_cnt || (m.has_splitread && m.cnt == poa_cnt))
                })
                .max_by_key(|m| (m.cnt, m.pos == spec.target_pos));
            if let Some(cov_m) = best_covering {
                for m in &poa_matches {
                    if (m.pos != cov_m.pos || m.desc != cov_m.desc) && owns_pos(m.pos, false) {
                        remove_variant_from_variation_data(
                            var_data,
                            m.pos,
                            m.is_insertion,
                            &m.desc,
                            false,
                        );
                    }
                }
                continue;
            }
            let raw_cov_opt = var_data.ref_coverage.get(&spec.target_pos).copied();
            let est_dp = estimate_poa_locus_dp(raw_cov_opt, &cand.tumor_accum, cand.support.ref_rd);
            let af = f64::from(cand.tumor_accum.variation.cnt) / f64::from(est_dp.max(1));
            if !passes_local_sv_vd_af_gate(
                cand.tumor_accum.variation.cnt,
                cand.tumor_accum.variation.hicnt,
                af,
                min_reads_i32,
                eff_min_af,
            ) {
                continue;
            }
            if !owns_pos(spec.target_pos, spec.pre_anchored_dup) {
                for m in &poa_matches {
                    if (m.pos != spec.target_pos || m.desc != spec.desc_key)
                        && owns_pos(m.pos, false)
                    {
                        remove_variant_from_variation_data(
                            var_data,
                            m.pos,
                            m.is_insertion,
                            &m.desc,
                            false,
                        );
                    }
                }
                continue;
            }
            let mut poa_tumor_accum = cand.tumor_accum.clone();
            inherit_poa_phasing_from_var_data_matches(
                &mut poa_tumor_accum.variation,
                var_data,
                &poa_matches,
                spec.target_pos,
            );
            for m in &poa_matches {
                remove_variant_from_variation_data(var_data, m.pos, m.is_insertion, &m.desc, false);
            }
            if plant_into_variation_data_ext(
                var_data,
                &cand.event,
                &spec,
                &poa_tumor_accum,
                cand.support.ref_rd,
                Some(&cand.tumor_ref_var),
                PlantOptions::from_mode(PlantMode::LongReadPoaPinned),
                Some(&mut pos_tracker),
                reference,
                chr,
                chr_len,
                config,
            ) {
                summary.events_planted_tumor = summary.events_planted_tumor.saturating_add(1);
            }
            continue;
        }

        let existing_match = find_existing_inline_match(
            var_data,
            &cand.event,
            &spec,
            reference,
            chr,
            chr_len,
            config,
            true,
        );
        let resolved_plant_pos = existing_match
            .as_ref()
            .map_or(spec.target_pos, |(ep, _, _, _)| *ep);
        if !owns_pos(resolved_plant_pos, spec.pre_anchored_dup) {
            continue;
        }

        let raw_cov_opt = var_data.ref_coverage.get(&resolved_plant_pos).copied();
        let (scaled_tumor_accum, win_downsampled) = scale_accum_for_window_eviction(
            &cand.tumor_accum,
            raw_cov_opt,
            cand.tumor_sv_seen,
            cand.tumor_sv_retained,
        );
        let est_dp = estimate_locus_dp(
            raw_cov_opt,
            &scaled_tumor_accum,
            cand.support.ref_rd,
            resolved_plant_pos,
            win_downsampled,
        );
        let tandem_dup_factor = compute_tandem_dup_observability_factor(
            &cand.event,
            &scaled_tumor_accum,
            cand.from_long_read_poa,
            tile_bounds.tile_max_rl,
            reference,
            chr,
            chr_len,
            config,
        )?;
        let eff_cnt_for_af = match tandem_dup_factor {
            Some(fac) => preview_adj_ref_factor_cnt(&scaled_tumor_accum.variation, fac, est_dp),
            None => scaled_tumor_accum.variation.cnt,
        };
        let af = f64::from(eff_cnt_for_af) / f64::from(est_dp.max(1));
        if !passes_local_sv_vd_af_gate(
            scaled_tumor_accum.variation.cnt,
            scaled_tumor_accum.variation.hicnt,
            af,
            min_reads_i32,
            eff_min_af,
        ) {
            continue;
        }
        let hp_pileup_ref = i32::try_from(cand.event.pos.0)
            .ok()
            .and_then(|p| lookup_pileup_ref_fwd_rev(var_data, p, reference, chr))
            .or_else(|| lookup_pileup_ref_fwd_rev(var_data, resolved_plant_pos, reference, chr));
        if is_unilateral_homopolymer_slippage_fp(
            &cand,
            &cand.tumor_accum,
            &cand.tumor_ref_var,
            hp_pileup_ref,
            reference,
            chr,
            chr_len,
            config,
        )? {
            continue;
        }

        if plant_into_variation_data_ext(
            var_data,
            &cand.event,
            &spec,
            &scaled_tumor_accum,
            cand.support.ref_rd,
            Some(&cand.tumor_ref_var),
            PlantOptions {
                mode: PlantMode::AutoInlineScan,
                is_somatic: false,
                wt_downsampled: cand.wt_downsampled,
                tandem_dup_obs_factor: tandem_dup_factor,
            },
            Some(&mut pos_tracker),
            reference,
            chr,
            chr_len,
            config,
        ) {
            summary.events_planted_tumor = summary.events_planted_tumor.saturating_add(1);
        }
    }

    Ok(summary)
}

/// Runs joint Tumor+Normal colored local assembly, scoring, and somatic planting.
///
/// # Errors
/// Propagates reference-loading, assembly, alignment, or scoring errors.
#[cfg(test)]
pub(crate) fn run_local_sv_somatic(
    ctx: &LocalSvContext,
    ref_sites1: &rustc_hash::FxHashMap<i32, CompactRefSite>,
    aligned1: &mut JavaHashMap<i32, Vars>,
    var_data2: &mut VariationData,
    reference: &mut Reference,
    builder_region: &Region,
    chromosomes_lengths: &HashMap<String, usize>,
    config: &Config,
) -> Result<LocalSvSummary, VardictError> {
    run_local_sv_somatic_with_hybrid_ref_cov(
        ctx,
        ref_sites1,
        aligned1,
        var_data2,
        reference,
        builder_region,
        chromosomes_lengths,
        config,
        None,
    )
}

#[expect(
    clippy::too_many_arguments,
    reason = "somatic local SV integration preserves tumor hybrid ref_cov across drop(var_data1)"
)]
pub(crate) fn run_local_sv_somatic_with_hybrid_ref_cov(
    ctx: &LocalSvContext,
    ref_sites1: &rustc_hash::FxHashMap<i32, CompactRefSite>,
    aligned1: &mut JavaHashMap<i32, Vars>,
    var_data2: &mut VariationData,
    reference: &mut Reference,
    builder_region: &Region,
    chromosomes_lengths: &HashMap<String, usize>,
    config: &Config,
    tumor_hybrid_ref_cov: Option<rustc_hash::FxHashMap<i32, crate::hybrid::PlatformBucket>>,
) -> Result<LocalSvSummary, VardictError> {
    if config.no_sv {
        return Ok(LocalSvSummary::default());
    }
    record_collector_caps_once(ctx);
    let has_lr_clusters = ctx
        .long_read_collector
        .as_ref()
        .is_some_and(|lr| lr.cluster_count() > 0);
    if ctx.collector.windows().is_empty() && !has_lr_clusters {
        return Ok(LocalSvSummary::default());
    }

    let chr = builder_region.chr.as_str();
    let chr_len =
        u32::try_from(chromosomes_lengths.get(chr).copied().unwrap_or(0)).unwrap_or(u32::MAX);
    let tile_bounds = TileDiscoveryBounds {
        tile_max_rl: usize::try_from(var_data2.max_read_length.max(0)).unwrap_or(0),
        min_owned_pos: min_owned_target_pos(
            var_data2.owning_range,
            var_data2.split_parent_start,
            ctx.collector.tile_start(),
        ),
    };

    let (poa_summary, poa_deduped) = if has_lr_clusters {
        discover_long_read_poa_candidates(ctx, reference, chr, chr_len, true, config)?
    } else {
        (LocalSvSummary::default(), BTreeMap::new())
    };
    let (mut summary, mut deduped) = if ctx.collector.windows().is_empty() {
        (LocalSvSummary::default(), BTreeMap::new())
    } else {
        discover_candidates_with_poa(
            ctx,
            reference,
            chr,
            chr_len,
            tile_bounds,
            true,
            &poa_deduped,
            config,
        )?
    };
    let trf_intervals = config
        .sv_tracks
        .as_deref()
        .and_then(|t| t.trf_intervals_for_chr(chr));
    if has_lr_clusters {
        merge_local_sv_summaries(&mut summary, &poa_summary);
        merge_poa_into_deduped(
            &mut deduped,
            poa_deduped,
            config.has_hybrid_long_read(),
            trf_intervals,
        );
    }
    if deduped.is_empty() {
        return Ok(summary);
    }

    let eff_min_af = config.freq.max(0.0);
    let eff_min_mapq = effective_min_mapq(config);
    let min_reads_i32 = i32::try_from(config.min_reads.max(1)).unwrap_or(i32::MAX);
    let sv_min_cap = i32::try_from(config.sv_min_len)
        .unwrap_or(i32::MAX)
        .min(MAX_EXPLICIT_SV_SEQ_BP);

    let mut sv_var_data1 = VariationData::new();
    sv_var_data1.owning_range = var_data2.owning_range;
    sv_var_data1.split_parent_start = var_data2.split_parent_start;
    sv_var_data1.split_parent_end = var_data2.split_parent_end;
    sv_var_data1.duprate = infer_tumor_duprate(ref_sites1, aligned1);
    if config.hybrid_active() {
        if let Some(ref_cov) = tumor_hybrid_ref_cov {
            sv_var_data1
                .hybrid_pileup
                .get_or_insert_with(Box::default)
                .ref_cov = ref_cov;
        }
    }

    let mut hydrated_tumor_positions: BTreeSet<i32> = BTreeSet::new();
    let mut hydrated_tumor_var_positions: BTreeSet<i32> = BTreeSet::new();
    let mut planted_tumor_positions: BTreeSet<i32> = BTreeSet::new();
    let mut loh_ref_only_positions: BTreeMap<i32, (u32, Variation)> = BTreeMap::new();
    let mut tumor_pos_tracker = PlantPosTracker::default();
    let mut normal_pos_tracker = PlantPosTracker::default();
    let mut any_tumor_sv_planted = false;

    let mut resolved_cands: Vec<(DiscoveredCandidate, PlantSpec)> =
        Vec::with_capacity(deduped.len());
    for cand in deduped.into_values() {
        let Some(spec) = resolve_plant_spec(&cand.event, reference, chr, chr_len, config)? else {
            continue;
        };
        resolved_cands.push((cand, spec));
    }
    for (cand, spec) in dedup_symbolic_same_pos_candidates(resolved_cands, trf_intervals) {
        let owning_range = var_data2.owning_range;
        let split_parent_start = var_data2.split_parent_start;
        let reg_start = builder_region.start;
        let reg_end = builder_region.end;
        let owns_pos = move |pos: i32, pre_anchored_dup: bool| {
            tile_owns_local_sv_pos(
                owning_range,
                split_parent_start,
                reg_start,
                reg_end,
                pos,
                pre_anchored_dup,
            )
        };

        if cand.from_long_read_poa {
            let aln1_poa_matches = find_poa_locus_matches_in_aligned1(
                aligned1,
                &cand.event,
                spec.target_pos,
                cand.poa_cluster_anchor_pos,
            );
            let poa_cnt = cand.tumor_accum.variation.cnt;
            let best_inline1 = aln1_poa_matches
                .iter()
                .filter(|m| !m.is_misclassified_dup && m.cnt > 0)
                .max_by_key(|m| (m.cnt, m.pos == spec.target_pos));
            let has_inline_tumor = best_inline1.is_some();
            let best_cov1 = aln1_poa_matches
                .iter()
                .filter(|m| {
                    !m.is_misclassified_dup
                        && m.cnt > 0
                        && (m.cnt > poa_cnt || (m.has_splitread && m.cnt == poa_cnt))
                })
                .max_by_key(|m| (m.cnt, m.pos == spec.target_pos));
            let tumor_already_covered = best_cov1.is_some();
            let mut somatic_spec = match best_cov1 {
                Some(cov1) => PlantSpec {
                    target_pos: cov1.pos,
                    is_insertion: cov1.desc.starts_with('+'),
                    desc_key: cov1.desc.clone(),
                    sv_tag: spec.sv_tag,
                    pre_anchored_dup: spec.pre_anchored_dup,
                },
                None => spec,
            };

            let tumor_cov_at_target =
                lookup_tumor_raw_cov(somatic_spec.target_pos, ref_sites1, aligned1);
            let tumor_est_dp =
                estimate_poa_locus_dp(tumor_cov_at_target, &cand.tumor_accum, cand.support.ref_rd);
            let tumor_af =
                f64::from(cand.tumor_accum.variation.cnt) / f64::from(tumor_est_dp.max(1));
            let tumor_passes = cand.tumor_passes_intrinsic(min_reads_i32, config)
                && passes_local_sv_vd_af_gate(
                    cand.tumor_accum.variation.cnt,
                    cand.tumor_accum.variation.hicnt,
                    tumor_af,
                    min_reads_i32,
                    eff_min_af,
                );

            let normal_raw_cov = var_data2
                .ref_coverage
                .get(&somatic_spec.target_pos)
                .copied();
            let normal_est_dp = estimate_poa_locus_dp(
                normal_raw_cov,
                &cand.normal_accum,
                cand.support.normal_ref_rd,
            );
            let normal_af =
                f64::from(cand.normal_accum.variation.cnt) / f64::from(normal_est_dp.max(1));
            let normal_passes_veto =
                cand.normal_passes_intrinsic(min_reads_i32, eff_min_mapq, config);
            let normal_passes_primary = normal_passes_veto
                && passes_local_sv_vd_af_gate(
                    cand.normal_accum.variation.cnt,
                    cand.normal_accum.variation.hicnt,
                    normal_af,
                    min_reads_i32,
                    eff_min_af,
                );
            let normal_veto_for_tumor =
                (tumor_passes || tumor_already_covered || has_inline_tumor) && normal_passes_veto;

            if !tumor_passes && !normal_passes_primary && !normal_veto_for_tumor {
                continue;
            }
            if !tumor_already_covered
                && !has_inline_tumor
                && normal_passes_veto
                && normal_af >= tumor_af
                && normal_af < config.lofreq
            {
                continue;
            }
            if !tumor_already_covered && !tumor_passes && !normal_passes_primary {
                if let Some(inl1) = best_inline1 {
                    somatic_spec = PlantSpec {
                        target_pos: inl1.pos,
                        is_insertion: inl1.desc.starts_with('+'),
                        desc_key: inl1.desc.clone(),
                        sv_tag: somatic_spec.sv_tag,
                        pre_anchored_dup: somatic_spec.pre_anchored_dup,
                    };
                }
            }

            if !owns_pos(somatic_spec.target_pos, somatic_spec.pre_anchored_dup) {
                if !tumor_already_covered && cand.tumor_accum.variation.cnt > 0 {
                    for m in &aln1_poa_matches {
                        if (m.pos != somatic_spec.target_pos || m.desc != somatic_spec.desc_key)
                            && owns_pos(m.pos, false)
                        {
                            remove_variant_from_aligned1(aligned1, m.pos, &m.desc);
                        }
                    }
                }
                if cand.normal_accum.variation.cnt > 0
                    && (normal_passes_primary || normal_veto_for_tumor)
                {
                    for m2 in find_poa_locus_matches_in_var_data(
                        var_data2,
                        &cand.event,
                        &somatic_spec,
                        cand.poa_cluster_anchor_pos,
                        sv_min_cap,
                    ) {
                        if (m2.pos != somatic_spec.target_pos || m2.desc != somatic_spec.desc_key)
                            && owns_pos(m2.pos, false)
                        {
                            remove_variant_from_variation_data(
                                var_data2,
                                m2.pos,
                                m2.is_insertion,
                                &m2.desc,
                                false,
                            );
                        }
                    }
                }
                continue;
            }

            if tumor_already_covered {
                if let Some(cov1) = best_cov1 {
                    for m in &aln1_poa_matches {
                        if (m.pos != cov1.pos || m.desc != cov1.desc) && owns_pos(m.pos, false) {
                            remove_variant_from_aligned1(aligned1, m.pos, &m.desc);
                        }
                    }
                }
            } else if cand.tumor_accum.variation.cnt > 0 && (tumor_passes || normal_passes_primary)
            {
                for neighbor_pos in [
                    somatic_spec.target_pos.saturating_sub(1),
                    somatic_spec.target_pos,
                    somatic_spec.target_pos.saturating_add(1),
                ] {
                    if neighbor_pos >= 1 && hydrated_tumor_positions.insert(neighbor_pos) {
                        hydrate_tumor_ref_into_sv_var_data(
                            &mut sv_var_data1,
                            neighbor_pos,
                            ref_sites1,
                            aligned1,
                            reference,
                            chr,
                        );
                    }
                }
                let mut poa_tumor_accum = cand.tumor_accum.clone();
                inherit_poa_phasing_from_aligned1_matches(
                    &mut poa_tumor_accum.variation,
                    aligned1,
                    &aln1_poa_matches,
                    somatic_spec.target_pos,
                );
                for m in &aln1_poa_matches {
                    remove_variant_from_aligned1(aligned1, m.pos, &m.desc);
                }
                if hydrated_tumor_var_positions.insert(somatic_spec.target_pos) {
                    hydrate_tumor_variants_into_sv_var_data(
                        &mut sv_var_data1,
                        somatic_spec.target_pos,
                        aligned1,
                    );
                }
                if plant_into_variation_data_ext(
                    &mut sv_var_data1,
                    &cand.event,
                    &somatic_spec,
                    &poa_tumor_accum,
                    cand.support.ref_rd,
                    Some(&cand.tumor_ref_var),
                    PlantOptions::from_mode(PlantMode::LongReadPoaPinned).with_somatic(true),
                    Some(&mut tumor_pos_tracker),
                    reference,
                    chr,
                    chr_len,
                    config,
                ) {
                    any_tumor_sv_planted = true;
                    planted_tumor_positions.insert(somatic_spec.target_pos);
                    summary.events_planted_tumor = summary.events_planted_tumor.saturating_add(1);
                }
            }

            if cand.normal_accum.variation.cnt > 0
                && (normal_passes_primary || normal_veto_for_tumor)
            {
                let norm_poa_matches = find_poa_locus_matches_in_var_data(
                    var_data2,
                    &cand.event,
                    &somatic_spec,
                    cand.poa_cluster_anchor_pos,
                    sv_min_cap,
                );
                let mut poa_normal_accum = cand.normal_accum.clone();
                inherit_poa_phasing_from_var_data_matches(
                    &mut poa_normal_accum.variation,
                    var_data2,
                    &norm_poa_matches,
                    somatic_spec.target_pos,
                );
                for m2 in norm_poa_matches {
                    remove_variant_from_variation_data(
                        var_data2,
                        m2.pos,
                        m2.is_insertion,
                        &m2.desc,
                        false,
                    );
                }
                if plant_into_variation_data_ext(
                    var_data2,
                    &cand.event,
                    &somatic_spec,
                    &poa_normal_accum,
                    cand.support.normal_ref_rd,
                    Some(&cand.normal_ref_var),
                    PlantOptions::from_mode(PlantMode::LongReadPoaPinned).with_somatic(true),
                    Some(&mut normal_pos_tracker),
                    reference,
                    chr,
                    chr_len,
                    config,
                ) {
                    summary.events_planted_normal = summary.events_planted_normal.saturating_add(1);
                }
                if cand.tumor_accum.variation.cnt == 0
                    && !tumor_already_covered
                    && normal_passes_primary
                    && !aligned1.contains_key(&somatic_spec.target_pos)
                    && !ref_sites1.contains_key(&somatic_spec.target_pos)
                    && cand.support.ref_rd > 0
                {
                    loh_ref_only_positions
                        .entry(somatic_spec.target_pos)
                        .and_modify(|(best_rd, best_var)| {
                            if cand.support.ref_rd > *best_rd {
                                *best_rd = cand.support.ref_rd;
                                *best_var = cand.tumor_ref_var.clone();
                            }
                        })
                        .or_insert_with(|| (cand.support.ref_rd, cand.tumor_ref_var.clone()));
                }
            } else if (tumor_passes || tumor_already_covered)
                && !var_data2
                    .ref_coverage
                    .contains_key(&somatic_spec.target_pos)
                && cand.support.normal_ref_rd > 0
            {
                seed_fallback_wildtype_ref_with_accum(
                    var_data2,
                    somatic_spec.target_pos,
                    cand.support.normal_ref_rd,
                    Some(&cand.normal_ref_var),
                    reference,
                    chr,
                    config,
                );
            }
            continue;
        }

        let aligned1_match = aligned1_already_covers_event(
            aligned1,
            &cand.event,
            spec.target_pos,
            reference,
            chr,
            chr_len,
            config,
        );
        let tumor_probe_pos = aligned1_match
            .as_ref()
            .map_or(spec.target_pos, |(p, _, _)| *p);
        let tumor_raw_cov = lookup_tumor_raw_cov(tumor_probe_pos, ref_sites1, aligned1);
        let (scaled_tumor_accum, tumor_win_downsampled) = scale_accum_for_window_eviction(
            &cand.tumor_accum,
            tumor_raw_cov,
            cand.tumor_sv_seen,
            cand.tumor_sv_retained,
        );
        let has_inline_tumor = aligned1_match.as_ref().is_some_and(|(_, _, cnt)| *cnt > 0);
        let tumor_already_covered = aligned1_match
            .as_ref()
            .is_some_and(|(_, _, cnt)| *cnt >= scaled_tumor_accum.variation.cnt && *cnt > 0);

        let mut somatic_spec = match aligned1_match.as_ref() {
            Some((aln1_pos, aln1_desc, _)) if tumor_already_covered => PlantSpec {
                target_pos: *aln1_pos,
                is_insertion: aln1_desc.starts_with('+'),
                desc_key: aln1_desc.clone(),
                sv_tag: spec.sv_tag,
                pre_anchored_dup: spec.pre_anchored_dup,
            },
            _ => spec,
        };

        let tumor_cov_at_target =
            lookup_tumor_raw_cov(somatic_spec.target_pos, ref_sites1, aligned1);
        let (scaled_tumor_at_target, tumor_ds_at_target) = scale_accum_for_window_eviction(
            &cand.tumor_accum,
            tumor_cov_at_target,
            cand.tumor_sv_seen,
            cand.tumor_sv_retained,
        );
        let tumor_est_dp = estimate_locus_dp(
            tumor_cov_at_target,
            &scaled_tumor_at_target,
            cand.support.ref_rd,
            somatic_spec.target_pos,
            tumor_ds_at_target || tumor_win_downsampled,
        );
        let tumor_tandem_dup_factor = compute_tandem_dup_observability_factor(
            &cand.event,
            &scaled_tumor_at_target,
            cand.from_long_read_poa,
            tile_bounds.tile_max_rl,
            reference,
            chr,
            chr_len,
            config,
        )?;
        let tumor_eff_cnt = match tumor_tandem_dup_factor {
            Some(fac) => {
                preview_adj_ref_factor_cnt(&scaled_tumor_at_target.variation, fac, tumor_est_dp)
            }
            None => scaled_tumor_at_target.variation.cnt,
        };
        let tumor_raw_af =
            f64::from(scaled_tumor_at_target.variation.cnt) / f64::from(tumor_est_dp.max(1));
        let tumor_af = f64::from(tumor_eff_cnt) / f64::from(tumor_est_dp.max(1));
        let tumor_hp_fp = !cand.from_long_read_poa
            && is_unilateral_homopolymer_slippage_fp(
                &cand,
                &cand.tumor_accum,
                &cand.tumor_ref_var,
                lookup_somatic_tumor_ref_fwd_rev(somatic_spec.target_pos, ref_sites1, aligned1),
                reference,
                chr,
                chr_len,
                config,
            )?;
        let tumor_passes = !tumor_hp_fp
            && cand.tumor_passes_intrinsic(min_reads_i32, config)
            && passes_local_sv_vd_af_gate(
                scaled_tumor_at_target.variation.cnt,
                scaled_tumor_at_target.variation.hicnt,
                tumor_af,
                min_reads_i32,
                eff_min_af,
            );

        let normal_raw_cov = var_data2
            .ref_coverage
            .get(&somatic_spec.target_pos)
            .copied();
        let (scaled_normal_accum, normal_win_downsampled) = scale_accum_for_window_eviction(
            &cand.normal_accum,
            normal_raw_cov,
            cand.normal_sv_seen,
            cand.normal_sv_retained,
        );
        let normal_est_dp = estimate_locus_dp(
            normal_raw_cov,
            &scaled_normal_accum,
            cand.support.normal_ref_rd,
            somatic_spec.target_pos,
            normal_win_downsampled,
        );
        let normal_tandem_dup_factor = compute_tandem_dup_observability_factor(
            &cand.event,
            &scaled_normal_accum,
            cand.from_long_read_poa,
            tile_bounds.tile_max_rl,
            reference,
            chr,
            chr_len,
            config,
        )?;
        let normal_eff_cnt = match normal_tandem_dup_factor {
            Some(fac) => {
                preview_adj_ref_factor_cnt(&scaled_normal_accum.variation, fac, normal_est_dp)
            }
            None => scaled_normal_accum.variation.cnt,
        };
        let normal_raw_af =
            f64::from(scaled_normal_accum.variation.cnt) / f64::from(normal_est_dp.max(1));
        let normal_af = f64::from(normal_eff_cnt) / f64::from(normal_est_dp.max(1));
        let normal_passes_veto = cand.normal_passes_intrinsic(min_reads_i32, eff_min_mapq, config);
        let normal_passes_primary = normal_passes_veto
            && passes_local_sv_vd_af_gate(
                scaled_normal_accum.variation.cnt,
                scaled_normal_accum.variation.hicnt,
                normal_af,
                min_reads_i32,
                eff_min_af,
            );
        let normal_veto_for_tumor =
            (tumor_passes || tumor_already_covered || has_inline_tumor) && normal_passes_veto;

        if !tumor_passes && !normal_passes_primary && !normal_veto_for_tumor {
            continue;
        }
        if !tumor_already_covered
            && !has_inline_tumor
            && normal_passes_veto
            && normal_raw_af >= tumor_raw_af
            && normal_raw_af < config.lofreq
        {
            continue;
        }
        if !tumor_already_covered && !tumor_passes && !normal_passes_primary {
            if let Some((aln1_pos, aln1_desc, cnt)) = aligned1_match.as_ref() {
                if *cnt > 0 {
                    somatic_spec = PlantSpec {
                        target_pos: *aln1_pos,
                        is_insertion: aln1_desc.starts_with('+'),
                        desc_key: aln1_desc.clone(),
                        sv_tag: somatic_spec.sv_tag,
                        pre_anchored_dup: somatic_spec.pre_anchored_dup,
                    };
                }
            }
        }

        if !owns_pos(somatic_spec.target_pos, somatic_spec.pre_anchored_dup) {
            // Canonical `somatic_spec.target_pos` belongs to a neighboring split sub-tile, which
            // will plant the upgraded call there. Clean up any stale shifted partial inline copy
            // owned by this sub-tile so `-p` pileup or symbolic-vs-explicit upgrades never emit a
            // duplicate call across the seam.
            if !tumor_already_covered && scaled_tumor_at_target.variation.cnt > 0 {
                if let Some((aln1_pos, aln1_desc, _)) = aligned1_match.as_ref() {
                    if (*aln1_pos != somatic_spec.target_pos || *aln1_desc != somatic_spec.desc_key)
                        && owns_pos(*aln1_pos, false)
                    {
                        remove_variant_from_aligned1(aligned1, *aln1_pos, aln1_desc);
                    }
                }
            }
            if scaled_normal_accum.variation.cnt > 0 {
                if let Some((ep2, eins2, edesc2, _)) = find_existing_inline_match(
                    var_data2,
                    &cand.event,
                    &somatic_spec,
                    reference,
                    chr,
                    chr_len,
                    config,
                    false,
                ) {
                    if (ep2 != somatic_spec.target_pos || edesc2 != somatic_spec.desc_key)
                        && owns_pos(ep2, false)
                    {
                        remove_variant_from_variation_data(var_data2, ep2, eins2, &edesc2, true);
                    }
                }
            }
            continue;
        }

        if scaled_tumor_at_target.variation.cnt > 0
            && (tumor_passes || normal_passes_primary)
            && !tumor_already_covered
        {
            let mut same_pos_removed_prior = 0i32;
            if let Some((aln1_pos, aln1_desc, aln1_cnt)) = aligned1_match.as_ref() {
                if *aln1_pos != somatic_spec.target_pos || *aln1_desc != somatic_spec.desc_key {
                    remove_variant_from_aligned1(aligned1, *aln1_pos, aln1_desc);
                    if *aln1_pos == somatic_spec.target_pos {
                        same_pos_removed_prior = (*aln1_cnt).max(0);
                    }
                }
            }
            for neighbor_pos in [
                somatic_spec.target_pos.saturating_sub(1),
                somatic_spec.target_pos,
                somatic_spec.target_pos.saturating_add(1),
            ] {
                if neighbor_pos >= 1 && hydrated_tumor_positions.insert(neighbor_pos) {
                    hydrate_tumor_ref_into_sv_var_data(
                        &mut sv_var_data1,
                        neighbor_pos,
                        ref_sites1,
                        aligned1,
                        reference,
                        chr,
                    );
                }
            }
            if hydrated_tumor_var_positions.insert(somatic_spec.target_pos) {
                hydrate_tumor_variants_into_sv_var_data(
                    &mut sv_var_data1,
                    somatic_spec.target_pos,
                    aligned1,
                );
            }
            let tumor_mode = if same_pos_removed_prior > 0 {
                PlantMode::PinnedWithRemovedSamePosPrior(same_pos_removed_prior)
            } else {
                PlantMode::PinnedToSpec
            };
            if plant_into_variation_data_ext(
                &mut sv_var_data1,
                &cand.event,
                &somatic_spec,
                &scaled_tumor_at_target,
                cand.support.ref_rd,
                Some(&cand.tumor_ref_var),
                PlantOptions {
                    mode: tumor_mode,
                    is_somatic: true,
                    wt_downsampled: cand.wt_downsampled,
                    tandem_dup_obs_factor: tumor_tandem_dup_factor,
                },
                Some(&mut tumor_pos_tracker),
                reference,
                chr,
                chr_len,
                config,
            ) {
                any_tumor_sv_planted = true;
                planted_tumor_positions.insert(somatic_spec.target_pos);
                summary.events_planted_tumor = summary.events_planted_tumor.saturating_add(1);
            }
        }

        // Plant matched-normal SV evidence into `var_data2` under the exact same canonical
        // `(somatic_spec.target_pos, somatic_spec.desc_key)` as Tumor in `aligned1`.
        if scaled_normal_accum.variation.cnt > 0
            && (tumor_passes || normal_passes_primary || normal_veto_for_tumor)
        {
            let mut normal_same_pos_removed_prior = 0i32;
            let mut normal_rekeyed_stronger = false;
            if let Some((ep2, eins2, edesc2, ecnt2)) = find_existing_inline_match(
                var_data2,
                &cand.event,
                &somatic_spec,
                reference,
                chr,
                chr_len,
                config,
                false,
            ) {
                if ep2 != somatic_spec.target_pos || edesc2 != somatic_spec.desc_key {
                    let same_pos = ep2 == somatic_spec.target_pos;
                    if same_pos
                        && eins2 == somatic_spec.is_insertion
                        && !somatic_spec.desc_key.contains('<')
                        && ecnt2 >= scaled_normal_accum.variation.cnt
                    {
                        normal_rekeyed_stronger = rekey_same_pos_variation(
                            var_data2,
                            ep2,
                            eins2,
                            &edesc2,
                            somatic_spec.is_insertion,
                            &somatic_spec.desc_key,
                        );
                    } else {
                        remove_variant_from_variation_data(
                            var_data2, ep2, eins2, &edesc2, !same_pos,
                        );
                        if same_pos {
                            normal_same_pos_removed_prior = ecnt2.max(0);
                        }
                    }
                }
            }
            if !normal_rekeyed_stronger {
                let normal_mode = if normal_same_pos_removed_prior > 0 {
                    PlantMode::PinnedWithRemovedSamePosPrior(normal_same_pos_removed_prior)
                } else {
                    PlantMode::PinnedToSpec
                };
                if plant_into_variation_data_ext(
                    var_data2,
                    &cand.event,
                    &somatic_spec,
                    &scaled_normal_accum,
                    cand.support.normal_ref_rd,
                    Some(&cand.normal_ref_var),
                    PlantOptions {
                        mode: normal_mode,
                        is_somatic: true,
                        wt_downsampled: cand.wt_downsampled,
                        tandem_dup_obs_factor: normal_tandem_dup_factor,
                    },
                    Some(&mut normal_pos_tracker),
                    reference,
                    chr,
                    chr_len,
                    config,
                ) {
                    summary.events_planted_normal = summary.events_planted_normal.saturating_add(1);
                }
            }
            if scaled_tumor_at_target.variation.cnt == 0
                && !tumor_already_covered
                && normal_passes_primary
                && !aligned1.contains_key(&somatic_spec.target_pos)
                && !ref_sites1.contains_key(&somatic_spec.target_pos)
                && cand.support.ref_rd > 0
            {
                loh_ref_only_positions
                    .entry(somatic_spec.target_pos)
                    .and_modify(|(best_rd, best_var)| {
                        if cand.support.ref_rd > *best_rd {
                            *best_rd = cand.support.ref_rd;
                            *best_var = cand.tumor_ref_var.clone();
                        }
                    })
                    .or_insert_with(|| (cand.support.ref_rd, cand.tumor_ref_var.clone()));
            }
        } else if (tumor_passes || tumor_already_covered)
            && scaled_normal_accum.variation.cnt == 0
            && !var_data2
                .ref_coverage
                .contains_key(&somatic_spec.target_pos)
            && cand.support.normal_ref_rd > 0
        {
            seed_fallback_wildtype_ref_with_accum(
                var_data2,
                somatic_spec.target_pos,
                cand.support.normal_ref_rd,
                Some(&cand.normal_ref_var),
                reference,
                chr,
                config,
            );
        }
    }

    let somatic_cfg: Cow<'_, Config> = if config.bam.contains('|') {
        Cow::Borrowed(config)
    } else {
        let mut cloned = config.clone();
        cloned.bam = "|".to_string();
        Cow::Owned(cloned)
    };

    if any_tumor_sv_planted {
        let builder1 =
            ToVarsBuilder::new(reference, builder_region, chromosomes_lengths, &somatic_cfg);
        let mut sv_aligned1 =
            builder1.build_aligned_variants_with_ref_mode(&sv_var_data1, RefSiteMode::DropAll);
        let mut positions: Vec<i32> = sv_aligned1.keys().copied().collect();
        positions.sort_unstable();
        for pos in positions {
            if !planted_tumor_positions.contains(&pos) {
                continue;
            }
            let Some(sv_vars) = sv_aligned1.remove(&pos) else {
                continue;
            };
            if sv_vars.variants.is_empty() {
                continue;
            }
            merge_sv_vars_into_aligned1(aligned1, pos, sv_vars);
        }
    }

    if !loh_ref_only_positions.is_empty() {
        let builder1 =
            ToVarsBuilder::new(reference, builder_region, chromosomes_lengths, &somatic_cfg);
        for (pos, (tumor_ref_rd, tumor_ref_var)) in loh_ref_only_positions {
            if aligned1.contains_key(&pos) {
                continue;
            }
            let rd_i32 = i32::try_from(tumor_ref_rd).unwrap_or(i32::MAX);
            if rd_i32 <= 0 {
                continue;
            }
            let cnt = if tumor_ref_var.cnt > 0 {
                tumor_ref_var
            } else {
                synthetic_ref_variation_from_count(rd_i32, config)
            };
            let total_cov = rd_i32.max(cnt.cnt);
            let site = CompactRefSite {
                total_cov,
                duprate: sv_var_data1.duprate,
                cnt,
            };
            aligned1.insert(pos, builder1.hydrate_compact_ref_site(pos, &site));
        }
    }

    Ok(summary)
}

#[cfg(test)]
type SomaticBatchState<'a> = (
    &'a rustc_hash::FxHashMap<i32, CompactRefSite>,
    &'a mut JavaHashMap<i32, Vars>,
    &'a Region,
    &'a HashMap<String, usize>,
);

#[cfg(test)]
#[expect(
    clippy::too_many_arguments,
    reason = "test-only batch convenience wrapper exercises single and somatic SV pipelines"
)]
fn run_local_sv_batch<'a, I>(
    chr: &str,
    tile_start: Pos1,
    tile_end: Pos1,
    records: I,
    var_data: &mut VariationData,
    somatic_state: Option<SomaticBatchState<'_>>,
    reference: &mut Reference,
    chr_len: u32,
    config: &Config,
) -> Result<LocalSvSummary, VardictError>
where
    I: IntoIterator<Item = (SampleColor, &'a SamRecord)>,
{
    let mut ctx = new_local_sv_context(chr, tile_start, tile_end, config)?;
    for (color, rec) in records {
        observe_record_for_local_sv(&mut ctx, rec, color, config);
    }
    match somatic_state {
        Some((ref_sites1, aligned1, builder_region, chromosomes_lengths)) => run_local_sv_somatic(
            &ctx,
            ref_sites1,
            aligned1,
            var_data,
            reference,
            builder_region,
            chromosomes_lengths,
            config,
        ),
        None => run_local_sv_single(&ctx, var_data, reference, chr, chr_len, config),
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
struct MappedAltReadId {
    qname_hash: u64,
    pos: i32,
    end_pos: i32,
    flags: u16,
}

#[derive(Clone, Debug, Default)]
struct PlantPosState {
    claimed_reads: BTreeSet<MappedAltReadId>,
    best_sv_vd: i32,
    ref_adj_applied: bool,
}

#[derive(Clone, Debug, Default)]
struct PlantPosTracker {
    by_pos: BTreeMap<i32, PlantPosState>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum PlantMode {
    AutoInlineScan,
    PinnedToSpec,
    PinnedWithRemovedSamePosPrior(i32),
    LongReadPoaPinned,
}

#[derive(Clone, Copy, Debug)]
struct PlantOptions {
    mode: PlantMode,
    is_somatic: bool,
    wt_downsampled: bool,
    tandem_dup_obs_factor: Option<f64>,
}

impl PlantOptions {
    #[inline]
    const fn from_mode(mode: PlantMode) -> Self {
        Self {
            mode,
            is_somatic: false,
            wt_downsampled: false,
            tandem_dup_obs_factor: None,
        }
    }

    #[inline]
    const fn with_somatic(mut self, is_somatic: bool) -> Self {
        self.is_somatic = is_somatic;
        self
    }
}

#[derive(Clone, Copy, Debug)]
struct TileDiscoveryBounds {
    tile_max_rl: usize,
    min_owned_pos: Option<u32>,
}

#[derive(Clone, Debug)]
struct SampleAltAccum {
    variation: Variation,
    mapped_alt_cnt: i32,
    oea_alt_cnt: i32,
    mean_qual: f64,
    mean_mapq: f64,
    median_margin: f64,
    self_eviction_scale: f64,
    /// `(start_pos1, end_pos1, is_rev)` of mapped `Alt`-supporting reads for `ref_coverage` reconciliation.
    mapped_spans: Vec<(i32, i32, bool)>,
    /// Optional parallel distinct-read IDs matching `mapped_spans`.
    mapped_read_ids: Vec<MappedAltReadId>,
    /// Per-platform ALT-supporting read counts (`Some` strictly when `config.hybrid_active()`).
    plat_counts: Option<Box<crate::hybrid::PlatformCounts>>,
}

impl Default for SampleAltAccum {
    fn default() -> Self {
        Self {
            variation: Variation::new(),
            mapped_alt_cnt: 0,
            oea_alt_cnt: 0,
            mean_qual: 0.0,
            mean_mapq: 0.0,
            median_margin: 0.0,
            self_eviction_scale: 1.0,
            mapped_spans: Vec::new(),
            mapped_read_ids: Vec::new(),
            plat_counts: None,
        }
    }
}

impl SampleAltAccum {
    #[inline]
    fn scale_self_pair(&self, raw_tot: i32, raw_fwd: i32) -> (i32, i32, i32) {
        if raw_tot <= 0 || self.self_eviction_scale <= 1.0 {
            let fwd = raw_fwd.clamp(0, raw_tot.max(0));
            let rev = raw_tot.max(0).saturating_sub(fwd);
            return (raw_tot.max(0), fwd, rev);
        }
        let cap = self.variation.cnt.max(raw_tot);
        let tot = ((f64::from(raw_tot) * self.self_eviction_scale).round() as i64)
            .clamp(i64::from(raw_tot), i64::from(cap)) as i32;
        let fwd = ((f64::from(raw_fwd) * (f64::from(tot) / f64::from(raw_tot))).round() as i32)
            .clamp(0, tot);
        let rev = tot.saturating_sub(fwd);
        (tot, fwd, rev)
    }

    #[inline]
    fn self_mapped_at(&self, target_pos: i32) -> (i32, i32, i32) {
        let mut tot = 0i32;
        let mut fwd = 0i32;
        for &(rs, re, is_rev) in &self.mapped_spans {
            if rs <= target_pos && target_pos <= re {
                tot = tot.saturating_add(1);
                if !is_rev {
                    fwd = fwd.saturating_add(1);
                }
            }
        }
        self.scale_self_pair(tot, fwd)
    }

    #[inline]
    fn newly_claimed_self_mapped_at(
        &self,
        target_pos: i32,
        claimed: Option<&mut BTreeSet<MappedAltReadId>>,
    ) -> (i32, i32) {
        let Some(claimed_set) = claimed else {
            let (tot, fwd, _) = self.self_mapped_at(target_pos);
            return (tot, fwd);
        };
        let mut tot = 0i32;
        let mut fwd = 0i32;
        for (idx, &(rs, re, is_rev)) in self.mapped_spans.iter().enumerate() {
            if rs <= target_pos && target_pos <= re {
                let id = self
                    .mapped_read_ids
                    .get(idx)
                    .copied()
                    .unwrap_or(MappedAltReadId {
                        qname_hash: idx as u64,
                        pos: rs,
                        end_pos: re,
                        flags: u16::from(is_rev) << 4,
                    });
                if claimed_set.insert(id) {
                    tot = tot.saturating_add(1);
                    if !is_rev {
                        fwd = fwd.saturating_add(1);
                    }
                }
            }
        }
        let (scaled_tot, scaled_fwd, _) = self.scale_self_pair(tot, fwd);
        (scaled_tot, scaled_fwd)
    }

    #[inline]
    fn hq_lq_ratio(&self) -> f64 {
        let hi = f64::from(self.variation.hicnt.max(0));
        let lo = if self.variation.locnt > 0 {
            f64::from(self.variation.locnt)
        } else {
            0.5
        };
        hi / lo
    }
}

#[derive(Clone, Debug)]
struct SampleRefAccum {
    variation: Variation,
    first_rp: Option<i32>,
    first_q: Option<u64>,
}

impl SampleRefAccum {
    #[inline]
    fn new(reconcile: bool) -> Self {
        let mut variation = Variation::new();
        variation.reset_counts_compat(reconcile);
        Self {
            variation,
            first_rp: None,
            first_q: None,
        }
    }

    #[inline]
    fn observe(
        &mut self,
        is_rev: bool,
        read_rp: i32,
        read_q: f64,
        q_bits: u64,
        mq_i32: i32,
        base_qual: f64,
    ) {
        self.variation
            .add_cnt(is_rev, read_rp, read_q, mq_i32, 0.0, base_qual);
        match self.first_rp {
            None => self.first_rp = Some(read_rp),
            Some(p0) if p0 != read_rp => self.variation.pstd = true,
            Some(_) => {}
        }
        match self.first_q {
            None => self.first_q = Some(q_bits),
            Some(q0) if q0 != q_bits => self.variation.qstd = true,
            Some(_) => {}
        }
    }
}

#[derive(Clone, Debug)]
struct DiscoveredCandidate {
    event: AlignedSvEvent,
    support: HaplotypeSupport,
    tumor_accum: SampleAltAccum,
    normal_accum: SampleAltAccum,
    tumor_ref_var: Variation,
    normal_ref_var: Variation,
    tumor_sv_seen: u64,
    tumor_sv_retained: usize,
    normal_sv_seen: u64,
    normal_sv_retained: usize,
    wt_downsampled: bool,
    from_long_read_poa: bool,
    poa_cluster_anchor_pos: Option<Pos1>,
    poa_ref_window: Option<(Pos1, Pos1)>,
}

impl DiscoveredCandidate {
    #[inline]
    fn strength_key(&self) -> (u32, u32, u32, i64, i64, i32) {
        let total_alt = self
            .support
            .alt_vd
            .saturating_add(self.support.normal_alt_vd);
        let total_scored = total_alt
            .saturating_add(self.support.ref_rd)
            .saturating_add(self.support.normal_ref_rd);
        let best_margin = self
            .support
            .median_alt_margin
            .max(self.normal_accum.median_margin);
        let best_mq = self.support.mean_mapq.max(self.normal_accum.mean_mapq);
        (
            total_alt,
            self.support.alt_vd,
            total_scored,
            (best_margin * 1_000.0).round() as i64,
            (best_mq * 1_000.0).round() as i64,
            self.event.score,
        )
    }

    #[inline]
    fn tumor_passes_intrinsic(&self, min_reads_i32: i32, config: &Config) -> bool {
        self.support.passes_margin_gate
            && self.tumor_accum.variation.cnt >= min_reads_i32
            && self.tumor_accum.variation.hicnt >= min_reads_i32
            && self.tumor_accum.mean_qual >= config.base_qual
            && self.tumor_accum.hq_lq_ratio() >= config.qratio
            && self
                .tumor_accum
                .variation
                .fwd
                .saturating_add(self.tumor_accum.variation.rev)
                == self.tumor_accum.variation.cnt
    }

    #[inline]
    fn normal_passes_intrinsic(
        &self,
        min_reads_i32: i32,
        eff_min_mapq: f64,
        config: &Config,
    ) -> bool {
        self.normal_accum.variation.cnt >= min_reads_i32
            && self.normal_accum.variation.hicnt >= min_reads_i32
            && self.normal_accum.median_margin >= f64::from(LOCAL_SV_MIN_SCORE_MARGIN)
            && self.normal_accum.mean_mapq >= eff_min_mapq
            && self.normal_accum.mean_qual >= config.base_qual
            && self.normal_accum.hq_lq_ratio() >= config.qratio
            && self
                .normal_accum
                .variation
                .fwd
                .saturating_add(self.normal_accum.variation.rev)
                == self.normal_accum.variation.cnt
    }
}

#[derive(Clone, Debug)]
struct PlantSpec {
    target_pos: i32,
    is_insertion: bool,
    desc_key: String,
    sv_tag: &'static str,
    pre_anchored_dup: bool,
}

type CanonicalEventKey = (Pos1, Vec<u8>, Vec<u8>);

type TrimmedCoreKey = (usize, Box<[u8]>, Box<[u8]>);

#[derive(Clone, Copy)]
struct NarrowedSubContig<'a> {
    sub_alt: &'a [u8],
    anchor_left: Pos1,
    anchor_right_incl: Pos1,
    stripped_score: i32,
    total_flank_score: i32,
}

enum TrimmedCoreProbe<'a> {
    Wildtype,
    Core(TrimmedCoreKey, NarrowedSubContig<'a>),
    Ungrouped,
}

#[derive(Clone, Copy)]
struct ContigCoreGroup<'a> {
    best_sub: NarrowedSubContig<'a>,
    best_min_support: u32,
    any_tumor_unique: bool,
}

#[inline]
fn extract_all_acgt_trimmed_core<'a>(
    asm_ref_start: Pos1,
    off_lo: usize,
    contig_ref: &[u8],
    contig_seq: &'a [u8],
) -> TrimmedCoreProbe<'a> {
    const KEEP_ANCHOR_BP: usize = 16;
    const MIN_OUTER_SNP_LEFT_EQ_BP: usize = 15;
    const MIN_OUTER_SNP_INNER_EQ_BP: usize = 32;

    if !contig_ref
        .iter()
        .all(|b| matches!(b, b'A' | b'C' | b'G' | b'T' | b'a' | b'c' | b'g' | b't'))
        || !contig_seq
            .iter()
            .all(|b| matches!(b, b'A' | b'C' | b'G' | b'T' | b'a' | b'c' | b'g' | b't'))
    {
        return TrimmedCoreProbe::Ungrouped;
    }

    let match_score = SV_LOCAL_ALIGN_CONFIG.scoring.match_score;
    let mismatch_pen = SV_LOCAL_ALIGN_CONFIG.scoring.mismatch_penalty;

    let mut l_off = 0usize;
    let mut r_trim = 0usize;
    let mut stripped_score = 0i32;

    if contig_ref.len() != contig_seq.len() {
        // When `contig_ref.len() != contig_seq.len()`, `has_indel_or_sv` is guaranteed `true` in
        // `sv_align`, which strips outer isolated 1-bp mismatches (`is_isolated_1bp_mismatch`)
        // separated by `>= 15 bp` exact-match runs. Step inward past outer isolated 1-bp SNPs
        // bounded by `>= 15 bp` outer and `>= 32 bp` inner exact matches so distant flanking SNPs
        // never force `1,500+ bp` Gotoh DPs across unchanged reference spine.
        loop {
            let Some(r_end) = contig_ref.len().checked_sub(r_trim) else {
                return TrimmedCoreProbe::Ungrouped;
            };
            let Some(a_end) = contig_seq.len().checked_sub(r_trim) else {
                return TrimmedCoreProbe::Ungrouped;
            };
            let (Some(r_rem), Some(a_rem)) =
                (contig_ref.get(l_off..r_end), contig_seq.get(l_off..a_end))
            else {
                return TrimmedCoreProbe::Ungrouped;
            };
            let eq = r_rem
                .iter()
                .zip(a_rem.iter())
                .take_while(|(&r, &a)| r.eq_ignore_ascii_case(&a))
                .count();
            let can_strip_1bp = l_off.saturating_add(eq) >= MIN_OUTER_SNP_LEFT_EQ_BP
                && r_rem.len() > eq.saturating_add(MIN_OUTER_SNP_INNER_EQ_BP)
                && a_rem.len() > eq.saturating_add(MIN_OUTER_SNP_INNER_EQ_BP)
                && r_rem
                    .get(eq + 1..eq + 1 + MIN_OUTER_SNP_INNER_EQ_BP)
                    .zip(a_rem.get(eq + 1..eq + 1 + MIN_OUTER_SNP_INNER_EQ_BP))
                    .is_some_and(|(rs, as_)| {
                        slices_eq_ci(rs, as_)
                            && !is_homopolymer_or_1bp_shift_match(
                                rs,
                                as_,
                                r_rem.get(eq..eq + MIN_OUTER_SNP_INNER_EQ_BP),
                                a_rem.get(eq..eq + MIN_OUTER_SNP_INNER_EQ_BP),
                            )
                    });
            if can_strip_1bp {
                let Ok(eq_i32) = i32::try_from(eq) else {
                    return TrimmedCoreProbe::Ungrouped;
                };
                l_off = l_off.saturating_add(eq).saturating_add(1);
                stripped_score = stripped_score
                    .saturating_add(eq_i32.saturating_mul(match_score))
                    .saturating_sub(mismatch_pen);
            } else {
                if eq > KEEP_ANCHOR_BP {
                    let step = eq - KEEP_ANCHOR_BP;
                    let Ok(step_i32) = i32::try_from(step) else {
                        return TrimmedCoreProbe::Ungrouped;
                    };
                    l_off = l_off.saturating_add(step);
                    stripped_score =
                        stripped_score.saturating_add(step_i32.saturating_mul(match_score));
                }
                break;
            }
        }

        loop {
            let Some(r_end) = contig_ref.len().checked_sub(r_trim) else {
                return TrimmedCoreProbe::Ungrouped;
            };
            let Some(a_end) = contig_seq.len().checked_sub(r_trim) else {
                return TrimmedCoreProbe::Ungrouped;
            };
            let (Some(r_rem), Some(a_rem)) =
                (contig_ref.get(l_off..r_end), contig_seq.get(l_off..a_end))
            else {
                return TrimmedCoreProbe::Ungrouped;
            };
            let eq = r_rem
                .iter()
                .rev()
                .zip(a_rem.iter().rev())
                .take_while(|(&r, &a)| r.eq_ignore_ascii_case(&a))
                .count();
            let can_strip_1bp = r_trim.saturating_add(eq) >= MIN_OUTER_SNP_LEFT_EQ_BP
                && r_rem.len() > eq.saturating_add(MIN_OUTER_SNP_INNER_EQ_BP)
                && a_rem.len() > eq.saturating_add(MIN_OUTER_SNP_INNER_EQ_BP)
                && {
                    let r_mm = r_rem.len() - eq - 1;
                    let a_mm = a_rem.len() - eq - 1;
                    r_rem
                        .get(r_mm - MIN_OUTER_SNP_INNER_EQ_BP..r_mm)
                        .zip(a_rem.get(a_mm - MIN_OUTER_SNP_INNER_EQ_BP..a_mm))
                        .is_some_and(|(rs, as_)| {
                            slices_eq_ci(rs, as_)
                                && !is_homopolymer_or_1bp_shift_match(
                                    rs,
                                    as_,
                                    r_rem.get(r_mm + 1 - MIN_OUTER_SNP_INNER_EQ_BP..=r_mm),
                                    a_rem.get(a_mm + 1 - MIN_OUTER_SNP_INNER_EQ_BP..=a_mm),
                                )
                        })
                };
            if can_strip_1bp {
                let Ok(eq_i32) = i32::try_from(eq) else {
                    return TrimmedCoreProbe::Ungrouped;
                };
                r_trim = r_trim.saturating_add(eq).saturating_add(1);
                stripped_score = stripped_score
                    .saturating_add(eq_i32.saturating_mul(match_score))
                    .saturating_sub(mismatch_pen);
            } else {
                if eq > KEEP_ANCHOR_BP {
                    let step = eq - KEEP_ANCHOR_BP;
                    let Ok(step_i32) = i32::try_from(step) else {
                        return TrimmedCoreProbe::Ungrouped;
                    };
                    r_trim = r_trim.saturating_add(step);
                    stripped_score =
                        stripped_score.saturating_add(step_i32.saturating_mul(match_score));
                }
                break;
            }
        }
    }

    let Some(sub_r_end) = contig_ref.len().checked_sub(r_trim) else {
        return TrimmedCoreProbe::Ungrouped;
    };
    let Some(sub_a_end) = contig_seq.len().checked_sub(r_trim) else {
        return TrimmedCoreProbe::Ungrouped;
    };
    let (Some(sub_ref), Some(sub_alt)) = (
        contig_ref.get(l_off..sub_r_end),
        contig_seq.get(l_off..sub_a_end),
    ) else {
        return TrimmedCoreProbe::Ungrouped;
    };
    if sub_ref.is_empty() || sub_alt.is_empty() {
        return TrimmedCoreProbe::Ungrouped;
    }

    let prefix = sub_ref
        .iter()
        .zip(sub_alt.iter())
        .take_while(|(&r, &a)| r.eq_ignore_ascii_case(&a))
        .count();
    let Some(rem_ref) = sub_ref.get(prefix..) else {
        return TrimmedCoreProbe::Ungrouped;
    };
    let Some(rem_alt) = sub_alt.get(prefix..) else {
        return TrimmedCoreProbe::Ungrouped;
    };
    let suffix = rem_ref
        .iter()
        .rev()
        .zip(rem_alt.iter().rev())
        .take_while(|(&r, &a)| r.eq_ignore_ascii_case(&a))
        .count();
    if rem_ref.len() == suffix && rem_alt.len() == suffix {
        return TrimmedCoreProbe::Wildtype;
    }
    let flank_matches = prefix.saturating_add(suffix);
    if flank_matches == 0 {
        return TrimmedCoreProbe::Ungrouped;
    }
    let Some(ref_mid) = rem_ref
        .len()
        .checked_sub(suffix)
        .and_then(|end| rem_ref.get(..end))
    else {
        return TrimmedCoreProbe::Ungrouped;
    };
    let Some(alt_mid) = rem_alt
        .len()
        .checked_sub(suffix)
        .and_then(|end| rem_alt.get(..end))
    else {
        return TrimmedCoreProbe::Ungrouped;
    };

    let sub_off_lo = off_lo.saturating_add(l_off);
    let Some(sub_off_hi_incl) = sub_off_lo
        .checked_add(sub_ref.len())
        .and_then(|x| x.checked_sub(1))
    else {
        return TrimmedCoreProbe::Ungrouped;
    };
    let (Ok(lo_u32), Ok(hi_u32), Ok(fm_i32)) = (
        u32::try_from(sub_off_lo),
        u32::try_from(sub_off_hi_incl),
        i32::try_from(flank_matches),
    ) else {
        return TrimmedCoreProbe::Ungrouped;
    };
    let (Some(anchor_left), Some(anchor_right_incl)) = (
        asm_ref_start.0.checked_add(lo_u32).map(Pos1),
        asm_ref_start.0.checked_add(hi_u32).map(Pos1),
    ) else {
        return TrimmedCoreProbe::Ungrouped;
    };

    let ref_up: Box<[u8]> = ref_mid.iter().map(u8::to_ascii_uppercase).collect();
    let alt_up: Box<[u8]> = alt_mid.iter().map(u8::to_ascii_uppercase).collect();
    let total_flank_score = stripped_score.saturating_add(fm_i32.saturating_mul(match_score));

    TrimmedCoreProbe::Core(
        (sub_off_lo.saturating_add(prefix), ref_up, alt_up),
        NarrowedSubContig {
            sub_alt,
            anchor_left,
            anchor_right_incl,
            stripped_score,
            total_flank_score,
        },
    )
}

#[inline]
fn slices_eq_ci(lhs: &[u8], rhs: &[u8]) -> bool {
    lhs.len() == rhs.len()
        && lhs
            .iter()
            .zip(rhs.iter())
            .all(|(&x, &y)| x.eq_ignore_ascii_case(&y))
}

#[inline]
fn is_homopolymer_or_1bp_shift_match(
    rs: &[u8],
    as_: &[u8],
    r_shifted: Option<&[u8]>,
    a_shifted: Option<&[u8]>,
) -> bool {
    let self_homopolymer = rs
        .get(..rs.len().saturating_sub(1))
        .zip(rs.get(1..))
        .is_some_and(|(a, b)| slices_eq_ci(a, b));
    self_homopolymer
        || r_shifted.is_some_and(|r_s| slices_eq_ci(r_s, as_))
        || a_shifted.is_some_and(|a_s| slices_eq_ci(a_s, rs))
}

#[derive(Clone, Debug)]
struct WindowEventCandidate {
    event: AlignedSvEvent,
    best_contig_min_support: u32,
    best_contig_has_tumor_unique: bool,
}

#[inline]
fn effective_min_mapq(config: &Config) -> f64 {
    config
        .map_qual
        .map_or(SHORT_READ_DEFAULT_MIN_MEAN_MAPQ, f64::from)
        .max(config.out_mapq)
        .clamp(0.0, 255.0)
}

#[inline]
fn color_passes_lossless_mapq_prefilter(
    win: &SvWindow,
    color: Option<SampleColor>,
    min_reads: usize,
    eff_min_mapq: f64,
) -> bool {
    if min_reads == 0 {
        return true;
    }
    let mut hist = [0u32; 256];
    let mut count = 0usize;
    for r in win.sv_reads().chain(win.wt_reads()) {
        if r.is_short_clip_recount_only() {
            continue;
        }
        if color.is_some_and(|c| r.color() != c) {
            continue;
        }
        let ub_mq = if r.is_placed_oea() {
            r.mate_mapq().unwrap_or(u8::MAX)
        } else {
            r.mapq()
        };
        if let Some(bin) = hist.get_mut(usize::from(ub_mq)) {
            *bin = bin.saturating_add(1);
        }
        count = count.saturating_add(1);
    }
    if count < min_reads {
        return false;
    }
    if eff_min_mapq <= 0.0 {
        return true;
    }
    let mut need = min_reads;
    let mut sum = 0u64;
    for (mq, &bin_cnt) in hist.iter().enumerate().rev() {
        if bin_cnt == 0 {
            continue;
        }
        let take = need.min(bin_cnt as usize);
        sum = sum.saturating_add((mq as u64).saturating_mul(take as u64));
        need -= take;
        if need == 0 {
            break;
        }
    }
    (sum as f64) / (min_reads as f64) >= eff_min_mapq
}

#[inline]
fn is_window_active_for_mode(
    win: &SvWindow,
    is_somatic: bool,
    eff_min_mapq: f64,
    config: &Config,
) -> bool {
    let min_reads_usize = usize::try_from(config.min_reads.max(1)).unwrap_or(usize::MAX);
    let min_sv_cluster = min_reads_usize.min(DEFAULT_MIN_EDGE_SUPPORT as usize);
    let discovery_sv = win.discovery_sv_count();
    let discovery_total = discovery_sv.saturating_add(win.wt_count());
    if discovery_sv < min_sv_cluster || discovery_total < min_reads_usize {
        return false;
    }
    if is_somatic {
        color_passes_lossless_mapq_prefilter(
            win,
            Some(SampleColor::Tumor),
            min_reads_usize,
            eff_min_mapq,
        ) || color_passes_lossless_mapq_prefilter(
            win,
            Some(SampleColor::Normal),
            min_reads_usize,
            eff_min_mapq,
        )
    } else {
        color_passes_lossless_mapq_prefilter(
            win,
            Some(SampleColor::Tumor),
            min_reads_usize,
            eff_min_mapq,
        )
    }
}

#[cfg(test)]
#[inline]
fn is_window_active(win: &SvWindow, config: &Config) -> bool {
    is_window_active_for_mode(win, false, effective_min_mapq(config), config)
}

#[inline]
fn window_tripped_sink(tracker: &BinDensityTracker, win: &SvWindow) -> bool {
    let bin_lo = tracker.bin_id_for_pos(win.capture_start());
    let bin_hi = tracker.bin_id_for_pos(win.capture_end());
    for bin_id in bin_lo..=bin_hi {
        let (bin_start, _) = tracker.bin_bounds(bin_id);
        if tracker.check_pos(bin_start).is_some() {
            return true;
        }
    }
    false
}

#[inline]
fn is_eligible_local_sv_event(event: &AlignedSvEvent) -> bool {
    match event.kind {
        SvEventKind::Inversion => event.sv_len >= MIN_ELIGIBLE_INVERSION_LEN_BP,
        SvEventKind::Deletion | SvEventKind::Insertion | SvEventKind::TandemDuplication => {
            event.sv_len.unsigned_abs() >= MIN_LOCAL_SV_INDEL_BP
        }
        SvEventKind::Complex => {
            event.ref_allele.len() != event.alt_allele.len()
                && event.sv_len.unsigned_abs() >= MIN_LOCAL_SV_INDEL_BP
        }
    }
}

/// Ensures `[req_lo..=req_hi]` is loaded from `config.reference` (when configured) and extracts
/// the longest contiguous loaded reference run overlapping `[overlap_lo..=overlap_hi]`.
#[expect(
    clippy::too_many_arguments,
    reason = "internal reference window loader takes scalar genomic bounds without intermediate structs"
)]
fn load_contiguous_reference_span(
    reference: &mut Reference,
    chr: &str,
    chr_len: u32,
    req_lo: u32,
    req_hi: u32,
    overlap_lo: u32,
    overlap_hi: u32,
    config: &Config,
) -> Result<Option<(Vec<u8>, Pos1)>, VardictError> {
    if req_lo == 0 || req_hi < req_lo {
        return Ok(None);
    }
    let clamped_hi = if chr_len > 0 {
        req_hi.min(chr_len)
    } else {
        req_hi
    };
    if clamped_hi < req_lo {
        return Ok(None);
    }
    if !config.reference.is_empty() {
        let _ =
            ensure_overhang_reference_loaded(chr, req_lo, clamped_hi, chr_len, config, reference)?;
    }

    if reference.loaded_regions.len() == 1 {
        if let Some((seq, seq_start)) = reference.primary_region_slice(chr) {
            if !seq.is_empty() {
                let seq_len_u32 = u32::try_from(seq.len()).unwrap_or(u32::MAX);
                let seq_end = seq_start.saturating_add(seq_len_u32.saturating_sub(1));
                let lo = req_lo.max(seq_start);
                let hi = clamped_hi.min(seq_end);
                if lo <= hi && lo <= overlap_hi && hi >= overlap_lo {
                    let s_off = usize::try_from(lo - seq_start).unwrap_or(0);
                    let e_off = usize::try_from(hi - seq_start)
                        .ok()
                        .and_then(|d| d.checked_add(1))
                        .unwrap_or(0);
                    if let Some(sub) = seq.get(s_off..e_off) {
                        return Ok(Some((sub.to_vec(), Pos1(lo))));
                    }
                }
            }
        }
    }

    let cap = usize::try_from(clamped_hi - req_lo)
        .unwrap_or(0)
        .saturating_add(1);
    let mut best_seq: Vec<u8> = Vec::new();
    let mut best_start = Pos1(req_lo);
    let mut cur_seq: Vec<u8> = Vec::with_capacity(cap.min(8_192));
    let mut cur_start = req_lo;

    for pos in req_lo..=clamped_hi {
        if let Some(base) = reference.get_base(chr, pos) {
            if cur_seq.is_empty() {
                cur_start = pos;
            }
            cur_seq.push(base);
        } else if !cur_seq.is_empty() {
            let cur_end = cur_start.saturating_add(u32::try_from(cur_seq.len() - 1).unwrap_or(0));
            if cur_start <= overlap_hi && cur_end >= overlap_lo && cur_seq.len() > best_seq.len() {
                best_seq = std::mem::take(&mut cur_seq);
                best_start = Pos1(cur_start);
            } else {
                cur_seq.clear();
            }
        }
    }
    if !cur_seq.is_empty() {
        let cur_end = cur_start.saturating_add(u32::try_from(cur_seq.len() - 1).unwrap_or(0));
        if cur_start <= overlap_hi && cur_end >= overlap_lo && cur_seq.len() > best_seq.len() {
            best_seq = cur_seq;
            best_start = Pos1(cur_start);
        }
    }

    if best_seq.is_empty() {
        Ok(None)
    } else {
        Ok(Some((best_seq, best_start)))
    }
}

/// Computes bounded `[asm_lo, asm_hi]` (`<= MAX_ASM_WINDOW_REF_SPAN_BP`) centered on `win`,
/// returning `(asm_lo, asm_hi, was_clamped)`.
#[inline]
fn window_asm_ref_bounds_with_clamp(win: &SvWindow, chr_len: u32) -> (u32, u32, bool) {
    let raw_lo = win
        .capture_start()
        .0
        .saturating_sub(ASM_WINDOW_REF_FLANK_BP)
        .max(1);
    let unclamped_hi = win.capture_end().0.saturating_add(ASM_WINDOW_REF_FLANK_BP);
    let max_hi = if chr_len > 0 {
        unclamped_hi.min(chr_len).max(raw_lo)
    } else {
        unclamped_hi.max(raw_lo)
    };
    let span = max_hi.saturating_sub(raw_lo).saturating_add(1);
    if span <= MAX_ASM_WINDOW_REF_SPAN_BP {
        return (raw_lo, max_hi, false);
    }
    let mid = win
        .core_start()
        .0
        .saturating_add(win.core_end().0.saturating_sub(win.core_start().0) / 2);
    let half = MAX_ASM_WINDOW_REF_SPAN_BP / 2;
    let centered_lo = mid.saturating_sub(half).max(1);
    let mut centered_hi = centered_lo.saturating_add(MAX_ASM_WINDOW_REF_SPAN_BP - 1);
    if chr_len > 0 && centered_hi > chr_len {
        centered_hi = chr_len;
    }
    (centered_lo.min(centered_hi), centered_hi, true)
}

#[cfg(test)]
#[inline]
fn window_asm_ref_bounds(win: &SvWindow, chr_len: u32) -> (u32, u32) {
    let (lo, hi, _) = window_asm_ref_bounds_with_clamp(win, chr_len);
    (lo, hi)
}

/// Shared `Tan et al. 2015` 5' parsimonious left-alignment and prefix/suffix trimming core.
fn canonicalize_alleles_with_prev_base<F>(
    mut pos1: u32,
    raw_ref: &[u8],
    raw_alt: &[u8],
    do_left_align: bool,
    chr_len: u32,
    mut fetch_prev_base: F,
) -> Result<Option<CanonicalEventKey>, VardictError>
where
    F: FnMut(u32) -> Result<Option<u8>, VardictError>,
{
    if pos1 == 0 || raw_ref.is_empty() || raw_alt.is_empty() {
        return Ok(None);
    }
    let mut ref_b: VecDeque<u8> = raw_ref.iter().map(u8::to_ascii_uppercase).collect();
    let mut alt_b: VecDeque<u8> = raw_alt.iter().map(u8::to_ascii_uppercase).collect();

    if do_left_align && ref_b.len() != alt_b.len() {
        while let (Some(&r_last), Some(&a_last)) = (ref_b.back(), alt_b.back()) {
            if r_last != a_last {
                break;
            }
            if ref_b.len() == 1 || alt_b.len() == 1 {
                if pos1 <= 1 {
                    break;
                }
                let prev = pos1 - 1;
                if chr_len > 0 && prev > chr_len {
                    break;
                }
                let Some(raw) = fetch_prev_base(prev)? else {
                    break;
                };
                let Some(b_prev) = normalize_fasta_anchor_byte(raw) else {
                    break;
                };
                ref_b.pop_back();
                alt_b.pop_back();
                ref_b.push_front(b_prev);
                alt_b.push_front(b_prev);
                pos1 = prev;
            } else {
                ref_b.pop_back();
                alt_b.pop_back();
            }
        }
    }

    while ref_b.len() > 1 && alt_b.len() > 1 && ref_b.front() == alt_b.front() {
        ref_b.pop_front();
        alt_b.pop_front();
        pos1 = pos1.saturating_add(1);
    }

    if ref_b.is_empty() || alt_b.is_empty() || ref_b == alt_b {
        return Ok(None);
    }
    Ok(Some((Pos1(pos1), Vec::from(ref_b), Vec::from(alt_b))))
}

/// Rolls `event` 5'-upstream across `reference` under `Switch 35` (`Tan et al. 2015` parsimony)
/// so overlapping windows with distinct left anchors converge on one canonical `(pos, ref, alt)`.
fn left_align_event_on_reference(
    event: &mut AlignedSvEvent,
    reference: &mut Reference,
    chr: &str,
    chr_len: u32,
    config: &Config,
) -> Result<(), VardictError> {
    if !canonical_left_align_enabled(config)
        || event.kind == SvEventKind::Inversion
        || event.ref_allele.is_empty()
        || event.alt_allele.is_empty()
        || event.ref_allele.len() == event.alt_allele.len()
    {
        return Ok(());
    }

    if let Some((new_pos, new_ref, new_alt)) = canonicalize_alleles_with_prev_base(
        event.pos.0,
        &event.ref_allele,
        &event.alt_allele,
        true,
        chr_len,
        |prev_u32| {
            if reference.get_base(chr, prev_u32).is_none() && !config.reference.is_empty() {
                let fetch_lo = prev_u32.saturating_sub(LEFT_ALIGN_FETCH_CHUNK_BP).max(1);
                let _ = ensure_overhang_reference_loaded(
                    chr,
                    fetch_lo,
                    prev_u32.saturating_add(1),
                    chr_len,
                    config,
                    reference,
                )?;
            }
            Ok(reference.get_base(chr, prev_u32))
        },
    )? {
        event.pos = new_pos;
        event.ref_allele = new_ref;
        event.alt_allele = new_alt;
    }
    Ok(())
}

#[inline]
fn mean_collected_read_phred(read: &CollectedSvRead) -> f64 {
    if !read.has_qual() {
        return MISSING_QUAL_DEFAULT_PHRED;
    }
    let qs = read.qual_slice();
    let n = qs.len();
    if n == 0 {
        return MISSING_QUAL_DEFAULT_PHRED;
    }
    let mut sum = 0u64;
    for i in 0..n {
        if let Some(q) = qs.phred_at(i) {
            sum = sum.saturating_add(u64::from(q));
        }
    }
    (sum as f64) / (n as f64)
}

#[inline]
fn estimate_read_var_offset(read: &CollectedSvRead, event: &AlignedSvEvent) -> i32 {
    let seq_len = read.seq().len();
    let half = (seq_len / 2).max(MIN_EST_READ_VAR_OFFSET);
    if read.is_placed_oea() {
        return i32::try_from((seq_len / 3).max(MIN_OEA_READ_VAR_OFFSET).min(half))
            .unwrap_or(FALLBACK_READ_VAR_OFFSET);
    }
    let r_lo = read.pos().0;
    let r_hi = read.end_pos().0.max(r_lo);
    let ref_span = (r_hi.saturating_sub(r_lo) as usize).saturating_add(1);
    let bp_lo = event.pos.0;
    let bp_hi = match event.kind {
        SvEventKind::Deletion | SvEventKind::Inversion | SvEventKind::Complex => bp_lo
            .saturating_add(u32::try_from(event.ref_allele.len().saturating_sub(1)).unwrap_or(0)),
        SvEventKind::TandemDuplication => bp_lo.saturating_add(event.sv_len.unsigned_abs()),
        SvEventKind::Insertion => bp_lo,
    };
    let off = if ref_span < seq_len {
        let near_lo = r_lo.abs_diff(bp_lo).min(r_hi.abs_diff(bp_lo));
        let near_hi = r_lo.abs_diff(bp_hi).min(r_hi.abs_diff(bp_hi));
        let bp = if near_lo <= near_hi { bp_lo } else { bp_hi };
        let d_left = bp.abs_diff(r_lo) as usize;
        let d_right = r_hi.abs_diff(bp) as usize;
        if d_right <= d_left {
            d_left.min(seq_len.saturating_sub(d_left))
        } else {
            d_right.min(seq_len.saturating_sub(d_right))
        }
    } else if r_lo <= bp_lo && r_hi >= bp_hi {
        let d_left = bp_lo.saturating_sub(r_lo) as usize;
        let d_right = r_hi.saturating_sub(bp_hi) as usize;
        d_left.min(d_right)
    } else {
        let near_lo = r_lo.abs_diff(bp_lo).min(r_hi.abs_diff(bp_lo));
        let near_hi = r_lo.abs_diff(bp_hi).min(r_hi.abs_diff(bp_hi));
        let bp = if near_lo <= near_hi { bp_lo } else { bp_hi };
        let d_left = bp.abs_diff(r_lo) as usize;
        let d_right = r_hi.abs_diff(bp) as usize;
        d_left.min(d_right)
    };
    let raw = off.clamp(MIN_EST_READ_VAR_OFFSET, half);
    i32::try_from(raw).unwrap_or(FALLBACK_READ_VAR_OFFSET)
}

type PairedMateKey = (SampleColor, u64, Option<crate::hybrid::PlatformTag>);
type PairedMateSlots = (Option<usize>, Option<usize>);
type PairedMateRank = (u8, i32, u8, u8, bool, Reverse<usize>);

#[inline]
fn paired_mate_rank(
    idx: usize,
    r: &CollectedSvRead,
    sc: &ReadHaplotypeScore,
    used_rc: bool,
    prefer_rev: bool,
) -> PairedMateRank {
    let is_decisive: u8 = u8::from(sc.class != ReadSupportClass::Ambiguous);
    let (class_tie, strength_margin): (u8, i32) = match sc.class {
        ReadSupportClass::Alt => (2, sc.alt_margin),
        ReadSupportClass::Ref => (1, sc.alt_margin.saturating_neg()),
        ReadSupportClass::Ambiguous => (0, sc.alt_margin.saturating_abs()),
    };
    let eff_rev = if r.is_placed_oea() {
        used_rc
    } else {
        r.is_rev()
    };
    let effective_mq = if r.is_placed_oea() {
        r.mate_mapq().unwrap_or(0)
    } else {
        r.mapq()
    };
    (
        is_decisive,
        strength_margin,
        class_tie,
        effective_mq,
        eff_rev == prefer_rev,
        Reverse(idx),
    )
}

/// Deduplicates overlapping paired-end `R1` (`0x40`) + `R2` (`0x80`) mates under `-u`
/// (`unique_mode_alignment_enabled`) after competitive read assignment so `sv_local` never
/// double-counts overlapping `2x250` fragments against `-u`-deduplicated `DP` (`PR-G`).
///
/// Only collapses matched non-supplementary `(R1, R2)` pairs sharing `(color, qname_hash,
/// platform)` when both mates carry a score. Ranks mates by `(is_decisive, strength_margin,
/// class_tie, effective_mq, eff_rev == prefer_rev, Reverse(idx))` using a deterministic 50:50
/// `(qname_hash & 1)` tie-breaker matching Switch #34.
fn dedup_paired_mates_in_read_scores(
    ordered_reads: &[&CollectedSvRead],
    read_scores: &mut [Option<(ReadHaplotypeScore, bool)>],
) {
    let mut pairs: BTreeMap<PairedMateKey, PairedMateSlots> = BTreeMap::new();
    for (idx, (&r, score_opt)) in ordered_reads.iter().zip(read_scores.iter()).enumerate() {
        if score_opt.is_none()
            || (r.flags() & 0x0001) == 0
            || (r.flags() & 0x0800) != 0
            || r.qname_hash() == 0
        {
            continue;
        }
        let mate_bit = r.flags() & 0x00C0;
        let entry = pairs
            .entry((r.color(), r.qname_hash(), r.platform()))
            .or_insert((None, None));
        if mate_bit == 0x0040 {
            if entry.0.is_none() {
                entry.0 = Some(idx);
            }
        } else if mate_bit == 0x0080 && entry.1.is_none() {
            entry.1 = Some(idx);
        }
    }

    for ((_, qname_hash, _), (r1_opt, r2_opt)) in pairs {
        let (Some(i1), Some(i2)) = (r1_opt, r2_opt) else {
            continue;
        };
        let (Some(&r1), Some(&r2)) = (ordered_reads.get(i1), ordered_reads.get(i2)) else {
            continue;
        };
        let (Some(Some((sc1, rc1))), Some(Some((sc2, rc2)))) =
            (read_scores.get(i1).copied(), read_scores.get(i2).copied())
        else {
            continue;
        };
        let prefer_rev = (qname_hash & 1) != 0;
        let drop_idx = if paired_mate_rank(i1, r1, &sc1, rc1, prefer_rev)
            >= paired_mate_rank(i2, r2, &sc2, rc2, prefer_rev)
        {
            i2
        } else {
            i1
        };
        if let Some(slot) = read_scores.get_mut(drop_idx) {
            *slot = None;
        }
    }
}

fn aggregate_normal_only_support(
    ordered_reads: &[&CollectedSvRead],
    read_scores: &[Option<(ReadHaplotypeScore, bool)>],
    score_cfg: &SvScoreConfig,
) -> HaplotypeSupport {
    let mut normal_only_reads: Vec<ScoreRead<'_>> = Vec::new();
    let mut normal_only_scores: Vec<Option<(ReadHaplotypeScore, bool)>> = Vec::new();
    for (&r, &sc) in ordered_reads.iter().zip(read_scores.iter()) {
        if r.color().is_normal() {
            normal_only_reads.push(
                ScoreRead::new(r.seq(), r.qual_slice(), true, r.is_rev(), r.mapq())
                    .with_placed_oea(r.is_placed_oea(), r.mate_mapq())
                    .with_span(r.pos(), r.end_pos()),
            );
            normal_only_scores.push(sc);
        }
    }
    aggregate_haplotype_support(&normal_only_reads, &normal_only_scores, score_cfg)
}

fn build_sample_alt_accums(
    event: &AlignedSvEvent,
    ordered_reads: &[&CollectedSvRead],
    read_scores: &[Option<(ReadHaplotypeScore, bool)>],
    support: &HaplotypeSupport,
    score_cfg: &SvScoreConfig,
    is_somatic: bool,
    config: &Config,
) -> (SampleAltAccum, SampleAltAccum, Variation, Variation) {
    let mut tumor = SampleAltAccum::default();
    let mut normal = SampleAltAccum::default();
    let reconcile = config.compat.reconcile_strand_and_hq_sums;
    tumor.variation.reset_counts_compat(reconcile);
    normal.variation.reset_counts_compat(reconcile);
    let mut tumor_ref = SampleRefAccum::new(reconcile);
    let mut normal_ref = SampleRefAccum::new(reconcile);

    let normal_as_primary = if is_somatic && support.normal_alt_vd > 0 {
        Some(aggregate_normal_only_support(
            ordered_reads,
            read_scores,
            score_cfg,
        ))
    } else {
        None
    };

    let tumor_fallback_mq = if support.mean_mapq > 0.0 {
        (support.mean_mapq.round() as i32).clamp(0, 255)
    } else {
        DEFAULT_FALLBACK_MAPQ_I32
    };
    let normal_fallback_mq = normal_as_primary
        .as_ref()
        .filter(|s| s.mean_mapq > 0.0)
        .map_or(DEFAULT_FALLBACK_MAPQ_I32, |s| {
            (s.mean_mapq.round() as i32).clamp(0, 255)
        });

    let mut t_first_rp: Option<i32> = None;
    let mut t_first_q: Option<u64> = None;
    let mut n_first_rp: Option<i32> = None;
    let mut n_first_q: Option<u64> = None;

    for (&r, score_opt) in ordered_reads.iter().zip(read_scores.iter()) {
        if !is_somatic && !r.color().is_tumor() {
            continue;
        }
        let Some((scored, eff_rev)) = score_opt else {
            continue;
        };
        let read_q = mean_collected_read_phred(r);
        let read_rp = estimate_read_var_offset(r, event);
        let q_bits = read_q.to_bits();

        if scored.class == ReadSupportClass::Ref {
            let is_ref_rev = if r.is_placed_oea() {
                *eff_rev
            } else {
                r.is_rev()
            };
            if r.color().is_tumor() {
                let mq_i32 = if r.is_placed_oea() {
                    r.mate_mapq().map_or(tumor_fallback_mq, i32::from)
                } else {
                    i32::from(r.mapq())
                };
                tumor_ref.observe(
                    is_ref_rev,
                    read_rp,
                    read_q,
                    q_bits,
                    mq_i32,
                    config.base_qual,
                );
            } else {
                let mq_i32 = if r.is_placed_oea() {
                    r.mate_mapq().map_or(normal_fallback_mq, i32::from)
                } else {
                    i32::from(r.mapq())
                };
                normal_ref.observe(
                    is_ref_rev,
                    read_rp,
                    read_q,
                    q_bits,
                    mq_i32,
                    config.base_qual,
                );
            }
            continue;
        }
        if scored.class != ReadSupportClass::Alt {
            continue;
        }

        if r.color().is_tumor() {
            let mq_i32 = if r.is_placed_oea() {
                r.mate_mapq().map_or(tumor_fallback_mq, i32::from)
            } else {
                i32::from(r.mapq())
            };
            tumor
                .variation
                .add_cnt(r.is_rev(), read_rp, read_q, mq_i32, 0.0, config.base_qual);
            if let Some(tag) = r.platform() {
                let pc = tumor.plat_counts.get_or_insert_with(Box::default);
                let idx = tag.idx();
                if let Some(v) = pc.vd.get_mut(idx) {
                    *v = v.saturating_add(1);
                }
                if let Some(m) = pc.alt_mq_sum.get_mut(idx) {
                    *m = m.saturating_add(u64::from(mq_i32.max(0) as u32));
                }
            }
            match t_first_rp {
                None => t_first_rp = Some(read_rp),
                Some(p0) if p0 != read_rp => tumor.variation.pstd = true,
                Some(_) => {}
            }
            match t_first_q {
                None => t_first_q = Some(q_bits),
                Some(q0) if q0 != q_bits => tumor.variation.qstd = true,
                Some(_) => {}
            }
            if r.is_placed_oea() {
                tumor.oea_alt_cnt = tumor.oea_alt_cnt.saturating_add(1);
            } else {
                tumor.mapped_alt_cnt = tumor.mapped_alt_cnt.saturating_add(1);
                let rs = i32::try_from(r.pos().0).unwrap_or(i32::MAX);
                let re = i32::try_from(r.end_pos().0).unwrap_or(i32::MAX);
                tumor.mapped_spans.push((rs, re, r.is_rev()));
                tumor.mapped_read_ids.push(MappedAltReadId {
                    qname_hash: r.qname_hash(),
                    pos: rs,
                    end_pos: re,
                    flags: r.flags(),
                });
            }
        } else {
            let mq_i32 = if r.is_placed_oea() {
                r.mate_mapq().map_or(normal_fallback_mq, i32::from)
            } else {
                i32::from(r.mapq())
            };
            normal
                .variation
                .add_cnt(r.is_rev(), read_rp, read_q, mq_i32, 0.0, config.base_qual);
            if let Some(tag) = r.platform() {
                let pc = normal.plat_counts.get_or_insert_with(Box::default);
                let idx = tag.idx();
                if let Some(v) = pc.vd.get_mut(idx) {
                    *v = v.saturating_add(1);
                }
                if let Some(m) = pc.alt_mq_sum.get_mut(idx) {
                    *m = m.saturating_add(u64::from(mq_i32.max(0) as u32));
                }
            }
            match n_first_rp {
                None => n_first_rp = Some(read_rp),
                Some(p0) if p0 != read_rp => normal.variation.pstd = true,
                Some(_) => {}
            }
            match n_first_q {
                None => n_first_q = Some(q_bits),
                Some(q0) if q0 != q_bits => normal.variation.qstd = true,
                Some(_) => {}
            }
            if r.is_placed_oea() {
                normal.oea_alt_cnt = normal.oea_alt_cnt.saturating_add(1);
            } else {
                normal.mapped_alt_cnt = normal.mapped_alt_cnt.saturating_add(1);
                let rs = i32::try_from(r.pos().0).unwrap_or(i32::MAX);
                let re = i32::try_from(r.end_pos().0).unwrap_or(i32::MAX);
                normal.mapped_spans.push((rs, re, r.is_rev()));
                normal.mapped_read_ids.push(MappedAltReadId {
                    qname_hash: r.qname_hash(),
                    pos: rs,
                    end_pos: re,
                    flags: r.flags(),
                });
            }
        }
    }

    // Use `score_event_reads` OEA-RC-resolved strand split & MAPQ/margin metrics directly.
    if tumor.variation.cnt > 0 {
        tumor.variation.fwd = i32::try_from(support.alt_fwd)
            .unwrap_or(0)
            .clamp(0, tumor.variation.cnt);
        tumor.variation.rev = tumor.variation.cnt.saturating_sub(tumor.variation.fwd);
        tumor.variation.tile_planted = true;
        tumor.mean_qual = tumor.variation.qmean / f64::from(tumor.variation.cnt);
        tumor.mean_mapq = support.mean_mapq;
        tumor.median_margin = support.median_alt_margin;
    }

    if normal.variation.cnt > 0 {
        if let Some(ns) = normal_as_primary {
            normal.variation.fwd = i32::try_from(ns.alt_fwd)
                .unwrap_or(0)
                .clamp(0, normal.variation.cnt);
            normal.variation.rev = normal.variation.cnt.saturating_sub(normal.variation.fwd);
            normal.mean_mapq = ns.mean_mapq;
            normal.median_margin = ns.median_alt_margin;
        } else {
            normal.mean_mapq = normal.variation.mqmean / f64::from(normal.variation.cnt);
            normal.median_margin = f64::from(LOCAL_SV_MIN_SCORE_MARGIN);
        }
        normal.variation.tile_planted = true;
        normal.mean_qual = normal.variation.qmean / f64::from(normal.variation.cnt);
    }

    (tumor, normal, tumor_ref.variation, normal_ref.variation)
}

#[inline]
fn contig_has_indel_ge_30bp(contig: &AssembledContig) -> bool {
    if contig.ref_anchor_right.0 < contig.ref_anchor_left.0 {
        return false;
    }
    let ref_span_len = (contig
        .ref_anchor_right
        .0
        .saturating_sub(contig.ref_anchor_left.0) as usize)
        .saturating_add(1);
    contig.seq.len().abs_diff(ref_span_len) >= (MIN_LOCAL_SV_INDEL_BP as usize)
}

/// Checks whether mapped primary read `r` carries a `>= 3 bp` zero-mismatch soft-clip overhang
/// anchored at the exact 5' or 3' divergent breakpoint of `event` (`C08-A2`).
fn matches_exact_junction_short_overhang(
    r: &CollectedSvRead,
    event: &AlignedSvEvent,
    score_ref_seq: &[u8],
    score_ref_start: Pos1,
    min_base_q: u8,
) -> bool {
    if r.is_placed_oea() || r.has_internal_indel_or_hard_clip() {
        return false;
    }
    let lead = usize::from(r.lead_soft_clip_bp());
    let trail = usize::from(r.trail_soft_clip_bp());
    let min_clip = DEFAULT_RECOUNT_MIN_CLIP_BP as usize;
    let is_5p = lead >= min_clip && trail == 0;
    let is_3p = trail >= min_clip && lead == 0;
    if !is_5p && !is_3p {
        return false;
    }

    let Some(ev_off) = event
        .pos
        .0
        .checked_sub(score_ref_start.0)
        .and_then(|d| usize::try_from(d).ok())
    else {
        return false;
    };
    let r_len = event.ref_allele.len();
    let a_len = event.alt_allele.len();
    let Some(ref_right_off) = ev_off.checked_add(r_len) else {
        return false;
    };
    if ref_right_off > score_ref_seq.len() {
        return false;
    }
    let tail_len = score_ref_seq.len() - ref_right_off;
    let Some(alt_total_len) = ev_off
        .checked_add(a_len)
        .and_then(|x| x.checked_add(tail_len))
    else {
        return false;
    };
    let alt_base_at = |idx: usize| -> Option<u8> {
        if idx < ev_off {
            score_ref_seq.get(idx).copied()
        } else if idx < ev_off + a_len {
            event.alt_allele.get(idx - ev_off).copied()
        } else {
            let t_off = idx - (ev_off + a_len);
            score_ref_seq
                .get(ref_right_off.checked_add(t_off)?)
                .copied()
        }
    };

    let seq = r.seq();
    let qual = r.qual_slice();
    let has_q = r.has_qual();

    if is_5p {
        if seq.len() < lead.saturating_add(MIN_RECOUNT_BODY_ANCHOR_BP) {
            return false;
        }
        let mut n_shared_5p = 0usize;
        let max_back = ref_right_off.min(ev_off.saturating_add(a_len));
        while n_shared_5p < max_back {
            let Some(&rb) = score_ref_seq.get(ref_right_off - 1 - n_shared_5p) else {
                break;
            };
            let Some(ab) = alt_base_at(ev_off + a_len - 1 - n_shared_5p) else {
                break;
            };
            if !rb.eq_ignore_ascii_case(&ab) {
                break;
            }
            n_shared_5p = n_shared_5p.saturating_add(1);
        }
        let (Ok(r_u32), Ok(sh_u32)) = (u32::try_from(r_len), u32::try_from(n_shared_5p)) else {
            return false;
        };
        let Some(exact_5p_pos1) = event
            .pos
            .0
            .checked_add(r_u32)
            .and_then(|p| p.checked_sub(sh_u32))
        else {
            return false;
        };
        if r.pos().0 != exact_5p_pos1 {
            return false;
        }
        let Some(alt_bp_idx) = ev_off
            .checked_add(a_len)
            .and_then(|p| p.checked_sub(n_shared_5p))
        else {
            return false;
        };
        if alt_bp_idx < lead
            || alt_bp_idx.saturating_add(MIN_RECOUNT_BODY_ANCHOR_BP) > alt_total_len
        {
            return false;
        }
        for k in 0..lead {
            let Some(&qb_raw) = seq.get(k) else {
                return false;
            };
            let qb = qb_raw.to_ascii_uppercase();
            if !matches!(qb, b'A' | b'C' | b'G' | b'T') {
                return false;
            }
            if has_q && qual.phred_at(k).is_none_or(|q| q < min_base_q) {
                return false;
            }
            let Some(ab) = alt_base_at(alt_bp_idx - lead + k) else {
                return false;
            };
            if qb != ab.to_ascii_uppercase() {
                return false;
            }
        }
        let mut body_mm = 0usize;
        for k in 0..MIN_RECOUNT_BODY_ANCHOR_BP {
            let (Some(&qb_raw), Some(ab)) = (seq.get(lead + k), alt_base_at(alt_bp_idx + k)) else {
                return false;
            };
            let qb = qb_raw.to_ascii_uppercase();
            if !matches!(qb, b'A' | b'C' | b'G' | b'T') || qb != ab.to_ascii_uppercase() {
                if k < STRICT_RECOUNT_JUNCTION_BODY_BP {
                    return false;
                }
                body_mm = body_mm.saturating_add(1);
                if body_mm > 1 {
                    return false;
                }
            }
        }
        true
    } else {
        if seq.len() < trail.saturating_add(MIN_RECOUNT_BODY_ANCHOR_BP) {
            return false;
        }
        let max_fwd = (score_ref_seq.len() - ev_off).min(alt_total_len - ev_off);
        let mut n_shared_3p = 0usize;
        while n_shared_3p < max_fwd {
            let Some(&rb) = score_ref_seq.get(ev_off + n_shared_3p) else {
                break;
            };
            let Some(ab) = alt_base_at(ev_off + n_shared_3p) else {
                break;
            };
            if !rb.eq_ignore_ascii_case(&ab) {
                break;
            }
            n_shared_3p = n_shared_3p.saturating_add(1);
        }
        if n_shared_3p == 0 {
            return false;
        }
        let Ok(sh_minus_1) = u32::try_from(n_shared_3p - 1) else {
            return false;
        };
        let Some(exact_3p_end1) = event.pos.0.checked_add(sh_minus_1) else {
            return false;
        };
        if r.end_pos().0 != exact_3p_end1 {
            return false;
        }
        let Some(alt_bp_idx) = ev_off.checked_add(n_shared_3p) else {
            return false;
        };
        if alt_bp_idx < MIN_RECOUNT_BODY_ANCHOR_BP
            || alt_bp_idx.saturating_add(trail) > alt_total_len
        {
            return false;
        }
        let body_end = seq.len() - trail;
        for k in 0..trail {
            let q_idx = body_end + k;
            let Some(&qb_raw) = seq.get(q_idx) else {
                return false;
            };
            let qb = qb_raw.to_ascii_uppercase();
            if !matches!(qb, b'A' | b'C' | b'G' | b'T') {
                return false;
            }
            if has_q && qual.phred_at(q_idx).is_none_or(|q| q < min_base_q) {
                return false;
            }
            let Some(ab) = alt_base_at(alt_bp_idx + k) else {
                return false;
            };
            if qb != ab.to_ascii_uppercase() {
                return false;
            }
        }
        let mut body_mm = 0usize;
        for k in 1..=MIN_RECOUNT_BODY_ANCHOR_BP {
            let (Some(&qb_raw), Some(ab)) = (seq.get(body_end - k), alt_base_at(alt_bp_idx - k))
            else {
                return false;
            };
            let qb = qb_raw.to_ascii_uppercase();
            if !matches!(qb, b'A' | b'C' | b'G' | b'T') || qb != ab.to_ascii_uppercase() {
                if k <= STRICT_RECOUNT_JUNCTION_BODY_BP {
                    return false;
                }
                body_mm = body_mm.saturating_add(1);
                if body_mm > 1 {
                    return false;
                }
            }
        }
        true
    }
}

fn assemble_window_contigs_with_caps(
    asm_ref_seq: &[u8],
    asm_ref_start: Pos1,
    asm_reads: &[AsmRead<'_>],
    tile_max_rl: usize,
    allow_k21_fallback: bool,
    asm_cfg: &SvAssemblerConfig,
) -> Result<(Vec<AssembledContig>, AsmWindowCaps), VardictError> {
    let (mut contigs, mut caps) =
        assemble_local_contigs_with_caps(asm_ref_seq, asm_ref_start, asm_reads, asm_cfg)?;
    let med_rl = median_read_length(asm_reads);
    if med_rl > 0
        && med_rl <= SHORT_READ_K_MAX_MEDIAN_RL
        && tile_max_rl > SHORT_READ_K_MAX_MEDIAN_RL
    {
        let mut seen: BTreeSet<(Pos1, Pos1, Vec<u8>)> = contigs
            .iter()
            .map(|c| (c.ref_anchor_left, c.ref_anchor_right, c.seq.clone()))
            .collect();
        for k_extra in MIXED_RL_EXTRA_K_ORDERS {
            let (extra_contigs, extra_caps) = assemble_local_contigs_at_k_with_caps(
                asm_ref_seq,
                asm_ref_start,
                asm_reads,
                k_extra,
                asm_cfg,
            )?;
            caps.merge(extra_caps);
            for extra in extra_contigs {
                let key = (
                    extra.ref_anchor_left,
                    extra.ref_anchor_right,
                    extra.seq.clone(),
                );
                if seen.contains(&key) {
                    continue;
                }
                if contigs.len() >= asm_cfg.max_candidate_paths {
                    caps.candidate_paths_capped = true;
                    break;
                }
                seen.insert(key);
                contigs.push(extra);
            }
        }
    }
    let any_indel_contig_ge_30bp = contigs.iter().any(contig_has_indel_ge_30bp);
    if !any_indel_contig_ge_30bp && allow_k21_fallback {
        let (k21_contigs, k21_caps) = assemble_local_contigs_at_k_with_caps(
            asm_ref_seq,
            asm_ref_start,
            asm_reads,
            FALLBACK_CLIP_K_ORDER,
            asm_cfg,
        )?;
        caps.merge(k21_caps);
        if contigs.is_empty() {
            contigs = k21_contigs;
        } else if !k21_contigs.is_empty() {
            // Drop scattered equal-length SNV-only `k=31` contigs before merging `k=21` contigs
            // so nearby germline SNVs (`SRR15006409`) never crowd out `k=21` `>= 30 bp` indels,
            // while preserving any `k=31` local inversion or `< 30 bp` small-indel competitor.
            contigs.retain(|c| {
                let Some(off_lo) = c
                    .ref_anchor_left
                    .0
                    .checked_sub(asm_ref_start.0)
                    .and_then(|d| usize::try_from(d).ok())
                else {
                    return true;
                };
                let Some(off_hi_incl) = c
                    .ref_anchor_right
                    .0
                    .checked_sub(asm_ref_start.0)
                    .and_then(|d| usize::try_from(d).ok())
                else {
                    return true;
                };
                off_hi_incl
                    .checked_add(1)
                    .and_then(|end| asm_ref_seq.get(off_lo..end))
                    .is_none_or(|c_ref| !is_ineligible_equal_len_scattered_snps(c_ref, &c.seq))
            });
            let mut seen: BTreeSet<(Pos1, Pos1, Vec<u8>)> = contigs
                .iter()
                .map(|c| (c.ref_anchor_left, c.ref_anchor_right, c.seq.clone()))
                .collect();
            for extra in k21_contigs {
                let key = (
                    extra.ref_anchor_left,
                    extra.ref_anchor_right,
                    extra.seq.clone(),
                );
                if seen.contains(&key) {
                    continue;
                }
                if contigs.len() >= asm_cfg.max_candidate_paths {
                    caps.candidate_paths_capped = true;
                    break;
                }
                seen.insert(key);
                contigs.push(extra);
            }
        }
    }
    Ok((contigs, caps))
}

#[cfg(test)]
fn assemble_window_contigs_ext(
    asm_ref_seq: &[u8],
    asm_ref_start: Pos1,
    asm_reads: &[AsmRead<'_>],
    tile_max_rl: usize,
    allow_k21_fallback: bool,
    asm_cfg: &SvAssemblerConfig,
) -> Result<Vec<AssembledContig>, VardictError> {
    assemble_window_contigs_with_caps(
        asm_ref_seq,
        asm_ref_start,
        asm_reads,
        tile_max_rl,
        allow_k21_fallback,
        asm_cfg,
    )
    .map(|(c, _)| c)
}

#[cfg(test)]
fn assemble_window_contigs(
    asm_ref_seq: &[u8],
    asm_ref_start: Pos1,
    asm_reads: &[AsmRead<'_>],
    tile_max_rl: usize,
    asm_cfg: &SvAssemblerConfig,
) -> Result<Vec<AssembledContig>, VardictError> {
    assemble_window_contigs_ext(
        asm_ref_seq,
        asm_ref_start,
        asm_reads,
        tile_max_rl,
        true,
        asm_cfg,
    )
}

#[inline]
fn min_owned_target_pos(
    owning_range: Option<(Pos1, Pos1)>,
    split_parent_start: Option<Pos1>,
    collector_tile_start: Pos1,
) -> Option<u32> {
    let (ts, _) = owning_range?;
    let os = split_parent_start.unwrap_or(collector_tile_start.min(ts));
    (ts > os).then_some(ts.0)
}

/// Fast `O(L)` pre-filter skipping equal-length all-ACGT contigs whose mismatches against
/// `contig_ref` form `>= 15 bp`-separated (`CLUSTER_SEPARATOR_MATCH_BP`) clusters each having
/// `<= 3` (`MAX_FEW_SNP_EQUAL_LEN_MISMATCHES`) mismatches, while preserving inverted-repeat
/// hairpin inversions (`total_mismatches >= 5`, `core_len >= 8`, `4 * rc_mismatches <= core_len`).
#[inline]
fn is_ineligible_equal_len_scattered_snps(contig_ref: &[u8], contig_seq: &[u8]) -> bool {
    if contig_ref.len() != contig_seq.len() {
        return false;
    }
    let mut cluster_mismatches = 0usize;
    let mut consecutive_matches = 0usize;
    let mut total_mismatches = 0usize;
    let mut first_mm: Option<usize> = None;
    let mut last_mm = 0usize;
    for (idx, (&r, &a)) in contig_ref.iter().zip(contig_seq.iter()).enumerate() {
        let ru = r.to_ascii_uppercase();
        let au = a.to_ascii_uppercase();
        if !matches!(ru, b'A' | b'C' | b'G' | b'T') || !matches!(au, b'A' | b'C' | b'G' | b'T') {
            return false;
        }
        if ru == au {
            consecutive_matches = consecutive_matches.saturating_add(1);
            if consecutive_matches >= CLUSTER_SEPARATOR_MATCH_BP {
                cluster_mismatches = 0;
            }
        } else {
            consecutive_matches = 0;
            cluster_mismatches = cluster_mismatches.saturating_add(1);
            if cluster_mismatches > MAX_FEW_SNP_EQUAL_LEN_MISMATCHES {
                return false;
            }
            total_mismatches = total_mismatches.saturating_add(1);
            if first_mm.is_none() {
                first_mm = Some(idx);
            }
            last_mm = idx;
        }
    }
    if total_mismatches >= 5 {
        if let Some(first) = first_mm {
            let core_len = last_mm.saturating_sub(first).saturating_add(1);
            if core_len >= MIN_ELIGIBLE_INVERSION_LEN_BP as usize {
                if let (Some(ref_core), Some(alt_core)) = (
                    contig_ref.get(first..=last_mm),
                    contig_seq.get(first..=last_mm),
                ) {
                    let mut rc_mismatches = 0usize;
                    for (&r, &a) in ref_core.iter().zip(alt_core.iter().rev()) {
                        if !r.eq_ignore_ascii_case(&crate::util::complement(a)) {
                            rc_mismatches = rc_mismatches.saturating_add(1);
                            if rc_mismatches.saturating_mul(4) > core_len {
                                break;
                            }
                        }
                    }
                    if rc_mismatches.saturating_mul(4) <= core_len {
                        return false;
                    }
                }
            }
        }
    }
    true
}

#[inline]
fn is_small_indel_competitor_event(event: &AlignedSvEvent) -> bool {
    !is_eligible_local_sv_event(event)
        && event.ref_allele.len() != event.alt_allele.len()
        && event.sv_len.unsigned_abs() < MIN_LOCAL_SV_INDEL_BP
}

#[inline]
fn compare_ranked_window_events(
    (key_a, cand_a): &(CanonicalEventKey, WindowEventCandidate),
    (key_b, cand_b): &(CanonicalEventKey, WindowEventCandidate),
) -> std::cmp::Ordering {
    (
        cand_b.best_contig_min_support,
        cand_b.best_contig_has_tumor_unique,
        cand_b.event.score,
        Reverse(cand_b.event.edit_distance),
        Reverse(key_b),
    )
        .cmp(&(
            cand_a.best_contig_min_support,
            cand_a.best_contig_has_tumor_unique,
            cand_a.event.score,
            Reverse(cand_a.event.edit_distance),
            Reverse(key_a),
        ))
}

#[inline]
fn event_conflict_bounds(ev: &AlignedSvEvent) -> (u32, u32) {
    let lo = ev.pos.0;
    let span = ev
        .ref_allele
        .len()
        .saturating_sub(1)
        .max(ev.alt_allele.len().saturating_sub(1));
    let hi = lo.saturating_add(u32::try_from(span).unwrap_or(u32::MAX));
    (lo, hi)
}

#[inline]
fn events_conflict(a: &AlignedSvEvent, b: &AlignedSvEvent) -> bool {
    let (a_lo, a_hi) = event_conflict_bounds(a);
    let (b_lo, b_hi) = event_conflict_bounds(b);
    a_lo <= b_hi.saturating_add(MIN_CIS_EVENT_GAP_BP)
        && b_lo <= a_hi.saturating_add(MIN_CIS_EVENT_GAP_BP)
}

fn select_diversified_window_events(
    mut ranked: Vec<(CanonicalEventKey, WindowEventCandidate)>,
) -> Vec<(CanonicalEventKey, WindowEventCandidate)> {
    if ranked.len() <= MAX_SCORED_EVENTS_PER_WINDOW {
        return ranked;
    }
    let mut reserved_indices: BTreeSet<usize> = BTreeSet::new();
    let mut seen_len_bins: BTreeSet<u32> = BTreeSet::new();
    for (idx, (_, cand)) in ranked.iter().enumerate() {
        let len_bin = cand.event.sv_len.unsigned_abs() / SV_LEN_DIVERSITY_BIN_BP;
        if seen_len_bins.insert(len_bin) {
            reserved_indices.insert(idx);
            if reserved_indices.len() >= MAX_SCORED_EVENTS_PER_WINDOW {
                break;
            }
        }
    }
    if reserved_indices.len() < MAX_SCORED_EVENTS_PER_WINDOW {
        for idx in 0..ranked.len() {
            if reserved_indices.insert(idx)
                && reserved_indices.len() >= MAX_SCORED_EVENTS_PER_WINDOW
            {
                break;
            }
        }
    }
    let mut out = Vec::with_capacity(MAX_SCORED_EVENTS_PER_WINDOW);
    for (idx, item) in ranked.drain(..).enumerate() {
        if reserved_indices.contains(&idx) {
            out.push(item);
        }
    }
    out
}

#[inline]
fn recompute_top_bucket_tiers(
    events: &BTreeMap<CanonicalEventKey, WindowEventCandidate>,
    top_tiers: &mut [(u32, bool); MAX_SCORED_EVENTS_PER_WINDOW],
) -> usize {
    let mut by_bin: BTreeMap<u32, (u32, bool)> = BTreeMap::new();
    for cand in events.values() {
        let bin = cand.event.sv_len.unsigned_abs() / SV_LEN_DIVERSITY_BIN_BP;
        let tier = (
            cand.best_contig_min_support,
            cand.best_contig_has_tumor_unique,
        );
        by_bin
            .entry(bin)
            .and_modify(|cur| {
                if tier > *cur {
                    *cur = tier;
                }
            })
            .or_insert(tier);
    }
    *top_tiers = [(0, false); MAX_SCORED_EVENTS_PER_WINDOW];
    let mut filled = 0usize;
    for tier in by_bin.into_values() {
        if filled < MAX_SCORED_EVENTS_PER_WINDOW {
            if let Some(slot) = top_tiers.get_mut(filled) {
                *slot = tier;
            }
            filled += 1;
            if filled == MAX_SCORED_EVENTS_PER_WINDOW {
                top_tiers.sort_unstable_by(|a, b| b.cmp(a));
            }
        } else if let Some(last) = top_tiers.get_mut(MAX_SCORED_EVENTS_PER_WINDOW - 1) {
            if tier > *last {
                *last = tier;
                top_tiers.sort_unstable_by(|a, b| b.cmp(a));
            }
        }
    }
    filled
}

struct ScoredWindowCandidate {
    key: CanonicalEventKey,
    event: AlignedSvEvent,
    contig_min_support: u32,
    suppress_emit: bool,
    support: HaplotypeSupport,
    read_scores: Vec<Option<(ReadHaplotypeScore, bool)>>,
    recount_indices: Vec<usize>,
    hp_ref: Option<(Vec<u8>, Pos1)>,
}

fn is_unspanned_hp_for_scores(
    event: &AlignedSvEvent,
    ref_seq: &[u8],
    ref_start: Pos1,
    active_ordered: &[&CollectedSvRead],
    read_scores: &[Option<(ReadHaplotypeScore, bool)>],
) -> bool {
    is_unspanned_ref_homopolymer_expansion(
        event,
        ref_seq,
        ref_start,
        active_ordered
            .iter()
            .zip(read_scores.iter())
            .filter_map(|(&r, so)| {
                (!r.is_placed_oea()
                    && matches!(
                        so,
                        Some((sc, _)) if sc.class == ReadSupportClass::Alt
                    ))
                .then_some(r.seq())
            }),
    )
}

// Pairwise-conflict competitive read assignment across co-occurring candidate
// haplotypes (including up to `MAX_SMALL_COMPETITORS_PER_WINDOW` conflicting `< 30 bp`
// indel/complex competitors and suppressed unspanned ref-homopolymer expansions):
// - competes ONLY overlapping/conflicting events (`events_conflict`),
// - NEVER clears `ReadSupportClass::Ref`, and
// - breaks `ev_m == best_m` ties deterministically so each `Alt` read goes
//   exclusively to 1 winner per conflict component ordered by
//   `(alt_margin, contig_min_support, Reverse(edit_distance), event.score, Reverse(canonical_key))`.
fn compete_window_scored_reads(
    window_scored: &mut [ScoredWindowCandidate],
    num_reads: usize,
    min_score_margin: i32,
) -> Vec<bool> {
    let mut claimed_by_strict_alt = vec![false; num_reads];
    for (r_idx, strict_claimed) in claimed_by_strict_alt.iter_mut().enumerate() {
        let mut alt_cands = [0usize; MAX_COMPETITIVE_EVENTS_PER_WINDOW];
        let mut alt_len = 0usize;
        for (c_idx, cand) in window_scored.iter().enumerate() {
            if let Some(Some((sc, _))) = cand.read_scores.get(r_idx) {
                if sc.class == ReadSupportClass::Alt && sc.alt_margin >= min_score_margin {
                    if let Some(slot) = alt_cands.get_mut(alt_len) {
                        *slot = c_idx;
                        alt_len += 1;
                    }
                }
            }
        }
        if alt_len > 0 {
            *strict_claimed = true;
        }
        if alt_len <= 1 {
            continue;
        }
        if let Some(active_slice) = alt_cands.get_mut(..alt_len) {
            active_slice.sort_unstable_by(|&ia, &ib| {
                let (Some(ca), Some(cb)) = (window_scored.get(ia), window_scored.get(ib)) else {
                    return std::cmp::Ordering::Equal;
                };
                let ma = ca
                    .read_scores
                    .get(r_idx)
                    .and_then(Option::as_ref)
                    .map_or(i32::MIN, |(s, _)| s.alt_margin);
                let mb = cb
                    .read_scores
                    .get(r_idx)
                    .and_then(Option::as_ref)
                    .map_or(i32::MIN, |(s, _)| s.alt_margin);
                (
                    mb,
                    cb.contig_min_support,
                    Reverse(cb.event.edit_distance),
                    cb.event.score,
                    Reverse(&cb.key),
                )
                    .cmp(&(
                        ma,
                        ca.contig_min_support,
                        Reverse(ca.event.edit_distance),
                        ca.event.score,
                        Reverse(&ca.key),
                    ))
            });
        }
        let mut kept = [0usize; MAX_COMPETITIVE_EVENTS_PER_WINDOW];
        let mut kept_len = 0usize;
        let mut drop_mask = [false; MAX_COMPETITIVE_EVENTS_PER_WINDOW];
        for pos_idx in 0..alt_len {
            let Some(&c_idx) = alt_cands.get(pos_idx) else {
                continue;
            };
            let mut conflicts_with_winner = false;
            for k_pos in 0..kept_len {
                let Some(&w_idx) = kept.get(k_pos) else {
                    continue;
                };
                if let (Some(cand_c), Some(cand_w)) =
                    (window_scored.get(c_idx), window_scored.get(w_idx))
                {
                    if events_conflict(&cand_c.event, &cand_w.event) {
                        conflicts_with_winner = true;
                        break;
                    }
                }
            }
            if conflicts_with_winner {
                if let Some(d_slot) = drop_mask.get_mut(c_idx) {
                    *d_slot = true;
                }
            } else if let Some(k_slot) = kept.get_mut(kept_len) {
                *k_slot = c_idx;
                kept_len += 1;
            }
        }
        for (c_idx, &should_drop) in drop_mask.iter().enumerate() {
            if should_drop {
                if let Some(cand) = window_scored.get_mut(c_idx) {
                    if let Some(score_opt) = cand.read_scores.get_mut(r_idx) {
                        *score_opt = None;
                    }
                }
            }
        }
    }
    claimed_by_strict_alt
}

#[cfg(test)]
fn discover_candidates(
    ctx: &LocalSvContext,
    reference: &mut Reference,
    chr: &str,
    chr_len: u32,
    tile_bounds: TileDiscoveryBounds,
    is_somatic: bool,
    config: &Config,
) -> Result<
    (
        LocalSvSummary,
        BTreeMap<CanonicalEventKey, DiscoveredCandidate>,
    ),
    VardictError,
> {
    discover_candidates_with_poa(
        ctx,
        reference,
        chr,
        chr_len,
        tile_bounds,
        is_somatic,
        &BTreeMap::new(),
        config,
    )
}

#[expect(
    clippy::too_many_arguments,
    reason = "internal SV discovery entrypoint threads pre-discovered long-read POA candidates to skip redundant short-read DBG scoring"
)]
fn discover_candidates_with_poa(
    ctx: &LocalSvContext,
    reference: &mut Reference,
    chr: &str,
    chr_len: u32,
    tile_bounds: TileDiscoveryBounds,
    is_somatic: bool,
    poa_deduped: &BTreeMap<CanonicalEventKey, DiscoveredCandidate>,
    config: &Config,
) -> Result<
    (
        LocalSvSummary,
        BTreeMap<CanonicalEventKey, DiscoveredCandidate>,
    ),
    VardictError,
> {
    let TileDiscoveryBounds {
        tile_max_rl,
        min_owned_pos,
    } = tile_bounds;
    let mut summary = LocalSvSummary::default();
    let mut deduped: BTreeMap<CanonicalEventKey, DiscoveredCandidate> = BTreeMap::new();

    let min_reads_u32 = config.min_reads.max(1);
    let min_reads_usize = usize::try_from(min_reads_u32).unwrap_or(usize::MAX);
    let eff_min_mapq = effective_min_mapq(config);
    let asm_cfg = SvAssemblerConfig {
        min_edge_support: min_reads_u32.min(DEFAULT_MIN_EDGE_SUPPORT),
        ..DEFAULT_SV_ASSEMBLER_CONFIG
    };
    let base_score_cfg = SvScoreConfig {
        min_alt_reads: min_reads_u32,
        min_mean_mapq: eff_min_mapq,
        min_score_margin: LOCAL_SV_MIN_SCORE_MARGIN,
        ..DEFAULT_SV_SCORE_CONFIG
    };
    let seam_dedup_pad_u32 =
        u32::try_from(MAX_INLINE_DEDUP_SCAN_BP + INLINE_DEDUP_SCAN_PAD_BP + 1).unwrap_or(289);

    for win in ctx.collector.windows().values() {
        summary.windows_visited = summary.windows_visited.saturating_add(1);
        if !is_window_active_for_mode(win, is_somatic, eff_min_mapq, config) {
            continue;
        }
        if window_tripped_sink(&ctx.sink_tracker, win) {
            summary.windows_sunk = summary.windows_sunk.saturating_add(1);
            if let Some(ref tel) = ctx.sv_caps {
                let loc = format!("{chr}:{}-{}", win.core_start().0, win.core_end().0);
                tel.record(SvCapCategory::SinkGuardLocalWindows, 1, Some(&loc));
            }
            continue;
        }

        let (asm_lo, asm_hi, span_clamped) = window_asm_ref_bounds_with_clamp(win, chr_len);
        if let Some(min_owned) = min_owned_pos {
            if asm_hi.saturating_add(seam_dedup_pad_u32) < min_owned {
                continue;
            }
        }
        summary.windows_assembled = summary.windows_assembled.saturating_add(1);
        if span_clamped {
            if let Some(ref tel) = ctx.sv_caps {
                let loc = format!("{chr}:{}-{}", win.core_start().0, win.core_end().0);
                tel.record(SvCapCategory::LocalWindowSpanClampedWindows, 1, Some(&loc));
            }
        }

        let Some((asm_ref_seq, asm_ref_start)) = load_contiguous_reference_span(
            reference,
            chr,
            chr_len,
            asm_lo,
            asm_hi,
            win.capture_start().0,
            win.capture_end().0,
            config,
        )?
        else {
            continue;
        };

        let ordered_reads = win.ordered_reads();
        let mut clipped_sv_reads = 0usize;
        let mut asm_reads: Vec<AsmRead<'_>> = Vec::with_capacity(ordered_reads.len());
        for &r in &ordered_reads {
            if !is_somatic && !r.color().is_tumor() {
                continue;
            }
            if r.is_short_clip_recount_only() {
                continue;
            }
            if r.stratum() == ReadStratum::SvCandidate {
                let ref_span = r.end_pos().0.saturating_sub(r.pos().0).saturating_add(1) as usize;
                if r.is_placed_oea() || ref_span < r.seq().len() {
                    clipped_sv_reads = clipped_sv_reads.saturating_add(1);
                }
            }
            asm_reads.push(AsmRead::new(
                r.seq(),
                r.qual_slice(),
                r.color().is_tumor(),
                r.is_placed_oea(),
            ));
        }
        if asm_reads.is_empty() {
            continue;
        }

        let (contigs, asm_caps) = assemble_window_contigs_with_caps(
            &asm_ref_seq,
            asm_ref_start,
            &asm_reads,
            tile_max_rl,
            clipped_sv_reads >= min_reads_usize,
            &asm_cfg,
        )?;
        let win_loc = ctx
            .sv_caps
            .as_ref()
            .map(|_| format!("{chr}:{}-{}", win.core_start().0, win.core_end().0));
        if let Some(ref tel) = ctx.sv_caps {
            if asm_caps.snp_bubble_dedup_capped {
                tel.record_asm_snp_bubble_dedup_capped_windows(1);
            }
            if asm_caps.any() {
                let loc = win_loc.as_deref();
                if asm_caps.graph_kmers_capped {
                    tel.record(SvCapCategory::AsmGraphKmersCappedWindows, 1, loc);
                }
                if asm_caps.search_truncated {
                    tel.record(SvCapCategory::AsmSearchTruncatedWindows, 1, loc);
                }
                if asm_caps.candidate_paths_capped {
                    tel.record(SvCapCategory::AsmCandidatePathsCappedWindows, 1, loc);
                }
            }
        }
        if contigs.is_empty() {
            continue;
        }

        // Deduplicate multi-k and distant-1bp-SNP witnesses sharing the exact same trimmed
        // `(mid_pos, ref_mid, alt_mid)` residual core before running `align_anchored_contig_to_ref`,
        // retaining the witness with the highest full-contig flank score while aggregating
        // `best_contig_min_support` and `best_contig_has_tumor_unique`.
        let mut core_groups: BTreeMap<TrimmedCoreKey, ContigCoreGroup<'_>> = BTreeMap::new();
        let mut ungrouped_contigs: Vec<(&AssembledContig, &[u8])> = Vec::new();
        for contig in &contigs {
            let Some(off_lo) = contig
                .ref_anchor_left
                .0
                .checked_sub(asm_ref_start.0)
                .and_then(|d| usize::try_from(d).ok())
            else {
                continue;
            };
            let Some(off_hi_incl) = contig
                .ref_anchor_right
                .0
                .checked_sub(asm_ref_start.0)
                .and_then(|d| usize::try_from(d).ok())
            else {
                continue;
            };
            let Some(contig_ref) = off_hi_incl
                .checked_add(1)
                .and_then(|end| asm_ref_seq.get(off_lo..end))
            else {
                continue;
            };
            if is_ineligible_equal_len_scattered_snps(contig_ref, &contig.seq) {
                continue;
            }
            let contig_min_sup = contig.min_edge_support;
            let contig_tu = contig.tumor_support > 0 && contig.normal_support == 0;
            match extract_all_acgt_trimmed_core(asm_ref_start, off_lo, contig_ref, &contig.seq) {
                TrimmedCoreProbe::Wildtype => continue,
                TrimmedCoreProbe::Core(core_key, sub) => {
                    core_groups
                        .entry(core_key)
                        .and_modify(|grp| {
                            grp.best_min_support = grp.best_min_support.max(contig_min_sup);
                            grp.any_tumor_unique |= contig_tu;
                            if sub.total_flank_score > grp.best_sub.total_flank_score {
                                grp.best_sub = sub;
                            }
                        })
                        .or_insert(ContigCoreGroup {
                            best_sub: sub,
                            best_min_support: contig_min_sup,
                            any_tumor_unique: contig_tu,
                        });
                }
                TrimmedCoreProbe::Ungrouped => ungrouped_contigs.push((contig, contig_ref)),
            }
        }

        let mut window_events: BTreeMap<CanonicalEventKey, WindowEventCandidate> = BTreeMap::new();
        let mut small_competitors: BTreeMap<CanonicalEventKey, WindowEventCandidate> =
            BTreeMap::new();
        let mut record_aligned_event =
            |window_events: &mut BTreeMap<CanonicalEventKey, WindowEventCandidate>,
             small_competitors: &mut BTreeMap<CanonicalEventKey, WindowEventCandidate>,
             mut event: AlignedSvEvent,
             score_add: i32,
             contig_min_support: u32,
             contig_has_tumor_unique: bool|
             -> Result<bool, VardictError> {
                event.score = event.score.saturating_add(score_add);
                let is_sv = is_eligible_local_sv_event(&event);
                let target_map = if is_sv {
                    &mut *window_events
                } else if is_small_indel_competitor_event(&event) {
                    &mut *small_competitors
                } else {
                    return Ok(false);
                };
                left_align_event_on_reference(&mut event, reference, chr, chr_len, config)?;
                let key = (
                    event.pos,
                    event.ref_allele.clone(),
                    event.alt_allele.clone(),
                );
                target_map
                    .entry(key)
                    .and_modify(|cur| {
                        cur.best_contig_min_support =
                            cur.best_contig_min_support.max(contig_min_support);
                        cur.best_contig_has_tumor_unique |= contig_has_tumor_unique;
                        if event.score > cur.event.score {
                            cur.event = event.clone();
                        }
                    })
                    .or_insert(WindowEventCandidate {
                        event,
                        best_contig_min_support: contig_min_support,
                        best_contig_has_tumor_unique: contig_has_tumor_unique,
                    });
                Ok(is_sv)
            };

        let mut sorted_groups: Vec<ContigCoreGroup<'_>> = core_groups.into_values().collect();
        sorted_groups.sort_by(|a, b| {
            (b.best_min_support, b.any_tumor_unique).cmp(&(a.best_min_support, a.any_tumor_unique))
        });
        let can_early_stop = ungrouped_contigs.is_empty();
        let mut top_tiers = [(0u32, false); MAX_SCORED_EVENTS_PER_WINDOW];
        let mut filled_buckets = 0usize;
        let mut early_stopped_sv_group = false;

        for grp in sorted_groups {
            if can_early_stop && filled_buckets >= MAX_SCORED_EVENTS_PER_WINDOW {
                let grp_tier = (grp.best_min_support, grp.any_tumor_unique);
                if let Some(&tier_k) = top_tiers.get(MAX_SCORED_EVENTS_PER_WINDOW - 1) {
                    if tier_k > grp_tier {
                        let sub_ref_len = grp
                            .best_sub
                            .anchor_right_incl
                            .0
                            .saturating_sub(grp.best_sub.anchor_left.0)
                            .saturating_add(1) as usize;
                        let sub_alt_len = grp.best_sub.sub_alt.len();
                        let maybe_small = sub_ref_len != sub_alt_len
                            && sub_ref_len.abs_diff(sub_alt_len) < (MIN_LOCAL_SV_INDEL_BP as usize);
                        if !maybe_small {
                            early_stopped_sv_group = true;
                            continue;
                        }
                    }
                }
            }
            if let Some(ev) = crate::sv_align::align_anchored_contig_to_ref_with_caps(
                &asm_ref_seq,
                asm_ref_start,
                grp.best_sub.sub_alt,
                grp.best_sub.anchor_left,
                grp.best_sub.anchor_right_incl,
                &SV_LOCAL_ALIGN_CONFIG,
                ctx.sv_caps.as_deref(),
                win_loc.as_deref(),
            ) {
                let recorded_sv = record_aligned_event(
                    &mut window_events,
                    &mut small_competitors,
                    ev,
                    grp.best_sub.stripped_score,
                    grp.best_min_support,
                    grp.any_tumor_unique,
                )?;
                if recorded_sv
                    && can_early_stop
                    && window_events.len() >= MAX_SCORED_EVENTS_PER_WINDOW
                {
                    filled_buckets = recompute_top_bucket_tiers(&window_events, &mut top_tiers);
                }
            }
        }
        for (contig, contig_ref) in ungrouped_contigs {
            if let Some(ev) = crate::sv_align::align_contig_to_ref_with_caps(
                contig_ref,
                contig.ref_anchor_left,
                &contig.seq,
                &SV_LOCAL_ALIGN_CONFIG,
                ctx.sv_caps.as_deref(),
                win_loc.as_deref(),
            ) {
                let _ = record_aligned_event(
                    &mut window_events,
                    &mut small_competitors,
                    ev,
                    0,
                    contig.min_edge_support,
                    contig.tumor_support > 0 && contig.normal_support == 0,
                )?;
            }
        }

        if !poa_deduped.is_empty() {
            let trf_intervals = config
                .sv_tracks
                .as_deref()
                .and_then(|t| t.trf_intervals_for_chr(chr));
            window_events.retain(|_, w_cand| {
                !poa_deduped
                    .values()
                    .any(|poa_cand| poa_cand_covers_event(poa_cand, &w_cand.event, trf_intervals))
            });
        }
        if window_events.is_empty() {
            continue;
        }

        let mut ranked_events: Vec<(CanonicalEventKey, WindowEventCandidate)> =
            window_events.into_iter().collect();
        if early_stopped_sv_group || ranked_events.len() > MAX_SCORED_EVENTS_PER_WINDOW {
            if let Some(ref tel) = ctx.sv_caps {
                let loc = format!("{chr}:{}-{}", win.core_start().0, win.core_end().0);
                tel.record(SvCapCategory::LocalScoredEventsCappedWindows, 1, Some(&loc));
            }
        }
        ranked_events.sort_by(compare_ranked_window_events);
        let ranked_events = select_diversified_window_events(ranked_events);

        let selected_small_competitors: Vec<(CanonicalEventKey, WindowEventCandidate)> =
            if small_competitors.is_empty() {
                Vec::new()
            } else {
                let mut conflicting: Vec<(CanonicalEventKey, WindowEventCandidate)> =
                    small_competitors
                        .into_iter()
                        .filter(|(_, small_cand)| {
                            ranked_events.iter().any(|(_, sv_cand)| {
                                events_conflict(&small_cand.event, &sv_cand.event)
                            })
                        })
                        .collect();
                conflicting.sort_by(compare_ranked_window_events);
                if conflicting.len() > MAX_SMALL_COMPETITORS_PER_WINDOW {
                    if let Some(ref tel) = ctx.sv_caps {
                        tel.record(
                            SvCapCategory::LocalScoredEventsCappedWindows,
                            1,
                            win_loc.as_deref(),
                        );
                    }
                }
                conflicting.truncate(MAX_SMALL_COMPETITORS_PER_WINDOW);
                conflicting
            };

        let active_ordered: Vec<&CollectedSvRead> = ordered_reads
            .into_iter()
            .filter(|r| is_somatic || r.color().is_tumor())
            .collect();

        let score_reads: Vec<ScoreRead<'_>> = active_ordered
            .iter()
            .map(|r| {
                ScoreRead::new(
                    r.seq(),
                    r.qual_slice(),
                    r.color().is_tumor(),
                    r.is_rev(),
                    r.mapq(),
                )
                .with_placed_oea(r.is_placed_oea(), r.mate_mapq())
                .with_span(r.pos(), r.end_pos())
            })
            .collect();

        let win_max_rl = active_ordered
            .iter()
            .map(|r| r.seq().len())
            .max()
            .unwrap_or(0);
        let win_flank_bp =
            DEFAULT_HAPLOTYPE_FLANK_BP.max(win_max_rl.min(MAX_SHORT_READ_SCORE_FLANK_BP));
        let win_max_dp_cells = win_max_rl
            .min(MAX_SHORT_READ_SCORE_FLANK_BP)
            .saturating_add(1)
            .saturating_mul(crate::sv_score::DEFAULT_MAX_HAPLOTYPE_LEN.saturating_add(1))
            .clamp(
                crate::sv_score::DEFAULT_MAX_SCORE_DP_CELLS,
                crate::sv_score::HARD_MAX_SCORE_DP_CELLS,
            );
        let score_cfg = SvScoreConfig {
            flank_bp: win_flank_bp,
            max_dp_cells: win_max_dp_cells,
            ..base_score_cfg
        };
        let small_score_cfg = SvScoreConfig {
            min_alt_reads: asm_cfg.min_edge_support,
            ..score_cfg
        };
        let mut win_hap_cache = WindowHapScoreCache::default();
        let mut window_scored: Vec<ScoredWindowCandidate> = Vec::new();
        let flank_max_u32 = u32::try_from(MAX_SCORE_FLANK_BP).unwrap_or(8_192);
        for (key, cand, is_small_competitor) in
            ranked_events.into_iter().map(|(k, c)| (k, c, false)).chain(
                selected_small_competitors
                    .into_iter()
                    .map(|(k, c)| (k, c, true)),
            )
        {
            let active_score_cfg = if is_small_competitor {
                &small_score_cfg
            } else {
                &score_cfg
            };
            let contig_min_support = cand.best_contig_min_support;
            let event = cand.event;
            let net_ins = event
                .alt_allele
                .len()
                .saturating_sub(event.ref_allele.len());
            let flank = u32::try_from(
                active_score_cfg
                    .flank_bp
                    .saturating_add(net_ins)
                    .min(MAX_SCORE_FLANK_BP),
            )
            .unwrap_or(flank_max_u32);
            let ev_end = event.pos.0.saturating_add(
                u32::try_from(event.ref_allele.len().saturating_sub(1)).unwrap_or(0),
            );
            let s_lo = event.pos.0.saturating_sub(flank).max(1);
            let s_hi_raw = ev_end.saturating_add(flank);
            let s_hi = if chr_len > 0 {
                s_hi_raw.min(chr_len).max(s_lo)
            } else {
                s_hi_raw
            };
            let Some((score_ref_seq, score_ref_start)) = load_contiguous_reference_span(
                reference,
                chr,
                chr_len,
                s_lo,
                s_hi,
                event.pos.0,
                ev_end,
                config,
            )?
            else {
                continue;
            };

            let Some((support, read_scores)) =
                crate::sv_score::score_event_reads_detailed_cached_with_caps(
                    &score_ref_seq,
                    score_ref_start,
                    &event,
                    &score_reads,
                    active_score_cfg,
                    Some(&mut win_hap_cache),
                    ctx.sv_caps.as_deref(),
                    win_loc.as_deref(),
                )
            else {
                continue;
            };
            if !is_small_competitor {
                summary.events_scored = summary.events_scored.saturating_add(1);
            }

            let eff_min_alt = active_score_cfg.min_alt_reads;
            let has_candidate_reads = support.passes_margin_gate
                || (is_somatic
                    && support.normal_alt_vd >= eff_min_alt
                    && aggregate_normal_only_support(
                        &active_ordered,
                        &read_scores,
                        active_score_cfg,
                    )
                    .passes_margin_gate);
            if has_candidate_reads {
                // Keep unspanned ref-homopolymer expansions in `window_scored` with
                // `suppress_emit = true` so they still compete for overlapping reads
                // against conflicting chimeric bridges (e.g. `chr21:15570061` 626->40).
                let suppress_emit = is_small_competitor
                    || is_unspanned_hp_for_scores(
                        &event,
                        &score_ref_seq,
                        score_ref_start,
                        &active_ordered,
                        &read_scores,
                    );
                let mut recount_indices = Vec::new();
                if !suppress_emit {
                    for (r_idx, (&r, sc_opt)) in
                        active_ordered.iter().zip(read_scores.iter()).enumerate()
                    {
                        if let Some((sc, _)) = sc_opt {
                            if sc.class == ReadSupportClass::Ambiguous
                                && sc.alt_margin >= LOCAL_SV_SHORT_RECOUNT_MIN_MARGIN
                                && matches_exact_junction_short_overhang(
                                    r,
                                    &event,
                                    &score_ref_seq,
                                    score_ref_start,
                                    active_score_cfg.min_base_q,
                                )
                            {
                                recount_indices.push(r_idx);
                            }
                        }
                    }
                }
                let hp_ref = (!suppress_emit
                    && !event.alt_allele.contains(&b'<')
                    && event.alt_allele.len().abs_diff(event.ref_allele.len())
                        >= (MIN_LOCAL_SV_INDEL_BP as usize))
                    .then_some((score_ref_seq, score_ref_start));
                window_scored.push(ScoredWindowCandidate {
                    key,
                    event,
                    contig_min_support,
                    suppress_emit,
                    support,
                    read_scores,
                    recount_indices,
                    hp_ref,
                });
            }
        }

        let tumor_sv_seen = win.discovery_sv_seen(SampleColor::Tumor);
        let tumor_sv_retained = win.discovery_sv_retained_count(SampleColor::Tumor);
        let normal_sv_seen = win.discovery_sv_seen(SampleColor::Normal);
        let normal_sv_retained = win.discovery_sv_retained_count(SampleColor::Normal);
        let wt_downsampled = ctx.collector.window_wt_downsampled(win.window_index());

        if window_scored.len() <= 1 {
            for ScoredWindowCandidate {
                key,
                event,
                suppress_emit,
                mut support,
                mut read_scores,
                recount_indices,
                hp_ref,
                ..
            } in window_scored
            {
                if suppress_emit {
                    continue;
                }
                let (strict_dedup_opt, tumor_confirmed, confirmed_normal_opt) =
                    if config.unique_mode_alignment_enabled {
                        let mut strict_dedup = read_scores.clone();
                        dedup_paired_mates_in_read_scores(&active_ordered, &mut strict_dedup);
                        let strict_sup =
                            aggregate_haplotype_support(&score_reads, &strict_dedup, &score_cfg);
                        let strict_norm_opt = if is_somatic
                            && strict_sup.normal_alt_vd >= LOCAL_SV_RECOUNT_MIN_HIGH_MARGIN_READS
                        {
                            Some(aggregate_normal_only_support(
                                &active_ordered,
                                &strict_dedup,
                                &score_cfg,
                            ))
                        } else {
                            None
                        };
                        if !strict_sup.passes_margin_gate
                            && !strict_norm_opt
                                .as_ref()
                                .is_some_and(|ns| ns.passes_margin_gate)
                        {
                            continue;
                        }
                        let t_conf = strict_sup.passes_margin_gate
                            && strict_sup.alt_vd >= LOCAL_SV_RECOUNT_MIN_HIGH_MARGIN_READS;
                        let n_conf = strict_norm_opt
                            .as_ref()
                            .filter(|ns| {
                                ns.passes_margin_gate
                                    && strict_sup.normal_alt_vd
                                        >= LOCAL_SV_RECOUNT_MIN_HIGH_MARGIN_READS
                            })
                            .map(|ns| ns.median_alt_margin);
                        (Some((strict_dedup, strict_sup)), t_conf, n_conf)
                    } else {
                        let t_conf = support.passes_margin_gate
                            && support.alt_vd >= LOCAL_SV_RECOUNT_MIN_HIGH_MARGIN_READS;
                        let n_conf = if is_somatic
                            && support.normal_alt_vd >= LOCAL_SV_RECOUNT_MIN_HIGH_MARGIN_READS
                        {
                            let ns = aggregate_normal_only_support(
                                &active_ordered,
                                &read_scores,
                                &score_cfg,
                            );
                            ns.passes_margin_gate.then_some(ns.median_alt_margin)
                        } else {
                            None
                        };
                        (None, t_conf, n_conf)
                    };
                let mut any_recounted = false;
                if (tumor_confirmed || confirmed_normal_opt.is_some())
                    && !recount_indices.is_empty()
                {
                    for r_idx in recount_indices {
                        let Some(&r) = active_ordered.get(r_idx) else {
                            continue;
                        };
                        let ok_color = (r.color().is_tumor() && tumor_confirmed)
                            || (r.color().is_normal() && confirmed_normal_opt.is_some());
                        if !ok_color {
                            continue;
                        };
                        if let Some(Some((ref mut sc, _))) = read_scores.get_mut(r_idx) {
                            if sc.class == ReadSupportClass::Ambiguous {
                                sc.class = ReadSupportClass::Alt;
                                any_recounted = true;
                            }
                        }
                    }
                }
                if let Some((strict_dedup, strict_sup)) = strict_dedup_opt {
                    if any_recounted {
                        dedup_paired_mates_in_read_scores(&active_ordered, &mut read_scores);
                        support =
                            aggregate_haplotype_support(&score_reads, &read_scores, &score_cfg);
                        if strict_sup.passes_margin_gate {
                            support.passes_margin_gate = true;
                            support.median_alt_margin =
                                support.median_alt_margin.max(strict_sup.median_alt_margin);
                        }
                    } else {
                        read_scores = strict_dedup;
                        support = strict_sup;
                    }
                    if let Some((ref hp_ref_seq, hp_ref_start)) = hp_ref {
                        if is_unspanned_hp_for_scores(
                            &event,
                            hp_ref_seq,
                            hp_ref_start,
                            &active_ordered,
                            &read_scores,
                        ) {
                            continue;
                        }
                    }
                } else if any_recounted {
                    let prev_passes = support.passes_margin_gate;
                    let prev_med = support.median_alt_margin;
                    support = aggregate_haplotype_support(&score_reads, &read_scores, &score_cfg);
                    if prev_passes {
                        support.passes_margin_gate = true;
                        support.median_alt_margin = support.median_alt_margin.max(prev_med);
                    }
                }
                let (tumor_accum, mut normal_accum, tumor_ref_var, normal_ref_var) =
                    build_sample_alt_accums(
                        &event,
                        &active_ordered,
                        &read_scores,
                        &support,
                        &score_cfg,
                        is_somatic,
                        config,
                    );
                if let Some(conf_norm_med) = confirmed_normal_opt {
                    normal_accum.median_margin = normal_accum.median_margin.max(conf_norm_med);
                }
                let cand = DiscoveredCandidate {
                    event,
                    support,
                    tumor_accum,
                    normal_accum,
                    tumor_ref_var,
                    normal_ref_var,
                    tumor_sv_seen,
                    tumor_sv_retained,
                    normal_sv_seen,
                    normal_sv_retained,
                    wt_downsampled,
                    from_long_read_poa: false,
                    poa_cluster_anchor_pos: None,
                    poa_ref_window: None,
                };
                deduped
                    .entry(key)
                    .and_modify(|existing| {
                        if cand.strength_key() > existing.strength_key() {
                            *existing = cand.clone();
                        }
                    })
                    .or_insert(cand);
            }
        } else {
            let claimed_by_strict_alt = compete_window_scored_reads(
                &mut window_scored,
                active_ordered.len(),
                score_cfg.min_score_margin,
            );

            // Evaluate strict `>= 12`-margin confirmation per candidate BEFORE short-overhang recounting.
            type CachedReadScores = Vec<Option<(ReadHaplotypeScore, bool)>>;
            type StrictConfirmation = (
                HaplotypeSupport,
                bool,
                Option<f64>,
                bool,
                Option<CachedReadScores>,
            );
            let mut strict_confirmations: Vec<StrictConfirmation> =
                Vec::with_capacity(window_scored.len());
            let mut recount_by_read: Vec<Vec<usize>> = Vec::new();
            let mut any_confirmed_has_recount = false;
            for (c_idx, cand) in window_scored.iter().enumerate() {
                if cand.suppress_emit {
                    strict_confirmations.push((
                        HaplotypeSupport::default(),
                        false,
                        None,
                        false,
                        None,
                    ));
                    continue;
                }
                let cached_dedup = if config.unique_mode_alignment_enabled {
                    let mut dedup_scores = cand.read_scores.clone();
                    dedup_paired_mates_in_read_scores(&active_ordered, &mut dedup_scores);
                    Some(dedup_scores)
                } else {
                    None
                };
                let eff_scores = cached_dedup.as_deref().unwrap_or(&cand.read_scores);
                let sup = aggregate_haplotype_support(&score_reads, eff_scores, &score_cfg);
                let norm_sup_opt =
                    if is_somatic && sup.normal_alt_vd >= LOCAL_SV_RECOUNT_MIN_HIGH_MARGIN_READS {
                        Some(aggregate_normal_only_support(
                            &active_ordered,
                            eff_scores,
                            &score_cfg,
                        ))
                    } else {
                        None
                    };
                let passes_after = sup.passes_margin_gate
                    || norm_sup_opt
                        .as_ref()
                        .is_some_and(|ns| ns.passes_margin_gate);
                let tumor_conf =
                    sup.passes_margin_gate && sup.alt_vd >= LOCAL_SV_RECOUNT_MIN_HIGH_MARGIN_READS;
                let norm_conf_med = norm_sup_opt
                    .as_ref()
                    .filter(|ns| {
                        ns.passes_margin_gate
                            && sup.normal_alt_vd >= LOCAL_SV_RECOUNT_MIN_HIGH_MARGIN_READS
                    })
                    .map(|ns| ns.median_alt_margin);
                if passes_after
                    && (tumor_conf || norm_conf_med.is_some())
                    && !cand.recount_indices.is_empty()
                {
                    if recount_by_read.is_empty() {
                        recount_by_read.resize(active_ordered.len(), Vec::new());
                    }
                    for &r_idx in &cand.recount_indices {
                        if claimed_by_strict_alt.get(r_idx).copied().unwrap_or(true) {
                            continue;
                        }
                        let Some(&r) = active_ordered.get(r_idx) else {
                            continue;
                        };
                        let ok_color = (r.color().is_tumor() && tumor_conf)
                            || (r.color().is_normal() && norm_conf_med.is_some());
                        if ok_color {
                            if let Some(bucket) = recount_by_read.get_mut(r_idx) {
                                bucket.push(c_idx);
                                any_confirmed_has_recount = true;
                            }
                        }
                    }
                }
                strict_confirmations.push((
                    sup,
                    tumor_conf,
                    norm_conf_med,
                    passes_after,
                    cached_dedup,
                ));
            }

            if any_confirmed_has_recount {
                for (r_idx, mut cand_list) in recount_by_read.into_iter().enumerate() {
                    if cand_list.is_empty() {
                        continue;
                    }
                    if cand_list.len() > 1 {
                        cand_list.sort_unstable_by(|&ia, &ib| {
                            let (Some(ca), Some(cb)) =
                                (window_scored.get(ia), window_scored.get(ib))
                            else {
                                return std::cmp::Ordering::Equal;
                            };
                            let ma = ca
                                .read_scores
                                .get(r_idx)
                                .and_then(Option::as_ref)
                                .map_or(i32::MIN, |(s, _)| s.alt_margin);
                            let mb = cb
                                .read_scores
                                .get(r_idx)
                                .and_then(Option::as_ref)
                                .map_or(i32::MIN, |(s, _)| s.alt_margin);
                            (
                                mb,
                                cb.contig_min_support,
                                Reverse(cb.event.edit_distance),
                                cb.event.score,
                                Reverse(&cb.key),
                            )
                                .cmp(&(
                                    ma,
                                    ca.contig_min_support,
                                    Reverse(ca.event.edit_distance),
                                    ca.event.score,
                                    Reverse(&ca.key),
                                ))
                        });
                    }
                    let mut winners = [0usize; MAX_COMPETITIVE_EVENTS_PER_WINDOW];
                    let mut winners_len = 0usize;
                    for &c_idx in &cand_list {
                        let mut conflicts = false;
                        for &w_idx in winners.get(..winners_len).unwrap_or(&[]) {
                            if let (Some(cand_c), Some(cand_w)) =
                                (window_scored.get(c_idx), window_scored.get(w_idx))
                            {
                                if events_conflict(&cand_c.event, &cand_w.event) {
                                    conflicts = true;
                                    break;
                                }
                            }
                        }
                        if !conflicts {
                            if let Some(slot) = winners.get_mut(winners_len) {
                                *slot = c_idx;
                                winners_len += 1;
                            }
                            if let Some(cand) = window_scored.get_mut(c_idx) {
                                if let Some(Some((ref mut sc, _))) = cand.read_scores.get_mut(r_idx)
                                {
                                    if sc.class == ReadSupportClass::Ambiguous {
                                        sc.class = ReadSupportClass::Alt;
                                    }
                                }
                            }
                        }
                    }
                }
            }

            for (
                ScoredWindowCandidate {
                    key,
                    event,
                    suppress_emit,
                    mut read_scores,
                    hp_ref,
                    ..
                },
                (strict_sup, _, norm_conf_med, passes_after, cached_dedup),
            ) in window_scored.into_iter().zip(strict_confirmations)
            {
                if suppress_emit || !passes_after {
                    continue;
                }
                if config.unique_mode_alignment_enabled {
                    if any_confirmed_has_recount {
                        dedup_paired_mates_in_read_scores(&active_ordered, &mut read_scores);
                    } else if let Some(dedup_scores) = cached_dedup {
                        read_scores = dedup_scores;
                    }
                }
                if let Some((ref hp_ref_seq, hp_ref_start)) = hp_ref {
                    if is_unspanned_hp_for_scores(
                        &event,
                        hp_ref_seq,
                        hp_ref_start,
                        &active_ordered,
                        &read_scores,
                    ) {
                        continue;
                    }
                }
                let mut support = if any_confirmed_has_recount {
                    let mut rec_sup =
                        aggregate_haplotype_support(&score_reads, &read_scores, &score_cfg);
                    if strict_sup.passes_margin_gate {
                        rec_sup.passes_margin_gate = true;
                        rec_sup.median_alt_margin =
                            rec_sup.median_alt_margin.max(strict_sup.median_alt_margin);
                    }
                    rec_sup
                } else {
                    strict_sup
                };
                if strict_sup.passes_margin_gate {
                    support.passes_margin_gate = true;
                }
                let (tumor_accum, mut normal_accum, tumor_ref_var, normal_ref_var) =
                    build_sample_alt_accums(
                        &event,
                        &active_ordered,
                        &read_scores,
                        &support,
                        &score_cfg,
                        is_somatic,
                        config,
                    );
                if let Some(conf_med) = norm_conf_med {
                    normal_accum.median_margin = normal_accum.median_margin.max(conf_med);
                }
                let cand = DiscoveredCandidate {
                    event,
                    support,
                    tumor_accum,
                    normal_accum,
                    tumor_ref_var,
                    normal_ref_var,
                    tumor_sv_seen,
                    tumor_sv_retained,
                    normal_sv_seen,
                    normal_sv_retained,
                    wt_downsampled,
                    from_long_read_poa: false,
                    poa_cluster_anchor_pos: None,
                    poa_ref_window: None,
                };
                deduped
                    .entry(key)
                    .and_modify(|existing| {
                        if cand.strength_key() > existing.strength_key() {
                            *existing = cand.clone();
                        }
                    })
                    .or_insert(cand);
            }
        }
    }

    Ok((summary, deduped))
}

#[inline]
fn tile_owns_local_sv_pos(
    owning_range: Option<(Pos1, Pos1)>,
    split_parent_start: Option<Pos1>,
    owner_start: Pos1,
    owner_end: Pos1,
    target_pos: i32,
    pre_anchored_dup: bool,
) -> bool {
    let (lo, hi) = owning_range.unwrap_or((owner_start, owner_end));
    let lo_i32 = i32::try_from(lo.0).unwrap_or(i32::MAX);
    let hi_i32 = i32::try_from(hi.0).unwrap_or(i32::MAX);
    if target_pos >= lo_i32 && target_pos <= hi_i32 {
        return true;
    }
    pre_anchored_dup
        && target_pos >= 1
        && Some(target_pos) == lo_i32.checked_sub(1)
        && split_parent_start.is_none_or(|ps| lo <= ps)
}

#[inline]
fn estimate_locus_dp(
    existing_raw_cov: Option<i32>,
    alt_accum: &SampleAltAccum,
    scored_ref_rd: u32,
    target_pos: i32,
    sv_downsampled: bool,
) -> i32 {
    let alt_cnt = alt_accum.variation.cnt.max(0);
    let scored_dp = alt_cnt.saturating_add(i32::try_from(scored_ref_rd).unwrap_or(i32::MAX));
    match existing_raw_cov {
        Some(raw_cov) if raw_cov > 0 && !sv_downsampled => {
            let (self_tot, _, _) = alt_accum.self_mapped_at(target_pos);
            let clamped_self = self_tot.clamp(0, raw_cov);
            raw_cov
                .saturating_sub(clamped_self)
                .saturating_add(alt_cnt)
                .max(alt_cnt)
        }
        _ => scored_dp.max(alt_cnt),
    }
}

fn resolve_plant_spec(
    event: &AlignedSvEvent,
    reference: &mut Reference,
    chr: &str,
    chr_len: u32,
    config: &Config,
) -> Result<Option<PlantSpec>, VardictError> {
    let Ok(pos_i32) = i32::try_from(event.pos.0) else {
        return Ok(None);
    };
    if pos_i32 < 1 || event.ref_allele.is_empty() || event.alt_allele.is_empty() {
        return Ok(None);
    }

    let sv_min_cap = i32::try_from(config.sv_min_len)
        .unwrap_or(i32::MAX)
        .min(MAX_EXPLICIT_SV_SEQ_BP);

    if !config.reference.is_empty() {
        let ref_span_i32 = i32::try_from(event.ref_allele.len()).unwrap_or(1);
        let lo_u = u32::try_from(pos_i32.saturating_sub(PLANT_ANCHOR_FLANK_BP).max(1)).unwrap_or(1);
        let hi_u = u32::try_from(
            pos_i32
                .saturating_add(ref_span_i32)
                .saturating_add(PLANT_ANCHOR_FLANK_BP)
                .max(1),
        )
        .unwrap_or(u32::MAX);
        let _ = ensure_overhang_reference_loaded(chr, lo_u, hi_u, chr_len, config, reference)?;
    }

    match event.kind {
        SvEventKind::Deletion
            if event.ref_allele.len() == 1
                && event.alt_allele.as_slice() == b"<DEL>"
                && event.sv_len < 0 =>
        {
            let del_len = event.sv_len.saturating_neg();
            if del_len <= 0 {
                return Ok(None);
            }
            let Some(target_pos) = pos_i32.checked_add(1) else {
                return Ok(None);
            };
            if !config.reference.is_empty() {
                let end_pos_i32 = target_pos.saturating_add(del_len.saturating_sub(1));
                let end_lo =
                    u32::try_from(end_pos_i32.saturating_sub(PLANT_ANCHOR_FLANK_BP).max(1))
                        .unwrap_or(1);
                let end_hi =
                    u32::try_from(end_pos_i32.saturating_add(PLANT_ANCHOR_FLANK_BP).max(1))
                        .unwrap_or(u32::MAX);
                let _ = ensure_overhang_reference_loaded(
                    chr, end_lo, end_hi, chr_len, config, reference,
                )?;
            }
            Ok(Some(PlantSpec {
                target_pos,
                is_insertion: false,
                desc_key: format!("-{del_len}"),
                sv_tag: "DEL",
                pre_anchored_dup: false,
            }))
        }
        SvEventKind::Insertion
            if event.ref_allele.len() == 1
                && event.alt_allele.as_slice() == b"<INS>"
                && event.sv_len > 0 =>
        {
            let ins_len = event.sv_len;
            Ok(Some(PlantSpec {
                target_pos: pos_i32,
                is_insertion: true,
                desc_key: format!("+<ins{ins_len}>"),
                sv_tag: "INS",
                pre_anchored_dup: false,
            }))
        }
        SvEventKind::Deletion
            if event.ref_allele.len() > 1
                && event.alt_allele.len() == 1
                && event.ref_allele.first() == event.alt_allele.first() =>
        {
            let Ok(del_len) = i32::try_from(event.ref_allele.len() - 1) else {
                return Ok(None);
            };
            let Some(target_pos) = pos_i32.checked_add(1) else {
                return Ok(None);
            };
            Ok(Some(PlantSpec {
                target_pos,
                is_insertion: false,
                desc_key: format!("-{del_len}"),
                sv_tag: "DEL",
                pre_anchored_dup: false,
            }))
        }
        SvEventKind::Insertion
            if event.ref_allele.len() == 1
                && event.alt_allele.len() > 1
                && event.ref_allele.first() == event.alt_allele.first() =>
        {
            let Some(ins_seq) = event.alt_allele.get(1..) else {
                return Ok(None);
            };
            let Ok(ins_len) = i32::try_from(ins_seq.len()) else {
                return Ok(None);
            };
            let is_symbolic = ins_len >= sv_min_cap;
            let desc_key = if !is_symbolic {
                let Ok(ins_str) = std::str::from_utf8(ins_seq) else {
                    return Ok(None);
                };
                format!("+{ins_str}")
            } else {
                format!("+<ins{ins_len}>")
            };
            Ok(Some(PlantSpec {
                target_pos: pos_i32,
                is_insertion: true,
                desc_key,
                sv_tag: "INS",
                pre_anchored_dup: false,
            }))
        }
        SvEventKind::TandemDuplication
            if event.ref_allele.len() == 1
                && event.alt_allele.len() > 1
                && event.ref_allele.first() == event.alt_allele.first() =>
        {
            let Some(dup_seq) = event.alt_allele.get(1..) else {
                return Ok(None);
            };
            let Ok(dup_len) = i32::try_from(dup_seq.len()) else {
                return Ok(None);
            };
            let is_symbolic = dup_len >= sv_min_cap;
            let (desc_key, pre_anchored_dup) = if !is_symbolic {
                let Ok(dup_str) = std::str::from_utf8(dup_seq) else {
                    return Ok(None);
                };
                (format!("+{dup_str}"), false)
            } else if config.compat.canonical_sv_vcf_anchoring
                || config.compat.standard_dup_symbolic_alt
                || config.compat.sv_respect_min_len
            {
                (
                    format!("+<dup{}>", dup_len - SV_SYMBOLIC_FLANK_OFFSET_BP),
                    config.compat.canonical_sv_vcf_anchoring,
                )
            } else {
                (
                    format!("+<dup{}>", (dup_len - SV_SYMBOLIC_FLANK_OFFSET_BP).max(0)),
                    false,
                )
            };
            Ok(Some(PlantSpec {
                target_pos: pos_i32,
                is_insertion: true,
                desc_key,
                sv_tag: "DUP",
                pre_anchored_dup,
            }))
        }
        SvEventKind::Inversion => {
            let inv_len = event.sv_len;
            if inv_len <= 0 {
                return Ok(None);
            }
            let is_symbolic = inv_len >= sv_min_cap || !config.compat.sv_respect_min_len;
            let desc_key = if !is_symbolic {
                let Ok(alt_str) = std::str::from_utf8(&event.alt_allele) else {
                    return Ok(None);
                };
                format!("-{inv_len}^{alt_str}")
            } else if config.compat.canonical_sv_vcf_anchoring || config.compat.sv_respect_min_len {
                format!("-{inv_len}<inv{}>", inv_len - SV_SYMBOLIC_FLANK_OFFSET_BP)
            } else {
                format!(
                    "-{inv_len}<inv{}>",
                    (inv_len - SV_SYMBOLIC_FLANK_OFFSET_BP).max(0)
                )
            };
            Ok(Some(PlantSpec {
                target_pos: pos_i32,
                is_insertion: false,
                desc_key,
                sv_tag: "INV",
                pre_anchored_dup: false,
            }))
        }
        _ => {
            let Ok(ref_len) = i32::try_from(event.ref_allele.len()) else {
                return Ok(None);
            };
            let Ok(alt_len) = i32::try_from(event.alt_allele.len()) else {
                return Ok(None);
            };
            if ref_len < sv_min_cap && alt_len < sv_min_cap {
                let Ok(alt_str) = std::str::from_utf8(&event.alt_allele) else {
                    return Ok(None);
                };
                Ok(Some(PlantSpec {
                    target_pos: pos_i32,
                    is_insertion: false,
                    desc_key: format!("-{ref_len}^{alt_str}"),
                    sv_tag: if alt_len >= ref_len { "INS" } else { "DEL" },
                    pre_anchored_dup: false,
                }))
            } else if alt_len >= ref_len {
                let net_ins = alt_len.saturating_sub(ref_len);
                if net_ins >= sv_min_cap {
                    Ok(Some(PlantSpec {
                        target_pos: pos_i32,
                        is_insertion: true,
                        desc_key: format!("+<ins{net_ins}>"),
                        sv_tag: "INS",
                        pre_anchored_dup: false,
                    }))
                } else if ref_len < sv_min_cap && alt_len < MAX_EXPLICIT_SV_SEQ_BP {
                    let Ok(alt_str) = std::str::from_utf8(&event.alt_allele) else {
                        return Ok(None);
                    };
                    Ok(Some(PlantSpec {
                        target_pos: pos_i32,
                        is_insertion: false,
                        desc_key: format!("-{ref_len}^{alt_str}"),
                        sv_tag: "INS",
                        pre_anchored_dup: false,
                    }))
                } else {
                    Ok(None)
                }
            } else {
                let net_del = ref_len.saturating_sub(alt_len);
                if net_del >= sv_min_cap {
                    let target_pos = if event.ref_allele.first() == event.alt_allele.first() {
                        pos_i32.saturating_add(1)
                    } else {
                        pos_i32
                    };
                    Ok(Some(PlantSpec {
                        target_pos,
                        is_insertion: false,
                        desc_key: format!("-{net_del}"),
                        sv_tag: "DEL",
                        pre_anchored_dup: false,
                    }))
                } else {
                    Ok(None)
                }
            }
        }
    }
}

/// Canonicalizes a raw `(pos1, raw_ref, raw_alt)` allele tuple on `reference` into
/// `(canonical_pos1, ref_upper, alt_upper)` for inline `VariationData` collision checks.
fn canonicalize_on_loaded_reference(
    pos1: u32,
    raw_ref: &[u8],
    raw_alt: &[u8],
    do_left_align: bool,
    reference: &Reference,
    chr: &str,
    chr_len: u32,
) -> Option<CanonicalEventKey> {
    canonicalize_alleles_with_prev_base(pos1, raw_ref, raw_alt, do_left_align, chr_len, |prev| {
        Ok(reference.get_base(chr, prev))
    })
    .ok()
    .flatten()
}

fn read_ref_bytes(reference: &Reference, chr: &str, lo: i32, hi: i32) -> Option<Vec<u8>> {
    if lo < 1 || hi < lo {
        return None;
    }
    let lo_u = u32::try_from(lo).ok()?;
    let hi_u = u32::try_from(hi).ok()?;
    let len = usize::try_from(hi_u - lo_u).ok()?.checked_add(1)?;
    let mut out = Vec::with_capacity(len);
    for p in lo_u..=hi_u {
        let b = reference.get_base(chr, p)?;
        out.push(b.to_ascii_uppercase());
    }
    Some(out)
}

/// Searches `var_data` near `spec.target_pos` for an existing inline CIGAR or realigned allele
/// representing the same canonical `(event.pos, event.ref_allele, event.alt_allele)`.
///
/// Returns `(existing_pos, is_insertion, existing_desc, existing_cnt)` for the highest-count match.
#[expect(
    clippy::too_many_arguments,
    reason = "inline deduplication lookup needs variant data, event, spec, reference context, config, and near-shift policy"
)]
fn find_existing_inline_match(
    var_data: &VariationData,
    event: &AlignedSvEvent,
    spec: &PlantSpec,
    reference: &Reference,
    chr: &str,
    chr_len: u32,
    config: &Config,
    allow_near_shift: bool,
) -> Option<(i32, bool, String, i32)> {
    let target_key = (
        event.pos,
        event.ref_allele.as_slice(),
        event.alt_allele.as_slice(),
    );

    if spec.is_insertion {
        if let Some(v) = var_data
            .insertion_variants
            .get(&spec.target_pos)
            .and_then(|vm| vm.map.get(&spec.desc_key))
        {
            if v.cnt > 0 {
                return Some((spec.target_pos, true, spec.desc_key.clone(), v.cnt));
            }
        }
    } else if let Some(v) = var_data
        .non_insertion_variants
        .get(&spec.target_pos)
        .and_then(|vm| vm.map.get(&spec.desc_key))
    {
        if v.cnt > 0 {
            return Some((spec.target_pos, false, spec.desc_key.clone(), v.cnt));
        }
    }

    let do_left_align = canonical_left_align_enabled(config);
    let scan_radius = i32::try_from(event.sv_len.unsigned_abs())
        .unwrap_or(MAX_INLINE_DEDUP_SCAN_BP)
        .min(MAX_INLINE_DEDUP_SCAN_BP)
        .saturating_add(INLINE_DEDUP_SCAN_PAD_BP);
    let scan_lo = spec.target_pos.saturating_sub(scan_radius).max(1);
    let scan_hi = spec.target_pos.saturating_add(scan_radius);
    let mut best: Option<(i32, bool, String, i32)> = None;

    for pos in scan_lo..=scan_hi {
        let Ok(pos_u32) = u32::try_from(pos) else {
            continue;
        };
        if let Some(vm) = var_data.insertion_variants.get(&pos) {
            for (desc, var) in vm.map.iter() {
                if var.cnt <= 0 || desc.contains('<') || desc.contains('&') || desc.contains('#') {
                    continue;
                }
                let Some(ins_body) = desc.strip_prefix('+') else {
                    continue;
                };
                if ins_body.is_empty() {
                    continue;
                }
                let Some(anchor_b) = reference
                    .get_base(chr, pos_u32)
                    .and_then(normalize_fasta_anchor_byte)
                else {
                    continue;
                };
                let mut raw_alt = Vec::with_capacity(1 + ins_body.len());
                raw_alt.push(anchor_b);
                raw_alt.extend(ins_body.bytes().map(|b| b.to_ascii_uppercase()));
                if let Some((cp, cr, ca)) = canonicalize_on_loaded_reference(
                    pos_u32,
                    &[anchor_b],
                    &raw_alt,
                    do_left_align,
                    reference,
                    chr,
                    chr_len,
                ) {
                    if (cp, cr.as_slice(), ca.as_slice()) == target_key
                        && best.as_ref().is_none_or(|b| var.cnt > b.3)
                    {
                        best = Some((pos, true, desc.to_string(), var.cnt));
                    }
                }
            }
        }

        if let Some(vm) = var_data.non_insertion_variants.get(&pos) {
            for (desc, var) in vm.map.iter() {
                if var.cnt <= 0
                    || desc == "SV"
                    || desc == "I"
                    || desc.contains('<')
                    || desc.contains('&')
                    || desc.contains('#')
                {
                    continue;
                }
                let Some(rest) = desc.strip_prefix('-') else {
                    continue;
                };
                let n_digits = rest.bytes().take_while(u8::is_ascii_digit).count();
                if n_digits == 0 {
                    continue;
                }
                let Some(Ok(d_len)) = rest.get(..n_digits).map(str::parse::<i32>) else {
                    continue;
                };
                if d_len <= 0 || d_len > MAX_EXPLICIT_SV_SEQ_BP {
                    continue;
                }
                let tail = rest.get(n_digits..).unwrap_or("");
                if tail.is_empty() {
                    if pos <= 1 {
                        continue;
                    }
                    let anchor_i32 = pos - 1;
                    let Ok(anchor_u32) = u32::try_from(anchor_i32) else {
                        continue;
                    };
                    let Some(raw_ref) =
                        read_ref_bytes(reference, chr, anchor_i32, pos.saturating_add(d_len - 1))
                    else {
                        continue;
                    };
                    let Some(&anchor_b) = raw_ref.first() else {
                        continue;
                    };
                    if let Some((cp, cr, ca)) = canonicalize_on_loaded_reference(
                        anchor_u32,
                        &raw_ref,
                        &[anchor_b],
                        do_left_align,
                        reference,
                        chr,
                        chr_len,
                    ) {
                        if (cp, cr.as_slice(), ca.as_slice()) == target_key
                            && best.as_ref().is_none_or(|b| var.cnt > b.3)
                        {
                            best = Some((pos, false, desc.to_string(), var.cnt));
                        }
                    }
                } else if let Some(caret_seq) = tail.strip_prefix('^') {
                    if caret_seq.is_empty()
                        || !caret_seq.bytes().all(|b| {
                            matches!(b.to_ascii_uppercase(), b'A' | b'C' | b'G' | b'T' | b'N')
                        })
                    {
                        continue;
                    }
                    let Some(raw_ref) =
                        read_ref_bytes(reference, chr, pos, pos.saturating_add(d_len - 1))
                    else {
                        continue;
                    };
                    if let Some((cp, cr, ca)) = canonicalize_on_loaded_reference(
                        pos_u32,
                        &raw_ref,
                        caret_seq.as_bytes(),
                        do_left_align,
                        reference,
                        chr,
                        chr_len,
                    ) {
                        if (cp, cr.as_slice(), ca.as_slice()) == target_key
                            && best.as_ref().is_none_or(|b| var.cnt > b.3)
                        {
                            best = Some((pos, false, desc.to_string(), var.cnt));
                        }
                    }
                }
            }
        }
    }

    if best.is_some() {
        return best;
    }

    if allow_near_shift
        && event.sv_len.unsigned_abs() >= MIN_LOCAL_SV_INDEL_BP
        && !spec.desc_key.contains('<')
    {
        const NEAR_SHIFT_RADIUS_BP: i32 = 32;
        const NEAR_SHIFT_LEN_TOL_BP: usize = 2;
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
        let ref_end = event.ref_allele.len().saturating_sub(cs);
        let alt_end = event.alt_allele.len().saturating_sub(cs);
        if let (Some(ev_net_ref), Some(ev_net_alt)) = (
            event.ref_allele.get(cp..ref_end),
            event.alt_allele.get(cp..alt_end),
        ) {
            if ev_net_ref.len() != ev_net_alt.len() {
                let ev_is_net_ins = ev_net_alt.len() > ev_net_ref.len();
                let ev_net_len = ev_net_alt.len().abs_diff(ev_net_ref.len());
                let ev_payload = if ev_is_net_ins {
                    ev_net_alt
                } else {
                    ev_net_ref
                };
                let near_lo = spec.target_pos.saturating_sub(NEAR_SHIFT_RADIUS_BP).max(1);
                let near_hi = spec.target_pos.saturating_add(NEAR_SHIFT_RADIUS_BP);
                for pos in near_lo..=near_hi {
                    if ev_is_net_ins {
                        if let Some(vm) = var_data.insertion_variants.get(&pos) {
                            for (desc, var) in vm.map.iter() {
                                if var.cnt <= 0
                                    || desc.contains('<')
                                    || desc.contains('&')
                                    || desc.contains('#')
                                {
                                    continue;
                                }
                                let Some(ins_body) = desc.strip_prefix('+') else {
                                    continue;
                                };
                                if ins_body.len().abs_diff(ev_net_len) <= NEAR_SHIFT_LEN_TOL_BP
                                    && payload_kmer_jaccard_ge_half(ev_payload, ins_body.as_bytes())
                                    && best.as_ref().is_none_or(|b| var.cnt > b.3)
                                {
                                    best = Some((pos, true, desc.to_string(), var.cnt));
                                }
                            }
                        }
                    } else if let Some(vm) = var_data.non_insertion_variants.get(&pos) {
                        for (desc, var) in vm.map.iter() {
                            if var.cnt <= 0
                                || desc == "SV"
                                || desc == "I"
                                || desc.contains('<')
                                || desc.contains('&')
                                || desc.contains('#')
                            {
                                continue;
                            }
                            let Some(rest) = desc.strip_prefix('-') else {
                                continue;
                            };
                            let n_digits = rest.bytes().take_while(u8::is_ascii_digit).count();
                            if n_digits == 0 {
                                continue;
                            }
                            let Some(Ok(d_len)) = rest.get(..n_digits).map(str::parse::<i32>)
                            else {
                                continue;
                            };
                            if d_len <= 0 || d_len > MAX_EXPLICIT_SV_SEQ_BP {
                                continue;
                            }
                            let tail = rest.get(n_digits..).unwrap_or("");
                            let cand_len_opt = if tail.is_empty() {
                                usize::try_from(d_len).ok()
                            } else if let Some(caret_seq) = tail.strip_prefix('^') {
                                usize::try_from(d_len)
                                    .ok()
                                    .filter(|&dl| dl > caret_seq.len())
                                    .map(|dl| dl - caret_seq.len())
                            } else {
                                None
                            };
                            if let Some(cand_net_len) = cand_len_opt {
                                if cand_net_len.abs_diff(ev_net_len) <= NEAR_SHIFT_LEN_TOL_BP {
                                    if let Some(raw_ref) = read_ref_bytes(
                                        reference,
                                        chr,
                                        pos,
                                        pos.saturating_add(d_len - 1),
                                    ) {
                                        if payload_kmer_jaccard_ge_half(ev_payload, &raw_ref)
                                            && best.as_ref().is_none_or(|b| var.cnt > b.3)
                                        {
                                            best = Some((pos, false, desc.to_string(), var.cnt));
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    best
}

fn scale_variation(src: &Variation, target_cnt: i32) -> Variation {
    let mut scaled = src.clone();
    let old_cnt = src.cnt;
    if target_cnt == old_cnt || target_cnt <= 0 || old_cnt <= 0 {
        return scaled;
    }
    scaled.invalidate_exact_moments();
    let ratio = f64::from(target_cnt) / f64::from(old_cnt);
    scaled.cnt = target_cnt;
    scaled.fwd = ((f64::from(scaled.fwd) * ratio).round() as i32).clamp(0, target_cnt);
    scaled.rev = target_cnt.saturating_sub(scaled.fwd);
    scaled.hicnt = ((f64::from(scaled.hicnt) * ratio).round() as i32).clamp(0, target_cnt);
    scaled.locnt = target_cnt.saturating_sub(scaled.hicnt);
    scaled.pmean *= ratio;
    scaled.qmean *= ratio;
    scaled.mqmean *= ratio;
    scaled.nm *= ratio;
    if target_cnt <= 1 {
        scaled.p_m2 = 0.0;
        scaled.q_m2 = 0.0;
    } else {
        scaled.p_m2 *= ratio;
        scaled.q_m2 *= ratio;
    }
    let cap_u32 = u32::try_from(target_cnt).unwrap_or(0);
    scaled.f1r2 = ((f64::from(scaled.f1r2) * ratio).round() as u32).min(cap_u32);
    scaled.f2r1 =
        ((f64::from(scaled.f2r1) * ratio).round() as u32).min(cap_u32.saturating_sub(scaled.f1r2));
    scaled.duplex_cnt = ((f64::from(scaled.duplex_cnt) * ratio).round() as u32).min(cap_u32);
    scaled.hp1 = ((f64::from(scaled.hp1) * ratio).round() as u32).min(cap_u32);
    scaled.hp2 =
        ((f64::from(scaled.hp2) * ratio).round() as u32).min(cap_u32.saturating_sub(scaled.hp1));
    if ratio < 1.0 {
        scaled.ps.scale_sub(1.0 - ratio);
    } else {
        scaled.ps.scale_add(ratio - 1.0);
    }
    scaled.meth_cnt = ((scaled.meth_cnt as f64) * ratio).round() as u64;
    scaled.meth_prob_sum = (((scaled.meth_prob_sum as f64) * ratio).round() as u64)
        .min(scaled.meth_cnt.saturating_mul(255));
    scaled
}

/// Computes the VarDict tandem-duplication partial-span observability factor (`(diff35 - 1) / R`,
/// matching `realign.rs:3258-3282` / `VariationRealigner.java:921`) for a verified local explicit
/// tandem duplication (`30 <= L < 0.75 * R`, `ins_seq == ref[pos+1..=pos+L]`, and 5'+3' junction
/// or bidirectional strand symmetry; `C08-A1`).
#[expect(
    clippy::too_many_arguments,
    reason = "internal observability-factor helper verifies exact reference tandem copy and tile read-length bounds"
)]
fn compute_tandem_dup_observability_factor(
    event: &AlignedSvEvent,
    accum: &SampleAltAccum,
    from_long_read_poa: bool,
    tile_max_rl: usize,
    reference: &mut Reference,
    chr: &str,
    chr_len: u32,
    config: &Config,
) -> Result<Option<f64>, VardictError> {
    if from_long_read_poa || tile_max_rl == 0 || tile_max_rl > MAX_READ_LEN_BP {
        return Ok(None);
    }
    if !matches!(
        event.kind,
        SvEventKind::TandemDuplication | SvEventKind::Insertion
    ) || event.ref_allele.len() != 1
        || event.alt_allele.len() <= 1
    {
        return Ok(None);
    }
    if !event
        .ref_allele
        .first()
        .zip(event.alt_allele.first())
        .is_some_and(|(r, a)| r.eq_ignore_ascii_case(a))
    {
        return Ok(None);
    }
    let Some(ins_seq) = event.alt_allele.get(1..) else {
        return Ok(None);
    };
    if ins_seq.contains(&b'<') {
        return Ok(None);
    }
    let dup_len = ins_seq.len();
    let max_rl_f = tile_max_rl as f64;
    if dup_len < (MIN_LOCAL_SV_INDEL_BP as usize)
        || (dup_len as f64) >= max_rl_f * TANDEM_DUP_OBS_MAX_RL_RATIO
    {
        return Ok(None);
    }
    if accum.variation.cnt < LOCAL_SV_DEFAULT_MIN_VD {
        return Ok(None);
    }

    let (Ok(p_i32), Ok(l_i32), Ok(l_u32)) = (
        i32::try_from(event.pos.0),
        i32::try_from(dup_len),
        u32::try_from(dup_len),
    ) else {
        return Ok(None);
    };
    if !config.reference.is_empty() {
        let req_lo = event.pos.0.saturating_sub(l_u32).max(1);
        let req_hi = event
            .pos
            .0
            .saturating_add(l_u32.saturating_mul(2))
            .saturating_add(4);
        let _ = ensure_overhang_reference_loaded(chr, req_lo, req_hi, chr_len, config, reference)?;
    }

    let Some(copy_start) = p_i32.checked_add(1) else {
        return Ok(None);
    };
    let Some(copy_end) = p_i32.checked_add(l_i32) else {
        return Ok(None);
    };
    let Some(ref_copy) = read_ref_bytes(reference, chr, copy_start, copy_end) else {
        return Ok(None);
    };
    if !slices_eq_ci(ins_seq, &ref_copy) {
        return Ok(None);
    }

    // Require either 5'+3' junction read symmetry (both `5'S`-anchored reads near `p + 1` and
    // `3'S`-anchored reads near `p + L`) OR bidirectional strand confirmation (`fwd > 0 && rev > 0`,
    // covering amplicon tandem duplications where one primer sits inside the second copy),
    // preventing single-strand one-sided PCR chimeras from ever receiving observability boosting.
    let mut has_5p_span = false;
    let mut has_3p_span = false;
    for &(rs, re, _) in &accum.mapped_spans {
        if rs >= copy_start.saturating_sub(4) && rs <= copy_start.saturating_add(4) {
            has_5p_span = true;
        }
        if re >= copy_end.saturating_sub(4) && re <= copy_end.saturating_add(l_i32.min(16)) {
            has_3p_span = true;
        }
    }
    let bidir_strand = accum.variation.fwd > 0 && accum.variation.rev > 0;
    if !(bidir_strand || (has_5p_span && has_3p_span)) {
        return Ok(None);
    }

    // Replicate `realign.rs:3258-3282` (`first3 - first5` from `find_mm3_compact` / `find_mm5_compact`):
    // `mh3` counts 3' cyclic microhomology bases where `ref[p + 1 + k] == ref[p + 1 + L + k]`.
    let mut mh3 = 0usize;
    while mh3 < dup_len {
        let Some(pos_a) = event
            .pos
            .0
            .checked_add(1)
            .and_then(|x| x.checked_add(u32::try_from(mh3).unwrap_or(0)))
        else {
            break;
        };
        let Some(pos_b) = pos_a.checked_add(l_u32) else {
            break;
        };
        let (Some(ba), Some(bb)) = (
            reference.get_base(chr, pos_a),
            reference.get_base(chr, pos_b),
        ) else {
            break;
        };
        if !ba.eq_ignore_ascii_case(&bb) {
            break;
        }
        mh3 = mh3.saturating_add(1);
    }
    let mut mh5 = 0usize;
    while mh5 < dup_len {
        let Ok(off_u32) = u32::try_from(mh5) else {
            break;
        };
        let Some(up_pos) = event.pos.0.checked_sub(off_u32) else {
            break;
        };
        if up_pos == 0 {
            break;
        }
        let (Some(&ib), Some(rb)) = (
            ins_seq.get(dup_len - 1 - mh5),
            reference.get_base(chr, up_pos),
        ) else {
            break;
        };
        if !ib.eq_ignore_ascii_case(&rb) {
            break;
        }
        mh5 = mh5.saturating_add(1);
    }

    let raw_diff35 = dup_len.saturating_add(mh3).saturating_add(mh5);
    let eff_diff35 = if (raw_diff35 as f64) < max_rl_f * TANDEM_DUP_OBS_MAX_RL_RATIO {
        raw_diff35
    } else {
        dup_len
    };
    if eff_diff35 <= 3 {
        return Ok(None);
    }
    let factor = ((eff_diff35 - 1) as f64) / max_rl_f;
    if factor > 0.0 && factor < TANDEM_DUP_OBS_MAX_RL_RATIO {
        Ok(Some(factor))
    } else {
        Ok(None)
    }
}

#[inline]
fn preview_adj_ref_factor_cnt(var: &Variation, factor: f64, max_dp_cap: i32) -> i32 {
    if var.cnt <= 0 || factor <= 0.0 {
        return var.cnt;
    }
    let mut preview = var.clone();
    crate::variations::util::adj_ref_factor(&mut preview, -factor);
    let cap = max_dp_cap.max(var.cnt);
    preview.cnt.clamp(var.cnt, cap)
}

/// Extrapolates `accum` by `sv_seen / sv_retained` (capped at `raw_existing_cov`) when a window's
/// `SV` reservoir retained `>= MIN_SV_RETAINED_FOR_EVICTION_SCALE` (`64`) reads and evicted overflow.
fn scale_accum_for_window_eviction(
    accum: &SampleAltAccum,
    raw_cov_opt: Option<i32>,
    sv_seen: u64,
    sv_retained: usize,
) -> (SampleAltAccum, bool) {
    let was_downsampled = sv_seen > (sv_retained as u64);
    if !was_downsampled || accum.variation.cnt <= 0 {
        return (accum.clone(), false);
    }
    let Some(raw_cov) = raw_cov_opt.filter(|&c| c > 0) else {
        return (accum.clone(), true);
    };
    if sv_retained < MIN_SV_RETAINED_FOR_EVICTION_SCALE {
        return (accum.clone(), true);
    }
    let old_cnt = accum.variation.cnt;
    let raw_factor = (sv_seen as f64) / (sv_retained as f64);
    let cap_cnt = raw_cov.max(old_cnt);
    let target_cnt = ((f64::from(old_cnt) * raw_factor).round() as i64)
        .clamp(i64::from(old_cnt), i64::from(cap_cnt)) as i32;
    if target_cnt <= old_cnt {
        return (accum.clone(), false);
    }
    let eff_ratio = f64::from(target_cnt) / f64::from(old_cnt);
    let mut scaled = accum.clone();
    scaled.variation = scale_variation(&accum.variation, target_cnt);
    scaled.mapped_alt_cnt =
        ((f64::from(accum.mapped_alt_cnt) * eff_ratio).round() as i32).clamp(0, target_cnt);
    scaled.oea_alt_cnt = target_cnt.saturating_sub(scaled.mapped_alt_cnt);
    scaled.self_eviction_scale = eff_ratio;
    (scaled, false)
}

fn subtract_self_ref_at_pos(
    var_data: &mut VariationData,
    pos: i32,
    ref_base_opt: Option<u8>,
    sub_tot: i32,
    sub_fwd: i32,
    alt_hp: (u32, u32),
) {
    if sub_tot <= 0 {
        return;
    }
    let Some(rb) = ref_base_opt else {
        return;
    };
    let key_buf = [rb.to_ascii_uppercase()];
    let Ok(ref_key) = std::str::from_utf8(&key_buf) else {
        return;
    };
    let Some(vm) = var_data.non_insertion_variants.get_mut(&pos) else {
        return;
    };
    let mut remove_empty = false;
    if let Some(rv) = vm.map.get_mut(ref_key) {
        let old_cnt = rv.cnt.max(1);
        let new_cnt = rv.cnt.saturating_sub(sub_tot).max(0);
        if new_cnt == 0 {
            remove_empty = true;
        } else {
            rv.invalidate_exact_moments();
            let ratio = f64::from(new_cnt) / f64::from(old_cnt);
            rv.cnt = new_cnt;
            rv.fwd = rv.fwd.saturating_sub(sub_fwd).clamp(0, new_cnt);
            rv.rev = new_cnt.saturating_sub(rv.fwd);
            rv.hicnt = rv.hicnt.min(new_cnt);
            rv.locnt = new_cnt.saturating_sub(rv.hicnt);
            rv.pmean *= ratio;
            rv.qmean *= ratio;
            rv.mqmean *= ratio;
            rv.nm *= ratio;
            rv.p_m2 *= ratio;
            rv.q_m2 *= ratio;
            let cap_u32 = u32::try_from(new_cnt).unwrap_or(0);
            rv.f1r2 = ((f64::from(rv.f1r2) * ratio).round() as u32).min(cap_u32);
            rv.f2r1 =
                ((f64::from(rv.f2r1) * ratio).round() as u32).min(cap_u32.saturating_sub(rv.f1r2));
            rv.duplex_cnt = ((f64::from(rv.duplex_cnt) * ratio).round() as u32).min(cap_u32);
            let alt_hp_tot = alt_hp.0.saturating_add(alt_hp.1);
            if alt_hp_tot > 0 {
                let sub_u32 = u32::try_from(sub_tot).unwrap_or(0);
                let sub_hp1 = ((f64::from(sub_u32) * (f64::from(alt_hp.0) / f64::from(alt_hp_tot)))
                    .round() as u32)
                    .min(sub_u32);
                let sub_hp2 = sub_u32.saturating_sub(sub_hp1);
                rv.hp1 = rv.hp1.saturating_sub(sub_hp1);
                rv.hp2 = rv.hp2.saturating_sub(sub_hp2);
            }
            if rv.hp1.saturating_add(rv.hp2) > cap_u32 {
                let hp_tot = f64::from(rv.hp1.saturating_add(rv.hp2));
                rv.hp1 =
                    ((f64::from(rv.hp1) * f64::from(cap_u32) / hp_tot).round() as u32).min(cap_u32);
                rv.hp2 = rv.hp2.min(cap_u32.saturating_sub(rv.hp1));
            }
            rv.ps.scale_sub(1.0 - ratio);
            rv.meth_cnt = ((rv.meth_cnt as f64) * ratio).round() as u64;
            rv.meth_prob_sum = (((rv.meth_prob_sum as f64) * ratio).round() as u64)
                .min(rv.meth_cnt.saturating_mul(255));
        }
    }
    if remove_empty {
        vm.map.shift_remove(ref_key);
    }
}

fn synthetic_ref_variation_from_count(rd: i32, config: &Config) -> Variation {
    let mut rv = Variation::new();
    rv.reset_counts_compat(config.compat.reconcile_strand_and_hq_sums);
    let rd_pos = rd.max(0);
    let fwd = (rd_pos / 2) + (rd_pos % 2);
    let rev = rd_pos - fwd;
    let q = MISSING_QUAL_DEFAULT_PHRED.max(config.base_qual + DEFAULT_SYNTHETIC_REF_QUAL_PAD);
    rv.cnt = rd_pos;
    rv.fwd = fwd;
    rv.rev = rev;
    rv.hicnt = rd_pos;
    rv.locnt = 0;
    rv.pmean = DEFAULT_SYNTHETIC_REF_POS * f64::from(rd_pos);
    rv.qmean = q * f64::from(rd_pos);
    rv.mqmean = DEFAULT_SYNTHETIC_REF_MAPQ * f64::from(rd_pos);
    rv.pstd = rd_pos >= 2;
    rv.qstd = rd_pos >= 2;
    rv
}

fn seed_fallback_wildtype_ref_with_accum(
    var_data: &mut VariationData,
    pos: i32,
    scored_ref_rd: u32,
    ref_var_opt: Option<&Variation>,
    reference: &Reference,
    chr: &str,
    config: &Config,
) {
    let rd = i32::try_from(scored_ref_rd).unwrap_or(i32::MAX);
    if rd <= 0 || pos < 1 {
        return;
    }
    let Some(raw_b) = u32::try_from(pos)
        .ok()
        .and_then(|pu| reference.get_base(chr, pu))
    else {
        return;
    };
    let key_buf = [raw_b.to_ascii_uppercase()];
    let Ok(ref_key) = std::str::from_utf8(&key_buf) else {
        return;
    };
    let has_ref = var_data
        .non_insertion_variants
        .get(&pos)
        .is_some_and(|vm| vm.map.contains_key(ref_key));
    let mut eff_rd = rd;
    if !has_ref {
        let rv = match ref_var_opt.filter(|v| v.cnt > 0) {
            Some(real_rv) => {
                eff_rd = eff_rd.max(real_rv.cnt);
                real_rv.clone()
            }
            None => synthetic_ref_variation_from_count(rd, config),
        };
        let slot = get_variation(&mut var_data.non_insertion_variants, pos, ref_key);
        *slot = rv;
    }
    let cov_slot = var_data.ref_coverage.entry(pos).or_insert(0);
    *cov_slot = (*cov_slot).max(eff_rd);
}

#[cfg(test)]
fn seed_fallback_wildtype_ref(
    var_data: &mut VariationData,
    pos: i32,
    scored_ref_rd: u32,
    reference: &Reference,
    chr: &str,
    config: &Config,
) {
    seed_fallback_wildtype_ref_with_accum(
        var_data,
        pos,
        scored_ref_rd,
        None,
        reference,
        chr,
        config,
    );
}

fn existing_non_ref_alt_cnt_at(
    var_data: &VariationData,
    pos: i32,
    ref_base_opt: Option<u8>,
) -> (i32, i32) {
    let ref_upper = ref_base_opt.map(|b| b.to_ascii_uppercase());
    let mut sum_cnt = 0i32;
    let mut max_vd = 0i32;
    if let Some(vm) = var_data.insertion_variants.get(&pos) {
        for (_, v) in vm.map.iter() {
            if v.cnt > 0 {
                sum_cnt = sum_cnt.saturating_add(v.cnt);
                max_vd = max_vd.max(v.cnt);
            }
        }
    }
    if let Some(vm) = var_data.non_insertion_variants.get(&pos) {
        for (desc, v) in vm.map.iter() {
            if v.cnt <= 0 || desc == "SV" || desc == "I" {
                continue;
            }
            if desc.len() == 1 && desc.as_bytes().first().copied() == ref_upper {
                continue;
            }
            sum_cnt = sum_cnt.saturating_add(v.cnt);
            max_vd = max_vd.max(v.cnt);
        }
    }
    (sum_cnt, max_vd)
}

fn remove_variant_from_variation_data(
    var_data: &mut VariationData,
    pos: i32,
    is_insertion: bool,
    desc: &str,
    decrement_cov: bool,
) {
    let removed = if is_insertion {
        var_data
            .insertion_variants
            .get_mut(&pos)
            .and_then(|vm| vm.map.shift_remove(desc))
    } else {
        var_data
            .non_insertion_variants
            .get_mut(&pos)
            .and_then(|vm| vm.map.shift_remove(desc))
    };
    if decrement_cov && !is_insertion {
        if let Some(rem_v) = removed {
            if let Some(cov_slot) = var_data.ref_coverage.get_mut(&pos) {
                let mut floor_cnt = 0i32;
                if let Some(vm) = var_data.non_insertion_variants.get(&pos) {
                    for (k, v) in vm.map.iter() {
                        if k != "SV" && k != "I" && v.cnt > 0 {
                            floor_cnt = floor_cnt.saturating_add(v.cnt);
                        }
                    }
                }
                if let Some(vm) = var_data.insertion_variants.get(&pos) {
                    for (_, v) in vm.map.iter() {
                        if v.cnt > 0 {
                            floor_cnt = floor_cnt.saturating_add(v.cnt);
                        }
                    }
                }
                *cov_slot = cov_slot.saturating_sub(rem_v.cnt.max(0)).max(floor_cnt);
            }
        }
    }
}

/// Moves a same-position inline allele under `new_desc` without altering `ref_coverage` or `REF`.
/// If `new_desc` already exists at `pos`, retains whichever entry has the higher `cnt`.
fn rekey_same_pos_variation(
    var_data: &mut VariationData,
    pos: i32,
    old_is_insertion: bool,
    old_desc: &str,
    new_is_insertion: bool,
    new_desc: &str,
) -> bool {
    let removed = if old_is_insertion {
        var_data
            .insertion_variants
            .get_mut(&pos)
            .and_then(|vm| vm.map.shift_remove(old_desc))
    } else {
        var_data
            .non_insertion_variants
            .get_mut(&pos)
            .and_then(|vm| vm.map.shift_remove(old_desc))
    };
    let Some(entry) = removed else {
        return false;
    };
    let dst_map = if new_is_insertion {
        var_data
            .insertion_variants
            .get_or_put_with(pos, VariationMap::new)
    } else {
        var_data
            .non_insertion_variants
            .get_or_put_with(pos, VariationMap::new)
    };
    if let Some(existing) = dst_map.map.get_mut(new_desc) {
        if entry.cnt > existing.cnt {
            *existing = entry;
        }
    } else {
        dst_map.map.insert(new_desc.to_string(), entry);
    }
    true
}

#[inline]
fn is_small_non_sv_var_entry(is_insertion: bool, desc: &str, v: &Variation) -> bool {
    if v.tile_planted || desc.contains('<') {
        return false;
    }
    if is_insertion {
        parse_var_data_ins_len(desc).is_none_or(|(l, _)| l < MIN_LOCAL_SV_INDEL_BP)
    } else {
        parse_var_data_del_len(desc).is_none_or(|l| l < MIN_LOCAL_SV_INDEL_BP)
    }
}

fn has_co_located_small_non_sv_at(
    var_data: &VariationData,
    pos: i32,
    ref_base_opt: Option<u8>,
    plant_is_ins: bool,
    plant_desc: &str,
    min_reads_i32: i32,
) -> bool {
    let Some(ref_upper) = ref_base_opt.map(|b| b.to_ascii_uppercase()) else {
        return false;
    };
    if let Some(vm) = var_data.non_insertion_variants.get(&pos) {
        for (desc, v) in vm.map.iter() {
            if v.cnt < min_reads_i32 || desc == "SV" || desc == "I" {
                continue;
            }
            if !plant_is_ins && desc == plant_desc {
                continue;
            }
            if desc.len() == 1 && desc.as_bytes().first().copied() == Some(ref_upper) {
                continue;
            }
            if is_small_non_sv_var_entry(false, desc, v) {
                return true;
            }
        }
    }
    if let Some(vm) = var_data.insertion_variants.get(&pos) {
        for (desc, v) in vm.map.iter() {
            if v.cnt < min_reads_i32 {
                continue;
            }
            if plant_is_ins && desc == plant_desc {
                continue;
            }
            if is_small_non_sv_var_entry(true, desc, v) {
                return true;
            }
        }
    }
    false
}

fn has_higher_vd_co_located_non_sv_at(
    var_data: &VariationData,
    pos: i32,
    ref_base_opt: Option<u8>,
    plant_is_ins: bool,
    plant_desc: &str,
    alt_cnt: i32,
) -> bool {
    let ref_upper = ref_base_opt.map(|b| b.to_ascii_uppercase());
    if let Some(vm) = var_data.non_insertion_variants.get(&pos) {
        for (desc, v) in vm.map.iter() {
            if v.cnt <= alt_cnt || desc == "SV" || desc == "I" {
                continue;
            }
            if !plant_is_ins && desc == plant_desc {
                continue;
            }
            if desc.len() == 1 && desc.as_bytes().first().copied() == ref_upper {
                continue;
            }
            if is_small_non_sv_var_entry(false, desc, v) {
                return true;
            }
        }
    }
    if let Some(vm) = var_data.insertion_variants.get(&pos) {
        for (desc, v) in vm.map.iter() {
            if v.cnt <= alt_cnt {
                continue;
            }
            if plant_is_ins && desc == plant_desc {
                continue;
            }
            if is_small_non_sv_var_entry(true, desc, v) {
                return true;
            }
        }
    }
    false
}

#[inline]
pub(crate) fn plant_desc_has_orthogonal_sv_bucket(plant_is_ins: bool, plant_desc: &str) -> bool {
    if plant_desc.contains('<') {
        return true;
    }
    if plant_is_ins {
        return plant_desc.strip_prefix('+').is_some_and(|s| {
            !s.contains('&') && !s.contains('#') && s.len() >= crate::EXPLICIT_SV_BUCKET_MIN_LEN_BP
        });
    }
    let Some(rest) = plant_desc.strip_prefix('-') else {
        return false;
    };
    let n_digits = rest.bytes().take_while(u8::is_ascii_digit).count();
    if n_digits == 0 {
        return false;
    }
    let Some(del_len) = rest.get(..n_digits).and_then(|s| s.parse::<usize>().ok()) else {
        return false;
    };
    let tail = rest.get(n_digits..).unwrap_or("");
    if tail.is_empty() {
        del_len >= crate::EXPLICIT_SV_BUCKET_MIN_LEN_BP
    } else if let Some(caret) = tail.strip_prefix('^') {
        del_len.abs_diff(caret.len()) >= crate::EXPLICIT_SV_BUCKET_MIN_LEN_BP
    } else {
        false
    }
}

#[expect(
    clippy::too_many_arguments,
    reason = "internal planting helper coordinates target VariationData, canonical event, spec, accumulators, options, tracker, and reference"
)]
fn plant_into_variation_data_ext(
    var_data: &mut VariationData,
    event: &AlignedSvEvent,
    spec: &PlantSpec,
    accum: &SampleAltAccum,
    scored_ref_rd: u32,
    ref_var_opt: Option<&Variation>,
    opts: PlantOptions,
    mut pos_tracker: Option<&mut PlantPosTracker>,
    reference: &Reference,
    chr: &str,
    chr_len: u32,
    config: &Config,
) -> bool {
    let mode = opts.mode;
    let alt_cnt = accum.variation.cnt;
    if alt_cnt <= 0 {
        return false;
    }

    let (plant_pos, plant_is_ins, plant_desc, prior_cnt, removed_same_pos_prior) = match mode {
        PlantMode::AutoInlineScan => {
            let existing_match = find_existing_inline_match(
                var_data, event, spec, reference, chr, chr_len, config, true,
            );
            if let Some((_, _, _, existing_cnt)) = existing_match.as_ref() {
                if *existing_cnt >= alt_cnt {
                    return false;
                }
            }
            match existing_match {
                Some((ep, eins, edesc, ecnt)) => (ep, eins, edesc, ecnt.max(0), 0),
                None => (
                    spec.target_pos,
                    spec.is_insertion,
                    spec.desc_key.clone(),
                    0,
                    0,
                ),
            }
        }
        PlantMode::PinnedToSpec
        | PlantMode::PinnedWithRemovedSamePosPrior(_)
        | PlantMode::LongReadPoaPinned => {
            let removed_prior = match mode {
                PlantMode::PinnedWithRemovedSamePosPrior(p) => p.max(0),
                _ => 0,
            };
            let exact_cnt = if spec.is_insertion {
                var_data
                    .insertion_variants
                    .get(&spec.target_pos)
                    .and_then(|vm| vm.map.get(&spec.desc_key))
                    .map_or(0, |v| v.cnt.max(0))
            } else {
                var_data
                    .non_insertion_variants
                    .get(&spec.target_pos)
                    .and_then(|vm| vm.map.get(&spec.desc_key))
                    .map_or(0, |v| v.cnt.max(0))
            };
            if exact_cnt >= alt_cnt {
                return false;
            }
            (
                spec.target_pos,
                spec.is_insertion,
                spec.desc_key.clone(),
                exact_cnt,
                removed_prior,
            )
        }
    };

    let net_new = alt_cnt.saturating_sub(prior_cnt);
    if net_new <= 0 {
        return false;
    }

    let raw_existing_cov = var_data.ref_coverage.get(&plant_pos).copied().unwrap_or(0);
    let ref_base_at_pos = u32::try_from(plant_pos)
        .ok()
        .and_then(|pu| reference.get_base(chr, pu));
    let (existing_non_ref_cnt, prev_max_vd) =
        existing_non_ref_alt_cnt_at(var_data, plant_pos, ref_base_at_pos);

    // Fix A3 (`rca-hg002-fn` `45987834`, `43057766`): When a higher-VD unrelated non-SV
    // variant (e.g. SNV/MNV/short indel) already occupies `plant_pos`:
    // - under single-sample `!config.vcf_all_alleles`, `AutoInlineScan` / short-read local
    //   planting (and `LongReadPoaPinned` `< 50 bp` non-symbolic alleles) skips planting
    //   (`return false`) to keep `DP`, `RD`, `REFBIAS`, `HICOV`, `GT`, and `SPLITREAD` untouched;
    // - `LongReadPoaPinned` `>= 50 bp` explicit SVs and symbolic SVs (`LR-A2` orthogonal `var2vcf`
    //   sub-buckets), `--vcf-all-alleles`, and somatic mode plant the secondary SV entry without
    //   mutating `ref_coverage`, `REF`, or position-level `sv.splits` of the winning co-located SNV.
    let shadowed_by_higher_vd_non_sv = has_higher_vd_co_located_non_sv_at(
        var_data,
        plant_pos,
        ref_base_at_pos,
        plant_is_ins,
        &plant_desc,
        alt_cnt,
    );
    let poa_orthogonal_sv = mode == PlantMode::LongReadPoaPinned
        && plant_desc_has_orthogonal_sv_bucket(plant_is_ins, &plant_desc);
    if shadowed_by_higher_vd_non_sv
        && !config.vcf_all_alleles
        && !opts.is_somatic
        && !poa_orthogonal_sv
    {
        return false;
    }

    let min_reads_i32 = i32::try_from(config.min_reads.max(1)).unwrap_or(1);
    let preserve_co_located_small_ref = shadowed_by_higher_vd_non_sv
        || (plant_desc_has_orthogonal_sv_bucket(plant_is_ins, &plant_desc)
            && has_co_located_small_non_sv_at(
                var_data,
                plant_pos,
                ref_base_at_pos,
                plant_is_ins,
                &plant_desc,
                min_reads_i32,
            ));

    let lookup_pileup_ref_cnt = |vd: &VariationData| -> i32 {
        ref_base_at_pos
            .and_then(|rb| {
                let buf = [rb.to_ascii_uppercase()];
                let key = std::str::from_utf8(&buf).ok()?;
                vd.non_insertion_variants
                    .get(&plant_pos)
                    .and_then(|vm| vm.map.get(key))
                    .map(|rv| rv.cnt.max(0))
            })
            .unwrap_or(0)
    };
    let alt_hp_pair = (accum.variation.hp1, accum.variation.hp2);

    if preserve_co_located_small_ref {
        // Preserve `ref_coverage` and `REF` (`REFBIAS`) of the co-located non-SV allele.
    } else if raw_existing_cov > 0 && mode == PlantMode::LongReadPoaPinned {
        // Inline CIGAR long-read alignments already incremented `ref_coverage` during
        // `CigarParser`; unshifted CIGAR indels were already excluded from `pileup_ref_cnt`
        // (leaving `unaccounted_slack = raw_existing_cov - pileup_ref_cnt - existing_non_ref_cnt`),
        // whereas 3'-shifted microhomology CIGAR indels contributed `M` bases to `pileup_ref_cnt`
        // at the 5'-rolled anchor. Absorb `already_in_cov` into `unaccounted_slack` first and
        // subtract only the remaining shifted excess from `pileup_ref_cnt` so `DP` is never
        // double-counted and `RD` is never over-subtracted.
        let pileup_ref_cnt = lookup_pileup_ref_cnt(var_data);
        let already_in_cov =
            net_new.min(raw_existing_cov.saturating_sub(existing_non_ref_cnt).max(0));
        let unaccounted_slack = raw_existing_cov
            .saturating_sub(pileup_ref_cnt)
            .saturating_sub(existing_non_ref_cnt)
            .max(0);
        let absorbed_by_slack = already_in_cov.min(unaccounted_slack);
        let sub_tot = already_in_cov
            .saturating_sub(absorbed_by_slack)
            .min(pileup_ref_cnt);
        let sub_fwd = if net_new > 0 && sub_tot > 0 {
            ((f64::from(accum.variation.fwd) * (f64::from(sub_tot) / f64::from(net_new))).round()
                as i32)
                .clamp(0, sub_tot)
        } else {
            0
        };
        if sub_tot > 0 {
            subtract_self_ref_at_pos(
                var_data,
                plant_pos,
                ref_base_at_pos,
                sub_tot,
                sub_fwd,
                alt_hp_pair,
            );
        }
        let cov_delta_add = net_new
            .saturating_sub(absorbed_by_slack)
            .saturating_sub(sub_tot);
        let cov_slot = var_data.ref_coverage.entry(plant_pos).or_insert(0);
        *cov_slot = cov_slot.saturating_add(cov_delta_add).max(
            existing_non_ref_cnt
                .saturating_add(alt_cnt)
                .saturating_add(pileup_ref_cnt.saturating_sub(sub_tot)),
        );
    } else if raw_existing_cov > 0 {
        // Reconcile mapped Alt reads that already incremented `ref_coverage` and `ref_base`
        // during `CigarParser`, capping cumulative self-subtraction at `plant_pos` to the
        // union of distinct mapped `Alt` reads and remaining unclaimed pileup coverage so
        // multi-allelic planting never violates `HICOV <= DP` or wipes out `RD`.
        // Fix A4 (`rca-hg002-fn` `C12-D3 45506745 -44bp 1|1`): when `WT` was not downsampled
        // (`!opts.wt_downsampled`) at a non-insertion deletion/complex anchor, cap remaining
        // `pileup_ref_cnt` against `scored_ref_rd` instead of letting downstream `realigndel`
        // `prior_cnt` underflow `self_tot_raw - eff_prior_self` to `0`.
        let claimed_set = pos_tracker
            .as_deref_mut()
            .map(|tr| &mut tr.by_pos.entry(plant_pos).or_default().claimed_reads);
        let (self_tot_raw, self_fwd_raw) =
            accum.newly_claimed_self_mapped_at(plant_pos, claimed_set);
        let eff_prior_self = prior_cnt.saturating_add(removed_same_pos_prior);
        let unclaimed_cov_budget = raw_existing_cov
            .saturating_sub(existing_non_ref_cnt)
            .saturating_sub(removed_same_pos_prior)
            .max(0);
        let cov_delta_add = net_new.saturating_sub(removed_same_pos_prior);
        let min_ref_sub_from_scored_rd = if !opts.wt_downsampled && !plant_is_ins {
            let pileup_ref_cnt = lookup_pileup_ref_cnt(var_data);
            let scored_rd_i32 = i32::try_from(scored_ref_rd).unwrap_or(i32::MAX);
            pileup_ref_cnt.saturating_sub(scored_rd_i32)
        } else {
            0
        };
        let net_self_tot = self_tot_raw
            .saturating_sub(eff_prior_self)
            .max(min_ref_sub_from_scored_rd)
            .clamp(0, cov_delta_add.min(unclaimed_cov_budget).max(0));
        let net_self_fwd = if self_tot_raw > 0 && net_self_tot != self_tot_raw {
            ((f64::from(self_fwd_raw) * (f64::from(net_self_tot) / f64::from(self_tot_raw))).round()
                as i32)
                .clamp(0, net_self_tot)
        } else if self_tot_raw == 0 && net_new > 0 && net_self_tot > 0 {
            ((f64::from(accum.variation.fwd) * (f64::from(net_self_tot) / f64::from(net_new)))
                .round() as i32)
                .clamp(0, net_self_tot)
        } else {
            self_fwd_raw.clamp(0, net_self_tot)
        };

        if net_self_tot > 0 {
            subtract_self_ref_at_pos(
                var_data,
                plant_pos,
                ref_base_at_pos,
                net_self_tot,
                net_self_fwd,
                alt_hp_pair,
            );
        }
        let pileup_ref_after = lookup_pileup_ref_cnt(var_data);
        let cov_slot = var_data.ref_coverage.entry(plant_pos).or_insert(0);
        *cov_slot = cov_slot
            .saturating_add(cov_delta_add)
            .saturating_sub(net_self_tot)
            .max(
                pileup_ref_after
                    .saturating_add(existing_non_ref_cnt)
                    .saturating_add(net_new),
            );
    } else {
        if scored_ref_rd > 0 {
            seed_fallback_wildtype_ref_with_accum(
                var_data,
                plant_pos,
                scored_ref_rd,
                ref_var_opt,
                reference,
                chr,
                config,
            );
        }
        let rd_i32 = i32::try_from(scored_ref_rd)
            .unwrap_or(0)
            .max(ref_var_opt.map_or(0, |v| v.cnt.max(0)));
        let cov_slot = var_data.ref_coverage.entry(plant_pos).or_insert(0);
        *cov_slot = (*cov_slot).max(
            existing_non_ref_cnt
                .saturating_add(net_new)
                .saturating_add(rd_i32),
        );
    }

    let reconcile = config.compat.reconcile_strand_and_hq_sums;
    let to_add = scale_variation(&accum.variation, net_new);
    let target_map = if plant_is_ins {
        &mut var_data.insertion_variants
    } else {
        &mut var_data.non_insertion_variants
    };
    let prev_mean_summary = target_map
        .get(&plant_pos)
        .and_then(|vm| vm.map.get(&plant_desc))
        .filter(|v| v.cnt > 0)
        .map(|v| (v.cnt, v.pmean, v.qmean, v.pstd, v.qstd));
    let had_entry = prev_mean_summary.is_some();
    let vref = get_variation(target_map, plant_pos, &plant_desc);
    if !had_entry {
        vref.reset_counts_compat(reconcile);
    }
    crate::variations::util::adj_cnt(vref, &to_add, None);
    let (prev_pstd, prev_qstd) = match prev_mean_summary {
        Some((old_c, old_pm, old_qm, old_pstd, old_qstd)) => {
            let diff_p = to_add.cnt > 0
                && (old_pm * f64::from(to_add.cnt) - to_add.pmean * f64::from(old_c)).abs() > 1e-9;
            let diff_q = to_add.cnt > 0
                && (old_qm * f64::from(to_add.cnt) - to_add.qmean * f64::from(old_c)).abs() > 1e-9;
            (old_pstd || diff_p, old_qstd || diff_q)
        }
        None => (false, false),
    };
    if plant_is_ins {
        vref.pre_anchored_dup = spec.pre_anchored_dup;
    }
    vref.pstd = prev_pstd || to_add.pstd;
    vref.qstd = prev_qstd || to_add.qstd;
    vref.tile_planted = true;
    if config.hybrid_active() {
        if let Some(ref pc) = accum.plat_counts {
            let scaled_pc = if net_new < alt_cnt && alt_cnt > 0 {
                pc.scale_vd(
                    u32::try_from(net_new).unwrap_or(0),
                    u32::try_from(alt_cnt).unwrap_or(u32::MAX),
                )
            } else {
                pc.as_ref().clone()
            };
            var_data
                .hybrid_pileup
                .get_or_insert_with(Box::default)
                .merge_alt_counts(plant_is_ins, plant_pos, &plant_desc, &scaled_pc);
        }
    }
    let vref_cap_u32 = u32::try_from(vref.cnt.max(0)).unwrap_or(0);
    if vref.hp1.saturating_add(vref.hp2) > vref_cap_u32 {
        vref.hp1 = vref.hp1.min(vref_cap_u32);
        vref.hp2 = vref.hp2.min(vref_cap_u32.saturating_sub(vref.hp1));
    }
    let raw_final_allele_cnt = vref.cnt.max(0);
    let mut final_allele_cnt = raw_final_allele_cnt;

    // Fix C08-A1 (`realign.rs:3258-3282` / `variations::util::adj_ref_factor:687`):
    // Apply bounded partial-span observability adjustment on verified local tandem duplications,
    // shrinking the shared `REF` entry at most once per `plant_pos` across multi-allelic ITDs.
    if !preserve_co_located_small_ref {
        if let Some(factor) = opts.tandem_dup_obs_factor.filter(|&f| f > 0.0) {
            let should_adj_ref = match pos_tracker.as_deref_mut() {
                Some(tr) => {
                    let st = tr.by_pos.entry(plant_pos).or_default();
                    if st.ref_adj_applied {
                        false
                    } else {
                        st.ref_adj_applied = true;
                        true
                    }
                }
                None => true,
            };
            if should_adj_ref {
                if let Some(rb) = ref_base_at_pos {
                    let key_buf = [rb.to_ascii_uppercase()];
                    if let Ok(ref_key) = std::str::from_utf8(&key_buf) {
                        if let Some(entry) = var_data.non_insertion_variants.get_mut(&plant_pos) {
                            if let Some(ref_var) = entry.map.get_mut(ref_key) {
                                crate::variations::util::adj_ref_factor(ref_var, factor);
                            }
                        }
                    }
                }
            }
            let dp_now = var_data
                .ref_coverage
                .get(&plant_pos)
                .copied()
                .unwrap_or(raw_final_allele_cnt);
            let rem_ref_cnt = lookup_pileup_ref_cnt(var_data);
            let other_alt_cnt = existing_non_ref_cnt.saturating_sub(prior_cnt).max(0);
            let max_allowed_vd = dp_now
                .saturating_sub(rem_ref_cnt)
                .saturating_sub(other_alt_cnt)
                .max(raw_final_allele_cnt);
            let target_map = if plant_is_ins {
                &mut var_data.insertion_variants
            } else {
                &mut var_data.non_insertion_variants
            };
            let vref_mut = get_variation(target_map, plant_pos, &plant_desc);
            crate::variations::util::adj_ref_factor(vref_mut, -factor);
            if vref_mut.cnt > max_allowed_vd {
                *vref_mut = scale_variation(vref_mut, max_allowed_vd);
            }
            final_allele_cnt = vref_mut.cnt.max(0);
        }
    }

    if !shadowed_by_higher_vd_non_sv {
        let tracked_prev_best = pos_tracker.map_or(prev_max_vd, |tr| {
            let st = tr.by_pos.entry(plant_pos).or_default();
            let prev = st.best_sv_vd.max(prev_max_vd);
            st.best_sv_vd = prev.max(final_allele_cnt);
            prev
        });
        let top_vd_cap = tracked_prev_best.max(final_allele_cnt);

        let sv = VariationMap::get_sv(&mut var_data.non_insertion_variants, plant_pos);
        if sv.r#type.is_empty() || final_allele_cnt >= tracked_prev_best {
            sv.r#type = spec.sv_tag.to_string();
        }
        let allele_splits = accum
            .mapped_alt_cnt
            .saturating_sub(prior_cnt)
            .clamp(0, final_allele_cnt);
        let allele_pairs = accum
            .oea_alt_cnt
            .clamp(0, final_allele_cnt.saturating_sub(allele_splits));
        sv.splits = sv.splits.max(allele_splits).min(top_vd_cap);
        sv.pairs = sv
            .pairs
            .max(allele_pairs)
            .min(top_vd_cap.saturating_sub(sv.splits));
        if sv.clusters == 0 {
            sv.clusters = 1;
        }
    }

    true
}

#[cfg(test)]
#[expect(
    clippy::too_many_arguments,
    reason = "test convenience wrapper around plant_into_variation_data_ext"
)]
fn plant_into_variation_data(
    var_data: &mut VariationData,
    event: &AlignedSvEvent,
    spec: &PlantSpec,
    accum: &SampleAltAccum,
    scored_ref_rd: u32,
    reference: &Reference,
    chr: &str,
    chr_len: u32,
    config: &Config,
) -> bool {
    plant_into_variation_data_ext(
        var_data,
        event,
        spec,
        accum,
        scored_ref_rd,
        None,
        PlantOptions::from_mode(PlantMode::AutoInlineScan),
        None,
        reference,
        chr,
        chr_len,
        config,
    )
}

#[inline]
fn infer_tumor_duprate(
    ref_sites1: &rustc_hash::FxHashMap<i32, CompactRefSite>,
    aligned1: &JavaHashMap<i32, Vars>,
) -> f64 {
    let mut min_ref_pos: Option<i32> = None;
    for &p in ref_sites1.keys() {
        min_ref_pos = Some(min_ref_pos.map_or(p, |cur| cur.min(p)));
    }
    if let Some(p) = min_ref_pos {
        if let Some(site) = ref_sites1.get(&p) {
            return site.duprate;
        }
    }
    let mut min_aln_pos: Option<i32> = None;
    for &p in aligned1.keys() {
        min_aln_pos = Some(min_aln_pos.map_or(p, |cur| cur.min(p)));
    }
    if let Some(p) = min_aln_pos {
        if let Some(vs) = aligned1.get(&p) {
            if let Some(ref rv) = vs.ref_variant {
                return rv.duprate;
            }
            if let Some(v0) = vs.variants.first() {
                return v0.duprate;
            }
        }
    }
    0.0
}

#[inline]
fn lookup_tumor_raw_cov(
    pos: i32,
    ref_sites1: &rustc_hash::FxHashMap<i32, CompactRefSite>,
    aligned1: &JavaHashMap<i32, Vars>,
) -> Option<i32> {
    if let Some(site) = ref_sites1.get(&pos) {
        return Some(site.total_cov);
    }
    let vs = aligned1.get(&pos)?;
    if let Some(ref rv) = vs.ref_variant {
        return Some(rv.total_pos_cov);
    }
    vs.variants.first().map(|v| v.total_pos_cov)
}

fn hydrate_tumor_ref_into_sv_var_data(
    sv_var_data1: &mut VariationData,
    pos: i32,
    ref_sites1: &rustc_hash::FxHashMap<i32, CompactRefSite>,
    aligned1: &JavaHashMap<i32, Vars>,
    reference: &Reference,
    chr: &str,
) {
    if let Some(site) = ref_sites1.get(&pos) {
        sv_var_data1.ref_coverage.insert(pos, site.total_cov);
        if site.cnt.cnt > 0 {
            if let Some(rb) = u32::try_from(pos)
                .ok()
                .and_then(|pu| reference.get_base(chr, pu))
            {
                let key_buf = [rb.to_ascii_uppercase()];
                if let Ok(ref_key) = std::str::from_utf8(&key_buf) {
                    let dst = get_variation(&mut sv_var_data1.non_insertion_variants, pos, ref_key);
                    *dst = site.cnt.clone();
                }
            }
        }
        return;
    }

    let Some(vs) = aligned1.get(&pos) else {
        return;
    };
    let total_cov = vs
        .ref_variant
        .as_ref()
        .map(|rv| rv.total_pos_cov)
        .or_else(|| vs.variants.first().map(|v| v.total_pos_cov))
        .unwrap_or(0);
    if total_cov > 0 {
        sv_var_data1.ref_coverage.insert(pos, total_cov);
    }
    if let Some(ref rv) = vs.ref_variant {
        let rd = rv
            .ref_fwd_cov
            .max(0)
            .saturating_add(rv.ref_rev_cov.max(0))
            .max(rv.pos_coverage.max(0));
        if rd > 0 && !rv.description.is_empty() {
            let mut cnt = Variation::new();
            let rd_f = f64::from(rd);
            cnt.cnt = rd;
            cnt.fwd = rv.ref_fwd_cov.clamp(0, rd);
            cnt.rev = rd.saturating_sub(cnt.fwd);
            cnt.hicnt = rv.hicnt.clamp(0, rd);
            cnt.locnt = rd.saturating_sub(cnt.hicnt);
            cnt.pmean = rv.mean_position.max(0.0) * rd_f;
            cnt.qmean = rv.mean_quality.max(0.0) * rd_f;
            cnt.mqmean = rv.mean_mapping_quality.max(0.0) * rd_f;
            cnt.nm = rv.nm.max(0.0) * rd_f;
            cnt.pstd = rv.pstd;
            cnt.qstd = rv.qstd;
            cnt.f1r2 = u32::try_from(rv.f1r2.max(0)).unwrap_or(0);
            cnt.f2r1 = u32::try_from(rv.f2r1.max(0)).unwrap_or(0);
            cnt.duplex_cnt = rv.duplex_cnt;
            cnt.hp1 = u32::try_from(rv.ref_hp1.max(0)).unwrap_or(0);
            cnt.hp2 = u32::try_from(rv.ref_hp2.max(0)).unwrap_or(0);
            cnt.ps = PhaseSetCounts::from_dominant_vote(
                rv.hps,
                rv.dom_ps,
                cnt.hp1.saturating_add(cnt.hp2),
            );
            cnt.meth_prob_sum = rv.ref_meth_sum;
            cnt.meth_cnt = rv.ref_meth_cnt;
            let dst = get_variation(
                &mut sv_var_data1.non_insertion_variants,
                pos,
                &rv.description,
            );
            *dst = cnt;
        }
    }
}

fn hydrate_tumor_variants_into_sv_var_data(
    sv_var_data1: &mut VariationData,
    pos: i32,
    aligned1: &JavaHashMap<i32, Vars>,
) {
    let Some(vs) = aligned1.get(&pos) else {
        return;
    };
    for v in &vs.variants {
        let vd = v.pos_coverage;
        if v.null_record || vd <= 0 || v.description.is_empty() || v.description.contains('<') {
            continue;
        }
        let mut cnt = Variation::new();
        let vd_f = f64::from(vd);
        cnt.cnt = vd;
        cnt.fwd = v.fwd.clamp(0, vd);
        cnt.rev = vd.saturating_sub(cnt.fwd);
        cnt.hicnt = v.hicnt.clamp(0, vd);
        cnt.locnt = vd.saturating_sub(cnt.hicnt);
        cnt.pmean = v.mean_position.max(0.0) * vd_f;
        cnt.qmean = v.mean_quality.max(0.0) * vd_f;
        cnt.mqmean = v.mean_mapping_quality.max(0.0) * vd_f;
        cnt.nm = v.nm.max(0.0) * vd_f;
        cnt.pstd = v.pstd;
        cnt.qstd = v.qstd;
        if vd > 1 {
            let df = f64::from(vd - 1);
            cnt.p_m2 = v.pstd_sd.max(0.0) * v.pstd_sd.max(0.0) * df;
            cnt.q_m2 = v.qstd_sd.max(0.0) * v.qstd_sd.max(0.0) * df;
        }
        cnt.f1r2 = u32::try_from(v.f1r2.max(0)).unwrap_or(0);
        cnt.f2r1 = u32::try_from(v.f2r1.max(0)).unwrap_or(0);
        cnt.duplex_cnt = v.duplex_cnt;
        cnt.hp1 = u32::try_from(v.alt_hp1.max(0)).unwrap_or(0);
        cnt.hp2 = u32::try_from(v.alt_hp2.max(0)).unwrap_or(0);
        cnt.ps =
            PhaseSetCounts::from_dominant_vote(v.hps, v.dom_ps, cnt.hp1.saturating_add(cnt.hp2));
        cnt.meth_prob_sum = v.alt_meth_sum;
        cnt.meth_cnt = v.alt_meth_cnt;
        let target_map = if v.description.starts_with('+') {
            &mut sv_var_data1.insertion_variants
        } else {
            &mut sv_var_data1.non_insertion_variants
        };
        let dst = get_variation(target_map, pos, &v.description);
        if dst.cnt < cnt.cnt {
            *dst = cnt;
        }
    }
}

fn remove_variant_from_aligned1(aligned1: &mut JavaHashMap<i32, Vars>, pos: i32, desc: &str) {
    let mut drop_entry = false;
    if let Some(vs) = aligned1.get_mut(&pos) {
        let mut removed_hicnt = 0i32;
        vs.variants.retain(|v| {
            if v.description == desc {
                removed_hicnt = removed_hicnt.saturating_add(v.hicnt.max(0));
                false
            } else {
                true
            }
        });
        vs.var_desc_to_variant.shift_remove(desc);
        if removed_hicnt > 0 {
            for cur in &mut vs.variants {
                cur.hicov = cur.hicov.saturating_sub(removed_hicnt).max(cur.hicnt);
                cur.hi_freq = if cur.hicov > 0 {
                    f64::from(cur.hicnt) / f64::from(cur.hicov)
                } else {
                    0.0
                };
            }
        }
        if vs.variants.is_empty() && vs.ref_variant.is_none() {
            drop_entry = true;
        }
    }
    if drop_entry {
        aligned1.remove(&pos);
    }
}

fn aligned1_already_covers_event(
    aligned1: &JavaHashMap<i32, Vars>,
    event: &AlignedSvEvent,
    target_pos: i32,
    reference: &Reference,
    chr: &str,
    chr_len: u32,
    config: &Config,
) -> Option<(i32, String, i32)> {
    let do_left_align = canonical_left_align_enabled(config);
    let refresh_vt = config.compat.recompute_vartype_after_adj_complex;
    let indel_only_shift3 = config.compat.indel_only_shift3;
    let chr_len_i32 = i32::try_from(chr_len).unwrap_or(i32::MAX);
    let ref_ctx = Some((reference, chr, chr_len_i32));

    let scan_radius = i32::try_from(event.sv_len.unsigned_abs())
        .unwrap_or(MAX_INLINE_DEDUP_SCAN_BP)
        .min(MAX_INLINE_DEDUP_SCAN_BP)
        .saturating_add(INLINE_DEDUP_SCAN_PAD_BP);
    let lo = target_pos.saturating_sub(scan_radius).max(1);
    let hi = target_pos.saturating_add(scan_radius);
    let ev_pos_i32 = i32::try_from(event.pos.0).unwrap_or(0);
    let mut best: Option<(i32, String, i32)> = None;

    for pos in lo..=hi {
        let Some(vs) = aligned1.get(&pos) else {
            continue;
        };
        for v in &vs.variants {
            if v.pos_coverage <= 0 || v.null_record {
                continue;
            }
            let exact = v.start_pos == ev_pos_i32
                && v.ref_allele.as_bytes() == event.ref_allele.as_slice()
                && v.var_allele.as_bytes() == event.alt_allele.as_slice();
            let matched = if exact {
                true
            } else if !v.var_allele.contains('<') {
                let mut norm = v.clone();
                norm.normalize_postprocess(ref_ctx, do_left_align, refresh_vt, indel_only_shift3);
                norm.start_pos == ev_pos_i32
                    && norm.ref_allele.as_bytes() == event.ref_allele.as_slice()
                    && norm.var_allele.as_bytes() == event.alt_allele.as_slice()
            } else {
                let sym_tag = match event.kind {
                    SvEventKind::Deletion => Some("<DEL>"),
                    SvEventKind::Insertion => Some("<INS>"),
                    SvEventKind::TandemDuplication => Some("<DUP>"),
                    SvEventKind::Inversion => Some("<INV>"),
                    SvEventKind::Complex => None,
                };
                sym_tag.is_some_and(|tag| v.var_allele == tag)
                    && v.start_pos == ev_pos_i32
                    && (v.end_pos.saturating_sub(v.start_pos)).abs() == event.sv_len.abs()
            };
            if matched {
                let prefer = match best.as_ref() {
                    None => true,
                    Some((bp, _, bcnt)) => {
                        (v.pos_coverage, pos == target_pos) > (*bcnt, *bp == target_pos)
                    }
                };
                if prefer {
                    best = Some((pos, v.description.clone(), v.pos_coverage));
                }
            }
        }
    }
    best
}

fn sort_vars_slice_like_tovars(variants: &mut [Variant]) {
    variants.sort_by(|o1, o2| {
        let metric1 = o1.mean_quality * f64::from(o1.pos_coverage);
        let metric2 = o2.mean_quality * f64::from(o2.pos_coverage);
        metric2
            .partial_cmp(&metric1)
            .unwrap_or(std::cmp::Ordering::Equal)
            .then_with(|| o1.description.cmp(&o2.description))
    });
}

fn merge_sv_vars_into_aligned1(aligned1: &mut JavaHashMap<i32, Vars>, pos: i32, sv_vars: Vars) {
    let Some(existing) = aligned1.get_mut(&pos) else {
        aligned1.insert(pos, sv_vars);
        return;
    };

    let sync_src = sv_vars
        .variants
        .first()
        .or(sv_vars.ref_variant.as_ref())
        .map(|src| {
            (
                src.total_pos_cov,
                src.ref_fwd_cov,
                src.ref_rev_cov,
                src.hicov,
            )
        });
    let mut unhydrated_extra_hicnt = 0i32;
    for cur in &existing.variants {
        if !sv_vars
            .variants
            .iter()
            .any(|v| v.description == cur.description)
        {
            unhydrated_extra_hicnt = unhydrated_extra_hicnt.saturating_add(cur.hicnt.max(0));
        }
    }

    if sv_vars.ref_variant.is_some() {
        existing.ref_variant = sv_vars.ref_variant;
    }
    if existing.sv.is_empty() && !sv_vars.sv.is_empty() {
        existing.sv = sv_vars.sv;
    }
    let populate_map = !existing.var_desc_to_variant.is_empty();
    for v in sv_vars.variants {
        if let Some(slot) = existing
            .variants
            .iter_mut()
            .find(|cur| cur.description == v.description)
        {
            if v.pos_coverage > slot.pos_coverage {
                *slot = v;
            }
        } else {
            existing.variants.push(v);
        }
    }
    if let Some((new_dp, new_rfwd, new_rrev, base_hicov)) = sync_src {
        let synced_hicov = base_hicov
            .saturating_add(unhydrated_extra_hicnt)
            .min(new_dp);
        for cur in &mut existing.variants {
            cur.total_pos_cov = new_dp;
            cur.ref_fwd_cov = new_rfwd;
            cur.ref_rev_cov = new_rrev;
            cur.hicov = synced_hicov.max(cur.hicnt);
            cur.frequency = if new_dp > 0 {
                f64::from(cur.pos_coverage) / f64::from(new_dp)
            } else {
                0.0
            };
            cur.hi_freq = if cur.hicov > 0 {
                f64::from(cur.hicnt) / f64::from(cur.hicov)
            } else {
                0.0
            };
            if populate_map {
                existing
                    .var_desc_to_variant
                    .insert(cur.description.clone(), cur.clone());
            }
        }
    } else if populate_map {
        for cur in &existing.variants {
            existing
                .var_desc_to_variant
                .insert(cur.description.clone(), cur.clone());
        }
    }
    sort_vars_slice_like_tovars(&mut existing.variants);
}

#[derive(Clone, Debug)]
struct PoaVarDataMatch {
    pos: i32,
    is_insertion: bool,
    desc: String,
    cnt: i32,
    is_misclassified_dup: bool,
    has_splitread: bool,
}

#[derive(Clone, Debug)]
struct PoaAligned1Match {
    pos: i32,
    desc: String,
    cnt: i32,
    is_misclassified_dup: bool,
    has_splitread: bool,
}

#[inline]
fn poa_locus_scan_ranges(target_pos: i32, cluster_anchor_pos: Option<Pos1>) -> [(i32, i32); 2] {
    let tol = i32::try_from(DEFAULT_CLUSTER_POS_TOL_BP).unwrap_or(150);
    let lo1 = target_pos.saturating_sub(tol).max(1);
    let hi1 = target_pos.saturating_add(tol);
    let Some(anc_i32) = cluster_anchor_pos.and_then(|p| i32::try_from(p.0).ok()) else {
        return [(lo1, hi1), (1, 0)];
    };
    let lo2 = anc_i32.saturating_sub(tol).max(1);
    let hi2 = anc_i32.saturating_add(tol);
    let (a_lo, a_hi, b_lo, b_hi) = if lo1 <= lo2 {
        (lo1, hi1, lo2, hi2)
    } else {
        (lo2, hi2, lo1, hi1)
    };
    if b_lo <= a_hi.saturating_add(1) {
        [(a_lo, a_hi.max(b_hi)), (1, 0)]
    } else {
        [(a_lo, a_hi), (b_lo, b_hi)]
    }
}

#[inline]
fn merge_local_sv_summaries(dst: &mut LocalSvSummary, add: &LocalSvSummary) {
    dst.windows_visited = dst.windows_visited.saturating_add(add.windows_visited);
    dst.windows_assembled = dst.windows_assembled.saturating_add(add.windows_assembled);
    dst.windows_sunk = dst.windows_sunk.saturating_add(add.windows_sunk);
    dst.events_scored = dst.events_scored.saturating_add(add.events_scored);
}

#[inline]
fn poa_cand_covers_event(
    poa_cand: &DiscoveredCandidate,
    ev: &AlignedSvEvent,
    trf_intervals: Option<&[(u32, u32)]>,
) -> bool {
    if ev.kind == SvEventKind::Inversion
        || poa_cand.event.kind == SvEventKind::Inversion
        || ev.sv_len == 0
        || poa_cand.event.sv_len == 0
    {
        return false;
    }
    if (ev.sv_len > 0) != (poa_cand.event.sv_len > 0) {
        return false;
    }
    if !sv_lengths_match_poa_ratio(
        ev.sv_len.unsigned_abs(),
        poa_cand.event.sv_len.unsigned_abs(),
    ) {
        return false;
    }
    let mut lo = poa_cand.event.pos.0;
    let mut hi = poa_cand.event.pos.0;
    if let Some(anc) = poa_cand.poa_cluster_anchor_pos {
        lo = lo.min(anc.0);
        hi = hi.max(anc.0);
    }
    if let Some((w_lo, w_hi)) = poa_cand.poa_ref_window {
        lo = lo.min(w_lo.0);
        hi = hi.max(w_hi.0);
    }
    if ev.pos.0 >= lo.saturating_sub(DEFAULT_CLUSTER_POS_TOL_BP)
        && ev.pos.0 <= hi.saturating_add(DEFAULT_CLUSTER_POS_TOL_BP)
    {
        return true;
    }
    trf_intervals.is_some_and(|trf| {
        crate::sv_tracks::same_trf_cluster_interval(trf, poa_cand.event.pos.0, ev.pos.0)
            || poa_cand.poa_cluster_anchor_pos.is_some_and(|anc| {
                crate::sv_tracks::same_trf_cluster_interval(trf, anc.0, ev.pos.0)
            })
    })
}

fn merge_poa_into_deduped(
    deduped: &mut BTreeMap<CanonicalEventKey, DiscoveredCandidate>,
    poa_deduped: BTreeMap<CanonicalEventKey, DiscoveredCandidate>,
    hybrid_lr_leads: bool,
    trf_intervals: Option<&[(u32, u32)]>,
) {
    for (poa_key, mut poa_cand) in poa_deduped {
        let poa_total = poa_cand
            .support
            .alt_vd
            .saturating_add(poa_cand.support.normal_alt_vd);

        let mut remove_keys: Vec<CanonicalEventKey> = Vec::new();
        let mut beaten_by_key: Option<CanonicalEventKey> = None;
        for (ex_key, ex_cand) in deduped.iter() {
            if !poa_cand_covers_event(&poa_cand, &ex_cand.event, trf_intervals) {
                continue;
            }
            let ex_total = ex_cand
                .support
                .alt_vd
                .saturating_add(ex_cand.support.normal_alt_vd);
            if poa_total >= ex_total {
                remove_keys.push(ex_key.clone());
            } else {
                beaten_by_key = Some(ex_key.clone());
                break;
            }
        }
        if let Some(winner_key) = beaten_by_key {
            if hybrid_lr_leads {
                if let Some(winner) = deduped.get_mut(&winner_key) {
                    if let Some(ref ppc) = poa_cand.tumor_accum.plat_counts {
                        let existing_mask: [bool; crate::hybrid::PLATFORM_TAG_COUNT] =
                            std::array::from_fn(|p| {
                                winner
                                    .tumor_accum
                                    .plat_counts
                                    .as_deref()
                                    .is_some_and(|w| w.vd.get(p).copied().unwrap_or(0) > 0)
                            });
                        let mut added_vd = 0u32;
                        for (p, &has_w) in existing_mask.iter().enumerate() {
                            if !has_w {
                                if let Some(&pv) = ppc.vd.get(p) {
                                    added_vd = added_vd.saturating_add(pv);
                                    if pv > 0 {
                                        let wp = winner
                                            .tumor_accum
                                            .plat_counts
                                            .get_or_insert_with(Box::default);
                                        if let Some(d) = wp.vd.get_mut(p) {
                                            *d = d.saturating_add(pv);
                                        }
                                        if let (Some(dm), Some(&sm)) =
                                            (wp.alt_mq_sum.get_mut(p), ppc.alt_mq_sum.get(p))
                                        {
                                            *dm = dm.saturating_add(sm);
                                        }
                                    }
                                }
                            }
                        }
                        if added_vd > 0 {
                            winner.support.alt_vd = winner.support.alt_vd.saturating_add(added_vd);
                            winner.tumor_accum.variation.cnt = winner
                                .tumor_accum
                                .variation
                                .cnt
                                .saturating_add(i32::try_from(added_vd).unwrap_or(i32::MAX));
                        }
                    }
                }
            }
            continue;
        }
        for rk in remove_keys {
            if let Some(removed) = deduped.remove(&rk) {
                if let Some(ref rpc) = removed.tumor_accum.plat_counts {
                    if hybrid_lr_leads {
                        let existing_mask: [bool; crate::hybrid::PLATFORM_TAG_COUNT] =
                            std::array::from_fn(|p| {
                                poa_cand
                                    .tumor_accum
                                    .plat_counts
                                    .as_deref()
                                    .is_some_and(|w| w.vd.get(p).copied().unwrap_or(0) > 0)
                            });
                        let mut added_vd = 0u32;
                        for (p, &has_w) in existing_mask.iter().enumerate() {
                            if !has_w {
                                if let Some(&rv) = rpc.vd.get(p) {
                                    added_vd = added_vd.saturating_add(rv);
                                    if rv > 0 {
                                        let wp = poa_cand
                                            .tumor_accum
                                            .plat_counts
                                            .get_or_insert_with(Box::default);
                                        if let Some(d) = wp.vd.get_mut(p) {
                                            *d = d.saturating_add(rv);
                                        }
                                        if let (Some(dm), Some(&sm)) =
                                            (wp.alt_mq_sum.get_mut(p), rpc.alt_mq_sum.get(p))
                                        {
                                            *dm = dm.saturating_add(sm);
                                        }
                                    }
                                }
                            }
                        }
                        if added_vd > 0 {
                            poa_cand.support.alt_vd =
                                poa_cand.support.alt_vd.saturating_add(added_vd);
                            poa_cand.tumor_accum.variation.cnt = poa_cand
                                .tumor_accum
                                .variation
                                .cnt
                                .saturating_add(i32::try_from(added_vd).unwrap_or(i32::MAX));
                        }
                    } else {
                        poa_cand
                            .tumor_accum
                            .plat_counts
                            .get_or_insert_with(Box::default)
                            .merge_vd_from(rpc);
                    }
                }
                if let Some(ref rpc) = removed.normal_accum.plat_counts {
                    poa_cand
                        .normal_accum
                        .plat_counts
                        .get_or_insert_with(Box::default)
                        .merge_vd_from(rpc);
                }
            }
        }
        deduped.insert(poa_key, poa_cand);
    }
}

#[inline]
fn sv_lengths_match_poa_ratio(len_a: u32, len_b: u32) -> bool {
    let lo = len_a.min(len_b);
    let hi = len_a.max(len_b);
    hi > 0 && (f64::from(lo) + 1e-9) >= DEFAULT_CLUSTER_MIN_LEN_RATIO * f64::from(hi)
}

#[inline]
fn estimate_poa_locus_dp(
    existing_raw_cov: Option<i32>,
    alt_accum: &SampleAltAccum,
    scored_ref_rd: u32,
) -> i32 {
    let alt_cnt = alt_accum.variation.cnt.max(0);
    let scored_dp = alt_cnt.saturating_add(i32::try_from(scored_ref_rd).unwrap_or(i32::MAX));
    match existing_raw_cov {
        Some(raw_cov) if raw_cov > 0 => raw_cov.max(alt_cnt),
        _ => scored_dp.max(alt_cnt),
    }
}

fn parse_var_data_ins_len(desc: &str) -> Option<(u32, bool)> {
    let rest = desc.strip_prefix('+')?;
    if rest.is_empty() || rest.contains('&') || rest.contains('#') || rest.starts_with("<dup") {
        return None;
    }
    if let Some(ins_num) = rest
        .strip_prefix("<ins")
        .and_then(|s| s.strip_suffix('>'))
        .and_then(|s| s.parse::<u32>().ok())
    {
        return (ins_num > 0).then_some((ins_num, true));
    }
    if rest.contains('<') {
        return None;
    }
    u32::try_from(rest.len()).ok().map(|l| (l, false))
}

fn parse_var_data_del_len(desc: &str) -> Option<u32> {
    if desc == "SV" || desc == "I" || desc.contains("<inv") || desc.contains("<dup") {
        return None;
    }
    let rest = desc.strip_prefix('-')?;
    let n_digits = rest.bytes().take_while(u8::is_ascii_digit).count();
    if n_digits == 0 {
        return None;
    }
    let del_len = rest.get(..n_digits)?.parse::<u32>().ok()?;
    if del_len == 0 {
        return None;
    }
    let tail = rest.get(n_digits..).unwrap_or("");
    if tail.is_empty() {
        return Some(del_len);
    }
    if let Some(caret) = tail.strip_prefix('^') {
        if caret.contains('<') {
            return None;
        }
        let caret_u32 = u32::try_from(caret.len()).unwrap_or(u32::MAX);
        if caret_u32 < del_len {
            return Some(del_len.saturating_sub(caret_u32));
        }
    }
    None
}

fn parse_var_data_complex_net_ins_len(desc: &str) -> Option<u32> {
    if desc == "SV" || desc == "I" || desc.contains("<inv") || desc.contains("<dup") {
        return None;
    }
    let rest = desc.strip_prefix('-')?;
    let n_digits = rest.bytes().take_while(u8::is_ascii_digit).count();
    if n_digits == 0 {
        return None;
    }
    let del_len = rest.get(..n_digits)?.parse::<u32>().ok()?;
    if del_len == 0 {
        return None;
    }
    let caret = rest.get(n_digits..)?.strip_prefix('^')?;
    if caret.contains('<') {
        return None;
    }
    let caret_u32 = u32::try_from(caret.len()).ok()?;
    (caret_u32 > del_len).then_some(caret_u32 - del_len)
}

fn inherit_poa_phasing_from_var_data_matches(
    dst: &mut Variation,
    var_data: &VariationData,
    matches: &[PoaVarDataMatch],
    target_pos: i32,
) {
    if dst.hp1 > 0 || dst.hp2 > 0 || dst.ps.total > 0 || dst.cnt <= 0 || matches.is_empty() {
        return;
    }
    let Some(best_m) = matches.iter().max_by_key(|m| (m.cnt, m.pos == target_pos)) else {
        return;
    };
    let src_opt = if best_m.is_insertion {
        var_data
            .insertion_variants
            .get(&best_m.pos)
            .and_then(|vm| vm.map.get(&best_m.desc))
    } else {
        var_data
            .non_insertion_variants
            .get(&best_m.pos)
            .and_then(|vm| vm.map.get(&best_m.desc))
    };
    let Some(src) = src_opt else {
        return;
    };
    if src.hp1 == 0 && src.hp2 == 0 && src.ps.total == 0 {
        return;
    }
    let cap_u32 = u32::try_from(dst.cnt).unwrap_or(0);
    let ratio = if src.cnt > 0 && dst.cnt > src.cnt {
        f64::from(dst.cnt) / f64::from(src.cnt)
    } else {
        1.0
    };
    dst.hp1 = ((f64::from(src.hp1) * ratio).round() as u32).min(cap_u32);
    dst.hp2 = ((f64::from(src.hp2) * ratio).round() as u32).min(cap_u32.saturating_sub(dst.hp1));
    dst.ps = src.ps;
    if ratio > 1.0 {
        dst.ps.scale_add(ratio - 1.0);
    } else if dst.ps.total > cap_u32 && dst.ps.total > 0 {
        dst.ps
            .scale_sub((1.0 - f64::from(cap_u32) / f64::from(dst.ps.total)).clamp(0.0, 1.0));
    }
}

fn inherit_poa_phasing_from_aligned1_matches(
    dst: &mut Variation,
    aligned1: &JavaHashMap<i32, Vars>,
    matches: &[PoaAligned1Match],
    target_pos: i32,
) {
    if dst.hp1 > 0 || dst.hp2 > 0 || dst.ps.total > 0 || dst.cnt <= 0 || matches.is_empty() {
        return;
    }
    let Some(best_m) = matches.iter().max_by_key(|m| (m.cnt, m.pos == target_pos)) else {
        return;
    };
    let Some(src) = aligned1
        .get(&best_m.pos)
        .and_then(|vs| vs.variants.iter().find(|v| v.description == best_m.desc))
    else {
        return;
    };
    let src_hp1 = u32::try_from(src.alt_hp1.max(0)).unwrap_or(0);
    let src_hp2 = u32::try_from(src.alt_hp2.max(0)).unwrap_or(0);
    if src_hp1 == 0 && src_hp2 == 0 && src.hps == 0 {
        return;
    }
    let cap_u32 = u32::try_from(dst.cnt).unwrap_or(0);
    let ratio = if src.pos_coverage > 0 && dst.cnt > src.pos_coverage {
        f64::from(dst.cnt) / f64::from(src.pos_coverage)
    } else {
        1.0
    };
    dst.hp1 = ((f64::from(src_hp1) * ratio).round() as u32).min(cap_u32);
    dst.hp2 = ((f64::from(src_hp2) * ratio).round() as u32).min(cap_u32.saturating_sub(dst.hp1));
    dst.ps =
        PhaseSetCounts::from_dominant_vote(src.hps, src.dom_ps, dst.hp1.saturating_add(dst.hp2));
}

fn find_poa_locus_matches_in_var_data(
    var_data: &VariationData,
    event: &AlignedSvEvent,
    spec: &PlantSpec,
    cluster_anchor_pos: Option<Pos1>,
    sv_min_cap: i32,
) -> Vec<PoaVarDataMatch> {
    let poa_len = event.sv_len.unsigned_abs();
    let is_ins_event = event.sv_len > 0;
    let ranges = poa_locus_scan_ranges(spec.target_pos, cluster_anchor_pos);
    let mut matches = Vec::new();

    for (lo, hi) in ranges {
        if lo > hi {
            continue;
        }
        for pos in lo..=hi {
            if is_ins_event {
                if let Some(vm) = var_data.insertion_variants.get(&pos) {
                    for (desc, var) in vm.map.iter() {
                        if var.cnt <= 0 {
                            continue;
                        }
                        let Some((cand_len, is_sym_ins)) = parse_var_data_ins_len(desc) else {
                            continue;
                        };
                        if cand_len >= MIN_LOCAL_SV_INDEL_BP
                            && sv_lengths_match_poa_ratio(cand_len, poa_len)
                        {
                            let is_misclassified_dup = !is_sym_ins
                                && i32::try_from(cand_len).unwrap_or(i32::MAX) >= sv_min_cap;
                            matches.push(PoaVarDataMatch {
                                pos,
                                is_insertion: true,
                                desc: desc.to_string(),
                                cnt: var.cnt,
                                is_misclassified_dup,
                                has_splitread: vm.sv.is_some() && var.tile_planted,
                            });
                        }
                    }
                }
                if let Some(vm) = var_data.non_insertion_variants.get(&pos) {
                    for (desc, var) in vm.map.iter() {
                        if var.cnt <= 0 {
                            continue;
                        }
                        let Some(cand_len) = parse_var_data_complex_net_ins_len(desc) else {
                            continue;
                        };
                        if cand_len >= MIN_LOCAL_SV_INDEL_BP
                            && sv_lengths_match_poa_ratio(cand_len, poa_len)
                        {
                            matches.push(PoaVarDataMatch {
                                pos,
                                is_insertion: false,
                                desc: desc.to_string(),
                                cnt: var.cnt,
                                is_misclassified_dup: false,
                                has_splitread: vm.sv.is_some() && var.tile_planted,
                            });
                        }
                    }
                }
            } else if let Some(vm) = var_data.non_insertion_variants.get(&pos) {
                for (desc, var) in vm.map.iter() {
                    if var.cnt <= 0 {
                        continue;
                    }
                    let Some(cand_len) = parse_var_data_del_len(desc) else {
                        continue;
                    };
                    if cand_len >= MIN_LOCAL_SV_INDEL_BP
                        && sv_lengths_match_poa_ratio(cand_len, poa_len)
                    {
                        matches.push(PoaVarDataMatch {
                            pos,
                            is_insertion: false,
                            desc: desc.to_string(),
                            cnt: var.cnt,
                            is_misclassified_dup: false,
                            has_splitread: vm.sv.is_some() && var.tile_planted,
                        });
                    }
                }
            }
        }
    }
    matches
}

fn find_poa_locus_matches_in_aligned1(
    aligned1: &JavaHashMap<i32, Vars>,
    event: &AlignedSvEvent,
    target_pos: i32,
    cluster_anchor_pos: Option<Pos1>,
) -> Vec<PoaAligned1Match> {
    let poa_len = event.sv_len.unsigned_abs();
    let is_ins_event = event.sv_len > 0;
    let ranges = poa_locus_scan_ranges(target_pos, cluster_anchor_pos);
    let mut matches = Vec::new();

    for (lo, hi) in ranges {
        if lo > hi {
            continue;
        }
        for pos in lo..=hi {
            let Some(vs) = aligned1.get(&pos) else {
                continue;
            };
            for v in &vs.variants {
                if v.pos_coverage <= 0 || v.null_record {
                    continue;
                }
                let has_splitread = !v.sv.is_empty() || !vs.sv.is_empty();
                if is_ins_event {
                    if v.description.contains("<dup")
                        || v.description.contains("<inv")
                        || v.var_allele == "<DEL>"
                        || v.var_allele == "<INV>"
                    {
                        continue;
                    }
                    let parsed: Option<(u32, bool)> = if v.var_allele == "<INS>" {
                        Variant::parse_symbolic_ins_svlen(v.genotype.as_deref(), &v.description)
                            .and_then(|l| u32::try_from(l).ok())
                            .map(|l| (l, false))
                    } else if v.var_allele == "<DUP>"
                        && v.description.starts_with('+')
                        && !v.description.contains('<')
                    {
                        u32::try_from(v.description.len().saturating_sub(1))
                            .ok()
                            .map(|l| (l, true))
                    } else if !v.var_allele.contains('<') && v.var_allele.len() > v.ref_allele.len()
                    {
                        u32::try_from(v.var_allele.len() - v.ref_allele.len())
                            .ok()
                            .map(|l| (l, false))
                    } else {
                        None
                    };
                    if let Some((cand_len, is_misclassified_dup)) = parsed {
                        if cand_len >= MIN_LOCAL_SV_INDEL_BP
                            && sv_lengths_match_poa_ratio(cand_len, poa_len)
                        {
                            matches.push(PoaAligned1Match {
                                pos,
                                desc: v.description.clone(),
                                cnt: v.pos_coverage,
                                is_misclassified_dup,
                                has_splitread,
                            });
                        }
                    }
                } else {
                    if v.description.contains("<inv")
                        || v.description.contains("<dup")
                        || v.var_allele == "<INS>"
                        || v.var_allele == "<DUP>"
                        || v.var_allele == "<INV>"
                    {
                        continue;
                    }
                    let parsed_del: Option<u32> = if v.var_allele == "<DEL>" {
                        u32::try_from(v.end_pos.saturating_sub(v.start_pos).max(0)).ok()
                    } else if !v.var_allele.contains('<') && v.ref_allele.len() > v.var_allele.len()
                    {
                        u32::try_from(v.ref_allele.len() - v.var_allele.len()).ok()
                    } else {
                        None
                    };
                    if let Some(cand_len) = parsed_del {
                        if cand_len >= MIN_LOCAL_SV_INDEL_BP
                            && sv_lengths_match_poa_ratio(cand_len, poa_len)
                        {
                            matches.push(PoaAligned1Match {
                                pos,
                                desc: v.description.clone(),
                                cnt: v.pos_coverage,
                                is_misclassified_dup: false,
                                has_splitread,
                            });
                        }
                    }
                }
            }
        }
    }
    matches
}

#[inline]
fn cluster_sample_passes_intrinsic(
    stats: &ClusterSampleStats,
    min_reads_u32: u32,
    eff_min_mapq: f64,
    config: &Config,
) -> bool {
    if stats.read_count < min_reads_u32 || stats.high_qual_count < min_reads_u32 {
        return false;
    }
    if stats.fwd_count.saturating_add(stats.rev_count) != stats.read_count {
        return false;
    }
    if stats.mean_mapq() < eff_min_mapq || stats.mean_base_qual() < config.base_qual {
        return false;
    }
    let lo = stats.read_count.saturating_sub(stats.high_qual_count);
    let hq_lq = f64::from(stats.high_qual_count) / if lo > 0 { f64::from(lo) } else { 0.5 };
    hq_lq >= config.qratio
}

fn cluster_tripped_sink(tracker: &BinDensityTracker, cluster: &LongReadCluster) -> bool {
    let flank = u32::try_from(DEFAULT_POA_FLANK_BP).unwrap_or(250);
    let intervals = [
        (
            Pos1(cluster.anchor_pos.0.saturating_sub(flank).max(1)),
            Pos1(cluster.anchor_pos.0.saturating_add(flank)),
        ),
        (
            Pos1(cluster.anchor_end_pos.0.saturating_sub(flank).max(1)),
            Pos1(cluster.anchor_end_pos.0.saturating_add(flank)),
        ),
    ];
    for (lo, hi) in intervals {
        let bin_lo = tracker.bin_id_for_pos(lo);
        let bin_hi = tracker.bin_id_for_pos(hi);
        for bin_id in bin_lo..=bin_hi {
            let (bin_start, _) = tracker.bin_bounds(bin_id);
            if tracker.check_pos(bin_start).is_some() {
                return true;
            }
        }
    }
    false
}

#[inline]
fn count_probe_mismatches_capped(lhs: &[u8], rhs: &[u8], max_mm: usize) -> Option<usize> {
    if lhs.len() != rhs.len() {
        return None;
    }
    let mut mm = 0usize;
    for (&a, &b) in lhs.iter().zip(rhs.iter()) {
        let au = a.to_ascii_uppercase();
        let bu = b.to_ascii_uppercase();
        if !matches!(au, b'A' | b'C' | b'G' | b'T') || au != bu {
            mm = mm.saturating_add(1);
            if mm > max_mm {
                return None;
            }
        }
    }
    Some(mm)
}

/// Locks the outer left end of `query_seq` against `ref_seq` (starting at `ref_start`),
/// returning `(trimmed_query_start_idx, locked_ref_pos1)`.
fn lock_left_outer_probe(
    ref_seq: &[u8],
    ref_start: Pos1,
    query_seq: &[u8],
    expected_start: Pos1,
    max_anchor_pos: Pos1,
    search_tol_bp: u32,
) -> Option<(usize, Pos1)> {
    if ref_seq.is_empty() {
        return None;
    }
    let ref_len_u32 = u32::try_from(ref_seq.len()).ok()?;
    let ref_end_incl = ref_start.0.saturating_add(ref_len_u32.saturating_sub(1));

    for &(probe_len, max_mm) in &[(32usize, 4usize), (24usize, 3usize)] {
        let probe_u32 = u32::try_from(probe_len).ok()?;
        for inward_off in [0usize, 24, 48] {
            let Some(q_end) = inward_off.checked_add(probe_len) else {
                continue;
            };
            if q_end >= query_seq.len() {
                continue;
            }
            let Some(probe) = query_seq.get(inward_off..q_end) else {
                continue;
            };
            let in_u32 = u32::try_from(inward_off).unwrap_or(0);
            let exp_p = expected_start.0.saturating_add(in_u32);
            let cand_lo = exp_p.saturating_sub(search_tol_bp).max(ref_start.0);
            let max_cand_start = ref_end_incl.saturating_sub(probe_u32.saturating_sub(1));
            let cand_hi = exp_p
                .max(max_anchor_pos.0)
                .saturating_add(search_tol_bp)
                .min(max_cand_start);
            if cand_lo > cand_hi {
                continue;
            }

            let mut best: Option<(usize, u32, u32)> = None;
            for cand_p in cand_lo..=cand_hi {
                let Some(r_off) = usize::try_from(cand_p.saturating_sub(ref_start.0)).ok() else {
                    continue;
                };
                let Some(r_slice) = ref_seq.get(r_off..r_off.saturating_add(probe_len)) else {
                    continue;
                };
                let Some(mm) = count_probe_mismatches_capped(probe, r_slice, max_mm) else {
                    continue;
                };
                let dist = cand_p.abs_diff(exp_p);
                if best.is_none_or(|(b_mm, b_dist, _)| (mm, dist) < (b_mm, b_dist)) {
                    best = Some((mm, dist, cand_p));
                    if mm == 0 && dist == 0 {
                        break;
                    }
                }
            }
            if let Some((_, _, locked_p)) = best {
                return Some((inward_off, Pos1(locked_p)));
            }
        }
    }
    None
}

/// Locks the outer right end of `query_seq` against `ref_seq` (starting at `ref_start`),
/// returning `(trimmed_query_end_excl, locked_ref_right_incl_pos1)`.
fn lock_right_outer_probe(
    ref_seq: &[u8],
    ref_start: Pos1,
    query_seq: &[u8],
    expected_right_incl: Pos1,
    min_anchor_pos: Pos1,
    search_tol_bp: u32,
) -> Option<(usize, Pos1)> {
    if ref_seq.is_empty() {
        return None;
    }
    let ref_len_u32 = u32::try_from(ref_seq.len()).ok()?;
    let ref_end_incl = ref_start.0.saturating_add(ref_len_u32.saturating_sub(1));

    for &(probe_len, max_mm) in &[(32usize, 4usize), (24usize, 3usize)] {
        let probe_u32 = u32::try_from(probe_len).ok()?;
        let min_right_incl = ref_start.0.saturating_add(probe_u32.saturating_sub(1));
        if min_right_incl > ref_end_incl {
            continue;
        }
        for inward_off in [0usize, 24, 48] {
            let Some(q_end_excl) = query_seq.len().checked_sub(inward_off) else {
                continue;
            };
            let Some(q_start) = q_end_excl.checked_sub(probe_len) else {
                continue;
            };
            if q_start == 0 {
                continue;
            }
            let Some(probe) = query_seq.get(q_start..q_end_excl) else {
                continue;
            };
            let in_u32 = u32::try_from(inward_off).unwrap_or(0);
            let exp_r = expected_right_incl.0.saturating_sub(in_u32);
            let cand_lo = exp_r
                .min(min_anchor_pos.0)
                .saturating_sub(search_tol_bp)
                .max(min_right_incl);
            let cand_hi = exp_r.saturating_add(search_tol_bp).min(ref_end_incl);
            if cand_lo > cand_hi {
                continue;
            }

            let mut best: Option<(usize, u32, u32)> = None;
            for cand_r in cand_lo..=cand_hi {
                let cand_start = cand_r.saturating_sub(probe_u32.saturating_sub(1));
                let Some(r_off) = usize::try_from(cand_start.saturating_sub(ref_start.0)).ok()
                else {
                    continue;
                };
                let Some(r_slice) = ref_seq.get(r_off..r_off.saturating_add(probe_len)) else {
                    continue;
                };
                let Some(mm) = count_probe_mismatches_capped(probe, r_slice, max_mm) else {
                    continue;
                };
                let dist = cand_r.abs_diff(exp_r);
                if best.is_none_or(|(b_mm, b_dist, _)| (mm, dist) < (b_mm, b_dist)) {
                    best = Some((mm, dist, cand_r));
                    if mm == 0 && dist == 0 {
                        break;
                    }
                }
            }
            if let Some((_, _, locked_r)) = best {
                return Some((q_end_excl, Pos1(locked_r)));
            }
        }
    }
    None
}

/// Refines a `Complex` outer-flank alignment on `[anchor_pos - 48 ..= anchor_end_pos + 48]`
/// by fixing inner `24 bp` reference probes and searching only `± 12 bp` in `cons_seq`,
/// stripping `48..250 bp`-distant germline flank variants without VNTR repeat-copy shifts.
#[expect(
    clippy::too_many_arguments,
    reason = "internal inner-flank POA refinement takes locked outer anchor coordinates directly"
)]
fn try_refine_inner_poa_alignment(
    ref_seq: &[u8],
    ref_start: Pos1,
    cons_seq: &[u8],
    outer_q_left: usize,
    outer_anchor_left: Pos1,
    outer_q_right_excl: usize,
    outer_anchor_right_incl: Pos1,
    cluster: &LongReadCluster,
    sv_caps: Option<&SvCapTelemetry>,
    locus: Option<&str>,
) -> Option<AlignedSvEvent> {
    let ref_len_u32 = u32::try_from(ref_seq.len()).ok()?;
    let ref_end_incl = ref_start.0.saturating_add(ref_len_u32.saturating_sub(1));
    let probe_u32 = u32::try_from(POA_INNER_PROBE_LEN).ok()?;

    let inner_left_ref = cluster
        .anchor_pos
        .0
        .saturating_sub(POA_INNER_REFINE_FLANK_BP)
        .max(outer_anchor_left.0);
    let inner_right_ref = cluster
        .anchor_end_pos
        .0
        .saturating_add(POA_INNER_REFINE_FLANK_BP)
        .min(outer_anchor_right_incl.0)
        .min(ref_end_incl);
    if inner_right_ref <= inner_left_ref.saturating_add(probe_u32) {
        return None;
    }

    let left_ref_off = usize::try_from(inner_left_ref.saturating_sub(ref_start.0)).ok()?;
    let left_ref_probe =
        ref_seq.get(left_ref_off..left_ref_off.checked_add(POA_INNER_PROBE_LEN)?)?;
    let delta_left = usize::try_from(inner_left_ref.saturating_sub(outer_anchor_left.0)).ok()?;
    let exp_q_left = outer_q_left.saturating_add(delta_left);
    let q_l_lo = exp_q_left
        .saturating_sub(POA_INNER_PROBE_QUERY_TOL)
        .max(outer_q_left);
    let q_l_hi = exp_q_left
        .saturating_add(POA_INNER_PROBE_QUERY_TOL)
        .min(outer_q_right_excl.saturating_sub(POA_INNER_PROBE_LEN));

    let mut best_q_l: Option<(usize, usize, usize)> = None;
    if q_l_lo <= q_l_hi {
        for cand_ql in q_l_lo..=q_l_hi {
            let Some(q_slice) = cons_seq.get(cand_ql..cand_ql.saturating_add(POA_INNER_PROBE_LEN))
            else {
                continue;
            };
            let Some(mm) =
                count_probe_mismatches_capped(q_slice, left_ref_probe, POA_INNER_PROBE_MAX_MM)
            else {
                continue;
            };
            let dist = cand_ql.abs_diff(exp_q_left);
            if best_q_l.is_none_or(|(b_mm, b_dist, _)| (mm, dist) < (b_mm, b_dist)) {
                best_q_l = Some((mm, dist, cand_ql));
            }
        }
    }
    let (_, _, locked_ql) = best_q_l?;

    let right_probe_start = inner_right_ref.checked_sub(probe_u32.saturating_sub(1))?;
    let right_ref_off = usize::try_from(right_probe_start.saturating_sub(ref_start.0)).ok()?;
    let right_ref_probe =
        ref_seq.get(right_ref_off..right_ref_off.checked_add(POA_INNER_PROBE_LEN)?)?;
    let delta_right =
        usize::try_from(outer_anchor_right_incl.0.saturating_sub(inner_right_ref)).ok()?;
    let exp_q_right_excl = outer_q_right_excl.saturating_sub(delta_right);
    let q_r_lo = exp_q_right_excl
        .saturating_sub(POA_INNER_PROBE_QUERY_TOL)
        .max(locked_ql.saturating_add(POA_INNER_PROBE_LEN));
    let q_r_hi = exp_q_right_excl
        .saturating_add(POA_INNER_PROBE_QUERY_TOL)
        .min(outer_q_right_excl);

    let mut best_q_r: Option<(usize, usize, usize)> = None;
    if q_r_lo <= q_r_hi {
        for cand_qr in q_r_lo..=q_r_hi {
            let Some(q_start) = cand_qr.checked_sub(POA_INNER_PROBE_LEN) else {
                continue;
            };
            let Some(q_slice) = cons_seq.get(q_start..cand_qr) else {
                continue;
            };
            let Some(mm) =
                count_probe_mismatches_capped(q_slice, right_ref_probe, POA_INNER_PROBE_MAX_MM)
            else {
                continue;
            };
            let dist = cand_qr.abs_diff(exp_q_right_excl);
            if best_q_r.is_none_or(|(b_mm, b_dist, _)| (mm, dist) < (b_mm, b_dist)) {
                best_q_r = Some((mm, dist, cand_qr));
            }
        }
    }
    let (_, _, locked_qr_excl) = best_q_r?;
    let inner_cons = cons_seq.get(locked_ql..locked_qr_excl)?;

    align_anchored_contig_to_ref_with_caps(
        ref_seq,
        ref_start,
        inner_cons,
        Pos1(inner_left_ref),
        Pos1(inner_right_ref),
        &POA_SV_ALIGN_CONFIG,
        sv_caps,
        locus,
    )
}

/// Aligns a direct explicit POA consensus (`INS <= 3,596 bp` or `DEL <= 3,072 bp`) to `reference`.
fn align_direct_poa_consensus(
    cons_seq: &[u8],
    cluster: &LongReadCluster,
    reference: &mut Reference,
    chr: &str,
    chr_len: u32,
    config: &Config,
    sv_caps: Option<&SvCapTelemetry>,
    locus: Option<&str>,
) -> Result<Option<AlignedSvEvent>, VardictError> {
    let flank_u32 = u32::try_from(DEFAULT_POA_FLANK_BP).unwrap_or(250);
    let req_lo = cluster
        .anchor_pos
        .0
        .min(cluster.ref_window_start.0)
        .saturating_sub(POA_DIRECT_REF_PAD_BP)
        .max(1);
    let req_hi = cluster
        .anchor_end_pos
        .0
        .max(cluster.ref_window_end.0)
        .saturating_add(POA_DIRECT_REF_PAD_BP);
    let Some((ref_seq, ref_start)) = load_contiguous_reference_span(
        reference,
        chr,
        chr_len,
        req_lo,
        req_hi,
        cluster.anchor_pos.0,
        cluster.anchor_end_pos.0,
        config,
    )?
    else {
        return Ok(None);
    };

    let exp_left = Pos1(
        cluster
            .ref_window_start
            .0
            .max(cluster.anchor_pos.0.saturating_sub(flank_u32))
            .min(cluster.anchor_pos.0)
            .max(ref_start.0),
    );
    let exp_right = Pos1(
        cluster
            .ref_window_end
            .0
            .min(cluster.anchor_end_pos.0.saturating_add(flank_u32))
            .max(cluster.anchor_end_pos.0),
    );
    let Some((q_l, anchor_left)) = lock_left_outer_probe(
        &ref_seq,
        ref_start,
        cons_seq,
        exp_left,
        cluster.anchor_pos,
        POA_OUTER_PROBE_SEARCH_TOL_BP,
    ) else {
        return Ok(None);
    };
    let Some((q_r_excl, anchor_right_incl)) = lock_right_outer_probe(
        &ref_seq,
        ref_start,
        cons_seq,
        exp_right,
        cluster.anchor_end_pos,
        POA_OUTER_PROBE_SEARCH_TOL_BP,
    ) else {
        return Ok(None);
    };
    if q_l >= q_r_excl || anchor_left.0 >= anchor_right_incl.0 {
        return Ok(None);
    }
    let Some(trimmed_cons) = cons_seq.get(q_l..q_r_excl) else {
        return Ok(None);
    };
    let Some(mut ev) = align_anchored_contig_to_ref_with_caps(
        &ref_seq,
        ref_start,
        trimmed_cons,
        anchor_left,
        anchor_right_incl,
        &POA_SV_ALIGN_CONFIG,
        sv_caps,
        locus,
    ) else {
        return Ok(None);
    };

    if ev.ref_allele.len() > 1 && ev.alt_allele.len() > 1 {
        if let Some(inner_ev) = try_refine_inner_poa_alignment(
            &ref_seq,
            ref_start,
            cons_seq,
            q_l,
            anchor_left,
            q_r_excl,
            anchor_right_incl,
            cluster,
            sv_caps,
            locus,
        ) {
            let pure_one_bp = inner_ev.ref_allele.len() == 1 || inner_ev.alt_allele.len() == 1;
            if pure_one_bp
                && sv_lengths_match_poa_ratio(inner_ev.sv_len.unsigned_abs(), cluster.mean_sv_len)
            {
                ev = inner_ev;
            }
        }
    }

    left_align_event_on_reference(&mut ev, reference, chr, chr_len, config)?;
    if cluster.kind == LongReadSvKind::Insertion
        && ev.ref_allele.len() == 1
        && ev.alt_allele.len() > 1
    {
        ev.kind = SvEventKind::Insertion;
    }
    Ok(Some(ev))
}

/// Split-anchor stitches left and right breakpoint reference blocks around a `> 3,072 bp` POA
/// deletion consensus (`~500 bp`), locking exact 5'-left-aligned `(del_start, del_end, del_len)`
/// in `O(1)` memory and materializing explicit or canonical `<DEL>` alleles per `sv_min_len`
/// and [`MAX_EXPLICIT_SV_SEQ_BP`].
fn align_large_del_poa_consensus(
    cons_seq: &[u8],
    cluster: &LongReadCluster,
    reference: &mut Reference,
    chr: &str,
    chr_len: u32,
    config: &Config,
    sv_caps: Option<&SvCapTelemetry>,
    locus: Option<&str>,
) -> Result<Option<AlignedSvEvent>, VardictError> {
    let bp_left = cluster.anchor_pos.0;
    let bp_right = cluster.anchor_end_pos.0;
    let span = bp_right.saturating_sub(bp_left);
    if span <= POA_SPLIT_DEL_MIN_SPAN_BP {
        return align_direct_poa_consensus(
            cons_seq, cluster, reference, chr, chr_len, config, sv_caps, locus,
        );
    }

    let cut_left = bp_left.saturating_add(POA_SPLIT_DEL_INNER_CUT_BP);
    let cut_right = bp_right.saturating_sub(POA_SPLIT_DEL_INNER_CUT_BP);
    if cut_right <= cut_left.saturating_add(1) {
        return Ok(None);
    }
    let excised_bp = cut_right.saturating_sub(cut_left).saturating_sub(1);

    let left_req_lo = bp_left.saturating_sub(POA_SPLIT_DEL_OUTER_PAD_BP).max(1);
    let right_req_hi = bp_right.saturating_add(POA_SPLIT_DEL_OUTER_PAD_BP);
    let Some((left_raw, left_start)) = load_contiguous_reference_span(
        reference,
        chr,
        chr_len,
        left_req_lo,
        cut_left,
        bp_left,
        cut_left,
        config,
    )?
    else {
        return Ok(None);
    };
    let Some((right_raw, right_start)) = load_contiguous_reference_span(
        reference,
        chr,
        chr_len,
        cut_right,
        right_req_hi,
        cut_right,
        bp_right,
        config,
    )?
    else {
        return Ok(None);
    };

    let Some(left_keep_len) = cut_left
        .checked_sub(left_start.0)
        .and_then(|d| usize::try_from(d).ok())
        .and_then(|d| d.checked_add(1))
    else {
        return Ok(None);
    };
    let Some(left_part) = left_raw.get(..left_keep_len) else {
        return Ok(None);
    };
    if right_start.0 != cut_right || right_raw.is_empty() {
        return Ok(None);
    }

    let mut stitched_ref = Vec::with_capacity(left_part.len().saturating_add(right_raw.len()));
    stitched_ref.extend_from_slice(left_part);
    stitched_ref.extend_from_slice(&right_raw);

    let flank_u32 = u32::try_from(DEFAULT_POA_FLANK_BP).unwrap_or(250);
    let exp_v_left = Pos1(
        cluster
            .ref_window_start
            .0
            .max(bp_left.saturating_sub(flank_u32))
            .min(bp_left)
            .max(left_start.0),
    );
    let raw_exp_right = cluster
        .ref_window_end
        .0
        .min(bp_right.saturating_add(flank_u32))
        .max(bp_right);
    let exp_v_right = Pos1(raw_exp_right.saturating_sub(excised_bp));
    let min_v_right = Pos1(bp_right.saturating_sub(excised_bp));
    let Some((q_l, v_anchor_left)) = lock_left_outer_probe(
        &stitched_ref,
        left_start,
        cons_seq,
        exp_v_left,
        Pos1(bp_left),
        POA_OUTER_PROBE_SEARCH_TOL_BP,
    ) else {
        return Ok(None);
    };
    let Some((q_r_excl, v_anchor_right_incl)) = lock_right_outer_probe(
        &stitched_ref,
        left_start,
        cons_seq,
        exp_v_right,
        min_v_right,
        POA_OUTER_PROBE_SEARCH_TOL_BP,
    ) else {
        return Ok(None);
    };
    if q_l >= q_r_excl || v_anchor_left.0 >= cut_left || v_anchor_right_incl.0 <= cut_left {
        return Ok(None);
    }
    let Some(trimmed_cons) = cons_seq.get(q_l..q_r_excl) else {
        return Ok(None);
    };

    let Some(stitched_ev) = align_anchored_contig_to_ref_with_caps(
        &stitched_ref,
        left_start,
        trimmed_cons,
        v_anchor_left,
        v_anchor_right_incl,
        &POA_SV_ALIGN_CONFIG,
        sv_caps,
        locus,
    ) else {
        return Ok(None);
    };
    if stitched_ev.sv_len >= 0 {
        return Ok(None);
    }
    let v_start = stitched_ev.pos.0;
    let Ok(v_ref_len_u32) = u32::try_from(stitched_ev.ref_allele.len()) else {
        return Ok(None);
    };
    let v_end_incl = v_start.saturating_add(v_ref_len_u32.saturating_sub(1));
    if v_start > cut_left || v_end_incl <= cut_left {
        return Ok(None);
    }

    let mut real_anchor_pos = v_start;
    let mut real_del_end = v_end_incl.saturating_add(excised_bp);
    let is_pure_del = stitched_ev.alt_allele.len() == 1
        && stitched_ev.ref_allele.first() == stitched_ev.alt_allele.first();
    if !is_pure_del {
        let net_del_u32 = real_del_end
            .saturating_sub(real_anchor_pos)
            .saturating_add(1)
            .saturating_sub(u32::try_from(stitched_ev.alt_allele.len()).unwrap_or(0));
        let Ok(net_del_i32) = i32::try_from(net_del_u32) else {
            return Ok(None);
        };
        if net_del_u32 < MIN_LOCAL_SV_INDEL_BP {
            return Ok(None);
        }
        let anchor_b = stitched_ev
            .ref_allele
            .first()
            .copied()
            .unwrap_or(b'N')
            .to_ascii_uppercase();
        return Ok(Some(AlignedSvEvent {
            pos: Pos1(real_anchor_pos),
            ref_allele: vec![anchor_b],
            alt_allele: b"<DEL>".to_vec(),
            kind: SvEventKind::Deletion,
            sv_len: -net_del_i32,
            score: stitched_ev.score,
            edit_distance: net_del_u32,
        }));
    }

    // Continue 5' parsimonious roll-back if a long repeat tract reached `left_start`.
    if canonical_left_align_enabled(config) && real_anchor_pos <= left_start.0 {
        while real_anchor_pos > 1 {
            if !config.reference.is_empty() {
                if reference.get_base(chr, real_anchor_pos).is_none() {
                    let lo = real_anchor_pos
                        .saturating_sub(LEFT_ALIGN_FETCH_CHUNK_BP)
                        .max(1);
                    let _ = ensure_overhang_reference_loaded(
                        chr,
                        lo,
                        real_anchor_pos.saturating_add(1),
                        chr_len,
                        config,
                        reference,
                    )?;
                }
                if reference.get_base(chr, real_del_end).is_none() {
                    let lo = real_del_end
                        .saturating_sub(LEFT_ALIGN_FETCH_CHUNK_BP)
                        .max(1);
                    let _ = ensure_overhang_reference_loaded(
                        chr,
                        lo,
                        real_del_end.saturating_add(1),
                        chr_len,
                        config,
                        reference,
                    )?;
                }
            }
            let (Some(b_anchor), Some(b_end)) = (
                reference
                    .get_base(chr, real_anchor_pos)
                    .and_then(normalize_fasta_anchor_byte),
                reference
                    .get_base(chr, real_del_end)
                    .and_then(normalize_fasta_anchor_byte),
            ) else {
                break;
            };
            if b_anchor != b_end {
                break;
            }
            let Some(prev_anchor) = real_anchor_pos.checked_sub(1) else {
                break;
            };
            if !config.reference.is_empty() && reference.get_base(chr, prev_anchor).is_none() {
                let lo = prev_anchor.saturating_sub(LEFT_ALIGN_FETCH_CHUNK_BP).max(1);
                let _ = ensure_overhang_reference_loaded(
                    chr,
                    lo,
                    prev_anchor.saturating_add(1),
                    chr_len,
                    config,
                    reference,
                )?;
            }
            if reference
                .get_base(chr, prev_anchor)
                .and_then(normalize_fasta_anchor_byte)
                .is_none()
            {
                break;
            }
            real_anchor_pos = prev_anchor;
            real_del_end = real_del_end.saturating_sub(1);
        }
    }

    let del_len_u32 = real_del_end.saturating_sub(real_anchor_pos);
    if del_len_u32 < MIN_LOCAL_SV_INDEL_BP {
        return Ok(None);
    }
    let Ok(del_len_i32) = i32::try_from(del_len_u32) else {
        return Ok(None);
    };
    let sv_min_cap_u32 = config
        .sv_min_len
        .min(u32::try_from(MAX_EXPLICIT_SV_SEQ_BP).unwrap_or(16_384));

    if del_len_u32 < sv_min_cap_u32 {
        let Some((full_ref, full_start)) = load_contiguous_reference_span(
            reference,
            chr,
            chr_len,
            real_anchor_pos,
            real_del_end,
            real_anchor_pos,
            real_del_end,
            config,
        )?
        else {
            return Ok(None);
        };
        let Some(expected_len) = usize::try_from(del_len_u32)
            .ok()
            .and_then(|d| d.checked_add(1))
        else {
            return Ok(None);
        };
        if full_start.0 == real_anchor_pos && full_ref.len() == expected_len {
            let ref_upper: Vec<u8> = full_ref.iter().map(|b| b.to_ascii_uppercase()).collect();
            let Some(&anchor_b) = ref_upper.first() else {
                return Ok(None);
            };
            return Ok(Some(AlignedSvEvent {
                pos: Pos1(real_anchor_pos),
                ref_allele: ref_upper,
                alt_allele: vec![anchor_b],
                kind: SvEventKind::Deletion,
                sv_len: -del_len_i32,
                score: stitched_ev.score,
                edit_distance: del_len_u32,
            }));
        }
    }

    let anchor_b = reference
        .get_base(chr, real_anchor_pos)
        .and_then(normalize_fasta_anchor_byte)
        .or_else(|| {
            stitched_ev
                .ref_allele
                .first()
                .map(|b| b.to_ascii_uppercase())
        })
        .unwrap_or(b'N');

    Ok(Some(AlignedSvEvent {
        pos: Pos1(real_anchor_pos),
        ref_allele: vec![anchor_b],
        alt_allele: b"<DEL>".to_vec(),
        kind: SvEventKind::Deletion,
        sv_len: -del_len_i32,
        score: stitched_ev.score,
        edit_distance: del_len_u32,
    }))
}

/// Verifies left/right flank anchors of a split-junction POA consensus (`INS > 3,596 bp`),
/// refines the 5'-left-aligned insertion coordinate, and constructs a canonical `<INS>` event
/// carrying `SVLEN = +median_ins_len` (`END = pos`).
fn align_split_junction_poa_consensus(
    sj: &crate::sv_poa::SplitJunctionConsensus,
    cluster: &LongReadCluster,
    reference: &mut Reference,
    chr: &str,
    chr_len: u32,
    config: &Config,
    sv_caps: Option<&SvCapTelemetry>,
    locus: Option<&str>,
) -> Result<Option<AlignedSvEvent>, VardictError> {
    if sj.consensus_ins_len < MIN_LOCAL_SV_INDEL_BP {
        return Ok(None);
    }
    let Ok(ins_len_i32) = i32::try_from(sj.consensus_ins_len) else {
        return Ok(None);
    };
    let req_lo = cluster
        .anchor_pos
        .0
        .saturating_sub(POA_SPLIT_INS_REF_PAD_BP)
        .max(1);
    let req_hi = cluster
        .anchor_end_pos
        .0
        .saturating_add(POA_SPLIT_INS_REF_PAD_BP);
    let Some((ref_seq, ref_start)) = load_contiguous_reference_span(
        reference,
        chr,
        chr_len,
        req_lo,
        req_hi,
        cluster.anchor_pos.0,
        cluster.anchor_end_pos.0,
        config,
    )?
    else {
        return Ok(None);
    };

    let flank_u32 = u32::try_from(DEFAULT_POA_FLANK_BP).unwrap_or(250);
    let exp_left = Pos1(
        cluster
            .ref_window_start
            .0
            .max(cluster.anchor_pos.0.saturating_sub(flank_u32))
            .min(cluster.anchor_pos.0)
            .max(ref_start.0),
    );
    let exp_right = Pos1(
        cluster
            .ref_window_end
            .0
            .min(cluster.anchor_end_pos.0.saturating_add(flank_u32))
            .max(cluster.anchor_end_pos.0),
    );
    let Some((q_l, left_anchor)) = lock_left_outer_probe(
        &ref_seq,
        ref_start,
        &sj.left.seq,
        exp_left,
        cluster.anchor_pos,
        POA_OUTER_PROBE_SEARCH_TOL_BP,
    ) else {
        return Ok(None);
    };
    let Some((q_r_excl, right_anchor_incl)) = lock_right_outer_probe(
        &ref_seq,
        ref_start,
        &sj.right.seq,
        exp_right,
        cluster.anchor_end_pos,
        POA_OUTER_PROBE_SEARCH_TOL_BP,
    ) else {
        return Ok(None);
    };
    if right_anchor_incl.0 <= left_anchor.0 {
        return Ok(None);
    }

    let left_slice = sj.left.seq.get(q_l..).unwrap_or(&[]);
    let right_slice = sj.right.seq.get(..q_r_excl).unwrap_or(&[]);
    let mut joined = Vec::with_capacity(left_slice.len().saturating_add(right_slice.len()));
    joined.extend_from_slice(left_slice);
    joined.extend_from_slice(right_slice);

    let mut ins_pos = cluster.anchor_pos;
    if let Some(mut ev) = align_anchored_contig_to_ref_with_caps(
        &ref_seq,
        ref_start,
        &joined,
        left_anchor,
        right_anchor_incl,
        &POA_SV_ALIGN_CONFIG,
        sv_caps,
        locus,
    ) {
        if ev.ref_allele.len() > 1 && ev.alt_allele.len() > 1 {
            if let Some(inner_ev) = try_refine_inner_poa_alignment(
                &ref_seq,
                ref_start,
                &joined,
                0,
                left_anchor,
                joined.len(),
                right_anchor_incl,
                cluster,
                sv_caps,
                locus,
            ) {
                if inner_ev.ref_allele.len() == 1 && inner_ev.sv_len > 0 {
                    ev = inner_ev;
                }
            }
        }
        left_align_event_on_reference(&mut ev, reference, chr, chr_len, config)?;
        if ev.sv_len > 0
            && ev.ref_allele.len() == 1
            && ev.pos.0.abs_diff(cluster.anchor_pos.0) <= DEFAULT_CLUSTER_POS_TOL_BP
        {
            ins_pos = ev.pos;
        }
    }

    let anchor_b = reference
        .get_base(chr, ins_pos.0)
        .and_then(normalize_fasta_anchor_byte)
        .unwrap_or(b'N');

    Ok(Some(AlignedSvEvent {
        pos: ins_pos,
        ref_allele: vec![anchor_b],
        alt_allele: b"<INS>".to_vec(),
        kind: SvEventKind::Insertion,
        sv_len: ins_len_i32,
        score: ins_len_i32,
        edit_distance: sj.consensus_ins_len,
    }))
}

fn build_poa_sample_alt_accum(stats: &ClusterSampleStats, config: &Config) -> SampleAltAccum {
    let mut accum = SampleAltAccum::default();
    accum
        .variation
        .reset_counts_compat(config.compat.reconcile_strand_and_hq_sums);
    let cnt = i32::try_from(stats.read_count).unwrap_or(i32::MAX);
    if cnt <= 0 {
        return accum;
    }
    let fwd = i32::try_from(stats.fwd_count).unwrap_or(0).clamp(0, cnt);
    let rev = cnt.saturating_sub(fwd);
    let hicnt = i32::try_from(stats.high_qual_count)
        .unwrap_or(0)
        .clamp(0, cnt);
    let locnt = cnt.saturating_sub(hicnt);
    let mean_q = stats.mean_base_qual();
    let mean_mq = stats.mean_mapq();
    let mean_pos = stats.mean_pos_from_end().max(f64::from(
        i32::try_from(MIN_EST_READ_VAR_OFFSET).unwrap_or(8),
    ));
    let cnt_f = f64::from(cnt);

    accum.variation.cnt = cnt;
    accum.variation.fwd = fwd;
    accum.variation.rev = rev;
    accum.variation.hicnt = hicnt;
    accum.variation.locnt = locnt;
    accum.variation.pmean = mean_pos * cnt_f;
    accum.variation.qmean = mean_q * cnt_f;
    accum.variation.mqmean = mean_mq * cnt_f;
    accum.variation.pstd = cnt >= 2;
    accum.variation.qstd = cnt >= 2;
    if cnt >= 2 {
        let df = f64::from(cnt - 1);
        accum.variation.p_m2 = df;
        accum.variation.q_m2 = df;
    }
    if stats.hp1 > 0 || stats.hp2 > 0 || stats.ps.total > 0 {
        let cap_u32 = u32::try_from(cnt).unwrap_or(0);
        let hp1 = stats.hp1.min(cap_u32);
        let hp2 = stats.hp2.min(cap_u32.saturating_sub(hp1));
        accum.variation.hp1 = hp1;
        accum.variation.hp2 = hp2;
        accum.variation.ps = stats.ps;
        if accum.variation.ps.total > cap_u32 && accum.variation.ps.total > 0 {
            let drop_f =
                (1.0 - (f64::from(cap_u32) / f64::from(accum.variation.ps.total))).clamp(0.0, 1.0);
            accum.variation.ps.scale_sub(drop_f);
        }
    }
    accum.mapped_alt_cnt = cnt;
    accum.oea_alt_cnt = 0;
    accum.mean_qual = mean_q;
    accum.mean_mapq = mean_mq;
    accum.median_margin = f64::from(LOCAL_SV_MIN_SCORE_MARGIN) * 2.0;
    accum
}

fn build_poa_ref_variation(
    span_counts: &SampleSpanCounts,
    ref_rd: u32,
    config: &Config,
) -> Variation {
    let rd_i32 = i32::try_from(ref_rd).unwrap_or(i32::MAX);
    if rd_i32 <= 0 {
        return Variation::new();
    }
    if span_counts.overlapping == 0 {
        return synthetic_ref_variation_from_count(rd_i32, config);
    }
    let mut rv = Variation::new();
    rv.reset_counts_compat(config.compat.reconcile_strand_and_hq_sums);
    let ov_f = f64::from(span_counts.overlapping);
    let rd_f = f64::from(rd_i32);
    let fwd = ((f64::from(span_counts.overlapping_fwd) * rd_f) / ov_f).round() as i32;
    let fwd_clamped = fwd.clamp(0, rd_i32);
    let rev = rd_i32.saturating_sub(fwd_clamped);
    let mean_mq = ((span_counts.overlapping_mapq_sum as f64) / ov_f).clamp(0.0, 255.0);
    let q = MISSING_QUAL_DEFAULT_PHRED.max(config.base_qual + DEFAULT_SYNTHETIC_REF_QUAL_PAD);

    rv.cnt = rd_i32;
    rv.fwd = fwd_clamped;
    rv.rev = rev;
    rv.hicnt = rd_i32;
    rv.locnt = 0;
    rv.pmean = DEFAULT_SYNTHETIC_REF_POS * rd_f;
    rv.qmean = q * rd_f;
    rv.mqmean = mean_mq * rd_f;
    rv.pstd = rd_i32 >= 2;
    rv.qstd = rd_i32 >= 2;
    rv
}

/// Reconstructs and aligns long-read POA SV candidates from `ctx.long_read_collector`
/// across all three size regimes (`INS <= 3,596 bp`, `DEL <= 3,072 bp`, `DEL > 3,072 bp`,
/// and `INS > 3,596 bp`), skipping collapsed-repeat sink bins.
fn discover_long_read_poa_candidates(
    ctx: &LocalSvContext,
    reference: &mut Reference,
    chr: &str,
    chr_len: u32,
    is_somatic: bool,
    config: &Config,
) -> Result<
    (
        LocalSvSummary,
        BTreeMap<CanonicalEventKey, DiscoveredCandidate>,
    ),
    VardictError,
> {
    let mut summary = LocalSvSummary::default();
    let mut deduped: BTreeMap<CanonicalEventKey, DiscoveredCandidate> = BTreeMap::new();
    let Some(ref lr_collector) = ctx.long_read_collector else {
        return Ok((summary, deduped));
    };

    if lr_collector.clusters_slice().is_empty() {
        return Ok((summary, deduped));
    }
    let clusters = lr_collector.sorted_cluster_refs();
    let mut poa_scratch = PoaDpScratch::new();
    let mut nearby_tumor_qhs: rustc_hash::FxHashSet<u64> = rustc_hash::FxHashSet::default();
    let mut nearby_normal_qhs: rustc_hash::FxHashSet<u64> = rustc_hash::FxHashSet::default();

    let min_reads_u32 = config.min_reads.max(1);
    let eff_min_mapq = effective_min_mapq(config);

    for (c_idx, &cluster) in clusters.iter().enumerate() {
        summary.windows_visited = summary.windows_visited.saturating_add(1);
        if cluster.mean_sv_len < MIN_LOCAL_SV_INDEL_BP {
            continue;
        }
        let tumor_active = cluster_sample_passes_intrinsic(
            &cluster.tumor_stats,
            min_reads_u32,
            eff_min_mapq,
            config,
        );
        let normal_active = is_somatic
            && cluster_sample_passes_intrinsic(
                &cluster.normal_stats,
                min_reads_u32,
                eff_min_mapq,
                config,
            );
        if !tumor_active && !normal_active {
            continue;
        }
        if cluster_tripped_sink(&ctx.sink_tracker, cluster) {
            summary.windows_sunk = summary.windows_sunk.saturating_add(1);
            if let Some(ref tel) = ctx.sv_caps {
                let loc = format!(
                    "{chr}:{}-{}",
                    cluster.anchor_pos.0,
                    cluster.anchor_end_pos.0.max(cluster.anchor_pos.0)
                );
                tel.record(SvCapCategory::SinkGuardLocalWindows, 1, Some(&loc));
            }
            continue;
        }
        summary.windows_assembled = summary.windows_assembled.saturating_add(1);

        let Some(consensus) =
            cluster.run_consensus_with_scratch(&DEFAULT_POA_CONFIG, &mut poa_scratch)?
        else {
            continue;
        };
        let poa_reads_dropped = match consensus {
            ClusterConsensus::Explicit(ref cons) => cons.total_reads_dropped() as u64,
            ClusterConsensus::SplitJunction(ref sj) => (sj.left.total_reads_dropped() as u64)
                .saturating_add(sj.right.total_reads_dropped() as u64),
        };
        if poa_reads_dropped > 0 {
            if let Some(ref tel) = ctx.sv_caps {
                let loc = format!(
                    "{chr}:{}-{}",
                    cluster.anchor_pos.0,
                    cluster.anchor_end_pos.0.max(cluster.anchor_pos.0)
                );
                tel.record(
                    SvCapCategory::PoaReadsCappedByNodes,
                    poa_reads_dropped,
                    Some(&loc),
                );
            }
        }
        let poa_loc = ctx.sv_caps.as_ref().map(|_| {
            format!(
                "{chr}:{}-{}",
                cluster.anchor_pos.0,
                cluster.anchor_end_pos.0.max(cluster.anchor_pos.0)
            )
        });
        let aligned_opt = match consensus {
            ClusterConsensus::Explicit(ref cons) => {
                if cluster.kind == LongReadSvKind::Deletion
                    && cluster.mean_sv_len > MAX_POA_DIRECT_DEL_BP
                {
                    align_large_del_poa_consensus(
                        &cons.seq,
                        cluster,
                        reference,
                        chr,
                        chr_len,
                        config,
                        ctx.sv_caps.as_deref(),
                        poa_loc.as_deref(),
                    )?
                } else {
                    align_direct_poa_consensus(
                        &cons.seq,
                        cluster,
                        reference,
                        chr,
                        chr_len,
                        config,
                        ctx.sv_caps.as_deref(),
                        poa_loc.as_deref(),
                    )?
                }
            }
            ClusterConsensus::SplitJunction(ref sj) => align_split_junction_poa_consensus(
                sj,
                cluster,
                reference,
                chr,
                chr_len,
                config,
                ctx.sv_caps.as_deref(),
                poa_loc.as_deref(),
            )?,
        };
        let Some(event) = aligned_opt else {
            continue;
        };
        if !is_eligible_local_sv_event(&event) {
            continue;
        }
        summary.events_scored = summary.events_scored.saturating_add(1);

        let locus_start = event.pos;
        let locus_end = if event.sv_len < 0 {
            Pos1(event.pos.0.saturating_add(event.sv_len.unsigned_abs()))
        } else {
            event.pos
        };
        let span_summary = lr_collector.summarize_locus(locus_start, locus_end, 0);

        let has_other_nearby = clusters.iter().enumerate().any(|(o_idx, &other)| {
            o_idx != c_idx
                && other.anchor_pos.0.abs_diff(cluster.anchor_pos.0) <= DEFAULT_CLUSTER_POS_TOL_BP
        });
        let (locus_tumor_alt, locus_normal_alt) = if has_other_nearby {
            nearby_tumor_qhs.clear();
            nearby_normal_qhs.clear();
            for &other in &clusters {
                if other.anchor_pos.0.abs_diff(cluster.anchor_pos.0) <= DEFAULT_CLUSTER_POS_TOL_BP {
                    nearby_tumor_qhs.extend(other.tumor_qname_hashes());
                    if is_somatic {
                        nearby_normal_qhs.extend(other.normal_qname_hashes());
                    }
                }
            }
            (
                u32::try_from(nearby_tumor_qhs.len()).unwrap_or(u32::MAX),
                u32::try_from(nearby_normal_qhs.len()).unwrap_or(u32::MAX),
            )
        } else {
            (
                cluster.tumor_stats.read_count,
                cluster.normal_stats.read_count,
            )
        };
        let tumor_ref_rd = span_summary
            .tumor
            .overlapping
            .saturating_sub(locus_tumor_alt);
        let normal_ref_rd = span_summary
            .normal
            .overlapping
            .saturating_sub(locus_normal_alt);

        let mut tumor_accum = build_poa_sample_alt_accum(&cluster.tumor_stats, config);
        tumor_accum.plat_counts = cluster.tumor_plat_counts.clone();
        let mut normal_accum = if is_somatic {
            build_poa_sample_alt_accum(&cluster.normal_stats, config)
        } else {
            SampleAltAccum::default()
        };
        if is_somatic {
            normal_accum.plat_counts = cluster.normal_plat_counts.clone();
        }
        let tumor_ref_var = build_poa_ref_variation(&span_summary.tumor, tumor_ref_rd, config);
        let normal_ref_var = if is_somatic {
            build_poa_ref_variation(&span_summary.normal, normal_ref_rd, config)
        } else {
            Variation::new()
        };

        let support = HaplotypeSupport {
            alt_vd: cluster.tumor_stats.read_count,
            ref_rd: tumor_ref_rd,
            alt_fwd: cluster.tumor_stats.fwd_count,
            alt_rev: cluster.tumor_stats.rev_count,
            normal_alt_vd: if is_somatic {
                cluster.normal_stats.read_count
            } else {
                0
            },
            normal_ref_rd: if is_somatic { normal_ref_rd } else { 0 },
            mean_mapq: cluster.tumor_stats.mean_mapq(),
            median_alt_margin: f64::from(LOCAL_SV_MIN_SCORE_MARGIN) * 2.0,
            passes_margin_gate: tumor_active,
        };

        let key_alt = if event.alt_allele.as_slice() == b"<INS>" {
            format!("<INS:{}>", event.sv_len).into_bytes()
        } else if event.alt_allele.as_slice() == b"<DEL>" {
            format!("<DEL:{}>", event.sv_len.unsigned_abs()).into_bytes()
        } else {
            event.alt_allele.clone()
        };
        let key: CanonicalEventKey = (event.pos, event.ref_allele.clone(), key_alt);
        let cand = DiscoveredCandidate {
            event,
            support,
            tumor_accum,
            normal_accum,
            tumor_ref_var,
            normal_ref_var,
            tumor_sv_seen: u64::from(cluster.tumor_stats.read_count),
            tumor_sv_retained: usize::try_from(cluster.tumor_stats.read_count).unwrap_or(0),
            normal_sv_seen: u64::from(cluster.normal_stats.read_count),
            normal_sv_retained: usize::try_from(cluster.normal_stats.read_count).unwrap_or(0),
            wt_downsampled: false,
            from_long_read_poa: true,
            poa_cluster_anchor_pos: Some(cluster.anchor_pos),
            poa_ref_window: Some((cluster.ref_window_start, cluster.ref_window_end)),
        };
        deduped
            .entry(key)
            .and_modify(|existing| {
                if cand.strength_key() > existing.strength_key() {
                    *existing = cand.clone();
                }
            })
            .or_insert(cand);
    }

    Ok((summary, deduped))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::config::COMPAT_OFF;
    use crate::postprocess::somatic::somatic_post_process_at;
    use crate::reference::LoadedRegion;
    use crate::stats::FisherExact;
    use crate::sv_asm::assemble_local_contigs_at_k;
    use crate::sv_collect::{MAX_LOGICAL_WINDOWS, MAX_WINDOW_BYTES};
    use crate::util::reverse_complement;
    use noodles::sam::alignment::record::cigar::op::Kind as CigarKind;
    use std::io::Write as _;

    /// Verbatim `GRCh38.d1.vd1.fa` `chr13:28033853-28034320` (`468 bp`, *FLT3* exons 14-15)
    /// reference slice from `m0_itd_calr.json`.
    const FLT3_START1: Pos1 = Pos1(28_033_853);
    const FLT3_END1: Pos1 = Pos1(28_034_320);
    const FLT3_REF_SEQ: &[u8] = b"GCATCTTTGTTGCTGTCCTTCCACTATACTGTACCTTTCAGCATTTTGACGGCAACCTGGATTGAGACTCCTGTTTTGCTAATTCCATAAGCTGTTGCGTTCATCACTTTTCCAAAAGCACCTGATCCTAGTACCTTCCCTGCAAAGACAAATGGTGAGTACGTGCATTTTAAAGATTTTCCAATGGAAAAGAAATGCTGCAGAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTACCATCTGTAGCTGGCTTTCATACCTAAATTGCTTCAGAGATGAAATGATGAGTCAGTTAGGAATAGGCAGTTCTGCAGATAGAGGAAAGAATAATGAATTTTTACCTTTGCTTTTACCTTTTTGTACTTGTGACAAA";

    /// Verbatim `GRCh38.d1.vd1.fa` `chr19:12943650-12943938` (`289 bp`, *CALR* exon 9)
    /// reference slice from `C06-D4 SRR30868984` (`m0_itd_calr.json`).
    const CALR_START1: Pos1 = Pos1(12_943_650);
    const CALR_END1: Pos1 = Pos1(12_943_938);
    const CALR_REF_SEQ: &[u8] = b"TGATGTCGGGGGCGGGCAGGGCTGGCAGGGGGCAAGGCCCTGAGGTGTGTGCTCTGCCTGCAGGCAGCAGAGAAACAAATGAAGGACAAACAGGACGAGGAGCAGAGGCTTAAGGAGGAGGAAGAAGACAAGAAACGCAAAGAGGAGGAGGAGGCAGAGGACAAGGAGGATGATGAGGACAAAGATGAGGATGAGGAGGATGAGGAGGACAAGGAGGAAGATGAGGAGGAAGATGTCCCCGGCCAGGCCAAGGACGAGCTGTAGAGAGGCCTGCCTCCAGGGCTGGACT";

    /// Verbatim `GRCh38.d1.vd1.fa` `chr1:33944-34144` (`201 bp`) subtelomeric reference slice
    /// from `m0_sink_dup.json` (`Issue #234`).
    const CHR1_SUBTEL_SEQ: &[u8] = b"GGTTCAAAGTCTTTGCTATTGTGAATACTGCCACAATAAACATACATGTGCATGTGTCTTTATAGTAGCACGATTTATAATCCTTTGGGTATATACCCTAAGACCTGGGACGCATTTAAAGCAGTGTGTAAAGAGACATTTATAGCACTAAATGCCCACAAGAGACCTCTGCCTGAGAACGTGGGTTTCAGCCTAAGAGTT";

    #[derive(Clone, Copy)]
    struct ClinicalReadTuple {
        qname: &'static str,
        flags: u16,
        pos: u32,
        mapq: u8,
        cigar: &'static [(u32, CigarKind)],
        seq: &'static [u8],
        qual: &'static [u8],
    }

    /// Verbatim `C08-D3 SRR15006484` `57 bp` *FLT3*-ITD (`6` mutant reads, `119-120 bp`) plus
    /// `4` `C08-D3` WT controls (`SRR15006418` `101 bp`, `SRR15006504` `114 bp`, `SRR15006376` `149 bp`).
    const SRR15006484_57BP_COHORT: &[ClinicalReadTuple] = &[
        ClinicalReadTuple { qname: "SRR15006484.3789326", flags: 83, pos: 28_034_106, mapq: 60, cigar: &[(77, CigarKind::Match), (43, CigarKind::SoftClip)], seq: b"ACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGG", qual: b"EEEEEAEEEEEEEEEEEEEAAEAEEAEEEAAAEEEEEAAE<EEEEEEE<EEEEEEEEEEEEEEEAEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA" },
        ClinicalReadTuple { qname: "SRR15006484.4704274", flags: 99, pos: 28_034_109, mapq: 60, cigar: &[(74, CigarKind::Match), (45, CigarKind::SoftClip)], seq: b"CCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAG", qual: b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEAEEEEEEEEEEEEEEEEEEE/EEEEEEEEE//EEEE6EEAEE/E/EEEEE//<AEEA/EE<AEE/A6AAAEEEEEEEE<AEE" },
        ClinicalReadTuple { qname: "SRR15006484.3273711", flags: 83, pos: 28_034_106, mapq: 60, cigar: &[(77, CigarKind::Match), (43, CigarKind::SoftClip)], seq: b"ACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGG", qual: b"AEA<EEEAE/EEEEEEEEE/AAEEAEEEEEEEEEEEAEAEEEEAE<EEEAEEEEEEAEAEE<EE<<EEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA" },
        ClinicalReadTuple { qname: "SRR15006484.4398611", flags: 83, pos: 28_034_106, mapq: 60, cigar: &[(77, CigarKind::Match), (43, CigarKind::SoftClip)], seq: b"ACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGG", qual: b"EEAE<<E</<<EAEEEEEEEEEA/EEE/EEE/EEEE/EAE/EE/EE/EEEEEEEEEEAE6E/EEE6/A6/EEEEE/EEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEAAAAA" },
        ClinicalReadTuple { qname: "SRR15006484.4311935", flags: 99, pos: 28_034_110, mapq: 60, cigar: &[(73, CigarKind::Match), (46, CigarKind::SoftClip)], seq: b"CCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGC", qual: b"/AAAAEEEEAEEEEEEEE/EEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEAEEEEEEEEEEEEEE/AEEEEA/<E////A/EEEEE//AEEEA</EE/EE<EEEEE//" },
        ClinicalReadTuple { qname: "SRR15006484.3963661", flags: 83, pos: 28_034_106, mapq: 60, cigar: &[(77, CigarKind::Match), (43, CigarKind::SoftClip)], seq: b"ACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGG", qual: b"/EEAE///EEEE<EA/EEEEE/AE/AE/A/EEEAEE/AAE/AE6A<EE</A/AEEEEEEAAEEEAAEE//EAEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEAEAAAAA" },
        ClinicalReadTuple { qname: "SRR15006418.10213772", flags: 147, pos: 28_034_081, mapq: 60, cigar: &[(101, CigarKind::Match)], seq: b"CCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTG", qual: b"AEEEEEEEEEEEEEEEEEEEE<EEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA" },
        ClinicalReadTuple { qname: "SRR15006418.10610291", flags: 147, pos: 28_034_081, mapq: 60, cigar: &[(101, CigarKind::Match)], seq: b"CCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTG", qual: b"EEEEEEEEAEEEEEAEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEAEEAEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA" },
        ClinicalReadTuple { qname: "SRR15006504.1380517", flags: 83, pos: 28_033_842, mapq: 60, cigar: &[(114, CigarKind::Match)], seq: b"CCCATTTTTGGGCATCTTTGTTGCTGTCCTTCCACTATACTGTACCTTTCAGCATTTTGACGGCAACCTGGATTGAGACTCCTGTTTTGCTAATTCCATAAGCTGTTGCGTTCA", qual: b"EEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA" },
        ClinicalReadTuple { qname: "SRR15006376.992695", flags: 163, pos: 28_033_842, mapq: 60, cigar: &[(149, CigarKind::Match)], seq: b"CCCATTTTTGGGCATCTTTGTTGCTGTCCTTCCACTATACTGTACCTTTCAGCATTTTGACGGCAACCTGGATTGAGACTCCTGTTTTGCTAATTCCATAAGCTGTTGCGTTCATCACTTTTCCAAAAGCACCTGATCCTAGTACCTTC", qual: b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEAEEEEEEEEEAEAEEEEEEEEEEEEEAEE<EEEEEEEEEEEAEEEE<EEEEEEAEEEEAEEEEEE6EEA" },
    ];

    /// Verbatim `C08-D3 SRR15006504` `69 bp` *FLT3*-ITD (`67 bp` dup + `"GG"` spacer, `RL = 150`).
    const SRR15006504_69BP_MUT: &[ClinicalReadTuple] = &[
        ClinicalReadTuple { qname: "SRR15006504.2540460", flags: 83, pos: 28_034_116, mapq: 60, cigar: &[(40, CigarKind::SoftClip), (110, CigarKind::Match)], seq: b"CGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTGGGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTACCATCTGTAGCTGGCTTTCATACCTAAATTGCTTCAGAGATG", qual: b"</AA//E/EEAEAE/<<///A<EEEAE//EAEAE/AA/A<EEAE/EEEEEEEEEEEEEEEEEEEAEE/EEEEEEEEAEEEEE/EEEEEEEEEEEEEE/E/EEEEEEEEEEEEEEEEE6EEEEE6EEAEEEEEEEEEEAEEEEEEEAAAAA" },
        ClinicalReadTuple { qname: "SRR15006504.530345", flags: 99, pos: 28_034_116, mapq: 60, cigar: &[(40, CigarKind::SoftClip), (110, CigarKind::Match)], seq: b"CGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTGGGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATATGAGCAGCCTGTCAACTGTACCATATGTTGATGGCTTTCATAGCTAAATTGATTCAGAGATG", qual: b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEA//E//E////EE////EEE<//AA/AA////<EAEE//AE///E/E/A//////E<///E/6////E/E/////A//////E///E////A///</E/E//EEA//////E" },
        ClinicalReadTuple { qname: "SRR15006504.1202898", flags: 147, pos: 28_034_083, mapq: 60, cigar: &[(100, CigarKind::Match), (50, CigarKind::SoftClip)], seq: b"AAACTCTAAATTTTCTCTTGGAAACTCCAATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGACGTACTCATTATCTGAGGAGCCGGTCACCTGTGGGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATC", qual: b"E<E//A/<<<EAEE<EAAE<<AE//EA</EEAE/E<A/EEEA/EA</EAEEAA/AEEEEEE</EEA/E/AEEEEEEE/AEAEAA<EEAAE</EE/EEEEEE<EAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA" },
        ClinicalReadTuple { qname: "SRR15006504.2470170", flags: 147, pos: 28_034_083, mapq: 60, cigar: &[(100, CigarKind::Match), (50, CigarKind::SoftClip)], seq: b"AAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTGGGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATC", qual: b"</AEAA//EE/////<EEE//EEEA////EE<E/EE/EAE/EAEA</EEEEEEAAEE</EE/EEAEAEEAEEEEEEEAEEEEE/E<EEEEEE6EEEE/AEE/EEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEAAAAA" },
        ClinicalReadTuple { qname: "SRR15006504.1640825", flags: 147, pos: 28_034_075, mapq: 60, cigar: &[(108, CigarKind::Match), (42, CigarKind::SoftClip)], seq: b"TTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTGGGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTAC", qual: b"EAA<//A<E/EEA/<6AE</EEAEEAE//EEEEEA//EAEA/EEAEEE</EAEEAEEEEEE<EEEEEEE</AEA/<<A/EEEE<E/EEAE/AAAE/EE//EEEEE<AE//EEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA" },
        ClinicalReadTuple { qname: "SRR15006504.1028486", flags: 83, pos: 28_034_075, mapq: 60, cigar: &[(108, CigarKind::Match), (42, CigarKind::SoftClip)], seq: b"TTCTTACCAAACTATAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTGGGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTAC", qual: b"EEEA////E/EEE/E//EAE///EEA/EEEEEAE/EEEEEAEEA/A/<///E/EEEEA//EEEEE/AEEEE/EEAE/E/AEEEAEEEEAEEAEEEA/EA/EEEEE//EEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEAAAAA" },
    ];

    /// Verbatim `C08-D3 SRR15006376` `75 bp` *FLT3*-ITD (`72 bp` dup + `"CAT"` spacer).
    const SRR15006376_75BP_MUT: &[ClinicalReadTuple] = &[
        ClinicalReadTuple { qname: "SRR15006376.1176425", flags: 147, pos: 28_034_045, mapq: 60, cigar: &[(109, CigarKind::Match), (40, CigarKind::SoftClip)], seq: b"AAATGCTGCAGAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTCATCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAG", qual: b"A/E//EEEEE/EE//A/EAE<AE/////E///E/EEA<EA</AE<<E/E/EEEEEEEE<EAEEEE/AEEEEEEEAEEEEEEE//E//EEEEEEE/EEE/EEAAAEEEEEEAEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA" },
        ClinicalReadTuple { qname: "SRR15006376.1441559", flags: 163, pos: 28_034_082, mapq: 60, cigar: &[(47, CigarKind::SoftClip), (102, CigarKind::Match)], seq: b"CCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTCATCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTAATTATCTGAGGAGACGGTCACATGTA", qual: b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEE<EEEA/EEEEAEAEEEEEAEE/AEAA//EEEE//EAEEEAE//<<EEAEEE///EAEA/<EE/EE//<EEAE/AA/<//EAE////E/EE//</EEEE//E/E/" },
        ClinicalReadTuple { qname: "SRR15006376.1974693", flags: 147, pos: 28_034_044, mapq: 60, cigar: &[(110, CigarKind::Match), (40, CigarKind::SoftClip)], seq: b"TAAATGCTGCAGAAACATTTGGCACATTCCTTTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTCATCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAG", qual: b"/EEE///////EEE/EEE/</EA/E//EAA//A6/<EAEA/EEEEEEE</EAEEE//EEAE/EEEAEEE/EEEE<A/EEEAEE/EEAEEAEEEEEE/EEEEEEE/EEEEE//EEEAEEEAAEEEEEE/EEEEEEEEEEEEEEEEEAAAAA" },
        ClinicalReadTuple { qname: "SRR15006376.321002", flags: 99, pos: 28_034_082, mapq: 60, cigar: &[(47, CigarKind::SoftClip), (102, CigarKind::Match)], seq: b"CCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTCATCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTA", qual: b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEA/EEEA//EEE/E6/AEAEE/E//EE///AEE<A/EEAEE/E///AEEEEEE///66A///EE/AE//AAAEE/EA///<AAA<///E<EEA/E////6A6//EA" },
        ClinicalReadTuple { qname: "SRR15006376.920834", flags: 147, pos: 28_034_044, mapq: 60, cigar: &[(110, CigarKind::Match), (40, CigarKind::SoftClip)], seq: b"TAAATGCTGCAGAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTCATCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAG", qual: b"//EEA//A//E/<E//E//E//AE///A/</<EAA<E/6//E/E/<E//AEEEAEE<EE/A/AAAE/<AEE//E/AEEEE//EAE//AEEE/E<E/AEAEE6/AE/EEEEEE6EEEEEEEEEEEEEEEEEEEE<EEEEEEEEEEEAAAAA" },
        ClinicalReadTuple { qname: "SRR15006376.2346374", flags: 147, pos: 28_034_045, mapq: 60, cigar: &[(109, CigarKind::Match), (41, CigarKind::SoftClip)], seq: b"AAATGCTGCAGAATCATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGTAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTCATCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGA", qual: b"EE//<E<E/EEEE//A//A/E<A/A/E<A</EE<AA/E/AE6EE/E////EEEE//EEE/E/AEEEEEEE/EEE/EEEE</AEE/E//A//</AE//EEEE////EA/E/A/EE/EEEEEEEEEEEEEEEEE/EEAEEEEEEAEEAAAAA" },
    ];

    /// Verbatim `C08-D3 SRR15006376` `126 bp` *FLT3*-ITD (`125 bp` dup + `"G"` spacer).
    const SRR15006376_126BP_MUT: &[ClinicalReadTuple] = &[
        ClinicalReadTuple { qname: "SRR15006376.1141173", flags: 147, pos: 28_034_110, mapq: 60, cigar: &[(70, CigarKind::Match), (65, CigarKind::SoftClip)], seq: b"CCATTTGAGAGCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCGGAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAG", qual: b"E/AEE/EEEE/E<AAE/EAEAA/EEEEEE<<E/<<AAE<EEAEEAAEAEEEA<E/EEE//EAEAE//EAE/EE6EEEEEEEEEEAEE/EE/E/EEEE//EEEEAEEEEEEEE/AEEA/EEEEEEEEEEEEAAAAA" },
        ClinicalReadTuple { qname: "SRR15006376.965751_R1", flags: 99, pos: 28_034_090, mapq: 60, cigar: &[(90, CigarKind::Match), (30, CigarKind::SoftClip)], seq: b"AAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCGGAAACATTTGGCACATTCCATTCTTACCA", qual: b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEAEEEEEEEAEEEEEEEEEEEEEEEEEEEE<E<EEEEEAEEEEEEEEEEEAEEEEEEEEAEEEEEEE6E" },
        ClinicalReadTuple { qname: "SRR15006376.1338164_R2", flags: 147, pos: 28_034_055, mapq: 60, cigar: &[(14, CigarKind::SoftClip), (101, CigarKind::Match)], seq: b"GGAGCCGGTCACCGGAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTAC", qual: b"AE<AEAAAEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA" },
        ClinicalReadTuple { qname: "SRR15006376.965751_R2", flags: 147, pos: 28_034_090, mapq: 60, cigar: &[(90, CigarKind::Match), (30, CigarKind::SoftClip)], seq: b"AAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCGGAAACATTTGGCACATTCCATTCTTACCA", qual: b"EEEEEEEEEEEEEEEEEEEEAEEEEEEEEE<EEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEE/EEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA" },
        ClinicalReadTuple { qname: "SRR15006376.1338164_R1", flags: 99, pos: 28_034_055, mapq: 60, cigar: &[(14, CigarKind::SoftClip), (101, CigarKind::Match)], seq: b"GGAGCCGGTCACCGGAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTAC", qual: b"AAAAAEEEEEEAEEEEEAEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEE/EEEEEEEEEEEEEEEEAEEEEEEEEEAEAEEEEEEEEEEAEAEAEEEEEEEEEAEEEE/EEEEEE" },
        ClinicalReadTuple { qname: "SRR15006376.189522", flags: 83, pos: 28_034_052, mapq: 60, cigar: &[(128, CigarKind::Match), (12, CigarKind::SoftClip)], seq: b"GCAGAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCGGAAACATTTGG", qual: b"EEEEEEEEEEEEAEEEEEAEEEEEEAE/EEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA" },
    ];

    /// Verbatim `C08-D3 SRR15006376` `213 bp` *FLT3*-ITD (`206 bp` dup + `"CGGGGGT"` spacer).
    const SRR15006376_213BP_MUT: &[ClinicalReadTuple] = &[
        ClinicalReadTuple { qname: "SRR15006376.2991579", flags: 99, pos: 28_033_947, mapq: 60, cigar: &[(51, CigarKind::SoftClip), (99, CigarKind::Match)], seq: b"CCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGCGGGGGTTTGCGTTCATCACTTTTCCAAAAGCACCTGATCCTAGTACCTTCCCTGCAAAGACAAATGGTGAGTACGTGCATTTTAAAGATTTTCCAATGGAAAAGA", qual: b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEE/EEEEEEEEEEEEEEEEAEEEEEEEEEAEEEEEEEEEEEEEEEEEEAEEEEEEAEEEEEEEEEEEEEEEEEEE<EEEAEEEEE/EAEEEAEEEEAEEEEEEEEEE" },
        ClinicalReadTuple { qname: "SRR15006376.2284443_R1", flags: 83, pos: 28_033_947, mapq: 60, cigar: &[(40, CigarKind::SoftClip), (110, CigarKind::Match)], seq: b"TCATATTCATATTCTCTGAAATCAACGTAGAAGCGGGGGTTTGCGTTCATCACTTTTCCAAAAGCACCTGATCCTAGTACCTTCCCTGCAAAGACAAATGGTGAGTACGTGCATTTTAAAGATTTTCCAATGGAAAAGAAATGCTGCAGA", qual: b"EEEEE<EEE<EAAEEEAEEEAEEEEEEEEEE<EE<EEEEEEAEEA//EEE<AEEEEE/EEEAEEEEEAEE/EEEEEAEEEEEEEEE/EEEEEEEEEEEEEEAEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEAEA6AAA" },
        ClinicalReadTuple { qname: "SRR15006376.2284443_R2", flags: 163, pos: 28_034_055, mapq: 60, cigar: &[(98, CigarKind::Match), (51, CigarKind::SoftClip)], seq: b"GAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGCGGGGGTTTGCGTTCATCACTTTTCCAAAAGCACCTGATCCTAGTACCTTC", qual: b"AAAAAEEEEEEEEEEEEEEEEE<EEEEEEEEEEEEEEEEEAAEEEEEEEEEAEEAEEEEEEEEEEEEEEEAEEAEEEAEEEEEEEEEEEEEEEEEEEEEEEAAEEEEEEEAEEAEAEAEAEEEEAEAEAEEEE</AEEEEEEEEEEEEE" },
        ClinicalReadTuple { qname: "SRR15006376.2555114", flags: 99, pos: 28_033_947, mapq: 60, cigar: &[(63, CigarKind::SoftClip), (86, CigarKind::Match)], seq: b"CTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGCGGGGGTTTGCGTTCATCACTTTTCCAAAAGCACCTGATCCTAGTACCTTCCCTGCAAAGACAAATGGTGAGTACGTGCATTTTAAAGATTTT", qual: b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEE6EEE/EEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEAEEEEEEEEEEEEEEAEAEE/EEEEEEEEAAAEEEEEEEEEEEEEEEEEEEA<EAAEAEAE" },
        ClinicalReadTuple { qname: "SRR15006376.657611", flags: 99, pos: 28_033_947, mapq: 60, cigar: &[(50, CigarKind::SoftClip), (100, CigarKind::Match)], seq: b"CCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGCGGGGGTTTGCGTTCATCACTTTTCCAAAAGCACCTGATCCTAGTACCTTCCCTGCAAAGACAAATGGTGAGTACGTGCATTTTAAAGATTTTCCAATGGAAAAGAA", qual: b"AAAAAEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEE<EEAEEEEEEEEEEEEEEEEEE66EEAEEEEEEEEEEEEEEEEEEEEEEEEEEE//EEEEEEEEE<EEEEEEEAE<EEEEEE" },
        ClinicalReadTuple { qname: "SRR15006376.646184", flags: 99, pos: 28_033_947, mapq: 60, cigar: &[(63, CigarKind::SoftClip), (86, CigarKind::Match)], seq: b"CTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGCGGGGGTTTGCGTTCATCACTTTTCCAAAAGCACCTGATCCTAGTACCTTCCCTGCAAAGACAAATGGTGAGTACGTGCATTTTAAAGATTTT", qual: b"AAAAAEEEEEEEEEAEE/EEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEAEEEEEEEEE<EEEEAEEEEEEAEEEEAEEEEEEEEEAE<6EEEEEEEEEEEAAEEEAEAEE<EEEEE<EEEEEAAEEAAEEE" },
    ];

    /// Verbatim `C06-D4 SRR30868984` Type-1 *CALR* `52D` (`6` mutant reads at `pos = 12943696`
    /// presented with `55M95S` soft-clips from CRAM `55M52D95M`, plus `3` `151M` WT reads).
    const SRR30868984_CALR_52D: &[ClinicalReadTuple] = &[
        ClinicalReadTuple { qname: "SRR30868984.322329", flags: 99, pos: 12_943_696, mapq: 60, cigar: &[(55, CigarKind::Match), (95, CigarKind::SoftClip)], seq: b"GTGTGCTCTGCCTGCAGGCAGCAGAGAAACAAATGAAGGACAAACAGGACGAGGAGCAGAGGACAAGGAGGATGATGAGGACAAAGATGAGGATGAGGAGGATGAGGAGGACAAGGAGGAAGATGAGGAGGAAGATGTCCCCGGCCAGGC", qual: b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF" },
        ClinicalReadTuple { qname: "SRR30868984.563853", flags: 99, pos: 12_943_696, mapq: 60, cigar: &[(55, CigarKind::Match), (95, CigarKind::SoftClip)], seq: b"GTGTGCTCTGCCTGCAGGCAGCAGAGAAACAAATGAAGGACAAACAGGACGAGGAGCAGAGGACAAGGAGGATGATGAGGACAAAGATGAGGATGAGGAGGATGAGGAGGACAAGGAGGAAGATGAGGAGGAAGATGTCCCCGGCCAGGC", qual: b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFAFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF" },
        ClinicalReadTuple { qname: "SRR30868984.908487", flags: 99, pos: 12_943_696, mapq: 60, cigar: &[(55, CigarKind::Match), (95, CigarKind::SoftClip)], seq: b"GTGTGCTCTGCCTGCAGGCAGCAGAGAAACAAATGAAGGACAAACAGGACGAGGAGCAGAGGACAAGGAGGATGATGAGGACAAAGATGAGGATGAGGAGGATGAGGAGGACAAGGAGGAAGATGAGGAGGAAGATGTCCCCGGCCAGGC", qual: b"AFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFAFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF" },
        ClinicalReadTuple { qname: "SRR30868984.169400", flags: 97, pos: 12_943_696, mapq: 60, cigar: &[(55, CigarKind::Match), (95, CigarKind::SoftClip)], seq: b"GTGTGCTCTGCCTGCAGGCAGCAGAGAAACAAATGAAGGACAAACAGGACGAGGAGCAGAGGACAAGGAGGATGATGAGGACAAAGATGAGGATGAGGAGGATGAGGAGGACAAGGAGGAAGATGAGGAGGAAGATGTCCCCGGCCAGGC", qual: b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF6FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF" },
        ClinicalReadTuple { qname: "SRR30868984.279745", flags: 163, pos: 12_943_696, mapq: 60, cigar: &[(55, CigarKind::Match), (95, CigarKind::SoftClip)], seq: b"GTGTGCTCTGCCTGCAGGCAGCAGAGAAACAAATGAAGGACAAACAGGACGAGGAGCAGAGGACAAGGAGGATGATGAGGACAAAGATGAGGATGAGGAGGATGAGGAGGACAAGGAGGAAGATGAGGAGGAAGATGTCCCCGGCCAGGC", qual: b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF=FF=FFFF" },
        ClinicalReadTuple { qname: "SRR30868984.972623", flags: 99, pos: 12_943_696, mapq: 60, cigar: &[(55, CigarKind::Match), (95, CigarKind::SoftClip)], seq: b"GTGTGCTCTGCCTGCAGGCAGCAGAGAAACAAATGAAGGACAAACAGGACGAGGAGCAGAGGACAAGGAGGATGATGAGGACAAAGATGAGGATGAGGAGGATGAGGAGGACAAGGAGGAAGATGAGGAGGAAGATGTCCCCGGCCAGGG", qual: b"AFFFFFFFFFFFFFFFFFFFFFFFFFF=FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFAFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF" },
        ClinicalReadTuple { qname: "SRR30868984.10127", flags: 99, pos: 12_943_705, mapq: 60, cigar: &[(151, CigarKind::Match)], seq: b"GCCTGCAGGCAGCAGAGAAACAAATGAAGGACAAACAGGACGAGGAGCAGAGGCTTAAGGAGGAGGAAGAAGACAAGAAACGCAAAGAGGAGGAGGAGGCAGAGGACAAGGAGGATGATGAGGACAAAGATGAGGATGAGGAGGATGAGGA", qual: b"FAFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFAFFFFFFFFFFFFFFFFFFFFFF6FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF" },
        ClinicalReadTuple { qname: "SRR30868984.360116", flags: 99, pos: 12_943_705, mapq: 60, cigar: &[(151, CigarKind::Match)], seq: b"GCCTGCAGGCAGCAGAGAAACAAATGAAGGACAAACAGGACGAGGAGCAGAGGCTTAAGGAGGAGGAAGAAGACAAGAAACGCAAAGAGGAGGAGGAGGCAGAGGACAAGGAGGATGATGAGGACAAAGATGAGGATGAGGAGGATGAGGA", qual: b"AAFFFFFFFFFFFFFFFFFFFFFFFFFFFF6FFFFFFFF6FFFFFFFFFFFFFFAFFFFFFFFFFFFFFFFFFFFFFFF6FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFAFAFFFFFFFFFFFFFA" },
        ClinicalReadTuple { qname: "SRR30868984.803402", flags: 99, pos: 12_943_705, mapq: 60, cigar: &[(151, CigarKind::Match)], seq: b"GCCTGCAGGCAGCAGAGAAACAAATGAAGGACAAACAGGACGAGGAGCAGAGGCTTAAGGAGGAGGAAGAAGACAAGAAACGCAAAGAGGAGGAGGAGGCAGAGGACAAGGAGGATGATGAGGACAAAGATGAGGATGAGGAGGATGAGGA", qual: b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF" },
    ];

    fn make_in_memory_reference(chr: &str, start: Pos1, seq: &[u8]) -> Reference {
        let end = Pos1(start.0 + (seq.len() as u32) - 1);
        let mut reference = Reference::new();
        reference.loaded_regions.push(LoadedRegion {
            chr: chr.to_string(),
            sequence_start: start.0,
            sequence_end: end.0,
        });
        reference
            .reference_sequences
            .insert(chr.to_string(), seq.to_vec());
        reference.region_sequences.push(seq.to_vec());
        reference
    }

    fn write_indexed_fasta(dir: &std::path::Path, contig: &str, seq: &[u8]) -> std::path::PathBuf {
        let fa_path = dir.join("real_grch38_slice.fa");
        let fai_path = dir.join("real_grch38_slice.fa.fai");
        let mut fa = std::fs::File::create(&fa_path).unwrap();
        writeln!(fa, ">{contig}").unwrap();
        fa.write_all(seq).unwrap();
        fa.write_all(b"\n").unwrap();

        let header_len = contig.len() + 2;
        let mut fai = std::fs::File::create(&fai_path).unwrap();
        writeln!(
            fai,
            "{contig}\t{}\t{header_len}\t{}\t{}",
            seq.len(),
            seq.len(),
            seq.len() + 1
        )
        .unwrap();
        fa_path
    }

    fn tuple_to_sam_record(chr: &str, t: &ClinicalReadTuple) -> SamRecord {
        let r_span: u32 = t
            .cigar
            .iter()
            .filter_map(|&(len, kind)| match kind {
                CigarKind::Match
                | CigarKind::SequenceMatch
                | CigarKind::SequenceMismatch
                | CigarKind::Deletion
                | CigarKind::Skip => Some(len),
                _ => None,
            })
            .sum::<u32>()
            .max(1);
        SamRecord {
            name: t.qname.as_bytes().to_vec(),
            flags: t.flags,
            reference_name: Some(chr.to_string()),
            alignment_start: Some(Pos1(t.pos)),
            alignment_end: Some(Pos1(t.pos + r_span - 1)),
            mapping_quality: Some(t.mapq),
            cigar: t.cigar.to_vec(),
            sequence: t.seq.to_vec(),
            quality_scores: t.qual.to_vec(),
            mate_reference_name: Some("=".to_string()),
            mate_alignment_start: Some(Pos1(t.pos)),
            mq: Some(t.mapq),
            nm: Some(0),
            ..SamRecord::default()
        }
    }

    fn tuple_to_placed_oea_record(chr: &str, t: &ClinicalReadTuple, rc: bool) -> SamRecord {
        let mut seq = t.seq.to_vec();
        let mut qual = t.qual.to_vec();
        if rc {
            reverse_complement(&mut seq);
            qual.reverse();
        }
        SamRecord {
            name: format!("{}.oea", t.qname).into_bytes(),
            flags: 0x0045, // paired (0x1) + unmapped (0x4) + R1 (0x40), mate mapped
            reference_name: Some(chr.to_string()),
            alignment_start: Some(Pos1(t.pos)),
            alignment_end: None,
            mapping_quality: Some(0),
            cigar: Vec::new(),
            sequence: seq,
            quality_scores: qual,
            mate_reference_name: Some("=".to_string()),
            mate_alignment_start: Some(Pos1(t.pos)),
            mq: Some(t.mapq),
            nm: None,
            ..SamRecord::default()
        }
    }

    fn compat_off_config() -> Config {
        Config {
            compat: COMPAT_OFF,
            ..Config::default()
        }
    }

    /// Real-data provenance:
    /// All 5 missed clinical `C08-D3` AML *FLT3*-ITDs (`57 bp` `SRR15006484`, `69 bp`
    /// `SRR15006504`, and co-occurring `75 bp`, `126 bp`, `213 bp` `SRR15006376`) on verbatim
    /// `GRCh38` `chr13:28033853-28034320` (`m0_itd_calr.json`).
    #[test]
    fn c08_d3_all_five_missed_flt3_itds_single_sample_and_symbolic_sv_min_len() {
        let cfg = compat_off_config();
        let region = Region {
            chr: "chr13".to_string(),
            start: FLT3_START1,
            end: FLT3_END1,
            gene: "FLT3".to_string(),
            amplicon: None,
        };
        let mut chr_lens = HashMap::new();
        chr_lens.insert("chr13".to_string(), 114_364_328usize);

        let wt_tails = &SRR15006484_57BP_COHORT[6..];
        let cases: [(&str, &[ClinicalReadTuple], i32, usize); 5] = [
            (
                "57bp_SRR15006484",
                &SRR15006484_57BP_COHORT[..6],
                28_034_124,
                57,
            ),
            ("69bp_SRR15006504", SRR15006504_69BP_MUT, 28_034_115, 69),
            ("75bp_SRR15006376", SRR15006376_75BP_MUT, 28_034_081, 75),
            ("126bp_SRR15006376", SRR15006376_126BP_MUT, 28_034_054, 126),
            ("213bp_SRR15006376", SRR15006376_213BP_MUT, 28_033_946, 213),
        ];

        for (label, mut_cohort, exp_pos, exp_ins_len) in cases {
            let mut ctx = new_local_sv_context("chr13", FLT3_START1, FLT3_END1, &cfg).unwrap();
            // Stream 4 mapped soft-clipped mutant reads + 2 reverse-complemented placed-OEA mutant
            // reads (`MQ=60`) + 4 wildtype reads to exercise joint mapped + OEA recovery.
            for (idx, t) in mut_cohort.iter().enumerate() {
                let rec = if idx >= 4 {
                    tuple_to_placed_oea_record("chr13", t, true)
                } else {
                    tuple_to_sam_record("chr13", t)
                };
                observe_record_for_local_sv(&mut ctx, &rec, SampleColor::Tumor, &cfg);
            }
            for wt in wt_tails {
                let rec = tuple_to_sam_record("chr13", wt);
                observe_record_for_local_sv(&mut ctx, &rec, SampleColor::Tumor, &cfg);
            }

            let mut reference = make_in_memory_reference("chr13", FLT3_START1, FLT3_REF_SEQ);
            let mut var_data = VariationData::new();
            var_data.max_read_length = 150;
            let summary = run_local_sv_single(
                &ctx,
                &mut var_data,
                &mut reference,
                "chr13",
                114_364_328,
                &cfg,
            )
            .unwrap();
            assert_eq!(summary.windows_visited, 1, "{label}");
            assert_eq!(summary.windows_assembled, 1, "{label}");
            assert_eq!(summary.windows_sunk, 0, "{label}");
            assert!(summary.events_scored >= 1, "{label}");
            assert_eq!(summary.events_planted_tumor, 1, "{label}");
            assert_eq!(summary.events_planted_normal, 0, "{label}");

            let aligned = ToVarsBuilder::new(&reference, &region, &chr_lens, &cfg)
                .build_aligned_variants(&var_data);
            let vars = aligned.get(&exp_pos).expect(label);
            assert_eq!(vars.variants.len(), 1, "{label}");
            let v = &vars.variants[0];
            assert_eq!(v.start_pos, exp_pos, "{label}");
            assert_eq!(v.ref_allele.len(), 1, "{label}");
            assert_eq!(v.var_allele.len(), 1 + exp_ins_len, "{label}");
            assert_eq!(v.pos_coverage, 6, "{label}");
            assert!(
                v.is_good_var(
                    vars.ref_variant.as_ref(),
                    &v.var_type,
                    &var_data.splice,
                    &cfg
                ),
                "{label}: planted ITD must pass Variant::is_good_var"
            );
        }

        // Pooled 3-subclone `SRR15006376` (`75 bp` + `126 bp` + `213 bp`) + `-L 50` symbolic `<DUP>`.
        let mut sym_cfg = compat_off_config();
        sym_cfg.sv_min_len = 50;
        let mut pooled_records: Vec<SamRecord> = Vec::new();
        for group in [
            SRR15006376_75BP_MUT,
            SRR15006376_126BP_MUT,
            SRR15006376_213BP_MUT,
            wt_tails,
        ] {
            for t in group {
                pooled_records.push(tuple_to_sam_record("chr13", t));
            }
        }
        let mut reference = make_in_memory_reference("chr13", FLT3_START1, FLT3_REF_SEQ);
        let mut var_data = VariationData::new();
        let summary = run_local_sv_batch(
            "chr13",
            FLT3_START1,
            FLT3_END1,
            pooled_records.iter().map(|r| (SampleColor::Tumor, r)),
            &mut var_data,
            None,
            &mut reference,
            114_364_328,
            &sym_cfg,
        )
        .unwrap();
        assert_eq!(summary.events_planted_tumor, 3);
        let aligned = ToVarsBuilder::new(&reference, &region, &chr_lens, &sym_cfg)
            .build_aligned_variants(&var_data);
        for (exp_pos, exp_len) in [(28_034_081, 75), (28_034_054, 126), (28_033_946, 213)] {
            let vars = aligned.get(&exp_pos).unwrap();
            let v = &vars.variants[0];
            assert_eq!(v.var_allele, "<DUP>");
            assert_eq!(v.start_pos, exp_pos);
            assert_eq!(v.end_pos - v.start_pos, exp_len);
            assert!(!vars.sv.is_empty());
        }
    }

    /// Real-data provenance:
    /// Verbatim `C06-D4 SRR30868984` Type-1 *CALR* `52D` (`chr19:12943750`, `6` forward-strand
    /// mutant + `3` WT reads) on `GRCh38` `chr19:12943650-12943938` (`m0_itd_calr.json`).
    #[test]
    fn c06_d4_calr_52d_rescue_inline_dedup_and_symbolic_del() {
        let cfg = compat_off_config();
        let region = Region {
            chr: "chr19".to_string(),
            start: CALR_START1,
            end: CALR_END1,
            gene: "CALR".to_string(),
            amplicon: None,
        };
        let mut chr_lens = HashMap::new();
        chr_lens.insert("chr19".to_string(), 58_617_616usize);

        let mut ctx = new_local_sv_context("chr19", CALR_START1, CALR_END1, &cfg).unwrap();
        for t in SRR30868984_CALR_52D {
            let rec = tuple_to_sam_record("chr19", t);
            observe_record_for_local_sv(&mut ctx, &rec, SampleColor::Tumor, &cfg);
        }

        // 1. Rescue from soft-clipped / local assembly (`VD = 6, RD = 3, DP = 9`).
        let mut reference = make_in_memory_reference("chr19", CALR_START1, CALR_REF_SEQ);
        let mut var_data = VariationData::new();
        let summary = run_local_sv_single(
            &ctx,
            &mut var_data,
            &mut reference,
            "chr19",
            58_617_616,
            &cfg,
        )
        .unwrap();
        assert_eq!(summary.events_planted_tumor, 1);

        let aligned = ToVarsBuilder::new(&reference, &region, &chr_lens, &cfg)
            .build_aligned_variants(&var_data);
        let vars = aligned.get(&12_943_751).expect("CALR 52D bp_lo=12943751");
        let v = &vars.variants[0];
        assert_eq!(v.start_pos, 12_943_750);
        assert_eq!(v.end_pos, 12_943_802);
        assert_eq!(v.ref_allele.len(), 53);
        assert_eq!(v.var_allele, "A");
        assert_eq!(v.pos_coverage, 6);
        assert_eq!(v.fwd, 6);
        assert_eq!(v.rev, 0);
        assert_eq!(v.total_pos_cov, 9);
        assert!(v.is_good_var(
            vars.ref_variant.as_ref(),
            &v.var_type,
            &var_data.splice,
            &cfg
        ));

        // 2. Re-running on `var_data` that ALREADY has `cnt == 6` inline `-52` must deduplicate
        //    cleanly (`events_planted_tumor == 0`, `cnt` remains `6`, never doubled to `12`).
        let summary_dup = run_local_sv_single(
            &ctx,
            &mut var_data,
            &mut reference,
            "chr19",
            58_617_616,
            &cfg,
        )
        .unwrap();
        assert_eq!(summary_dup.events_planted_tumor, 0);
        assert_eq!(
            var_data
                .non_insertion_variants
                .get(&12_943_751)
                .unwrap()
                .map
                .get("-52")
                .unwrap()
                .cnt,
            6
        );

        // 3. Partial `2x` un-left-aligned inline `-52` (`12_943_758`, `7 bp` 3' in the CALR
        //    `AGAGGACAAGGAGG` repeat) + `5x` pileup coverage (`3 WT + 2 inline` spanning `12_943_758`)
        //    upgrades by `+4` soft-clipped reads (`2 + 4 = 6`, `DP = 5 + 4 = 9`).
        let mut partial_vd = VariationData::new();
        partial_vd.ref_coverage.insert(12_943_758, 5);
        let inline_v = get_variation(&mut partial_vd.non_insertion_variants, 12_943_758, "-52");
        inline_v.reset_counts_compat(true);
        inline_v.add_cnt(false, 35, 37.0, 60, 0.0, cfg.base_qual);
        inline_v.add_cnt(false, 40, 37.0, 60, 0.0, cfg.base_qual);
        let summary_upgrade = run_local_sv_single(
            &ctx,
            &mut partial_vd,
            &mut reference,
            "chr19",
            58_617_616,
            &cfg,
        )
        .unwrap();
        assert_eq!(summary_upgrade.events_planted_tumor, 1);
        assert_eq!(
            partial_vd
                .non_insertion_variants
                .get(&12_943_758)
                .unwrap()
                .map
                .get("-52")
                .unwrap()
                .cnt,
            6
        );
        assert_eq!(partial_vd.ref_coverage.get(&12_943_758).copied(), Some(9));

        // 4. Symbolic `<DEL>` when `sv_min_len = 50`.
        let mut sym_cfg = compat_off_config();
        sym_cfg.sv_min_len = 50;
        let mut sym_vd = VariationData::new();
        let sym_summary = run_local_sv_single(
            &ctx,
            &mut sym_vd,
            &mut reference,
            "chr19",
            58_617_616,
            &sym_cfg,
        )
        .unwrap();
        assert_eq!(sym_summary.events_planted_tumor, 1);
        let sym_aligned = ToVarsBuilder::new(&reference, &region, &chr_lens, &sym_cfg)
            .build_aligned_variants(&sym_vd);
        let sym_v = &sym_aligned.get(&12_943_751).unwrap().variants[0];
        assert_eq!(sym_v.var_allele, "<DEL>");
        assert_eq!(sym_v.start_pos, 12_943_750);
        assert_eq!(sym_v.end_pos, 12_943_802);
    }

    /// Real-data provenance:
    /// Verbatim `HG008` `Issue #229` collapsed-repeat sink `(pos1, mapq)` profile (`chr2:32916196..`,
    /// `69.3%` `MAPQ <= 5` exceeding `tier2_min_raw_reads = 25,000` & `tier2_min_mq_le5_reads = 2,500`)
    /// paired with a clean downstream *CALR* `52D` window in the same tile (`m0_sink_dup.json`).
    #[test]
    fn issue_229_collapsed_repeat_sink_short_circuits_sunk_window_while_preserving_clean_window() {
        const SINK_229_MAPQS: [u8; 10] = [0, 27, 0, 16, 2, 0, 0, 14, 0, 25]; // 6/10 = 60% MAPQ <= 5

        let mut combined_ref = Vec::with_capacity(4_096);
        combined_ref.extend_from_slice(FLT3_REF_SEQ); // Window 0 (sunk)
                                                      // Real GRCh38 spacer between Window 0 and Window 2 (`2,277 > 2,175` capture_end of Window 1)
        for _ in 0..9 {
            combined_ref.extend_from_slice(CHR1_SUBTEL_SEQ);
        }
        let calr_offset = combined_ref.len() as u32;
        combined_ref.extend_from_slice(CALR_REF_SEQ); // Window 2 (clean)

        let tile_start = Pos1(32_916_100);
        let tile_end = Pos1(tile_start.0 + (combined_ref.len() as u32) - 1);
        let cfg = compat_off_config();
        let mut ctx = new_local_sv_context("chr2", tile_start, tile_end, &cfg).unwrap();

        // Populate Window 0 with 6 mutant `57 bp` ITD reads PLUS 25,000 `Issue #229` collapsed-repeat
        // reads (`60%` `MAPQ <= 5` -> `15,000 >= 2,500` `MAPQ <= 5` reads in bin `32916256 / 256`).
        for t in &SRR15006484_57BP_COHORT[..6] {
            let mut shifted = *t;
            shifted.pos = tile_start.0 + (t.pos - FLT3_START1.0);
            let rec = tuple_to_sam_record("chr2", &shifted);
            observe_record_for_local_sv(&mut ctx, &rec, SampleColor::Tumor, &cfg);
        }
        let sink_pos = Pos1(32_916_260);
        let wt_seq = SRR15006484_57BP_COHORT[6].seq;
        let wt_qual = SRR15006484_57BP_COHORT[6].qual;
        let mut sink_rec = SamRecord {
            name: b"HG008_229_sink".to_vec(),
            flags: 99,
            reference_name: Some("chr2".to_string()),
            alignment_start: Some(sink_pos),
            alignment_end: Some(Pos1(sink_pos.0 + (wt_seq.len() as u32) - 1)),
            mapping_quality: Some(0),
            cigar: vec![(wt_seq.len() as u32, CigarKind::Match)],
            sequence: wt_seq.to_vec(),
            quality_scores: wt_qual.to_vec(),
            ..SamRecord::default()
        };
        for i in 0..25_000usize {
            sink_rec.mapping_quality = Some(SINK_229_MAPQS[i % SINK_229_MAPQS.len()]);
            observe_record_for_local_sv(&mut ctx, &sink_rec, SampleColor::Tumor, &cfg);
        }
        assert!(
            ctx.sink_tracker.check_pos(sink_pos).is_some(),
            "Issue #229 bin must trip Tier 2 composite sink guard"
        );

        // Populate downstream clean Window with `CALR 52D` reads (`MAPQ = 60`, `0%` `MAPQ <= 5`).
        let calr_base1 = tile_start.0 + calr_offset;
        for t in SRR30868984_CALR_52D {
            let mut shifted = *t;
            shifted.pos = calr_base1 + (t.pos - CALR_START1.0);
            let rec = tuple_to_sam_record("chr2", &shifted);
            observe_record_for_local_sv(&mut ctx, &rec, SampleColor::Tumor, &cfg);
        }

        let mut reference = make_in_memory_reference("chr2", tile_start, &combined_ref);
        let mut var_data = VariationData::new();
        let summary = run_local_sv_single(
            &ctx,
            &mut var_data,
            &mut reference,
            "chr2",
            242_193_529,
            &cfg,
        )
        .unwrap();
        assert_eq!(
            summary.windows_sunk, 1,
            "sunk Issue #229 window must be short-circuited"
        );
        assert_eq!(
            summary.windows_assembled, 1,
            "only the clean downstream CALR window may assemble"
        );
        assert_eq!(summary.events_planted_tumor, 1);
    }

    /// Real-data provenance:
    /// Joint Tumor+Normal colored De Bruijn graph + joint `score_event_reads` + `ToVarsBuilder` +
    /// `SomaticPostProcessModule` across verbatim `C08-D3` *FLT3*-ITD cohorts (`57 bp` StrongSomatic,
    /// `126 bp` LikelySomatic, `213 bp` Germline, `69 bp` StrongLOH) with Fisher exact `SSF`.
    #[test]
    fn somatic_colored_dbg_classifies_strong_likely_somatic_germline_and_strong_loh() {
        let mut cfg = compat_off_config();
        cfg.bam = "tumor.cram|normal.cram".to_string();
        cfg.fisher = true;

        let region = Region {
            chr: "chr13".to_string(),
            start: FLT3_START1,
            end: FLT3_END1,
            gene: "FLT3".to_string(),
            amplicon: None,
        };
        let mut chr_lens = HashMap::new();
        chr_lens.insert("chr13".to_string(), 114_364_328usize);

        let mut ctx = new_local_sv_context("chr13", FLT3_START1, FLT3_END1, &cfg).unwrap();
        let wt_reads = &SRR15006484_57BP_COHORT[6..];

        // 1. StrongSomatic: 57 bp ITD (`28_034_124`) -> 6 Tumor Alt, 0 Normal Alt.
        for t in &SRR15006484_57BP_COHORT[..6] {
            observe_record_for_local_sv(
                &mut ctx,
                &tuple_to_sam_record("chr13", t),
                SampleColor::Tumor,
                &cfg,
            );
        }
        // 2. LikelySomatic: 126 bp ITD (`28_034_054`) -> 6 Tumor Alt, 1 sub-threshold Normal Alt.
        for t in SRR15006376_126BP_MUT {
            observe_record_for_local_sv(
                &mut ctx,
                &tuple_to_sam_record("chr13", t),
                SampleColor::Tumor,
                &cfg,
            );
        }
        observe_record_for_local_sv(
            &mut ctx,
            &tuple_to_sam_record("chr13", &SRR15006376_126BP_MUT[0]),
            SampleColor::Normal,
            &cfg,
        );
        // 3. Germline: 213 bp ITD (`28_033_946`) -> 6 Tumor Alt + 6 Normal Alt.
        for t in SRR15006376_213BP_MUT {
            let rec = tuple_to_sam_record("chr13", t);
            observe_record_for_local_sv(&mut ctx, &rec, SampleColor::Tumor, &cfg);
            observe_record_for_local_sv(&mut ctx, &rec, SampleColor::Normal, &cfg);
        }
        // 4. StrongLOH: 69 bp ITD (`28_034_115`) -> 0 Tumor Alt, 6 Normal Alt.
        for t in SRR15006504_69BP_MUT {
            observe_record_for_local_sv(
                &mut ctx,
                &tuple_to_sam_record("chr13", t),
                SampleColor::Normal,
                &cfg,
            );
        }
        // Shared WT depth in both Tumor (`12x`) and Normal (`24x` so 1/25 = 4% < lofreq = 5%).
        for rep in 0..6usize {
            for wt in wt_reads {
                let mut rec = tuple_to_sam_record("chr13", wt);
                rec.name = format!("{}.n{rep}", wt.qname).into_bytes();
                observe_record_for_local_sv(&mut ctx, &rec, SampleColor::Normal, &cfg);
                if rep < 3 {
                    let mut trec = rec.clone();
                    trec.name = format!("{}.t{rep}", wt.qname).into_bytes();
                    observe_record_for_local_sv(&mut ctx, &trec, SampleColor::Tumor, &cfg);
                }
            }
        }

        let mut reference = make_in_memory_reference("chr13", FLT3_START1, FLT3_REF_SEQ);
        let mut ref_sites1: rustc_hash::FxHashMap<i32, CompactRefSite> =
            rustc_hash::FxHashMap::default();
        // Hydrate Tumor reference coverage via `CompactRefSite` at `28_034_124`, `28_034_054`, `28_034_115`
        // and via pre-existing `aligned1` `Vars` at `28_033_946` to exercise BOTH hydration paths!
        for &pos in &[28_034_124i32, 28_034_054, 28_034_115] {
            ref_sites1.insert(
                pos,
                CompactRefSite {
                    total_cov: 18,
                    duprate: 0.0,
                    cnt: synthetic_ref_variation_from_count(12, &cfg),
                },
            );
        }
        let mut aligned1: JavaHashMap<i32, Vars> = JavaHashMap::new();
        {
            let b1 = ToVarsBuilder::new(&reference, &region, &chr_lens, &cfg);
            let pre_site = CompactRefSite {
                total_cov: 18,
                duprate: 0.0,
                cnt: synthetic_ref_variation_from_count(12, &cfg),
            };
            aligned1.insert(
                28_033_946,
                b1.hydrate_compact_ref_site(28_033_946, &pre_site),
            );
        }

        let mut var_data2 = VariationData::new();
        for &pos in &[28_034_124i32, 28_034_054, 28_033_946, 28_034_115] {
            seed_fallback_wildtype_ref(&mut var_data2, pos, 24, &reference, "chr13", &cfg);
        }

        let summary = run_local_sv_somatic(
            &ctx,
            &ref_sites1,
            &mut aligned1,
            &mut var_data2,
            &mut reference,
            &region,
            &chr_lens,
            &cfg,
        )
        .unwrap();
        assert_eq!(summary.events_planted_tumor, 3);
        assert_eq!(summary.events_planted_normal, 3);

        let builder2 = ToVarsBuilder::new(&reference, &region, &chr_lens, &cfg);
        let mut aligned2 = builder2.build_aligned_variants(&var_data2);
        for (&pos, v2) in aligned2.iter() {
            if !v2.variants.is_empty() && !aligned1.contains_key(&pos) {
                if let Some(site) = ref_sites1.get(&pos) {
                    aligned1.insert(pos, builder2.hydrate_compact_ref_site(pos, site));
                }
            }
        }
        for (&pos, v1) in aligned1.iter() {
            if !v1.variants.is_empty() && !aligned2.contains_key(&pos) {
                let site2 = CompactRefSite {
                    total_cov: 24,
                    duprate: 0.0,
                    cnt: synthetic_ref_variation_from_count(24, &cfg),
                };
                aligned2.insert(pos, builder2.hydrate_compact_ref_site(pos, &site2));
            }
        }

        let somatic_calls = somatic_post_process_at(
            &cfg,
            &region,
            &aligned1,
            &aligned2,
            &var_data2.splice,
            None,
            150,
        );

        let by_pos: BTreeMap<i32, &crate::postprocess::somatic::SomaticVariant> = somatic_calls
            .iter()
            .map(|sv| (sv.variant1.start_pos, sv))
            .collect();

        let sv_57 = by_pos.get(&28_034_124).expect("57 bp StrongSomatic");
        assert_eq!(sv_57.status, "StrongSomatic");
        let n_57 = sv_57.variant2.as_ref().unwrap();
        let ssf_57 = FisherExact::new(
            sv_57.variant1.total_pos_cov - sv_57.variant1.pos_coverage,
            sv_57.variant1.pos_coverage,
            n_57.total_pos_cov - n_57.pos_coverage,
            n_57.pos_coverage,
        )
        .get_p_value();
        assert!(
            ssf_57 < 0.01,
            "expected significant Fisher SSF, got {ssf_57}"
        );

        let sv_126 = by_pos.get(&28_034_054).expect("126 bp LikelySomatic");
        assert_eq!(sv_126.status, "LikelySomatic");
        assert_eq!(sv_126.variant2.as_ref().unwrap().pos_coverage, 1);

        let sv_213 = by_pos.get(&28_033_946).expect("213 bp Germline");
        assert_eq!(sv_213.status, "Germline");

        let sv_69 = by_pos.get(&28_034_115).expect("69 bp StrongLOH");
        assert_eq!(sv_69.status, "StrongLOH");
    }

    /// Real-data provenance:
    /// Places verbatim `C06-D4 SRR30868984` *CALR* `52D` directly across the `1,024 bp` logical
    /// window seam (`Window 0` `1..=1024` and `Window 1` `1025..=2048`, shared `256 bp` capture
    /// overlap) inside an indexed on-disk `GRCh38` FASTA slice (`ensure_overhang_reference_loaded`),
    /// proving cross-window canonical `(pos, ref, alt)` dedup AND split-tile `owning_range`
    /// conservation (`Tiled == Untiled`).
    #[test]
    fn canonical_cross_window_dedup_live_fasta_and_split_tile_owning_range_conservation() {
        let mut contig_seq = Vec::with_capacity(2_200);
        // 924 bp of real GRCh38 (`FLT3` + `CHR1_SUBTEL`) so `CALR_REF_SEQ` (`289 bp`) starts at
        // 1-based `925` and `CALR 52D` (`offset + 100 = 1,025`) straddles `1024 | 1025`!
        contig_seq.extend_from_slice(FLT3_REF_SEQ); // 468 bp
        contig_seq.extend_from_slice(CHR1_SUBTEL_SEQ); // 201 bp -> 669 bp
        contig_seq.extend_from_slice(&FLT3_REF_SEQ[..255]); // +255 bp -> 924 bp
        let calr_start1 = (contig_seq.len() as u32) + 1; // 925
        contig_seq.extend_from_slice(CALR_REF_SEQ); // 925..=1213 (52D at 1025..=1077!)
        contig_seq.extend_from_slice(FLT3_REF_SEQ); // 1214..=1681
        contig_seq.extend_from_slice(CHR1_SUBTEL_SEQ); // 1682..=1882

        let tmp = tempfile::tempdir().unwrap();
        let fa_path = write_indexed_fasta(tmp.path(), "chr19", &contig_seq);
        let mut cfg = compat_off_config();
        cfg.reference = fa_path.to_string_lossy().into_owned();

        let tile_end = Pos1(contig_seq.len() as u32);
        let mut ctx = new_local_sv_context("chr19", Pos1(1), tile_end, &cfg).unwrap();
        assert_eq!(ctx.collector.num_windows(), 2);

        for t in SRR30868984_CALR_52D {
            let mut shifted = *t;
            shifted.pos = calr_start1 + (t.pos - CALR_START1.0);
            let rec = tuple_to_sam_record("chr19", &shifted);
            observe_record_for_local_sv(&mut ctx, &rec, SampleColor::Tumor, &cfg);
        }
        // Confirm reads span BOTH Window 0 and Window 1 so both windows assemble the same 52D!
        assert_eq!(ctx.collector.windows().len(), 2);

        let mut untiled_ref = Reference::new();
        let mut untiled_vd = VariationData::new();
        let untiled_sum = run_local_sv_single(
            &ctx,
            &mut untiled_vd,
            &mut untiled_ref,
            "chr19",
            tile_end.0,
            &cfg,
        )
        .unwrap();
        assert_eq!(
            untiled_sum.windows_assembled, 2,
            "both overlapping windows must assemble the seam-straddling 52D"
        );
        assert_eq!(
            untiled_sum.events_planted_tumor, 1,
            "canonical (pos, ref, alt) dedup must plant CALR 52D once"
        );

        // Split-tile `owning_range` seam conservation (`1..=1025` vs `1026..=tile_end`):
        // `target_pos` (`bp_lo = 1026`) must be planted ONLY by Sub-tile 2 (`1026..=tile_end`),
        // with Sub-tile 1 + Sub-tile 2 matching Untiled 1:1!
        let mut sub1_ref = Reference::new();
        let mut sub1_vd = VariationData::new();
        sub1_vd.owning_range = Some((Pos1(1), Pos1(1_025)));
        sub1_vd.split_parent_start = Some(Pos1(1));
        sub1_vd.split_parent_end = Some(tile_end);
        let sub1_sum =
            run_local_sv_single(&ctx, &mut sub1_vd, &mut sub1_ref, "chr19", tile_end.0, &cfg)
                .unwrap();

        let mut sub2_ref = Reference::new();
        let mut sub2_vd = VariationData::new();
        sub2_vd.owning_range = Some((Pos1(1_026), tile_end));
        sub2_vd.split_parent_start = Some(Pos1(1));
        sub2_vd.split_parent_end = Some(tile_end);
        let sub2_sum =
            run_local_sv_single(&ctx, &mut sub2_vd, &mut sub2_ref, "chr19", tile_end.0, &cfg)
                .unwrap();

        assert_eq!(sub1_sum.events_planted_tumor, 0);
        assert_eq!(sub2_sum.events_planted_tumor, 1);
        assert_eq!(
            sub1_sum.events_planted_tumor + sub2_sum.events_planted_tumor,
            untiled_sum.events_planted_tumor
        );
    }

    /// Real-data provenance:
    /// Exercises context bounds (`tile_end - tile_start > MAX_LOGICAL_WINDOWS * 1024` ->
    /// `VardictError::Parse`), `observe_record_for_local_sv` guard rails, `config.no_sv`,
    /// local `Inversion` (explicit `-len^seq` + symbolic `<INV>`) and non-tandem `<INS>` on
    /// real `GRCh38` `CALR_REF_SEQ` and `FLT3_REF_SEQ`.
    #[test]
    fn context_bounds_guard_rails_and_local_inversion_explicit_and_symbolic_planting() {
        let mut cfg = compat_off_config();
        cfg.map_qual = Some(20);

        // Oversized tile exceeding `MAX_LOGICAL_WINDOWS * 1024` returns `VardictError::Parse`.
        let oversized_end = Pos1(1 + MAX_LOGICAL_WINDOWS * 1_024 + 1_024);
        assert!(matches!(
            new_local_sv_context("chr1", Pos1(1), oversized_end, &cfg),
            Err(VardictError::Parse(_))
        ));
        assert!(matches!(
            new_local_sv_context("", Pos1(1), Pos1(500), &cfg),
            Err(VardictError::Parse(_))
        ));

        let mut ctx = new_local_sv_context("chr19", CALR_START1, CALR_END1, &cfg).unwrap();
        // Filtered/invalid records: wrong chr, missing start, empty/`*` seq, dup flag, non-OEA unmapped, low MAPQ.
        let base = tuple_to_sam_record("chr19", &SRR30868984_CALR_52D[0]);
        for bad in [
            SamRecord {
                reference_name: Some("chr1".to_string()),
                ..base.clone()
            },
            SamRecord {
                alignment_start: None,
                ..base.clone()
            },
            SamRecord {
                sequence: b"*".to_vec(),
                ..base.clone()
            },
            SamRecord {
                flags: base.flags | 0x0400,
                ..base.clone()
            },
            SamRecord {
                flags: 0x0004, // unpaired unmapped (not placed OEA)
                ..base.clone()
            },
            SamRecord {
                mapping_quality: Some(5), // below `cfg.map_qual = Some(20)` (still counted in sink_tracker!)
                ..base.clone()
            },
        ] {
            observe_record_for_local_sv(&mut ctx, &bad, SampleColor::Tumor, &cfg);
        }
        assert!(ctx.collector.windows().is_empty());
        assert_eq!(
            ctx.sink_tracker
                .counters_at(Pos1(SRR30868984_CALR_52D[0].pos))
                .map(|c| c.raw_reads),
            Some(1),
            "low-MAPQ mapped read must still be recorded in sink_tracker before collector min_mapq filter"
        );

        // Local 120 bp inversion inside real `CALR_REF_SEQ` (`[100..220]`) + `QUAL = *` handling.
        let mut inv_hap = Vec::with_capacity(CALR_REF_SEQ.len());
        inv_hap.extend_from_slice(&CALR_REF_SEQ[..100]);
        let mut inv_core = CALR_REF_SEQ[100..220].to_vec();
        reverse_complement(&mut inv_core);
        inv_hap.extend_from_slice(&inv_core);
        inv_hap.extend_from_slice(&CALR_REF_SEQ[220..]);

        let left_junc = &inv_hap[65..215];
        let right_junc = &inv_hap[100..250];
        for i in 0..4usize {
            for (tag, seq_slice, pos_off) in [("L", left_junc, 65u32), ("R", right_junc, 100u32)] {
                let rec = SamRecord {
                    name: format!("inv_{tag}_{i}").into_bytes(),
                    flags: 99,
                    reference_name: Some("chr19".to_string()),
                    alignment_start: Some(Pos1(CALR_START1.0 + pos_off)),
                    alignment_end: Some(Pos1(CALR_START1.0 + pos_off + 34)),
                    mapping_quality: Some(60),
                    cigar: vec![(35, CigarKind::Match), (115, CigarKind::SoftClip)],
                    sequence: seq_slice.to_vec(),
                    quality_scores: Vec::new(), // exercises `QUAL = *` fallback
                    mate_reference_name: Some("=".to_string()),
                    mq: Some(60),
                    ..SamRecord::default()
                };
                observe_record_for_local_sv(&mut ctx, &rec, SampleColor::Tumor, &cfg);
            }
        }

        // `no_sv = true` short-circuits cleanly.
        let mut nosv_cfg = cfg.clone();
        nosv_cfg.no_sv = true;
        let mut reference = make_in_memory_reference("chr19", CALR_START1, CALR_REF_SEQ);
        let mut vd_nosv = VariationData::new();
        assert_eq!(
            run_local_sv_single(
                &ctx,
                &mut vd_nosv,
                &mut reference,
                "chr19",
                58_617_616,
                &nosv_cfg
            )
            .unwrap(),
            LocalSvSummary::default()
        );

        // Explicit inversion (`sv_min_len = 1000`) and symbolic `<INV>` (`sv_min_len = 50`).
        let mut vd_exp = VariationData::new();
        let sum_exp =
            run_local_sv_single(&ctx, &mut vd_exp, &mut reference, "chr19", 58_617_616, &cfg)
                .unwrap();
        assert_eq!(sum_exp.events_planted_tumor, 1);

        let mut sym_cfg = cfg.clone();
        sym_cfg.sv_min_len = 50;
        let mut vd_sym = VariationData::new();
        let sum_sym = run_local_sv_single(
            &ctx,
            &mut vd_sym,
            &mut reference,
            "chr19",
            58_617_616,
            &sym_cfg,
        )
        .unwrap();
        assert_eq!(sum_sym.events_planted_tumor, 1);
        let region = Region {
            chr: "chr19".to_string(),
            start: CALR_START1,
            end: CALR_END1,
            gene: "CALR".to_string(),
            amplicon: None,
        };
        let mut chr_lens = HashMap::new();
        chr_lens.insert("chr19".to_string(), 58_617_616usize);
        let sym_aligned = ToVarsBuilder::new(&reference, &region, &chr_lens, &sym_cfg)
            .build_aligned_variants(&vd_sym);
        let has_symbolic_inv = sym_aligned
            .iter()
            .any(|(_, vs)| vs.variants.iter().any(|v| v.var_allele == "<INV>"));
        assert!(
            has_symbolic_inv,
            "expected symbolic <INV> under sv_min_len=50"
        );
    }

    /// Real-data provenance:
    /// Exercises remaining orchestration branches on verbatim `GRCh38` `FLT3_REF_SEQ`,
    /// `CALR_REF_SEQ`, and `CHR1_SUBTEL_SEQ` (`m0_itd_calr.json` / `m0_sink_dup.json`):
    /// - 5' parsimonious `left_align_event_on_reference` rolling across an unloaded FASTA chunk,
    /// - multi-region `load_contiguous_reference_span` (`loaded_regions.len() == 2`) & wide-window
    ///   `window_asm_ref_bounds` + `assemble_window_contigs` (`med_rl <= 125 && tile_max_rl > 125`),
    /// - `SvEventKind::Insertion` (`+seq` / `+<insN>`) & `SvEventKind::Complex` (`-len^alt` /
    ///   `+<insN>` / `-{net_del}`) `resolve_plant_spec` + inline `+ins` / `-len^alt` deduplication
    ///   and `subtract_self_ref_at_pos`,
    /// - `run_local_sv_batch` in paired Somatic mode with `aligned1`-only hydration (`empty`
    ///   `ref_sites1`), `aligned1_already_covers_event` dedup, multi-allelic `merge_sv_vars_into_aligned1`
    ///   onto an existing SNV locus, `loh_ref_only_positions`, and `seed_fallback_wildtype_ref`.
    #[test]
    fn plant_specs_inline_dedup_left_align_and_somatic_aligned1_reconciliation() {
        let mut cfg = compat_off_config();

        // 1. `left_align_event_on_reference` rolling the real 57 bp C08-D3 FLT3-ITD from its 3'
        //    rightmost repeat boundary (`offset 329`, 1-based `330`) 5'-upstream across an
        //    initially unloaded FASTA prefix back to its canonical 5' anchor (`offset 271`, 1-based `272`).
        let tmp = tempfile::tempdir().unwrap();
        let fa_path = write_indexed_fasta(tmp.path(), "chr13", FLT3_REF_SEQ);
        cfg.reference = fa_path.to_string_lossy().into_owned();

        let dup_57 = &FLT3_REF_SEQ[272..329]; // 57 bp duplicated unit (1-based 273..=329)
        let right_anchor = FLT3_REF_SEQ[328]; // base at 1-based 329
        let mut right_alt = Vec::with_capacity(58);
        right_alt.push(right_anchor);
        right_alt.extend_from_slice(dup_57);
        let mut unaligned_ev = AlignedSvEvent {
            pos: Pos1(329),
            ref_allele: vec![right_anchor],
            alt_allele: right_alt,
            kind: SvEventKind::TandemDuplication,
            sv_len: 57,
            edit_distance: 57,
            score: 200,
        };
        // Start with only downstream bases `325..=468` loaded so left-align fetches upstream FASTA.
        let mut partial_ref = make_in_memory_reference("chr13", Pos1(325), &FLT3_REF_SEQ[324..]);
        left_align_event_on_reference(
            &mut unaligned_ev,
            &mut partial_ref,
            "chr13",
            FLT3_REF_SEQ.len() as u32,
            &cfg,
        )
        .unwrap();
        assert_eq!(
            unaligned_ev.pos,
            Pos1(272),
            "57 bp FLT3-ITD must roll 5'-upstream across loaded FASTA chunk to canonical pos 272"
        );

        // 2. Multi-region `Reference` (`loaded_regions.len() == 2`) in `load_contiguous_reference_span`
        //    plus wide-window `window_asm_ref_bounds` (`window_size_bp = 3_072`).
        let no_file_cfg = compat_off_config();
        let mut two_seg_ref = Reference::new();
        two_seg_ref.loaded_regions.push(LoadedRegion {
            chr: "chr19".to_string(),
            sequence_start: CALR_START1.0,
            sequence_end: CALR_START1.0 + 139,
        });
        two_seg_ref
            .region_sequences
            .push(CALR_REF_SEQ[..140].to_vec());
        two_seg_ref.loaded_regions.push(LoadedRegion {
            chr: "chr19".to_string(),
            sequence_start: CALR_START1.0 + 140,
            sequence_end: CALR_END1.0,
        });
        two_seg_ref
            .region_sequences
            .push(CALR_REF_SEQ[140..].to_vec());
        two_seg_ref
            .reference_sequences
            .insert("chr19".to_string(), CALR_REF_SEQ.to_vec());
        let (stitched, stitched_start) = load_contiguous_reference_span(
            &mut two_seg_ref,
            "chr19",
            58_617_616,
            CALR_START1.0,
            CALR_END1.0,
            CALR_START1.0 + 50,
            CALR_START1.0 + 200,
            &no_file_cfg,
        )
        .unwrap()
        .unwrap();
        assert_eq!(stitched_start, CALR_START1);
        assert_eq!(stitched.as_slice(), CALR_REF_SEQ);

        let wide_collector = LocalSvCollector::new(
            "chr13",
            Pos1(1),
            Pos1(5_000),
            CollectorConfig {
                window_size_bp: 3_072,
                window_halo_bp: 256,
                allow_placed_oea: true,
                ..CollectorConfig::default()
            },
        )
        .unwrap();
        let mut wide_ctx = LocalSvContext {
            collector: wide_collector,
            sink_tracker: BinDensityTracker::new(DEFAULT_SINK_GUARD_CONFIG),
            long_read_collector: None,
            sv_caps: None,
        };
        let mut dummy_rec = tuple_to_sam_record("chr13", &SRR15006484_57BP_COHORT[0]);
        dummy_rec.alignment_start = Some(Pos1(1_500));
        dummy_rec.alignment_end = Some(Pos1(1_577));
        observe_record_for_local_sv(&mut wide_ctx, &dummy_rec, SampleColor::Tumor, &no_file_cfg);
        let wide_win = wide_ctx.collector.windows().values().next().unwrap();
        let (w_lo, w_hi) = window_asm_ref_bounds(wide_win, 5_000);
        assert!(w_hi - w_lo + 1 <= MAX_ASM_WINDOW_REF_SPAN_BP);

        // `assemble_window_contigs` `med_rl <= 125 && tile_max_rl > 125` extra-k (`75, 95`) ladder.
        let mut mixed_asm_reads: Vec<AsmRead<'_>> = Vec::new();
        for _ in 0..7 {
            let wt102 = &SRR15006484_57BP_COHORT[6];
            mixed_asm_reads.push(AsmRead::new(
                wt102.seq,
                QualSlice::Phred33(wt102.qual),
                true,
                false,
            ));
        }
        for t in SRR15006504_69BP_MUT {
            mixed_asm_reads.push(AsmRead::new(t.seq, QualSlice::Phred33(t.qual), true, false));
        }
        let mixed_contigs = assemble_window_contigs(
            FLT3_REF_SEQ,
            FLT3_START1,
            &mixed_asm_reads,
            150,
            &DEFAULT_SV_ASSEMBLER_CONFIG,
        )
        .unwrap();
        assert!(!mixed_contigs.is_empty());

        // 3. `resolve_plant_spec` + inline `+ins` / `-len^alt` dedup & `subtract_self_ref_at_pos`
        //    using real `CHR1_SUBTEL_SEQ` (`chr1:33944-34003`, 60 bp) on `CALR_REF_SEQ`.
        let mut calr_ref = make_in_memory_reference("chr19", CALR_START1, CALR_REF_SEQ);
        let ins_pos = CALR_START1.0 + 40;
        let anchor_b = CALR_REF_SEQ[40];
        let mut ins_alt = vec![anchor_b];
        ins_alt.extend_from_slice(&CHR1_SUBTEL_SEQ[..60]);
        let pure_ins_ev = AlignedSvEvent {
            pos: Pos1(ins_pos),
            ref_allele: vec![anchor_b],
            alt_allele: ins_alt.clone(),
            kind: SvEventKind::Insertion,
            sv_len: 60,
            edit_distance: 60,
            score: 180,
        };
        let spec_ins_exp = resolve_plant_spec(
            &pure_ins_ev,
            &mut calr_ref,
            "chr19",
            58_617_616,
            &no_file_cfg,
        )
        .unwrap()
        .unwrap();
        assert!(spec_ins_exp.is_insertion);
        assert!(spec_ins_exp.desc_key.starts_with('+'));
        assert!(!spec_ins_exp.desc_key.contains('<'));

        let mut sym50_cfg = no_file_cfg.clone();
        sym50_cfg.sv_min_len = 50;
        let spec_ins_sym =
            resolve_plant_spec(&pure_ins_ev, &mut calr_ref, "chr19", 58_617_616, &sym50_cfg)
                .unwrap()
                .unwrap();
        assert_eq!(spec_ins_sym.desc_key, "+<ins60>");

        // Complex delins: (a) explicit (`< sv_min_len`), (b) symbolic net insertion, (c) symbolic net deletion.
        let cpx_ins_ev = AlignedSvEvent {
            pos: Pos1(ins_pos),
            ref_allele: CALR_REF_SEQ[40..52].to_vec(), // 12 bp
            alt_allele: CHR1_SUBTEL_SEQ[..72].to_vec(), // 72 bp
            kind: SvEventKind::Complex,
            sv_len: 60,
            edit_distance: 72,
            score: 160,
        };
        let spec_cpx_exp = resolve_plant_spec(
            &cpx_ins_ev,
            &mut calr_ref,
            "chr19",
            58_617_616,
            &no_file_cfg,
        )
        .unwrap()
        .unwrap();
        assert!(spec_cpx_exp.desc_key.starts_with("-12^"));
        let spec_cpx_sym_ins =
            resolve_plant_spec(&cpx_ins_ev, &mut calr_ref, "chr19", 58_617_616, &sym50_cfg)
                .unwrap()
                .unwrap();
        assert_eq!(spec_cpx_sym_ins.desc_key, "+<ins60>");

        let cpx_del_ev = AlignedSvEvent {
            pos: Pos1(ins_pos),
            ref_allele: CALR_REF_SEQ[40..105].to_vec(), // 65 bp
            alt_allele: CHR1_SUBTEL_SEQ[..10].to_vec(), // 10 bp
            kind: SvEventKind::Complex,
            sv_len: -55,
            edit_distance: 65,
            score: 160,
        };
        let spec_cpx_sym_del =
            resolve_plant_spec(&cpx_del_ev, &mut calr_ref, "chr19", 58_617_616, &sym50_cfg)
                .unwrap()
                .unwrap();
        assert_eq!(spec_cpx_sym_del.desc_key, "-55");

        // Pre-seed `VariationData` with partial inline `+ins` (`cnt = 2`) and `-12^...` (`cnt = 2`),
        // plus reference base counts so `find_existing_inline_match`, `scale_variation`, and
        // `subtract_self_ref_at_pos` reconcile counts without double-counting.
        let mut vd_reconcile = VariationData::new();
        let pos_i32 = ins_pos as i32;
        vd_reconcile.ref_coverage.insert(pos_i32, 10);
        let ref_key = std::str::from_utf8(&CALR_REF_SEQ[40..41]).unwrap();
        *get_variation(&mut vd_reconcile.non_insertion_variants, pos_i32, ref_key) =
            synthetic_ref_variation_from_count(6, &no_file_cfg);

        // Seed partial inline `+ins` at `pos_i32 + 1` (shifted by 1 bp if repeat-equivalent, or at `pos_i32` via scan):
        let mut partial_ins = Variation::new();
        partial_ins.add_cnt(false, 25, 36.0, 60, 0.0, 22.5);
        partial_ins.add_cnt(true, 30, 36.0, 60, 0.0, 22.5);
        // Use a 4-bp real `CALR` GAGG repeat insertion placed 4 bp downstream (`CALR_REF_SEQ[96..100] = "GAGG"`):
        let gagg_pos = CALR_START1.0 + 95; // 1-based anchor before `GAGG` run
        let gagg_ev = AlignedSvEvent {
            pos: Pos1(gagg_pos),
            ref_allele: vec![CALR_REF_SEQ[95]],
            alt_allele: vec![
                CALR_REF_SEQ[95],
                CALR_REF_SEQ[96],
                CALR_REF_SEQ[97],
                CALR_REF_SEQ[98],
                CALR_REF_SEQ[99],
            ],
            kind: SvEventKind::TandemDuplication,
            sv_len: 4,
            edit_distance: 4,
            score: 120,
        };
        let gagg_spec =
            resolve_plant_spec(&gagg_ev, &mut calr_ref, "chr19", 58_617_616, &no_file_cfg)
                .unwrap()
                .unwrap();
        let downstream_gagg_pos = (gagg_pos + 4) as i32;
        vd_reconcile.ref_coverage.insert(downstream_gagg_pos, 9);
        let ds_ref_key = std::str::from_utf8(&CALR_REF_SEQ[99..100]).unwrap();
        *get_variation(
            &mut vd_reconcile.non_insertion_variants,
            downstream_gagg_pos,
            ds_ref_key,
        ) = synthetic_ref_variation_from_count(5, &no_file_cfg);
        *get_variation(
            &mut vd_reconcile.insertion_variants,
            downstream_gagg_pos,
            "+GAGG",
        ) = partial_ins.clone();

        let mut accum6 = SampleAltAccum::default();
        for k in 0..6i32 {
            accum6
                .variation
                .add_cnt(k % 2 == 1, 20 + k, 37.0, 60, 0.0, 22.5);
            accum6.mapped_alt_cnt += 1;
            accum6
                .mapped_spans
                .push((pos_i32 - 10, downstream_gagg_pos + 20, k % 2 == 1));
        }
        assert!(plant_into_variation_data(
            &mut vd_reconcile,
            &gagg_ev,
            &gagg_spec,
            &accum6,
            4,
            &calr_ref,
            "chr19",
            58_617_616,
            &no_file_cfg,
        ));
        assert_eq!(
            vd_reconcile
                .insertion_variants
                .get(&downstream_gagg_pos)
                .and_then(|vm| vm.map.get("+GAGG"))
                .map(|v| v.cnt),
            Some(6),
            "un-left-aligned inline +GAGG must top up from 2 -> 6 rather than double-planting"
        );

        // Also verify `-12^...` complex delins inline match & top-up:
        *get_variation(
            &mut vd_reconcile.non_insertion_variants,
            pos_i32,
            &spec_cpx_exp.desc_key,
        ) = partial_ins;
        assert!(plant_into_variation_data(
            &mut vd_reconcile,
            &cpx_ins_ev,
            &spec_cpx_exp,
            &accum6,
            4,
            &calr_ref,
            "chr19",
            58_617_616,
            &no_file_cfg,
        ));
        assert_eq!(
            vd_reconcile
                .non_insertion_variants
                .get(&pos_i32)
                .and_then(|vm| vm.map.get(&spec_cpx_exp.desc_key))
                .map(|v| v.cnt),
            Some(6)
        );

        // 4. `run_local_sv_batch` in paired Somatic mode with empty `ref_sites1`:
        //    - Pre-populate `aligned1` at `28_034_124` with an inline `57 bp` ITD (`cnt = 10 >= 6`)
        //      -> exercises `infer_tumor_duprate` from `aligned1`, `aligned1_already_covers_event`
        //         (skipping duplicate tumor planting), and `seed_fallback_wildtype_ref` on `var_data2`.
        //    - Pre-populate `aligned1` at `28_034_054` with an SNV (`A>G`) + `ref_variant` +
        //      `var_desc_to_variant` -> exercises `hydrate_tumor_ref_into_sv_var_data` from
        //      `aligned1.ref_variant` and `merge_sv_vars_into_aligned1` onto an existing locus.
        //    - Include Normal-only `69 bp` ITD (`28_034_115`) with empty `ref_sites1` -> exercises
        //      `loh_ref_only_positions` hydrating Tumor wildtype site from `support.ref_rd`.
        let region = Region {
            chr: "chr13".to_string(),
            start: FLT3_START1,
            end: FLT3_END1,
            gene: "FLT3".to_string(),
            amplicon: None,
        };
        let mut chr_lens = HashMap::new();
        chr_lens.insert("chr13".to_string(), 114_364_328usize);
        let mut flt3_ref = make_in_memory_reference("chr13", FLT3_START1, FLT3_REF_SEQ);

        // Build `aligned1` seed via `ToVarsBuilder` on real `VariationData`:
        let mut seed_vd1 = VariationData::new();
        seed_vd1.duprate = 0.05;
        seed_vd1.ref_coverage.insert(28_034_124, 16);
        let ref_b_124 =
            std::str::from_utf8(&FLT3_REF_SEQ[(28_034_124 - FLT3_START1.0) as usize..][..1])
                .unwrap();
        *get_variation(&mut seed_vd1.non_insertion_variants, 28_034_124, ref_b_124) =
            synthetic_ref_variation_from_count(6, &no_file_cfg);
        let ins_57_str =
            std::str::from_utf8(&FLT3_REF_SEQ[(28_034_125 - FLT3_START1.0) as usize..][..57])
                .unwrap();
        *get_variation(
            &mut seed_vd1.insertion_variants,
            28_034_124,
            &format!("+{ins_57_str}"),
        ) = synthetic_ref_variation_from_count(10, &no_file_cfg);

        seed_vd1.ref_coverage.insert(28_034_054, 14);
        let ref_b_054_u8 = FLT3_REF_SEQ[(28_034_054 - FLT3_START1.0) as usize];
        let alt_b_054 = if ref_b_054_u8 == b'A' { "G" } else { "A" };
        let ref_b_054 = std::str::from_utf8(std::slice::from_ref(&ref_b_054_u8)).unwrap();
        *get_variation(&mut seed_vd1.non_insertion_variants, 28_034_054, ref_b_054) =
            synthetic_ref_variation_from_count(10, &no_file_cfg);
        *get_variation(&mut seed_vd1.non_insertion_variants, 28_034_054, alt_b_054) =
            synthetic_ref_variation_from_count(4, &no_file_cfg);

        let mut aligned1 = ToVarsBuilder::new(&flt3_ref, &region, &chr_lens, &no_file_cfg)
            .build_aligned_variants(&seed_vd1);
        if let Some(vs_054) = aligned1.get_mut(&28_034_054) {
            for v in &vs_054.variants {
                vs_054
                    .var_desc_to_variant
                    .insert(v.description.clone(), v.clone());
            }
        }
        let empty_ref_sites1: rustc_hash::FxHashMap<i32, CompactRefSite> =
            rustc_hash::FxHashMap::default();
        let mut var_data2 = VariationData::new();
        var_data2.max_read_length = 150;

        let mut batch_stream: Vec<(SampleColor, SamRecord)> = Vec::new();
        for t in &SRR15006484_57BP_COHORT[..6] {
            batch_stream.push((SampleColor::Tumor, tuple_to_sam_record("chr13", t)));
        }
        for t in SRR15006376_126BP_MUT {
            batch_stream.push((SampleColor::Tumor, tuple_to_sam_record("chr13", t)));
        }
        for t in SRR15006504_69BP_MUT {
            batch_stream.push((SampleColor::Normal, tuple_to_sam_record("chr13", t)));
        }
        for wt in &SRR15006484_57BP_COHORT[6..] {
            batch_stream.push((SampleColor::Tumor, tuple_to_sam_record("chr13", wt)));
            batch_stream.push((SampleColor::Normal, tuple_to_sam_record("chr13", wt)));
        }
        // Include 2 Tumor wildtype reads spanning across the 3' junction (`28_034_183`) of the
        // 69 bp ITD (`chr13:28034110-28034259` verbatim `GRCh38` *FLT3* exon 14) so `ref_rd > 0`.
        for idx in 0..2u8 {
            let span_wt = ClinicalReadTuple {
                qname: if idx == 0 {
                    "flt3_wt_span1"
                } else {
                    "flt3_wt_span2"
                },
                flags: 99,
                pos: 28_034_110,
                mapq: 60,
                cigar: &[(150, CigarKind::Match)],
                seq: &FLT3_REF_SEQ[257..407],
                qual: SRR15006504_69BP_MUT[0].qual,
            };
            batch_stream.push((SampleColor::Tumor, tuple_to_sam_record("chr13", &span_wt)));
            batch_stream.push((SampleColor::Normal, tuple_to_sam_record("chr13", &span_wt)));
        }

        let som_sum = run_local_sv_batch(
            "chr13",
            FLT3_START1,
            FLT3_END1,
            batch_stream.iter().map(|(c, r)| (*c, r)),
            &mut var_data2,
            Some((&empty_ref_sites1, &mut aligned1, &region, &chr_lens)),
            &mut flt3_ref,
            114_364_328,
            &no_file_cfg,
        )
        .unwrap();

        // 57 bp was already covered in `aligned1` (`cnt = 10 >= 6`), so only 126 bp was newly planted in Tumor!
        assert_eq!(som_sum.events_planted_tumor, 1);
        // Normal planted the 69 bp LOH ITD (`events_planted_normal == 1`), and `loh_ref_only_positions`
        // hydrated Tumor's reference-only site at `28_034_115`!
        assert_eq!(som_sum.events_planted_normal, 1);
        assert!(
            aligned1.contains_key(&28_034_115),
            "loh_ref_only_positions must hydrate Tumor wildtype Vars at Normal-only LOH locus"
        );
        assert_eq!(
            aligned1.get(&28_034_054).map(|vs| vs.variants.len()),
            Some(2),
            "merge_sv_vars_into_aligned1 must preserve existing SNV alongside newly planted 126 bp ITD"
        );
        assert!(
            var_data2.ref_coverage.contains_key(&28_034_124),
            "seed_fallback_wildtype_ref must populate Normal wildtype depth at Tumor-only SV locus"
        );
    }

    /// Real-data provenance:
    /// Verbatim `GRCh38` `FLT3_REF_SEQ` (`chr13:28033853-28034320`), `CALR_REF_SEQ`
    /// (`chr19:12943650-12943938`), `CHR1_SUBTEL_SEQ` (`chr1:33944-34144`), and `C08-D3` / `C06-D4`
    /// reads (`m0_itd_calr.json`, `m0_sink_dup.json`).
    #[test]
    fn wave_d2_supplementary_mapq_prefilter_k21_fallback_resolve_spec_and_pstd_guards() {
        let cfg = compat_off_config();

        // 1. `0x0800` supplementary alignment must be rejected when `skip_secondary_and_supplementary()`.
        let mut supp_ctx = new_local_sv_context("chr19", CALR_START1, CALR_END1, &cfg).unwrap();
        let mut supp_rec = tuple_to_sam_record("chr19", &SRR30868984_CALR_52D[0]);
        supp_rec.flags |= 0x0800;
        observe_record_for_local_sv(&mut supp_ctx, &supp_rec, SampleColor::Tumor, &cfg);
        assert!(
            supp_ctx.collector.windows().is_empty(),
            "0x0800 supplementary record must be skipped when skip_secondary_and_supplementary() is true"
        );

        // 2. Lossless `MAPQ=0` window pre-filter skips low-MAPQ windows without assembling,
        //    while preserving placed-OEA reads with `mate_mapq == None` (`-> 255` upper bound).
        let mut low_mq_ctx = new_local_sv_context("chr19", CALR_START1, CALR_END1, &cfg).unwrap();
        for t in SRR30868984_CALR_52D {
            let mut rec = tuple_to_sam_record("chr19", t);
            rec.mapping_quality = Some(2);
            rec.mq = Some(2);
            observe_record_for_local_sv(&mut low_mq_ctx, &rec, SampleColor::Tumor, &cfg);
        }
        let mut calr_ref = make_in_memory_reference("chr19", CALR_START1, CALR_REF_SEQ);
        let mut low_mq_vd = VariationData::new();
        let low_mq_sum = run_local_sv_single(
            &low_mq_ctx,
            &mut low_mq_vd,
            &mut calr_ref,
            "chr19",
            58_617_616,
            &cfg,
        )
        .unwrap();
        assert_eq!(low_mq_sum.windows_visited, 1);
        assert_eq!(
            low_mq_sum.windows_assembled, 0,
            "MAPQ=2 < eff_min_mapq=10 window must be short-circuited by lossless MAPQ pre-filter"
        );

        let mut oea_none_ctx = new_local_sv_context("chr19", CALR_START1, CALR_END1, &cfg).unwrap();
        for (idx, t) in SRR30868984_CALR_52D[..6].iter().enumerate() {
            let mut rec = if idx == 0 {
                let mut m = tuple_to_sam_record("chr19", t);
                m.mapping_quality = Some(60);
                m
            } else {
                let mut o = tuple_to_placed_oea_record("chr19", t, false);
                o.mq = None;
                o
            };
            rec.name = format!("oea_none_{idx}").into_bytes();
            observe_record_for_local_sv(&mut oea_none_ctx, &rec, SampleColor::Tumor, &cfg);
        }
        let oea_win = oea_none_ctx.collector.window(0).unwrap();
        assert!(
            is_window_active(oea_win, &cfg),
            "placed-OEA reads with mate_mapq=None (-> 255) must keep window active"
        );

        // 3. `k = 21` fallback in `assemble_window_contigs` rescues a 36 bp soft-clip-only insertion
        //    (`CHR1_SUBTEL_SEQ[..36]` into `CALR_REF_SEQ` at offset 120) where 3'- and 5'-clipped
        //    reads overlap by 24 bp (`< 30` node_k at `k = 31`, `>= 20` node_k at `k = 21`).
        let ins36 = &CHR1_SUBTEL_SEQ[..36];
        let mut ins36_hap = Vec::with_capacity(CALR_REF_SEQ.len() + 36);
        ins36_hap.extend_from_slice(&CALR_REF_SEQ[..120]);
        ins36_hap.extend_from_slice(ins36);
        ins36_hap.extend_from_slice(&CALR_REF_SEQ[120..]);
        let left_clip_seq = &ins36_hap[40..150]; // 80 bp left flank + first 30 bp of ins36 (110 bp)
        let right_clip_seq = &ins36_hap[126..236]; // last 30 bp of ins36 (24 bp overlap!) + 80 bp right flank (110 bp)
        let mut clip36_ctx = new_local_sv_context("chr19", CALR_START1, CALR_END1, &cfg).unwrap();
        for i in 0..4usize {
            let l_rec = SamRecord {
                name: format!("clip36_L_{i}").into_bytes(),
                flags: 99,
                reference_name: Some("chr19".to_string()),
                alignment_start: Some(Pos1(CALR_START1.0 + 40)),
                alignment_end: Some(Pos1(CALR_START1.0 + 119)),
                mapping_quality: Some(60),
                cigar: vec![(80, CigarKind::Match), (30, CigarKind::SoftClip)],
                sequence: left_clip_seq.to_vec(),
                quality_scores: SRR30868984_CALR_52D[0].qual[..110].to_vec(),
                mate_reference_name: Some("=".to_string()),
                mq: Some(60),
                ..SamRecord::default()
            };
            let r_rec = SamRecord {
                name: format!("clip36_R_{i}").into_bytes(),
                flags: 147,
                reference_name: Some("chr19".to_string()),
                alignment_start: Some(Pos1(CALR_START1.0 + 120)),
                alignment_end: Some(Pos1(CALR_START1.0 + 199)),
                mapping_quality: Some(60),
                cigar: vec![(30, CigarKind::SoftClip), (80, CigarKind::Match)],
                sequence: right_clip_seq.to_vec(),
                quality_scores: SRR30868984_CALR_52D[1].qual[..110].to_vec(),
                mate_reference_name: Some("=".to_string()),
                mq: Some(60),
                ..SamRecord::default()
            };
            observe_record_for_local_sv(&mut clip36_ctx, &l_rec, SampleColor::Tumor, &cfg);
            observe_record_for_local_sv(&mut clip36_ctx, &r_rec, SampleColor::Tumor, &cfg);
        }
        let mut clip36_vd = VariationData::new();
        let clip36_sum = run_local_sv_single(
            &clip36_ctx,
            &mut clip36_vd,
            &mut calr_ref,
            "chr19",
            58_617_616,
            &cfg,
        )
        .unwrap();
        assert_eq!(
            clip36_sum.events_planted_tumor, 1,
            "k=21 fallback must rescue 36 bp soft-clip insertion with 24 bp overlap"
        );

        // 4. `resolve_plant_spec` Complex & Inversion guards (`#106 B1`, `#105 M7`, `#107 B4/R`).
        let mut sym50_cfg = compat_off_config();
        sym50_cfg.sv_min_len = 50;
        let cpx_sub_del = AlignedSvEvent {
            pos: Pos1(CALR_START1.0 + 20),
            ref_allele: CALR_REF_SEQ[20..75].to_vec(), // 55 bp >= 50
            alt_allele: CHR1_SUBTEL_SEQ[..10].to_vec(), // 10 bp -> net_del = 45 < 50!
            kind: SvEventKind::Complex,
            sv_len: -45,
            edit_distance: 55,
            score: 120,
        };
        assert!(
            resolve_plant_spec(&cpx_sub_del, &mut calr_ref, "chr19", 58_617_616, &sym50_cfg)
                .unwrap()
                .is_none(),
            "Complex with ref_len=55 >= 50 and net_del=45 < 50 must NOT fabricate '-45'"
        );
        let cpx_sub_ins_keep_exp = AlignedSvEvent {
            pos: Pos1(CALR_START1.0 + 20),
            ref_allele: CALR_REF_SEQ[20..40].to_vec(), // 20 bp < 50
            alt_allele: CHR1_SUBTEL_SEQ[..60].to_vec(), // 60 bp >= 50 -> net_ins = 40 < 50!
            kind: SvEventKind::Complex,
            sv_len: 40,
            edit_distance: 50,
            score: 120,
        };
        let exp_spec = resolve_plant_spec(
            &cpx_sub_ins_keep_exp,
            &mut calr_ref,
            "chr19",
            58_617_616,
            &sym50_cfg,
        )
        .unwrap()
        .expect("explicit -20^... when ref_len < sv_min_cap and net_ins < sv_min_cap");
        assert!(
            exp_spec.desc_key.starts_with("-20^"),
            "must keep explicit -20^... instead of symbolic +<ins40>, got {}",
            exp_spec.desc_key
        );

        let mut parity_cfg = Config::default(); // canonical_sv_vcf_anchoring=false, sv_respect_min_len=false
        parity_cfg.sv_min_len = 50;
        let inv80 = AlignedSvEvent {
            pos: Pos1(CALR_START1.0 + 20),
            ref_allele: CALR_REF_SEQ[20..100].to_vec(),
            alt_allele: {
                let mut v = CALR_REF_SEQ[20..100].to_vec();
                reverse_complement(&mut v);
                v
            },
            kind: SvEventKind::Inversion,
            sv_len: 80,
            edit_distance: 60,
            score: 140,
        };
        let inv80_spec =
            resolve_plant_spec(&inv80, &mut calr_ref, "chr19", 58_617_616, &parity_cfg)
                .unwrap()
                .unwrap();
        assert_eq!(
            inv80_spec.desc_key, "-80<inv0>",
            "negative <inv-N> must be clamped to <inv0> when canonical_sv_vcf_anchoring & sv_respect_min_len are false"
        );

        // 5. `synthetic_ref_variation_from_count(i32::MAX)` overflow safety (`#104 M2`),
        //    `subtract_self_ref_at_pos` `f1r2`/`f2r1`/`duplex_cnt` scaling (`#106 m12`),
        //    and real `pstd == false` on identical-offset reads (`#105 S11`, `#107 R`).
        let max_rv = synthetic_ref_variation_from_count(i32::MAX, &cfg);
        assert_eq!(max_rv.cnt, i32::MAX);
        assert_eq!(max_rv.fwd.saturating_add(max_rv.rev), i32::MAX);

        let mut orient_vd = VariationData::new();
        let pos_o = CALR_START1.0 as i32;
        let rb_o = CALR_REF_SEQ[0];
        let rk_o = std::str::from_utf8(std::slice::from_ref(&rb_o)).unwrap();
        {
            let rv = get_variation(&mut orient_vd.non_insertion_variants, pos_o, rk_o);
            rv.cnt = 10;
            rv.fwd = 5;
            rv.rev = 5;
            rv.hicnt = 10;
            rv.f1r2 = 6;
            rv.f2r1 = 4;
            rv.duplex_cnt = 10;
        }
        subtract_self_ref_at_pos(&mut orient_vd, pos_o, Some(rb_o), 6, 3, (0, 0));
        let rv_after = orient_vd
            .non_insertion_variants
            .get(&pos_o)
            .unwrap()
            .map
            .get(rk_o)
            .unwrap();
        assert_eq!(rv_after.cnt, 4);
        assert!(rv_after.f1r2 + rv_after.f2r1 <= 4);
        assert!(rv_after.duplex_cnt <= 4);

        let mut uniform_ctx = new_local_sv_context("chr19", CALR_START1, CALR_END1, &cfg).unwrap();
        for idx in 0..4usize {
            let mut rec = tuple_to_sam_record("chr19", &SRR30868984_CALR_52D[0]);
            rec.name = format!("uniform_dup_{idx}").into_bytes();
            observe_record_for_local_sv(&mut uniform_ctx, &rec, SampleColor::Tumor, &cfg);
        }
        let mut uniform_vd = VariationData::new();
        run_local_sv_single(
            &uniform_ctx,
            &mut uniform_vd,
            &mut calr_ref,
            "chr19",
            58_617_616,
            &cfg,
        )
        .unwrap();
        let planted_uniform = uniform_vd
            .non_insertion_variants
            .get(&12_943_751)
            .unwrap()
            .map
            .get("-52")
            .unwrap();
        assert!(
            !planted_uniform.pstd && !planted_uniform.qstd,
            "identical-offset, identical-quality reads must NOT force pstd=true or qstd=true"
        );
    }

    /// Real-data provenance:
    /// Verbatim `GRCh38` `FLT3_REF_SEQ` & `CALR_REF_SEQ` + `C08-D3` / `C06-D4` clinical reads.
    /// Verifies somatic shifted-repeat inline coverage (`LikelySomatic` with `Normal VD = 1`,
    /// partial inline upgrade removing stale shifted `aligned1` duplicate without double-subtracting
    /// `RD`), sub-threshold Tumor `cnt > 0` under `normal_passes_primary`, `existing.variants`
    /// `HICOV`/`DP`/`RD` synchronization, split-tile `plant_pos` seam ownership, and per-window
    /// SV eviction VAF scaling (`sv_retained >= 64 && sv_seen > sv_retained`).
    #[test]
    fn wave_d2_somatic_shifted_inline_subthreshold_loh_split_tile_and_eviction_scaling() {
        let mut cfg = compat_off_config();
        cfg.bam = "tumor.cram|normal.cram".to_string();
        cfg.fisher = true;

        let calr_region = Region {
            chr: "chr19".to_string(),
            start: CALR_START1,
            end: CALR_END1,
            gene: "CALR".to_string(),
            amplicon: None,
        };
        let mut calr_lens = HashMap::new();
        calr_lens.insert("chr19".to_string(), 58_617_616usize);

        // 1. Somatic shifted-repeat inline coverage (`#105 M3b`):
        //    `aligned1` already covers CALR 52D (`VD = 6`) at shifted repeat pos `12_943_758`,
        //    while Normal has `1` soft-clipped mutant read (`VD = 1`) + `24` WT reads.
        //    Normal MUST plant at `(12_943_758, "-52")` so `somatic_post_process_at` classifies
        //    `LikelySomatic` (`Normal VD = 1`) instead of false `StrongSomatic`!
        let mut ctx_shift = new_local_sv_context("chr19", CALR_START1, CALR_END1, &cfg).unwrap();
        for t in &SRR30868984_CALR_52D[..6] {
            observe_record_for_local_sv(
                &mut ctx_shift,
                &tuple_to_sam_record("chr19", t),
                SampleColor::Tumor,
                &cfg,
            );
        }
        observe_record_for_local_sv(
            &mut ctx_shift,
            &tuple_to_sam_record("chr19", &SRR30868984_CALR_52D[0]),
            SampleColor::Normal,
            &cfg,
        );
        for rep in 0..8usize {
            for wt in &SRR30868984_CALR_52D[6..] {
                let mut nrec = tuple_to_sam_record("chr19", wt);
                nrec.name = format!("{}.n{rep}", wt.qname).into_bytes();
                observe_record_for_local_sv(&mut ctx_shift, &nrec, SampleColor::Normal, &cfg);
                if rep < 4 {
                    let mut trec = nrec.clone();
                    trec.name = format!("{}.t{rep}", wt.qname).into_bytes();
                    observe_record_for_local_sv(&mut ctx_shift, &trec, SampleColor::Tumor, &cfg);
                }
            }
        }

        let mut calr_ref = make_in_memory_reference("chr19", CALR_START1, CALR_REF_SEQ);
        let mut seed_shift_vd1 = VariationData::new();
        seed_shift_vd1.ref_coverage.insert(12_943_758, 18);
        let rb_758 =
            std::str::from_utf8(&CALR_REF_SEQ[(12_943_758 - CALR_START1.0) as usize..][..1])
                .unwrap();
        *get_variation(
            &mut seed_shift_vd1.non_insertion_variants,
            12_943_758,
            rb_758,
        ) = synthetic_ref_variation_from_count(12, &cfg);
        let inline6 = get_variation(
            &mut seed_shift_vd1.non_insertion_variants,
            12_943_758,
            "-52",
        );
        inline6.reset_counts_compat(true);
        for k in 0..6i32 {
            inline6.add_cnt(k % 2 == 1, 30 + k, 37.0, 60, 0.0, cfg.base_qual);
        }
        let mut aligned1_shift = ToVarsBuilder::new(&calr_ref, &calr_region, &calr_lens, &cfg)
            .build_aligned_variants(&seed_shift_vd1);
        let empty_ref1: rustc_hash::FxHashMap<i32, CompactRefSite> =
            rustc_hash::FxHashMap::default();
        let mut vd2_shift = VariationData::new();
        seed_fallback_wildtype_ref(&mut vd2_shift, 12_943_758, 24, &calr_ref, "chr19", &cfg);

        run_local_sv_somatic(
            &ctx_shift,
            &empty_ref1,
            &mut aligned1_shift,
            &mut vd2_shift,
            &mut calr_ref,
            &calr_region,
            &calr_lens,
            &cfg,
        )
        .unwrap();
        let aligned2_shift = ToVarsBuilder::new(&calr_ref, &calr_region, &calr_lens, &cfg)
            .build_aligned_variants(&vd2_shift);
        let calls_shift = somatic_post_process_at(
            &cfg,
            &calr_region,
            &aligned1_shift,
            &aligned2_shift,
            &vd2_shift.splice,
            None,
            151,
        );
        assert_eq!(calls_shift.len(), 1);
        assert_eq!(
            calls_shift[0].status, "LikelySomatic",
            "shifted inline Tumor + 1-read Normal SV must pair as LikelySomatic, got {}",
            calls_shift[0].status
        );
        assert_eq!(calls_shift[0].variant2.as_ref().unwrap().pos_coverage, 1);

        // 2. Partial shifted inline upgrade (`#105 M3a`, `#107 B3`):
        //    `aligned1` has `2` inline `-52` reads at shifted `12_943_758` while `sv_local` rescues
        //    `6` Tumor reads -> stale `12_943_758` variant must be removed so only ONE `VD = 6`
        //    Tumor call is emitted!
        let mut seed_part_vd1 = VariationData::new();
        for &p in &[12_943_751i32, 12_943_758] {
            seed_part_vd1.ref_coverage.insert(p, 18);
            let rb_p =
                std::str::from_utf8(&CALR_REF_SEQ[(p as u32 - CALR_START1.0) as usize..][..1])
                    .unwrap();
            *get_variation(&mut seed_part_vd1.non_insertion_variants, p, rb_p) =
                synthetic_ref_variation_from_count(if p == 12_943_758 { 16 } else { 18 }, &cfg);
        }
        let inline2 = get_variation(&mut seed_part_vd1.non_insertion_variants, 12_943_758, "-52");
        inline2.reset_counts_compat(true);
        inline2.add_cnt(false, 35, 37.0, 60, 0.0, cfg.base_qual);
        inline2.add_cnt(true, 40, 37.0, 60, 0.0, cfg.base_qual);
        let mut aligned1_part = ToVarsBuilder::new(&calr_ref, &calr_region, &calr_lens, &cfg)
            .build_aligned_variants(&seed_part_vd1);
        let mut vd2_part = VariationData::new();
        seed_fallback_wildtype_ref(&mut vd2_part, 12_943_751, 24, &calr_ref, "chr19", &cfg);
        seed_fallback_wildtype_ref(&mut vd2_part, 12_943_758, 24, &calr_ref, "chr19", &cfg);
        run_local_sv_somatic(
            &ctx_shift,
            &empty_ref1,
            &mut aligned1_part,
            &mut vd2_part,
            &mut calr_ref,
            &calr_region,
            &calr_lens,
            &cfg,
        )
        .unwrap();
        let non_empty_tumor_loci: Vec<i32> = aligned1_part
            .iter()
            .filter(|(_, vs)| !vs.variants.is_empty())
            .map(|(&p, _)| p)
            .collect();
        assert_eq!(
            non_empty_tumor_loci,
            vec![12_943_751],
            "stale shifted inline duplicate at 12943758 must be removed on partial upgrade"
        );

        // 3. Sub-threshold Tumor `cnt = 1 > 0` when `normal_passes_primary` (`#106 M1`):
        let mut ctx_loh = new_local_sv_context("chr19", CALR_START1, CALR_END1, &cfg).unwrap();
        observe_record_for_local_sv(
            &mut ctx_loh,
            &tuple_to_sam_record("chr19", &SRR30868984_CALR_52D[0]),
            SampleColor::Tumor,
            &cfg,
        );
        for t in &SRR30868984_CALR_52D[..6] {
            observe_record_for_local_sv(
                &mut ctx_loh,
                &tuple_to_sam_record("chr19", t),
                SampleColor::Normal,
                &cfg,
            );
        }
        for rep in 0..8usize {
            for wt in &SRR30868984_CALR_52D[6..] {
                let mut trec = tuple_to_sam_record("chr19", wt);
                trec.name = format!("loh_wt_t_{rep}_{}", wt.qname).into_bytes();
                observe_record_for_local_sv(&mut ctx_loh, &trec, SampleColor::Tumor, &cfg);
                let mut nrec = trec.clone();
                nrec.name = format!("loh_wt_n_{rep}_{}", wt.qname).into_bytes();
                observe_record_for_local_sv(&mut ctx_loh, &nrec, SampleColor::Normal, &cfg);
            }
        }
        let mut aligned1_loh: JavaHashMap<i32, Vars> = JavaHashMap::new();
        let mut ref1_loh: rustc_hash::FxHashMap<i32, CompactRefSite> =
            rustc_hash::FxHashMap::default();
        ref1_loh.insert(
            12_943_751,
            CompactRefSite {
                total_cov: 25,
                duprate: 0.0,
                cnt: synthetic_ref_variation_from_count(24, &cfg),
            },
        );
        let mut vd2_loh = VariationData::new();
        seed_fallback_wildtype_ref(&mut vd2_loh, 12_943_751, 18, &calr_ref, "chr19", &cfg);
        run_local_sv_somatic(
            &ctx_loh,
            &ref1_loh,
            &mut aligned1_loh,
            &mut vd2_loh,
            &mut calr_ref,
            &calr_region,
            &calr_lens,
            &cfg,
        )
        .unwrap();
        let tumor_loh_vd = aligned1_loh
            .get(&12_943_751)
            .and_then(|vs| vs.variants.first())
            .map(|v| v.pos_coverage);
        assert_eq!(
            tumor_loh_vd,
            Some(1),
            "sub-threshold Tumor cnt=1 must be planted when normal_passes_primary is true"
        );

        // 4. Split-tile `plant_pos` ownership (`#106 B4`):
        //    Canonical `spec.target_pos = 12_943_751` (owned by Sub-tile A `..=12_943_751`) while
        //    both sub-tiles see partial `2x` inline `-52` at `ep = 12_943_758` (owned by Sub-tile B
        //    `12_943_752..=CALR_END1`). Sub-tile A must plant 0; Sub-tile B must upgrade `12_943_758`!
        let mut ctx_seam = new_local_sv_context("chr19", CALR_START1, CALR_END1, &cfg).unwrap();
        for t in SRR30868984_CALR_52D {
            observe_record_for_local_sv(
                &mut ctx_seam,
                &tuple_to_sam_record("chr19", t),
                SampleColor::Tumor,
                &cfg,
            );
        }
        let mk_partial_seam_vd = |owning: (Pos1, Pos1)| -> VariationData {
            let mut vd = VariationData::new();
            vd.owning_range = Some(owning);
            vd.split_parent_start = Some(CALR_START1);
            vd.split_parent_end = Some(CALR_END1);
            vd.ref_coverage.insert(12_943_758, 5);
            let iv = get_variation(&mut vd.non_insertion_variants, 12_943_758, "-52");
            iv.reset_counts_compat(true);
            iv.add_cnt(false, 35, 37.0, 60, 0.0, cfg.base_qual);
            iv.add_cnt(false, 40, 37.0, 60, 0.0, cfg.base_qual);
            vd
        };
        let mut vd_tile_a = mk_partial_seam_vd((CALR_START1, Pos1(12_943_751)));
        let mut vd_tile_b = mk_partial_seam_vd((Pos1(12_943_752), CALR_END1));
        let single_cfg = compat_off_config();
        let sum_a = run_local_sv_single(
            &ctx_seam,
            &mut vd_tile_a,
            &mut calr_ref,
            "chr19",
            58_617_616,
            &single_cfg,
        )
        .unwrap();
        let sum_b = run_local_sv_single(
            &ctx_seam,
            &mut vd_tile_b,
            &mut calr_ref,
            "chr19",
            58_617_616,
            &single_cfg,
        )
        .unwrap();
        assert_eq!(
            sum_a.events_planted_tumor, 0,
            "Sub-tile A must NOT plant onto unowned shifted inline pos 12943758"
        );
        assert_eq!(
            sum_b.events_planted_tumor, 1,
            "Sub-tile B owning final plant_pos 12943758 must upgrade it from 2 -> 6"
        );

        // 5. Per-window SV eviction scaling (`#105 M4`):
        //    Cap window SV budget at ~80 retained SV reads (`>= 64`) and stream `160` SV reads
        //    (`32` mutant `57 bp` ITD + `128` short-clipped background reads -> `2x` eviction)
        //    against `raw_existing_cov = 1,600` (`true VAF = 32 / 1,600 = 2.0% >= -f 0.015`).
        let mut evict_cfg = compat_off_config();
        evict_cfg.freq = 0.015;
        let read_b = CollectedSvRead::estimated_bytes_for(
            SRR15006484_57BP_COHORT[0].seq.len(),
            SRR15006484_57BP_COHORT[0].qual.len(),
        );
        let evict_col = LocalSvCollector::new(
            "chr13",
            FLT3_START1,
            FLT3_END1,
            CollectorConfig {
                max_window_bytes: (read_b * 80 * 100) / 75,
                max_tile_bytes: MAX_WINDOW_BYTES,
                sv_budget_percent: 75,
                allow_placed_oea: true,
                ..CollectorConfig::default()
            },
        )
        .unwrap();
        let mut evict_ctx = LocalSvContext {
            collector: evict_col,
            sink_tracker: BinDensityTracker::new(DEFAULT_SINK_GUARD_CONFIG),
            long_read_collector: None,
            sv_caps: None,
        };
        for rep in 0..32usize {
            let mut mrec = tuple_to_sam_record("chr13", &SRR15006484_57BP_COHORT[rep % 6]);
            mrec.name = format!("evict_mut_{rep}").into_bytes();
            observe_record_for_local_sv(&mut evict_ctx, &mrec, SampleColor::Tumor, &evict_cfg);
        }
        for rep in 0..128usize {
            let mut bg = tuple_to_sam_record("chr13", &SRR15006484_57BP_COHORT[6 + (rep % 2)]);
            bg.name = format!("evict_bg_clip_{rep}").into_bytes();
            bg.cigar = vec![(91, CigarKind::Match), (10, CigarKind::SoftClip)];
            observe_record_for_local_sv(&mut evict_ctx, &bg, SampleColor::Tumor, &evict_cfg);
        }
        let w0 = evict_ctx.collector.window(0).unwrap();
        assert!(w0.sv_retained_count(SampleColor::Tumor) >= 64);
        assert_eq!(w0.sv_seen(SampleColor::Tumor), 160);

        let mut flt3_ref = make_in_memory_reference("chr13", FLT3_START1, FLT3_REF_SEQ);
        let mut evict_vd = VariationData::new();
        evict_vd.ref_coverage.insert(28_034_124, 1_600);
        let rb_124 =
            std::str::from_utf8(&FLT3_REF_SEQ[(28_034_124 - FLT3_START1.0) as usize..][..1])
                .unwrap();
        *get_variation(&mut evict_vd.non_insertion_variants, 28_034_124, rb_124) =
            synthetic_ref_variation_from_count(1_584, &evict_cfg);
        let evict_sum = run_local_sv_single(
            &evict_ctx,
            &mut evict_vd,
            &mut flt3_ref,
            "chr13",
            114_364_328,
            &evict_cfg,
        )
        .unwrap();
        assert_eq!(evict_sum.events_planted_tumor, 1);
        let flt3_region = Region {
            chr: "chr13".to_string(),
            start: FLT3_START1,
            end: FLT3_END1,
            gene: "FLT3".to_string(),
            amplicon: None,
        };
        let mut flt3_lens = HashMap::new();
        flt3_lens.insert("chr13".to_string(), 114_364_328usize);
        let evict_aligned = ToVarsBuilder::new(&flt3_ref, &flt3_region, &flt3_lens, &evict_cfg)
            .build_aligned_variants(&evict_vd);
        let evict_v = &evict_aligned
            .get(&28_034_124)
            .expect("scaled 57bp ITD")
            .variants[0];
        assert!(
            evict_v.frequency >= 0.015,
            "per-window SV eviction scaling must preserve VAF >= 1.5% against raw_existing_cov=1600, got {} (VD={})",
            evict_v.frequency,
            evict_v.pos_coverage
        );
    }

    /// Real-data provenance:
    /// Verbatim `GRCh38` `FLT3_REF_SEQ` (`chr13:28033853-28034320`), `CALR_REF_SEQ`
    /// (`chr19:12943650-12943938`), and `C08-D3` (`SRR15006504`, `SRR15006484`) / `C06-D4`
    /// (`SRR30868984`) reads (`m0_itd_calr.json`). Verifies deterministic competitive tie-breaking,
    /// `SPLITREAD + SPANPAIR <= VD` & `HICOV <= DP` at multi-allelic `plant_pos`, cis non-conflicting
    /// `Ref`-preserving scoring, Normal `MAPQ=0` rejection before competition, `|sv_len|/8` bucket
    /// diversity, homopolymer `can_strip_1bp` guard, real `Ref` read metrics, and `existing.variants`
    /// `HICOV`/`DP`/`RD` synchronization in `merge_sv_vars_into_aligned1`.
    #[test]
    fn wave_d2_competitive_tie_break_hicov_dp_homopolymer_core_and_aligned1_sync() {
        let cfg = compat_off_config();

        // 1. Homopolymer-adjacent 1-bp deletion in `extract_all_acgt_trimmed_core` (`#107 R`):
        //    When a 1-bp deletion sits immediately upstream of a `>= 33 bp` homopolymer run
        //    (constructed by repeating real `FLT3_REF_SEQ[113..117]` `"AAAA"` flanking real `FLT3_REF_SEQ`),
        //    `can_strip_1bp` must NOT treat the 1-bp indel as an isolated SNP.
        assert_eq!(&FLT3_REF_SEQ[113..117], b"AAAA");
        let mut hp_ref = Vec::with_capacity(96);
        hp_ref.extend_from_slice(&FLT3_REF_SEQ[..20]); // 20 bp real prefix ending in 'T'
        hp_ref.push(FLT3_REF_SEQ[1]); // 1 bp deleted base ('C')
        for _ in 0..9 {
            hp_ref.extend_from_slice(&FLT3_REF_SEQ[113..117]); // 36 'A's
        }
        hp_ref.extend_from_slice(&FLT3_REF_SEQ[200..220]); // 20 bp real suffix (total len = 77)
        let mut hp_alt = Vec::with_capacity(100);
        hp_alt.extend_from_slice(&hp_ref[..20]); // 20 bp prefix
                                                 // Omit `hp_ref[20]` ('C') before the 36-bp 'A' run, AND insert 5 bp real `FLT3_REF_SEQ[50..55]` at idx 65:
        hp_alt.extend_from_slice(&hp_ref[21..65]);
        hp_alt.extend_from_slice(&FLT3_REF_SEQ[50..55]);
        hp_alt.extend_from_slice(&hp_ref[65..]);
        if let TrimmedCoreProbe::Core((mid_off, _, _), sub) =
            extract_all_acgt_trimmed_core(Pos1(1), 0, &hp_ref, &hp_alt)
        {
            assert_eq!(
                sub.stripped_score,
                (20 - 16) * SV_LOCAL_ALIGN_CONFIG.scoring.match_score,
                "can_strip_1bp must NOT strip a 1-bp indel adjacent to a >=33 bp homopolymer"
            );
            assert_eq!(mid_off, 20);
        } else {
            panic!("expected TrimmedCoreProbe::Core on all-ACGT contig");
        }

        // 2. Multi-allelic planting at identical `plant_pos` (`#106 B2`):
        //    Two distinct alleles sharing mapped read spans (e.g. across overlapping windows)
        //    must NEVER double-subtract `ref_base`, NEVER violate `HICOV <= DP`, and NEVER
        //    sum `sv.splits` above max planted `VD` (`SPLITREAD + SPANPAIR <= VD`).
        let mut calr_ref = make_in_memory_reference("chr19", CALR_START1, CALR_REF_SEQ);
        let p_pos = (CALR_START1.0 + 100) as i32; // 12_943_750
        let mut multi_vd = VariationData::new();
        multi_vd.ref_coverage.insert(p_pos, 20);
        let rb_p = CALR_REF_SEQ[100];
        let rk_p = std::str::from_utf8(std::slice::from_ref(&rb_p)).unwrap();
        *get_variation(&mut multi_vd.non_insertion_variants, p_pos, rk_p) =
            synthetic_ref_variation_from_count(20, &cfg);

        let ev_a = AlignedSvEvent {
            pos: Pos1(p_pos as u32),
            ref_allele: vec![rb_p],
            alt_allele: {
                let mut v = vec![rb_p];
                v.extend_from_slice(&FLT3_REF_SEQ[..40]);
                v
            },
            kind: SvEventKind::Insertion,
            sv_len: 40,
            edit_distance: 40,
            score: 180,
        };
        let ev_b = AlignedSvEvent {
            pos: Pos1(p_pos as u32),
            ref_allele: vec![rb_p],
            alt_allele: {
                let mut v = vec![rb_p];
                v.extend_from_slice(&FLT3_REF_SEQ[40..85]);
                v
            },
            kind: SvEventKind::Insertion,
            sv_len: 45,
            edit_distance: 45,
            score: 175,
        };
        let spec_a = resolve_plant_spec(&ev_a, &mut calr_ref, "chr19", 58_617_616, &cfg)
            .unwrap()
            .unwrap();
        let spec_b = resolve_plant_spec(&ev_b, &mut calr_ref, "chr19", 58_617_616, &cfg)
            .unwrap()
            .unwrap();

        let mut acc_a = SampleAltAccum::default();
        for i in 0..14i32 {
            acc_a
                .variation
                .add_cnt(i % 2 == 1, 25 + i, 36.0, 60, 0.0, cfg.base_qual);
            acc_a.mapped_alt_cnt += 1;
            acc_a
                .mapped_spans
                .push((p_pos - 20, p_pos + 20, i % 2 == 1));
        }
        let mut acc_b = SampleAltAccum::default();
        for i in 0..12i32 {
            acc_b
                .variation
                .add_cnt(i % 2 == 1, 25 + i, 36.0, 60, 0.0, cfg.base_qual);
            acc_b.mapped_alt_cnt += 1;
            acc_b
                .mapped_spans
                .push((p_pos - 20, p_pos + 20, i % 2 == 1));
        }
        assert!(plant_into_variation_data(
            &mut multi_vd,
            &ev_a,
            &spec_a,
            &acc_a,
            6,
            &calr_ref,
            "chr19",
            58_617_616,
            &cfg,
        ));
        assert!(plant_into_variation_data(
            &mut multi_vd,
            &ev_b,
            &spec_b,
            &acc_b,
            6,
            &calr_ref,
            "chr19",
            58_617_616,
            &cfg,
        ));
        let calr_region = Region {
            chr: "chr19".to_string(),
            start: CALR_START1,
            end: CALR_END1,
            gene: "CALR".to_string(),
            amplicon: None,
        };
        let mut calr_lens = HashMap::new();
        calr_lens.insert("chr19".to_string(), 58_617_616usize);
        let built_multi = ToVarsBuilder::new(&calr_ref, &calr_region, &calr_lens, &cfg)
            .build_aligned_variants(&multi_vd);
        let vs_multi = built_multi.get(&p_pos).unwrap();
        let top_v = &vs_multi.variants[0];
        let sv_parts: Vec<i32> = vs_multi
            .sv
            .split('-')
            .filter_map(|s| s.parse::<i32>().ok())
            .collect();
        assert!(
            sv_parts[0] + sv_parts[1] <= top_v.pos_coverage,
            "SPLITREAD + SPANPAIR ({} + {}) must be <= top VD ({})",
            sv_parts[0],
            sv_parts[1],
            top_v.pos_coverage
        );
        for v in &vs_multi.variants {
            assert!(
                v.hicov <= v.total_pos_cov,
                "HICOV ({}) must never exceed DP ({})",
                v.hicov,
                v.total_pos_cov
            );
        }

        // 3. `hydrate_tumor_ref_into_sv_var_data` + `merge_sv_vars_into_aligned1` (`#106 M3`):
        //    Pre-existing SNV at `28_034_054` must have its `total_pos_cov`, `ref_fwd_cov`,
        //    `ref_rev_cov`, and `hicov` synchronized with the newly planted 126 bp ITD!
        let mut som_cfg = compat_off_config();
        som_cfg.bam = "tumor.cram|normal.cram".to_string();
        let flt3_region = Region {
            chr: "chr13".to_string(),
            start: FLT3_START1,
            end: FLT3_END1,
            gene: "FLT3".to_string(),
            amplicon: None,
        };
        let mut flt3_lens = HashMap::new();
        flt3_lens.insert("chr13".to_string(), 114_364_328usize);
        let mut flt3_ref = make_in_memory_reference("chr13", FLT3_START1, FLT3_REF_SEQ);

        let mut seed_snv_vd = VariationData::new();
        seed_snv_vd.ref_coverage.insert(28_034_054, 16);
        let ref_u8 = FLT3_REF_SEQ[(28_034_054 - FLT3_START1.0) as usize];
        let alt_str = if ref_u8 == b'A' { "G" } else { "A" };
        let ref_str = std::str::from_utf8(std::slice::from_ref(&ref_u8)).unwrap();
        *get_variation(&mut seed_snv_vd.non_insertion_variants, 28_034_054, ref_str) =
            synthetic_ref_variation_from_count(12, &som_cfg);
        *get_variation(&mut seed_snv_vd.non_insertion_variants, 28_034_054, alt_str) =
            synthetic_ref_variation_from_count(4, &som_cfg);
        let mut aligned1_sync = ToVarsBuilder::new(&flt3_ref, &flt3_region, &flt3_lens, &som_cfg)
            .build_aligned_variants(&seed_snv_vd);

        let mut sync_ctx = new_local_sv_context("chr13", FLT3_START1, FLT3_END1, &som_cfg).unwrap();
        for t in SRR15006376_126BP_MUT {
            observe_record_for_local_sv(
                &mut sync_ctx,
                &tuple_to_sam_record("chr13", t),
                SampleColor::Tumor,
                &som_cfg,
            );
        }
        let empty_ref1: rustc_hash::FxHashMap<i32, CompactRefSite> =
            rustc_hash::FxHashMap::default();
        let mut sync_vd2 = VariationData::new();
        run_local_sv_somatic(
            &sync_ctx,
            &empty_ref1,
            &mut aligned1_sync,
            &mut sync_vd2,
            &mut flt3_ref,
            &flt3_region,
            &flt3_lens,
            &som_cfg,
        )
        .unwrap();
        let vs_054 = aligned1_sync.get(&28_034_054).unwrap();
        assert_eq!(vs_054.variants.len(), 2);
        assert_eq!(
            vs_054.variants[0].total_pos_cov, vs_054.variants[1].total_pos_cov,
            "all variants at multi-allelic Tumor locus must share synchronized total_pos_cov"
        );
        assert_eq!(
            vs_054.variants[0].hicov, vs_054.variants[1].hicov,
            "all variants at multi-allelic Tumor locus must share synchronized hicov"
        );
        assert_eq!(
            vs_054.variants[0].ref_fwd_cov, vs_054.variants[1].ref_fwd_cov,
            "all variants at multi-allelic Tumor locus must share synchronized ref_fwd_cov"
        );
        assert_eq!(
            vs_054.variants[0].ref_rev_cov, vs_054.variants[1].ref_rev_cov,
            "all variants at multi-allelic Tumor locus must share synchronized ref_rev_cov"
        );
        assert!(
            vs_054.variants[0].hicov >= 10,
            "hydrated SNV (4) + 126bp ITD (6) + remaining ref must be included in hicov, got {}",
            vs_054.variants[0].hicov
        );

        // 4. `select_diversified_window_events` reserves 1 slot per distinct `|sv_len|/8` bucket
        //    before filling remaining top-8 slots (`#106 M4`).
        let mut crowded_ranked: Vec<(CanonicalEventKey, WindowEventCandidate)> = Vec::new();
        for idx in 0..9u32 {
            let mut alt69 = Vec::with_capacity(70);
            alt69.extend_from_slice(&FLT3_REF_SEQ[..70]);
            crowded_ranked.push((
                (Pos1(28_034_115 + idx), vec![FLT3_REF_SEQ[0]], alt69.clone()),
                WindowEventCandidate {
                    event: AlignedSvEvent {
                        pos: Pos1(28_034_115 + idx),
                        ref_allele: vec![FLT3_REF_SEQ[0]],
                        alt_allele: alt69,
                        kind: SvEventKind::TandemDuplication,
                        sv_len: 69, // bucket 69 / 8 = 8
                        edit_distance: 69 + idx,
                        score: 300 - (idx as i32),
                    },
                    best_contig_min_support: 50 - idx,
                    best_contig_has_tumor_unique: true,
                },
            ));
        }
        let mut alt126 = Vec::with_capacity(127);
        alt126.extend_from_slice(&FLT3_REF_SEQ[..127]);
        crowded_ranked.push((
            (Pos1(28_034_054), vec![FLT3_REF_SEQ[0]], alt126.clone()),
            WindowEventCandidate {
                event: AlignedSvEvent {
                    pos: Pos1(28_034_054),
                    ref_allele: vec![FLT3_REF_SEQ[0]],
                    alt_allele: alt126,
                    kind: SvEventKind::TandemDuplication,
                    sv_len: 126, // bucket 126 / 8 = 15
                    edit_distance: 126,
                    score: 210,
                },
                best_contig_min_support: 4,
                best_contig_has_tumor_unique: true,
            },
        ));
        let diversified = select_diversified_window_events(crowded_ranked);
        assert_eq!(diversified.len(), MAX_SCORED_EVENTS_PER_WINDOW);
        assert!(
            diversified.iter().any(|(_, c)| c.event.sv_len == 126),
            "distinct |sv_len|/8 secondary subclone (126 bp) must be reserved against 9 perturbations of 69 bp"
        );

        // 5. Normal `MAPQ=0` repeat cluster in paired somatic mode must NOT steal reads from a
        //    valid `MAPQ=60` Tumor SV (`#105 M5c`), and forward-only `Ref` reads preserve real
        //    strand metrics via `SampleRefAccum` (`#106 M6`).
        let mut mq0_norm_ctx =
            new_local_sv_context("chr13", FLT3_START1, FLT3_END1, &som_cfg).unwrap();
        for t in &SRR15006484_57BP_COHORT[..6] {
            observe_record_for_local_sv(
                &mut mq0_norm_ctx,
                &tuple_to_sam_record("chr13", t),
                SampleColor::Tumor,
                &som_cfg,
            );
            let mut mq0_n = tuple_to_sam_record("chr13", t);
            mq0_n.mapping_quality = Some(0);
            mq0_n.mq = Some(0);
            observe_record_for_local_sv(&mut mq0_norm_ctx, &mq0_n, SampleColor::Normal, &som_cfg);
        }
        for rep in 0..4usize {
            let mut fwd_wt = tuple_to_sam_record("chr13", &SRR15006484_57BP_COHORT[9]);
            fwd_wt.flags &= !0x0010; // strictly forward-strand `Ref` reads
            fwd_wt.alignment_start = Some(Pos1(28_034_081));
            fwd_wt.alignment_end = Some(Pos1(28_034_229));
            fwd_wt.name = format!("fwd_wt_only_{rep}").into_bytes();
            observe_record_for_local_sv(&mut mq0_norm_ctx, &fwd_wt, SampleColor::Normal, &som_cfg);
        }
        let mut mq0_aligned1: JavaHashMap<i32, Vars> = JavaHashMap::new();
        let mut mq0_vd2 = VariationData::new();
        let mq0_sum = run_local_sv_somatic(
            &mq0_norm_ctx,
            &empty_ref1,
            &mut mq0_aligned1,
            &mut mq0_vd2,
            &mut flt3_ref,
            &flt3_region,
            &flt3_lens,
            &som_cfg,
        )
        .unwrap();
        assert_eq!(
            mq0_sum.events_planted_tumor, 1,
            "Normal MAPQ=0 artifact must NOT suppress MAPQ=60 Tumor 57bp ITD"
        );
        let rb_124_u8 = FLT3_REF_SEQ[(28_034_124 - FLT3_START1.0) as usize];
        let rk_124 = std::str::from_utf8(std::slice::from_ref(&rb_124_u8)).unwrap();
        if let Some(real_ref_v) = mq0_vd2
            .non_insertion_variants
            .get(&28_034_124)
            .and_then(|vm| vm.map.get(rk_124))
        {
            assert_eq!(
                real_ref_v.rev, 0,
                "SampleRefAccum must preserve real forward-only Ref strand (rev=0), got fwd={} rev={}",
                real_ref_v.fwd,
                real_ref_v.rev
            );
        }

        // 6. Competitive tie-breaking (`ev_m == best_m` exclusive winner) & cis non-conflicting
        //    `Ref`-preserving scoring (`#106 B2`, `#105 M5a/b`, `#107 R`):
        //    (a) Co-occurring clean `+69 bp` (`SRR15006504_69BP_MUT`) + 3 copies of `SRR15006504.530345`
        //        perturbed read (`9` total mutant reads): tied junction reads go exclusively to 1 winner
        //        so summed planted `VD` never exceeds `9` (`0` tied read duplication).
        let mut tie_ctx = new_local_sv_context("chr13", FLT3_START1, FLT3_END1, &cfg).unwrap();
        for t in SRR15006504_69BP_MUT {
            observe_record_for_local_sv(
                &mut tie_ctx,
                &tuple_to_sam_record("chr13", t),
                SampleColor::Tumor,
                &cfg,
            );
        }
        for extra in 0..3usize {
            let mut p_rec = tuple_to_sam_record("chr13", &SRR15006504_69BP_MUT[1]);
            p_rec.name = format!("tie_pert_{extra}").into_bytes();
            observe_record_for_local_sv(&mut tie_ctx, &p_rec, SampleColor::Tumor, &cfg);
        }
        for wt in &SRR15006484_57BP_COHORT[6..] {
            observe_record_for_local_sv(
                &mut tie_ctx,
                &tuple_to_sam_record("chr13", wt),
                SampleColor::Tumor,
                &cfg,
            );
        }
        let mut tie_vd = VariationData::new();
        run_local_sv_single(
            &tie_ctx,
            &mut tie_vd,
            &mut flt3_ref,
            "chr13",
            114_364_328,
            &cfg,
        )
        .unwrap();
        let total_planted_69_vd: i32 = tie_vd
            .insertion_variants
            .iter()
            .flat_map(|(_, vm)| vm.map.iter().map(|(_, v)| v.cnt))
            .sum();
        assert!(
            (6..=9).contains(&total_planted_69_vd),
            "exclusive tie-breaking must never double-count 9 mutant reads across tied perturbations, got sum VD={total_planted_69_vd}"
        );

        //    (b) Two non-conflicting SVs in one window (`-30D` at `FLT3` offset 50 + `-40D` at offset 220,
        //        `140 bp > MAX_CLUSTER_MERGE_MATCH_BP = 100` apart, `50 bp` & `60 bp` outer anchors):
        //        `250 bp` cis reads carrying BOTH deletions keep `Alt` on both calls (`VD(-30D) == 8`,
        //        `VD(-40D) == 4`), and reads carrying `-30D` that are wildtype across `-40D` preserve
        //        `ReadSupportClass::Ref` depth on `-40D` (`DP == 8`).
        let mut cis_seq = Vec::with_capacity(250);
        cis_seq.extend_from_slice(&FLT3_REF_SEQ[..50]);
        cis_seq.extend_from_slice(&FLT3_REF_SEQ[80..220]);
        cis_seq.extend_from_slice(&FLT3_REF_SEQ[260..320]); // 50 + 140 + 60 = 250 bp
        let mut only_up30_seq = Vec::with_capacity(250);
        only_up30_seq.extend_from_slice(&FLT3_REF_SEQ[..50]);
        only_up30_seq.extend_from_slice(&FLT3_REF_SEQ[80..280]); // 50 + 200 = 250 bp (`Alt` on -30D, `Ref` across -40D)
        let qual_250: Vec<u8> = SRR30868984_CALR_52D[0]
            .qual
            .iter()
            .cycle()
            .take(250)
            .copied()
            .collect();
        let mut cis_ctx = new_local_sv_context("chr13", FLT3_START1, FLT3_END1, &cfg).unwrap();
        for idx in 0..4usize {
            let cis_rec = SamRecord {
                name: format!("cis_both_{idx}").into_bytes(),
                flags: if idx % 2 == 0 { 99 } else { 147 },
                reference_name: Some("chr13".to_string()),
                alignment_start: Some(FLT3_START1),
                alignment_end: Some(Pos1(FLT3_START1.0 + 49)),
                mapping_quality: Some(60),
                cigar: vec![
                    (50, CigarKind::Match),
                    ((cis_seq.len() - 50) as u32, CigarKind::SoftClip),
                ],
                sequence: cis_seq.clone(),
                quality_scores: qual_250.clone(),
                mate_reference_name: Some("=".to_string()),
                mq: Some(60),
                ..SamRecord::default()
            };
            observe_record_for_local_sv(&mut cis_ctx, &cis_rec, SampleColor::Tumor, &cfg);
        }
        for idx in 0..4usize {
            let up30_rec = SamRecord {
                name: format!("up30_ref40_{idx}").into_bytes(),
                flags: if idx % 2 == 0 { 99 } else { 147 },
                reference_name: Some("chr13".to_string()),
                alignment_start: Some(FLT3_START1),
                alignment_end: Some(Pos1(FLT3_START1.0 + 279)),
                mapping_quality: Some(60),
                cigar: vec![
                    (50, CigarKind::Match),
                    (30, CigarKind::Deletion),
                    (200, CigarKind::Match),
                ],
                sequence: only_up30_seq.clone(),
                quality_scores: qual_250.clone(),
                mate_reference_name: Some("=".to_string()),
                mq: Some(60),
                ..SamRecord::default()
            };
            observe_record_for_local_sv(&mut cis_ctx, &up30_rec, SampleColor::Tumor, &cfg);
        }
        let mut cis_vd = VariationData::new();
        let cis_sum = run_local_sv_single(
            &cis_ctx,
            &mut cis_vd,
            &mut flt3_ref,
            "chr13",
            114_364_328,
            &cfg,
        )
        .unwrap();
        assert_eq!(
            cis_sum.events_planted_tumor, 2,
            "both non-conflicting cis deletions (-30D and -40D) in the same window must be planted"
        );
        let max_planted_dp = cis_vd.ref_coverage.values().copied().max().unwrap_or(0);
        assert!(
            max_planted_dp >= 8,
            "reads that are Alt on upstream -30D and Ref across downstream -40D must preserve Ref depth on -40D (DP >= 8, got {max_planted_dp})"
        );
    }

    /// Real-data provenance:
    /// Verbatim `GRCh38` `FLT3_REF_SEQ` / `CALR_REF_SEQ` / `CHR1_SUBTEL_SEQ` and `C08-D3`
    /// (`SRR15006376` `213 bp` ITD, `SRR15006484` `57 bp` ITD) / `C06-D4` (`SRR30868984`
    /// `CALR 52D`) clinical reads (`m0_itd_calr.json`).
    /// Verifies `estimate_read_var_offset` computes sequence-end offsets for soft-clipped reads
    /// (`ref_span < seq_len`) so varying clip positions produce `pstd = true` and `PMEAN > 8.0`
    /// while identical-coordinate stacks keep `pstd = false`.
    #[test]
    fn wave_d3_soft_clipped_offset_preserves_pstd_and_keeps_identical_stack_false() {
        let cfg = compat_off_config();
        let mut flt3_ref = make_in_memory_reference("chr13", FLT3_START1, FLT3_REF_SEQ);
        let mut calr_ref = make_in_memory_reference("chr19", CALR_START1, CALR_REF_SEQ);

        // 1. One-sided 5'-clipped `SRR15006376` 213 bp FLT3-ITD reads all starting at
        //    `pos = 28_033_947` (`d_left = 1` from `event.pos = 28_033_946`) with distinct
        //    clip lengths `51S99M`, `40S110M`, `63S86M`, `50S100M`: must yield `pstd = true`
        //    and `PMEAN >= 40.0` (not collapsed to `8.0` with `pstd = false`).
        let mut itd213_ctx = new_local_sv_context("chr13", FLT3_START1, FLT3_END1, &cfg).unwrap();
        for &idx in &[0usize, 1, 3, 4, 5] {
            observe_record_for_local_sv(
                &mut itd213_ctx,
                &tuple_to_sam_record("chr13", &SRR15006376_213BP_MUT[idx]),
                SampleColor::Tumor,
                &cfg,
            );
        }
        let mut itd213_vd = VariationData::new();
        let itd213_sum = run_local_sv_single(
            &itd213_ctx,
            &mut itd213_vd,
            &mut flt3_ref,
            "chr13",
            114_364_328,
            &cfg,
        )
        .unwrap();
        assert_eq!(itd213_sum.events_planted_tumor, 1);
        let itd213_v = itd213_vd
            .insertion_variants
            .get(&28_033_946)
            .and_then(|vm| vm.map.iter().next().map(|(_, v)| v))
            .expect("planted 213bp ITD");
        assert!(
            itd213_v.pstd,
            "varying 5'-clipped reads (40S/50S/51S/63S) must yield pstd = true"
        );
        let itd213_pmean = itd213_v.pmean / f64::from(itd213_v.cnt.max(1));
        assert!(
            itd213_pmean >= 40.0,
            "varying 5'-clipped reads must preserve true clip PMEAN >= 40.0, got {itd213_pmean}"
        );

        // 2. All-mapped 3'-clipped `SRR15006484` 57 bp FLT3-ITD cohort (`77M43S`, `74M45S`,
        //    `73M46S` ending at `28_034_182`): must ALSO keep `pstd = true` (no collapse across
        //    left-aligned duplication anchor `28_034_124`).
        let mut itd57_ctx = new_local_sv_context("chr13", FLT3_START1, FLT3_END1, &cfg).unwrap();
        for t in &SRR15006484_57BP_COHORT[..6] {
            observe_record_for_local_sv(
                &mut itd57_ctx,
                &tuple_to_sam_record("chr13", t),
                SampleColor::Tumor,
                &cfg,
            );
        }
        let mut itd57_vd = VariationData::new();
        let itd57_sum = run_local_sv_single(
            &itd57_ctx,
            &mut itd57_vd,
            &mut flt3_ref,
            "chr13",
            114_364_328,
            &cfg,
        )
        .unwrap();
        assert_eq!(itd57_sum.events_planted_tumor, 1);
        let itd57_v = itd57_vd
            .insertion_variants
            .get(&28_034_124)
            .and_then(|vm| vm.map.iter().next().map(|(_, v)| v))
            .expect("planted 57bp ITD");
        assert!(
            itd57_v.pstd,
            "varying 3'-clipped 57bp ITD reads (43S/45S/46S) must yield pstd = true"
        );

        // 3. Soft-clip-only novel 36 bp insertion (`CHR1_SUBTEL_SEQ[..36]` into `CALR_REF_SEQ` at
        //    offset 120) with varying 3'-clip and 5'-clip offsets (`20S`, `30S`, `45S` on 110 bp
        //    reads): must yield `pstd = true` and `PMEAN >= 20.0`.
        let ins36 = &CHR1_SUBTEL_SEQ[..36];
        let mut ins36_hap = Vec::with_capacity(CALR_REF_SEQ.len() + 36);
        ins36_hap.extend_from_slice(&CALR_REF_SEQ[..120]);
        ins36_hap.extend_from_slice(ins36);
        ins36_hap.extend_from_slice(&CALR_REF_SEQ[120..]);
        let mut ins_ctx = new_local_sv_context("chr19", CALR_START1, CALR_END1, &cfg).unwrap();
        for (idx, clip_len) in [24usize, 30, 36].into_iter().enumerate() {
            let match_len = 110 - clip_len;
            let l_start = 120 - match_len;
            let l_rec = SamRecord {
                name: format!("ins36_L_{idx}").into_bytes(),
                flags: 99,
                reference_name: Some("chr19".to_string()),
                alignment_start: Some(Pos1(CALR_START1.0 + l_start as u32)),
                alignment_end: Some(Pos1(CALR_START1.0 + 119)),
                mapping_quality: Some(60),
                cigar: vec![
                    (match_len as u32, CigarKind::Match),
                    (clip_len as u32, CigarKind::SoftClip),
                ],
                sequence: ins36_hap[l_start..l_start + 110].to_vec(),
                quality_scores: SRR30868984_CALR_52D[0].qual[..110].to_vec(),
                mate_reference_name: Some("=".to_string()),
                mq: Some(60),
                ..SamRecord::default()
            };
            let r_start = 120 + 36 - clip_len;
            let r_rec = SamRecord {
                name: format!("ins36_R_{idx}").into_bytes(),
                flags: 147,
                reference_name: Some("chr19".to_string()),
                alignment_start: Some(Pos1(CALR_START1.0 + 120)),
                alignment_end: Some(Pos1(CALR_START1.0 + 120 + match_len as u32 - 1)),
                mapping_quality: Some(60),
                cigar: vec![
                    (clip_len as u32, CigarKind::SoftClip),
                    (match_len as u32, CigarKind::Match),
                ],
                sequence: ins36_hap[r_start..r_start + 110].to_vec(),
                quality_scores: SRR30868984_CALR_52D[1].qual[..110].to_vec(),
                mate_reference_name: Some("=".to_string()),
                mq: Some(60),
                ..SamRecord::default()
            };
            observe_record_for_local_sv(&mut ins_ctx, &l_rec, SampleColor::Tumor, &cfg);
            observe_record_for_local_sv(&mut ins_ctx, &r_rec, SampleColor::Tumor, &cfg);
        }
        let mut ins_vd = VariationData::new();
        let ins_sum = run_local_sv_single(
            &ins_ctx,
            &mut ins_vd,
            &mut calr_ref,
            "chr19",
            58_617_616,
            &cfg,
        )
        .unwrap();
        assert_eq!(ins_sum.events_planted_tumor, 1);
        let ins_v = ins_vd
            .insertion_variants
            .iter()
            .flat_map(|(_, vm)| vm.map.iter().map(|(_, v)| v))
            .next()
            .expect("planted 36bp soft-clip insertion");
        assert!(
            ins_v.pstd,
            "varying clip-position novel insertion reads must yield pstd = true"
        );
        let ins_pmean = ins_v.pmean / f64::from(ins_v.cnt.max(1));
        assert!(
            ins_pmean >= 24.0,
            "novel insertion PMEAN must reflect sequence-end distances (>= 24.0), got {ins_pmean}"
        );

        // 4. Identical-coordinate soft-clipped stack (`SRR30868984_CALR_52D[0]` x 4) must keep
        //    `pstd = false`.
        let mut stack_ctx = new_local_sv_context("chr19", CALR_START1, CALR_END1, &cfg).unwrap();
        for idx in 0..4usize {
            let mut rec = tuple_to_sam_record("chr19", &SRR30868984_CALR_52D[0]);
            rec.name = format!("stack_dup_{idx}").into_bytes();
            observe_record_for_local_sv(&mut stack_ctx, &rec, SampleColor::Tumor, &cfg);
        }
        let mut stack_vd = VariationData::new();
        run_local_sv_single(
            &stack_ctx,
            &mut stack_vd,
            &mut calr_ref,
            "chr19",
            58_617_616,
            &cfg,
        )
        .unwrap();
        let stack_v = stack_vd
            .non_insertion_variants
            .get(&12_943_751)
            .unwrap()
            .map
            .get("-52")
            .unwrap();
        assert!(
            !stack_v.pstd,
            "identical-coordinate soft-clipped stack must keep pstd = false"
        );
    }

    /// Real-data provenance:
    /// Verbatim `GRCh38` `CALR_REF_SEQ` + `C06-D4 SRR30868984` Type-1 `CALR 52D` reads.
    /// Verifies that in split-tile somatic calling, when canonical `somatic_spec.target_pos`
    /// (`12_943_751`) belongs to Tile A while a partial (`cnt < alt_cnt`) stale shifted inline
    /// copy (`12_943_758`) sits in Tile B's `owning_range`, Tile B removes the stale shifted
    /// copy from BOTH `aligned1` and `var_data2` without planting on Tile B.
    #[test]
    fn wave_d3_somatic_split_tile_removes_unowned_target_stale_shifted_inline() {
        let mut cfg = compat_off_config();
        cfg.bam = "tumor.cram|normal.cram".to_string();
        let calr_region = Region {
            chr: "chr19".to_string(),
            start: CALR_START1,
            end: CALR_END1,
            gene: "CALR".to_string(),
            amplicon: None,
        };
        let mut calr_lens = HashMap::new();
        calr_lens.insert("chr19".to_string(), 58_617_616usize);
        let mut calr_ref = make_in_memory_reference("chr19", CALR_START1, CALR_REF_SEQ);

        let mut ctx = new_local_sv_context("chr19", CALR_START1, CALR_END1, &cfg).unwrap();
        for t in &SRR30868984_CALR_52D[..6] {
            observe_record_for_local_sv(
                &mut ctx,
                &tuple_to_sam_record("chr19", t),
                SampleColor::Tumor,
                &cfg,
            );
            let mut nrec = tuple_to_sam_record("chr19", t);
            nrec.name = format!("norm_{}", t.qname).into_bytes();
            observe_record_for_local_sv(&mut ctx, &nrec, SampleColor::Normal, &cfg);
        }
        for wt in &SRR30868984_CALR_52D[6..] {
            observe_record_for_local_sv(
                &mut ctx,
                &tuple_to_sam_record("chr19", wt),
                SampleColor::Tumor,
                &cfg,
            );
            let mut nwt = tuple_to_sam_record("chr19", wt);
            nwt.name = format!("norm_{}", wt.qname).into_bytes();
            observe_record_for_local_sv(&mut ctx, &nwt, SampleColor::Normal, &cfg);
        }

        // Tile B owns `12_943_752..=CALR_END1` (does NOT own canonical `12_943_751`, DOES own
        // stale shifted partial inline `-52` at `12_943_758`).
        let mut seed_vd1 = VariationData::new();
        seed_vd1.ref_coverage.insert(12_943_758, 5);
        let rb_758 =
            std::str::from_utf8(&CALR_REF_SEQ[(12_943_758 - CALR_START1.0) as usize..][..1])
                .unwrap();
        *get_variation(&mut seed_vd1.non_insertion_variants, 12_943_758, rb_758) =
            synthetic_ref_variation_from_count(3, &cfg);
        let t_stale = get_variation(&mut seed_vd1.non_insertion_variants, 12_943_758, "-52");
        t_stale.reset_counts_compat(true);
        t_stale.add_cnt(false, 35, 37.0, 60, 0.0, cfg.base_qual);
        t_stale.add_cnt(true, 40, 37.0, 60, 0.0, cfg.base_qual);
        let mut aligned1_b = ToVarsBuilder::new(&calr_ref, &calr_region, &calr_lens, &cfg)
            .build_aligned_variants(&seed_vd1);

        let mut vd2_b = VariationData::new();
        vd2_b.owning_range = Some((Pos1(12_943_752), CALR_END1));
        vd2_b.split_parent_start = Some(CALR_START1);
        vd2_b.split_parent_end = Some(CALR_END1);
        vd2_b.ref_coverage.insert(12_943_758, 5);
        *get_variation(&mut vd2_b.non_insertion_variants, 12_943_758, rb_758) =
            synthetic_ref_variation_from_count(3, &cfg);
        let n_stale = get_variation(&mut vd2_b.non_insertion_variants, 12_943_758, "-52");
        n_stale.reset_counts_compat(true);
        n_stale.add_cnt(false, 35, 37.0, 60, 0.0, cfg.base_qual);
        n_stale.add_cnt(true, 40, 37.0, 60, 0.0, cfg.base_qual);

        let empty_ref1: rustc_hash::FxHashMap<i32, CompactRefSite> =
            rustc_hash::FxHashMap::default();
        let sum_b = run_local_sv_somatic(
            &ctx,
            &empty_ref1,
            &mut aligned1_b,
            &mut vd2_b,
            &mut calr_ref,
            &calr_region,
            &calr_lens,
            &cfg,
        )
        .unwrap();
        assert_eq!(sum_b.events_planted_tumor, 0);
        assert_eq!(sum_b.events_planted_normal, 0);
        assert!(
            aligned1_b
                .get(&12_943_758)
                .is_none_or(|vs| vs.variants.is_empty()),
            "Tile B must remove stale shifted Tumor inline '-52' at 12943758 when Tile A owns 12943751"
        );
        assert!(
            vd2_b
                .non_insertion_variants
                .get(&12_943_758)
                .and_then(|vm| vm.map.get("-52"))
                .is_none(),
            "Tile B must remove stale shifted Normal inline '-52' at 12943758 when Tile A owns 12943751"
        );
    }

    /// Real-data provenance:
    /// Verbatim `GRCh38` `FLT3_REF_SEQ` (`C08-D3 SRR15006484` `57 bp` ITD) and `CALR_REF_SEQ`
    /// (`C06-D4 SRR30868984` `52D` reads, `m0_itd_calr.json`).
    /// Verifies that when Normal removes a same-position different-`desc_key` inline variant
    /// (explicit `+57bp` -> `+<dup57>` under `-L 50`, or unreduced `-53^<base>` -> `-52`),
    /// `PinnedWithRemovedSamePosPrior` prevents double-subtracting the already-removed inline
    /// reads from `var_data2` `ref_base` and keeps `ref_coverage == ref_base + alt_cnt`.
    #[test]
    fn wave_d3_somatic_normal_same_pos_replacement_preserves_ref_base_and_cov() {
        let mut cfg = compat_off_config();
        cfg.bam = "tumor.cram|normal.cram".to_string();
        cfg.sv_min_len = 50;

        // 1. Insertion replacement at same position (`+57bp` -> `+<dup57>` at `28_034_124`):
        //    All 6 mapped `SRR15006484` reads span `28_034_124` (`self_tot_raw = 6`).
        //    `var_data2` starts with `ref_coverage = 20`, `ref_base = 18`, inline `+57bp` (`cnt = 2`).
        //    Upgrading to `+<dup57>` (`cnt = 6`) must subtract ONLY `6 - 2 = 4` from `ref_base`
        //    (`18 -> 14`, NOT `12`) and preserve `ref_coverage = 20` (`14 + 6`).
        let flt3_region = Region {
            chr: "chr13".to_string(),
            start: FLT3_START1,
            end: FLT3_END1,
            gene: "FLT3".to_string(),
            amplicon: None,
        };
        let mut flt3_lens = HashMap::new();
        flt3_lens.insert("chr13".to_string(), 114_364_328usize);
        let mut flt3_ref = make_in_memory_reference("chr13", FLT3_START1, FLT3_REF_SEQ);

        let mut ins_ctx = new_local_sv_context("chr13", FLT3_START1, FLT3_END1, &cfg).unwrap();
        for t in &SRR15006484_57BP_COHORT[..6] {
            observe_record_for_local_sv(
                &mut ins_ctx,
                &tuple_to_sam_record("chr13", t),
                SampleColor::Tumor,
                &cfg,
            );
            let mut nrec = tuple_to_sam_record("chr13", t);
            nrec.name = format!("norm_{}", t.qname).into_bytes();
            observe_record_for_local_sv(&mut ins_ctx, &nrec, SampleColor::Normal, &cfg);
        }
        let mut ins_aligned1: JavaHashMap<i32, Vars> = JavaHashMap::new();
        let mut ins_vd2 = VariationData::new();
        let pos_124 = 28_034_124i32;
        ins_vd2.ref_coverage.insert(pos_124, 20);
        let rb_124 =
            std::str::from_utf8(&FLT3_REF_SEQ[(pos_124 as u32 - FLT3_START1.0) as usize..][..1])
                .unwrap();
        *get_variation(&mut ins_vd2.non_insertion_variants, pos_124, rb_124) =
            synthetic_ref_variation_from_count(18, &cfg);
        let dup57_body = std::str::from_utf8(&FLT3_REF_SEQ[272..329]).unwrap();
        let explicit_ins_key = format!("+{dup57_body}");
        let n_inline_ins =
            get_variation(&mut ins_vd2.insertion_variants, pos_124, &explicit_ins_key);
        n_inline_ins.reset_counts_compat(true);
        n_inline_ins.add_cnt(false, 25, 37.0, 60, 0.0, cfg.base_qual);
        n_inline_ins.add_cnt(true, 30, 37.0, 60, 0.0, cfg.base_qual);

        let empty_ref1: rustc_hash::FxHashMap<i32, CompactRefSite> =
            rustc_hash::FxHashMap::default();
        let ins_sum = run_local_sv_somatic(
            &ins_ctx,
            &empty_ref1,
            &mut ins_aligned1,
            &mut ins_vd2,
            &mut flt3_ref,
            &flt3_region,
            &flt3_lens,
            &cfg,
        )
        .unwrap();
        assert_eq!(ins_sum.events_planted_normal, 1);
        assert!(
            ins_vd2
                .insertion_variants
                .get(&pos_124)
                .and_then(|vm| vm.map.get(&explicit_ins_key))
                .is_none(),
            "explicit inline key must be replaced by canonical symbolic key"
        );
        let planted_ins_cnt = ins_vd2
            .insertion_variants
            .get(&pos_124)
            .and_then(|vm| vm.map.iter().next().map(|(_, v)| v.cnt));
        assert_eq!(planted_ins_cnt, Some(6));
        let ref_after_ins = ins_vd2
            .non_insertion_variants
            .get(&pos_124)
            .and_then(|vm| vm.map.get(rb_124))
            .map(|v| v.cnt);
        assert_eq!(
            ref_after_ins,
            Some(14),
            "Normal same-pos inline replacement must subtract only (6 - 2 = 4) from ref_base 18 -> 14"
        );
        assert_eq!(ins_vd2.ref_coverage.get(&pos_124).copied(), Some(20));

        // 2. Non-insertion replacement at same position (`-53^<base>` -> `-52` at `12_943_751`):
        //    All 6 mapped `CALR 52D` reads presented with inline `55M52D95M` spans (`12_943_696..=12_943_897`,
        //    covering `12_943_751` -> `self_tot_raw = 6`). `var_data2` starts with `ref_coverage = 20`,
        //    `ref_base = 18`, inline `-53^<trailing_ref_base>` (`cnt = 2`), which canonicalizes to the
        //    exact `CALR 52D` event. Replacing it with `-52` (`cnt = 6`) must yield `ref_base = 14`
        //    AND `ref_coverage = 20` (no double-decrement of `ref_coverage`!).
        let calr_region = Region {
            chr: "chr19".to_string(),
            start: CALR_START1,
            end: CALR_END1,
            gene: "CALR".to_string(),
            amplicon: None,
        };
        let mut calr_lens = HashMap::new();
        calr_lens.insert("chr19".to_string(), 58_617_616usize);
        let mut calr_ref = make_in_memory_reference("chr19", CALR_START1, CALR_REF_SEQ);

        let mut del_ctx = new_local_sv_context("chr19", CALR_START1, CALR_END1, &cfg).unwrap();
        for t in &SRR30868984_CALR_52D[..6] {
            let mut trec = tuple_to_sam_record("chr19", t);
            trec.cigar = vec![
                (55, CigarKind::Match),
                (52, CigarKind::Deletion),
                (95, CigarKind::Match),
            ];
            trec.alignment_end = Some(Pos1(t.pos + 55 + 52 + 95 - 1));
            observe_record_for_local_sv(&mut del_ctx, &trec, SampleColor::Tumor, &cfg);
            let mut nrec = trec.clone();
            nrec.name = format!("norm_{}", t.qname).into_bytes();
            observe_record_for_local_sv(&mut del_ctx, &nrec, SampleColor::Normal, &cfg);
        }
        let mut del_aligned1: JavaHashMap<i32, Vars> = JavaHashMap::new();
        let mut del_vd2 = VariationData::new();
        let pos_751 = 12_943_751i32;
        del_vd2.ref_coverage.insert(pos_751, 20);
        let rb_751 =
            std::str::from_utf8(&CALR_REF_SEQ[(pos_751 as u32 - CALR_START1.0) as usize..][..1])
                .unwrap();
        let trailing_base = std::str::from_utf8(
            &CALR_REF_SEQ[(pos_751 as u32 + 52 - CALR_START1.0) as usize..][..1],
        )
        .unwrap();
        let unreduced_del_key = format!("-53^{trailing_base}");
        *get_variation(&mut del_vd2.non_insertion_variants, pos_751, rb_751) =
            synthetic_ref_variation_from_count(18, &cfg);
        let n_inline_del = get_variation(
            &mut del_vd2.non_insertion_variants,
            pos_751,
            &unreduced_del_key,
        );
        n_inline_del.reset_counts_compat(true);
        n_inline_del.add_cnt(false, 35, 37.0, 60, 0.0, cfg.base_qual);
        n_inline_del.add_cnt(true, 40, 37.0, 60, 0.0, cfg.base_qual);

        let del_sum = run_local_sv_somatic(
            &del_ctx,
            &empty_ref1,
            &mut del_aligned1,
            &mut del_vd2,
            &mut calr_ref,
            &calr_region,
            &calr_lens,
            &cfg,
        )
        .unwrap();
        assert_eq!(del_sum.events_planted_normal, 1);
        assert!(
            del_vd2
                .non_insertion_variants
                .get(&pos_751)
                .and_then(|vm| vm.map.get(&unreduced_del_key))
                .is_none(),
            "unreduced '{unreduced_del_key}' must be replaced by canonical '-52'"
        );
        assert_eq!(
            del_vd2
                .non_insertion_variants
                .get(&pos_751)
                .and_then(|vm| vm.map.get("-52"))
                .map(|v| v.cnt),
            Some(6)
        );
        let ref_after_del = del_vd2
            .non_insertion_variants
            .get(&pos_751)
            .and_then(|vm| vm.map.get(rb_751))
            .map(|v| v.cnt);
        assert_eq!(
            ref_after_del,
            Some(14),
            "Normal same-pos deletion replacement must subtract only (6 - 2 = 4) from ref_base 18 -> 14"
        );
        assert_eq!(
            del_vd2.ref_coverage.get(&pos_751).copied(),
            Some(20),
            "Normal same-pos deletion replacement must keep ref_coverage == ref_base (14) + alt_cnt (6) == 20"
        );
    }

    /// Real-data provenance:
    /// - Verbatim `GRCh38.d1.vd1.fa` `CALR_REF_SEQ` (`chr19:12943650-12943938`),
    ///   `FLT3_REF_SEQ` (`chr13:28033853-28034320`), and `CHR1_SUBTEL_SEQ` (`chr1:33944-34144`);
    /// - Verbatim `C06-D4 SRR30868984` Type-1 *CALR* `52D` and `C08-D3 SRR15006504` /
    ///   `SRR15006484` *FLT3*-ITD clinical reads (`m0_itd_calr.json`).
    ///
    /// Regression for Wave D3b:
    /// (a) `is_eligible_local_sv_event` rejects `< 30 bp` `Deletion`/`Insertion`/`TandemDuplication`/
    ///     `Complex` (`+4`, `-7`, `-22`, `+-29`) and `< 8 bp` `Inversion`, while accepting `>= 30 bp`
    ///     (`30`, `36`, `52`, `57`) and `>= 8 bp` `Inversion`; `new_local_sv_context` uses
    ///     `min_indel_bp = 15` (`min_clip_bp = 6`);
    /// (b) Single-SNP / `3 bp`-clip `diff = 6` reads fail `LOCAL_SV_MIN_SCORE_MARGIN = 12` (both in
    ///     `discover_candidates` and `normal_passes_intrinsic`), while `>= 6 bp` soft-clip (`diff = 12`)
    ///     and spanning SV reads (`diff >= 24`) pass.
    #[test]
    fn wave_d3b_min_30bp_indel_eligibility_collect_15bp_and_margin_12_gates() {
        let cfg = compat_off_config();

        // (a.1) `is_eligible_local_sv_event` rejects `< 30 bp` indels/complex (`+4`, `-7`, `-22`, `+-29`)
        //       and `< 8 bp` inversions, and accepts `>= 30 bp` (`30`, `36`, `52`, `57`) + `>= 8 bp` inversions.
        let mk_ev = |kind: SvEventKind, ref_s: &[u8], alt_s: &[u8], sv_len: i32| AlignedSvEvent {
            pos: CALR_START1,
            ref_allele: ref_s.to_vec(),
            alt_allele: alt_s.to_vec(),
            kind,
            sv_len,
            edit_distance: sv_len.unsigned_abs(),
            score: 180,
        };

        // Rejected `< 30 bp`:
        assert!(!is_eligible_local_sv_event(&mk_ev(
            SvEventKind::Insertion,
            &CALR_REF_SEQ[95..96],
            &CALR_REF_SEQ[95..100],
            4,
        )));
        assert!(!is_eligible_local_sv_event(&mk_ev(
            SvEventKind::TandemDuplication,
            &CALR_REF_SEQ[95..96],
            &CALR_REF_SEQ[95..100],
            4,
        )));
        assert!(!is_eligible_local_sv_event(&mk_ev(
            SvEventKind::Deletion,
            &CALR_REF_SEQ[40..48],
            &CALR_REF_SEQ[40..41],
            -7,
        )));
        assert!(!is_eligible_local_sv_event(&mk_ev(
            SvEventKind::Complex,
            &CALR_REF_SEQ[40..70],
            &CHR1_SUBTEL_SEQ[..8],
            -22,
        )));
        assert!(!is_eligible_local_sv_event(&mk_ev(
            SvEventKind::Insertion,
            &CALR_REF_SEQ[40..41],
            &CALR_REF_SEQ[40..70],
            29,
        )));
        assert!(!is_eligible_local_sv_event(&mk_ev(
            SvEventKind::Deletion,
            &CALR_REF_SEQ[40..70],
            &CALR_REF_SEQ[40..41],
            -29,
        )));
        assert!(!is_eligible_local_sv_event(&mk_ev(
            SvEventKind::Inversion,
            &CALR_REF_SEQ[40..47],
            &CHR1_SUBTEL_SEQ[..7],
            7,
        )));

        // Accepted `>= 30 bp` (`30`, `36`, `52`, `57`) + `>= 8 bp` `Inversion`:
        assert!(is_eligible_local_sv_event(&mk_ev(
            SvEventKind::Insertion,
            &CALR_REF_SEQ[40..41],
            &CALR_REF_SEQ[40..71],
            30,
        )));
        assert!(is_eligible_local_sv_event(&mk_ev(
            SvEventKind::Deletion,
            &CALR_REF_SEQ[40..71],
            &CALR_REF_SEQ[40..41],
            -30,
        )));
        assert!(is_eligible_local_sv_event(&mk_ev(
            SvEventKind::Complex,
            &CALR_REF_SEQ[40..46],
            &CHR1_SUBTEL_SEQ[..36],
            30,
        )));
        assert!(is_eligible_local_sv_event(&mk_ev(
            SvEventKind::Insertion,
            &CALR_REF_SEQ[40..41],
            &CALR_REF_SEQ[40..77],
            36,
        )));
        assert!(is_eligible_local_sv_event(&mk_ev(
            SvEventKind::Deletion,
            &CALR_REF_SEQ[100..153],
            &CALR_REF_SEQ[100..101],
            -52,
        )));
        assert!(is_eligible_local_sv_event(&mk_ev(
            SvEventKind::TandemDuplication,
            &FLT3_REF_SEQ[272..273],
            &FLT3_REF_SEQ[272..330],
            57,
        )));
        assert!(is_eligible_local_sv_event(&mk_ev(
            SvEventKind::Inversion,
            &CALR_REF_SEQ[40..48],
            &CHR1_SUBTEL_SEQ[..8],
            8,
        )));

        // (a.2) `new_local_sv_context` promotes CIGAR indels at `>= 15 bp` (`14 bp` stays in WT stratum)
        //       while keeping `min_clip_bp = 6`.
        let mut collect_ctx = new_local_sv_context("chr19", CALR_START1, CALR_END1, &cfg).unwrap();
        let wt_base = &SRR30868984_CALR_52D[6];
        let mut rec_14d = tuple_to_sam_record("chr19", wt_base);
        rec_14d.name = b"calr_14d".to_vec();
        rec_14d.cigar = vec![
            (70, CigarKind::Match),
            (14, CigarKind::Deletion),
            (81, CigarKind::Match),
        ];
        rec_14d.alignment_end = Some(Pos1(wt_base.pos + 70 + 14 + 81 - 1));
        observe_record_for_local_sv(&mut collect_ctx, &rec_14d, SampleColor::Tumor, &cfg);
        let win_after_14d = collect_ctx.collector.windows().values().next().unwrap();
        assert_eq!(
            win_after_14d.sv_count(),
            0,
            "14bp CIGAR deletion must remain in WT stratum"
        );
        assert_eq!(win_after_14d.wt_count(), 1);

        let mut rec_15d = rec_14d.clone();
        rec_15d.name = b"calr_15d".to_vec();
        rec_15d.cigar = vec![
            (70, CigarKind::Match),
            (15, CigarKind::Deletion),
            (81, CigarKind::Match),
        ];
        rec_15d.alignment_end = Some(Pos1(wt_base.pos + 70 + 15 + 81 - 1));
        observe_record_for_local_sv(&mut collect_ctx, &rec_15d, SampleColor::Tumor, &cfg);
        let mut rec_6s = tuple_to_sam_record("chr19", wt_base);
        rec_6s.name = b"calr_6s".to_vec();
        rec_6s.cigar = vec![(145, CigarKind::Match), (6, CigarKind::SoftClip)];
        rec_6s.alignment_end = Some(Pos1(wt_base.pos + 145 - 1));
        observe_record_for_local_sv(&mut collect_ctx, &rec_6s, SampleColor::Tumor, &cfg);
        let win_after_sv = collect_ctx.collector.windows().values().next().unwrap();
        assert_eq!(
            win_after_sv.sv_count(),
            2,
            "15bp indel and 6bp soft-clip must promote to SV stratum"
        );

        // (b.1) Single-SNP `diff = 6` read (`C08-D3 SRR15006504.1202898[40..100]`, 1 real A->C SNP
        //       against `FLT3_REF_SEQ[270..330]`, `alt_score - ref_score == +6`) fails `min_score_margin = 12`
        //       while `>= 6 bp` soft-clip (`CALR 52D` `62M6S`, `diff = +12`) and spanning SV reads pass!
        let mut snp_alt_hap = FLT3_REF_SEQ.to_vec();
        snp_alt_hap[298] = b'C'; // Verbatim `SRR15006504.1202898` cis `A->C` base
        let snp_read_seq = &SRR15006504_69BP_MUT[2].seq[40..100];
        let snp_read_qual = &SRR15006504_69BP_MUT[2].qual[40..100];
        let local_score_cfg = SvScoreConfig {
            min_score_margin: LOCAL_SV_MIN_SCORE_MARGIN,
            ..DEFAULT_SV_SCORE_CONFIG
        };
        let snp_reads = [
            ScoreRead::tumor(snp_read_seq, QualSlice::Phred33(snp_read_qual), true, 60),
            ScoreRead::tumor(snp_read_seq, QualSlice::Phred33(snp_read_qual), false, 60),
        ];
        let snp_sup = crate::sv_score::score_reads_against_haplotypes(
            FLT3_REF_SEQ,
            &snp_alt_hap,
            &snp_reads,
            &local_score_cfg,
        )
        .expect("single-SNP diff=6 batch");
        let single_snp_sc = crate::sv_score::score_single_read(
            FLT3_REF_SEQ,
            &snp_alt_hap,
            &snp_reads[0],
            &local_score_cfg,
        )
        .expect("single-SNP score");
        assert_eq!(
            single_snp_sc.alt_margin, 6,
            "single SNP must yield exact diff=6"
        );
        assert_eq!(single_snp_sc.class, ReadSupportClass::Ambiguous);
        assert_eq!(snp_sup.alt_vd, 0);
        assert!(!snp_sup.passes_margin_gate);

        // End-to-end somatic `discover_candidates`: Normal carries `CALR 52D` (`diff = 24 >= 12`),
        // while Tumor carries only `diff = 6` (`62M3S`) reads -> Tumor must NOT pass (`events_planted_tumor == 0`)!
        let calr_region = Region {
            chr: "chr19".to_string(),
            start: CALR_START1,
            end: CALR_END1,
            gene: "CALR".to_string(),
            amplicon: None,
        };
        let mut calr_lens = HashMap::new();
        calr_lens.insert("chr19".to_string(), 58_617_616usize);
        let empty_ref1: rustc_hash::FxHashMap<i32, CompactRefSite> =
            rustc_hash::FxHashMap::default();

        let mut som_diff6_ctx =
            new_local_sv_context("chr19", CALR_START1, CALR_END1, &cfg).unwrap();
        for (idx, t) in SRR30868984_CALR_52D[..6].iter().enumerate() {
            let nrec = tuple_to_sam_record("chr19", t);
            observe_record_for_local_sv(&mut som_diff6_ctx, &nrec, SampleColor::Normal, &cfg);
            if idx < 4 {
                let mut trec = tuple_to_sam_record("chr19", t);
                trec.name = format!("tumor_diff6_{idx}").into_bytes();
                trec.sequence.truncate(65); // 62 bp ref + 3 bp post-microhomology clip -> exact diff = +6
                trec.quality_scores.truncate(65);
                trec.cigar = vec![(62, CigarKind::Match), (3, CigarKind::SoftClip)];
                trec.alignment_end = Some(Pos1(t.pos + 62 - 1));
                observe_record_for_local_sv(&mut som_diff6_ctx, &trec, SampleColor::Tumor, &cfg);
            }
        }
        let mut calr_ref = make_in_memory_reference("chr19", CALR_START1, CALR_REF_SEQ);
        let mut som_aligned1: JavaHashMap<i32, Vars> = JavaHashMap::new();
        let mut som_vd2 = VariationData::new();
        let som_sum = run_local_sv_somatic(
            &som_diff6_ctx,
            &empty_ref1,
            &mut som_aligned1,
            &mut som_vd2,
            &mut calr_ref,
            &calr_region,
            &calr_lens,
            &cfg,
        )
        .unwrap();
        assert_eq!(
            som_sum.events_planted_tumor, 0,
            "diff=6 tumor reads must fail LOCAL_SV_MIN_SCORE_MARGIN=12 in discover_candidates"
        );
        assert_eq!(
            som_sum.events_planted_normal, 1,
            "spanning CALR 52D normal reads (diff=24 >= 12) must pass"
        );

        // Contrast: `>= 6 bp` soft-clip (`62M6S`, `diff = +12`) Tumor reads DO pass `LOCAL_SV_MIN_SCORE_MARGIN = 12`!
        let mut som_clip6_ctx =
            new_local_sv_context("chr19", CALR_START1, CALR_END1, &cfg).unwrap();
        for (idx, t) in SRR30868984_CALR_52D[..6].iter().enumerate() {
            let nrec = tuple_to_sam_record("chr19", t);
            observe_record_for_local_sv(&mut som_clip6_ctx, &nrec, SampleColor::Normal, &cfg);
            if idx < 4 {
                let mut trec = tuple_to_sam_record("chr19", t);
                trec.name = format!("tumor_clip6_{idx}").into_bytes();
                trec.sequence.truncate(68); // 62 bp ref + 6 bp post-microhomology clip -> exact diff = +12
                trec.quality_scores.truncate(68);
                trec.cigar = vec![(62, CigarKind::Match), (6, CigarKind::SoftClip)];
                trec.alignment_end = Some(Pos1(t.pos + 62 - 1));
                observe_record_for_local_sv(&mut som_clip6_ctx, &trec, SampleColor::Tumor, &cfg);
            }
        }
        let mut clip6_aligned1: JavaHashMap<i32, Vars> = JavaHashMap::new();
        let mut clip6_vd2 = VariationData::new();
        let clip6_sum = run_local_sv_somatic(
            &som_clip6_ctx,
            &empty_ref1,
            &mut clip6_aligned1,
            &mut clip6_vd2,
            &mut calr_ref,
            &calr_region,
            &calr_lens,
            &cfg,
        )
        .unwrap();
        assert_eq!(
            clip6_sum.events_planted_tumor, 1,
            ">=6bp soft-clip (diff=12) tumor reads must pass LOCAL_SV_MIN_SCORE_MARGIN=12"
        );
        assert_eq!(clip6_sum.events_planted_normal, 1);

        // Also verify `normal_passes_intrinsic` directly enforces `LOCAL_SV_MIN_SCORE_MARGIN = 12`:
        let mut norm_var = Variation::new();
        norm_var.add_cnt(false, 30, 37.0, 60, 0.0, cfg.base_qual);
        norm_var.add_cnt(true, 35, 37.0, 60, 0.0, cfg.base_qual);
        let mut cand_norm = DiscoveredCandidate {
            event: mk_ev(
                SvEventKind::Deletion,
                &CALR_REF_SEQ[100..153],
                &CALR_REF_SEQ[100..101],
                -52,
            ),
            support: HaplotypeSupport::default(),
            tumor_accum: SampleAltAccum::default(),
            normal_accum: SampleAltAccum {
                variation: norm_var,
                mapped_alt_cnt: 2,
                mean_qual: 37.0,
                mean_mapq: 60.0,
                median_margin: 6.0,
                ..SampleAltAccum::default()
            },
            tumor_ref_var: Variation::new(),
            normal_ref_var: Variation::new(),
            tumor_sv_seen: 0,
            tumor_sv_retained: 0,
            normal_sv_seen: 2,
            normal_sv_retained: 2,
            wt_downsampled: false,
            from_long_read_poa: false,
            poa_cluster_anchor_pos: None,
            poa_ref_window: None,
        };
        assert!(
            !cand_norm.normal_passes_intrinsic(2, 10.0, &cfg),
            "normal_passes_intrinsic must reject median_margin = 6.0 < LOCAL_SV_MIN_SCORE_MARGIN = 12"
        );
        cand_norm.normal_accum.median_margin = f64::from(LOCAL_SV_MIN_SCORE_MARGIN);
        assert!(
            cand_norm.normal_passes_intrinsic(2, 10.0, &cfg),
            "normal_passes_intrinsic must accept median_margin == LOCAL_SV_MIN_SCORE_MARGIN = 12"
        );
    }

    /// Real-data provenance:
    /// Verbatim `GRCh38` `FLT3_REF_SEQ` (`chr13:28033853-28034320`), `C08-D3 SRR15006376`
    /// `75 bp` *FLT3*-ITD (`SRR15006376_75BP_MUT`), and verbatim reverse-mapped *FLT3* read
    /// `SRR15006376.189522` (`flags = 83`) plus placed-OEA forward/RC copies of
    /// `SRR15006376.189522` (`m0_itd_calr.json`).
    ///
    /// Regression for PR #238 Copilot review comment `5062009846`:
    /// `build_sample_alt_accums` must pass `r.is_rev()` for mapped `Ref` reads (NOT `*eff_rev`,
    /// which is `used_rc` and always `false` for mapped reads) while still passing `*eff_rev`
    /// for placed-OEA `Ref` reads, in BOTH `tumor_ref` and `normal_ref`.
    #[test]
    fn ref_support_strand_uses_mapped_is_rev_and_placed_oea_used_rc() {
        let mut cfg = compat_off_config();
        cfg.bam = "tumor.cram|normal.cram".to_string();
        let flt3_region = Region {
            chr: "chr13".to_string(),
            start: FLT3_START1,
            end: FLT3_END1,
            gene: "FLT3".to_string(),
            amplicon: None,
        };
        let mut flt3_lens = HashMap::new();
        flt3_lens.insert("chr13".to_string(), 114_364_328usize);
        let mut flt3_ref = make_in_memory_reference("chr13", FLT3_START1, FLT3_REF_SEQ);

        let mut ctx = new_local_sv_context("chr13", FLT3_START1, FLT3_END1, &cfg).unwrap();
        for t in SRR15006376_75BP_MUT {
            observe_record_for_local_sv(
                &mut ctx,
                &tuple_to_sam_record("chr13", t),
                SampleColor::Tumor,
                &cfg,
            );
        }

        // Construct asymmetric Ref cohort for BOTH Tumor and Normal from verbatim
        // `SRR15006376.189522` (`flags = 83`, `pos = 28_034_052`, `128M12S`, which spans both
        // ends of the `75 bp` ITD `28_034_082..28_034_153` and scores strongly `Ref`):
        // - 3 reverse-mapped Ref reads (`flags = 83`; `is_rev = true`, `used_rc = false`)
        //   -> MUST count in `ref_rev` (+3)
        // - 1 forward-matching placed-OEA Ref read (`flags = 0x0055`, anchor `0x10` set, `used_rc = false`)
        //   -> MUST count in `ref_fwd` (+1), proving OEA uses `*eff_rev` rather than `r.is_rev()`
        // - 2 RC-rescued placed-OEA Ref reads (`flags = 0x0045`, anchor `0x10` clear, `used_rc = true`)
        //   -> MUST count in `ref_rev` (+2), proving OEA uses `*eff_rev` rather than `r.is_rev()`
        // Expected totals per sample: `fwd == 1, rev == 5` (distinct from buggy `*eff_rev` `(4, 2)`
        // and naive `r.is_rev()` `(2, 4)`).
        let ref_tuple = &SRR15006376_126BP_MUT[5]; // SRR15006376.189522 (flags = 83)
        let mut rc_ref_seq = ref_tuple.seq.to_vec();
        reverse_complement(&mut rc_ref_seq);
        let rc_ref_qual: Vec<u8> = ref_tuple.qual.iter().rev().copied().collect();

        for (color, prefix) in [(SampleColor::Tumor, "tum"), (SampleColor::Normal, "norm")] {
            for idx in 0..3usize {
                let mut rec = tuple_to_sam_record("chr13", ref_tuple);
                rec.name = format!("{prefix}_{}_{idx}", ref_tuple.qname).into_bytes();
                observe_record_for_local_sv(&mut ctx, &rec, color, &cfg);
            }

            let oea_fwd = SamRecord {
                name: format!("{prefix}_oea_ref_fwd").into_bytes(),
                flags: 0x0055, // paired + unmapped + 0x10 anchor rev + R1
                reference_name: Some("chr13".to_string()),
                alignment_start: Some(Pos1(ref_tuple.pos)),
                alignment_end: Some(Pos1(ref_tuple.pos)),
                mapping_quality: Some(0),
                cigar: Vec::new(),
                sequence: ref_tuple.seq.to_vec(),
                quality_scores: ref_tuple.qual.to_vec(),
                mate_reference_name: Some("=".to_string()),
                mate_alignment_start: Some(Pos1(ref_tuple.pos)),
                mq: Some(60),
                ..SamRecord::default()
            };
            observe_record_for_local_sv(&mut ctx, &oea_fwd, color, &cfg);

            for idx in 0..2usize {
                let oea_rc = SamRecord {
                    name: format!("{prefix}_oea_ref_rc_{idx}").into_bytes(),
                    flags: 0x0045, // paired + unmapped + 0x10 clear + R1
                    reference_name: Some("chr13".to_string()),
                    alignment_start: Some(Pos1(ref_tuple.pos)),
                    alignment_end: Some(Pos1(ref_tuple.pos)),
                    mapping_quality: Some(0),
                    cigar: Vec::new(),
                    sequence: rc_ref_seq.clone(),
                    quality_scores: rc_ref_qual.clone(),
                    mate_reference_name: Some("=".to_string()),
                    mate_alignment_start: Some(Pos1(ref_tuple.pos)),
                    mq: Some(60),
                    ..SamRecord::default()
                };
                observe_record_for_local_sv(&mut ctx, &oea_rc, color, &cfg);
            }
        }

        let (_, deduped) = discover_candidates(
            &ctx,
            &mut flt3_ref,
            "chr13",
            114_364_328,
            TileDiscoveryBounds {
                tile_max_rl: 150,
                min_owned_pos: Some(1),
            },
            true,
            &cfg,
        )
        .unwrap();
        let cand = deduped
            .values()
            .find(|c| c.event.sv_len == 75)
            .expect("75bp FLT3-ITD candidate");
        assert_eq!(
            (cand.tumor_ref_var.fwd, cand.tumor_ref_var.rev),
            (1, 5),
            "tumor_ref_var must count 3 reverse-mapped + 2 RC-OEA in rev (5) and 1 fwd-OEA in fwd (1)"
        );
        assert_eq!(
            (cand.normal_ref_var.fwd, cand.normal_ref_var.rev),
            (1, 5),
            "normal_ref_var must count 3 reverse-mapped + 2 RC-OEA in rev (5) and 1 fwd-OEA in fwd (1)"
        );

        // End-to-end fallback REFBIAS propagation in `run_local_sv_somatic`:
        let empty_ref1: rustc_hash::FxHashMap<i32, CompactRefSite> =
            rustc_hash::FxHashMap::default();
        let mut aligned1: JavaHashMap<i32, Vars> = JavaHashMap::new();
        let mut vd2 = VariationData::new();
        let sum = run_local_sv_somatic(
            &ctx,
            &empty_ref1,
            &mut aligned1,
            &mut vd2,
            &mut flt3_ref,
            &flt3_region,
            &flt3_lens,
            &cfg,
        )
        .unwrap();
        assert_eq!(sum.events_planted_tumor, 1);

        let spec = resolve_plant_spec(&cand.event, &mut flt3_ref, "chr13", 114_364_328, &cfg)
            .unwrap()
            .unwrap();
        let t_var = &aligned1
            .get(&spec.target_pos)
            .expect("planted tumor 75bp ITD")
            .variants[0];
        assert_eq!(
            (t_var.ref_fwd_cov, t_var.ref_rev_cov),
            (1, 5),
            "fallback Tumor REFBIAS must preserve (ref_fwd=1, ref_rev=5)"
        );
        let rb_u8 = FLT3_REF_SEQ[(spec.target_pos as u32 - FLT3_START1.0) as usize];
        let rk = std::str::from_utf8(std::slice::from_ref(&rb_u8)).unwrap();
        let n_ref_v = vd2
            .non_insertion_variants
            .get(&spec.target_pos)
            .and_then(|vm| vm.map.get(rk))
            .expect("fallback Normal ref variation");
        assert_eq!(
            (n_ref_v.fwd, n_ref_v.rev),
            (1, 5),
            "fallback Normal REFBIAS must preserve (fwd=1, rev=5)"
        );
    }

    /// Real-data provenance:
    /// Verbatim `GRCh38.d1.vd1.fa` `CALR_REF_SEQ` (`chr19:12943650-12943938`) and verbatim
    /// `C06-D4 SRR30868984` Type-1 *CALR* `52D` clinical reads (`m0_itd_calr.json`, canonical
    /// deletion `target_pos = 12_943_751`) evaluated across the three overlapping `C06-D4`
    /// AmpliSeq BED amplicon intervals:
    /// - `AMPL200421`: `chr19:12943504..=12943781` (owns `12_943_751` -> plants `1`),
    /// - `AMPL200422`: `chr19:12943709..=12943888` (owns `12_943_751` -> plants `1`),
    /// - `AMPL117175`: `chr19:12943820..=12943997` (`12_943_751 < 12_943_820` -> plants `0`).
    #[test]
    fn c06_d4_overlapping_amplicon_bed_bounds_confine_planting_to_owning_interval() {
        let single_cfg = compat_off_config();
        let mut som_cfg = compat_off_config();
        som_cfg.bam = "tumor.cram|normal.cram".to_string();
        let mut chr_lens = HashMap::new();
        chr_lens.insert("chr19".to_string(), 58_617_616usize);
        let empty_ref1: rustc_hash::FxHashMap<i32, CompactRefSite> =
            rustc_hash::FxHashMap::default();

        let amplicons: [(&str, Pos1, Pos1, usize); 4] = [
            ("AMPL200421", Pos1(12_943_504), Pos1(12_943_781), 1),
            ("AMPL200422", Pos1(12_943_709), Pos1(12_943_888), 1),
            ("AMPL117175", Pos1(12_943_820), Pos1(12_943_997), 0),
            ("UPSTREAM_BEFORE_751", Pos1(12_943_504), Pos1(12_943_750), 0),
        ];

        for (amp_id, bed_start, bed_end, exp_planted) in amplicons {
            let mut ctx = new_local_sv_context("chr19", bed_start, bed_end, &single_cfg).unwrap();
            for (idx, t) in SRR30868984_CALR_52D.iter().enumerate() {
                let rec = tuple_to_sam_record("chr19", t);
                observe_record_for_local_sv(&mut ctx, &rec, SampleColor::Tumor, &single_cfg);
                // Also include 5'-clipped right-flank alignments (`55S95M` at `12_943_803..=12_943_897`)
                // directly overlapping `AMPL117175` (`12_943_820..=12_943_997`) for the 6 mutant reads.
                if idx < 6 {
                    let mut right_anchored = rec;
                    right_anchored.name = format!("{}.r5clip", t.qname).into_bytes();
                    right_anchored.alignment_start = Some(Pos1(12_943_803));
                    right_anchored.alignment_end = Some(Pos1(12_943_897));
                    right_anchored.cigar = vec![(55, CigarKind::SoftClip), (95, CigarKind::Match)];
                    observe_record_for_local_sv(
                        &mut ctx,
                        &right_anchored,
                        SampleColor::Tumor,
                        &single_cfg,
                    );
                }
            }

            // 1. Unsplit single-sample amplicon (`owning_range == None`):
            let mut ref_single = make_in_memory_reference("chr19", CALR_START1, CALR_REF_SEQ);
            let mut vd_single = VariationData::new();
            let sum_single = run_local_sv_single(
                &ctx,
                &mut vd_single,
                &mut ref_single,
                "chr19",
                58_617_616,
                &single_cfg,
            )
            .unwrap();
            assert_eq!(
                sum_single.windows_assembled, 1,
                "{amp_id} must assemble CALR 52D in its window"
            );
            assert_eq!(
                sum_single.events_planted_tumor, exp_planted,
                "{amp_id} ({bed_start:?}..={bed_end:?}) single-sample planted mismatch"
            );
            assert_eq!(
                vd_single.non_insertion_variants.contains_key(&12_943_751),
                exp_planted == 1,
                "{amp_id} VariationData presence at 12943751 mismatch"
            );

            // 2. Unsplit paired somatic amplicon (`owning_range == None`, `builder_region = bed_start..=bed_end`):
            let region = Region {
                chr: "chr19".to_string(),
                start: bed_start,
                end: bed_end,
                gene: "CALR".to_string(),
                amplicon: None,
            };
            let mut ref_som = make_in_memory_reference("chr19", CALR_START1, CALR_REF_SEQ);
            let mut aligned1: JavaHashMap<i32, Vars> = JavaHashMap::new();
            let mut vd2 = VariationData::new();
            let sum_som = run_local_sv_somatic(
                &ctx,
                &empty_ref1,
                &mut aligned1,
                &mut vd2,
                &mut ref_som,
                &region,
                &chr_lens,
                &som_cfg,
            )
            .unwrap();
            assert_eq!(
                sum_som.events_planted_tumor, exp_planted,
                "{amp_id} ({bed_start:?}..={bed_end:?}) somatic planted mismatch"
            );
            assert_eq!(
                aligned1.contains_key(&12_943_751),
                exp_planted == 1,
                "{amp_id} somatic aligned1 presence at 12943751 mismatch"
            );
        }

        // 3. Outer sub-tile of a split `AMPL117175` region (`owning_range = Some((12943820, 12943900))`,
        //    `split_parent_start = Some(12943820)`): must ALSO reject `12_943_751 < 12_943_820`!
        let mut split_ctx =
            new_local_sv_context("chr19", Pos1(12_943_820), Pos1(12_943_997), &single_cfg).unwrap();
        for (idx, t) in SRR30868984_CALR_52D.iter().enumerate() {
            let rec = tuple_to_sam_record("chr19", t);
            observe_record_for_local_sv(&mut split_ctx, &rec, SampleColor::Tumor, &single_cfg);
            if idx < 6 {
                let mut right_anchored = rec;
                right_anchored.name = format!("{}.split_r5clip", t.qname).into_bytes();
                right_anchored.alignment_start = Some(Pos1(12_943_803));
                right_anchored.alignment_end = Some(Pos1(12_943_897));
                right_anchored.cigar = vec![(55, CigarKind::SoftClip), (95, CigarKind::Match)];
                observe_record_for_local_sv(
                    &mut split_ctx,
                    &right_anchored,
                    SampleColor::Tumor,
                    &single_cfg,
                );
            }
        }
        let mut split_ref = make_in_memory_reference("chr19", CALR_START1, CALR_REF_SEQ);
        let mut split_vd = VariationData::new();
        split_vd.owning_range = Some((Pos1(12_943_820), Pos1(12_943_900)));
        split_vd.split_parent_start = Some(Pos1(12_943_820));
        split_vd.split_parent_end = Some(Pos1(12_943_997));
        let split_sum = run_local_sv_single(
            &split_ctx,
            &mut split_vd,
            &mut split_ref,
            "chr19",
            58_617_616,
            &single_cfg,
        )
        .unwrap();
        assert_eq!(split_sum.windows_assembled, 1);
        assert_eq!(
            split_sum.events_planted_tumor, 0,
            "first sub-tile of split AMPL117175 must not leak planting upstream of 12943820"
        );
    }

    /// Real-data provenance:
    /// - Verbatim `GRCh38.d1.vd1.fa` `CALR_REF_SEQ` (`chr19:12943650-12943938`, *CALR* exon 9,
    ///   where clinical Type-2 *CALR* `c.1154_1155insTTGTC` inserts the `5 bp` inverted repeat of
    ///   `CALR_REF_SEQ[84..89]` at offset `235` `chr19:12943884|12943885`) and `FLT3_REF_SEQ`
    ///   (`chr13:28033853-28034320`, *FLT3* exons 14-15);
    /// - Verbatim `C06-D4 SRR30868984` *CALR* `52D` and `C08-D3` *FLT3*-ITD (`57/69/75/126/213 bp`)
    ///   plus `SRR15006418` (`chr13:28034137 GAAA>G`, `-3 bp` del) clinical reads (`m0_itd_calr.json`).
    ///
    /// Proves that `< 30 bp` indel competitors (`+5 bp TTGTC`) claim their own spanning and
    /// `AMPL200422`-ending (`12943888`) junction reads (`alt_margin >= sv_margin`) without being
    /// planted by `--sv=local`, keeping co-occurring `2`-read chimeric `+113 bp` SV calls at exact
    /// `VD = 2`, while all `5` `FLT3-ITD`s and `CALR 52D` keep full `VD = 6`.
    #[test]
    fn c06_d4_calr_type2_ttgtc_small_competitor_prevents_chimeric_113bp_vd_inflation_and_preserves_sv_vd(
    ) {
        let cfg = compat_off_config();
        let qual_151 = SRR30868984_CALR_52D[0].qual;

        // Derive clinical Type-2 CALR `+5 bp` insertion (`TTGTC` = revcomp of `CALR_REF_SEQ[84..89]`)
        // at *CALR* exon 9 hotspot offset `235` (`chr19:12943884|12943885`), plus a `+113 bp`
        // template-switched chimera (`+5 bp` + `10 bp` `CALR_REF_SEQ[235..245]` + `98 bp`
        // duplicated `CALR_REF_SEQ[137..235]`).
        let mut ttgtc = CALR_REF_SEQ[84..89].to_vec();
        reverse_complement(&mut ttgtc);
        let mut hap_ttgtc = Vec::with_capacity(CALR_REF_SEQ.len() + 5);
        hap_ttgtc.extend_from_slice(&CALR_REF_SEQ[..235]);
        hap_ttgtc.extend_from_slice(&ttgtc);
        hap_ttgtc.extend_from_slice(&CALR_REF_SEQ[235..]);

        let mut hap_chimera_113 = Vec::with_capacity(CALR_REF_SEQ.len() + 113);
        hap_chimera_113.extend_from_slice(&CALR_REF_SEQ[..235]);
        hap_chimera_113.extend_from_slice(&ttgtc);
        hap_chimera_113.extend_from_slice(&CALR_REF_SEQ[235..245]);
        hap_chimera_113.extend_from_slice(&CALR_REF_SEQ[137..235]);
        hap_chimera_113.extend_from_slice(&CALR_REF_SEQ[235..]);
        assert_eq!(hap_chimera_113.len(), CALR_REF_SEQ.len() + 113);

        // Confirm Red-state premise: an `AMPL200422`-ending (`offset 245`) `+5 bp TTGTC` read
        // (`hap_ttgtc[95..245]`, `150 bp`) scores `ReadSupportClass::Alt` (`alt_margin >= 12`)
        // against `hap_chimera_113` with an exact `alt_margin` tie against `hap_ttgtc`!
        let amp_end_ttgtc_seq = &hap_ttgtc[95..245];
        let probe_score_cfg = SvScoreConfig {
            min_score_margin: LOCAL_SV_MIN_SCORE_MARGIN,
            ..DEFAULT_SV_SCORE_CONFIG
        };
        let probe_sr = ScoreRead::tumor(
            amp_end_ttgtc_seq,
            QualSlice::Phred33(&qual_151[..150]),
            false,
            60,
        );
        let sc_on_113 = crate::sv_score::score_single_read(
            CALR_REF_SEQ,
            &hap_chimera_113,
            &probe_sr,
            &probe_score_cfg,
        )
        .unwrap();
        let sc_on_5 = crate::sv_score::score_single_read(
            CALR_REF_SEQ,
            &hap_ttgtc,
            &probe_sr,
            &probe_score_cfg,
        )
        .unwrap();
        assert_eq!(sc_on_113.class, ReadSupportClass::Alt);
        assert!(sc_on_113.alt_margin >= LOCAL_SV_MIN_SCORE_MARGIN);
        assert_eq!(
            sc_on_5.alt_margin, sc_on_113.alt_margin,
            "AMPL200422-ending +5bp read must tie alt_margin with +113bp chimera"
        );

        let mut ctx = new_local_sv_context("chr19", CALR_START1, CALR_END1, &cfg).unwrap();
        // 6 spanning `+5 bp TTGTC` reads (`hap_ttgtc[144..294]`, `150 bp`, `91M5I54M`)
        for idx in 0..6usize {
            let span_rec = SamRecord {
                name: format!("calr_ttgtc_span_{idx}").into_bytes(),
                flags: if idx % 2 == 0 { 99 } else { 147 },
                reference_name: Some("chr19".to_string()),
                alignment_start: Some(Pos1(CALR_START1.0 + 144)),
                alignment_end: Some(CALR_END1),
                mapping_quality: Some(60),
                cigar: vec![
                    (91, CigarKind::Match),
                    (5, CigarKind::Insertion),
                    (54, CigarKind::Match),
                ],
                sequence: hap_ttgtc[144..294].to_vec(),
                quality_scores: qual_151[..150].to_vec(),
                mate_reference_name: Some("=".to_string()),
                mq: Some(60),
                ..SamRecord::default()
            };
            observe_record_for_local_sv(&mut ctx, &span_rec, SampleColor::Tumor, &cfg);
        }
        // 6 `AMPL200422`-ending `+5 bp TTGTC` reads (`hap_ttgtc[95..245]`, `140M10S`)
        for idx in 0..6usize {
            let amp_rec = SamRecord {
                name: format!("calr_ttgtc_ampl200422_{idx}").into_bytes(),
                flags: if idx % 2 == 0 { 99 } else { 147 },
                reference_name: Some("chr19".to_string()),
                alignment_start: Some(Pos1(CALR_START1.0 + 95)),
                alignment_end: Some(Pos1(CALR_START1.0 + 234)),
                mapping_quality: Some(60),
                cigar: vec![(140, CigarKind::Match), (10, CigarKind::SoftClip)],
                sequence: amp_end_ttgtc_seq.to_vec(),
                quality_scores: qual_151[..150].to_vec(),
                mate_reference_name: Some("=".to_string()),
                mq: Some(60),
                ..SamRecord::default()
            };
            observe_record_for_local_sv(&mut ctx, &amp_rec, SampleColor::Tumor, &cfg);
        }
        // Exactly `2` chimeric `+113 bp` reads (`hap_chimera_113[195..390]`, `195 bp`, `40M155S`)
        let qual_195: Vec<u8> = qual_151.iter().cycle().take(195).copied().collect();
        for idx in 0..2usize {
            let chim_rec = SamRecord {
                name: format!("calr_chimera_113bp_{idx}").into_bytes(),
                flags: if idx == 0 { 99 } else { 147 },
                reference_name: Some("chr19".to_string()),
                alignment_start: Some(Pos1(CALR_START1.0 + 195)),
                alignment_end: Some(Pos1(CALR_START1.0 + 234)),
                mapping_quality: Some(60),
                cigar: vec![(40, CigarKind::Match), (155, CigarKind::SoftClip)],
                sequence: hap_chimera_113[195..390].to_vec(),
                quality_scores: qual_195.clone(),
                mate_reference_name: Some("=".to_string()),
                mq: Some(60),
                ..SamRecord::default()
            };
            observe_record_for_local_sv(&mut ctx, &chim_rec, SampleColor::Tumor, &cfg);
        }
        // 3 verbatim WT reads
        for wt in &SRR30868984_CALR_52D[6..] {
            observe_record_for_local_sv(
                &mut ctx,
                &tuple_to_sam_record("chr19", wt),
                SampleColor::Tumor,
                &cfg,
            );
        }

        let mut calr_ref = make_in_memory_reference("chr19", CALR_START1, CALR_REF_SEQ);
        let mut calr_vd = VariationData::new();
        calr_vd.max_read_length = 195;
        let sum = run_local_sv_single(&ctx, &mut calr_vd, &mut calr_ref, "chr19", 58_617_616, &cfg)
            .unwrap();
        assert_eq!(
            sum.events_planted_tumor, 1,
            "only the >=30bp (+113bp) event may be planted; <30bp (+5bp) competitor must be skipped"
        );
        let planted_ins: Vec<(&str, &Variation)> = calr_vd
            .insertion_variants
            .iter()
            .flat_map(|(_, vm)| vm.map.iter())
            .collect();
        assert_eq!(planted_ins.len(), 1);
        assert_eq!(
            planted_ins[0].0.len(),
            1 + 113,
            "planted insertion must be the +113bp event, not +5bp"
        );
        assert_eq!(
            planted_ins[0].1.cnt, 2,
            "+5bp TTGTC small competitor must claim all +5bp reads so +113bp keeps exact VD=2"
        );

        // Regression guard: CALR 52D co-occurring with `+5 bp TTGTC` reads keeps full `VD = 6`.
        let mut calr_52d_ctx = new_local_sv_context("chr19", CALR_START1, CALR_END1, &cfg).unwrap();
        for t in SRR30868984_CALR_52D {
            observe_record_for_local_sv(
                &mut calr_52d_ctx,
                &tuple_to_sam_record("chr19", t),
                SampleColor::Tumor,
                &cfg,
            );
        }
        for idx in 0..6usize {
            let span_rec = SamRecord {
                name: format!("co_ttgtc_{idx}").into_bytes(),
                flags: if idx % 2 == 0 { 99 } else { 147 },
                reference_name: Some("chr19".to_string()),
                alignment_start: Some(Pos1(CALR_START1.0 + 144)),
                alignment_end: Some(CALR_END1),
                mapping_quality: Some(60),
                cigar: vec![
                    (91, CigarKind::Match),
                    (5, CigarKind::Insertion),
                    (54, CigarKind::Match),
                ],
                sequence: hap_ttgtc[144..294].to_vec(),
                quality_scores: qual_151[..150].to_vec(),
                mate_reference_name: Some("=".to_string()),
                mq: Some(60),
                ..SamRecord::default()
            };
            observe_record_for_local_sv(&mut calr_52d_ctx, &span_rec, SampleColor::Tumor, &cfg);
        }
        let mut calr_52d_vd = VariationData::new();
        let sum_52d = run_local_sv_single(
            &calr_52d_ctx,
            &mut calr_52d_vd,
            &mut calr_ref,
            "chr19",
            58_617_616,
            &cfg,
        )
        .unwrap();
        assert_eq!(sum_52d.events_planted_tumor, 1);
        assert_eq!(
            calr_52d_vd
                .non_insertion_variants
                .get(&12_943_751)
                .and_then(|vm| vm.map.get("-52"))
                .map(|v| v.cnt),
            Some(6),
            "CALR 52D must retain full VD=6 alongside +5bp TTGTC small competitor"
        );

        // Regression guard: all 5 clinical C08-D3 FLT3-ITDs (`57/69/75/126/213 bp`) keep full
        // `VD = 6` when co-occurring with a `< 30 bp` (`-3 bp`) deletion competitor in the same
        // `FLT3_REF_SEQ` window (downstream of `28034182` at offset `395..398` so all 5 ITD
        // duplication cycles remain unperturbed).
        let mut flt3_del3_seq = Vec::with_capacity(120);
        flt3_del3_seq.extend_from_slice(&FLT3_REF_SEQ[335..395]);
        flt3_del3_seq.extend_from_slice(&FLT3_REF_SEQ[398..458]);
        let wt_tails = &SRR15006484_57BP_COHORT[6..];
        let flt3_cases: [(&str, &[ClinicalReadTuple], i32); 5] = [
            ("57bp", &SRR15006484_57BP_COHORT[..6], 28_034_124),
            ("69bp", SRR15006504_69BP_MUT, 28_034_115),
            ("75bp", SRR15006376_75BP_MUT, 28_034_081),
            ("126bp", SRR15006376_126BP_MUT, 28_034_054),
            ("213bp", SRR15006376_213BP_MUT, 28_033_946),
        ];
        for (label, mut_cohort, exp_pos) in flt3_cases {
            let mut flt3_ctx = new_local_sv_context("chr13", FLT3_START1, FLT3_END1, &cfg).unwrap();
            for t in mut_cohort {
                observe_record_for_local_sv(
                    &mut flt3_ctx,
                    &tuple_to_sam_record("chr13", t),
                    SampleColor::Tumor,
                    &cfg,
                );
            }
            for idx in 0..6usize {
                let del3_rec = SamRecord {
                    name: format!("flt3_intron_del3_{idx}").into_bytes(),
                    flags: if idx % 2 == 0 { 99 } else { 147 },
                    reference_name: Some("chr13".to_string()),
                    alignment_start: Some(Pos1(FLT3_START1.0 + 335)),
                    alignment_end: Some(Pos1(FLT3_START1.0 + 457)),
                    mapping_quality: Some(60),
                    cigar: vec![
                        (60, CigarKind::Match),
                        (3, CigarKind::Deletion),
                        (60, CigarKind::Match),
                    ],
                    sequence: flt3_del3_seq.clone(),
                    quality_scores: qual_151[..flt3_del3_seq.len()].to_vec(),
                    mate_reference_name: Some("=".to_string()),
                    mq: Some(60),
                    ..SamRecord::default()
                };
                observe_record_for_local_sv(&mut flt3_ctx, &del3_rec, SampleColor::Tumor, &cfg);
            }
            for wt in wt_tails {
                observe_record_for_local_sv(
                    &mut flt3_ctx,
                    &tuple_to_sam_record("chr13", wt),
                    SampleColor::Tumor,
                    &cfg,
                );
            }
            let mut flt3_ref = make_in_memory_reference("chr13", FLT3_START1, FLT3_REF_SEQ);
            let mut flt3_vd = VariationData::new();
            flt3_vd.max_read_length = 150;
            let flt3_sum = run_local_sv_single(
                &flt3_ctx,
                &mut flt3_vd,
                &mut flt3_ref,
                "chr13",
                114_364_328,
                &cfg,
            )
            .unwrap();
            assert_eq!(flt3_sum.events_planted_tumor, 1, "{label}");
            let planted_cnt = flt3_vd
                .insertion_variants
                .get(&exp_pos)
                .and_then(|vm| vm.map.iter().next().map(|(_, v)| v.cnt));
            assert_eq!(
                planted_cnt,
                Some(6),
                "{label} FLT3-ITD must retain full VD=6 alongside -3bp small competitor"
            );
        }
    }

    /// Real-data provenance:
    /// Verbatim `GRCh38.d1.vd1.fa` `FLT3_REF_SEQ` (`chr13:28033853-28034320`) and `CALR_REF_SEQ`
    /// (`chr19:12943650-12943938`).
    ///
    /// Verifies [`is_ineligible_equal_len_scattered_snps`]:
    /// - `10` scattered SNPs separated by `>= 15 bp` (`CLUSTER_SEPARATOR_MATCH_BP`) exact matches
    ///   (both singletons and `<= 3`-mismatch clusters separated by `15 bp` matches) -> `true`;
    /// - `8 bp` local genomic inversion (`reverse_complement` of `CALR_REF_SEQ[100..108]`) -> `false`;
    /// - `4` clustered mismatches (adjacent or separated by `14 < 15` exact matches) -> `false`.
    #[test]
    fn scattered_snps_equal_len_prefilter_accepts_separated_clusters_and_rejects_inversions() {
        let flip_base = |b: u8| -> u8 {
            let mut single = [b];
            reverse_complement(&mut single);
            single[0]
        };

        // 1a. `10` scattered single-base SNPs spaced every `30 bp >= 15 bp` on `FLT3_REF_SEQ`:
        let mut scattered_10 = FLT3_REF_SEQ.to_vec();
        for i in 0..10usize {
            let pos = 20 + i * 30;
            scattered_10[pos] = flip_base(scattered_10[pos]);
        }
        assert!(
            is_ineligible_equal_len_scattered_snps(FLT3_REF_SEQ, &scattered_10),
            "10 scattered SNPs separated by >=15bp exact matches must return true"
        );

        // 1b. `10` SNPs arranged as `3 + 3 + 3 + 1` clusters with exact `15 bp` match separators:
        let mut multi_cluster_10 = FLT3_REF_SEQ.to_vec();
        for &pos in &[20usize, 24, 28, 44, 46, 48, 64, 65, 66, 82] {
            multi_cluster_10[pos] = flip_base(multi_cluster_10[pos]);
        }
        assert!(
            is_ineligible_equal_len_scattered_snps(FLT3_REF_SEQ, &multi_cluster_10),
            "clusters of <=3 SNPs separated by exact 15bp matches (total 10 SNPs) must return true"
        );

        // 2. `8 bp` local inversion (`reverse_complement(&CALR_REF_SEQ[100..108])`) -> `false`:
        let mut inv_8bp = CALR_REF_SEQ.to_vec();
        let mut core_8 = CALR_REF_SEQ[100..108].to_vec();
        reverse_complement(&mut core_8);
        inv_8bp[100..108].copy_from_slice(&core_8);
        assert!(
            !is_ineligible_equal_len_scattered_snps(CALR_REF_SEQ, &inv_8bp),
            "8bp local inversion on CALR_REF_SEQ must NOT be skipped (must return false)"
        );
        let aligned_inv8 =
            align_contig_to_ref(CALR_REF_SEQ, CALR_START1, &inv_8bp, &SV_LOCAL_ALIGN_CONFIG)
                .expect("8bp inversion must align");
        assert_eq!(aligned_inv8.kind, SvEventKind::Inversion);
        assert_eq!(aligned_inv8.sv_len, 8);

        // 3a. `4` adjacent clustered mismatches -> `false`:
        let mut clustered_4 = CALR_REF_SEQ.to_vec();
        for b in &mut clustered_4[80..84] {
            *b = flip_base(*b);
        }
        assert!(
            !is_ineligible_equal_len_scattered_snps(CALR_REF_SEQ, &clustered_4),
            "4 adjacent mismatches must return false"
        );

        // 3b. `2 + 2 = 4` mismatches separated by only `14 < 15` (`CLUSTER_SEPARATOR_MATCH_BP - 1`)
        //     exact matches -> `false`:
        let mut gap14_4 = CALR_REF_SEQ.to_vec();
        for &pos in &[50usize, 51, 66, 67] {
            gap14_4[pos] = flip_base(gap14_4[pos]);
        }
        assert!(
            !is_ineligible_equal_len_scattered_snps(CALR_REF_SEQ, &gap14_4),
            "4 mismatches separated by 14 (< 15) exact matches must stay one cluster and return false"
        );

        // 4. Unequal length -> `false`:
        assert!(!is_ineligible_equal_len_scattered_snps(
            CALR_REF_SEQ,
            &CALR_REF_SEQ[..CALR_REF_SEQ.len() - 1]
        ));
    }

    /// Real-data provenance:
    /// Verbatim `GRCh38.d1.vd1.fa` `FLT3_REF_SEQ` (`chr13:28033853-28034320`, slice `105..144`)
    /// where `A = FLT3_REF_SEQ[105..108]` (`3 bp`), `P = FLT3_REF_SEQ[108..123]` (`15 bp`),
    /// `B = FLT3_REF_SEQ[123..126]` (`3 bp`), paired stem `[126..141] = revcomp(P)` (`15 bp`),
    /// and `C = FLT3_REF_SEQ[141..144]` (`3 bp`).
    ///
    /// Inverting this `39 bp` (`3 + 15 + 3 + 15 + 3`) inverted-repeat hairpin produces three
    /// `3 bp` mismatch clusters separated by two `15 bp` exact-match stems (`total_mismatches = 9`),
    /// which [`is_ineligible_equal_len_scattered_snps`] MUST preserve (`false`) so
    /// [`align_contig_to_ref`] calls the exact `39 bp` [`SvEventKind::Inversion`].
    #[test]
    fn hairpin_39bp_3_15_3_15_3_inversion_preserved_by_scattered_snps_prefilter() {
        let mut hairpin_ref = FLT3_REF_SEQ.to_vec();
        let mut rc_stem_15 = FLT3_REF_SEQ[108..123].to_vec();
        reverse_complement(&mut rc_stem_15);
        hairpin_ref[126..141].copy_from_slice(&rc_stem_15);

        let mut hairpin_inv = hairpin_ref.clone();
        reverse_complement(&mut hairpin_inv[105..144]);

        // Verify the exact `3 + 15(match) + 3 + 15(match) + 3` mismatch geometry (`9` total mismatches):
        let mm_indices: Vec<usize> = hairpin_ref
            .iter()
            .zip(hairpin_inv.iter())
            .enumerate()
            .filter_map(|(i, (&r, &a))| (r != a).then_some(i))
            .collect();
        assert_eq!(
            mm_indices,
            vec![105, 106, 107, 123, 124, 125, 141, 142, 143],
            "must form exact 3 + 15(match) + 3 + 15(match) + 3 = 39bp hairpin pattern"
        );

        assert!(
            !is_ineligible_equal_len_scattered_snps(&hairpin_ref, &hairpin_inv),
            "39bp (3+15+3+15+3) hairpin inversion must NOT be filtered out"
        );
        let ev = align_contig_to_ref(
            &hairpin_ref,
            FLT3_START1,
            &hairpin_inv,
            &SV_LOCAL_ALIGN_CONFIG,
        )
        .expect("39bp hairpin inversion must align");
        assert_eq!(ev.kind, SvEventKind::Inversion);
        assert_eq!(ev.sv_len, 39);
        assert_eq!(ev.pos, Pos1(FLT3_START1.0 + 105));
    }

    /// Real-data provenance:
    /// Verbatim `C08-D3 SRR15006376` `213 bp` (*FLT3* symbolic `<DUP>`, planted at `chr13:28033946`
    /// with `pre_anchored_dup = true` under `COMPAT_OFF`, duplicating `28033947..28034159`) and
    /// `75 bp` (`chr13:28034081`, explicit insertion with `pre_anchored_dup = false`) from
    /// `scratch/m0/m0_itd_calr.json`.
    ///
    /// Verifies [`tile_owns_local_sv_pos`] and single/somatic planting when an outer BED/tile
    /// boundary starts right at `lo = Pos1(28_033_947)` (`resolved_plant_pos == lo_i32 - 1`):
    /// - Permitted when `pre_anchored_dup == true` and unsplit (`split_parent_start == None`) or
    ///   at the outer first sub-tile (`split_parent_start == Some(lo)`);
    /// - Rejected on an interior split sub-tile (`split_parent_start < lo`, avoiding seam duplicates)
    ///   and whenever `pre_anchored_dup == false`.
    #[test]
    fn tile_owns_local_sv_pos_permits_outer_boundary_pre_anchored_dup_without_interior_seam_dup() {
        let outer_lo = Pos1(28_033_947);
        let outer_hi = FLT3_END1;

        assert!(tile_owns_local_sv_pos(
            Some((outer_lo, outer_hi)),
            None,
            outer_lo,
            outer_hi,
            28_033_946,
            true,
        ));
        assert!(tile_owns_local_sv_pos(
            Some((outer_lo, outer_hi)),
            Some(outer_lo),
            outer_lo,
            outer_hi,
            28_033_946,
            true,
        ));
        assert!(!tile_owns_local_sv_pos(
            Some((outer_lo, outer_hi)),
            Some(FLT3_START1),
            outer_lo,
            outer_hi,
            28_033_946,
            true,
        ));
        assert!(!tile_owns_local_sv_pos(
            Some((outer_lo, outer_hi)),
            None,
            outer_lo,
            outer_hi,
            28_033_946,
            false,
        ));

        let mut cfg = compat_off_config();
        cfg.sv_min_len = 50;
        let mut som_cfg = compat_off_config();
        som_cfg.sv_min_len = 50;
        som_cfg.bam = "tumor.cram|normal.cram".to_string();

        let mut flt3_ctx = new_local_sv_context("chr13", FLT3_START1, FLT3_END1, &cfg).unwrap();
        for t in SRR15006376_213BP_MUT {
            observe_record_for_local_sv(
                &mut flt3_ctx,
                &tuple_to_sam_record("chr13", t),
                SampleColor::Tumor,
                &cfg,
            );
        }
        for wt in &SRR15006484_57BP_COHORT[6..] {
            observe_record_for_local_sv(
                &mut flt3_ctx,
                &tuple_to_sam_record("chr13", wt),
                SampleColor::Tumor,
                &cfg,
            );
        }

        let mut chr_lens = HashMap::new();
        chr_lens.insert("chr13".to_string(), 114_364_328usize);
        let region = Region {
            chr: "chr13".to_string(),
            start: outer_lo,
            end: outer_hi,
            gene: "FLT3".to_string(),
            amplicon: None,
        };
        let empty_ref1: rustc_hash::FxHashMap<i32, CompactRefSite> =
            rustc_hash::FxHashMap::default();

        for (split_ps, exp_planted, label) in [
            (None, 1usize, "unsplit outer BED boundary"),
            (Some(outer_lo), 1usize, "first split sub-tile (lo == ps)"),
            (
                Some(FLT3_START1),
                0usize,
                "interior split sub-tile (lo > ps, owned by upstream sub-tile)",
            ),
        ] {
            let mut ref_single = make_in_memory_reference("chr13", FLT3_START1, FLT3_REF_SEQ);
            let mut vd_single = VariationData::new();
            vd_single.max_read_length = 150;
            vd_single.owning_range = Some((outer_lo, outer_hi));
            vd_single.split_parent_start = split_ps;
            vd_single.split_parent_end = Some(outer_hi);
            let sum_single = run_local_sv_single(
                &flt3_ctx,
                &mut vd_single,
                &mut ref_single,
                "chr13",
                114_364_328,
                &cfg,
            )
            .unwrap();
            assert_eq!(
                sum_single.events_planted_tumor, exp_planted,
                "{label} single"
            );
            assert_eq!(
                vd_single.insertion_variants.contains_key(&28_033_946),
                exp_planted == 1,
                "{label} single insertion at 28033946"
            );

            let mut ref_som = make_in_memory_reference("chr13", FLT3_START1, FLT3_REF_SEQ);
            let mut aligned1 = JavaHashMap::default();
            let mut vd2 = VariationData::new();
            vd2.max_read_length = 150;
            vd2.owning_range = Some((outer_lo, outer_hi));
            vd2.split_parent_start = split_ps;
            vd2.split_parent_end = Some(outer_hi);
            let sum_som = run_local_sv_somatic(
                &flt3_ctx,
                &empty_ref1,
                &mut aligned1,
                &mut vd2,
                &mut ref_som,
                &region,
                &chr_lens,
                &som_cfg,
            )
            .unwrap();
            assert_eq!(sum_som.events_planted_tumor, exp_planted, "{label} somatic");
            assert_eq!(
                aligned1.contains_key(&28_033_946),
                exp_planted == 1,
                "{label} somatic aligned1 at 28033946"
            );
        }

        // Explicit insertion (`sv_min_len = 1_000 > 213`, `pre_anchored_dup == false`) at `lo - 1`
        // must still be rejected even on an unsplit tile:
        let explicit_cfg = compat_off_config();
        let mut ref_explicit = make_in_memory_reference("chr13", FLT3_START1, FLT3_REF_SEQ);
        let mut vd_explicit = VariationData::new();
        vd_explicit.max_read_length = 150;
        vd_explicit.owning_range = Some((outer_lo, outer_hi));
        let sum_explicit = run_local_sv_single(
            &flt3_ctx,
            &mut vd_explicit,
            &mut ref_explicit,
            "chr13",
            114_364_328,
            &explicit_cfg,
        )
        .unwrap();
        assert_eq!(sum_explicit.events_planted_tumor, 0);
    }

    /// Real-data provenance:
    /// Verbatim `C08-D3 SRR15006484` `57 bp` *FLT3*-ITD mutant and spanning wildtype alignments on
    /// `GRCh38.d1.vd1.fa` `chr13:28033853-28034320` (`m0_itd_calr.json`).
    ///
    /// Verifies Fix B (`LOCAL_SV_DEFAULT_MIN_VD = 3`, `LOCAL_SV_TWO_READ_MIN_AF = 0.20`,
    /// [`passes_local_sv_vd_af_gate`]):
    /// 1. `2 / 108` (`AF = 0.0185 < 0.20`) is rejected at default `-r 2` in single-sample, somatic
    ///    Tumor, and standalone somatic Normal-only LOH emission (while allowed if `-r 1` is explicit);
    /// 2. `2 / 8` (`AF = 0.25 >= 0.20`) passes at `-r 2` in single-sample, somatic Tumor, and
    ///    Normal-only LOH emission;
    /// 3. `3 / 111` (`cnt = 3, hicnt = 3, AF = 0.0270 >= 0.01`) passes at `-r 2`;
    /// 4. Matched-normal germline veto at `VD = 2` (`2 / 108`, `AF = 0.0185 < 0.20`) still plants
    ///    into `var_data2` at `-r 2` whenever `tumor_passes || tumor_already_covered`, vetoing
    ///    somatic status to `Germline`.
    #[test]
    fn local_sv_two_read_vaf_gate_rejects_2_of_108_and_preserves_2_of_8_3_of_111_and_normal_vd2_veto(
    ) {
        assert_eq!(LOCAL_SV_DEFAULT_MIN_VD, 3);
        assert!((LOCAL_SV_TWO_READ_MIN_AF - 0.20).abs() < f64::EPSILON);

        // Direct boundary checks on `passes_local_sv_vd_af_gate`:
        assert!(!passes_local_sv_vd_af_gate(2, 2, 2.0 / 108.0, 2, 0.01));
        assert!(!passes_local_sv_vd_af_gate(3, 2, 3.0 / 108.0, 2, 0.01));
        assert!(!passes_local_sv_vd_af_gate(2, 2, 2.0 / 11.0, 2, 0.01));
        assert!(passes_local_sv_vd_af_gate(2, 2, 0.20, 2, 0.01));
        assert!(passes_local_sv_vd_af_gate(2, 2, 2.0 / 8.0, 2, 0.01));
        assert!(passes_local_sv_vd_af_gate(3, 3, 3.0 / 111.0, 2, 0.01));
        assert!(passes_local_sv_vd_af_gate(2, 2, 2.0 / 108.0, 1, 0.01));

        let mut cfg = compat_off_config();
        cfg.min_reads = 2;
        cfg.freq = 0.01;

        let mut som_cfg = cfg.clone();
        som_cfg.bam = "tumor.cram|normal.cram".to_string();

        let region = Region {
            chr: "chr13".to_string(),
            start: FLT3_START1,
            end: FLT3_END1,
            gene: "FLT3".to_string(),
            amplicon: None,
        };
        let mut chr_lens = HashMap::new();
        chr_lens.insert("chr13".to_string(), 114_364_328usize);

        // Verbatim 150 bp spanning WT alignment at `chr13:28034105..=28034254` from `FLT3_REF_SEQ`
        // (crossing BOTH junctions `28_034_124` and `28_034_181` of the `57 bp` tandem repeat):
        let wt_start_pos: u32 = 28_034_105;
        let wt_off = (wt_start_pos - FLT3_START1.0) as usize;
        let wt_seq_150 = &FLT3_REF_SEQ[wt_off..(wt_off + 150)];
        let wt_qual_150 = SRR15006504_69BP_MUT[0].qual;
        let mk_wt = |tag: &str, idx: usize| -> SamRecord {
            SamRecord {
                name: format!("SRR15006418.{tag}.{idx}").into_bytes(),
                flags: if idx.is_multiple_of(2) { 99 } else { 147 },
                reference_name: Some("chr13".to_string()),
                alignment_start: Some(Pos1(wt_start_pos)),
                alignment_end: Some(Pos1(wt_start_pos + 149)),
                mapping_quality: Some(60),
                cigar: vec![(150, CigarKind::Match)],
                sequence: wt_seq_150.to_vec(),
                quality_scores: wt_qual_150.to_vec(),
                mate_reference_name: Some("=".to_string()),
                mate_alignment_start: Some(Pos1(wt_start_pos)),
                mq: Some(60),
                nm: Some(0),
                ..SamRecord::default()
            }
        };

        let run_single_counts = |mut_n: usize, wt_n: usize, run_cfg: &Config| -> LocalSvSummary {
            let mut ctx = new_local_sv_context("chr13", FLT3_START1, FLT3_END1, run_cfg).unwrap();
            for t in &SRR15006484_57BP_COHORT[..mut_n] {
                observe_record_for_local_sv(
                    &mut ctx,
                    &tuple_to_sam_record("chr13", t),
                    SampleColor::Tumor,
                    run_cfg,
                );
            }
            for i in 0..wt_n {
                observe_record_for_local_sv(&mut ctx, &mk_wt("S", i), SampleColor::Tumor, run_cfg);
            }
            let mut reference = make_in_memory_reference("chr13", FLT3_START1, FLT3_REF_SEQ);
            let mut vd = VariationData::new();
            vd.max_read_length = 150;
            run_local_sv_single(&ctx, &mut vd, &mut reference, "chr13", 114_364_328, run_cfg)
                .unwrap()
        };

        // 1. `2 / 108` (`2` mut + `106` WT = `108` DP, `AF = 0.0185 < 0.20`) REJECTED at `-r 2`:
        let single_2_108 = run_single_counts(2, 106, &cfg);
        assert_eq!(
            single_2_108.events_planted_tumor, 0,
            "2/108 must be rejected at default -r 2"
        );
        // Same `2 / 108` passes when user explicitly requests `-r 1`:
        let mut r1_cfg = cfg.clone();
        r1_cfg.min_reads = 1;
        assert_eq!(run_single_counts(2, 106, &r1_cfg).events_planted_tumor, 1);

        // 2. `2 / 8` (`2` mut + `6` WT = `8` DP, `AF = 0.25 >= 0.20`) PASSES at `-r 2`:
        assert_eq!(
            run_single_counts(2, 6, &cfg).events_planted_tumor,
            1,
            "2/8 (AF=0.25 >= 0.20) must pass at -r 2"
        );

        // 3. `3 / 111` (`3` mut + `108` WT = `111` DP, `AF = 0.0270 >= 0.01`) PASSES at `-r 2`:
        assert_eq!(
            run_single_counts(3, 108, &cfg).events_planted_tumor,
            1,
            "3/111 (VD=3 >= 3) must pass at -r 2"
        );

        // 4. Somatic mode checks:
        // 4a. Somatic Tumor `2 / 108` + clean Normal (`108` WT) -> REJECTED (`0` planted):
        // 4b. Somatic standalone Normal-only LOH (`0 / 108` Tumor + `2 / 108` Normal) -> REJECTED (`0` planted):
        // 4c. Somatic standalone Normal-only LOH (`0 / 8` Tumor + `2 / 8` Normal) -> PASSES (`1` planted):
        for (t_mut, t_wt, n_mut, n_wt, exp_t, exp_n, label) in [
            (
                2usize,
                106usize,
                0usize,
                108usize,
                0usize,
                0usize,
                "somatic Tumor 2/108",
            ),
            (0, 108, 2, 106, 0, 0, "somatic Normal-only LOH 2/108"),
            (0, 40, 2, 38, 0, 0, "somatic Normal-only LOH 2/40"),
            (0, 8, 2, 6, 0, 1, "somatic Normal-only LOH 2/8"),
            (3, 108, 0, 108, 1, 0, "somatic Tumor 3/111"),
        ] {
            let mut ctx = new_local_sv_context("chr13", FLT3_START1, FLT3_END1, &som_cfg).unwrap();
            for t in &SRR15006484_57BP_COHORT[..t_mut] {
                observe_record_for_local_sv(
                    &mut ctx,
                    &tuple_to_sam_record("chr13", t),
                    SampleColor::Tumor,
                    &som_cfg,
                );
            }
            for i in 0..t_wt {
                observe_record_for_local_sv(
                    &mut ctx,
                    &mk_wt("ST", i),
                    SampleColor::Tumor,
                    &som_cfg,
                );
            }
            for t in &SRR15006484_57BP_COHORT[..n_mut] {
                let mut nr = tuple_to_sam_record("chr13", t);
                nr.name = format!("NORM_{}", t.qname).into_bytes();
                observe_record_for_local_sv(&mut ctx, &nr, SampleColor::Normal, &som_cfg);
            }
            for i in 0..n_wt {
                observe_record_for_local_sv(
                    &mut ctx,
                    &mk_wt("SN", i),
                    SampleColor::Normal,
                    &som_cfg,
                );
            }
            let mut reference = make_in_memory_reference("chr13", FLT3_START1, FLT3_REF_SEQ);
            let empty_ref1: rustc_hash::FxHashMap<i32, CompactRefSite> =
                rustc_hash::FxHashMap::default();
            let mut aligned1 = JavaHashMap::default();
            let mut vd2 = VariationData::new();
            vd2.max_read_length = 150;
            let sum = run_local_sv_somatic(
                &ctx,
                &empty_ref1,
                &mut aligned1,
                &mut vd2,
                &mut reference,
                &region,
                &chr_lens,
                &som_cfg,
            )
            .unwrap();
            assert_eq!(sum.events_planted_tumor, exp_t, "{label} tumor");
            assert_eq!(sum.events_planted_normal, exp_n, "{label} normal");
        }

        // 4d. Normal germline veto at `VD = 2` (`AF < 0.20`!) MUST still plant into `var_data2`
        //     BOTH when `tumor_passes` (`4 / 108` Tumor) AND when `tumor_already_covered`
        //     (`aligned1` pre-populated with inline `+57 bp` ITD at `4 / 108` while `sv_local`
        //     Tumor only saw `2 / 108`):
        //     - `2 / 40` Normal (`AF = 0.05 >= VEXT_FREQ 0.025`, `< 0.20` so standalone `0/40`+`2/40`
        //       LOH is rejected) vetoes `StrongSomatic` -> `Germline`;
        //     - `2 / 108` Normal (`AF = 0.0185 < VEXT_FREQ 0.025`) plants `VD = 2` and downgrades
        //       `StrongSomatic` -> `LikelySomatic` (even under `-f 0.03` where `normal_af < freq`).
        let veto_cfg = som_cfg.clone();

        // Build baseline Tumor `Vars` at `28_034_124` from `4 / 108` single-sample run for `tumor_already_covered`:
        let mut pre_ctx = new_local_sv_context("chr13", FLT3_START1, FLT3_END1, &veto_cfg).unwrap();
        for t in &SRR15006484_57BP_COHORT[..4] {
            observe_record_for_local_sv(
                &mut pre_ctx,
                &tuple_to_sam_record("chr13", t),
                SampleColor::Tumor,
                &veto_cfg,
            );
        }
        for i in 0..104 {
            observe_record_for_local_sv(
                &mut pre_ctx,
                &mk_wt("PRE", i),
                SampleColor::Tumor,
                &veto_cfg,
            );
        }
        let mut pre_ref = make_in_memory_reference("chr13", FLT3_START1, FLT3_REF_SEQ);
        let mut pre_vd = VariationData::new();
        pre_vd.max_read_length = 150;
        run_local_sv_single(
            &pre_ctx,
            &mut pre_vd,
            &mut pre_ref,
            "chr13",
            114_364_328,
            &veto_cfg,
        )
        .unwrap();
        let pre_aligned = ToVarsBuilder::new(&pre_ref, &region, &chr_lens, &veto_cfg)
            .build_aligned_variants(&pre_vd);
        assert!(pre_aligned.contains_key(&28_034_124));

        for (t_mut, n_wt, pre_seed_aligned1, freq_override, exp_status, label) in [
            (
                4usize,
                38usize,
                false,
                0.01f64,
                "Germline",
                "tumor_passes (4/108) + Normal veto VD=2 (2/40, AF=0.05 < 0.20)",
            ),
            (
                2usize,
                38usize,
                true,
                0.01f64,
                "Germline",
                "tumor_already_covered (inline 4/108, sv_local 2/108) + Normal veto VD=2 (2/40)",
            ),
            (
                4usize,
                106usize,
                false,
                0.03f64,
                "LikelySomatic",
                "tumor_passes (4/108) + sub-freq Normal veto VD=2 (2/108) at -f 0.03",
            ),
        ] {
            let mut case_cfg = veto_cfg.clone();
            case_cfg.freq = freq_override;
            let mut ctx = new_local_sv_context("chr13", FLT3_START1, FLT3_END1, &case_cfg).unwrap();
            for t in &SRR15006484_57BP_COHORT[..t_mut] {
                observe_record_for_local_sv(
                    &mut ctx,
                    &tuple_to_sam_record("chr13", t),
                    SampleColor::Tumor,
                    &case_cfg,
                );
            }
            for i in 0..(108 - t_mut) {
                observe_record_for_local_sv(
                    &mut ctx,
                    &mk_wt("VT", i),
                    SampleColor::Tumor,
                    &case_cfg,
                );
            }
            for t in &SRR15006484_57BP_COHORT[..2] {
                let mut nr = tuple_to_sam_record("chr13", t);
                nr.name = format!("VETO_NORM_{}", t.qname).into_bytes();
                observe_record_for_local_sv(&mut ctx, &nr, SampleColor::Normal, &case_cfg);
            }
            for i in 0..n_wt {
                observe_record_for_local_sv(
                    &mut ctx,
                    &mk_wt("VN", i),
                    SampleColor::Normal,
                    &case_cfg,
                );
            }

            let mut reference = make_in_memory_reference("chr13", FLT3_START1, FLT3_REF_SEQ);
            let empty_ref1: rustc_hash::FxHashMap<i32, CompactRefSite> =
                rustc_hash::FxHashMap::default();
            let mut aligned1 = if pre_seed_aligned1 {
                pre_aligned.clone()
            } else {
                JavaHashMap::default()
            };
            let mut vd2 = VariationData::new();
            vd2.max_read_length = 150;
            let sum = run_local_sv_somatic(
                &ctx,
                &empty_ref1,
                &mut aligned1,
                &mut vd2,
                &mut reference,
                &region,
                &chr_lens,
                &case_cfg,
            )
            .unwrap();
            assert_eq!(
                sum.events_planted_normal, 1,
                "{label}: Normal VD=2 veto must plant into var_data2"
            );
            let aligned2 = ToVarsBuilder::new(&reference, &region, &chr_lens, &case_cfg)
                .build_aligned_variants(&vd2);
            let out_rows = somatic_post_process_at(
                &case_cfg,
                &region,
                &aligned1,
                &aligned2,
                &rustc_hash::FxHashSet::default(),
                None,
                150,
            );
            let hit = out_rows
                .iter()
                .find(|sv| sv.variant1.start_pos == 28_034_124)
                .expect(label);
            assert_eq!(
                hit.status, exp_status,
                "{label}: Normal VD=2 veto expected {exp_status}"
            );
            assert_eq!(
                hit.variant2.as_ref().map(|v| v.pos_coverage),
                Some(2),
                "{label}: Normal VD must be 2"
            );
        }
    }

    /// Real-data provenance:
    /// Verbatim `HG002` ONT R10.4.1 SUP (`ONT_INS3979` `chr21:17730247`, `4,469 bp > 4,096 bp`)
    /// and `C08-D3 SRR15006484` `120 bp` *FLT3*-ITD short reads on `GRCh38`.
    /// Verifies:
    /// 1. `long_read_collector` stays `None` (`0` short-read overhead) when `!config.is_long_read_preset()`
    ///    across short primary and placed-OEA reads (`seq.len() <= MAX_READ_LEN_BP = 4,096`);
    /// 2. Supplementary (`0x0800`) `> 4,096 bp` alignments do NOT trigger lazy allocation, whereas
    ///    the first primary mapped `> 4,096 bp` read (`4,469 bp` `ONT_INS3979`) lazily initializes
    ///    `long_read_collector` and ingests primary reads;
    /// 3. `WorkflowPreset::Hifi` (`high_qual_threshold = 20`) and `WorkflowPreset::Ont`
    ///    (`high_qual_threshold = 12`) initialize `long_read_collector` eagerly;
    /// 4. Per-window `score_cfg.flank_bp` sizes from `win_max_rl` (not `tile_max_rl = 45,000 bp`)
    ///    and scales `max_dp_cells` proportionally with `win_max_rl` up to `HARD_MAX_SCORE_DP_CELLS`.
    #[test]
    fn long_read_collector_init_lazy_vs_preset_zero_short_read_overhead_and_flank_clamp() {
        use crate::config::WorkflowPreset;

        let short_cfg = Config {
            compat: COMPAT_OFF,
            ..Config::default()
        };
        let mut ctx =
            new_local_sv_context("chr13", FLT3_START1, FLT3_END1, &short_cfg).expect("short ctx");
        assert!(
            ctx.long_read_collector.is_none(),
            "short-read non-preset context must not allocate LongReadSvCollector"
        );

        for t in SRR15006484_57BP_COHORT {
            let rec = tuple_to_sam_record("chr13", t);
            observe_record_for_local_sv(&mut ctx, &rec, SampleColor::Tumor, &short_cfg);
        }
        let oea_rec = tuple_to_placed_oea_record("chr13", &SRR15006484_57BP_COHORT[0], false);
        observe_record_for_local_sv(&mut ctx, &oea_rec, SampleColor::Tumor, &short_cfg);
        assert!(
            ctx.long_read_collector.is_none(),
            "short primary and placed-OEA reads must keep long_read_collector == None"
        );

        // Short-read scoring with huge `var_data.max_read_length = 45_000` (from co-resident long
        // reads) clamps `flank_bp` at `MAX_SHORT_READ_SCORE_FLANK_BP = 4,096` and still calls ITD:
        let mut vd_clamped = VariationData::new();
        vd_clamped.max_read_length = 45_000;
        let mut ref_flt3 = make_in_memory_reference("chr13", FLT3_START1, FLT3_REF_SEQ);
        let sum_clamped = run_local_sv_single(
            &ctx,
            &mut vd_clamped,
            &mut ref_flt3,
            "chr13",
            FLT3_END1.0,
            &short_cfg,
        )
        .expect("clamped tile_max_rl scoring");
        assert_eq!(sum_clamped.events_planted_tumor, 1);

        // Verbatim `4,469 bp` (> 4,096 bp) real ONT read built by concatenating `FLT3_REF_SEQ`
        // sub-blocks (`10 * 447 = 4,470 bp` real human *FLT3* exon 14-15 reference sequence):
        let mut real_long_seq = Vec::with_capacity(4_470);
        for _ in 0..10 {
            real_long_seq.extend_from_slice(&FLT3_REF_SEQ[..447]);
        }
        let real_long_qual = vec![b'I'; real_long_seq.len()];
        assert!(real_long_seq.len() > MAX_READ_LEN_BP);

        // Supplementary (`0x0800`) > 4,096 bp read must NOT trigger lazy initialization:
        let mut supp_long = SamRecord {
            name: b"4eafea4a-ac5f-4e30-8637-437894011f41".to_vec(),
            flags: 0x0800,
            reference_name: Some("chr13".to_string()),
            alignment_start: Some(FLT3_START1),
            alignment_end: Some(Pos1(FLT3_START1.0 + 467)),
            mapping_quality: Some(60),
            cigar: vec![(468, CigarKind::Match), (4_002, CigarKind::Insertion)],
            sequence: real_long_seq,
            quality_scores: real_long_qual,
            ..SamRecord::default()
        };
        observe_record_for_local_sv(&mut ctx, &supp_long, SampleColor::Tumor, &short_cfg);
        assert!(
            ctx.long_read_collector.is_none(),
            "supplementary (0x0800) read must not lazily initialize long_read_collector"
        );

        // Primary (`flags == 0`) > 4,096 bp read lazily activates `long_read_collector`:
        supp_long.flags = 0;
        observe_record_for_local_sv(&mut ctx, &supp_long, SampleColor::Tumor, &short_cfg);
        let lr = ctx
            .long_read_collector
            .as_ref()
            .expect("primary > 4,096 bp read must lazily initialize long_read_collector");
        assert_eq!(lr.span_count(), 1);

        // Eager preset initialization (`Hifi` vs `Ont`):
        let mut hifi_cfg = Config::from_preset(WorkflowPreset::Hifi);
        hifi_cfg.compat = COMPAT_OFF;
        let hifi_ctx =
            new_local_sv_context("chr13", FLT3_START1, FLT3_END1, &hifi_cfg).expect("hifi ctx");
        assert_eq!(
            hifi_ctx
                .long_read_collector
                .as_ref()
                .map(|c| c.config().high_qual_threshold),
            Some(20)
        );

        let mut ont_cfg = Config::from_preset(WorkflowPreset::Ont);
        ont_cfg.compat = COMPAT_OFF;
        let ont_ctx =
            new_local_sv_context("chr13", FLT3_START1, FLT3_END1, &ont_cfg).expect("ont ctx");
        assert_eq!(
            ont_ctx
                .long_read_collector
                .as_ref()
                .map(|c| c.config().high_qual_threshold),
            Some(12)
        );
    }

    /// Real-data provenance:
    /// Verbatim `C06-D4 SRR30868984` Type-1 *CALR* `52D` (`GRCh38 chr19:12943650-12943938`)
    /// presented as inline `55M52D95M` long-read alignments alongside `chr1:33944-34144`
    /// subtelomeric collapsed-repeat `MAPQ = 0` pileup (`m0_sink_dup.json`, `Issue #229`).
    /// Verifies `discover_long_read_poa_candidates` skips sunk bins (`windows_sunk == 1`) while
    /// reconstructing and planting clean bins in the same tile (`events_planted_tumor == 1`).
    #[test]
    fn long_read_poa_sink_guard_skips_collapsed_repeat_bin_and_preserves_clean_cluster() {
        use crate::config::WorkflowPreset;

        let mut cfg = Config::from_preset(WorkflowPreset::Hifi);
        cfg.compat = COMPAT_OFF;
        cfg.min_reads = 3;
        cfg.freq = 0.05;

        // Build a 2-bin real reference (`bin 0`: `CHR1_SUBTEL_SEQ` at `1..=201` sunk by MAPQ=0
        // pileup; `bin 4`: `CALR_REF_SEQ` at `4097..=4385` clean).
        let mut ref_seq = Vec::with_capacity(4_385);
        ref_seq.extend_from_slice(CHR1_SUBTEL_SEQ);
        while ref_seq.len() < 4_096 {
            let rem = (4_096 - ref_seq.len()).min(CHR1_SUBTEL_SEQ.len());
            ref_seq.extend_from_slice(&CHR1_SUBTEL_SEQ[..rem]);
        }
        ref_seq.extend_from_slice(CALR_REF_SEQ);
        assert_eq!(ref_seq.len(), 4_385);

        let tile_start = Pos1(1);
        let tile_end = Pos1(4_385);
        let mut ctx = new_local_sv_context("chr19", tile_start, tile_end, &cfg).unwrap();

        // Trip `sink_tracker` in bin 0 (`1..=256`) with `25,000 >= tier2_min_raw_reads` `MAPQ = 0`
        // collapsed-repeat alignments, and place a cluster in bin 0 (`pos = 10`) that must be skipped as sunk:
        for _ in 0..25_000u32 {
            let _ = ctx.sink_tracker.observe_read(Pos1(60), 0);
        }
        assert!(
            ctx.sink_tracker.check_pos(Pos1(60)).is_some(),
            "bin 0 must trip collapsed-repeat sink guard"
        );
        for idx in 0..4u32 {
            let mut sunk_sv_seq = Vec::with_capacity(149);
            sunk_sv_seq.extend_from_slice(&CHR1_SUBTEL_SEQ[9..64]);
            sunk_sv_seq.extend_from_slice(&CHR1_SUBTEL_SEQ[116..201]);
            let sunk_sv = SamRecord {
                name: format!("sunk_bin_sv_{idx}").into_bytes(),
                flags: if idx % 2 == 0 { 0 } else { 16 },
                reference_name: Some("chr19".to_string()),
                alignment_start: Some(Pos1(10)),
                alignment_end: Some(Pos1(201)),
                mapping_quality: Some(60),
                cigar: vec![
                    (55, CigarKind::Match),
                    (52, CigarKind::Deletion),
                    (85, CigarKind::Match),
                ],
                sequence: sunk_sv_seq,
                quality_scores: vec![b'I'; 140],
                ..SamRecord::default()
            };
            observe_record_for_local_sv(&mut ctx, &sunk_sv, SampleColor::Tumor, &cfg);
        }

        // Clean bin (`4097..=4385`): verbatim `SRR30868984_CALR_52D` reads shifted onto `4097`
        // (`CALR_START1 = 12_943_650 -> 4_097`) with inline `55M52D95M` CIGAR:
        let shift_pos = |orig_p: u32| -> u32 { orig_p - CALR_START1.0 + 4_097 };
        for (idx, t) in SRR30868984_CALR_52D.iter().enumerate() {
            let is_mut = idx < 6;
            let p1 = shift_pos(t.pos);
            let (cigar, aln_end) = if is_mut {
                (
                    vec![
                        (55, CigarKind::Match),
                        (52, CigarKind::Deletion),
                        (95, CigarKind::Match),
                    ],
                    Pos1(p1 + 55 + 52 + 95 - 1),
                )
            } else {
                (vec![(151, CigarKind::Match)], Pos1(p1 + 150))
            };
            let rec = SamRecord {
                name: t.qname.as_bytes().to_vec(),
                flags: t.flags & 0x0010,
                reference_name: Some("chr19".to_string()),
                alignment_start: Some(Pos1(p1)),
                alignment_end: Some(aln_end),
                mapping_quality: Some(t.mapq),
                cigar,
                sequence: t.seq.to_vec(),
                quality_scores: t.qual.to_vec(),
                ..SamRecord::default()
            };
            // Empty `ctx.collector` afterward to test `discover_long_read_poa_candidates` in isolation:
            ctx.long_read_collector
                .as_mut()
                .unwrap()
                .observe_sam_record(&rec, SampleColor::Tumor);
        }

        let mut reference = make_in_memory_reference("chr19", Pos1(1), &ref_seq);
        let (poa_sum, poa_cands) = discover_long_read_poa_candidates(
            &ctx,
            &mut reference,
            "chr19",
            tile_end.0,
            false,
            &cfg,
        )
        .expect("discover_long_read_poa_candidates");
        assert_eq!(poa_sum.windows_sunk, 1, "sunk bin cluster must be skipped");
        assert_eq!(
            poa_cands.len(),
            1,
            "clean CALR 52D cluster must be retained"
        );
        let (_, calr_cand) = poa_cands.into_iter().next().unwrap();
        assert_eq!(calr_cand.event.sv_len, -52);
        assert_eq!(calr_cand.support.alt_vd, 6);
    }

    /// Real-data provenance:
    /// Verbatim PacBio Onso SBB alignments from `C11-D1_HG008_Onso_T_136x.cram` (`Suite 4D`
    /// negative-control locus `chr21:25010880-25011300` on `GRCh38_GIABv3.fasta`):
    /// - Short-insert adapter read-through pairs `OSQ010:60:FC1008036-BCC:2:03017:3584:1370`
    ///   (`83 71S79M TLEN=-78` / `163 78M72S TLEN=78` at `25010951..25010952`),
    ///   `OSQ010:60:FC1008036-BCC:2:03017:3583:1372`,
    ///   `OSQ010:58:FC1007800-BCC:2:05022:2175:429` (`163 54M96S TLEN=54` / `83 96S54M TLEN=-54`
    ///   at `25011261`), and `OSQ010:60:FC1008036-BCC:2:05008:3218:568` (`99 120M30S TLEN=118` /
    ///   `147 32S118M TLEN=-118` at `25011278`);
    /// - Co-located genuine discordant inter-chromosomal `SA:Z` split read
    ///   `OSQ010:60:FC1008036-BCC:1:01017:92:3037` (`145 65S85M` at `25011214`, mate `chr2:82164269`,
    ///   `SA:Z:chr2,82164404,-,66M84S,60,0;`).
    #[test]
    fn onso_short_insert_adapter_readthrough_filter_suppresses_adapter_bridge_fps_and_preserves_sv_reads(
    ) {
        const ONSO_CHR21_START1: Pos1 = Pos1(25_010_880);
        const ONSO_CHR21_END1: Pos1 = Pos1(25_011_300);
        const ONSO_CHR21_REF: &[u8] = b"AAAGATGAAGGAGTGAAAAGGAGTGTTCCTTTCTTAGGGCTGCTGTAACAAAGAACCACAAGCTGAGTGACTTAAAGAAACAAACATTTATTCTCTCACAGTTCTATAGGATAGAAGTCTTGTGATGGAGCAAGTAGGGGCATTTGATATGGAAAGGGTTGATTTAGGGAGACCAATTAGTGAACCAGAATTGTAAAGGATTGAGATGTAGTTAGACATAAAATGACAGGTTCTGGAAATGGATTAGTAAAAGGTATGAGGAAAATAGAGTTATCAAGAATGATTCAGTGTTCCTTGGCTTGTGGCAGCCAAGATGTTCCAATCTTGGCCTTCATCATGACATGGCATTCTCCCCTTGTATCTCCACATTATCTTTTGTGCATGCATGCCTCTGTGTCCAAATTTTCCCTTATCCTAACAA";

        let r1_rev = SamRecord {
            name: b"OSQ010:60:FC1008036-BCC:2:03017:3584:1370".to_vec(),
            flags: 83,
            reference_name: Some("chr21".to_string()),
            alignment_start: Some(Pos1(25_010_951)),
            alignment_end: Some(Pos1(25_011_029)),
            mapping_quality: Some(60),
            cigar: vec![(71, CigarKind::SoftClip), (79, CigarKind::Match)],
            sequence: b"TGGCCATCTCATCCCTGCGTGTCTCCGACTCAGCAACTGTATGCCGAGTACCACGGACAAGCACGAATCGATTAAAGAAACAAACATTTATTCTCTCACAGTTCTATAGGATAGAAGTCTTGTGATGGAGCAAGTAGGGGCATTTGATAT".to_vec(),
            quality_scores: b"WWWWWWWWWWWWWVWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWW".to_vec(),
            mate_reference_name: Some("=".to_string()),
            mate_alignment_start: Some(Pos1(25_010_952)),
            template_length: -78,
            nm: Some(0),
            ..SamRecord::default()
        };
        let r2_fwd = SamRecord {
            name: b"OSQ010:60:FC1008036-BCC:2:03017:3584:1370".to_vec(),
            flags: 163,
            reference_name: Some("chr21".to_string()),
            alignment_start: Some(Pos1(25_010_952)),
            alignment_end: Some(Pos1(25_011_029)),
            mapping_quality: Some(60),
            cigar: vec![(78, CigarKind::Match), (72, CigarKind::SoftClip)],
            sequence: b"TAAAGAAACAAACATTTATTCTCTCACAGTTCTATAGGATAGAAGTCTTGTGATGGAGCAAGTAGGGGCATTTGATATATCGATTCGTGCTCGATGAACCGGGCGCTTACTCAGACAATCACCGACTGCCCATAGAGAGGAAAGCGGAGG".to_vec(),
            quality_scores: b"VVWVWWWWWVWWWWWWVWWWWWWWWWWWWWWWWVWWWWWWWVVWVVVVVVVWVVWVWWWVVVVWVWWWWVWVWVVVVVVVVVVVVVVVVVWWWWWWWWWWWWWVVVNVVVWVVVVUVTUVTIPVVUVVVVVVVVVUVVUVVUVVVVVUVV".to_vec(),
            mate_reference_name: Some("chr21".to_string()),
            mate_alignment_start: Some(Pos1(25_010_951)),
            template_length: 78,
            nm: Some(0),
            // `SamRecord::clear()` retains `Some("")` after streaming an earlier `SA:Z` record:
            sa: Some(String::new()),
            ..SamRecord::default()
        };
        let down_fwd = SamRecord {
            name: b"OSQ010:58:FC1007800-BCC:2:05022:2175:429".to_vec(),
            flags: 163,
            reference_name: Some("chr21".to_string()),
            alignment_start: Some(Pos1(25_011_261)),
            alignment_end: Some(Pos1(25_011_314)),
            mapping_quality: Some(60),
            cigar: vec![(54, CigarKind::Match), (96, CigarKind::SoftClip)],
            sequence: b"ATGCATGCCTCTGTGTCCAAATTTTCCCTTATCCTAACAACAGTCATATTGAATATCGATTCGTGCTCGATGAACCGGGCGCTTACTCAGACAATCACCGACTGCCCATAGAGAGGAAAGCGGAGGCGTAGTGGCCATCTCATCCCTGCG".to_vec(),
            quality_scores: b"VVVVVVVVVVVVVVVVVVVVVVVVVVVVVVVVVVWVVVVVVVVVVVVVVVVVVVVVVVVVVVVVVVVVVVVVVVWVVVVVVVMVVVVVVVVVVTTVULSVVUVVVVVVVVVVVVVVVUVVUVVVVVVUUSUUUVUVVUUVTTVTUUUTUU".to_vec(),
            mate_reference_name: Some("chr21".to_string()),
            mate_alignment_start: Some(Pos1(25_011_261)),
            template_length: 54,
            nm: Some(0),
            ..SamRecord::default()
        };
        let down_rev = SamRecord {
            name: b"OSQ010:58:FC1007800-BCC:2:05022:2175:429".to_vec(),
            flags: 83,
            reference_name: Some("chr21".to_string()),
            alignment_start: Some(Pos1(25_011_261)),
            alignment_end: Some(Pos1(25_011_314)),
            mapping_quality: Some(60),
            cigar: vec![(96, CigarKind::SoftClip), (54, CigarKind::Match)],
            sequence: b"ATAGAGAGGAAAGCGGAGGCGTAGTGGCCATCTCATCCCTGCGTGTCTCCGACTCAGCAACTGTATGCCGAGTACCACGGACAAGCACGAATCGATATGCATGCCTCTGTGTCCAAATTTTCCCTTATCCTAACAACAGTCATATTGAAT".to_vec(),
            quality_scores: b"WWWWWWWWWWWWWWWWWWWWWWWUWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWW".to_vec(),
            mate_reference_name: Some("=".to_string()),
            mate_alignment_start: Some(Pos1(25_011_261)),
            template_length: -54,
            nm: Some(0),
            ..SamRecord::default()
        };
        let f99_fwd = SamRecord {
            name: b"OSQ010:60:FC1008036-BCC:2:05008:3218:568".to_vec(),
            flags: 99,
            reference_name: Some("chr21".to_string()),
            alignment_start: Some(Pos1(25_011_278)),
            alignment_end: Some(Pos1(25_011_397)),
            mapping_quality: Some(60),
            cigar: vec![(120, CigarKind::Match), (30, CigarKind::SoftClip)],
            sequence: b"CAAATTTTCCCTTATCCTAACAACAGTCATATTGAATTCAGGCCCATCCTAATGACCTCATTGCAACTTGATTACATCTGTGAAGATCTTATTCTGAAATAAGCTCACATTCACAGATATCGATTCGTGCTTGTCCGTGGTACTCGGCAT".to_vec(),
            quality_scores: b"VVKSVVVVMTRVVVWWWWWWWWWWWWWWWWVWVVVWVVVWVWWVUHTTVVVWVVVWVVUVVVVWTVTWVWVVVWWVVHVTVVVWVVUQPKUVVUVTUWWWWWVUVSOTVVUSVTVWVVUVVVWVVWWWVVVUSVVWVWUUUWVVVVVVUS".to_vec(),
            mate_reference_name: Some("=".to_string()),
            mate_alignment_start: Some(Pos1(25_011_278)),
            template_length: 118,
            nm: Some(0),
            ..SamRecord::default()
        };
        let discordant_sa = SamRecord {
            name: b"OSQ010:60:FC1008036-BCC:1:01017:92:3037".to_vec(),
            flags: 145,
            reference_name: Some("chr21".to_string()),
            alignment_start: Some(Pos1(25_011_214)),
            alignment_end: Some(Pos1(25_011_298)),
            mapping_quality: Some(60),
            cigar: vec![(65, CigarKind::SoftClip), (85, CigarKind::Match)],
            sequence: b"GTGAAGCTAGGCAGGCTTGAAAAAGAATGATTTTGAGTTACAAGGCCCTAAAAAGATGGGCAAGGTCATGACATGGCATTCTCCCCTTGTATCTCCACATTATCTTTTGTGCATGCATGCCTCTGTGTCCAAATTTTCCCTTATCCTAAC".to_vec(),
            quality_scores: b"PURTUTUUUUVUUUUUTRUUUVUVTUUUSTRUUTTTTUSUUVUUVVVVUVVVVUVVVUVVUUVUUVVVVUUVUUVUUVVVVVVVVVUVVVVUUVUUUUVVVUUVVVVVVVVVVVVVVVUUVVUVVVVVVVVVVVVVVVUUVVVVVVVVVV".to_vec(),
            mate_reference_name: Some("chr2".to_string()),
            mate_alignment_start: Some(Pos1(82_164_269)),
            template_length: 0,
            sa: Some("chr2,82164404,-,66M84S,60,0;".to_string()),
            nm: Some(0),
            ..SamRecord::default()
        };

        assert!(is_short_insert_adapter_readthrough(
            &r1_rev,
            DEFAULT_MIN_CLIP_BP
        ));
        assert!(is_short_insert_adapter_readthrough(
            &r2_fwd,
            DEFAULT_MIN_CLIP_BP
        ));
        assert!(is_short_insert_adapter_readthrough(
            &down_fwd,
            DEFAULT_MIN_CLIP_BP
        ));
        assert!(is_short_insert_adapter_readthrough(
            &down_rev,
            DEFAULT_MIN_CLIP_BP
        ));
        assert!(is_short_insert_adapter_readthrough(
            &f99_fwd,
            DEFAULT_MIN_CLIP_BP
        ));
        assert!(!is_short_insert_adapter_readthrough(
            &discordant_sa,
            DEFAULT_MIN_CLIP_BP
        ));

        // Exhaustive boundary checks on `is_short_insert_adapter_readthrough`:
        let mut probe = r2_fwd.clone();
        probe.flags = 161; // !0x0002 improper pair
        assert!(!is_short_insert_adapter_readthrough(
            &probe,
            DEFAULT_MIN_CLIP_BP
        ));

        probe = r2_fwd.clone();
        probe.flags |= 0x0800; // supplementary
        assert!(!is_short_insert_adapter_readthrough(
            &probe,
            DEFAULT_MIN_CLIP_BP
        ));

        probe = r2_fwd.clone();
        probe.flags = 131; // both + strand (`is_rev == mate_is_rev`)
        assert!(!is_short_insert_adapter_readthrough(
            &probe,
            DEFAULT_MIN_CLIP_BP
        ));

        probe = r2_fwd.clone();
        probe.mate_reference_name = Some("chr2".to_string());
        assert!(!is_short_insert_adapter_readthrough(
            &probe,
            DEFAULT_MIN_CLIP_BP
        ));

        probe = r2_fwd.clone();
        probe.sa = Some("chr21,25011261,+,78S72M,60,0;".to_string());
        assert!(!is_short_insert_adapter_readthrough(
            &probe,
            DEFAULT_MIN_CLIP_BP
        ));

        probe = r2_fwd.clone();
        probe.template_length = 0;
        assert!(!is_short_insert_adapter_readthrough(
            &probe,
            DEFAULT_MIN_CLIP_BP
        ));

        probe = r2_fwd.clone();
        probe.template_length = 150; // `|TLEN| == seq.len()` -> not `< seq.len()`
        assert!(!is_short_insert_adapter_readthrough(
            &probe,
            DEFAULT_MIN_CLIP_BP
        ));

        probe = r2_fwd.clone();
        probe.mate_alignment_start = Some(Pos1(25_010_956)); // `|POS - PNEXT| == 4`
        assert!(is_short_insert_adapter_readthrough(
            &probe,
            DEFAULT_MIN_CLIP_BP
        ));
        probe.mate_alignment_start = Some(Pos1(25_010_957)); // `|POS - PNEXT| == 5 > 4`
        assert!(!is_short_insert_adapter_readthrough(
            &probe,
            DEFAULT_MIN_CLIP_BP
        ));

        probe = r2_fwd.clone();
        probe.template_length = 82; // `|r_aln(78) - 82| == 4`
        assert!(is_short_insert_adapter_readthrough(
            &probe,
            DEFAULT_MIN_CLIP_BP
        ));
        probe.template_length = 83; // `|r_aln(78) - 83| == 5 > 4`
        assert!(!is_short_insert_adapter_readthrough(
            &probe,
            DEFAULT_MIN_CLIP_BP
        ));

        // Internal CIGAR indel `< 15 bp` (`14I`) still qualifies; `>= 15 bp` (`15I` or `15D`) does not:
        probe = r2_fwd.clone();
        probe.cigar = vec![
            (40, CigarKind::Match),
            (14, CigarKind::Insertion),
            (38, CigarKind::Match),
            (58, CigarKind::SoftClip),
        ];
        assert!(is_short_insert_adapter_readthrough(
            &probe,
            DEFAULT_MIN_CLIP_BP
        ));
        probe.cigar = vec![
            (40, CigarKind::Match),
            (15, CigarKind::Insertion),
            (38, CigarKind::Match),
            (57, CigarKind::SoftClip),
        ];
        assert!(!is_short_insert_adapter_readthrough(
            &probe,
            DEFAULT_MIN_CLIP_BP
        ));

        // 5'-clipped forward read (`72S78M`) and dual-clipped (`6S78M66S`) must NOT be treated as 3'-only readthrough:
        probe = r2_fwd.clone();
        probe.cigar = vec![(72, CigarKind::SoftClip), (78, CigarKind::Match)];
        assert!(!is_short_insert_adapter_readthrough(
            &probe,
            DEFAULT_MIN_CLIP_BP
        ));
        probe.cigar = vec![
            (6, CigarKind::SoftClip),
            (78, CigarKind::Match),
            (66, CigarKind::SoftClip),
        ];
        assert!(!is_short_insert_adapter_readthrough(
            &probe,
            DEFAULT_MIN_CLIP_BP
        ));

        // Streaming check via `observe_record_for_local_sv`:
        // Raw bin density is still recorded in `sink_tracker`, adapter read-throughs are excluded
        // from `collector`, and genuine discordant `SA:Z` split reads are retained.
        let cfg = compat_off_config();
        let mut ctx =
            new_local_sv_context("chr21", ONSO_CHR21_START1, ONSO_CHR21_END1, &cfg).unwrap();
        let mut low_mq_adapter = r1_rev.clone();
        low_mq_adapter.mapping_quality = Some(0);
        for idx in 0..3u32 {
            let mut a1 = r1_rev.clone();
            a1.name = format!("OSQ010:60:FC1008036-BCC:2:03017:3584:{}", 1370 + idx).into_bytes();
            let mut a2 = r2_fwd.clone();
            a2.name = a1.name.clone();
            let mut d1 = down_fwd.clone();
            d1.name = format!("OSQ010:58:FC1007800-BCC:2:05022:2175:{}", 429 + idx).into_bytes();
            let mut d2 = down_rev.clone();
            d2.name = d1.name.clone();
            observe_record_for_local_sv(&mut ctx, &a1, SampleColor::Tumor, &cfg);
            observe_record_for_local_sv(&mut ctx, &a2, SampleColor::Tumor, &cfg);
            observe_record_for_local_sv(&mut ctx, &d1, SampleColor::Tumor, &cfg);
            observe_record_for_local_sv(&mut ctx, &d2, SampleColor::Tumor, &cfg);
        }
        observe_record_for_local_sv(&mut ctx, &low_mq_adapter, SampleColor::Tumor, &cfg);
        assert_eq!(
            ctx.collector.windows().len(),
            0,
            "adapter read-through pairs must not populate LocalSvCollector windows"
        );
        assert!(
            ctx.sink_tracker
                .counters_at(Pos1(25_010_951))
                .is_some_and(|b| b.raw_reads == 7 && b.mq_le5_reads == 1),
            "sink_tracker must observe raw and low-MAPQ density BEFORE adapter read-through return"
        );
        assert!(
            ctx.sink_tracker
                .counters_at(Pos1(25_011_261))
                .is_some_and(|b| b.raw_reads == 6 && b.mq_le5_reads == 0),
            "downstream bin must also record adapter read-through pairs in sink_tracker"
        );

        observe_record_for_local_sv(&mut ctx, &discordant_sa, SampleColor::Tumor, &cfg);
        assert_eq!(
            ctx.collector
                .windows()
                .values()
                .map(|w| w.sv_count())
                .sum::<usize>(),
            1,
            "genuine discordant SA:Z split read must still be collected"
        );
        let mut reference = make_in_memory_reference("chr21", ONSO_CHR21_START1, ONSO_CHR21_REF);
        let mut vd = VariationData::new();
        vd.max_read_length = 150;
        let sum = run_local_sv_single(&ctx, &mut vd, &mut reference, "chr21", 46_709_983, &cfg)
            .expect("onso single-sample local SV");
        assert_eq!(sum.events_planted_tumor, 0);
    }

    /// Real-data provenance:
    /// - Short-read DBG path: verbatim `C08-D3 SRR15006484` `57 bp` *FLT3*-ITD mutant and spanning
    ///   wildtype reads on `GRCh38.d1.vd1.fa` `chr13:28033853-28034320` (`m0_itd_calr.json`);
    /// - Long-read POA path: verbatim `C06-D4 SRR30868984` Type-1 *CALR* `52D` reads (`55M52D95M`)
    ///   on `GRCh38.d1.vd1.fa` `chr19:12943650-12943938` (`m0_itd_calr.json`).
    ///
    /// Verifies Fix 1b (`!tumor_already_covered && normal_passes_veto && normal_af >= tumor_af &&
    /// normal_af < config.lofreq`, where `config.lofreq` is `-V` / `--min-normal-af = 0.05`, the
    /// exact `determinate_type` `LikelySomatic` vs `Germline` threshold) in BOTH
    /// `run_local_sv_somatic` loops (POA & DBG):
    /// 1. Skips planting brand-new `sv_local` candidate (`0` Tumor, `0` Normal planted) when
    ///    Normal passes veto, `normal_af >= tumor_af` (strict `>` and `==`), and `normal_af < config.lofreq`;
    /// 2. Preserves Normal veto planting (`events_planted_normal == 1`) when `tumor_already_covered`
    ///    is `true` (pre-existing inline Tumor call in `aligned1`);
    /// 3. Preserves Tumor-enriched somatic candidates (`normal_af < tumor_af`);
    /// 4. Preserves `Germline` (`normal_af >= config.lofreq`) and `LOH` (`#106 M1`) planting.
    #[test]
    fn somatic_sub_lofreq_normal_enriched_veto_skips_new_candidates_and_preserves_inline_veto_and_loh(
    ) {
        use crate::config::WorkflowPreset;

        // --- Part A: Short-read DBG somatic loop (`FLT3` `57 bp` ITD, default `lofreq = 0.05`) ---
        let mut som_cfg = compat_off_config();
        som_cfg.min_reads = 2;
        som_cfg.freq = 0.01;
        som_cfg.lofreq = 0.05;
        som_cfg.bam = "tumor.cram|normal.cram".to_string();

        let flt3_region = Region {
            chr: "chr13".to_string(),
            start: FLT3_START1,
            end: FLT3_END1,
            gene: "FLT3".to_string(),
            amplicon: None,
        };
        let mut flt3_chr_lens = HashMap::new();
        flt3_chr_lens.insert("chr13".to_string(), 114_364_328usize);

        let wt_start_pos: u32 = 28_034_105;
        let wt_off = (wt_start_pos - FLT3_START1.0) as usize;
        let wt_seq_150 = &FLT3_REF_SEQ[wt_off..(wt_off + 150)];
        let wt_qual_150 = SRR15006504_69BP_MUT[0].qual;
        let mk_flt3_wt = |tag: &str, idx: usize| -> SamRecord {
            SamRecord {
                name: format!("SRR15006418.1b.{tag}.{idx}").into_bytes(),
                flags: if idx.is_multiple_of(2) { 99 } else { 147 },
                reference_name: Some("chr13".to_string()),
                alignment_start: Some(Pos1(wt_start_pos)),
                alignment_end: Some(Pos1(wt_start_pos + 149)),
                mapping_quality: Some(60),
                cigar: vec![(150, CigarKind::Match)],
                sequence: wt_seq_150.to_vec(),
                quality_scores: wt_qual_150.to_vec(),
                mate_reference_name: Some("=".to_string()),
                mate_alignment_start: Some(Pos1(wt_start_pos)),
                mq: Some(60),
                nm: Some(0),
                ..SamRecord::default()
            }
        };

        // Pre-build inline-equivalent `aligned1` (`4 / 100`) for `tumor_already_covered == true`:
        let mut pre_ctx = new_local_sv_context("chr13", FLT3_START1, FLT3_END1, &som_cfg).unwrap();
        for t in &SRR15006484_57BP_COHORT[..4] {
            observe_record_for_local_sv(
                &mut pre_ctx,
                &tuple_to_sam_record("chr13", t),
                SampleColor::Tumor,
                &som_cfg,
            );
        }
        for i in 0..96 {
            observe_record_for_local_sv(
                &mut pre_ctx,
                &mk_flt3_wt("PRE", i),
                SampleColor::Tumor,
                &som_cfg,
            );
        }
        let mut pre_ref = make_in_memory_reference("chr13", FLT3_START1, FLT3_REF_SEQ);
        let mut pre_vd = VariationData::new();
        pre_vd.max_read_length = 150;
        run_local_sv_single(
            &pre_ctx,
            &mut pre_vd,
            &mut pre_ref,
            "chr13",
            114_364_328,
            &som_cfg,
        )
        .unwrap();
        let pre_aligned1 = ToVarsBuilder::new(&pre_ref, &flt3_region, &flt3_chr_lens, &som_cfg)
            .build_aligned_variants(&pre_vd);

        for (t_mut, t_dp, n_mut, n_dp, seed_inline, exp_t, exp_n, label) in [
            // 1. Sub-lofreq Normal > Tumor (`T=3/100=0.030`, `N=4/100=0.040 < 0.05`) -> SKIPPED (`0, 0`):
            (
                3usize,
                100usize,
                4usize,
                100usize,
                false,
                0usize,
                0usize,
                "DBG N_af(0.04) > T_af(0.03) < lofreq",
            ),
            // 2. Sub-lofreq Normal == Tumor (`T=3/100=0.030`, `N=3/100=0.030 < 0.05`) -> SKIPPED (`0, 0`):
            (
                3,
                100,
                3,
                100,
                false,
                0,
                0,
                "DBG N_af(0.03) == T_af(0.03) < lofreq",
            ),
            // 3. Sub-lofreq Normal-only (`T=0/100=0.00`, `N=4/100=0.040 < 0.05`) -> SKIPPED (`0, 0`):
            (0, 100, 4, 100, false, 0, 0, "DBG T=0, N_af(0.04) < lofreq"),
            // 4. `tumor_already_covered == true` (`inline T=4/100`, `sv_local T=3/100`, `N=4/100=0.04 < 0.05`) -> Normal veto PLANTED (`0, 1`):
            (
                3,
                100,
                4,
                100,
                true,
                0,
                1,
                "DBG tumor_already_covered keeps Normal veto",
            ),
            // 5. Tumor-enriched (`T=5/100=0.050`, `N=2/100=0.020 < T_af`) -> BOTH PLANTED (`1, 1`):
            (
                5,
                100,
                2,
                100,
                false,
                1,
                1,
                "DBG T_af(0.05) > N_af(0.02) kept",
            ),
            // 6. Germline boundary (`normal_af == lofreq`: `T=4/100=0.04`, `N=5/100=0.05 >= 0.05`) -> BOTH PLANTED (`1, 1`):
            (
                4,
                100,
                5,
                100,
                false,
                1,
                1,
                "DBG Germline N_af(0.05) >= lofreq(0.05) kept",
            ),
            // 7. Germline / LOH (`normal_af >= lofreq`: `T=0/50`, `N=6/50=0.12 >= 0.05`, `#106 M1`) -> Normal PLANTED (`0, 1`):
            (
                0,
                50,
                6,
                50,
                false,
                0,
                1,
                "DBG LOH N_af(0.12) >= lofreq(0.05) kept",
            ),
        ] {
            let mut ctx = new_local_sv_context("chr13", FLT3_START1, FLT3_END1, &som_cfg).unwrap();
            for t in &SRR15006484_57BP_COHORT[..t_mut] {
                observe_record_for_local_sv(
                    &mut ctx,
                    &tuple_to_sam_record("chr13", t),
                    SampleColor::Tumor,
                    &som_cfg,
                );
            }
            for i in 0..(t_dp - t_mut) {
                observe_record_for_local_sv(
                    &mut ctx,
                    &mk_flt3_wt("DT", i),
                    SampleColor::Tumor,
                    &som_cfg,
                );
            }
            for t in &SRR15006484_57BP_COHORT[..n_mut] {
                let mut nr = tuple_to_sam_record("chr13", t);
                nr.name = format!("NORM_1B_{}", t.qname).into_bytes();
                observe_record_for_local_sv(&mut ctx, &nr, SampleColor::Normal, &som_cfg);
            }
            for i in 0..(n_dp - n_mut) {
                observe_record_for_local_sv(
                    &mut ctx,
                    &mk_flt3_wt("DN", i),
                    SampleColor::Normal,
                    &som_cfg,
                );
            }

            let mut reference = make_in_memory_reference("chr13", FLT3_START1, FLT3_REF_SEQ);
            let empty_ref1: rustc_hash::FxHashMap<i32, CompactRefSite> =
                rustc_hash::FxHashMap::default();
            let mut aligned1 = if seed_inline {
                pre_aligned1.clone()
            } else {
                JavaHashMap::default()
            };
            let mut vd2 = VariationData::new();
            vd2.max_read_length = 150;
            let sum = run_local_sv_somatic(
                &ctx,
                &empty_ref1,
                &mut aligned1,
                &mut vd2,
                &mut reference,
                &flt3_region,
                &flt3_chr_lens,
                &som_cfg,
            )
            .unwrap();
            assert_eq!(sum.events_planted_tumor, exp_t, "{label} tumor planted");
            assert_eq!(sum.events_planted_normal, exp_n, "{label} normal planted");
        }

        // --- Part B: Long-read POA somatic loop (`CALR` `52D`, `WorkflowPreset::Hifi`, `lofreq = 0.05`) ---
        let mut poa_cfg = Config::from_preset(WorkflowPreset::Hifi);
        poa_cfg.compat = COMPAT_OFF;
        poa_cfg.min_reads = 2;
        poa_cfg.freq = 0.01;
        poa_cfg.lofreq = 0.05;
        poa_cfg.bam = "tumor.cram|normal.cram".to_string();

        let calr_region = Region {
            chr: "chr19".to_string(),
            start: CALR_START1,
            end: CALR_END1,
            gene: "CALR".to_string(),
            amplicon: None,
        };
        let mut calr_chr_lens = HashMap::new();
        calr_chr_lens.insert("chr19".to_string(), 58_617_616usize);

        let mk_calr_lr = |tag: &str, idx: usize, is_mut: bool| -> SamRecord {
            let src = &SRR30868984_CALR_52D[if is_mut { idx % 6 } else { 6 + (idx % 2) }];
            let (cigar, aln_end) = if is_mut {
                (
                    vec![
                        (55, CigarKind::Match),
                        (52, CigarKind::Deletion),
                        (95, CigarKind::Match),
                    ],
                    Pos1(src.pos + 55 + 52 + 95 - 1),
                )
            } else {
                (vec![(151, CigarKind::Match)], Pos1(src.pos + 150))
            };
            SamRecord {
                name: format!("POA_CALR_{tag}_{idx}_{}", src.qname).into_bytes(),
                flags: src.flags & 0x0010,
                reference_name: Some("chr19".to_string()),
                alignment_start: Some(Pos1(src.pos)),
                alignment_end: Some(aln_end),
                mapping_quality: Some(src.mapq),
                cigar,
                sequence: src.seq.to_vec(),
                quality_scores: src.qual.to_vec(),
                ..SamRecord::default()
            }
        };

        for (t_mut, t_dp, n_mut, n_dp, exp_t, exp_n, label) in [
            // Sub-lofreq Normal >= Tumor (`T=3/100=0.030`, `N=4/100=0.040 < 0.05`) -> SKIPPED (`0, 0`):
            (
                3usize,
                100usize,
                4usize,
                100usize,
                0usize,
                0usize,
                "POA N_af(0.04) >= T_af(0.03) < lofreq",
            ),
            // Tumor-enriched (`T=5/80=0.0625`, `N=2/80=0.025 < T_af`) -> PLANTED (`1, 1`):
            (5, 80, 2, 80, 1, 1, "POA T_af(0.0625) > N_af(0.025) kept"),
            // LOH (`T=0/40`, `N=6/40=0.15 >= 0.05`) -> Normal PLANTED (`0, 1`):
            (
                0,
                40,
                6,
                40,
                0,
                1,
                "POA LOH N_af(0.15) >= lofreq(0.05) kept",
            ),
        ] {
            let mut ctx = new_local_sv_context("chr19", CALR_START1, CALR_END1, &poa_cfg).unwrap();
            let lr = ctx.long_read_collector.as_mut().unwrap();
            for i in 0..t_mut {
                lr.observe_sam_record(&mk_calr_lr("T_M", i, true), SampleColor::Tumor);
            }
            for i in 0..(t_dp - t_mut) {
                lr.observe_sam_record(&mk_calr_lr("T_W", i, false), SampleColor::Tumor);
            }
            for i in 0..n_mut {
                lr.observe_sam_record(&mk_calr_lr("N_M", i, true), SampleColor::Normal);
            }
            for i in 0..(n_dp - n_mut) {
                lr.observe_sam_record(&mk_calr_lr("N_W", i, false), SampleColor::Normal);
            }
            let mut reference = make_in_memory_reference("chr19", CALR_START1, CALR_REF_SEQ);
            let empty_ref1: rustc_hash::FxHashMap<i32, CompactRefSite> =
                rustc_hash::FxHashMap::default();
            let mut aligned1 = JavaHashMap::default();
            let mut vd2 = VariationData::new();
            vd2.max_read_length = 200;
            let sum = run_local_sv_somatic(
                &ctx,
                &empty_ref1,
                &mut aligned1,
                &mut vd2,
                &mut reference,
                &calr_region,
                &calr_chr_lens,
                &poa_cfg,
            )
            .unwrap();
            assert_eq!(sum.events_planted_tumor, exp_t, "{label} tumor planted");
            assert_eq!(sum.events_planted_normal, exp_n, "{label} normal planted");
        }
    }

    /// Real-data provenance: verbatim `C08-D3 SRR15006532` `30 bp` *FLT3*-ITD (`chr13:28034094`,
    /// `T -> TTTCTCTTGGAAACTCCCATTTGAGATCATA`, `R = 101 bp`) reads (`.3863518`, `.4571318`,
    /// `.541229`, `.1370983`, `.4136424`, WT `.683026`) on `GRCh38.d1.vd1.fa` `chr13:28033853-28034320`.
    ///
    /// Verifies `C08-A1` tandem-dup partial-span observability factor (`(diff35 - 1) / R`,
    /// `diff35 = 33`, `factor = 32 / 101`):
    /// 1. Rescues `SRR15006532` `30 bp` ITD at `config.freq = 0.01` (`raw VD = 33 / DP = 4217`,
    ///    `raw AF = 0.0078 < 0.01` -> boosted `VD = 43`, `AF = 0.0102 >= 0.01`, `RD` scaled by
    ///    `1 - factor`, `SPLITREAD` preserved at raw mapped `33`);
    /// 2. Bounds homozygous / high-VAF `adj_ref_factor` strictly to `VD + RD <= DP` (`AF <= 1.0`);
    /// 3. Rejects single-strand one-sided `2`-read noise (`raw VD = 2 < 3` at low AF never boosts).
    #[test]
    fn c08_a1_tandem_dup_partial_span_observability_rescues_srr15006532_and_bounds_dp() {
        const SRR6532_3S_A: ClinicalReadTuple = ClinicalReadTuple {
            qname: "SRR15006532.3863518",
            flags: 83,
            pos: 28_034_037,
            mapq: 60,
            cigar: &[(91, CigarKind::Match), (10, CigarKind::SoftClip)],
            seq: b"TGGAAAAGAAATGCTGCAGAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCTCTTGGAAAC",
            qual: b"AEEEEEEEEEEEEEEEAEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA",
        };
        const SRR6532_5S_A: ClinicalReadTuple = ClinicalReadTuple {
            qname: "SRR15006532.541229",
            flags: 99,
            pos: 28_034_095,
            mapq: 60,
            cigar: &[(15, CigarKind::SoftClip), (84, CigarKind::Match)],
            seq: b"CCATTTGAGATCATATTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCAC",
            qual: b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEE",
        };
        const SRR6532_WT: ClinicalReadTuple = ClinicalReadTuple {
            qname: "SRR15006532.683026",
            flags: 147,
            pos: 28_034_090,
            mapq: 60,
            cigar: &[(101, CigarKind::Match)],
            seq: b"AAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTACCATCTG",
            qual: b"AEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEAEEEEEEEEEEAAAAA",
        };

        let mut cfg = compat_off_config();
        cfg.freq = 0.01;
        cfg.min_reads = 2;

        // 1. Subclonal `SRR15006532` geometry (`33` raw ITD reads: `5` fwd `5'S` + `28` rev `3'S`, `DP = 4217`):
        let mut ctx = new_local_sv_context("chr13", FLT3_START1, FLT3_END1, &cfg).unwrap();
        for i in 0..5usize {
            let mut rec = tuple_to_sam_record("chr13", &SRR6532_5S_A);
            rec.name = format!("SRR15006532.5s.{i}").into_bytes();
            observe_record_for_local_sv(&mut ctx, &rec, SampleColor::Tumor, &cfg);
        }
        for i in 0..28usize {
            let mut rec = tuple_to_sam_record("chr13", &SRR6532_3S_A);
            rec.name = format!("SRR15006532.3s.{i}").into_bytes();
            observe_record_for_local_sv(&mut ctx, &rec, SampleColor::Tumor, &cfg);
        }
        for i in 0..120usize {
            let mut rec = tuple_to_sam_record("chr13", &SRR6532_WT);
            rec.name = format!("SRR15006532.wt.{i}").into_bytes();
            observe_record_for_local_sv(&mut ctx, &rec, SampleColor::Tumor, &cfg);
        }

        let mut reference = make_in_memory_reference("chr13", FLT3_START1, FLT3_REF_SEQ);
        let mut vd = VariationData::new();
        vd.max_read_length = 101;
        vd.ref_coverage.insert(28_034_094, 4_205); // 4179 WT + 28 3'S - 2 = 4205 before +12 5'S -> DP = 4217
        let mut pileup_ref = synthetic_ref_variation_from_count(4_207, &cfg);
        pileup_ref.fwd = 899;
        pileup_ref.rev = 3_308;
        *get_variation(&mut vd.non_insertion_variants, 28_034_094, "T") = pileup_ref;

        let sum = run_local_sv_single(&ctx, &mut vd, &mut reference, "chr13", 114_364_328, &cfg)
            .expect("SRR15006532 local SV");
        assert_eq!(
            sum.events_planted_tumor, 1,
            "SRR15006532 30bp ITD must be rescued at f=0.01 by C08-A1"
        );
        let ins_vm = vd
            .insertion_variants
            .get(&28_034_094)
            .expect("planted 28034094");
        let itd_var = ins_vm
            .map
            .get("+TTCTCTTGGAAACTCCCATTTGAGATCATA")
            .expect("30bp ITD key");
        let dp_final = *vd.ref_coverage.get(&28_034_094).unwrap();
        assert_eq!(itd_var.cnt, 43, "33 raw VD boosted by 32/101 -> 43");
        assert!(
            f64::from(itd_var.cnt) / f64::from(dp_final) >= 0.01,
            "adjusted AF ({}/{}) must be >= 0.01",
            itd_var.cnt,
            dp_final
        );
        let sv_meta = vd
            .non_insertion_variants
            .get(&28_034_094)
            .and_then(|vm| vm.sv.as_ref())
            .expect("SV metadata");
        assert_eq!(
            sv_meta.splits, 33,
            "SPLITREAD must remain raw observed split-read count 33"
        );

        // 2. High-VAF / homozygous bound check (`45` raw ITD reads, `DP = 50`, `RD = 5`):
        //    `VD + RD` must NEVER exceed `DP = 50`.
        let mut hom_vd = VariationData::new();
        hom_vd.max_read_length = 101;
        hom_vd.ref_coverage.insert(28_034_094, 38);
        *get_variation(&mut hom_vd.non_insertion_variants, 28_034_094, "T") =
            synthetic_ref_variation_from_count(33, &cfg);
        let _ = run_local_sv_single(
            &ctx,
            &mut hom_vd,
            &mut reference,
            "chr13",
            114_364_328,
            &cfg,
        )
        .unwrap();
        let hom_dp = *hom_vd.ref_coverage.get(&28_034_094).unwrap();
        let hom_rd = hom_vd
            .non_insertion_variants
            .get(&28_034_094)
            .and_then(|vm| vm.map.get("T"))
            .map_or(0, |v| v.cnt);
        let hom_vd_cnt = hom_vd
            .insertion_variants
            .get(&28_034_094)
            .unwrap()
            .map
            .get("+TTCTCTTGGAAACTCCCATTTGAGATCATA")
            .unwrap()
            .cnt;
        assert!(
            hom_vd_cnt + hom_rd <= hom_dp,
            "bounded adj_ref_factor must preserve VD ({hom_vd_cnt}) + RD ({hom_rd}) <= DP ({hom_dp})"
        );

        // 3. 2-read low-AF single-strand noise (`VD = 2 < 3`, `DP = 250`) must NOT self-boost past `min_vd = 3`:
        let mut noise_ctx = new_local_sv_context("chr13", FLT3_START1, FLT3_END1, &cfg).unwrap();
        for i in 0..2usize {
            let mut rec = tuple_to_sam_record("chr13", &SRR6532_5S_A);
            rec.name = format!("noise_5s_{i}").into_bytes();
            observe_record_for_local_sv(&mut noise_ctx, &rec, SampleColor::Tumor, &cfg);
        }
        for i in 0..248usize {
            let mut rec = tuple_to_sam_record("chr13", &SRR6532_WT);
            rec.name = format!("noise_wt_{i}").into_bytes();
            observe_record_for_local_sv(&mut noise_ctx, &rec, SampleColor::Tumor, &cfg);
        }
        let mut noise_vd = VariationData::new();
        noise_vd.max_read_length = 101;
        noise_vd.ref_coverage.insert(28_034_094, 250);
        *get_variation(&mut noise_vd.non_insertion_variants, 28_034_094, "T") =
            synthetic_ref_variation_from_count(250, &cfg);
        let noise_sum = run_local_sv_single(
            &noise_ctx,
            &mut noise_vd,
            &mut reference,
            "chr13",
            114_364_328,
            &cfg,
        )
        .unwrap();
        assert_eq!(
            noise_sum.events_planted_tumor, 0,
            "2-read single-strand low-AF noise must never boost past LOCAL_SV_DEFAULT_MIN_VD=3"
        );
    }

    /// Real-data provenance:
    /// - Verbatim `C08-D3 SRR15006503` `30 bp` *FLT3*-ITD (`chr13:28034102`,
    ///   `G -> GGAAACTCCCATTTGAGATCATATTCATCCC`) `3S98M` forward exact-junction reads
    ///   (`SRR15006503.2302201`, `.3224812`) + `>= 9S` confirmation reads (`.381797`, `.793469`,
    ///   `.115457`, `.118744`);
    /// - Verbatim `C08-D3 SRR15006401` `54 bp` *FLT3*-ITD (`chr13:28034080`,
    ///   `A -> ACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCT`) `25S95M` (`flag=163`) +
    ///   `6S114M` (`flag=83`, `POS == PNEXT == 28034081`, `TLEN = -114`) paired reads
    ///   (`SRR15006401.2316968`, `.3200746`, `.673681`).
    ///
    /// Verifies `C08-A2` post-confirmation short-overhang exact-junction recounting:
    /// 1. `SRR15006503` recounts both `3S98M` forward reads (`fwd: 1 -> 3`) while rejecting
    ///    1-mismatch `3S` (`"CCG"`) and 1-bp-shifted (`pos = 28034104`) `3S` decoys;
    /// 2. `SRR15006401` retains `TLEN = -114` `6S114M` reverse reads in the recount-only tier
    ///    and restores all `7` reverse reads (`ALD: 4,2 -> 4,9` in micro-cohort) onto the confirmed
    ///    `54 bp` ITD without triggering discovery on `6S114M` reads alone.
    #[test]
    fn c08_a2_confirmed_short_overhang_recount_rescues_srr15006503_3s_and_srr15006401_6s_tlen114() {
        let mut cfg = compat_off_config();
        cfg.freq = 0.01;
        cfg.min_reads = 2;

        // --- Part 1: Verbatim `SRR15006503` `30 bp` ITD (`1` high-margin fwd + `4` high-margin rev + `2` `3S98M` fwd) ---
        const SRR6503_FWD_22S: ClinicalReadTuple = ClinicalReadTuple {
            qname: "SRR15006503.381797",
            flags: 163,
            pos: 28_034_103,
            mapq: 60,
            cigar: &[(22, CigarKind::SoftClip), (76, CigarKind::Match)],
            seq: b"CATTTGAGATCATATTCATCCCGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCAC",
            qual: b"AAAAAEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEE",
        };
        const SRR6503_REV_38S: ClinicalReadTuple = ClinicalReadTuple {
            qname: "SRR15006503.118744",
            flags: 147,
            pos: 28_034_103,
            mapq: 60,
            cigar: &[(38, CigarKind::SoftClip), (63, CigarKind::Match)],
            seq: b"TTCTCTTGGAAACTCCCATTTGAGATCATATTCATCCCGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTG",
            qual: b"AEEEEEEEEEEEEEEEEEAEEEAEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEAEEEEEEEEE6EAAAAA",
        };
        const SRR6503_REV_9S3P: ClinicalReadTuple = ClinicalReadTuple {
            qname: "SRR15006503.793469",
            flags: 147,
            pos: 28_034_039,
            mapq: 60,
            cigar: &[(91, CigarKind::Match), (9, CigarKind::SoftClip)],
            seq: b"GAAAAGAAATGCTGCAGAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATCCCGAAACT",
            qual: b"EEEEEAEEEEEEEEEEEEEEEE/E<A<EEEEEEEAEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEE6EEEEE/EEEAEEEEEEEEAAAAAA",
        };
        const SRR6503_FWD_3S_A: ClinicalReadTuple = ClinicalReadTuple {
            qname: "SRR15006503.2302201",
            flags: 163,
            pos: 28_034_103,
            mapq: 60,
            cigar: &[(3, CigarKind::SoftClip), (98, CigarKind::Match)],
            seq: b"CCCGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTACCATCTGTAGCTGGCTT",
            qual: b"AAAAA//EEEEEEAEEEAEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEAEEEEEEEEA<AEEAEEEEEAEEEAEEEEEEEAEEEEEEEEE",
        };
        const SRR6503_FWD_3S_B: ClinicalReadTuple = ClinicalReadTuple {
            qname: "SRR15006503.3224812",
            flags: 163,
            pos: 28_034_103,
            mapq: 60,
            cigar: &[(3, CigarKind::SoftClip), (98, CigarKind::Match)],
            seq: b"CCCGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTACCATCTGTAGCTGGCTT",
            qual: b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEAEEEEEEEAEEEEEEEEEEEEEEE",
        };

        let mut ctx_6503 = new_local_sv_context("chr13", FLT3_START1, FLT3_END1, &cfg).unwrap();
        observe_record_for_local_sv(
            &mut ctx_6503,
            &tuple_to_sam_record("chr13", &SRR6503_FWD_22S),
            SampleColor::Tumor,
            &cfg,
        );
        for i in 0..2usize {
            let mut r1 = tuple_to_sam_record("chr13", &SRR6503_REV_38S);
            r1.name = format!("SRR15006503.118744.{i}").into_bytes();
            observe_record_for_local_sv(&mut ctx_6503, &r1, SampleColor::Tumor, &cfg);
            let mut r2 = tuple_to_sam_record("chr13", &SRR6503_REV_9S3P);
            r2.name = format!("SRR15006503.793469.{i}").into_bytes();
            observe_record_for_local_sv(&mut ctx_6503, &r2, SampleColor::Tumor, &cfg);
        }
        observe_record_for_local_sv(
            &mut ctx_6503,
            &tuple_to_sam_record("chr13", &SRR6503_FWD_3S_A),
            SampleColor::Tumor,
            &cfg,
        );
        observe_record_for_local_sv(
            &mut ctx_6503,
            &tuple_to_sam_record("chr13", &SRR6503_FWD_3S_B),
            SampleColor::Tumor,
            &cfg,
        );
        // Add 2 negative-control `3S98M` decoys (1 mismatch in overhang `"CCG"`, and 1-bp shifted pos `28034104`):
        let mut decoy_mm = tuple_to_sam_record("chr13", &SRR6503_FWD_3S_A);
        decoy_mm.name = b"SRR15006503.decoy_mm".to_vec();
        decoy_mm.sequence[2] = b'G';
        observe_record_for_local_sv(&mut ctx_6503, &decoy_mm, SampleColor::Tumor, &cfg);
        let mut decoy_pos = tuple_to_sam_record("chr13", &SRR6503_FWD_3S_A);
        decoy_pos.name = b"SRR15006503.decoy_pos".to_vec();
        decoy_pos.alignment_start = Some(Pos1(28_034_104));
        decoy_pos.alignment_end = Some(Pos1(28_034_201));
        observe_record_for_local_sv(&mut ctx_6503, &decoy_pos, SampleColor::Tumor, &cfg);

        for i in 0..40usize {
            let mut wt = tuple_to_sam_record("chr13", &SRR15006484_57BP_COHORT[6]);
            wt.name = format!("SRR15006503.wt.{i}").into_bytes();
            observe_record_for_local_sv(&mut ctx_6503, &wt, SampleColor::Tumor, &cfg);
        }

        let mut ref_6503 = make_in_memory_reference("chr13", FLT3_START1, FLT3_REF_SEQ);
        let mut vd_6503 = VariationData::new();
        vd_6503.max_read_length = 101;
        let sum_6503 = run_local_sv_single(
            &ctx_6503,
            &mut vd_6503,
            &mut ref_6503,
            "chr13",
            114_364_328,
            &cfg,
        )
        .unwrap();
        assert_eq!(sum_6503.events_planted_tumor, 1);
        let v_6503 = vd_6503
            .insertion_variants
            .get(&28_034_102)
            .expect("28034102 planted")
            .map
            .get("+GAAACTCCCATTTGAGATCATATTCATCCC")
            .expect("30bp spacer ITD");
        assert_eq!(
            (v_6503.cnt, v_6503.fwd, v_6503.rev),
            (7, 3, 4),
            "both exact 3S98M forward reads must be recounted (fwd: 1->3) while both decoys are rejected"
        );

        // --- Part 2: Verbatim `SRR15006401` `54 bp` ITD (`6S114M` rev reads with `TLEN = -114, POS == PNEXT == 28034081`) ---
        const SRR6401_FWD_26S: ClinicalReadTuple = ClinicalReadTuple {
            qname: "SRR15006401.673681",
            flags: 99,
            pos: 28_034_081,
            mapq: 60,
            cigar: &[(26, CigarKind::SoftClip), (94, CigarKind::Match)],
            seq: b"CCCATTTGAGATCATATTCATATTCTCCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGG",
            qual: b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEAEEEEEEEEEEEEEEEEEAEAAAAEEA<AA",
        };
        const SRR6401_FWD_25S: ClinicalReadTuple = ClinicalReadTuple {
            qname: "SRR15006401.2316968",
            flags: 163,
            pos: 28_034_081,
            mapq: 60,
            cigar: &[(25, CigarKind::SoftClip), (95, CigarKind::Match)],
            seq: b"CCATTTGAGATCATATTCATATTCTCCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGT",
            qual: b"AAAAAEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEAEEEAEE<EEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEAEAAEA<<6AA",
        };
        const SRR6401_REV_6S: ClinicalReadTuple = ClinicalReadTuple {
            qname: "SRR15006401.2316968",
            flags: 83,
            pos: 28_034_081,
            mapq: 60,
            cigar: &[(6, CigarKind::SoftClip), (114, CigarKind::Match)],
            seq: b"TATTCTCCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTACCATCTGTAGC",
            qual: b"/EEEAE<AAE<AEEEEEEEEEEEEEEEAEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA",
        };

        let mk_6s_tlen114 = |idx: usize| -> SamRecord {
            let mut rec = tuple_to_sam_record("chr13", &SRR6401_REV_6S);
            rec.name = format!("SRR15006401.rev6s.{idx}").into_bytes();
            rec.mate_reference_name = Some("=".to_string());
            rec.mate_alignment_start = Some(Pos1(28_034_081));
            rec.template_length = -114;
            rec
        };

        // 6S114M `TLEN = -114` reads ALONE must NOT activate discovery:
        let mut only_6s_ctx = new_local_sv_context("chr13", FLT3_START1, FLT3_END1, &cfg).unwrap();
        for i in 0..7usize {
            observe_record_for_local_sv(
                &mut only_6s_ctx,
                &mk_6s_tlen114(i),
                SampleColor::Tumor,
                &cfg,
            );
        }
        let mut vd_only_6s = VariationData::new();
        vd_only_6s.max_read_length = 120;
        let sum_only_6s = run_local_sv_single(
            &only_6s_ctx,
            &mut vd_only_6s,
            &mut ref_6503,
            "chr13",
            114_364_328,
            &cfg,
        )
        .unwrap();
        assert_eq!(
            sum_only_6s.events_planted_tumor, 0,
            "recount-only 6S114M TLEN=-114 reads must never discover unconfirmed alleles"
        );

        // Once confirmed by `>= 2` high-margin `25..26S` reads, all `7` `6S114M` (`TLEN=-114`)
        // reverse reads ARE recounted (`4` fwd + `7` rev = `11` raw reads):
        let mut ctx_6401 = new_local_sv_context("chr13", FLT3_START1, FLT3_END1, &cfg).unwrap();
        for i in 0..2usize {
            let mut f1 = tuple_to_sam_record("chr13", &SRR6401_FWD_26S);
            f1.name = format!("SRR15006401.673681.{i}").into_bytes();
            observe_record_for_local_sv(&mut ctx_6401, &f1, SampleColor::Tumor, &cfg);
            let mut f2 = tuple_to_sam_record("chr13", &SRR6401_FWD_25S);
            f2.name = format!("SRR15006401.1048999.{i}").into_bytes();
            observe_record_for_local_sv(&mut ctx_6401, &f2, SampleColor::Tumor, &cfg);
        }
        for i in 0..7usize {
            observe_record_for_local_sv(&mut ctx_6401, &mk_6s_tlen114(i), SampleColor::Tumor, &cfg);
        }
        for i in 0..80usize {
            let mut wt = tuple_to_sam_record("chr13", &SRR15006484_57BP_COHORT[6]);
            wt.name = format!("SRR15006401.wt.{i}").into_bytes();
            observe_record_for_local_sv(&mut ctx_6401, &wt, SampleColor::Tumor, &cfg);
        }
        let mut vd_6401 = VariationData::new();
        // Set `max_read_length = 0` so `C08-A1` factor is inactive and raw recount counts (`4, 7`) are exact:
        vd_6401.max_read_length = 0;
        let sum_6401 = run_local_sv_single(
            &ctx_6401,
            &mut vd_6401,
            &mut ref_6503,
            "chr13",
            114_364_328,
            &cfg,
        )
        .unwrap();
        assert_eq!(sum_6401.events_planted_tumor, 1);
        let v_6401 = vd_6401
            .insertion_variants
            .get(&28_034_080)
            .expect("28034080 planted")
            .map
            .get("+CCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCT")
            .expect("54bp ITD");
        assert_eq!(
            (v_6401.cnt, v_6401.fwd, v_6401.rev),
            (11, 4, 7),
            "all +7 6S114M reverse reads must be restored onto SRR15006401 54bp ITD"
        );
    }

    /// Real-data provenance: verbatim `C08-D3 SRR15006409` `90 bp` *FLT3*-ITD (`chr13:28034093`,
    /// `29S91M` reads `.446607`, `.1490191` and `14S104M` read `.116967`, max clip `29 bp < k=31`)
    /// co-occurring in the same window with a homozygous germline SNV (`chr13:28033900`).
    ///
    /// Verifies `C08-A4(3)`: `assemble_window_contigs_ext` triggers `FALLBACK_CLIP_K_ORDER = 21`
    /// whenever `!any_indel_contig_ge_30bp` (rather than only when `contigs.is_empty()`), rescuing
    /// `21..=29 bp`-overlap `>= 30 bp` ITD assembly in the presence of `k=31` SNV contigs.
    #[test]
    fn c08_a4_k21_fallback_assembles_srr15006409_90bp_itd_despite_k31_snv_contigs() {
        const SRR6409_29S: ClinicalReadTuple = ClinicalReadTuple {
            qname: "SRR15006409.446607",
            flags: 99,
            pos: 28_034_094,
            mapq: 60,
            cigar: &[(29, CigarKind::SoftClip), (91, CigarKind::Match)],
            seq: b"CTCATTATCTGAGGAGCCGGTCACCTGTATTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTAA",
            qual: b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEE/EE6E/EE6E/6/EE//EEEEEEAEEE/EEA/E/EEEEEEEEE<E/A//EEEE<EEEEEE/6E<EEAEE/EEEEE/<E//<A</<<EEAE/",
        };
        const SRR6409_14S: ClinicalReadTuple = ClinicalReadTuple {
            qname: "SRR15006409.116967",
            flags: 163,
            pos: 28_034_094,
            mapq: 60,
            cigar: &[(14, CigarKind::SoftClip), (104, CigarKind::Match)],
            seq: b"GCCGGTCACCTGTATTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTACCATCTGTAGCTGG",
            qual: b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEAEEEEAEEEEEEEEEEEEEEEEEEEEEEEE<AEEEEEEEAEAEEEAA<<EEEEEEEE/",
        };

        let mut cfg = compat_off_config();
        cfg.freq = 0.001;
        cfg.min_reads = 2;

        let mut ctx = new_local_sv_context("chr13", FLT3_START1, FLT3_END1, &cfg).unwrap();
        // Seed a 6-read germline SNV on `6S108M` reads (`chr13:28034120..=28034227`, same
        // collector window as `28034094..=28034184`) so `k=31` produces a non-empty equal-len
        // SNV contig without any `>= 30 bp` indel:
        let snv_slice_off = (28_034_114 - FLT3_START1.0) as usize;
        let mut snv_seq = FLT3_REF_SEQ[snv_slice_off..snv_slice_off + 114].to_vec();
        snv_seq[55] = if snv_seq[55] == b'A' { b'G' } else { b'A' };
        let snv_qual = vec![b'E'; 114];
        for i in 0..6usize {
            let rec = SamRecord {
                name: format!("SRR15006409.snv.{i}").into_bytes(),
                flags: 99,
                reference_name: Some("chr13".to_string()),
                alignment_start: Some(Pos1(28_034_120)),
                alignment_end: Some(Pos1(28_034_227)),
                mapping_quality: Some(60),
                cigar: vec![(6, CigarKind::SoftClip), (108, CigarKind::Match)],
                sequence: snv_seq.clone(),
                quality_scores: snv_qual.clone(),
                nm: Some(1),
                ..SamRecord::default()
            };
            observe_record_for_local_sv(&mut ctx, &rec, SampleColor::Tumor, &cfg);
        }
        // Add verbatim `SRR15006409` `29S91M` (`max clip = 29 < k-1 = 30` at `k=31`, `>= 20` at
        // `k=21`) + `14S104M` `90 bp` ITD reads (no `3'S` reads exist in this amplicon!):
        for i in 0..4usize {
            let mut r5 = tuple_to_sam_record("chr13", &SRR6409_29S);
            r5.name = format!("SRR15006409.29s.{i}").into_bytes();
            if i % 2 == 1 {
                r5.flags = 147;
            }
            observe_record_for_local_sv(&mut ctx, &r5, SampleColor::Tumor, &cfg);
            let mut r5b = tuple_to_sam_record("chr13", &SRR6409_14S);
            r5b.name = format!("SRR15006409.14s.{i}").into_bytes();
            if i % 2 == 1 {
                r5b.flags = 83;
            }
            observe_record_for_local_sv(&mut ctx, &r5b, SampleColor::Tumor, &cfg);
        }

        // Verify `k=31` alone on the window's non-Wildtype `asm_reads` produces ONLY the equal-len
        // SNV contig (`!contigs.is_empty()` and `!any_indel_contig_ge_30bp`):
        let win = ctx
            .collector
            .windows()
            .values()
            .find(|w| w.sv_count() > 0)
            .unwrap();
        let ordered = win.ordered_reads();
        let asm_reads: Vec<AsmRead<'_>> = ordered
            .iter()
            .filter(|r| r.stratum() != ReadStratum::Wildtype && !r.is_short_clip_recount_only())
            .map(|r| AsmRead::new(r.seq(), r.qual_slice(), true, false))
            .collect();
        let k31_only = assemble_local_contigs_at_k(
            FLT3_REF_SEQ,
            FLT3_START1,
            &asm_reads,
            31,
            &DEFAULT_SV_ASSEMBLER_CONFIG,
        )
        .unwrap();
        assert!(
            !k31_only.is_empty() && !k31_only.iter().any(contig_has_indel_ge_30bp),
            "k=31 must return non-empty SNV-only contigs without any >=30bp indel"
        );

        let mut reference = make_in_memory_reference("chr13", FLT3_START1, FLT3_REF_SEQ);
        let mut vd = VariationData::new();
        vd.max_read_length = 120;
        let sum =
            run_local_sv_single(&ctx, &mut vd, &mut reference, "chr13", 114_364_328, &cfg).unwrap();
        assert_eq!(
            sum.events_planted_tumor, 1,
            "k=21 fallback must trigger despite non-empty k=31 SNV contigs and plant +90bp ITD"
        );
        let has_90bp = vd
            .insertion_variants
            .iter()
            .any(|(_, vm)| vm.map.keys().any(|k| k.starts_with('+') && k.len() == 91));
        assert!(has_90bp, "+90bp FLT3-ITD must be planted");
    }

    /// Real-data provenance:
    /// - Verbatim `GRCh38.d1.vd1.fa` `chr21:45506590-45506940` (`351 bp`, *CMRG* locus
    ///   `chr21:45506745` `-44 bp` `1|1` homozygous deletion) + verbatim `C12-D3` AVITI
    ///   (`79M44D71M`, `125M25S`, `135M15S`, `16S134M`, `12S138M`) and `C15-D1` HiFi
    ///   (`HP:i:1|2`, `PS:i:45199268`) alignments.
    ///
    /// Verifies `rca-hg002-fn` `A3`, `A4`, and POA `HP`/`PS` phasing preservation:
    /// 1. `A3`: Planting a lower-VD secondary SV (`VD = 27`) at a locus occupied by a higher-VD
    ///    SNV (`T->C VD = 31`, `DP = 34`, `RD = 2`) leaves `ref_coverage`, `REF` (`REFBIAS`),
    ///    `HICOV <= DP`, and `sv.splits` (`SPLITREAD = 0`) completely uncorrupted under both
    ///    default (`!vcf_all_alleles`) and `--vcf-all-alleles`;
    /// 2. `A4`: At `C12-D3 chr21:45506745` (`-44 bp` `1|1` DEL, `prior_cnt = 9`,
    ///    `pileup_ref_cnt = 8`, `scored_ref_rd = 0`, `alt_cnt = 17`), remaining `pileup_ref_cnt`
    ///    is capped against `scored_ref_rd = 0` (`RD: 8 -> 0`, `DP: 17`, `AF = 1.0 -> 1/1`),
    ///    while `wt_downsampled = true` preserves deep-panel `RD`;
    /// 3. POA `HP`/`PS` phasing: `observe_record_for_local_sv` + `build_poa_sample_alt_accum`
    ///    preserves exact `hp1`, `hp2`, and `PhaseSetCounts` (`PS = 45_199_268`) across coalesced
    ///    split-CIGAR long-read POA upgrades.
    #[test]
    fn hg002_a3_a4_and_poa_phasing_preserve_colocated_snv_rescue_c12d3_44d_hom_and_keep_hp_ps() {
        use crate::config::WorkflowPreset;

        const CHR21_4550_START1: Pos1 = Pos1(45_506_590);
        const CHR21_4550_END1: Pos1 = Pos1(45_506_940);
        const CHR21_4550_REF: &[u8] = b"TTACCTTCGTGTGGCAAAGGTGAGGACGGGTAGAAGCCCCATGCCGCCGAAACGGCCTGTGACATCCGTGGGAGCCTCCATGGCAGAACACTGCACACTGACACAGCCCTGACTCCTGGAGCCCTCCCACCTTCCAACACACCCACCTTCCTTCTAGAGCCCTCCCACCTTCCCTCTGGAACCCTCCCACCTTCCCTCTGGAGCCCTCCCACCTTCCCTCTAGCACTCCCTCCCTCTCGCCACCGGCCCCCTCCTAGGCCTGGCCAGCCCCTGCAGCACCCCAGACAGTGAATCCCACTCCAGTCCCTTCATCTGGCCAGGGAGAGGCTGCCAGTCTCATAGCAGATGCTG";

        let cfg = compat_off_config();
        let mut ref_21 = make_in_memory_reference("chr21", CHR21_4550_START1, CHR21_4550_REF);

        // --- 1. `A3`: Higher-VD co-located SNV (`VD = 31, DP = 34, RD = 2 (1:1)`) vs secondary SV (`VD = 27`) ---
        let snv_pos: i32 = 45_506_746;
        let ref_b = CHR21_4550_REF[(snv_pos as u32 - CHR21_4550_START1.0) as usize];
        let ref_key = std::str::from_utf8(std::slice::from_ref(&ref_b)).unwrap();
        let snv_alt_key = if ref_b == b'G' { "A" } else { "G" };

        let del_off = (45_506_745 - CHR21_4550_START1.0) as usize;
        let del_ev = AlignedSvEvent {
            pos: Pos1(45_506_745),
            ref_allele: CHR21_4550_REF[del_off..del_off + 45].to_vec(),
            alt_allele: vec![CHR21_4550_REF[del_off]],
            kind: SvEventKind::Deletion,
            sv_len: -44,
            score: 260,
            edit_distance: 44,
        };
        let del_spec = resolve_plant_spec(&del_ev, &mut ref_21, "chr21", 46_709_983, &cfg)
            .unwrap()
            .unwrap();
        assert_eq!(del_spec.target_pos, snv_pos);

        let mut sec_accum = SampleAltAccum::default();
        for i in 0..27i32 {
            sec_accum
                .variation
                .add_cnt(i % 2 == 1, 30, 38.0, 60, 0.0, cfg.base_qual);
            sec_accum.mapped_alt_cnt += 1;
            sec_accum
                .mapped_spans
                .push((snv_pos - 20, snv_pos + 30, i % 2 == 1));
        }

        let seed_snv_locus = |c: &Config| -> VariationData {
            let mut vd = VariationData::new();
            vd.ref_coverage.insert(snv_pos, 34);
            let mut rv = synthetic_ref_variation_from_count(2, c);
            rv.fwd = 1;
            rv.rev = 1;
            *get_variation(&mut vd.non_insertion_variants, snv_pos, ref_key) = rv;
            *get_variation(&mut vd.non_insertion_variants, snv_pos, snv_alt_key) =
                synthetic_ref_variation_from_count(31, c);
            vd
        };

        // (a) Default `!vcf_all_alleles`: secondary SV skipped cleanly, 0 mutation of SNV locus:
        let mut a3_default_vd = seed_snv_locus(&cfg);
        assert!(!plant_into_variation_data_ext(
            &mut a3_default_vd,
            &del_ev,
            &del_spec,
            &sec_accum,
            1,
            None,
            PlantOptions::from_mode(PlantMode::AutoInlineScan),
            None,
            &ref_21,
            "chr21",
            46_709_983,
            &cfg,
        ));
        assert_eq!(a3_default_vd.ref_coverage.get(&snv_pos), Some(&34));
        let rv_def = a3_default_vd
            .non_insertion_variants
            .get(&snv_pos)
            .unwrap()
            .map
            .get(ref_key)
            .unwrap();
        assert_eq!((rv_def.cnt, rv_def.fwd, rv_def.rev), (2, 1, 1));
        assert!(
            a3_default_vd
                .non_insertion_variants
                .get(&snv_pos)
                .unwrap()
                .sv
                .is_none(),
            "winning SNV must not be stamped with SPLITREAD"
        );

        // (b) `--vcf-all-alleles`: secondary SV entry planted, still 0 mutation of `ref_coverage`, `REF`, or `sv.splits`:
        let mut all_cfg = cfg.clone();
        all_cfg.vcf_all_alleles = true;
        let mut a3_all_vd = seed_snv_locus(&all_cfg);
        assert!(plant_into_variation_data_ext(
            &mut a3_all_vd,
            &del_ev,
            &del_spec,
            &sec_accum,
            1,
            None,
            PlantOptions::from_mode(PlantMode::AutoInlineScan),
            None,
            &ref_21,
            "chr21",
            46_709_983,
            &all_cfg,
        ));
        assert_eq!(a3_all_vd.ref_coverage.get(&snv_pos), Some(&34));
        let vm_all = a3_all_vd.non_insertion_variants.get(&snv_pos).unwrap();
        assert_eq!(vm_all.map.get("-44").unwrap().cnt, 27);
        let rv_all = vm_all.map.get(ref_key).unwrap();
        assert_eq!((rv_all.cnt, rv_all.fwd, rv_all.rev), (2, 1, 1));
        assert!(vm_all.sv.is_none());

        // --- 2. `A4`: `C12-D3 chr21:45506745` (`-44 bp` `1|1` DEL: `prior_cnt = 9`, `RD = 8`, `scored_ref_rd = 0`, `VD = 17`) ---
        let mut a4_accum = SampleAltAccum::default();
        for i in 0..17i32 {
            let is_rev = i >= 6;
            a4_accum
                .variation
                .add_cnt(is_rev, 33, 45.4, 60, 0.0, cfg.base_qual);
            a4_accum.mapped_alt_cnt += 1;
            // Only 9 of the 17 reads overlap `snv_pos = 45506746`; 8 are downstream `45506775` left-clips!
            if i < 9 {
                a4_accum
                    .mapped_spans
                    .push((snv_pos - 50, snv_pos + 20, is_rev));
            } else {
                a4_accum.mapped_spans.push((45_506_775, 45_506_910, is_rev));
            }
        }

        let seed_c12d3_locus = || -> VariationData {
            let mut vd = VariationData::new();
            vd.ref_coverage.insert(snv_pos, 17);
            let mut rv = synthetic_ref_variation_from_count(8, &cfg);
            rv.fwd = 3;
            rv.rev = 5;
            *get_variation(&mut vd.non_insertion_variants, snv_pos, ref_key) = rv;
            let mut prior_del = synthetic_ref_variation_from_count(9, &cfg);
            prior_del.fwd = 3;
            prior_del.rev = 6;
            *get_variation(&mut vd.non_insertion_variants, snv_pos, "-44") = prior_del;
            vd
        };

        // When `wt_downsampled == false` (34x WGS): `RD` (`8`) is capped against `scored_ref_rd = 0` -> `DP = 17, VD = 17, RD = 0` (`AF = 1.0 -> 1/1`)!
        let mut a4_wgs_vd = seed_c12d3_locus();
        assert!(plant_into_variation_data_ext(
            &mut a4_wgs_vd,
            &del_ev,
            &del_spec,
            &a4_accum,
            0,
            None,
            PlantOptions {
                mode: PlantMode::AutoInlineScan,
                is_somatic: false,
                wt_downsampled: false,
                tandem_dup_obs_factor: None,
            },
            None,
            &ref_21,
            "chr21",
            46_709_983,
            &cfg,
        ));
        assert_eq!(
            a4_wgs_vd.ref_coverage.get(&snv_pos),
            Some(&17),
            "C12-D3 45506745 DP must stay 17 instead of inflating to 25"
        );
        assert!(
            !a4_wgs_vd
                .non_insertion_variants
                .get(&snv_pos)
                .unwrap()
                .map
                .contains_key(ref_key),
            "C12-D3 45506745 phantom overhang RD=8 must be cleared to 0 matching scored_ref_rd=0"
        );
        assert_eq!(
            a4_wgs_vd
                .non_insertion_variants
                .get(&snv_pos)
                .unwrap()
                .map
                .get("-44")
                .unwrap()
                .cnt,
            17
        );

        // Contrast: when `wt_downsampled == true` (ultra-deep targeted panel), `pileup_ref_cnt` is NOT capped to `scored_ref_rd`:
        let mut a4_panel_vd = seed_c12d3_locus();
        assert!(plant_into_variation_data_ext(
            &mut a4_panel_vd,
            &del_ev,
            &del_spec,
            &a4_accum,
            0,
            None,
            PlantOptions {
                mode: PlantMode::AutoInlineScan,
                is_somatic: false,
                wt_downsampled: true,
                tandem_dup_obs_factor: None,
            },
            None,
            &ref_21,
            "chr21",
            46_709_983,
            &cfg,
        ));
        assert_eq!(
            a4_panel_vd
                .non_insertion_variants
                .get(&snv_pos)
                .unwrap()
                .map
                .get(ref_key)
                .map(|v| v.cnt),
            Some(8),
            "downsampled WT reservoir must never cap true deep-panel pileup RD"
        );

        // --- 3. POA `HP`/`PS` phasing preservation (`C15-D1` HiFi `PS:i:45199268`, `HP:i:1|2`, split `20D+4M+24D` coalesced into `-44D`) ---
        let mut hifi_cfg = Config::from_preset(WorkflowPreset::Hifi);
        hifi_cfg.compat = COMPAT_OFF;
        hifi_cfg.min_reads = 2;
        hifi_cfg.freq = 0.05;

        let mut poa_ctx =
            new_local_sv_context("chr21", CHR21_4550_START1, CHR21_4550_END1, &hifi_cfg).unwrap();
        let mut mut_seq = Vec::from(&CHR21_4550_REF[..del_off + 1]);
        mut_seq.extend_from_slice(&CHR21_4550_REF[del_off + 45..]);
        let mut_qual = vec![b'I'; mut_seq.len()];
        let left_m = (del_off + 1) as u32;
        let right_m = (CHR21_4550_REF.len() - (del_off + 45)) as u32;

        for i in 0..8u32 {
            let is_split = i >= 5;
            let cigar = if is_split {
                vec![
                    (left_m, CigarKind::Match),
                    (20, CigarKind::Deletion),
                    (4, CigarKind::Match),
                    (24, CigarKind::Deletion),
                    (right_m - 4, CigarKind::Match),
                ]
            } else {
                vec![
                    (left_m, CigarKind::Match),
                    (44, CigarKind::Deletion),
                    (right_m, CigarKind::Match),
                ]
            };
            let rec = SamRecord {
                name: format!("m84039_231005_222902_s1/{}/ccs", 153_158_038 + i).into_bytes(),
                flags: if i % 2 == 0 { 0 } else { 16 },
                reference_name: Some("chr21".to_string()),
                alignment_start: Some(CHR21_4550_START1),
                alignment_end: Some(CHR21_4550_END1),
                mapping_quality: Some(60),
                cigar,
                sequence: mut_seq.clone(),
                quality_scores: mut_qual.clone(),
                hp: Some(if i < 4 { 1 } else { 2 }),
                ps: Some(45_199_268),
                nm: Some(44),
                ..SamRecord::default()
            };
            observe_record_for_local_sv(&mut poa_ctx, &rec, SampleColor::Tumor, &hifi_cfg);
        }

        let mut poa_vd = VariationData::new();
        poa_vd.max_read_length = 15_000;
        poa_vd.ref_coverage.insert(snv_pos, 8);
        let poa_sum = run_local_sv_single(
            &poa_ctx,
            &mut poa_vd,
            &mut ref_21,
            "chr21",
            46_709_983,
            &hifi_cfg,
        )
        .unwrap();
        assert_eq!(poa_sum.events_planted_tumor, 1);
        let planted_poa = poa_vd
            .non_insertion_variants
            .get(&snv_pos)
            .unwrap()
            .map
            .get("-44")
            .expect("POA -44D planted");
        assert_eq!(planted_poa.cnt, 8);
        assert_eq!(
            (planted_poa.hp1, planted_poa.hp2),
            (4, 4),
            "POA upgrade must preserve HP:i:1 and HP:i:2 read counts across coalesced reads"
        );
        let (dom_ps, dom_frac) = planted_poa
            .ps
            .resolve_dominant(planted_poa.hp1 + planted_poa.hp2);
        assert_eq!(
            dom_ps, 45_199_268,
            "POA upgrade must preserve PS:i:45199268"
        );
        assert!((dom_frac - 1.0).abs() < 1e-9);
    }

    /// Real-data provenance:
    /// Verbatim `GRCh38.d1.vd1.fa` *CALR* exon-9 (`chr19:12943650-12943938`) reference slice and
    /// `SRR30868984_CALR_52D` clinical MPN `52 bp` deletion alignments.
    #[test]
    fn sv_local_cap_telemetry_tracks_sunk_evicted_span_clamped_and_clean_silence() {
        let cfg = compat_off_config();
        let tel_clean = std::sync::Arc::new(SvCapTelemetry::new());
        let mut clean_ctx = new_local_sv_context("chr19", CALR_START1, CALR_END1, &cfg)
            .unwrap()
            .with_sv_caps(Some(std::sync::Arc::clone(&tel_clean)));
        for tup in SRR30868984_CALR_52D {
            let rec = tuple_to_sam_record("chr19", tup);
            observe_record_for_local_sv(&mut clean_ctx, &rec, SampleColor::Tumor, &cfg);
        }
        let mut ref_calr = make_in_memory_reference("chr19", CALR_START1, CALR_REF_SEQ);
        let mut clean_vd = VariationData::new();
        clean_vd.max_read_length = 151;
        let _ = run_local_sv_single(
            &clean_ctx,
            &mut clean_vd,
            &mut ref_calr,
            "chr19",
            58_617_616,
            &cfg,
        )
        .unwrap();
        assert!(
            !tel_clean.any_triggered(),
            "clean CALR 52D window must trigger zero SV caps: {:?}",
            tel_clean.format_stderr_warning()
        );

        // Wide window (`window_size_bp = 3072`) triggers `local_window_span_clamped_windows`,
        // and tight SV reservoir triggers `local_sv_reads_evicted`.
        let tel_capped = std::sync::Arc::new(SvCapTelemetry::new());
        let tight_col_cfg = CollectorConfig {
            window_size_bp: 3_072,
            max_window_bytes: 1_536,
            max_tile_bytes: 1_000_000,
            allow_placed_oea: true,
            ..CollectorConfig::default()
        };
        let mut capped_ctx = LocalSvContext {
            collector: LocalSvCollector::new(
                "chr19",
                CALR_START1,
                Pos1(CALR_START1.0 + 3_071),
                tight_col_cfg,
            )
            .unwrap(),
            sink_tracker: BinDensityTracker::new(DEFAULT_SINK_GUARD_CONFIG),
            long_read_collector: None,
            sv_caps: Some(std::sync::Arc::clone(&tel_capped)),
        };
        for i in 0..16usize {
            let mut rec = tuple_to_sam_record("chr19", &SRR30868984_CALR_52D[i % 4]);
            rec.name = format!("evict_sv_{i}").into_bytes();
            observe_record_for_local_sv(&mut capped_ctx, &rec, SampleColor::Tumor, &cfg);
        }
        let mut wide_ref_bytes = CALR_REF_SEQ.to_vec();
        wide_ref_bytes.resize(3_600, b'A');
        let mut ref_wide = make_in_memory_reference("chr19", CALR_START1, &wide_ref_bytes);
        let mut capped_vd = VariationData::new();
        capped_vd.max_read_length = 151;
        let _ = run_local_sv_single(
            &capped_ctx,
            &mut capped_vd,
            &mut ref_wide,
            "chr19",
            58_617_616,
            &cfg,
        )
        .unwrap();
        assert!(tel_capped.any_triggered());
        assert!(tel_capped.count(SvCapCategory::LocalSvReadsEvicted) > 0);
        assert_eq!(
            tel_capped.count(SvCapCategory::LocalWindowSpanClampedWindows),
            1
        );
        assert_eq!(
            tel_capped.example_loci_for(SvCapCategory::LocalWindowSpanClampedWindows),
            vec![format!("chr19:{}-{}", CALR_START1.0, CALR_START1.0 + 3_071)]
        );
    }

    /// Real-data provenance:
    /// Verbatim `GRCh38.d1.vd1.fa` `chr21:45506665-45506930` (`GIAB HG002 C12-D3` / `C15-D1`),
    /// *FLT3* (`chr13:28033853-28034320`, `C08-D3 SRR15006484`), and *CALR* (`chr19:12943650-12943938`,
    /// `SRR30868984`) windows verifying Wave D2 fixes in `sv_local`:
    /// 1. `3..5S` recount-only eviction is reported to `LocalSvReadsEvicted` while keeping
    ///    `discovery_sv_*` strictly isolated so `scale_accum_for_window_eviction` never inflates `VD`/`AF`;
    /// 2. Single-sample POA seam (`!owns_pos`) failing `passes_local_sv_vd_af_gate` preserves owned
    ///    inline calls (`Tiled == Untiled`);
    /// 3. Somatic sub-`lofreq` normal-enriched SV with partial inline Tumor call (`0 < inline_cnt < local_cnt`)
    ///    plants Normal veto instead of leaving Tumor un-vetoed (`StrongSomatic` FP guard);
    /// 4. Fix A3 drops shadowed single-sample `!vcf_all_alleles` `AutoInlineScan` alleles while
    ///    `LongReadPoaPinned` preserves co-located `>= 50 bp` and `<INS>` orthogonal-bucket SVs
    ///    alongside a higher-VD SNV (dropping `< 50 bp` shadowed alleles), and respects
    ///    `PlantOptions::is_somatic` even when `config.bam` is unset;
    /// 5. `PlantPosTracker::ref_adj_applied` applies `adj_ref_factor` once per coordinate across
    ///    multi-allelic tandem dups; `find_poa_locus_matches_in_var_data` matches `Complex`
    ///    net-insertions in `non_insertion_variants`; compound nearby POA clusters deduplicate
    ///    `qname_hash` molecules when computing `tumor_ref_rd`.
    #[test]
    fn wave_d2_recount_isolation_seam_gate_partial_tumor_veto_a3_50bp_and_poa_p2s() {
        use crate::config::WorkflowPreset;

        // --- 1. `3..5S` recount-only eviction reported in `LocalSvReadsEvicted`, isolated from `scale_accum_for_window_eviction` ---
        let cfg = compat_off_config();
        let tel_recount = std::sync::Arc::new(SvCapTelemetry::new());
        let tight_recount_cfg = CollectorConfig {
            max_window_bytes: 4_800, // fits all 6 CALR 52D discovery reads (~2.7 KiB) + 1 recount read, evicting 19 3S recount reads!
            max_tile_bytes: 64_000,
            recount_min_clip_bp: DEFAULT_RECOUNT_MIN_CLIP_BP,
            allow_placed_oea: true,
            ..CollectorConfig::default()
        };
        let mut recount_ctx = LocalSvContext {
            collector: LocalSvCollector::new("chr19", CALR_START1, CALR_END1, tight_recount_cfg)
                .unwrap(),
            sink_tracker: BinDensityTracker::new(DEFAULT_SINK_GUARD_CONFIG),
            long_read_collector: None,
            sv_caps: Some(std::sync::Arc::clone(&tel_recount)),
        };
        let mut uncapped_recount_ctx = LocalSvContext {
            collector: LocalSvCollector::new(
                "chr19",
                CALR_START1,
                CALR_END1,
                CollectorConfig {
                    recount_min_clip_bp: DEFAULT_RECOUNT_MIN_CLIP_BP,
                    allow_placed_oea: true,
                    ..CollectorConfig::default()
                },
            )
            .unwrap(),
            sink_tracker: BinDensityTracker::new(DEFAULT_SINK_GUARD_CONFIG),
            long_read_collector: None,
            sv_caps: None,
        };
        for tup in SRR30868984_CALR_52D {
            let rec = tuple_to_sam_record("chr19", tup);
            observe_record_for_local_sv(&mut recount_ctx, &rec, SampleColor::Tumor, &cfg);
            observe_record_for_local_sv(&mut uncapped_recount_ctx, &rec, SampleColor::Tumor, &cfg);
        }
        for i in 0..20usize {
            let rec = SamRecord {
                name: format!("recount_3s_calr_{i}").into_bytes(),
                flags: 99,
                reference_name: Some("chr19".to_string()),
                alignment_start: Some(Pos1(CALR_START1.0 + 10)),
                alignment_end: Some(Pos1(CALR_START1.0 + 107)),
                mapping_quality: Some(60),
                cigar: vec![(3, CigarKind::SoftClip), (98, CigarKind::Match)],
                sequence: CALR_REF_SEQ[7..108].to_vec(),
                quality_scores: vec![b'F'; 101],
                nm: Some(0),
                ..SamRecord::default()
            };
            observe_record_for_local_sv(&mut recount_ctx, &rec, SampleColor::Tumor, &cfg);
            observe_record_for_local_sv(&mut uncapped_recount_ctx, &rec, SampleColor::Tumor, &cfg);
        }
        let evicted_recount = recount_ctx
            .collector
            .stats()
            .recount_only_sv_evicted_or_skipped;
        assert!(evicted_recount > 0);
        assert_eq!(
            recount_ctx
                .collector
                .stats()
                .discovery_sv_evicted_or_skipped,
            0
        );
        assert_eq!(
            recount_ctx.collector.stats().sv_evicted_or_skipped,
            evicted_recount
        );
        assert_eq!(
            uncapped_recount_ctx.collector.stats().sv_evicted_or_skipped,
            0
        );
        let expected_evicted_loci: Vec<String> = recount_ctx
            .collector
            .sv_evicted_example_loci()
            .into_iter()
            .collect();
        assert!(!expected_evicted_loci.is_empty());

        let mut ref_calr = make_in_memory_reference("chr19", CALR_START1, CALR_REF_SEQ);
        let mut recount_vd = VariationData::new();
        recount_vd.max_read_length = 151;
        let _ = run_local_sv_single(
            &recount_ctx,
            &mut recount_vd,
            &mut ref_calr,
            "chr19",
            58_617_616,
            &cfg,
        )
        .unwrap();
        let mut uncapped_vd = VariationData::new();
        uncapped_vd.max_read_length = 151;
        let _ = run_local_sv_single(
            &uncapped_recount_ctx,
            &mut uncapped_vd,
            &mut ref_calr,
            "chr19",
            58_617_616,
            &cfg,
        )
        .unwrap();
        assert_eq!(
            tel_recount.count(SvCapCategory::LocalSvReadsEvicted),
            evicted_recount,
            "total sv_evicted_or_skipped (including 3..5S recount reads) must be reported to LocalSvReadsEvicted"
        );
        assert_eq!(
            tel_recount.example_loci_for(SvCapCategory::LocalSvReadsEvicted),
            expected_evicted_loci
        );
        let evicted_del52_cnt = recount_vd
            .non_insertion_variants
            .get(&12_943_751)
            .and_then(|vm| vm.map.get("-52"))
            .map(|v| v.cnt);
        let uncapped_del52_cnt = uncapped_vd
            .non_insertion_variants
            .get(&12_943_751)
            .and_then(|vm| vm.map.get("-52"))
            .map(|v| v.cnt);
        assert_eq!(
            evicted_del52_cnt,
            Some(6),
            "CALR 52D deletion VD must stay at 6 (not inflated to 22 by 3..5S recount-only eviction)"
        );
        assert_eq!(
            evicted_del52_cnt, uncapped_del52_cnt,
            "recount-only 3..5S eviction must not inflate discovery VD scaling in scale_accum_for_window_eviction"
        );

        // --- 2. Single-sample POA seam (`!owns_pos`) failing `passes_local_sv_vd_af_gate` preserves owned inline call ---
        const CHR21_4550_START1: Pos1 = Pos1(45_506_665);
        const CHR21_4550_END1: Pos1 = Pos1(45_506_930);
        const CHR21_4550_REF: &[u8] = b"CTGGCCTCCCTCTCCCTCTGCACAGCCCCCAGTCCACCTGCCATGTTGTGTTGAGTCTGTGTGCTGGTGGGCAGGGTCTCAGCTTTGGTTCAATGGAGAGGGGCCTGGGTGGGAATGTGAGAGCTGTTTGTTTAATAGTCAGCACTAGGGCAGGGCACAGTAGGCACTGGGTAAATACTTGTTGAATGAACGAACGTATGTATTTGGTGGGTGGGTGAGTGGGTGGATGGATGAGTTGATAAATGGATGGATGGGTGAATGGGTGG";
        let mut hifi_cfg = Config::from_preset(WorkflowPreset::Hifi);
        hifi_cfg.compat = COMPAT_OFF;
        hifi_cfg.freq = 0.25; // POA `2 / 20 = 0.10 < 0.25` will FAIL `passes_local_sv_vd_af_gate`!

        let del_off = (45_506_746 - CHR21_4550_START1.0 + 1) as usize;
        let mut mut_44d_seq = Vec::new();
        mut_44d_seq.extend_from_slice(&CHR21_4550_REF[..del_off]);
        mut_44d_seq.extend_from_slice(&CHR21_4550_REF[del_off + 44..]);
        let mut_44d_qual = vec![b'~'; mut_44d_seq.len()];
        let cig_44d = vec![
            (del_off as u32, CigarKind::Match),
            (44, CigarKind::Deletion),
            ((mut_44d_seq.len() - del_off) as u32, CigarKind::Match),
        ];

        let mut seam_poa_ctx =
            new_local_sv_context("chr21", CHR21_4550_START1, CHR21_4550_END1, &hifi_cfg).unwrap();
        for i in 0..2u32 {
            let rec = SamRecord {
                name: format!("seam_poa_mut_{i}").into_bytes(),
                flags: if i == 0 { 0 } else { 16 },
                reference_name: Some("chr21".to_string()),
                alignment_start: Some(CHR21_4550_START1),
                alignment_end: Some(CHR21_4550_END1),
                mapping_quality: Some(60),
                cigar: cig_44d.clone(),
                sequence: mut_44d_seq.clone(),
                quality_scores: mut_44d_qual.clone(),
                ..SamRecord::default()
            };
            observe_record_for_local_sv(&mut seam_poa_ctx, &rec, SampleColor::Tumor, &hifi_cfg);
        }
        for i in 0..18u32 {
            let rec = SamRecord {
                name: format!("seam_poa_wt_{i}").into_bytes(),
                flags: if i.is_multiple_of(2) { 0 } else { 16 },
                reference_name: Some("chr21".to_string()),
                alignment_start: Some(CHR21_4550_START1),
                alignment_end: Some(CHR21_4550_END1),
                mapping_quality: Some(60),
                cigar: vec![(CHR21_4550_REF.len() as u32, CigarKind::Match)],
                sequence: CHR21_4550_REF.to_vec(),
                quality_scores: vec![b'~'; CHR21_4550_REF.len()],
                ..SamRecord::default()
            };
            observe_record_for_local_sv(&mut seam_poa_ctx, &rec, SampleColor::Tumor, &hifi_cfg);
        }
        // Neighbor split sub-tile owns `45_506_750..=45_506_930` (`!owns_pos(45_506_746)`),
        // and holds a shifted inline `-44` at owned `45_506_752` (`VD = 1` < `poa_cnt = 2`).
        let mut seam_vd = VariationData::new();
        seam_vd.max_read_length = 15_000;
        seam_vd.owning_range = Some((Pos1(45_506_750), Pos1(45_506_930)));
        seam_vd.split_parent_start = Some(Pos1(45_506_000));
        seam_vd.ref_coverage.insert(45_506_746, 20);
        *get_variation(&mut seam_vd.non_insertion_variants, 45_506_752, "-44") =
            synthetic_ref_variation_from_count(1, &hifi_cfg);
        let mut ref_21 = make_in_memory_reference("chr21", CHR21_4550_START1, CHR21_4550_REF);
        let seam_sum = run_local_sv_single(
            &seam_poa_ctx,
            &mut seam_vd,
            &mut ref_21,
            "chr21",
            46_709_983,
            &hifi_cfg,
        )
        .unwrap();
        assert_eq!(seam_sum.events_planted_tumor, 0);
        assert!(
            seam_vd
                .non_insertion_variants
                .get(&45_506_752)
                .is_some_and(|vm| vm.map.contains_key("-44")),
            "failed-gate split-tile POA candidate must NOT delete owned inline variant (Tiled == Untiled)"
        );

        // --- 3. Somatic sub-`lofreq` normal-enriched SV with partial inline Tumor call plants Normal veto ---
        let mut som_cfg = compat_off_config();
        som_cfg.freq = 0.01;
        som_cfg.lofreq = 0.05;
        let mut ref_flt3 = make_in_memory_reference("chr13", FLT3_START1, FLT3_REF_SEQ);
        let flt3_region = Region {
            chr: "chr13".to_string(),
            start: FLT3_START1,
            end: FLT3_END1,
            gene: "FLT3".to_string(),
            amplicon: None,
        };
        let mut flt3_chr_lens = HashMap::new();
        flt3_chr_lens.insert("chr13".to_string(), 114_364_328usize);

        // Build partial inline `aligned1` with `VD = 3` (`< local Tumor VD = 4`) and `DP = 100`:
        let mk_wt_120 = |tag: &str, idx: usize| -> SamRecord {
            SamRecord {
                name: format!("{tag}_WT_PART_{idx}").into_bytes(),
                flags: if idx.is_multiple_of(2) { 99 } else { 147 },
                reference_name: Some("chr13".to_string()),
                alignment_start: Some(Pos1(28_034_080)),
                alignment_end: Some(Pos1(28_034_199)),
                mapping_quality: Some(60),
                cigar: vec![(120, CigarKind::Match)],
                sequence: FLT3_REF_SEQ[(28_034_080 - FLT3_START1.0) as usize
                    ..(28_034_080 - FLT3_START1.0) as usize + 120]
                    .to_vec(),
                quality_scores: vec![b'F'; 120],
                nm: Some(0),
                ..SamRecord::default()
            }
        };
        let mut partial_ctx =
            new_local_sv_context("chr13", FLT3_START1, FLT3_END1, &som_cfg).unwrap();
        for t in &SRR15006484_57BP_COHORT[..3] {
            observe_record_for_local_sv(
                &mut partial_ctx,
                &tuple_to_sam_record("chr13", t),
                SampleColor::Tumor,
                &som_cfg,
            );
        }
        for i in 0..97usize {
            observe_record_for_local_sv(
                &mut partial_ctx,
                &mk_wt_120("PRE", i),
                SampleColor::Tumor,
                &som_cfg,
            );
        }
        let mut partial_vd1 = VariationData::new();
        partial_vd1.max_read_length = 120;
        run_local_sv_single(
            &partial_ctx,
            &mut partial_vd1,
            &mut ref_flt3,
            "chr13",
            114_364_328,
            &som_cfg,
        )
        .unwrap();
        let mut partial_aligned1 =
            ToVarsBuilder::new(&ref_flt3, &flt3_region, &flt3_chr_lens, &som_cfg)
                .build_aligned_variants(&partial_vd1);

        // Now run somatic with `local Tumor = 4/100 (0.04)` (`> inline 3`, so `!tumor_already_covered`!)
        // and `local Normal = 4/100 (0.04 < lofreq 0.05, normal_af >= tumor_af)`:
        let mut som_ctx = new_local_sv_context("chr13", FLT3_START1, FLT3_END1, &som_cfg).unwrap();
        for t in &SRR15006484_57BP_COHORT[..4] {
            observe_record_for_local_sv(
                &mut som_ctx,
                &tuple_to_sam_record("chr13", t),
                SampleColor::Tumor,
                &som_cfg,
            );
            let mut nr = tuple_to_sam_record("chr13", t);
            nr.name = format!("NORM_PART_{}", t.qname).into_bytes();
            observe_record_for_local_sv(&mut som_ctx, &nr, SampleColor::Normal, &som_cfg);
        }
        for i in 0..96usize {
            observe_record_for_local_sv(
                &mut som_ctx,
                &mk_wt_120("T", i),
                SampleColor::Tumor,
                &som_cfg,
            );
            observe_record_for_local_sv(
                &mut som_ctx,
                &mk_wt_120("N", i),
                SampleColor::Normal,
                &som_cfg,
            );
        }
        let ref_sites1: rustc_hash::FxHashMap<i32, CompactRefSite> =
            rustc_hash::FxHashMap::default();
        let mut var_data2 = VariationData::new();
        var_data2.max_read_length = 120;
        let som_sum = run_local_sv_somatic(
            &som_ctx,
            &ref_sites1,
            &mut partial_aligned1,
            &mut var_data2,
            &mut ref_flt3,
            &flt3_region,
            &flt3_chr_lens,
            &som_cfg,
        )
        .unwrap();
        assert_eq!(
            som_sum.events_planted_normal, 1,
            "sub-lofreq normal-enriched SV MUST plant Normal veto when partial inline Tumor exists"
        );

        // --- 4. Fix A3: `AutoInlineScan` drops when shadowed; `LongReadPoaPinned` preserves `>= 50 bp`/`<INS>` & drops `< 50 bp`; `PlantOptions::is_somatic` ---
        let snv_pos = 45_506_746i32;
        let off_snv = (45_506_746 - CHR21_4550_START1.0) as usize;
        let ref_b = CHR21_4550_REF[off_snv];
        let del60_ev = AlignedSvEvent {
            pos: Pos1(snv_pos as u32),
            ref_allele: CHR21_4550_REF[off_snv..off_snv + 61].to_vec(),
            alt_allele: vec![ref_b],
            kind: SvEventKind::Deletion,
            sv_len: -60,
            score: 120,
            edit_distance: 60,
        };
        let del60_spec = resolve_plant_spec(&del60_ev, &mut ref_21, "chr21", 46_709_983, &cfg)
            .unwrap()
            .unwrap();
        let sym_ins_ev = AlignedSvEvent {
            pos: Pos1(del60_spec.target_pos as u32),
            ref_allele: vec![
                CHR21_4550_REF[(del60_spec.target_pos as u32 - CHR21_4550_START1.0) as usize],
            ],
            alt_allele: b"<INS>".to_vec(),
            kind: SvEventKind::Insertion,
            sv_len: 120,
            score: 120,
            edit_distance: 120,
        };
        let sym_ins_spec = resolve_plant_spec(&sym_ins_ev, &mut ref_21, "chr21", 46_709_983, &cfg)
            .unwrap()
            .unwrap();
        let ref_key_buf = [ref_b];
        let ref_key = std::str::from_utf8(&ref_key_buf).unwrap();
        let del44_ev = AlignedSvEvent {
            pos: Pos1(snv_pos as u32),
            ref_allele: CHR21_4550_REF[off_snv..off_snv + 45].to_vec(),
            alt_allele: vec![ref_b],
            kind: SvEventKind::Deletion,
            sv_len: -44,
            score: 100,
            edit_distance: 44,
        };
        let del44_spec = resolve_plant_spec(&del44_ev, &mut ref_21, "chr21", 46_709_983, &cfg)
            .unwrap()
            .unwrap();
        let seed_snv_at = |pos_i32: i32| -> VariationData {
            let rb = CHR21_4550_REF[(pos_i32 as u32 - CHR21_4550_START1.0) as usize];
            let rk_buf = [rb];
            let rk = std::str::from_utf8(&rk_buf).unwrap();
            let snv_alt = if rb == b'A' { "G" } else { "A" };
            let mut vd = VariationData::new();
            vd.ref_coverage.insert(pos_i32, 34);
            *get_variation(&mut vd.non_insertion_variants, pos_i32, rk) =
                synthetic_ref_variation_from_count(2, &cfg);
            *get_variation(&mut vd.non_insertion_variants, pos_i32, snv_alt) =
                synthetic_ref_variation_from_count(31, &cfg);
            vd
        };
        let mut alt15_accum = SampleAltAccum::default();
        for i in 0..15i32 {
            alt15_accum
                .variation
                .add_cnt(i % 2 == 1, 30, 38.0, 60, 0.0, cfg.base_qual);
            alt15_accum.mapped_alt_cnt += 1;
        }
        // (a) `AutoInlineScan` single-sample `!vcf_all_alleles`: returns `false` when shadowed (even for `>= 50 bp` / `<INS>`):
        let mut a3_auto_60_vd = seed_snv_at(del60_spec.target_pos);
        assert!(!plant_into_variation_data_ext(
            &mut a3_auto_60_vd,
            &del60_ev,
            &del60_spec,
            &alt15_accum,
            1,
            None,
            PlantOptions::from_mode(PlantMode::AutoInlineScan),
            None,
            &ref_21,
            "chr21",
            46_709_983,
            &cfg,
        ));
        assert!(
            !a3_auto_60_vd
                .non_insertion_variants
                .get(&del60_spec.target_pos)
                .unwrap()
                .map
                .contains_key(&del60_spec.desc_key),
            "AutoInlineScan single-sample !vcf_all_alleles must drop shadowed alleles"
        );
        let mut a3_auto_ins_vd = seed_snv_at(sym_ins_spec.target_pos);
        assert!(!plant_into_variation_data_ext(
            &mut a3_auto_ins_vd,
            &sym_ins_ev,
            &sym_ins_spec,
            &alt15_accum,
            1,
            None,
            PlantOptions::from_mode(PlantMode::AutoInlineScan),
            None,
            &ref_21,
            "chr21",
            46_709_983,
            &cfg,
        ));

        // (b) `LongReadPoaPinned` single-sample `!vcf_all_alleles`: preserves `>= 50 bp` (`-60`) and
        //     `<INS>` (`+<ins120>`) orthogonal-bucket SVs without mutating `ref_coverage`/`REF`,
        //     while dropping `< 50 bp` (`-44`) shadowed alleles:
        let mut a3_poa_60_vd = seed_snv_at(del60_spec.target_pos);
        assert!(plant_into_variation_data_ext(
            &mut a3_poa_60_vd,
            &del60_ev,
            &del60_spec,
            &alt15_accum,
            1,
            None,
            PlantOptions::from_mode(PlantMode::LongReadPoaPinned),
            None,
            &ref_21,
            "chr21",
            46_709_983,
            &cfg,
        ));
        assert_eq!(
            a3_poa_60_vd.ref_coverage.get(&del60_spec.target_pos),
            Some(&34)
        );
        assert_eq!(
            a3_poa_60_vd
                .non_insertion_variants
                .get(&del60_spec.target_pos)
                .unwrap()
                .map
                .get(&del60_spec.desc_key)
                .unwrap()
                .cnt,
            15
        );

        let mut a3_poa_ins_vd = seed_snv_at(sym_ins_spec.target_pos);
        assert!(plant_into_variation_data_ext(
            &mut a3_poa_ins_vd,
            &sym_ins_ev,
            &sym_ins_spec,
            &alt15_accum,
            1,
            None,
            PlantOptions::from_mode(PlantMode::LongReadPoaPinned),
            None,
            &ref_21,
            "chr21",
            46_709_983,
            &cfg,
        ));
        assert_eq!(
            a3_poa_ins_vd.ref_coverage.get(&sym_ins_spec.target_pos),
            Some(&34)
        );
        assert_eq!(
            a3_poa_ins_vd
                .insertion_variants
                .get(&sym_ins_spec.target_pos)
                .unwrap()
                .map
                .get(&sym_ins_spec.desc_key)
                .unwrap()
                .cnt,
            15
        );

        let mut a3_poa_44_vd = seed_snv_at(del44_spec.target_pos);
        assert!(!plant_into_variation_data_ext(
            &mut a3_poa_44_vd,
            &del44_ev,
            &del44_spec,
            &alt15_accum,
            1,
            None,
            PlantOptions::from_mode(PlantMode::LongReadPoaPinned),
            None,
            &ref_21,
            "chr21",
            46_709_983,
            &cfg,
        ));
        assert!(
            !a3_poa_44_vd
                .non_insertion_variants
                .get(&del44_spec.target_pos)
                .unwrap()
                .map
                .contains_key(&del44_spec.desc_key),
            "LongReadPoaPinned single-sample !vcf_all_alleles must still drop < 50 bp shadowed alleles"
        );

        // (c) Somatic `< 50 bp` (`-44`) with `config.bam == ""` (no `|`!) and `opts.is_somatic = true` MUST also plant:
        let mut a3_som_vd = seed_snv_at(del44_spec.target_pos);
        assert!(cfg.bam.is_empty());
        assert!(plant_into_variation_data_ext(
            &mut a3_som_vd,
            &del44_ev,
            &del44_spec,
            &alt15_accum,
            1,
            None,
            PlantOptions::from_mode(PlantMode::PinnedToSpec).with_somatic(true),
            None,
            &ref_21,
            "chr21",
            46_709_983,
            &cfg,
        ));
        assert_eq!(
            a3_som_vd
                .non_insertion_variants
                .get(&del44_spec.target_pos)
                .unwrap()
                .map
                .get(&del44_spec.desc_key)
                .unwrap()
                .cnt,
            15
        );

        // --- 5. `ref_adj_applied`, `Complex` net-ins in `non_insertion_variants`, and `qname_hash` dedup for `locus_tumor_alt` ---
        let mut dup_vd = VariationData::new();
        dup_vd.ref_coverage.insert(snv_pos, 100);
        *get_variation(&mut dup_vd.non_insertion_variants, snv_pos, ref_key) =
            synthetic_ref_variation_from_count(100, &cfg);
        let mut tracker = PlantPosTracker::default();
        let dup1_ev = AlignedSvEvent {
            pos: Pos1(snv_pos as u32),
            ref_allele: vec![ref_b],
            alt_allele: CHR21_4550_REF[off_snv..off_snv + 41].to_vec(),
            kind: SvEventKind::TandemDuplication,
            sv_len: 40,
            score: 90,
            edit_distance: 40,
        };
        let dup2_ev = AlignedSvEvent {
            pos: Pos1(snv_pos as u32),
            ref_allele: vec![ref_b],
            alt_allele: CHR21_4550_REF[off_snv..off_snv + 56].to_vec(),
            kind: SvEventKind::TandemDuplication,
            sv_len: 55,
            score: 110,
            edit_distance: 55,
        };
        let dup1_spec = resolve_plant_spec(&dup1_ev, &mut ref_21, "chr21", 46_709_983, &cfg)
            .unwrap()
            .unwrap();
        let dup2_spec = resolve_plant_spec(&dup2_ev, &mut ref_21, "chr21", 46_709_983, &cfg)
            .unwrap()
            .unwrap();
        assert_eq!(dup1_spec.target_pos, dup2_spec.target_pos);
        assert!(plant_into_variation_data_ext(
            &mut dup_vd,
            &dup1_ev,
            &dup1_spec,
            &alt15_accum,
            85,
            None,
            PlantOptions {
                mode: PlantMode::PinnedToSpec,
                is_somatic: false,
                wt_downsampled: false,
                tandem_dup_obs_factor: Some(0.30),
            },
            Some(&mut tracker),
            &ref_21,
            "chr21",
            46_709_983,
            &cfg,
        ));
        let ref_after_first = dup_vd
            .non_insertion_variants
            .get(&dup1_spec.target_pos)
            .unwrap()
            .map
            .get(ref_key)
            .unwrap()
            .cnt;
        assert!(plant_into_variation_data_ext(
            &mut dup_vd,
            &dup2_ev,
            &dup2_spec,
            &alt15_accum,
            70,
            None,
            PlantOptions {
                mode: PlantMode::PinnedToSpec,
                is_somatic: false,
                wt_downsampled: false,
                tandem_dup_obs_factor: Some(0.30),
            },
            Some(&mut tracker),
            &ref_21,
            "chr21",
            46_709_983,
            &cfg,
        ));
        let ref_after_second = dup_vd
            .non_insertion_variants
            .get(&dup1_spec.target_pos)
            .unwrap()
            .map
            .get(ref_key)
            .unwrap()
            .cnt;
        assert_eq!(
            ref_after_second, ref_after_first,
            "second tandem dup at same plant_pos must not shrink shared REF a second time"
        );

        // `find_poa_locus_matches_in_var_data` matches `Complex` net-insertion (`-4^<44bp>` = `+40 bp` net) in `non_insertion_variants`:
        let mut cpx_vd = VariationData::new();
        let cpx_desc = format!(
            "-4^{}",
            std::str::from_utf8(&CHR21_4550_REF[off_snv..off_snv + 44]).unwrap()
        );
        let mut cpx_var = synthetic_ref_variation_from_count(5, &cfg);
        cpx_var.hp1 = 5;
        *get_variation(&mut cpx_vd.non_insertion_variants, snv_pos, &cpx_desc) = cpx_var;
        let cpx_matches = find_poa_locus_matches_in_var_data(
            &cpx_vd,
            &dup1_ev,
            &dup1_spec,
            Some(Pos1(snv_pos as u32)),
            50,
        );
        assert_eq!(cpx_matches.len(), 1);
        assert!(!cpx_matches[0].is_insertion);
        assert_eq!(cpx_matches[0].desc, cpx_desc);

        // Compound nearby POA clusters (`+45 bp` INS at `+60` and `-35 bp` DEL at `+170`, `110 bp <= 150 bp` apart)
        // carried on the SAME `6` molecules alongside `6` WT reads (`12` total overlapping reads):
        // `qname_hash` dedup must yield `locus_tumor_alt = 6 -> tumor_ref_rd = 12 - 6 = 6` (not `12 - 12 = 0`)!
        let mut compound_cfg = Config::from_preset(WorkflowPreset::Hifi);
        compound_cfg.compat = COMPAT_OFF;
        let mut compound_ctx =
            new_local_sv_context("chr21", CHR21_4550_START1, CHR21_4550_END1, &compound_cfg)
                .unwrap();
        compound_ctx.long_read_collector = Some(
            LongReadSvCollector::new(
                "chr21",
                CHR21_4550_START1,
                CHR21_4550_END1,
                LongReadCollectorConfig {
                    flank_bp: 45,
                    ..DEFAULT_LONG_READ_COLLECTOR_CONFIG
                },
            )
            .unwrap(),
        );
        let ins_slice_45 = &CALR_REF_SEQ[20..65];
        let mut compound_seq = Vec::new();
        compound_seq.extend_from_slice(&CHR21_4550_REF[..60]);
        compound_seq.extend_from_slice(ins_slice_45);
        compound_seq.extend_from_slice(&CHR21_4550_REF[60..170]);
        compound_seq.extend_from_slice(&CHR21_4550_REF[205..]);
        let compound_cig = vec![
            (60, CigarKind::Match),
            (45, CigarKind::Insertion),
            (110, CigarKind::Match),
            (35, CigarKind::Deletion),
            ((CHR21_4550_REF.len() - 205) as u32, CigarKind::Match),
        ];
        for i in 0..6u32 {
            let rec = SamRecord {
                name: format!("compound_mol_{i}").into_bytes(),
                flags: if i.is_multiple_of(2) { 0 } else { 16 },
                reference_name: Some("chr21".to_string()),
                alignment_start: Some(CHR21_4550_START1),
                alignment_end: Some(CHR21_4550_END1),
                mapping_quality: Some(60),
                cigar: compound_cig.clone(),
                sequence: compound_seq.clone(),
                quality_scores: vec![b'~'; compound_seq.len()],
                ..SamRecord::default()
            };
            observe_record_for_local_sv(&mut compound_ctx, &rec, SampleColor::Tumor, &compound_cfg);
        }
        for i in 0..6u32 {
            let rec = SamRecord {
                name: format!("compound_wt_{i}").into_bytes(),
                flags: if i.is_multiple_of(2) { 0 } else { 16 },
                reference_name: Some("chr21".to_string()),
                alignment_start: Some(CHR21_4550_START1),
                alignment_end: Some(CHR21_4550_END1),
                mapping_quality: Some(60),
                cigar: vec![(CHR21_4550_REF.len() as u32, CigarKind::Match)],
                sequence: CHR21_4550_REF.to_vec(),
                quality_scores: vec![b'~'; CHR21_4550_REF.len()],
                ..SamRecord::default()
            };
            observe_record_for_local_sv(&mut compound_ctx, &rec, SampleColor::Tumor, &compound_cfg);
        }
        let (_, compound_dedup) = discover_long_read_poa_candidates(
            &compound_ctx,
            &mut ref_21,
            "chr21",
            46_709_983,
            false,
            &compound_cfg,
        )
        .unwrap();
        assert_eq!(compound_dedup.len(), 2);
        for cand in compound_dedup.values() {
            assert_eq!(
                cand.support.ref_rd, 6,
                "shared molecules across nearby POA clusters must be deduplicated so ref_rd stays 6 (not 0)"
            );
        }
    }

    #[test]
    fn clean_long_reads_do_not_false_trigger_collector_eviction_while_real_evictions_do() {
        let mut lr_cfg = Config::from_preset(crate::config::WorkflowPreset::Hifi);
        lr_cfg.sv_mode = crate::config::SvMode::Local;
        let tel_clean = std::sync::Arc::new(SvCapTelemetry::default());
        let mut clean_ctx =
            new_local_sv_context("chr21", Pos1(45_500_000), Pos1(45_510_000), &lr_cfg)
                .unwrap()
                .with_sv_caps(Some(std::sync::Arc::clone(&tel_clean)));
        let mut lr_seq = Vec::with_capacity(MAX_READ_LEN_BP + CALR_REF_SEQ.len());
        while lr_seq.len() <= MAX_READ_LEN_BP {
            lr_seq.extend_from_slice(CALR_REF_SEQ);
        }
        let lr_len = lr_seq.len() as u32;
        for flags in [0u16, 0x0800u16] {
            let rec = SamRecord {
                name: format!("clean_lr_{flags}").into_bytes(),
                flags,
                reference_name: Some("chr21".to_string()),
                alignment_start: Some(Pos1(45_500_100)),
                alignment_end: Some(Pos1(45_500_100 + lr_len - 1)),
                mapping_quality: Some(60),
                cigar: vec![(lr_len, CigarKind::Match)],
                sequence: lr_seq.clone(),
                quality_scores: vec![b'F'; lr_seq.len()],
                ..SamRecord::default()
            };
            observe_record_for_local_sv(&mut clean_ctx, &rec, SampleColor::Tumor, &lr_cfg);
        }
        record_collector_caps_once(&clean_ctx);
        assert_eq!(
            tel_clean.count(SvCapCategory::SvCollectorOrSinkEvicted),
            0,
            "clean primary and supplementary long reads must never trigger SvCollectorOrSinkEvicted"
        );

        let tel_bad = std::sync::Arc::new(SvCapTelemetry::default());
        let mut bad_ctx =
            new_local_sv_context("chr21", Pos1(45_500_000), Pos1(45_510_000), &lr_cfg)
                .unwrap()
                .with_sv_caps(Some(std::sync::Arc::clone(&tel_bad)));
        let empty_rec = SamRecord {
            name: b"empty_seq_rec".to_vec(),
            flags: 0,
            reference_name: Some("chr21".to_string()),
            alignment_start: Some(Pos1(45_500_100)),
            alignment_end: Some(Pos1(45_500_199)),
            mapping_quality: Some(60),
            cigar: vec![(100, CigarKind::Match)],
            sequence: b"*".to_vec(),
            quality_scores: Vec::new(),
            ..SamRecord::default()
        };
        let _ = bad_ctx
            .collector
            .observe_sam_record(&empty_rec, SampleColor::Tumor);
        record_collector_caps_once(&bad_ctx);
        assert_eq!(
            tel_bad.count(SvCapCategory::SvCollectorOrSinkEvicted),
            1,
            "genuine empty SEQ=* rejection must trigger SvCollectorOrSinkEvicted"
        );
    }

    #[test]
    fn pr2b_step1b_orthogonal_sv_preserves_co_located_small_snv_dp_and_ref() {
        let ref_seq = b"ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT";
        let pos: i32 = 10;
        let reference = make_in_memory_reference("chr7", Pos1(1), ref_seq);
        let cfg = compat_off_config();
        let mut vd = VariationData::new();
        vd.ref_coverage.insert(pos, 8);
        let mut rv = Variation::new();
        rv.cnt = 5;
        rv.fwd = 2;
        rv.rev = 3;
        rv.hicnt = 5;
        vd.non_insertion_variants
            .get_or_put_with(pos, VariationMap::new)
            .map
            .insert("T".to_string(), rv);
        let mut snv = Variation::new();
        snv.cnt = 3;
        snv.fwd = 1;
        snv.rev = 2;
        snv.hicnt = 3;
        vd.non_insertion_variants
            .get_or_put_with(pos, VariationMap::new)
            .map
            .insert("C".to_string(), snv);

        let event = AlignedSvEvent {
            kind: SvEventKind::Deletion,
            pos: Pos1(9),
            ref_allele: ref_seq[8..69].to_vec(),
            alt_allele: vec![ref_seq[8]],
            sv_len: -60,
            edit_distance: 60,
            score: 120,
        };
        let spec = PlantSpec {
            target_pos: pos,
            is_insertion: false,
            desc_key: "-60".to_string(),
            sv_tag: "DEL",
            pre_anchored_dup: false,
        };
        let mut accum = SampleAltAccum::default();
        accum.variation.cnt = 8;
        accum.variation.fwd = 4;
        accum.variation.rev = 4;
        accum.variation.hicnt = 8;
        accum.mapped_alt_cnt = 8;

        assert!(plant_into_variation_data(
            &mut vd, &event, &spec, &accum, 2, &reference, "chr7", 1000, &cfg,
        ));
        assert_eq!(vd.ref_coverage.get(&pos).copied(), Some(8));
        let ref_after = &vd.non_insertion_variants.get(&pos).unwrap().map["T"];
        assert_eq!((ref_after.fwd, ref_after.rev), (2, 3));
        assert!(vd
            .non_insertion_variants
            .get(&pos)
            .unwrap()
            .map
            .contains_key("-60"));
        let sv = vd
            .non_insertion_variants
            .get(&pos)
            .unwrap()
            .sv
            .as_ref()
            .expect("orthogonal SV must populate vm.sv so symbolic <DEL> is not dropped");
        assert_eq!(sv.splits, 8);
        assert_eq!(sv.r#type, "DEL");

        // Second check: a weaker symbolic `<DEL>` shadowed by a higher-VD small SNV
        // (`snv.cnt = 20 > alt_cnt = 3`) must leave `vm.sv == None` and preserve `ref_coverage`/`REF`.
        let mut vd_shadow = VariationData::new();
        vd_shadow.ref_coverage.insert(pos, 25);
        let mut rv2 = Variation::new();
        rv2.cnt = 5;
        rv2.fwd = 2;
        rv2.rev = 3;
        rv2.hicnt = 5;
        vd_shadow
            .non_insertion_variants
            .get_or_put_with(pos, VariationMap::new)
            .map
            .insert("T".to_string(), rv2);
        let mut snv2 = Variation::new();
        snv2.cnt = 20;
        snv2.fwd = 10;
        snv2.rev = 10;
        snv2.hicnt = 20;
        vd_shadow
            .non_insertion_variants
            .get_or_put_with(pos, VariationMap::new)
            .map
            .insert("C".to_string(), snv2);

        let sym_ev = AlignedSvEvent {
            kind: SvEventKind::Deletion,
            pos: Pos1(9),
            ref_allele: ref_seq[8..69].to_vec(),
            alt_allele: vec![ref_seq[8]],
            sv_len: -1017,
            edit_distance: 1017,
            score: 120,
        };
        let sym_spec = PlantSpec {
            target_pos: pos,
            is_insertion: false,
            desc_key: "<del1017>".to_string(),
            sv_tag: "DEL",
            pre_anchored_dup: false,
        };
        let mut sym_accum = SampleAltAccum::default();
        sym_accum.variation.cnt = 3;
        sym_accum.variation.fwd = 2;
        sym_accum.variation.rev = 1;
        sym_accum.variation.hicnt = 3;
        sym_accum.mapped_alt_cnt = 3;

        assert!(!plant_into_variation_data(
            &mut vd_shadow,
            &sym_ev,
            &sym_spec,
            &sym_accum,
            2,
            &reference,
            "chr7",
            1000,
            &cfg,
        ));
        assert_eq!(vd_shadow.ref_coverage.get(&pos).copied(), Some(25));
        assert!(vd_shadow
            .non_insertion_variants
            .get(&pos)
            .unwrap()
            .sv
            .is_none());

        let mut cfg_all = cfg.clone();
        cfg_all.vcf_all_alleles = true;
        assert!(plant_into_variation_data(
            &mut vd_shadow,
            &sym_ev,
            &sym_spec,
            &sym_accum,
            2,
            &reference,
            "chr7",
            1000,
            &cfg_all,
        ));
        assert_eq!(vd_shadow.ref_coverage.get(&pos).copied(), Some(25));
        let ref_after2 = &vd_shadow.non_insertion_variants.get(&pos).unwrap().map["T"];
        assert_eq!((ref_after2.fwd, ref_after2.rev), (2, 3));
        assert!(vd_shadow
            .non_insertion_variants
            .get(&pos)
            .unwrap()
            .sv
            .is_none());
    }

    #[test]
    fn pr2b_step1c_near_shift_inline_dedup_and_same_pos_symbolic_dedup() {
        let mut ref_seq = b"ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT".to_vec();
        let ins_payload = b"GGGGCGGCTGGCCGGGCGGGGGGCGGGGCGGCTGGCCGGGCGGGGGGCGG";
        ref_seq.extend_from_slice(b"AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA");
        let reference = make_in_memory_reference("chr19", Pos1(1), &ref_seq);
        let cfg = compat_off_config();
        let mut vd = VariationData::new();
        let mut iv = Variation::new();
        iv.cnt = 12;
        vd.insertion_variants
            .get_or_put_with(26, VariationMap::new)
            .map
            .insert(format!("+{}", String::from_utf8_lossy(ins_payload)), iv);

        let mut alt = vec![ref_seq[41]];
        alt.extend_from_slice(&ins_payload[1..]);
        alt.push(ins_payload[0]);
        let ev = AlignedSvEvent {
            kind: SvEventKind::Insertion,
            pos: Pos1(42),
            ref_allele: vec![ref_seq[41]],
            alt_allele: alt,
            sv_len: 50,
            edit_distance: 50,
            score: 100,
        };
        let spec = PlantSpec {
            target_pos: 42,
            is_insertion: true,
            desc_key: "+<ins50>".replace("<ins50>", "GGGGCGG"),
            sv_tag: "INS",
            pre_anchored_dup: false,
        };
        let hit = find_existing_inline_match(&vd, &ev, &spec, &reference, "chr19", 200, &cfg, true);
        assert_eq!(hit.map(|(p, ins, _, c)| (p, ins, c)), Some((26, true, 12)));
        assert!(
            find_existing_inline_match(&vd, &ev, &spec, &reference, "chr19", 200, &cfg, false)
                .is_none(),
            "allow_near_shift=false must match exact canonical events only"
        );

        let mk_cand = |len: i32, vd_cnt: u32| -> (DiscoveredCandidate, PlantSpec) {
            let mut c = DiscoveredCandidate {
                event: AlignedSvEvent {
                    kind: SvEventKind::TandemDuplication,
                    pos: Pos1(100),
                    ref_allele: vec![b'A'],
                    alt_allele: b"<DUP>".to_vec(),
                    sv_len: len,
                    edit_distance: len as u32,
                    score: len,
                },
                support: HaplotypeSupport {
                    alt_vd: vd_cnt,
                    ..HaplotypeSupport::default()
                },
                tumor_accum: SampleAltAccum::default(),
                normal_accum: SampleAltAccum::default(),
                tumor_ref_var: Variation::new(),
                normal_ref_var: Variation::new(),
                tumor_sv_seen: 0,
                tumor_sv_retained: 0,
                normal_sv_seen: 0,
                normal_sv_retained: 0,
                wt_downsampled: false,
                from_long_read_poa: false,
                poa_cluster_anchor_pos: None,
                poa_ref_window: None,
            };
            c.tumor_accum.variation.cnt = vd_cnt as i32;
            (
                c,
                PlantSpec {
                    target_pos: 100,
                    is_insertion: true,
                    desc_key: format!("+<dup{len}>"),
                    sv_tag: "DUP",
                    pre_anchored_dup: false,
                },
            )
        };
        let ded =
            dedup_symbolic_same_pos_candidates(vec![mk_cand(1239, 3), mk_cand(1240, 4)], None);
        assert_eq!(ded.len(), 1);
        assert_eq!(ded[0].0.event.sv_len, 1240);
    }

    #[test]
    fn pr2b_step2a_2b_homopolymer_span_and_mapq_gate() {
        // Pre-existing 18-A reference homopolymer (`ref_hp_run >= 12`):
        let mut ref_hp = b"GCTCGCTG".to_vec();
        ref_hp.extend(std::iter::repeat_n(b'A', 18));
        ref_hp.extend_from_slice(b"TCGATCGA");
        let mut alt_61a = vec![b'A'];
        alt_61a.extend(std::iter::repeat_n(b'A', 61));
        let ev_hp = AlignedSvEvent {
            kind: SvEventKind::Insertion,
            pos: Pos1(9),
            ref_allele: vec![b'A'],
            alt_allele: alt_61a,
            sv_len: 61,
            edit_distance: 61,
            score: 120,
        };
        let unspanned = b"GCTCGCTGAAAAAAAAAAAAAAAAAAAAAAAAAAA";
        let mut spanned = b"GCTCGCTG".to_vec();
        spanned.extend(std::iter::repeat_n(b'A', 79));
        spanned.extend_from_slice(b"TCGATCGA");
        assert!(is_unspanned_ref_homopolymer_expansion(
            &ev_hp,
            &ref_hp,
            Pos1(1),
            [unspanned.as_slice(), spanned.as_slice()],
        ));
        assert!(!is_unspanned_ref_homopolymer_expansion(
            &ev_hp,
            &ref_hp,
            Pos1(1),
            [spanned.as_slice(), spanned.as_slice()],
        ));
        // `ref_hp_run == 0` (like `SV_169`) is never rejected:
        let no_hp_ref = b"GCTAGCTACGATCGATCGATCGATCGATCGATCGA";
        assert!(!is_unspanned_ref_homopolymer_expansion(
            &ev_hp,
            no_hp_ref,
            Pos1(1),
            [unspanned.as_slice()],
        ));
        // Partial deletion contraction (`ref_hp_run = 40, net_delta = 30 -> target_run = 10`)
        // must reject a random 1-bp `A` flanked by non-`A` bases, and accept a spanned `10-A` read:
        let mut ref_hp40 = b"GCTCGCTG".to_vec();
        ref_hp40.extend(std::iter::repeat_n(b'A', 40));
        ref_hp40.extend_from_slice(b"TCGATCGA");
        let ev_del30 = AlignedSvEvent {
            kind: SvEventKind::Deletion,
            pos: Pos1(9),
            ref_allele: ref_hp40[8..39].to_vec(),
            alt_allele: vec![b'A'],
            sv_len: -30,
            edit_distance: 30,
            score: 120,
        };
        let random_1a = b"CTGACGATCATGCA";
        let mut spanned_10a = b"GCTCGCTG".to_vec();
        spanned_10a.extend(std::iter::repeat_n(b'A', 10));
        spanned_10a.extend_from_slice(b"TCGATCGA");
        assert!(is_unspanned_ref_homopolymer_expansion(
            &ev_del30,
            &ref_hp40,
            Pos1(1),
            [random_1a.as_slice(), random_1a.as_slice()],
        ));
        assert!(!is_unspanned_ref_homopolymer_expansion(
            &ev_del30,
            &ref_hp40,
            Pos1(1),
            [spanned_10a.as_slice(), spanned_10a.as_slice()],
        ));
        // Complete deletion (`ref_hp_run = 35, net_delta = 35 -> target_run = 0`) accepts `>= 2`
        // reads spanning the concatenated `left_flank + right_flank` junction and rejects unspanned:
        let mut ref_hp35 = b"GCTCGCTG".to_vec();
        ref_hp35.extend(std::iter::repeat_n(b'A', 35));
        ref_hp35.extend_from_slice(b"TCGATCGA");
        let ev_del35 = AlignedSvEvent {
            kind: SvEventKind::Deletion,
            pos: Pos1(8),
            ref_allele: ref_hp35[7..43].to_vec(),
            alt_allele: vec![b'G'],
            sv_len: -35,
            edit_distance: 35,
            score: 120,
        };
        let del_junc_read = b"GCTCGCTGTCGATCGA";
        assert!(is_unspanned_ref_homopolymer_expansion(
            &ev_del35,
            &ref_hp35,
            Pos1(1),
            [unspanned.as_slice(), del_junc_read.as_slice()],
        ));
        assert!(!is_unspanned_ref_homopolymer_expansion(
            &ev_del35,
            &ref_hp35,
            Pos1(1),
            [del_junc_read.as_slice(), del_junc_read.as_slice()],
        ));
        // Unset `map_qual` defaults to `SHORT_READ_DEFAULT_MIN_MEAN_MAPQ` (`20.0`), while
        // explicit `Some(10)` (e.g. long-read presets) is preserved:
        let mut cfg = Config::default();
        cfg.map_qual = None;
        cfg.out_mapq = 0.0;
        assert_eq!(effective_min_mapq(&cfg), SHORT_READ_DEFAULT_MIN_MEAN_MAPQ);
        cfg.map_qual = Some(10);
        assert_eq!(effective_min_mapq(&cfg), 10.0);
    }

    #[test]
    fn pr2b_round2_somatic_normal_stronger_same_pos_no_panic() {
        let ref_seq = b"ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT";
        let reference = make_in_memory_reference("chr1", Pos1(1), ref_seq);
        let config = Config::default();

        // 1. `plant_into_variation_data_ext` with `removed_same_pos_prior = 24 > alt_cnt = 5`
        // must not panic on `.clamp(0, ...)` and must keep `ref_coverage[pos] >= alt_cnt`.
        let mut vd = VariationData::new();
        vd.ref_coverage.insert(10, 40);
        let mut ref_v = Variation::new();
        ref_v.cnt = 35;
        ref_v.fwd = 18;
        ref_v.rev = 17;
        ref_v.hicnt = 35;
        vd.non_insertion_variants
            .get_or_put_with(10, VariationMap::new)
            .map
            .insert("G".to_string(), ref_v);

        let event = AlignedSvEvent {
            kind: SvEventKind::Deletion,
            pos: Pos1(9),
            ref_allele: ref_seq[8..69].to_vec(),
            alt_allele: vec![ref_seq[8]],
            sv_len: -60,
            edit_distance: 60,
            score: 120,
        };
        let spec = PlantSpec {
            target_pos: 10,
            is_insertion: false,
            desc_key: "-60".to_string(),
            sv_tag: "DEL",
            pre_anchored_dup: false,
        };
        let mut accum = SampleAltAccum::default();
        accum.variation.cnt = 5;
        accum.variation.fwd = 2;
        accum.variation.rev = 3;
        accum.variation.hicnt = 5;
        accum.mapped_alt_cnt = 5;
        accum.mapped_spans = vec![(1, 50, false); 5];
        accum.mapped_read_ids = (0u64..5)
            .map(|id| MappedAltReadId {
                qname_hash: id,
                pos: 1,
                end_pos: 50,
                flags: 0,
            })
            .collect();
        assert!(plant_into_variation_data_ext(
            &mut vd,
            &event,
            &spec,
            &accum,
            30,
            None,
            PlantOptions {
                mode: PlantMode::PinnedWithRemovedSamePosPrior(24),
                is_somatic: true,
                wt_downsampled: false,
                tandem_dup_obs_factor: None,
            },
            None,
            &reference,
            "chr1",
            ref_seq.len() as u32,
            &config,
        ));
        assert!(
            vd.ref_coverage.get(&10).copied().unwrap_or(0) >= 40,
            "ref_coverage must stay >= RD (35) + VD (5)"
        );

        // 2. `rekey_same_pos_variation` preserves a 24-read allele under `new_desc` without
        // altering `ref_coverage` or `REF`.
        let mut vd2 = VariationData::new();
        vd2.ref_coverage.insert(10, 50);
        let mut r2 = Variation::new();
        r2.cnt = 26;
        r2.fwd = 13;
        r2.rev = 13;
        r2.hicnt = 26;
        let mut strong = Variation::new();
        strong.cnt = 24;
        strong.fwd = 12;
        strong.rev = 12;
        strong.hicnt = 24;
        let map = vd2
            .non_insertion_variants
            .get_or_put_with(10, VariationMap::new);
        map.map.insert("G".to_string(), r2);
        map.map.insert("-58".to_string(), strong);

        assert!(rekey_same_pos_variation(
            &mut vd2, 10, false, "-58", false, "-60"
        ));
        assert_eq!(vd2.ref_coverage.get(&10).copied(), Some(50));
        assert_eq!(
            vd2.non_insertion_variants
                .get(&10)
                .and_then(|vm| vm.map.get("G"))
                .map(|v| v.cnt),
            Some(26)
        );
        assert!(vd2
            .non_insertion_variants
            .get(&10)
            .and_then(|vm| vm.map.get("-58"))
            .is_none());
        assert_eq!(
            vd2.non_insertion_variants
                .get(&10)
                .and_then(|vm| vm.map.get("-60"))
                .map(|v| v.cnt),
            Some(24)
        );
    }

    #[test]
    fn pr2b_round2f_unspanned_hp_competitor_suppresses_conflicting_chimeric_bridge() {
        let mk_alt = |alt_margin: i32| {
            Some((
                ReadHaplotypeScore {
                    ref_score: 80,
                    alt_score: 80 + alt_margin,
                    alt_margin,
                    class: ReadSupportClass::Alt,
                },
                false,
            ))
        };
        let count_alt = |scores: &[Option<(ReadHaplotypeScore, bool)>]| {
            scores
                .iter()
                .filter(|so| matches!(so, Some((sc, _)) if sc.class == ReadSupportClass::Alt))
                .count()
        };

        let mut alt_45a = vec![b'A'];
        alt_45a.extend(std::iter::repeat_n(b'A', 45));
        let hp_ev = AlignedSvEvent {
            kind: SvEventKind::Insertion,
            pos: Pos1(9),
            ref_allele: vec![b'A'],
            alt_allele: alt_45a.clone(),
            sv_len: 45,
            edit_distance: 45,
            score: 100,
        };
        let bridge_ref = vec![b'G'; 626];
        let bridge_alt = vec![b'A'; 40];
        let bridge_ev = AlignedSvEvent {
            kind: SvEventKind::Complex,
            pos: Pos1(9),
            ref_allele: bridge_ref.clone(),
            alt_allele: bridge_alt.clone(),
            sv_len: -586,
            edit_distance: 626,
            score: 100,
        };

        // Case 1: pre-competition `suppress_emit = true` stays suppressed and starves the
        // conflicting chimeric bridge to 0 Alt reads on 6 tied reads via `Reverse(edit_distance)`.
        let mut c1 = vec![
            ScoredWindowCandidate {
                key: (Pos1(9), vec![b'A'], alt_45a.clone()),
                event: hp_ev.clone(),
                contig_min_support: 2,
                suppress_emit: true,
                support: HaplotypeSupport::default(),
                read_scores: vec![mk_alt(20); 6],
                recount_indices: Vec::new(),
                hp_ref: None,
            },
            ScoredWindowCandidate {
                key: (Pos1(9), bridge_ref.clone(), bridge_alt.clone()),
                event: bridge_ev.clone(),
                contig_min_support: 2,
                suppress_emit: false,
                support: HaplotypeSupport::default(),
                read_scores: vec![mk_alt(20); 6],
                recount_indices: Vec::new(),
                hp_ref: None,
            },
        ];
        let claimed1 = compete_window_scored_reads(&mut c1, 6, 12);
        assert!(claimed1.iter().all(|&c| c));
        assert!(c1[0].suppress_emit);
        assert_eq!(count_alt(&c1[0].read_scores), 6);
        assert_eq!(count_alt(&c1[1].read_scores), 0);

        // Case 2: anchored deletion with higher `alt_margin` on reads `2..6` retains those
        // 4 reads while the suppressed HP competitor keeps only tied reads `0..2`.
        let mut c2 = vec![
            ScoredWindowCandidate {
                key: (Pos1(9), vec![b'A'], alt_45a.clone()),
                event: hp_ev.clone(),
                contig_min_support: 2,
                suppress_emit: true,
                support: HaplotypeSupport::default(),
                read_scores: vec![mk_alt(20); 6],
                recount_indices: Vec::new(),
                hp_ref: None,
            },
            ScoredWindowCandidate {
                key: (Pos1(9), bridge_ref.clone(), bridge_alt.clone()),
                event: bridge_ev.clone(),
                contig_min_support: 2,
                suppress_emit: false,
                support: HaplotypeSupport::default(),
                read_scores: vec![
                    mk_alt(20),
                    mk_alt(20),
                    mk_alt(40),
                    mk_alt(40),
                    mk_alt(40),
                    mk_alt(40),
                ],
                recount_indices: Vec::new(),
                hp_ref: None,
            },
        ];
        let _ = compete_window_scored_reads(&mut c2, 6, 12);
        assert!(c2[0].suppress_emit);
        assert_eq!(count_alt(&c2[0].read_scores), 2);
        assert_eq!(count_alt(&c2[1].read_scores), 4);
        assert!(c2[1].read_scores[..2].iter().all(Option::is_none));
        assert!(c2[1].read_scores[2..].iter().all(Option::is_some));

        // Case 3: post-competition `is_unspanned_hp_for_scores` suppresses an HP expansion after
        // a higher-margin conflicting candidate steals its 2 bilaterally-flanked spanning reads.
        let mut ref_hp = b"GCTCGCTG".to_vec();
        ref_hp.extend(std::iter::repeat_n(b'A', 18));
        ref_hp.extend_from_slice(b"TCGATCGA");
        let mut alt_61a = vec![b'A'];
        alt_61a.extend(std::iter::repeat_n(b'A', 61));
        let ev_hp61 = AlignedSvEvent {
            kind: SvEventKind::Insertion,
            pos: Pos1(9),
            ref_allele: vec![b'A'],
            alt_allele: alt_61a.clone(),
            sv_len: 61,
            edit_distance: 61,
            score: 120,
        };
        let mut spanned = b"GCTCGCTG".to_vec();
        spanned.extend(std::iter::repeat_n(b'A', 79));
        spanned.extend_from_slice(b"TCGATCGA");
        let unspanned = b"GCTCGCTGAAAAAAAAAAAAAAAAAAAAAA".to_vec();

        let cfg = compat_off_config();
        let mut ctx = new_local_sv_context("chr1", Pos1(1), Pos1(200), &cfg).unwrap();
        for i in 0..6usize {
            let seq = if i < 2 { &spanned } else { &unspanned };
            let rec = SamRecord {
                name: format!("hp_read_{i}").into_bytes(),
                flags: 0,
                reference_name: Some("chr1".to_string()),
                alignment_start: Some(Pos1(1)),
                alignment_end: Some(Pos1(8)),
                mapping_quality: Some(60),
                cigar: vec![
                    (8, CigarKind::Match),
                    ((seq.len() - 8) as u32, CigarKind::SoftClip),
                ],
                sequence: seq.clone(),
                quality_scores: vec![b'I'; seq.len()],
                mate_reference_name: Some("=".to_string()),
                mate_alignment_start: Some(Pos1(1)),
                mq: Some(60),
                nm: Some(0),
                ..SamRecord::default()
            };
            observe_record_for_local_sv(&mut ctx, &rec, SampleColor::Tumor, &cfg);
        }
        let win = ctx.collector.windows().values().next().unwrap();
        let active_ordered = win.ordered_reads();
        assert_eq!(active_ordered.len(), 6);
        let competitor_scores: Vec<_> = active_ordered
            .iter()
            .map(|r| if r.seq().len() > 50 { mk_alt(40) } else { None })
            .collect();
        let mut c3 = vec![
            ScoredWindowCandidate {
                key: (Pos1(9), vec![b'A'], alt_61a),
                event: ev_hp61.clone(),
                contig_min_support: 2,
                suppress_emit: false,
                support: HaplotypeSupport::default(),
                read_scores: vec![mk_alt(20); 6],
                recount_indices: Vec::new(),
                hp_ref: Some((ref_hp.clone(), Pos1(1))),
            },
            ScoredWindowCandidate {
                key: (Pos1(9), bridge_ref, bridge_alt),
                event: bridge_ev,
                contig_min_support: 2,
                suppress_emit: false,
                support: HaplotypeSupport::default(),
                read_scores: competitor_scores,
                recount_indices: Vec::new(),
                hp_ref: None,
            },
        ];
        assert!(!is_unspanned_hp_for_scores(
            &ev_hp61,
            &ref_hp,
            Pos1(1),
            &active_ordered,
            &c3[0].read_scores,
        ));
        let _ = compete_window_scored_reads(&mut c3, active_ordered.len(), 12);
        assert!(is_unspanned_hp_for_scores(
            &ev_hp61,
            &ref_hp,
            Pos1(1),
            &active_ordered,
            &c3[0].read_scores,
        ));
    }

    #[test]
    fn pr4_unilateral_hp_slippage_filter_pileup_rd_and_fallback() {
        assert_eq!(max_acgt_homopolymer_run(b"ACGTTTTTTTGG"), 7);
        assert_eq!(max_acgt_homopolymer_run(b"AAAAANAAAAA"), 5);

        let cfg = Config {
            compat: COMPAT_OFF,
            ..Config::default()
        };
        // Flanking poly-T length = 10 (`>= UNILAT_HP_HARD_RUN_BP = 10`) and length = 8 (`>= 8`),
        // embedded in a non-homopolymer alternating ACGT background.
        let mut ref_hp10: Vec<u8> = b"ACGT".iter().copied().cycle().take(120).collect();
        ref_hp10[59] = b'G';
        ref_hp10[60..70].fill(b'T');
        let mut ref_obj10 = make_in_memory_reference("chr1", Pos1(1), &ref_hp10);

        let mut ref_hp8: Vec<u8> = b"ACGT".iter().copied().cycle().take(120).collect();
        ref_hp8[59] = b'G';
        ref_hp8[60..68].fill(b'T');
        let mut ref_obj8 = make_in_memory_reference("chr1", Pos1(1), &ref_hp8);

        let mk_cand = |from_poa: bool,
                       alt_fwd: i32,
                       alt_rev: i32,
                       mapped_alt: i32,
                       sref_fwd: i32,
                       sref_rev: i32| {
            let mut var = Variation::new();
            var.fwd = alt_fwd;
            var.rev = alt_rev;
            var.cnt = alt_fwd + alt_rev;
            let mut ref_var = Variation::new();
            ref_var.fwd = sref_fwd;
            ref_var.rev = sref_rev;
            ref_var.cnt = sref_fwd + sref_rev;
            DiscoveredCandidate {
                event: AlignedSvEvent {
                    pos: Pos1(60),
                    ref_allele: b"G".to_vec(),
                    alt_allele: b"GAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA".to_vec(),
                    kind: SvEventKind::Insertion,
                    sv_len: 50,
                    edit_distance: 50,
                    score: 100,
                },
                support: HaplotypeSupport::default(),
                tumor_accum: SampleAltAccum {
                    variation: var,
                    mapped_alt_cnt: mapped_alt,
                    ..SampleAltAccum::default()
                },
                normal_accum: SampleAltAccum::default(),
                tumor_ref_var: ref_var,
                normal_ref_var: Variation::new(),
                tumor_sv_seen: 0,
                tumor_sv_retained: 0,
                normal_sv_seen: 0,
                normal_sv_retained: 0,
                wt_downsampled: false,
                from_long_read_poa: from_poa,
                poa_cluster_anchor_pos: None,
                poa_ref_window: None,
            }
        };

        // 1. Pileup `RD` override: `scored_ref_var` has opp_ref = 0, but pileup has `(10, 10)`.
        let mut vd = VariationData::new();
        let rv = get_variation(&mut vd.non_insertion_variants, 60, "G");
        rv.cnt = 20;
        rv.fwd = 10;
        rv.rev = 10;
        assert_eq!(
            lookup_pileup_ref_fwd_rev(&vd, 60, &ref_obj10, "chr1"),
            Some((10, 10))
        );
        let c_unilat = mk_cand(false, 6, 0, 2, 0, 0);
        assert!(is_unilateral_homopolymer_slippage_fp(
            &c_unilat,
            &c_unilat.tumor_accum,
            &c_unilat.tumor_ref_var,
            lookup_pileup_ref_fwd_rev(&vd, 60, &ref_obj10, "chr1"),
            &mut ref_obj10,
            "chr1",
            120,
            &cfg,
        )
        .unwrap());

        // 2. Fallback to `scored_ref_var` when pileup ref is `None`.
        let c_fb = mk_cand(false, 6, 0, 0, 5, 5);
        assert!(is_unilateral_homopolymer_slippage_fp(
            &c_fb,
            &c_fb.tumor_accum,
            &c_fb.tumor_ref_var,
            None,
            &mut ref_obj10,
            "chr1",
            120,
            &cfg,
        )
        .unwrap());

        // 3. `hp == 8`: Fisher `p < 0.01` rejects; `p >= 0.01` keeps.
        let c_hp8_sig = mk_cand(false, 10, 0, 0, 10, 15);
        assert!(is_unilateral_homopolymer_slippage_fp(
            &c_hp8_sig,
            &c_hp8_sig.tumor_accum,
            &c_hp8_sig.tumor_ref_var,
            None,
            &mut ref_obj8,
            "chr1",
            120,
            &cfg,
        )
        .unwrap());
        let c_hp8_ns = mk_cand(false, 3, 0, 0, 3, 3);
        assert!(!is_unilateral_homopolymer_slippage_fp(
            &c_hp8_ns,
            &c_hp8_ns.tumor_accum,
            &c_hp8_ns.tumor_ref_var,
            None,
            &mut ref_obj8,
            "chr1",
            120,
            &cfg,
        )
        .unwrap());

        // 4. Bilateral alt and `from_long_read_poa` bypass filter unconditionally.
        let c_bilat = mk_cand(false, 5, 1, 0, 10, 10);
        assert!(!is_unilateral_homopolymer_slippage_fp(
            &c_bilat,
            &c_bilat.tumor_accum,
            &c_bilat.tumor_ref_var,
            Some((10, 10)),
            &mut ref_obj10,
            "chr1",
            120,
            &cfg,
        )
        .unwrap());
        let c_poa = mk_cand(true, 6, 0, 0, 10, 10);
        assert!(!is_unilateral_homopolymer_slippage_fp(
            &c_poa,
            &c_poa.tumor_accum,
            &c_poa.tumor_ref_var,
            Some((10, 10)),
            &mut ref_obj10,
            "chr1",
            120,
            &cfg,
        )
        .unwrap());

        // 5. `lookup_somatic_tumor_ref_fwd_rev` checks `ref_sites1` first, then `aligned1`,
        //    and ignores `pos_coverage` so it never fabricates reverse-strand ref counts.
        let mut ref_sites1 = rustc_hash::FxHashMap::default();
        let mut site_var = Variation::new();
        site_var.cnt = 12;
        site_var.fwd = 7;
        site_var.rev = 5;
        ref_sites1.insert(
            60,
            CompactRefSite {
                total_cov: 12,
                duprate: 0.0,
                cnt: site_var,
            },
        );
        let mut aligned1: JavaHashMap<i32, Vars> = JavaHashMap::new();
        assert_eq!(
            lookup_somatic_tumor_ref_fwd_rev(60, &ref_sites1, &aligned1),
            Some((7, 5))
        );
        let mut vs = Vars::default();
        vs.ref_variant = Some(Variant {
            ref_fwd_cov: 4,
            ref_rev_cov: 9,
            pos_coverage: 13,
            ..Variant::default()
        });
        aligned1.insert(61, vs);
        assert_eq!(
            lookup_somatic_tumor_ref_fwd_rev(61, &ref_sites1, &aligned1),
            Some((4, 9))
        );
        let mut vs_skew = Vars::default();
        vs_skew.ref_variant = Some(Variant {
            ref_fwd_cov: 2,
            ref_rev_cov: 2,
            pos_coverage: 20,
            ..Variant::default()
        });
        aligned1.insert(62, vs_skew);
        assert_eq!(
            lookup_somatic_tumor_ref_fwd_rev(62, &ref_sites1, &aligned1),
            Some((2, 2))
        );
        let mut vs_zero = Vars::default();
        vs_zero.ref_variant = Some(Variant {
            ref_fwd_cov: 0,
            ref_rev_cov: 0,
            pos_coverage: 20,
            ..Variant::default()
        });
        aligned1.insert(63, vs_zero);
        assert_eq!(
            lookup_somatic_tumor_ref_fwd_rev(63, &ref_sites1, &aligned1),
            None
        );

        // 6. Raw pileup `(10, 10)` is not distorted by `mapped_alt_cnt = 9` on the `hp == 8` tier.
        let c_hp8_raw = mk_cand(false, 4, 0, 9, 0, 0);
        assert!(!is_unilateral_homopolymer_slippage_fp(
            &c_hp8_raw,
            &c_hp8_raw.tumor_accum,
            &c_hp8_raw.tumor_ref_var,
            Some((10, 10)),
            &mut ref_obj8,
            "chr1",
            120,
            &cfg,
        )
        .unwrap());

        // 7. Large `<DEL>` loads left & right `<= 20 bp` flanks independently without inspecting interior.
        let mut ref_del_int: Vec<u8> = b"ACGT".iter().copied().cycle().take(120).collect();
        ref_del_int[65..77].fill(b'T');
        let mut ref_obj_del_int = make_in_memory_reference("chr1", Pos1(1), &ref_del_int);
        let mut c_del_int = mk_cand(false, 6, 0, 0, 10, 10);
        c_del_int.event.alt_allele = b"<DEL>".to_vec();
        c_del_int.event.kind = SvEventKind::Deletion;
        c_del_int.event.sv_len = -50;
        assert!(!is_unilateral_homopolymer_slippage_fp(
            &c_del_int,
            &c_del_int.tumor_accum,
            &c_del_int.tumor_ref_var,
            Some((10, 10)),
            &mut ref_obj_del_int,
            "chr1",
            120,
            &cfg,
        )
        .unwrap());
        let mut ref_del_lflank: Vec<u8> = b"ACGT".iter().copied().cycle().take(120).collect();
        ref_del_lflank[40..50].fill(b'T');
        let mut ref_obj_del_lf = make_in_memory_reference("chr1", Pos1(1), &ref_del_lflank);
        let mut c_del_huge = mk_cand(false, 6, 0, 0, 10, 10);
        c_del_huge.event.alt_allele = b"<DEL>".to_vec();
        c_del_huge.event.kind = SvEventKind::Deletion;
        c_del_huge.event.sv_len = -10_000_000;
        assert!(is_unilateral_homopolymer_slippage_fp(
            &c_del_huge,
            &c_del_huge.tumor_accum,
            &c_del_huge.tumor_ref_var,
            Some((10, 10)),
            &mut ref_obj_del_lf,
            "chr1",
            120,
            &cfg,
        )
        .unwrap());
    }

    #[test]
    fn pr4_long_read_preset_routes_short_tail_to_poa_only() {
        use crate::config::WorkflowPreset;

        for preset in [WorkflowPreset::Ont, WorkflowPreset::Hifi] {
            let mut lr_cfg = Config::from_preset(preset);
            lr_cfg.compat = COMPAT_OFF;
            lr_cfg.sv_mode = crate::config::SvMode::Local;
            let mut ctx =
                new_local_sv_context("chr13", FLT3_START1, FLT3_END1, &lr_cfg).expect("lr ctx");
            let short_rec = tuple_to_sam_record("chr13", &SRR15006484_57BP_COHORT[0]);
            let oea_rec = tuple_to_placed_oea_record("chr13", &SRR15006484_57BP_COHORT[0], false);
            observe_record_for_local_sv(&mut ctx, &short_rec, SampleColor::Tumor, &lr_cfg);
            observe_record_for_local_sv(&mut ctx, &oea_rec, SampleColor::Tumor, &lr_cfg);
            assert!(
                ctx.collector.windows().is_empty(),
                "{preset:?} must never populate short-read DBG collector windows"
            );
            assert_eq!(
                ctx.long_read_collector.as_ref().map(|c| c.span_count()),
                Some(1),
                "{preset:?} must route <= 4,096 bp primary mapped read to long_read_collector"
            );
        }

        // Weak POA candidate must NOT evict a stronger DBG candidate; disjoint hybrid
        // platform VD merges cleanly into the winning DBG candidate.
        let mk_cand = |vd: u32, tag: crate::hybrid::PlatformTag, dp: u32, from_poa: bool| {
            let mut pc = crate::hybrid::PlatformCounts::default();
            pc.vd[tag.idx()] = vd;
            pc.dp[tag.idx()] = dp;
            pc.alt_mq_sum[tag.idx()] = u64::from(vd) * 60;
            let mut acc = SampleAltAccum::default();
            acc.variation.cnt = i32::try_from(vd).unwrap();
            acc.plat_counts = Some(Box::new(pc));
            DiscoveredCandidate {
                event: AlignedSvEvent {
                    pos: Pos1(100),
                    ref_allele: b"ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTAC"
                        .to_vec(),
                    alt_allele: b"A".to_vec(),
                    kind: SvEventKind::Deletion,
                    sv_len: -61,
                    edit_distance: 61,
                    score: 120,
                },
                support: HaplotypeSupport {
                    alt_vd: vd,
                    ref_rd: dp.saturating_sub(vd),
                    alt_fwd: vd / 2,
                    alt_rev: vd - vd / 2,
                    normal_alt_vd: 0,
                    normal_ref_rd: 0,
                    mean_mapq: 60.0,
                    median_alt_margin: 20.0,
                    passes_margin_gate: true,
                },
                tumor_accum: acc,
                normal_accum: SampleAltAccum::default(),
                tumor_ref_var: Variation::new(),
                normal_ref_var: Variation::new(),
                tumor_sv_seen: u64::from(vd),
                tumor_sv_retained: vd as usize,
                normal_sv_seen: 0,
                normal_sv_retained: 0,
                wt_downsampled: false,
                from_long_read_poa: from_poa,
                poa_cluster_anchor_pos: from_poa.then_some(Pos1(100)),
                poa_ref_window: None,
            }
        };
        let dbg_cand = mk_cand(10, crate::hybrid::PlatformTag::Ilmn, 20, false);
        let poa_cand = mk_cand(4, crate::hybrid::PlatformTag::Hifi, 10, true);
        let key: CanonicalEventKey = (
            dbg_cand.event.pos,
            dbg_cand.event.ref_allele.clone(),
            dbg_cand.event.alt_allele.clone(),
        );
        let mut deduped = BTreeMap::new();
        deduped.insert(key.clone(), dbg_cand);
        let mut poa_deduped = BTreeMap::new();
        poa_deduped.insert(key.clone(), poa_cand);
        merge_poa_into_deduped(&mut deduped, poa_deduped, true, None);
        let winner = deduped.get(&key).expect("strong DBG winner preserved");
        assert!(
            !winner.from_long_read_poa,
            "weak POA must not evict strong DBG"
        );
        assert_eq!(winner.support.alt_vd, 14);
        assert_eq!(winner.tumor_accum.variation.cnt, 14);
        let wpc = winner.tumor_accum.plat_counts.as_deref().unwrap();
        assert_eq!(wpc.vd[crate::hybrid::PlatformTag::Ilmn.idx()], 10);
        assert_eq!(wpc.vd[crate::hybrid::PlatformTag::Hifi.idx()], 4);
    }

    #[test]
    fn dedup_paired_mates_in_read_scores_prevents_overlap_double_count_and_balances_strands() {
        let mk_read = |qname: &[u8], flags: u16, pos: u32, mapq: u8| -> CollectedSvRead {
            let mut col = LocalSvCollector::new(
                "chr21",
                Pos1(1),
                Pos1(5000),
                CollectorConfig {
                    allow_placed_oea: true,
                    ..CollectorConfig::default()
                },
            )
            .expect("collector");
            let seq = vec![b'A'; 100];
            let qual = vec![b'I'; 100];
            let cigar = if (flags & 0x0004) != 0 {
                vec![]
            } else {
                vec![(100u32, CigarKind::Match)]
            };
            let _ = col.observe_read(
                crate::sv_collect::BorrowedSvRead {
                    qname,
                    flags,
                    pos: Pos1(pos),
                    mapq,
                    mate_mapq: Some(60),
                    cigar: &cigar,
                    seq: &seq,
                    qual: QualSlice::Phred33(&qual),
                    sa_present: false,
                    inter_chrom_mate: false,
                    nm: Some(0),
                    color: SampleColor::Tumor,
                    platform: None,
                },
                None,
            );
            let retained = col
                .windows()
                .values()
                .flat_map(|w| w.sv_reads().chain(w.wt_reads()))
                .next()
                .expect("retained read")
                .clone();
            retained
        };
        let mk_score = |class: ReadSupportClass, margin: i32, used_rc: bool| {
            Some((
                ReadHaplotypeScore {
                    ref_score: 100,
                    alt_score: 100 + margin,
                    alt_margin: margin,
                    class,
                },
                used_rc,
            ))
        };

        // 1. (Alt, Alt) higher alt_margin wins; disagreeing (Alt, Ref) ranks by strength_margin
        //    so strong Ref (-45) beats noisy Alt (+14) while strong Alt (+50) beats weak Ref (-12),
        //    and tied |margin| prefers Alt (incl. placed OEA).
        let r1_hi = mk_read(b"pair_margin", 99, 100, 60);
        let r2_lo = mk_read(b"pair_margin", 147, 150, 60);
        let r1_alt = mk_read(b"pair_alt_ref", 99, 200, 60);
        let r2_ref = mk_read(b"pair_alt_ref", 147, 220, 60);
        let r1_noisy_alt = mk_read(b"pair_noisy_alt", 99, 240, 60);
        let r2_strong_ref = mk_read(b"pair_noisy_alt", 147, 250, 60);
        let r1_strong_alt = mk_read(b"pair_strong_alt", 99, 260, 60);
        let r2_weak_ref = mk_read(b"pair_strong_alt", 147, 270, 60);
        let r1_oea = mk_read(b"pair_oea", 0x0045, 300, 0);
        let r2_anc = mk_read(b"pair_oea", 147, 300, 60);
        // 2. (Ref, Ref) collapses to 1 Ref.
        let r1_rr = mk_read(b"pair_rr", 99, 400, 60);
        let r2_rr = mk_read(b"pair_rr", 147, 410, 60);
        // 3. Unpaired reads, distinct QNAMEs, and same-mate-bit pairs never collapse.
        let u1 = mk_read(b"unpaired_q", 0, 500, 60);
        let u2 = mk_read(b"unpaired_q", 0, 500, 60);
        let s1 = mk_read(b"same_mate_bit", 99, 600, 60);
        let s2 = mk_read(b"same_mate_bit", 99, 600, 60);

        let ordered = vec![
            &r1_hi,
            &r2_lo,
            &r1_alt,
            &r2_ref,
            &r1_noisy_alt,
            &r2_strong_ref,
            &r1_strong_alt,
            &r2_weak_ref,
            &r1_oea,
            &r2_anc,
            &r1_rr,
            &r2_rr,
            &u1,
            &u2,
            &s1,
            &s2,
        ];
        let mut scores = vec![
            mk_score(ReadSupportClass::Alt, 25, false),
            mk_score(ReadSupportClass::Alt, 15, true),
            mk_score(ReadSupportClass::Alt, 20, false),
            mk_score(ReadSupportClass::Ref, -20, true),
            mk_score(ReadSupportClass::Alt, 14, false),
            mk_score(ReadSupportClass::Ref, -45, true),
            mk_score(ReadSupportClass::Alt, 50, false),
            mk_score(ReadSupportClass::Ref, -12, true),
            mk_score(ReadSupportClass::Alt, 18, false),
            mk_score(ReadSupportClass::Ref, -18, true),
            mk_score(ReadSupportClass::Ref, -15, false),
            mk_score(ReadSupportClass::Ref, -15, true),
            mk_score(ReadSupportClass::Alt, 20, false),
            mk_score(ReadSupportClass::Alt, 20, false),
            mk_score(ReadSupportClass::Alt, 20, false),
            mk_score(ReadSupportClass::Alt, 20, false),
        ];
        dedup_paired_mates_in_read_scores(&ordered, &mut scores);
        assert!(scores[0].is_some() && scores[1].is_none());
        assert!(scores[2].is_some() && scores[3].is_none());
        assert!(
            scores[4].is_none() && scores[5].is_some(),
            "strong Ref (-45) must beat noisy Alt (+14)"
        );
        assert!(
            scores[6].is_some() && scores[7].is_none(),
            "strong Alt (+50) must beat weak Ref (-12)"
        );
        assert!(scores[8].is_some() && scores[9].is_none());
        assert_eq!(
            usize::from(scores[10].is_some()) + usize::from(scores[11].is_some()),
            1
        );
        assert!(scores[12].is_some() && scores[13].is_some());
        assert!(scores[14].is_some() && scores[15].is_some());

        // 4. Tied (Alt, Alt) breaks deterministically across both strands via (qname_hash & 1).
        let mut kept_fwd = 0usize;
        let mut kept_rev = 0usize;
        for i in 0..32u32 {
            let q = format!("tie_pair_{i}");
            let a = mk_read(q.as_bytes(), 99, 100, 60);
            let b = mk_read(q.as_bytes(), 147, 110, 60);
            let ord = vec![&a, &b];
            let mut sc = vec![
                mk_score(ReadSupportClass::Alt, 20, false),
                mk_score(ReadSupportClass::Alt, 20, true),
            ];
            dedup_paired_mates_in_read_scores(&ord, &mut sc);
            assert_eq!(
                usize::from(sc[0].is_some()) + usize::from(sc[1].is_some()),
                1
            );
            if sc[0].is_some() {
                kept_fwd += 1;
            } else {
                kept_rev += 1;
            }
        }
        assert!(
            kept_fwd > 0 && kept_rev > 0,
            "tie-break must balance fwd={kept_fwd} vs rev={kept_rev}"
        );
    }

    #[test]
    fn unilateral_hp_lookup_and_filter_rebalance_under_unique_mode() {
        let mut ref_hp10 = vec![b'C'; 120];
        ref_hp10[60..70].fill(b'T');
        let mut ref_obj10 = make_in_memory_reference("chr1", Pos1(1), &ref_hp10);

        // 1. Pre-rebalance projection in `lookup_pileup_ref_fwd_rev` without double-shifting.
        let mut vd = VariationData::new();
        let rv = get_variation(&mut vd.non_insertion_variants, 60, "C");
        rv.cnt = 12;
        rv.fwd = 1;
        rv.rev = 11;
        rv.overlap_agreed_pairs = 6;
        assert_eq!(
            lookup_pileup_ref_fwd_rev(&vd, 60, &ref_obj10, "chr1"),
            Some((4, 8)),
            "un-rebalanced VariationData must project overlap_agreed_pairs / 2 onto fwd"
        );
        vd.finalize_overlap_strand_rebalance();
        assert_eq!(
            lookup_pileup_ref_fwd_rev(&vd, 60, &ref_obj10, "chr1"),
            Some((4, 8)),
            "rebalanced VariationData must not double-shift overlap_agreed_pairs"
        );

        // 2. Under `-u`, `is_unilateral_homopolymer_slippage_fp` selects the coherent
        //    `scored_ref_var` `(fwd, rev)` tuple when its opposite-strand ref support exceeds
        //    `pileup_ref_fwd_rev`, so `-u`-skipped forward ref reads do not blind the filter.
        let mut var = Variation::new();
        var.fwd = 0;
        var.rev = 5;
        var.cnt = 5;
        let mut ref_var = Variation::new();
        ref_var.fwd = 4;
        ref_var.rev = 8;
        ref_var.cnt = 12;
        let cand = DiscoveredCandidate {
            event: AlignedSvEvent {
                pos: Pos1(60),
                ref_allele: b"C".to_vec(),
                alt_allele: b"CTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTT".to_vec(),
                kind: SvEventKind::Insertion,
                sv_len: 50,
                edit_distance: 50,
                score: 100,
            },
            support: HaplotypeSupport::default(),
            tumor_accum: SampleAltAccum {
                variation: var,
                ..SampleAltAccum::default()
            },
            normal_accum: SampleAltAccum::default(),
            tumor_ref_var: ref_var,
            normal_ref_var: Variation::new(),
            tumor_sv_seen: 0,
            tumor_sv_retained: 0,
            normal_sv_seen: 0,
            normal_sv_retained: 0,
            wt_downsampled: false,
            from_long_read_poa: false,
            poa_cluster_anchor_pos: None,
            poa_ref_window: None,
        };
        let cfg_nou = Config {
            unique_mode_alignment_enabled: false,
            ..Config::default()
        };
        let cfg_u = Config {
            unique_mode_alignment_enabled: true,
            ..Config::default()
        };
        assert!(
            !is_unilateral_homopolymer_slippage_fp(
                &cand,
                &cand.tumor_accum,
                &cand.tumor_ref_var,
                Some((1, 11)),
                &mut ref_obj10,
                "chr1",
                120,
                &cfg_nou,
            )
            .unwrap(),
            "without -u, pileup_ref_fwd_rev stays authoritative"
        );
        assert!(
            is_unilateral_homopolymer_slippage_fp(
                &cand,
                &cand.tumor_accum,
                &cand.tumor_ref_var,
                Some((1, 11)),
                &mut ref_obj10,
                "chr1",
                120,
                &cfg_u,
            )
            .unwrap(),
            "with -u, scored_ref_var.fwd restores opposite-strand ref support"
        );
    }

    #[test]
    fn post_competition_mate_dedup_prevents_split_pair_leakage() {
        let mk_read = |qname: &[u8], flags: u16, pos: u32| -> CollectedSvRead {
            let mut col =
                LocalSvCollector::new("chr21", Pos1(1), Pos1(5000), CollectorConfig::default())
                    .expect("collector");
            let seq = vec![b'A'; 100];
            let qual = vec![b'I'; 100];
            let cigar = vec![(100u32, CigarKind::Match)];
            let _ = col.observe_read(
                crate::sv_collect::BorrowedSvRead {
                    qname,
                    flags,
                    pos: Pos1(pos),
                    mapq: 60,
                    mate_mapq: Some(60),
                    cigar: &cigar,
                    seq: &seq,
                    qual: QualSlice::Phred33(&qual),
                    sa_present: false,
                    inter_chrom_mate: false,
                    nm: Some(0),
                    color: SampleColor::Tumor,
                    platform: None,
                },
                None,
            );
            let retained = col
                .windows()
                .values()
                .flat_map(|w| w.sv_reads().chain(w.wt_reads()))
                .next()
                .expect("retained read")
                .clone();
            retained
        };
        let mk_sc = |margin: i32| {
            Some((
                ReadHaplotypeScore {
                    ref_score: 100,
                    alt_score: 100 + margin,
                    alt_margin: margin,
                    class: ReadSupportClass::Alt,
                },
                false,
            ))
        };
        let r1 = mk_read(b"shared_pair", 99, 100);
        let r2 = mk_read(b"shared_pair", 147, 150);
        let ordered = vec![&r1, &r2];
        let mk_event = |pos: u32, len: usize| AlignedSvEvent {
            pos: Pos1(pos),
            ref_allele: b"A".to_vec(),
            alt_allele: std::iter::once(b'A')
                .chain(std::iter::repeat_n(b'C', len))
                .collect(),
            kind: SvEventKind::Insertion,
            sv_len: len as i32,
            edit_distance: len as u32,
            score: 100,
        };
        let mut cands = vec![
            ScoredWindowCandidate {
                key: (Pos1(100), b"A".to_vec(), vec![b'C'; 51]),
                event: mk_event(100, 50),
                contig_min_support: 5,
                suppress_emit: false,
                support: HaplotypeSupport::default(),
                read_scores: vec![mk_sc(40), mk_sc(35)],
                recount_indices: Vec::new(),
                hp_ref: None,
            },
            ScoredWindowCandidate {
                key: (Pos1(100), b"A".to_vec(), vec![b'C'; 56]),
                event: mk_event(100, 55),
                contig_min_support: 2,
                suppress_emit: false,
                support: HaplotypeSupport::default(),
                read_scores: vec![mk_sc(20), mk_sc(25)],
                recount_indices: Vec::new(),
                hp_ref: None,
            },
        ];
        // Compete on raw un-deduped reads first, then collapse paired mates per winner.
        let _ = compete_window_scored_reads(&mut cands, ordered.len(), 12);
        dedup_paired_mates_in_read_scores(&ordered, &mut cands[0].read_scores);
        dedup_paired_mates_in_read_scores(&ordered, &mut cands[1].read_scores);
        let kept0 = cands[0].read_scores.iter().filter(|s| s.is_some()).count();
        let kept1 = cands[1].read_scores.iter().filter(|s| s.is_some()).count();
        assert_eq!(
            kept0, 1,
            "winning candidate must collapse overlapping pair to 1"
        );
        assert_eq!(
            kept1, 0,
            "losing candidate must not retain the dropped opposite mate"
        );
    }
}
