//! Opt-in local structural variant orchestration (`--sv=local|graph|full`).
//!
//! Coordinates [`crate::sv_sink::BinDensityTracker`], [`crate::sv_collect::LocalSvCollector`],
//! [`crate::sv_asm::assemble_local_contigs`], [`crate::sv_align::align_contig_to_ref`], and
//! [`crate::sv_score::score_event_reads`] behind the opt-in `--sv=local` pipeline hook without
//! perturbing default `--compat=vardictjava` calling behavior.

use std::borrow::Cow;
use std::collections::{BTreeMap, BTreeSet, HashMap, VecDeque};

use crate::bam::{is_placed_oea_flags, mate_reference_is_equal, SamRecord};
use crate::config::Config;
use crate::javamap::JavaHashMap;
use crate::reference::{ensure_overhang_reference_loaded, Reference};
use crate::regions::Region;
use crate::sv::MAX_EXPLICIT_SV_SEQ_BP;
use crate::sv_align::{
    align_anchored_contig_to_ref, align_contig_to_ref, AlignedSvEvent, SvAlignConfig, SvEventKind,
    DEFAULT_SV_ALIGN_CONFIG, MIN_BAND_WIDTH,
};
use crate::sv_asm::{
    assemble_local_contigs, assemble_local_contigs_at_k, median_read_length, AsmRead,
    AssembledContig, SvAssemblerConfig, DEFAULT_MIN_EDGE_SUPPORT, DEFAULT_SV_ASSEMBLER_CONFIG,
};
use crate::sv_collect::{
    BorrowedSvRead, CollectedSvRead, CollectorConfig, LocalSvCollector, SampleColor, SvWindow,
    DEFAULT_MIN_INDEL_BP,
};
use crate::sv_kmer::QualSlice;
use crate::sv_score::{
    aggregate_haplotype_support, score_event_reads_detailed_cached, HaplotypeSupport,
    ReadHaplotypeScore, ReadSupportClass, ScoreRead, SvScoreConfig, WindowHapScoreCache,
    DEFAULT_MIN_MEAN_MAPQ, DEFAULT_MIN_SCORE_MARGIN, DEFAULT_SV_SCORE_CONFIG,
};
use crate::sv_sink::{BinDensityTracker, DEFAULT_SINK_GUARD_CONFIG};
use crate::tovars::{CompactRefSite, RefSiteMode, ToVarsBuilder};
use crate::types::{Pos1, VardictError};
use crate::variations::{
    canonical_left_align_enabled, get_variation, normalize_fasta_anchor_byte, Variant, Variation,
    VariationData, VariationMap, Vars,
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

/// Fallback Phred base quality (`30.0`, matching `sv.rs::mean_record_phred`) when `QUAL = *`.
const MISSING_QUAL_DEFAULT_PHRED: f64 = 30.0;

/// Maximum deduplicated candidate SV events scored via Smith-Waterman per active window (`8`),
/// ranked deterministically by `(best_contig_min_support, best_contig_has_tumor_unique,
/// event.score, canonical_key)` descending before [`score_event_reads_detailed_cached`].
const MAX_SCORED_EVENTS_PER_WINDOW: usize = 8;

/// Banded contig-to-reference aligner configuration (`band_width = MIN_BAND_WIDTH = 256 bp`
/// opposite-direction slack on top of `|contig_len - ref_len|`).
const SV_LOCAL_ALIGN_CONFIG: SvAlignConfig = SvAlignConfig {
    band_width: MIN_BAND_WIDTH,
    ..DEFAULT_SV_ALIGN_CONFIG
};

/// Per-tile state carried across record streaming for opt-in `--sv=local|graph|full`.
#[derive(Debug)]
pub(crate) struct LocalSvContext {
    pub(crate) collector: LocalSvCollector,
    pub(crate) sink_tracker: BinDensityTracker,
}

/// Summary counters returned by [`run_local_sv_single`] and [`run_local_sv_somatic`].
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

/// Builds a bounded [`LocalSvContext`] for `[tile_start, tile_end]` with placed OEA enabled.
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
    let collector_cfg = CollectorConfig {
        allow_placed_oea: true,
        min_mapq,
        ..CollectorConfig::default()
    };
    let collector = LocalSvCollector::new(chr, tile_start, tile_end, collector_cfg)?;
    let sink_tracker = BinDensityTracker::new(DEFAULT_SINK_GUARD_CONFIG);
    Ok(LocalSvContext {
        collector,
        sink_tracker,
    })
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
    if (record.flags & (0x0100 | 0x0200 | 0x0400)) != 0 {
        return;
    }

    let is_unmapped = (record.flags & 0x0004) != 0;
    let mapq = if is_unmapped {
        if !is_placed_oea_flags(record.flags) {
            return;
        }
        let oea_flag_mask = config.flag_filter & !0x0004;
        if oea_flag_mask != 0 && (u32::from(record.flags) & oea_flag_mask) != 0 {
            return;
        }
        0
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
        raw_mapq
    };

    let paired_mate_mapped = (record.flags & 0x0001) != 0 && (record.flags & 0x0008) == 0;
    let inter_chrom_mate = paired_mate_mapped
        && record
            .mate_reference_name
            .as_deref()
            .is_some_and(|mr| !mr.is_empty() && mr != "*" && !mate_reference_is_equal(record));
    let sa_present = record.sa.as_deref().is_some_and(|s| !s.is_empty());
    let qual = if record.quality_scores.is_empty()
        || (record.sequence.len() != 1 && record.quality_scores.as_slice() == b"*")
    {
        QualSlice::Phred33(&[])
    } else {
        QualSlice::Phred33(&record.quality_scores)
    };

    let borrowed = BorrowedSvRead {
        qname: &record.name,
        flags: record.flags,
        pos,
        mapq,
        mate_mapq: record.mq,
        cigar: &record.cigar,
        seq: &record.sequence,
        qual,
        sa_present,
        inter_chrom_mate,
        nm: record.nm,
        color,
    };
    let _ = ctx.collector.observe_read(borrowed, None);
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
    if config.no_sv || ctx.collector.windows().is_empty() {
        return Ok(LocalSvSummary::default());
    }

    let tile_max_rl = usize::try_from(var_data.max_read_length.max(0)).unwrap_or(0);
    let min_owned_pos = min_owned_target_pos(
        var_data.owning_range,
        var_data.split_parent_start,
        ctx.collector.tile_start(),
    );
    let (mut summary, deduped) = discover_candidates(
        ctx,
        reference,
        chr,
        chr_len,
        (tile_max_rl, min_owned_pos),
        false,
        config,
    )?;

    let sv_downsampled = ctx.collector.stats().sv_evicted_or_skipped > 0;
    let eff_min_af = config.freq.max(0.0);
    let min_reads_i32 = i32::try_from(config.min_reads.max(1)).unwrap_or(i32::MAX);

    for cand in deduped.into_values() {
        if !cand.tumor_passes_intrinsic(min_reads_i32, config) {
            continue;
        }
        let Some(spec) = resolve_plant_spec(&cand.event, reference, chr, chr_len, config)? else {
            continue;
        };
        if !tile_owns_local_sv_pos(
            var_data.owning_range,
            var_data.split_parent_start,
            var_data.split_parent_end,
            ctx.collector.tile_start(),
            ctx.collector.tile_end(),
            spec.target_pos,
        ) {
            continue;
        }

        let est_dp = estimate_locus_dp(
            var_data.ref_coverage.get(&spec.target_pos).copied(),
            &cand.tumor_accum,
            cand.support.ref_rd,
            spec.target_pos,
            sv_downsampled,
        );
        let af = f64::from(cand.tumor_accum.variation.cnt) / f64::from(est_dp.max(1));
        if af < eff_min_af {
            continue;
        }

        if plant_into_variation_data(
            var_data,
            &cand.event,
            &spec,
            &cand.tumor_accum,
            cand.support.ref_rd,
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
    if config.no_sv || ctx.collector.windows().is_empty() {
        return Ok(LocalSvSummary::default());
    }

    let chr = builder_region.chr.as_str();
    let chr_len =
        u32::try_from(chromosomes_lengths.get(chr).copied().unwrap_or(0)).unwrap_or(u32::MAX);
    let tile_max_rl = usize::try_from(var_data2.max_read_length.max(0)).unwrap_or(0);
    let min_owned_pos = min_owned_target_pos(
        var_data2.owning_range,
        var_data2.split_parent_start,
        ctx.collector.tile_start(),
    );

    let (mut summary, deduped) = discover_candidates(
        ctx,
        reference,
        chr,
        chr_len,
        (tile_max_rl, min_owned_pos),
        true,
        config,
    )?;
    if deduped.is_empty() {
        return Ok(summary);
    }

    let sv_downsampled = ctx.collector.stats().sv_evicted_or_skipped > 0;
    let eff_min_af = config.freq.max(0.0);
    let eff_min_mapq = effective_min_mapq(config);
    let min_reads_i32 = i32::try_from(config.min_reads.max(1)).unwrap_or(i32::MAX);

    let mut sv_var_data1 = VariationData::new();
    sv_var_data1.owning_range = var_data2.owning_range;
    sv_var_data1.split_parent_start = var_data2.split_parent_start;
    sv_var_data1.split_parent_end = var_data2.split_parent_end;
    sv_var_data1.duprate = infer_tumor_duprate(ref_sites1, aligned1);

    let mut hydrated_tumor_positions: BTreeSet<i32> = BTreeSet::new();
    let mut loh_ref_only_positions: BTreeMap<i32, u32> = BTreeMap::new();
    let mut any_tumor_sv_planted = false;

    for cand in deduped.into_values() {
        let Some(spec) = resolve_plant_spec(&cand.event, reference, chr, chr_len, config)? else {
            continue;
        };
        if !tile_owns_local_sv_pos(
            var_data2.owning_range,
            var_data2.split_parent_start,
            var_data2.split_parent_end,
            ctx.collector.tile_start(),
            ctx.collector.tile_end(),
            spec.target_pos,
        ) {
            continue;
        }

        let tumor_raw_cov = lookup_tumor_raw_cov(spec.target_pos, ref_sites1, aligned1);
        let tumor_est_dp = estimate_locus_dp(
            tumor_raw_cov,
            &cand.tumor_accum,
            cand.support.ref_rd,
            spec.target_pos,
            sv_downsampled,
        );
        let tumor_af = f64::from(cand.tumor_accum.variation.cnt) / f64::from(tumor_est_dp.max(1));
        let tumor_passes =
            cand.tumor_passes_intrinsic(min_reads_i32, config) && tumor_af >= eff_min_af;

        let normal_est_dp = estimate_locus_dp(
            var_data2.ref_coverage.get(&spec.target_pos).copied(),
            &cand.normal_accum,
            cand.support.normal_ref_rd,
            spec.target_pos,
            sv_downsampled,
        );
        let normal_af =
            f64::from(cand.normal_accum.variation.cnt) / f64::from(normal_est_dp.max(1));
        let normal_passes_primary =
            cand.normal_passes_intrinsic(min_reads_i32, eff_min_mapq, config)
                && normal_af >= eff_min_af;

        if !tumor_passes && !normal_passes_primary {
            continue;
        }

        if tumor_passes
            && !aligned1_already_covers_event(
                aligned1,
                &cand.event,
                spec.target_pos,
                cand.tumor_accum.variation.cnt,
                reference,
                chr,
                chr_len,
                config,
            )
        {
            for neighbor_pos in [
                spec.target_pos.saturating_sub(1),
                spec.target_pos,
                spec.target_pos.saturating_add(1),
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
            if plant_into_variation_data(
                &mut sv_var_data1,
                &cand.event,
                &spec,
                &cand.tumor_accum,
                cand.support.ref_rd,
                reference,
                chr,
                chr_len,
                config,
            ) {
                any_tumor_sv_planted = true;
                summary.events_planted_tumor = summary.events_planted_tumor.saturating_add(1);
            }
        }

        // Plant matched-normal SV evidence into `var_data2` under the exact same canonical
        // `(target_pos, desc_key)` whenever Normal carries `>= 1` Alt-supporting read alongside a
        // passing Tumor SV (`LikelySomatic` / `Germline`) OR passes as a Normal-only `StrongLOH` SV.
        if cand.normal_accum.variation.cnt > 0 && (tumor_passes || normal_passes_primary) {
            if plant_into_variation_data(
                var_data2,
                &cand.event,
                &spec,
                &cand.normal_accum,
                cand.support.normal_ref_rd,
                reference,
                chr,
                chr_len,
                config,
            ) {
                summary.events_planted_normal = summary.events_planted_normal.saturating_add(1);
            }
            if !tumor_passes
                && normal_passes_primary
                && !aligned1.contains_key(&spec.target_pos)
                && !ref_sites1.contains_key(&spec.target_pos)
                && cand.support.ref_rd > 0
            {
                let entry = loh_ref_only_positions.entry(spec.target_pos).or_insert(0);
                *entry = (*entry).max(cand.support.ref_rd);
            }
        } else if tumor_passes
            && cand.normal_accum.variation.cnt == 0
            && !var_data2.ref_coverage.contains_key(&spec.target_pos)
            && cand.support.normal_ref_rd > 0
        {
            seed_fallback_wildtype_ref(
                var_data2,
                spec.target_pos,
                cand.support.normal_ref_rd,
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
        for (pos, tumor_ref_rd) in loh_ref_only_positions {
            if aligned1.contains_key(&pos) {
                continue;
            }
            let rd_i32 = i32::try_from(tumor_ref_rd).unwrap_or(i32::MAX);
            if rd_i32 <= 0 {
                continue;
            }
            let cnt = synthetic_ref_variation_from_count(rd_i32, config);
            let site = CompactRefSite {
                total_cov: rd_i32,
                duprate: sv_var_data1.duprate,
                cnt,
            };
            aligned1.insert(pos, builder1.hydrate_compact_ref_site(pos, &site));
        }
    }

    Ok(summary)
}

/// Borrowed somatic Pass-1 state passed into [`run_local_sv_batch`] for paired Tumor+Normal runs.
pub type SomaticBatchState<'a> = (
    &'a rustc_hash::FxHashMap<i32, CompactRefSite>,
    &'a mut JavaHashMap<i32, Vars>,
    &'a Region,
    &'a HashMap<String, usize>,
);

/// Convenience batch entry point streaming `(SampleColor, SamRecord)` tuples through
/// `new_local_sv_context`, `observe_record_for_local_sv`, and `run_local_sv_single` (or
/// `run_local_sv_somatic` when `somatic_state` is supplied).
///
/// # Errors
/// Propagates tile validation, reference-loading, assembly, alignment, or scoring errors.
pub fn run_local_sv_batch<'a, I>(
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

#[derive(Clone, Debug)]
struct SampleAltAccum {
    variation: Variation,
    mapped_alt_cnt: i32,
    oea_alt_cnt: i32,
    mean_qual: f64,
    mean_mapq: f64,
    median_margin: f64,
    /// `(start_pos1, end_pos1, is_rev)` of mapped `Alt`-supporting reads for `ref_coverage` reconciliation.
    mapped_spans: Vec<(i32, i32, bool)>,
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
            mapped_spans: Vec::new(),
        }
    }
}

impl SampleAltAccum {
    #[inline]
    fn self_mapped_at(&self, target_pos: i32) -> (i32, i32, i32) {
        let mut tot = 0i32;
        let mut fwd = 0i32;
        let mut rev = 0i32;
        for &(rs, re, is_rev) in &self.mapped_spans {
            if rs <= target_pos && target_pos <= re {
                tot = tot.saturating_add(1);
                if is_rev {
                    rev = rev.saturating_add(1);
                } else {
                    fwd = fwd.saturating_add(1);
                }
            }
        }
        (tot, fwd, rev)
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
struct DiscoveredCandidate {
    event: AlignedSvEvent,
    support: HaplotypeSupport,
    tumor_accum: SampleAltAccum,
    normal_accum: SampleAltAccum,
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
            && self.normal_accum.median_margin >= f64::from(DEFAULT_MIN_SCORE_MARGIN)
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
                        rs.iter()
                            .zip(as_.iter())
                            .all(|(&x, &y)| x.eq_ignore_ascii_case(&y))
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
                            rs.iter()
                                .zip(as_.iter())
                                .all(|(&x, &y)| x.eq_ignore_ascii_case(&y))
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
        return if stripped_score == 0 {
            TrimmedCoreProbe::Wildtype
        } else {
            // Only isolated 1-bp SNPs existed (ineligible SNV-only path).
            TrimmedCoreProbe::Wildtype
        };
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

#[derive(Clone, Debug)]
struct WindowEventCandidate {
    event: AlignedSvEvent,
    best_contig_min_support: u32,
    best_contig_has_tumor_unique: bool,
}

#[inline]
fn effective_min_mapq(config: &Config) -> f64 {
    DEFAULT_MIN_MEAN_MAPQ
        .max(config.out_mapq)
        .max(config.map_qual.map_or(0.0, f64::from))
        .clamp(0.0, 255.0)
}

#[inline]
fn is_window_active(win: &SvWindow, config: &Config) -> bool {
    let min_reads_usize = usize::try_from(config.min_reads.max(1)).unwrap_or(usize::MAX);
    let min_sv_cluster = min_reads_usize.min(DEFAULT_MIN_EDGE_SUPPORT as usize);
    win.sv_count() >= min_sv_cluster && win.total_count() >= min_reads_usize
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
        SvEventKind::Inversion => event.sv_len >= 8,
        SvEventKind::Deletion | SvEventKind::Insertion | SvEventKind::TandemDuplication => {
            event.sv_len.unsigned_abs() >= DEFAULT_MIN_INDEL_BP
        }
        SvEventKind::Complex => {
            event.ref_allele.len() != event.alt_allele.len()
                && event.sv_len.unsigned_abs() >= DEFAULT_MIN_INDEL_BP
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

/// Computes bounded `[asm_lo, asm_hi]` (`<= MAX_ASM_WINDOW_REF_SPAN_BP`) centered on `win`.
#[inline]
fn window_asm_ref_bounds(win: &SvWindow, chr_len: u32) -> (u32, u32) {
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
        return (raw_lo, max_hi);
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
    (centered_lo.min(centered_hi), centered_hi)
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

    let mut pos = event.pos.0;
    let mut ref_b: VecDeque<u8> = event
        .ref_allele
        .iter()
        .map(u8::to_ascii_uppercase)
        .collect();
    let mut alt_b: VecDeque<u8> = event
        .alt_allele
        .iter()
        .map(u8::to_ascii_uppercase)
        .collect();

    while let (Some(&r_last), Some(&a_last)) = (ref_b.back(), alt_b.back()) {
        if r_last != a_last {
            break;
        }
        if ref_b.len() == 1 || alt_b.len() == 1 {
            if pos <= 1 {
                break;
            }
            let prev_u32 = pos - 1;
            if chr_len > 0 && prev_u32 > chr_len {
                break;
            }
            if reference.get_base(chr, prev_u32).is_none() && !config.reference.is_empty() {
                let fetch_lo = prev_u32.saturating_sub(LEFT_ALIGN_FETCH_CHUNK_BP).max(1);
                let _ = ensure_overhang_reference_loaded(
                    chr, fetch_lo, pos, chr_len, config, reference,
                )?;
            }
            let Some(raw) = reference.get_base(chr, prev_u32) else {
                break;
            };
            let Some(b_prev) = normalize_fasta_anchor_byte(raw) else {
                break;
            };
            ref_b.pop_back();
            alt_b.pop_back();
            ref_b.push_front(b_prev);
            alt_b.push_front(b_prev);
            pos -= 1;
        } else {
            ref_b.pop_back();
            alt_b.pop_back();
        }
    }

    while ref_b.len() > 1 && alt_b.len() > 1 && ref_b.front() == alt_b.front() {
        ref_b.pop_front();
        alt_b.pop_front();
        pos = pos.saturating_add(1);
    }

    if !ref_b.is_empty() && !alt_b.is_empty() && ref_b != alt_b {
        event.pos = Pos1(pos);
        event.ref_allele = Vec::from(ref_b);
        event.alt_allele = Vec::from(alt_b);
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
fn estimate_read_var_offset(read: &CollectedSvRead, event_pos: Pos1) -> i32 {
    let seq_len = read.seq().len();
    let half = (seq_len / 2).max(8);
    if read.is_placed_oea() {
        return i32::try_from((seq_len / 3).max(12).min(half)).unwrap_or(20);
    }
    let r_lo = read.pos().0;
    let r_hi = read.end_pos().0.max(r_lo);
    let d_left = event_pos.0.abs_diff(r_lo) as usize;
    let d_right = r_hi.abs_diff(event_pos.0) as usize;
    let raw = d_left.min(d_right).clamp(8, half);
    i32::try_from(raw).unwrap_or(20)
}

fn build_sample_alt_accums(
    event: &AlignedSvEvent,
    ordered_reads: &[&CollectedSvRead],
    read_scores: &[Option<(ReadHaplotypeScore, bool)>],
    support: &HaplotypeSupport,
    score_cfg: &SvScoreConfig,
    is_somatic: bool,
    config: &Config,
) -> (SampleAltAccum, SampleAltAccum) {
    let mut tumor = SampleAltAccum::default();
    let mut normal = SampleAltAccum::default();
    let reconcile = config.compat.reconcile_strand_and_hq_sums;
    tumor.variation.reset_counts_compat(reconcile);
    normal.variation.reset_counts_compat(reconcile);

    let normal_as_primary = if is_somatic && support.normal_alt_vd > 0 {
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
        Some(aggregate_haplotype_support(
            &normal_only_reads,
            &normal_only_scores,
            score_cfg,
        ))
    } else {
        None
    };

    let tumor_fallback_mq = if support.mean_mapq > 0.0 {
        (support.mean_mapq.round() as i32).clamp(0, 255)
    } else {
        60
    };
    let normal_fallback_mq = normal_as_primary
        .as_ref()
        .filter(|s| s.mean_mapq > 0.0)
        .map_or(60, |s| (s.mean_mapq.round() as i32).clamp(0, 255));

    let mut t_first_rp: Option<i32> = None;
    let mut t_first_q: Option<u64> = None;
    let mut n_first_rp: Option<i32> = None;
    let mut n_first_q: Option<u64> = None;

    for (&r, score_opt) in ordered_reads.iter().zip(read_scores.iter()) {
        if !is_somatic && !r.color().is_tumor() {
            continue;
        }
        let Some((scored, _)) = score_opt else {
            continue;
        };
        if scored.class != ReadSupportClass::Alt {
            continue;
        }

        let read_q = mean_collected_read_phred(r);
        let read_rp = estimate_read_var_offset(r, event.pos);
        let q_bits = read_q.to_bits();

        if r.color().is_tumor() {
            let mq_i32 = if r.is_placed_oea() {
                r.mate_mapq().map_or(tumor_fallback_mq, i32::from)
            } else {
                i32::from(r.mapq())
            };
            tumor
                .variation
                .add_cnt(r.is_rev(), read_rp, read_q, mq_i32, 0.0, config.base_qual);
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
            }
        }
    }

    // Use `score_event_reads` OEA-RC-resolved strand split & MAPQ/margin metrics directly.
    if tumor.variation.cnt > 0 {
        tumor.variation.fwd = i32::try_from(support.alt_fwd)
            .unwrap_or(0)
            .clamp(0, tumor.variation.cnt);
        tumor.variation.rev = tumor.variation.cnt.saturating_sub(tumor.variation.fwd);
        tumor.variation.pstd |= tumor.variation.cnt >= 2;
        tumor.variation.qstd |= tumor.variation.cnt >= 2;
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
            normal.median_margin = f64::from(DEFAULT_MIN_SCORE_MARGIN);
        }
        normal.variation.pstd |= normal.variation.cnt >= 2;
        normal.variation.qstd |= normal.variation.cnt >= 2;
        normal.variation.tile_planted = true;
        normal.mean_qual = normal.variation.qmean / f64::from(normal.variation.cnt);
    }

    (tumor, normal)
}

fn assemble_window_contigs(
    asm_ref_seq: &[u8],
    asm_ref_start: Pos1,
    asm_reads: &[AsmRead<'_>],
    tile_max_rl: usize,
    asm_cfg: &SvAssemblerConfig,
) -> Result<Vec<AssembledContig>, VardictError> {
    let mut contigs = assemble_local_contigs(asm_ref_seq, asm_ref_start, asm_reads, asm_cfg)?;
    let med_rl = median_read_length(asm_reads);
    if med_rl > 0 && med_rl <= 125 && tile_max_rl > 125 {
        let mut seen: BTreeSet<(Pos1, Pos1, Vec<u8>)> = contigs
            .iter()
            .map(|c| (c.ref_anchor_left, c.ref_anchor_right, c.seq.clone()))
            .collect();
        for k_extra in [75usize, 95usize] {
            for extra in assemble_local_contigs_at_k(
                asm_ref_seq,
                asm_ref_start,
                asm_reads,
                k_extra,
                asm_cfg,
            )? {
                if contigs.len() >= asm_cfg.max_candidate_paths {
                    break;
                }
                let key = (
                    extra.ref_anchor_left,
                    extra.ref_anchor_right,
                    extra.seq.clone(),
                );
                if seen.insert(key) {
                    contigs.push(extra);
                }
            }
        }
    }
    Ok(contigs)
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

/// Fast pre-filter skipping equal-length ACGT contigs with `<= 3` total mismatches against
/// `contig_ref`, which under [`DEFAULT_SV_ALIGN_CONFIG`] (`match=2, mismatch=4, o1=6, e1=1,
/// o2=24, e2=0`) provably cannot produce an `Inversion` (`net_rc_score <= 2*L - 24 < fwd_score`)
/// or an indel of `>= DEFAULT_MIN_INDEL_BP` (`3 bp`).
#[inline]
fn is_ineligible_equal_len_few_snps(contig_ref: &[u8], contig_seq: &[u8]) -> bool {
    if contig_ref.len() != contig_seq.len() {
        return false;
    }
    let mut mismatches = 0usize;
    for (&r, &a) in contig_ref.iter().zip(contig_seq.iter()) {
        let ru = r.to_ascii_uppercase();
        let au = a.to_ascii_uppercase();
        if !matches!(ru, b'A' | b'C' | b'G' | b'T') || !matches!(au, b'A' | b'C' | b'G' | b'T') {
            return false;
        }
        if ru != au {
            mismatches = mismatches.saturating_add(1);
            if mismatches > 3 {
                return false;
            }
        }
    }
    true
}

fn discover_candidates(
    ctx: &LocalSvContext,
    reference: &mut Reference,
    chr: &str,
    chr_len: u32,
    (tile_max_rl, min_owned_pos): (usize, Option<u32>),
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

    let min_reads_u32 = config.min_reads.max(1);
    let eff_min_mapq = effective_min_mapq(config);
    let asm_cfg = SvAssemblerConfig {
        min_edge_support: min_reads_u32.min(DEFAULT_MIN_EDGE_SUPPORT),
        ..DEFAULT_SV_ASSEMBLER_CONFIG
    };
    let score_cfg = SvScoreConfig {
        min_alt_reads: min_reads_u32,
        min_mean_mapq: eff_min_mapq,
        ..DEFAULT_SV_SCORE_CONFIG
    };

    for win in ctx.collector.windows().values() {
        summary.windows_visited = summary.windows_visited.saturating_add(1);
        if !is_window_active(win, config) {
            continue;
        }
        if window_tripped_sink(&ctx.sink_tracker, win) {
            summary.windows_sunk = summary.windows_sunk.saturating_add(1);
            continue;
        }

        let (asm_lo, asm_hi) = window_asm_ref_bounds(win, chr_len);
        if let Some(min_owned) = min_owned_pos {
            if asm_hi.saturating_add(1) < min_owned {
                continue;
            }
        }
        summary.windows_assembled = summary.windows_assembled.saturating_add(1);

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
        let asm_reads: Vec<AsmRead<'_>> = ordered_reads
            .iter()
            .filter(|r| is_somatic || r.color().is_tumor())
            .map(|r| {
                AsmRead::new(
                    r.seq(),
                    r.qual_slice(),
                    r.color().is_tumor(),
                    r.is_placed_oea(),
                )
            })
            .collect();
        if asm_reads.is_empty() {
            continue;
        }

        let contigs = assemble_window_contigs(
            &asm_ref_seq,
            asm_ref_start,
            &asm_reads,
            tile_max_rl,
            &asm_cfg,
        )?;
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
            if is_ineligible_equal_len_few_snps(contig_ref, &contig.seq) {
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
        let mut record_aligned_event =
            |events: &mut BTreeMap<CanonicalEventKey, WindowEventCandidate>,
             mut event: AlignedSvEvent,
             score_add: i32,
             contig_min_support: u32,
             contig_has_tumor_unique: bool|
             -> Result<(), VardictError> {
                event.score = event.score.saturating_add(score_add);
                if !is_eligible_local_sv_event(&event) {
                    return Ok(());
                }
                left_align_event_on_reference(&mut event, reference, chr, chr_len, config)?;
                let key = (
                    event.pos,
                    event.ref_allele.clone(),
                    event.alt_allele.clone(),
                );
                events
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
                Ok(())
            };

        let mut sorted_groups: Vec<ContigCoreGroup<'_>> = core_groups.into_values().collect();
        sorted_groups.sort_by(|a, b| {
            (b.best_min_support, b.any_tumor_unique).cmp(&(a.best_min_support, a.any_tumor_unique))
        });
        let can_early_stop = ungrouped_contigs.is_empty();

        for grp in sorted_groups {
            if can_early_stop && window_events.len() >= MAX_SCORED_EVENTS_PER_WINDOW {
                let grp_tier = (grp.best_min_support, grp.any_tumor_unique);
                let mut tiers: Vec<(u32, bool)> = window_events
                    .values()
                    .map(|c| (c.best_contig_min_support, c.best_contig_has_tumor_unique))
                    .collect();
                tiers.sort_unstable_by(|a, b| b.cmp(a));
                if let Some(&tier_k) = tiers.get(MAX_SCORED_EVENTS_PER_WINDOW - 1) {
                    if tier_k > grp_tier {
                        break;
                    }
                }
            }
            if let Some(ev) = align_anchored_contig_to_ref(
                &asm_ref_seq,
                asm_ref_start,
                grp.best_sub.sub_alt,
                grp.best_sub.anchor_left,
                grp.best_sub.anchor_right_incl,
                &SV_LOCAL_ALIGN_CONFIG,
            ) {
                record_aligned_event(
                    &mut window_events,
                    ev,
                    grp.best_sub.stripped_score,
                    grp.best_min_support,
                    grp.any_tumor_unique,
                )?;
            }
        }
        for (contig, contig_ref) in ungrouped_contigs {
            if let Some(ev) = align_contig_to_ref(
                contig_ref,
                contig.ref_anchor_left,
                &contig.seq,
                &SV_LOCAL_ALIGN_CONFIG,
            ) {
                record_aligned_event(
                    &mut window_events,
                    ev,
                    0,
                    contig.min_edge_support,
                    contig.tumor_support > 0 && contig.normal_support == 0,
                )?;
            }
        }

        if window_events.is_empty() {
            continue;
        }

        let mut ranked_events: Vec<(CanonicalEventKey, WindowEventCandidate)> =
            window_events.into_iter().collect();
        ranked_events.sort_by(|(key_a, cand_a), (key_b, cand_b)| {
            (
                cand_b.best_contig_min_support,
                cand_b.best_contig_has_tumor_unique,
                cand_b.event.score,
                key_b,
            )
                .cmp(&(
                    cand_a.best_contig_min_support,
                    cand_a.best_contig_has_tumor_unique,
                    cand_a.event.score,
                    key_a,
                ))
        });
        ranked_events.truncate(MAX_SCORED_EVENTS_PER_WINDOW);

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

        type ScoredWindowCandidate = (
            CanonicalEventKey,
            AlignedSvEvent,
            HaplotypeSupport,
            Vec<Option<(ReadHaplotypeScore, bool)>>,
        );
        let mut win_hap_cache = WindowHapScoreCache::default();
        let mut window_scored: Vec<ScoredWindowCandidate> = Vec::new();
        for (key, cand) in ranked_events {
            let event = cand.event;
            let net_ins = event
                .alt_allele
                .len()
                .saturating_sub(event.ref_allele.len());
            let flank = u32::try_from(score_cfg.flank_bp.max(net_ins).min(8_192)).unwrap_or(8_192);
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

            let Some((support, read_scores)) = score_event_reads_detailed_cached(
                &score_ref_seq,
                score_ref_start,
                &event,
                &score_reads,
                &score_cfg,
                Some(&mut win_hap_cache),
            ) else {
                continue;
            };
            summary.events_scored = summary.events_scored.saturating_add(1);

            let has_candidate_reads = support.passes_margin_gate
                || (is_somatic && support.normal_alt_vd >= min_reads_u32);
            if has_candidate_reads {
                window_scored.push((key, event, support, read_scores));
            }
        }

        if window_scored.len() <= 1 {
            for (key, event, support, read_scores) in window_scored {
                let (tumor_accum, normal_accum) = build_sample_alt_accums(
                    &event,
                    &active_ordered,
                    &read_scores,
                    &support,
                    &score_cfg,
                    is_somatic,
                    config,
                );
                let cand = DiscoveredCandidate {
                    event,
                    support,
                    tumor_accum,
                    normal_accum,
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
            // Competitive best-margin read assignment across co-occurring candidate haplotypes
            // in the same window so overlapping tandem duplications (e.g. 57 bp vs 69 bp FLT3-ITD)
            // never cross-bleed partial Smith-Waterman margins into a competing allele.
            let mut best_read_margin: Vec<i32> = vec![i32::MIN; active_ordered.len()];
            for (_, _, _, read_scores) in &window_scored {
                for (r_idx, score_opt) in read_scores.iter().enumerate() {
                    if let Some((sc, _)) = score_opt {
                        if sc.class == ReadSupportClass::Alt {
                            if let Some(best_slot) = best_read_margin.get_mut(r_idx) {
                                if sc.alt_margin > *best_slot {
                                    *best_slot = sc.alt_margin;
                                }
                            }
                        }
                    }
                }
            }

            for (key, event, _, mut read_scores) in window_scored {
                for (r_idx, score_opt) in read_scores.iter_mut().enumerate() {
                    let best_m = best_read_margin.get(r_idx).copied().unwrap_or(i32::MIN);
                    let ev_m = match score_opt {
                        Some((sc, _)) if sc.class == ReadSupportClass::Alt => sc.alt_margin,
                        _ => i32::MIN,
                    };
                    if best_m >= score_cfg.min_score_margin && ev_m < best_m {
                        *score_opt = None;
                    }
                }

                let support = aggregate_haplotype_support(&score_reads, &read_scores, &score_cfg);
                if !(support.passes_margin_gate
                    || (is_somatic && support.normal_alt_vd >= min_reads_u32))
                {
                    continue;
                }
                let (tumor_accum, normal_accum) = build_sample_alt_accums(
                    &event,
                    &active_ordered,
                    &read_scores,
                    &support,
                    &score_cfg,
                    is_somatic,
                    config,
                );
                let cand = DiscoveredCandidate {
                    event,
                    support,
                    tumor_accum,
                    normal_accum,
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
    split_parent_end: Option<Pos1>,
    collector_tile_start: Pos1,
    collector_tile_end: Pos1,
    target_pos: i32,
) -> bool {
    let Some((ts, te)) = owning_range else {
        return true;
    };
    let os = split_parent_start.unwrap_or(collector_tile_start.min(ts));
    let oe = split_parent_end.unwrap_or(collector_tile_end.max(te));
    let ts_i = i32::try_from(ts.0).unwrap_or(i32::MAX);
    let te_i = i32::try_from(te.0).unwrap_or(i32::MAX);
    (ts == os || target_pos >= ts_i) && (te == oe || target_pos <= te_i)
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
            let _ = del_len >= sv_min_cap;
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
                    format!("+<dup{}>", dup_len - 100),
                    config.compat.canonical_sv_vcf_anchoring,
                )
            } else {
                (format!("+<dup{}>", (dup_len - 100).max(0)), false)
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
            } else {
                format!("-{inv_len}<inv{}>", inv_len - 100)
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
                let net_ins = alt_len.saturating_sub(ref_len).max(1);
                Ok(Some(PlantSpec {
                    target_pos: pos_i32,
                    is_insertion: true,
                    desc_key: format!("+<ins{net_ins}>"),
                    sv_tag: "INS",
                    pre_anchored_dup: false,
                }))
            } else {
                let net_del = ref_len.saturating_sub(alt_len).max(1);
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
            }
        }
    }
}

/// Canonicalizes a raw `(pos1, raw_ref, raw_alt)` allele tuple on `reference` into
/// `(canonical_pos1, ref_upper, alt_upper)` for inline `VariationData` collision checks.
fn canonicalize_on_loaded_reference(
    mut pos1: u32,
    raw_ref: &[u8],
    raw_alt: &[u8],
    do_left_align: bool,
    reference: &Reference,
    chr: &str,
    chr_len: u32,
) -> Option<CanonicalEventKey> {
    if pos1 == 0 || raw_ref.is_empty() || raw_alt.is_empty() {
        return None;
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
                let Some(raw) = reference.get_base(chr, prev) else {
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
        return None;
    }
    Some((Pos1(pos1), Vec::from(ref_b), Vec::from(alt_b)))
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
fn find_existing_inline_match(
    var_data: &VariationData,
    event: &AlignedSvEvent,
    spec: &PlantSpec,
    reference: &Reference,
    chr: &str,
    chr_len: u32,
    config: &Config,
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
        .saturating_add(32);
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

    best
}

fn scale_variation(src: &Variation, target_cnt: i32) -> Variation {
    let mut scaled = src.clone();
    let old_cnt = src.cnt;
    if target_cnt >= old_cnt || old_cnt <= 0 {
        return scaled;
    }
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
    scaled
}

fn subtract_self_ref_at_pos(
    var_data: &mut VariationData,
    pos: i32,
    ref_base_opt: Option<u8>,
    sub_tot: i32,
    sub_fwd: i32,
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
            rv.hp1 = rv.hp1.min(cap_u32);
            rv.hp2 = rv.hp2.min(cap_u32.saturating_sub(rv.hp1));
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
    let fwd = (rd_pos + 1) / 2;
    let rev = rd_pos - fwd;
    let q = MISSING_QUAL_DEFAULT_PHRED.max(config.base_qual + 5.0);
    rv.cnt = rd_pos;
    rv.fwd = fwd;
    rv.rev = rev;
    rv.hicnt = rd_pos;
    rv.locnt = 0;
    rv.pmean = 25.0 * f64::from(rd_pos);
    rv.qmean = q * f64::from(rd_pos);
    rv.mqmean = 60.0 * f64::from(rd_pos);
    rv.pstd = rd_pos >= 2;
    rv.qstd = rd_pos >= 2;
    rv
}

fn seed_fallback_wildtype_ref(
    var_data: &mut VariationData,
    pos: i32,
    scored_ref_rd: u32,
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
    if !has_ref {
        let rv = synthetic_ref_variation_from_count(rd, config);
        let slot = get_variation(&mut var_data.non_insertion_variants, pos, ref_key);
        *slot = rv;
    }
    let cov_slot = var_data.ref_coverage.entry(pos).or_insert(0);
    *cov_slot = (*cov_slot).max(rd);
}

#[expect(
    clippy::too_many_arguments,
    reason = "internal planting helper coordinates target VariationData, canonical event, spec, accumulators, and reference"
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
    let alt_cnt = accum.variation.cnt;
    if alt_cnt <= 0 {
        return false;
    }

    let existing_match =
        find_existing_inline_match(var_data, event, spec, reference, chr, chr_len, config);
    if let Some((_, _, _, existing_cnt)) = existing_match.as_ref() {
        if *existing_cnt >= alt_cnt {
            return false;
        }
    }

    let (plant_pos, plant_is_ins, plant_desc, prior_cnt) = match existing_match {
        Some((ep, eins, edesc, ecnt)) => (ep, eins, edesc, ecnt.max(0)),
        None => (spec.target_pos, spec.is_insertion, spec.desc_key.clone(), 0),
    };

    let net_new = alt_cnt.saturating_sub(prior_cnt);
    if net_new <= 0 {
        return false;
    }

    let raw_existing_cov = var_data.ref_coverage.get(&plant_pos).copied().unwrap_or(0);
    let ref_base_at_pos = u32::try_from(plant_pos)
        .ok()
        .and_then(|pu| reference.get_base(chr, pu));

    if raw_existing_cov > 0 {
        // Reconcile mapped Alt reads that already incremented `ref_coverage` and `ref_base`
        // during `CigarParser` (including soft-clipped pure-deletion reads overlapping
        // `plant_pos`), excluding `prior_cnt` reads already parsed as inline indels.
        let (self_tot_raw, self_fwd_raw, _) = accum.self_mapped_at(plant_pos);
        let net_self_tot = self_tot_raw
            .saturating_sub(prior_cnt)
            .clamp(0, net_new.min(raw_existing_cov));
        let net_self_fwd = self_fwd_raw.clamp(0, net_self_tot);

        if net_self_tot > 0 {
            subtract_self_ref_at_pos(
                var_data,
                plant_pos,
                ref_base_at_pos,
                net_self_tot,
                net_self_fwd,
            );
        }
        let cov_slot = var_data.ref_coverage.entry(plant_pos).or_insert(0);
        *cov_slot = cov_slot
            .saturating_add(net_new)
            .saturating_sub(net_self_tot)
            .max(alt_cnt);
    } else {
        if scored_ref_rd > 0 {
            seed_fallback_wildtype_ref(var_data, plant_pos, scored_ref_rd, reference, chr, config);
        }
        let rd_i32 = i32::try_from(scored_ref_rd).unwrap_or(0);
        let cov_slot = var_data.ref_coverage.entry(plant_pos).or_insert(0);
        *cov_slot = (*cov_slot).max(alt_cnt.saturating_add(rd_i32));
    }

    let reconcile = config.compat.reconcile_strand_and_hq_sums;
    let to_add = scale_variation(&accum.variation, net_new);
    let target_map = if plant_is_ins {
        &mut var_data.insertion_variants
    } else {
        &mut var_data.non_insertion_variants
    };
    let had_entry = target_map
        .get(&plant_pos)
        .and_then(|vm| vm.map.get(&plant_desc))
        .is_some();
    let vref = get_variation(target_map, plant_pos, &plant_desc);
    if !had_entry {
        vref.reset_counts_compat(reconcile);
    }
    crate::variations::util::adj_cnt(vref, &to_add, None);
    if plant_is_ins {
        vref.pre_anchored_dup = spec.pre_anchored_dup;
    }
    vref.pstd = vref.pstd || to_add.pstd || vref.cnt >= 2;
    vref.qstd = vref.qstd || to_add.qstd || vref.cnt >= 2;
    vref.tile_planted = true;

    let sv = VariationMap::get_sv(&mut var_data.non_insertion_variants, plant_pos);
    sv.r#type = spec.sv_tag.to_string();
    let mapped_net_new = accum.mapped_alt_cnt.saturating_sub(prior_cnt).min(net_new);
    let oea_net_new = net_new
        .saturating_sub(mapped_net_new)
        .min(accum.oea_alt_cnt);
    sv.splits = sv.splits.saturating_add(mapped_net_new);
    sv.pairs = sv.pairs.saturating_add(oea_net_new);
    if sv.clusters == 0 {
        sv.clusters = 1;
    }

    true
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
            cnt.fwd = rv.ref_fwd_cov.max(0);
            cnt.rev = rv.ref_rev_cov.max(0);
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

#[expect(
    clippy::too_many_arguments,
    reason = "internal somatic dedup check compares canonicalized aligned1 alleles against event"
)]
fn aligned1_already_covers_event(
    aligned1: &JavaHashMap<i32, Vars>,
    event: &AlignedSvEvent,
    target_pos: i32,
    tumor_alt_cnt: i32,
    reference: &Reference,
    chr: &str,
    chr_len: u32,
    config: &Config,
) -> bool {
    let do_left_align = canonical_left_align_enabled(config);
    let refresh_vt = config.compat.recompute_vartype_after_adj_complex;
    let indel_only_shift3 = config.compat.indel_only_shift3;
    let chr_len_i32 = i32::try_from(chr_len).unwrap_or(i32::MAX);
    let ref_ctx = Some((reference, chr, chr_len_i32));

    let scan_radius = i32::try_from(event.sv_len.unsigned_abs())
        .unwrap_or(MAX_INLINE_DEDUP_SCAN_BP)
        .min(MAX_INLINE_DEDUP_SCAN_BP)
        .saturating_add(32);
    let lo = target_pos.saturating_sub(scan_radius).max(1);
    let hi = target_pos.saturating_add(scan_radius);
    let ev_pos_i32 = i32::try_from(event.pos.0).unwrap_or(0);

    for pos in lo..=hi {
        let Some(vs) = aligned1.get(&pos) else {
            continue;
        };
        for v in &vs.variants {
            if v.pos_coverage < tumor_alt_cnt || v.null_record {
                continue;
            }
            if v.start_pos == ev_pos_i32
                && v.ref_allele.as_bytes() == event.ref_allele.as_slice()
                && v.var_allele.as_bytes() == event.alt_allele.as_slice()
            {
                return true;
            }
            if !v.var_allele.contains('<') {
                let mut norm = v.clone();
                norm.normalize_postprocess(ref_ctx, do_left_align, refresh_vt, indel_only_shift3);
                if norm.start_pos == ev_pos_i32
                    && norm.ref_allele.as_bytes() == event.ref_allele.as_slice()
                    && norm.var_allele.as_bytes() == event.alt_allele.as_slice()
                {
                    return true;
                }
            }
        }
    }
    false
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
                if populate_map {
                    existing
                        .var_desc_to_variant
                        .insert(v.description.clone(), v.clone());
                }
                *slot = v;
            }
        } else {
            if populate_map {
                existing
                    .var_desc_to_variant
                    .insert(v.description.clone(), v.clone());
            }
            existing.variants.push(v);
        }
    }
    sort_vars_slice_like_tovars(&mut existing.variants);
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::config::COMPAT_OFF;
    use crate::postprocess::somatic::somatic_post_process_at;
    use crate::reference::LoadedRegion;
    use crate::stats::FisherExact;
    use crate::sv_collect::MAX_LOGICAL_WINDOWS;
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
        clip_tail: u32,
        seq: &'static [u8],
        qual: &'static [u8],
    }

    /// Verbatim `C08-D3 SRR15006484` `57 bp` *FLT3*-ITD (`6` mutant + `4` WT reads, `RL = 120`).
    const SRR15006484_57BP_COHORT: &[ClinicalReadTuple] = &[
        ClinicalReadTuple { qname: "SRR15006484.1", flags: 83, pos: 28_034_106, mapq: 60, clip_tail: 43, seq: b"ACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGG", qual: b"EEEEEAEEEEEEEEEEEEEAAEAEEAEEEAAAEEEEEAAE<EEEEEEE<EEEEEEEEEEEEEEEAEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA" },
        ClinicalReadTuple { qname: "SRR15006484.2", flags: 99, pos: 28_034_109, mapq: 60, clip_tail: 46, seq: b"CCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAG", qual: b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEAEEEEEEEEEEEEEEEEEEE/EEEEEEEEE//EEEE6EEAEE/E/EEEEE//<AEEA/EE<AEE/A6AAAEEEEEEEE<AEE" },
        ClinicalReadTuple { qname: "SRR15006484.3", flags: 83, pos: 28_034_106, mapq: 60, clip_tail: 43, seq: b"ACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGG", qual: b"AEA<EEEAE/EEEEEEEEE/AAEEAEEEEEEEEEEEAEAEEEEAE<EEEAEEEEEEAEAEE<EE<<EEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA" },
        ClinicalReadTuple { qname: "SRR15006484.4", flags: 83, pos: 28_034_106, mapq: 60, clip_tail: 43, seq: b"ACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGG", qual: b"EEAE<<E</<<EAEEEEEEEEEA/EEE/EEE/EEEE/EAE/EE/EE/EEEEEEEEEEAE6E/EEE6/A6/EEEEE/EEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEAAAAA" },
        ClinicalReadTuple { qname: "SRR15006484.5", flags: 99, pos: 28_034_110, mapq: 60, clip_tail: 46, seq: b"CCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGC", qual: b"/AAAAEEEEAEEEEEEEE/EEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEAEEEEEEEEEEEEEE/AEEEEA/<E////A/EEEEE//AEEEA</EE/EE<EEEEE//" },
        ClinicalReadTuple { qname: "SRR15006484.6", flags: 83, pos: 28_034_106, mapq: 60, clip_tail: 43, seq: b"ACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGG", qual: b"/EEAE///EEEE<EA/EEEEE/AE/AE/A/EEEAEE/AAE/AE6A<EE</A/AEEEEEEAAEEEAAEE//EAEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEAEAAAAA" },
        ClinicalReadTuple { qname: "SRR15006418.wt1", flags: 147, pos: 28_034_081, mapq: 60, clip_tail: 0, seq: b"CCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTG", qual: b"AEEEEEEEEEEEEEEEEEEEE<EEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA" },
        ClinicalReadTuple { qname: "SRR15006418.wt2", flags: 147, pos: 28_034_081, mapq: 60, clip_tail: 0, seq: b"CCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTG", qual: b"EEEEEEEEAEEEEEAEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEAEEAEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA" },
        ClinicalReadTuple { qname: "SRR15006484.wt3", flags: 99, pos: 28_033_855, mapq: 60, clip_tail: 0, seq: b" CCCATTTTTGGGCATCTTTGTTGCTGTCCTTCCACTATACTGTACCTTTCAGCATTTTGACGGCAACCTGGATTGAGACTCCTGTTTTGCTAATTCCATAAGCTGTTGCGTTCA".trim_ascii(), qual: b"EEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA" },
        ClinicalReadTuple { qname: "SRR15006484.wt4", flags: 163, pos: 28_033_855, mapq: 60, clip_tail: 0, seq: b"CCCATTTTTGGGCATCTTTGTTGCTGTCCTTCCACTATACTGTACCTTTCAGCATTTTGACGGCAACCTGGATTGAGACTCCTGTTTTGCTAATTCCATAAGCTGTTGCGTTCATCACTTTTCCAAAAGCACCTGATCCTAGTACCTTC", qual: b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEAEEEEEEEEEAEAEEEEEEEEEEEEEAEE<EEEEEEEEEEEAEEEE<EEEEEEAEEEEAEEEEEE6EEA" },
    ];

    /// Verbatim `C08-D3 SRR15006504` `69 bp` *FLT3*-ITD (`67 bp` dup + `"GG"` spacer, `RL = 150`).
    const SRR15006504_69BP_MUT: &[ClinicalReadTuple] = &[
        ClinicalReadTuple { qname: "SRR15006504.1", flags: 83, pos: 28_034_142, mapq: 60, clip_tail: 69, seq: b"CGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTGGGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTACCATCTGTAGCTGGCTTTCATACCTAAATTGCTTCAGAGATG", qual: b"</AA//E/EEAEAE/<<///A<EEEAE//EAEAE/AA/A<EEAE/EEEEEEEEEEEEEEEEEEEAEE/EEEEEEEEAEEEEE/EEEEEEEEEEEEEE/E/EEEEEEEEEEEEEEEEE6EEEEE6EEAEEEEEEEEEEAEEEEEEEAAAAA" },
        ClinicalReadTuple { qname: "SRR15006504.2", flags: 99, pos: 28_034_142, mapq: 60, clip_tail: 69, seq: b"CGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTGGGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATATGAGCAGCCTGTCAACTGTACCATATGTTGATGGCTTTCATAGCTAAATTGATTCAGAGATG", qual: b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEA//E//E////EE////EEE<//AA/AA////<EAEE//AE///E/E/A//////E<///E/6////E/E/////A//////E///E////A///</E/E//EEA//////E" },
        ClinicalReadTuple { qname: "SRR15006504.3", flags: 147, pos: 28_034_083, mapq: 60, clip_tail: 50, seq: b"AAACTCTAAATTTTCTCTTGGAAACTCCAATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGACGTACTCATTATCTGAGGAGCCGGTCACCTGTGGGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATC", qual: b"E<E//A/<<<EAEE<EAAE<<AE//EA</EEAE/E<A/EEEA/EA</EAEEAA/AEEEEEE</EEA/E/AEEEEEEE/AEAEAA<EEAAE</EE/EEEEEE<EAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA" },
        ClinicalReadTuple { qname: "SRR15006504.4", flags: 147, pos: 28_034_083, mapq: 60, clip_tail: 50, seq: b"AAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTGGGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATC", qual: b"</AEAA//EE/////<EEE//EEEA////EE<E/EE/EAE/EAEA</EEEEEEAAEE</EE/EEAEAEEAEEEEEEEAEEEEE/E<EEEEEE6EEEE/AEE/EEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEAAAAA" },
        ClinicalReadTuple { qname: "SRR15006504.5", flags: 147, pos: 28_034_075, mapq: 60, clip_tail: 42, seq: b"TTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTGGGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTAC", qual: b"EAA<//A<E/EEA/<6AE</EEAEEAE//EEEEEA//EAEA/EEAEEE</EAEEAEEEEEE<EEEEEEE</AEA/<<A/EEEE<E/EEAE/AAAE/EE//EEEEE<AE//EEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA" },
        ClinicalReadTuple { qname: "SRR15006504.6", flags: 83, pos: 28_034_075, mapq: 60, clip_tail: 42, seq: b"TTCTTACCAAACTATAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTGGGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTAC", qual: b"EEEA////E/EEE/E//EAE///EEA/EEEEEAE/EEEEEAEEA/A/<///E/EEEEA//EEEEE/AEEEE/EEAE/E/AEEEAEEEEAEEAEEEA/EA/EEEEE//EEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEAAAAA" },
    ];

    /// Verbatim `C08-D3 SRR15006376` `75 bp` *FLT3*-ITD (`72 bp` dup + `"CAT"` spacer).
    const SRR15006376_75BP_MUT: &[ClinicalReadTuple] = &[
        ClinicalReadTuple { qname: "SRR15006376.75.1", flags: 147, pos: 28_034_044, mapq: 60, clip_tail: 40, seq: b"AAATGCTGCAGAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTCATCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAG", qual: b"A/E//EEEEE/EE//A/EAE<AE/////E///E/EEA<EA</AE<<E/E/EEEEEEEE<EAEEEE/AEEEEEEEAEEEEEEE//E//EEEEEEE/EEE/EEAAAEEEEEEAEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA" },
        ClinicalReadTuple { qname: "SRR15006376.75.2", flags: 163, pos: 28_034_110, mapq: 60, clip_tail: 75, seq: b"CCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTCATCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTAATTATCTGAGGAGACGGTCACATGTA", qual: b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEE<EEEA/EEEEAEAEEEEEAEE/AEAA//EEEE//EAEEEAE//<<EEAEEE///EAEA/<EE/EE//<EEAE/AA/<//EAE////E/EE//</EEEE//E/E/" },
        ClinicalReadTuple { qname: "SRR15006376.75.3", flags: 147, pos: 28_034_043, mapq: 60, clip_tail: 40, seq: b"TAAATGCTGCAGAAACATTTGGCACATTCCTTTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTCATCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAG", qual: b"/EEE///////EEE/EEE/</EA/E//EAA//A6/<EAEA/EEEEEEE</EAEEE//EEAE/EEEAEEE/EEEE<A/EEEAEE/EEAEEAEEEEEE/EEEEEEE/EEEEE//EEEAEEEAAEEEEEE/EEEEEEEEEEEEEEEEEAAAAA" },
        ClinicalReadTuple { qname: "SRR15006376.75.4", flags: 99, pos: 28_034_110, mapq: 60, clip_tail: 75, seq: b"CCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTCATCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTA", qual: b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEA/EEEA//EEE/E6/AEAEE/E//EE///AEE<A/EEAEE/E///AEEEEEE///66A///EE/AE//AAAEE/EA///<AAA<///E<EEA/E////6A6//EA" },
        ClinicalReadTuple { qname: "SRR15006376.75.5", flags: 147, pos: 28_034_043, mapq: 60, clip_tail: 40, seq: b"TAAATGCTGCAGAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTCATCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAG", qual: b"//EEA//A//E/<E//E//E//AE///A/</<EAA<E/6//E/E/<E//AEEEAEE<EE/A/AAAE/<AEE//E/AEEEE//EAE//AEEE/E<E/AEAEE6/AE/EEEEEE6EEEEEEEEEEEEEEEEEEEE<EEEEEEEEEEEAAAAA" },
        ClinicalReadTuple { qname: "SRR15006376.75.6", flags: 147, pos: 28_034_044, mapq: 60, clip_tail: 41, seq: b"AAATGCTGCAGAATCATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGTAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTCATCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGA", qual: b"EE//<E<E/EEEE//A//A/E<A/A/E<A</EE<AA/E/AE6EE/E////EEEE//EEE/E/AEEEEEEE/EEE/EEEE</AEE/E//A//</AE//EEEE////EA/E/A/EE/EEEEEEEEEEEEEEEEE/EEAEEEEEEAEEAAAAA" },
    ];

    /// Verbatim `C08-D3 SRR15006376` `126 bp` *FLT3*-ITD (`125 bp` dup + `"G"` spacer).
    const SRR15006376_126BP_MUT: &[ClinicalReadTuple] = &[
        ClinicalReadTuple { qname: "SRR15006376.126.1", flags: 147, pos: 28_034_110, mapq: 60, clip_tail: 66, seq: b"CCATTTGAGAGCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCGGAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAG", qual: b"E/AEE/EEEE/E<AAE/EAEAA/EEEEEE<<E/<<AAE<EEAEEAAEAEEEA<E/EEE//EAEAE//EAE/EE6EEEEEEEEEEAEE/EE/E/EEEE//EEEEAEEEEEEEE/AEEA/EEEEEEEEEEEEAAAAA" },
        ClinicalReadTuple { qname: "SRR15006376.126.2", flags: 99, pos: 28_034_090, mapq: 60, clip_tail: 30, seq: b"AAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCGGAAACATTTGGCACATTCCATTCTTACCA", qual: b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEAEEEEEEEAEEEEEEEEEEEEEEEEEEEE<E<EEEEEAEEEEEEEEEEEAEEEEEEEEAEEEEEEE6E" },
        ClinicalReadTuple { qname: "SRR15006376.126.3", flags: 147, pos: 28_034_055, mapq: 60, clip_tail: 14, seq: b"GGAGCCGGTCACCGGAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTAC", qual: b"AE<AEAAAEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA" },
        ClinicalReadTuple { qname: "SRR15006376.126.4", flags: 147, pos: 28_034_090, mapq: 60, clip_tail: 30, seq: b"AAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCGGAAACATTTGGCACATTCCATTCTTACCA", qual: b"EEEEEEEEEEEEEEEEEEEEAEEEEEEEEE<EEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEE/EEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA" },
        ClinicalReadTuple { qname: "SRR15006376.126.5", flags: 99, pos: 28_034_055, mapq: 60, clip_tail: 14, seq: b"GGAGCCGGTCACCGGAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTAC", qual: b"AAAAAEEEEEEAEEEEEAEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEE/EEEEEEEEEEEEEEEEAEEEEEEEEEAEAEEEEEEEEEEAEAEAEEEEEEEEEAEEEE/EEEEEE" },
        ClinicalReadTuple { qname: "SRR15006376.126.6", flags: 83, pos: 28_034_052, mapq: 60, clip_tail: 12, seq: b"GCAGAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCGGAAACATTTGG", qual: b"EEEEEEEEEEEEAEEEEEAEEEEEEAE/EEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA" },
    ];

    /// Verbatim `C08-D3 SRR15006376` `213 bp` *FLT3*-ITD (`206 bp` dup + `"CGGGGGT"` spacer).
    const SRR15006376_213BP_MUT: &[ClinicalReadTuple] = &[
        ClinicalReadTuple { qname: "SRR15006376.213.1", flags: 99, pos: 28_033_947, mapq: 60, clip_tail: 51, seq: b"CCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGCGGGGGTTTGCGTTCATCACTTTTCCAAAAGCACCTGATCCTAGTACCTTCCCTGCAAAGACAAATGGTGAGTACGTGCATTTTAAAGATTTTCCAATGGAAAAGA", qual: b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEE/EEEEEEEEEEEEEEEEAEEEEEEEEEAEEEEEEEEEEEEEEEEEEAEEEEEEAEEEEEEEEEEEEEEEEEEE<EEEAEEEEE/EAEEEAEEEEAEEEEEEEEEE" },
        ClinicalReadTuple { qname: "SRR15006376.213.2", flags: 83, pos: 28_033_947, mapq: 60, clip_tail: 38, seq: b"TCATATTCATATTCTCTGAAATCAACGTAGAAGCGGGGGTTTGCGTTCATCACTTTTCCAAAAGCACCTGATCCTAGTACCTTCCCTGCAAAGACAAATGGTGAGTACGTGCATTTTAAAGATTTTCCAATGGAAAAGAAATGCTGCAGA", qual: b"EEEEE<EEE<EAAEEEAEEEAEEEEEEEEEE<EE<EEEEEEAEEA//EEE<AEEEEE/EEEAEEEEEAEE/EEEEEAEEEEEEEEE/EEEEEEEEEEEEEEAEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEAEA6AAA" },
        ClinicalReadTuple { qname: "SRR15006376.213.3", flags: 163, pos: 28_034_056, mapq: 60, clip_tail: 53, seq: b"GAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGCGGGGGTTTGCGTTCATCACTTTTCCAAAAGCACCTGATCCTAGTACCTTC", qual: b"AAAAAEEEEEEEEEEEEEEEEE<EEEEEEEEEEEEEEEEEAAEEEEEEEEEAEEAEEEEEEEEEEEEEEEAEEAEEEAEEEEEEEEEEEEEEEEEEEEEEEAAEEEEEEEAEEAEAEAEAEEEEAEAEAEEEE</AEEEEEEEEEEEEE" },
        ClinicalReadTuple { qname: "SRR15006376.213.4", flags: 99, pos: 28_034_100, mapq: 60, clip_tail: 97, seq: b"CTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGCGGGGGTTTGCGTTCATCACTTTTCCAAAAGCACCTGATCCTAGTACCTTCCCTGCAAAGACAAATGGTGAGTACGTGCATTTTAAAGATTTT", qual: b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEE6EEE/EEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEAEEEEEEEEEEEEEEAEAEE/EEEEEEEEAAAEEEEEEEEEEEEEEEEEEEA<EAAEAEAE" },
        ClinicalReadTuple { qname: "SRR15006376.213.5", flags: 99, pos: 28_033_947, mapq: 60, clip_tail: 50, seq: b"CCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGCGGGGGTTTGCGTTCATCACTTTTCCAAAAGCACCTGATCCTAGTACCTTCCCTGCAAAGACAAATGGTGAGTACGTGCATTTTAAAGATTTTCCAATGGAAAAGAA", qual: b"AAAAAEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEE<EEAEEEEEEEEEEEEEEEEEE66EEAEEEEEEEEEEEEEEEEEEEEEEEEEEE//EEEEEEEEE<EEEEEEEAE<EEEEEE" },
        ClinicalReadTuple { qname: "SRR15006376.213.6", flags: 99, pos: 28_034_100, mapq: 60, clip_tail: 97, seq: b"CTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGCGGGGGTTTGCGTTCATCACTTTTCCAAAAGCACCTGATCCTAGTACCTTCCCTGCAAAGACAAATGGTGAGTACGTGCATTTTAAAGATTTT", qual: b"AAAAAEEEEEEEEEAEE/EEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEAEEEEEEEEE<EEEEAEEEEEEAEEEEAEEEEEEEEEAE<6EEEEEEEEEEEAAEEEAEAEE<EEEEE<EEEEEAAEEAAEEE" },
    ];

    /// Verbatim `C06-D4 SRR30868984` Type-1 *CALR* `52D` (`6` mutant + `3` breakpoint-spanning WT reads).
    const SRR30868984_CALR_52D: &[ClinicalReadTuple] = &[
        ClinicalReadTuple { qname: "SRR30868984.1", flags: 99, pos: 12_943_696, mapq: 60, clip_tail: 95, seq: b"GTGTGCTCTGCCTGCAGGCAGCAGAGAAACAAATGAAGGACAAACAGGACGAGGAGCAGAGGACAAGGAGGATGATGAGGACAAAGATGAGGATGAGGAGGATGAGGAGGACAAGGAGGAAGATGAGGAGGAAGATGTCCCCGGCCAGGC", qual: b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF" },
        ClinicalReadTuple { qname: "SRR30868984.2", flags: 99, pos: 12_943_696, mapq: 60, clip_tail: 95, seq: b"GTGTGCTCTGCCTGCAGGCAGCAGAGAAACAAATGAAGGACAAACAGGACGAGGAGCAGAGGACAAGGAGGATGATGAGGACAAAGATGAGGATGAGGAGGATGAGGAGGACAAGGAGGAAGATGAGGAGGAAGATGTCCCCGGCCAGGC", qual: b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFAFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF" },
        ClinicalReadTuple { qname: "SRR30868984.3", flags: 99, pos: 12_943_696, mapq: 60, clip_tail: 95, seq: b"GTGTGCTCTGCCTGCAGGCAGCAGAGAAACAAATGAAGGACAAACAGGACGAGGAGCAGAGGACAAGGAGGATGATGAGGACAAAGATGAGGATGAGGAGGATGAGGAGGACAAGGAGGAAGATGAGGAGGAAGATGTCCCCGGCCAGGC", qual: b"AFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFAFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF" },
        ClinicalReadTuple { qname: "SRR30868984.4", flags: 97, pos: 12_943_696, mapq: 60, clip_tail: 95, seq: b"GTGTGCTCTGCCTGCAGGCAGCAGAGAAACAAATGAAGGACAAACAGGACGAGGAGCAGAGGACAAGGAGGATGATGAGGACAAAGATGAGGATGAGGAGGATGAGGAGGACAAGGAGGAAGATGAGGAGGAAGATGTCCCCGGCCAGGC", qual: b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF6FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF" },
        ClinicalReadTuple { qname: "SRR30868984.5", flags: 163, pos: 12_943_696, mapq: 60, clip_tail: 95, seq: b"GTGTGCTCTGCCTGCAGGCAGCAGAGAAACAAATGAAGGACAAACAGGACGAGGAGCAGAGGACAAGGAGGATGATGAGGACAAAGATGAGGATGAGGAGGATGAGGAGGACAAGGAGGAAGATGAGGAGGAAGATGTCCCCGGCCAGGC", qual: b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF=FF=FFFF" },
        ClinicalReadTuple { qname: "SRR30868984.6", flags: 99, pos: 12_943_696, mapq: 60, clip_tail: 95, seq: b"GTGTGCTCTGCCTGCAGGCAGCAGAGAAACAAATGAAGGACAAACAGGACGAGGAGCAGAGGACAAGGAGGATGATGAGGACAAAGATGAGGATGAGGAGGATGAGGAGGACAAGGAGGAAGATGAGGAGGAAGATGTCCCCGGCCAGGG", qual: b"AFFFFFFFFFFFFFFFFFFFFFFFFFF=FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFAFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF" },
        ClinicalReadTuple { qname: "SRR30868984.wt1", flags: 99, pos: 12_943_705, mapq: 60, clip_tail: 0, seq: b"GCCTGCAGGCAGCAGAGAAACAAATGAAGGACAAACAGGACGAGGAGCAGAGGCTTAAGGAGGAGGAAGAAGACAAGAAACGCAAAGAGGAGGAGGAGGCAGAGGACAAGGAGGATGATGAGGACAAAGATGAGGATGAGGAGGATGAGGA", qual: b"FAFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFAFFFFFFFFFFFFFFFFFFFFFF6FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF" },
        ClinicalReadTuple { qname: "SRR30868984.wt2", flags: 99, pos: 12_943_705, mapq: 60, clip_tail: 0, seq: b"GCCTGCAGGCAGCAGAGAAACAAATGAAGGACAAACAGGACGAGGAGCAGAGGCTTAAGGAGGAGGAAGAAGACAAGAAACGCAAAGAGGAGGAGGAGGCAGAGGACAAGGAGGATGATGAGGACAAAGATGAGGATGAGGAGGATGAGGA", qual: b"AAFFFFFFFFFFFFFFFFFFFFFFFFFFFF6FFFFFFFF6FFFFFFFFFFFFFFAFFFFFFFFFFFFFFFFFFFFFFFF6FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFAFAFFFFFFFFFFFFFA" },
        ClinicalReadTuple { qname: "SRR30868984.wt3", flags: 99, pos: 12_943_705, mapq: 60, clip_tail: 0, seq: b"GCCTGCAGGCAGCAGAGAAACAAATGAAGGACAAACAGGACGAGGAGCAGAGGCTTAAGGAGGAGGAAGAAGACAAGAAACGCAAAGAGGAGGAGGAGGCAGAGGACAAGGAGGATGATGAGGACAAAGATGAGGATGAGGAGGATGAGGA", qual: b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF" },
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
        let seq_len = t.seq.len() as u32;
        let cigar = if t.clip_tail > 0 && t.clip_tail < seq_len {
            vec![
                (seq_len - t.clip_tail, CigarKind::Match),
                (t.clip_tail, CigarKind::SoftClip),
            ]
        } else {
            vec![(seq_len, CigarKind::Match)]
        };
        let r_span = if t.clip_tail > 0 && t.clip_tail < seq_len {
            seq_len - t.clip_tail
        } else {
            seq_len
        };
        SamRecord {
            name: t.qname.as_bytes().to_vec(),
            flags: t.flags,
            reference_name: Some(chr.to_string()),
            alignment_start: Some(Pos1(t.pos)),
            alignment_end: Some(Pos1(t.pos + r_span - 1)),
            mapping_quality: Some(t.mapq),
            cigar,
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
                clip_tail: 0,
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
}
