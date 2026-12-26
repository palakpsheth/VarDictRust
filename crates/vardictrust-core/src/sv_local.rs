//! Opt-in local structural variant orchestration (`--sv=local|graph|full`).
//!
//! Coordinates [`crate::sv_sink::BinDensityTracker`], [`crate::sv_collect::LocalSvCollector`],
//! [`crate::sv_asm::assemble_local_contigs`], [`crate::sv_align::align_contig_to_ref`], and
//! [`crate::sv_score::score_event_reads`] behind the opt-in `--sv=local` pipeline hook without
//! perturbing default `--compat=vardictjava` calling behavior.

use std::collections::HashMap;

use crate::bam::SamRecord;
use crate::config::Config;
use crate::javamap::JavaHashMap;
use crate::reference::Reference;
use crate::regions::Region;
use crate::sv_collect::{LocalSvCollector, SampleColor};
use crate::sv_sink::BinDensityTracker;
use crate::tovars::CompactRefSite;
use crate::types::{Pos1, VardictError};
use crate::variations::{VariationData, Vars};

/// Per-tile state carried across record streaming for opt-in `--sv=local|graph|full`.
#[allow(dead_code)]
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
#[allow(dead_code)]
pub(crate) fn new_local_sv_context(
    _chr: &str,
    _tile_start: Pos1,
    _tile_end: Pos1,
    _config: &Config,
) -> Result<LocalSvContext, VardictError> {
    Err(VardictError::Unsupported(
        "sv_local::new_local_sv_context stub (implemented by p2b-author-local)".to_string(),
    ))
}

/// Streams a single mapped or placed-OEA alignment record into `ctx`.
#[allow(dead_code)]
pub(crate) fn observe_record_for_local_sv(
    _ctx: &mut LocalSvContext,
    _record: &SamRecord,
    _color: SampleColor,
    _config: &Config,
) {
}

/// Runs single-sample local assembly, alignment, scoring, and planting into `var_data`.
///
/// # Errors
/// Propagates reference-loading, assembly, alignment, or scoring errors.
#[allow(dead_code)]
pub(crate) fn run_local_sv_single(
    _ctx: &LocalSvContext,
    _var_data: &mut VariationData,
    _reference: &mut Reference,
    _chr: &str,
    _chr_len: u32,
    _config: &Config,
) -> Result<LocalSvSummary, VardictError> {
    Ok(LocalSvSummary::default())
}

/// Runs joint Tumor+Normal colored local assembly, scoring, and somatic planting.
///
/// # Errors
/// Propagates reference-loading, assembly, alignment, or scoring errors.
#[allow(dead_code)]
pub(crate) fn run_local_sv_somatic(
    _ctx: &LocalSvContext,
    _ref_sites1: &rustc_hash::FxHashMap<i32, CompactRefSite>,
    _aligned1: &mut JavaHashMap<i32, Vars>,
    _var_data2: &mut VariationData,
    _reference: &mut Reference,
    _builder_region: &Region,
    _chromosomes_lengths: &HashMap<String, usize>,
    _config: &Config,
) -> Result<LocalSvSummary, VardictError> {
    Ok(LocalSvSummary::default())
}
