//! Somatic post-processing module — determines somatic STATUS for paired samples.
//!
//! Ports `SomaticPostProcessModule.java` from VarDictJava v1.8.3.
//! Compares variants from two BAM files (tumor=BAM1, normal=BAM2) and
//! determines the somatic STATUS (StrongSomatic, LikelySomatic, Germline,
//! LikelyLOH, AFDiff, SampleSpecific, Deletion, StrongLOH).

use crate::config::Config;
use crate::javamap::JavaHashMap;
use crate::regions::Region;
use crate::types::VardictError;
use crate::variations::{Variant, Vars};

/// Callback that runs the full pipeline (pileup→realign→SV→tovars) on both BAMs
/// combined over a given region, returning aligned variants keyed by position
/// while updating the shared `splice` set and `max_read_length` in place
/// (`SomaticPostProcessModule.java:198-200, 303-311, 398-406`).
#[deprecated(since = "1.0.10", note = "use PositionPipelineFn")]
pub type PipelineFn<'a> = dyn Fn(
        &Region,
        &mut rustc_hash::FxHashSet<String>,
        &mut i32,
    ) -> Result<JavaHashMap<i32, Vars>, VardictError>
    + 'a;

/// Single-position combine callback returning finalized [`Vars`] only at `target_pos`
/// (the outer `aligned_variants` pileup map key, `SomaticPostProcessModule.java:198,307,408`).
pub type PositionPipelineFn<'a> = dyn Fn(
        &Region,
        &mut rustc_hash::FxHashSet<String>,
        &mut i32,
        i32,
    ) -> Result<Option<Vars>, VardictError>
    + 'a;

// STATUS constants matching VarDictJava's SomaticPostProcessModule
const STRONG_SOMATIC: &str = "StrongSomatic";

/// Ports `Patterns.MINUS_NUM_NUM` = `-\d\d` (unanchored find).
fn minus_num_num_find(desc: &str) -> bool {
    desc.as_bytes()
        .windows(3)
        .any(|w| matches!(w, [b'-', d1, d2] if d1.is_ascii_digit() && d2.is_ascii_digit()))
}
const SAMPLE_SPECIFIC: &str = "SampleSpecific";
const DELETION: &str = "Deletion";
const LIKELY_LOH: &str = "LikelyLOH";
const GERMLINE: &str = "Germline";
const STRONG_LOH: &str = "StrongLOH";
const LIKELY_SOMATIC: &str = "LikelySomatic";
const AF_DIFF: &str = "AFDiff";
const COMPLEX: &str = "Complex";
const SNV: &str = "SNV";

#[inline]
pub(crate) fn is_suppressed_weak_split_inv(config: &Config, v: &Variant) -> bool {
    let weak = config.compat.sv_filter_weak_unpaired_split_inv
        && !config.is_long_read_preset()
        && v.weak_unpaired_split_inv
        && v.pos_coverage < config.weak_split_inv_floor();
    let long = config.compat.sv_filter_long_unpaired_split_inv
        && !config.is_long_read_preset()
        && config.amplicon.is_none()
        && v.long_unpaired_split_inv;
    weak || long
}

#[inline]
pub(crate) fn is_suppressed_somatic_weak_split_inv(config: &Config, sv: &SomaticVariant) -> bool {
    match sv.status.as_str() {
        STRONG_SOMATIC | SAMPLE_SPECIFIC => is_suppressed_weak_split_inv(config, &sv.variant1),
        STRONG_LOH | DELETION => sv
            .variant2
            .as_ref()
            .is_some_and(|v2| is_suppressed_weak_split_inv(config, v2)),
        _ => false,
    }
}

/// Build a zero-tumor placeholder carrying BAM1 reference counts (when `v1_opt` is present)
/// plus `v2_drop` allele, repeat, flanking-sequence, hotspot, and hybrid-platform metadata.
fn build_dropped_v2_placeholder(
    config: &Config,
    v1_opt: Option<&Vars>,
    v2_drop: &Variant,
    vtype: &str,
    ref_ctx: RefCtx<'_>,
) -> Variant {
    let mut tumor = if let Some(v1) = v1_opt {
        let mut t = build_var_for_print_from_v1_compat(
            v1,
            config.compat.reconcile_vd_dp,
            config.compat.reconcile_rd_vd_dp,
            config.compat.reconcile_strand_and_hq_sums,
            config.compat.exact_binary_half_even,
        );
        if config.compat.complex_non_conflicting_ref_depth
            && v2_drop.is_sw52_complex_origin_candidate()
        {
            if let Some(st) =
                crate::variations::ComplexConflictSpan::from_normalized_alleles_with_ref(
                    v2_drop.start_pos,
                    v2_drop.end_pos,
                    &v2_drop.ref_allele,
                    &v2_drop.var_allele,
                    ref_ctx,
                )
                .and_then(|sp| v1.lookup_complex_span_ref(sp))
            {
                crate::complex_ref::apply_span_stats_to_placeholder(&mut t, st, config);
                reconcile_variant_dp_with_tie(
                    &mut t,
                    config.compat.reconcile_vd_dp,
                    config.compat.reconcile_rd_vd_dp,
                    config.compat.reconcile_strand_and_hq_sums,
                    config.compat.exact_binary_half_even,
                );
            }
        }
        t
    } else {
        Variant::new()
    };
    tumor.start_pos = v2_drop.start_pos;
    tumor.end_pos = v2_drop.end_pos;
    tumor.ref_allele = v2_drop.ref_allele.clone();
    tumor.var_allele = v2_drop.var_allele.clone();
    tumor.var_type = vtype.to_string();
    tumor.shift3 = v2_drop.shift3;
    tumor.msi = v2_drop.msi;
    tumor.msint = v2_drop.msint;
    tumor.own_msi = v2_drop.own_msi;
    tumor.left_seq = v2_drop.left_seq.clone();
    tumor.right_seq = v2_drop.right_seq.clone();
    tumor.is_hotspot = v2_drop.is_hotspot;
    tumor.plat_stats = v2_drop.plat_stats.clone();
    tumor
}

/// Output of somatic post-processing: a paired variant with its STATUS.
#[derive(Debug, Clone)]
pub struct SomaticVariant {
    /// Variant from BAM1 (tumor).
    pub variant1: Variant,
    /// Variant from BAM2 (normal). None if sample-specific (no coverage in BAM2).
    pub variant2: Option<Variant>,
    /// Somatic STATUS string.
    pub status: String,
    /// SV info from BAM1.
    pub sv1: String,
    /// SV info from BAM2.
    pub sv2: String,
    /// Whether Java's endVariant (source of left/right seq, shift3, msi, msint)
    /// is variant2 (true) or variant1 (false).
    pub end_is_variant2: bool,
    /// Amplicon concordance for BAM1 (tumor) when paired somatic amplicon mode is active (`AstraZeneca-NGS/VarDictJava#378`).
    pub tumor_amplicon: Option<crate::config::AmpliconConcordance>,
    /// Amplicon concordance for BAM2 (normal) when paired somatic amplicon mode is active (`AstraZeneca-NGS/VarDictJava#378`).
    pub normal_amplicon: Option<crate::config::AmpliconConcordance>,
    /// Normal-sample locus reference variant retained only when `CompatProfile::somatic_reconcile_split_alleles`
    /// (`Switch 36`) is active (`None` under default `--compat=vardictjava`) so cross-position
    /// `determinate_type` preserves `is_good_var` mapping-quality checks against `v2.ref_variant`.
    pub v2_ref_variant: Option<Box<Variant>>,
}

impl SomaticVariant {
    #[inline]
    pub(crate) fn approx_heap_bytes(&self) -> usize {
        self.variant1
            .approx_heap_bytes()
            .saturating_add(self.variant2.as_ref().map_or(0, Variant::approx_heap_bytes))
            .saturating_add(self.status.capacity())
            .saturating_add(self.sv1.capacity())
            .saturating_add(self.sv2.capacity())
            .saturating_add(self.v2_ref_variant.as_deref().map_or(0, |v| {
                std::mem::size_of::<Variant>().saturating_add(v.approx_heap_bytes())
            }))
    }
}

#[inline]
fn has_1bp_upstream_symbolic_sv(vars: Option<&Vars>, upstream_pos: i32) -> bool {
    upstream_pos >= 1
        && vars.is_some_and(|vs| {
            vs.variants.iter().any(|v| {
                v.start_pos == upstream_pos
                    && v.var_allele.starts_with('<')
                    && v.end_pos > v.start_pos
            })
        })
}

fn collect_sorted_region_positions(
    config: &Config,
    region: &Region,
    aligned_variants_bam1: &JavaHashMap<i32, Vars>,
    aligned_variants_bam2: &JavaHashMap<i32, Vars>,
) -> Vec<i32> {
    let upstream_sv_pos = if config.compat.canonical_sv_vcf_anchoring && region.start.0 > 1 {
        i32::try_from(region.start.0 - 1).ok()
    } else {
        None
    };
    let include_upstream = upstream_sv_pos.is_some_and(|up| {
        has_1bp_upstream_symbolic_sv(aligned_variants_bam1.get(&up), up)
            || has_1bp_upstream_symbolic_sv(aligned_variants_bam2.get(&up), up)
    });
    let mut all_positions: Vec<i32> = aligned_variants_bam1
        .keys()
        .chain(aligned_variants_bam2.keys())
        .copied()
        .filter(|&p| {
            (include_upstream && Some(p) == upstream_sv_pos)
                || u32::try_from(p).is_ok_and(|pu| pu >= region.start.0 && pu <= region.end.0)
        })
        .collect();
    all_positions.sort_unstable();
    all_positions.dedup();
    all_positions
}

type RefCtx<'a> = Option<(&'a crate::reference::Reference, &'a str, i32)>;
type NormAlleleKey = (i32, i32, String, String);

#[inline]
fn norm_allele_key_from_variant(v: &Variant) -> NormAlleleKey {
    (
        v.start_pos,
        v.symbolic_sv_discriminant(),
        v.ref_allele.clone(),
        v.var_allele.clone(),
    )
}

#[inline]
fn norm_keys_contains_variant(keys: &[NormAlleleKey], v: &Variant) -> bool {
    let match_disc = v.var_allele.starts_with('<');
    let disc = v.symbolic_sv_discriminant();
    keys.iter().any(|(p, e, r, var_a)| {
        *p == v.start_pos
            && r.as_str() == v.ref_allele
            && var_a.as_str() == v.var_allele
            && (!match_disc || *e == disc)
    })
}

fn build_somatic_pileup_ref_row(
    config: &Config,
    ref1: Option<Variant>,
    ref2: Option<Variant>,
    sv1: String,
    sv2: String,
) -> Option<SomaticVariant> {
    let exact_tie = config.compat.exact_binary_half_even;
    match (ref1, ref2) {
        (Some(mut r1), Some(mut r2)) => {
            r1.var_type = String::new();
            r2.var_type = String::new();
            reconcile_variant_dp_with_tie(
                &mut r1,
                config.compat.reconcile_vd_dp,
                config.compat.reconcile_rd_vd_dp,
                config.compat.reconcile_strand_and_hq_sums,
                exact_tie,
            );
            reconcile_variant_dp_with_tie(
                &mut r2,
                config.compat.reconcile_vd_dp,
                config.compat.reconcile_rd_vd_dp,
                config.compat.reconcile_strand_and_hq_sums,
                exact_tie,
            );
            Some(SomaticVariant {
                variant1: r1,
                variant2: Some(r2),
                status: GERMLINE.to_string(),
                sv1,
                sv2,
                end_is_variant2: true,
                tumor_amplicon: None,
                normal_amplicon: None,
                v2_ref_variant: None,
            })
        }
        (Some(mut r1), None) => {
            r1.var_type = String::new();
            reconcile_variant_dp_with_tie(
                &mut r1,
                config.compat.reconcile_vd_dp,
                config.compat.reconcile_rd_vd_dp,
                config.compat.reconcile_strand_and_hq_sums,
                exact_tie,
            );
            Some(SomaticVariant {
                variant1: r1,
                variant2: None,
                status: SAMPLE_SPECIFIC.to_string(),
                sv1,
                sv2: String::new(),
                end_is_variant2: false,
                tumor_amplicon: None,
                normal_amplicon: None,
                v2_ref_variant: None,
            })
        }
        (None, Some(mut r2)) => {
            r2.var_type = String::new();
            reconcile_variant_dp_with_tie(
                &mut r2,
                config.compat.reconcile_vd_dp,
                config.compat.reconcile_rd_vd_dp,
                config.compat.reconcile_strand_and_hq_sums,
                exact_tie,
            );
            let mut tumor = Variant::new();
            tumor.start_pos = r2.start_pos;
            tumor.end_pos = r2.end_pos;
            tumor.ref_allele = r2.ref_allele.clone();
            tumor.var_allele = r2.var_allele.clone();
            tumor.var_type = String::new();
            tumor.shift3 = r2.shift3;
            tumor.msi = r2.msi;
            tumor.msint = r2.msint;
            tumor.own_msi = r2.own_msi;
            tumor.left_seq = r2.left_seq.clone();
            tumor.right_seq = r2.right_seq.clone();
            Some(SomaticVariant {
                variant1: tumor,
                variant2: Some(r2),
                status: DELETION.to_string(),
                sv1: String::new(),
                sv2,
                end_is_variant2: true,
                tumor_amplicon: None,
                normal_amplicon: None,
                v2_ref_variant: None,
            })
        }
        (None, None) => None,
    }
}

#[derive(Clone, Copy)]
struct AuditCtx<'a> {
    region: &'a Region,
    strict_bounds: Option<&'a [(i32, i32)]>,
    owner_range: Option<crate::pre_vcf_audit::TileOwnerRange>,
}

#[expect(
    clippy::too_many_arguments,
    reason = "internal somatic drop-audit helper threads position, matched normal lookup, reference context, and tile owner metadata"
)]
fn audit_dropped_v1_var(
    audit: &crate::pre_vcf_audit::PreVcfAuditCollector,
    config: &Config,
    position: i32,
    v1_var: &Variant,
    v2: &Vars,
    v2_desc_index: Option<&V2DescIndex>,
    ref_ctx: RefCtx<'_>,
    audit_ctx: Option<AuditCtx<'_>>,
) {
    let Some(ctx) = audit_ctx else {
        return;
    };
    if v1_var.ref_allele == v1_var.var_allele {
        return;
    }
    let matched_v2 = lookup_v2_by_desc(v2, v2_desc_index, &v1_var.description);
    let v1_ok = audit.may_accept_pre_norm(v1_var, config, Some(&ctx.region.chr));
    let v2_ok = matched_v2.is_some_and(|v2_cand| {
        v2_cand.ref_allele != v2_cand.var_allele
            && audit.may_accept_pre_norm(v2_cand, config, Some(&ctx.region.chr))
    });
    if !v1_ok && !v2_ok {
        return;
    }
    let (status, v2_opt) = match matched_v2 {
        Some(v2_cand) => {
            let status = if v2_cand.pos_coverage > 0 {
                if is_fallback_likely_loh(config, v1_var, v2_cand) {
                    LIKELY_LOH
                } else {
                    GERMLINE
                }
            } else {
                STRONG_SOMATIC
            };
            (status, Some(v2_cand.clone()))
        }
        None => (SAMPLE_SPECIFIC, None),
    };
    let sv = SomaticVariant {
        variant1: v1_var.clone(),
        variant2: v2_opt,
        status: status.to_string(),
        sv1: String::new(),
        sv2: String::new(),
        end_is_variant2: matched_v2.is_some(),
        tumor_amplicon: None,
        normal_amplicon: None,
        v2_ref_variant: None,
    };
    audit.capture_somatic_variant(
        position,
        sv,
        ctx.region,
        config,
        ref_ctx,
        ctx.strict_bounds,
        ctx.owner_range,
    );
}

#[expect(
    clippy::too_many_arguments,
    reason = "internal somatic position dispatcher threads optional combine callback, reference context, and PreVcfDrop audit metadata"
)]
fn dispatch_somatic_position(
    config: &Config,
    position: i32,
    v1: Option<std::borrow::Cow<'_, Vars>>,
    v2: Option<std::borrow::Cow<'_, Vars>>,
    region: &Region,
    splice: &mut std::borrow::Cow<'_, rustc_hash::FxHashSet<String>>,
    results: &mut Vec<SomaticVariant>,
    pipeline: Option<&PositionPipelineFn<'_>>,
    max_read_length: &mut i32,
    ref_ctx: RefCtx<'_>,
    audit_ctx: Option<AuditCtx<'_>>,
) {
    let pre_len = results.len();
    let preserve_shifted_ref = config.pileup && config.compat.pileup_preserve_shifted_ref;
    let saved_refs = if preserve_shifted_ref {
        let r1 = v1
            .as_deref()
            .and_then(|vs| vs.ref_variant.as_ref())
            .filter(|rv| rv.start_pos == position)
            .cloned();
        let r2 = v2
            .as_deref()
            .and_then(|vs| vs.ref_variant.as_ref())
            .filter(|rv| rv.start_pos == position)
            .cloned();
        let sv1 = v1.as_deref().map_or_else(String::new, |vs| vs.sv.clone());
        let sv2 = v2.as_deref().map_or_else(String::new, |vs| vs.sv.clone());
        Some((r1, r2, sv1, sv2))
    } else {
        None
    };
    match (v1, v2) {
        (None, None) => {}
        (None, Some(v2)) => {
            // No coverage for sample 1 → Deletion
            calling_for_one_sample(
                config, position, v2, true, DELETION, splice, ref_ctx, audit_ctx, results,
            );
        }
        (Some(v1), None) => {
            // No coverage for sample 2 → SampleSpecific
            calling_for_one_sample(
                config,
                position,
                v1,
                false,
                SAMPLE_SPECIFIC,
                splice,
                ref_ctx,
                audit_ctx,
                results,
            );
        }
        (Some(v1), Some(v2)) => {
            // Both samples have coverage
            calling_for_both_samples_with_ref(
                config,
                position,
                v1,
                v2,
                &region.chr,
                splice,
                results,
                pipeline,
                max_read_length,
                ref_ctx,
                audit_ctx,
            );
        }
    }
    if u32::try_from(position).is_ok_and(|pu| pu < region.start.0) {
        let mut idx = pre_len;
        while idx < results.len() {
            let keep = results.get(idx).is_some_and(|sv| {
                sv.variant1.start_pos >= 1
                    && sv.variant1.var_allele.starts_with('<')
                    && sv.variant1.end_pos > sv.variant1.start_pos
            });
            if keep {
                idx += 1;
            } else {
                results.remove(idx);
            }
        }
    }
    if let Some((r1, r2, sv1, sv2)) = saved_refs {
        if u32::try_from(position).is_ok_and(|pu| pu >= region.start.0 && pu <= region.end.0)
            && results.len() > pre_len
            && !results
                .get(pre_len..)
                .is_some_and(|s| s.iter().any(|sv| sv.variant1.start_pos == position))
        {
            if let Some(ref_row) = build_somatic_pileup_ref_row(config, r1, r2, sv1, sv2) {
                results.push(ref_row);
                if let Some(s) = results.get_mut(pre_len..) {
                    if config.compat.coordinate_sorted_vars {
                        s.sort_by_key(|sv| sv.variant1.start_pos);
                    } else if !s.is_empty() {
                        s.rotate_right(1);
                    }
                }
            }
        }
    } else if !config.pileup
        && config.compat.recompute_vartype_after_adj_complex
        && !crate::variations::canonical_left_align_enabled(config)
        && results.len().saturating_sub(pre_len) > 1
    {
        let mut pos_tail = results.split_off(pre_len);
        if config.compat.somatic_reconcile_split_alleles {
            accumulate_split_allele_orientations_slice(&mut pos_tail);
        }
        dedup_somatic_same_class_slice(&mut pos_tail);
        results.extend(pos_tail);
    }
}

/// Check whether `sv` falls inside `bounds` under `CompatProfile::strict_region_bounds`
/// (`AstraZeneca-NGS/VarDictJava#369`), also retaining 1-bp-upstream-anchored symbolic SVs
/// (`<DUP>`, `<INV>`, `<DEL>`) starting at `bp == region.start` (`start_pos == bp - 1`)
/// when `CompatProfile::canonical_sv_vcf_anchoring` (`clintval/vartovcf#192`) is active.
#[inline]
fn somatic_variant_within_strict_bounds(
    config: &Config,
    bounds: &[(i32, i32)],
    sv: &SomaticVariant,
) -> bool {
    crate::variant_within_strict_bounds(
        bounds,
        &sv.variant1,
        config.compat.canonical_sv_vcf_anchoring,
    )
}

/// Performs somatic analysis of variants from both samples (BAM1 and BAM2)
/// using a single-position combine callback [`PositionPipelineFn`].
///
/// Merges all positions from both samples' aligned variants, then for each
/// position in the region determines the somatic STATUS.
///
/// Ports `SomaticPostProcessModule.accept()`.
pub fn somatic_post_process_at(
    config: &Config,
    region: &Region,
    aligned_variants_bam1: &JavaHashMap<i32, Vars>,
    aligned_variants_bam2: &JavaHashMap<i32, Vars>,
    splice: &rustc_hash::FxHashSet<String>,
    pipeline: Option<&PositionPipelineFn<'_>>,
    max_read_length: i32,
) -> Vec<SomaticVariant> {
    let mut results = Vec::new();
    let mut origin_positions = Vec::new();
    let mut splice: std::borrow::Cow<'_, rustc_hash::FxHashSet<String>> =
        std::borrow::Cow::Borrowed(splice);
    let mut max_read_length = max_read_length;

    let all_positions = collect_sorted_region_positions(
        config,
        region,
        aligned_variants_bam1,
        aligned_variants_bam2,
    );

    for position in all_positions {
        let v1 = aligned_variants_bam1
            .get(&position)
            .map(std::borrow::Cow::Borrowed);
        let v2 = aligned_variants_bam2
            .get(&position)
            .map(std::borrow::Cow::Borrowed);
        dispatch_somatic_position(
            config,
            position,
            v1,
            v2,
            region,
            &mut splice,
            &mut results,
            pipeline,
            &mut max_read_length,
            None,
            None,
        );
        origin_positions.resize(results.len(), position);
    }

    let mut tagged: Vec<(i32, SomaticVariant)> =
        origin_positions.into_iter().zip(results).collect();
    finalize_somatic_post_passes_tagged(config, &splice, &mut tagged);

    if config.compat.strict_region_bounds {
        let single_bounds = crate::region_bounds_i32(region);
        tagged.retain(|(_, sv)| somatic_variant_within_strict_bounds(config, &single_bounds, sv));
    }

    tagged.into_iter().map(|(_, sv)| sv).collect()
}

/// Owned fast-path counterpart of [`somatic_post_process_at`], extracting per-position
/// [`Vars`] via `get_mut(&position).map(std::mem::take)` to move [`Variant`] and SV
/// strings without cloning on hot somatic paths.
#[cfg(test)]
pub(crate) fn somatic_post_process_owned(
    config: &Config,
    region: &Region,
    aligned_variants_bam1: JavaHashMap<i32, Vars>,
    aligned_variants_bam2: JavaHashMap<i32, Vars>,
    splice: &rustc_hash::FxHashSet<String>,
    pipeline: Option<&PositionPipelineFn<'_>>,
    max_read_length: i32,
) -> Vec<SomaticVariant> {
    let single_bounds = crate::region_bounds_i32(region);
    somatic_post_process_owned_with_bounds(
        config,
        region,
        aligned_variants_bam1,
        aligned_variants_bam2,
        splice,
        pipeline,
        max_read_length,
        config
            .compat
            .strict_region_bounds
            .then_some(single_bounds.as_slice()),
    )
}

/// Owned fast-path counterpart of [`somatic_post_process_at`] using pre-merged chromosome
/// target intervals when `strict_bounds` is supplied (`#369`, `AR-4`).
#[cfg(test)]
pub(crate) fn somatic_post_process_owned_with_bounds(
    config: &Config,
    region: &Region,
    aligned_variants_bam1: JavaHashMap<i32, Vars>,
    aligned_variants_bam2: JavaHashMap<i32, Vars>,
    splice: &rustc_hash::FxHashSet<String>,
    pipeline: Option<&PositionPipelineFn<'_>>,
    max_read_length: i32,
    strict_bounds: Option<&[(i32, i32)]>,
) -> Vec<SomaticVariant> {
    somatic_post_process_owned_with_bounds_and_ref(
        config,
        region,
        aligned_variants_bam1,
        aligned_variants_bam2,
        splice,
        pipeline,
        max_read_length,
        strict_bounds,
        None,
        None,
    )
}

pub(crate) fn somatic_post_process_owned_with_bounds_and_ref(
    config: &Config,
    region: &Region,
    aligned_variants_bam1: JavaHashMap<i32, Vars>,
    aligned_variants_bam2: JavaHashMap<i32, Vars>,
    splice: &rustc_hash::FxHashSet<String>,
    pipeline: Option<&PositionPipelineFn<'_>>,
    max_read_length: i32,
    strict_bounds: Option<&[(i32, i32)]>,
    ref_info: Option<(&crate::reference::Reference, i32)>,
    owner_range: Option<crate::pre_vcf_audit::TileOwnerRange>,
) -> Vec<SomaticVariant> {
    somatic_post_process_owned_inner(
        config,
        region,
        aligned_variants_bam1,
        aligned_variants_bam2,
        splice,
        pipeline,
        max_read_length,
        strict_bounds,
        ref_info,
        owner_range,
        true,
    )
    .into_iter()
    .map(|(_, sv)| sv)
    .collect()
}

pub(crate) fn somatic_post_process_owned_unfinalized_with_bounds_and_ref(
    config: &Config,
    region: &Region,
    aligned_variants_bam1: JavaHashMap<i32, Vars>,
    aligned_variants_bam2: JavaHashMap<i32, Vars>,
    splice: &rustc_hash::FxHashSet<String>,
    pipeline: Option<&PositionPipelineFn<'_>>,
    max_read_length: i32,
    strict_bounds: Option<&[(i32, i32)]>,
    ref_info: Option<(&crate::reference::Reference, i32)>,
    owner_range: Option<crate::pre_vcf_audit::TileOwnerRange>,
) -> Vec<(i32, SomaticVariant)> {
    somatic_post_process_owned_inner(
        config,
        region,
        aligned_variants_bam1,
        aligned_variants_bam2,
        splice,
        pipeline,
        max_read_length,
        strict_bounds,
        ref_info,
        owner_range,
        false,
    )
}

#[expect(
    clippy::too_many_arguments,
    reason = "internal somatic postprocess runner threads optional combine callback, strict bounds, reference context, owner range, and seam finalize gate"
)]
fn somatic_post_process_owned_inner(
    config: &Config,
    region: &Region,
    mut aligned_variants_bam1: JavaHashMap<i32, Vars>,
    mut aligned_variants_bam2: JavaHashMap<i32, Vars>,
    splice: &rustc_hash::FxHashSet<String>,
    pipeline: Option<&PositionPipelineFn<'_>>,
    max_read_length: i32,
    strict_bounds: Option<&[(i32, i32)]>,
    ref_info: Option<(&crate::reference::Reference, i32)>,
    owner_range: Option<crate::pre_vcf_audit::TileOwnerRange>,
    run_finalize: bool,
) -> Vec<(i32, SomaticVariant)> {
    let mut results = Vec::new();
    let mut origin_positions = Vec::new();
    let mut splice: std::borrow::Cow<'_, rustc_hash::FxHashSet<String>> =
        std::borrow::Cow::Borrowed(splice);
    let mut max_read_length = max_read_length;
    let ref_ctx = ref_info.map(|(r, len)| (r, region.chr.as_str(), len));
    let audit_ctx = config.active_pre_vcf_audit().is_some().then_some(AuditCtx {
        region,
        strict_bounds,
        owner_range,
    });

    let all_positions = collect_sorted_region_positions(
        config,
        region,
        &aligned_variants_bam1,
        &aligned_variants_bam2,
    );

    for position in all_positions {
        let v1 = aligned_variants_bam1
            .get_mut(&position)
            .map(|v| std::borrow::Cow::Owned(std::mem::take(v)));
        let v2 = aligned_variants_bam2
            .get_mut(&position)
            .map(|v| std::borrow::Cow::Owned(std::mem::take(v)));
        dispatch_somatic_position(
            config,
            position,
            v1,
            v2,
            region,
            &mut splice,
            &mut results,
            pipeline,
            &mut max_read_length,
            ref_ctx,
            audit_ctx,
        );
        origin_positions.resize(results.len(), position);
    }

    let mut tagged: Vec<(i32, SomaticVariant)> =
        origin_positions.into_iter().zip(results).collect();
    if run_finalize {
        finalize_somatic_post_passes_tagged(config, &splice, &mut tagged);
    }

    if let Some(merged_bounds) = strict_bounds {
        tagged.retain(|(_, sv)| somatic_variant_within_strict_bounds(config, merged_bounds, sv));
    } else if config.compat.strict_region_bounds {
        tagged.retain(|(_, sv)| sv.variant1.start_pos >= 1);
    }

    tagged
}

/// Performs somatic analysis of variants from both samples (BAM1 and BAM2).
///
/// Wraps [`PipelineFn`] as a [`PositionPipelineFn`] and delegates to
/// [`somatic_post_process_at`].
#[deprecated(
    since = "1.0.10",
    note = "use postprocess::somatic::somatic_post_process_at"
)]
#[allow(deprecated)]
pub fn somatic_post_process(
    config: &Config,
    region: &Region,
    aligned_variants_bam1: &JavaHashMap<i32, Vars>,
    aligned_variants_bam2: &JavaHashMap<i32, Vars>,
    splice: &rustc_hash::FxHashSet<String>,
    pipeline: Option<&PipelineFn<'_>>,
    max_read_length: i32,
) -> Vec<SomaticVariant> {
    if let Some(pipe) = pipeline {
        let adapted = |comb_region: &Region,
                       splice_set: &mut rustc_hash::FxHashSet<String>,
                       max_rl: &mut i32,
                       target_pos: i32|
         -> Result<Option<Vars>, VardictError> {
            let mut vars_map = pipe(comb_region, splice_set, max_rl)?;
            Ok(vars_map.remove(&target_pos))
        };
        somatic_post_process_at(
            config,
            region,
            aligned_variants_bam1,
            aligned_variants_bam2,
            splice,
            Some(&adapted),
            max_read_length,
        )
    } else {
        somatic_post_process_at(
            config,
            region,
            aligned_variants_bam1,
            aligned_variants_bam2,
            splice,
            None,
            max_read_length,
        )
    }
}

#[inline]
fn clamp_nonneg_pos_zero(v: f64) -> f64 {
    if v > 0.0 {
        v
    } else {
        0.0
    }
}

#[inline]
fn reconcile_variant_dp_with_tie(
    vp: &mut Variant,
    reconcile_vd_dp: bool,
    reconcile_rd_vd_dp: bool,
    reconcile_strand_hq: bool,
    exact_tie: bool,
) {
    let old_dp = vp.total_pos_cov;
    let old_vd = vp.pos_coverage;
    let old_hicnt = vp.hicnt;
    let old_hicov = vp.hicov;
    let is_ref_site =
        !vp.ref_allele.is_empty() && vp.ref_allele == vp.var_allele && vp.pos_coverage == 0;
    if reconcile_strand_hq {
        if is_ref_site {
            vp.fwd = vp.fwd.max(0);
            vp.rev = vp.rev.max(0);
            vp.hicnt = vp.hicnt.max(0);
            vp.hicov = vp.hicov.max(vp.hicnt);
            vp.f1r2 = 0;
            vp.f2r1 = 0;
            vp.duplex_cnt = 0;
            vp.alt_hp1 = 0;
            vp.alt_hp2 = 0;
            vp.alt_meth_sum = 0;
            vp.alt_meth_cnt = 0;
        } else {
            let (vd, fwd, rev, hicnt, _) =
                crate::tovars::reconcile_strand_and_hq(vp.pos_coverage, vp.fwd, vp.rev, vp.hicnt);
            vp.pos_coverage = vd;
            vp.fwd = fwd;
            vp.rev = rev;
            vp.hicnt = hicnt;
            vp.hicov = vp.hicov.max(hicnt).max(0);
            let (af1, af2) = crate::tovars::clamp_orientation_pair(vp.f1r2, vp.f2r1, vd);
            vp.f1r2 = af1;
            vp.f2r1 = af2;
            vp.duplex_cnt = vp.duplex_cnt.min(u32::try_from(vd.max(0)).unwrap_or(0));
            let (ah1, ah2) = crate::tovars::clamp_orientation_pair(vp.alt_hp1, vp.alt_hp2, vd);
            vp.alt_hp1 = ah1;
            vp.alt_hp2 = ah2;
            if vd <= 0 {
                vp.alt_meth_sum = 0;
                vp.alt_meth_cnt = 0;
            }
        }
        let rd_clamp = vp.ref_fwd_cov.max(0).saturating_add(vp.ref_rev_cov.max(0));
        let (rf1, rf2) = crate::tovars::clamp_orientation_pair(vp.ref_f1r2, vp.ref_f2r1, rd_clamp);
        vp.ref_f1r2 = rf1;
        vp.ref_f2r1 = rf2;
        let (rh1, rh2) = crate::tovars::clamp_orientation_pair(vp.ref_hp1, vp.ref_hp2, rd_clamp);
        vp.ref_hp1 = rh1;
        vp.ref_hp2 = rh2;
        if rd_clamp <= 0 {
            vp.ref_meth_sum = 0;
            vp.ref_meth_cnt = 0;
        }
    }
    if reconcile_vd_dp || reconcile_rd_vd_dp {
        vp.ref_fwd_cov = vp.ref_fwd_cov.max(0);
        vp.ref_rev_cov = vp.ref_rev_cov.max(0);
        let rd = vp.ref_fwd_cov.saturating_add(vp.ref_rev_cov);
        let min_dp = if reconcile_rd_vd_dp {
            rd.saturating_add(vp.pos_coverage.max(0))
        } else {
            rd.max(vp.pos_coverage.max(0))
        };
        vp.total_pos_cov = vp.total_pos_cov.max(0).max(min_dp);
        if vp.total_pos_cov != old_dp || vp.pos_coverage != old_vd {
            vp.frequency = if vp.pos_coverage > 0 && vp.total_pos_cov > 0 {
                crate::types::round_half_even_compat(
                    (vp.pos_coverage as f64 / vp.total_pos_cov as f64).clamp(0.0, 1.0),
                    4,
                    exact_tie,
                )
            } else {
                0.0
            };
            vp.extra_freq =
                if vp.pos_coverage <= 0 || vp.total_pos_cov <= 0 || !vp.extra_freq.is_finite() {
                    0.0
                } else if old_dp > 0 && vp.total_pos_cov != old_dp {
                    crate::types::round_half_even_compat(
                        (vp.extra_freq * (old_dp as f64) / (vp.total_pos_cov as f64))
                            .clamp(0.0, 1.0),
                        4,
                        exact_tie,
                    )
                } else {
                    vp.extra_freq.clamp(0.0, 1.0)
                };
        }
    }
    if !is_ref_site
        && (reconcile_vd_dp || reconcile_rd_vd_dp || reconcile_strand_hq)
        && (vp.hicnt != old_hicnt || vp.hicov != old_hicov)
    {
        vp.hi_freq = if vp.hicnt > 0 && vp.hicov > 0 {
            crate::types::round_half_even_compat(
                (vp.hicnt as f64 / vp.hicov as f64).clamp(0.0, 1.0),
                4,
                exact_tie,
            )
        } else {
            0.0
        };
    }
}

fn dedup_somatic_same_class_slice(results: &mut Vec<SomaticVariant>) {
    crate::variations::dedup_post_norm_vec(results, |sv| {
        if sv.variant1.null_record {
            return None;
        }
        let has_t = sv.variant1.pos_coverage > 0;
        let has_n = sv.variant2.as_ref().is_some_and(|v2| v2.pos_coverage > 0);
        let presence_class: u8 = match (has_t, has_n) {
            (true, true) => 0,
            (true, false) => 1,
            _ => 2,
        };
        let score_var = if presence_class == 2 {
            sv.variant2.as_ref().unwrap_or(&sv.variant1)
        } else {
            &sv.variant1
        };
        Some((presence_class, &sv.variant1, score_var))
    });
}

fn dedup_somatic_same_class_tagged(results: &mut Vec<(i32, SomaticVariant)>, pileup: bool) {
    crate::variations::dedup_post_norm_vec(results, |(_, sv)| {
        if sv.variant1.bypasses_post_norm_dedup(pileup) {
            return None;
        }
        let has_t = sv.variant1.pos_coverage > 0;
        let has_n = sv.variant2.as_ref().is_some_and(|v2| v2.pos_coverage > 0);
        let presence_class: u8 = match (has_t, has_n) {
            (true, true) => 0,
            (true, false) => 1,
            _ => 2,
        };
        let score_var = if presence_class == 2 {
            sv.variant2.as_ref().unwrap_or(&sv.variant1)
        } else {
            &sv.variant1
        };
        Some((presence_class, &sv.variant1, score_var))
    });
}

/// Region-level post-normalization passes for `Switch 36` (cross-position / cross-class
/// split-allele reconciliation), `Ruling 3` (same-sample-class collision deduplication),
/// and Switches #60/#62 (`sv_filter_weak_unpaired_split_inv` & `sv_filter_long_unpaired_split_inv` solo weak/long unpaired `<INV>` suppression).
#[cfg(test)]
pub(crate) fn finalize_somatic_post_passes(
    config: &Config,
    splice: &rustc_hash::FxHashSet<String>,
    results: &mut Vec<SomaticVariant>,
) {
    if results.is_empty() {
        return;
    }
    let pileup_left_align_ok = !config.pileup || config.compat.pileup_left_align_sort_and_seam;
    let filter_weak_inv = (config.compat.sv_filter_weak_unpaired_split_inv
        && !config.is_long_read_preset())
        || (config.compat.sv_filter_long_unpaired_split_inv
            && !config.is_long_read_preset()
            && config.amplicon.is_none());
    if (results.len() <= 1 || !pileup_left_align_ok) && !filter_weak_inv {
        return;
    }
    let old = std::mem::take(results);
    let mut cur_orig = 0i32;
    let mut tagged: Vec<(i32, SomaticVariant)> = old
        .into_iter()
        .map(|sv| {
            if sv.variant1.start_pos > 0 {
                cur_orig = sv.variant1.start_pos;
            }
            (cur_orig, sv)
        })
        .collect();
    finalize_somatic_post_passes_tagged(config, splice, &mut tagged);
    *results = tagged.into_iter().map(|(_, sv)| sv).collect();
}

#[inline]
fn clamp_variant_orientations_in_place(v: &mut Variant) {
    let (af1, af2) = crate::tovars::clamp_orientation_pair(v.f1r2, v.f2r1, v.pos_coverage);
    v.f1r2 = af1;
    v.f2r1 = af2;
    v.duplex_cnt = v
        .duplex_cnt
        .min(u32::try_from(v.pos_coverage.max(0)).unwrap_or(0));
    let (ah1, ah2) = crate::tovars::clamp_orientation_pair(v.alt_hp1, v.alt_hp2, v.pos_coverage);
    v.alt_hp1 = ah1;
    v.alt_hp2 = ah2;
    if v.pos_coverage <= 0 {
        v.alt_meth_sum = 0;
        v.alt_meth_cnt = 0;
    }
    let rd = v.ref_fwd_cov.max(0).saturating_add(v.ref_rev_cov.max(0));
    let (rf1, rf2) = crate::tovars::clamp_orientation_pair(v.ref_f1r2, v.ref_f2r1, rd);
    v.ref_f1r2 = rf1;
    v.ref_f2r1 = rf2;
    let (rh1, rh2) = crate::tovars::clamp_orientation_pair(v.ref_hp1, v.ref_hp2, rd);
    v.ref_hp1 = rh1;
    v.ref_hp2 = rh2;
    if rd <= 0 {
        v.ref_meth_sum = 0;
        v.ref_meth_cnt = 0;
    }
}

/// Sums split-allele `(f1r2, f2r1, duplex_cnt)` across distinct `(origin_pos, description)` carriers
/// sharing normalized `(start_pos, ref_allele, var_allele)` under `Switch 36`, clamping
/// each carrier's summed orientation/duplex counts to `pos_coverage` (`VD`) and `ref_fwd + ref_rev` (`RD`).
fn accumulate_split_allele_groups<T>(
    results: &mut [T],
    multi_groups: Vec<Vec<usize>>,
    get_ref: fn(&T) -> (i32, &SomaticVariant),
    get_mut: fn(&mut T) -> &mut SomaticVariant,
) {
    let mut seen_t: rustc_hash::FxHashSet<(i32, String)> = rustc_hash::FxHashSet::default();
    let mut seen_n: rustc_hash::FxHashSet<(i32, String)> = rustc_hash::FxHashSet::default();
    for idxs in multi_groups {
        seen_t.clear();
        seen_n.clear();
        let mut t_f1: u64 = 0;
        let mut t_f2: u64 = 0;
        let mut t_dup: u64 = 0;
        let mut t_hp1: u64 = 0;
        let mut t_hp2: u64 = 0;
        let mut t_msum: u64 = 0;
        let mut t_mcnt: u64 = 0;
        let mut n_f1: u64 = 0;
        let mut n_f2: u64 = 0;
        let mut n_dup: u64 = 0;
        let mut n_hp1: u64 = 0;
        let mut n_hp2: u64 = 0;
        let mut n_msum: u64 = 0;
        let mut n_mcnt: u64 = 0;
        for &i in &idxs {
            let Some(item) = results.get(i) else {
                continue;
            };
            let (orig_pos, sv) = get_ref(item);
            if sv.variant1.pos_coverage > 0
                && !sv.variant1.description.is_empty()
                && seen_t.insert((orig_pos, sv.variant1.description.clone()))
            {
                t_f1 = t_f1.saturating_add(sv.variant1.f1r2.max(0) as u64);
                t_f2 = t_f2.saturating_add(sv.variant1.f2r1.max(0) as u64);
                t_dup = t_dup.saturating_add(u64::from(sv.variant1.duplex_cnt));
                t_hp1 = t_hp1.saturating_add(sv.variant1.alt_hp1.max(0) as u64);
                t_hp2 = t_hp2.saturating_add(sv.variant1.alt_hp2.max(0) as u64);
                t_msum = t_msum.saturating_add(sv.variant1.alt_meth_sum);
                t_mcnt = t_mcnt.saturating_add(sv.variant1.alt_meth_cnt);
            }
            if let Some(ref v2) = sv.variant2 {
                if v2.pos_coverage > 0
                    && !v2.description.is_empty()
                    && seen_n.insert((orig_pos, v2.description.clone()))
                {
                    n_f1 = n_f1.saturating_add(v2.f1r2.max(0) as u64);
                    n_f2 = n_f2.saturating_add(v2.f2r1.max(0) as u64);
                    n_dup = n_dup.saturating_add(u64::from(v2.duplex_cnt));
                    n_hp1 = n_hp1.saturating_add(v2.alt_hp1.max(0) as u64);
                    n_hp2 = n_hp2.saturating_add(v2.alt_hp2.max(0) as u64);
                    n_msum = n_msum.saturating_add(v2.alt_meth_sum);
                    n_mcnt = n_mcnt.saturating_add(v2.alt_meth_cnt);
                }
            }
        }
        for &i in &idxs {
            let Some(item) = results.get_mut(i) else {
                continue;
            };
            let sv = get_mut(item);
            if sv.variant1.pos_coverage > 0 && seen_t.len() > 1 {
                let (af1, af2) =
                    crate::tovars::clamp_orientation_pair_u64(t_f1, t_f2, sv.variant1.pos_coverage);
                sv.variant1.f1r2 = af1;
                sv.variant1.f2r1 = af2;
                let vd_u64 = u64::try_from(sv.variant1.pos_coverage.max(0)).unwrap_or(0);
                sv.variant1.duplex_cnt = t_dup.min(vd_u64) as u32;
                let (ah1, ah2) = crate::tovars::clamp_orientation_pair_u64(
                    t_hp1,
                    t_hp2,
                    sv.variant1.pos_coverage,
                );
                sv.variant1.alt_hp1 = ah1;
                sv.variant1.alt_hp2 = ah2;
                sv.variant1.alt_meth_sum = t_msum.min(t_mcnt.saturating_mul(255));
                sv.variant1.alt_meth_cnt = t_mcnt;
            }
            clamp_variant_orientations_in_place(&mut sv.variant1);
            if let Some(ref mut v2) = sv.variant2 {
                if v2.pos_coverage > 0 && seen_n.len() > 1 {
                    let (af1, af2) =
                        crate::tovars::clamp_orientation_pair_u64(n_f1, n_f2, v2.pos_coverage);
                    v2.f1r2 = af1;
                    v2.f2r1 = af2;
                    let vd_u64 = u64::try_from(v2.pos_coverage.max(0)).unwrap_or(0);
                    v2.duplex_cnt = n_dup.min(vd_u64) as u32;
                    let (ah1, ah2) =
                        crate::tovars::clamp_orientation_pair_u64(n_hp1, n_hp2, v2.pos_coverage);
                    v2.alt_hp1 = ah1;
                    v2.alt_hp2 = ah2;
                    v2.alt_meth_sum = n_msum.min(n_mcnt.saturating_mul(255));
                    v2.alt_meth_cnt = n_mcnt;
                }
                clamp_variant_orientations_in_place(v2);
            }
        }
    }
}

fn accumulate_split_allele_orientations_tagged(
    results: &mut [(i32, SomaticVariant)],
    pileup: bool,
) {
    if results.len() <= 1 {
        return;
    }
    let multi_groups: Vec<Vec<usize>> = {
        let mut groups: indexmap::IndexMap<
            (i32, &str, &str),
            Vec<usize>,
            crate::variations::FxBuildHasher,
        > = indexmap::IndexMap::with_capacity_and_hasher(
            results.len(),
            crate::variations::FxBuildHasher::default(),
        );
        for (idx, (_, sv)) in results.iter().enumerate() {
            if sv.variant1.bypasses_post_norm_dedup(pileup) || sv.variant1.var_allele.contains('<')
            {
                continue;
            }
            groups
                .entry((
                    sv.variant1.start_pos,
                    sv.variant1.ref_allele.as_str(),
                    sv.variant1.var_allele.as_str(),
                ))
                .or_default()
                .push(idx);
        }
        groups.into_values().filter(|idxs| idxs.len() > 1).collect()
    };
    accumulate_split_allele_groups(results, multi_groups, |&(p, ref sv)| (p, sv), |(_, sv)| sv);
}

fn accumulate_split_allele_orientations_slice(results: &mut [SomaticVariant]) {
    if results.len() <= 1 {
        return;
    }
    let multi_groups: Vec<Vec<usize>> = {
        let mut groups: indexmap::IndexMap<
            (u8, i32, &str, &str),
            Vec<usize>,
            crate::variations::FxBuildHasher,
        > = indexmap::IndexMap::with_capacity_and_hasher(
            results.len(),
            crate::variations::FxBuildHasher::default(),
        );
        for (idx, sv) in results.iter().enumerate() {
            if sv.variant1.null_record || sv.variant1.var_allele.contains('<') {
                continue;
            }
            let has_t = sv.variant1.pos_coverage > 0;
            let has_n = sv.variant2.as_ref().is_some_and(|v2| v2.pos_coverage > 0);
            let presence_class: u8 = match (has_t, has_n) {
                (true, true) => 0,
                (true, false) => 1,
                _ => 2,
            };
            groups
                .entry((
                    presence_class,
                    sv.variant1.start_pos,
                    sv.variant1.ref_allele.as_str(),
                    sv.variant1.var_allele.as_str(),
                ))
                .or_default()
                .push(idx);
        }
        groups.into_values().filter(|idxs| idxs.len() > 1).collect()
    };
    accumulate_split_allele_groups(
        results,
        multi_groups,
        |sv| (sv.variant1.start_pos, sv),
        |sv| sv,
    );
}

pub(crate) fn finalize_somatic_post_passes_tagged(
    config: &Config,
    splice: &rustc_hash::FxHashSet<String>,
    results: &mut Vec<(i32, SomaticVariant)>,
) {
    if results.is_empty() {
        return;
    }
    let pileup_left_align_ok = !config.pileup || config.compat.pileup_left_align_sort_and_seam;
    let filter_weak_inv = (config.compat.sv_filter_weak_unpaired_split_inv
        && !config.is_long_read_preset())
        || (config.compat.sv_filter_long_unpaired_split_inv
            && !config.is_long_read_preset()
            && config.amplicon.is_none());
    if results.len() <= 1 || !pileup_left_align_ok {
        if filter_weak_inv {
            results.retain(|(_, sv)| !is_suppressed_somatic_weak_split_inv(config, sv));
        }
        return;
    }

    if config.compat.somatic_reconcile_split_alleles {
        accumulate_split_allele_orientations_tagged(results, config.pileup);
    }

    let do_left_align = crate::variations::canonical_left_align_enabled(config);

    // 1. Same-sample post-normalization collision deduplication (Ruling 3):
    //    Key by sample-presence class (`0 = paired`, `1 = tumor-only`, `2 = normal-only`)
    //    so a normal-absent row never clobbers a paired row when `Switch 36` is off.
    if do_left_align {
        dedup_somatic_same_class_tagged(results, config.pileup);
    }

    // 2. Cross-position / cross-class split-allele reconciliation (`Switch 36`,
    //    `clintval/vartovcf#191`/`#195`):
    //    Group rows in deterministic `0..results.len()` order via `IndexMap` (never
    //    iterating `HashMap`/`FxHashMap`, `AGENTS.md §8`). Whenever multiple rows share
    //    normalized `(start_pos, ref_allele, var_allele)` and both tumor (`VD > 0`) and
    //    normal (`VD > 0`) evidence exist across those rows (`StrongSomatic + StrongLOH`,
    //    `Paired + StrongSomatic`, `Paired + StrongLOH`, etc.), combine the highest-scoring
    //    tumor `variant1` and highest-scoring normal `variant2` via `determinate_type` at
    //    the earliest row index and drop all shadow rows for that key.
    if config.compat.somatic_reconcile_split_alleles && results.len() > 1 {
        let len = results.len();
        let multi_groups: Vec<Vec<usize>> = {
            let mut groups: indexmap::IndexMap<
                (i32, &str, &str),
                Vec<usize>,
                crate::variations::FxBuildHasher,
            > = indexmap::IndexMap::with_capacity_and_hasher(
                len,
                crate::variations::FxBuildHasher::default(),
            );
            for (idx, (_, sv)) in results.iter().enumerate() {
                if sv.variant1.bypasses_post_norm_dedup(config.pileup)
                    || sv.variant1.var_allele.contains('<')
                {
                    continue;
                }
                let key = (
                    sv.variant1.start_pos,
                    sv.variant1.ref_allele.as_str(),
                    sv.variant1.var_allele.as_str(),
                );
                groups.entry(key).or_default().push(idx);
            }
            groups.into_values().filter(|idxs| idxs.len() > 1).collect()
        };
        if !multi_groups.is_empty() {
            let mut drop_flags = vec![false; len];
            let indel_only_shift3 = config.compat.indel_only_shift3;
            for idxs in multi_groups {
                let mut best_t_idx: Option<usize> = None;
                let mut best_n_idx: Option<usize> = None;
                for &i in &idxs {
                    let Some((_, sv)) = results.get(i) else {
                        continue;
                    };
                    if sv.variant1.pos_coverage > 0 {
                        let replace = match best_t_idx.and_then(|bi| results.get(bi)) {
                            None => true,
                            Some((_, cur_best)) => crate::variations::post_norm_candidate_beats(
                                &sv.variant1,
                                &cur_best.variant1,
                            ),
                        };
                        if replace {
                            best_t_idx = Some(i);
                        }
                    }
                    if let Some(ref cand_v2) = sv.variant2 {
                        if cand_v2.pos_coverage > 0 {
                            let replace = match best_n_idx
                                .and_then(|bi| results.get(bi))
                                .and_then(|(_, r)| r.variant2.as_ref())
                            {
                                None => true,
                                Some(cur_best_v2) => crate::variations::post_norm_candidate_beats(
                                    cand_v2,
                                    cur_best_v2,
                                ),
                            };
                            if replace {
                                best_n_idx = Some(i);
                            }
                        }
                    }
                }

                let (Some(t_idx), Some(n_idx)) = (best_t_idx, best_n_idx) else {
                    continue;
                };
                let Some(&keep_idx) = idxs.first() else {
                    continue;
                };
                let (Some((t_orig, t_sv)), Some((n_orig, n_sv))) =
                    (results.get(t_idx), results.get(n_idx))
                else {
                    continue;
                };
                let merged_orig = if t_sv.variant1.pos_coverage > 0 {
                    *t_orig
                } else {
                    *n_orig
                };
                let Some(mut v2_matched) = n_sv.variant2.clone() else {
                    continue;
                };
                let n_v2_ref = n_sv.v2_ref_variant.clone();
                let n_end_is_variant2 = n_sv.end_is_variant2;
                let mut v1_matched = t_sv.variant1.clone();
                if v1_matched.var_type.is_empty() {
                    v1_matched.var_type = v1_matched.var_type();
                }
                if n_end_is_variant2 {
                    v2_matched.start_pos = v1_matched.start_pos;
                    v2_matched.end_pos = v1_matched.end_pos;
                }
                if indel_only_shift3
                    && !v1_matched.var_allele.contains('<')
                    && v1_matched.ref_allele.len() == v1_matched.var_allele.len()
                {
                    v1_matched.shift3 = 0;
                    if n_end_is_variant2 {
                        v2_matched.shift3 = 0;
                    }
                }
                let sv1 = if !t_sv.sv1.is_empty() {
                    t_sv.sv1.clone()
                } else {
                    idxs.iter()
                        .find_map(|&i| {
                            results
                                .get(i)
                                .filter(|(_, r)| !r.sv1.is_empty())
                                .map(|(_, r)| r.sv1.clone())
                        })
                        .unwrap_or_default()
                };
                let sv2 = if !n_sv.sv2.is_empty() {
                    n_sv.sv2.clone()
                } else {
                    idxs.iter()
                        .find_map(|&i| {
                            results
                                .get(i)
                                .filter(|(_, r)| !r.sv2.is_empty())
                                .map(|(_, r)| r.sv2.clone())
                        })
                        .unwrap_or_default()
                };
                let tumor_amplicon = t_sv.tumor_amplicon.or_else(|| {
                    idxs.iter()
                        .find_map(|&i| results.get(i).and_then(|(_, r)| r.tumor_amplicon))
                });
                let normal_amplicon = n_sv.normal_amplicon.or_else(|| {
                    idxs.iter()
                        .find_map(|&i| results.get(i).and_then(|(_, r)| r.normal_amplicon))
                });
                let type_str = if t_idx == n_idx {
                    t_sv.status.clone()
                } else if !n_end_is_variant2 || v2_matched.ref_allele.is_empty() {
                    let t_freq = v1_matched.frequency;
                    let n_het = v2_matched.frequency > 0.2 && v2_matched.frequency < 0.8;
                    if n_het
                        && (t_freq > 1.0 - config.lofreq
                            || (config.compat.somatic_multiallelic_loh_rescue
                                && ((0.80..=(1.0 - config.lofreq)).contains(&t_freq)
                                    || (config.lofreq..=0.20).contains(&t_freq))
                                && somatic_fisher_loh_passes(&v1_matched, &v2_matched)))
                    {
                        LIKELY_LOH.to_string()
                    } else {
                        n_sv.status.clone()
                    }
                } else {
                    determinate_type(
                        config,
                        n_v2_ref.as_deref(),
                        &v1_matched,
                        &mut v2_matched,
                        splice,
                    )
                };
                clamp_variant_orientations_in_place(&mut v1_matched);
                clamp_variant_orientations_in_place(&mut v2_matched);
                if let Some(slot) = results.get_mut(keep_idx) {
                    *slot = (
                        merged_orig,
                        SomaticVariant {
                            variant1: v1_matched,
                            variant2: Some(v2_matched),
                            status: type_str,
                            sv1,
                            sv2,
                            end_is_variant2: n_end_is_variant2,
                            tumor_amplicon,
                            normal_amplicon,
                            v2_ref_variant: n_v2_ref,
                        },
                    );
                }
                for &rm_idx in idxs.iter().skip(1) {
                    if let Some(flag) = drop_flags.get_mut(rm_idx) {
                        *flag = true;
                    }
                }
            }

            if drop_flags.iter().any(|&d| d) {
                let old = std::mem::take(results);
                *results = old
                    .into_iter()
                    .enumerate()
                    .filter_map(|(i, item)| {
                        (!drop_flags.get(i).copied().unwrap_or(false)).then_some(item)
                    })
                    .collect();
            }
        }
    }

    if filter_weak_inv {
        results.retain(|(_, sv)| !is_suppressed_somatic_weak_split_inv(config, sv));
    }

    if do_left_align && config.compat.coordinate_sorted_vars && results.len() > 1 {
        results.sort_by_key(|&(orig, ref sv)| sv.variant1.effective_sort_pos(orig));
    }
}

/// Find the highest-coverage candidate in `vars.variants` (`cand.description != exclude_desc`)
/// whose normalized `(start_pos, ref_allele, var_allele)` matches `target_var`.
fn find_reconciled_candidate(
    vars: &Vars,
    exclude_desc: &str,
    target_var: &Variant,
    config: &Config,
    ref_ctx: RefCtx<'_>,
) -> Option<(String, Variant)> {
    if target_var.var_allele.contains('<') {
        return None;
    }
    let do_left_align = crate::variations::canonical_left_align_enabled(config);
    let refresh_vt = config.compat.recompute_vartype_after_adj_complex;
    let indel_only_shift3 = config.compat.indel_only_shift3;
    let skip_eq_non_pileup = !config.pileup && config.compat.sanitize_iupac_alt_alleles;

    let mut best: Option<(String, Variant)> = None;
    for cand in &vars.variants {
        if cand.description == exclude_desc
            || cand.ref_allele == cand.var_allele
            || cand.var_allele.contains('<')
        {
            continue;
        }
        let mut norm = cand.clone();
        norm.var_type = norm.var_type();
        norm.normalize_postprocess(ref_ctx, do_left_align, refresh_vt, indel_only_shift3);
        if skip_eq_non_pileup && norm.ref_allele == norm.var_allele {
            continue;
        }
        if norm.start_pos == target_var.start_pos
            && norm.ref_allele == target_var.ref_allele
            && norm.var_allele == target_var.var_allele
        {
            let replace = match best {
                None => true,
                Some((_, ref cur_best)) => {
                    crate::variations::post_norm_candidate_beats(&norm, cur_best)
                }
            };
            if replace {
                best = Some((cand.description.clone(), norm));
            }
        }
    }
    best
}

/// Implements variations analysis from one sample.
///
/// Ports `SomaticPostProcessModule.callingForOneSample()`.
#[expect(
    clippy::too_many_arguments,
    reason = "single-sample somatic helper threads position, sample flag, label, reference context, and PreVcfDrop audit metadata"
)]
fn calling_for_one_sample(
    config: &Config,
    position: i32,
    variants: std::borrow::Cow<'_, Vars>,
    is_first_cover: bool,
    var_label: &str,
    splice: &rustc_hash::FxHashSet<String>,
    ref_ctx: RefCtx<'_>,
    audit_ctx: Option<AuditCtx<'_>>,
    results: &mut Vec<SomaticVariant>,
) {
    if variants.variants.is_empty() {
        return;
    }
    let skip_eq_non_pileup = !config.pileup && config.compat.sanitize_iupac_alt_alleles;
    let refresh_vt = config.compat.recompute_vartype_after_adj_complex;
    let do_left_align = crate::variations::canonical_left_align_enabled(config);
    let indel_only_shift3 = config.compat.indel_only_shift3;
    let reconcile_split = config.compat.somatic_reconcile_split_alleles;
    let (ref_var_cow, var_iter, sv_cow) = super::unpack_cow_vars(variants);

    let start_idx = results.len();
    for variant_cow in var_iter {
        if variant_cow.ref_allele == variant_cow.var_allele {
            continue;
        }
        let vtype = variant_cow.var_type_cow();
        if !variant_cow.is_good_var(ref_var_cow.as_deref(), &vtype, splice, config) {
            if let (Some(audit), Some(ctx)) = (config.active_pre_vcf_audit(), audit_ctx) {
                if (!reconcile_split || config.pileup || variant_cow.var_allele.contains('<'))
                    && is_suppressed_weak_split_inv(config, variant_cow.as_ref())
                {
                    continue;
                }
                if audit.may_accept_pre_norm(variant_cow.as_ref(), config, Some(&ctx.region.chr)) {
                    let v_drop = variant_cow.into_owned();
                    let sv_drop = if is_first_cover {
                        let tumor =
                            build_dropped_v2_placeholder(config, None, &v_drop, &vtype, ref_ctx);
                        SomaticVariant {
                            variant1: tumor,
                            variant2: Some(v_drop),
                            status: var_label.to_string(),
                            sv1: String::new(),
                            sv2: String::new(),
                            end_is_variant2: true,
                            tumor_amplicon: None,
                            normal_amplicon: None,
                            v2_ref_variant: None,
                        }
                    } else {
                        SomaticVariant {
                            variant1: v_drop,
                            variant2: None,
                            status: var_label.to_string(),
                            sv1: String::new(),
                            sv2: String::new(),
                            end_is_variant2: false,
                            tumor_amplicon: None,
                            normal_amplicon: None,
                            v2_ref_variant: None,
                        }
                    };
                    audit.capture_somatic_variant(
                        position,
                        sv_drop,
                        ctx.region,
                        config,
                        ref_ctx,
                        ctx.strict_bounds,
                        ctx.owner_range,
                    );
                }
            }
            continue;
        }
        if (!reconcile_split || config.pileup || variant_cow.var_allele.contains('<'))
            && is_suppressed_weak_split_inv(config, variant_cow.as_ref())
        {
            continue;
        }
        let mut v = variant_cow.into_owned();
        if v.var_type != vtype.as_ref() {
            v.var_type.clear();
            v.var_type.push_str(&vtype);
        }
        v.normalize_postprocess(ref_ctx, do_left_align, refresh_vt, indel_only_shift3);
        if let (Some(hc), Some((_, chr, _))) = (config.hotspot_catalog.as_deref(), ref_ctx) {
            v.is_hotspot |= hc.matches_cpra(chr, v.start_pos, &v.ref_allele, &v.var_allele);
        }
        if skip_eq_non_pileup && v.ref_allele == v.var_allele {
            continue;
        }

        if is_first_cover {
            // Only BAM2 has coverage → Deletion. Java passes tumorVariant=null,
            // so the tumor columns are all zero; header fields come from the variant.
            let mut tumor = crate::variations::Variant::new();
            tumor.start_pos = v.start_pos;
            tumor.end_pos = v.end_pos;
            tumor.ref_allele = v.ref_allele.clone();
            tumor.var_allele = v.var_allele.clone();
            tumor.var_type = v.var_type.clone();
            tumor.shift3 = v.shift3;
            tumor.msi = v.msi;
            tumor.msint = v.msint;
            tumor.own_msi = v.own_msi;
            tumor.left_seq = v.left_seq.clone();
            tumor.right_seq = v.right_seq.clone();
            tumor.debug.clone_from(&v.debug);
            results.push(SomaticVariant {
                variant1: tumor,
                variant2: Some(v),
                status: var_label.to_string(),
                sv1: String::new(),
                sv2: String::new(),
                end_is_variant2: true,
                tumor_amplicon: None,
                normal_amplicon: None,
                v2_ref_variant: if reconcile_split {
                    ref_var_cow.as_deref().cloned().map(Box::new)
                } else {
                    None
                },
            });
        } else {
            // Only BAM1 has coverage → SampleSpecific
            results.push(SomaticVariant {
                variant1: v,
                variant2: None,
                status: var_label.to_string(),
                sv1: String::new(),
                sv2: String::new(),
                end_is_variant2: false,
                tumor_amplicon: None,
                normal_amplicon: None,
                v2_ref_variant: None,
            });
        }
    }

    if is_first_cover {
        stamp_somatic_sv2(results, start_idx, sv_cow, config);
    } else {
        stamp_somatic_sv1(results, start_idx, sv_cow, config);
    }
}

/// Run analysis of variations from BAM1 and BAM2.
///
/// Ports `SomaticPostProcessModule.callingForBothSamples()`.
#[cfg(test)]
fn calling_for_both_samples(
    config: &Config,
    position: i32,
    v1: std::borrow::Cow<'_, Vars>,
    v2: std::borrow::Cow<'_, Vars>,
    chr: &str,
    splice: &mut std::borrow::Cow<'_, rustc_hash::FxHashSet<String>>,
    results: &mut Vec<SomaticVariant>,
    pipeline: Option<&PositionPipelineFn<'_>>,
    max_read_length: &mut i32,
) {
    calling_for_both_samples_with_ref(
        config,
        position,
        v1,
        v2,
        chr,
        splice,
        results,
        pipeline,
        max_read_length,
        None,
        None,
    );
}

#[expect(
    clippy::too_many_arguments,
    reason = "internal paired somatic caller threads combine callback, reference context, and PreVcfDrop audit metadata"
)]
fn calling_for_both_samples_with_ref(
    config: &Config,
    position: i32,
    v1: std::borrow::Cow<'_, Vars>,
    v2: std::borrow::Cow<'_, Vars>,
    chr: &str,
    splice: &mut std::borrow::Cow<'_, rustc_hash::FxHashSet<String>>,
    results: &mut Vec<SomaticVariant>,
    pipeline: Option<&PositionPipelineFn<'_>>,
    max_read_length: &mut i32,
    ref_ctx: RefCtx<'_>,
    audit_ctx: Option<AuditCtx<'_>>,
) {
    if v1.variants.is_empty() && v2.variants.is_empty() {
        return;
    }
    if !v1.variants.is_empty() {
        print_variations_from_first_sample(
            config,
            position,
            v1,
            v2,
            chr,
            splice,
            results,
            pipeline,
            max_read_length,
            ref_ctx,
            audit_ctx,
        );
    } else if !v2.variants.is_empty() {
        // sample 1 has only reference
        print_variations_from_second_sample(
            config,
            v1,
            v2,
            chr,
            position,
            splice,
            results,
            pipeline,
            max_read_length,
            ref_ctx,
            audit_ctx,
        );
    }
}

#[inline]
fn stamp_somatic_sv1(
    results: &mut [SomaticVariant],
    start_idx: usize,
    sv1_cow: std::borrow::Cow<'_, str>,
    config: &Config,
) {
    if config.sv_mode.is_new_engine() && !config.no_sv {
        if let Some(slice) = results.get_mut(start_idx..) {
            for r in slice {
                r.sv1.clear();
                if super::variant_owns_new_sv_metadata(&r.variant1) {
                    r.sv1.push_str(&sv1_cow);
                }
            }
        }
    } else if let Some((last, prior)) = results
        .get_mut(start_idx..)
        .and_then(|s| s.split_last_mut())
    {
        for r in prior {
            r.sv1.clear();
            r.sv1.push_str(&sv1_cow);
        }
        last.sv1 = sv1_cow.into_owned();
    }
}

#[inline]
fn stamp_somatic_sv2(
    results: &mut [SomaticVariant],
    start_idx: usize,
    sv2_cow: std::borrow::Cow<'_, str>,
    config: &Config,
) {
    if config.sv_mode.is_new_engine() && !config.no_sv {
        if let Some(slice) = results.get_mut(start_idx..) {
            for r in slice {
                r.sv2.clear();
                if r.variant2
                    .as_ref()
                    .is_some_and(super::variant_owns_new_sv_metadata)
                {
                    r.sv2.push_str(&sv2_cow);
                }
            }
        }
    } else if let Some((last, prior)) = results
        .get_mut(start_idx..)
        .and_then(|s| s.split_last_mut())
    {
        for r in prior {
            r.sv2.clear();
            r.sv2.push_str(&sv2_cow);
        }
        last.sv2 = sv2_cow.into_owned();
    }
}

/// Emit normal-sample LOH / Germline fallback rows from `v2.variants`
/// (`SomaticPostProcessModule.java:221-274` and `joachimwolff/VarDictJava#4`),
/// iterating `v2.variants` in slice order while skipping any description present in
/// `called_from_first_sample`, and returning `v2`'s `sv` string for `sv2` stamping.
#[cfg(test)]
fn emit_v2_loh_fallback<'a>(
    config: &Config,
    v1: &Vars,
    v2: std::borrow::Cow<'a, Vars>,
    splice: &rustc_hash::FxHashSet<String>,
    called_from_first_sample: Option<&rustc_hash::FxHashSet<String>>,
    results: &mut Vec<SomaticVariant>,
) -> std::borrow::Cow<'a, str> {
    emit_v2_loh_fallback_with_ref(
        config,
        0,
        v1,
        v2,
        splice,
        called_from_first_sample,
        None,
        None,
        None,
        results,
    )
}

/// Minimum tumor read depth (`10`) required for sub-homozygous Fisher LOH rescue (`Switch 47`).
const SOMATIC_LOH_MIN_TUMOR_DP: i32 = 10;
/// Minimum normal read depth (`8`) required for sub-homozygous Fisher LOH rescue (`Switch 47`).
const SOMATIC_LOH_MIN_NORMAL_DP: i32 = 8;
/// Two-sided Fisher exact $p$-value ceiling (`< 0.05`) separating germline `TCN=2` VAF wobble
/// from sub-homozygous LOH shifts (`Switch 47`).
const SOMATIC_LOH_FISHER_MAX_P: f64 = 0.05;

#[inline]
fn somatic_fisher_loh_passes(t_var: &Variant, n_var: &Variant) -> bool {
    let t_dp = t_var.total_pos_cov;
    let n_dp = n_var.total_pos_cov;
    if t_dp < SOMATIC_LOH_MIN_TUMOR_DP || n_dp < SOMATIC_LOH_MIN_NORMAL_DP {
        return false;
    }
    let t_vd = t_var.pos_coverage.max(0);
    let n_vd = n_var.pos_coverage.max(0);
    let t_rd = (i64::from(t_dp) - i64::from(t_vd)).clamp(0, i64::from(i32::MAX)) as i32;
    let n_rd = (i64::from(n_dp) - i64::from(n_vd)).clamp(0, i64::from(i32::MAX)) as i32;
    crate::stats::FisherExact::new(t_rd, t_vd, n_rd, n_vd).get_p_value() < SOMATIC_LOH_FISHER_MAX_P
}

/// Ports `SomaticPostProcessModule.java:221, 238` with symmetric homozygous-alt LOH check under `CompatProfile::somatic_loh_homozygous_alt` and Fisher-verified sub-homozygous LOH under `CompatProfile::somatic_multiallelic_loh_rescue`.
#[inline]
fn is_fallback_likely_loh(config: &Config, t_var: &Variant, n_var: &Variant) -> bool {
    let t_freq = t_var.frequency;
    let n_freq = n_var.frequency;
    t_freq < config.lofreq
        || (config.compat.somatic_loh_homozygous_alt
            && t_freq > 1.0 - config.lofreq
            && n_freq > 0.2
            && n_freq < 0.8)
        || (config.compat.somatic_multiallelic_loh_rescue
            && (0.80..=(1.0 - config.lofreq)).contains(&t_freq)
            && n_freq > 0.2
            && n_freq < 0.8
            && somatic_fisher_loh_passes(t_var, n_var))
}

#[expect(
    clippy::too_many_arguments,
    reason = "internal LOH fallback threads position, reference context, and PreVcfDrop audit metadata"
)]
fn emit_v2_loh_fallback_with_ref<'a>(
    config: &Config,
    position: i32,
    v1: &Vars,
    v2: std::borrow::Cow<'a, Vars>,
    splice: &rustc_hash::FxHashSet<String>,
    called_from_first_sample: Option<&rustc_hash::FxHashSet<String>>,
    called_norm_keys: Option<&[NormAlleleKey]>,
    ref_ctx: RefCtx<'_>,
    audit_ctx: Option<AuditCtx<'_>>,
    results: &mut Vec<SomaticVariant>,
) -> std::borrow::Cow<'a, str> {
    let skip_eq_non_pileup = !config.pileup && config.compat.sanitize_iupac_alt_alleles;
    let refresh_vt = config.compat.recompute_vartype_after_adj_complex;
    let do_left_align = crate::variations::canonical_left_align_enabled(config);
    let indel_only_shift3 = config.compat.indel_only_shift3;
    let reconcile_split = config.compat.somatic_reconcile_split_alleles;
    let (v2_ref_cow, v2_iter, sv2_cow) = super::unpack_cow_vars(v2);
    for v2var_cow in v2_iter {
        if skip_eq_non_pileup && v2var_cow.ref_allele == v2var_cow.var_allele {
            continue;
        }
        if called_from_first_sample
            .is_some_and(|called| called.contains(v2var_cow.description.as_str()))
        {
            continue;
        }
        let vtype = v2var_cow.var_type_cow();
        if !v2var_cow.is_good_var(v2_ref_cow.as_deref(), &vtype, splice, config) {
            if let (Some(audit), Some(ctx)) = (config.active_pre_vcf_audit(), audit_ctx) {
                if v2var_cow.ref_allele != v2var_cow.var_allele {
                    let matched_v1 = v1
                        .variant_by_desc(&v2var_cow.description)
                        .filter(|v1nt| v1nt.ref_allele != v1nt.var_allele);
                    let v2_ok = audit.may_accept_pre_norm(
                        v2var_cow.as_ref(),
                        config,
                        Some(&ctx.region.chr),
                    );
                    let v1_ok = matched_v1.is_some_and(|v1nt| {
                        audit.may_accept_pre_norm(v1nt, config, Some(&ctx.region.chr))
                    });
                    if v1_ok || v2_ok {
                        let v2_drop = v2var_cow.into_owned();
                        let sv_drop = if let Some(v1nt) = matched_v1 {
                            let st = if is_fallback_likely_loh(config, v1nt, &v2_drop) {
                                LIKELY_LOH
                            } else {
                                GERMLINE
                            };
                            SomaticVariant {
                                variant1: v1nt.clone(),
                                variant2: Some(v2_drop),
                                status: st.to_string(),
                                sv1: String::new(),
                                sv2: String::new(),
                                end_is_variant2: true,
                                tumor_amplicon: None,
                                normal_amplicon: None,
                                v2_ref_variant: None,
                            }
                        } else {
                            let tumor = build_dropped_v2_placeholder(
                                config,
                                Some(v1),
                                &v2_drop,
                                &vtype,
                                ref_ctx,
                            );
                            SomaticVariant {
                                variant1: tumor,
                                variant2: Some(v2_drop),
                                status: STRONG_LOH.to_string(),
                                sv1: String::new(),
                                sv2: String::new(),
                                end_is_variant2: true,
                                tumor_amplicon: None,
                                normal_amplicon: None,
                                v2_ref_variant: None,
                            }
                        };
                        audit.capture_somatic_variant(
                            position,
                            sv_drop,
                            ctx.region,
                            config,
                            ref_ctx,
                            ctx.strict_bounds,
                            ctx.owner_range,
                        );
                    }
                }
            }
            continue;
        }
        let mut v2var = v2var_cow.into_owned();
        if v2var.var_type != vtype.as_ref() {
            v2var.var_type.clear();
            v2var.var_type.push_str(&vtype);
        }
        // potential LOH
        let v1nt = v1.variant_by_desc(&v2var.description);

        if let Some(v1nt) = v1nt {
            if v1nt.ref_allele == v1nt.var_allele {
                continue;
            }
            let type_str = if is_fallback_likely_loh(config, v1nt, &v2var) {
                LIKELY_LOH
            } else {
                GERMLINE
            };
            let mut v1nt_out = v1nt.clone();
            if do_left_align || refresh_vt {
                let vt1 = v1nt_out.var_type_cow();
                if v1nt_out.var_type != vt1.as_ref() {
                    v1nt_out.var_type.clear();
                    v1nt_out.var_type.push_str(&vt1);
                }
                v1nt_out.normalize_postprocess(
                    ref_ctx,
                    do_left_align,
                    refresh_vt,
                    indel_only_shift3,
                );
                v2var.normalize_postprocess(ref_ctx, do_left_align, refresh_vt, indel_only_shift3);
                if skip_eq_non_pileup
                    && (v1nt_out.ref_allele == v1nt_out.var_allele
                        || v2var.ref_allele == v2var.var_allele)
                {
                    continue;
                }
            } else if v2var.var_type == COMPLEX {
                v1nt_out.adj_complex_compat(refresh_vt);
                if skip_eq_non_pileup && v1nt_out.ref_allele == v1nt_out.var_allele {
                    continue;
                }
                if !refresh_vt {
                    v1nt_out.var_type = v1nt_out.var_type();
                }
                if indel_only_shift3
                    && !v1nt_out.var_allele.starts_with('<')
                    && v1nt_out.ref_allele.len() == v1nt_out.var_allele.len()
                {
                    v1nt_out.shift3 = 0;
                    v2var.shift3 = 0;
                }
            } else {
                v1nt_out.var_type = v1nt_out.var_type();
                if indel_only_shift3
                    && !v1nt_out.var_allele.starts_with('<')
                    && v1nt_out.ref_allele.len() == v1nt_out.var_allele.len()
                {
                    v1nt_out.shift3 = 0;
                    v2var.shift3 = 0;
                }
            }
            if called_norm_keys.is_some_and(|keys| norm_keys_contains_variant(keys, &v1nt_out)) {
                continue;
            }
            let sv1_out = if !config.sv_mode.is_new_engine()
                || config.no_sv
                || super::variant_owns_new_sv_metadata(&v1nt_out)
            {
                v1.sv.clone()
            } else {
                String::new()
            };
            results.push(SomaticVariant {
                variant1: v1nt_out,
                variant2: Some(v2var),
                status: type_str.to_string(),
                sv1: sv1_out,
                sv2: String::new(),
                end_is_variant2: true,
                tumor_amplicon: None,
                normal_amplicon: None,
                v2_ref_variant: if reconcile_split {
                    v2_ref_cow.as_deref().cloned().map(Box::new)
                } else {
                    None
                },
            });
        } else {
            if v2var.ref_allele == v2var.var_allele {
                continue;
            }
            let mut v2var_out = v2var;
            v2var_out.normalize_postprocess(ref_ctx, do_left_align, refresh_vt, indel_only_shift3);
            if skip_eq_non_pileup && v2var_out.ref_allele == v2var_out.var_allele {
                continue;
            }
            if called_norm_keys.is_some_and(|keys| norm_keys_contains_variant(keys, &v2var_out)) {
                continue;
            }
            if reconcile_split {
                if let Some((_, mut v1_matched)) = find_reconciled_candidate(
                    v1,
                    &v2var_out.description,
                    &v2var_out,
                    config,
                    ref_ctx,
                ) {
                    let type_str = if is_fallback_likely_loh(config, &v1_matched, &v2var_out) {
                        LIKELY_LOH
                    } else {
                        GERMLINE
                    };
                    if v1_matched.var_type.is_empty() {
                        v1_matched.var_type = v1_matched.var_type();
                    }
                    let sv1_out = if !config.sv_mode.is_new_engine()
                        || config.no_sv
                        || super::variant_owns_new_sv_metadata(&v1_matched)
                    {
                        v1.sv.clone()
                    } else {
                        String::new()
                    };
                    results.push(SomaticVariant {
                        variant1: v1_matched,
                        variant2: Some(v2var_out),
                        status: type_str.to_string(),
                        sv1: sv1_out,
                        sv2: String::new(),
                        end_is_variant2: true,
                        tumor_amplicon: None,
                        normal_amplicon: None,
                        v2_ref_variant: v2_ref_cow.as_deref().cloned().map(Box::new),
                    });
                    continue;
                }
            }
            // Build a placeholder variant1 from sample1's reference info
            let mut var_for_print = build_var_for_print_from_v1_compat(
                v1,
                config.compat.reconcile_vd_dp,
                config.compat.reconcile_rd_vd_dp,
                config.compat.reconcile_strand_and_hq_sums,
                config.compat.exact_binary_half_even,
            );
            if config.compat.complex_non_conflicting_ref_depth
                && v2var_out.is_sw52_complex_origin_candidate()
            {
                if let Some(st) =
                    crate::variations::ComplexConflictSpan::from_normalized_alleles_with_ref(
                        v2var_out.start_pos,
                        v2var_out.end_pos,
                        &v2var_out.ref_allele,
                        &v2var_out.var_allele,
                        ref_ctx,
                    )
                    .and_then(|sp| v1.lookup_complex_span_ref(sp))
                {
                    crate::complex_ref::apply_span_stats_to_placeholder(
                        &mut var_for_print,
                        st,
                        config,
                    );
                    reconcile_variant_dp_with_tie(
                        &mut var_for_print,
                        config.compat.reconcile_vd_dp,
                        config.compat.reconcile_rd_vd_dp,
                        config.compat.reconcile_strand_and_hq_sums,
                        config.compat.exact_binary_half_even,
                    );
                }
            }
            // Shared columns (ref/var alleles, type) come from normal variant
            var_for_print.ref_allele = v2var_out.ref_allele.clone();
            var_for_print.var_allele = v2var_out.var_allele.clone();
            var_for_print.var_type = v2var_out.var_type.clone();
            var_for_print.start_pos = v2var_out.start_pos;
            var_for_print.end_pos = v2var_out.end_pos;
            var_for_print.shift3 = v2var_out.shift3;
            var_for_print.msi = v2var_out.msi;
            var_for_print.msint = v2var_out.msint;
            var_for_print.own_msi = v2var_out.own_msi;
            var_for_print.left_seq = v2var_out.left_seq.clone();
            var_for_print.right_seq = v2var_out.right_seq.clone();
            var_for_print.debug.clone_from(&v2var_out.debug);
            results.push(SomaticVariant {
                variant1: var_for_print,
                variant2: Some(v2var_out),
                status: STRONG_LOH.to_string(),
                sv1: String::new(),
                sv2: String::new(),
                end_is_variant2: true,
                tumor_amplicon: None,
                normal_amplicon: None,
                v2_ref_variant: if reconcile_split {
                    v2_ref_cow.as_deref().cloned().map(Box::new)
                } else {
                    None
                },
            });
        }
    }
    sv2_cow
}

/// Analyse and output variations from BAM1 based on variations from BAM2.
///
/// Ports `SomaticPostProcessModule.printVariationsFromFirstSample()` (`SomaticPostProcessModule.java:156-275`,
/// plus opt-in `CompatProfile::somatic_continue_after_bad_var` from `joachimwolff/VarDictJava#4`,
/// `clintval/vartovcf#139`, `clintval/vartovcf#149`).
#[expect(
    clippy::too_many_arguments,
    reason = "internal first-sample somatic wrapper threads combine callback, reference context, and PreVcfDrop audit metadata"
)]
fn print_variations_from_first_sample(
    config: &Config,
    position: i32,
    v1: std::borrow::Cow<'_, Vars>,
    v2: std::borrow::Cow<'_, Vars>,
    chr: &str,
    splice: &mut std::borrow::Cow<'_, rustc_hash::FxHashSet<String>>,
    results: &mut Vec<SomaticVariant>,
    pipeline: Option<&PositionPipelineFn<'_>>,
    max_read_length: &mut i32,
    ref_ctx: RefCtx<'_>,
    audit_ctx: Option<AuditCtx<'_>>,
) {
    let mut called_from_first_sample = rustc_hash::FxHashSet::default();
    print_variations_from_first_sample_inner_with_ref(
        config,
        position,
        v1,
        v2,
        chr,
        splice,
        results,
        pipeline,
        max_read_length,
        ref_ctx,
        audit_ctx,
        &mut called_from_first_sample,
    );
}

#[cfg(test)]
fn print_variations_from_first_sample_inner(
    config: &Config,
    position: i32,
    v1: std::borrow::Cow<'_, Vars>,
    v2: std::borrow::Cow<'_, Vars>,
    chr: &str,
    splice: &mut std::borrow::Cow<'_, rustc_hash::FxHashSet<String>>,
    results: &mut Vec<SomaticVariant>,
    pipeline: Option<&PositionPipelineFn<'_>>,
    max_read_length: &mut i32,
    called_from_first_sample: &mut rustc_hash::FxHashSet<String>,
) {
    print_variations_from_first_sample_inner_with_ref(
        config,
        position,
        v1,
        v2,
        chr,
        splice,
        results,
        pipeline,
        max_read_length,
        None,
        None,
        called_from_first_sample,
    );
}

/// Description→index table over `Vars::variants`, later duplicates winning to match
/// `Vars::variant_by_desc`'s reverse scan. Owned keys keep the table usable across
/// `v2.to_mut()` mutations; it is only built when `var_desc_to_variant` is empty
/// (the case where every lookup and update linearly rescans all alleles).
type V2DescIndex = rustc_hash::FxHashMap<String, usize>;

fn build_desc_index(vars: &Vars) -> Option<V2DescIndex> {
    vars.var_desc_to_variant.is_empty().then(|| {
        let mut index = V2DescIndex::default();
        for (i, variant) in vars.variants.iter().enumerate() {
            index.insert(variant.description.clone(), i);
        }
        index
    })
}

fn lookup_v2_by_desc<'a>(
    v2: &'a Vars,
    index: Option<&V2DescIndex>,
    desc: &str,
) -> Option<&'a Variant> {
    match index {
        // Every variant description is indexed and updates preserve descriptions,
        // so a miss cannot be hiding a variant that a reverse scan would find.
        Some(index) => index.get(desc).and_then(|&i| v2.variants.get(i)),
        None => v2.variant_by_desc(desc),
    }
}

fn update_v2_by_desc(v2: &mut Vars, index: Option<&V2DescIndex>, desc: &str, updated: Variant) {
    match index.and_then(|index| index.get(desc)) {
        Some(&i) => {
            if let Some(slot) = v2.variants.get_mut(i) {
                *slot = updated;
            }
        }
        None => v2.update_variant_by_desc(desc, updated),
    }
}

#[expect(
    clippy::too_many_arguments,
    reason = "internal first-sample somatic engine threads combine callback, reference context, and PreVcfDrop audit metadata"
)]
fn print_variations_from_first_sample_inner_with_ref(
    config: &Config,
    position: i32,
    v1: std::borrow::Cow<'_, Vars>,
    mut v2: std::borrow::Cow<'_, Vars>,
    chr: &str,
    splice: &mut std::borrow::Cow<'_, rustc_hash::FxHashSet<String>>,
    results: &mut Vec<SomaticVariant>,
    pipeline: Option<&PositionPipelineFn<'_>>,
    max_read_length: &mut i32,
    ref_ctx: RefCtx<'_>,
    audit_ctx: Option<AuditCtx<'_>>,
    called_from_first_sample: &mut rustc_hash::FxHashSet<String>,
) {
    let continue_after_bad = config.compat.somatic_continue_after_bad_var;
    let rescue_trailing_v2 = continue_after_bad || config.compat.somatic_multiallelic_loh_rescue;
    let reconcile_split = config.compat.somatic_reconcile_split_alleles;
    let skip_eq_non_pileup = !config.pileup && config.compat.sanitize_iupac_alt_alleles;
    let refresh_vt = config.compat.recompute_vartype_after_adj_complex;
    let do_left_align = crate::variations::canonical_left_align_enabled(config);
    let indel_only_shift3 = config.compat.indel_only_shift3;
    let run_trailing_v2 = rescue_trailing_v2 && !v2.variants.is_empty();
    let v2_desc_index = build_desc_index(&v2);
    let is_solo_suppressed_v1_weak_inv = |cand: &Variant, v2_vars: &Vars| -> bool {
        !run_trailing_v2
            && is_suppressed_weak_split_inv(config, cand)
            && (!reconcile_split || cand.var_allele.contains('<'))
            && (pipeline.is_none() || cand.description.contains('<'))
            && lookup_v2_by_desc(v2_vars, v2_desc_index.as_ref(), &cand.description).is_none()
    };
    let mut called_norm_keys: Vec<NormAlleleKey> = Vec::new();
    // Keep `v1` unconsumed until `entry_passes` succeeds so the LOH-only early return
    // preserves `v1.variant_by_desc`, `v1.variants.first()`, `v1.ref_variant`, and `v1.sv`.
    // Under `somatic_continue_after_bad_var` (`joachimwolff/VarDictJava#4`), scan all
    // candidates in `v1.variants` so `[bad_0, good_1]` enters the `v1` loop; under
    // `sanitize_iupac_alt_alleles` (`AstraZeneca-NGS/VarDictJava#267`), ignore sanitized
    // `REF == ALT` candidates upfront so normal-only `StrongLOH` and subsequent alleles fall through cleanly.
    let entry_passes = if continue_after_bad {
        v1.variants.iter().any(|cand| {
            (!skip_eq_non_pileup || cand.ref_allele != cand.var_allele)
                && !is_solo_suppressed_v1_weak_inv(cand, &v2)
                && {
                    let vt = cand.var_type_cow();
                    cand.is_good_var(v1.ref_variant.as_ref(), &vt, splice, config)
                }
        })
    } else {
        v1.variants
            .iter()
            .find(|cand| {
                (!skip_eq_non_pileup || cand.ref_allele != cand.var_allele)
                    && !is_solo_suppressed_v1_weak_inv(cand, &v2)
            })
            .is_some_and(|first_v| {
                let vt = first_v.var_type_cow();
                first_v.is_good_var(v1.ref_variant.as_ref(), &vt, splice, config)
            })
    };

    if !entry_passes {
        if let Some(audit) = config.active_pre_vcf_audit() {
            for cand in &v1.variants {
                if (!skip_eq_non_pileup || cand.ref_allele != cand.var_allele)
                    && !is_solo_suppressed_v1_weak_inv(cand, &v2)
                {
                    let vt = cand.var_type_cow();
                    if !cand.is_good_var(v1.ref_variant.as_ref(), &vt, splice, config) {
                        audit_dropped_v1_var(
                            audit,
                            config,
                            position,
                            cand,
                            &v2,
                            v2_desc_index.as_ref(),
                            ref_ctx,
                            audit_ctx,
                        );
                    }
                }
            }
        }
        if v2.variants.is_empty() {
            return;
        }
        let start_idx = results.len();
        let sv2_cow = emit_v2_loh_fallback_with_ref(
            config, position, &v1, v2, splice, None, None, ref_ctx, audit_ctx, results,
        );
        stamp_somatic_sv2(results, start_idx, sv2_cow, config);
        return;
    }

    // Ports SomaticPostProcessModule.java:172-186 — in Java, `v2.variants` and
    // `v2.varDescriptionStringToVariants` hold references to the same `Variant`
    // objects. When `determinateType` calls `v2nt.isNoise()`, it mutates `v2nt`
    // in place (`totalPosCoverage -= positionCoverage`, etc.), so a subsequent
    // tumor variant at the same position that falls into the `v2nt == null`
    // branch reads the mutated `v2.variants.get(0).totalPosCoverage`.
    // Keep `v2` via `Cow` (`to_mut()` mutates in place on `Cow::Owned` and clones lazily
    // on `Cow::Borrowed` only when a subsequent tumor variant exists at this locus,
    // `palakpsheth/VarDictRust#45`).
    // When `run_trailing_v2` is true (`joachimwolff/VarDictJava#4`), keep `v1` borrowed
    // across the `v1` loop so `emit_v2_loh_fallback` still has `v1.variant_by_desc` and
    // `v1.ref_variant` (`build_var_for_print_from_v1_compat`).
    let mut v1_slot = Some(v1);
    let start_idx = results.len();
    {
        let (v1_ref_cow, v1_iter, sv1_cow) = if run_trailing_v2 {
            match v1_slot.as_deref() {
                Some(v1_keep) => super::unpack_cow_vars(std::borrow::Cow::Borrowed(v1_keep)),
                None => return,
            }
        } else {
            match v1_slot.take() {
                Some(v1_move) => super::unpack_cow_vars(v1_move),
                None => return,
            }
        };
        let v1_len = v1_iter.len();
        let mut checked_non_eq = false;

        for (idx, vref_cow) in v1_iter.enumerate() {
            if skip_eq_non_pileup && vref_cow.ref_allele == vref_cow.var_allele {
                continue;
            }
            if is_solo_suppressed_v1_weak_inv(vref_cow.as_ref(), &v2) {
                continue;
            }
            let vartype_check = vref_cow.var_type_cow();
            let need_good_check = if skip_eq_non_pileup || !run_trailing_v2 {
                continue_after_bad || checked_non_eq
            } else {
                continue_after_bad || idx > 0
            };
            checked_non_eq = true;
            if need_good_check
                && !vref_cow.is_good_var(v1_ref_cow.as_deref(), &vartype_check, splice, config)
            {
                if let Some(audit) = config.active_pre_vcf_audit() {
                    audit_dropped_v1_var(
                        audit,
                        config,
                        position,
                        vref_cow.as_ref(),
                        &v2,
                        v2_desc_index.as_ref(),
                        ref_ctx,
                        audit_ctx,
                    );
                }
                if continue_after_bad {
                    continue;
                }
                break;
            }
            if vref_cow.ref_allele == vref_cow.var_allele {
                continue;
            }

            let mut vref = vref_cow.into_owned();
            if vref.var_type != vartype_check.as_ref() {
                vref.var_type.clear();
                vref.var_type.push_str(&vartype_check);
            }
            // Capture post-`adj_complex` / pre-`canonical_left_align` coordinate span so
            // `combine_analysis` stays centered on `position` even when `Switch 35` rolls a
            // repeat indel upstream by `> max_read_length` bp.
            let pre_left_align_bounds = do_left_align.then(|| vref.post_adj_complex_bounds());
            vref.normalize_postprocess(ref_ctx, do_left_align, refresh_vt, indel_only_shift3);
            if let (Some(hc), Some((_, chr, _))) = (config.hotspot_catalog.as_deref(), ref_ctx) {
                vref.is_hotspot |=
                    hc.matches_cpra(chr, vref.start_pos, &vref.ref_allele, &vref.var_allele);
            }
            let (combine_win_start, combine_win_end) =
                pre_left_align_bounds.unwrap_or((vref.start_pos, vref.end_pos));
            if skip_eq_non_pileup && vref.ref_allele == vref.var_allele {
                continue;
            }
            if rescue_trailing_v2 {
                called_from_first_sample.insert(vref.description.clone());
            }
            let has_more_v1 = idx + 1 < v1_len;
            let nt = vref.description.as_str();

            // Single-allele Cow::Owned fast-path on v2: when no further v1 variants follow,
            // trailing v2 rescue is off, v2 is Owned, var_desc_to_variant is
            // empty, and v2.variants holds solely `nt`, pop `v2`'s Variant without cloning.
            let popped_v2nt = if !has_more_v1 && !rescue_trailing_v2 && !reconcile_split {
                match v2 {
                    std::borrow::Cow::Owned(ref mut v2_owned)
                        if v2_owned.var_desc_to_variant.is_empty()
                            && v2_owned.variants.len() == 1
                            && v2_owned
                                .variants
                                .first()
                                .is_some_and(|v| v.description == nt) =>
                    {
                        v2_owned.variants.pop()
                    }
                    _ => None,
                }
            } else {
                None
            };

            let v2nt = match popped_v2nt {
                Some(v) => Some(v),
                None => lookup_v2_by_desc(&v2, v2_desc_index.as_ref(), nt).cloned(),
            };

            if let Some(mut v2nt_var) = v2nt {
                if reconcile_split
                    && run_trailing_v2
                    && !norm_keys_contains_variant(&called_norm_keys, &vref)
                {
                    called_norm_keys.push(norm_allele_key_from_variant(&vref));
                }
                if do_left_align || refresh_vt {
                    let vt2 = v2nt_var.var_type_cow();
                    if v2nt_var.var_type != vt2.as_ref() {
                        v2nt_var.var_type.clear();
                        v2nt_var.var_type.push_str(&vt2);
                    }
                    v2nt_var.normalize_postprocess(
                        ref_ctx,
                        do_left_align,
                        refresh_vt,
                        indel_only_shift3,
                    );
                } else if indel_only_shift3
                    && !vref.var_allele.starts_with('<')
                    && vref.ref_allele.len() == vref.var_allele.len()
                {
                    v2nt_var.shift3 = 0;
                }
                let type_str = determinate_type(
                    config,
                    v2.ref_variant.as_ref(),
                    &vref,
                    &mut v2nt_var,
                    splice,
                );
                if has_more_v1 {
                    update_v2_by_desc(v2.to_mut(), v2_desc_index.as_ref(), nt, v2nt_var.clone());
                }
                results.push(SomaticVariant {
                    variant1: vref,
                    variant2: Some(v2nt_var),
                    status: type_str,
                    sv1: String::new(),
                    sv2: String::new(),
                    end_is_variant2: true,
                    tumor_amplicon: None,
                    normal_amplicon: None,
                    v2_ref_variant: if reconcile_split {
                        v2.ref_variant.as_ref().cloned().map(Box::new)
                    } else {
                        None
                    },
                });
            } else if let Some((matched_desc, mut v2_matched)) = reconcile_split
                .then(|| find_reconciled_candidate(&v2, nt, &vref, config, ref_ctx))
                .flatten()
            {
                if run_trailing_v2 && !norm_keys_contains_variant(&called_norm_keys, &vref) {
                    called_norm_keys.push(norm_allele_key_from_variant(&vref));
                }
                let type_str = determinate_type(
                    config,
                    v2.ref_variant.as_ref(),
                    &vref,
                    &mut v2_matched,
                    splice,
                );
                if has_more_v1 {
                    update_v2_by_desc(
                        v2.to_mut(),
                        v2_desc_index.as_ref(),
                        &matched_desc,
                        v2_matched.clone(),
                    );
                }
                called_from_first_sample.insert(matched_desc);
                if indel_only_shift3
                    && !vref.var_allele.starts_with('<')
                    && vref.ref_allele.len() == vref.var_allele.len()
                {
                    v2_matched.shift3 = 0;
                }
                results.push(SomaticVariant {
                    variant1: vref,
                    variant2: Some(v2_matched),
                    status: type_str,
                    sv1: String::new(),
                    sv2: String::new(),
                    end_is_variant2: true,
                    tumor_amplicon: None,
                    normal_amplicon: None,
                    v2_ref_variant: v2.ref_variant.as_ref().cloned().map(Box::new),
                });
            } else {
                // sample 1 only, should be strong somatic (SomaticPostProcessModule.java:177)
                let mut type_str: &'static str = STRONG_SOMATIC;
                let mut combined_v2nt: Option<Variant> = None;

                // combineAnalysis gate (:193-197): not SNV, description longer than 10
                // or matching MINUS_NUM_NUM (-\d\d), low pos coverage, and not an SV
                // ('<') → re-run the pipeline on both BAMs combined.
                // Under `--sv=local|graph|full`, SVs already jointly colored-scored by
                // `run_local_sv_somatic` (`Vars.sv` / `Variant.sv` non-empty) bypass
                // single-pass `combine_analysis` so low-VD somatic SVs are never dropped
                // when combined Tumor+Normal AF dips below `config.freq`.
                let local_sv_scored = config.sv_mode.is_new_engine()
                    && !config.no_sv
                    && (!sv1_cow.is_empty() || !vref.sv.is_empty())
                    && super::variant_owns_new_sv_metadata(&vref);
                if !local_sv_scored
                    && vref.var_type != SNV
                    && (nt.len() > 10 || minus_num_num_find(nt))
                    && i64::from(vref.pos_coverage) < i64::from(config.min_reads) + 3
                    && !nt.contains('<')
                {
                    if let Some(pipeline_fn) = pipeline {
                        match combine_analysis_with_bounds(
                            config,
                            pipeline_fn,
                            &vref,
                            combine_win_start,
                            combine_win_end,
                            chr,
                            position,
                            splice,
                            max_read_length,
                        ) {
                            CombineVerdict::Skip => {
                                // FALSE → skip this variant (:202-204)
                                continue;
                            }
                            CombineVerdict::Germline(v) => {
                                type_str = GERMLINE;
                                combined_v2nt = Some(*v);
                            }
                            CombineVerdict::Keep => {} // "" keeps StrongSomatic
                        }
                    }
                }

                if reconcile_split
                    && run_trailing_v2
                    && !(type_str == STRONG_SOMATIC && is_suppressed_weak_split_inv(config, &vref))
                    && !norm_keys_contains_variant(&called_norm_keys, &vref)
                {
                    called_norm_keys.push(norm_allele_key_from_variant(&vref));
                }

                if type_str == STRONG_SOMATIC {
                    let v2_span_stats = if config.compat.complex_non_conflicting_ref_depth
                        && vref.is_sw52_complex_origin_candidate()
                    {
                        crate::variations::ComplexConflictSpan::from_normalized_alleles_with_ref(
                            vref.start_pos,
                            vref.end_pos,
                            &vref.ref_allele,
                            &vref.var_allele,
                            ref_ctx,
                        )
                        .and_then(|sp| v2.lookup_complex_span_ref(sp).copied())
                    } else {
                        None
                    };
                    let mut var_for_print = match v2 {
                        std::borrow::Cow::Owned(ref mut v2_owned)
                            if !has_more_v1
                                && !rescue_trailing_v2
                                && v2_owned.variants.is_empty() =>
                        {
                            let mut rv = v2_owned.ref_variant.take();
                            if let Some(ref mut vp) = rv {
                                reconcile_variant_dp_with_tie(
                                    vp,
                                    config.compat.reconcile_vd_dp,
                                    config.compat.reconcile_rd_vd_dp,
                                    config.compat.reconcile_strand_and_hq_sums,
                                    config.compat.exact_binary_half_even,
                                );
                            }
                            rv
                        }
                        _ => build_var_for_print_from_v2_compat(
                            &v2,
                            config.compat.reconcile_vd_dp,
                            config.compat.reconcile_rd_vd_dp,
                            config.compat.reconcile_strand_and_hq_sums,
                            config.compat.exact_binary_half_even,
                        ),
                    };
                    if let (Some(ref mut vp), Some(ref st)) = (&mut var_for_print, &v2_span_stats) {
                        crate::complex_ref::apply_span_stats_to_placeholder(vp, st, config);
                        reconcile_variant_dp_with_tie(
                            vp,
                            config.compat.reconcile_vd_dp,
                            config.compat.reconcile_rd_vd_dp,
                            config.compat.reconcile_strand_and_hq_sums,
                            config.compat.exact_binary_half_even,
                        );
                    }
                    // SomaticOutputVariant(vref, vref, vref, varForPrint, …) (:212)
                    results.push(SomaticVariant {
                        variant1: vref,
                        variant2: var_for_print,
                        status: type_str.to_string(),
                        sv1: String::new(),
                        sv2: String::new(),
                        end_is_variant2: false,
                        tumor_amplicon: None,
                        normal_amplicon: None,
                        v2_ref_variant: None,
                    });
                } else {
                    // SomaticOutputVariant(vref, vref, vref, v2nt, …) (:215): header and
                    // end fields stay with vref; the var2 columns carry the
                    // combine-adjusted placeholder.
                    results.push(SomaticVariant {
                        variant1: vref,
                        variant2: combined_v2nt,
                        status: type_str.to_string(),
                        sv1: String::new(),
                        sv2: String::new(),
                        end_is_variant2: false,
                        tumor_amplicon: None,
                        normal_amplicon: None,
                        v2_ref_variant: None,
                    });
                }
            }
        }

        // Stamp `sv1` ONLY onto rows emitted by the `v1` loop so normal-only `StrongLOH`
        // rows appended by `emit_v2_loh_fallback` preserve `sv1 == ""` (`SomaticPostProcessModule.java:270`).
        stamp_somatic_sv1(results, start_idx, sv1_cow, config);
    }

    let sv2_cow: std::borrow::Cow<'_, str> = match (run_trailing_v2, v1_slot.as_deref()) {
        (true, Some(v1_kept)) => emit_v2_loh_fallback_with_ref(
            config,
            position,
            v1_kept,
            v2,
            splice,
            Some(called_from_first_sample),
            reconcile_split.then_some(called_norm_keys.as_slice()),
            ref_ctx,
            audit_ctx,
            results,
        ),
        _ => match v2 {
            std::borrow::Cow::Borrowed(vars) => std::borrow::Cow::Borrowed(vars.sv.as_str()),
            std::borrow::Cow::Owned(vars) => std::borrow::Cow::Owned(vars.sv),
        },
    };
    stamp_somatic_sv2(results, start_idx, sv2_cow, config);
}

/// Analyse and output variations from BAM2 based on variations from BAM1.
///
/// Ports `SomaticPostProcessModule.printVariationsFromSecondSample()`
/// (SomaticPostProcessModule.java:285-336).
#[expect(
    clippy::too_many_arguments,
    reason = "internal second-sample somatic caller threads combine callback, reference context, and PreVcfDrop audit metadata"
)]
fn print_variations_from_second_sample(
    config: &Config,
    v1: std::borrow::Cow<'_, Vars>,
    v2: std::borrow::Cow<'_, Vars>,
    chr: &str,
    position: i32,
    splice: &mut std::borrow::Cow<'_, rustc_hash::FxHashSet<String>>,
    results: &mut Vec<SomaticVariant>,
    pipeline: Option<&PositionPipelineFn<'_>>,
    max_read_length: &mut i32,
    ref_ctx: RefCtx<'_>,
    audit_ctx: Option<AuditCtx<'_>>,
) {
    let do_left_align = crate::variations::canonical_left_align_enabled(config);
    let indel_only_shift3 = config.compat.indel_only_shift3;
    let reconcile_split = config.compat.somatic_reconcile_split_alleles;
    let (mut v1_ref_cow, v1_complex_spans) = match v1 {
        std::borrow::Cow::Borrowed(vars) => (
            vars.ref_variant.as_ref().map(std::borrow::Cow::Borrowed),
            std::borrow::Cow::Borrowed(vars.complex_span_ref.as_slice()),
        ),
        std::borrow::Cow::Owned(Vars {
            ref_variant,
            complex_span_ref,
            ..
        }) => (
            ref_variant.map(std::borrow::Cow::Owned),
            std::borrow::Cow::Owned(complex_span_ref),
        ),
    };
    let (v2_ref_cow, mut v2_iter, sv2_cow) = super::unpack_cow_vars(v2);

    let start_idx = results.len();
    while let Some(v2var_cow) = v2_iter.next() {
        if v2var_cow.ref_allele == v2var_cow.var_allele {
            continue;
        }
        let vtype = v2var_cow.var_type_cow();
        if !v2var_cow.is_good_var(v2_ref_cow.as_deref(), &vtype, splice, config) {
            if let (Some(audit), Some(ctx)) = (config.active_pre_vcf_audit(), audit_ctx) {
                if audit.may_accept_pre_norm(v2var_cow.as_ref(), config, Some(&ctx.region.chr)) {
                    let v2_drop = v2var_cow.into_owned();
                    let mut tumor =
                        build_dropped_v2_placeholder(config, None, &v2_drop, &vtype, ref_ctx);
                    if let Some(ref v1_ref) = v1_ref_cow {
                        tumor.ref_fwd_cov = v1_ref.fwd.max(0);
                        tumor.ref_rev_cov = v1_ref.rev.max(0);
                        tumor.total_pos_cov = v1_ref
                            .total_pos_cov
                            .max(tumor.ref_fwd_cov.saturating_add(tumor.ref_rev_cov));
                        tumor.ref_f1r2 = v1_ref.f1r2;
                        tumor.ref_f2r1 = v1_ref.f2r1;
                        tumor.ref_hp1 = v1_ref.alt_hp1;
                        tumor.ref_hp2 = v1_ref.alt_hp2;
                        tumor.dom_ps = v1_ref.dom_ps;
                    }
                    let sv_drop = SomaticVariant {
                        variant1: tumor,
                        variant2: Some(v2_drop),
                        status: STRONG_LOH.to_string(),
                        sv1: String::new(),
                        sv2: String::new(),
                        end_is_variant2: true,
                        tumor_amplicon: None,
                        normal_amplicon: None,
                        v2_ref_variant: None,
                    };
                    audit.capture_somatic_variant(
                        position,
                        sv_drop,
                        ctx.region,
                        config,
                        ref_ctx,
                        ctx.strict_bounds,
                        ctx.owner_range,
                    );
                }
            }
            continue;
        }
        let mut v2var = v2var_cow.into_owned();
        if v2var.var_type != vtype.as_ref() {
            v2var.var_type.clear();
            v2var.var_type.push_str(&vtype);
        }

        // combineAnalysis gate (:301-302): low normal coverage, not an SV, long
        // description or a -\d\d pattern (MINUS_NUM_NUM, Patterns.java:18)
        let local_sv_scored = config.sv_mode.is_new_engine()
            && !config.no_sv
            && (!sv2_cow.is_empty() || !v2var.sv.is_empty())
            && super::variant_owns_new_sv_metadata(&v2var);
        let description = &v2var.description;
        let should_combine = !local_sv_scored
            && i64::from(v2var.pos_coverage) < i64::from(config.min_reads) + 3
            && !description.contains('<')
            && (description.len() > 10 || minus_num_num_find(description));
        let mut type_str: &'static str = STRONG_LOH;
        let mut tumor_from_combine: Option<Variant> = None;
        if should_combine {
            if let Some(pipeline_fn) = pipeline {
                match combine_analysis_with_bounds(
                    config,
                    pipeline_fn,
                    &v2var,
                    v2var.start_pos,
                    v2var.end_pos,
                    chr,
                    position,
                    splice,
                    max_read_length,
                ) {
                    CombineVerdict::Skip => continue, // :313-315
                    CombineVerdict::Germline(v) => {
                        type_str = GERMLINE; // :318-319
                        tumor_from_combine = Some(*v); // varForPrint = v1nt (:320)
                    }
                    CombineVerdict::Keep => {} // "" keeps StrongLOH
                }
            }
        }

        v2var.normalize_postprocess(
            ref_ctx,
            do_left_align,
            config.compat.recompute_vartype_after_adj_complex,
            indel_only_shift3,
        );
        if !config.pileup
            && config.compat.sanitize_iupac_alt_alleles
            && v2var.ref_allele == v2var.var_allele
        {
            continue;
        }

        let tumor_var = match tumor_from_combine {
            Some(mut t) => {
                // Java's SomaticOutputVariant(v2var, v2var, varForPrint, v2var, …)
                // (:333): header fields come from the ADJUSTED v2var while the
                // var1 columns carry the combine-adjusted placeholder. The Rust
                // printer takes header + var1 columns from variant1, so overlay
                // Java's adjusted-placeholder columns onto the adjusted v2var.
                t.start_pos = v2var.start_pos;
                t.end_pos = v2var.end_pos;
                t.ref_allele = v2var.ref_allele.clone();
                t.var_allele = v2var.var_allele.clone();
                t.var_type = v2var.var_type.clone();
                t.shift3 = v2var.shift3;
                t.msi = v2var.msi;
                t.msint = v2var.msint;
                t.own_msi = v2var.own_msi;
                t.left_seq = v2var.left_seq.clone();
                t.right_seq = v2var.right_seq.clone();
                t.debug.clone_from(&v2var.debug);
                t.duprate = 0.0; // fresh Variant in Java; never set by combineAnalysis
                t
            }
            None => {
                // Fallback: StrongLOH with reference placeholder (:322-327).
                // Header/allele fields are re-sourced from v2var exactly as the
                // SomaticOutputVariant constructor does.
                let mut var_for_print = if v2_iter.is_empty() {
                    match v1_ref_cow.take() {
                        Some(v1ref) => v1ref.into_owned(),
                        None => Variant::new(),
                    }
                } else {
                    match v1_ref_cow.as_deref() {
                        Some(v1ref) => v1ref.clone(),
                        None => Variant::new(),
                    }
                };
                if config.compat.complex_non_conflicting_ref_depth
                    && !v1_complex_spans.is_empty()
                    && v2var.is_sw52_complex_origin_candidate()
                {
                    if let Some(sp) =
                        crate::variations::ComplexConflictSpan::from_normalized_alleles_with_ref(
                            v2var.start_pos,
                            v2var.end_pos,
                            &v2var.ref_allele,
                            &v2var.var_allele,
                            ref_ctx,
                        )
                    {
                        if let Some(st) = crate::variations::lookup_complex_span_ref_in_slice(
                            &v1_complex_spans,
                            sp,
                        ) {
                            crate::complex_ref::apply_span_stats_to_placeholder(
                                &mut var_for_print,
                                st,
                                config,
                            );
                        }
                    }
                }
                reconcile_variant_dp_with_tie(
                    &mut var_for_print,
                    config.compat.reconcile_vd_dp,
                    config.compat.reconcile_rd_vd_dp,
                    config.compat.reconcile_strand_and_hq_sums,
                    config.compat.exact_binary_half_even,
                );
                var_for_print.ref_allele = v2var.ref_allele.clone();
                var_for_print.var_allele = v2var.var_allele.clone();
                var_for_print.var_type = v2var.var_type.clone();
                var_for_print.start_pos = v2var.start_pos;
                var_for_print.end_pos = v2var.end_pos;
                var_for_print.shift3 = v2var.shift3;
                var_for_print.msi = v2var.msi;
                var_for_print.msint = v2var.msint;
                var_for_print.own_msi = v2var.own_msi;
                var_for_print.left_seq = v2var.left_seq.clone();
                var_for_print.right_seq = v2var.right_seq.clone();
                var_for_print.debug.clone_from(&v2var.debug);
                var_for_print
            }
        };

        results.push(SomaticVariant {
            variant1: tumor_var,
            variant2: Some(v2var),
            status: type_str.to_string(),
            sv1: String::new(),
            sv2: String::new(),
            end_is_variant2: true,
            tumor_amplicon: None,
            normal_amplicon: None,
            v2_ref_variant: if reconcile_split {
                v2_ref_cow.as_deref().cloned().map(Box::new)
            } else {
                None
            },
        });
    }

    stamp_somatic_sv2(results, start_idx, sv2_cow, config);
}

/// Verdict of `combineAnalysis` — ports the `CombineAnalysisData.type` string.
enum CombineVerdict {
    /// Java `"FALSE"`: the combined run contradicts the variant — caller skips it.
    Skip,
    /// Java `""`: keep the current status (StrongSomatic / StrongLOH fallback).
    Keep,
    /// Java `"Germline"`: variant2 was filled by subtraction (combined − variant1).
    Germline(Box<Variant>),
}

/// Re-run the pipeline on both BAMs combined to decide whether a sample-specific
/// variant is real: combined evidence ≥ minr over the base sample → Germline,
/// contradictory/absent → FALSE, otherwise keep.
///
/// Ports `SomaticPostProcessModule.combineAnalysis()` (SomaticPostProcessModule.java:385-476).
/// `variant1` is the variant being tested (tumor side in printVariationsFromFirstSample,
/// normal side in printVariationsFromSecondSample); `position` is the pileup iteration
/// position key the caller is processing — the combined result is looked up by that key
/// and the description string (Java getVarMaybe(vars, position, varn, descriptionString),
/// :408), NOT by the variant's own start_pos.
#[cfg(test)]
fn combine_analysis(
    config: &Config,
    pipeline: &PositionPipelineFn<'_>,
    variant1: &Variant,
    chr: &str,
    position: i32,
    splice: &mut std::borrow::Cow<'_, rustc_hash::FxHashSet<String>>,
    max_read_length: &mut i32,
) -> CombineVerdict {
    combine_analysis_with_bounds(
        config,
        pipeline,
        variant1,
        variant1.start_pos,
        variant1.end_pos,
        chr,
        position,
        splice,
        max_read_length,
    )
}

fn combine_analysis_with_bounds(
    config: &Config,
    pipeline: &PositionPipelineFn<'_>,
    variant1: &Variant,
    win_start: i32,
    win_end: i32,
    chr: &str,
    position: i32,
    splice: &mut std::borrow::Cow<'_, rustc_hash::FxHashSet<String>>,
    max_read_length: &mut i32,
) -> CombineVerdict {
    if config.verbose {
        crate::verbose_eprintln!(
            "Start Combine {} {}",
            position,
            crate::util::SanitizedBytes(variant1.description.as_bytes())
        );
    }
    // Don't do it for structural variants (:394)
    if i64::from(win_end) - i64::from(win_start) > i64::from(config.sv_min_len) {
        return CombineVerdict::Keep;
    }

    // Region spans the unshifted post-adj_complex variant ± maxReadLength (:398)
    let region = Region {
        chr: chr.to_string(),
        start: crate::types::Pos1(win_start.saturating_sub(*max_read_length).max(1) as u32),
        end: crate::types::Pos1(win_end.saturating_add(*max_read_length).max(1) as u32),
        gene: String::new(),
        amplicon: None,
    };

    // Java: a pipeline exception escapes combineAnalysis to accept()'s per-position
    // try/catch (:89-91) → printExceptionAndContinue prints it and processing
    // continues from the next position; abort only after >10 continued exceptions
    // (Utils.java:261-278, Configuration.java:300). The port keeps the FALSE-skip
    // control flow but emits the error instead of swallowing it.
    // Always pass the outer `aligned_variants` pileup map key `position` (never
    // `variant1.start_pos`, which `ToVarsBuilder` shifts on deletions/`+AT&GC`/`-3`).
    let combined_vars = match pipeline(&region, splice.to_mut(), max_read_length, position) {
        Ok(vars) => vars,
        Err(e) => {
            if config.verbose {
                crate::verbose_eprintln!(
                    "There was Exception while processing position on {}. The processing will be continued from the next position.: {}",
                    position, e
                );
            }
            return CombineVerdict::Skip;
        }
    };

    // Look up by ITERATION position key and description in the map (:408).
    let Some(combined_var) = combined_vars
        .as_ref()
        .and_then(|pv| pv.variant_by_desc(variant1.description.as_str()))
    else {
        // vref == null → FALSE (:475)
        return CombineVerdict::Skip;
    };

    let base_pc = variant1.pos_coverage;
    let comb_pc = combined_var.pos_coverage;
    let min_reads_bias = i32::try_from(config.min_reads_bias).unwrap_or(i32::MAX);

    if i64::from(comb_pc) - i64::from(base_pc) >= i64::from(config.min_reads) {
        // Enough extra evidence in the other sample: fill variant2 by subtraction
        // (combined − variant1), clamped at zero (:414-436)
        let mut var2 = Variant::new();
        var2.total_pos_cov = combined_var
            .total_pos_cov
            .saturating_sub(variant1.total_pos_cov)
            .max(0);
        var2.pos_coverage = comb_pc.saturating_sub(base_pc).max(0);
        var2.ref_fwd_cov = combined_var
            .ref_fwd_cov
            .saturating_sub(variant1.ref_fwd_cov)
            .max(0);
        var2.ref_rev_cov = combined_var
            .ref_rev_cov
            .saturating_sub(variant1.ref_rev_cov)
            .max(0);
        var2.fwd = combined_var.fwd.saturating_sub(variant1.fwd).max(0);
        var2.rev = combined_var.rev.saturating_sub(variant1.rev).max(0);
        var2.ref_f1r2 = combined_var
            .ref_f1r2
            .saturating_sub(variant1.ref_f1r2)
            .max(0);
        var2.ref_f2r1 = combined_var
            .ref_f2r1
            .saturating_sub(variant1.ref_f2r1)
            .max(0);
        var2.f1r2 = combined_var.f1r2.saturating_sub(variant1.f1r2).max(0);
        var2.f2r1 = combined_var.f2r1.saturating_sub(variant1.f2r1).max(0);
        var2.duplex_cnt = combined_var
            .duplex_cnt
            .saturating_sub(variant1.duplex_cnt)
            .min(u32::try_from(var2.pos_coverage.max(0)).unwrap_or(0));
        var2.ref_hp1 = combined_var.ref_hp1.saturating_sub(variant1.ref_hp1).max(0);
        var2.ref_hp2 = combined_var.ref_hp2.saturating_sub(variant1.ref_hp2).max(0);
        var2.alt_hp1 = combined_var.alt_hp1.saturating_sub(variant1.alt_hp1).max(0);
        var2.alt_hp2 = combined_var.alt_hp2.saturating_sub(variant1.alt_hp2).max(0);
        var2.ref_meth_cnt = combined_var
            .ref_meth_cnt
            .saturating_sub(variant1.ref_meth_cnt);
        var2.ref_meth_sum = combined_var
            .ref_meth_sum
            .saturating_sub(variant1.ref_meth_sum)
            .min(var2.ref_meth_cnt.saturating_mul(255));
        var2.alt_meth_cnt = combined_var
            .alt_meth_cnt
            .saturating_sub(variant1.alt_meth_cnt);
        var2.alt_meth_sum = combined_var
            .alt_meth_sum
            .saturating_sub(variant1.alt_meth_sum)
            .min(var2.alt_meth_cnt.saturating_mul(255));
        if var2.pos_coverage <= 0 {
            var2.alt_meth_sum = 0;
            var2.alt_meth_cnt = 0;
        }

        if var2.pos_coverage != 0 {
            // Weighted mean subtraction formula (:439-444)
            let pcv = var2.pos_coverage as f64;
            let ccv = comb_pc as f64;
            let bcv = base_pc as f64;
            var2.mean_position =
                (combined_var.mean_position * ccv - variant1.mean_position * bcv) / pcv;
            var2.mean_quality =
                (combined_var.mean_quality * ccv - variant1.mean_quality * bcv) / pcv;
            var2.mean_mapping_quality = (combined_var.mean_mapping_quality * ccv
                - variant1.mean_mapping_quality * bcv)
                / pcv;
            var2.hi_freq = (combined_var.hi_freq * ccv - variant1.hi_freq * bcv) / pcv;
            var2.extra_freq = (combined_var.extra_freq * ccv - variant1.extra_freq * bcv) / pcv;
            var2.nm = (combined_var.nm * ccv - variant1.nm * bcv) / pcv;
            if config.compat.nonnegative_subtracted_means {
                var2.mean_position = clamp_nonneg_pos_zero(var2.mean_position);
                var2.mean_quality = clamp_nonneg_pos_zero(var2.mean_quality);
                var2.mean_mapping_quality = clamp_nonneg_pos_zero(var2.mean_mapping_quality);
                var2.nm = clamp_nonneg_pos_zero(var2.nm);
            }
            if var2.pos_coverage > 1 {
                let sd_to_m2 = |cnt: i32, sd: f64| -> f64 {
                    if cnt > 1 && sd.is_finite() && sd > 0.0 {
                        f64::from(cnt - 1) * sd * sd
                    } else {
                        0.0
                    }
                };
                let p_m2_2 = crate::variations::util::chan_remove_m2(
                    comb_pc,
                    combined_var.mean_position * ccv,
                    sd_to_m2(comb_pc, combined_var.pstd_sd),
                    var2.pos_coverage,
                    bcv.max(0.0),
                    variant1.mean_position * bcv,
                    sd_to_m2(base_pc, variant1.pstd_sd),
                );
                let q_m2_2 = crate::variations::util::chan_remove_m2(
                    comb_pc,
                    combined_var.mean_quality * ccv,
                    sd_to_m2(comb_pc, combined_var.qstd_sd),
                    var2.pos_coverage,
                    bcv.max(0.0),
                    variant1.mean_quality * bcv,
                    sd_to_m2(base_pc, variant1.qstd_sd),
                );
                let denom = f64::from(var2.pos_coverage - 1);
                var2.pstd_sd = (p_m2_2 / denom).sqrt();
                var2.qstd_sd = (q_m2_2 / denom).sqrt();
            }
        } else {
            var2.mean_position = 0.0;
            var2.mean_quality = 0.0;
            var2.mean_mapping_quality = 0.0;
            var2.hi_freq = 0.0;
            var2.extra_freq = 0.0;
            var2.nm = 0.0;
        }
        var2.pstd = true; // :453 isAtLeastAt2Positions
        var2.qstd = true; // :454 hasAtLeast2DiffQualities

        let exact_tie = config.compat.exact_binary_half_even;
        if config.compat.reconcile_vd_dp
            || config.compat.reconcile_rd_vd_dp
            || config.compat.reconcile_strand_and_hq_sums
        {
            if config.compat.reconcile_vd_dp || config.compat.reconcile_rd_vd_dp {
                var2.hicnt = combined_var.hicnt.saturating_sub(variant1.hicnt).max(0);
            }
            reconcile_variant_dp_with_tie(
                &mut var2,
                config.compat.reconcile_vd_dp,
                config.compat.reconcile_rd_vd_dp,
                config.compat.reconcile_strand_and_hq_sums,
                exact_tie,
            );
            if config.compat.reconcile_vd_dp || config.compat.reconcile_rd_vd_dp {
                var2.total_pos_cov = var2.total_pos_cov.max(var2.pos_coverage.max(0));
                var2.hicov = combined_var
                    .hicov
                    .saturating_sub(variant1.hicov)
                    .max(var2.hicnt)
                    .max(0);
                let comb_ef = if combined_var.extra_freq.is_finite() {
                    combined_var.extra_freq
                } else {
                    0.0
                };
                let v1_ef = if variant1.extra_freq.is_finite() {
                    variant1.extra_freq
                } else {
                    0.0
                };
                let normal_extracnt = (comb_ef * (combined_var.total_pos_cov.max(0) as f64)
                    - v1_ef * (variant1.total_pos_cov.max(0) as f64))
                    .max(0.0);
                var2.extra_freq = if var2.pos_coverage > 0 && var2.total_pos_cov > 0 {
                    crate::types::round_half_even_compat(
                        (normal_extracnt / (var2.total_pos_cov as f64)).clamp(0.0, 1.0),
                        4,
                        exact_tie,
                    )
                } else {
                    0.0
                };
                var2.hi_freq = if var2.hicnt > 0 && var2.hicov > 0 {
                    crate::types::round_half_even_compat(
                        (var2.hicnt as f64 / var2.hicov as f64).clamp(0.0, 1.0),
                        4,
                        exact_tie,
                    )
                } else {
                    0.0
                };
            } else if config.compat.reconcile_strand_and_hq_sums {
                var2.hicov = var2.hicov.max(var2.hicnt);
            }
        }

        if var2.total_pos_cov <= 0 {
            return CombineVerdict::Skip; // :456-458
        }

        var2.frequency = if config.compat.reconcile_vd_dp || config.compat.reconcile_rd_vd_dp {
            crate::types::round_half_even_compat(
                (var2.pos_coverage as f64 / var2.total_pos_cov as f64).clamp(0.0, 1.0),
                4,
                exact_tie,
            )
        } else {
            var2.pos_coverage as f64 / var2.total_pos_cov as f64
        }; // :460
           // Can't back-calculate; copy from variant1 (:461)
        var2.hq_lq_ratio = variant1.hq_lq_ratio;
        var2.genotype = combined_var.genotype.clone(); // :462
                                                       // Recalculate strand bias from subtracted counts (:463-464); Java strandBias
                                                       // uses conf.bias (default 0.05) and conf.minBiasReads (-B, default 2)
        let ref_bias = crate::variations::util::strand_bias(
            var2.ref_fwd_cov,
            var2.ref_rev_cov,
            0.05,
            min_reads_bias,
        );
        let var_bias =
            crate::variations::util::strand_bias(var2.fwd, var2.rev, 0.05, min_reads_bias);
        var2.bias.clear();
        let _ =
            std::fmt::Write::write_fmt(&mut var2.bias, format_args!("{};{}", ref_bias, var_bias));
        CombineVerdict::Germline(Box::new(var2))
    } else if i64::from(comb_pc) < i64::from(base_pc) - 2 {
        // Combined run produced less than the base sample alone (:466-470)
        if config.verbose {
            // Java config.y (-y); vardict.pl:657 prints the same line.
            crate::verbose_eprintln!(
                "Combine produce less: {} {} {} {} {}",
                crate::util::SanitizedBytes(chr.as_bytes()),
                position,
                crate::util::SanitizedBytes(variant1.description.as_bytes()),
                comb_pc,
                base_pc
            );
        }
        CombineVerdict::Skip
    } else {
        CombineVerdict::Keep
    }
}

/// Analyse two variations and return their somatic STATUS type.
///
/// Ports `SomaticPostProcessModule.determinateType()`.
fn determinate_type(
    config: &Config,
    v2_ref_variant: Option<&Variant>,
    standard_variant: &Variant,
    variant_to_compare: &mut Variant,
    splice: &rustc_hash::FxHashSet<String>,
) -> String {
    let vtc = variant_to_compare;
    let vartype = &standard_variant.var_type;

    let likely_somatic_allowed = !config.compat.somatic_likely_requires_tumor_af_gt_normal
        || (standard_variant.frequency.is_finite()
            && vtc.frequency.is_finite()
            && (standard_variant.frequency > vtc.frequency
                || (vtc.pos_coverage <= 1 && vtc.frequency < 0.5)));

    let type_str = if vtc.is_good_var(v2_ref_variant, vartype, splice, config) {
        let t_freq = standard_variant.frequency;
        let n_het = vtc.frequency < 0.8 && vtc.frequency > 0.2;
        if n_het
            && (t_freq > (1.0 - config.lofreq)
                || (config.compat.somatic_multiallelic_loh_rescue
                    && ((0.80..=(1.0 - config.lofreq)).contains(&t_freq)
                        || (config.lofreq..=0.20).contains(&t_freq))
                    && somatic_fisher_loh_passes(standard_variant, vtc)))
        {
            LIKELY_LOH
        } else if (vtc.frequency < config.lofreq || vtc.pos_coverage <= 1) && likely_somatic_allowed
        {
            LIKELY_SOMATIC
        } else {
            GERMLINE
        }
    } else if (vtc.frequency < config.lofreq || vtc.pos_coverage <= 1) && likely_somatic_allowed {
        LIKELY_SOMATIC
    } else {
        AF_DIFF
    };

    // Override: if variant is noise and type is SNV → StrongSomatic.
    // is_noise mutates vtc (zeroes coverage), matching Java's isNoise side effect
    // which propagates to the variant used in the output.
    if vtc.is_noise(config.base_qual, config.lofreq) {
        reconcile_variant_dp_with_tie(
            vtc,
            false,
            config.compat.reconcile_rd_vd_dp,
            config.compat.reconcile_strand_and_hq_sums,
            config.compat.exact_binary_half_even,
        );
        if config.compat.reconcile_vd_dp
            || config.compat.reconcile_rd_vd_dp
            || config.compat.reconcile_strand_and_hq_sums
        {
            vtc.extra_freq = 0.0;
            vtc.hi_freq = 0.0;
        }
        if *vartype == SNV
            || (config.compat.somatic_is_noise_indel_strong
                && !vartype.is_empty()
                && !standard_variant.var_allele.contains('<'))
        {
            return STRONG_SOMATIC.to_string();
        }
    }

    type_str.to_string()
}

/// Build a placeholder Variant from v2's first variant or reference for StrongSomatic output.
///
/// Ports the `varForPrint` construction in `printVariationsFromFirstSample` when
/// the variant is not found in sample2.
#[cfg(test)]
fn build_var_for_print_from_v2(v2: &Vars, reconcile_vd_dp: bool) -> Option<Variant> {
    build_var_for_print_from_v2_compat(v2, reconcile_vd_dp, false, false, false)
}

fn build_var_for_print_from_v2_compat(
    v2: &Vars,
    reconcile_vd_dp: bool,
    reconcile_rd_vd_dp: bool,
    reconcile_strand_hq: bool,
    exact_tie: bool,
) -> Option<Variant> {
    let mut out = if let Some(v2r) = v2.variants.first() {
        let mut var_for_print = Variant::new();
        var_for_print.total_pos_cov = if v2r.total_pos_cov != 0 {
            v2r.total_pos_cov
        } else {
            0
        };
        var_for_print.ref_fwd_cov = if v2r.ref_fwd_cov != 0 {
            v2r.ref_fwd_cov
        } else {
            0
        };
        var_for_print.ref_rev_cov = if v2r.ref_rev_cov != 0 {
            v2r.ref_rev_cov
        } else {
            0
        };
        var_for_print.ref_f1r2 = v2r.ref_f1r2.max(0);
        var_for_print.ref_f2r1 = v2r.ref_f2r1.max(0);
        var_for_print.ref_hp1 = v2r.ref_hp1.max(0);
        var_for_print.ref_hp2 = v2r.ref_hp2.max(0);
        var_for_print.hps = v2r.hps;
        var_for_print.dom_ps = v2r.dom_ps;
        var_for_print.ref_meth_sum = v2r.ref_meth_sum;
        var_for_print.ref_meth_cnt = v2r.ref_meth_cnt;
        Some(var_for_print)
    } else {
        v2.ref_variant.clone()
    };
    if let Some(ref mut vp) = out {
        reconcile_variant_dp_with_tie(
            vp,
            reconcile_vd_dp,
            reconcile_rd_vd_dp,
            reconcile_strand_hq,
            exact_tie,
        );
    }
    out
}

/// Build a placeholder Variant from v1's first variant or reference for StrongLOH output.
///
/// Ports the `varForPrint` construction in `printVariationsFromFirstSample` when
/// numberOfProcessedVariation == 0 and variant is not found in sample1.
#[cfg(test)]
fn build_var_for_print_from_v1(v1: &Vars, reconcile_vd_dp: bool) -> Variant {
    build_var_for_print_from_v1_compat(v1, reconcile_vd_dp, false, false, false)
}

fn build_var_for_print_from_v1_compat(
    v1: &Vars,
    reconcile_vd_dp: bool,
    reconcile_rd_vd_dp: bool,
    reconcile_strand_hq: bool,
    exact_tie: bool,
) -> Variant {
    let v1_first = v1.variants.first();
    let tcov = match v1_first {
        Some(v1var) if v1var.total_pos_cov != 0 => v1var.total_pos_cov,
        _ => 0,
    };

    let (
        fwd,
        rev,
        ref_f1r2,
        ref_f2r1,
        ref_hp1,
        ref_hp2,
        hps,
        dom_ps,
        ref_meth_sum,
        ref_meth_cnt,
        genotype,
    ) = if let Some(ref v1ref) = v1.ref_variant {
        let (rf1, rf2) = if v1ref.ref_f1r2 != 0 || v1ref.ref_f2r1 != 0 {
            (v1ref.ref_f1r2, v1ref.ref_f2r1)
        } else {
            (v1ref.f1r2, v1ref.f2r1)
        };
        let (rh1, rh2) = if v1ref.ref_hp1 != 0 || v1ref.ref_hp2 != 0 {
            (v1ref.ref_hp1, v1ref.ref_hp2)
        } else {
            (v1ref.alt_hp1, v1ref.alt_hp2)
        };
        let (rm_sum, rm_cnt) = if v1ref.ref_meth_cnt != 0 {
            (v1ref.ref_meth_sum, v1ref.ref_meth_cnt)
        } else {
            (v1ref.alt_meth_sum, v1ref.alt_meth_cnt)
        };
        (
            v1ref.fwd,
            v1ref.rev,
            rf1.max(0),
            rf2.max(0),
            rh1.max(0),
            rh2.max(0),
            v1ref.hps,
            v1ref.dom_ps,
            rm_sum,
            rm_cnt,
            if let Some(v1var) = v1_first {
                v1var.genotype.clone()
            } else {
                Some(format!("{}/{}", v1ref.description, v1ref.description))
            },
        )
    } else {
        (
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0.0,
            0,
            0,
            if let Some(v1var) = v1_first {
                v1var.genotype.clone()
            } else {
                Some("N/N".to_string())
            },
        )
    };

    let mut var_for_print = Variant::new();
    var_for_print.total_pos_cov = tcov;
    var_for_print.ref_fwd_cov = fwd;
    var_for_print.ref_rev_cov = rev;
    var_for_print.ref_f1r2 = ref_f1r2;
    var_for_print.ref_f2r1 = ref_f2r1;
    var_for_print.ref_hp1 = ref_hp1;
    var_for_print.ref_hp2 = ref_hp2;
    var_for_print.hps = hps;
    var_for_print.dom_ps = dom_ps;
    var_for_print.ref_meth_sum = ref_meth_sum;
    var_for_print.ref_meth_cnt = ref_meth_cnt;
    reconcile_variant_dp_with_tie(
        &mut var_for_print,
        reconcile_vd_dp,
        reconcile_rd_vd_dp,
        reconcile_strand_hq,
        exact_tie,
    );
    var_for_print.genotype = genotype;
    var_for_print
}

#[cfg(test)]
#[allow(deprecated)]
mod tests {
    use super::*;
    use crate::types::Pos1;

    fn test_config() -> Config {
        let mut config = Config::default();
        config.freq = 0.01;
        config.min_reads = 2;
        config.read_pos = 5.0;
        config.base_qual = 22.5;
        config.qratio = 1.5;
        config.lofreq = 0.05;
        config
    }

    fn test_region() -> Region {
        Region {
            chr: "chr1".to_string(),
            start: Pos1(100),
            end: Pos1(200),
            gene: "TEST".to_string(),
            amplicon: None,
        }
    }

    fn make_good_variant(desc: &str, ref_allele: &str, var_allele: &str, freq: f64) -> Variant {
        let mut v = Variant::new();
        v.description = desc.to_string();
        v.ref_allele = ref_allele.to_string();
        v.var_allele = var_allele.to_string();
        v.frequency = freq;
        v.hicnt = 5;
        v.mean_position = 10.0;
        v.mean_quality = 30.0;
        v.hq_lq_ratio = 2.0;
        v.mean_mapping_quality = 30.0;
        v.pos_coverage = 10;
        v.total_pos_cov = 100;
        v.start_pos = 150;
        v.end_pos = 150;
        v
    }

    #[test]
    fn test_sample_specific() {
        let config = test_config();
        let region = test_region();
        let splice = rustc_hash::FxHashSet::default();

        let mut bam1 = crate::javamap::JavaHashMap::new();
        let mut vars = Vars::new();
        vars.variants.push(make_good_variant("G", "A", "G", 0.10));
        vars.sv = String::new();
        bam1.insert(150, vars);

        let bam2 = crate::javamap::JavaHashMap::new();

        let results = somatic_post_process(&config, &region, &bam1, &bam2, &splice, None, 150);
        assert_eq!(results.len(), 1);
        assert_eq!(results[0].status, SAMPLE_SPECIFIC);
        assert!(results[0].variant2.is_none());
    }

    #[test]
    fn test_deletion() {
        let config = test_config();
        let region = test_region();
        let splice = rustc_hash::FxHashSet::default();

        let bam1 = crate::javamap::JavaHashMap::new();

        let mut bam2 = crate::javamap::JavaHashMap::new();
        let mut vars = Vars::new();
        let mut v2_del = make_good_variant("G", "A", "G", 0.10);
        v2_del.debug = "BAM2_VAR_DBG".to_string();
        vars.variants.push(v2_del);
        vars.sv = String::new();
        bam2.insert(150, vars);

        // 1) Deletion (`callingForOneSample` `:121`): beginVariant = v2var -> DEBUG = v2var.DEBUG
        let results = somatic_post_process_at(&config, &region, &bam1, &bam2, &splice, None, 150);
        assert_eq!(results.len(), 1);
        assert_eq!(results[0].status, DELETION);
        assert!(results[0].variant2.is_some());
        assert_eq!(results[0].variant1.debug, "BAM2_VAR_DBG");
        let results_owned =
            somatic_post_process_owned(&config, &region, bam1, bam2, &splice, None, 150);
        assert_eq!(results_owned[0].variant1.debug, "BAM2_VAR_DBG");

        let mk_v1_ref = || {
            let mut r = Variant::new();
            r.description = "A".to_string();
            r.ref_allele = "A".to_string();
            r.var_allele = "A".to_string();
            r.total_pos_cov = 80;
            r.ref_fwd_cov = 40;
            r.ref_rev_cov = 40;
            r.fwd = 40;
            r.rev = 40;
            r.debug = "BAM1_REF_DBG".to_string();
            r
        };

        // 2) `print_variations_from_first_sample` StrongLOH (`:270`): beginVariant = v2var
        let mut bam1_b2 = crate::javamap::JavaHashMap::new();
        let mut vars1_b2 = Vars::new();
        let mut v1_bad = make_good_variant("C", "A", "C", 0.002); // fails freq -> !first_passes
        v1_bad.debug = "BAM1_BAD_DBG".to_string();
        vars1_b2.variants.push(v1_bad);
        vars1_b2.ref_variant = Some(mk_v1_ref());
        bam1_b2.insert(150, vars1_b2);

        let mut bam2_b2 = crate::javamap::JavaHashMap::new();
        let mut vars2_b2 = Vars::new();
        let mut v2_loh1 = make_good_variant("G", "A", "G", 0.40);
        v2_loh1.debug = "BAM2_VAR_DBG".to_string();
        vars2_b2.variants.push(v2_loh1);
        bam2_b2.insert(150, vars2_b2);

        let res_b2 =
            somatic_post_process_at(&config, &region, &bam1_b2, &bam2_b2, &splice, None, 150);
        assert_eq!(res_b2.len(), 1);
        assert_eq!(res_b2[0].status, STRONG_LOH);
        assert_eq!(res_b2[0].variant1.debug, "BAM2_VAR_DBG");
        let res_b2_owned =
            somatic_post_process_owned(&config, &region, bam1_b2, bam2_b2, &splice, None, 150);
        assert_eq!(res_b2_owned[0].variant1.debug, "BAM2_VAR_DBG");

        // 3) `print_variations_from_second_sample` CombineVerdict::Germline (`:333`): beginVariant = v2var
        let mut bam1_b3 = crate::javamap::JavaHashMap::new();
        let mut vars1_b3 = Vars::new();
        vars1_b3.ref_variant = Some(mk_v1_ref());
        bam1_b3.insert(150, vars1_b3);

        let mut bam2_b3 = crate::javamap::JavaHashMap::new();
        let mut vars2_b3 = Vars::new();
        let mut v2_ins = make_insertion_variant();
        v2_ins.debug = "BAM2_VAR_DBG".to_string();
        vars2_b3.variants.push(v2_ins);
        bam2_b3.insert(150, vars2_b3);

        let germ_pipe = combined_pipeline(150, Some("+GAACCACTGAGACAGGA"), 7, 20);
        let germ_adapted = adapt_pipeline(&germ_pipe);
        let res_b3 = somatic_post_process_at(
            &config,
            &region,
            &bam1_b3,
            &bam2_b3,
            &splice,
            Some(&germ_adapted),
            150,
        );
        assert_eq!(res_b3.len(), 1);
        assert_eq!(res_b3[0].status, GERMLINE);
        assert_eq!(res_b3[0].variant1.debug, "BAM2_VAR_DBG");
        let res_b3_owned = somatic_post_process_owned(
            &config,
            &region,
            bam1_b3,
            bam2_b3,
            &splice,
            Some(&germ_adapted),
            150,
        );
        assert_eq!(res_b3_owned[0].variant1.debug, "BAM2_VAR_DBG");

        // 4) `print_variations_from_second_sample` None StrongLOH (`:333`): beginVariant = v2var
        let mut bam1_b4 = crate::javamap::JavaHashMap::new();
        let mut vars1_b4 = Vars::new();
        vars1_b4.ref_variant = Some(mk_v1_ref());
        bam1_b4.insert(150, vars1_b4);

        let mut bam2_b4 = crate::javamap::JavaHashMap::new();
        let mut vars2_b4 = Vars::new();
        let mut v2_loh2 = make_good_variant("G", "A", "G", 0.40);
        v2_loh2.debug = "BAM2_VAR_DBG".to_string();
        vars2_b4.variants.push(v2_loh2);
        bam2_b4.insert(150, vars2_b4);

        let res_b4 =
            somatic_post_process_at(&config, &region, &bam1_b4, &bam2_b4, &splice, None, 150);
        assert_eq!(res_b4.len(), 1);
        assert_eq!(res_b4[0].status, STRONG_LOH);
        assert_eq!(res_b4[0].variant1.debug, "BAM2_VAR_DBG");
        let res_b4_owned =
            somatic_post_process_owned(&config, &region, bam1_b4, bam2_b4, &splice, None, 150);
        assert_eq!(res_b4_owned[0].variant1.debug, "BAM2_VAR_DBG");
    }

    #[test]
    fn test_germline() {
        let config = test_config();
        let region = test_region();
        let splice = rustc_hash::FxHashSet::default();

        let mut bam1 = crate::javamap::JavaHashMap::new();
        let mut vars1 = Vars::new();
        vars1.variants.push(make_good_variant("G", "A", "G", 0.40));
        vars1
            .var_desc_to_variant
            .insert("G".to_string(), make_good_variant("G", "A", "G", 0.40));
        bam1.insert(150, vars1);

        let mut bam2 = crate::javamap::JavaHashMap::new();
        let mut vars2 = Vars::new();
        let v2 = make_good_variant("G", "A", "G", 0.40);
        vars2.variants.push(v2.clone());
        vars2.var_desc_to_variant.insert("G".to_string(), v2);
        bam2.insert(150, vars2);

        let results = somatic_post_process(&config, &region, &bam1, &bam2, &splice, None, 150);
        assert_eq!(results.len(), 1);
        assert_eq!(results[0].status, GERMLINE);
    }

    #[test]
    fn test_likely_somatic() {
        let config = test_config();
        let region = test_region();
        let splice = rustc_hash::FxHashSet::default();

        let mut bam1 = crate::javamap::JavaHashMap::new();
        let mut vars1 = Vars::new();
        vars1.variants.push(make_good_variant("G", "A", "G", 0.30));
        vars1
            .var_desc_to_variant
            .insert("G".to_string(), make_good_variant("G", "A", "G", 0.30));
        bam1.insert(150, vars1);

        let mut bam2 = crate::javamap::JavaHashMap::new();
        let mut vars2 = Vars::new();
        // Low frequency in normal → LikelySomatic
        let mut v2 = make_good_variant("G", "A", "G", 0.02);
        v2.frequency = 0.02;
        v2.pos_coverage = 2;
        vars2.variants.push(v2.clone());
        vars2.var_desc_to_variant.insert("G".to_string(), v2);
        bam2.insert(150, vars2);

        let results = somatic_post_process(&config, &region, &bam1, &bam2, &splice, None, 150);
        assert_eq!(results.len(), 1);
        assert_eq!(results[0].status, LIKELY_SOMATIC);
    }

    #[test]
    fn test_strong_somatic_not_in_normal() {
        let config = test_config();
        let region = test_region();
        let splice = rustc_hash::FxHashSet::default();

        let mut bam1 = crate::javamap::JavaHashMap::new();
        let mut vars1 = Vars::new();
        vars1.variants.push(make_good_variant("G", "A", "G", 0.30));
        bam1.insert(150, vars1);

        let mut bam2 = crate::javamap::JavaHashMap::new();
        let mut vars2 = Vars::new();
        // Different variant in normal — "G" not found in v2
        let v2 = make_good_variant("T", "A", "T", 0.30);
        vars2.variants.push(v2.clone());
        vars2.var_desc_to_variant.insert("T".to_string(), v2);
        bam2.insert(150, vars2);

        let results = somatic_post_process(&config, &region, &bam1, &bam2, &splice, None, 150);
        assert_eq!(results.len(), 1);
        assert_eq!(results[0].status, STRONG_SOMATIC);
    }

    #[test]
    fn test_strong_loh() {
        let config = test_config();
        let region = test_region();
        let splice = rustc_hash::FxHashSet::default();

        // BAM1 has no non-ref variants, BAM2 has a good variant
        let mut bam1 = crate::javamap::JavaHashMap::new();
        let vars1 = Vars::new(); // empty variants
        bam1.insert(150, vars1);

        let mut bam2 = crate::javamap::JavaHashMap::new();
        let mut vars2 = Vars::new();
        vars2.variants.push(make_good_variant("G", "A", "G", 0.40));
        bam2.insert(150, vars2);

        let results = somatic_post_process(&config, &region, &bam1, &bam2, &splice, None, 150);
        assert_eq!(results.len(), 1);
        assert_eq!(results[0].status, STRONG_LOH);
    }

    #[test]
    fn test_strong_loh_complex_adj_before_placeholder() {
        // ports SomaticPostProcessModule.printVariationsFromSecondSample: adjComplex()
        // runs on v2var BEFORE SomaticOutputVariant is constructed from it, so the
        // printed POS/REF/ALT (taken from variant1) are the adjusted ones.
        let config = test_config();
        let region = test_region();
        let splice = rustc_hash::FxHashSet::default();

        let mut bam1 = crate::javamap::JavaHashMap::new();
        bam1.insert(150, Vars::new());

        let mut bam2 = crate::javamap::JavaHashMap::new();
        let mut vars2 = Vars::new();
        let mut v2 = make_good_variant(
            "-13^GCGGGGAGGGGAGAGG",
            "GAGGGCTAGGGGC",
            "GCGGGGAGGGGAGAGG",
            0.25,
        );
        v2.end_pos = 162;
        vars2.variants.push(v2);
        bam2.insert(150, vars2);

        let results = somatic_post_process(&config, &region, &bam1, &bam2, &splice, None, 150);
        assert_eq!(results.len(), 1);
        assert_eq!(results[0].status, STRONG_LOH);
        let out = &results[0].variant1;
        assert_eq!(out.start_pos, 151);
        assert_eq!(out.ref_allele, "AGGGCTAGGGGC");
        assert_eq!(out.var_allele, "CGGGGAGGGGAGAGG");
        let v2out = results[0].variant2.as_ref().unwrap();
        assert_eq!(v2out.start_pos, 151);
    }

    #[test]
    fn test_likely_loh() {
        let config = test_config();
        let region = test_region();
        let splice = rustc_hash::FxHashSet::default();

        // BAM1 has a good variant at high frequency, BAM2 has same variant
        let mut bam1 = crate::javamap::JavaHashMap::new();
        let mut vars1 = Vars::new();
        let v1 = make_good_variant("G", "A", "G", 0.96);
        vars1.variants.push(v1.clone());
        vars1.var_desc_to_variant.insert("G".to_string(), v1);
        bam1.insert(150, vars1);

        let mut bam2 = crate::javamap::JavaHashMap::new();
        let mut vars2 = Vars::new();
        let v2 = make_good_variant("G", "A", "G", 0.50);
        vars2.variants.push(v2.clone());
        vars2.var_desc_to_variant.insert("G".to_string(), v2);
        bam2.insert(150, vars2);

        let results = somatic_post_process(&config, &region, &bam1, &bam2, &splice, None, 150);
        assert_eq!(results.len(), 1);
        assert_eq!(results[0].status, LIKELY_LOH);
    }

    #[test]
    fn test_position_outside_region_skipped() {
        let config = test_config();
        let region = test_region();
        let splice = rustc_hash::FxHashSet::default();

        let mut bam1 = crate::javamap::JavaHashMap::new();
        let mut vars = Vars::new();
        let mut v = make_good_variant("G", "A", "G", 0.10);
        v.start_pos = 50;
        v.end_pos = 50;
        vars.variants.push(v);
        bam1.insert(50, vars); // position 50 < region.start (100)

        let bam2 = crate::javamap::JavaHashMap::new();

        let results = somatic_post_process(&config, &region, &bam1, &bam2, &splice, None, 150);
        assert_eq!(results.len(), 0);
    }

    #[test]
    fn test_ref_eq_var_skipped() {
        let config = test_config();
        let region = test_region();
        let splice = rustc_hash::FxHashSet::default();

        let mut bam1 = crate::javamap::JavaHashMap::new();
        let mut vars = Vars::new();
        let mut v = make_good_variant("A", "A", "A", 0.10);
        v.ref_allele = "A".to_string();
        v.var_allele = "A".to_string();
        vars.variants.push(v);
        bam1.insert(150, vars);

        let bam2 = crate::javamap::JavaHashMap::new();

        let results = somatic_post_process(&config, &region, &bam1, &bam2, &splice, None, 150);
        assert_eq!(results.len(), 0);
    }

    // ---- Category 11: combineAnalysis (SomaticPostProcessModule.java:385-476) ----

    fn adapt_pipeline<'a, F>(
        pipe: &'a F,
    ) -> impl Fn(
        &Region,
        &mut rustc_hash::FxHashSet<String>,
        &mut i32,
        i32,
    ) -> Result<Option<Vars>, VardictError>
           + 'a
    where
        F: Fn(
                &Region,
                &mut rustc_hash::FxHashSet<String>,
                &mut i32,
            ) -> Result<JavaHashMap<i32, Vars>, VardictError>
            + ?Sized,
    {
        move |comb_region, splice_set, max_rl, target_pos| {
            let mut vars_map = pipe(comb_region, splice_set, max_rl)?;
            Ok(vars_map.remove(&target_pos))
        }
    }

    fn make_insertion_variant() -> Variant {
        // Non-SNV, description longer than 10 chars and low coverage so the
        // combineAnalysis gate opens; Insertion type keeps adj_complex inert.
        let mut v = make_good_variant("+GAACCACTGAGACAGGA", "A", "AGAACCACTGAGACAGGA", 0.03);
        v.pos_coverage = 3;
        v.total_pos_cov = 10;
        v
    }

    fn combined_pipeline(
        pos: i32,
        desc: Option<&str>,
        pc: i32,
        total: i32,
    ) -> impl Fn(
        &Region,
        &mut rustc_hash::FxHashSet<String>,
        &mut i32,
    ) -> Result<crate::javamap::JavaHashMap<i32, Vars>, crate::types::VardictError>
           + '_ {
        move |_region: &Region, _splice: &mut rustc_hash::FxHashSet<String>, _max_rl: &mut i32| {
            let mut vars = Vars::new();
            if let Some(d) = desc {
                let mut v = Variant::new();
                v.description = d.to_string();
                v.pos_coverage = pc;
                v.total_pos_cov = total;
                vars.var_desc_to_variant.insert(d.to_string(), v.clone());
                vars.variants.push(v);
            }
            let mut m = crate::javamap::JavaHashMap::new();
            if pos != 0 {
                m.insert(pos, vars);
            }
            Ok(m)
        }
    }

    #[test]
    fn test_minus_num_num_find() {
        // ports Patterns.MINUS_NUM_NUM = -\d\d (Patterns.java:18)
        assert!(minus_num_num_find("-12^AAAAAATA"));
        assert!(minus_num_num_find("A/-12iAAAAAATA"));
        assert!(!minus_num_num_find("-2"));
        assert!(!minus_num_num_find("+GAACCACTGA"));
        assert!(!minus_num_num_find(""));
    }

    #[test]
    fn test_combine_not_found_is_skip() {
        // Java :475: getVarMaybe miss → FALSE. This is the HCC2218 +30 case.
        let config = test_config();
        let v = make_insertion_variant();
        let pipeline = combined_pipeline(150, None, 0, 0);
        let adapted = adapt_pipeline(&pipeline);
        let empty_splice = rustc_hash::FxHashSet::default();
        let mut splice = std::borrow::Cow::Borrowed(&empty_splice);
        let mut max_rl = 150;
        assert!(matches!(
            combine_analysis(&config, &adapted, &v, "chr1", 150, &mut splice, &mut max_rl),
            CombineVerdict::Skip
        ));
    }

    #[test]
    fn test_combine_lookup_uses_iteration_key_not_start_pos() {
        // Java :408 looks up by the ITERATION position key; the TumorA/Colo829
        // deletions sit at a key that differs from variant start_pos after
        // adjustment. Lookup at the key must hit even when start_pos would miss.
        let config = test_config();
        let mut v = make_insertion_variant();
        v.start_pos = 148; // differs from iteration key 150
        let pipeline = combined_pipeline(150, Some("+GAACCACTGAGACAGGA"), 3, 10);
        let adapted = adapt_pipeline(&pipeline);
        let empty_splice = rustc_hash::FxHashSet::default();
        let mut splice = std::borrow::Cow::Borrowed(&empty_splice);
        let mut max_rl = 150;
        assert!(matches!(
            combine_analysis(&config, &adapted, &v, "chr1", 150, &mut splice, &mut max_rl),
            CombineVerdict::Keep
        ));
    }

    #[test]
    fn test_combine_keep_when_delta_below_minr() {
        // Java :471-473: found, delta < minr, and not < base-2 → ""
        let config = test_config();
        let v = make_insertion_variant(); // pc=3
        let pipeline = combined_pipeline(150, Some("+GAACCACTGAGACAGGA"), 4, 20); // delta=1 < minr=2
        let adapted = adapt_pipeline(&pipeline);
        let empty_splice = rustc_hash::FxHashSet::default();
        let mut splice = std::borrow::Cow::Borrowed(&empty_splice);
        let mut max_rl = 150;
        assert!(matches!(
            combine_analysis(&config, &adapted, &v, "chr1", 150, &mut splice, &mut max_rl),
            CombineVerdict::Keep
        ));
    }

    #[test]
    fn test_combine_less_evidence_is_skip() {
        // Java :466-470: comb_pc < base_pc - 2 → FALSE ("Combine produce less")
        let config = test_config();
        let v = make_insertion_variant(); // pc=3
        let pipeline = combined_pipeline(150, Some("+GAACCACTGAGACAGGA"), 0, 5); // 0 < 1
        let adapted = adapt_pipeline(&pipeline);
        let empty_splice = rustc_hash::FxHashSet::default();
        let mut splice = std::borrow::Cow::Borrowed(&empty_splice);
        let mut max_rl = 150;
        assert!(matches!(
            combine_analysis(&config, &adapted, &v, "chr1", 150, &mut splice, &mut max_rl),
            CombineVerdict::Skip
        ));
    }

    #[test]
    fn test_combine_sv_length_keeps() {
        // Java :394-396: span > SVMINLEN → "" without running the pipeline
        let config = test_config();
        let mut v = make_insertion_variant();
        v.end_pos = v.start_pos + config.sv_min_len as i32 + 1;
        let pipeline = combined_pipeline(150, None, 0, 0);
        let adapted = adapt_pipeline(&pipeline);
        let empty_splice = rustc_hash::FxHashSet::default();
        let mut splice = std::borrow::Cow::Borrowed(&empty_splice);
        let mut max_rl = 150;
        assert!(matches!(
            combine_analysis(&config, &adapted, &v, "chr1", 150, &mut splice, &mut max_rl),
            CombineVerdict::Keep
        ));
        assert!(matches!(splice, std::borrow::Cow::Borrowed(_)));

        // Large sv_min_len (u32::MAX) must not cast negative at somatic.rs:579, and
        // end_pos near i32::MAX / <= 0 must clamp cleanly to [1..=i32::MAX] at somatic.rs:587.
        let mut huge_sv_cfg = test_config();
        huge_sv_cfg.sv_min_len = u32::MAX;
        let seen_regions: std::cell::RefCell<Vec<(u32, u32)>> = std::cell::RefCell::new(Vec::new());
        let spy_pipeline =
            |comb_reg: &Region,
             _splice_set: &mut rustc_hash::FxHashSet<String>,
             _max_rl: &mut i32|
             -> Result<crate::javamap::JavaHashMap<i32, Vars>, VardictError> {
                seen_regions
                    .borrow_mut()
                    .push((comb_reg.start.0, comb_reg.end.0));
                Ok(crate::javamap::JavaHashMap::new())
            };
        let mut v_near_max = make_insertion_variant();
        v_near_max.start_pos = i32::MAX - 10;
        v_near_max.end_pos = i32::MAX - 10;
        let mut rl_150 = 150;
        assert!(matches!(
            combine_analysis(
                &huge_sv_cfg,
                &adapt_pipeline(&spy_pipeline),
                &v_near_max,
                "chr1",
                i32::MAX - 10,
                &mut splice,
                &mut rl_150
            ),
            CombineVerdict::Skip
        ));

        let mut v_nonpos = make_insertion_variant();
        v_nonpos.start_pos = -10;
        v_nonpos.end_pos = -5;
        let mut rl_zero = 0;
        assert!(matches!(
            combine_analysis(
                &huge_sv_cfg,
                &adapt_pipeline(&spy_pipeline),
                &v_nonpos,
                "chr1",
                1,
                &mut splice,
                &mut rl_zero
            ),
            CombineVerdict::Skip
        ));

        assert_eq!(
            seen_regions.into_inner(),
            vec![((i32::MAX - 160) as u32, i32::MAX as u32), (1, 1),]
        );
    }

    #[test]
    fn test_combine_germline_subtracts_other_sample() {
        // Java :413-465: delta >= minr → variant2 filled by subtraction → GERMLINE
        let config = test_config();
        let mut v = make_insertion_variant();
        v.genotype = Some("0/1".to_string());
        let pipeline = combined_pipeline(150, Some("+GAACCACTGAGACAGGA"), 6, 20);
        let adapted = adapt_pipeline(&pipeline);
        let empty_splice = rustc_hash::FxHashSet::default();
        let mut splice = std::borrow::Cow::Borrowed(&empty_splice);
        let mut max_rl = 150;
        match combine_analysis(&config, &adapted, &v, "chr1", 150, &mut splice, &mut max_rl) {
            CombineVerdict::Germline(var2) => {
                assert_eq!(var2.pos_coverage, 3); // 6 - 3
                assert_eq!(var2.total_pos_cov, 10); // 20 - 10
                assert!((var2.frequency - 0.3).abs() < 1e-9);
                assert!(var2.pstd && var2.qstd); // :453-454
            }
            _ => panic!("expected Germline"),
        }
    }

    #[test]
    fn test_first_sample_false_skips_record() {
        // printVariationsFromFirstSample :202-204 — FALSE drops the tumor-only
        // record entirely (the reverted port printed it as spurious StrongSomatic)
        let config = test_config();
        let region = test_region();
        let splice = rustc_hash::FxHashSet::default();

        let mut bam1 = crate::javamap::JavaHashMap::new();
        let mut vars1 = Vars::new();
        vars1.variants.push(make_insertion_variant());
        bam1.insert(150, vars1);

        let mut bam2 = crate::javamap::JavaHashMap::new();
        bam2.insert(150, Vars::new());

        let pipeline = combined_pipeline(150, None, 0, 0); // combined run finds nothing
        let results = somatic_post_process(
            &config,
            &region,
            &bam1,
            &bam2,
            &splice,
            Some(&pipeline),
            150,
        );
        assert_eq!(results.len(), 0);
    }

    #[test]
    fn test_first_sample_keep_strong_somatic() {
        // Java "" verdict keeps the StrongSomatic record (:211-213)
        let config = test_config();
        let region = test_region();
        let splice = rustc_hash::FxHashSet::default();

        let mut bam1 = crate::javamap::JavaHashMap::new();
        let mut vars1 = Vars::new();
        vars1.variants.push(make_insertion_variant());
        bam1.insert(150, vars1);

        let mut bam2 = crate::javamap::JavaHashMap::new();
        bam2.insert(150, Vars::new());

        let pipeline = combined_pipeline(150, Some("+GAACCACTGAGACAGGA"), 3, 10); // delta 0
        let results = somatic_post_process(
            &config,
            &region,
            &bam1,
            &bam2,
            &splice,
            Some(&pipeline),
            150,
        );
        assert_eq!(results.len(), 1);
        assert_eq!(results[0].status, STRONG_SOMATIC);
        assert!(results[0].variant2.is_none()); // varForPrint null: v2 empty, no ref
    }

    #[test]
    fn test_first_sample_germline_carries_adjusted_placeholder() {
        // Java :215 — Germline verdict prints with the adjusted v2nt as variant2
        let config = test_config();
        let region = test_region();
        let splice = rustc_hash::FxHashSet::default();

        let mut bam1 = crate::javamap::JavaHashMap::new();
        let mut vars1 = Vars::new();
        vars1.variants.push(make_insertion_variant());
        bam1.insert(150, vars1);

        let mut bam2 = crate::javamap::JavaHashMap::new();
        bam2.insert(150, Vars::new());

        let pipeline = combined_pipeline(150, Some("+GAACCACTGAGACAGGA"), 8, 40); // delta 5 >= minr
        let results = somatic_post_process(
            &config,
            &region,
            &bam1,
            &bam2,
            &splice,
            Some(&pipeline),
            150,
        );
        assert_eq!(results.len(), 1);
        assert_eq!(results[0].status, GERMLINE);
        let var2 = results[0].variant2.as_ref().unwrap();
        assert_eq!(var2.pos_coverage, 5); // 8 - 3
        assert!((var2.frequency - 5.0 / 30.0).abs() < 1e-9);
        assert!(!results[0].end_is_variant2); // end fields stay on vref (:215)
    }

    #[test]
    fn test_second_sample_false_skips_record() {
        // printVariationsFromSecondSample :313-315 — FALSE skips where the old
        // conflated port fell back to StrongLOH
        let config = test_config();
        let region = test_region();
        let splice = rustc_hash::FxHashSet::default();

        let mut bam1 = crate::javamap::JavaHashMap::new();
        bam1.insert(150, Vars::new());

        let mut bam2 = crate::javamap::JavaHashMap::new();
        let mut vars2 = Vars::new();
        let mut v = make_insertion_variant();
        v.ref_allele = "C".to_string();
        v.var_allele = "CGAACCACTGAGACAGGA".to_string();
        vars2.variants.push(v);
        bam2.insert(150, vars2);

        let pipeline = combined_pipeline(150, None, 0, 0);
        let results = somatic_post_process(
            &config,
            &region,
            &bam1,
            &bam2,
            &splice,
            Some(&pipeline),
            150,
        );
        assert_eq!(results.len(), 0);
    }

    #[test]
    fn test_second_sample_keep_strong_loh_fallback() {
        // Java "" keeps StrongLOH with sample1's reference as varForPrint
        let config = test_config();
        let region = test_region();
        let splice = rustc_hash::FxHashSet::default();

        let mut bam1 = crate::javamap::JavaHashMap::new();
        let mut vars1 = Vars::new();
        let mut vref1 = Variant::new();
        vref1.description = "A".to_string();
        vref1.total_pos_cov = 50;
        vars1.ref_variant = Some(vref1);
        bam1.insert(150, vars1);

        let mut bam2 = crate::javamap::JavaHashMap::new();
        let mut vars2 = Vars::new();
        let mut v = make_insertion_variant();
        v.ref_allele = "C".to_string();
        v.var_allele = "CGAACCACTGAGACAGGA".to_string();
        vars2.variants.push(v);
        bam2.insert(150, vars2);

        let pipeline = combined_pipeline(150, Some("+GAACCACTGAGACAGGA"), 3, 10);
        let results = somatic_post_process(
            &config,
            &region,
            &bam1,
            &bam2,
            &splice,
            Some(&pipeline),
            150,
        );
        assert_eq!(results.len(), 1);
        assert_eq!(results[0].status, STRONG_LOH);
        assert_eq!(results[0].variant1.total_pos_cov, 50); // from v1.referenceVariant
    }

    #[test]
    fn test_is_noise_mutation_on_first_v2_variant_propagates_to_second_tumor_allele() {
        // Bug E (`SomaticPostProcessModule.java:172-186`, `Variant.java:205`):
        // When the first tumor variant at a locus matches `v2.variants.get(0)` and
        // `determinateType` calls `v2nt.isNoise()`, `isNoise()` decrements
        // `v2nt.totalPosCoverage -= v2nt.positionCoverage` in place. Because
        // `v2.variants.get(0)` and `v2.varDescriptionStringToVariants.get(nt)` point
        // to the same `Variant` object in Java, a second tumor variant at the same
        // locus that is absent in BAM2 (`v2nt == null`) reads the decremented
        // `v2.variants.get(0).totalPosCoverage`.
        let config = test_config();
        let region = test_region();
        let splice = rustc_hash::FxHashSet::default();

        let mut bam1 = crate::javamap::JavaHashMap::new();
        let mut vars1 = Vars::new();
        let t1 = make_good_variant("G", "A", "G", 0.10);
        let t2 = make_good_variant("T", "A", "T", 0.05);
        vars1.variants.push(t1);
        vars1.variants.push(t2);
        bam1.insert(150, vars1);

        let mut bam2 = crate::javamap::JavaHashMap::new();
        let mut vars2 = Vars::new();
        // Normal has a 1-read low-quality noise variant "G" at index 0 (total_pos_cov = 212)
        let mut n1 = make_good_variant("G", "A", "G", 1.0 / 212.0);
        n1.pos_coverage = 1;
        n1.total_pos_cov = 212;
        n1.mean_quality = 10.0; // triggers is_noise()
        n1.hicnt = 0;
        vars2.variants.push(n1.clone());
        vars2.var_desc_to_variant.insert("G".to_string(), n1);
        bam2.insert(150, vars2);

        let results = somatic_post_process(&config, &region, &bam1, &bam2, &splice, None, 150);
        assert_eq!(results.len(), 2);
        assert_eq!(results[0].status, STRONG_SOMATIC);
        assert_eq!(results[0].variant2.as_ref().unwrap().total_pos_cov, 211);
        assert_eq!(results[1].status, STRONG_SOMATIC);
        assert_eq!(
            results[1].variant2.as_ref().unwrap().total_pos_cov,
            211,
            "second tumor variant must observe v2.variants[0].total_pos_cov mutated by is_noise()"
        );
    }

    #[test]
    fn combine_analysis_propagates_updated_max_read_length_and_splice_to_subsequent_windows() {
        // SomaticPostProcessModule.java:198-200, 303-311, 398-406:
        // When `combineAnalysis` runs on an indel at position 150 and discovers a longer
        // `maxReadLength` (e.g. 100 -> 250) and new splice junctions, it updates
        // `this.maxReadLength` and the shared `splice` set so the next `combineAnalysis`
        // call at position 180 queries `180 - 250 .. 180 + 250` (`1..430`) and sees the
        // updated `splice` set.
        let config = test_config();
        let region = test_region();
        let splice = rustc_hash::FxHashSet::default();

        let mut bam1 = crate::javamap::JavaHashMap::new();
        let mut vars1_150 = Vars::new();
        let mut v150 = make_insertion_variant();
        v150.start_pos = 150;
        v150.end_pos = 150;
        vars1_150.variants.push(v150);
        bam1.insert(150, vars1_150);

        let mut vars1_180 = Vars::new();
        let mut v180 = make_insertion_variant();
        v180.start_pos = 180;
        v180.end_pos = 180;
        vars1_180.variants.push(v180);
        bam1.insert(180, vars1_180);

        let mut bam2 = crate::javamap::JavaHashMap::new();
        bam2.insert(150, Vars::new());
        bam2.insert(180, Vars::new());

        let observed_windows: std::cell::RefCell<Vec<(u32, u32, bool)>> =
            std::cell::RefCell::new(Vec::new());
        let pipeline = |comb_reg: &Region,
                        splice_set: &mut rustc_hash::FxHashSet<String>,
                        max_rl: &mut i32|
         -> Result<crate::javamap::JavaHashMap<i32, Vars>, VardictError> {
            observed_windows.borrow_mut().push((
                comb_reg.start.0,
                comb_reg.end.0,
                splice_set.contains("155-175"),
            ));
            *max_rl = (*max_rl).max(250);
            splice_set.insert("155-175".to_string());
            Ok(crate::javamap::JavaHashMap::new())
        };

        let _ = somatic_post_process(
            &config,
            &region,
            &bam1,
            &bam2,
            &splice,
            Some(&pipeline),
            100,
        );
        let windows = observed_windows.into_inner();
        assert_eq!(windows.len(), 2);
        // First combine_analysis at pos 150 with initial max_read_length = 100 -> [50, 250], splice empty
        assert_eq!(windows[0], (50, 250, false));
        // Second combine_analysis at pos 180 must use updated max_read_length = 250 -> [1, 430] and updated splice
        assert_eq!(windows[1], (1, 430, true));
    }

    #[test]
    fn test_matched_and_sv_variants_keep_splice_cow_borrowed_without_pipeline() {
        let config = test_config();
        let mut region = test_region();
        region.end = Pos1(500);

        let mut initial_splice = rustc_hash::FxHashSet::default();
        initial_splice.insert("105-115".to_string());

        let pipeline_calls = std::cell::Cell::new(0usize);
        let pipeline = |_comb_reg: &Region,
                        _splice_set: &mut rustc_hash::FxHashSet<String>,
                        _max_rl: &mut i32|
         -> Result<crate::javamap::JavaHashMap<i32, Vars>, VardictError> {
            pipeline_calls.set(pipeline_calls.get() + 1);
            Ok(crate::javamap::JavaHashMap::new())
        };

        // 1. Matched Complex variant (triggers adj_complex) + second matched SNV at pos 150
        //    so both `nt` lookup and `v2.to_mut()` + `v2_item.description == nt` execute.
        let mut vars1_150 = Vars::new();
        let mut c1 = make_good_variant(
            "-13^GCGGGGAGGGGAGAGG",
            "GAGGGCTAGGGGC",
            "GCGGGGAGGGGAGAGG",
            0.35,
        );
        c1.end_pos = 162;
        let s1 = make_good_variant("G", "A", "G", 0.30);
        vars1_150.variants.push(c1.clone());
        vars1_150.variants.push(s1.clone());
        vars1_150
            .var_desc_to_variant
            .insert(c1.description.clone(), c1.clone());
        vars1_150
            .var_desc_to_variant
            .insert(s1.description.clone(), s1.clone());

        let mut vars2_150 = Vars::new();
        let mut c2 = c1;
        c2.frequency = 0.30;
        let mut s2 = s1;
        s2.frequency = 0.25;
        vars2_150.variants.push(c2.clone());
        vars2_150.variants.push(s2.clone());
        vars2_150
            .var_desc_to_variant
            .insert(c2.description.clone(), c2);
        vars2_150
            .var_desc_to_variant
            .insert(s2.description.clone(), s2);

        let mut splice_cow: std::borrow::Cow<'_, rustc_hash::FxHashSet<String>> =
            std::borrow::Cow::Borrowed(&initial_splice);
        let mut results = Vec::new();
        let mut max_rl = 150;

        let adapted_pipeline = adapt_pipeline(&pipeline);
        calling_for_both_samples(
            &config,
            150,
            std::borrow::Cow::Borrowed(&vars1_150),
            std::borrow::Cow::Borrowed(&vars2_150),
            "chr1",
            &mut splice_cow,
            &mut results,
            Some(&adapted_pipeline),
            &mut max_rl,
        );
        assert_eq!(pipeline_calls.get(), 0);
        assert!(
            matches!(splice_cow, std::borrow::Cow::Borrowed(_)),
            "matched tumor/normal variants must not clone splice"
        );
        assert_eq!(results.len(), 2);
        assert_eq!(results[0].status, GERMLINE);
        assert_eq!(results[0].variant1.start_pos, 151); // adj_complex trimmed leading 'G'
        assert_eq!(results[1].status, GERMLINE);

        // 2. Unmatched tumor-only SV-span variant entering combine_analysis and returning
        //    early at the sv_min_len guard must also leave splice_cow Borrowed.
        let mut sv_vars1 = Vars::new();
        let mut sv_var = make_insertion_variant();
        sv_var.start_pos = 160;
        sv_var.end_pos = 160 + config.sv_min_len as i32 + 1;
        sv_vars1.variants.push(sv_var);
        let empty_vars2 = Vars::new();

        calling_for_both_samples(
            &config,
            160,
            std::borrow::Cow::Borrowed(&sv_vars1),
            std::borrow::Cow::Borrowed(&empty_vars2),
            "chr1",
            &mut splice_cow,
            &mut results,
            Some(&adapted_pipeline),
            &mut max_rl,
        );
        assert_eq!(pipeline_calls.get(), 0);
        assert!(
            matches!(splice_cow, std::borrow::Cow::Borrowed(_)),
            "SV early return in combine_analysis must not clone splice"
        );
        assert_eq!(results.len(), 3);
        assert_eq!(results[2].status, STRONG_SOMATIC);

        // 3. End-to-end somatic_post_process over both positions never invokes pipeline.
        let mut bam1 = crate::javamap::JavaHashMap::new();
        bam1.insert(150, vars1_150);
        bam1.insert(160, sv_vars1);
        let mut bam2 = crate::javamap::JavaHashMap::new();
        bam2.insert(150, vars2_150);
        bam2.insert(160, empty_vars2);

        let e2e = somatic_post_process(
            &config,
            &region,
            &bam1,
            &bam2,
            &initial_splice,
            Some(&pipeline),
            150,
        );
        assert_eq!(pipeline_calls.get(), 0);
        assert_eq!(e2e.len(), 3);
    }

    #[test]
    fn test_unmatched_combine_analysis_lazily_clones_splice_and_propagates() {
        let config = test_config();
        let region = test_region();

        let mut initial_splice = rustc_hash::FxHashSet::default();
        initial_splice.insert("105-115".to_string());

        // 1. Direct check on calling_for_both_samples (second-sample unmatched path):
        //    splice starts Borrowed, transitions to Owned via Cow::to_mut() inside
        //    combine_analysis, and leaves initial_splice untouched.
        let mut splice_cow: std::borrow::Cow<'_, rustc_hash::FxHashSet<String>> =
            std::borrow::Cow::Borrowed(&initial_splice);
        let empty_v1 = Vars::new();
        let mut unmatched_v2 = Vars::new();
        unmatched_v2.variants.push(make_insertion_variant());
        let mut direct_results = Vec::new();
        let mut max_rl = 150;
        let single_pipeline =
            |_comb_reg: &Region,
             splice_set: &mut rustc_hash::FxHashSet<String>,
             _max_rl: &mut i32|
             -> Result<crate::javamap::JavaHashMap<i32, Vars>, VardictError> {
                splice_set.insert("155-175".to_string());
                Ok(crate::javamap::JavaHashMap::new())
            };
        let adapted_single = adapt_pipeline(&single_pipeline);
        calling_for_both_samples(
            &config,
            150,
            std::borrow::Cow::Borrowed(&empty_v1),
            std::borrow::Cow::Borrowed(&unmatched_v2),
            "chr1",
            &mut splice_cow,
            &mut direct_results,
            Some(&adapted_single),
            &mut max_rl,
        );
        assert!(
            matches!(splice_cow, std::borrow::Cow::Owned(_)),
            "combine_analysis must lazily materialize Owned splice via Cow::to_mut()"
        );
        assert!(splice_cow.contains("105-115"));
        assert!(splice_cow.contains("155-175"));
        assert!(!initial_splice.contains("155-175"));

        // 2. End-to-end somatic_post_process across 3 positions:
        //    - pos 120: matched SNV (does not invoke pipeline)
        //    - pos 150: unmatched tumor-only insertion (clones splice, inserts "155-175")
        //    - pos 180: unmatched normal-only insertion (observes "155-175" in splice)
        let mut bam1 = crate::javamap::JavaHashMap::new();
        let mut bam2 = crate::javamap::JavaHashMap::new();

        let mut m1 = Vars::new();
        let mut mv1 = make_good_variant("G", "A", "G", 0.40);
        mv1.start_pos = 120;
        mv1.end_pos = 120;
        m1.variants.push(mv1.clone());
        m1.var_desc_to_variant.insert("G".to_string(), mv1.clone());
        bam1.insert(120, m1);

        let mut m2 = Vars::new();
        m2.variants.push(mv1.clone());
        m2.var_desc_to_variant.insert("G".to_string(), mv1);
        bam2.insert(120, m2);

        let mut t150 = Vars::new();
        let mut v150 = make_insertion_variant();
        v150.start_pos = 150;
        v150.end_pos = 150;
        t150.variants.push(v150);
        bam1.insert(150, t150);
        bam2.insert(150, Vars::new());

        bam1.insert(180, Vars::new());
        let mut n180 = Vars::new();
        let mut v180 = make_insertion_variant();
        v180.start_pos = 180;
        v180.end_pos = 180;
        n180.variants.push(v180);
        bam2.insert(180, n180);

        let observed: std::cell::RefCell<Vec<(u32, bool, bool)>> =
            std::cell::RefCell::new(Vec::new());
        let e2e_pipeline =
            |comb_reg: &Region,
             splice_set: &mut rustc_hash::FxHashSet<String>,
             _max_rl: &mut i32|
             -> Result<crate::javamap::JavaHashMap<i32, Vars>, VardictError> {
                observed.borrow_mut().push((
                    comb_reg.start.0,
                    splice_set.contains("105-115"),
                    splice_set.contains("155-175"),
                ));
                splice_set.insert("155-175".to_string());
                Ok(crate::javamap::JavaHashMap::new())
            };

        let out = somatic_post_process(
            &config,
            &region,
            &bam1,
            &bam2,
            &initial_splice,
            Some(&e2e_pipeline),
            100,
        );
        assert_eq!(out.len(), 1); // pos 120 Germline; pos 150 & 180 skipped by empty combined map
        assert_eq!(out[0].status, GERMLINE);

        let obs = observed.into_inner();
        assert_eq!(obs.len(), 2);
        assert_eq!(obs[0], (50, true, false)); // pos 150 - 100 = 50; sees initial_splice only
        assert_eq!(obs[1], (80, true, true)); // pos 180 - 100 = 80; sees propagated "155-175"
        assert!(!initial_splice.contains("155-175"));
    }

    #[test]
    fn extreme_somatic_i64_gates_and_bias_buffer_reuse() {
        // Verify pre-allocated capacity-4 bias buffer in Variant::new() is reused without realloc.
        let mut v_buf = Variant::new();
        let initial_ptr = v_buf.bias.as_ptr();
        assert_eq!(v_buf.bias.capacity(), 4);
        v_buf.bias.clear();
        v_buf.bias.push_str("0;0");
        assert_eq!(v_buf.bias, "0;0");
        assert_eq!(v_buf.bias.as_ptr(), initial_ptr);
        v_buf.bias.clear();
        let _ = std::fmt::Write::write_fmt(&mut v_buf.bias, format_args!("{};{}", 2, 1));
        assert_eq!(v_buf.bias, "2;1");
        assert_eq!(v_buf.bias.as_ptr(), initial_ptr);

        // Verify combine_analysis handles min_reads = u32::MAX, min_reads_bias = u32::MAX,
        // and base_pc = i32::MIN without signed i32 subtraction underflow in `comb_pc < base_pc - 2`.
        let mut config = test_config();
        config.min_reads = u32::MAX;
        config.min_reads_bias = u32::MAX;
        let initial_splice = rustc_hash::FxHashSet::default();
        let mut splice_cow = std::borrow::Cow::Borrowed(&initial_splice);
        let mut max_rl = 100;

        let mut base_var = make_good_variant("G", "A", "G", 0.30);
        base_var.start_pos = 150;
        base_var.end_pos = 150;
        base_var.pos_coverage = i32::MIN;

        let pipeline = |_reg: &Region,
                        _sp: &mut rustc_hash::FxHashSet<String>,
                        _mrl: &mut i32|
         -> Result<crate::javamap::JavaHashMap<i32, Vars>, VardictError> {
            let mut map = crate::javamap::JavaHashMap::new();
            let mut pv = Vars::new();
            let mut comb = make_good_variant("G", "A", "G", 0.30);
            comb.pos_coverage = i32::MIN;
            pv.variants.push(comb.clone());
            pv.var_desc_to_variant.insert("G".to_string(), comb);
            map.insert(150, pv);
            Ok(map)
        };

        let adapted = adapt_pipeline(&pipeline);
        let verdict = combine_analysis(
            &config,
            &adapted,
            &base_var,
            "chr1",
            150,
            &mut splice_cow,
            &mut max_rl,
        );
        // i64::from(i32::MIN) < i64::from(i32::MIN) - 2 is FALSE, so Keep (not Skip).
        assert!(matches!(verdict, CombineVerdict::Keep));
    }

    #[test]
    fn somatic_post_process_at_passes_outer_pileup_position_not_shifted_start_pos_and_skips_on_err()
    {
        let config = test_config();
        let mut region = test_region();
        region.start = Pos1(100);
        region.end = Pos1(300);
        let initial_splice = rustc_hash::FxHashSet::default();

        let mut bam1 = JavaHashMap::new();
        let mut bam2 = JavaHashMap::new();

        // Pos 150 (sample 1 tumor-only deletion "-12" whose start_pos was shifted to 149):
        // combine_analysis MUST pass outer key 150 (NOT 149) while region uses start_pos 149!
        let mut t150 = Vars::new();
        let mut v150 = make_good_variant("-12", "ACGTACGTACGTN", "A", 0.30);
        v150.var_type = "Deletion".to_string();
        v150.start_pos = 149;
        v150.end_pos = 161;
        v150.pos_coverage = 3;
        v150.total_pos_cov = 10;
        t150.variants.push(v150);
        bam1.insert(150, t150);
        bam2.insert(150, Vars::new());

        // Pos 200 (sample 2 normal-only +AT&GC complex insertion whose start_pos shifted to 201,
        // and -3 shift3 shifted further to 204): combine_analysis MUST pass outer key 200!
        let mut n200 = Vars::new();
        let mut v200 = make_good_variant("+ACGTACGTAC&GG", "CG", "ACGTACGTACGG", 0.30);
        v200.var_type = "Complex".to_string();
        v200.start_pos = 204;
        v200.end_pos = 206;
        v200.pos_coverage = 3;
        v200.total_pos_cov = 10;
        n200.variants.push(v200);
        bam1.insert(200, Vars::new());
        bam2.insert(200, n200);

        // Pos 250 (sample 1 tumor-only insertion where pipeline returns Err -> Skip, infallible!).
        let mut t250 = Vars::new();
        let mut v250 = make_insertion_variant();
        v250.start_pos = 253; // shifted by shift3
        v250.end_pos = 253;
        t250.variants.push(v250);
        bam1.insert(250, t250);
        bam2.insert(250, Vars::new());

        let seen: std::cell::RefCell<Vec<(u32, u32, i32)>> = std::cell::RefCell::new(Vec::new());
        let pos_pipe = |comb_reg: &Region,
                        _sp: &mut rustc_hash::FxHashSet<String>,
                        _mrl: &mut i32,
                        target_pos: i32|
         -> Result<Option<Vars>, VardictError> {
            seen.borrow_mut()
                .push((comb_reg.start.0, comb_reg.end.0, target_pos));
            match target_pos {
                150 => {
                    let mut pv = Vars::new();
                    let mut comb = Variant::new();
                    comb.description = "-12".to_string();
                    comb.pos_coverage = 6; // delta = 3 >= minr (2) -> Germline
                    comb.total_pos_cov = 20;
                    comb.genotype = Some("A/-12".to_string());
                    pv.variants.push(comb);
                    Ok(Some(pv))
                }
                200 => {
                    let mut pv = Vars::new();
                    let mut comb = Variant::new();
                    comb.description = "+ACGTACGTAC&GG".to_string();
                    comb.pos_coverage = 3; // delta = 0 < minr -> Keep (StrongLOH)
                    comb.total_pos_cov = 20;
                    pv.variants.push(comb);
                    Ok(Some(pv))
                }
                250 => {
                    if comb_reg.start.0 == 203 {
                        Err(VardictError::Unsupported(
                            "synthetic combine failure".into(),
                        ))
                    } else {
                        Ok(None)
                    }
                }
                other => panic!("unexpected target_pos {other}; must be outer pileup key"),
            }
        };

        let at_out = somatic_post_process_at(
            &config,
            &region,
            &bam1,
            &bam2,
            &initial_splice,
            Some(&pos_pipe),
            50,
        );
        assert_eq!(
            seen.borrow().as_slice(),
            &[
                (149 - 50, 161 + 50, 150),
                (204 - 50, 206 + 50, 200),
                (253 - 50, 253 + 50, 250),
            ]
        );
        assert_eq!(at_out.len(), 2);
        assert_eq!(at_out[0].status, GERMLINE);
        assert_eq!(at_out[0].variant1.start_pos, 149);
        assert_eq!(at_out[1].status, STRONG_LOH);

        // Verify somatic_post_process wrapping PipelineFn produces identical output.
        let map_pipe = |comb_reg: &Region,
                        sp: &mut rustc_hash::FxHashSet<String>,
                        mrl: &mut i32|
         -> Result<JavaHashMap<i32, Vars>, VardictError> {
            let mut m = JavaHashMap::new();
            for p in [150, 200, 250] {
                if (comb_reg.start.0..=comb_reg.end.0).contains(&(p as u32)) {
                    if let Some(v) = pos_pipe(comb_reg, sp, mrl, p)? {
                        m.insert(p, v);
                    }
                }
            }
            Ok(m)
        };
        let wrapped_out = somatic_post_process(
            &config,
            &region,
            &bam1,
            &bam2,
            &initial_splice,
            Some(&map_pipe),
            50,
        );
        assert_eq!(wrapped_out.len(), at_out.len());
        assert_eq!(wrapped_out[0].status, at_out[0].status);
        assert_eq!(wrapped_out[1].status, at_out[1].status);
    }

    #[test]
    fn somatic_post_process_rejects_negative_i32_keys_under_large_region_end() {
        let config = Config::default();
        // With `end = u32::MAX`, `(-10_i32 as u32)` (`4294967286`) previously slipped past
        // `(p as u32) >= region.start.0 && (p as u32) <= region.end.0`.
        let region = Region {
            chr: "chr1".to_string(),
            start: crate::types::Pos1(1),
            end: crate::types::Pos1(u32::MAX),
            gene: "G".to_string(),
            amplicon: None,
        };
        let mut bam1 = JavaHashMap::new();
        let mut vars = Vars::new();
        let mut v = Variant::new();
        v.description = "G".to_string();
        v.ref_allele = "A".to_string();
        v.var_allele = "G".to_string();
        v.frequency = 0.5;
        v.pos_coverage = 10;
        v.total_pos_cov = 20;
        v.hicnt = 10;
        v.hicov = 20;
        v.fwd = 5;
        v.rev = 5;
        v.ref_fwd_cov = 5;
        v.ref_rev_cov = 5;
        v.mean_position = 15.0;
        v.mean_quality = 35.0;
        v.mean_mapping_quality = 60.0;
        v.hq_lq_ratio = 20.0;
        v.pstd = true;
        v.qstd = true;
        v.start_pos = -10;
        v.end_pos = -10;
        vars.variants.push(v);
        bam1.insert(-10, vars);
        let bam2 = JavaHashMap::new();
        let empty_splice = rustc_hash::FxHashSet::default();

        let out = somatic_post_process_at(&config, &region, &bam1, &bam2, &empty_splice, None, 100);
        assert!(
            out.is_empty(),
            "negative i32 key -10 must be excluded by somatic_post_process_at, got {} records",
            out.len()
        );

        // Exhaustive field-for-field parity between `somatic_post_process_owned` and
        // `somatic_post_process_at` across SampleSpecific, Deletion, StrongSomatic, Germline,
        // LikelyLOH, StrongLOH (number_of_processed_variation == 0 when v1.variants[0] fails
        // is_good_var while v2 passes, plus multi-allelic v2), combineAnalysis, duplicate-
        // description v2 entries, and multi-allelic tumor + is_noise() normal mutation (#45).
        fn assert_variant_eq(a: &Variant, b: &Variant) {
            let Variant {
                description,
                pos_coverage,
                fwd,
                rev,
                bias,
                frequency,
                mean_position,
                pstd,
                mean_quality,
                qstd,
                mean_mapping_quality,
                hq_lq_ratio,
                hi_freq,
                extra_freq,
                shift3,
                msi,
                msint,
                nm,
                hicnt,
                hicov,
                left_seq,
                right_seq,
                start_pos,
                end_pos,
                ref_rev_cov,
                ref_fwd_cov,
                total_pos_cov,
                duprate,
                genotype,
                var_allele,
                ref_allele,
                var_type,
                debug,
                crispr,
                sv,
                null_record,
                f1r2,
                f2r1,
                ref_f1r2,
                ref_f2r1,
                pstd_sd,
                qstd_sd,
                duplex_cnt,
                alt_hp1,
                alt_hp2,
                ref_hp1,
                ref_hp2,
                hps,
                dom_ps,
                alt_meth_sum,
                alt_meth_cnt,
                ref_meth_sum,
                ref_meth_cnt,
                is_hotspot,
                weak_unpaired_split_inv,
                long_unpaired_split_inv,
                own_msi,
                complex_ref_meta: _,
                plat_stats,
            } = a;
            assert_eq!(plat_stats, &b.plat_stats);
            assert_eq!(weak_unpaired_split_inv, &b.weak_unpaired_split_inv);
            assert_eq!(long_unpaired_split_inv, &b.long_unpaired_split_inv);
            assert_eq!(
                own_msi.map(|(m, u)| (m.to_bits(), u)),
                b.own_msi.map(|(m, u)| (m.to_bits(), u))
            );
            assert_eq!(description, &b.description);
            assert_eq!(pos_coverage, &b.pos_coverage);
            assert_eq!(fwd, &b.fwd);
            assert_eq!(rev, &b.rev);
            assert_eq!(bias, &b.bias);
            assert_eq!(frequency.to_bits(), b.frequency.to_bits());
            assert_eq!(mean_position.to_bits(), b.mean_position.to_bits());
            assert_eq!(pstd, &b.pstd);
            assert_eq!(mean_quality.to_bits(), b.mean_quality.to_bits());
            assert_eq!(qstd, &b.qstd);
            assert_eq!(
                mean_mapping_quality.to_bits(),
                b.mean_mapping_quality.to_bits()
            );
            assert_eq!(hq_lq_ratio.to_bits(), b.hq_lq_ratio.to_bits());
            assert_eq!(hi_freq.to_bits(), b.hi_freq.to_bits());
            assert_eq!(extra_freq.to_bits(), b.extra_freq.to_bits());
            assert_eq!(shift3, &b.shift3);
            assert_eq!(msi.to_bits(), b.msi.to_bits());
            assert_eq!(msint, &b.msint);
            assert_eq!(nm.to_bits(), b.nm.to_bits());
            assert_eq!(hicnt, &b.hicnt);
            assert_eq!(hicov, &b.hicov);
            assert_eq!(left_seq, &b.left_seq);
            assert_eq!(right_seq, &b.right_seq);
            assert_eq!(start_pos, &b.start_pos);
            assert_eq!(end_pos, &b.end_pos);
            assert_eq!(ref_rev_cov, &b.ref_rev_cov);
            assert_eq!(ref_fwd_cov, &b.ref_fwd_cov);
            assert_eq!(total_pos_cov, &b.total_pos_cov);
            assert_eq!(duprate.to_bits(), b.duprate.to_bits());
            assert_eq!(genotype, &b.genotype);
            assert_eq!(var_allele, &b.var_allele);
            assert_eq!(ref_allele, &b.ref_allele);
            assert_eq!(var_type, &b.var_type);
            assert_eq!(debug, &b.debug);
            assert_eq!(crispr, &b.crispr);
            assert_eq!(sv, &b.sv);
            assert_eq!(null_record, &b.null_record);
            assert_eq!(f1r2, &b.f1r2);
            assert_eq!(f2r1, &b.f2r1);
            assert_eq!(ref_f1r2, &b.ref_f1r2);
            assert_eq!(ref_f2r1, &b.ref_f2r1);
            assert_eq!(pstd_sd.to_bits(), b.pstd_sd.to_bits());
            assert_eq!(qstd_sd.to_bits(), b.qstd_sd.to_bits());
            assert_eq!(duplex_cnt, &b.duplex_cnt);
            assert_eq!(alt_hp1, &b.alt_hp1);
            assert_eq!(alt_hp2, &b.alt_hp2);
            assert_eq!(ref_hp1, &b.ref_hp1);
            assert_eq!(ref_hp2, &b.ref_hp2);
            assert_eq!(hps, &b.hps);
            assert_eq!(dom_ps.to_bits(), b.dom_ps.to_bits());
            assert_eq!(alt_meth_sum, &b.alt_meth_sum);
            assert_eq!(alt_meth_cnt, &b.alt_meth_cnt);
            assert_eq!(ref_meth_sum, &b.ref_meth_sum);
            assert_eq!(ref_meth_cnt, &b.ref_meth_cnt);
            assert_eq!(is_hotspot, &b.is_hotspot);
        }

        fn assert_somatic_eq(a: &[SomaticVariant], b: &[SomaticVariant]) {
            assert_eq!(a.len(), b.len());
            for (got, want) in a.iter().zip(b.iter()) {
                let SomaticVariant {
                    variant1,
                    variant2,
                    status,
                    sv1,
                    sv2,
                    end_is_variant2,
                    tumor_amplicon,
                    normal_amplicon,
                    v2_ref_variant: _,
                } = got;
                assert_variant_eq(variant1, &want.variant1);
                assert_eq!(variant2.is_some(), want.variant2.is_some());
                if let (Some(v2a), Some(v2b)) = (variant2.as_ref(), want.variant2.as_ref()) {
                    assert_variant_eq(v2a, v2b);
                }
                assert_eq!(status, &want.status);
                assert_eq!(sv1, &want.sv1);
                assert_eq!(sv2, &want.sv2);
                assert_eq!(end_is_variant2, &want.end_is_variant2);
                assert_eq!(tumor_amplicon, &want.tumor_amplicon);
                assert_eq!(normal_amplicon, &want.normal_amplicon);
            }
        }

        let cfg = test_config();
        let reg = Region {
            chr: "chr1".to_string(),
            start: Pos1(100),
            end: Pos1(300),
            gene: "TEST".to_string(),
            amplicon: None,
        };
        let mut p_bam1 = JavaHashMap::new();
        let mut p_bam2 = JavaHashMap::new();
        p_bam1.insert(-10, Vars::new());

        // 105: SampleSpecific (multi-allelic + Complex + sv1)
        let mut s1_105 = Vars::new();
        s1_105.sv = "105-190-2".to_string();
        let mut v_105a = make_good_variant("G", "A", "G", 0.35);
        v_105a.start_pos = 105;
        v_105a.end_pos = 105;
        let mut v_105b = make_good_variant("#GG", "ACGT", "AGGT", 0.20);
        v_105b.start_pos = 105;
        v_105b.end_pos = 108;
        s1_105.variants.push(v_105a);
        s1_105.variants.push(v_105b);
        p_bam1.insert(105, s1_105);

        // 110: Deletion (only BAM2 covered, multi-allelic + Complex + sv2)
        let mut s2_110 = Vars::new();
        s2_110.sv = "110-195-3".to_string();
        let mut v_110a = make_good_variant("T", "C", "T", 0.40);
        v_110a.start_pos = 110;
        v_110a.end_pos = 110;
        let mut v_110b = make_good_variant("#TT", "CGTA", "CTTA", 0.25);
        v_110b.start_pos = 110;
        v_110b.end_pos = 113;
        s2_110.variants.push(v_110a);
        s2_110.variants.push(v_110b);
        p_bam2.insert(110, s2_110);

        // 115: Single-allele StrongSomatic (not in normal; normal has ref_variant)
        let mut s1_115 = Vars::new();
        s1_115.sv = "115-160-1".to_string();
        let mut v_115 = make_good_variant("G", "A", "G", 0.30);
        v_115.start_pos = 115;
        v_115.end_pos = 115;
        s1_115.variants.push(v_115);
        let mut s2_115 = Vars::new();
        s2_115.sv = "115-160-2".to_string();
        let mut ref_115 = make_good_variant("A", "A", "A", 1.0);
        ref_115.start_pos = 115;
        ref_115.end_pos = 115;
        s2_115.ref_variant = Some(ref_115);
        p_bam1.insert(115, s1_115);
        p_bam2.insert(115, s2_115);

        // 120: Single-allele Germline + single-allele LikelyLOH (122) + single-allele noise SNV StrongSomatic (125)
        let mut s1_120 = Vars::new();
        s1_120.sv = "sv1-120".to_string();
        s1_120.variants.push(make_good_variant("G", "A", "G", 0.45));
        let mut s2_120 = Vars::new();
        s2_120.sv = "sv2-120".to_string();
        s2_120.variants.push(make_good_variant("G", "A", "G", 0.42));
        p_bam1.insert(120, s1_120);
        p_bam2.insert(120, s2_120);

        let mut s1_122 = Vars::new();
        s1_122.variants.push(make_good_variant("T", "C", "T", 0.98));
        let mut s2_122 = Vars::new();
        s2_122.variants.push(make_good_variant("T", "C", "T", 0.50));
        p_bam1.insert(122, s1_122);
        p_bam2.insert(122, s2_122);

        let mut s1_125 = Vars::new();
        s1_125.variants.push(make_good_variant("G", "A", "G", 0.35));
        let mut s2_125 = Vars::new();
        let mut v2_noise_single = make_good_variant("G", "A", "G", 0.02);
        v2_noise_single.mean_quality = 10.0;
        v2_noise_single.qstd = false;
        v2_noise_single.pos_coverage = 2;
        v2_noise_single.total_pos_cov = 100;
        s2_125.variants.push(v2_noise_single);
        p_bam1.insert(125, s1_125);
        p_bam2.insert(125, s2_125);

        // 130: StrongLOH + LikelyLOH + Germline when v1.variants[0] FAILS is_good_var
        // (`number_of_processed_variation == 0`) while multi-allelic v2 passes!
        let mut s1_130 = Vars::new();
        s1_130.sv = "sv1-130".to_string();
        let mut v1_bad = make_good_variant("C", "A", "C", 0.002); // fails freq
        v1_bad.total_pos_cov = 88;
        v1_bad.genotype = Some("A/C".to_string());
        let mut v1_low_loh = make_good_variant("#GG", "ACGT", "AGGT", 0.02); // < lofreq -> LikelyLOH + Complex
        v1_low_loh.start_pos = 130;
        v1_low_loh.end_pos = 133;
        let v1_germ_loh = make_good_variant("T", "A", "T", 0.30); // >= lofreq -> Germline
        s1_130.variants.push(v1_bad);
        s1_130.variants.push(v1_low_loh);
        s1_130.variants.push(v1_germ_loh);
        let mut ref1_130 = Variant::new();
        ref1_130.description = "A".to_string();
        ref1_130.fwd = 40;
        ref1_130.rev = 42;
        s1_130.ref_variant = Some(ref1_130);

        let mut s2_130 = Vars::new();
        s2_130.sv = "sv2-130".to_string();
        let mut v2_loh_only = make_good_variant("#CC", "ACGT", "ACCT", 0.45); // absent in v1 -> StrongLOH
        v2_loh_only.start_pos = 130;
        v2_loh_only.end_pos = 133;
        let mut v2_likely_loh = make_good_variant("#GG", "ACGT", "AGGT", 0.50); // matches v1_low_loh
        v2_likely_loh.start_pos = 130;
        v2_likely_loh.end_pos = 133;
        let v2_germ_loh = make_good_variant("T", "A", "T", 0.48); // matches v1_germ_loh
        s2_130.variants.push(v2_loh_only);
        s2_130.variants.push(v2_likely_loh);
        s2_130.variants.push(v2_germ_loh);
        p_bam1.insert(130, s1_130);
        p_bam2.insert(130, s2_130);

        // 135: Duplicate-description v2 entries (variant_by_desc picks last / var_desc_to_variant)
        let mut s1_135 = Vars::new();
        s1_135.variants.push(make_good_variant("G", "A", "G", 0.40));
        let mut s2_135 = Vars::new();
        let mut v2_dup_first = make_good_variant("G", "A", "G", 0.02);
        v2_dup_first.pos_coverage = 1;
        let v2_dup_second = make_good_variant("G", "A", "G", 0.45);
        s2_135.variants.push(v2_dup_first);
        s2_135.variants.push(v2_dup_second);
        p_bam1.insert(135, s1_135);
        p_bam2.insert(135, s2_135);

        // 137: Single-element v2.variants PLUS distinct var_desc_to_variant entry
        let mut s1_137 = Vars::new();
        s1_137.variants.push(make_good_variant("G", "A", "G", 0.40));
        let mut s2_137 = Vars::new();
        s2_137.variants.push(make_good_variant("T", "A", "T", 0.40));
        s2_137
            .var_desc_to_variant
            .insert("G".to_string(), make_good_variant("G", "A", "G", 0.38));
        p_bam1.insert(137, s1_137);
        p_bam2.insert(137, s2_137);

        // 140: Multi-allelic tumor + is_noise() normal mutation propagation (#45)
        let mut s1_140 = Vars::new();
        s1_140.sv = "sv1-140".to_string();
        s1_140.variants.push(make_good_variant("G", "A", "G", 0.35));
        s1_140.variants.push(make_good_variant("T", "A", "T", 0.25));
        let mut s2_140 = Vars::new();
        s2_140.sv = "sv2-140".to_string();
        let mut v2_noise = make_good_variant("G", "A", "G", 0.02);
        v2_noise.mean_quality = 8.0;
        v2_noise.qstd = false;
        v2_noise.pos_coverage = 3;
        v2_noise.total_pos_cov = 120;
        v2_noise.ref_fwd_cov = 58;
        v2_noise.ref_rev_cov = 59;
        s2_140.variants.push(v2_noise);
        p_bam1.insert(140, s1_140);
        p_bam2.insert(140, s2_140);

        // 150 & 200: combineAnalysis in both print_variations_from_first_sample and
        // print_variations_from_second_sample (Germline, Skip, Keep, splice + max_rl mutation)
        let mut s1_150 = Vars::new();
        let mut v_150a = make_good_variant("-12", "ACGTACGTACGTN", "A", 0.30);
        v_150a.start_pos = 149;
        v_150a.end_pos = 161;
        v_150a.pos_coverage = 3;
        v_150a.total_pos_cov = 10;
        let mut v_150b = make_good_variant("-14", "ACGTACGTACGTACN", "A", 0.25);
        v_150b.start_pos = 149;
        v_150b.end_pos = 163;
        v_150b.pos_coverage = 3;
        v_150b.total_pos_cov = 10;
        s1_150.variants.push(v_150a);
        s1_150.variants.push(v_150b);
        p_bam1.insert(150, s1_150);
        p_bam2.insert(150, Vars::new());

        let mut s1_200 = Vars::new();
        let mut ref1_200 = Variant::new();
        ref1_200.total_pos_cov = 50;
        ref1_200.ref_fwd_cov = 25;
        ref1_200.ref_rev_cov = 25;
        s1_200.ref_variant = Some(ref1_200);
        let mut s2_200 = Vars::new();
        s2_200.sv = "sv2-200".to_string();
        let mut v_200a = make_good_variant("+ACGTACGTAC&GG", "CG", "ACGTACGTACGG", 0.30);
        v_200a.start_pos = 200;
        v_200a.end_pos = 202;
        v_200a.pos_coverage = 3;
        v_200a.total_pos_cov = 10;
        let mut v_200b = make_good_variant("-11", "ACGTACGTACGN", "A", 0.35);
        v_200b.start_pos = 200;
        v_200b.end_pos = 211;
        v_200b.pos_coverage = 3;
        v_200b.total_pos_cov = 10;
        s2_200.variants.push(v_200a);
        s2_200.variants.push(v_200b);
        p_bam1.insert(200, s1_200);
        p_bam2.insert(200, s2_200);

        let combine_pipe = |_comb_reg: &Region,
                            sp: &mut rustc_hash::FxHashSet<String>,
                            mrl: &mut i32,
                            target_pos: i32|
         -> Result<Option<Vars>, VardictError> {
            sp.insert(format!("100-{}", target_pos));
            *mrl = (*mrl).max(175);
            let mut pv = Vars::new();
            match target_pos {
                150 => {
                    let mut comb_a = make_good_variant("-12", "ACGTACGTACGTN", "A", 0.30);
                    comb_a.pos_coverage = 6; // Germline
                    comb_a.total_pos_cov = 20;
                    comb_a.genotype = Some("A/-12".to_string());
                    pv.variants.push(comb_a);
                    // "-14" absent -> Skip
                    Ok(Some(pv))
                }
                200 => {
                    let mut comb_a =
                        make_good_variant("+ACGTACGTAC&GG", "CG", "ACGTACGTACGG", 0.30);
                    comb_a.pos_coverage = 3; // Keep -> StrongLOH
                    comb_a.total_pos_cov = 20;
                    let mut comb_b = make_good_variant("-11", "ACGTACGTACGN", "A", 0.35);
                    comb_b.pos_coverage = 7; // Germline
                    comb_b.total_pos_cov = 25;
                    comb_b.genotype = Some("A/-11".to_string());
                    pv.variants.push(comb_a);
                    pv.variants.push(comb_b);
                    Ok(Some(pv))
                }
                _ => Ok(None),
            }
        };

        let borrowed_som = somatic_post_process_at(
            &cfg,
            &reg,
            &p_bam1,
            &p_bam2,
            &empty_splice,
            Some(&combine_pipe),
            100,
        );
        let owned_som = somatic_post_process_owned(
            &cfg,
            &reg,
            p_bam1,
            p_bam2,
            &empty_splice,
            Some(&combine_pipe),
            100,
        );
        assert_somatic_eq(&owned_som, &borrowed_som);
    }

    #[test]
    fn test_somatic_strict_region_bounds_compat_off() {
        use crate::types::Pos1;

        let mut cfg = Config::default();
        cfg.freq = 0.01;
        cfg.min_reads = 2;
        cfg.read_pos = 5.0;
        cfg.base_qual = 22.5;
        cfg.qratio = 1.5;

        let reg = Region {
            chr: "chr1".to_string(),
            start: Pos1(100),
            end: Pos1(200),
            gene: "TEST".to_string(),
            amplicon: None,
        };
        let empty_splice = rustc_hash::FxHashSet::default();

        let mut bam1 = JavaHashMap::new();
        let bam2 = JavaHashMap::new();

        // Pileup key 100 (inside reg), but left-anchored deletion start_pos = 99 (< reg.start)
        let mut v_left = Vars::new();
        let mut del_99 = make_good_variant("-1", "CA", "C", 0.40);
        del_99.start_pos = 99;
        del_99.end_pos = 100;
        v_left.variants.push(del_99);
        bam1.insert(100, v_left);

        // Pileup key 150 (inside reg), SNV at 150
        let mut v_in = Vars::new();
        let mut snv_150 = make_good_variant("G", "A", "G", 0.45);
        snv_150.start_pos = 150;
        snv_150.end_pos = 150;
        v_in.variants.push(snv_150);
        bam1.insert(150, v_in);

        // Pileup key 200 (inside reg), right-shifted indel at 204 (> reg.end)
        let mut v_right = Vars::new();
        let mut ins_204 = make_good_variant("+TT", "G", "GTT", 0.35);
        ins_204.start_pos = 204;
        ins_204.end_pos = 204;
        v_right.variants.push(ins_204);
        bam1.insert(200, v_right);

        let compat_default =
            somatic_post_process_at(&cfg, &reg, &bam1, &bam2, &empty_splice, None, 100);
        assert_eq!(compat_default.len(), 3);

        let mut strict_cfg = cfg.clone();
        strict_cfg.compat = crate::config::COMPAT_OFF;
        let strict_borrowed =
            somatic_post_process_at(&strict_cfg, &reg, &bam1, &bam2, &empty_splice, None, 100);
        assert_eq!(strict_borrowed.len(), 1);
        assert_eq!(strict_borrowed[0].variant1.start_pos, 150);

        let strict_owned =
            somatic_post_process_owned(&strict_cfg, &reg, bam1, bam2, &empty_splice, None, 100);
        assert_eq!(strict_owned.len(), 1);
        assert_eq!(strict_owned[0].variant1.start_pos, 150);

        // Verify paired somatic `reconcile_vd_dp` (`COMPAT_VARDICTJAVA_1_8_3` vs `COMPAT_OFF`):
        // 1) `combine_analysis` DP == 0 rescue + HIAF < 0 / ADJAF < 0 clamping + HICNT <= HICOV:
        let mut base_rescue = make_good_variant("-12", "ACGTACGTACGTN", "A", 0.15);
        base_rescue.var_type = "Deletion".to_string();
        base_rescue.pos_coverage = 3;
        base_rescue.total_pos_cov = 20;
        base_rescue.hicnt = 3;
        base_rescue.hicov = 20;
        base_rescue.hi_freq = 0.9;
        base_rescue.extra_freq = 0.8;

        let rescue_pipe = |_r: &Region,
                           _sp: &mut rustc_hash::FxHashSet<String>,
                           _mrl: &mut i32,
                           _p: i32|
         -> Result<Option<Vars>, VardictError> {
            let mut pv = Vars::new();
            let mut comb = base_rescue.clone();
            comb.pos_coverage = 6; // delta = 3 >= min_reads (2)
            comb.total_pos_cov = 20; // combined.DP == variant1.DP -> subtracted DP == 0
            comb.hicnt = 5;
            comb.hicov = 10;
            comb.hi_freq = 0.1; // weighted diff (0.6 - 2.7)/3 = -0.7 < 0
            comb.extra_freq = 0.1; // weighted diff (0.6 - 2.4)/3 = -0.6 < 0
            pv.variants.push(comb);
            Ok(Some(pv))
        };
        let mut sp_cow = std::borrow::Cow::Borrowed(&empty_splice);
        let mut mrl = 100;
        let vj_verdict = combine_analysis(
            &cfg,
            &rescue_pipe,
            &base_rescue,
            "chr1",
            150,
            &mut sp_cow,
            &mut mrl,
        );
        assert!(matches!(vj_verdict, CombineVerdict::Skip));
        let off_verdict = combine_analysis(
            &strict_cfg,
            &rescue_pipe,
            &base_rescue,
            "chr1",
            150,
            &mut sp_cow,
            &mut mrl,
        );
        match off_verdict {
            CombineVerdict::Germline(var2) => {
                assert_eq!(var2.pos_coverage, 3);
                assert_eq!(var2.total_pos_cov, 3);
                assert_eq!(var2.frequency, 1.0);
                assert_eq!(var2.hicnt, 2);
                assert_eq!(var2.hicov, 2);
                // F-02 syncs `HIAF` directly to reconciled `HICNT / HICOV` (`2 / 2 == 1.0`),
                // eliminating the pre-F-02 `HICNT=2, HICOV=2, HIAF=0.0` contradiction.
                assert_eq!(var2.hi_freq, 1.0);
                assert_eq!(var2.extra_freq, 0.0);
            }
            _ => panic!("expected Germline rescue under COMPAT_OFF"),
        }
        let zero_hi_pipe = |_r: &Region,
                            _sp: &mut rustc_hash::FxHashSet<String>,
                            _mrl: &mut i32,
                            _p: i32|
         -> Result<Option<Vars>, VardictError> {
            let mut pv = Vars::new();
            let mut comb = base_rescue.clone();
            comb.pos_coverage = 6;
            comb.total_pos_cov = 20;
            comb.hicnt = 2; // <= base_rescue.hicnt (3) -> subtracted HICNT == 0 -> HIAF == 0.0
            comb.hicov = 10;
            comb.hi_freq = 0.1;
            comb.extra_freq = 0.1;
            pv.variants.push(comb);
            Ok(Some(pv))
        };
        match combine_analysis(
            &strict_cfg,
            &zero_hi_pipe,
            &base_rescue,
            "chr1",
            150,
            &mut sp_cow,
            &mut mrl,
        ) {
            CombineVerdict::Germline(var2_zero_hi) => {
                assert_eq!(var2_zero_hi.hicnt, 0);
                assert_eq!(var2_zero_hi.hicov, 0);
                assert_eq!(var2_zero_hi.hi_freq, 0.0);
                assert_eq!(var2_zero_hi.extra_freq, 0.0);
            }
            _ => panic!("expected Germline zero-HICNT rescue under COMPAT_OFF"),
        }

        // 2) `combine_analysis` VD > DP + HIAF > 1.0 / ADJAF > 1.0 clamping:
        let mut base_over = make_good_variant("-12", "ACGTACGTACGTN", "A", 0.10);
        base_over.var_type = "Deletion".to_string();
        base_over.pos_coverage = 2;
        base_over.total_pos_cov = 18;
        base_over.hicnt = 0;
        base_over.hicov = 18;
        base_over.hi_freq = 0.0;
        base_over.extra_freq = 0.0;

        let over_pipe = |_r: &Region,
                         _sp: &mut rustc_hash::FxHashSet<String>,
                         _mrl: &mut i32,
                         _p: i32|
         -> Result<Option<Vars>, VardictError> {
            let mut pv = Vars::new();
            let mut comb = base_over.clone();
            comb.pos_coverage = 6; // var2.pos_coverage = 4
            comb.total_pos_cov = 20; // var2.total_pos_cov = 2 < 4 (VD > DP)
            comb.hicnt = 6;
            comb.hicov = 20; // 20 - 18 = 2 < 6
            comb.hi_freq = 1.0; // (6.0 - 0.0)/4.0 = 1.5 > 1.0
            comb.extra_freq = 1.0; // 1.5 > 1.0
            pv.variants.push(comb);
            Ok(Some(pv))
        };
        match combine_analysis(
            &cfg,
            &over_pipe,
            &base_over,
            "chr1",
            150,
            &mut sp_cow,
            &mut mrl,
        ) {
            CombineVerdict::Germline(vj_v2) => {
                assert_eq!(vj_v2.pos_coverage, 4);
                assert_eq!(vj_v2.total_pos_cov, 2);
                assert!(vj_v2.frequency > 1.0);
                assert!(vj_v2.hi_freq > 1.0);
                assert!(vj_v2.extra_freq > 1.0);
            }
            _ => panic!("expected Germline under COMPAT_VARDICTJAVA_1_8_3"),
        }
        match combine_analysis(
            &strict_cfg,
            &over_pipe,
            &base_over,
            "chr1",
            150,
            &mut sp_cow,
            &mut mrl,
        ) {
            CombineVerdict::Germline(off_v2) => {
                assert_eq!(off_v2.pos_coverage, 4);
                assert_eq!(off_v2.total_pos_cov, 4);
                assert_eq!(off_v2.frequency, 1.0);
                assert_eq!(off_v2.hicnt, 4);
                assert_eq!(off_v2.hicov, 4);
                assert_eq!(off_v2.hi_freq, 1.0);
                assert_eq!(off_v2.extra_freq, 1.0);
            }
            _ => panic!("expected Germline under COMPAT_OFF"),
        }

        // 3) `build_var_for_print_from_v1` & `build_var_for_print_from_v2` negative ref_fwd clamping:
        let mut neg_v1 = Vars::new();
        let mut bad_first = Variant::new();
        bad_first.total_pos_cov = 5;
        neg_v1.variants.push(bad_first);
        let mut v1ref = Variant::new();
        v1ref.description = "A".to_string();
        v1ref.fwd = -4;
        v1ref.rev = 12;
        neg_v1.ref_variant = Some(v1ref);

        let vp1_vj = build_var_for_print_from_v1(&neg_v1, false);
        assert_eq!(vp1_vj.ref_fwd_cov, -4);
        assert_eq!(vp1_vj.ref_rev_cov, 12);
        assert_eq!(vp1_vj.total_pos_cov, 5);

        let vp1_off = build_var_for_print_from_v1(&neg_v1, true);
        assert_eq!(vp1_off.ref_fwd_cov, 0);
        assert_eq!(vp1_off.ref_rev_cov, 12);
        assert_eq!(vp1_off.total_pos_cov, 12);

        let mut neg_v2 = Vars::new();
        let mut v2_first = Variant::new();
        v2_first.total_pos_cov = 4;
        v2_first.ref_fwd_cov = -3;
        v2_first.ref_rev_cov = 9;
        neg_v2.variants.push(v2_first);

        let vp2_vj = build_var_for_print_from_v2(&neg_v2, false).expect("vp2_vj");
        assert_eq!(vp2_vj.ref_fwd_cov, -3);
        assert_eq!(vp2_vj.ref_rev_cov, 9);
        assert_eq!(vp2_vj.total_pos_cov, 4);

        let vp2_off = build_var_for_print_from_v2(&neg_v2, true).expect("vp2_off");
        assert_eq!(vp2_off.ref_fwd_cov, 0);
        assert_eq!(vp2_off.ref_rev_cov, 9);
        assert_eq!(vp2_off.total_pos_cov, 9);
    }

    #[test]
    fn test_good_variant_ranked_below_bad_one_in_first_sample() {
        // Ports @clintval's `testGoodVariantRankedBelowABadOneInFirstSample` from
        // `joachimwolff/VarDictJava#4` (`clintval/vartovcf#139`, `clintval/vartovcf#149`,
        // `SomaticPostProcessModule.java:156-226`).
        let base_cfg = test_config();
        let region = Region {
            chr: "chr1".to_string(),
            start: Pos1(1),
            end: Pos1(10),
            gene: "gene_name".to_string(),
            amplicon: None,
        };
        let splice = rustc_hash::FxHashSet::default();

        let make_inputs = || {
            let mut ref_v = Variant::new();
            ref_v.description = "T".to_string();
            ref_v.ref_allele = "T".to_string();
            ref_v.var_allele = "T".to_string();
            ref_v.total_pos_cov = 20;
            ref_v.fwd = 10;
            ref_v.rev = 10;

            // Ranked 1st in BAM1: high AF (0.50), but low mean base quality (2.6 < 22.5) -> fails is_good_var
            let mut low_q = make_good_variant("C", "T", "C", 0.50);
            low_q.start_pos = 5;
            low_q.end_pos = 5;
            low_q.mean_quality = 2.6;
            low_q.mean_mapping_quality = 7.8;
            low_q.hq_lq_ratio = 2.5;
            low_q.hicnt = 44;

            // Ranked 2nd in BAM1: passing SNV T->A (AF 0.40, qual 26.0)
            let mut good_v = make_good_variant("A", "T", "A", 0.40);
            good_v.start_pos = 5;
            good_v.end_pos = 5;
            good_v.pos_coverage = 8;
            good_v.fwd = 3;
            good_v.rev = 5;
            good_v.mean_position = 9.0;
            good_v.mean_quality = 26.0;
            good_v.mean_mapping_quality = 7.8;
            good_v.hq_lq_ratio = 2.5;
            good_v.genotype = Some("T/A".to_string());

            let mut vars1 = Vars::new();
            vars1.variants.push(low_q);
            vars1.variants.push(good_v);
            vars1.ref_variant = Some(ref_v.clone());

            // BAM2 carries only a failing variant
            let mut bad_v2 = make_good_variant("G", "T", "G", 0.002);
            bad_v2.start_pos = 5;
            bad_v2.end_pos = 5;
            let mut vars2 = Vars::new();
            vars2.variants.push(bad_v2);
            vars2.ref_variant = Some(ref_v);

            let mut bam1 = JavaHashMap::new();
            bam1.insert(5, vars1);
            let mut bam2 = JavaHashMap::new();
            bam2.insert(5, vars2);
            (bam1, bam2)
        };

        // Default `--compat=vardictjava`: stops at `low_q` (`!first_passes`), emits 0 variants.
        let (bam1_vj, bam2_vj) = make_inputs();
        let vj_at =
            somatic_post_process_at(&base_cfg, &region, &bam1_vj, &bam2_vj, &splice, None, 100);
        assert!(vj_at.is_empty());
        let vj_owned =
            somatic_post_process_owned(&base_cfg, &region, bam1_vj, bam2_vj, &splice, None, 100);
        assert!(vj_owned.is_empty());

        // Single-switch `somatic_continue_after_bad_var: true` and full `COMPAT_OFF`:
        // skips `low_q` at index 0 and calls `good_v` as `StrongSomatic`.
        for compat in [
            crate::config::CompatProfile {
                somatic_continue_after_bad_var: true,
                ..crate::config::COMPAT_VARDICTJAVA_1_8_3
            },
            crate::config::COMPAT_OFF,
        ] {
            let mut cfg = base_cfg.clone();
            cfg.compat = compat;
            let (bam1, bam2) = make_inputs();
            let out_at = somatic_post_process_at(&cfg, &region, &bam1, &bam2, &splice, None, 100);
            let out_owned =
                somatic_post_process_owned(&cfg, &region, bam1, bam2, &splice, None, 100);
            assert_eq!(out_at.len(), 1);
            assert_eq!(out_owned.len(), 1);
            assert_eq!(out_at[0].status, STRONG_SOMATIC);
            assert_eq!(out_at[0].variant1.ref_allele, "T");
            assert_eq!(out_at[0].variant1.var_allele, "A");
            assert_eq!(out_at[0].variant1.var_type, SNV);
            assert_eq!(out_owned[0].status, out_at[0].status);
            assert_eq!(
                out_owned[0].variant1.var_allele,
                out_at[0].variant1.var_allele
            );
            assert_eq!(
                out_owned[0].variant2.as_ref().map(|v| v.total_pos_cov),
                out_at[0].variant2.as_ref().map(|v| v.total_pos_cov)
            );
        }
    }

    #[test]
    fn test_somatic_continue_after_bad_var_all_five_invariants_and_owned_borrowed_parity() {
        // Exercises all 5 invariants of `CompatProfile::somatic_continue_after_bad_var`
        // (`joachimwolff/VarDictJava#4`, `clintval/vartovcf#139`, `clintval/vartovcf#149`):
        // (1) `any_passes` scan over `v1.variants`;
        // (2) `v1` kept borrowed across both loops so `v1.variant_by_desc` and `v1.ref_variant`
        //     remain available in the trailing `v2` LOH loop even on `Cow::Owned`;
        // (3) `!has_more_v1` `v2.variants.pop()` and `v2_owned.ref_variant.take()` disabled;
        // (4) `called_from_first_sample` records `nt` immediately after `is_good_var` passes
        //     (including before `CombineVerdict::Skip`), while trailing `v2` loop still runs;
        // (5) `sv1` stamped onto `v1`-loop rows before entering the trailing `v2` loop so
        //     normal-only `StrongLOH` rows keep `sv1 == ""` and `sv2 == v2.sv`.
        let base_cfg = test_config();
        let region = Region {
            chr: "chr1".to_string(),
            start: Pos1(100),
            end: Pos1(200),
            gene: "TEST".to_string(),
            amplicon: None,
        };
        let splice = rustc_hash::FxHashSet::default();

        let make_maps = || {
            let mut bam1 = JavaHashMap::new();
            let mut bam2 = JavaHashMap::new();

            // Position 150: v1 = [good_A, bad_C, good_T], v2 = [good_A_norm, bad_mapq_M, good_C_norm, good_loh_G]
            let mut v1_150 = Vars::new();
            v1_150.sv = "150-300-4".to_string();
            let mut v1_ref = Variant::new();
            v1_ref.description = "R".to_string();
            v1_ref.ref_allele = "R".to_string();
            v1_ref.var_allele = "R".to_string();
            v1_ref.fwd = 41;
            v1_ref.rev = 43;
            v1_ref.hicnt = 1; // keep <= min_reads so low-MQ check doesn't reject tumor SNVs
            v1_150.ref_variant = Some(v1_ref);

            let mut good_a = make_good_variant("A", "G", "A", 0.40);
            good_a.start_pos = 150;
            good_a.end_pos = 150;
            good_a.total_pos_cov = 95;
            good_a.genotype = Some("G/A".to_string());

            // Fails `is_good_var` due to mean_quality (5.0 < 22.5), AF 0.02 < lofreq (0.05) -> LikelyLOH if paired from v2
            let mut bad_c = make_good_variant("C", "G", "C", 0.02);
            bad_c.start_pos = 150;
            bad_c.end_pos = 150;
            bad_c.mean_quality = 5.0;

            let mut good_t = make_good_variant("T", "G", "T", 0.35);
            good_t.start_pos = 150;
            good_t.end_pos = 150;

            v1_150.variants.push(good_a);
            v1_150.variants.push(bad_c);
            v1_150.variants.push(good_t);

            let mut v2_150 = Vars::new();
            v2_150.sv = "150-300-2".to_string();
            let mut v2_ref = Variant::new();
            v2_ref.description = "G".to_string();
            v2_ref.ref_allele = "G".to_string();
            v2_ref.var_allele = "G".to_string();
            v2_ref.hicnt = 50;
            v2_ref.mean_mapping_quality = 60.0;
            v2_150.ref_variant = Some(v2_ref);

            let mut good_a_norm = make_good_variant("A", "G", "A", 0.42);
            good_a_norm.start_pos = 150;
            good_a_norm.end_pos = 150;
            good_a_norm.total_pos_cov = 88;
            good_a_norm.ref_fwd_cov = 24;
            good_a_norm.ref_rev_cov = 26;

            // Passes without `v2.ref_variant`, but FAILS `is_good_var` when `v2.ref_variant` is preserved
            // (`ref_var.hicnt > min_reads && freq < 0.25 && d - 2 < 5.0 && ref_var.mean_mapping_quality > 20.0`).
            let mut bad_mapq_v2 = make_good_variant("+TT", "G", "GTT", 0.20);
            bad_mapq_v2.start_pos = 150;
            bad_mapq_v2.end_pos = 150;
            bad_mapq_v2.mean_mapping_quality = 1.0;

            let mut good_c_norm = make_good_variant("C", "G", "C", 0.45);
            good_c_norm.start_pos = 150;
            good_c_norm.end_pos = 150;

            let mut good_loh_g = make_good_variant("+AA", "G", "GAA", 0.48);
            good_loh_g.start_pos = 150;
            good_loh_g.end_pos = 150;

            v2_150.variants.push(good_a_norm);
            v2_150.variants.push(bad_mapq_v2);
            v2_150.variants.push(good_c_norm);
            v2_150.variants.push(good_loh_g);

            bam1.insert(150, v1_150);
            bam2.insert(150, v2_150);

            // Position 155: v1 = [bad_0, good_a], single-allele v2 = [low_af_g_norm] (`!has_more_v1` at `good_a`).
            // Under default parity, `!first_passes` falls back to v2 where `low_af_g_norm` (`hicnt = 1`) fails
            // `is_good_var` -> 0 rows; under `somatic_continue_after_bad_var`, `good_a` pairs with `low_af_g_norm`
            // as `LikelySomatic` while keeping `v2.variants` unpopped.
            let mut v1_155 = Vars::new();
            let mut b155 = make_good_variant("C", "A", "C", 0.001);
            b155.start_pos = 155;
            b155.end_pos = 155;
            let mut g155 = make_good_variant("G", "A", "G", 0.40);
            g155.start_pos = 155;
            g155.end_pos = 155;
            v1_155.variants.push(b155);
            v1_155.variants.push(g155);
            let mut v2_155 = Vars::new();
            let mut g155_norm = make_good_variant("G", "A", "G", 0.02);
            g155_norm.start_pos = 155;
            g155_norm.end_pos = 155;
            g155_norm.hicnt = 1;
            g155_norm.pos_coverage = 2;
            v2_155.variants.push(g155_norm);
            bam1.insert(155, v1_155);
            bam2.insert(155, v2_155);

            // Position 160: v1 = [good_0, bad_1, good_2], v2.variants = [] with `v2.ref_variant = Some(...)`
            // Verifies `v2_owned.ref_variant` stays intact across multiple StrongSomatic tumor alleles.
            let mut v1_160 = Vars::new();
            let mut g160_a = make_good_variant("C", "A", "C", 0.35);
            g160_a.start_pos = 160;
            g160_a.end_pos = 160;
            let mut b160 = make_good_variant("G", "A", "G", 0.001);
            b160.start_pos = 160;
            b160.end_pos = 160;
            let mut g160_t = make_good_variant("T", "A", "T", 0.32);
            g160_t.start_pos = 160;
            g160_t.end_pos = 160;
            v1_160.variants.push(g160_a);
            v1_160.variants.push(b160);
            v1_160.variants.push(g160_t);

            let mut v2_160 = Vars::new();
            let mut ref2_160 = Variant::new();
            ref2_160.total_pos_cov = 77;
            ref2_160.ref_fwd_cov = 37;
            ref2_160.ref_rev_cov = 40;
            v2_160.ref_variant = Some(ref2_160);

            bam1.insert(160, v1_160);
            bam2.insert(160, v2_160);

            // Position 170: `CombineVerdict::Skip` on v1's passing insertion, while v2 carries `good_loh_170`.
            // Under `somatic_continue_after_bad_var`, trailing v2 loop still runs and emits `StrongLOH` with `sv1 == ""`.
            let mut v1_170 = Vars::new();
            v1_170.sv = "170-400-3".to_string();
            let mut ins_170 = make_insertion_variant();
            ins_170.start_pos = 170;
            ins_170.end_pos = 170;
            v1_170.variants.push(ins_170);

            let mut v2_170 = Vars::new();
            v2_170.sv = "170-400-1".to_string();
            let mut loh_170 = make_good_variant("G", "A", "G", 0.44);
            loh_170.start_pos = 170;
            loh_170.end_pos = 170;
            v2_170.variants.push(loh_170);

            bam1.insert(170, v1_170);
            bam2.insert(170, v2_170);

            (bam1, bam2)
        };

        let empty_combine = |_reg: &Region,
                             _sp: &mut rustc_hash::FxHashSet<String>,
                             _mrl: &mut i32,
                             _pos: i32|
         -> Result<Option<Vars>, VardictError> { Ok(None) };

        // Default parity (`somatic_continue_after_bad_var == false`):
        // - pos 150 emits only `A` (Germline), stopping at `bad_c`;
        // - pos 160 emits only `C` (StrongSomatic), stopping at `b160`;
        // - pos 170 skips `ins_170` via `CombineVerdict::Skip` and does NOT run v2 LOH loop -> 0 rows.
        let (bam1_vj, bam2_vj) = make_maps();
        let vj = somatic_post_process_at(
            &base_cfg,
            &region,
            &bam1_vj,
            &bam2_vj,
            &splice,
            Some(&empty_combine),
            100,
        );
        assert_eq!(vj.len(), 2);
        assert_eq!(vj[0].variant1.start_pos, 150);
        assert_eq!(vj[0].variant1.var_allele, "A");
        assert_eq!(vj[0].status, GERMLINE);
        assert_eq!(vj[1].variant1.start_pos, 160);
        assert_eq!(vj[1].variant1.var_allele, "C");
        assert_eq!(vj[1].status, STRONG_SOMATIC);

        // With `somatic_continue_after_bad_var == true`:
        let mut cfg = base_cfg;
        cfg.compat = crate::config::CompatProfile {
            somatic_continue_after_bad_var: true,
            ..crate::config::COMPAT_VARDICTJAVA_1_8_3
        };
        let (bam1_on, bam2_on) = make_maps();
        let got_at = somatic_post_process_at(
            &cfg,
            &region,
            &bam1_on,
            &bam2_on,
            &splice,
            Some(&empty_combine),
            100,
        );
        let got_owned = somatic_post_process_owned(
            &cfg,
            &region,
            bam1_on,
            bam2_on,
            &splice,
            Some(&empty_combine),
            100,
        );
        assert_eq!(got_at.len(), 8);
        assert_eq!(got_owned.len(), 8);

        // Pos 150: [Germline(A), StrongSomatic(T), LikelyLOH(C), StrongLOH(GAA)]
        // (`bad_mapq_v2` rejected because `v2.ref_variant` remained intact!)
        assert_eq!(got_at[0].variant1.var_allele, "A");
        assert_eq!(got_at[0].status, GERMLINE);
        assert_eq!(got_at[0].sv1, "150-300-4");
        assert_eq!(got_at[0].sv2, "150-300-2");

        assert_eq!(got_at[1].variant1.var_allele, "T");
        assert_eq!(got_at[1].status, STRONG_SOMATIC);
        assert_eq!(got_at[1].sv1, "150-300-4");
        assert_eq!(got_at[1].sv2, "150-300-2");

        assert_eq!(got_at[2].variant1.var_allele, "C");
        assert_eq!(got_at[2].status, LIKELY_LOH);
        assert_eq!(got_at[2].sv1, "150-300-4");
        assert_eq!(got_at[2].sv2, "150-300-2");

        assert_eq!(got_at[3].variant1.var_allele, "GAA");
        assert_eq!(got_at[3].status, STRONG_LOH);
        assert_eq!(got_at[3].sv1, "");
        assert_eq!(got_at[3].sv2, "150-300-2");
        assert_eq!(got_at[3].variant1.total_pos_cov, 95);
        assert_eq!(got_at[3].variant1.ref_fwd_cov, 41);
        assert_eq!(got_at[3].variant1.ref_rev_cov, 43);
        assert_eq!(got_at[3].variant1.genotype.as_deref(), Some("G/A"));

        // Pos 155: `[bad_0, good_a]` paired with `v2 = [low_af_g_norm]` recovered as `LikelySomatic`!
        assert_eq!(got_at[4].variant1.start_pos, 155);
        assert_eq!(got_at[4].variant1.var_allele, "G");
        assert_eq!(got_at[4].status, LIKELY_SOMATIC);

        // Pos 160: both C and T emitted as StrongSomatic with `v2.ref_variant` depth 77 preserved
        assert_eq!(got_at[5].variant1.var_allele, "C");
        assert_eq!(got_at[5].status, STRONG_SOMATIC);
        assert_eq!(
            got_at[5].variant2.as_ref().map(|v| v.total_pos_cov),
            Some(77)
        );
        assert_eq!(got_at[6].variant1.var_allele, "T");
        assert_eq!(got_at[6].status, STRONG_SOMATIC);
        assert_eq!(
            got_at[6].variant2.as_ref().map(|v| v.total_pos_cov),
            Some(77)
        );

        // Pos 170: `ins_170` skipped by `CombineVerdict::Skip`, `loh_170` emitted as `StrongLOH` with `sv1 == ""`
        assert_eq!(got_at[7].variant1.var_allele, "G");
        assert_eq!(got_at[7].status, STRONG_LOH);
        assert_eq!(got_at[7].sv1, "");
        assert_eq!(got_at[7].sv2, "170-400-1");

        // Directly verify `called_from_first_sample` records `nt` BEFORE `CombineVerdict::Skip`
        // (`joachimwolff/VarDictJava#4` `SomaticPostProcessModule.java:183`) and suppresses
        // duplicate normal emission in `emit_v2_loh_fallback`.
        let mut v1_skip = Vars::new();
        let mut ins_skip = make_insertion_variant();
        ins_skip.start_pos = 170;
        ins_skip.end_pos = 170;
        v1_skip.variants.push(ins_skip.clone());
        let v2_empty = Vars::new();
        let mut splice_cow = std::borrow::Cow::Borrowed(&splice);
        let mut direct_out = Vec::new();
        let mut mrl = 100;
        let mut called_set = rustc_hash::FxHashSet::default();
        print_variations_from_first_sample_inner(
            &cfg,
            170,
            std::borrow::Cow::Owned(v1_skip.clone()),
            std::borrow::Cow::Owned(v2_empty),
            "chr1",
            &mut splice_cow,
            &mut direct_out,
            Some(&empty_combine),
            &mut mrl,
            &mut called_set,
        );
        assert!(direct_out.is_empty());
        assert!(
            called_set.contains("+GAACCACTGAGACAGGA"),
            "CombineVerdict::Skip must still record nt in called_from_first_sample"
        );
        let mut v2_with_same_ins = Vars::new();
        v2_with_same_ins.variants.push(ins_skip);
        let _ = emit_v2_loh_fallback(
            &cfg,
            &v1_skip,
            std::borrow::Cow::Owned(v2_with_same_ins),
            &splice,
            Some(&called_set),
            &mut direct_out,
        );
        assert!(
            direct_out.is_empty(),
            "emit_v2_loh_fallback must skip allele present in called_from_first_sample"
        );

        // Verify `somatic_post_process_owned` matches `somatic_post_process_at` on every emitted record
        for (o, b) in got_owned.iter().zip(got_at.iter()) {
            assert_eq!(o.status, b.status);
            assert_eq!(o.sv1, b.sv1);
            assert_eq!(o.sv2, b.sv2);
            assert_eq!(o.end_is_variant2, b.end_is_variant2);
            assert_eq!(o.variant1.var_allele, b.variant1.var_allele);
            assert_eq!(o.variant1.total_pos_cov, b.variant1.total_pos_cov);
            assert_eq!(o.variant1.ref_fwd_cov, b.variant1.ref_fwd_cov);
            assert_eq!(o.variant1.ref_rev_cov, b.variant1.ref_rev_cov);
            assert_eq!(o.variant1.genotype, b.variant1.genotype);
            assert_eq!(
                o.variant2.as_ref().map(|v| v.total_pos_cov),
                b.variant2.as_ref().map(|v| v.total_pos_cov)
            );
        }
    }

    #[test]
    fn test_somatic_strict_region_bounds_retains_1bp_upstream_symbolic_svs() {
        // Under `AstraZeneca-NGS/VarDictJava#369` (`strict_region_bounds`) +
        // `clintval/vartovcf#192` (`canonical_sv_vcf_anchoring`), symbolic `<DUP>`, `<INV>`,
        // and `<DEL>` starting at `bp == region.start` (100) are anchored 1 bp upstream at
        // `start_pos = 99` (`end_pos > start_pos`) and must be retained, whereas non-symbolic
        // indels at `start_pos = 99` or symbolic SVs at `start_pos = 98` must be excluded.
        let mut cfg = test_config();
        cfg.compat = crate::config::COMPAT_OFF;
        let reg = Region {
            chr: "chr1".to_string(),
            start: Pos1(100),
            end: Pos1(200),
            gene: "TEST".to_string(),
            amplicon: None,
        };
        let empty_splice = rustc_hash::FxHashSet::default();

        let make_sv_inputs = || {
            let mut bam1 = JavaHashMap::new();
            let bam2 = JavaHashMap::new();

            let mut vars_100 = Vars::new();
            // 1-bp-upstream anchored `<DUP>`, `<INV>`, `<DEL>` at `start_pos = 99`, `end_pos = 250` -> RETAIN
            for (desc, alt) in [("<DUP>", "<DUP>"), ("<INV>", "<INV>"), ("<DEL>", "<DEL>")] {
                let mut sv = make_good_variant(desc, "C", alt, 0.35);
                sv.start_pos = 99;
                sv.end_pos = 250;
                vars_100.variants.push(sv);
            }
            // Non-symbolic 1-bp deletion at `start_pos = 99`, `end_pos = 100` -> DROP
            let mut non_sv_del = make_good_variant("-1", "CA", "C", 0.35);
            non_sv_del.start_pos = 99;
            non_sv_del.end_pos = 100;
            vars_100.variants.push(non_sv_del);

            // Symbolic SV at `start_pos = 98` (`bp = 99 < region.start`) -> DROP
            let mut upstream_sv = make_good_variant("<DUP2>", "G", "<DUP>", 0.35);
            upstream_sv.start_pos = 98;
            upstream_sv.end_pos = 250;
            vars_100.variants.push(upstream_sv);

            // Degenerate symbolic SV with `end_pos == start_pos` (`99 == 99`) -> DROP
            let mut zero_span_sv = make_good_variant("<DUP0>", "C", "<DUP>", 0.35);
            zero_span_sv.start_pos = 99;
            zero_span_sv.end_pos = 99;
            vars_100.variants.push(zero_span_sv);

            // Invalid `start_pos = 0` symbolic SV even when `0 + 1 == 1` -> DROP (`start_pos >= 1` guard)
            let mut pos_zero_sv = make_good_variant("<DUPZ>", "N", "<DUP>", 0.35);
            pos_zero_sv.start_pos = 0;
            pos_zero_sv.end_pos = 150;
            vars_100.variants.push(pos_zero_sv);

            bam1.insert(100, vars_100);
            (bam1, bam2)
        };

        let (bam1_off, bam2_off) = make_sv_inputs();
        let retained_at =
            somatic_post_process_at(&cfg, &reg, &bam1_off, &bam2_off, &empty_splice, None, 100);
        assert_eq!(retained_at.len(), 3);
        assert_eq!(
            retained_at
                .iter()
                .map(|s| s.variant1.var_allele.as_str())
                .collect::<Vec<_>>(),
            vec!["<DUP>", "<INV>", "<DEL>"]
        );

        let retained_owned =
            somatic_post_process_owned(&cfg, &reg, bam1_off, bam2_off, &empty_splice, None, 100);
        assert_eq!(retained_owned.len(), 3);

        // Also verify `start_pos = 0` is rejected even when `bounds` starts at `1`.
        let (bam1_z, bam2_z) = make_sv_inputs();
        let z_out = somatic_post_process_owned_with_bounds(
            &cfg,
            &reg,
            bam1_z,
            bam2_z,
            &empty_splice,
            None,
            100,
            Some(&[(1, 50), (100, 200)]),
        );
        assert_eq!(z_out.len(), 3);

        // When `canonical_sv_vcf_anchoring` is false (only `strict_region_bounds` active),
        // `start_pos = 99` is NOT canonical-shifted, so all `start_pos = 99` records are excluded.
        let mut strict_only_cfg = test_config();
        strict_only_cfg.compat = crate::config::CompatProfile {
            strict_region_bounds: true,
            ..crate::config::COMPAT_VARDICTJAVA_1_8_3
        };
        let (bam1_strict, bam2_strict) = make_sv_inputs();
        let strict_only_at = somatic_post_process_at(
            &strict_only_cfg,
            &reg,
            &bam1_strict,
            &bam2_strict,
            &empty_splice,
            None,
            100,
        );
        assert!(strict_only_at.is_empty());
        let strict_only_owned = somatic_post_process_owned(
            &strict_only_cfg,
            &reg,
            bam1_strict,
            bam2_strict,
            &empty_splice,
            None,
            100,
        );
        assert!(strict_only_owned.is_empty());
    }

    #[test]
    fn test_somatic_unextended_region_retains_pre_anchored_dup_at_region_start_minus_1() {
        // Under `clintval/vartovcf#192` (`canonical_sv_vcf_anchoring`), `realign.rs` and `sv.rs`
        // key `<dupN>` entries starting at `bp == region.start` (100) into `aligned_variants` at
        // map key `bi = bp - 1` (99) so split-read and discordant `<DUP>` merge at `99`.
        // Even on an unextended somatic region `[100, 200]`, `collect_sorted_region_positions`
        // must visit key `99` for symbolic SVs while suppressing any non-SV halo allele at `99`
        // (even when `strict_region_bounds` is false) and keeping default parity unchanged.
        let reg = Region {
            chr: "chr1".to_string(),
            start: Pos1(100),
            end: Pos1(200),
            gene: "TEST".to_string(),
            amplicon: None,
        };
        let empty_splice = rustc_hash::FxHashSet::default();

        let make_key99_inputs = || {
            let mut bam1 = JavaHashMap::new();
            let mut bam2 = JavaHashMap::new();

            let mut vars_99_t = Vars::new();
            let mut dup_sv = make_good_variant("<DUP>", "C", "<DUP>", 0.40);
            dup_sv.start_pos = 99;
            dup_sv.end_pos = 250;
            vars_99_t.variants.push(dup_sv);

            let mut halo_snv = make_good_variant("G", "C", "G", 0.35);
            halo_snv.start_pos = 99;
            halo_snv.end_pos = 99;
            vars_99_t.variants.push(halo_snv);
            vars_99_t.sv = "5-2-1".to_string();
            bam1.insert(99, vars_99_t);

            let mut vars_99_n = Vars::new();
            let mut rv99 = Variant::new();
            rv99.start_pos = 99;
            rv99.end_pos = 99;
            rv99.total_pos_cov = 60;
            rv99.ref_fwd_cov = 30;
            rv99.ref_rev_cov = 30;
            vars_99_n.ref_variant = Some(rv99);
            bam2.insert(99, vars_99_n);
            (bam1, bam2)
        };

        // 1. Default `COMPAT_VARDICTJAVA_1_8_3`: key 99 < region.start (100) is ignored.
        let vj_cfg = test_config();
        let (b1_vj, b2_vj) = make_key99_inputs();
        assert!(
            somatic_post_process_at(&vj_cfg, &reg, &b1_vj, &b2_vj, &empty_splice, None, 100)
                .is_empty()
        );
        assert!(
            somatic_post_process_owned(&vj_cfg, &reg, b1_vj, b2_vj, &empty_splice, None, 100)
                .is_empty()
        );

        // 2. Full `COMPAT_OFF`: `<DUP>` at key 99 is retained as `StrongSomatic`, while `halo_snv` is excluded.
        let mut off_cfg = test_config();
        off_cfg.compat = crate::config::COMPAT_OFF;
        let (b1_off, b2_off) = make_key99_inputs();
        let out_at =
            somatic_post_process_at(&off_cfg, &reg, &b1_off, &b2_off, &empty_splice, None, 100);
        assert_eq!(out_at.len(), 1);
        assert_eq!(out_at[0].variant1.start_pos, 99);
        assert_eq!(out_at[0].variant1.var_allele, "<DUP>");
        assert_eq!(out_at[0].status, STRONG_SOMATIC);
        let out_owned =
            somatic_post_process_owned(&off_cfg, &reg, b1_off, b2_off, &empty_splice, None, 100);
        assert_eq!(out_owned.len(), 1);
        assert_eq!(out_owned[0].variant1.var_allele, "<DUP>");

        // 3. Single-switch `canonical_sv_vcf_anchoring: true` (`strict_region_bounds: false`):
        //    `<DUP>` at key 99 is retained and `halo_snv` at key 99 still does NOT leak.
        let mut anchor_only_cfg = test_config();
        anchor_only_cfg.compat = crate::config::CompatProfile {
            canonical_sv_vcf_anchoring: true,
            ..crate::config::COMPAT_VARDICTJAVA_1_8_3
        };
        let (b1_anc, b2_anc) = make_key99_inputs();
        let anc_at = somatic_post_process_at(
            &anchor_only_cfg,
            &reg,
            &b1_anc,
            &b2_anc,
            &empty_splice,
            None,
            100,
        );
        assert_eq!(anc_at.len(), 1);
        assert_eq!(anc_at[0].variant1.var_allele, "<DUP>");
        let anc_owned = somatic_post_process_owned(
            &anchor_only_cfg,
            &reg,
            b1_anc,
            b2_anc,
            &empty_splice,
            None,
            100,
        );
        assert_eq!(anc_owned.len(), 1);
        assert_eq!(anc_owned[0].variant1.var_allele, "<DUP>");
    }

    #[test]
    fn test_wave5_somatic_switches_23_25_26_and_29_all_five_adj_complex_branches() {
        let base_cfg = test_config();
        let region = test_region();
        let splice = rustc_hash::FxHashSet::default();

        // =========================================================================
        // 1. Switch 29 (`recompute_vartype_after_adj_complex`, `clintval/vartovcf#109`,
        //    `clintval/vartovcf#147`) across ALL 5 `somatic.rs` `adj_complex_compat` sites:
        //    (a) `:415` `calling_for_one_sample` `SampleSpecific` (`is_first_cover == false`)
        //        AND `:415 + :426` `Deletion` (`is_first_cover == true`, `tumor.var_type` synced)
        //    (b) `:601` `emit_v2_loh_fallback` `Some(v1nt)` (`LikelyLOH`)
        //    (c) `:622 + :627` `emit_v2_loh_fallback` `None` (`StrongLOH`, `var_for_print.var_type` synced)
        //    (d) `:773` `print_variations_from_first_sample` (`StrongSomatic` & `Germline`)
        //    (e) `:1004 + :1018` `print_variations_from_second_sample` `CombineVerdict::Germline` (`t.var_type` synced)
        //        AND `:1004 + :1054` `None` `StrongLOH` (`var_for_print.var_type` synced)
        // =========================================================================
        let mk_complex_snv = |pos: i32, desc: &str, ref_a: &str, var_a: &str, af: f64| {
            let mut v = make_good_variant(desc, ref_a, var_a, af);
            v.start_pos = pos;
            v.end_pos = pos + (ref_a.len() as i32) - 1;
            v
        };

        let build_five_branch_maps = || {
            let mut b1 = JavaHashMap::new();
            let mut b2 = JavaHashMap::new();

            // Pos 110: Site 1a (`calling_for_one_sample`, `SampleSpecific`): `GA -> GT` -> `SNV`
            let mut v1_110 = Vars::new();
            v1_110
                .variants
                .push(mk_complex_snv(110, "#GT", "GA", "GT", 0.40));
            b1.insert(110, v1_110);

            // Pos 115: Site 1b (`calling_for_one_sample`, `Deletion`, `:426` `tumor.var_type`): `CAA -> CAATG` -> `Insertion` at 117
            let mut v2_115 = Vars::new();
            v2_115
                .variants
                .push(mk_complex_snv(115, "+TG#AA", "CAA", "CAATG", 0.40));
            b2.insert(115, v2_115);

            // Pos 120: Site 2 (`:601` `LikelyLOH` `Some(v1nt)`) & Site 3 (`:622+:627` `StrongLOH` `None`):
            // `v1` has a failing SNV first so `!entry_passes` enters `emit_v2_loh_fallback`, plus a sub-lofreq
            // complex `v1nt` matching `#GT` (`AF = 0.02 < 0.05` -> `LikelyLOH`), while `v2` has `#GT` AND `CAATG -> CAA` -> `Deletion` at 122 (`StrongLOH`).
            let mut v1_120 = Vars::new();
            let mut bad_first = make_good_variant("C", "G", "C", 0.001);
            bad_first.start_pos = 120;
            bad_first.end_pos = 120;
            v1_120.variants.push(bad_first);
            let mut sub_v1nt = mk_complex_snv(120, "#GT", "GA", "GT", 0.02);
            sub_v1nt.mean_quality = 5.0; // fails is_good_var, pairs via v1.variant_by_desc("#GT")
            v1_120.variants.push(sub_v1nt);
            b1.insert(120, v1_120);

            let mut v2_120 = Vars::new();
            v2_120
                .variants
                .push(mk_complex_snv(120, "#GT", "GA", "GT", 0.45));
            v2_120
                .variants
                .push(mk_complex_snv(120, "-2#AA", "CAATG", "CAA", 0.42));
            b2.insert(120, v2_120);

            // Pos 130: Site 4 (`:773` `print_variations_from_first_sample` `StrongSomatic`): `GA -> GT` -> `SNV`
            let mut v1_130 = Vars::new();
            v1_130
                .variants
                .push(mk_complex_snv(130, "#GT", "GA", "GT", 0.35));
            b1.insert(130, v1_130);
            let mut v2_130 = Vars::new();
            let mut r130 = Variant::new();
            r130.total_pos_cov = 80;
            r130.ref_fwd_cov = 40;
            r130.ref_rev_cov = 40;
            v2_130.ref_variant = Some(r130);
            b2.insert(130, v2_130);

            // Pos 140: Site 5a (`:1004 + :1018` `print_variations_from_second_sample` `CombineVerdict::Germline`):
            // `v1` has only `ref_variant`; `v2` has low-VD long-desc complex variant (`pos_coverage = 3 < min_reads + 3 = 5`, `len > 10`)
            // that trims to `SNV` (`140: GAAAAAAAAAT -> GAAAAAAAAAC` -> `150: T -> C`, `SNV`)!
            let mut v1_140 = Vars::new();
            let mut r140 = Variant::new();
            r140.total_pos_cov = 60;
            r140.ref_fwd_cov = 30;
            r140.ref_rev_cov = 30;
            v1_140.ref_variant = Some(r140.clone());
            b1.insert(140, v1_140);
            let mut v2_140 = Vars::new();
            let mut c_comb = mk_complex_snv(140, "#AAAAAAAAAC", "GAAAAAAAAAT", "GAAAAAAAAAC", 0.35);
            c_comb.pos_coverage = 3;
            c_comb.hicnt = 3;
            v2_140.variants.push(c_comb);
            b2.insert(140, v2_140);

            // Pos 145: Site 5b (`:1004 + :1054` `print_variations_from_second_sample` `None` `StrongLOH`):
            // `v1` has only `ref_variant`; `v2` has high-VD complex variant `CAATG -> CAA` -> `Deletion` at 147.
            let mut v1_145 = Vars::new();
            v1_145.ref_variant = Some(r140);
            b1.insert(145, v1_145);
            let mut v2_145 = Vars::new();
            v2_145
                .variants
                .push(mk_complex_snv(145, "-2#AA", "CAATG", "CAA", 0.45));
            b2.insert(145, v2_145);

            (b1, b2)
        };

        let comb_140 = |_reg: &Region,
                        _sp: &mut rustc_hash::FxHashSet<String>,
                        _mrl: &mut i32,
                        target_pos: i32|
         -> Result<Option<Vars>, VardictError> {
            if target_pos == 140 {
                let mut pv = Vars::new();
                let mut cv = mk_complex_snv(140, "#AAAAAAAAAC", "GAAAAAAAAAT", "GAAAAAAAAAC", 0.30);
                cv.pos_coverage = 7; // 7 - 3 = 4 >= min_reads(2)
                cv.total_pos_cov = 150;
                pv.variants.push(cv);
                Ok(Some(pv))
            } else {
                Ok(None)
            }
        };

        // Default `COMPAT_VARDICTJAVA_1_8_3`: only Site 2 (`:603` `v1nt_out.var_type = v1nt_out.var_type()`)
        // recomputes `var_type`; the other 6 rows stay `"Complex"`.
        let (b1_vj, b2_vj) = build_five_branch_maps();
        let out_vj = somatic_post_process_at(
            &base_cfg,
            &region,
            &b1_vj,
            &b2_vj,
            &splice,
            Some(&comb_140),
            100,
        );
        let vj_types: Vec<(i32, &str, &str)> = out_vj
            .iter()
            .map(|s| {
                (
                    s.variant1.start_pos,
                    s.status.as_str(),
                    s.variant1.var_type.as_str(),
                )
            })
            .collect();
        assert_eq!(
            vj_types,
            vec![
                (111, SAMPLE_SPECIFIC, "Complex"),
                (117, DELETION, "Complex"),
                (121, LIKELY_LOH, "SNV"),
                (122, STRONG_LOH, "Complex"),
                (131, STRONG_SOMATIC, "Complex"),
                (150, GERMLINE, "Complex"),
                (147, STRONG_LOH, "Complex"),
            ]
        );

        // With `recompute_vartype_after_adj_complex = true` (isolated and `COMPAT_OFF`):
        // ALL 7 rows across all 5 `adj_complex_compat` sites refresh `variant1.var_type` (and `variant2.var_type` when adjusted)!
        let mut vt_cfg = base_cfg.clone();
        vt_cfg.compat.recompute_vartype_after_adj_complex = true;
        let (b1_on, b2_on) = build_five_branch_maps();
        let out_on = somatic_post_process_at(
            &vt_cfg,
            &region,
            &b1_on,
            &b2_on,
            &splice,
            Some(&comb_140),
            100,
        );
        let out_on_owned = somatic_post_process_owned(
            &vt_cfg,
            &region,
            b1_on,
            b2_on,
            &splice,
            Some(&comb_140),
            100,
        );
        let expected_types = vec![
            (111, SAMPLE_SPECIFIC, "SNV"),
            (117, DELETION, "Insertion"),
            (121, LIKELY_LOH, "SNV"),
            (122, STRONG_LOH, "Deletion"),
            (131, STRONG_SOMATIC, "SNV"),
            (150, GERMLINE, "SNV"),
            (147, STRONG_LOH, "Deletion"),
        ];
        let got_types: Vec<(i32, &str, &str)> = out_on
            .iter()
            .map(|s| {
                (
                    s.variant1.start_pos,
                    s.status.as_str(),
                    s.variant1.var_type.as_str(),
                )
            })
            .collect();
        let got_owned_types: Vec<(i32, &str, &str)> = out_on_owned
            .iter()
            .map(|s| {
                (
                    s.variant1.start_pos,
                    s.status.as_str(),
                    s.variant1.var_type.as_str(),
                )
            })
            .collect();
        assert_eq!(got_types, expected_types);
        assert_eq!(got_owned_types, expected_types);
        assert_eq!(
            out_on[1].variant2.as_ref().map(|v| v.var_type.as_str()),
            Some("Insertion")
        );
        assert_eq!(
            out_on[3].variant2.as_ref().map(|v| v.var_type.as_str()),
            Some("Deletion")
        );
        assert_eq!(
            out_on[5].variant2.as_ref().map(|v| v.var_type.as_str()),
            Some("SNV")
        );
        assert_eq!(
            out_on[6].variant2.as_ref().map(|v| v.var_type.as_str()),
            Some("Deletion")
        );

        // =========================================================================
        // 2. Switch 23 (`nonnegative_subtracted_means`, `bcbio/bcbio-nextgen#1704`) in `combine_analysis`:
        // =========================================================================
        let mut base_sub = make_good_variant("-12", "ACGTACGTACGTN", "A", 0.20);
        base_sub.var_type = "Deletion".to_string();
        base_sub.pos_coverage = 3;
        base_sub.total_pos_cov = 30;
        base_sub.mean_position = 40.0;
        base_sub.mean_quality = 38.0;
        base_sub.mean_mapping_quality = 60.0;
        base_sub.nm = 4.0;

        let neg_mean_pipe = |_r: &Region,
                             _sp: &mut rustc_hash::FxHashSet<String>,
                             _mrl: &mut i32,
                             _p: i32|
         -> Result<Option<Vars>, VardictError> {
            let mut pv = Vars::new();
            let mut comb = base_sub.clone();
            comb.pos_coverage = 5; // pcv = 2 >= min_reads(2)
            comb.total_pos_cov = 60;
            // ccv * comb < bcv * base -> negative subtracted means!
            comb.mean_position = 10.0; // (50 - 120) / 2 = -35.0
            comb.mean_quality = 15.0; // (75 - 114) / 2 = -19.5
            comb.mean_mapping_quality = 20.0; // (100 - 180) / 2 = -40.0
            comb.nm = 1.0; // (5 - 12) / 2 = -3.5
            pv.variants.push(comb);
            Ok(Some(pv))
        };
        let mut sp_cow = std::borrow::Cow::Borrowed(&splice);
        let mut mrl = 100;
        match combine_analysis(
            &base_cfg,
            &neg_mean_pipe,
            &base_sub,
            "chr1",
            150,
            &mut sp_cow,
            &mut mrl,
        ) {
            CombineVerdict::Germline(v2) => {
                assert!(v2.mean_position < 0.0);
                assert!(v2.mean_quality < 0.0);
                assert!(v2.mean_mapping_quality < 0.0);
                assert!(v2.nm < 0.0);
            }
            _ => panic!("expected Germline under default parity"),
        }

        let mut nonneg_cfg = base_cfg.clone();
        nonneg_cfg.compat.nonnegative_subtracted_means = true;
        match combine_analysis(
            &nonneg_cfg,
            &neg_mean_pipe,
            &base_sub,
            "chr1",
            150,
            &mut sp_cow,
            &mut mrl,
        ) {
            CombineVerdict::Germline(v2) => {
                assert_eq!(v2.mean_position.to_bits(), 0.0_f64.to_bits());
                assert_eq!(v2.mean_quality.to_bits(), 0.0_f64.to_bits());
                assert_eq!(v2.mean_mapping_quality.to_bits(), 0.0_f64.to_bits());
                assert_eq!(v2.nm.to_bits(), 0.0_f64.to_bits());
            }
            _ => panic!("expected Germline with non-negative means"),
        }

        // =========================================================================
        // 3. Switch 26 (`sanitize_iupac_alt_alleles`) `entry_passes` `REF == ALT` LOH & second-variant fallback:
        // =========================================================================
        let make_iupac_loh_maps = || {
            let mut b1 = JavaHashMap::new();
            let mut b2 = JavaHashMap::new();

            // Pos 160: tumor has ONLY a sanitized `REF == ALT` candidate (`"A" -> "A"`, `is_good_var == true`),
            // normal has `StrongLOH` `"A" -> "G"`.
            let mut t_160 = Vars::new();
            let mut eq_160 = make_good_variant("A", "A", "A", 1.0);
            eq_160.start_pos = 160;
            eq_160.end_pos = 160;
            eq_160.total_pos_cov = 90;
            eq_160.genotype = Some("A/A".to_string());
            t_160.variants.push(eq_160);
            b1.insert(160, t_160);

            let mut n_160 = Vars::new();
            let mut loh_160 = make_good_variant("G", "A", "G", 0.45);
            loh_160.start_pos = 160;
            loh_160.end_pos = 160;
            n_160.variants.push(loh_160);
            b2.insert(160, n_160);

            // Pos 170: tumor has `[failing "A" -> "A", passing "A" -> "T"]`, normal has pure reference.
            // Under default parity, failing `"A" -> "A"` at index 0 fails `entry_passes` and drops `"A" -> "T"`;
            // even with `somatic_continue_after_bad_var: false`, `sanitize_iupac_alt_alleles: true` skips `"A" -> "A"`
            // upfront so `"A" -> "T"` is called as `StrongSomatic`!
            let mut t_170 = Vars::new();
            let mut bad_eq_170 = make_good_variant("A", "A", "A", 0.001);
            bad_eq_170.start_pos = 170;
            bad_eq_170.end_pos = 170;
            t_170.variants.push(bad_eq_170);
            let mut good_t_170 = make_good_variant("T", "A", "T", 0.40);
            good_t_170.start_pos = 170;
            good_t_170.end_pos = 170;
            t_170.variants.push(good_t_170);
            b1.insert(170, t_170);

            let mut n_170 = Vars::new();
            let mut ref_n_170 = Variant::new();
            ref_n_170.total_pos_cov = 80;
            ref_n_170.ref_fwd_cov = 40;
            ref_n_170.ref_rev_cov = 40;
            n_170.ref_variant = Some(ref_n_170);
            b2.insert(170, n_170);

            (b1, b2)
        };

        let (b1_eq_vj, b2_eq_vj) = make_iupac_loh_maps();
        let eq_vj_out =
            somatic_post_process_at(&base_cfg, &region, &b1_eq_vj, &b2_eq_vj, &splice, None, 100);
        assert!(
            eq_vj_out.is_empty(),
            "default parity drops StrongLOH at 160 and StrongSomatic at 170 behind REF==ALT first candidate"
        );

        let mut iso_iupac_cfg = base_cfg.clone();
        iso_iupac_cfg.compat.sanitize_iupac_alt_alleles = true;
        let (b1_eq_on, b2_eq_on) = make_iupac_loh_maps();
        let eq_on_at = somatic_post_process_at(
            &iso_iupac_cfg,
            &region,
            &b1_eq_on,
            &b2_eq_on,
            &splice,
            None,
            100,
        );
        let eq_on_owned = somatic_post_process_owned(
            &iso_iupac_cfg,
            &region,
            b1_eq_on,
            b2_eq_on,
            &splice,
            None,
            100,
        );
        assert_eq!(eq_on_at.len(), 2);
        assert_eq!(eq_on_owned.len(), 2);
        assert_eq!(eq_on_at[0].variant1.start_pos, 160);
        assert_eq!(eq_on_at[0].variant1.var_allele, "G");
        assert_eq!(eq_on_at[0].status, STRONG_LOH);
        assert_eq!(eq_on_at[1].variant1.start_pos, 170);
        assert_eq!(eq_on_at[1].variant1.var_allele, "T");
        assert_eq!(eq_on_at[1].status, STRONG_SOMATIC);

        // =========================================================================
        // 4. Switch 25 (`reconcile_rd_vd_dp`, `AstraZeneca-NGS/VarDict#168`, `AstraZeneca-NGS/VarDictJava#323`)
        //    isolated (`reconcile_rd_vd_dp: true, reconcile_vd_dp: false`) across all 4 placeholder paths:
        // =========================================================================
        let mut rd_vd_cfg = base_cfg.clone();
        rd_vd_cfg.compat.reconcile_rd_vd_dp = true;
        rd_vd_cfg.compat.reconcile_vd_dp = false;

        let make_placeholder_maps = || {
            let mut b1 = JavaHashMap::new();
            let mut b2 = JavaHashMap::new();

            // (i) `:619` `build_var_for_print_from_v1` (`StrongLOH` via `!entry_passes`):
            //     `v1` first has `total_pos_cov = 5`, `v1.ref_variant` has `fwd = 12, rev = 14` (`RD = 26 > 5`).
            let mut v1_180 = Vars::new();
            let mut bad_180 = make_good_variant("C", "A", "C", 0.001);
            bad_180.start_pos = 180;
            bad_180.end_pos = 180;
            bad_180.total_pos_cov = 5;
            v1_180.variants.push(bad_180);
            let mut r1_180 = Variant::new();
            r1_180.description = "A".to_string();
            r1_180.fwd = 12;
            r1_180.rev = 14;
            v1_180.ref_variant = Some(r1_180);
            b1.insert(180, v1_180);
            let mut v2_180 = Vars::new();
            let mut loh_180 = make_good_variant("G", "A", "G", 0.45);
            loh_180.start_pos = 180;
            loh_180.end_pos = 180;
            v2_180.variants.push(loh_180);
            b2.insert(180, v2_180);

            // (ii) `:869` (owned `v2.ref_variant.take()`) & `:881` (borrowed `build_var_for_print_from_v2`):
            //      `v2.ref_variant` has `ref_fwd_cov = 15, ref_rev_cov = 16, pos_coverage = 4, total_pos_cov = 10 < 35`.
            let mut v1_185 = Vars::new();
            let mut som_185 = make_good_variant("T", "A", "T", 0.35);
            som_185.start_pos = 185;
            som_185.end_pos = 185;
            v1_185.variants.push(som_185);
            b1.insert(185, v1_185);
            let mut v2_185 = Vars::new();
            let mut r2_185 = Variant::new();
            r2_185.ref_fwd_cov = 15;
            r2_185.ref_rev_cov = 16;
            r2_185.pos_coverage = 4;
            r2_185.total_pos_cov = 10;
            v2_185.ref_variant = Some(r2_185);
            b2.insert(185, v2_185);

            // (iii) `:881` when `v2.variants` is non-empty (`v2r` has `ref_fwd_cov = 9, ref_rev_cov = 11, total_pos_cov = 8 < 20`):
            let mut v1_190 = Vars::new();
            let mut som_190 = make_good_variant("G", "A", "G", 0.35);
            som_190.start_pos = 190;
            som_190.end_pos = 190;
            v1_190.variants.push(som_190);
            b1.insert(190, v1_190);
            let mut v2_190 = Vars::new();
            let mut other_v2 = make_good_variant("C", "A", "C", 0.001);
            other_v2.start_pos = 190;
            other_v2.end_pos = 190;
            other_v2.ref_fwd_cov = 9;
            other_v2.ref_rev_cov = 11;
            other_v2.total_pos_cov = 8;
            v2_190.variants.push(other_v2);
            b2.insert(190, v2_190);

            // (iv) `:1043` (`print_variations_from_second_sample` `StrongLOH` `v1_ref`):
            //      `v1.ref_variant` has `ref_fwd_cov = 10, ref_rev_cov = 12, pos_coverage = 3, total_pos_cov = 7 < 25`.
            let mut v1_195 = Vars::new();
            let mut r1_195 = Variant::new();
            r1_195.ref_fwd_cov = 10;
            r1_195.ref_rev_cov = 12;
            r1_195.pos_coverage = 3;
            r1_195.total_pos_cov = 7;
            v1_195.ref_variant = Some(r1_195);
            b1.insert(195, v1_195);
            let mut v2_195 = Vars::new();
            let mut loh_195 = make_good_variant("T", "C", "T", 0.45);
            loh_195.start_pos = 195;
            loh_195.end_pos = 195;
            v2_195.variants.push(loh_195);
            b2.insert(195, v2_195);

            (b1, b2)
        };

        let (p1_at, p2_at) = make_placeholder_maps();
        let dp_at =
            somatic_post_process_at(&rd_vd_cfg, &region, &p1_at, &p2_at, &splice, None, 100);
        let (p1_ow, p2_ow) = make_placeholder_maps();
        let dp_ow =
            somatic_post_process_owned(&rd_vd_cfg, &region, p1_ow, p2_ow, &splice, None, 100);
        assert_eq!(dp_at.len(), 4);
        assert_eq!(dp_ow.len(), 4);
        assert_eq!(dp_at[0].variant1.total_pos_cov, 26);
        assert_eq!(dp_ow[0].variant1.total_pos_cov, 26);
        assert_eq!(
            dp_at[1].variant2.as_ref().map(|v| v.total_pos_cov),
            Some(35)
        );
        assert_eq!(
            dp_ow[1].variant2.as_ref().map(|v| v.total_pos_cov),
            Some(35)
        );
        assert_eq!(
            dp_at[2].variant2.as_ref().map(|v| v.total_pos_cov),
            Some(20)
        );
        assert_eq!(
            dp_ow[2].variant2.as_ref().map(|v| v.total_pos_cov),
            Some(20)
        );
        assert_eq!(dp_at[3].variant1.total_pos_cov, 25);
        assert_eq!(dp_ow[3].variant1.total_pos_cov, 25);
    }

    #[test]
    fn wave5_somatic_combine_and_is_noise_reconcile_strand_and_hq_sums() {
        let region = test_region();
        let splice = rustc_hash::FxHashSet::default();

        // 1. `combine_analysis` where `comb.fwd < v1.fwd` (`3 < 4`) and `comb.hicnt - v1.hicnt > comb_pc - base_pc` (`7 - 1 = 6 > 4`)
        let mut bam1 = crate::javamap::JavaHashMap::new();
        let mut v1_vars = Vars::new();
        let mut v1_del = make_good_variant("-12AAAAAAAAAAAA", "AAAAAAAAAAAAA", "A", 0.20);
        v1_del.start_pos = 140;
        v1_del.end_pos = 152;
        v1_del.pos_coverage = 4; // < min_reads (2) + 3 = 5 -> triggers combine_analysis!
        v1_del.fwd = 4;
        v1_del.rev = 0;
        v1_del.hicnt = 2;
        v1_del.total_pos_cov = 20;
        v1_vars.variants.push(v1_del);
        bam1.insert(140, v1_vars);

        // 2. `is_noise` on normal sample (`mean_quality = 3.0 < 4.5, pos_coverage = 2, hicnt = 2`)
        let mut v1_160 = Vars::new();
        let mut snv_t = make_good_variant("G", "A", "G", 0.25);
        snv_t.start_pos = 160;
        snv_t.end_pos = 160;
        snv_t.fwd = 5;
        snv_t.rev = 5;
        snv_t.pos_coverage = 10;
        snv_t.hicnt = 10;
        v1_160.variants.push(snv_t);
        bam1.insert(160, v1_160);

        let mut bam2 = crate::javamap::JavaHashMap::new();
        bam2.insert(140, Vars::new());
        let mut v2_160 = Vars::new();
        let mut snv_n = make_good_variant("G", "A", "G", 0.02);
        snv_n.start_pos = 160;
        snv_n.end_pos = 160;
        snv_n.pos_coverage = 2;
        snv_n.fwd = 1;
        snv_n.rev = 1;
        snv_n.hicnt = 2;
        snv_n.mean_quality = 3.0;
        snv_n.qstd = false;
        v2_160
            .var_desc_to_variant
            .insert("G".to_string(), snv_n.clone());
        v2_160.variants.push(snv_n);
        bam2.insert(160, v2_160);

        let pipe = |_reg: &Region,
                    _sp: &mut rustc_hash::FxHashSet<String>,
                    _rl: &mut i32,
                    pos: i32|
         -> Result<Option<Vars>, VardictError> {
            if pos != 140 {
                return Ok(None);
            }
            let mut out = Vars::new();
            let mut cv = make_good_variant("-12AAAAAAAAAAAA", "AAAAAAAAAAAAA", "A", 0.20);
            cv.pos_coverage = 8; // comb_pc - base_pc = 4 >= min_reads (2)
            cv.fwd = 3; // 3 - 4 -> 0 before reconciliation!
            cv.rev = 5; // 5 - 0 -> 5 (> var2.pos_coverage = 4!)
            cv.hicnt = 8; // 8 - 2 = 6 (> var2.pos_coverage = 4!)
            cv.hicov = 40;
            cv.total_pos_cov = 40;
            out.var_desc_to_variant
                .insert(cv.description.clone(), cv.clone());
            out.variants.push(cv);
            Ok(Some(out))
        };

        let vj_cfg = test_config();
        let vj_rows =
            somatic_post_process_at(&vj_cfg, &region, &bam1, &bam2, &splice, Some(&pipe), 100);
        assert_eq!(vj_rows.len(), 2);
        let vj_comb_v2 = vj_rows
            .iter()
            .find(|r| r.variant1.start_pos == 140)
            .and_then(|r| r.variant2.as_ref())
            .expect("comb v2");
        assert_eq!(
            (vj_comb_v2.pos_coverage, vj_comb_v2.fwd, vj_comb_v2.rev),
            (4, 0, 5)
        );
        let vj_noise_v2 = vj_rows
            .iter()
            .find(|r| r.variant1.start_pos == 160)
            .and_then(|r| r.variant2.as_ref())
            .expect("noise v2");
        assert_eq!((vj_noise_v2.pos_coverage, vj_noise_v2.hicnt), (0, 2));

        let mut off_cfg = test_config();
        off_cfg.compat.reconcile_vd_dp = true;
        off_cfg.compat.reconcile_strand_and_hq_sums = true;
        let off_rows =
            somatic_post_process_at(&off_cfg, &region, &bam1, &bam2, &splice, Some(&pipe), 100);
        assert_eq!(off_rows.len(), 2);
        let off_comb_v2 = off_rows
            .iter()
            .find(|r| r.variant1.start_pos == 140)
            .and_then(|r| r.variant2.as_ref())
            .expect("off comb v2");
        assert_eq!(off_comb_v2.pos_coverage, 4);
        assert_eq!(off_comb_v2.fwd + off_comb_v2.rev, 4);
        assert_eq!(off_comb_v2.hicnt, 4);
        let off_noise_v2 = off_rows
            .iter()
            .find(|r| r.variant1.start_pos == 160)
            .and_then(|r| r.variant2.as_ref())
            .expect("off noise v2");
        assert_eq!((off_noise_v2.pos_coverage, off_noise_v2.hicnt), (0, 0));
    }

    #[test]
    fn test_wave6_switch36_somatic_reconcile_split_alleles_and_switch35_38() {
        let splice = rustc_hash::FxHashSet::default();
        let region = test_region(); // chr1:100-200

        // Case A: Same pileup key (pos=104): Tumor has complex "#..." normalizing to (103, "TAAG", "T")
        // (VD=12, AF=0.30) while Normal has simple deletion "-3" at (103, "TAAG", "T") (VD=15, AF=0.45).
        let build_same_key_pair = || {
            let mut bam1 = crate::javamap::JavaHashMap::new();
            let mut v1 = Vars::new();
            let mut t = make_good_variant("-4#A^G", "AGAGA", "GA", 0.30);
            t.start_pos = 105;
            t.end_pos = 109;
            t.pos_coverage = 12;
            t.hicnt = 12;
            t.total_pos_cov = 40;
            t.left_seq = "GGGGGGTA".to_string(); // 103='T', 104='A'
            t.right_seq = "GAAG".to_string();
            v1.variants.push(t);
            bam1.insert(104, v1);

            let mut bam2 = crate::javamap::JavaHashMap::new();
            let mut v2 = Vars::new();
            let mut n = make_good_variant("-3", "TAAG", "T", 0.45);
            n.start_pos = 103;
            n.end_pos = 106;
            n.pos_coverage = 15;
            n.hicnt = 15;
            n.total_pos_cov = 33;
            n.left_seq = "GGGGGG".to_string();
            n.right_seq = "AGAGAAG".to_string();
            v2.variants.push(n);
            bam2.insert(104, v2);
            (bam1, bam2)
        };

        // Without Switch 36 (Switch 35 + continue_after_bad active, Switch 36 false):
        let mut cfg_no_sw36 = test_config();
        cfg_no_sw36.compat.canonical_vcf_complex_left_align = true;
        cfg_no_sw36.compat.recompute_vartype_after_adj_complex = true;
        cfg_no_sw36.compat.somatic_continue_after_bad_var = true;
        cfg_no_sw36.compat.somatic_reconcile_split_alleles = false;

        let (bam1_a, bam2_a) = build_same_key_pair();
        let rows_no_sw36 =
            somatic_post_process_at(&cfg_no_sw36, &region, &bam1_a, &bam2_a, &splice, None, 100);
        assert_eq!(
            rows_no_sw36.len(),
            2,
            "without Switch 36, split descriptions emit colliding StrongSomatic + StrongLOH"
        );
        assert_eq!(rows_no_sw36[0].status, "StrongSomatic");
        assert_eq!(rows_no_sw36[0].variant1.start_pos, 103);
        assert_eq!(rows_no_sw36[0].variant1.ref_allele, "TAAG");
        assert_eq!(rows_no_sw36[0].variant1.var_allele, "T");
        assert_eq!(
            rows_no_sw36[0]
                .variant2
                .as_ref()
                .map_or(0, |v| v.pos_coverage),
            0
        );
        assert_eq!(rows_no_sw36[1].status, "StrongLOH");
        assert_eq!(rows_no_sw36[1].variant1.pos_coverage, 0);

        // With Switch 36 (`somatic_reconcile_split_alleles = true`):
        let mut cfg_sw36 = cfg_no_sw36.clone();
        cfg_sw36.compat.somatic_reconcile_split_alleles = true;
        let rows_sw36 =
            somatic_post_process_at(&cfg_sw36, &region, &bam1_a, &bam2_a, &splice, None, 100);
        assert_eq!(rows_sw36.len(), 1, "Switch 36 must reconcile into 1 row");
        assert_eq!(rows_sw36[0].status, "Germline");
        assert_eq!(rows_sw36[0].variant1.start_pos, 103);
        assert_eq!(rows_sw36[0].variant1.ref_allele, "TAAG");
        assert_eq!(rows_sw36[0].variant1.var_allele, "T");
        assert_eq!(rows_sw36[0].variant1.pos_coverage, 12);
        assert_eq!(
            rows_sw36[0]
                .variant2
                .as_ref()
                .expect("normal matched")
                .pos_coverage,
            15
        );

        // Case B: Split pileup keys (Normal "-3" at key 104, Tumor "#..." at key 105 normalizing to 103):
        let mut bam1_b = crate::javamap::JavaHashMap::new();
        let mut ref_only_1 = Vars::new();
        let mut rv1 = Variant::new();
        rv1.total_pos_cov = 40;
        rv1.ref_fwd_cov = 20;
        rv1.ref_rev_cov = 20;
        ref_only_1.ref_variant = Some(rv1);
        bam1_b.insert(104, ref_only_1);
        bam1_b.insert(105, bam1_a.get(&104).unwrap().clone());

        let mut bam2_b = crate::javamap::JavaHashMap::new();
        bam2_b.insert(104, bam2_a.get(&104).unwrap().clone());
        let mut ref_only_2 = Vars::new();
        let mut rv2 = Variant::new();
        rv2.total_pos_cov = 33;
        rv2.ref_fwd_cov = 17;
        rv2.ref_rev_cov = 16;
        ref_only_2.ref_variant = Some(rv2);
        bam2_b.insert(105, ref_only_2);

        let rows_split_keys_off =
            somatic_post_process_at(&cfg_no_sw36, &region, &bam1_b, &bam2_b, &splice, None, 100);
        assert_eq!(rows_split_keys_off.len(), 2);
        let rows_split_keys_on =
            somatic_post_process_at(&cfg_sw36, &region, &bam1_b, &bam2_b, &splice, None, 100);
        assert_eq!(rows_split_keys_on.len(), 1);
        assert_eq!(rows_split_keys_on[0].status, "Germline");
        assert_eq!(rows_split_keys_on[0].variant1.pos_coverage, 12);
        assert_eq!(
            rows_split_keys_on[0]
                .variant2
                .as_ref()
                .unwrap()
                .pos_coverage,
            15
        );

        // Case C: Switch 38 in somatic postprocess clamps shift3 = 0 on both variant1 and variant2 after adj_complex trims CA->CG:
        let mut bam1_c = crate::javamap::JavaHashMap::new();
        let mut vc1 = Vars::new();
        let mut tc = make_good_variant("C&G", "CA", "CG", 0.35);
        tc.start_pos = 120;
        tc.end_pos = 121;
        tc.shift3 = 2;
        vc1.variants.push(tc.clone());
        bam1_c.insert(120, vc1);
        let mut bam2_c = crate::javamap::JavaHashMap::new();
        let mut vc2 = Vars::new();
        vc2.variants.push(tc);
        bam2_c.insert(120, vc2);

        let mut cfg_s38 = test_config();
        cfg_s38.compat.indel_only_shift3 = true;
        let rows_s38 =
            somatic_post_process_at(&cfg_s38, &region, &bam1_c, &bam2_c, &splice, None, 100);
        assert_eq!(rows_s38.len(), 1);
        assert_eq!(rows_s38[0].variant1.shift3, 0);
        assert_eq!(rows_s38[0].variant2.as_ref().unwrap().shift3, 0);

        // Case D: Ruling 3 single-sample somatic branches (`SampleSpecific` & `Deletion`) deduplicate post-norm collisions:
        let mut ss_bam1 = crate::javamap::JavaHashMap::new();
        let mut s100 = Vars::new();
        let mut sv100 = make_good_variant("-2", "CAT", "C", 0.40);
        sv100.start_pos = 100;
        sv100.end_pos = 102;
        sv100.pos_coverage = 8;
        sv100.left_seq = "GGGGGG".to_string();
        s100.variants.push(sv100);
        ss_bam1.insert(100, s100);
        let mut s102 = Vars::new();
        let mut sv102 = make_good_variant("-2", "TAT", "T", 0.45);
        sv102.start_pos = 102;
        sv102.end_pos = 104;
        sv102.pos_coverage = 3;
        sv102.left_seq = "GGGGGGCA".to_string();
        s102.variants.push(sv102);
        ss_bam1.insert(102, s102);

        let empty_bam = crate::javamap::JavaHashMap::new();
        let ss_rows =
            somatic_post_process_at(&cfg_sw36, &region, &ss_bam1, &empty_bam, &splice, None, 100);
        assert_eq!(ss_rows.len(), 1);
        assert_eq!(ss_rows[0].status, "SampleSpecific");
        assert_eq!(ss_rows[0].variant1.start_pos, 100);
        assert_eq!(ss_rows[0].variant1.pos_coverage, 8);

        let del_rows =
            somatic_post_process_at(&cfg_sw36, &region, &empty_bam, &ss_bam1, &splice, None, 100);
        assert_eq!(del_rows.len(), 1);
        assert_eq!(del_rows[0].status, "Deletion");
        assert_eq!(del_rows[0].variant1.start_pos, 100);
        assert_eq!(del_rows[0].variant2.as_ref().unwrap().pos_coverage, 8);

        // -3 (`three_prime`) and CRISPR (`crispr_cutting_site`) must bypass somatic Ruling 3 dedup:
        let mut ss_same_trimmed = crate::javamap::JavaHashMap::new();
        let mut st100 = Vars::new();
        let mut stv100 = make_good_variant("-2", "CAT", "C", 0.40);
        stv100.start_pos = 100;
        stv100.end_pos = 102;
        stv100.pos_coverage = 8;
        st100.variants.push(stv100);
        ss_same_trimmed.insert(100, st100);
        let mut st101 = Vars::new();
        let mut stv101 = make_good_variant("-2#G", "CATG", "CG", 0.35);
        stv101.start_pos = 100;
        stv101.end_pos = 103;
        stv101.pos_coverage = 3;
        st101.variants.push(stv101);
        ss_same_trimmed.insert(101, st101);

        let mut cfg_no_sw36_3p = cfg_no_sw36.clone();
        cfg_no_sw36_3p.three_prime = true;
        assert_eq!(
            somatic_post_process_at(
                &cfg_no_sw36_3p,
                &region,
                &ss_same_trimmed,
                &empty_bam,
                &splice,
                None,
                100
            )
            .len(),
            2,
            "-3 must bypass somatic Ruling 3 dedup"
        );
        let mut cfg_no_sw36_crispr = cfg_no_sw36.clone();
        cfg_no_sw36_crispr.crispr_cutting_site = Some(108);
        assert_eq!(
            somatic_post_process_at(
                &cfg_no_sw36_crispr,
                &region,
                &ss_same_trimmed,
                &empty_bam,
                &splice,
                None,
                100
            )
            .len(),
            2,
            "CRISPR mode must bypass somatic Ruling 3 dedup"
        );

        // Case E: Paired `Germline (T=8, N=15)` at key 104 + split `StrongSomatic (T=10, N=0)` at key 105:
        // - With Switch 36 = false: `Germline` MUST NOT be overwritten by `StrongSomatic` (both rows preserved).
        // - With Switch 36 = true: reconciles into a single `Germline (T=10, N=15)` row.
        let mut bam1_e = crate::javamap::JavaHashMap::new();
        let mut v1_e104 = Vars::new();
        let mut t_e104 = make_good_variant("-3", "TAAG", "T", 0.25);
        t_e104.start_pos = 103;
        t_e104.end_pos = 106;
        t_e104.pos_coverage = 8;
        t_e104.hicnt = 8;
        t_e104.total_pos_cov = 32;
        t_e104.left_seq = "GGGGGG".to_string();
        t_e104.right_seq = "AGAGAAG".to_string();
        v1_e104.variants.push(t_e104);
        bam1_e.insert(104, v1_e104);

        let mut v1_e105 = Vars::new();
        let mut t_e105 = make_good_variant("-4#A^G", "AGAGA", "GA", 0.30);
        t_e105.start_pos = 105;
        t_e105.end_pos = 109;
        t_e105.pos_coverage = 10;
        t_e105.hicnt = 10;
        t_e105.total_pos_cov = 33;
        t_e105.left_seq = "GGGGGGTA".to_string();
        t_e105.right_seq = "GAAG".to_string();
        v1_e105.variants.push(t_e105);
        bam1_e.insert(105, v1_e105);

        let mut bam2_e = crate::javamap::JavaHashMap::new();
        bam2_e.insert(104, bam2_a.get(&104).unwrap().clone()); // Normal "-3" VD=15
        let mut ref_only_e2 = Vars::new();
        let mut rve2 = Variant::new();
        rve2.total_pos_cov = 33;
        rve2.ref_fwd_cov = 17;
        rve2.ref_rev_cov = 16;
        ref_only_e2.ref_variant = Some(rve2);
        bam2_e.insert(105, ref_only_e2);

        let rows_e_off =
            somatic_post_process_at(&cfg_no_sw36, &region, &bam1_e, &bam2_e, &splice, None, 100);
        assert_eq!(
            rows_e_off.len(),
            2,
            "when Switch 36 is off, StrongSomatic (N=0) must never overwrite Germline (N=15)"
        );
        assert_eq!(rows_e_off[0].status, "Germline");
        assert_eq!(rows_e_off[0].variant1.pos_coverage, 8);
        assert_eq!(
            rows_e_off[0].variant2.as_ref().unwrap().pos_coverage,
            15,
            "Normal's 15 reads must be preserved on Germline row"
        );
        assert_eq!(rows_e_off[1].status, "StrongSomatic");
        assert_eq!(rows_e_off[1].variant1.pos_coverage, 10);

        let rows_e_on =
            somatic_post_process_at(&cfg_sw36, &region, &bam1_e, &bam2_e, &splice, None, 100);
        assert_eq!(
            rows_e_on.len(),
            1,
            "Switch 36 must reconcile Germline + split StrongSomatic into 1 row"
        );
        assert_eq!(rows_e_on[0].status, "Germline");
        assert_eq!(rows_e_on[0].variant1.pos_coverage, 10);
        assert_eq!(rows_e_on[0].variant2.as_ref().unwrap().pos_coverage, 15);

        // Case F: Paired `Germline (T=12, N=9)` at key 104 + split `StrongLOH (T=0, N=15)` at key 105:
        // - With Switch 36 = true: reconciles into a single `Germline (T=12, N=15)` row with zero shadow `StrongLOH`.
        let mut bam1_f = crate::javamap::JavaHashMap::new();
        let mut v1_f104 = Vars::new();
        let mut t_f104 = make_good_variant("-3", "TAAG", "T", 0.35);
        t_f104.start_pos = 103;
        t_f104.end_pos = 106;
        t_f104.pos_coverage = 12;
        t_f104.hicnt = 12;
        t_f104.total_pos_cov = 34;
        t_f104.left_seq = "GGGGGG".to_string();
        t_f104.right_seq = "AGAGAAG".to_string();
        v1_f104.variants.push(t_f104);
        bam1_f.insert(104, v1_f104);
        let mut ref_only_f1 = Vars::new();
        let mut rvf1 = Variant::new();
        rvf1.total_pos_cov = 34;
        rvf1.ref_fwd_cov = 17;
        rvf1.ref_rev_cov = 17;
        ref_only_f1.ref_variant = Some(rvf1);
        bam1_f.insert(105, ref_only_f1);

        let mut bam2_f = crate::javamap::JavaHashMap::new();
        let mut v2_f104 = Vars::new();
        let mut n_f104 = make_good_variant("-3", "TAAG", "T", 0.30);
        n_f104.start_pos = 103;
        n_f104.end_pos = 106;
        n_f104.pos_coverage = 9;
        n_f104.hicnt = 9;
        n_f104.total_pos_cov = 30;
        n_f104.left_seq = "GGGGGG".to_string();
        n_f104.right_seq = "AGAGAAG".to_string();
        v2_f104.variants.push(n_f104);
        bam2_f.insert(104, v2_f104);

        let mut v2_f105 = Vars::new();
        let mut n_f105 = make_good_variant("-4#A^G", "AGAGA", "GA", 0.45);
        n_f105.start_pos = 105;
        n_f105.end_pos = 109;
        n_f105.pos_coverage = 15;
        n_f105.hicnt = 15;
        n_f105.total_pos_cov = 33;
        n_f105.left_seq = "GGGGGGTA".to_string();
        n_f105.right_seq = "GAAG".to_string();
        v2_f105.variants.push(n_f105);
        bam2_f.insert(105, v2_f105);

        let rows_f_on =
            somatic_post_process_at(&cfg_sw36, &region, &bam1_f, &bam2_f, &splice, None, 100);
        assert_eq!(
            rows_f_on.len(),
            1,
            "Switch 36 must reconcile Germline + split StrongLOH into 1 row"
        );
        assert_eq!(rows_f_on[0].status, "Germline");
        assert_eq!(rows_f_on[0].variant1.pos_coverage, 12);
        assert_eq!(rows_f_on[0].variant2.as_ref().unwrap().pos_coverage, 15);
        assert!(rows_f_on[0].end_is_variant2);

        // Case G: `CombineVerdict::Germline` (`end_is_variant2 == false`, subtracted `variant2.ref_allele == ""`,
        // `variant2.msi == 0.0`) colliding with a split `StrongSomatic` shadow row:
        // - Subcase G1 (`t_idx == n_idx`): lower-scoring split `StrongSomatic` (`T=2, N=0`) at key 105
        //   collides with `CombineVerdict::Germline` (`T=4, N=9`, `variant1.msi = 13.0`) at key 104 ->
        //   preserves `end_is_variant2 == false`, `status == "Germline"`, and `variant1.msi == 13.0`.
        // - Subcase G2 (`t_idx != n_idx`): higher-scoring split `StrongSomatic` (`T=10, N=0`) at key 105
        //   collides with `CombineVerdict::Germline` (`T=4, N=9, N_AF=0.45`) at key 104 ->
        //   preserves `end_is_variant2 == false` and classifies `status == "Germline"` (or `"LikelyLOH"`
        //   when `v1.frequency > 1.0 - config.lofreq`), NEVER `"AFDiff"`.
        let combine_pipe = |_reg: &Region,
                            _sp: &mut rustc_hash::FxHashSet<String>,
                            _max_rl: &mut i32,
                            target_pos: i32|
         -> Result<Option<Vars>, crate::types::VardictError> {
            if target_pos != 104 {
                return Ok(None);
            }
            let mut cv = Vars::new();
            let mut comb_v = make_good_variant("-12", "TAAG", "T", 13.0 / 34.0);
            comb_v.start_pos = 103;
            comb_v.end_pos = 106;
            comb_v.pos_coverage = 13; // 4 (tumor) + 9 (normal)
            comb_v.hicnt = 13;
            comb_v.fwd = 7;
            comb_v.rev = 6;
            comb_v.total_pos_cov = 34; // 14 (tumor) + 20 (normal) -> subtracted normal DP=20, VD=9, AF=0.45
            cv.variants.push(comb_v);
            Ok(Some(cv))
        };

        let build_combine_collision = |t105_cov: i32, t105_af: f64| {
            let mut bam1_g = crate::javamap::JavaHashMap::new();
            let mut v1_g104 = Vars::new();
            // Triggers combine_analysis: minus_num_num ("-12") and pos_coverage (4) < min_reads (2) + 3
            let mut t_g104 = make_good_variant("-12", "TAAG", "T", 4.0 / 14.0);
            t_g104.start_pos = 103;
            t_g104.end_pos = 106;
            t_g104.pos_coverage = 4;
            t_g104.hicnt = 4;
            t_g104.fwd = 2;
            t_g104.rev = 2;
            t_g104.total_pos_cov = 14;
            t_g104.msi = 13.0;
            t_g104.msint = 1;
            t_g104.shift3 = 5;
            t_g104.left_seq = "GGGGGG".to_string();
            t_g104.right_seq = "AGAGAAG".to_string();
            v1_g104.variants.push(t_g104);
            bam1_g.insert(104, v1_g104);

            let mut v1_g105 = Vars::new();
            // Short complex description ("-4#A^G") or high coverage skips combine_analysis -> StrongSomatic (N=0)
            let mut t_g105 = make_good_variant("-4#A^G", "AGAGA", "GA", t105_af);
            t_g105.start_pos = 105;
            t_g105.end_pos = 109;
            t_g105.pos_coverage = t105_cov;
            t_g105.hicnt = t105_cov;
            t_g105.total_pos_cov = 20;
            t_g105.msi = 13.0;
            t_g105.msint = 1;
            t_g105.shift3 = 5;
            t_g105.left_seq = "GGGGGGTA".to_string();
            t_g105.right_seq = "GAAG".to_string();
            v1_g105.variants.push(t_g105);
            bam1_g.insert(105, v1_g105);

            let mut bam2_g = crate::javamap::JavaHashMap::new();
            for pos in [104, 105] {
                let mut ref_only = Vars::new();
                let mut rv = Variant::new();
                rv.total_pos_cov = 20;
                rv.ref_fwd_cov = 10;
                rv.ref_rev_cov = 10;
                ref_only.ref_variant = Some(rv);
                bam2_g.insert(pos, ref_only);
            }
            (bam1_g, bam2_g)
        };

        // G1: t_idx == n_idx (t105_cov = 2 < t104_cov = 4)
        let (bam1_g1, bam2_g1) = build_combine_collision(2, 0.25);
        let rows_g1 = somatic_post_process_at(
            &cfg_sw36,
            &region,
            &bam1_g1,
            &bam2_g1,
            &splice,
            Some(&combine_pipe),
            100,
        );
        assert_eq!(rows_g1.len(), 1);
        assert!(!rows_g1[0].end_is_variant2);
        assert_eq!(rows_g1[0].status, "Germline");
        assert_eq!(rows_g1[0].variant1.pos_coverage, 4);
        assert_eq!(rows_g1[0].variant1.msi, 13.0);
        assert_eq!(rows_g1[0].variant2.as_ref().unwrap().ref_allele, "");
        assert_eq!(rows_g1[0].variant2.as_ref().unwrap().pos_coverage, 9);

        // G2a: t_idx != n_idx with Germline tumor AF (t105_cov = 10 > t104_cov = 4, t105_af = 0.50)
        let (bam1_g2a, bam2_g2a) = build_combine_collision(10, 0.50);
        let rows_g2a = somatic_post_process_at(
            &cfg_sw36,
            &region,
            &bam1_g2a,
            &bam2_g2a,
            &splice,
            Some(&combine_pipe),
            100,
        );
        assert_eq!(rows_g2a.len(), 1);
        assert!(!rows_g2a[0].end_is_variant2);
        assert_eq!(rows_g2a[0].status, "Germline");
        assert_eq!(rows_g2a[0].variant1.pos_coverage, 10);
        assert_eq!(rows_g2a[0].variant1.msi, 13.0);
        assert_eq!(rows_g2a[0].variant2.as_ref().unwrap().ref_allele, "");
        assert_eq!(rows_g2a[0].variant2.as_ref().unwrap().pos_coverage, 9);

        // G2b: t_idx != n_idx with high tumor AF > 1.0 - lofreq (t105_cov = 19, t105_af = 0.98 > 0.95, v2.af = 0.45) -> LikelyLOH
        let (bam1_g2b, bam2_g2b) = build_combine_collision(19, 0.98);
        let rows_g2b = somatic_post_process_at(
            &cfg_sw36,
            &region,
            &bam1_g2b,
            &bam2_g2b,
            &splice,
            Some(&combine_pipe),
            100,
        );
        assert_eq!(rows_g2b.len(), 1);
        assert!(!rows_g2b[0].end_is_variant2);
        assert_eq!(rows_g2b[0].status, "LikelyLOH");
        assert_eq!(rows_g2b[0].variant1.pos_coverage, 19);
        assert_eq!(rows_g2b[0].variant1.msi, 13.0);
        assert_eq!(rows_g2b[0].variant2.as_ref().unwrap().pos_coverage, 9);
    }

    #[test]
    fn test_wave6_switch35_left_align_beyond_max_rl_keeps_combine_analysis_window_on_position() {
        // Low-depth tumor-only `-10` deletion (`minus_num_num_find("-10")`, `pos_coverage = 3 < min_reads + 3`)
        // at pileup `position = 300` (`start_pos = 299..=309`) inside a 250-bp poly-'A' homopolymer
        // (`51..=320` == 'A', preceded by 'C' at `pos = 50`) with `max_read_length = 80`:
        // `Switch 35` rolls `vref` upstream by `249 bp > max_read_length` to `start_pos = 50` (`50..=60`).
        // `combine_analysis` MUST still center `combine_region` on unshifted `[299 - 80 ..= 309 + 80]`
        // (`[219..=389]`) covering `target_pos = 300`, rather than `[1..=140]` which would miss `300`
        // and falsely return `CombineVerdict::Skip`!
        let mut seq = vec![b'G'; 49];
        seq.push(b'C'); // 1-based pos 50 = 'C'
        seq.extend_from_slice(&[b'A'; 270]); // 51..=320 = 'A'
        seq.extend_from_slice(&[b'T'; 80]); // 321..=400 = 'T'

        let mut ref_genome = crate::reference::Reference::new();
        ref_genome
            .loaded_regions
            .push(crate::reference::LoadedRegion {
                chr: "chr1".to_string(),
                sequence_start: 1,
                sequence_end: seq.len() as u32,
            });
        ref_genome.region_sequences.push(seq.clone());
        ref_genome
            .reference_sequences
            .insert("chr1".to_string(), seq.clone());

        let region = Region {
            chr: "chr1".to_string(),
            start: Pos1(1),
            end: Pos1(400),
            gene: "MSI".to_string(),
            amplicon: None,
        };
        let splice = rustc_hash::FxHashSet::default();

        let mut bam1 = crate::javamap::JavaHashMap::new();
        let mut v1_300 = Vars::new();
        let mut t_del10 = make_good_variant("-10", "AAAAAAAAAAA", "A", 0.15);
        t_del10.start_pos = 299;
        t_del10.end_pos = 309;
        t_del10.pos_coverage = 3; // < min_reads (2) + 3 -> triggers combine_analysis
        t_del10.hicnt = 3;
        t_del10.total_pos_cov = 20;
        v1_300.variants.push(t_del10);
        bam1.insert(300, v1_300);

        let mut bam2 = crate::javamap::JavaHashMap::new();
        let mut v2_300 = Vars::new();
        let mut rv2 = Variant::new();
        rv2.total_pos_cov = 25;
        rv2.ref_fwd_cov = 13;
        rv2.ref_rev_cov = 12;
        v2_300.ref_variant = Some(rv2);
        bam2.insert(300, v2_300);

        let mut cfg = test_config();
        cfg.compat.canonical_vcf_complex_left_align = true;

        let seen_windows: std::cell::RefCell<Vec<(u32, u32, i32)>> =
            std::cell::RefCell::new(Vec::new());
        let combine_pipe = |comb_reg: &Region,
                            _sp: &mut rustc_hash::FxHashSet<String>,
                            _max_rl: &mut i32,
                            target_pos: i32|
         -> Result<Option<Vars>, crate::types::VardictError> {
            seen_windows
                .borrow_mut()
                .push((comb_reg.start.0, comb_reg.end.0, target_pos));
            // Simulate real `run_somatic` `pipeline_fn`: only positions inside `comb_reg` are piled up!
            if (target_pos as u32) < comb_reg.start.0 || (target_pos as u32) > comb_reg.end.0 {
                return Ok(None);
            }
            let mut cv = Vars::new();
            let mut comb_v = make_good_variant("-10", "AAAAAAAAAAA", "A", 3.0 / 45.0);
            comb_v.start_pos = 299;
            comb_v.end_pos = 309;
            comb_v.pos_coverage = 3;
            comb_v.hicnt = 3;
            comb_v.total_pos_cov = 45;
            cv.variants.push(comb_v);
            Ok(Some(cv))
        };

        let out = somatic_post_process_owned_with_bounds_and_ref(
            &cfg,
            &region,
            bam1,
            bam2,
            &splice,
            Some(&combine_pipe),
            80,
            None,
            Some((&ref_genome, seq.len() as i32)),
            None,
        );
        assert_eq!(
            *seen_windows.borrow(),
            vec![(219, 389, 300)],
            "combine_analysis window must stay centered on pre-left-aligned [299..=309] +/- 80"
        );
        assert_eq!(
            out.len(),
            1,
            "low-depth somatic MSI -10 deletion must NOT be dropped by shifted combine_analysis window"
        );
        assert_eq!(out[0].status, "StrongSomatic");
        assert_eq!(out[0].variant1.start_pos, 50);
        assert_eq!(out[0].variant1.ref_allele, "CAAAAAAAAAA");
        assert_eq!(out[0].variant1.var_allele, "C");
    }

    #[test]
    fn test_wave6_switch36_preserves_normal_v2_ref_variant_mapq_rejection_as_afdiff() {
        // Tumor has high-confidence `StrongSomatic` `-4^T` -> `(100, "TCAG", "T")` (`VD=14, AF=0.35`)
        // at pileup key `100`, while key `101` has paired `-3` -> `(100, "TCAG", "T")` where Normal
        // carries low-MAPQ multimappers (`mqmean = 1.0`, `AF = 0.20`, `VD = 6`) against a clean
        // `v2.ref_variant` (`mqmean = 60.0`, `hicnt = 24 > min_reads`).
        // Same-position `determinate_type` rejects `v2` via `v2.ref_variant` MQ check -> `AFDiff`;
        // cross-position `Switch 36` reconciliation MUST preserve `v2.ref_variant` and classify the
        // reconciled row as `AFDiff` (never misclassifying multimapper noise as `Germline`)!
        let region = test_region(); // chr1:100-200
        let splice = rustc_hash::FxHashSet::default();

        let mut bam1 = crate::javamap::JavaHashMap::new();
        let mut v1_100 = Vars::new();
        let mut t100 = make_good_variant("-4^T", "TCAG", "T", 0.35);
        t100.start_pos = 100;
        t100.end_pos = 103;
        t100.pos_coverage = 14;
        t100.hicnt = 14;
        t100.total_pos_cov = 40;
        v1_100.variants.push(t100);
        bam1.insert(100, v1_100);

        let mut v1_101 = Vars::new();
        let mut t101 = make_good_variant("-3", "TCAG", "T", 0.20);
        t101.start_pos = 100;
        t101.end_pos = 103;
        t101.pos_coverage = 6;
        t101.hicnt = 6;
        t101.total_pos_cov = 30;
        v1_101.variants.push(t101);
        bam1.insert(101, v1_101);

        let mut bam2 = crate::javamap::JavaHashMap::new();
        let mut v2_100 = Vars::new();
        let mut rv2_100 = Variant::new();
        rv2_100.total_pos_cov = 30;
        rv2_100.ref_fwd_cov = 15;
        rv2_100.ref_rev_cov = 15;
        v2_100.ref_variant = Some(rv2_100);
        bam2.insert(100, v2_100);

        let mut v2_101 = Vars::new();
        let mut rv2_101 = Variant::new();
        rv2_101.total_pos_cov = 30;
        rv2_101.pos_coverage = 24;
        rv2_101.hicnt = 24;
        rv2_101.mean_mapping_quality = 60.0;
        v2_101.ref_variant = Some(rv2_101);
        let mut n101 = make_good_variant("-3", "TCAG", "T", 0.20);
        n101.start_pos = 100;
        n101.end_pos = 103;
        n101.pos_coverage = 6;
        n101.hicnt = 6;
        n101.total_pos_cov = 30;
        n101.mean_mapping_quality = 1.0; // passes out_mapq (0.0) alone, fails v2.ref_variant MQ ratio!
        v2_101.variants.push(n101);
        bam2.insert(101, v2_101);

        let mut cfg = test_config();
        cfg.compat.somatic_reconcile_split_alleles = true;
        let rows = somatic_post_process_at(&cfg, &region, &bam1, &bam2, &splice, None, 100);
        assert_eq!(rows.len(), 1);
        assert_eq!(
            rows[0].status, "AFDiff",
            "Switch 36 must preserve v2.ref_variant MQ rejection (AFDiff, not Germline)"
        );
        assert_eq!(rows[0].variant1.pos_coverage, 14);
        assert_eq!(rows[0].variant2.as_ref().unwrap().pos_coverage, 6);
    }

    #[test]
    fn lane1_f02_f03_f09_f11_s02_somatic_regressions() {
        let region = test_region(); // chr1:100-200
        let splice = rustc_hash::FxHashSet::default();

        // 1. F-02: combine_analysis AF / ADJAF / HIAF sync after DP reconciliation + is_noise zeroes extra_freq/hi_freq
        let mut cfg_off = test_config();
        cfg_off.compat = crate::config::COMPAT_OFF;

        let mut bam1_f02 = crate::javamap::JavaHashMap::new();
        let mut v1_120 = Vars::new();
        let mut t120 = make_good_variant("-12", "ACGTACGTACGTG", "A", 0.10);
        t120.start_pos = 120;
        t120.end_pos = 132;
        t120.pos_coverage = 4; // < min_reads (2) + 3 -> triggers combine_analysis
        t120.hicnt = 4;
        t120.hicov = 35;
        t120.total_pos_cov = 40;
        t120.ref_fwd_cov = 18;
        t120.ref_rev_cov = 18;
        t120.extra_freq = 0.10; // extracnt_t = 4
        t120.hi_freq = 4.0 / 35.0;
        v1_120.variants.push(t120);
        bam1_f02.insert(120, v1_120);

        // Locus 130: SNV where Normal has 1 low-qual noise read with stale extra_freq = 0.25 -> must zero extra_freq & hi_freq!
        let mut v1_130 = Vars::new();
        let mut t130 = make_good_variant("G", "A", "G", 0.40);
        t130.start_pos = 130;
        t130.end_pos = 130;
        t130.pos_coverage = 16;
        t130.hicnt = 16;
        t130.total_pos_cov = 40;
        v1_130.variants.push(t130);
        bam1_f02.insert(130, v1_130);

        let mut bam2_f02 = crate::javamap::JavaHashMap::new();
        let mut v2_120 = Vars::new();
        let mut rv2_120 = Variant::new();
        rv2_120.total_pos_cov = 70;
        rv2_120.ref_fwd_cov = 35;
        rv2_120.ref_rev_cov = 30;
        v2_120.ref_variant = Some(rv2_120);
        bam2_f02.insert(120, v2_120);

        let mut v2_130 = Vars::new();
        let mut n130 = Variant::new();
        n130.description = "G".to_string();
        n130.start_pos = 130;
        n130.end_pos = 130;
        n130.ref_allele = "A".to_string();
        n130.var_allele = "G".to_string();
        n130.pos_coverage = 1;
        n130.fwd = 1;
        n130.total_pos_cov = 40;
        n130.ref_fwd_cov = 20;
        n130.ref_rev_cov = 25; // RD = 45 > 40 - 1 -> reconcile_rd_vd_dp raises DP to 45!
        n130.frequency = 0.025;
        n130.mean_quality = 4.0; // triggers is_noise!
        n130.extra_freq = 0.25;
        n130.hi_freq = 0.25;
        v2_130.variants.push(n130);
        bam2_f02.insert(130, v2_130);

        let comb_pipe = |_reg: &Region,
                         _sp: &mut rustc_hash::FxHashSet<String>,
                         _mrl: &mut i32,
                         pos: i32|
         -> Result<Option<Vars>, VardictError> {
            assert_eq!(pos, 120);
            let mut cv = Vars::new();
            let mut c = make_good_variant("-12", "ACGTACGTACGTG", "A", 0.15);
            c.start_pos = 120;
            c.end_pos = 132;
            c.pos_coverage = 15; // normal VD = 15 - 4 = 11
            c.hicnt = 14; // normal hicnt = 14 - 4 = 10
            c.hicov = 90; // normal hicov = 90 - 35 = 55
            c.total_pos_cov = 100; // raw sub DP = 60, but normal RD = (53-18)+(48-18) = 35+30 = 65 -> reconciled DP = 65 + 11 = 76!
            c.ref_fwd_cov = 53;
            c.ref_rev_cov = 48;
            c.extra_freq = 0.10; // extracnt_comb = 10 -> normal_extracnt = 10 - 4 = 6
            cv.variants.push(c);
            Ok(Some(cv))
        };

        let out_f02 = somatic_post_process_at(
            &cfg_off,
            &region,
            &bam1_f02,
            &bam2_f02,
            &splice,
            Some(&comb_pipe),
            100,
        );
        assert_eq!(out_f02.len(), 2);
        let n_comb = out_f02[0].variant2.as_ref().unwrap();
        assert_eq!(n_comb.total_pos_cov, 76);
        assert_eq!(
            n_comb.frequency,
            crate::types::round_half_even_compat(11.0 / 76.0, 4, true)
        );
        assert_eq!(
            n_comb.extra_freq,
            crate::types::round_half_even_compat(6.0 / 76.0, 4, true)
        );
        assert_eq!(
            n_comb.hi_freq,
            crate::types::round_half_even_compat(10.0 / 55.0, 4, true)
        );
        let n_noise = out_f02[1].variant2.as_ref().unwrap();
        assert_eq!(out_f02[1].status, "StrongSomatic");
        assert_eq!(n_noise.pos_coverage, 0);
        assert_eq!(n_noise.extra_freq, 0.0);
        assert_eq!(n_noise.hi_freq, 0.0);

        // 2. F-03: Switch 28 `pileup_preserve_shifted_ref` in somatic `-p`
        let mut cfg_p = cfg_off.clone();
        cfg_p.pileup = true;
        let mut bam1_p = crate::javamap::JavaHashMap::new();
        let mut v1_p105 = Vars::new();
        let mut rv1_105 = Variant::new();
        rv1_105.start_pos = 105;
        rv1_105.end_pos = 105;
        rv1_105.ref_allele = "A".to_string();
        rv1_105.var_allele = "A".to_string();
        rv1_105.total_pos_cov = 30;
        rv1_105.ref_fwd_cov = 15;
        rv1_105.ref_rev_cov = 15;
        v1_p105.ref_variant = Some(rv1_105);
        let mut del104 = make_good_variant("-1", "CA", "C", 0.50);
        del104.start_pos = 104;
        del104.end_pos = 105;
        v1_p105.variants.push(del104);
        bam1_p.insert(105, v1_p105);

        let mut bam2_p = crate::javamap::JavaHashMap::new();
        let mut v2_p105 = Vars::new();
        let mut rv2_105 = Variant::new();
        rv2_105.start_pos = 105;
        rv2_105.end_pos = 105;
        rv2_105.ref_allele = "A".to_string();
        rv2_105.var_allele = "A".to_string();
        rv2_105.total_pos_cov = 30;
        rv2_105.ref_fwd_cov = 15;
        rv2_105.ref_rev_cov = 15;
        v2_p105.ref_variant = Some(rv2_105);
        bam2_p.insert(105, v2_p105);

        let out_p = somatic_post_process_at(&cfg_p, &region, &bam1_p, &bam2_p, &splice, None, 100);
        let p_starts: Vec<(i32, &str, &str)> = out_p
            .iter()
            .map(|sv| {
                (
                    sv.variant1.start_pos,
                    sv.variant1.ref_allele.as_str(),
                    sv.variant1.var_allele.as_str(),
                )
            })
            .collect();
        assert_eq!(
            p_starts,
            vec![(104, "CA", "C"), (105, "A", "A")],
            "F-03: somatic -p --compat=off must preserve reference pileup row at 105 when all calls shifted to 104"
        );

        // 3. F-09: Distinct-END symbolic <DUP>s in Tumor vs Normal must NOT suppress each other via NormAlleleKey
        let mut bam1_sv = crate::javamap::JavaHashMap::new();
        let mut v1_sv = Vars::new();
        let mut t_dup200 = make_good_variant("<dup100>", "A", "<DUP>", 0.35);
        t_dup200.start_pos = 100;
        t_dup200.end_pos = 200;
        v1_sv.variants.push(t_dup200);
        bam1_sv.insert(101, v1_sv);

        let mut bam2_sv = crate::javamap::JavaHashMap::new();
        let mut v2_sv = Vars::new();
        let mut n_dup350 = make_good_variant("<dup250>", "A", "<DUP>", 0.45);
        n_dup350.start_pos = 100;
        n_dup350.end_pos = 350;
        v2_sv.variants.push(n_dup350);
        bam2_sv.insert(101, v2_sv);

        let out_sv =
            somatic_post_process_at(&cfg_off, &region, &bam1_sv, &bam2_sv, &splice, None, 100);
        let sv_ends: Vec<(i32, &str)> = out_sv
            .iter()
            .map(|sv| (sv.variant1.end_pos, sv.status.as_str()))
            .collect();
        assert_eq!(
            sv_ends,
            vec![(200, "StrongSomatic"), (350, "StrongLOH")],
            "F-09: Tumor <DUP> END=200 must NOT suppress Normal <DUP> END=350"
        );

        // 4. F-11 & S-02: v2nt_var equal-length Complex->SNV normalization sync + Switch 29 same-position dedup
        let mut bam1_f11 = crate::javamap::JavaHashMap::new();
        let mut v1_150 = Vars::new();
        let mut t_cplx = make_good_variant("CG", "CA", "CG", 0.50);
        t_cplx.start_pos = 150;
        t_cplx.end_pos = 151;
        t_cplx.var_type = "MNV".to_string(); // as produced by ToVarsBuilder!
        t_cplx.left_seq = "ACGTACGTACGTACGTACGT".to_string();
        t_cplx.right_seq = "GGGGGGGGGGGGGGGGGGGG".to_string();
        v1_150.variants.push(t_cplx);
        bam1_f11.insert(150, v1_150);

        let mut bam2_f11 = crate::javamap::JavaHashMap::new();
        let mut v2_150 = Vars::new();
        let mut n_cplx = make_good_variant("CG", "CA", "CG", 0.50);
        n_cplx.start_pos = 150;
        n_cplx.end_pos = 151;
        n_cplx.var_type = "MNV".to_string();
        n_cplx.left_seq = "ACGTACGTACGTACGTACGT".to_string();
        n_cplx.right_seq = "GGGGGGGGGGGGGGGGGGGG".to_string();
        v2_150.variants.push(n_cplx);
        bam2_f11.insert(150, v2_150);

        let out_f11 =
            somatic_post_process_at(&cfg_off, &region, &bam1_f11, &bam2_f11, &splice, None, 100);
        assert_eq!(out_f11.len(), 1);
        let v2_norm = out_f11[0].variant2.as_ref().unwrap();
        assert_eq!(v2_norm.start_pos, 151);
        assert_eq!(v2_norm.end_pos, 151);
        assert_eq!(v2_norm.ref_allele, "A");
        assert_eq!(v2_norm.var_allele, "G");
        assert_eq!(v2_norm.left_seq, out_f11[0].variant1.left_seq);

        // S-02 same-position collision dedup under isolated Switch 29 (do_left_align == false)
        let mut cfg_sw29 = test_config();
        cfg_sw29.compat.recompute_vartype_after_adj_complex = true;
        let mut bam1_s02 = crate::javamap::JavaHashMap::new();
        let mut v1_160 = Vars::new();
        let mut c1 = make_good_variant("GT", "GA", "GT", 0.25);
        c1.start_pos = 160;
        c1.end_pos = 161;
        c1.pos_coverage = 4;
        let mut c2 = make_good_variant("GTC", "GAC", "GTC", 0.60);
        c2.start_pos = 160;
        c2.end_pos = 162;
        c2.pos_coverage = 12;
        v1_160.variants.push(c1);
        v1_160.variants.push(c2);
        bam1_s02.insert(160, v1_160);
        let mut bam2_s02 = crate::javamap::JavaHashMap::new();
        let mut v2_160 = Vars::new();
        let mut rv2_160 = Variant::new();
        rv2_160.total_pos_cov = 20;
        v2_160.ref_variant = Some(rv2_160);
        bam2_s02.insert(160, v2_160);
        let out_s02 =
            somatic_post_process_at(&cfg_sw29, &region, &bam1_s02, &bam2_s02, &splice, None, 100);
        assert_eq!(
            out_s02.len(),
            1,
            "S-02: somatic same-position Switch 29 collisions must deduplicate"
        );
        assert_eq!(out_s02[0].variant1.pos_coverage, 12);
    }

    /// Real-data provenance:
    /// `VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests/TumorA.StrongLOH.chr21.bam` |
    /// `NormalA.StrongLOH.chr21.bam` (`hg1k.fa`, `-Q 10 -f 0.01 -r 2 -V 0.05`):
    /// 1. `21:11057949 T>C` (Tumor `ST-E00106:445:H7JN5CCXY:1:1101:27011:8833`: `DP=1, VD=1, AF=1.0`,
    ///    Normal `ST-E00110:414:H7GWGCCXY:8:1101:26656:9730` + `4909:5774` pair: `DP=3, VD=2, AF=0.6667`).
    /// 2. `21:11074966 T>C` (Tumor `ST-E00106:445:H7JN5CCXY:1:1101:15483:12244` + `14296:12578`:
    ///    `DP=2, VD=2, AF=1.0, QUAL=20 < 22.5`, Normal `ST-E00110:414:H7GWGCCXY:8:1101:32228:14318` +
    ///    `10429:9958` + `7456:16938` pair: `DP=4, VD=2, AF=0.5, QUAL=30`).
    /// 3. `21:11052478 A>G` hom-alt negative control (Tumor `ST-E00106:445:H7JN5CCXY:2:1101:11891:11857`:
    ///    `DP=1, VD=1, AF=1.0`, Normal `ST-E00110:414:H7GWGCCXY:8:1101:28970:6776` pair: `DP=2, VD=2, AF=1.0`,
    ///    preserving `Germline` when Normal `AF = 1.0` is outside `(0.2, 0.8)`).
    /// 4. `21:11150213 A>G` (`hg1k.fa` `21:11150213..11150214 = AC`, Tumor `ST-E00106:445:H7JN5CCXY:2:1101:18517:9765`
    ///    carrying `GC` across `11150213..11150214`: `DP=1, VD=1, AF=1.0` represented as un-trimmed `"G&C"` `AC->GC`,
    ///    Normal `ST-E00110:414:H7GWGCCXY:8:1101:16721:16779` pair + `4959:6319`: `DP=3, VD=2, AF=0.6667` `"G"` `A->G`,
    ///    exercising the `:1478` split-reconciled `v1_matched` `LikelyLOH` fallback).
    #[test]
    fn somatic_loh_homozygous_alt_classifies_homozygous_tumor_het_normal_fallback_as_likely_loh() {
        let mut cfg_vj = test_config();
        cfg_vj.compat = crate::config::COMPAT_VARDICTJAVA_1_8_3;
        cfg_vj.min_reads = 2;
        cfg_vj.base_qual = 22.5;
        cfg_vj.lofreq = 0.25;

        let mut cfg_off = cfg_vj.clone();
        cfg_off.compat = crate::config::COMPAT_OFF;

        let region = crate::regions::Region {
            chr: "21".to_string(),
            start: crate::types::Pos1(11_052_400),
            end: crate::types::Pos1(11_150_300),
            gene: "StrongLOH".to_string(),
            amplicon: None,
        };
        let splice = rustc_hash::FxHashSet::default();

        // Locus 1 (`21:11057949 T>C`): Tumor VD=1 < min_reads=2 (AF=1.0), Normal VD=2 >= 2 (AF=0.6667)
        let mut bam1 = crate::javamap::JavaHashMap::new();
        let mut v1_a = Vars::new();
        let mut t1 = make_good_variant("C", "T", "C", 1.0);
        t1.start_pos = 11_057_949;
        t1.end_pos = 11_057_949;
        t1.total_pos_cov = 1;
        t1.pos_coverage = 1;
        t1.fwd = 0;
        t1.rev = 1;
        t1.hicnt = 1;
        t1.hicov = 1;
        v1_a.variants.push(t1);
        bam1.insert(11_057_949, v1_a);

        let mut bam2 = crate::javamap::JavaHashMap::new();
        let mut v2_a = Vars::new();
        let mut n1 = make_good_variant("C", "T", "C", 0.6667);
        n1.start_pos = 11_057_949;
        n1.end_pos = 11_057_949;
        n1.total_pos_cov = 3;
        n1.pos_coverage = 2;
        n1.ref_fwd_cov = 0;
        n1.ref_rev_cov = 1;
        n1.fwd = 1;
        n1.rev = 1;
        n1.hicnt = 2;
        n1.hicov = 2;
        v2_a.variants.push(n1);
        bam2.insert(11_057_949, v2_a);

        // Locus 2 (`21:11074966 T>C`): Tumor QUAL=20.0 < 22.5 (AF=1.0), Normal QUAL=30.0 (AF=0.5)
        let mut v1_b = Vars::new();
        let mut t2 = make_good_variant("C", "T", "C", 1.0);
        t2.start_pos = 11_074_966;
        t2.end_pos = 11_074_966;
        t2.total_pos_cov = 2;
        t2.pos_coverage = 2;
        t2.mean_quality = 20.0;
        v1_b.variants.push(t2);
        bam1.insert(11_074_966, v1_b);

        let mut v2_b = Vars::new();
        let mut n2 = make_good_variant("C", "T", "C", 0.5);
        n2.start_pos = 11_074_966;
        n2.end_pos = 11_074_966;
        n2.total_pos_cov = 4;
        n2.pos_coverage = 2;
        n2.ref_fwd_cov = 1;
        n2.ref_rev_cov = 1;
        v2_b.variants.push(n2);
        bam2.insert(11_074_966, v2_b);

        // Locus 3 (`21:11052478 A>G` negative control): Tumor DP=1, VD=1, AF=1.0; Normal DP=2, VD=2, AF=1.0 >= 0.8 stays Germline!
        let mut v1_c = Vars::new();
        let mut t3 = make_good_variant("G", "A", "G", 1.0);
        t3.start_pos = 11_052_478;
        t3.end_pos = 11_052_478;
        t3.total_pos_cov = 1;
        t3.pos_coverage = 1;
        t3.fwd = 1;
        t3.rev = 0;
        t3.hicnt = 1;
        t3.hicov = 1;
        v1_c.variants.push(t3);
        bam1.insert(11_052_478, v1_c);

        let mut v2_c = Vars::new();
        let mut n3 = make_good_variant("G", "A", "G", 1.0);
        n3.start_pos = 11_052_478;
        n3.end_pos = 11_052_478;
        n3.total_pos_cov = 2;
        n3.pos_coverage = 2;
        n3.ref_fwd_cov = 0;
        n3.ref_rev_cov = 0;
        n3.fwd = 1;
        n3.rev = 1;
        n3.hicnt = 2;
        n3.hicov = 2;
        v2_c.variants.push(n3);
        bam2.insert(11_052_478, v2_c);

        // Locus 4 (`21:11150213 A>G` split-reconciled `:1478` branch): Tumor `"G&C"` (`AC->GC`, DP=1, VD=1, AF=1.0)
        // vs Normal `"G"` (`A->G`, DP=3, VD=2, AF=0.6667) normalizing to `21:11150213 A>G`!
        let mut v1_d = Vars::new();
        let mut t4 = make_good_variant("G&C", "AC", "GC", 1.0);
        t4.start_pos = 11_150_213;
        t4.end_pos = 11_150_214;
        t4.total_pos_cov = 1;
        t4.pos_coverage = 1;
        t4.fwd = 0;
        t4.rev = 1;
        t4.hicnt = 1;
        t4.hicov = 1;
        t4.var_type = "MNV".to_string();
        v1_d.variants.push(t4);
        bam1.insert(11_150_213, v1_d);

        let mut v2_d = Vars::new();
        let mut n4 = make_good_variant("G", "A", "G", 0.6667);
        n4.start_pos = 11_150_213;
        n4.end_pos = 11_150_213;
        n4.total_pos_cov = 3;
        n4.pos_coverage = 2;
        n4.ref_fwd_cov = 1;
        n4.ref_rev_cov = 0;
        n4.fwd = 1;
        n4.rev = 1;
        n4.hicnt = 2;
        n4.hicov = 3;
        v2_d.variants.push(n4);
        bam2.insert(11_150_213, v2_d);

        let mut cfg_loo38 = cfg_vj.clone();
        cfg_loo38.compat = crate::config::CompatProfile::without_switch(38).unwrap();

        let res_vj = somatic_post_process_at(&cfg_vj, &region, &bam1, &bam2, &splice, None, 150);
        let res_loo38 =
            somatic_post_process_at(&cfg_loo38, &region, &bam1, &bam2, &splice, None, 150);
        let res_off = somatic_post_process_at(&cfg_off, &region, &bam1, &bam2, &splice, None, 150);
        assert_eq!(res_vj.len(), 4);
        assert_eq!(res_loo38.len(), 4);
        assert_eq!(res_off.len(), 4);

        for (pos, want_vj, want_loo38, want_off) in [
            (11_057_949, "Germline", "Germline", "LikelyLOH"),
            (11_074_966, "Germline", "Germline", "LikelyLOH"),
            (11_052_478, "Germline", "Germline", "Germline"),
            (11_150_213, "StrongLOH", "Germline", "LikelyLOH"),
        ] {
            let got_vj = res_vj
                .iter()
                .find(|r| r.variant2.as_ref().is_some_and(|v| v.start_pos == pos))
                .expect("vj row");
            assert_eq!(got_vj.status, want_vj, "pos {pos} vj status");

            let got_loo38 = res_loo38
                .iter()
                .find(|r| r.variant2.as_ref().is_some_and(|v| v.start_pos == pos))
                .expect("loo38 row");
            assert_eq!(got_loo38.status, want_loo38, "pos {pos} loo38 status");

            let got_off = res_off
                .iter()
                .find(|r| r.variant2.as_ref().is_some_and(|v| v.start_pos == pos))
                .expect("off row");
            assert_eq!(got_off.status, want_off, "pos {pos} off status");
        }
    }

    /// Real-data provenance:
    /// - FDA `SEQC2` `FFX_IL_T_24h_1` / `FFX_IL_N_24h_2` 24h FFPE WES loci:
    ///   `chr12:6983641 G>A` (`DP=123, VD=4, ref_f1r2=12, ref_f2r1=107, alt_f1r2=4, alt_f2r1=0`,
    ///   `LSEQ="ACGCAGCCCAGAGGGAGAGA"`, `RSEQ="AAAAAAAAAACAACATACAT"`) and
    ///   `chr12:7081700 C>T` (`DP=52, VD=20, ref_f1r2=10, ref_f2r1=22, alt_f1r2=8, alt_f2r1=12`,
    ///   `LSEQ="GCTGGGTTTCGCCATGTTGG"`, `RSEQ="CAGGCTGGTCTCGAACTCCT"`).
    #[test]
    fn v120_somatic_orientation_counts_reconcile_switch24_switch36_and_var_columns() {
        let mut cfg = test_config();
        cfg.compat = crate::config::COMPAT_OFF;
        let region = Region {
            chr: "chr12".to_string(),
            start: Pos1(6_983_500),
            end: Pos1(7_081_900),
            gene: "SEQC2_FFPE".to_string(),
            amplicon: None,
        };
        let splice = rustc_hash::FxHashSet::default();

        // 1. Switch 24 clamping in `reconcile_variant_dp_with_tie`: over-counted f1r2/f2r1 and ref_f1r2/ref_f2r1 clamp to VD and RD
        let mut over = make_good_variant("A", "G", "A", 0.0325);
        over.start_pos = 6_983_641;
        over.end_pos = 6_983_641;
        over.total_pos_cov = 123;
        over.pos_coverage = 4;
        over.fwd = 0;
        over.rev = 4;
        over.ref_fwd_cov = 12;
        over.ref_rev_cov = 107;
        over.f1r2 = 9;
        over.f2r1 = 0;
        over.ref_f1r2 = 20;
        over.ref_f2r1 = 120;
        reconcile_variant_dp_with_tie(&mut over, true, true, true, true);
        assert_eq!((over.f1r2, over.f2r1), (4, 0));
        assert!(over.ref_f1r2 + over.ref_f2r1 <= 119);

        // 2. Switch 36 split-allele reconciliation sums split tumor f1r2/f2r1 and clamps to VD
        let mut bam1 = JavaHashMap::new();
        let mut v1_7081700 = Vars::new();
        let mut t_snv = make_good_variant("T", "C", "T", 0.3846);
        t_snv.start_pos = 7_081_700;
        t_snv.end_pos = 7_081_700;
        t_snv.total_pos_cov = 52;
        t_snv.pos_coverage = 20;
        t_snv.fwd = 8;
        t_snv.rev = 12;
        t_snv.ref_fwd_cov = 10;
        t_snv.ref_rev_cov = 22;
        t_snv.f1r2 = 8;
        t_snv.f2r1 = 0;
        t_snv.ref_f1r2 = 10;
        t_snv.ref_f2r1 = 22;
        t_snv.left_seq = "GCTGGGTTTCGCCATGTTGG".to_string();
        t_snv.right_seq = "CAGGCTGGTCTCGAACTCCT".to_string();
        v1_7081700.variants.push(t_snv);

        let mut t_split = make_good_variant("T&C", "CC", "TC", 0.2308);
        t_split.start_pos = 7_081_700;
        t_split.end_pos = 7_081_701;
        t_split.var_type = "Complex".to_string();
        t_split.total_pos_cov = 52;
        t_split.pos_coverage = 12;
        t_split.fwd = 0;
        t_split.rev = 12;
        t_split.ref_fwd_cov = 10;
        t_split.ref_rev_cov = 22;
        t_split.f1r2 = 0;
        t_split.f2r1 = 12;
        t_split.ref_f1r2 = 10;
        t_split.ref_f2r1 = 22;
        t_split.left_seq = "GCTGGGTTTCGCCATGTTGG".to_string();
        t_split.right_seq = "AGGCTGGTCTCGAACTCCTG".to_string();
        v1_7081700.variants.push(t_split);
        bam1.insert(7_081_700, v1_7081700);

        let mut bam2 = JavaHashMap::new();
        let mut v2_7081700 = Vars::new();
        let mut n_wt = Variant::new();
        n_wt.start_pos = 7_081_700;
        n_wt.end_pos = 7_081_700;
        n_wt.ref_allele = "C".to_string();
        n_wt.var_allele = "C".to_string();
        n_wt.total_pos_cov = 65;
        n_wt.ref_fwd_cov = 30;
        n_wt.ref_rev_cov = 35;
        n_wt.ref_f1r2 = 28;
        n_wt.ref_f2r1 = 37;
        let mut n_split = make_good_variant("T&C", "CC", "TC", 0.3077);
        n_split.start_pos = 7_081_700;
        n_split.end_pos = 7_081_701;
        n_split.var_type = "Complex".to_string();
        n_split.total_pos_cov = 65;
        n_split.pos_coverage = 20;
        n_split.fwd = 10;
        n_split.rev = 10;
        n_split.ref_fwd_cov = 20;
        n_split.ref_rev_cov = 25;
        n_split.f1r2 = 9;
        n_split.f2r1 = 11;
        n_split.ref_f1r2 = 20;
        n_split.ref_f2r1 = 25;
        v2_7081700.ref_variant = Some(n_wt);
        v2_7081700.variants.push(n_split);
        bam2.insert(7_081_700, v2_7081700);

        let out = somatic_post_process_at(&cfg, &region, &bam1, &bam2, &splice, None, 125);
        assert_eq!(out.len(), 1);
        let merged = &out[0];
        assert_eq!((merged.variant1.f1r2, merged.variant1.f2r1), (8, 12));
        assert!(merged.variant1.f1r2 + merged.variant1.f2r1 <= merged.variant1.pos_coverage);
        let v2_out = merged.variant2.as_ref().expect("reconciled normal");
        assert_eq!((v2_out.f1r2, v2_out.f2r1), (9, 11));

        // `.var` somatic 55/61 column counts remain untouched
        let row55 = crate::output::table::somatic_55(
            &merged.variant1,
            merged.variant2.as_ref(),
            &region,
            "FFX_T",
            &merged.status,
            &merged.sv1,
            &merged.sv2,
            merged.end_is_variant2,
        );
        let row61 = crate::output::table::somatic_61(
            &merged.variant1,
            merged.variant2.as_ref(),
            &region,
            "FFX_T",
            &merged.status,
            &merged.sv1,
            &merged.sv2,
            merged.end_is_variant2,
        );
        assert_eq!(row55.split('\t').count(), 55);
        assert_eq!(row61.split('\t').count(), 61);
    }

    /// Real-data provenance: FDA `SEQC2` `FFX_IL_T_24h_1` / `FFX_IL_N_24h_2` `chr12:7081700 C>T`
    /// locus (`DP=52, VD=20`), exercising `accumulate_split_allele_orientations_slice` followed
    /// by `finalize_somatic_post_passes` when `canonical_vcf_complex_left_align` is disabled
    /// while `recompute_vartype_after_adj_complex` and `somatic_reconcile_split_alleles` are active.
    #[test]
    fn v120_wb_fix_somatic_cross_class_split_allele_orientations_not_double_summed() {
        let mut cfg = test_config();
        cfg.compat = crate::config::COMPAT_OFF;
        cfg.compat.canonical_vcf_complex_left_align = false;
        let splice = rustc_hash::FxHashSet::default();

        // Row 0: paired row (`presence_class = 0`) at chr12:7081700 C>T with tumor desc `"T"` (`f1r2=4, f2r1=5, VD=20`).
        let mut t_paired = make_good_variant("T", "C", "T", 0.3846);
        t_paired.start_pos = 7_081_700;
        t_paired.end_pos = 7_081_700;
        t_paired.total_pos_cov = 52;
        t_paired.pos_coverage = 20;
        t_paired.fwd = 10;
        t_paired.rev = 10;
        t_paired.hicnt = 20;
        t_paired.hicov = 52;
        t_paired.ref_fwd_cov = 16;
        t_paired.ref_rev_cov = 16;
        t_paired.f1r2 = 4;
        t_paired.f2r1 = 5;
        t_paired.ref_f1r2 = 16;
        t_paired.ref_f2r1 = 16;

        let mut n_paired = make_good_variant("T", "C", "T", 0.05);
        n_paired.start_pos = 7_081_700;
        n_paired.end_pos = 7_081_700;
        n_paired.total_pos_cov = 60;
        n_paired.pos_coverage = 3;
        n_paired.fwd = 2;
        n_paired.rev = 1;
        n_paired.hicnt = 3;
        n_paired.hicov = 60;
        n_paired.ref_fwd_cov = 28;
        n_paired.ref_rev_cov = 29;
        n_paired.f1r2 = 2;
        n_paired.f2r1 = 1;
        n_paired.ref_f1r2 = 28;
        n_paired.ref_f2r1 = 29;

        // Row 1: tumor-only row (`presence_class = 1`) normalizing to the same `(7_081_700, "C", "T")`
        // from distinct tumor description `"-1^T"` (`f1r2=3, f2r1=2, VD=5`).
        let mut t_only = t_paired.clone();
        t_only.description = "-1^T".to_string();
        t_only.pos_coverage = 5;
        t_only.fwd = 3;
        t_only.rev = 2;
        t_only.hicnt = 5;
        t_only.f1r2 = 3;
        t_only.f2r1 = 2;

        let mut pos_tail = vec![
            SomaticVariant {
                variant1: t_paired,
                variant2: Some(n_paired),
                status: "StrongSomatic".to_string(),
                sv1: String::new(),
                sv2: String::new(),
                end_is_variant2: false,
                tumor_amplicon: None,
                normal_amplicon: None,
                v2_ref_variant: None,
            },
            SomaticVariant {
                variant1: t_only,
                variant2: None,
                status: "StrongSomatic".to_string(),
                sv1: String::new(),
                sv2: String::new(),
                end_is_variant2: false,
                tumor_amplicon: None,
                normal_amplicon: None,
                v2_ref_variant: None,
            },
        ];

        accumulate_split_allele_orientations_slice(&mut pos_tail);
        dedup_somatic_same_class_slice(&mut pos_tail);
        finalize_somatic_post_passes(&cfg, &splice, &mut pos_tail);

        assert_eq!(pos_tail.len(), 1);
        assert_eq!(
            (pos_tail[0].variant1.f1r2, pos_tail[0].variant1.f2r1),
            (7, 7),
            "cross-class rows must sum once (4+3=7, 5+2=7), never double-sum to (14, 14)"
        );
    }

    /// Real-data provenance: FDA `SEQC2` `HCC1395|HCC1395BL` `chr7:151351895-151351990`
    /// (`chr7:151351916 A>AAC` `+AC`, Tumor `5/52 = 0.0962`, Normal `13/25 = 0.52`,
    /// `FisherExact(47, 5, 12, 13) = 0.00010 < 0.05` + co-occurring `+TCACACAC` `A>ATCACACAC`
    /// multi-allelic STR) and `HG008-T|N` `TCN=2` diploid `8/10 vs 6/10` binomial-noise control
    /// (`FisherExact(2, 8, 4, 6) = 0.6285 >= 0.05`).
    #[test]
    fn wave8_switch47_seqc2_151351916_fisher_loh_tcn2_noise_rejection_and_multiallelic_rescue() {
        let splice = rustc_hash::FxHashSet::default();
        let mk_ins = |desc: &str, var_a: &str, dp: i32, vd: i32, fwd: i32, rev: i32| -> Variant {
            let mut v = Variant::new();
            v.description = desc.to_string();
            v.start_pos = 151_351_916;
            v.end_pos = 151_351_916;
            v.ref_allele = "A".to_string();
            v.var_allele = var_a.to_string();
            v.var_type = "Insertion".to_string();
            v.total_pos_cov = dp;
            v.pos_coverage = vd;
            v.fwd = fwd;
            v.rev = rev;
            v.hicnt = vd;
            v.hicov = dp;
            v.frequency = (vd as f64) / (dp as f64);
            v.hi_freq = v.frequency;
            v.hq_lq_ratio = (vd * 2) as f64;
            v.mean_position = 42.8;
            v.mean_quality = 39.3;
            v.mean_mapping_quality = 60.0;
            v.pstd = true;
            v.qstd = true;
            v.msi = 11.0;
            v.msint = 2;
            v.left_seq = "GGCTGTTGGCCCATCTGTAA".to_string();
            v.right_seq = "ACACACACACACACACACAC".to_string();
            v
        };

        // 1. SEQC2 chr7:151351916 A>AAC: T 5/52 (0.0962 in [0.05..=0.20]) vs N 13/25 (0.52), p = 0.00010 < 0.05
        let t_aac = mk_ins("+AC", "AAC", 52, 5, 3, 2);
        let mut n_aac = mk_ins("+AC", "AAC", 25, 13, 8, 5);

        let cfg_vj = test_config();
        assert_eq!(
            determinate_type(&cfg_vj, None, &t_aac, &mut n_aac.clone(), &splice),
            GERMLINE
        );
        let mut cfg_without47 = test_config();
        cfg_without47.compat = crate::config::CompatProfile::without_switch(46).unwrap();
        assert_eq!(
            determinate_type(&cfg_without47, None, &t_aac, &mut n_aac.clone(), &splice),
            GERMLINE
        );

        for compat in [
            crate::config::CompatProfile::only_switch(46).unwrap(),
            crate::config::COMPAT_OFF,
        ] {
            let mut cfg = test_config();
            cfg.compat = compat;
            assert_eq!(
                determinate_type(&cfg, None, &t_aac, &mut n_aac, &splice),
                LIKELY_LOH,
                "SEQC2 chr7:151351916 5/52 vs 13/25 must be LikelyLOH under Switch 47"
            );

            // 2. Upper sub-homozygous LOH band 0.80 <= t_freq <= 0.95 (43/50 = 0.86 vs 20/40 = 0.50, p = 0.00046 < 0.05)
            let t_hi = mk_ins("+AC", "AAC", 50, 43, 22, 21);
            let mut n_hi = mk_ins("+AC", "AAC", 40, 20, 10, 10);
            assert_eq!(
                determinate_type(&cfg, None, &t_hi, &mut n_hi, &splice),
                LIKELY_LOH
            );

            // 3. Falsification: 8/10 (0.80) vs 6/10 (0.60) diploid TCN=2 binomial noise (Fisher p = 0.6285 >= 0.05) -> Germline!
            let t_noise = mk_ins("+AC", "AAC", 10, 8, 4, 4);
            let mut n_noise = mk_ins("+AC", "AAC", 10, 6, 3, 3);
            assert_eq!(
                determinate_type(&cfg, None, &t_noise, &mut n_noise, &splice),
                GERMLINE,
                "8/10 vs 6/10 TCN=2 binomial noise must be rejected by Fisher < 0.05"
            );

            // Shallow depth guards: t_dp = 9 < 10 or n_dp = 7 < 8 must also stay Germline
            let t_shallow = mk_ins("+AC", "AAC", 9, 8, 4, 4); // 8/9 = 0.8889
            let mut n_deep = mk_ins("+AC", "AAC", 40, 10, 5, 5); // 10/40 = 0.25
            assert_eq!(
                determinate_type(&cfg, None, &t_shallow, &mut n_deep, &splice),
                GERMLINE
            );
            let t_deep = mk_ins("+AC", "AAC", 40, 36, 18, 18); // 36/40 = 0.90
            let mut n_shallow = mk_ins("+AC", "AAC", 7, 2, 1, 1); // 2/7 = 0.2857
            assert_eq!(
                determinate_type(&cfg, None, &t_deep, &mut n_shallow, &splice),
                GERMLINE
            );

            // 4. Multi-allelic 1/2 somatic rescue under isolated only_switch(46) (continue_after_bad == false):
            // Tumor emits somatic +TCACACAC (31/52) while normal carries distinct +AC (13/25) absent in tumor!
            let mut v1_site = Vars::new();
            v1_site
                .variants
                .push(mk_ins("+TCACACAC", "ATCACACAC", 52, 31, 19, 12));
            let mut v2_site = Vars::new();
            v2_site.variants.push(mk_ins("+AC", "AAC", 25, 13, 8, 5));

            let mut out = Vec::new();
            let mut sp_cow = std::borrow::Cow::Borrowed(&splice);
            let mut mrl = 150;
            print_variations_from_first_sample(
                &cfg,
                151_351_916,
                std::borrow::Cow::Owned(v1_site.clone()),
                std::borrow::Cow::Owned(v2_site.clone()),
                "chr7",
                &mut sp_cow,
                &mut out,
                None,
                &mut mrl,
                None,
                None,
            );
            assert_eq!(
                out.len(),
                2,
                "Switch 47 must rescue normal's distinct +AC allele alongside tumor's somatic +TCACACAC"
            );
            assert_eq!(
                (&out[0].variant1.var_allele, out[0].status.as_str()),
                (&"ATCACACAC".to_string(), STRONG_SOMATIC)
            );
            assert_eq!(
                (&out[1].variant1.var_allele, out[1].status.as_str()),
                (&"AAC".to_string(), STRONG_LOH)
            );

            // Also verify emit_v2_loh_fallback 0.80..=0.95 sub-homozygous LOH vs 8/10 noise rejection
            let mut t_fb_hi = t_hi;
            t_fb_hi.mean_quality = 10.0; // failed v1 is_good_var, evaluated in emit_v2_loh_fallback
            let mut v1_fb_hi = Vars::new();
            v1_fb_hi
                .variants
                .push(mk_ins("+TCACACAC", "ATCACACAC", 50, 7, 4, 3));
            v1_fb_hi.variants.push(t_fb_hi.clone());
            v1_fb_hi
                .var_desc_to_variant
                .insert("+AC".to_string(), t_fb_hi);
            let mut fb_out = Vec::new();
            let mut v2_fb_hi = Vars::new();
            v2_fb_hi.variants.push(mk_ins("+AC", "AAC", 40, 20, 10, 10));
            print_variations_from_first_sample(
                &cfg,
                151_351_916,
                std::borrow::Cow::Owned(v1_fb_hi),
                std::borrow::Cow::Owned(v2_fb_hi),
                "chr7",
                &mut sp_cow,
                &mut fb_out,
                None,
                &mut mrl,
                None,
                None,
            );
            assert_eq!(fb_out.len(), 2);
            assert_eq!(fb_out[1].status, LIKELY_LOH);

            let mut t_fb_noise = mk_ins("+AC", "AAC", 10, 8, 4, 4);
            t_fb_noise.mean_quality = 10.0;
            let mut v1_fb_noise = Vars::new();
            v1_fb_noise.variants.push(t_fb_noise.clone());
            v1_fb_noise
                .var_desc_to_variant
                .insert("+AC".to_string(), t_fb_noise);
            let mut fb_noise_out = Vec::new();
            let mut v2_fb_noise = Vars::new();
            v2_fb_noise.variants.push(mk_ins("+AC", "AAC", 10, 6, 3, 3));
            let _ = emit_v2_loh_fallback(
                &cfg,
                &v1_fb_noise,
                std::borrow::Cow::Owned(v2_fb_noise),
                &splice,
                None,
                &mut fb_noise_out,
            );
            assert_eq!(fb_noise_out.len(), 1);
            assert_eq!(fb_noise_out[0].status, GERMLINE);
        }
    }

    /// Real-data provenance: ENA `PRJNA412416` `SRR6109255|SRR6109262` (`GRCh38` `chr17:7674109`
    /// duplex `aD>=1 && bD>=1` counts) & NIST GIAB `HG002` `chr20:19263033` `T>TTG` (`+TG`) Welford
    /// `(pstd_sd, qstd_sd)` subtracted across `combine_analysis_with_bounds` and clamped in
    /// `reconcile_variant_dp_with_tie`.
    #[test]
    fn wave8_somatic_combine_analysis_subtracts_duplex_cnt_and_welford_sd() {
        let mut cfg = test_config();
        cfg.compat = crate::config::COMPAT_OFF;
        let splice = rustc_hash::FxHashSet::default();
        let mut mrl = 150;

        // Disjoint read-position/quality observations from HG002 chr20:19263033:
        // Tumor (n1 = 4): p = [60, 64, 68, 72] (mean=66, M2=80, sd=sqrt(80/3)), q = [38, 38, 39, 39] (mean=38.5, M2=1, sd=sqrt(1/3)), duplex=3
        // Normal (n2 = 3): p = [80, 84, 88] (mean=84, M2=32, sd=4.0), q = [36, 37, 38] (mean=37.0, M2=2, sd=1.0), duplex=2
        let mut v_t = make_insertion_variant();
        v_t.start_pos = 19_263_033;
        v_t.end_pos = 19_263_033;
        v_t.total_pos_cov = 40;
        v_t.pos_coverage = 4;
        v_t.fwd = 2;
        v_t.rev = 2;
        v_t.hicnt = 4;
        v_t.hicov = 40;
        v_t.mean_position = 66.0;
        v_t.mean_quality = 38.5;
        v_t.pstd_sd = (80.0_f64 / 3.0).sqrt();
        v_t.qstd_sd = (1.0_f64 / 3.0).sqrt();
        v_t.duplex_cnt = 3;

        // Combined tumor + normal (n_c = 7):
        let p_m2_c = crate::variations::util::chan_combine_m2(4, 264.0, 80.0, 3, 252.0, 32.0);
        let q_m2_c = crate::variations::util::chan_combine_m2(4, 154.0, 1.0, 3, 111.0, 2.0);
        let mut v_comb = v_t.clone();
        v_comb.total_pos_cov = 70;
        v_comb.pos_coverage = 7;
        v_comb.fwd = 4;
        v_comb.rev = 3;
        v_comb.hicnt = 7;
        v_comb.hicov = 70;
        v_comb.mean_position = (264.0 + 252.0) / 7.0;
        v_comb.mean_quality = (154.0 + 111.0) / 7.0;
        v_comb.pstd_sd = (p_m2_c / 6.0).sqrt();
        v_comb.qstd_sd = (q_m2_c / 6.0).sqrt();
        v_comb.duplex_cnt = 5;

        let desc = v_t.description.clone();
        let pipeline = |_reg: &Region,
                        _sp: &mut rustc_hash::FxHashSet<String>,
                        _mrl: &mut i32,
                        _target_pos: i32|
         -> Result<Option<Vars>, VardictError> {
            let mut vars = Vars::new();
            vars.variants.push(v_comb.clone());
            vars.var_desc_to_variant
                .insert(desc.clone(), v_comb.clone());
            Ok(Some(vars))
        };

        let mut sp_cow = std::borrow::Cow::Borrowed(&splice);
        let verdict = combine_analysis(
            &cfg,
            &pipeline,
            &v_t,
            "chr20",
            19_263_033,
            &mut sp_cow,
            &mut mrl,
        );
        let CombineVerdict::Germline(var2) = verdict else {
            panic!("expected CombineVerdict::Germline");
        };
        assert_eq!(var2.pos_coverage, 3);
        assert_eq!(
            var2.duplex_cnt, 2,
            "subtracted var2 must retain 5 - 3 = 2 duplex molecules"
        );
        assert!(
            (var2.pstd_sd - 4.0).abs() < 1e-10,
            "got pstd_sd={}",
            var2.pstd_sd
        );
        assert!(
            (var2.qstd_sd - 1.0).abs() < 1e-10,
            "got qstd_sd={}",
            var2.qstd_sd
        );

        // Also verify reconcile_variant_dp_with_tie clamps oversized duplex_cnt <= vd and resets ref sites to 0
        let mut over_dup = v_t.clone();
        over_dup.duplex_cnt = 99;
        reconcile_variant_dp_with_tie(&mut over_dup, true, true, true, true);
        assert_eq!(over_dup.duplex_cnt, 4);

        let mut ref_site = Variant::new();
        ref_site.ref_allele = "T".to_string();
        ref_site.var_allele = "T".to_string();
        ref_site.pos_coverage = 0;
        ref_site.total_pos_cov = 20;
        ref_site.duplex_cnt = 7;
        reconcile_variant_dp_with_tie(&mut ref_site, true, true, true, true);
        assert_eq!(ref_site.duplex_cnt, 0);
    }

    /// Real-data provenance: ENA `PRJNA412416` `SRR6109255|SRR6109262` (`fgumi` duplex `aD>=1 && bD>=1`)
    /// & NIST GIAB `HG008-T` `chr3:127561496` `A>AT` (`MSI=9, MSINT=1` `< 1%` monomer stutter site)
    /// split sub-alleles reconciled under `Switch 36`.
    #[test]
    fn wave8_split_allele_orientation_sum_accumulates_and_clamps_duplex_cnt() {
        let mut cfg = test_config();
        cfg.compat = crate::config::COMPAT_OFF;
        let splice = rustc_hash::FxHashSet::default();

        let mk_sub = |desc: &str, f1: i32, f2: i32, dup: u32| -> Variant {
            let mut v = make_insertion_variant();
            v.start_pos = 127_561_496;
            v.end_pos = 127_561_496;
            v.ref_allele = "A".to_string();
            v.var_allele = "AT".to_string();
            v.description = desc.to_string();
            v.total_pos_cov = 400;
            v.pos_coverage = 3;
            v.fwd = 2;
            v.rev = 1;
            v.hicnt = 3;
            v.hicov = 400;
            v.frequency = 3.0 / 400.0;
            v.f1r2 = f1;
            v.f2r1 = f2;
            v.duplex_cnt = dup;
            v
        };

        let mk_sv = |vt: Variant, vn: Variant| -> SomaticVariant {
            SomaticVariant {
                variant1: vt,
                variant2: Some(vn),
                status: "StrongSomatic".to_string(),
                sv1: String::new(),
                sv2: String::new(),
                end_is_variant2: false,
                tumor_amplicon: None,
                normal_amplicon: None,
                v2_ref_variant: None,
            }
        };

        // Tagged path: sub0 has duplex_cnt=0, sub1 has duplex_cnt=2 -> reconciled carrier gets duplex_cnt=2
        let mut tagged = vec![
            (
                127_561_496,
                mk_sv(mk_sub("+T", 1, 0, 0), mk_sub("+T", 1, 0, 2)),
            ),
            (
                127_561_497,
                mk_sv(mk_sub("+T&A", 1, 1, 2), mk_sub("+T&A", 1, 1, 3)),
            ),
        ];
        finalize_somatic_post_passes_tagged(&cfg, &splice, &mut tagged);
        assert_eq!(tagged.len(), 1);
        assert_eq!(
            tagged[0].1.variant1.duplex_cnt, 2,
            "tagged split-allele reconciliation must sum tumor duplex_cnt (0 + 2 = 2)"
        );
        assert_eq!(
            tagged[0].1.variant2.as_ref().unwrap().duplex_cnt,
            3,
            "tagged split-allele reconciliation must clamp summed normal duplex_cnt (2 + 3) <= pos_coverage (3)"
        );

        // Slice path (`finalize_somatic_post_passes`):
        let mut slice_res = vec![
            mk_sv(mk_sub("+T", 1, 0, 0), mk_sub("+T", 1, 0, 0)),
            mk_sv(mk_sub("+T&A", 1, 1, 1), mk_sub("+T&A", 1, 1, 2)),
        ];
        slice_res[1].variant1.start_pos = 127_561_496;
        finalize_somatic_post_passes(&cfg, &splice, &mut slice_res);
        assert_eq!(slice_res[0].variant1.duplex_cnt, 1);
        assert_eq!(slice_res[0].variant2.as_ref().unwrap().duplex_cnt, 2);
    }

    /// Real-data provenance: Wave C symbolic `<INS>` `SVLEN` discrimination in `NormAlleleKey`
    /// and `single_allele_sv_bucket` at shared anchor (`end_pos == start_pos`).
    #[test]
    fn wavec_symbolic_ins_svlen_key_does_not_collide_at_same_anchor() {
        let mut ins120 = Variant::new();
        ins120.start_pos = 10_807_816;
        ins120.end_pos = 10_807_816;
        ins120.ref_allele = "A".to_string();
        ins120.var_allele = "<INS>".to_string();
        ins120.genotype = Some("A/<INS120>".to_string());
        ins120.description = "+<ins120>".to_string();

        let mut ins360 = ins120.clone();
        ins360.genotype = Some("A/<INS360>".to_string());
        ins360.description = "+<ins360>".to_string();

        let b120 = crate::single_allele_bucket_key_for_variant(&ins120, true);
        let b360 = crate::single_allele_bucket_key_for_variant(&ins360, true);
        assert_ne!(
            b120, b360,
            "distinct-SVLEN <INS> alleles at same anchor must produce distinct single-allele SV buckets"
        );

        let keys: Vec<NormAlleleKey> = vec![norm_allele_key_from_variant(&ins120)];
        assert!(norm_keys_contains_variant(&keys, &ins120));
        assert!(
            !norm_keys_contains_variant(&keys, &ins360),
            "NormAlleleKey for <INS120> must not suppress normal LOH fallback for <INS360>"
        );
    }

    #[test]
    fn issue_199_switch56_determinate_type_promotes_concrete_and_excludes_symbolic() {
        let splice = rustc_hash::FxHashSet::default();
        let mk_tumor = |vt: &str, ref_a: &str, alt_a: &str| {
            let mut v = Variant::new();
            v.var_type = vt.to_string();
            v.ref_allele = ref_a.to_string();
            v.var_allele = alt_a.to_string();
            v.total_pos_cov = 40;
            v.pos_coverage = 12;
            v.fwd = 6;
            v.rev = 6;
            v.frequency = 0.30;
            v.mean_position = 30.0;
            v.mean_quality = 37.0;
            v.mean_mapping_quality = 60.0;
            v.hq_lq_ratio = 10.0;
            v.pstd = true;
            v
        };
        let mk_noise_normal = |vt: &str, ref_a: &str, alt_a: &str| {
            let mut v = Variant::new();
            v.var_type = vt.to_string();
            v.ref_allele = ref_a.to_string();
            v.var_allele = alt_a.to_string();
            v.total_pos_cov = 40;
            v.pos_coverage = 1;
            v.fwd = 1;
            v.rev = 0;
            v.ref_fwd_cov = 20;
            v.ref_rev_cov = 19;
            v.frequency = 0.025; // < 2 * lofreq (0.10)
            v.mean_position = 25.0;
            v.mean_quality = 14.0; // < base_qual (22.5) -> is_noise == true
            v.mean_mapping_quality = 60.0;
            v
        };

        let mut cfg_v12 = test_config();
        cfg_v12.compat = crate::config::COMPAT_V1_2;
        let mut cfg_v13 = test_config();
        cfg_v13.compat = crate::config::COMPAT_V1_3;

        for (vt, ref_a, alt_a) in [
            ("Deletion", "GTCA", "G"),
            ("Insertion", "G", "GTCA"),
            ("Complex", "GT", "AA"),
        ] {
            let t = mk_tumor(vt, ref_a, alt_a);
            let mut n12 = mk_noise_normal(vt, ref_a, alt_a);
            let mut n13 = n12.clone();
            assert_eq!(
                determinate_type(&cfg_v12, None, &t, &mut n12, &splice),
                LIKELY_SOMATIC,
                "frozen COMPAT_V1_2 must keep zeroed-normal {vt} as LikelySomatic"
            );
            assert_eq!(n12.pos_coverage, 0);
            assert_eq!(
                determinate_type(&cfg_v13, None, &t, &mut n13, &splice),
                STRONG_SOMATIC,
                "COMPAT_V1_3 must promote zeroed-normal concrete {vt} to StrongSomatic"
            );
            assert_eq!(n13.pos_coverage, 0);
        }

        // Symbolic SVs (`var_allele.contains('<')`) and empty `vartype` rows must stay excluded:
        for (vt, ref_a, alt_a) in [
            ("DEL", "G", "<DEL>"),
            ("DUP", "G", "<DUP>"),
            ("INV", "G", "<INV>"),
            ("Insertion", "G", "<INS>"),
            ("", "G", "G"),
        ] {
            let t = mk_tumor(vt, ref_a, alt_a);
            let mut n13 = mk_noise_normal(vt, ref_a, alt_a);
            assert_eq!(
                determinate_type(&cfg_v13, None, &t, &mut n13, &splice),
                LIKELY_SOMATIC,
                "Switch 56 must NOT promote symbolic/empty ({vt:?}, {alt_a:?}) to StrongSomatic"
            );
        }
    }

    /// Deep multi-allelic loci must resolve and update v2 alleles through a one-time
    /// description index instead of rescanning `variants` per lookup (O(alleles²)).
    /// `profile-counters` records the comparison count in profiling builds and the
    /// `#[cfg(test)]` fallback records it under plain `cargo test`, so this bound is
    /// enforced in both.
    #[test]
    fn allele_lookup_is_linear() {
        const ALLELES: usize = 64;
        let config = test_config();
        let splice = rustc_hash::FxHashSet::default();
        let mut v1 = Vars::new();
        let mut v2 = Vars::new();
        for i in 0..ALLELES {
            let desc = format!("A{i}");
            v1.variants.push(make_good_variant(&desc, "A", "G", 0.10));
            v2.variants.push(make_good_variant(&desc, "A", "G", 0.40));
        }
        let mut splice_cow = std::borrow::Cow::Borrowed(&splice);
        let mut results = Vec::new();
        let mut max_read_length = 100;
        let mut called_from_first_sample = rustc_hash::FxHashSet::default();
        crate::counters::reset_local();
        print_variations_from_first_sample_inner(
            &config,
            150,
            std::borrow::Cow::Owned(v1),
            std::borrow::Cow::Owned(v2),
            "chr1",
            &mut splice_cow,
            &mut results,
            None,
            &mut max_read_length,
            &mut called_from_first_sample,
        );
        let comparisons = crate::counters::get_local(crate::counters::Ctr::VarDescComparisons);
        assert_eq!(results.len(), ALLELES);
        assert!(
            comparisons <= 4 * ALLELES as u64,
            "description comparisons must stay linear in allele count, got {comparisons} for {ALLELES} alleles"
        );
    }

    /// Switch #63 (`somatic_likely_requires_tumor_af_gt_normal`): real-data cases from
    /// SEQC2 FFX_24h FFPE (`chr22:50220864 G>A`, `chr7:151312681 G>T`) and GIAB HG008
    /// (`chr8:133541080`), plus boundary tie, 1x normal error, high-VAF vs 1/2 normal,
    /// `is_noise` `StrongSomatic` preservation, and `NaN` fail-closed guards.
    #[test]
    fn test_switch63_somatic_likely_requires_tumor_af_gt_normal() {
        let splice = rustc_hash::FxHashSet::default();
        let mk_var = |vt: &str,
                      ref_a: &str,
                      alt_a: &str,
                      dp: i32,
                      vd: i32,
                      af: f64,
                      qmean: f64,
                      good_extras: bool| {
            let mut v = Variant::new();
            v.var_type = vt.to_string();
            v.ref_allele = ref_a.to_string();
            v.var_allele = alt_a.to_string();
            v.total_pos_cov = dp;
            v.pos_coverage = vd;
            v.hicnt = if good_extras { vd } else { 0 };
            v.fwd = (vd + 1) / 2;
            v.rev = vd - v.fwd;
            v.ref_fwd_cov = (dp - vd).max(0) / 2;
            v.ref_rev_cov = (dp - vd).max(0) - v.ref_fwd_cov;
            v.frequency = af;
            v.mean_position = if good_extras { 24.0 } else { 2.0 };
            v.mean_quality = qmean;
            v.mean_mapping_quality = if good_extras { 60.0 } else { 5.0 };
            v.hq_lq_ratio = if good_extras { 10.0 } else { 0.1 };
            v.pstd = good_extras;
            v.qstd = good_extras;
            v
        };

        let mut cfg_vj = test_config();
        cfg_vj.compat = crate::config::COMPAT_VARDICTJAVA_1_8_3;
        let mut cfg_v13 = test_config();
        cfg_v13.compat = crate::config::COMPAT_V1_3;
        let mut cfg_only = test_config();
        cfg_only.compat = crate::config::CompatProfile::only_switch(62).unwrap();
        let mut cfg_off = test_config();
        cfg_off.compat = crate::config::COMPAT_OFF;

        // 1. FFX_24h chr22:50220864 G>A (T=19/861=0.0221, N=6/270=0.0222):
        //    good normal -> Germline; bad normal -> AFDiff.
        let t_ffx = mk_var("SNV", "G", "A", 861, 19, 0.0221, 35.0, true);
        let n_ffx_good = mk_var("SNV", "G", "A", 270, 6, 0.0222, 35.0, true);
        let n_ffx_bad = mk_var("SNV", "G", "A", 270, 6, 0.0222, 35.0, false);
        for (lbl, cfg) in [("vj", &cfg_vj), ("v1.3", &cfg_v13)] {
            assert_eq!(
                determinate_type(cfg, None, &t_ffx, &mut n_ffx_good.clone(), &splice),
                LIKELY_SOMATIC,
                "{lbl} good normal chr22:50220864"
            );
            assert_eq!(
                determinate_type(cfg, None, &t_ffx, &mut n_ffx_bad.clone(), &splice),
                LIKELY_SOMATIC,
                "{lbl} bad normal chr22:50220864"
            );
        }
        for (lbl, cfg) in [("only_62", &cfg_only), ("off", &cfg_off)] {
            assert_eq!(
                determinate_type(cfg, None, &t_ffx, &mut n_ffx_good.clone(), &splice),
                GERMLINE,
                "{lbl} good normal chr22:50220864"
            );
            assert_eq!(
                determinate_type(cfg, None, &t_ffx, &mut n_ffx_bad.clone(), &splice),
                AF_DIFF,
                "{lbl} bad normal chr22:50220864"
            );
        }

        // 2. Exact tie (T=0.04, N=0.04, N_VD=3) -> Germline / AFDiff under COMPAT_OFF.
        let t_tie = mk_var("SNV", "G", "A", 75, 3, 0.04, 35.0, true);
        let n_tie_good = mk_var("SNV", "G", "A", 75, 3, 0.04, 35.0, true);
        let n_tie_bad = mk_var("SNV", "G", "A", 75, 3, 0.04, 35.0, false);
        assert_eq!(
            determinate_type(&cfg_off, None, &t_tie, &mut n_tie_good.clone(), &splice),
            GERMLINE
        );
        assert_eq!(
            determinate_type(&cfg_off, None, &t_tie, &mut n_tie_bad.clone(), &splice),
            AF_DIFF
        );

        // 3. 1x normal homozygous germline (FFX_24h chr7:151312681 G>T, T=23/23=1.0, N=1/1=1.0).
        let t_hom = mk_var("SNV", "G", "T", 23, 23, 1.0, 35.0, true);
        let n_hom_good = mk_var("SNV", "G", "T", 1, 1, 1.0, 35.0, true);
        let n_hom_bad = mk_var("SNV", "G", "T", 1, 1, 1.0, 35.0, false);
        assert_eq!(
            determinate_type(&cfg_v13, None, &t_hom, &mut n_hom_good.clone(), &splice),
            LIKELY_SOMATIC
        );
        // With min_reads=2, 1x normal fails is_good_var -> AFDiff; with min_reads=1 -> Germline.
        assert_eq!(
            determinate_type(&cfg_off, None, &t_hom, &mut n_hom_good.clone(), &splice),
            AF_DIFF
        );
        let mut cfg_off_mr1 = cfg_off.clone();
        cfg_off_mr1.min_reads = 1;
        assert_eq!(
            determinate_type(&cfg_off_mr1, None, &t_hom, &mut n_hom_good.clone(), &splice),
            GERMLINE
        );
        assert_eq!(
            determinate_type(&cfg_off, None, &t_hom, &mut n_hom_bad.clone(), &splice),
            AF_DIFF
        );

        // 4. Single normal error read at normal depth >= 3 (T=3/100=0.03, N=1/20=0.05 < 0.5).
        let t_err1 = mk_var("SNV", "G", "A", 100, 3, 0.03, 35.0, true);
        let n_err1 = mk_var("SNV", "G", "A", 20, 1, 0.05, 35.0, true);
        assert_eq!(
            determinate_type(&cfg_off, None, &t_err1, &mut n_err1.clone(), &splice),
            LIKELY_SOMATIC
        );

        // 5. High-VAF tumor vs 1/2 normal (T=15/20=0.75, N=1/2=0.50 -> T > N).
        let t_hi = mk_var("SNV", "G", "A", 20, 15, 0.75, 35.0, true);
        let n_half = mk_var("SNV", "G", "A", 2, 1, 0.50, 35.0, true);
        assert_eq!(
            determinate_type(&cfg_off, None, &t_hi, &mut n_half.clone(), &splice),
            LIKELY_SOMATIC
        );

        // 6. Real somatic TP with TiN (HG008 chr8:133541080, T=11/69=0.1594, N=4/88=0.0455).
        let t_h8 = mk_var("Complex", "GACAT", "TAAAC", 69, 11, 0.1594, 35.0, true);
        let n_h8 = mk_var("Complex", "GACAT", "TAAAC", 88, 4, 0.0455, 35.0, true);
        assert_eq!(
            determinate_type(&cfg_off, None, &t_h8, &mut n_h8.clone(), &splice),
            LIKELY_SOMATIC
        );

        // 7. Noisy normal (qmean=4.0, N_VD=2, T=0.03, N=0.04): is_noise still promotes to StrongSomatic.
        let t_noise = mk_var("SNV", "G", "A", 100, 3, 0.03, 35.0, true);
        let mut n_noise = mk_var("SNV", "G", "A", 50, 2, 0.04, 4.0, true);
        assert_eq!(
            determinate_type(&cfg_off, None, &t_noise, &mut n_noise, &splice),
            STRONG_SOMATIC
        );
        assert_eq!(n_noise.pos_coverage, 0);

        // 8. Non-finite (NaN) frequency in tumor or normal fails closed to Germline / AFDiff.
        let t_nan = mk_var("SNV", "G", "A", 100, 5, f64::NAN, 35.0, true);
        let n_nan_good = mk_var("SNV", "G", "A", 100, 3, f64::NAN, 35.0, true);
        let n_nan_bad = mk_var("SNV", "G", "A", 100, 3, f64::NAN, 35.0, false);
        assert_eq!(
            determinate_type(&cfg_off, None, &t_nan, &mut n_tie_good.clone(), &splice),
            GERMLINE
        );
        assert_eq!(
            determinate_type(&cfg_off, None, &t_tie, &mut n_nan_good.clone(), &splice),
            GERMLINE
        );
        assert_eq!(
            determinate_type(&cfg_off, None, &t_tie, &mut n_nan_bad.clone(), &splice),
            AF_DIFF
        );
    }

    #[test]
    fn pr2b_round2d_somatic_sv_metadata_does_not_leak_to_colocated_small_snv() {
        let region = Region {
            chr: "chr6".to_string(),
            start: Pos1(100),
            end: Pos1(200),
            gene: "TEST".to_string(),
            amplicon: None,
        };
        let splice = rustc_hash::FxHashSet::default();
        let mk_v = |pos: i32, end: i32, ref_a: &str, var_a: &str, desc: &str, vd: i32| {
            let mut v = Variant::new();
            v.start_pos = pos;
            v.end_pos = end;
            v.ref_allele = ref_a.to_string();
            v.var_allele = var_a.to_string();
            v.description = desc.to_string();
            v.var_type = v.var_type();
            v.total_pos_cov = 20;
            v.pos_coverage = vd;
            v.frequency = f64::from(vd) / 20.0;
            v.hi_freq = v.frequency;
            v.hicnt = vd;
            v.hicov = 20;
            v.mean_quality = 35.0;
            v.mean_position = 40.0;
            v.mean_mapping_quality = 60.0;
            v.ref_fwd_cov = 6;
            v.ref_rev_cov = 6;
            v.fwd = vd / 2;
            v.rev = vd - v.fwd;
            v.qstd = true;
            v.pstd = true;
            v.bias = "2;2".to_string();
            v.hq_lq_ratio = 6.0;
            v.nm = 0.5;
            v
        };
        let mut t_map = JavaHashMap::new();
        let mut t_vars = Vars::new();
        t_vars.sv = "3-0-1".to_string();
        t_vars.variants.push(mk_v(150, 150, "T", "C", "C", 6));
        t_vars
            .variants
            .push(mk_v(150, 1167, "G", "<DEL>", "-1017", 5));
        t_map.insert(150, t_vars);

        let n_map = JavaHashMap::new();
        let mut cfg_local = Config::default();
        cfg_local.sv_mode = crate::config::SvMode::Local;
        cfg_local.no_sv = false;
        let out_local =
            somatic_post_process(&cfg_local, &region, &t_map, &n_map, &splice, None, 150);
        let snv = out_local
            .iter()
            .find(|r| r.variant1.var_allele == "C")
            .unwrap();
        let del = out_local
            .iter()
            .find(|r| r.variant1.var_allele == "<DEL>")
            .unwrap();
        assert_eq!(snv.sv1, "");
        assert_eq!(del.sv1, "3-0-1");

        // Second-sample (`print_variations_from_second_sample`) must also isolate `sv2`.
        let empty_t = JavaHashMap::new();
        let mut n_only = JavaHashMap::new();
        let mut n_vars = Vars::new();
        n_vars.sv = "4-0-1".to_string();
        n_vars.variants.push(mk_v(150, 150, "T", "C", "C", 6));
        n_vars
            .variants
            .push(mk_v(150, 1167, "G", "<DEL>", "-1017", 5));
        n_only.insert(150, n_vars);
        let out_n =
            somatic_post_process(&cfg_local, &region, &empty_t, &n_only, &splice, None, 150);
        let snv_n = out_n.iter().find(|r| r.variant1.var_allele == "C").unwrap();
        let del_n = out_n
            .iter()
            .find(|r| r.variant1.var_allele == "<DEL>")
            .unwrap();
        assert_eq!(snv_n.sv2, "");
        assert_eq!(del_n.sv2, "4-0-1");
    }
}
