//! Opt-in Issue #185 (`Gate G`, `Switch #67`) pre-VCF soft-filter audit collector.
//!
//! Captures clean, post-realignment `is_good_var` hard-dropped candidates across simple,
//! amplicon, and paired somatic post-processing into a bounded, deterministic side-channel
//! without mutating the primary calling stream, `LearnedOrientationPriors`, or `ClusterNbp`
//! state, guaranteeing exact `PASS`-invariance when enabled and 100% byte-identical output
//! on frozen tiers (`vardictjava`, `v1.1`, `v1.2`, `v1.3`).

use std::collections::{BTreeMap, BTreeSet};
use std::sync::{Arc, Mutex, OnceLock};

use crate::config::Config;
use crate::counters::{SvCapCategory, SvCapTelemetry};
use crate::postprocess::somatic::SomaticVariant;
use crate::reference::Reference;
use crate::regions::Region;
use crate::types::{round_half_even_compat, Pos1};
use crate::variations::Variant;

/// VCF header declaration emitted when `Switch #67` (`pre_vcf_drop_enabled()`) is active.
pub const PRE_VCF_DROP_FILTER_HEADER: &str = r#"##FILTER=<ID=PreVcfDrop,Description="Pre-VCF hard-dropped is_good_var candidate retained as soft FILTER under --compat=off (Issue #185)">"#;

/// Maximum rescued audit candidates retained per engine run.
/// Memory scales with full `SomaticVariant` heap payloads (`variant1` + optional `variant2` +
/// flanking sequences + `BTreeMap` keys), not a flat 64 MiB cap; use `--pass-only` on
/// extreme-variant-count deep WGS cohorts to skip retention entirely.
pub const MAX_AUDIT_RECORDS_TOTAL: usize = 200_000;

/// Single-sample/paired deduplication key `(POS, REF, ALT)`.
type AuditKey = (i32, String, String);

/// Owning split-tile interval tuple `(tile_start, tile_end, original_start, original_end)`.
pub type TileOwnerRange = (Pos1, Pos1, Pos1, Pos1);

#[derive(Clone, Debug)]
struct StoredSingleAudit {
    variant: Variant,
    region: Region,
    amp: Option<(i32, i32, i32, bool)>,
    score_af_4dp: f64,
    score_vd: i32,
}

#[derive(Clone, Debug)]
struct StoredPairedAudit {
    sv: SomaticVariant,
    score_af_4dp: f64,
    score_vd: i32,
}

#[derive(Default, Debug)]
struct AuditInner {
    total_stored: usize,
    cap_examples_emitted: usize,
    single_by_chr: BTreeMap<String, BTreeMap<AuditKey, StoredSingleAudit>>,
    paired_by_chr: BTreeMap<String, BTreeMap<AuditKey, StoredPairedAudit>>,
}

/// Thread-safe per-run collector for Issue #185 `FILTER=PreVcfDrop` soft-filtered candidates.
#[derive(Debug)]
pub struct PreVcfAuditCollector {
    paired_mode: bool,
    sv_caps: OnceLock<Arc<SvCapTelemetry>>,
    inner: Mutex<AuditInner>,
}

#[inline]
fn is_valid_acgtn_seq(s: &str, allow_n: bool) -> bool {
    !s.is_empty()
        && s.bytes()
            .all(|b| matches!(b, b'A' | b'C' | b'G' | b'T') || (allow_n && b == b'N'))
}

#[inline]
fn is_valid_alt_allele(alt: &str, ref_allele: &str) -> bool {
    if alt.is_empty() || alt == ref_allele {
        return false;
    }
    if matches!(alt, "<DEL>" | "<DUP>" | "<INV>" | "<INS>") {
        return true;
    }
    is_valid_acgtn_seq(alt, true)
}

fn matches_fasta_reference(
    ref_ctx: Option<(&Reference, &str, i32)>,
    start_pos: i32,
    ref_allele: &str,
) -> bool {
    let Some((reference, chr, chr_len)) = ref_ctx else {
        return true;
    };
    if start_pos < 1 || start_pos > chr_len {
        return false;
    }
    for (offset, expected_byte) in ref_allele.bytes().enumerate() {
        let Ok(off_i32) = i32::try_from(offset) else {
            return false;
        };
        let Some(pos) = start_pos.checked_add(off_i32) else {
            return false;
        };
        if pos < 1 || pos > chr_len {
            return false;
        }
        let Ok(pos_u32) = u32::try_from(pos) else {
            return false;
        };
        if let Some(actual_raw) = reference.get_base(chr, pos_u32) {
            if !actual_raw.eq_ignore_ascii_case(&expected_byte) {
                return false;
            }
        } else {
            return false;
        }
    }
    true
}

fn sanitize_and_reconcile_variant(v: &mut Variant, exact_tie: bool) {
    if v.var_type.is_empty() {
        let vt = v.var_type_cow();
        v.var_type = vt.into_owned();
    }
    let vd_in = v.pos_coverage.max(1);
    let (vd, fwd, rev, hicnt, locnt) =
        crate::tovars::reconcile_strand_and_hq(vd_in, v.fwd, v.rev, v.hicnt);
    v.pos_coverage = vd;
    v.fwd = fwd;
    v.rev = rev;
    v.hicnt = hicnt;
    v.hicov = v.hicov.max(hicnt).max(0);
    v.hq_lq_ratio = f64::from(hicnt) / if locnt != 0 { f64::from(locnt) } else { 0.5 };
    v.ref_fwd_cov = v.ref_fwd_cov.max(0);
    v.ref_rev_cov = v.ref_rev_cov.max(0);
    let rd = v.ref_fwd_cov.saturating_add(v.ref_rev_cov);
    v.total_pos_cov = v.total_pos_cov.max(rd.saturating_add(vd)).max(vd);
    v.frequency = if v.total_pos_cov > 0 {
        round_half_even_compat(
            (f64::from(vd) / f64::from(v.total_pos_cov)).clamp(0.0, 1.0),
            4,
            exact_tie,
        )
    } else {
        0.0
    };
    v.hi_freq = if v.hicov > 0 && v.hicnt > 0 {
        (f64::from(v.hicnt) / f64::from(v.hicov)).clamp(0.0, 1.0)
    } else {
        0.0
    };
    let (af1, af2) = crate::tovars::clamp_orientation_pair(v.f1r2, v.f2r1, vd);
    v.f1r2 = af1;
    v.f2r1 = af2;
    let (rf1, rf2) = crate::tovars::clamp_orientation_pair(v.ref_f1r2, v.ref_f2r1, rd);
    v.ref_f1r2 = rf1;
    v.ref_f2r1 = rf2;
    if !v.mean_position.is_finite() || v.mean_position < 0.0 {
        v.mean_position = 0.0;
    }
    if !v.mean_quality.is_finite() || v.mean_quality < 0.0 {
        v.mean_quality = 0.0;
    }
    if !v.mean_mapping_quality.is_finite() || v.mean_mapping_quality < 0.0 {
        v.mean_mapping_quality = 0.0;
    }
    if !v.nm.is_finite() || v.nm < 0.0 {
        v.nm = 0.0;
    }
    if v.end_pos < v.start_pos {
        v.end_pos = v.start_pos;
    }
}

fn within_region_and_bounds(
    v: &Variant,
    region: &Region,
    strict_bounds: Option<&[(i32, i32)]>,
    allow_padded_sv: bool,
) -> bool {
    if v.start_pos < 1 || v.null_record {
        return false;
    }
    if v.var_allele.starts_with('<') && v.end_pos <= v.start_pos {
        return false;
    }
    let reg_start = i32::try_from(region.start.0.max(1)).unwrap_or(i32::MAX);
    let reg_end = i32::try_from(region.end.0).unwrap_or(i32::MAX);
    let min_allowed = if allow_padded_sv && v.var_allele.starts_with('<') {
        reg_start.saturating_sub(1).max(1)
    } else {
        reg_start
    };
    if v.start_pos < min_allowed || v.start_pos > reg_end {
        return false;
    }
    if let Some(bounds) = strict_bounds {
        if !crate::variant_within_strict_bounds(bounds, v, allow_padded_sv) {
            return false;
        }
    }
    true
}

impl PreVcfAuditCollector {
    /// Construct a new thread-safe collector for single/amplicon (`paired_mode = false`)
    /// or paired tumor/normal somatic (`paired_mode = true`) VCF output.
    #[inline]
    pub fn new(paired_mode: bool) -> Self {
        Self {
            paired_mode,
            sv_caps: OnceLock::new(),
            inner: Mutex::new(AuditInner::default()),
        }
    }

    /// Attach run-level [`SvCapTelemetry`] so hitting `MAX_AUDIT_RECORDS_TOTAL` emits
    /// transparent `SvCapCategory::PreVcfDropAuditCapped` warnings (`stderr` + `--stats-json`).
    #[inline]
    pub fn attach_sv_caps(&self, sv_caps: Arc<SvCapTelemetry>) {
        let _ = self.sv_caps.set(sv_caps);
    }

    #[inline]
    pub const fn is_paired_mode(&self) -> bool {
        self.paired_mode
    }

    #[inline]
    fn cap_reached(&self) -> bool {
        self.inner
            .lock()
            .is_ok_and(|g| g.total_stored >= MAX_AUDIT_RECORDS_TOTAL)
    }

    #[inline]
    fn record_capped(&self, chr: &str, pos: i32) {
        if let Some(tel) = self.sv_caps.get() {
            let emit_locus = self.inner.lock().ok().is_some_and(|mut g| {
                if g.cap_examples_emitted < crate::counters::MAX_SV_CAP_EXAMPLE_LOCI {
                    g.cap_examples_emitted = g.cap_examples_emitted.saturating_add(1);
                    true
                } else {
                    false
                }
            });
            if emit_locus {
                let locus = format!("{chr}:{pos}-{pos}");
                tel.record(SvCapCategory::PreVcfDropAuditCapped, 1, Some(&locus));
            } else {
                tel.record(SvCapCategory::PreVcfDropAuditCapped, 1, None);
            }
        }
    }

    /// Fast pre-normalization gate checking whether a dropped `is_good_var` candidate may
    /// qualify after left-alignment; allows non-SNV alleles through when a hotspot catalog
    /// is active so left-aligned hotspot indels/MNVs are checked post-normalization.
    #[inline]
    pub fn may_accept_pre_norm(&self, v: &Variant, config: &Config, chr: Option<&str>) -> bool {
        if v.null_record || v.pos_coverage < 1 {
            return false;
        }
        if config.hotspot_catalog.is_some() && (v.ref_allele.len() != 1 || v.var_allele.len() != 1)
        {
            return true;
        }
        self.accepts_candidate_support(v, config, chr)
    }

    /// Fast zero-allocation pre-filter checking whether a dropped `is_good_var` candidate
    /// meets the configured `-r`/`-f` candidate-generation floor (or hotspot/duplex exemption).
    #[inline]
    pub fn accepts_candidate_support(
        &self,
        v: &Variant,
        config: &Config,
        chr: Option<&str>,
    ) -> bool {
        if v.null_record || v.pos_coverage < 1 {
            return false;
        }
        if v.is_hotspot || v.duplex_cnt > 0 {
            return true;
        }
        if let (Some(c), Some(ref hc)) = (chr, &config.hotspot_catalog) {
            if hc.matches_cpra(c, v.start_pos, &v.ref_allele, &v.var_allele) {
                return true;
            }
        }
        let min_vd = i32::try_from(config.min_reads.max(1)).unwrap_or(i32::MAX);
        if v.hicnt < 1 || v.pos_coverage < min_vd {
            return false;
        }
        let min_freq = config.freq.max(0.0);
        if min_freq > 0.0 {
            let denom = v.total_pos_cov.max(v.pos_coverage);
            if denom <= 0 {
                return false;
            }
            let raw_af = f64::from(v.pos_coverage) / f64::from(denom);
            if raw_af + 1e-9 < min_freq {
                return false;
            }
        }
        true
    }

    /// Capture a dropped single-sample or amplicon `is_good_var` [`Variant`] while keeping
    /// owning-tile boundary invariance (`owner_range`), real `region`/`strict_bounds`,
    /// `hp1`/`hp2`/`ref_hp1`/`ref_hp2`/`dom_ps`, and `plat_stats` intact.
    #[expect(
        clippy::too_many_arguments,
        reason = "capture threads origin coordinate, reference context, strict bounds, split-tile ownership, and optional amplicon counts"
    )]
    pub fn capture_variant(
        &self,
        origin_pos: i32,
        mut v: Variant,
        region: &Region,
        config: &Config,
        ref_ctx: Option<(&Reference, &str, i32)>,
        strict_bounds: Option<&[(i32, i32)]>,
        owner_range: Option<TileOwnerRange>,
        amp: Option<(i32, i32, i32, bool)>,
    ) {
        if self.paired_mode {
            return;
        }
        if let Some((ts, te, os, oe)) = owner_range {
            if !crate::tile_owns_pos(origin_pos, ts, te, os, oe) {
                return;
            }
        }
        if crate::postprocess::somatic::is_suppressed_weak_split_inv(config, &v) {
            return;
        }
        if self.cap_reached() {
            self.record_capped(&region.chr, v.start_pos);
            return;
        }
        if !self.may_accept_pre_norm(&v, config, Some(&region.chr)) {
            return;
        }

        let vt = v.var_type_cow();
        if v.var_type != vt.as_ref() {
            v.var_type.clear();
            v.var_type.push_str(&vt);
        }
        let do_left_align = crate::variations::canonical_left_align_enabled(config);
        let refresh_vt = config.compat.recompute_vartype_after_adj_complex;
        let indel_only_shift3 = config.compat.indel_only_shift3;
        v.normalize_postprocess(ref_ctx, do_left_align, refresh_vt, indel_only_shift3);
        if let Some(ref hc) = config.hotspot_catalog {
            v.is_hotspot |= hc.matches_cpra(&region.chr, v.start_pos, &v.ref_allele, &v.var_allele);
        }
        if !self.accepts_candidate_support(&v, config, Some(&region.chr)) {
            return;
        }

        if !is_valid_acgtn_seq(&v.ref_allele, false)
            || crate::output::vcf::perl_row_skipped(&v.ref_allele)
            || !is_valid_alt_allele(&v.var_allele, &v.ref_allele)
        {
            return;
        }
        if !matches_fasta_reference(ref_ctx, v.start_pos, &v.ref_allele) {
            return;
        }
        let allow_padded_sv = config.compat.canonical_sv_vcf_anchoring;
        if !within_region_and_bounds(&v, region, strict_bounds, allow_padded_sv) {
            return;
        }

        let exact_tie = config.compat.exact_binary_half_even;
        sanitize_and_reconcile_variant(&mut v, exact_tie);
        self.insert_single_clean(region, v, amp, exact_tie);
    }

    /// Capture a dropped paired tumor/normal `is_good_var` [`SomaticVariant`] while rejecting
    /// suppressed weak/long unpaired split-only `<INV>` (`Switch #60`/`#62`), honoring
    /// `owner_range`, and deduplicating `(POS, REF, ALT)`.
    #[expect(
        clippy::too_many_arguments,
        reason = "paired capture threads origin coordinate, reference context, strict bounds, and split-tile ownership"
    )]
    pub fn capture_somatic_variant(
        &self,
        origin_pos: i32,
        mut sv: SomaticVariant,
        region: &Region,
        config: &Config,
        ref_ctx: Option<(&Reference, &str, i32)>,
        strict_bounds: Option<&[(i32, i32)]>,
        owner_range: Option<TileOwnerRange>,
    ) {
        if !self.paired_mode || sv.variant1.null_record {
            return;
        }
        if let Some((ts, te, os, oe)) = owner_range {
            if !crate::tile_owns_pos(origin_pos, ts, te, os, oe) {
                return;
            }
        }
        if crate::postprocess::somatic::is_suppressed_somatic_weak_split_inv(config, &sv) {
            return;
        }
        if self.cap_reached() {
            self.record_capped(&region.chr, sv.variant1.start_pos);
            return;
        }
        let v1_pre = self.may_accept_pre_norm(&sv.variant1, config, Some(&region.chr));
        let v2_pre = sv.variant2.as_ref().is_some_and(|v2| {
            v2.ref_allele != v2.var_allele
                && self.may_accept_pre_norm(v2, config, Some(&region.chr))
        });
        if !v1_pre && !v2_pre {
            return;
        }

        let vt1 = sv.variant1.var_type_cow();
        if sv.variant1.var_type != vt1.as_ref() {
            sv.variant1.var_type.clear();
            sv.variant1.var_type.push_str(&vt1);
        }
        if let Some(ref mut v2) = sv.variant2 {
            if v2.pos_coverage > 0 && v2.ref_allele != v2.var_allele {
                let vt2 = v2.var_type_cow();
                if v2.var_type != vt2.as_ref() {
                    v2.var_type.clear();
                    v2.var_type.push_str(&vt2);
                }
            }
        }
        let do_left_align = crate::variations::canonical_left_align_enabled(config);
        let refresh_vt = config.compat.recompute_vartype_after_adj_complex;
        let indel_only_shift3 = config.compat.indel_only_shift3;
        sv.variant1
            .normalize_postprocess(ref_ctx, do_left_align, refresh_vt, indel_only_shift3);
        if let Some(ref mut v2) = sv.variant2 {
            if v2.pos_coverage > 0 && v2.ref_allele != v2.var_allele {
                v2.normalize_postprocess(ref_ctx, do_left_align, refresh_vt, indel_only_shift3);
            }
        }
        if let Some(ref hc) = config.hotspot_catalog {
            sv.variant1.is_hotspot |= hc.matches_cpra(
                &region.chr,
                sv.variant1.start_pos,
                &sv.variant1.ref_allele,
                &sv.variant1.var_allele,
            );
            if let Some(ref mut v2) = sv.variant2 {
                if v2.pos_coverage > 0 && v2.ref_allele != v2.var_allele {
                    v2.is_hotspot |=
                        hc.matches_cpra(&region.chr, v2.start_pos, &v2.ref_allele, &v2.var_allele);
                }
            }
        }
        let v1_ok = self.accepts_candidate_support(&sv.variant1, config, Some(&region.chr));
        let v2_ok = sv.variant2.as_ref().is_some_and(|v2| {
            v2.ref_allele != v2.var_allele
                && self.accepts_candidate_support(v2, config, Some(&region.chr))
        });
        if !v1_ok && !v2_ok {
            return;
        }

        if !is_valid_acgtn_seq(&sv.variant1.ref_allele, false)
            || crate::output::vcf::perl_row_skipped(&sv.variant1.ref_allele)
            || !is_valid_alt_allele(&sv.variant1.var_allele, &sv.variant1.ref_allele)
        {
            return;
        }
        if !matches_fasta_reference(ref_ctx, sv.variant1.start_pos, &sv.variant1.ref_allele) {
            return;
        }
        let allow_padded_sv = config.compat.canonical_sv_vcf_anchoring;
        if !within_region_and_bounds(&sv.variant1, region, strict_bounds, allow_padded_sv) {
            return;
        }

        let exact_tie = config.compat.exact_binary_half_even;
        if sv.variant1.pos_coverage > 0 {
            sanitize_and_reconcile_variant(&mut sv.variant1, exact_tie);
        } else {
            sv.variant1.pos_coverage = 0;
            let rd1 = sv
                .variant1
                .ref_fwd_cov
                .max(0)
                .saturating_add(sv.variant1.ref_rev_cov.max(0));
            sv.variant1.total_pos_cov = sv.variant1.total_pos_cov.max(rd1).max(0);
            sv.variant1.frequency = 0.0;
        }
        if let Some(ref mut v2) = sv.variant2 {
            if v2.pos_coverage > 0 && v2.ref_allele != v2.var_allele {
                sanitize_and_reconcile_variant(v2, exact_tie);
            } else {
                v2.pos_coverage = v2.pos_coverage.max(0);
                let rd2 = v2.ref_fwd_cov.max(0).saturating_add(v2.ref_rev_cov.max(0));
                v2.total_pos_cov = v2.total_pos_cov.max(rd2.saturating_add(v2.pos_coverage));
            }
        }
        self.insert_paired_clean(&region.chr, sv, exact_tie);
    }

    fn insert_single_clean(
        &self,
        region: &Region,
        variant: Variant,
        amp: Option<(i32, i32, i32, bool)>,
        exact_tie: bool,
    ) {
        let mut capped_pos: Option<i32> = None;
        {
            let Ok(mut guard) = self.inner.lock() else {
                return;
            };
            let key = (
                variant.start_pos,
                variant.ref_allele.clone(),
                variant.var_allele.clone(),
            );
            let af_4dp = round_half_even_compat(variant.frequency, 4, exact_tie);
            let vd = variant.pos_coverage;
            let already_exists = guard
                .single_by_chr
                .get(&region.chr)
                .is_some_and(|m| m.contains_key(&key));
            if !already_exists && guard.total_stored >= MAX_AUDIT_RECORDS_TOTAL {
                capped_pos = Some(variant.start_pos);
            } else {
                let chr_map = guard.single_by_chr.entry(region.chr.clone()).or_default();
                let cand = StoredSingleAudit {
                    variant,
                    region: Region {
                        chr: region.chr.clone(),
                        start: Pos1(region.start.0),
                        end: Pos1(region.end.0),
                        gene: region.gene.clone(),
                        amplicon: None,
                    },
                    amp,
                    score_af_4dp: af_4dp,
                    score_vd: vd,
                };
                match chr_map.entry(key) {
                    std::collections::btree_map::Entry::Vacant(e) => {
                        e.insert(cand);
                        guard.total_stored = guard.total_stored.saturating_add(1);
                    }
                    std::collections::btree_map::Entry::Occupied(mut e) => {
                        let prev = e.get();
                        if (af_4dp, vd) > (prev.score_af_4dp, prev.score_vd) {
                            e.insert(cand);
                        }
                    }
                }
            }
        }
        if let Some(pos) = capped_pos {
            self.record_capped(&region.chr, pos);
        }
    }

    fn insert_paired_clean(&self, chr: &str, sv: SomaticVariant, exact_tie: bool) {
        let mut capped_pos: Option<i32> = None;
        {
            let Ok(mut guard) = self.inner.lock() else {
                return;
            };
            let key = (
                sv.variant1.start_pos,
                sv.variant1.ref_allele.clone(),
                sv.variant1.var_allele.clone(),
            );
            let score_var = if sv.variant1.pos_coverage > 0 {
                &sv.variant1
            } else {
                sv.variant2.as_ref().unwrap_or(&sv.variant1)
            };
            let af_4dp = round_half_even_compat(score_var.frequency, 4, exact_tie);
            let vd = score_var.pos_coverage;
            let already_exists = guard
                .paired_by_chr
                .get(chr)
                .is_some_and(|m| m.contains_key(&key));
            if !already_exists && guard.total_stored >= MAX_AUDIT_RECORDS_TOTAL {
                capped_pos = Some(sv.variant1.start_pos);
            } else {
                let chr_map = guard.paired_by_chr.entry(chr.to_string()).or_default();
                let cand = StoredPairedAudit {
                    sv,
                    score_af_4dp: af_4dp,
                    score_vd: vd,
                };
                match chr_map.entry(key) {
                    std::collections::btree_map::Entry::Vacant(e) => {
                        e.insert(cand);
                        guard.total_stored = guard.total_stored.saturating_add(1);
                    }
                    std::collections::btree_map::Entry::Occupied(mut e) => {
                        let prev = e.get();
                        if (af_4dp, vd) > (prev.score_af_4dp, prev.score_vd) {
                            e.insert(cand);
                        }
                    }
                }
            }
        }
        if let Some(pos) = capped_pos {
            self.record_capped(chr, pos);
        }
    }

    /// Return all chromosomes carrying rescued single-sample records.
    pub fn rescued_single_chromosomes(&self) -> Vec<String> {
        let Ok(guard) = self.inner.lock() else {
            return Vec::new();
        };
        guard.single_by_chr.keys().cloned().collect()
    }

    /// Return all chromosomes carrying rescued paired somatic records.
    pub fn rescued_paired_chromosomes(&self) -> Vec<String> {
        let Ok(guard) = self.inner.lock() else {
            return Vec::new();
        };
        guard.paired_by_chr.keys().cloned().collect()
    }

    /// Format and drain rescued single-sample lines for `chr` in ascending coordinate order.
    pub fn drain_formatted_single_for_chr(
        &self,
        chr: &str,
        config: &Config,
        learned_state: Option<&(crate::orientation::LearnedOrientationPriors, f64)>,
    ) -> Vec<(i32, String, String, String)> {
        let entries = {
            let Ok(mut guard) = self.inner.lock() else {
                return Vec::new();
            };
            guard.single_by_chr.remove(chr).unwrap_or_default()
        };
        let mut out = Vec::with_capacity(entries.len());
        for ((pos, ref_a, var_a), item) in entries {
            let line = crate::output::vcf::format_rescued_single_audit_line(
                &item.variant,
                &item.region,
                config,
                item.amp,
                learned_state,
            );
            if !line.is_empty() {
                out.push((pos, ref_a, var_a, line));
            }
        }
        out
    }

    /// Format and drain rescued paired somatic lines for `chr` in ascending coordinate order.
    pub fn drain_formatted_paired_for_chr(
        &self,
        chr: &str,
        config: &Config,
        learned_state: Option<&(crate::orientation::LearnedOrientationPriors, f64)>,
    ) -> Vec<(i32, String, String, String)> {
        let entries = {
            let Ok(mut guard) = self.inner.lock() else {
                return Vec::new();
            };
            guard.paired_by_chr.remove(chr).unwrap_or_default()
        };
        let mut out = Vec::with_capacity(entries.len());
        for ((pos, ref_a, var_a), item) in entries {
            let line = crate::output::vcf::format_rescued_paired_audit_line(
                &item.sv,
                chr,
                config,
                learned_state,
            );
            if !line.is_empty() {
                out.push((pos, ref_a, var_a, line));
            }
        }
        out
    }
}

/// Order unvisited rescued chromosomes strictly by `vcf_contigs` order first,
/// then any remaining rescued chromosomes lexicographically.
pub fn remaining_chromosomes_in_contig_order(
    remaining: Vec<String>,
    vcf_contigs: Option<&[(String, Option<u64>)]>,
    seen: &BTreeSet<String>,
) -> Vec<String> {
    let rem_set: BTreeSet<&str> = remaining
        .iter()
        .filter(|c| !seen.contains(*c))
        .map(String::as_str)
        .collect();
    if rem_set.is_empty() {
        return Vec::new();
    }
    let mut ordered = Vec::with_capacity(rem_set.len());
    let mut emitted: BTreeSet<&str> = BTreeSet::new();
    if let Some(contigs) = vcf_contigs {
        for (c, _) in contigs {
            if rem_set.contains(c.as_str()) && emitted.insert(c.as_str()) {
                ordered.push(c.clone());
            }
        }
    }
    for c in rem_set {
        if emitted.insert(c) {
            ordered.push(c.to_string());
        }
    }
    ordered
}

/// Plan rescued-only chromosome draining aligned strictly with
/// `crate::output::vcf::reorder_chromosomes_with_compat` so primary chromosomes are never
/// prematurely drained (avoiding split-contig VCF corruption when `.fai` differs from
/// karyotype order, e.g., UCSC `hg19.fa` placing `chrM` before `chr1`).
pub fn plan_rescued_chromosome_order(
    primary_chrs: &[String],
    rescued_chrs: Vec<String>,
    vcf_contigs: Option<&[(String, Option<u64>)]>,
    preserve_mixed: bool,
) -> (Vec<String>, BTreeMap<String, usize>) {
    let primary_set: BTreeSet<&str> = primary_chrs.iter().map(String::as_str).collect();
    let rescued_only_pre = remaining_chromosomes_in_contig_order(
        rescued_chrs
            .into_iter()
            .filter(|c| !primary_set.contains(c.as_str()))
            .collect(),
        vcf_contigs,
        &BTreeSet::new(),
    );
    let mut all_chrs: Vec<&str> = Vec::with_capacity(primary_chrs.len() + rescued_only_pre.len());
    for c in primary_chrs {
        all_chrs.push(c.as_str());
    }
    for c in &rescued_only_pre {
        all_chrs.push(c.as_str());
    }
    let unified = crate::output::vcf::reorder_chromosomes_with_compat(&all_chrs, preserve_mixed);
    let mut rank: BTreeMap<String, usize> = BTreeMap::new();
    let mut pending: Vec<String> = Vec::with_capacity(rescued_only_pre.len());
    let mut queued: BTreeSet<String> = BTreeSet::new();
    for (idx, c) in unified.into_iter().enumerate() {
        rank.insert(c.clone(), idx);
        if !primary_set.contains(c.as_str()) && queued.insert(c.clone()) {
            pending.push(c);
        }
    }
    for c in rescued_only_pre {
        if queued.insert(c.clone()) {
            pending.push(c);
        }
    }
    (pending, rank)
}

/// Parse `(POS, REF, ALT)` from a formatted VCF data line.
pub fn parse_vcf_line_pos_ref_alt(line: &str) -> Option<(i32, String, String)> {
    let mut cols = line.split('\t');
    let _chrom = cols.next()?;
    let pos = cols.next()?.parse::<i32>().ok()?;
    let _id = cols.next()?;
    let ref_a = cols.next()?.to_string();
    let alt_a = cols.next()?.to_string();
    Some((pos, ref_a, alt_a))
}

/// Bounded-memory per-chromosome merger that streams `(POS, REF, ALT)`-deduplicated rescued
/// `PreVcfDrop` lines alongside primary lines with `O(alleles at 1 position)` holdback when
/// `stream_monotonic` is enabled (falling back cleanly to per-chromosome sorting otherwise).
pub struct StreamingChrMerger {
    rescued: std::collections::VecDeque<(i32, String, String, String)>,
    stream_monotonic: bool,
    cur_pos: Option<i32>,
    cur_primary: Vec<String>,
    fallback_primary: Vec<String>,
}

impl StreamingChrMerger {
    pub fn new(rescued: Vec<(i32, String, String, String)>, stream_monotonic: bool) -> Self {
        Self {
            rescued: rescued.into_iter().collect(),
            stream_monotonic,
            cur_pos: None,
            cur_primary: Vec::new(),
            fallback_primary: Vec::new(),
        }
    }

    pub fn push_primary<E>(
        &mut self,
        line: String,
        mut emit: impl FnMut(&str) -> Result<(), E>,
    ) -> Result<(), E> {
        if !self.stream_monotonic {
            if self.rescued.is_empty() {
                return emit(&line);
            }
            self.fallback_primary.push(line);
            return Ok(());
        }
        if self.rescued.is_empty() && self.cur_primary.is_empty() {
            return emit(&line);
        }
        let pos = parse_vcf_line_pos_ref_alt(&line)
            .map(|(p, _, _)| p)
            .unwrap_or(i32::MAX);
        match self.cur_pos {
            None => {
                self.cur_pos = Some(pos);
                self.cur_primary.push(line);
            }
            Some(cp) if pos == cp => {
                self.cur_primary.push(line);
            }
            Some(cp) if pos > cp => {
                self.flush_cur_pos_group(cp, &mut emit)?;
                self.cur_pos = Some(pos);
                self.cur_primary.push(line);
            }
            Some(_) => {
                // Defensive non-regression fallback: keep primary ordering intact.
                emit(&line)?;
            }
        }
        Ok(())
    }

    fn flush_cur_pos_group<E>(
        &mut self,
        cp: i32,
        emit: &mut impl FnMut(&str) -> Result<(), E>,
    ) -> Result<(), E> {
        while let Some((r_pos, _, _, _)) = self.rescued.front() {
            if *r_pos < cp {
                if let Some((_, _, _, r_line)) = self.rescued.pop_front() {
                    emit(&r_line)?;
                }
            } else {
                break;
            }
        }
        let mut pkeys: BTreeSet<(String, String)> = BTreeSet::new();
        for p_line in self.cur_primary.drain(..) {
            if let Some((_, r, a)) = parse_vcf_line_pos_ref_alt(&p_line) {
                pkeys.insert((r, a));
            }
            emit(&p_line)?;
        }
        while let Some((r_pos, _, _, _)) = self.rescued.front() {
            if *r_pos == cp {
                if let Some((_, r, a, r_line)) = self.rescued.pop_front() {
                    if !pkeys.contains(&(r, a)) {
                        emit(&r_line)?;
                    }
                }
            } else {
                break;
            }
        }
        Ok(())
    }

    pub fn finish<E>(mut self, mut emit: impl FnMut(&str) -> Result<(), E>) -> Result<(), E> {
        if !self.stream_monotonic {
            let rescued_vec: Vec<_> = self.rescued.into_iter().collect();
            let merged = merge_chr_primary_and_rescued_lines(self.fallback_primary, rescued_vec);
            for line in merged {
                emit(&line)?;
            }
            return Ok(());
        }
        if let Some(cp) = self.cur_pos.take() {
            self.flush_cur_pos_group(cp, &mut emit)?;
        }
        for (_, _, _, r_line) in self.rescued {
            emit(&r_line)?;
        }
        Ok(())
    }
}

/// Merge primary VCF lines for one chromosome with rescued soft-`FILTER` lines,
/// suppressing any `(POS, REF, ALT)` already emitted in the primary stream and
/// preserving exact primary intra-position order and non-decreasing `POS`.
pub fn merge_chr_primary_and_rescued_lines(
    primary_lines: Vec<String>,
    rescued: Vec<(i32, String, String, String)>,
) -> Vec<String> {
    if rescued.is_empty() {
        return primary_lines;
    }
    let mut primary_keys: BTreeSet<(i32, String, String)> = BTreeSet::new();
    let mut primary_with_pos: Vec<(i32, String)> = Vec::with_capacity(primary_lines.len());
    for line in primary_lines {
        if let Some((pos, r, a)) = parse_vcf_line_pos_ref_alt(&line) {
            primary_keys.insert((pos, r, a));
            primary_with_pos.push((pos, line));
        } else {
            primary_with_pos.push((i32::MAX, line));
        }
    }

    let mut filtered_rescued: Vec<(i32, String)> = Vec::with_capacity(rescued.len());
    for (pos, r, a, line) in rescued {
        if !primary_keys.contains(&(pos, r, a)) {
            filtered_rescued.push((pos, line));
        }
    }
    merge_pos_ordered_lines(primary_with_pos, filtered_rescued)
}

fn merge_pos_ordered_lines(
    primary_with_pos: Vec<(i32, String)>,
    filtered_rescued: Vec<(i32, String)>,
) -> Vec<String> {
    if filtered_rescued.is_empty() {
        return primary_with_pos.into_iter().map(|(_, l)| l).collect();
    }

    let primary_is_monotonic = primary_with_pos
        .windows(2)
        .all(|w| match (w.first(), w.get(1)) {
            (Some((p0, _)), Some((p1, _))) => p0 <= p1,
            _ => true,
        });

    if primary_is_monotonic {
        let mut merged = Vec::with_capacity(primary_with_pos.len() + filtered_rescued.len());
        let mut r_iter = filtered_rescued.into_iter().peekable();
        for (p_pos, p_line) in primary_with_pos {
            while let Some((r_pos, _)) = r_iter.peek() {
                if *r_pos < p_pos {
                    if let Some((_, r_line)) = r_iter.next() {
                        merged.push(r_line);
                    }
                } else {
                    break;
                }
            }
            merged.push(p_line);
        }
        for (_, r_line) in r_iter {
            merged.push(r_line);
        }
        merged
    } else {
        let mut combined: Vec<(i32, u8, usize, String)> =
            Vec::with_capacity(primary_with_pos.len() + filtered_rescued.len());
        for (idx, (pos, line)) in primary_with_pos.into_iter().enumerate() {
            combined.push((pos, 0, idx, line));
        }
        for (idx, (pos, line)) in filtered_rescued.into_iter().enumerate() {
            combined.push((pos, 1, idx, line));
        }
        combined.sort_by(|a, b| {
            a.0.cmp(&b.0)
                .then_with(|| a.1.cmp(&b.1))
                .then_with(|| a.2.cmp(&b.2))
        });
        combined.into_iter().map(|(_, _, _, l)| l).collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::config::COMPAT_OFF;
    use crate::types::Pos1;

    /// Real-data provenance:
    /// - `Colo829.chr20.DELSV3Happy.bam` (`hg19.fa`, `chr20:5023101-5026046`, `-f 0.001`):
    ///   dropped SNV `chr20:5025113 G>T` (`DP=14, VD=7, RD=5:2, ALD=3:4, PMEAN=34.3, QUAL=26.3, MQ=60, NM=1.4`).
    /// - `HCC2218_BL_realigins.bam|HCC2218_C_realigins.bam` (`hg19.fa`, `chrX:7811670-7811868`, `-f 0.001`):
    ///   dropped SNVs `chrX:7811673 G>A` (`DP=94, VD=1`) and `chrX:7811799 A>G` (`DP=131, VD=14`).
    fn make_region(chr: &str, start: u32, end: u32) -> Region {
        Region {
            chr: chr.to_string(),
            start: Pos1(start),
            end: Pos1(end),
            gene: "Colo829".to_string(),
            amplicon: None,
        }
    }

    fn make_colo829_snv(pos: i32, ref_a: &str, alt_a: &str, vd: i32, dp: i32) -> Variant {
        let mut v = Variant::new();
        v.start_pos = pos;
        v.end_pos = pos;
        v.ref_allele = ref_a.to_string();
        v.var_allele = alt_a.to_string();
        v.var_type = "SNV".to_string();
        v.pos_coverage = vd;
        v.fwd = 3.min(vd);
        v.rev = vd.saturating_sub(3.min(vd));
        v.hicnt = vd.min(4);
        v.hicov = dp.min(11).max(vd);
        v.ref_fwd_cov = (dp - vd).clamp(0, 5);
        v.ref_rev_cov = (dp - vd).max(0).saturating_sub(v.ref_fwd_cov);
        v.total_pos_cov = dp;
        v.frequency = if dp > 0 {
            f64::from(vd) / f64::from(dp)
        } else {
            0.0
        };
        v.mean_position = 34.3;
        v.mean_quality = 26.3;
        v.mean_mapping_quality = 60.0;
        v.nm = 1.4;
        v
    }

    #[test]
    fn collector_respects_owner_range_weak_inv_and_dedup() {
        let mut cfg = Config::default();
        cfg.compat = COMPAT_OFF;
        cfg.min_reads = 2;
        cfg.freq = 0.001;
        let reg = make_region("chr20", 5_023_101, 5_026_046);
        let col = PreVcfAuditCollector::new(false);

        // Outside owner_range (origin 5025100 < tile_start 5025110) must be rejected.
        col.capture_variant(
            5_025_100,
            make_colo829_snv(5_025_113, "G", "T", 7, 14),
            &reg,
            &cfg,
            None,
            None,
            Some((
                Pos1(5_025_110),
                Pos1(5_026_046),
                Pos1(5_023_101),
                Pos1(5_026_046),
            )),
            None,
        );
        assert!(col.rescued_single_chromosomes().is_empty());

        // Weak unpaired split-only <INV> (Switch #60) must be rejected.
        let mut weak_inv = make_colo829_snv(5_025_120, "G", "<INV>", 2, 14);
        weak_inv.end_pos = 5_025_900;
        weak_inv.var_type = "INV".to_string();
        weak_inv.weak_unpaired_split_inv = true;
        col.capture_variant(5_025_120, weak_inv, &reg, &cfg, None, None, None, None);
        assert!(col.rescued_single_chromosomes().is_empty());

        // Verbatim Colo829 chr20:5025113 G>T with phasing metadata preserved.
        let mut phased = make_colo829_snv(5_025_113, "G", "T", 7, 14);
        phased.alt_hp1 = 4;
        phased.ref_hp1 = 3;
        phased.ref_hp2 = 4;
        phased.dom_ps = 5_025_000.0;
        col.capture_variant(5_025_113, phased, &reg, &cfg, None, None, None, None);
        let lines = col.drain_formatted_single_for_chr("chr20", &cfg, None);
        assert_eq!(lines.len(), 1);
        assert!(lines[0].3.contains("PreVcfDrop"), "got {}", lines[0].3);

        // Paired N-gap deletion (colo829_s1a GRCh37 1:10001265 NN>N) must be rejected so
        // bcftools norm cannot shift it 981 kb backward across a centromeric N-gap.
        let paired_col = PreVcfAuditCollector::new(true);
        let n_reg = make_region("1", 10_000_001, 10_100_000);
        let mut n_del = make_colo829_snv(10_001_265, "NN", "N", 2, 90);
        n_del.end_pos = 10_001_266;
        n_del.var_type = "Deletion".to_string();
        let sv_n = SomaticVariant {
            variant1: n_del,
            variant2: None,
            status: "SampleSpecific".to_string(),
            sv1: String::new(),
            sv2: String::new(),
            end_is_variant2: false,
            tumor_amplicon: None,
            normal_amplicon: None,
            v2_ref_variant: None,
        };
        paired_col.capture_somatic_variant(10_001_265, sv_n, &n_reg, &cfg, None, None, None);
        assert!(paired_col.rescued_paired_chromosomes().is_empty());
    }

    #[test]
    fn collector_caps_at_max_and_records_telemetry() {
        let mut cfg = Config::default();
        cfg.compat = COMPAT_OFF;
        cfg.min_reads = 2;
        cfg.freq = 0.001;
        let reg = make_region("chr20", 5_023_101, 5_026_046);
        let tel = Arc::new(SvCapTelemetry::new());
        let col = PreVcfAuditCollector::new(false);
        col.attach_sv_caps(Arc::clone(&tel));
        {
            let mut g = col.inner.lock().unwrap();
            g.total_stored = MAX_AUDIT_RECORDS_TOTAL;
        }
        col.capture_variant(
            5_025_113,
            make_colo829_snv(5_025_113, "G", "T", 7, 14),
            &reg,
            &cfg,
            None,
            None,
            None,
            None,
        );
        assert_eq!(tel.count(SvCapCategory::PreVcfDropAuditCapped), 1);
        assert!(tel.any_triggered());
    }

    #[test]
    fn streaming_merger_dedups_and_orders_real_hcc2218_rows() {
        // Real-data provenance: HCC2218 chrX:7811673 G>A and chrX:7811799 A>G from `HCC2218_BL/C_realigins.bam`.
        let rescued = vec![
            (
                7_811_673,
                "G".to_string(),
                "A".to_string(),
                "chrX\t7811673\t.\tG\tA\t33\tPreVcfDrop\tSTATUS=LikelyLOH\tGT\t0/1\t0/1"
                    .to_string(),
            ),
            (
                7_811_799,
                "A".to_string(),
                "G".to_string(),
                "chrX\t7811799\t.\tA\tG\t130\tPreVcfDrop\tSTATUS=Germline\tGT\t0/1\t0/1"
                    .to_string(),
            ),
        ];
        let mut merger = StreamingChrMerger::new(rescued, true);
        let mut out = Vec::new();
        merger
            .push_primary(
                "chrX\t7811799\t.\tA\tG\t130\tPASS\tSTATUS=Germline\tGT\t0/1\t0/1".to_string(),
                |l| {
                    out.push(l.to_string());
                    Ok::<(), ()>(())
                },
            )
            .unwrap();
        merger
            .push_primary(
                "chrX\t7811851\t.\tG\tC\t90\tPASS\tSTATUS=Germline\tGT\t0/1\t0/1".to_string(),
                |l| {
                    out.push(l.to_string());
                    Ok::<(), ()>(())
                },
            )
            .unwrap();
        merger
            .finish(|l| {
                out.push(l.to_string());
                Ok::<(), ()>(())
            })
            .unwrap();
        assert_eq!(out.len(), 3);
        assert!(out[0].starts_with("chrX\t7811673\t"));
        assert!(out[1].starts_with("chrX\t7811799\t") && out[1].contains("\tPASS\t"));
        assert!(out[2].starts_with("chrX\t7811851\t"));
    }

    #[test]
    fn remaining_chromosomes_follow_contig_order_then_lex() {
        let rem = vec![
            "chrZ".to_string(),
            "chr2".to_string(),
            "chr1".to_string(),
            "chrA".to_string(),
        ];
        let contigs = vec![
            ("chr1".to_string(), Some(100)),
            ("chr2".to_string(), Some(100)),
        ];
        let mut seen = BTreeSet::new();
        seen.insert("chr1".to_string());
        let ordered = remaining_chromosomes_in_contig_order(rem, Some(&contigs), &seen);
        assert_eq!(ordered, vec!["chr2", "chrA", "chrZ"]);

        // Karyotype interleaving when vcf_contigs is None (chr1 < chr2 < chr10, not lex).
        let (pending_none, rank_none) = plan_rescued_chromosome_order(
            &["chr1".to_string(), "chr10".to_string()],
            vec!["chr2".to_string()],
            None,
            true,
        );
        assert_eq!(pending_none, vec!["chr2"]);
        assert!(rank_none["chr1"] < rank_none["chr2"]);
        assert!(rank_none["chr2"] < rank_none["chr10"]);

        // UCSC hg19 chrM-first .fai safety: primary chrM must never be drained as rescued-only.
        let hg19_contigs = vec![
            ("chrM".to_string(), Some(16_571)),
            ("chr1".to_string(), Some(249_250_621)),
            ("chr2".to_string(), Some(243_199_373)),
        ];
        let (pending_hg19, rank_hg19) = plan_rescued_chromosome_order(
            &["chr1".to_string(), "chrM".to_string()],
            vec!["chr1".to_string(), "chrM".to_string(), "chr2".to_string()],
            Some(&hg19_contigs),
            true,
        );
        assert_eq!(pending_hg19, vec!["chr2"]);
        assert!(rank_hg19["chr1"] < rank_hg19["chr2"]);
        assert!(rank_hg19["chr2"] < rank_hg19["chrM"]);
    }
}
