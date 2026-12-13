//! Shared `CompatProfile`-gated accounting invariants asserted on emitted
//! [`Variant`] rows by multiple fuzz targets (`fuzz_parse_and_realign`,
//! `fuzz_realign`). Included via `#[path]`, never registered as a fuzz target.

use vardictrust_core::config::CompatProfile;
use vardictrust_core::variations::Variant;

/// Asserts the `CompatProfile` accounting invariants that must hold on every
/// emitted variant (VCF or intermediate table):
/// `0 <= VD <= DP`, `RD + VD <= DP` (`reconcile_*_vd_dp`), `0 <= HICNT <= HICOV`,
/// AF/ADJAF/HIAF in `[0, 1]`, `VD == fwd + rev` (`reconcile_strand_and_hq_sums`),
/// non-negative subtracted means, and `SHIFT3 == 0` on equal-length non-SV
/// alleles (`indel_only_shift3`).
#[inline]
pub fn assert_accounting_invariants(
    v: &Variant,
    compat: &CompatProfile,
    is_ref: bool,
    check_postproc_shift3: bool,
) {
    if compat.reconcile_vd_dp || compat.reconcile_rd_vd_dp {
        assert!(
            0 <= v.pos_coverage && v.pos_coverage <= v.total_pos_cov,
            "VD out of [0, DP]: vd={}, dp={}, is_ref={is_ref}",
            v.pos_coverage,
            v.total_pos_cov
        );
        if is_ref {
            assert!(
                0 <= v.ref_fwd_cov
                    && 0 <= v.ref_rev_cov
                    && v.ref_fwd_cov.saturating_add(v.ref_rev_cov) <= v.total_pos_cov,
                "ref_variant RD out of [0, DP]: rf={}, rr={}, dp={}",
                v.ref_fwd_cov,
                v.ref_rev_cov,
                v.total_pos_cov
            );
        }
        assert!(
            v.frequency.is_finite() && (0.0..=1.0).contains(&v.frequency),
            "AF out of [0, 1]: {}",
            v.frequency
        );
        assert!(
            v.extra_freq.is_finite() && (0.0..=1.0).contains(&v.extra_freq),
            "ADJAF out of [0, 1]: {}",
            v.extra_freq
        );
        assert!(
            0 <= v.hicnt && v.hicnt <= v.hicov,
            "HICNT out of [0, HICOV]: hicnt={}, hicov={}",
            v.hicnt,
            v.hicov
        );
        assert!(
            v.hi_freq.is_finite() && (0.0..=1.0).contains(&v.hi_freq),
            "HIAF out of [0, 1]: {}",
            v.hi_freq
        );
    }

    if compat.reconcile_rd_vd_dp {
        let rd = i64::from(v.ref_fwd_cov.max(0)) + i64::from(v.ref_rev_cov.max(0));
        let vd = i64::from(v.pos_coverage.max(0));
        assert!(
            v.ref_fwd_cov >= 0
                && v.ref_rev_cov >= 0
                && v.pos_coverage >= 0
                && rd + vd <= i64::from(v.total_pos_cov),
            "reconcile_rd_vd_dp violated RD ({rd}) + VD ({vd}) <= DP ({})",
            v.total_pos_cov
        );
    }

    if compat.reconcile_strand_and_hq_sums && !v.null_record {
        assert!(
            v.fwd >= 0 && v.rev >= 0,
            "reconcile_strand_and_hq_sums violated non-negative strands: fwd={}, rev={}",
            v.fwd,
            v.rev
        );
        if is_ref {
            assert!(
                0 <= v.hicnt && v.hicnt <= v.hicov.max(0),
                "ref_variant violated 0 <= hicnt ({}) <= hicov ({})",
                v.hicnt,
                v.hicov
            );
        } else {
            assert!(
                i64::from(v.fwd) + i64::from(v.rev) == i64::from(v.pos_coverage),
                "reconcile_strand_and_hq_sums violated VD ({}) == fwd ({}) + rev ({})",
                v.pos_coverage,
                v.fwd,
                v.rev
            );
            assert!(
                0 <= v.hicnt && v.hicnt <= v.pos_coverage,
                "reconcile_strand_and_hq_sums violated 0 <= hicnt ({}) <= VD ({})",
                v.hicnt,
                v.pos_coverage
            );
        }
    }

    if compat.nonnegative_subtracted_means && !v.null_record {
        assert!(
            v.mean_position >= 0.0
                && v.mean_quality >= 0.0
                && v.mean_mapping_quality >= 0.0
                && v.nm >= 0.0,
            "nonnegative_subtracted_means violated non-negative means: pmean={}, qmean={}, mq={}, nm={}",
            v.mean_position,
            v.mean_quality,
            v.mean_mapping_quality,
            v.nm
        );
    }

    if check_postproc_shift3
        && compat.indel_only_shift3
        && !v.null_record
        && !v.ref_allele.is_empty()
        && !v.var_allele.contains('<')
        && v.ref_allele.len() == v.var_allele.len()
    {
        assert_eq!(
            v.shift3, 0,
            "indel_only_shift3 violated SHIFT3 == 0 on equal-length allele ref={} alt={}",
            v.ref_allele, v.var_allele
        );
    }
}
