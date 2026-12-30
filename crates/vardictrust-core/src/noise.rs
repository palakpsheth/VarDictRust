//! Calibrated zero-allocation Beta-Binomial polymer-stutter noise model
//! (`--noise-model[=MAX_ERRP|annotate|off]`, `INFO/ERRP`, `FILTER=PolymerNoise`).
//!
//! Computes the Beta-Binomial upper-tail p-value
//! $P_{\text{BB}}(X \ge \text{VD} \mid \text{DP}, \mu(\text{msint}, \text{msi}, \text{preset}, \text{vd2}), \rho)$
//! for pure repeat-unit insertions and deletions, returning `ERRP = 0.0` (100% immunity)
//! on all SNVs, MNVs, complex `delins`, symbolic structural variants, and non-repeat
//! multi-bp clinical indels (e.g. *BRCA1/2*, *EGFR* exon 19 deletions, *FLT3*).

use crate::config::{validate_vcf_nonneg_float_token, Config, WorkflowPreset};
use crate::types::{round_half_even_compat, VardictError};
use crate::util::SanitizedBytes;
use crate::variations::Variant;

/// Default `INFO/ERRP` tail p-value threshold (`0.005`, `M-DOCUMENTED-MAGIC`).
pub const DEFAULT_NOISE_MAX_ERRP: f64 = 0.005;

/// Lanczos ($g = 7, N = 9$) Chebyshev-derived rational approximation coefficients
/// (`Godfrey 2001` / `Cephes`, `< 1e-12` error across all $z > 0$, `0` heap bytes).
const LANCZOS_G: f64 = 7.0;
const LN_SQRT_2PI: f64 = 0.918_938_533_204_672_7;
const LANCZOS_COEFFS: [f64; 9] = [
    0.999_999_999_999_809_9,
    676.520_368_121_885_1,
    -1_259.139_216_722_402_9,
    771.323_428_777_653_1,
    -176.615_029_162_140_6,
    12.507_343_278_686_905,
    -0.138_571_095_265_720_12,
    9.984_369_578_019_572e-6,
    1.505_632_735_149_311_6e-7,
];

/// Maximum exact log-PMF recurrence steps (`16,384`) before falling back to the `O(1)`
/// Lentz continued-fraction regularized incomplete beta approximation at ultra-deep `DP`.
const MAX_BB_EXACT_STEPS: usize = 16_384;

/// Configuration for calibrated Beta-Binomial polymer-stutter VCF annotation (`INFO/ERRP`)
/// and filtering (`FILTER=PolymerNoise`; `--noise-model[=MAX_ERRP|annotate|off]`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct NoiseModelConfig {
    /// Inclusive lower `INFO/ERRP` tail p-value threshold (`errp_r >= max_errp` triggers
    /// `FILTER=PolymerNoise` on eligible sub-ceiling repeat-unit indels; default: `0.005`).
    pub max_errp: f64,
    /// When `true` (`--noise-model=annotate`), emit `INFO/ERRP` only and omit
    /// `##FILTER=<ID=PolymerNoise,...>` and `FILTER=PolymerNoise`.
    pub annotate_only: bool,
}

impl Default for NoiseModelConfig {
    #[inline]
    fn default() -> Self {
        Self {
            max_errp: DEFAULT_NOISE_MAX_ERRP,
            annotate_only: false,
        }
    }
}

impl NoiseModelConfig {
    /// Construct the default filtering configuration (`max_errp = 0.005`, `annotate_only = false`).
    #[inline]
    pub const fn new() -> Self {
        Self {
            max_errp: DEFAULT_NOISE_MAX_ERRP,
            annotate_only: false,
        }
    }

    /// Annotation-only configuration (`--noise-model=annotate`): emits `INFO/ERRP`
    /// without declaring or applying `FILTER=PolymerNoise`.
    #[inline]
    pub const fn annotate() -> Self {
        Self {
            max_errp: DEFAULT_NOISE_MAX_ERRP,
            annotate_only: true,
        }
    }
}

impl std::fmt::Display for NoiseModelConfig {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        if self.annotate_only {
            f.write_str("annotate")
        } else if self.max_errp.to_bits() == DEFAULT_NOISE_MAX_ERRP.to_bits() {
            f.write_str("0.005")
        } else {
            write!(f, "{}", self.max_errp)
        }
    }
}

/// Parse a `--noise-model[=SPEC]` argument into `Option<NoiseModelConfig>`.
///
/// Accepts case-insensitive `"off"` (`Ok(None)`), `"annotate"` (`Ok(Some(annotate))`),
/// or a finite `MAX_ERRP` float in `[0.0, 1.0]`.
///
/// # Errors
///
/// Returns [`VardictError::Parse`] on empty, ASCII control-character, malformed,
/// non-finite (`NaN`/`inf`), or out-of-range (`< 0.0` or `> 1.0`) inputs.
pub fn parse_noise_model_spec(s: &str) -> Result<Option<NoiseModelConfig>, VardictError> {
    let invalid_err = |input: &str| {
        let sanitized = SanitizedBytes(input.as_bytes().get(..64).unwrap_or(input.as_bytes()));
        VardictError::Parse(format!(
            "Invalid --noise-model '{sanitized}': expected finite MAX_ERRP in [0.0, 1.0], 'annotate', or 'off'"
        ))
    };
    if s.is_empty() || s.bytes().any(|b| b < 0x20 || b == 0x7F) {
        return Err(invalid_err(s));
    }
    if s.eq_ignore_ascii_case("off") {
        return Ok(None);
    }
    if s.eq_ignore_ascii_case("annotate") {
        return Ok(Some(NoiseModelConfig::annotate()));
    }
    let (val, _) = validate_vcf_nonneg_float_token(s).map_err(|_| invalid_err(s))?;
    if val > 1.0 {
        return Err(invalid_err(s));
    }
    Ok(Some(NoiseModelConfig {
        max_errp: if val == 0.0 { 0.0 } else { val },
        annotate_only: false,
    }))
}

/// Evaluated polymer-stutter metrics for a single-sample or paired somatic VCF record.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PolymerNoiseMetrics {
    /// Table-rounded (`6` decimal places) Beta-Binomial upper-tail p-value (`INFO/ERRP`).
    pub errp_r: f64,
    /// True when `FILTER=PolymerNoise` must be applied to this record.
    pub fires: bool,
}

#[inline]
fn lgamma_ge_half(z: f64) -> f64 {
    let zm1 = z - 1.0;
    let mut sum = LANCZOS_COEFFS.first().copied().unwrap_or(1.0);
    for (idx, &coeff) in LANCZOS_COEFFS.iter().enumerate().skip(1) {
        sum += coeff / (zm1 + (idx as f64));
    }
    let t = zm1 + LANCZOS_G + 0.5;
    LN_SQRT_2PI + (zm1 + 0.5) * t.ln() - t + sum.ln()
}

/// Zero-allocation Lanczos ($g = 7, N = 9$) log-gamma $\ln \Gamma(z)$ for $z > 0$.
#[inline]
pub fn lgamma(z: f64) -> f64 {
    if !z.is_finite() || z <= 0.0 {
        return f64::INFINITY;
    }
    if z < 0.5 {
        let sin_pi_z = (std::f64::consts::PI * z).sin();
        if sin_pi_z <= 0.0 {
            return f64::INFINITY;
        }
        std::f64::consts::PI.ln() - sin_pi_z.ln() - lgamma_ge_half(1.0 - z)
    } else {
        lgamma_ge_half(z)
    }
}

/// Modified Lentz continued fraction for regularized incomplete beta (`<= 2000` iterations, `0` allocs).
#[inline]
pub(crate) fn beta_continued_fraction(a: f64, b: f64, x: f64) -> f64 {
    const FPMIN: f64 = 1e-300;
    const EPS: f64 = 1e-14;
    let qab = a + b;
    let qap = a + 1.0;
    let qam = a - 1.0;
    let mut c = 1.0;
    let mut d = 1.0 - qab * x / qap;
    if d.abs() < FPMIN {
        d = FPMIN;
    }
    d = 1.0 / d;
    let mut h = d;
    for m_int in 1..=2000u32 {
        let m = f64::from(m_int);
        let m2 = 2.0 * m;
        let aa_even = m * (b - m) * x / ((qam + m2) * (a + m2));
        d = 1.0 + aa_even * d;
        if d.abs() < FPMIN {
            d = FPMIN;
        }
        c = 1.0 + aa_even / c;
        if c.abs() < FPMIN {
            c = FPMIN;
        }
        d = 1.0 / d;
        h *= d * c;

        let aa_odd = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
        d = 1.0 + aa_odd * d;
        if d.abs() < FPMIN {
            d = FPMIN;
        }
        c = 1.0 + aa_odd / c;
        if c.abs() < FPMIN {
            c = FPMIN;
        }
        d = 1.0 / d;
        let delta = d * c;
        h *= delta;
        if (delta - 1.0).abs() < EPS {
            break;
        }
    }
    h
}

/// Regularized incomplete beta $I_x(a, b)$ for $x \in [0, 1], a > 0, b > 0$.
#[inline]
fn regularized_incomplete_beta(x: f64, a: f64, b: f64) -> f64 {
    if x <= 0.0 {
        return 0.0;
    }
    if x >= 1.0 {
        return 1.0;
    }
    let split = (a + 1.0) / (a + b + 2.0);
    let log_bt = lgamma(a + b) - lgamma(a) - lgamma(b) + a * x.ln() + b * (1.0 - x).ln();
    if log_bt < -740.0 {
        return if x < split { 0.0 } else { 1.0 };
    }
    let bt = log_bt.exp();
    if x < split {
        (bt * beta_continued_fraction(a, b, x) / a).clamp(0.0, 1.0)
    } else {
        (1.0 - bt * beta_continued_fraction(b, a, 1.0 - x) / b).clamp(0.0, 1.0)
    }
}

/// Zero-allocation, `O(1)`-bounded Beta-Binomial upper-tail probability
/// $P_{\text{BB}}(X \ge k \mid n, \mu, \rho)$.
///
/// Evaluates the exact log-space recurrence anchored at $\text{clamp}(\text{round}(n \mu), k, n)$
/// up to [`MAX_BB_EXACT_STEPS`] (`16,384`) steps, and falls back smoothly to the `O(1)` Lentz
/// continued-fraction regularized incomplete beta $1 - I_{(k - 0.5)/n}(\alpha, \beta)$ only on
/// ultra-deep ($n > 16,384$), wide-dispersion regimes so `DP = i32::MAX` never loops unboundedly.
pub fn beta_binom_upper_tail(k: i32, n: i32, mu: f64, rho: f64) -> f64 {
    if k <= 0 {
        return 1.0;
    }
    if n <= 0 || k > n || !mu.is_finite() || mu <= 0.0 {
        return 0.0;
    }
    if mu >= 1.0 {
        return 1.0;
    }
    let mu_c = mu.clamp(1e-9, 1.0 - 1e-9);
    let rho_c = if rho.is_finite() {
        rho.clamp(1e-6, 0.999)
    } else {
        0.002
    };
    let conc = (1.0 - rho_c) / rho_c;
    let a = mu_c * conc;
    let b = (1.0 - mu_c) * conc;

    let n64 = i64::from(n);
    let k64 = i64::from(k);
    let nf = n64 as f64;
    let x0 = ((nf * mu_c).round() as i64).clamp(k64, n64);
    let x0f = x0 as f64;

    let base = lgamma(nf + 1.0) + lgamma(a + b) - lgamma(nf + a + b) - lgamma(a) - lgamma(b);
    let lp0 =
        base + lgamma(x0f + a) + lgamma(nf - x0f + b) - lgamma(x0f + 1.0) - lgamma(nf - x0f + 1.0);

    let mut max_log = lp0;
    let mut sum_exp = 1.0_f64;
    let mut steps = 0usize;

    let mut lp = lp0;
    let mut converged_up = true;
    let mut x = x0;
    while x < n64 {
        x += 1;
        steps += 1;
        if steps > MAX_BB_EXACT_STEPS {
            converged_up = false;
            break;
        }
        let xf = x as f64;
        let ratio = ((nf - xf + 1.0) * (xf - 1.0 + a)) / (xf * (nf - xf + b));
        if ratio <= 0.0 || !ratio.is_finite() {
            break;
        }
        lp += ratio.ln();
        if lp > max_log {
            sum_exp = sum_exp * (max_log - lp).exp() + 1.0;
            max_log = lp;
        } else {
            let diff = lp - max_log;
            if diff < -45.0 && (nf - xf) * (xf + a) < (xf + 1.0) * (nf - xf + b - 1.0) {
                break;
            }
            sum_exp += diff.exp();
        }
    }

    let mut converged_down = true;
    if converged_up && x0 > k64 {
        lp = lp0;
        let mut xd = x0;
        while xd > k64 {
            xd -= 1;
            steps += 1;
            if steps > MAX_BB_EXACT_STEPS {
                converged_down = false;
                break;
            }
            let xf = xd as f64;
            let ratio = ((xf + 1.0) * (nf - xf + b - 1.0)) / ((nf - xf) * (xf + a));
            if ratio <= 0.0 || !ratio.is_finite() {
                break;
            }
            lp += ratio.ln();
            if lp > max_log {
                sum_exp = sum_exp * (max_log - lp).exp() + 1.0;
                max_log = lp;
            } else {
                let diff = lp - max_log;
                if diff < -45.0 && xf * (nf - xf + b) < (nf - xf + 1.0) * (xf - 1.0 + a) {
                    break;
                }
                sum_exp += diff.exp();
            }
        }
    }

    if converged_up && converged_down {
        let tail = max_log.exp() * sum_exp;
        if tail.is_finite() {
            return tail.clamp(0.0, 1.0);
        }
    }
    (1.0 - regularized_incomplete_beta(((k64 as f64) - 0.5) / nf, a, b)).clamp(0.0, 1.0)
}

/// Returns `true` iff `(ref_allele, var_allele)` is a pure repeat-unit insertion or deletion
/// whose inserted/deleted sequence has length `k * msint` (`k >= 1`) and exact period `msint`.
///
/// Guarantees `ERRP = 0.0` (100% immunity) on all SNVs, MNVs, complex `delins`, symbolic SVs,
/// breakends, dot alleles, and non-repeat multi-bp indels (*EGFR* exon 19 deletions, *BRCA1/2*).
#[inline]
pub fn is_pure_repeat_indel(ref_allele: &str, var_allele: &str, msint: i32) -> bool {
    let Ok(unit) = usize::try_from(msint) else {
        return false;
    };
    if unit == 0
        || ref_allele.is_empty()
        || var_allele.is_empty()
        || ref_allele == "0"
        || var_allele == "."
        || var_allele == "0"
    {
        return false;
    }
    let rb = ref_allele.as_bytes();
    let ab = var_allele.as_bytes();
    if rb
        .iter()
        .chain(ab.iter())
        .any(|&b| matches!(b, b'<' | b'>' | b'[' | b']' | b','))
    {
        return false;
    }
    let len_diff = rb.len().abs_diff(ab.len());
    if len_diff == 0 || !len_diff.is_multiple_of(unit) {
        return false;
    }

    let min_len = rb.len().min(ab.len());
    let mut pre = 0usize;
    while pre < min_len {
        let Some(&r_ch) = rb.get(pre) else {
            break;
        };
        let Some(&a_ch) = ab.get(pre) else {
            break;
        };
        if !r_ch.eq_ignore_ascii_case(&a_ch) {
            break;
        }
        pre += 1;
    }
    let mut r_rem = rb.get(pre..).unwrap_or(&[]);
    let mut a_rem = ab.get(pre..).unwrap_or(&[]);
    while let (Some(&r_last), Some(&a_last)) = (r_rem.last(), a_rem.last()) {
        if r_last.eq_ignore_ascii_case(&a_last) {
            r_rem = r_rem.get(..r_rem.len().saturating_sub(1)).unwrap_or(&[]);
            a_rem = a_rem.get(..a_rem.len().saturating_sub(1)).unwrap_or(&[]);
        } else {
            break;
        }
    }

    let indel_seq = if r_rem.is_empty() && !a_rem.is_empty() {
        a_rem
    } else if a_rem.is_empty() && !r_rem.is_empty() {
        r_rem
    } else {
        return false;
    };
    if indel_seq.len() != len_diff {
        return false;
    }

    for i in unit..indel_seq.len() {
        let Some(&ch) = indel_seq.get(i) else {
            return false;
        };
        let Some(&motif_ch) = indel_seq.get(i % unit) else {
            return false;
        };
        if !ch.eq_ignore_ascii_case(&motif_ch) {
            return false;
        }
    }
    true
}

#[derive(Clone, Copy)]
enum NoiseModality {
    ShortRead,
    Hifi,
    Ont,
}

#[inline]
const fn classify_modality(preset: Option<WorkflowPreset>) -> NoiseModality {
    match preset {
        Some(WorkflowPreset::Hifi) => NoiseModality::Hifi,
        Some(WorkflowPreset::Ont) => NoiseModality::Ont,
        None
        | Some(
            WorkflowPreset::Wgs
            | WorkflowPreset::Wes
            | WorkflowPreset::Amplicon
            | WorkflowPreset::Ctdna,
        ) => NoiseModality::ShortRead,
    }
}

#[inline]
#[expect(
    clippy::too_many_arguments,
    reason = "shared scalar kernel avoiding intermediate struct allocation on every VCF record"
)]
fn evaluate_polymer_noise_core(
    ref_allele: &str,
    var_allele: &str,
    vd: i32,
    rd: i64,
    dp: i32,
    frequency: f64,
    msi: f64,
    msint: i32,
    mean_quality: f64,
    mean_mapping_quality: f64,
    duplex_cnt: u32,
    is_hotspot: bool,
    paired_normal_vd_dp: Option<(i32, i32)>,
    allow_filter_ctx: bool,
    alt_is_dot: bool,
    config: &Config,
) -> PolymerNoiseMetrics {
    let Some(nm) = config.noise_model else {
        return PolymerNoiseMetrics {
            errp_r: 0.0,
            fires: false,
        };
    };
    if alt_is_dot || !is_pure_repeat_indel(ref_allele, var_allele, msint) {
        return PolymerNoiseMetrics {
            errp_r: 0.0,
            fires: false,
        };
    }

    let exact_tie = config.compat.exact_binary_half_even;
    let modality = classify_modality(config.preset);
    let min_msi = match modality {
        NoiseModality::ShortRead => 6.0,
        NoiseModality::Hifi => 5.0,
        NoiseModality::Ont => 4.0,
    };
    let msi_r = round_half_even_compat(msi, 3, exact_tie);
    if !msi_r.is_finite() || msi_r < min_msi {
        return PolymerNoiseMetrics {
            errp_r: 0.0,
            fires: false,
        };
    }

    let qmean_r = round_half_even_compat(mean_quality, 1, exact_tie);
    let mapq_r = round_half_even_compat(mean_mapping_quality, 1, exact_tie);
    let q_clamped = if qmean_r.is_finite() {
        qmean_r.max(5.0)
    } else {
        30.0
    };
    let mq_clamped = if mapq_r.is_finite() {
        mapq_r.max(0.0)
    } else {
        60.0
    };
    let p_q = 10.0_f64.powf(-q_clamped / 10.0) + 0.15 * 10.0_f64.powf(-mq_clamped / 10.0);
    let msi_cap = msi_r.min(14.0);

    let (mu, rho) = match modality {
        NoiseModality::ShortRead => {
            let p_slip = (10.0_f64.powf(-4.90 + 0.24 * msi_cap)).min(0.025);
            (p_slip + 0.5 * p_q, 0.002)
        }
        NoiseModality::Hifi => {
            let p_slip = (10.0_f64.powf(-3.10 + 0.15 * msi_cap)).min(0.065);
            (p_slip + 0.25 * p_q, 0.015)
        }
        NoiseModality::Ont => {
            let mut p_slip = (10.0_f64.powf(-2.05 + 0.12 * msi_cap)).min(0.22);
            if let Some((vd2, dp2)) = paired_normal_vd_dp {
                if vd2 >= 1 {
                    let normal_rate =
                        (f64::from(vd2) + 0.5) / (f64::from(dp2.max(vd2).max(1)) + 2.0);
                    if normal_rate > p_slip {
                        p_slip = normal_rate;
                    }
                }
            }
            (p_slip + 0.5 * p_q, 0.030)
        }
    };

    let vd_eff = vd.max(0);
    let dp_eff = dp.max(vd_eff).max(1);
    let errp_raw = beta_binom_upper_tail(vd_eff, dp_eff, mu, rho);
    let mut errp_r = round_half_even_compat(errp_raw, 6, exact_tie);
    if errp_r == 0.0 {
        errp_r = 0.0;
    }

    if nm.annotate_only || !allow_filter_ctx || is_hotspot || duplex_cnt >= 1 {
        return PolymerNoiseMetrics {
            errp_r,
            fires: false,
        };
    }

    let af_r = round_half_even_compat(frequency, 4, exact_tie);
    let vaf_below_ceiling = match modality {
        NoiseModality::ShortRead => af_r < 0.10,
        NoiseModality::Hifi => af_r < 0.245,
        NoiseModality::Ont => {
            if af_r >= 0.65 {
                false
            } else if (paired_normal_vd_dp.is_none()
                || matches!(paired_normal_vd_dp, Some((vd2, dp2)) if vd2 <= 0 && dp2 >= 15))
                && vd_eff >= 7
            {
                let bi_denom = (rd.max(0).saturating_add(i64::from(vd_eff))).max(1) as f64;
                let bi_af = f64::from(vd_eff) / bi_denom;
                bi_af < 0.23
            } else {
                true
            }
        }
    };

    let fires = vaf_below_ceiling && errp_r >= nm.max_errp;
    PolymerNoiseMetrics { errp_r, fires }
}

/// Evaluate `INFO/ERRP` and `FILTER=PolymerNoise` on a single-sample / amplicon variant.
#[inline]
pub fn evaluate_polymer_noise(
    variant: &Variant,
    config: &Config,
    alt_is_dot: bool,
) -> PolymerNoiseMetrics {
    let rd = i64::from(variant.ref_fwd_cov) + i64::from(variant.ref_rev_cov);
    evaluate_polymer_noise_core(
        &variant.ref_allele,
        &variant.var_allele,
        variant.pos_coverage,
        rd,
        variant.total_pos_cov,
        variant.frequency,
        variant.msi,
        variant.msint,
        variant.mean_quality,
        variant.mean_mapping_quality,
        variant.duplex_cnt,
        variant.is_hotspot,
        None,
        true,
        alt_is_dot,
        config,
    )
}

/// Evaluate `INFO/ERRP` and `FILTER=PolymerNoise` on a paired tumor-normal variant.
#[inline]
#[expect(
    clippy::too_many_arguments,
    reason = "evaluates tumor/normal/endVariant fields directly without cloning Variant"
)]
pub fn evaluate_paired_polymer_noise(
    v1: &Variant,
    v2: &Variant,
    end_var: &Variant,
    v1_var_allele: &str,
    status: &str,
    normal_clean: bool,
    alt_is_dot: bool,
    config: &Config,
) -> PolymerNoiseMetrics {
    let rd1 = i64::from(v1.ref_fwd_cov) + i64::from(v1.ref_rev_cov);
    let allow_filter_ctx = !normal_clean && status.contains("Somatic");
    evaluate_polymer_noise_core(
        &v1.ref_allele,
        v1_var_allele,
        v1.pos_coverage,
        rd1,
        v1.total_pos_cov,
        v1.frequency,
        end_var.msi,
        end_var.msint,
        v1.mean_quality,
        v1.mean_mapping_quality,
        v1.duplex_cnt,
        v1.is_hotspot,
        Some((v2.pos_coverage, v2.total_pos_cov)),
        allow_filter_ctx,
        alt_is_dot,
        config,
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::config::{COMPAT_OFF, COMPAT_VARDICTJAVA_1_8_3};
    use std::time::Instant;

    fn mk_indel_var(
        ref_a: &str,
        var_a: &str,
        vd: i32,
        rd: i32,
        dp: i32,
        msi: f64,
        msint: i32,
        qmean: f64,
        mq: f64,
    ) -> Variant {
        let mut v = Variant::new();
        v.ref_allele = ref_a.to_string();
        v.var_allele = var_a.to_string();
        v.var_type = if ref_a.len() == var_a.len() {
            if ref_a.len() == 1 {
                "SNV".to_string()
            } else {
                "Complex".to_string()
            }
        } else if ref_a.len() < var_a.len() {
            "Insertion".to_string()
        } else {
            "Deletion".to_string()
        };
        v.pos_coverage = vd;
        v.hicnt = vd;
        v.total_pos_cov = dp;
        v.hicov = dp;
        v.ref_fwd_cov = rd / 2;
        v.ref_rev_cov = rd - (rd / 2);
        v.fwd = vd / 2;
        v.rev = vd - (vd / 2);
        v.frequency = f64::from(vd) / f64::from(dp.max(1));
        v.hi_freq = v.frequency;
        v.msi = msi;
        v.msint = msint;
        v.mean_quality = qmean;
        v.mean_mapping_quality = mq;
        v.mean_position = 25.0;
        v.hq_lq_ratio = 20.0;
        v.pstd = true;
        v.qstd = true;
        v
    }

    /// Real-data provenance: Lanczos `lgamma` and `O(1)` Beta-Binomial tail verified against
    /// exact IEEE-754 reference values at `HG002.hifi` `chr20:10021811` (`VD=3/15, mu=0.03556, rho=0.015`),
    /// `HG008.ont` `chr20:11278708` (`VD=8/9, mu=0.06, rho=0.030`), `HG008.ont` `chr20:11349710`
    /// (`VD=4/12, mu=0.18, rho=0.030`), deep `20,000x` ctDNA, and `DP = i32::MAX` (`2,147,483,647`).
    #[test]
    fn lgamma_and_beta_binom_tail_accuracy_and_o1_deep_depth_bound() {
        assert!((lgamma(1.0) - 0.0).abs() < 1e-13);
        assert!((lgamma(2.0) - 0.0).abs() < 1e-13);
        assert!((lgamma(5.0) - 24.0_f64.ln()).abs() < 1e-12);
        assert!((lgamma(0.5) - 0.5 * std::f64::consts::PI.ln()).abs() < 1e-12);
        assert!((lgamma(10.0) - 362_880.0_f64.ln()).abs() < 1e-12);
        assert!(
            (lgamma(10.5)
                - (lgamma(0.5) + (0..10).map(|k| (0.5 + f64::from(k)).ln()).sum::<f64>()))
            .abs()
                < 1e-12
        );

        let p_hifi_stutter = beta_binom_upper_tail(3, 15, 0.03556, 0.015);
        assert!(
            (p_hifi_stutter - 0.026711783).abs() < 1e-6,
            "got {p_hifi_stutter}"
        );
        let p_ont_tp = beta_binom_upper_tail(8, 9, 0.06, 0.030);
        assert!((p_ont_tp - 8.53818e-7).abs() < 1e-8, "got {p_ont_tp}");
        let p_ont_stutter = beta_binom_upper_tail(4, 12, 0.18, 0.030);
        assert!(
            (p_ont_stutter - 0.18422701).abs() < 1e-6,
            "got {p_ont_stutter}"
        );
        let p_deep = beta_binom_upper_tail(600, 20_000, 0.02, 0.015);
        assert!((p_deep - 0.21836764).abs() < 1e-3, "got {p_deep}");

        assert_eq!(beta_binom_upper_tail(0, 10, 0.05, 0.01), 1.0);
        assert_eq!(beta_binom_upper_tail(11, 10, 0.05, 0.01), 0.0);
        assert_eq!(beta_binom_upper_tail(1, 0, 0.05, 0.01), 0.0);
        assert!(
            beta_binom_upper_tail(3, 20, 0.05, 0.015) > beta_binom_upper_tail(5, 20, 0.05, 0.015)
        );

        let t0 = Instant::now();
        let p_max = beta_binom_upper_tail(50_000_000, i32::MAX, 0.03, 0.015);
        assert!(
            t0.elapsed().as_millis() < 50 && (0.50..0.60).contains(&p_max),
            "i32::MAX must be O(1) and finite, got p={p_max} in {:?}",
            t0.elapsed()
        );
    }

    /// Real-data provenance: `--noise-model[=MAX_ERRP|annotate|off]` parser contract.
    #[test]
    fn parse_noise_model_spec_contract_and_hostile_inputs() {
        assert_eq!(
            parse_noise_model_spec("0.005").unwrap(),
            Some(NoiseModelConfig::default())
        );
        assert_eq!(NoiseModelConfig::default().to_string(), "0.005");
        assert_eq!(NoiseModelConfig::annotate().to_string(), "annotate");
        assert_eq!(
            parse_noise_model_spec("0.02").unwrap(),
            Some(NoiseModelConfig {
                max_errp: 0.02,
                annotate_only: false,
            })
        );
        assert_eq!(
            parse_noise_model_spec("0").unwrap(),
            Some(NoiseModelConfig {
                max_errp: 0.0,
                annotate_only: false,
            })
        );
        assert_eq!(
            parse_noise_model_spec("1").unwrap(),
            Some(NoiseModelConfig {
                max_errp: 1.0,
                annotate_only: false,
            })
        );
        assert_eq!(
            parse_noise_model_spec("annotate").unwrap(),
            Some(NoiseModelConfig::annotate())
        );
        assert_eq!(
            parse_noise_model_spec("ANNOTATE").unwrap(),
            Some(NoiseModelConfig::annotate())
        );
        assert_eq!(parse_noise_model_spec("off").unwrap(), None);
        assert_eq!(parse_noise_model_spec("OFF").unwrap(), None);

        for bad in [
            "",
            "-0.01",
            "1.0001",
            "NaN",
            "inf",
            "0.005\x07",
            "0.005\n",
            "true",
            "0.005:0.1",
        ] {
            assert!(
                parse_noise_model_spec(bad).is_err(),
                "expected Err on {bad:?}"
            );
        }
    }

    /// Real-data provenance: `100%` `ERRP == 0.0` immunity proof on SNVs (`chr20:10020969 C>A`),
    /// cis-MNVs (`chr20:10002332 TA>CG`), symbolic SVs (`<INV>`, `<DEL>`, `<DUP>`, `<INS>`),
    /// and non-repeat clinical indels including *EGFR* exon 19 deletion `p.E746_A750del`
    /// (`chr7:55174771 GGAATTAAGAGAAGCA>G`, `len_diff=15`, `msint=1`), *BRCA1* `c.5266dupC`
    /// flanking non-repeat deletion `CAAGAA>C` (`len_diff=5, msint=1`), *BRCA2* `c.5946delT`
    /// (`MSI=2 < min_msi`), and GIAB `HG002` `chr20:10394022 AAACTTT>A` (`len_diff=6, msint=1`).
    #[test]
    fn non_repeat_brca_egfr_snv_and_sv_alleles_have_exact_zero_errp_immunity() {
        assert!(is_pure_repeat_indel("T", "TA", 1));
        assert!(is_pure_repeat_indel("TAAA", "T", 1));
        assert!(is_pure_repeat_indel("T", "TAC", 2));
        assert!(is_pure_repeat_indel("TACAC", "T", 2));

        let mut cfg = Config::from_preset(WorkflowPreset::Hifi);
        cfg.noise_model = Some(NoiseModelConfig {
            max_errp: 0.0, // strictest possible threshold: immunity must STILL hold!
            annotate_only: false,
        });

        assert!(!is_pure_repeat_indel("GGAATTAAGAGAAGCA", "G", 1));
        assert!(!is_pure_repeat_indel("GGAATTAAGAGAAGCA", "G", 3));
        let egfr = mk_indel_var("GGAATTAAGAGAAGCA", "G", 4, 76, 80, 8.0, 1, 35.0, 60.0);
        let m_egfr = evaluate_polymer_noise(&egfr, &cfg, false);
        assert_eq!(m_egfr.errp_r, 0.0);
        assert!(!m_egfr.fires);

        assert!(!is_pure_repeat_indel("CAAGAA", "C", 1));
        let brca1 = mk_indel_var("CAAGAA", "C", 3, 57, 60, 7.0, 1, 34.0, 60.0);
        assert_eq!(
            evaluate_polymer_noise(&brca1, &cfg, false),
            PolymerNoiseMetrics {
                errp_r: 0.0,
                fires: false
            }
        );
        let brca2 = mk_indel_var("CT", "C", 3, 57, 60, 2.0, 1, 34.0, 60.0);
        assert_eq!(
            evaluate_polymer_noise(&brca2, &cfg, false),
            PolymerNoiseMetrics {
                errp_r: 0.0,
                fires: false
            }
        );

        assert!(!is_pure_repeat_indel("AAACTTT", "A", 1));
        assert!(!is_pure_repeat_indel("AAACTTT", "A", 2));
        assert!(!is_pure_repeat_indel("AAACTTT", "A", 3));

        for (r, a) in [
            ("C", "A"),
            ("TA", "CG"),
            ("ATG", "CC"),
            ("A", "<DEL>"),
            ("G", "<INV>"),
            ("T", "<DUP>"),
            ("C", "<INS>"),
            ("G", "G]chr8:44599090]"),
        ] {
            let v = mk_indel_var(r, a, 3, 27, 30, 12.0, 1, 30.0, 60.0);
            let m = evaluate_polymer_noise(&v, &cfg, false);
            assert_eq!(m.errp_r, 0.0, "expected ERRP=0.0 on {r}>{a}");
            assert!(!m.fires, "expected !fires on {r}>{a}");
        }
        let pure_stutter = mk_indel_var("T", "TA", 3, 12, 15, 11.0, 1, 35.0, 60.0);
        assert_eq!(
            evaluate_polymer_noise(&pure_stutter, &cfg, true),
            PolymerNoiseMetrics {
                errp_r: 0.0,
                fires: false
            }
        );
    }

    /// Real-data provenance:
    /// - `HG002.hifi` `chr20:10021811` `MSI=11` `INS1` stutter (`VD=3/15`, `AF=0.20 < 0.245`) -> `PolymerNoise`,
    ///   vs `HG002.hifi` `chr20:10990681 T>TAC` TP (`VD=7/22`, `AF=0.3182 >= 0.245`, `MSI=15/2`) -> `!fires` (`PASS`).
    /// - `HG008.ont` somatic stutter `chr20:11349710 T>TA` (`VD1=4/12`, `VD2=1/8`, `MSI=9/1`, `AF=0.3333 < 0.65`)
    ///   -> `PolymerNoise` via `vd2 >= 1` normal prior update, vs `HG008.ont` somatic TP `chr20:11278708 A>AT`
    ///   (`VD1=8/9`, `VD2=1/26`, `MSI=7/1`, `AF=0.8889 >= 0.65`, `ERRP=0.000001 < 0.005`) -> `!fires` (`PASS`).
    /// - `HG008 Illumina` subclonal somatic MSI TP (`AF=0.12 >= 0.10`, `MSI=9/1`) -> `!fires` (`PASS`),
    ///   plus `duplex_cnt >= 1`, `is_hotspot`, `annotate_only`, and paired `Germline`/`LOH` exemptions.
    #[test]
    fn calibrated_modality_ceilings_paired_vd2_prior_and_exemptions() {
        let hifi_cfg = Config::from_preset(WorkflowPreset::Hifi);
        let hifi_stutter = mk_indel_var("C", "CA", 3, 12, 15, 11.0, 1, 35.0, 60.0);
        let m_hs = evaluate_polymer_noise(&hifi_stutter, &hifi_cfg, false);
        assert!(
            m_hs.errp_r >= 0.02 && m_hs.fires,
            "HG002.hifi chr20:10021811 stutter must fire PolymerNoise, got {m_hs:?}"
        );

        let hifi_tp = mk_indel_var("T", "TAC", 7, 15, 22, 15.0, 2, 35.0, 60.0);
        let m_htp = evaluate_polymer_noise(&hifi_tp, &hifi_cfg, false);
        assert!(
            !m_htp.fires,
            "HG002.hifi chr20:10990681 TP (AF=0.3182 >= 0.245) must NEVER fire PolymerNoise: {m_htp:?}"
        );

        let mut dup_var = hifi_stutter.clone();
        dup_var.duplex_cnt = 1;
        assert!(!evaluate_polymer_noise(&dup_var, &hifi_cfg, false).fires);

        let mut hot_var = hifi_stutter.clone();
        hot_var.is_hotspot = true;
        assert!(!evaluate_polymer_noise(&hot_var, &hifi_cfg, false).fires);

        let mut ann_cfg = hifi_cfg.clone();
        ann_cfg.noise_model = Some(NoiseModelConfig::annotate());
        let m_ann = evaluate_polymer_noise(&hifi_stutter, &ann_cfg, false);
        assert!(m_ann.errp_r >= 0.02 && !m_ann.fires);

        let mut ont_paired_cfg = Config::from_preset(WorkflowPreset::Ont);
        ont_paired_cfg.bam = "tumor.bam|normal.bam".to_string();
        let t_stut = mk_indel_var("T", "TA", 4, 8, 12, 9.0, 1, 18.0, 60.0);
        let n_stut = mk_indel_var("T", "TA", 1, 7, 8, 9.0, 1, 18.0, 60.0);
        let m_ont_s = evaluate_paired_polymer_noise(
            &t_stut,
            &n_stut,
            &t_stut,
            "TA",
            "LikelySomatic",
            false,
            false,
            &ont_paired_cfg,
        );
        assert!(
            m_ont_s.errp_r >= 0.05 && m_ont_s.fires,
            "HG008.ont chr20:11349710 T>TA somatic stutter must fire PolymerNoise, got {m_ont_s:?}"
        );
        assert!(
            !evaluate_paired_polymer_noise(
                &t_stut,
                &n_stut,
                &t_stut,
                "TA",
                "Germline",
                false,
                false,
                &ont_paired_cfg,
            )
            .fires
        );
        assert!(
            !evaluate_paired_polymer_noise(
                &t_stut,
                &n_stut,
                &t_stut,
                "TA",
                "LikelySomatic",
                true,
                false,
                &ont_paired_cfg,
            )
            .fires
        );

        let t_tp = mk_indel_var("A", "AT", 8, 1, 9, 7.0, 1, 22.0, 60.0);
        let n_tp = mk_indel_var("A", "AT", 1, 25, 26, 7.0, 1, 22.0, 60.0);
        let m_ont_tp = evaluate_paired_polymer_noise(
            &t_tp,
            &n_tp,
            &t_tp,
            "AT",
            "LikelySomatic",
            false,
            false,
            &ont_paired_cfg,
        );
        assert!(
            m_ont_tp.errp_r < 0.005 && !m_ont_tp.fires,
            "HG008.ont chr20:11278708 A>AT somatic TP must stay PASS: {m_ont_tp:?}"
        );

        let ont_ul_cfg = Config::from_preset(WorkflowPreset::Ont);
        let ont_ul_tp = mk_indel_var("T", "TA", 8, 10, 36, 10.0, 1, 16.0, 60.0);
        assert!(
            !evaluate_polymer_noise(&ont_ul_tp, &ont_ul_cfg, false).fires,
            "ONT-UL germline het TP with vd>=7 && bi_af>=0.23 must be protected from PolymerNoise"
        );

        let mut sr_cfg = Config {
            compat: COMPAT_OFF,
            preset: Some(WorkflowPreset::Wgs),
            bam: "t.bam|n.bam".to_string(),
            noise_model: Some(NoiseModelConfig::default()),
            ..Config::default()
        };
        let t_ill_tp = mk_indel_var("A", "AT", 12, 88, 100, 10.0, 1, 35.0, 60.0);
        let n_ill_tp = mk_indel_var("A", "AT", 0, 90, 90, 10.0, 1, 35.0, 60.0);
        assert!(
            !evaluate_paired_polymer_noise(
                &t_ill_tp,
                &n_ill_tp,
                &t_ill_tp,
                "AT",
                "StrongSomatic",
                false,
                false,
                &sr_cfg,
            )
            .fires,
            "HG008 Illumina subclonal MSI TP with AF=0.12 >= 0.10 must stay PASS"
        );
        sr_cfg.bam = "t.bam".to_string();
        let sr_stutter = mk_indel_var("C", "CT", 3, 117, 120, 12.0, 1, 30.0, 60.0);
        let m_sr = evaluate_polymer_noise(&sr_stutter, &sr_cfg, false);
        assert!(
            m_sr.errp_r >= 0.005 && m_sr.fires,
            "short-read low-AF MSI=12 stutter must fire PolymerNoise, got {m_sr:?}"
        );

        let vj_cfg = Config {
            compat: COMPAT_VARDICTJAVA_1_8_3,
            ..Config::default()
        };
        assert!(vj_cfg.noise_model.is_none());
    }

    /// Real-data provenance: Wave C boundary check on paired `HG008-T|N` ONT stutter parameters
    /// (`MSI=9/1`, `Q=24`, `MQ=60`) when `reconcile_vd_dp` is disabled and `vd2 > dp2` (`vd2=5, dp2=2`).
    /// Verifies `normal_rate` clamps denominator via `dp2.max(vd2).max(1)` so `mu < 1.0` (`ERRP < 1.0`)
    /// rather than saturating `mu >= 1.0` (`ERRP == 1.0`).
    #[test]
    fn wavec_unreconciled_normal_vd2_gt_dp2_clamps_denominator() {
        let mut ont_cfg = Config::from_preset(WorkflowPreset::Ont);
        ont_cfg.bam = "t.bam|n.bam".to_string();
        let t_var = mk_indel_var("T", "TA", 6, 14, 20, 9.0, 1, 24.0, 60.0);
        let n_unreconciled = mk_indel_var("T", "TA", 5, 0, 2, 9.0, 1, 24.0, 60.0);
        let m = evaluate_paired_polymer_noise(
            &t_var,
            &n_unreconciled,
            &t_var,
            "TA",
            "StrongSomatic",
            false,
            false,
            &ont_cfg,
        );
        assert!(
            m.errp_r > 0.0 && m.errp_r < 1.0,
            "vd2 > dp2 must clamp normal denominator to >= vd2 so mu < 1.0 and ERRP < 1.0, got {m:?}"
        );
    }

    /// Issue #197: Paired somatic `NoiseModality::Ont` clean-normal clonal escape (`vd2 <= 0 && dp2 >= 15`
    /// with `vd_eff >= 7` and `bi_af >= 0.23`), protecting `25%-64%`-purity somatic ONT repeat indels
    /// while preserving `PolymerNoise` filtering on shallow normals (`dp2 < 15`), contaminated normals
    /// (`vd2 >= 1`), low tumor depth (`vd_eff < 7`), and low biallelic VAF (`bi_af < 0.23`).
    #[test]
    fn issue_197_paired_ont_clean_normal_clonal_escape_and_boundaries() {
        let mut ont_cfg = Config::from_preset(WorkflowPreset::Ont);
        ont_cfg.bam = "tumor.bam|normal.bam".to_string();

        // Tumor clonal somatic repeat indel: VD=8 >= 7, RD=10, DP=36 (AF=0.2222 < 0.65, bi_af=8/18=0.4444 >= 0.23)
        let t_clonal = mk_indel_var("T", "TA", 8, 10, 36, 10.0, 1, 16.0, 60.0);

        // 1. Clean matched normal at exact `dp2 == 15` (`vd2 == 0`): escapes PolymerNoise (`!fires`)!
        let n_clean_15 = mk_indel_var("T", "T", 0, 15, 15, 10.0, 1, 22.0, 60.0);
        let m_escape = evaluate_paired_polymer_noise(
            &t_clonal,
            &n_clean_15,
            &t_clonal,
            "TA",
            "StrongSomatic",
            false,
            false,
            &ont_cfg,
        );
        assert!(
            m_escape.errp_r >= 0.005 && !m_escape.fires,
            "clean normal (vd2=0, dp2=15) with tumor vd>=7 & bi_af>=0.23 must escape PolymerNoise, got {m_escape:?}"
        );

        // 2. Shallow normal `dp2 == 14 < 15` (`vd2 == 0`): still fires PolymerNoise!
        let n_shallow_14 = mk_indel_var("T", "T", 0, 14, 14, 10.0, 1, 22.0, 60.0);
        assert!(
            evaluate_paired_polymer_noise(
                &t_clonal,
                &n_shallow_14,
                &t_clonal,
                "TA",
                "StrongSomatic",
                false,
                false,
                &ont_cfg,
            )
            .fires,
            "shallow normal dp2=14 < 15 must still fire PolymerNoise"
        );

        // 3. Shared-stutter normal `vd2 == 1` (`dp2 == 25 >= 15`): still fires PolymerNoise!
        let n_shared_1 = mk_indel_var("T", "TA", 1, 24, 25, 10.0, 1, 22.0, 60.0);
        assert!(
            evaluate_paired_polymer_noise(
                &t_clonal,
                &n_shared_1,
                &t_clonal,
                "TA",
                "LikelySomatic",
                false,
                false,
                &ont_cfg,
            )
            .fires,
            "contaminated normal vd2=1 must still fire PolymerNoise"
        );

        // 4. Tumor `vd_eff == 6 < 7` even with clean deep normal (`vd2=0, dp2=25`): still fires!
        let t_vd6 = mk_indel_var("T", "TA", 6, 10, 20, 10.0, 1, 16.0, 60.0);
        let n_clean_25 = mk_indel_var("T", "T", 0, 25, 25, 10.0, 1, 22.0, 60.0);
        assert!(
            evaluate_paired_polymer_noise(
                &t_vd6,
                &n_clean_25,
                &t_vd6,
                "TA",
                "StrongSomatic",
                false,
                false,
                &ont_cfg,
            )
            .fires,
            "tumor vd=6 < 7 must still fire PolymerNoise"
        );

        // 5. Tumor `vd_eff == 7 >= 7` but `bi_af = 7 / (25 + 7) = 0.21875 < 0.23` with clean normal: still fires!
        let t_low_biaf = mk_indel_var("T", "TA", 7, 25, 32, 10.0, 1, 16.0, 60.0);
        assert!(
            evaluate_paired_polymer_noise(
                &t_low_biaf,
                &n_clean_25,
                &t_low_biaf,
                "TA",
                "StrongSomatic",
                false,
                false,
                &ont_cfg,
            )
            .fires,
            "tumor bi_af=0.21875 < 0.23 must still fire PolymerNoise"
        );
    }
}
