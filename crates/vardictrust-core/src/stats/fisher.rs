//! Fisher's Exact Test implementation matching VarDictJava (`--fisher` and default exact modes).

use crate::types::round_half_even;

/// Maximum support length (`1,048,576` points = `8 MiB` per `Vec<f64>`) evaluated via
/// the precomputed dense `logdc` path (`AR-11`). Tables with `support_len <= 1_048_576`
/// and `m + n <= i32::MAX` execute the untouched dense path for 100% bit-exact parity;
/// larger tables evaluate on the fly over the unimodal active window `[w_lo, w_hi]`
/// where `ln P(j) - ln P(mode) >= -750.0` (`exp(-750) == 0.0`). The cap keeps the
/// per-instance `logdc` + scratch buffers at a few MiB instead of hundreds: instances
/// are built per variant inside Rayon workers (audit finding 13).
const MAX_DENSE_FISHER_SUPPORT: usize = 1_048_576;
/// Log-probability relative cutoff (`-750.0`) bounding the unimodal active window where `exp(x) == 0.0` in IEEE-754 `f64`.
const UNIMODAL_LOG_CUTOFF: f64 = -750.0;
/// Exact IEEE-754 `f64` natural-log underflow threshold (`-746.0`): for all `d < -746.0`, `d.exp() == 0.0` (`-745.133...` is the smallest subnormal).
const EXP_UNDERFLOW_LN_F64: f64 = -746.0;

#[inline]
fn exp_with_underflow_cutoff(d: f64) -> f64 {
    if d < EXP_UNDERFLOW_LN_F64 {
        0.0
    } else {
        d.exp()
    }
}

#[cfg(test)]
thread_local! {
    static UNIMODAL_LOG_EVAL_STEPS: std::cell::Cell<u64> = const { std::cell::Cell::new(0) };
}

#[cfg(test)]
fn reset_unimodal_log_eval_steps() {
    UNIMODAL_LOG_EVAL_STEPS.with(|c| c.set(0));
}

#[cfg(test)]
fn unimodal_log_eval_steps() -> u64 {
    UNIMODAL_LOG_EVAL_STEPS.with(|c| c.get())
}

/// Computes Fisher's Exact Test p-values and conditional MLE odds ratios
/// exactly matching the Java reference codebase.
#[derive(Debug, Clone)]
pub struct FisherExact {
    m: i32,
    n: i32,
    k: i32,
    x: i32,
    lo: i32,
    hi: i32,
    m64: i64,
    n64: i64,
    k64: i64,
    lo64: i64,
    hi64: i64,
    use_unimodal: bool,
    log_p3: f64,
    logdc: Vec<f64>,
    p_value_less: f64,
    p_value_greater: f64,
    p_value_two_sided: f64,
    mu_at_1: f64,
    java_fisher: bool,
}

impl FisherExact {
    /// Constructs a new contingency table and performs calculations (R `fisher.test` mode).
    ///
    /// The contingency table has layout:
    /// ```text
    ///          Fwd       Rev
    /// Ref:   ref_fwd   ref_rev   |  m (total Ref)
    /// Alt:   alt_fwd   alt_rev   |  n (total Alt)
    ///        -----------------
    ///          k (Fwd)   (Rev)
    /// ```
    pub fn new(ref_fwd: i32, ref_rev: i32, alt_fwd: i32, alt_rev: i32) -> Self {
        Self::new_with_mode(ref_fwd, ref_rev, alt_fwd, alt_rev, false)
    }

    /// Constructs a new contingency table emulating `FisherExact.java` (`--fisher` mode),
    /// where `logdc` entries are rounded to 7 decimals (`roundHalfEven("0.0000000", value)`)
    /// and sums are accumulated in standard IEEE-754 `f64`.
    pub fn new_java(ref_fwd: i32, ref_rev: i32, alt_fwd: i32, alt_rev: i32) -> Self {
        Self::new_with_mode(ref_fwd, ref_rev, alt_fwd, alt_rev, true)
    }

    /// Constructs a new contingency table with explicit R (`false`) vs Java `--fisher` (`true`) mode.
    pub fn new_with_mode(
        ref_fwd: i32,
        ref_rev: i32,
        alt_fwd: i32,
        alt_rev: i32,
        java_fisher: bool,
    ) -> Self {
        // Guard against negative cell counts where R `stats::fisher.test` and
        // `FisherExact.java:67` (`HypergeometricDistribution`) throw (`AGENTS.md §11`).
        let ref_fwd = ref_fwd.max(0);
        let ref_rev = ref_rev.max(0);
        let alt_fwd = alt_fwd.max(0);
        let alt_rev = alt_rev.max(0);
        let m = ref_fwd.saturating_add(ref_rev);
        let n = alt_fwd.saturating_add(alt_rev);
        let k = ref_fwd.saturating_add(alt_fwd);
        let x = ref_fwd;
        let lo = std::cmp::max(0, k.saturating_sub(n));
        let hi = std::cmp::min(k, m);

        let m64 = i64::from(ref_fwd) + i64::from(ref_rev);
        let n64 = i64::from(alt_fwd) + i64::from(alt_rev);
        let k64 = i64::from(ref_fwd) + i64::from(alt_fwd);
        let lo64 = std::cmp::max(0, k64 - n64);
        let hi64 = std::cmp::min(k64, m64);
        let support_len64 = if hi64 < lo64 {
            0
        } else {
            usize::try_from(hi64 - lo64 + 1).unwrap_or(usize::MAX)
        };
        let fits_dense_i32 = m64 <= i64::from(i32::MAX)
            && n64 <= i64::from(i32::MAX)
            && k64 <= i64::from(i32::MAX)
            && (m64 + n64) <= i64::from(i32::MAX);
        let use_unimodal = !fits_dense_i32 || support_len64 > MAX_DENSE_FISHER_SUPPORT;

        if ref_fwd >= 0
            && ref_rev >= 0
            && alt_fwd >= 0
            && alt_rev >= 0
            && lo64 == hi64
            && i64::from(x) == lo64
        {
            return Self {
                m,
                n,
                k,
                x,
                lo,
                hi,
                m64,
                n64,
                k64,
                lo64,
                hi64,
                use_unimodal,
                log_p3: 0.0,
                logdc: Vec::new(),
                p_value_less: 1.0,
                p_value_greater: 1.0,
                p_value_two_sided: 1.0,
                mu_at_1: f64::NAN,
                java_fisher,
            };
        }

        let log_p3 = if use_unimodal {
            compute_log_p3_i64(m64, n64, k64, java_fisher)
        } else {
            0.0
        };

        let mut fisher = FisherExact {
            m,
            n,
            k,
            x,
            lo,
            hi,
            m64,
            n64,
            k64,
            lo64,
            hi64,
            use_unimodal,
            log_p3,
            logdc: Vec::new(),
            p_value_less: 0.0,
            p_value_greater: 0.0,
            p_value_two_sided: 0.0,
            mu_at_1: f64::NAN,
            java_fisher,
        };

        if use_unimodal {
            fisher.calculate_p_value_unimodal();
        } else {
            fisher.logdc = fisher.logdc_dhyper(m, n, k);
            fisher.calculate_p_value();
        }
        fisher
    }

    #[inline]
    fn support_len(&self) -> usize {
        if self.hi < self.lo {
            0
        } else {
            (self.hi as i64 - self.lo as i64 + 1) as usize
        }
    }

    /// Density of the central hypergeometric distribution on its support.
    fn logdc_dhyper(&self, m: i32, n: i32, k: i32) -> Vec<f64> {
        let len = self.support_len();
        if i64::from(m) + i64::from(n) == 0 {
            return vec![0.0; len];
        }
        let mut logdc = Vec::with_capacity(len);
        if self.java_fisher {
            let population_size = m.saturating_add(n);
            let pop = population_size as f64;
            let p = (k as f64) / pop;
            let q = ((i64::from(population_size) - i64::from(k)) as f64) / pop;
            let p3 = cm3_log_binomial_probability(k, population_size, p, q);
            for i in 0..len {
                let element = self.lo.saturating_add(i as i32);
                let mut value = cm3_hypergeometric_log_probability_with_p3(
                    element,
                    population_size,
                    m,
                    k,
                    self.lo,
                    self.hi,
                    p,
                    q,
                    p3,
                );
                if value.is_nan() {
                    value = 0.0;
                }
                value = round_half_even(value, 7);
                logdc.push(value);
            }
        } else {
            for i in 0..len {
                let element = self.lo.saturating_add(i as i32);
                let mut value = crate::stats::hypergeom::hypergeom_pmf(
                    element as f64,
                    m as f64,
                    n as f64,
                    k as f64,
                    true,
                );
                if value.is_nan() {
                    value = 0.0;
                }
                logdc.push(value);
            }
        }
        logdc
    }

    /// Determine the MLE for ncp by solving E(X) = x, where the expectation is with respect to H.
    fn mle(&self, x: f64) -> f64 {
        let eps = f64::EPSILON;
        let (lo_f, hi_f) = if self.use_unimodal {
            (self.lo64 as f64, self.hi64 as f64)
        } else {
            (self.lo as f64, self.hi as f64)
        };
        if x == lo_f {
            return 0.0;
        }
        if x == hi_f {
            return f64::INFINITY;
        }
        // Function-local per-thread scratch, passed by `&mut` into every
        // `mnhyper` evaluation below (including all `uniroot` iterations).
        // Never shared across rayon workers; each call owns its buffer, so no
        // cross-thread aliasing is possible. MLE tolerance `eps.powf(0.25)`
        // is verbatim.
        let mut scratch = if self.use_unimodal {
            Vec::new()
        } else {
            Vec::with_capacity(self.support_len())
        };
        let mut left_scratch = Vec::new();
        let mu = if x == self.x as f64 && !self.mu_at_1.is_nan() {
            self.mu_at_1
        } else if self.use_unimodal {
            self.mnhyper_unimodal_with(1.0, &mut scratch, &mut left_scratch)
        } else {
            self.mnhyper_with(1.0, &mut scratch)
        };
        let tol = eps.powf(0.25);
        if self.use_unimodal {
            let mut tol_val = tol;
            let mut maxit = 1000;
            return if mu > x {
                let mut f =
                    |t: f64| self.mnhyper_unimodal_with(t, &mut scratch, &mut left_scratch) - x;
                let f_lower = f(0.0);
                crate::stats::zeroin::zeroin_c(
                    0.0,
                    1.0,
                    f_lower,
                    mu - x,
                    &mut f,
                    &mut tol_val,
                    &mut maxit,
                )
            } else if mu < x {
                let mut f = |t: f64| {
                    self.mnhyper_unimodal_with(1.0 / t, &mut scratch, &mut left_scratch) - x
                };
                let f_lower = f(eps);
                if !self.java_fisher && f_lower < 0.0 {
                    f64::INFINITY
                } else {
                    1.0 / crate::stats::zeroin::zeroin_c(
                        eps,
                        1.0,
                        f_lower,
                        mu - x,
                        &mut f,
                        &mut tol_val,
                        &mut maxit,
                    )
                }
            } else {
                1.0
            };
        }
        if mu > x {
            let f = |t: f64| self.mnhyper_with(t, &mut scratch) - x;
            crate::stats::zeroin::uniroot(0.0, 1.0, f, tol)
        } else if mu < x {
            let mut f = |t: f64| self.mnhyper_with(1.0 / t, &mut scratch) - x;
            if self.java_fisher {
                1.0 / crate::stats::zeroin::uniroot(eps, 1.0, f, tol)
            } else {
                let f_lower = f(eps);
                if f_lower < 0.0 {
                    f64::INFINITY
                } else {
                    let f_upper = f(1.0);
                    let mut tol_val = tol;
                    let mut maxit = 1000;
                    1.0 / crate::stats::zeroin::zeroin_c(
                        eps,
                        1.0,
                        f_lower,
                        f_upper,
                        &mut f,
                        &mut tol_val,
                        &mut maxit,
                    )
                }
            }
        } else {
            1.0
        }
    }

    fn mnhyper_unimodal_with(
        &self,
        ncp: f64,
        scratch: &mut Vec<f64>,
        left_scratch: &mut Vec<f64>,
    ) -> f64 {
        if ncp == 0.0 {
            return self.lo64 as f64;
        }
        if ncp.is_infinite() {
            return self.hi64 as f64;
        }
        let w_lo = self.dnhyper_window_into(ncp, scratch, left_scratch);
        for (i, prob) in scratch.iter_mut().enumerate() {
            let supp = (w_lo + i as i64) as f64;
            *prob *= supp;
        }
        if self.java_fisher {
            java_stream_sum(scratch)
        } else {
            crate::stats::f80::f80_sum(scratch)
        }
    }

    /// Scratch-based mean evaluation. `scratch` is a function-local per-thread
    /// buffer (`&mut` only, never shared across threads); the products are
    /// formed in place in support order and summed with the same
    /// `java_stream_sum` vs `f80_sum` split as before, so results are
    /// element-for-element identical to the previous allocating version.
    pub(crate) fn mnhyper_with(&self, ncp: f64, scratch: &mut Vec<f64>) -> f64 {
        if self.use_unimodal {
            let mut left_scratch = Vec::new();
            return self.mnhyper_unimodal_with(ncp, scratch, &mut left_scratch);
        }
        if ncp == 0.0 {
            return self.lo as f64;
        }
        if ncp.is_infinite() {
            return self.hi as f64;
        }
        self.dnhyper_into(ncp, scratch);
        for (i, prob) in scratch.iter_mut().enumerate() {
            let supp = self.lo.saturating_add(i as i32) as f64;
            *prob *= supp;
        }
        if self.java_fisher {
            java_stream_sum(scratch)
        } else {
            crate::stats::f80::f80_sum(scratch)
        }
    }

    /// Density of the non-central hypergeometric distribution on its support,
    /// written into the caller-owned scratch buffer `out` (function-local
    /// per-thread `&mut Vec`, never shared across rayon workers). The loop
    /// order, max-subtraction, summation choice, and normalization are
    /// identical to the previous allocating `dnhyper`; only the allocations
    /// are gone (single buffer reused in place).
    fn dnhyper_into(&self, ncp: f64, out: &mut Vec<f64>) {
        let len = self.support_len();
        out.clear();
        out.reserve(len);
        let ln_ncp = ncp.ln();
        for i in 0..len {
            let logdc_val = self.logdc.get(i).copied().unwrap_or(0.0);
            let supp_val = self.lo.saturating_add(i as i32) as f64;
            out.push(logdc_val + ln_ncp * supp_val);
        }
        let mut max_result = f64::NEG_INFINITY;
        for &val in out.iter() {
            if val > max_result {
                max_result = val;
            }
        }
        for val in out.iter_mut() {
            *val = exp_with_underflow_cutoff(*val - max_result);
        }
        let sum = if self.java_fisher {
            java_stream_sum(out)
        } else {
            crate::stats::f80::f80_sum(out)
        };
        for val in out.iter_mut() {
            *val /= sum;
        }
    }

    fn fmt_odds_ratio<W: core::fmt::Write>(&self, out: &mut W) -> core::fmt::Result {
        let odd_ratio = self.mle(self.x as f64);
        if odd_ratio.is_infinite() {
            out.write_str("Inf")
        } else if odd_ratio == odd_ratio.round() {
            write!(out, "{odd_ratio:.0}")
        } else {
            let rounded = self.round_result(odd_ratio);
            if self.java_fisher {
                crate::variations::write_java_double_into(out, rounded)
            } else {
                write!(out, "{rounded}")
            }
        }
    }

    /// Formats the odds ratio into a 32-byte stack buffer without heap allocation.
    #[inline]
    pub(crate) fn odds_ratio_buf(&self) -> crate::types::StackBuf<32> {
        let mut buf = crate::types::StackBuf::<32>::new();
        let _ = self.fmt_odds_ratio(&mut buf);
        buf
    }

    /// Appends the formatted odds ratio directly into `out` without clearing `out`.
    #[inline]
    pub fn write_odds_ratio_into(&self, out: &mut String) {
        let _ = self.fmt_odds_ratio(out);
    }

    /// Returns the odds ratio formatted as String, matching Java (`--fisher`) or R outputs.
    /// Ports `FisherExact.java:149-156`.
    pub fn get_odds_ratio(&self) -> String {
        self.odds_ratio_buf().as_str().to_string()
    }

    /// Returns the two-sided p-value.
    pub fn get_p_value(&self) -> f64 {
        self.round_result(self.p_value_two_sided)
    }

    /// Returns the one-sided "greater" p-value.
    pub fn get_p_value_greater(&self) -> f64 {
        self.round_result(self.p_value_greater)
    }

    /// Returns the one-sided "less" p-value.
    pub fn get_p_value_less(&self) -> f64 {
        self.round_result(self.p_value_less)
    }

    #[inline]
    fn round_result(&self, value: f64) -> f64 {
        if self.java_fisher {
            round_as_r_java(value)
        } else {
            round_as_r_fround5(value)
        }
    }

    fn calculate_p_value(&mut self) {
        self.p_value_less = self.pnhyper(self.x, false);
        self.p_value_greater = self.pnhyper(self.x, true);

        let rel_err = 1.0 + 1e-7;
        // Function-local per-thread scratch buffers, passed by `&mut` only
        // (never shared across rayon workers). The collect-then-sum shape is
        // kept verbatim: candidates are gathered in density order, then summed
        // with the same `iter().sum()` vs `f80_sum` split as before.
        let mut density = Vec::with_capacity(self.support_len());
        self.dnhyper_into(1.0, &mut density);
        let target_idx = self
            .x
            .checked_sub(self.lo)
            .and_then(|d| usize::try_from(d).ok())
            .unwrap_or(usize::MAX);
        let target = density.get(target_idx).copied().unwrap_or(0.0);
        let threshold = target * rel_err;
        if self.x == self.lo || self.x == self.hi {
            density.retain(|&el| el <= threshold);
            self.p_value_two_sided = if self.java_fisher {
                density.iter().copied().sum()
            } else {
                crate::stats::f80::f80_sum(&density)
            };
        } else {
            let filtered = density.iter().copied().filter(|&el| el <= threshold);
            self.p_value_two_sided = if self.java_fisher {
                filtered.sum()
            } else {
                crate::stats::f80::f80_sum_iter(filtered)
            };
            for (i, prob) in density.iter_mut().enumerate() {
                let supp = self.lo.saturating_add(i as i32) as f64;
                *prob *= supp;
            }
            self.mu_at_1 = if self.java_fisher {
                java_stream_sum(&density)
            } else {
                crate::stats::f80::f80_sum(&density)
            };
        }
    }

    fn pnhyper(&self, q: i32, upper_tail: bool) -> f64 {
        if self.use_unimodal {
            let mut density = Vec::new();
            let mut left_scratch = Vec::new();
            let w_lo = self.dnhyper_window_into(1.0, &mut density, &mut left_scratch);
            let w_hi = w_lo + (density.len() as i64) - 1;
            return self.pnhyper_unimodal(i64::from(q), upper_tail, w_lo, w_hi);
        }
        if i64::from(self.m) + i64::from(self.n) == 0 {
            return 1.0;
        }
        if self.java_fisher {
            if upper_tail {
                if q <= self.lo {
                    return 1.0;
                }
                if q > self.hi {
                    return 0.0;
                }
            } else {
                if q < self.lo {
                    return 0.0;
                }
                if q >= self.hi {
                    return 1.0;
                }
            }
            let pop = self.m.saturating_add(self.n);
            let pop_f = pop as f64;
            let p = (self.k as f64) / pop_f;
            let q_prob = ((i64::from(pop) - i64::from(self.k)) as f64) / pop_f;
            let p3 = cm3_log_binomial_probability(self.k, pop, p, q_prob);
            let prob = |i: i32| -> f64 {
                let lp = cm3_hypergeometric_log_probability_with_p3(
                    i, pop, self.m, self.k, self.lo, self.hi, p, q_prob, p3,
                );
                if lp == f64::NEG_INFINITY {
                    0.0
                } else {
                    exp_with_underflow_cutoff(lp)
                }
            };
            if upper_tail {
                let mut x0 = self.hi;
                let mut ret = prob(x0);
                while x0 > q {
                    x0 -= 1;
                    ret += prob(x0);
                }
                return ret;
            } else {
                let mut x0 = self.lo;
                let mut ret = prob(x0);
                while x0 < q {
                    x0 += 1;
                    ret += prob(x0);
                }
                return ret;
            }
        }
        if upper_tail {
            crate::stats::hypergeom::hypergeom_cdf(
                (i64::from(q) - 1) as f64,
                self.m as f64,
                self.n as f64,
                self.k as f64,
                false,
            )
        } else {
            crate::stats::hypergeom::hypergeom_cdf(
                q as f64,
                self.m as f64,
                self.n as f64,
                self.k as f64,
                true,
            )
        }
    }
}

#[derive(Clone, Copy)]
struct HyperLogConsts {
    pop64: i64,
    mf: f64,
    nf: f64,
    mp: f64,
    mq: f64,
    np: f64,
    nq: f64,
    p: f64,
    q: f64,
    stirl_m: f64,
    stirl_n: f64,
    half_log_scale_minus_p3: f64,
}

impl FisherExact {
    #[inline]
    fn hyper_log_consts(&self) -> HyperLogConsts {
        let pop64 = self.m64 + self.n64;
        if pop64 <= 0 {
            return HyperLogConsts {
                pop64,
                mf: 0.0,
                nf: 0.0,
                mp: 0.0,
                mq: 0.0,
                np: 0.0,
                nq: 0.0,
                p: 0.0,
                q: 0.0,
                stirl_m: 0.0,
                stirl_n: 0.0,
                half_log_scale_minus_p3: 0.0,
            };
        }
        let pop = pop64 as f64;
        let mf = self.m64 as f64;
        let nf = self.n64 as f64;
        let p = (self.k64 as f64) / pop;
        let q = ((pop64 - self.k64) as f64) / pop;
        let (stirl_m, stirl_n) = if self.java_fisher {
            (
                cm3_stirling_error_unimodal(mf),
                cm3_stirling_error_unimodal(nf),
            )
        } else {
            (
                crate::stats::hypergeom::stirling_error(mf),
                crate::stats::hypergeom::stirling_error(nf),
            )
        };
        let half_log_scale_minus_p3 = if mf > 0.0 && nf > 0.0 {
            -0.5 * ((std::f64::consts::TAU / mf) * (std::f64::consts::TAU / nf)).ln() - self.log_p3
        } else {
            -self.log_p3
        };
        HyperLogConsts {
            pop64,
            mf,
            nf,
            mp: mf * p,
            mq: mf * q,
            np: nf * p,
            nq: nf * q,
            p,
            q,
            stirl_m,
            stirl_n,
            half_log_scale_minus_p3,
        }
    }

    #[inline]
    fn raw_log_hyper_i64_fast(&self, j: i64, c: &HyperLogConsts) -> f64 {
        #[cfg(test)]
        UNIMODAL_LOG_EVAL_STEPS.with(|steps| steps.set(steps.get().saturating_add(1)));

        if j < self.lo64 || j > self.hi64 {
            return f64::NEG_INFINITY;
        }
        if c.pop64 <= 0 {
            return 0.0;
        }
        let kj = self.k64 - j;
        if self.java_fisher {
            if j > 0 && j < self.m64 && kj > 0 && kj < self.n64 {
                let jf = j as f64;
                let mjf = (self.m64 - j) as f64;
                let kjf = kj as f64;
                let nkjf = (self.n64 - kj) as f64;
                let ret = (c.stirl_m
                    - cm3_stirling_error_unimodal(jf)
                    - cm3_stirling_error_unimodal(mjf)
                    - cm3_deviance_part(jf, c.mp)
                    - cm3_deviance_part(mjf, c.mq))
                    + (c.stirl_n
                        - cm3_stirling_error_unimodal(kjf)
                        - cm3_stirling_error_unimodal(nkjf)
                        - cm3_deviance_part(kjf, c.np)
                        - cm3_deviance_part(nkjf, c.nq));
                let prod = (jf * mjf) * (kjf * nkjf);
                return -0.5 * prod.ln() + ret + c.half_log_scale_minus_p3;
            }
            let p1 = cm3_log_binomial_probability_i64_stirl(j, self.m64, c.p, c.q, c.stirl_m);
            let p2 = cm3_log_binomial_probability_i64_stirl(kj, self.n64, c.p, c.q, c.stirl_n);
            p1 + p2 - self.log_p3
        } else if self.k64 == 0 {
            if j == 0 {
                0.0
            } else {
                f64::NEG_INFINITY
            }
        } else if j > 0 && j < self.m64 && kj > 0 && kj < self.n64 && c.p > 0.0 && c.q > 0.0 {
            let jf = j as f64;
            let mjf = (self.m64 - j) as f64;
            let kjf = kj as f64;
            let nkjf = (self.n64 - kj) as f64;
            let lc = (c.stirl_m
                - crate::stats::hypergeom::stirling_error(jf)
                - crate::stats::hypergeom::stirling_error(mjf)
                - crate::stats::hypergeom::binomial_deviance(jf, c.mp)
                - crate::stats::hypergeom::binomial_deviance(mjf, c.mq))
                + (c.stirl_n
                    - crate::stats::hypergeom::stirling_error(kjf)
                    - crate::stats::hypergeom::stirling_error(nkjf)
                    - crate::stats::hypergeom::binomial_deviance(kjf, c.np)
                    - crate::stats::hypergeom::binomial_deviance(nkjf, c.nq));
            let prod = (jf * mjf) * (kjf * nkjf);
            lc - 0.5 * prod.ln() + c.half_log_scale_minus_p3
        } else {
            let p1 = crate::stats::hypergeom::log_binomial_pmf(j as f64, c.mf, c.p, c.q);
            let p2 = crate::stats::hypergeom::log_binomial_pmf(kj as f64, c.nf, c.p, c.q);
            p1 + p2 - self.log_p3
        }
    }

    #[inline]
    fn raw_log_hyper_i64(&self, j: i64) -> f64 {
        let c = self.hyper_log_consts();
        self.raw_log_hyper_i64_fast(j, &c)
    }

    #[inline]
    fn logdc_from_raw(&self, mut value: f64) -> f64 {
        if self.m64 + self.n64 == 0 {
            return 0.0;
        }
        if value.is_nan() {
            value = 0.0;
        }
        if self.java_fisher {
            value = round_half_even(value, 7);
        }
        value
    }

    #[inline]
    fn logdc_at_i64(&self, j: i64) -> f64 {
        if self.m64 + self.n64 == 0 {
            return 0.0;
        }
        self.logdc_from_raw(self.raw_log_hyper_i64(j))
    }

    fn noncentral_mode_i64(&self, ncp: f64) -> i64 {
        if self.lo64 >= self.hi64 || ncp <= 0.0 {
            return self.lo64;
        }
        if !ncp.is_finite() {
            return self.hi64;
        }
        let mf = self.m64 as f64;
        let nf = self.n64 as f64;
        let kf = self.k64 as f64;
        let j_star = if ncp <= 1.0 {
            let lf = self.lo64 as f64;
            let ml = (mf + 1.0) - lf;
            let kl = (kf + 1.0) - lf;
            let nl = nf - kf + lf;
            let c1 = ncp * ml * kl - lf * nl;
            if c1 <= 0.0 {
                lf
            } else {
                let a1 = 1.0 - ncp;
                let b1 = lf + nl + ncp * (ml + kl);
                let disc = (b1 * b1 + 4.0 * a1 * c1).max(0.0).sqrt();
                let denom = b1 + disc;
                if denom <= 0.0 || !denom.is_finite() {
                    lf
                } else {
                    lf + (2.0 * c1) / denom
                }
            }
        } else {
            let eta = 1.0 / ncp;
            let hf = self.hi64 as f64;
            let mr = (mf + 1.0) - hf;
            let kr = (kf + 1.0) - hf;
            let nr = nf - kf + hf;
            let c2 = eta * hf * nr - mr * kr;
            if c2 <= 0.0 {
                hf
            } else {
                let a2 = 1.0 - eta;
                let b2 = mr + kr + eta * (hf + nr);
                let disc = (b2 * b2 + 4.0 * a2 * c2).max(0.0).sqrt();
                let denom = b2 + disc;
                if denom > 0.0 {
                    hf - (2.0 * c2) / denom
                } else {
                    hf
                }
            }
        };

        let mut mode = if j_star.is_finite() {
            (j_star.floor() as i64).clamp(self.lo64, self.hi64)
        } else {
            self.lo64
        };
        let ln_ncp = ncp.ln();
        let mut logdc_cur = self.logdc_at_i64(mode);
        for _ in 0..8 {
            if mode >= self.hi64 {
                break;
            }
            let cand = mode + 1;
            let logdc_cand = self.logdc_at_i64(cand);
            if (logdc_cand - logdc_cur) + ln_ncp > 0.0 {
                mode = cand;
                logdc_cur = logdc_cand;
            } else {
                break;
            }
        }
        for _ in 0..8 {
            if mode <= self.lo64 {
                break;
            }
            let cand = mode - 1;
            let logdc_cand = self.logdc_at_i64(cand);
            if (logdc_cand - logdc_cur) - ln_ncp > 0.0 {
                mode = cand;
                logdc_cur = logdc_cand;
            } else {
                break;
            }
        }
        mode
    }

    fn dnhyper_window_into(
        &self,
        ncp: f64,
        out: &mut Vec<f64>,
        left_scratch: &mut Vec<f64>,
    ) -> i64 {
        self.dnhyper_window_with_raw_into(ncp, out, left_scratch, None)
    }

    fn dnhyper_window_with_raw_into(
        &self,
        ncp: f64,
        out: &mut Vec<f64>,
        left_scratch: &mut Vec<f64>,
        mut raw_out: Option<&mut Vec<f64>>,
    ) -> i64 {
        out.clear();
        left_scratch.clear();
        if let Some(ref mut r) = raw_out {
            r.clear();
        }
        if self.hi64 < self.lo64 {
            return self.lo64;
        }
        let c = self.hyper_log_consts();
        let ln_ncp = ncp.ln();
        let mode = self.noncentral_mode_i64(ncp);
        let raw_mode = self.raw_log_hyper_i64_fast(mode, &c);
        let logdc_mode = self.logdc_from_raw(raw_mode);

        let mut raw_left = Vec::new();
        let mut j = mode;
        while j > self.lo64 {
            j -= 1;
            let raw_j = self.raw_log_hyper_i64_fast(j, &c);
            let rel = (self.logdc_from_raw(raw_j) - logdc_mode) + ln_ncp * ((j - mode) as f64);
            if rel < UNIMODAL_LOG_CUTOFF {
                break;
            }
            left_scratch.push(rel);
            if raw_out.is_some() {
                raw_left.push(raw_j);
            }
        }
        let w_lo = mode - (left_scratch.len() as i64);

        let est_cap = left_scratch.len().saturating_mul(2).saturating_add(1);
        out.reserve(est_cap);
        out.extend(left_scratch.iter().rev().copied());
        out.push(0.0);
        if let Some(ref mut r) = raw_out {
            r.reserve(est_cap);
            r.extend(raw_left.iter().rev().copied());
            r.push(raw_mode);
        }

        let mut jr = mode;
        while jr < self.hi64 {
            jr += 1;
            let raw_jr = self.raw_log_hyper_i64_fast(jr, &c);
            let rel = (self.logdc_from_raw(raw_jr) - logdc_mode) + ln_ncp * ((jr - mode) as f64);
            if rel < UNIMODAL_LOG_CUTOFF {
                break;
            }
            out.push(rel);
            if let Some(ref mut r) = raw_out {
                r.push(raw_jr);
            }
        }

        let mut max_result = f64::NEG_INFINITY;
        for &val in out.iter() {
            if val > max_result {
                max_result = val;
            }
        }
        for val in out.iter_mut() {
            let d = *val - max_result;
            *val = d.exp();
        }
        let sum = if self.java_fisher {
            java_stream_sum(out)
        } else {
            crate::stats::f80::f80_sum(out)
        };
        for val in out.iter_mut() {
            *val /= sum;
        }
        w_lo
    }

    #[cold]
    fn calculate_p_value_unimodal(&mut self) {
        let x64 = i64::from(self.x);
        if self.m64 + self.n64 > 0 && self.lo64 < self.hi64 {
            let c = self.hyper_log_consts();
            let mode1 = self.noncentral_mode_i64(1.0);
            let logdc_mode = self.logdc_from_raw(self.raw_log_hyper_i64_fast(mode1, &c));
            let logdc_x = self.logdc_from_raw(self.raw_log_hyper_i64_fast(x64, &c));
            if logdc_x - logdc_mode < UNIMODAL_LOG_CUTOFF {
                self.p_value_two_sided = 0.0;
                if x64 < mode1 {
                    self.p_value_less = 0.0;
                    self.p_value_greater = 1.0;
                } else {
                    self.p_value_less = 1.0;
                    self.p_value_greater = 0.0;
                }
                if x64 != self.lo64 && x64 != self.hi64 {
                    self.mu_at_1 =
                        (self.m64 as f64) * ((self.k64 as f64) / ((self.m64 + self.n64) as f64));
                }
                return;
            }
        }
        let mut density = Vec::new();
        let mut left_scratch = Vec::new();
        let mut raw_window = Vec::new();
        let w_lo = self.dnhyper_window_with_raw_into(
            1.0,
            &mut density,
            &mut left_scratch,
            if self.java_fisher {
                Some(&mut raw_window)
            } else {
                None
            },
        );
        let w_hi = w_lo + (density.len() as i64) - 1;

        if self.java_fisher {
            self.p_value_less = self.pnhyper_unimodal_cached(x64, false, w_lo, w_hi, &raw_window);
            self.p_value_greater = self.pnhyper_unimodal_cached(x64, true, w_lo, w_hi, &raw_window);
        } else {
            self.p_value_less = self.pnhyper_unimodal(x64, false, w_lo, w_hi);
            self.p_value_greater = self.pnhyper_unimodal(x64, true, w_lo, w_hi);
        }

        let rel_err = 1.0 + 1e-7;
        let target = if x64 >= w_lo && x64 <= w_hi {
            density.get((x64 - w_lo) as usize).copied().unwrap_or(0.0)
        } else {
            0.0
        };
        let threshold = target * rel_err;
        if x64 == self.lo64 || x64 == self.hi64 {
            density.retain(|&el| el <= threshold);
            self.p_value_two_sided = if self.java_fisher {
                density.iter().copied().sum()
            } else {
                crate::stats::f80::f80_sum(&density)
            };
        } else {
            let filtered = density.iter().copied().filter(|&el| el <= threshold);
            self.p_value_two_sided = if self.java_fisher {
                filtered.sum()
            } else {
                crate::stats::f80::f80_sum_iter(filtered)
            };
            for (i, prob) in density.iter_mut().enumerate() {
                let supp = (w_lo + i as i64) as f64;
                *prob *= supp;
            }
            self.mu_at_1 = if self.java_fisher {
                java_stream_sum(&density)
            } else {
                crate::stats::f80::f80_sum(&density)
            };
        }
    }

    fn pnhyper_unimodal_cached(
        &self,
        q64: i64,
        upper_tail: bool,
        w_lo: i64,
        w_hi: i64,
        raw_window: &[f64],
    ) -> f64 {
        if self.m64 + self.n64 == 0 {
            return 1.0;
        }
        let prob_at = |i: i64| -> f64 {
            #[cfg(test)]
            UNIMODAL_LOG_EVAL_STEPS.with(|steps| steps.set(steps.get().saturating_add(1)));
            let lp = raw_window
                .get((i - w_lo) as usize)
                .copied()
                .unwrap_or(f64::NEG_INFINITY);
            lp.exp()
        };
        if upper_tail {
            if q64 <= self.lo64 {
                return 1.0;
            }
            if q64 > self.hi64 || q64 > w_hi || w_hi < w_lo {
                return 0.0;
            }
            let stop_lo = q64.max(w_lo);
            let mut x0 = w_hi;
            let mut ret = prob_at(x0);
            while x0 > stop_lo {
                x0 -= 1;
                ret += prob_at(x0);
            }
            ret
        } else {
            if q64 < self.lo64 || q64 < w_lo || w_hi < w_lo {
                return 0.0;
            }
            if q64 >= self.hi64 {
                return 1.0;
            }
            let stop_hi = q64.min(w_hi);
            let mut x0 = w_lo;
            let mut ret = prob_at(x0);
            while x0 < stop_hi {
                x0 += 1;
                ret += prob_at(x0);
            }
            ret
        }
    }

    fn pnhyper_unimodal(&self, q64: i64, upper_tail: bool, w_lo: i64, w_hi: i64) -> f64 {
        if self.m64 + self.n64 == 0 {
            return 1.0;
        }
        if self.java_fisher {
            let prob = |i: i64| -> f64 {
                let lp = self.raw_log_hyper_i64(i);
                if lp == f64::NEG_INFINITY {
                    0.0
                } else {
                    lp.exp()
                }
            };
            if upper_tail {
                if q64 <= self.lo64 {
                    return 1.0;
                }
                if q64 > self.hi64 || q64 > w_hi || w_hi < w_lo {
                    return 0.0;
                }
                let stop_lo = q64.max(w_lo);
                let mut x0 = w_hi;
                let mut ret = prob(x0);
                while x0 > stop_lo {
                    x0 -= 1;
                    ret += prob(x0);
                }
                return ret;
            } else {
                if q64 < self.lo64 || q64 < w_lo || w_hi < w_lo {
                    return 0.0;
                }
                if q64 >= self.hi64 {
                    return 1.0;
                }
                let stop_hi = q64.min(w_hi);
                let mut x0 = w_lo;
                let mut ret = prob(x0);
                while x0 < stop_hi {
                    x0 += 1;
                    ret += prob(x0);
                }
                return ret;
            }
        }
        if upper_tail {
            crate::stats::hypergeom::hypergeom_cdf(
                (q64 - 1) as f64,
                self.m64 as f64,
                self.n64 as f64,
                self.k64 as f64,
                false,
            )
        } else {
            crate::stats::hypergeom::hypergeom_cdf(
                q64 as f64,
                self.m64 as f64,
                self.n64 as f64,
                self.k64 as f64,
                true,
            )
        }
    }
}

/// Apache Commons Math 3.6.1 `SaddlePointExpansion.EXACT_STIRLING_ERRORS`.
#[allow(clippy::excessive_precision)]
const CM3_EXACT_STIRLING_ERRORS: [f64; 31] = [
    0.0,
    0.15342640972002736,
    0.08106146679532726,
    0.05481412105191765,
    0.0413406959554093,
    0.03316287351993629,
    0.02767792568499834,
    0.023746163656297496,
    0.020790672103765093,
    0.018488450532673187,
    0.016644691189821193,
    0.015134973221917378,
    0.013876128823070748,
    0.012810465242920227,
    0.01189670994589177,
    0.011104559758206917,
    0.010411265261972096,
    0.009799416126158804,
    0.009255462182712733,
    0.008768700134139386,
    0.00833056343336287,
    0.00793411456431402,
    0.007573675487951841,
    0.007244554301320383,
    0.00694284010720953,
    0.006665247032707682,
    0.006408994188004207,
    0.006171712263039458,
    0.0059513701127588475,
    0.0057462165130101155,
    0.005554733551962801,
];

#[inline]
fn cm3_stirling_error_unimodal(z: f64) -> f64 {
    if z > 20_000_000.0 {
        return 0.08333333333333333 / z;
    }
    cm3_stirling_error(z)
}

/// Ports `org.apache.commons.math3.distribution.SaddlePointExpansion.getStirlingError`.
#[inline]
#[allow(clippy::excessive_precision)]
fn cm3_stirling_error(z: f64) -> f64 {
    if z < 15.0 {
        let z2 = 2.0 * z;
        if z2.floor() == z2 {
            return CM3_EXACT_STIRLING_ERRORS
                .get(z2 as usize)
                .copied()
                .unwrap_or(0.0);
        }
    }
    let z2 = z * z;
    (0.08333333333333333
        - (0.002777777777777778
            - (7.936507936507937e-4 - (5.952380952380953e-4 - 8.417508417508417e-4 / z2) / z2)
                / z2)
            / z2)
        / z
}

/// Ports `org.apache.commons.math3.distribution.SaddlePointExpansion.getDeviancePart`.
#[inline]
fn cm3_deviance_part(x: f64, mu: f64) -> f64 {
    if x == 0.0 && mu == 0.0 {
        return 0.0;
    }
    if (x - mu).abs() < 0.1 * (x + mu) {
        let d = x - mu;
        let v = d / (x + mu);
        let mut s1 = v * d;
        let mut ej = 2.0 * x * v;
        let v2 = v * v;
        for j in 1..1000i32 {
            let s = s1;
            ej *= v2;
            s1 = s + ej / (j * 2 + 1) as f64;
            if s1 == s {
                break;
            }
        }
        s1
    } else {
        x * (x / mu).ln() + mu - x
    }
}

/// Ports `org.apache.commons.math3.distribution.SaddlePointExpansion.logBinomialProbability`
/// widened to `i64` so `m + n > i32::MAX` never saturates.
#[inline]
fn cm3_log_binomial_probability_i64(x: i64, n: i64, p: f64, q: f64) -> f64 {
    cm3_log_binomial_probability_i64_stirl(x, n, p, q, cm3_stirling_error(n as f64))
}

#[inline]
fn cm3_log_binomial_probability_i64_stirl(x: i64, n: i64, p: f64, q: f64, stirl_n: f64) -> f64 {
    let nf = n as f64;
    if x == 0 {
        if p < 0.1 {
            -cm3_deviance_part(nf, nf * q) - nf * p
        } else {
            nf * q.ln()
        }
    } else if x == n {
        if q < 0.1 {
            -cm3_deviance_part(nf, nf * p) - nf * q
        } else {
            nf * p.ln()
        }
    } else {
        let xf = x as f64;
        let n_minus_x = (n - x) as f64;
        let ret = stirl_n
            - cm3_stirling_error(xf)
            - cm3_stirling_error(n_minus_x)
            - cm3_deviance_part(xf, nf * p)
            - cm3_deviance_part(n_minus_x, nf * q);
        let f = std::f64::consts::TAU * xf * n_minus_x / nf;
        -0.5 * f.ln() + ret
    }
}

#[inline]
fn compute_log_p3_i64(m64: i64, n64: i64, k64: i64, java_fisher: bool) -> f64 {
    let pop64 = m64 + n64;
    if pop64 <= 0 || k64 < 0 || k64 > pop64 {
        return 0.0;
    }
    let pop = pop64 as f64;
    let p = (k64 as f64) / pop;
    let q = ((pop64 - k64) as f64) / pop;
    if java_fisher {
        cm3_log_binomial_probability_i64(k64, pop64, p, q)
    } else if k64 == 0 {
        0.0
    } else {
        crate::stats::hypergeom::log_binomial_pmf(k64 as f64, pop, p, q)
    }
}

/// Ports `org.apache.commons.math3.distribution.SaddlePointExpansion.logBinomialProbability`.
#[inline]
#[allow(clippy::excessive_precision)]
fn cm3_log_binomial_probability(x: i32, n: i32, p: f64, q: f64) -> f64 {
    let nf = n as f64;
    if x == 0 {
        if p < 0.1 {
            -cm3_deviance_part(nf, nf * q) - nf * p
        } else {
            nf * q.ln()
        }
    } else if x == n {
        if q < 0.1 {
            -cm3_deviance_part(nf, nf * p) - nf * q
        } else {
            nf * p.ln()
        }
    } else {
        let xf = x as f64;
        let n_minus_x = (i64::from(n) - i64::from(x)) as f64;
        let ret = cm3_stirling_error(nf)
            - cm3_stirling_error(xf)
            - cm3_stirling_error(n_minus_x)
            - cm3_deviance_part(xf, nf * p)
            - cm3_deviance_part(n_minus_x, nf * q);
        let f = std::f64::consts::TAU * xf * n_minus_x / nf;
        -0.5 * f.ln() + ret
    }
}

/// Ports `org.apache.commons.math3.distribution.HypergeometricDistribution.logProbability`
/// with hoisted `(p, q, p3)` invariants (`AR-26`: keeps `(p1 + p2) - p3` parenthesized verbatim).
#[inline]
#[expect(
    clippy::too_many_arguments,
    reason = "hoisted hypergeometric invariants avoid per-point recomputation"
)]
fn cm3_hypergeometric_log_probability_with_p3(
    x: i32,
    population_size: i32,
    number_of_successes: i32,
    sample_size: i32,
    lo: i32,
    hi: i32,
    p: f64,
    q: f64,
    p3: f64,
) -> f64 {
    if x < lo || x > hi {
        return f64::NEG_INFINITY;
    }
    let p1 = cm3_log_binomial_probability(x, number_of_successes, p, q);
    let p2 = cm3_log_binomial_probability(
        sample_size.saturating_sub(x),
        population_size.saturating_sub(number_of_successes),
        p,
        q,
    );
    (p1 + p2) - p3
}

/// Emulates OpenJDK's `DoubleStream.sum()` (`Collectors.sumWithCompensation` + `computeFinalSum`),
/// used by `FisherExact.java:112` and `FisherExact.java:129`.
fn java_stream_sum(values: &[f64]) -> f64 {
    let mut sum = 0.0_f64;
    let mut comp = 0.0_f64;
    let mut simple_sum = 0.0_f64;
    for &v in values {
        let tmp = v - comp;
        let velvel = sum + tmp;
        comp = (velvel - sum) - tmp;
        sum = velvel;
        simple_sum += v;
    }
    let tmp = sum - comp;
    if tmp.is_nan() && simple_sum.is_infinite() {
        simple_sum
    } else {
        tmp
    }
}

/// Ports `FisherExact.round_as_r` (`FisherExact.java:164-169`) for `--fisher` mode.
fn round_as_r_java(value: f64) -> f64 {
    let multiplied = value * 100000.0;
    let rounded = round_half_even(multiplied, 0) / 100000.0;
    if rounded == 0.0 {
        0.0
    } else if rounded == 1.0 {
        1.0
    } else {
        rounded
    }
}

/// Exact IEEE-754 `f64` 5-decimal round-half-to-even for non-`--fisher` mode:
/// compares the two bounding 5-decimal candidates `floor(x * 1e5) / 1e5` and
/// `ceil(x * 1e5) / 1e5` directly against `x` in IEEE-754 `f64`, breaking exact
/// ties to the even integer significand.
fn round_as_r_fround5(value: f64) -> f64 {
    if !value.is_finite() || value.abs() >= (1u64 << 52) as f64 / 100000.0 {
        return round_as_r_java(value);
    }
    let scaled = value * 100000.0;
    let k_lo = scaled.floor();
    let k_hi = scaled.ceil();
    let x_lo = k_lo / 100000.0;
    let x_hi = k_hi / 100000.0;
    let d_lo = (value - x_lo).abs();
    let d_hi = (x_hi - value).abs();
    let rounded = if d_lo < d_hi {
        x_lo
    } else if d_hi < d_lo {
        x_hi
    } else if (k_lo as i64) & 1 == 0 {
        x_lo
    } else {
        x_hi
    };
    if rounded == 0.0 {
        0.0
    } else if rounded == 1.0 {
        1.0
    } else {
        rounded
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_logdc_case1() {
        let fisher = FisherExact::new(11, 12, 1, 2);
        let logdc = &fisher.logdc;
        let expected = [-2.4696392, -1.0345547, -0.8675006, -1.9661129];
        assert_eq!(logdc.len(), expected.len());
        for (a, b) in logdc.iter().zip(expected.iter()) {
            assert!((a - b).abs() < 1e-6);
        }
    }

    #[test]
    fn test_s7_sbf_p_value() {
        let fisher = FisherExact::new(418, 421, 3, 2);
        assert_eq!(fisher.get_p_value(), 0.68601);
    }

    #[test]
    fn test_reference_cases() {
        let test_cases = vec![
            ((121, 55, 18, 23), 0.00378, 0.99908, 0.00287, 2.79657),
            ((121, 5, 18, 23), 0.0, 1.0, 0.0, 29.86184),
            ((37, 76, 1, 1), 1.0, 0.55362, 0.89275, 0.49015),
            ((0, 0, 1, 0), 1.0, 1.0, 1.0, 0.0),
            ((1, 0, 1, 0), 1.0, 1.0, 1.0, 0.0),
            ((0, 0, 0, 0), 1.0, 1.0, 1.0, 0.0),
            ((0, 1, 1, 0), 1.0, 0.5, 1.0, 0.0),
            ((1, 1, 1, 0), 1.0, 0.66667, 1.0, 0.0),
            ((1, 1, 1, 1), 1.0, 0.83333, 0.83333, 1.0),
            ((10, 10, 10, 1), 0.04722, 0.02599, 0.99802, 0.10703),
            ((10, 10, 10, 0), 0.01099, 0.00615, 1.0, 0.0),
            ((69, 1, 74, 95), 0.0, 1.0, 0.0, 87.68597),
            ((41, 86, 1, 1), 0.54688, 0.54687, 0.89571, 0.47973),
            ((130, 189, 1, 0), 0.40937, 0.40937, 1.0, 0.0),
            ((83, 40, 1, 2), 0.25746, 0.96473, 0.25746, 4.09908),
            ((74, 117, 1, 0), 0.39062, 0.39063, 1.0, 0.0),
            ((60, 62, 2, 0), 0.49593, 0.24797, 1.0, 0.0),
            ((43, 83, 1, 1), 1.0, 0.57111, 0.88361, 0.52091),
            ((78, 40, 1, 1), 1.0, 0.88515, 0.56849, 1.93844),
        ];

        for ((r_fwd, r_rev, a_fwd, a_rev), p_two, p_less, p_greater, odd_ratio) in test_cases {
            let fisher = FisherExact::new(r_fwd, r_rev, a_fwd, a_rev);
            let p_two_calc = fisher.get_p_value();
            let p_less_calc = fisher.get_p_value_less();
            let p_greater_calc = fisher.get_p_value_greater();
            let odd_ratio_calc: f64 = fisher.get_odds_ratio().parse().unwrap_or(0.0);

            // Compare rounded to 5 decimal places
            let r_p_two = round_half_even(p_two_calc, 5);
            let r_p_less = round_half_even(p_less_calc, 5);
            let r_p_greater = round_half_even(p_greater_calc, 5);
            let r_odd_ratio = round_half_even(odd_ratio_calc, 5);

            println!(
                "counts: ({}, {}, {}, {}) | raw_p_two: {}, raw_p_less: {}, raw_p_greater: {}, raw_odd: {}",
                r_fwd, r_rev, a_fwd, a_rev, fisher.p_value_two_sided, fisher.p_value_less, fisher.p_value_greater, fisher.mle(fisher.x as f64)
            );

            assert!(
                (r_p_two - p_two).abs() <= 1.1e-5,
                "Fail two-sided on ({}, {}, {}, {}): expected {}, got {}",
                r_fwd,
                r_rev,
                a_fwd,
                a_rev,
                p_two,
                r_p_two
            );
            assert!(
                (r_p_less - p_less).abs() <= 1.1e-5,
                "Fail less on ({}, {}, {}, {}): expected {}, got {}",
                r_fwd,
                r_rev,
                a_fwd,
                a_rev,
                p_less,
                r_p_less
            );
            assert!(
                (r_p_greater - p_greater).abs() <= 1.1e-5,
                "Fail greater on ({}, {}, {}, {}): expected {}, got {}",
                r_fwd,
                r_rev,
                a_fwd,
                a_rev,
                p_greater,
                r_p_greater
            );
            assert!(
                (r_odd_ratio - odd_ratio).abs() <= 1.1e-5,
                "Fail odd ratio on ({}, {}, {}, {}): expected {}, got {}",
                r_fwd,
                r_rev,
                a_fwd,
                a_rev,
                odd_ratio,
                r_odd_ratio
            );
        }
    }

    #[test]
    fn test_cross_check_fishers_exact() {
        use fishers_exact::fishers_exact;

        let mut count = 0;
        // Step by 4 to sample the space quickly and keep the test fast (<0.05s)
        for r_fwd in (0..35).step_by(4) {
            for r_rev in (0..35).step_by(4) {
                for a_fwd in (0..35).step_by(4) {
                    for a_rev in (0..35).step_by(4) {
                        if r_fwd + r_rev + a_fwd + a_rev == 0 {
                            continue;
                        }
                        let fisher = FisherExact::new(r_fwd, r_rev, a_fwd, a_rev);
                        if let Ok(p) =
                            fishers_exact(&[r_fwd as u32, r_rev as u32, a_fwd as u32, a_rev as u32])
                        {
                            let our_p = fisher.p_value_two_sided;
                            let our_p_less = fisher.p_value_less;
                            let our_p_greater = fisher.p_value_greater;

                            assert!(
                                (our_p - p.two_tail_pvalue).abs() <= 1e-4,
                                "Mismatch two-tail at ({}, {}, {}, {}): ours={}, crate={}",
                                r_fwd,
                                r_rev,
                                a_fwd,
                                a_rev,
                                our_p,
                                p.two_tail_pvalue
                            );
                            assert!(
                                (our_p_less - p.less_pvalue).abs() <= 1e-4,
                                "Mismatch less at ({}, {}, {}, {}): ours={}, crate={}",
                                r_fwd,
                                r_rev,
                                a_fwd,
                                a_rev,
                                our_p_less,
                                p.less_pvalue
                            );
                            assert!(
                                (our_p_greater - p.greater_pvalue).abs() <= 1e-4,
                                "Mismatch greater at ({}, {}, {}, {}): ours={}, crate={}",
                                r_fwd,
                                r_rev,
                                a_fwd,
                                a_rev,
                                our_p_greater,
                                p.greater_pvalue
                            );
                            count += 1;
                        }
                    }
                }
            }
        }
        println!("Cross-checked {} cases with fishers_exact crate", count);
    }

    #[test]
    fn test_chr10_odds_ratio() {
        let f = FisherExact::new(27, 17, 3, 8);
        assert_eq!(f.get_odds_ratio(), "4.12268");
    }

    #[test]
    #[allow(clippy::excessive_precision)]
    fn test_chrx_sbf() {
        let f = FisherExact::new(86, 41, 0, 1);
        let p = f.p_value_two_sided;

        // The exact raw value generated by R (and reproduced by hypergeom_pmf)
        let r_raw = 0.32812500000000006;

        assert!(
            (p - r_raw).abs() < 1e-15,
            "Raw p-value {} deviated too far from exact R raw {}",
            p,
            r_raw
        );

        // The formatted value must be exactly 0.32813 (banker's rounding of 0.32812500000000006)
        assert_eq!(f.get_p_value(), 0.32813);
    }

    #[test]
    fn test_fisher_chr1_66987255() {
        let f = FisherExact::new(0, 42, 2, 85);
        assert_eq!(f.get_p_value_less(), 0.45313);
    }

    #[test]
    fn test_fisher_chr8_132972774() {
        let f = FisherExact::new(7, 8, 1, 4);
        assert_eq!(f.get_odds_ratio(), "3.30211");
    }

    #[test]
    fn test_fisher_chr16_16364166_sor() {
        let f = FisherExact::new(5, 21, 1, 12);
        assert_eq!(f.get_odds_ratio(), "2.79182");
    }

    #[test]
    fn test_fisher_chr17_76093187_sor() {
        let f = FisherExact::new(1, 65, 2, 31);
        assert_eq!(f.get_odds_ratio(), "0.24227");
    }

    #[test]
    fn test_java_fisher_ultradeep_parity() {
        let odd_cases = [
            ((3506, 936, 2, 2), "3.74441"),
            ((3463, 353, 1, 1), "9.79777"),
            ((1327, 50, 1, 1), "26.2886"),
            ((8742, 9897, 2, 6), "2.64965"),
            ((3150, 4037, 1, 1), "0.78032"),
            ((7143, 8187, 1, 2), "1.74489"),
            ((6051, 7004, 1, 2), "1.72779"),
            ((11019, 7350, 2, 12), "8.99336"),
            ((6489, 5960, 1, 5), "5.44288"),
            ((4617, 4347, 1, 4), "4.24747"),
            ((4636, 4638, 2, 16), "7.99514"),
            ((4550, 3886, 1, 7), "8.19429"),
            ((3742, 2601, 1, 4), "5.75367"),
            ((3601, 2577, 1, 4), "5.58853"),
            ((2530, 3095, 1, 4), "3.26911"),
            ((3931, 6596, 1, 4), "2.38369"),
            ((1874, 194, 1, 1), "9.63757"),
            ((777, 572, 1, 4), "5.42793"),
            ((1792, 2602, 1, 3), "2.06578"),
            ((10, 8, 1, 3), "3.53775"),
            ((11, 1, 9, 3), "3.4803"),
            ((11, 2, 7, 6), "4.43009"),
            ((18, 14, 2, 6), "3.73129"),
        ];
        for ((rf, rr, af, ar), expected_or) in odd_cases {
            let f = FisherExact::new_java(rf, rr, af, ar);
            assert_eq!(
                f.get_odds_ratio(),
                expected_or,
                "failed odds ratio for ({rf}, {rr}, {af}, {ar})"
            );
        }

        let pval_cases = [((2437, 3314, 0, 3), 0.26742), ((730, 497, 1, 2), 0.56967)];
        for ((rf, rr, af, ar), expected_p) in pval_cases {
            let f = FisherExact::new_java(rf, rr, af, ar);
            assert_eq!(
                f.get_p_value(),
                expected_p,
                "failed p-value for ({rf}, {rr}, {af}, {ar})"
            );
        }
    }

    #[test]
    fn linux_x86_64_r_fisher_canaries() {
        assert_eq!(FisherExact::new(9, 6, 5, 1).get_odds_ratio(), "0.31603");
        assert_eq!(FisherExact::new(27, 17, 3, 8).get_odds_ratio(), "4.12268");
        assert_eq!(FisherExact::new(10, 8, 1, 3).get_odds_ratio(), "3.53774");
        assert_eq!(FisherExact::new(2, 150, 7, 183).get_odds_ratio(), "0.34953");
    }

    #[test]
    fn fisher_java_odds_ratio_double_to_string_pins() {
        assert_eq!(
            FisherExact::new_java(2, 300, 300, 2).get_odds_ratio(),
            "1.0E-4"
        );
        assert_eq!(
            FisherExact::new_java(2, 400, 400, 2).get_odds_ratio(),
            "6.0E-5"
        );
        assert_eq!(
            FisherExact::new_java(1, 2, 1200, 1).get_odds_ratio(),
            "6.2E-4"
        );
        assert_eq!(
            FisherExact::new_java(1, 100, 100, 1).get_odds_ratio(),
            "1.6E-4"
        );
        assert_eq!(FisherExact::new_java(1, 1, 1, 8).get_odds_ratio(), "6.0");
        assert_eq!(FisherExact::new_java(8, 1, 1, 1).get_odds_ratio(), "6.0");
        assert_eq!(
            FisherExact::new_java(200, 1, 4, 800).get_odds_ratio(),
            "16384.0"
        );
        assert_eq!(
            FisherExact::new_java(300, 3, 3, 1200).get_odds_ratio(),
            "16384.0"
        );
        // R mode keeps non-scientific formatting ("0.0001")
        assert_eq!(FisherExact::new(2, 300, 300, 2).get_odds_ratio(), "0.0001");
    }

    #[test]
    fn fisher_java_oracle_table() {
        let tsv = include_str!("../../testdata/fisher/java_fisher_oracle.tsv");
        let mut count = 0usize;
        for (line_no, line) in tsv.lines().enumerate() {
            if line.starts_with('#') || line.trim().is_empty() {
                continue;
            }
            let cols: Vec<&str> = line.split('\t').collect();
            assert_eq!(cols.len(), 11, "line {}: expected 11 columns", line_no + 1);
            let rf: i32 = cols[0].parse().unwrap();
            let rr: i32 = cols[1].parse().unwrap();
            let af: i32 = cols[2].parse().unwrap();
            let ar: i32 = cols[3].parse().unwrap();
            let p_two_bits = u64::from_str_radix(cols[5], 16).unwrap();
            let p_less_bits = u64::from_str_radix(cols[7], 16).unwrap();
            let p_greater_bits = u64::from_str_radix(cols[9], 16).unwrap();
            let expected_or = cols[10];

            let fe = FisherExact::new_java(rf, rr, af, ar);
            assert_eq!(
                fe.get_p_value().to_bits(),
                p_two_bits,
                "line {} ({rf},{rr},{af},{ar}) p_two: got {} [0x{:016x}], expected {} [0x{:016x}]",
                line_no + 1,
                fe.get_p_value(),
                fe.get_p_value().to_bits(),
                cols[4],
                p_two_bits
            );
            assert_eq!(
                fe.get_p_value_less().to_bits(),
                p_less_bits,
                "line {} ({rf},{rr},{af},{ar}) p_less: got {} [0x{:016x}], expected {} [0x{:016x}]",
                line_no + 1,
                fe.get_p_value_less(),
                fe.get_p_value_less().to_bits(),
                cols[6],
                p_less_bits
            );
            assert_eq!(
                fe.get_p_value_greater().to_bits(),
                p_greater_bits,
                "line {} ({rf},{rr},{af},{ar}) p_greater: got {} [0x{:016x}], expected {} [0x{:016x}]",
                line_no + 1,
                fe.get_p_value_greater(),
                fe.get_p_value_greater().to_bits(),
                cols[8],
                p_greater_bits
            );
            assert_eq!(
                fe.get_odds_ratio(),
                expected_or,
                "line {} ({rf},{rr},{af},{ar}) odd_ratio: got {}, expected {}",
                line_no + 1,
                fe.get_odds_ratio(),
                expected_or
            );
            count += 1;
        }
        assert!(count >= 250, "expected >= 250 oracle rows, got {count}");
    }

    #[test]
    fn fisher_r_oracle_table() {
        let tsv = include_str!("../../testdata/fisher/r_fisher_oracle.tsv");
        let mut count = 0usize;
        for (line_no, line) in tsv.lines().enumerate() {
            if line.starts_with('#') || line.trim().is_empty() {
                continue;
            }
            let cols: Vec<&str> = line.split('\t').collect();
            assert_eq!(cols.len(), 8, "line {}: expected 8 columns", line_no + 1);
            let rf: i32 = cols[0].parse().unwrap();
            let rr: i32 = cols[1].parse().unwrap();
            let af: i32 = cols[2].parse().unwrap();
            let ar: i32 = cols[3].parse().unwrap();
            let expected_p_two: f64 = cols[4].parse().unwrap();
            let expected_p_less: f64 = cols[5].parse().unwrap();
            let expected_p_greater: f64 = cols[6].parse().unwrap();
            let expected_or = cols[7];

            let fe = FisherExact::new(rf, rr, af, ar);
            assert_eq!(
                fe.get_p_value().to_bits(),
                expected_p_two.to_bits(),
                "line {} ({rf},{rr},{af},{ar}) R p_two: got {}, expected {}",
                line_no + 1,
                fe.get_p_value(),
                expected_p_two
            );
            assert_eq!(
                fe.get_p_value_less().to_bits(),
                expected_p_less.to_bits(),
                "line {} ({rf},{rr},{af},{ar}) R p_less: got {}, expected {}",
                line_no + 1,
                fe.get_p_value_less(),
                expected_p_less
            );
            assert_eq!(
                fe.get_p_value_greater().to_bits(),
                expected_p_greater.to_bits(),
                "line {} ({rf},{rr},{af},{ar}) R p_greater: got {}, expected {}",
                line_no + 1,
                fe.get_p_value_greater(),
                expected_p_greater
            );
            assert_eq!(
                fe.get_odds_ratio(),
                expected_or,
                "line {} ({rf},{rr},{af},{ar}) R odd_ratio: got {}, expected {}",
                line_no + 1,
                fe.get_odds_ratio(),
                expected_or
            );
            count += 1;
        }
        assert!(count >= 250, "expected >= 250 oracle rows, got {count}");
    }

    fn cap_span_rows(tsv: &str) -> Vec<(i32, i32, i32, i32, f64, f64, f64)> {
        tsv.lines()
            .filter(|l| !l.starts_with('#') && !l.trim().is_empty())
            .map(|l| {
                let cols: Vec<&str> = l.split('\t').collect();
                assert_eq!(cols.len(), 7, "malformed cap-span oracle row: {l}");
                (
                    cols[0].parse().expect("ref_fwd"),
                    cols[1].parse().expect("ref_rev"),
                    cols[2].parse().expect("alt_fwd"),
                    cols[3].parse().expect("alt_rev"),
                    cols[4].parse().expect("p_two"),
                    cols[5].parse().expect("p_less"),
                    cols[6].parse().expect("p_greater"),
                )
            })
            .collect()
    }

    /// Differential against the pinned Java/R oracles on tables whose support
    /// spans `MAX_DENSE_FISHER_SUPPORT` (dense below the cap, unimodal above it).
    /// Tolerance 1e-6: unlike the exact-bit oracle tables above, the cap-spanning
    /// rows may evaluate on the unimodal window.
    #[test]
    fn cap_span_oracle_differential() {
        let tables = [
            (
                true,
                include_str!("../../testdata/fisher/java_cap_span_fisher_oracle.tsv"),
            ),
            (
                false,
                include_str!("../../testdata/fisher/r_cap_span_fisher_oracle.tsv"),
            ),
        ];
        for (java_mode, tsv) in tables {
            let rows = cap_span_rows(tsv);
            assert_eq!(rows.len(), 6, "cap-span oracle row count");
            let mut below = 0usize;
            let mut above = 0usize;
            for (rf, rr, af, ar, p_two, p_less, p_greater) in rows {
                let fe = FisherExact::new_with_mode(rf, rr, af, ar, java_mode);
                if fe.support_len() <= MAX_DENSE_FISHER_SUPPORT {
                    below += 1;
                } else {
                    above += 1;
                }
                let ctx = format!("({rf},{rr},{af},{ar}) java={java_mode}");
                assert!(
                    (fe.p_value_two_sided - p_two).abs() <= 1e-6,
                    "p_two {ctx}: got {}, oracle {p_two}",
                    fe.p_value_two_sided
                );
                assert!(
                    (fe.p_value_less - p_less).abs() <= 1e-6,
                    "p_less {ctx}: got {}, oracle {p_less}",
                    fe.p_value_less
                );
                assert!(
                    (fe.p_value_greater - p_greater).abs() <= 1e-6,
                    "p_greater {ctx}: got {}, oracle {p_greater}",
                    fe.p_value_greater
                );
            }
            assert!(
                below > 0 && above > 0,
                "cap-span oracle must span MAX_DENSE_FISHER_SUPPORT (below={below}, above={above})"
            );
        }
    }

    #[test]
    fn mu_at_1_reuse_and_boundary_invariants() {
        let interior_cases = [
            (
                (121, 55, 18, 23),
                (0.00378, 0.99908, 0.00287, "2.79657"),
                (0.00378, 0.99908, 0.00287, "2.79657"),
            ),
            (
                (83, 40, 1, 2),
                (0.25746, 0.96473, 0.25746, "4.09908"),
                (0.25746, 0.96473, 0.25746, "4.09908"),
            ),
            (
                (10, 10, 10, 1),
                (0.04722, 0.02599, 0.99802, "0.10703"),
                (0.04722, 0.02599, 0.99802, "0.10703"),
            ),
        ];

        let mut scratch = Vec::new();
        for ((rf, rr, af, ar), expected_r, expected_java) in interior_cases {
            for (java_mode, (exp_p, exp_less, exp_greater, exp_or)) in
                [(false, expected_r), (true, expected_java)]
            {
                let f = if java_mode {
                    FisherExact::new_java(rf, rr, af, ar)
                } else {
                    FisherExact::new(rf, rr, af, ar)
                };
                assert!(f.x > f.lo && f.x < f.hi);
                assert!(!f.mu_at_1.is_nan());
                assert_eq!(
                    f.mu_at_1.to_bits(),
                    f.mnhyper_with(1.0, &mut scratch).to_bits()
                );
                assert_eq!(f.get_p_value(), exp_p);
                assert_eq!(f.get_p_value_less(), exp_less);
                assert_eq!(f.get_p_value_greater(), exp_greater);
                assert_eq!(f.get_odds_ratio(), exp_or);

                let custom_x = if f.x - 1 > f.lo {
                    (f.x - 1) as f64
                } else {
                    (f.x + 1) as f64
                };
                assert_ne!(custom_x, f.x as f64);
                let mut f_uncached = f.clone();
                f_uncached.mu_at_1 = f64::NAN;
                assert_eq!(
                    f.mle(f.x as f64).to_bits(),
                    f_uncached.mle(f.x as f64).to_bits()
                );
                let mut f_poisoned = f.clone();
                f_poisoned.mu_at_1 = 1.0e300;
                assert_eq!(
                    f.mle(custom_x).to_bits(),
                    f_poisoned.mle(custom_x).to_bits()
                );
            }
        }

        let boundary_cases = [
            ((0, 0, 0, 0), (1.0, 1.0, 1.0, "0"), (1.0, 1.0, 1.0, "0")),
            (
                (0, 10, 10, 10),
                (0.01099, 0.00615, 1.0, "0"),
                (0.01099, 0.00615, 1.0, "0"),
            ),
            (
                (10, 0, 10, 10),
                (0.01099, 1.0, 0.00615, "Inf"),
                (0.01099, 1.0, 0.00615, "Inf"),
            ),
            (
                (10, 10, 10, 0),
                (0.01099, 0.00615, 1.0, "0"),
                (0.01099, 0.00615, 1.0, "0"),
            ),
        ];

        for ((rf, rr, af, ar), expected_r, expected_java) in boundary_cases {
            for (java_mode, (exp_p, exp_less, exp_greater, exp_or)) in
                [(false, expected_r), (true, expected_java)]
            {
                let f = if java_mode {
                    FisherExact::new_java(rf, rr, af, ar)
                } else {
                    FisherExact::new(rf, rr, af, ar)
                };
                assert!(f.x == f.lo || f.x == f.hi);
                assert!(f.mu_at_1.is_nan());
                assert_eq!(f.get_p_value(), exp_p);
                assert_eq!(f.get_p_value_less(), exp_less);
                assert_eq!(f.get_p_value_greater(), exp_greater);
                assert_eq!(f.get_odds_ratio(), exp_or);

                if f.hi - f.lo >= 2 {
                    let custom_x = (f.lo + 1) as f64;
                    assert_ne!(custom_x, f.x as f64);
                    let f_interior = if java_mode {
                        FisherExact::new_java(
                            f.lo + 1,
                            f.m - (f.lo + 1),
                            f.k - (f.lo + 1),
                            f.n - (f.k - (f.lo + 1)),
                        )
                    } else {
                        FisherExact::new(
                            f.lo + 1,
                            f.m - (f.lo + 1),
                            f.k - (f.lo + 1),
                            f.n - (f.k - (f.lo + 1)),
                        )
                    };
                    assert_eq!(
                        f.mle(custom_x).to_bits(),
                        f_interior.mle(custom_x).to_bits()
                    );
                }
            }
        }
    }

    fn new_full_without_fast_return(
        ref_fwd: i32,
        ref_rev: i32,
        alt_fwd: i32,
        alt_rev: i32,
        java_fisher: bool,
    ) -> FisherExact {
        let m = ref_fwd.saturating_add(ref_rev);
        let n = alt_fwd.saturating_add(alt_rev);
        let k = ref_fwd.saturating_add(alt_fwd);
        let x = ref_fwd;
        let lo = std::cmp::max(0, k.saturating_sub(n));
        let hi = std::cmp::min(k, m);

        let mut fisher = FisherExact {
            m,
            n,
            k,
            x,
            lo,
            hi,
            m64: i64::from(m),
            n64: i64::from(n),
            k64: i64::from(k),
            lo64: i64::from(lo),
            hi64: i64::from(hi),
            use_unimodal: false,
            log_p3: 0.0,
            logdc: Vec::new(),
            p_value_less: 0.0,
            p_value_greater: 0.0,
            p_value_two_sided: 0.0,
            mu_at_1: f64::NAN,
            java_fisher,
        };
        fisher.logdc = fisher.logdc_dhyper(m, n, k);
        fisher.calculate_p_value();
        fisher
    }

    #[test]
    fn degenerate_single_point_support_is_bit_identical_to_full_path() {
        let vals = [0, 1, 2, 10, 500, 50_000];
        let mut checked = 0usize;
        for &rf in &vals {
            for &rr in &vals {
                for &af in &vals {
                    for &ar in &vals {
                        let m = rf + rr;
                        let n = af + ar;
                        let k = rf + af;
                        let lo = std::cmp::max(0, k - n);
                        let hi = std::cmp::min(k, m);
                        if lo != hi {
                            continue;
                        }
                        for java_fisher in [false, true] {
                            let fast = FisherExact::new_with_mode(rf, rr, af, ar, java_fisher);
                            let full = new_full_without_fast_return(rf, rr, af, ar, java_fisher);

                            assert!(fast.logdc.is_empty());
                            assert_eq!(full.logdc.len(), 1);
                            assert_eq!(fast.get_p_value().to_bits(), full.get_p_value().to_bits());
                            assert_eq!(fast.get_p_value().to_bits(), 1.0_f64.to_bits());
                            assert_eq!(
                                fast.get_p_value_less().to_bits(),
                                full.get_p_value_less().to_bits()
                            );
                            assert_eq!(fast.get_p_value_less().to_bits(), 1.0_f64.to_bits());
                            assert_eq!(
                                fast.get_p_value_greater().to_bits(),
                                full.get_p_value_greater().to_bits()
                            );
                            assert_eq!(fast.get_p_value_greater().to_bits(), 1.0_f64.to_bits());
                            assert_eq!(fast.get_odds_ratio(), full.get_odds_ratio());
                            assert_eq!(fast.get_odds_ratio(), "0");
                            assert_eq!(
                                fast.mle(fast.x as f64).to_bits(),
                                full.mle(full.x as f64).to_bits()
                            );
                            assert_eq!(fast.mle(fast.x as f64).to_bits(), 0.0_f64.to_bits());
                            let mut s1 = Vec::new();
                            let mut s2 = Vec::new();
                            assert_eq!(
                                fast.mnhyper_with(1.0, &mut s1).to_bits(),
                                full.mnhyper_with(1.0, &mut s2).to_bits()
                            );
                            checked += 1;
                        }
                    }
                }
            }
        }
        assert!(checked > 0);
    }

    #[test]
    fn odds_ratio_buf_and_write_odds_ratio_into_match_get_odds_ratio() {
        fn reference_odds_ratio(fe: &FisherExact) -> String {
            let odd_ratio = fe.mle(fe.x as f64);
            if odd_ratio.is_infinite() {
                "Inf".to_string()
            } else if odd_ratio == odd_ratio.round() {
                format!("{:.0}", odd_ratio)
            } else {
                let rounded = fe.round_result(odd_ratio);
                if fe.java_fisher {
                    crate::variations::java_double_to_string(rounded)
                } else {
                    format!("{}", rounded)
                }
            }
        }

        let pinned_cases = [
            ((0, 0, 0, 0), false, Some("0")),
            ((0, 0, 0, 0), true, Some("0")),
            ((10, 0, 0, 10), false, Some("Inf")),
            ((10, 0, 0, 10), true, Some("Inf")),
            ((20, 10, 10, 5), false, Some("1")),
            ((20, 10, 10, 5), true, Some("1")),
            ((1_000_000, 1, 1, 1_000_000), false, None),
            ((1_000_000, 1, 1, 1_000_000), true, None),
            ((27, 17, 3, 8), false, Some("4.12268")),
            ((9, 6, 5, 1), false, Some("0.31603")),
            ((2, 300, 300, 2), false, Some("0.0001")),
            ((2, 300, 300, 2), true, Some("1.0E-4")),
            ((2, 400, 400, 2), true, Some("6.0E-5")),
            ((200, 1, 4, 800), true, Some("16384.0")),
        ];

        for ((rf, rr, af, ar), java_fisher, maybe_pin) in pinned_cases {
            let fe = FisherExact::new_with_mode(rf, rr, af, ar, java_fisher);
            let expected = reference_odds_ratio(&fe);
            if let Some(pin) = maybe_pin {
                assert_eq!(
                    expected, pin,
                    "pin mismatch for ({rf},{rr},{af},{ar}) java={java_fisher}"
                );
            }

            let buf = fe.odds_ratio_buf();
            assert_eq!(
                buf.as_str(),
                expected,
                "odds_ratio_buf mismatch for ({rf},{rr},{af},{ar}) java={java_fisher}"
            );
            assert_eq!(
                &*buf, expected,
                "odds_ratio_buf Deref mismatch for ({rf},{rr},{af},{ar}) java={java_fisher}"
            );
            assert_eq!(fe.get_odds_ratio(), expected);

            let mut fresh = String::new();
            fe.write_odds_ratio_into(&mut fresh);
            assert_eq!(fresh, expected);

            let mut prefixed = "prefix\t".to_string();
            fe.write_odds_ratio_into(&mut prefixed);
            assert_eq!(
                prefixed,
                format!("prefix\t{expected}"),
                "write_odds_ratio_into must append without clearing existing prefix"
            );
        }
    }

    #[test]
    fn unimodal_window_matches_dense_and_bounds_ultra_high_depth() {
        // 1. Just above MAX_DENSE_FISHER_SUPPORT: support_len = 16,777,217 must
        //    leave `logdc` empty instead of allocating multi-hundred-MiB dense vectors.
        let just_over = FisherExact::new(8_388_608, 8_388_608, 8_388_608, 8_388_608);
        assert!(
            just_over.logdc.is_empty(),
            "support_len > MAX_DENSE_FISHER_SUPPORT must use unimodal window without allocating logdc"
        );
        assert_eq!(just_over.get_p_value(), 1.0);
        assert_eq!(just_over.get_odds_ratio(), "1");

        // 2. Ultra-high depth: m = 100_000_000, n = 100_000_000, k = 50_000_000
        //    (support_len = 50_000_001) in both R and --fisher modes, plus m + n > i32::MAX.
        //    Verify deterministic window truncation and evaluation step counts rather than
        //    host-dependent sub-second wall times (AGENTS.md §14).
        for java_mode in [false, true] {
            reset_unimodal_log_eval_steps();
            let t0 = std::time::Instant::now();
            let fe = FisherExact::new_with_mode(
                25_003_000, 74_997_000, 24_997_000, 75_003_000, java_mode,
            );
            assert!(fe.logdc.is_empty());
            let mut win_1 = Vec::new();
            let mut left_1 = Vec::new();
            let _ = fe.dnhyper_window_into(1.0, &mut win_1, &mut left_1);
            assert!(
                !win_1.is_empty() && win_1.len() < 250_000,
                "unimodal active window at ncp=1.0 must stay < 250,000 points (<0.5% of 50M support), got {}",
                win_1.len()
            );
            let p2 = fe.get_p_value();
            let pl = fe.get_p_value_less();
            let pg = fe.get_p_value_greater();
            let or_str = fe.get_odds_ratio();
            let total_steps = unimodal_log_eval_steps();
            let elapsed_new = t0.elapsed();
            assert!(
                total_steps < 8_000_000,
                "ultra-high-depth unimodal + MLE steps (java={java_mode}) must stay << 50M support, got {total_steps}"
            );
            assert!(
                elapsed_new < std::time::Duration::from_secs(10),
                "ultra-high-depth FisherExact::new_with_mode + get_odds_ratio(java={java_mode}) hung: {elapsed_new:?}"
            );
            assert!(p2.is_finite() && (0.0..=1.0).contains(&p2));
            assert!(pl.is_finite() && (0.0..=1.0).contains(&pl));
            assert!(pg.is_finite() && (0.0..=1.0).contains(&pg));
            assert!(!or_str.is_empty() && or_str != "NaN");

            // m + n > i32::MAX (m = 1.2e9, n = 1.2e9, m + n = 2.4e9 > 2,147,483,647)
            let fe_wide = FisherExact::new_with_mode(
                600_000_000,
                600_000_000,
                600_000_000,
                600_000_000,
                java_mode,
            );
            assert!(fe_wide.logdc.is_empty());
            assert_eq!(fe_wide.get_p_value(), 1.0);
            assert_eq!(fe_wide.get_odds_ratio(), "1");

            // 2b. Fix Round 1: n < k (`lo64 = k - n > 0`) with observed `x` near `lo64`:
            //     `(x, m, n, k) = (400_000_001, 1_000_000_000, 400_000_000, 800_000_000)` ->
            //     `lo64 = 400_000_000`, `hi64 = 800_000_000`. Must NOT suffer `f64` cancellation
            //     in `noncentral_mode_i64` for tiny `ncp <= 1.0` during `mnhyper` / `mle`.
            reset_unimodal_log_eval_steps();
            let t_nk = std::time::Instant::now();
            let fe_nk =
                FisherExact::new_with_mode(400_000_001, 599_999_999, 399_999_999, 1, java_mode);
            assert_eq!(fe_nk.lo64, 400_000_000);
            assert_eq!(fe_nk.hi64, 800_000_000);
            assert!(fe_nk.logdc.is_empty());
            assert_eq!(fe_nk.noncentral_mode_i64(5e-17), 400_000_000);
            assert_eq!(fe_nk.noncentral_mode_i64(1e-12), 400_000_000);

            let mut win = Vec::new();
            let mut left = Vec::new();
            let w_lo = fe_nk.dnhyper_window_into(5e-17, &mut win, &mut left);
            assert_eq!(w_lo, 400_000_000);
            assert!(
                win.len() <= 64 && win.capacity() <= 128,
                "window at ncp=5e-17 must stay tiny, got len={} cap={}",
                win.len(),
                win.capacity()
            );
            let mu_tiny = fe_nk.mnhyper_with(5e-17, &mut win);
            assert!(
                (mu_tiny - 400_000_000.0).abs() < 1e-5,
                "mnhyper(5e-17) expected ~400_000_000.0, got {mu_tiny}"
            );
            let _ = fe_nk.dnhyper_window_into(f64::EPSILON.powf(0.25) * 0.5, &mut win, &mut left);
            assert!(
                !win.is_empty() && win.len() < 20_000,
                "initial zeroin_c midpoint window on n < k must stay < 20,000 points, got {}",
                win.len()
            );
            let or_nk = fe_nk.get_odds_ratio();
            let nk_steps = unimodal_log_eval_steps();
            let elapsed_nk = t_nk.elapsed();
            assert!(
                !or_nk.is_empty() && or_nk != "NaN" && or_nk != "Inf",
                "unexpected odds ratio for n < k near lo: {or_nk}"
            );
            assert!(
                nk_steps < 1_000_000,
                "n < k unimodal + MLE steps (java={java_mode}) must stay << 400M support, got {nk_steps}"
            );
            assert!(
                elapsed_nk < std::time::Duration::from_secs(10),
                "n < k ultra-high-depth FisherExact + mle + mnhyper(5e-17) (java={java_mode}) hung: {elapsed_nk:?}"
            );
        }

        // 3. Direct accuracy verification against the dense path at `support_len = 1_000`
        //    (m = 999, n = 999, k = 999 -> lo = 0, hi = 999, support_len = 1_000) across
        //    interior, symmetric, skewed, and extreme-tail tables in both R and `--fisher` modes,
        //    plus `n < k` (`lo = 500 > 0`) tables.
        let mut accuracy_tables: Vec<(i32, i32, i32, i32)> =
            [0, 1, 15, 250, 480, 500, 520, 750, 985, 998, 999]
                .into_iter()
                .map(|x| (x, 999 - x, 999 - x, x))
                .collect();
        for x in [500, 501, 505, 700, 899, 900] {
            // m = 1200, n = 400, k = 900 -> lo = 500, hi = 900 (n < k, lo > 0)
            accuracy_tables.push((x, 1_200 - x, 900 - x, x - 500));
        }
        for (rf, rr, af, ar) in accuracy_tables {
            let x = rf;
            for java_mode in [false, true] {
                let dense = FisherExact::new_with_mode(rf, rr, af, ar, java_mode);
                assert!(dense.support_len() <= 1_000 && !dense.use_unimodal);
                let mut unimod = FisherExact {
                    m: dense.m,
                    n: dense.n,
                    k: dense.k,
                    x: dense.x,
                    lo: dense.lo,
                    hi: dense.hi,
                    m64: dense.m64,
                    n64: dense.n64,
                    k64: dense.k64,
                    lo64: dense.lo64,
                    hi64: dense.hi64,
                    use_unimodal: true,
                    log_p3: compute_log_p3_i64(dense.m64, dense.n64, dense.k64, java_mode),
                    logdc: Vec::new(),
                    p_value_less: 0.0,
                    p_value_greater: 0.0,
                    p_value_two_sided: 0.0,
                    mu_at_1: f64::NAN,
                    java_fisher: java_mode,
                };
                unimod.calculate_p_value_unimodal();

                assert!(
                    (unimod.p_value_two_sided - dense.p_value_two_sided).abs() < 1e-12,
                    "two-sided diff at x={x} java={java_mode}: {} vs {}",
                    unimod.p_value_two_sided,
                    dense.p_value_two_sided
                );
                assert!(
                    (unimod.p_value_less - dense.p_value_less).abs() < 1e-12,
                    "less diff at x={x} java={java_mode}: {} vs {}",
                    unimod.p_value_less,
                    dense.p_value_less
                );
                assert!(
                    (unimod.p_value_greater - dense.p_value_greater).abs() < 1e-12,
                    "greater diff at x={x} java={java_mode}: {} vs {}",
                    unimod.p_value_greater,
                    dense.p_value_greater
                );
                assert_eq!(unimod.get_odds_ratio(), dense.get_odds_ratio());
                let mle_d = dense.mle(x as f64);
                let mle_u = unimod.mle(x as f64);
                if mle_d.is_finite() {
                    assert!(
                        (mle_u - mle_d).abs() / mle_d.max(1.0) < 1e-12,
                        "mle diff at x={x} java={java_mode}: {mle_u} vs {mle_d}"
                    );
                } else {
                    assert_eq!(mle_u, mle_d);
                }
            }
        }
    }

    /// At the dense/unimodal boundary the two evaluation paths must agree within
    /// 1e-12: the cap only changes how the hypergeometric is summed, not the value.
    #[test]
    fn cap_boundary_dense_and_unimodal_agree() {
        let total = i32::try_from(MAX_DENSE_FISHER_SUPPORT).expect("cap fits i32");
        let x = total / 2 - 642;
        let (rf, rr, af, ar) = (x, total - x, total - x, x);
        for java_mode in [false, true] {
            let unimodal = FisherExact::new_with_mode(rf, rr, af, ar, java_mode);
            assert!(unimodal.use_unimodal);
            assert_eq!(unimodal.support_len(), MAX_DENSE_FISHER_SUPPORT + 1);
            let dense = new_full_without_fast_return(rf, rr, af, ar, java_mode);
            assert!(!dense.use_unimodal);
            for (name, u, d) in [
                ("p_two", unimodal.p_value_two_sided, dense.p_value_two_sided),
                ("p_less", unimodal.p_value_less, dense.p_value_less),
                ("p_greater", unimodal.p_value_greater, dense.p_value_greater),
            ] {
                assert!(
                    (u - d).abs() < 1e-12,
                    "{name} java={java_mode}: unimodal {u} vs dense {d}"
                );
            }
        }
    }

    #[test]
    fn test_exp_underflow_ln_f64_zero_ulp_and_hoisted_p3_parity() {
        assert_eq!(EXP_UNDERFLOW_LN_F64, -746.0);
        for &d in &[
            0.0,
            -1.0,
            -700.0,
            -745.0,
            -745.133,
            -745.134,
            -746.0,
            -1e6,
            f64::NEG_INFINITY,
            f64::INFINITY,
        ] {
            let fast = exp_with_underflow_cutoff(d);
            let libm = d.exp();
            assert_eq!(
                fast.to_bits(),
                libm.to_bits(),
                "0-ULP mismatch at d={d}: fast={fast:e} ({:#x}) vs libm={libm:e} ({:#x})",
                fast.to_bits(),
                libm.to_bits()
            );
        }
        assert!(exp_with_underflow_cutoff(f64::NAN).is_nan());

        // Zero-population return guard before p3 division by pop=0
        let zero_pop = FisherExact::new_java(0, 0, 0, 0);
        assert_eq!(zero_pop.get_p_value(), 1.0);
        assert_eq!(zero_pop.pnhyper(0, false), 1.0);
        assert_eq!(zero_pop.pnhyper(0, true), 1.0);
        assert_eq!(zero_pop.logdc_dhyper(0, 0, 0), vec![0.0]);

        // Verify 0-ULP bit-exactness of hoisted p3 across diverse --fisher tables
        for &(rf, rr, af, ar) in &[
            (15, 18, 4, 21),
            (250, 310, 42, 88),
            (0, 120, 5, 95),
            (1200, 1400, 35, 110),
            (3, 0, 0, 4),
        ] {
            let fe = FisherExact::new_java(rf, rr, af, ar);
            let m = rf + rr;
            let n = af + ar;
            let k = rf + af;
            let pop = m + n;
            let pop_f = pop as f64;
            let p = (k as f64) / pop_f;
            let q = ((i64::from(pop) - i64::from(k)) as f64) / pop_f;
            for (idx, &got) in fe.logdc.iter().enumerate() {
                let x = fe.lo + idx as i32;
                let p1 = cm3_log_binomial_probability(x, m, p, q);
                let p2 = cm3_log_binomial_probability(k - x, pop - m, p, q);
                let p3 = cm3_log_binomial_probability(k, pop, p, q);
                let mut raw = (p1 + p2) - p3;
                if raw.is_nan() {
                    raw = 0.0;
                }
                let expected = round_half_even(raw, 7);
                assert_eq!(got.to_bits(), expected.to_bits());
            }
        }
    }

    #[test]
    fn test_lane3_f14a_fisher_negative_cell_clamp_and_extreme_mle_infinity() {
        // 1. Negative cell counts (crash inputs in FisherExact.java:67 and R stats::fisher.test):
        //    must clamp to 0 at entry rather than falling through to NaN / p=0 / OR=1.
        let neg_all_r = FisherExact::new(-5, -5, -5, -5);
        let neg_all_j = FisherExact::new_java(-5, -5, -5, -5);
        assert_eq!(neg_all_r.get_p_value(), 1.0);
        assert_eq!(neg_all_r.get_odds_ratio(), "0");
        assert_eq!(neg_all_j.get_p_value(), 1.0);
        assert_eq!(neg_all_j.get_odds_ratio(), "0");

        let neg_one_r = FisherExact::new(-1, 10, 5, 10);
        let zero_one_r = FisherExact::new(0, 10, 5, 10);
        assert_eq!(neg_one_r.get_p_value(), zero_one_r.get_p_value());
        assert_eq!(neg_one_r.get_odds_ratio(), "0");

        // 2. Extreme upper MLE where mu < x and f(eps) < 0.0 (true ncp > 1/eps = 4.5036e15):
        //    !java_fisher returns "Inf" (f64::INFINITY), while java_fisher keeps UnirootZeroIn's finite result verbatim.
        let unimod_r = FisherExact::new(200_000_000, 1, 1, 200_000_000);
        assert!(unimod_r.use_unimodal);
        assert_eq!(unimod_r.get_odds_ratio(), "Inf");

        let unimod_j = FisherExact::new_java(200_000_000, 1, 1, 200_000_000);
        assert!(unimod_j.use_unimodal);
        assert_ne!(unimod_j.get_odds_ratio(), "Inf");
        assert!(unimod_j.mle(200_000_000.0).is_finite());

        // Dense path (support_len = 5_000_002, m + n = 2_005_000_002 <= i32::MAX, OR ≈ 5e15 > 1/eps).
        // Forced explicitly: this support exceeds MAX_DENSE_FISHER_SUPPORT, so the
        // production constructor would route it to the unimodal window.
        let dense_r = new_full_without_fast_return(5_000_000, 1, 1, 1_999_999_999, false);
        assert!(!dense_r.use_unimodal);
        assert_eq!(dense_r.get_odds_ratio(), "Inf");

        let dense_j = new_full_without_fast_return(5_000_000, 1, 1, 1_999_999_999, true);
        assert!(!dense_j.use_unimodal);
        assert_ne!(dense_j.get_odds_ratio(), "Inf");
        assert!(dense_j.mle(5_000_000.0).is_finite());

        // 3. Exact f_lower == 0.0 boundary preserves 1.0 / eps matching R uniroot
        let mut tie_at_eps = FisherExact::new(1, 1, 1, 10);
        tie_at_eps.lo = 0;
        tie_at_eps.hi = 2;
        tie_at_eps.x = 1;
        tie_at_eps.mu_at_1 = 0.5;
        tie_at_eps.logdc = vec![0.0, 0.0, -2.0 * (1.0 / f64::EPSILON).ln()];
        assert_eq!(tie_at_eps.mle(1.0), 1.0 / f64::EPSILON);
        assert_eq!(tie_at_eps.get_odds_ratio(), "4503599627370496");
    }
}
