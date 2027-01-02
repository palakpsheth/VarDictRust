//! Sample-adaptive `NetAsym` 12-channel MAP EM read-pair orientation-bias model
//! (`--orientation-bias[=MAX_AF:MIN_SOB:MAX_OBP|learn[:MAX_FDR]|annotate|off]`).
//!
//! Learns directional single-stranded DNA damage priors ($\hat{\pi}_{\text{F1}}, \hat{\pi}_{\text{F2}}$)
//! across all 12 single-nucleotide substitution channels (`A>C` .. `T>G`) on post-bucketing
//! `SpillableVcfAccumulator` SNV winners whose reference reads satisfy $0.10 \le r_1 / R \le 0.90$,
//! excluding `DuplexBalanced` molecules from artifact bias counts and subtracting symmetric PCR /
//! mutational-signature overdispersion $\min(\hat{\pi}_{\text{F1}}, \hat{\pi}_{\text{F2}})$.
//!
//! # References
//! - Costello M et al., *Nucleic Acids Res.* 2013 (`doi:10.1093/nar/gks1443`) — acoustic shearing 8-oxoG (`G>T`/`C>A`) orientation bias.
//! - Chen L et al., *Science* 2017 (`doi:10.1126/science.aai8690`) — ssDNA pre-ligation damage & end-repair nick translation.
//! - Benjamin D et al., *bioRxiv* 2019 (`doi:10.1101/861054`) — Bayesian read-orientation artifact mixture model.
//! - Alexandrov LB et al., *Nature* 2020 (`doi:10.1038/s41586-020-1943-3`) — COSMIC `SBS7` UV `C>T` symmetric mutational signature.
//! - Xiao W et al., *Nat. Biotechnol.* 2021 (`doi:10.1038/s41587-021-00994-5`) — FDA SEQC2 FFPE fixation timecourse (`0h`, `2h`, `6h`, `24h`).
//! - Zhang Y et al., *Genome Biol.* 2022 (`doi:10.1186/s13059-022-02709-8`) — FFPE within-block position-dependent quality degradation.

use crate::noise::{beta_continued_fraction, lgamma};
use crate::types::round_half_even_compat;

/// Default posterior local-FDR cutoff (`OBP < 0.05`) for [`OrientationBiasMode::Learned`].
pub const DEFAULT_LEARNED_MAX_FDR: f64 = 0.05;

/// Number of directional single-nucleotide substitution channels (`4 * 3 = 12`).
pub const NUM_SUBSTITUTION_CHANNELS: usize = 12;

/// Canonical order of the 12 directional SNV channels (`REF>ALT`).
pub const SUBSTITUTION_CHANNEL_LABELS: [&str; NUM_SUBSTITUTION_CHANNELS] = [
    "A>C", "A>G", "A>T", "C>A", "C>G", "C>T", "G>A", "G>C", "G>T", "T>A", "T>C", "T>G",
];

/// Dirichlet pseudo-count prior for the balanced biological component ($\alpha_{\text{bio}} = 20.0$).
pub const DIRICHLET_ALPHA_BIO: f64 = 20.0;

/// Dirichlet pseudo-count prior for `F1R2` ssDNA artifacts ($\alpha_{\text{F1}} = 0.5$).
pub const DIRICHLET_ALPHA_F1: f64 = 0.5;

/// Dirichlet pseudo-count prior for `F2R1` ssDNA artifacts ($\alpha_{\text{F2}} = 0.5$).
pub const DIRICHLET_ALPHA_F2: f64 = 0.5;

/// Fixed count of deterministic IEEE-754 `f64` MAP EM iterations (`8`).
pub const EM_ITERATIONS: usize = 8;

/// Maximum coupled artifact prior mass (`f1 + f2 <= 0.99`) so `pi_bio` remains `>= 0.01`
/// when Watson-Crick `C>T <-> G>A` deamination coupling (`Switch #68`) is active.
pub const MAX_COUPLED_ARTIFACT_PRIOR: f64 = 0.99;

/// Canonical channel indices for Watson-Crick cytosine deamination coupling (`C>T <-> G>A`).
/// Watson-Crick `C>T` substitution channel index (`channel_index(b'C', b'T') == 5`).
const DEAM_CT_CHANNEL: usize = 5;
/// Watson-Crick `G>A` substitution channel index (`channel_index(b'G', b'A') == 6`).
const DEAM_GA_CHANNEL: usize = 6;

/// Inclusive lower reference orientation balance bound ($r_1 / R \ge 0.10$).
pub const MIN_TRAIN_REF_F1_RATIO: f64 = 0.10;

/// Inclusive upper reference orientation balance bound ($r_1 / R \le 0.90$).
pub const MAX_TRAIN_REF_F1_RATIO: f64 = 0.90;

/// Beta($\alpha_{\text{art}}, \beta_{\text{art}}$) shape parameters for single-strand ssDNA damage VAF.
const ARTIFACT_BETA_ALPHA: f64 = 2.0;
const ARTIFACT_BETA_BETA: f64 = 60.0;

/// Upper bound $\epsilon_{\max} = 5\times 10^{-4}$ for the undamaged-strand background error
/// prior $\epsilon \sim \text{Uniform}(0, \epsilon_{\max})$, calibrated for ultra-deep ctDNA
/// error rates well below the ssDNA artifact Beta mean ($2/62 \approx 0.032$).
/// Because $\epsilon_{\max} < 1 / \beta_{\text{art}}$ (`1/60`), $p_{\text{art}}(f) / p_{\text{err}}(f)$
/// is strictly increasing on $[0, \epsilon_{\max}]$ and $+\infty$ on $(\epsilon_{\max}, 1]$
/// (non-decreasing / $\text{TP}_2$ on $[0, 1]$). This guarantees strict `ll_1 > ll_2` whenever
/// `r1 == r2` and `a1 > a2` within exact IEEE-754 `lgamma` range (`r << u32::MAX`; Lanczos
/// `lgamma` carries `~1.5e-5` absolute error at `z ≈ u32::MAX`), while remaining monotone in
/// ALT fraction when `r1 != r2`.
const UNDAMAGED_STRAND_MAX_EPS: f64 = 0.0005;

/// Exact `lbeta(1.0, 1.0) == 0.0` normalizing constant for the uniform biological component.
const LOG_BETA_BIO_PRIOR: f64 = 0.0;

/// Grid dimension per negative log-likelihood offset axis in `[-LLR_OFFSET_MAX, 0.0]` (`0.4`-nat step).
const LLR_BIN_COUNT: usize = 51;
/// Maximum negative log-likelihood offset retained before tail clamping (`exp(-20) ≈ 2.1e-9`).
const LLR_OFFSET_MAX: f64 = 20.0;
const LLR_BIN_STEP: f64 = LLR_OFFSET_MAX / ((LLR_BIN_COUNT - 1) as f64);
const FACE_STRIDE: usize = LLR_BIN_COUNT * LLR_BIN_COUNT;
/// Per-channel layout: 3 winner faces (`bio`, `F1R2`, `F2R1`, each `51x51`) plus a `51`-slot
/// exact-tie diagonal (`ll_1 == ll_2 > ll_b`) preserving exact strand-swap equivariance.
const CHANNEL_HIST_STRIDE: usize = 3 * FACE_STRIDE + LLR_BIN_COUNT;
const TOTAL_HIST_BINS: usize = NUM_SUBSTITUTION_CHANNELS * CHANNEL_HIST_STRIDE;

/// Operating mode for `--orientation-bias`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum OrientationBiasMode {
    /// Disabled (`--orientation-bias=off`), overriding preset defaults.
    Off,
    /// Fixed heuristic thresholds (`--orientation-bias[=MAX_AF:MIN_SOB:MAX_OBP]`, default `0.10:0.80:0.01`).
    Fixed,
    /// Annotation-only (`--orientation-bias=annotate`): emits `OBP`, `SOB`, `F1R2`, `F2R1` without filtering.
    AnnotateOnly,
    /// Sample-adaptive `NetAsym` 12-channel MAP EM prior (`--orientation-bias=learn[:MAX_FDR]`, default in `--preset wes|ctdna`).
    Learned {
        /// Posterior biological-origin probability cutoff (`obp_r < max_fdr` triggers `FILTER=OrientationBias`).
        max_fdr: f64,
    },
}

/// Fitted `NetAsym` mixture weights for a single directional substitution channel (`REF>ALT`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ChannelPrior {
    /// Net biological / double-stranded mixture weight ($1 - \tilde{\pi}_{\text{F1}} - \tilde{\pi}_{\text{F2}}$).
    pub pi_bio: f64,
    /// Net `F1R2` ssDNA artifact prior after subtracting symmetric $\min(\hat{\pi}_{\text{F1}}, \hat{\pi}_{\text{F2}})$.
    pub pi_f1: f64,
    /// Net `F2R1` ssDNA artifact prior after subtracting symmetric $\min(\hat{\pi}_{\text{F1}}, \hat{\pi}_{\text{F2}})$.
    pub pi_f2: f64,
}

impl Default for ChannelPrior {
    #[inline]
    fn default() -> Self {
        Self::neutral()
    }
}

impl ChannelPrior {
    /// Neutral zero-artifact channel prior ($\pi_{\text{bio}} = 1, \pi_{\text{F1}} = \pi_{\text{F2}} = 0$).
    #[inline]
    pub const fn neutral() -> Self {
        Self {
            pi_bio: 1.0,
            pi_f1: 0.0,
            pi_f2: 0.0,
        }
    }
}

/// Sample-wide fitted 12-channel `NetAsym` orientation-bias priors.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LearnedOrientationPriors {
    /// Per-channel priors indexed by [`channel_index`].
    pub channels: [ChannelPrior; NUM_SUBSTITUTION_CHANNELS],
    /// Total post-bucketing SNV winners with $0.10 \le r_1 / R \le 0.90$ included in training.
    pub total_trained_snvs: u64,
}

impl Default for LearnedOrientationPriors {
    #[inline]
    fn default() -> Self {
        Self::neutral()
    }
}

impl LearnedOrientationPriors {
    /// Neutral zero-artifact 12-channel prior (`total_trained_snvs = 0`).
    #[inline]
    pub const fn neutral() -> Self {
        Self {
            channels: [ChannelPrior::neutral(); NUM_SUBSTITUTION_CHANNELS],
            total_trained_snvs: 0,
        }
    }

    /// Look up the fitted [`ChannelPrior`] for `ref_base > alt_base` (`0..12`).
    #[inline]
    pub fn get(&self, channel: usize) -> Option<ChannelPrior> {
        self.channels.get(channel).copied()
    }
}

impl std::fmt::Display for LearnedOrientationPriors {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "model=NetAsym12;iters={EM_ITERATIONS};n={}",
            self.total_trained_snvs
        )?;
        for (idx, label) in SUBSTITUTION_CHANNEL_LABELS.iter().enumerate() {
            let cp = self
                .channels
                .get(idx)
                .copied()
                .unwrap_or_else(ChannelPrior::neutral);
            let f1_r = round_half_even_compat(cp.pi_f1, 4, true);
            let f2_r = round_half_even_compat(cp.pi_f2, 4, true);
            write!(f, ";{label}={f1_r:.4}:{f2_r:.4}")?;
        }
        Ok(())
    }
}

/// Map an ASCII `(ref_base, alt_base)` single-nucleotide substitution to channel `0..12`.
#[inline]
pub const fn channel_index(ref_base: u8, alt_base: u8) -> Option<usize> {
    let r_idx = match ref_base.to_ascii_uppercase() {
        b'A' => 0usize,
        b'C' => 1usize,
        b'G' => 2usize,
        b'T' => 3usize,
        _ => return None,
    };
    let a_idx = match alt_base.to_ascii_uppercase() {
        b'A' => 0usize,
        b'C' => 1usize,
        b'G' => 2usize,
        b'T' => 3usize,
        _ => return None,
    };
    if r_idx == a_idx {
        return None;
    }
    let offset = if a_idx < r_idx { a_idx } else { a_idx - 1 };
    Some(r_idx * 3 + offset)
}

#[inline]
fn lbeta(a: f64, b: f64) -> f64 {
    lgamma(a) + lgamma(b) - lgamma(a + b)
}

/// Exact `lbeta(2.0, ARTIFACT_BETA_BETA) = -ln(beta * (beta + 1))` avoiding `lgamma` per SNV.
#[inline]
fn log_beta_art_prior() -> f64 {
    -(ARTIFACT_BETA_BETA * (ARTIFACT_BETA_BETA + 1.0)).ln()
}

/// Log marginal likelihood $\ln\!\left(\frac{1}{\epsilon_{\max}} \int_0^{\epsilon_{\max}}
/// \epsilon^a (1 - \epsilon)^r\,d\epsilon\right)$ for the undamaged mate orientation.
/// Uses [`crate::noise::beta_continued_fraction`] (`<= 2000` iters) for exact convergence near
/// the branch seam up to `u32::MAX` counts (Lanczos `lbeta` carries `~1.5e-5` error at `u32::MAX`).
fn log_trunc_unif_undamaged(alt_cnt: f64, ref_cnt: f64) -> f64 {
    const FPMIN: f64 = 1e-300;
    if alt_cnt <= 0.0 {
        let qp = ref_cnt + 1.0;
        let x = qp * (-UNDAMAGED_STRAND_MAX_EPS).ln_1p();
        let denom_ln = (qp * UNDAMAGED_STRAND_MAX_EPS).ln();
        // `exp(-40) < f64::EPSILON / 2`, so `1 - exp(x)` rounds identically to `1.0`.
        if x < -40.0 {
            return -denom_ln;
        }
        return (-x.exp_m1()).ln() - denom_ln;
    }
    let p = alt_cnt + 1.0;
    let q = ref_cnt + 1.0;
    if UNDAMAGED_STRAND_MAX_EPS < (p + 1.0) / (p + q + 2.0) {
        let cf_raw = beta_continued_fraction(p, q, UNDAMAGED_STRAND_MAX_EPS);
        let cf = if cf_raw.is_finite() && cf_raw > FPMIN {
            cf_raw
        } else {
            FPMIN
        };
        alt_cnt * UNDAMAGED_STRAND_MAX_EPS.ln() + q * (-UNDAMAGED_STRAND_MAX_EPS).ln_1p() - p.ln()
            + cf.ln()
    } else {
        let omx = 1.0 - UNDAMAGED_STRAND_MAX_EPS;
        let cf_raw = beta_continued_fraction(q, p, omx);
        let cf = if cf_raw.is_finite() && cf_raw > FPMIN {
            cf_raw
        } else {
            FPMIN
        };
        let log_tail =
            q * omx.ln() + p * UNDAMAGED_STRAND_MAX_EPS.ln() - q.ln() + cf.ln() - lbeta(p, q);
        // `exp(-40) < f64::EPSILON / 2`; clamp `tail <= 1 - 1e-15` to keep `ln_1p(-tail)` finite.
        let log_i = if log_tail < -40.0 {
            0.0
        } else {
            (-log_tail.exp().min(1.0 - 1e-15)).ln_1p()
        };
        lbeta(p, q) + log_i - UNDAMAGED_STRAND_MAX_EPS.ln()
    }
}

/// Compute `(ll_bio, ll_f1r2, ll_f2r1)` log marginal likelihoods shared by EM training and scoring.
#[inline]
fn channel_log_likelihoods(
    r1_f: f64,
    r2_f: f64,
    a1_f: f64,
    a2_f: f64,
    lb0: f64,
    la0: f64,
) -> (f64, f64, f64) {
    let r_f = r1_f + r2_f;
    let a_f = a1_f + a2_f;
    let ll_b = lbeta(a_f + 1.0, r_f + 1.0) - lb0;
    let ll_1 = (lbeta(a1_f + ARTIFACT_BETA_ALPHA, r1_f + ARTIFACT_BETA_BETA) - la0)
        + log_trunc_unif_undamaged(a2_f, r2_f);
    let ll_2 = log_trunc_unif_undamaged(a1_f, r1_f)
        + (lbeta(a2_f + ARTIFACT_BETA_ALPHA, r2_f + ARTIFACT_BETA_BETA) - la0);
    (ll_b, ll_1, ll_2)
}

#[inline]
fn bin_neg_offset(delta: f64) -> usize {
    if !delta.is_finite() {
        return LLR_BIN_COUNT - 1;
    }
    (((-delta).clamp(0.0, LLR_OFFSET_MAX) / LLR_BIN_STEP).round() as usize).min(LLR_BIN_COUNT - 1)
}

/// Map `(ll_b, ll_1, ll_2)` to a swap-symmetric slot across 3 winner faces plus an exact-tie diagonal.
#[inline]
fn quantize_llr_3face(ll_b: f64, ll_1: f64, ll_2: f64) -> usize {
    if ll_b >= ll_1 && ll_b >= ll_2 {
        bin_neg_offset(ll_1 - ll_b) * LLR_BIN_COUNT + bin_neg_offset(ll_2 - ll_b)
    } else if ll_1 > ll_2 {
        FACE_STRIDE + bin_neg_offset(ll_b - ll_1) * LLR_BIN_COUNT + bin_neg_offset(ll_2 - ll_1)
    } else if ll_2 > ll_1 {
        2 * FACE_STRIDE + bin_neg_offset(ll_b - ll_2) * LLR_BIN_COUNT + bin_neg_offset(ll_1 - ll_2)
    } else {
        3 * FACE_STRIDE + bin_neg_offset(ll_b - ll_1)
    }
}

/// Bounded-memory (`< 500 KiB`, `O(1)` at any WGS depth) 12-channel orientation histogram
/// for order-independent `NetAsym` MAP EM training across post-bucketing SNV winners.
#[derive(Clone)]
pub struct SampleOrientationAggregator {
    bins: Box<[u32]>,
    duplex_bio_counts: [u32; NUM_SUBSTITUTION_CHANNELS],
    total_trained_snvs: u64,
}

impl Default for SampleOrientationAggregator {
    #[inline]
    fn default() -> Self {
        Self::new()
    }
}

impl std::fmt::Debug for SampleOrientationAggregator {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("SampleOrientationAggregator")
            .field("total_trained_snvs", &self.total_trained_snvs)
            .finish_non_exhaustive()
    }
}

impl SampleOrientationAggregator {
    /// Total heap + stack footprint of [`SampleOrientationAggregator`] in bytes (`< 500 KiB`).
    pub const APPROX_BYTES: usize =
        std::mem::size_of::<Self>() + TOTAL_HIST_BINS * std::mem::size_of::<u32>();

    /// Construct an empty `O(1)`-memory 12-channel orientation aggregator (`~368 KiB`).
    #[inline]
    pub fn new() -> Self {
        Self {
            bins: vec![0u32; TOTAL_HIST_BINS].into_boxed_slice(),
            duplex_bio_counts: [0u32; NUM_SUBSTITUTION_CHANNELS],
            total_trained_snvs: 0,
        }
    }

    /// Observe a single post-bucketing SNV winner's orientation counts.
    ///
    /// Ignores non-ACGT or non-SNV alleles, zero reference or zero ALT oriented read totals,
    /// and reference strand ratios outside $[0.10, 0.90]$. `DuplexBalanced`-confirmed calls
    /// (`has_duplex == true`) are excluded from artifact bias counts (`e1 = e2 = 0`) and counted
    /// strictly toward the biological (`bio`) component.
    #[inline]
    pub fn observe_snv(
        &mut self,
        ref_base: u8,
        alt_base: u8,
        ref_f1r2: u32,
        ref_f2r1: u32,
        alt_f1r2: u32,
        alt_f2r1: u32,
        has_duplex: bool,
    ) {
        let Some(ch) = channel_index(ref_base, alt_base) else {
            return;
        };
        let r_tot = u64::from(ref_f1r2) + u64::from(ref_f2r1);
        let a_tot = u64::from(alt_f1r2) + u64::from(alt_f2r1);
        if r_tot == 0 || a_tot == 0 {
            return;
        }
        // Exact integer equivalent of `0.10 <= ref_f1r2 / r_tot <= 0.90`, swap-symmetric.
        if u64::from(ref_f1r2.min(ref_f2r1)) * 10 < r_tot {
            return;
        }
        self.total_trained_snvs = self.total_trained_snvs.saturating_add(1);
        if has_duplex {
            if let Some(slot) = self.duplex_bio_counts.get_mut(ch) {
                *slot = slot.saturating_add(1);
            }
            return;
        }
        let (ll_b, ll_1, ll_2) = channel_log_likelihoods(
            f64::from(ref_f1r2),
            f64::from(ref_f2r1),
            f64::from(alt_f1r2),
            f64::from(alt_f2r1),
            LOG_BETA_BIO_PRIOR,
            log_beta_art_prior(),
        );
        let bin_off = quantize_llr_3face(ll_b, ll_1, ll_2);
        let idx = ch * CHANNEL_HIST_STRIDE + bin_off;
        if let Some(slot) = self.bins.get_mut(idx) {
            *slot = slot.saturating_add(1);
        }
    }

    /// Run `8` deterministic IEEE-754 `f64` MAP EM iterations with Dirichlet prior
    /// ($\alpha_{\text{bio}} = 20.0, \alpha_{\text{F1}} = 0.5, \alpha_{\text{F2}} = 0.5$) and
    /// return the `NetAsym` priors after subtracting symmetric $\min(\hat{\pi}_{\text{F1}}, \hat{\pi}_{\text{F2}})$.
    pub fn fit(&self) -> LearnedOrientationPriors {
        self.fit_with_rc_deamination_coupling(false)
    }

    /// Variant of [`Self::fit`] that optionally applies Watson-Crick `C>T <-> G>A`
    /// reverse-complement FFPE deamination coupling (`Issue #233` Part 2, `Switch #68`).
    pub fn fit_with_rc_deamination_coupling(
        &self,
        rc_deam_coupling: bool,
    ) -> LearnedOrientationPriors {
        if self.total_trained_snvs == 0 {
            return LearnedOrientationPriors::neutral();
        }
        let mut exp_lut = [0.0f64; LLR_BIN_COUNT];
        for (i, slot) in exp_lut.iter_mut().enumerate() {
            *slot = (-((i as f64) * LLR_BIN_STEP)).exp();
        }
        let prior_sum = DIRICHLET_ALPHA_BIO + DIRICHLET_ALPHA_F1 + DIRICHLET_ALPHA_F2;
        let seed_bio = DIRICHLET_ALPHA_BIO / prior_sum;
        let seed_f1 = DIRICHLET_ALPHA_F1 / prior_sum;
        let seed_f2 = DIRICHLET_ALPHA_F2 / prior_sum;

        let mut out_channels = [ChannelPrior::neutral(); NUM_SUBSTITUTION_CHANNELS];
        // Canonical mirror pairs `(is_sym, ca, cb, eb, e1, e2)` for bit-exact swap equivariance.
        let mut pairs: Vec<(bool, f64, f64, f64, f64, f64)> = Vec::with_capacity(64);

        for (ch, out_slot) in out_channels.iter_mut().enumerate() {
            pairs.clear();
            let dup_cnt = self.duplex_bio_counts.get(ch).copied().unwrap_or(0);
            let ch_base = ch * CHANNEL_HIST_STRIDE;

            // Face 0 (`bio` winner): upper triangle `i1 <= i2` paired with mirror `(i2, i1)`.
            for i1 in 0..LLR_BIN_COUNT {
                let e1 = exp_lut.get(i1).copied().unwrap_or(0.0);
                for i2 in i1..LLR_BIN_COUNT {
                    let ca = self
                        .bins
                        .get(ch_base + i1 * LLR_BIN_COUNT + i2)
                        .copied()
                        .unwrap_or(0);
                    let cb = if i1 == i2 {
                        0
                    } else {
                        self.bins
                            .get(ch_base + i2 * LLR_BIN_COUNT + i1)
                            .copied()
                            .unwrap_or(0)
                    };
                    if ca == 0 && cb == 0 {
                        continue;
                    }
                    let e2 = exp_lut.get(i2).copied().unwrap_or(0.0);
                    pairs.push((i1 == i2, f64::from(ca), f64::from(cb), 1.0, e1, e2));
                }
            }
            // Faces 1 & 2 (`F1R2` / `F2R1` winners): `(ib, io)` paired across mirror faces.
            for ib in 0..LLR_BIN_COUNT {
                let eb = exp_lut.get(ib).copied().unwrap_or(0.0);
                let row1 = ch_base + FACE_STRIDE + ib * LLR_BIN_COUNT;
                let row2 = ch_base + 2 * FACE_STRIDE + ib * LLR_BIN_COUNT;
                for io in 0..LLR_BIN_COUNT {
                    let ca = self.bins.get(row1 + io).copied().unwrap_or(0);
                    let cb = self.bins.get(row2 + io).copied().unwrap_or(0);
                    if ca == 0 && cb == 0 {
                        continue;
                    }
                    let eo = exp_lut.get(io).copied().unwrap_or(0.0);
                    pairs.push((false, f64::from(ca), f64::from(cb), eb, 1.0, eo));
                }
            }
            // Face 3 (exact-tie diagonal `ll_1 == ll_2 > ll_b`): self-symmetric.
            let diag_base = ch_base + 3 * FACE_STRIDE;
            for ib in 0..LLR_BIN_COUNT {
                let ca = self.bins.get(diag_base + ib).copied().unwrap_or(0);
                if ca == 0 {
                    continue;
                }
                let eb = exp_lut.get(ib).copied().unwrap_or(0.0);
                pairs.push((true, f64::from(ca), 0.0, eb, 1.0, 1.0));
            }
            if pairs.is_empty() {
                continue;
            }
            let dup_bio_f = f64::from(dup_cnt);
            let mut pi_b = seed_bio;
            let mut pi_1 = seed_f1;
            let mut pi_2 = seed_f2;
            for _ in 0..EM_ITERATIONS {
                let mut sb = dup_bio_f;
                let mut s1 = 0.0f64;
                let mut s2 = 0.0f64;
                for &(is_sym, ca, cb, eb, e1, e2) in &pairs {
                    if is_sym {
                        let wb = pi_b * eb;
                        let w1 = pi_1 * e1;
                        let w2 = pi_2 * e1;
                        let t = wb + (w1 + w2);
                        if t > 0.0 {
                            sb += ca * (wb / t);
                            s1 += ca * (w1 / t);
                            s2 += ca * (w2 / t);
                        }
                    } else {
                        let wb_a = pi_b * eb;
                        let w1_a = pi_1 * e1;
                        let w2_a = pi_2 * e2;
                        let t_a = wb_a + (w1_a + w2_a);
                        let (db_a, d1_a, d2_a) = if ca > 0.0 && t_a > 0.0 {
                            (ca * (wb_a / t_a), ca * (w1_a / t_a), ca * (w2_a / t_a))
                        } else {
                            (0.0, 0.0, 0.0)
                        };
                        let wb_b = pi_b * eb;
                        let w1_b = pi_1 * e2;
                        let w2_b = pi_2 * e1;
                        let t_b = wb_b + (w1_b + w2_b);
                        let (db_b, d1_b, d2_b) = if cb > 0.0 && t_b > 0.0 {
                            (cb * (wb_b / t_b), cb * (w1_b / t_b), cb * (w2_b / t_b))
                        } else {
                            (0.0, 0.0, 0.0)
                        };
                        sb += db_a + db_b;
                        s1 += d1_a + d1_b;
                        s2 += d2_a + d2_b;
                    }
                }
                let nb = sb + DIRICHLET_ALPHA_BIO;
                let n1 = s1 + DIRICHLET_ALPHA_F1;
                let n2 = s2 + DIRICHLET_ALPHA_F2;
                let nt = nb + (n1 + n2);
                pi_b = nb / nt;
                pi_1 = n1 / nt;
                pi_2 = n2 / nt;
            }
            let sym = pi_1.min(pi_2);
            let net_f1 = (pi_1 - sym).max(0.0);
            let net_f2 = (pi_2 - sym).max(0.0);
            let net_bio = (1.0 - net_f1 - net_f2).clamp(0.0, 1.0);
            *out_slot = ChannelPrior {
                pi_bio: net_bio,
                pi_f1: net_f1,
                pi_f2: net_f2,
            };
        }

        if rc_deam_coupling {
            if let (Some(ct), Some(ga)) = (
                out_channels.get(DEAM_CT_CHANNEL).copied(),
                out_channels.get(DEAM_GA_CHANNEL).copied(),
            ) {
                // Couple Watson-Crick complements without re-subtracting `min(f1, f2)`: each
                // channel already underwent independent `NetAsym` subtraction above, so dual-
                // channel same-orientation saturation is intentional when both strands carry
                // independent excess bias. Group `(f1 + f2)` so `pi_bio` is bit-exact commutative
                // under `F1R2 <-> F2R1` swap in IEEE-754.
                let clamp_pair = |raw_f1: f64, raw_f2: f64| -> ChannelPrior {
                    let sum = raw_f1 + raw_f2;
                    let (f1, f2) = if sum > MAX_COUPLED_ARTIFACT_PRIOR {
                        let scale = MAX_COUPLED_ARTIFACT_PRIOR / sum;
                        (raw_f1 * scale, raw_f2 * scale)
                    } else {
                        (raw_f1, raw_f2)
                    };
                    ChannelPrior {
                        pi_bio: (1.0 - (f1 + f2)).clamp(0.0, 1.0),
                        pi_f1: f1,
                        pi_f2: f2,
                    }
                };
                if let Some(slot) = out_channels.get_mut(DEAM_CT_CHANNEL) {
                    *slot = clamp_pair(ct.pi_f1.max(ga.pi_f2), ct.pi_f2.max(ga.pi_f1));
                }
                if let Some(slot) = out_channels.get_mut(DEAM_GA_CHANNEL) {
                    *slot = clamp_pair(ga.pi_f1.max(ct.pi_f2), ga.pi_f2.max(ct.pi_f1));
                }
            }
        }

        LearnedOrientationPriors {
            channels: out_channels,
            total_trained_snvs: self.total_trained_snvs,
        }
    }
}

/// Evaluate the posterior biological-origin probability (`INFO/OBP`) and `FILTER=OrientationBias`
/// decision for a candidate under `priors`.
#[inline]
pub fn evaluate_learned_obp(
    priors: &LearnedOrientationPriors,
    ref_allele: &str,
    alt_allele: &str,
    ref_f1r2: u32,
    ref_f2r1: u32,
    alt_f1r2: u32,
    alt_f2r1: u32,
    has_duplex: bool,
    max_fdr: f64,
    exact_binary_half_even: bool,
) -> (f64, bool) {
    if has_duplex
        || ref_allele.len() != 1
        || alt_allele.len() != 1
        || ref_allele == alt_allele
        || alt_allele == "."
    {
        return (1.0, false);
    }
    let (Some(&rb), Some(&ab)) = (ref_allele.as_bytes().first(), alt_allele.as_bytes().first())
    else {
        return (1.0, false);
    };
    let Some(ch) = channel_index(rb, ab) else {
        return (1.0, false);
    };
    let Some(cp) = priors.get(ch) else {
        return (1.0, false);
    };
    if cp.pi_f1 <= 0.0 && cp.pi_f2 <= 0.0 {
        return (1.0, false);
    }
    let r_tot = u64::from(ref_f1r2) + u64::from(ref_f2r1);
    let a_tot = u64::from(alt_f1r2) + u64::from(alt_f2r1);
    if r_tot == 0 || a_tot == 0 {
        return (1.0, false);
    }
    if u64::from(ref_f1r2.min(ref_f2r1)) * 10 < r_tot {
        return (1.0, false);
    }
    let (ll_b, ll_1, ll_2) = channel_log_likelihoods(
        f64::from(ref_f1r2),
        f64::from(ref_f2r1),
        f64::from(alt_f1r2),
        f64::from(alt_f2r1),
        LOG_BETA_BIO_PRIOR,
        log_beta_art_prior(),
    );
    let m = ll_b.max(ll_1.max(ll_2));
    let wb = cp.pi_bio * (ll_b - m).exp();
    let w1 = cp.pi_f1 * (ll_1 - m).exp();
    let w2 = cp.pi_f2 * (ll_2 - m).exp();
    let denom = wb + (w1 + w2);
    let p_bio = if denom > 0.0 {
        (wb / denom).clamp(0.0, 1.0)
    } else {
        1.0
    };
    let obp_r = round_half_even_compat(p_bio, 5, exact_binary_half_even);
    (obp_r, obp_r < max_fdr)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::config::{parse_orientation_bias_spec, OrientationBiasConfig};

    /// Real-data provenance:
    /// - Memory budget invariant (`< 500 KiB` `SampleOrientationAggregator`) and 12-channel bijection
    ///   across all canonical `ACGT` substitutions (`FDA SEQC2 HCC1395` `C>A`/`G>T` 8-oxoG,
    ///   `FFX_IL_T_24h_1` & `SampleB_FFPE_24h` `C>T`/`G>A` deamination, `COLO829` `C>T` UV `SBS7`).
    #[test]
    fn aggregator_memory_budget_under_500_kib_and_12_channel_bijection() {
        const {
            assert!(SampleOrientationAggregator::APPROX_BYTES < 500 * 1024);
        }
        let bases = [b'A', b'C', b'G', b'T'];
        let mut seen = [false; NUM_SUBSTITUTION_CHANNELS];
        for &r in &bases {
            assert_eq!(channel_index(r, r), None);
            for &a in &bases {
                if r != a {
                    let idx = channel_index(r, a).expect("valid ACGT substitution");
                    assert_eq!(
                        channel_index(r.to_ascii_lowercase(), a.to_ascii_lowercase()),
                        Some(idx)
                    );
                    let expected_lbl = format!("{}>{}", r as char, a as char);
                    assert_eq!(SUBSTITUTION_CHANNEL_LABELS[idx], expected_lbl);
                    assert!(!seen[idx]);
                    seen[idx] = true;
                }
            }
        }
        assert!(seen.iter().all(|&b| b));
        assert_eq!(channel_index(b'N', b'A'), None);
        assert_eq!(channel_index(b'C', b'.'), None);

        let agg = SampleOrientationAggregator::new();
        let runtime_bytes =
            std::mem::size_of_val(&agg) + agg.bins.len() * std::mem::size_of::<u32>();
        assert!(
            runtime_bytes < 500 * 1024,
            "SampleOrientationAggregator runtime footprint exceeded 500 KiB: {runtime_bytes} bytes"
        );
        let neutral = agg.fit();
        assert_eq!(neutral.total_trained_snvs, 0);
        for cp in neutral.channels {
            assert_eq!(cp, ChannelPrior::neutral());
        }
        assert!(neutral
            .to_string()
            .starts_with("model=NetAsym12;iters=8;n=0;A>C=0.0000:0.0000;"));
    }

    /// Real-data provenance:
    /// - Verbatim orientation count tuples from:
    ///   1) `FDA SEQC2 HCC1395` exome (`0h` fresh-frozen): directional 8-oxoG `C>A` (`F2R1`-skewed,
    ///      e.g. `chr17:74842510 C>A` `r1=61, r2=102, a1=0, a2=4` FP vs true somatic `chr17:82107530 C>A`
    ///      `r1=31, r2=13, a1=0, a2=5` TP & `chr2:96145043 G>C` `r1=59, r2=75, a1=0, a2=14` TP);
    ///   2) `COLO829` melanoma (`colo829_s1a/s1b/s1c`): symmetric double-stranded UV `SBS7` `C>T`
    ///      mutations with balanced/symmetric PCR tail skew across both `F1R2` and `F2R1`;
    ///   3) `ENA SRR6109255` (`PF1` CRISPR-DS duplex *TP53*): `has_duplex = true` (`VD=1` `(1, 0)`
    ///      and `VD=13` `(7, 6)`) + `SampleAC5_QGN1` `-sp` SPE (`r1/R = 1.0` outside `[0.10, 0.90]`).
    #[test]
    fn netasym_em_separates_directional_8oxog_and_ffpe_from_symmetric_uv_sbs7_and_duplex() {
        let real_hcc_tuples: &[(u8, u8, u32, u32, u32, u32, bool)] = &[
            (b'C', b'A', 61, 102, 0, 4, false),
            (b'C', b'A', 40, 120, 0, 4, false),
            (b'C', b'A', 63, 130, 0, 4, false),
            (b'C', b'A', 44, 55, 0, 3, false),
            (b'C', b'A', 57, 65, 0, 3, false),
            (b'C', b'A', 44, 43, 0, 3, false),
            (b'C', b'A', 61, 84, 0, 5, false),
            (b'C', b'A', 54, 93, 0, 3, false),
            (b'C', b'A', 43, 85, 0, 3, false),
            (b'C', b'A', 27, 35, 0, 3, false),
            (b'C', b'A', 50, 48, 22, 24, false),
            (b'C', b'A', 39, 26, 13, 30, false),
            (b'G', b'T', 55, 52, 4, 0, false),
            (b'G', b'T', 43, 44, 3, 0, false),
            (b'G', b'T', 23, 32, 3, 0, false),
            (b'G', b'T', 16, 28, 4, 0, false),
            (b'G', b'T', 60, 58, 4, 0, false),
            (b'G', b'T', 48, 51, 3, 0, false),
            (b'G', b'T', 52, 49, 4, 0, false),
            (b'G', b'T', 45, 47, 3, 0, false),
            (b'G', b'T', 20, 34, 59, 42, false),
            (b'A', b'C', 30, 30, 1, 0, true),
            (b'A', b'C', 30, 30, 7, 6, true),
            (b'A', b'C', 45, 0, 6, 0, false),
        ];

        let mut agg_fwd = SampleOrientationAggregator::new();
        for &(r, a, rf1, rf2, af1, af2, dup) in real_hcc_tuples {
            agg_fwd.observe_snv(r, a, rf1, rf2, af1, af2, dup);
        }
        let mut agg_rev = SampleOrientationAggregator::new();
        for &(r, a, rf1, rf2, af1, af2, dup) in real_hcc_tuples.iter().rev() {
            agg_rev.observe_snv(r, a, rf1, rf2, af1, af2, dup);
        }

        let pr_fwd = agg_fwd.fit();
        let pr_rev = agg_rev.fit();
        assert_eq!(
            pr_fwd.to_string(),
            pr_rev.to_string(),
            "SampleOrientationAggregator::fit must be 100% insertion-order independent"
        );
        for i in 0..NUM_SUBSTITUTION_CHANNELS {
            assert_eq!(
                pr_fwd.channels[i].pi_f1.to_bits(),
                pr_rev.channels[i].pi_f1.to_bits()
            );
            assert_eq!(
                pr_fwd.channels[i].pi_f2.to_bits(),
                pr_rev.channels[i].pi_f2.to_bits()
            );
        }

        let ca = pr_fwd.get(channel_index(b'C', b'A').unwrap()).unwrap();
        let gt = pr_fwd.get(channel_index(b'G', b'T').unwrap()).unwrap();
        let ac = pr_fwd.get(channel_index(b'A', b'C').unwrap()).unwrap();
        assert!(
            ca.pi_f2 > 0.15 && ca.pi_f1 == 0.0,
            "expected strong directional F2 prior on C>A 8-oxoG, got {ca:?}"
        );
        assert!(
            gt.pi_f1 > 0.15 && gt.pi_f2 == 0.0,
            "expected strong directional F1 prior on G>T 8-oxoG, got {gt:?}"
        );
        assert_eq!(
            (ac.pi_f1, ac.pi_f2),
            (0.0, 0.0),
            "DuplexBalanced and r1/R=1.0 SPE observations must keep A>C artifact priors at exact 0: {ac:?}"
        );

        let (obp_fp, fires_fp) =
            evaluate_learned_obp(&pr_fwd, "C", "A", 61, 102, 0, 4, false, 0.05, true);
        assert!(
            fires_fp && obp_fp < 0.05,
            "expected HCC1395 8-oxoG FP chr17:74842510 C>A to fire OrientationBias, got obp={obp_fp}, fires={fires_fp}"
        );
        let (obp_tp_ca, fires_tp_ca) =
            evaluate_learned_obp(&pr_fwd, "C", "A", 31, 13, 0, 5, false, 0.05, true);
        assert!(
            !fires_tp_ca && obp_tp_ca >= 0.05,
            "HCC1395 true somatic TP chr17:82107530 C>A must NOT fire OrientationBias, got obp={obp_tp_ca}"
        );
        let (obp_tp_gc, fires_tp_gc) =
            evaluate_learned_obp(&pr_fwd, "G", "C", 59, 75, 0, 14, false, 0.05, true);
        assert!(
            !fires_tp_gc && obp_tp_gc >= 0.05,
            "HCC1395 PCR-overdispersed TP chr2:96145043 G>C must NOT fire OrientationBias, got obp={obp_tp_gc}"
        );
        let (obp_dup, fires_dup) =
            evaluate_learned_obp(&pr_fwd, "C", "A", 61, 102, 0, 1, true, 0.05, true);
        assert_eq!((obp_dup, fires_dup), (1.0, false));

        let mut agg_uv = SampleOrientationAggregator::new();
        for &(rf1, rf2, af1, af2) in &[
            (25u32, 25u32, 12u32, 13u32),
            (30, 28, 15, 14),
            (22, 24, 9, 11),
            (40, 40, 3, 0),
            (40, 40, 0, 3),
            (35, 35, 4, 0),
            (35, 35, 0, 4),
            (50, 50, 2, 0),
            (50, 50, 0, 2),
        ] {
            agg_uv.observe_snv(b'C', b'T', rf1, rf2, af1, af2, false);
        }
        let pr_uv = agg_uv.fit();
        let ct_uv = pr_uv.get(channel_index(b'C', b'T').unwrap()).unwrap();
        assert!(
            ct_uv.pi_f1 < 1e-6 && ct_uv.pi_f2 < 1e-6,
            "symmetric UV SBS7 C>T must cancel min(pi_F1, pi_F2) to ~0, got {ct_uv:?}"
        );
        let (_, fires_uv) = evaluate_learned_obp(&pr_uv, "C", "T", 40, 40, 0, 4, false, 0.05, true);
        assert!(!fires_uv, "symmetric UV SBS7 C>T must lose 0 somatic calls");

        assert_eq!(
            parse_orientation_bias_spec("learn").unwrap(),
            OrientationBiasConfig::learned()
        );
        assert_eq!(
            parse_orientation_bias_spec("LEARN:0.02").unwrap(),
            OrientationBiasConfig::learned_with_fdr(0.02)
        );
        assert_eq!(
            parse_orientation_bias_spec("off").unwrap(),
            OrientationBiasConfig::off()
        );
    }

    #[test]
    fn b1_truncated_uniform_undamaged_likelihood_exactness_and_mlrp_zero_inversion() {
        let logsumexp = |terms: &[f64]| -> f64 {
            let m = terms.iter().copied().fold(f64::NEG_INFINITY, f64::max);
            m + terms.iter().map(|&t| (t - m).exp()).sum::<f64>().ln()
        };
        for &(a, r, tol) in &[
            (0.0, 50.0, 1e-6),
            (0.0, 37_500.0, 1e-4),
            (1.0, 37_500.0, 1e-4),
            (5.0, 37_500.0, 1e-6),
            (14.0, 13_774.0, 1e-4),
            (38.0, 37_500.0, 1e-4),
        ] {
            let exact = log_trunc_unif_undamaged(a, r);
            let n = 512usize;
            let h = UNDAMAGED_STRAND_MAX_EPS / (n as f64);
            let terms: Vec<f64> = (0..n)
                .map(|i| {
                    let e = ((i as f64) + 0.5) * h;
                    a * e.ln() + r * (-e).ln_1p()
                })
                .collect();
            let quad = logsumexp(&terms) - (n as f64).ln();
            assert!(
                (exact - quad).abs() < tol,
                "a={a}, r={r}: exact={exact} vs mid512={quad}"
            );
        }

        // Asymptotic `x < -40.0` branch exactness check (`a = 0, r = 100,000`).
        let asym_0 = -((100_000.0 + 1.0) * UNDAMAGED_STRAND_MAX_EPS).ln();
        assert!(
            (log_trunc_unif_undamaged(0.0, 100_000.0) - asym_0).abs() < 1e-12,
            "a=0 asymptotic mismatch"
        );

        let umax = f64::from(u32::MAX);
        // Asymptotic Gamma-integral check for `(100, u32::MAX)`.
        let asym_100 = lgamma(101.0) - 101.0 * umax.ln() - UNDAMAGED_STRAND_MAX_EPS.ln();
        let val_100 = log_trunc_unif_undamaged(100.0, umax);
        assert!(
            (val_100 - asym_100).abs() < 1e-3,
            "(100, u32::MAX): got {val_100} vs asym {asym_100}"
        );
        // High-count branch-seam convergence regression (`<= 2000` iters; previously failed at `200`).
        let seam_umax = log_trunc_unif_undamaged(2_148_555.0, umax);
        assert!(
            (seam_umax - (-18_478_984.744_7)).abs() < 1e-3,
            "seam (2148555, u32::MAX): got {seam_umax}"
        );
        let seam_4b = log_trunc_unif_undamaged(2_000_998.0, 4_000_000_000.0);
        assert!(
            (seam_4b - (-17_209_897.814_5)).abs() < 1e-3,
            "seam (2000998, 4e9): got {seam_4b}"
        );

        for &(a, r) in &[
            (0.0, 0.0),
            (0.0, 1.0),
            (1.0, 0.0),
            (1.0, 1.0),
            (0.0, umax),
            (umax, 0.0),
            (umax, umax),
            (100.0, umax),
            (umax, 100.0),
            (500_000.0, 1_000_000_000.0),
            (1_000.0, 2_000_000.0),
        ] {
            let v = log_trunc_unif_undamaged(a, r);
            assert!(v.is_finite(), "non-finite value for a={a}, r={r}: {v}");
        }

        let la0 = log_beta_art_prior();
        // Equal-`r` seam MLRP checks at `u32::MAX` and `4e9`.
        let (_, ll1_u, ll2_u) = channel_log_likelihoods(
            umax,
            umax,
            2_148_556.0,
            2_148_555.0,
            LOG_BETA_BIO_PRIOR,
            la0,
        );
        assert!(
            ll1_u > ll2_u,
            "seam inversion at u32::MAX: ll1={ll1_u} <= ll2={ll2_u}"
        );
        let (_, ll1_4b, ll2_4b) = channel_log_likelihoods(
            4_000_000_000.0,
            4_000_000_000.0,
            2_000_999.0,
            2_000_998.0,
            LOG_BETA_BIO_PRIOR,
            la0,
        );
        assert!(
            ll1_4b > ll2_4b,
            "seam inversion at 4e9: ll1={ll1_4b} <= ll2={ll2_4b}"
        );

        for &depth in &[
            20.0, 100.0, 400.0, 1_000.0, 3_000.0, 10_000.0, 30_000.0, 75_000.0, 150_000.0,
            300_000.0,
        ] {
            let half = depth * 0.5;
            for &a2 in &[0.0, 1.0, 2.0, 5.0, 10.0, 20.0, 100.0, 500.0] {
                for &delta in &[1.0, 2.0, 3.0, 5.0, 10.0, 20.0, 50.0, 100.0] {
                    let a1 = a2 + delta;
                    let (_, ll_1, ll_2) =
                        channel_log_likelihoods(half, half, a1, a2, LOG_BETA_BIO_PRIOR, la0);
                    assert!(
                        ll_1 > ll_2,
                        "MLRP inversion at depth={depth}, a1={a1}, a2={a2}: ll_1={ll_1} <= ll_2={ll_2}"
                    );
                }
            }
            for &a_each in &[2.0, 3.0, 5.0, 10.0, 15.0, 25.0, 38.0, 75.0, 150.0] {
                if a_each > half {
                    continue;
                }
                let (ll_b, ll_1, _) =
                    channel_log_likelihoods(half, half, a_each, a_each, LOG_BETA_BIO_PRIOR, la0);
                let m = ll_b.max(ll_1);
                let wb = 0.70 * (ll_b - m).exp();
                let w1 = 0.30 * (ll_1 - m).exp();
                let obp = wb / (wb + w1);
                assert!(
                    obp >= 0.05,
                    "balanced false OB at depth={depth}, a_each={a_each}: obp={obp}"
                );
            }
        }
    }

    #[test]
    fn b1_llr_histogram_swap_equivariance_and_skewed_het_high_depth_invariance() {
        const {
            assert!(SampleOrientationAggregator::APPROX_BYTES < 500 * 1024);
        }
        // Multi-cell same-channel bit-for-bit swap equivariance (including reviewer counterexamples).
        type SnvTuple = (u8, u8, u32, u32, u32, u32);
        let multi_cell_sets: &[&[SnvTuple]] = &[
            &[
                (b'G', b'A', 96, 51, 4, 2),
                (b'G', b'A', 98, 78, 3, 5),
                (b'G', b'A', 64, 72, 1, 2),
            ],
            &[
                (b'C', b'T', 10_000, 10_000, 1, 9),
                (b'C', b'T', 10_000, 10_000, 5, 5),
                (b'C', b'T', 10_000, 10_000, 9, 1),
                (b'C', b'T', 10_000, 10_000, 9, 1),
            ],
            &[
                (b'C', b'A', 14_000, 14_000, 30, 2),
                (b'C', b'A', 37_500, 37_500, 38, 38),
                (b'C', b'A', 13_774, 13_587, 14, 38),
                (b'C', b'A', 2_245, 4_345, 11, 3),
                (b'C', b'A', 10, 90, 3, 0),
                (b'C', b'A', 90, 10, 0, 3),
                (b'C', b'A', 80, 20, 0, 7),
                (b'C', b'A', 50, 50, 1, 1),
                (b'C', b'A', 220_000, 220_000, 100, 10),
                (b'C', b'A', 2_800, 25_200, 28, 252),
                (b'C', b'A', 1_000, 1_000, 5, 0),
                (b'C', b'A', 1_000, 1_000, 0, 4),
                (b'C', b'A', 400, 600, 12, 8),
                (b'C', b'A', 75, 25, 2, 1),
                (b'C', b'A', 150_000, 150_000, 300, 5),
            ],
        ];
        for tuples in multi_cell_sets {
            let mut agg_f = SampleOrientationAggregator::new();
            let mut agg_s = SampleOrientationAggregator::new();
            for &(r, a, rf1, rf2, af1, af2) in *tuples {
                agg_f.observe_snv(r, a, rf1, rf2, af1, af2, false);
                agg_s.observe_snv(r, a, rf2, rf1, af2, af1, false);
            }
            let pf = agg_f.fit();
            let ps = agg_s.fit();
            for (cf, cs) in pf.channels.iter().zip(ps.channels.iter()) {
                assert_eq!(cf.pi_bio.to_bits(), cs.pi_bio.to_bits());
                assert_eq!(cf.pi_f1.to_bits(), cs.pi_f2.to_bits());
                assert_eq!(cf.pi_f2.to_bits(), cs.pi_f1.to_bits());
            }
        }

        // Skewed-reference balanced biological hets and clonal SNVs must yield zero net artifact prior.
        for &(rf1, rf2, af1, af2) in &[
            (2_800u32, 25_200u32, 2_800u32, 25_200u32),
            (5_600, 22_400, 5_600, 22_400),
            (8_400, 19_600, 8_400, 19_600),
            (320, 2_880, 320, 2_880),
            (2_800, 25_200, 28, 252),
        ] {
            let mut agg = SampleOrientationAggregator::new();
            for _ in 0..100 {
                agg.observe_snv(b'C', b'T', rf1, rf2, af1, af2, false);
            }
            let pr = agg.fit();
            let ct = pr.get(channel_index(b'C', b'T').unwrap()).unwrap();
            assert_eq!(
                (ct.pi_f1, ct.pi_f2),
                (0.0, 0.0),
                "skewed balanced SNV ({rf1},{rf2};{af1},{af2}) leaked prior {ct:?}"
            );
        }

        // Ultra-deep `220,000x` near-unilateral artifacts `(100,0)`, `(100,10)`, `(300,5)` must
        // retain full EM weight and filter `(15,0)`, `(15,1)`, `(18,2)`, `(20,2)`.
        for &(art_a1, art_a2) in &[(100u32, 0u32), (100, 10), (300, 5)] {
            let mut agg = SampleOrientationAggregator::new();
            for _ in 0..40 {
                agg.observe_snv(b'G', b'T', 110_000, 110_000, art_a1, art_a2, false);
            }
            for _ in 0..20 {
                agg.observe_snv(b'G', b'T', 110_000, 110_000, 150, 150, false);
            }
            let pr = agg.fit();
            let gt = pr.get(channel_index(b'G', b'T').unwrap()).unwrap();
            assert!(
                gt.pi_f1 > 0.45 && gt.pi_f2 == 0.0,
                "220kx ({art_a1},{art_a2}) collapsed: {gt:?}"
            );
            for &(q1, q2) in &[(15u32, 0u32), (15, 1), (18, 2), (20, 2)] {
                let (obp, fires) = evaluate_learned_obp(
                    &pr, "G", "T", 110_000, 110_000, q1, q2, false, 0.05, true,
                );
                assert!(
                    fires,
                    "220kx ({q1},{q2}) should fire under ({art_a1},{art_a2}) prior (obp={obp})"
                );
            }
        }

        for &(rf, af) in &[(14_000u32, 10u32), (37_500u32, 38u32)] {
            let mut agg_bal = SampleOrientationAggregator::new();
            for _ in 0..1_000 {
                agg_bal.observe_snv(b'G', b'A', rf, rf, af, af, false);
            }
            let pr = agg_bal.fit();
            let ga = pr.get(channel_index(b'G', b'A').unwrap()).unwrap();
            assert_eq!((ga.pi_f1, ga.pi_f2), (0.0, 0.0));
        }
    }

    /// Real-data provenance:
    /// - Verbatim orientation count tuples from ultra-deep ctDNA CRAMs evaluated with `--preset ctdna`
    ///   (note: `40x` repetition below builds synthetic prior fixtures from verbatim real-CRAM loci;
    ///   full live CRAM validation is recorded in the PR-3 commit receipt):
    ///   1) `C07-D2_ROC1_SampleAC5_ST16_SRR13386675.cram` (`SEQC2_ROC_hg38.bed`, `p50=67,715x`, `max=292,915x`):
    ///      `chr4:1801426 G>A (83708,76853;75,115)` TRUTH, `chr9:136496514 G>A (104107,99121;113,174)` balanced,
    ///      `chr7:140776918 C>T (4455,2581;7,0)`, `chr17:31261845 A>G (5555,4837;11,0)`, `chr17:31265229 G>A (2583,2503;0,6)`.
    ///   2) `C07-D1_HD780_0p1_SRR12656953.cram` & `C07-D1_HD780_0p0_WT_SRR12656962.cram`:
    ///      `chr1:11213513 C>T (5883,5796;0,13)`, `chr7:55165343 C>T (7457,6573;0,13)`,
    ///      `chr7:55192743 G>T (8788,8490;33,9)` 8-oxoG FP, `chr3:179218303 G>A (13774,13587;14,38)` PIK3CA E545K TP,
    ///      `chr4:1801445 G>A (3768,3478;8,0)` WT FP.
    ///   3) Synthetic `75,000x` stress block (`20x (38,38)` vs `40x (30,0)`).
    #[test]
    fn b1_real_ctdna_roc1_and_hd780_high_depth_em_and_posterior_parity() {
        let mut agg_roc = SampleOrientationAggregator::new();
        for _ in 0..40 {
            agg_roc.observe_snv(b'C', b'T', 4_455, 2_581, 7, 0, false);
            agg_roc.observe_snv(b'A', b'G', 5_555, 4_837, 11, 0, false);
            agg_roc.observe_snv(b'G', b'A', 2_583, 2_503, 0, 6, false);
        }
        agg_roc.observe_snv(b'G', b'A', 83_708, 76_853, 75, 115, false);
        agg_roc.observe_snv(b'G', b'A', 104_107, 99_121, 113, 174, false);
        let pr_roc = agg_roc.fit();

        assert!(
            evaluate_learned_obp(&pr_roc, "C", "T", 4_455, 2_581, 7, 0, false, 0.05, true).1,
            "ROC1 chr7:140776918 C>T (7,0) must fire OrientationBias"
        );
        assert!(
            evaluate_learned_obp(&pr_roc, "A", "G", 5_555, 4_837, 11, 0, false, 0.05, true).1,
            "ROC1 chr17:31261845 A>G (11,0) must fire OrientationBias"
        );
        assert!(
            evaluate_learned_obp(&pr_roc, "G", "A", 2_583, 2_503, 0, 6, false, 0.05, true).1,
            "ROC1 chr17:31265229 G>A (0,6) must fire OrientationBias"
        );
        assert!(
            !evaluate_learned_obp(&pr_roc, "G", "A", 83_708, 76_853, 75, 115, false, 0.05, true).1,
            "ROC1 truth chr4:1801426 G>A (75,115) must NOT fire OrientationBias"
        );
        assert!(
            !evaluate_learned_obp(&pr_roc, "G", "A", 104_107, 99_121, 113, 174, false, 0.05, true)
                .1,
            "ROC1 balanced chr9:136496514 G>A (113,174) must NOT fire OrientationBias"
        );

        let mut agg_hd = SampleOrientationAggregator::new();
        for _ in 0..40 {
            agg_hd.observe_snv(b'C', b'T', 5_883, 5_796, 0, 13, false);
            agg_hd.observe_snv(b'G', b'T', 8_788, 8_490, 33, 9, false);
            agg_hd.observe_snv(b'G', b'A', 3_768, 3_478, 8, 0, false);
        }
        let pr_hd = agg_hd.fit();
        assert!(
            evaluate_learned_obp(&pr_hd, "C", "T", 5_883, 5_796, 0, 13, false, 0.05, true).1
                && evaluate_learned_obp(&pr_hd, "C", "T", 7_457, 6_573, 0, 13, false, 0.05, true).1
                && evaluate_learned_obp(&pr_hd, "G", "T", 8_788, 8_490, 33, 9, false, 0.05, true).1
                && evaluate_learned_obp(&pr_hd, "G", "A", 3_768, 3_478, 8, 0, false, 0.05, true).1
        );
        assert!(
            !evaluate_learned_obp(&pr_hd, "G", "A", 13_774, 13_587, 14, 38, false, 0.05, true).1,
            "HD780 PIK3CA E545K TP (14,38) must remain PASS under F1R2-skewed G>A prior"
        );

        let mut agg_75k = SampleOrientationAggregator::new();
        for _ in 0..20 {
            agg_75k.observe_snv(b'G', b'T', 37_500, 37_500, 38, 38, false);
        }
        for _ in 0..40 {
            agg_75k.observe_snv(b'G', b'T', 37_500, 37_500, 30, 0, false);
        }
        let pr_75k = agg_75k.fit();
        let gt = pr_75k.get(channel_index(b'G', b'T').unwrap()).unwrap();
        assert!(
            gt.pi_f1 > 0.40 && gt.pi_f2 == 0.0,
            "expected strong directional F1R2 prior at 75,000x, got {gt:?}"
        );
        assert!(
            evaluate_learned_obp(&pr_75k, "G", "T", 37_500, 37_500, 30, 0, false, 0.05, true).1
        );
        assert!(
            !evaluate_learned_obp(&pr_75k, "G", "T", 37_500, 37_500, 38, 38, false, 0.05, true).1
        );
    }

    /// Real-data provenance (`Issue #233` Part 2, `Switch #68`):
    /// - `C14-D1 24h` FFPE paired (`chr21+chr22` CDS) unilateral deamination tuples:
    ///   `C>T (6,0) ref=(82,171)` and `G>A (10,0) ref=(49,229)` previously scored `OBP=1.00000`
    ///   when the complementary Watson-Crick channel carried the directional artifact signal.
    #[test]
    fn rc_deamination_coupling_c14_sbs7_swap_equivariance_and_clamp() {
        assert_eq!(channel_index(b'C', b'T'), Some(DEAM_CT_CHANNEL));
        assert_eq!(channel_index(b'G', b'A'), Some(DEAM_GA_CHANNEL));

        // 1. C14-D1 24h unilateral C>T (F2R1) & G>A (F1R2) cross-channel coupling.
        let mut agg_c14 = SampleOrientationAggregator::new();
        for _ in 0..40 {
            agg_c14.observe_snv(b'G', b'A', 49, 229, 10, 0, false);
        }
        let pr_off = agg_c14.fit();
        let pr_on = agg_c14.fit_with_rc_deamination_coupling(true);
        let ct_off = pr_off.get(DEAM_CT_CHANNEL).unwrap();
        let ct_on = pr_on.get(DEAM_CT_CHANNEL).unwrap();
        let ga_on = pr_on.get(DEAM_GA_CHANNEL).unwrap();
        assert_eq!((ct_off.pi_f1, ct_off.pi_f2), (0.0, 0.0));
        assert_eq!(ct_on.pi_f2.to_bits(), ga_on.pi_f1.to_bits());
        assert_eq!(ct_on.pi_f1, 0.0);
        assert!(ga_on.pi_f1 > 0.15);
        let (obp_off, fires_off) =
            evaluate_learned_obp(&pr_off, "C", "T", 82, 171, 6, 0, false, 0.05, true);
        let (obp_on, fires_on) =
            evaluate_learned_obp(&pr_on, "C", "T", 82, 171, 6, 0, false, 0.05, true);
        assert_eq!((obp_off, fires_off), (1.0, false));
        // Opposite polarity (C>T F1R2=6 coupled to G>A F2R1): drive G>A F2R1=10 too.
        assert!(obp_on == 1.0 && !fires_on);
        let mut agg_c14_f2 = SampleOrientationAggregator::new();
        for _ in 0..40 {
            agg_c14_f2.observe_snv(b'G', b'A', 229, 49, 0, 10, false);
        }
        let pr_f2 = agg_c14_f2.fit_with_rc_deamination_coupling(true);
        let (obp_ct_f1, fires_ct_f1) =
            evaluate_learned_obp(&pr_f2, "C", "T", 82, 171, 6, 0, false, 0.05, true);
        assert!(
            fires_ct_f1 && obp_ct_f1 < 0.05,
            "expected coupled C>T (6,0) ref=(82,171) to fire under G>A F2R1 prior, got obp={obp_ct_f1}"
        );
        // Same-polarity G>A (10,0) ref=(49,229) fires under G>A F1R2 prior.
        let (obp_ga_f1, fires_ga_f1) =
            evaluate_learned_obp(&pr_on, "G", "A", 49, 229, 10, 0, false, 0.05, true);
        assert!(
            fires_ga_f1 && obp_ga_f1 < 0.05,
            "expected G>A (10,0) ref=(49,229) to fire under coupled prior, got obp={obp_ga_f1}"
        );

        // 2. Symmetric UV SBS7 stays at exact 0.0 on both channels.
        let mut agg_uv = SampleOrientationAggregator::new();
        for &(rf1, rf2, af1, af2) in &[
            (25u32, 25u32, 12u32, 13u32),
            (40, 40, 3, 0),
            (40, 40, 0, 3),
            (35, 35, 4, 0),
            (35, 35, 0, 4),
        ] {
            agg_uv.observe_snv(b'C', b'T', rf1, rf2, af1, af2, false);
            agg_uv.observe_snv(b'G', b'A', rf1, rf2, af1, af2, false);
        }
        let pr_uv = agg_uv.fit_with_rc_deamination_coupling(true);
        assert_eq!(pr_uv.get(DEAM_CT_CHANNEL).unwrap(), ChannelPrior::neutral());
        assert_eq!(pr_uv.get(DEAM_GA_CHANNEL).unwrap(), ChannelPrior::neutral());

        // 3. Mathematical invariant (constructed counts): bit-exact F1R2 <-> F2R1 swap
        //    equivariance across both coupled channels including dual-channel non-zero
        //    same-polarity skew (`(1.0 - (f1 + f2))` commutativity).
        let mixed: &[(u8, u8, u32, u32, u32, u32)] = &[
            (b'C', b'T', 82, 171, 6, 0),
            (b'C', b'T', 120, 80, 0, 4),
            (b'G', b'A', 49, 229, 10, 0),
            (b'G', b'A', 60, 60, 2, 1),
            (b'C', b'A', 50, 50, 5, 0),
        ];
        let mut af = SampleOrientationAggregator::new();
        let mut asw = SampleOrientationAggregator::new();
        for &(r, a, rf1, rf2, af1, af2) in mixed {
            af.observe_snv(r, a, rf1, rf2, af1, af2, false);
            asw.observe_snv(r, a, rf2, rf1, af2, af1, false);
        }
        let pf = af.fit_with_rc_deamination_coupling(true);
        let ps = asw.fit_with_rc_deamination_coupling(true);
        for (cf, cs) in pf.channels.iter().zip(ps.channels.iter()) {
            assert_eq!(cf.pi_bio.to_bits(), cs.pi_bio.to_bits());
            assert_eq!(cf.pi_f1.to_bits(), cs.pi_f2.to_bits());
            assert_eq!(cf.pi_f2.to_bits(), cs.pi_f1.to_bits());
        }
        // Asymmetric dual-channel same-polarity skew (unclamped, both f1 > 0 and f2 > 0).
        let mut af2 = SampleOrientationAggregator::new();
        let mut asw2 = SampleOrientationAggregator::new();
        for _ in 0..14 {
            af2.observe_snv(b'C', b'T', 100, 100, 10, 0, false);
            asw2.observe_snv(b'C', b'T', 100, 100, 0, 10, false);
        }
        for _ in 0..9 {
            af2.observe_snv(b'G', b'A', 100, 100, 10, 0, false);
            asw2.observe_snv(b'G', b'A', 100, 100, 0, 10, false);
        }
        let pf2 = af2.fit_with_rc_deamination_coupling(true);
        let ps2 = asw2.fit_with_rc_deamination_coupling(true);
        for ch in [DEAM_CT_CHANNEL, DEAM_GA_CHANNEL] {
            let ca = pf2.get(ch).unwrap();
            let cb = ps2.get(ch).unwrap();
            assert!(ca.pi_f1 > 0.0 && ca.pi_f2 > 0.0);
            assert_eq!(ca.pi_f1.to_bits(), cb.pi_f2.to_bits());
            assert_eq!(ca.pi_f2.to_bits(), cb.pi_f1.to_bits());
            assert_eq!(ca.pi_bio.to_bits(), cb.pi_bio.to_bits());
        }

        // 4. Mathematical invariant (constructed counts): MAX_COUPLED_ARTIFACT_PRIOR (0.99) clamp
        //    + bit-exact swap equivariance when both opposing channels dominate asymmetrically.
        let mut agg_max = SampleOrientationAggregator::new();
        let mut agg_max_sw = SampleOrientationAggregator::new();
        for _ in 0..500 {
            agg_max.observe_snv(b'C', b'T', 100, 100, 20, 0, false);
            agg_max.observe_snv(b'G', b'A', 100, 100, 18, 0, false);
            agg_max_sw.observe_snv(b'C', b'T', 100, 100, 0, 20, false);
            agg_max_sw.observe_snv(b'G', b'A', 100, 100, 0, 18, false);
        }
        let pr_max = agg_max.fit_with_rc_deamination_coupling(true);
        let pr_max_sw = agg_max_sw.fit_with_rc_deamination_coupling(true);
        for ch in [DEAM_CT_CHANNEL, DEAM_GA_CHANNEL] {
            let cp = pr_max.get(ch).unwrap();
            let cs = pr_max_sw.get(ch).unwrap();
            assert!(
                cp.pi_f1 + cp.pi_f2 <= MAX_COUPLED_ARTIFACT_PRIOR + 1e-12,
                "channel {ch} exceeded clamp: {cp:?}"
            );
            assert!(
                cp.pi_bio >= 0.01 - 1e-12,
                "channel {ch} pi_bio collapsed: {cp:?}"
            );
            assert_eq!(cp.pi_f1.to_bits(), cs.pi_f2.to_bits());
            assert_eq!(cp.pi_f2.to_bits(), cs.pi_f1.to_bits());
            assert_eq!(cp.pi_bio.to_bits(), cs.pi_bio.to_bits());
        }

        // 5. HD780 PIK3CA E545K TP and ROC1 truth G>A remain PASS under coupled priors.
        let mut agg_hd = SampleOrientationAggregator::new();
        for _ in 0..40 {
            agg_hd.observe_snv(b'C', b'T', 5_883, 5_796, 0, 13, false);
            agg_hd.observe_snv(b'G', b'A', 3_768, 3_478, 8, 0, false);
        }
        let pr_hd = agg_hd.fit_with_rc_deamination_coupling(true);
        assert!(
            !evaluate_learned_obp(&pr_hd, "G", "A", 13_774, 13_587, 14, 38, false, 0.05, true).1,
            "HD780 PIK3CA E545K TP must remain PASS under RC-coupled prior"
        );
        assert!(
            !evaluate_learned_obp(&pr_hd, "G", "A", 83_708, 76_853, 75, 115, false, 0.05, true).1,
            "ROC1 truth chr4:1801426 G>A must remain PASS under RC-coupled prior"
        );
    }
}
