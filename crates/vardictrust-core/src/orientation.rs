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

use crate::noise::lgamma;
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

/// Inclusive lower reference orientation balance bound ($r_1 / R \ge 0.10$).
pub const MIN_TRAIN_REF_F1_RATIO: f64 = 0.10;

/// Inclusive upper reference orientation balance bound ($r_1 / R \le 0.90$).
pub const MAX_TRAIN_REF_F1_RATIO: f64 = 0.90;

/// Beta($\alpha_{\text{art}}, \beta_{\text{art}}$) shape parameters for single-strand ssDNA damage VAF.
const ARTIFACT_BETA_ALPHA: f64 = 2.0;
const ARTIFACT_BETA_BETA: f64 = 60.0;

/// Per-read background sequencing error rate on the undamaged mate orientation.
const UNDAMAGED_STRAND_EPS: f64 = 0.001;

const R_DEPTH_BIN_COUNT: usize = 8;
const P_RATIO_BIN_COUNT: usize = 9;
const ALT_COUNT_BIN_COUNT: usize = 10;
const CHANNEL_HIST_STRIDE: usize =
    R_DEPTH_BIN_COUNT * P_RATIO_BIN_COUNT * ALT_COUNT_BIN_COUNT * ALT_COUNT_BIN_COUNT;
const TOTAL_HIST_BINS: usize = NUM_SUBSTITUTION_CHANNELS * CHANNEL_HIST_STRIDE;

const R_DEPTH_EDGES: [u32; R_DEPTH_BIN_COUNT - 1] = [15, 30, 50, 80, 120, 200, 400];
const R_DEPTH_REPS: [f64; R_DEPTH_BIN_COUNT] = [10.0, 23.0, 40.0, 65.0, 100.0, 160.0, 280.0, 500.0];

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

#[inline]
fn quantize_obs(ref_f1r2: u32, ref_f2r1: u32, alt_f1r2: u32, alt_f2r1: u32) -> usize {
    let r_tot = u64::from(ref_f1r2) + u64::from(ref_f2r1);
    let p_ref = (ref_f1r2 as f64) / (r_tot as f64);
    let mut r_bin = 0usize;
    for &edge in &R_DEPTH_EDGES {
        if r_tot > u64::from(edge) {
            r_bin += 1;
        } else {
            break;
        }
    }
    let p_scaled = ((p_ref - MIN_TRAIN_REF_F1_RATIO) * 10.0).round();
    let p_bin = if p_scaled <= 0.0 {
        0usize
    } else if p_scaled >= 8.0 {
        8usize
    } else {
        p_scaled as usize
    };
    let a_tot = u64::from(alt_f1r2) + u64::from(alt_f2r1);
    let (a1_q, a2_q) = if a_tot > 9 {
        let scale = 9.0 / (a_tot as f64);
        let raw_a1 = ((alt_f1r2 as f64) * scale).round();
        let mut q1 = if raw_a1 <= 0.0 {
            0usize
        } else if raw_a1 >= 9.0 {
            9usize
        } else {
            raw_a1 as usize
        };
        let mut q2 = 9usize.saturating_sub(q1);
        if alt_f1r2 > 0 && q1 == 0 {
            q1 = 1;
            q2 = 8;
        } else if alt_f2r1 > 0 && q2 == 0 {
            q1 = 8;
            q2 = 1;
        }
        (q1, q2)
    } else {
        (alt_f1r2 as usize, alt_f2r1 as usize)
    };
    (((r_bin * P_RATIO_BIN_COUNT + p_bin) * ALT_COUNT_BIN_COUNT + a1_q) * ALT_COUNT_BIN_COUNT)
        + a2_q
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

    /// Construct an empty `O(1)`-memory 12-channel orientation aggregator (`~337.6 KiB`).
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
        let p_ref = (ref_f1r2 as f64) / (r_tot as f64);
        if !(MIN_TRAIN_REF_F1_RATIO..=MAX_TRAIN_REF_F1_RATIO).contains(&p_ref) {
            return;
        }
        self.total_trained_snvs = self.total_trained_snvs.saturating_add(1);
        if has_duplex {
            if let Some(slot) = self.duplex_bio_counts.get_mut(ch) {
                *slot = slot.saturating_add(1);
            }
            return;
        }
        let bin_off = quantize_obs(ref_f1r2, ref_f2r1, alt_f1r2, alt_f2r1);
        let idx = ch * CHANNEL_HIST_STRIDE + bin_off;
        if let Some(slot) = self.bins.get_mut(idx) {
            *slot = slot.saturating_add(1);
        }
    }

    /// Run `8` deterministic IEEE-754 `f64` MAP EM iterations with Dirichlet prior
    /// ($\alpha_{\text{bio}} = 20.0, \alpha_{\text{F1}} = 0.5, \alpha_{\text{F2}} = 0.5$) and
    /// return the `NetAsym` priors after subtracting symmetric $\min(\hat{\pi}_{\text{F1}}, \hat{\pi}_{\text{F2}})$.
    pub fn fit(&self) -> LearnedOrientationPriors {
        if self.total_trained_snvs == 0 {
            return LearnedOrientationPriors::neutral();
        }
        let lb0 = lbeta(1.0, 1.0);
        let la0 = lbeta(ARTIFACT_BETA_ALPHA, ARTIFACT_BETA_BETA);
        let le = UNDAMAGED_STRAND_EPS.ln();
        let l1e = (1.0 - UNDAMAGED_STRAND_EPS).ln();
        let prior_sum = DIRICHLET_ALPHA_BIO + DIRICHLET_ALPHA_F1 + DIRICHLET_ALPHA_F2;
        let seed_bio = DIRICHLET_ALPHA_BIO / prior_sum;
        let seed_f1 = DIRICHLET_ALPHA_F1 / prior_sum;
        let seed_f2 = DIRICHLET_ALPHA_F2 / prior_sum;

        let mut out_channels = [ChannelPrior::neutral(); NUM_SUBSTITUTION_CHANNELS];
        let mut cells: Vec<(f64, f64, f64, f64)> = Vec::with_capacity(64);

        for (ch, out_slot) in out_channels.iter_mut().enumerate() {
            cells.clear();
            let dup_cnt = self.duplex_bio_counts.get(ch).copied().unwrap_or(0);
            let ch_base = ch * CHANNEL_HIST_STRIDE;
            for (rb, &r_rep) in R_DEPTH_REPS.iter().enumerate() {
                let p_base = rb * P_RATIO_BIN_COUNT;
                for pb in 0..P_RATIO_BIN_COUNT {
                    let p_rep = MIN_TRAIN_REF_F1_RATIO + 0.10 * (pb as f64);
                    let r1_rep = r_rep * p_rep;
                    let r2_rep = r_rep * (1.0 - p_rep);
                    let a1_base = (p_base + pb) * ALT_COUNT_BIN_COUNT;
                    for a1_q in 0..ALT_COUNT_BIN_COUNT {
                        let row_base = ch_base + (a1_base + a1_q) * ALT_COUNT_BIN_COUNT;
                        for a2_q in 0..ALT_COUNT_BIN_COUNT {
                            let cnt = self.bins.get(row_base + a2_q).copied().unwrap_or(0);
                            if cnt == 0 {
                                continue;
                            }
                            let a1_f = a1_q as f64;
                            let a2_f = a2_q as f64;
                            let a_f = a1_f + a2_f;
                            let ll_b = lbeta(a_f + 1.0, r_rep + 1.0) - lb0;
                            let ll_1 =
                                (lbeta(a1_f + ARTIFACT_BETA_ALPHA, r1_rep + ARTIFACT_BETA_BETA)
                                    - la0)
                                    + a2_f * le
                                    + r2_rep * l1e;
                            let ll_2 = a1_f * le
                                + r1_rep * l1e
                                + (lbeta(a2_f + ARTIFACT_BETA_ALPHA, r2_rep + ARTIFACT_BETA_BETA)
                                    - la0);
                            let m = ll_b.max(ll_1).max(ll_2);
                            cells.push((
                                f64::from(cnt),
                                (ll_b - m).exp(),
                                (ll_1 - m).exp(),
                                (ll_2 - m).exp(),
                            ));
                        }
                    }
                }
            }
            if cells.is_empty() {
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
                for &(cnt_f, eb, e1, e2) in &cells {
                    let wb = pi_b * eb;
                    let w1 = pi_1 * e1;
                    let w2 = pi_2 * e2;
                    let t = wb + w1 + w2;
                    if t > 0.0 {
                        sb += cnt_f * (wb / t);
                        s1 += cnt_f * (w1 / t);
                        s2 += cnt_f * (w2 / t);
                    }
                }
                let nb = sb + DIRICHLET_ALPHA_BIO;
                let n1 = s1 + DIRICHLET_ALPHA_F1;
                let n2 = s2 + DIRICHLET_ALPHA_F2;
                let nt = nb + n1 + n2;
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
    let p_ref = (ref_f1r2 as f64) / (r_tot as f64);
    if !(MIN_TRAIN_REF_F1_RATIO..=MAX_TRAIN_REF_F1_RATIO).contains(&p_ref) {
        return (1.0, false);
    }
    let lb0 = lbeta(1.0, 1.0);
    let la0 = lbeta(ARTIFACT_BETA_ALPHA, ARTIFACT_BETA_BETA);
    let le = UNDAMAGED_STRAND_EPS.ln();
    let l1e = (1.0 - UNDAMAGED_STRAND_EPS).ln();

    let r1_f = f64::from(ref_f1r2);
    let r2_f = f64::from(ref_f2r1);
    let r_f = r1_f + r2_f;
    let a1_f = f64::from(alt_f1r2);
    let a2_f = f64::from(alt_f2r1);
    let a_f = a1_f + a2_f;

    let ll_b = lbeta(a_f + 1.0, r_f + 1.0) - lb0;
    let ll_1 = (lbeta(a1_f + ARTIFACT_BETA_ALPHA, r1_f + ARTIFACT_BETA_BETA) - la0)
        + a2_f * le
        + r2_f * l1e;
    let ll_2 = a1_f * le
        + r1_f * l1e
        + (lbeta(a2_f + ARTIFACT_BETA_ALPHA, r2_f + ARTIFACT_BETA_BETA) - la0);
    let m = ll_b.max(ll_1).max(ll_2);
    let wb = cp.pi_bio * (ll_b - m).exp();
    let w1 = cp.pi_f1 * (ll_1 - m).exp();
    let w2 = cp.pi_f2 * (ll_2 - m).exp();
    let denom = wb + w1 + w2;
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
}
