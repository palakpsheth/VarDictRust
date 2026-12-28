pub use crate::util::{join_ref, ref_bases_into};
use crate::variations::{Sclip, Variation};
use std::collections::BTreeMap;

/// Calculate strand bias flag.
///
/// Ports `VariationUtils.strandBias`.
pub fn strand_bias(
    forward_count: i32,
    reverse_count: i32,
    bias_cutoff: f64,
    min_bias_reads: i32,
) -> i32 {
    // using p=0.01, because prop.test(1,12) = 0.01
    let fwd64 = i64::from(forward_count);
    let rev64 = i64::from(reverse_count);
    let total64 = fwd64 + rev64;
    if total64 <= 12 {
        return if fwd64 * rev64 > 0 { 2 } else { 0 };
    }

    let total = total64 as f64;
    let forward_ratio = (forward_count as f64) / total;
    let reverse_ratio = (reverse_count as f64) / total;

    if forward_ratio >= bias_cutoff
        && reverse_ratio >= bias_cutoff
        && forward_count >= min_bias_reads
        && reverse_count >= min_bias_reads
    {
        2
    } else {
        1
    }
}

/// Check if the sequence is low complexity.
/// Low-complexity sequences are simple repeats or regions highly enriched for just one letter.
///
/// Ports `VariationRealigner.islowcomplexseq`.
pub fn is_low_complex_seq(seq: &[u8]) -> bool {
    let len = seq.len();
    if len == 0 {
        return true;
    }
    let mut nt_cnt = 0;

    for base in *b"ATGC" {
        let cnt = seq
            .iter()
            .filter(|&&b| b == base || b == base.to_ascii_lowercase())
            .count();
        if cnt > 0 {
            nt_cnt += 1;
        }
        if (cnt as f64) / (len as f64) > 0.75 {
            return true;
        }
    }

    nt_cnt < 3
}

fn find_conseq_with(
    soft_clip: &mut Sclip,
    dir: i32,
    majority_count_first: bool,
    has_fwd: impl FnOnce(&[u8; 6]) -> bool,
    has_rev: impl FnOnce(&[u8; 6]) -> bool,
) -> &[u8] {
    if soft_clip.sequence.is_none() {
        let mut total: i32 = 0;
        let mut match_cnt: i32 = 0;
        let mut seq = Vec::with_capacity(soft_clip.nt.len());
        let mut flag = false;

        let mut seq_outer = soft_clip.seq.iter().peekable();
        for (&position_in_sclip, nv) in &soft_clip.nt {
            while seq_outer
                .peek()
                .is_some_and(|(&seq_pos, _)| seq_pos < position_in_sclip)
            {
                seq_outer.next();
            }
            let mut seq_inner = seq_outer
                .next_if(|(&seq_pos, _)| seq_pos == position_in_sclip)
                .map(|(_, m)| m.iter().peekable());

            let mut max_count: i32 = 0;
            let mut max_quality = 0.0;
            let mut chosen_base: Option<u8> = None;
            let mut total_count: i32 = 0;

            for (&current_base, &current_count) in nv {
                total_count = total_count.saturating_add(current_count);

                let has_seq_qual = seq_inner.as_mut().and_then(|it| {
                    while it.peek().is_some_and(|(&b, _)| b < current_base) {
                        it.next();
                    }
                    it.next_if(|(&b, _)| b == current_base).map(|(_, v)| v)
                });
                let mean_qual = has_seq_qual.map_or(0.0, |v| v.qmean);

                let beats = if majority_count_first {
                    current_count > max_count
                        || (current_count == max_count
                            && has_seq_qual.is_some()
                            && mean_qual > max_quality)
                } else {
                    current_count > max_count || (has_seq_qual.is_some() && mean_qual > max_quality)
                };
                if beats {
                    max_count = current_count;
                    chosen_base = Some(current_base);
                    max_quality = mean_qual;
                }
            }

            let vars_count = soft_clip.variation.cnt;
            if position_in_sclip == 3
                && soft_clip.nt.len() >= 6
                && vars_count > 0
                && (total_count as f64) / (vars_count as f64) < 0.2
                && total_count <= 2
            {
                break;
            }

            let rem_count = i64::from(total_count) - i64::from(max_count);
            if (rem_count > 2 || i64::from(max_count) <= rem_count)
                && total_count > 0
                && (max_count as f64) / (total_count as f64) < 0.8
            {
                if flag {
                    break;
                }
                flag = true;
            }

            total = total.saturating_add(total_count);
            match_cnt = match_cnt.saturating_add(max_count);
            if let Some(b) = chosen_base {
                seq.push(b);
            }
        }

        let nt_size = soft_clip.nt.len() as i32;
        let seq_len = seq.len() as i32;
        let mut final_seq = Vec::new();

        if total != 0
            && (match_cnt as f64) / (total as f64) > 0.9
            && (seq_len as f64) / 1.5 > (nt_size - seq_len) as f64
            && ((seq_len as f64) / (nt_size as f64) > 0.8 || nt_size - seq_len < 10 || seq_len > 25)
        {
            final_seq = seq;
        }

        if !final_seq.is_empty() && final_seq.len() > 12 {
            let matches_a7 = final_seq
                .get(1..8)
                .is_some_and(|s| s.iter().all(|&b| b == b'A' || b == b'a'));
            let matches_t7 = final_seq
                .get(1..8)
                .is_some_and(|s| s.iter().all(|&b| b == b'T' || b == b't'));
            if matches_a7 || matches_t7 || is_low_complex_seq(&final_seq) {
                soft_clip.used = true;
            }
        }

        if !final_seq.is_empty() && final_seq.len() >= 6 {
            if let Some(seed_slice) = final_seq.get(0..6) {
                let mut seed = [0u8; 6];
                seed.copy_from_slice(seed_slice);
                if dir == 3 {
                    if has_fwd(&seed) {
                        final_seq.clear();
                    }
                } else if dir == 5 {
                    seed.reverse();
                    if has_rev(&seed) {
                        final_seq.clear();
                    }
                }
            }
        }

        soft_clip.sequence = Some(final_seq);
    }

    soft_clip.sequence.as_deref().unwrap_or(&[])
}

/// Find the consensus sequence in soft-clipped reads.
/// Consensus is called if the matched nucleotides are >90% of all softly clipped nucleotides.
///
/// Ports `VariationUtils.findconseq`.
#[deprecated(
    since = "1.0.10",
    note = "no direct public replacement; soft-clip consensus runs internally via realign::realign_indels and vardictrust_core::run"
)]
pub fn find_conseq(
    soft_clip: &mut Sclip,
    dir: i32,
    adaptor_forward: &BTreeMap<Vec<u8>, i32>,
    adaptor_reverse: &BTreeMap<Vec<u8>, i32>,
) -> Vec<u8> {
    find_conseq_with(
        soft_clip,
        dir,
        false,
        |seed| adaptor_forward.contains_key(seed.as_slice()),
        |rev_seed| adaptor_reverse.contains_key(rev_seed.as_slice()),
    )
    .to_vec()
}

pub(crate) fn find_conseq_slice<'a>(
    soft_clip: &'a mut Sclip,
    dir: i32,
    adaptor_forward: &crate::realign::AdaptorSet,
    adaptor_reverse: &crate::realign::AdaptorSet,
    majority_count_first: bool,
) -> &'a [u8] {
    find_conseq_with(
        soft_clip,
        dir,
        majority_count_first,
        |seed| adaptor_forward.contains_seed(seed),
        |rev_seed| adaptor_reverse.contains_seed(rev_seed),
    )
}

pub(crate) fn find_conseq_sets(
    soft_clip: &mut Sclip,
    dir: i32,
    adaptor_forward: &crate::realign::AdaptorSet,
    adaptor_reverse: &crate::realign::AdaptorSet,
    majority_count_first: bool,
) -> Vec<u8> {
    find_conseq_slice(
        soft_clip,
        dir,
        adaptor_forward,
        adaptor_reverse,
        majority_count_first,
    )
    .to_vec()
}

/// Per-read, per-locus auxiliary observations (`HP:i`, `PS:i`, and `±200 bp` cis-CpG sums).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct ReadLocusTags {
    pub hp: u8,
    pub ps: u32,
    pub meth_sum: u64,
    pub meth_cnt: u64,
}

impl ReadLocusTags {
    pub const NONE: Self = Self {
        hp: 0,
        ps: 0,
        meth_sum: 0,
        meth_cnt: 0,
    };
}

/// Apply one read's [`ReadLocusTags`] onto `var`.
#[inline]
pub fn apply_locus_tags(var: &mut Variation, tags: ReadLocusTags) {
    match tags.hp {
        1 => var.hp1 = var.hp1.saturating_add(1),
        2 => var.hp2 = var.hp2.saturating_add(1),
        _ => {}
    }
    if tags.ps > 0 {
        var.ps.observe(tags.ps);
    }
    if tags.meth_cnt > 0 {
        var.meth_prob_sum = var.meth_prob_sum.saturating_add(tags.meth_sum);
        var.meth_cnt = var.meth_cnt.saturating_add(tags.meth_cnt);
    }
}

/// Undo one read's [`ReadLocusTags`] from `var` (`sub_cnt`).
#[inline]
pub fn unapply_locus_tags(var: &mut Variation, tags: ReadLocusTags) {
    match tags.hp {
        1 => var.hp1 = var.hp1.saturating_sub(1),
        2 => var.hp2 = var.hp2.saturating_sub(1),
        _ => {}
    }
    if tags.ps > 0 {
        var.ps.unobserve(tags.ps);
    }
    if tags.meth_cnt > 0 {
        var.meth_prob_sum = var.meth_prob_sum.saturating_sub(tags.meth_sum);
        var.meth_cnt = var.meth_cnt.saturating_sub(tags.meth_cnt);
    }
}

/// Increment paired-end / duplex orientation counter on `var`.
#[inline]
pub fn inc_orientation(var: &mut Variation, orient: crate::variations::ReadOrientation) {
    match orient {
        crate::variations::ReadOrientation::Unpaired => {}
        crate::variations::ReadOrientation::F1R2 => {
            var.f1r2 = var.f1r2.saturating_add(1);
        }
        crate::variations::ReadOrientation::F2R1 => {
            var.f2r1 = var.f2r1.saturating_add(1);
        }
        crate::variations::ReadOrientation::DuplexBalanced => {
            var.duplex_cnt = var.duplex_cnt.saturating_add(1);
        }
    }
}

/// Decrement paired-end / duplex orientation counter on `var`.
#[inline]
pub fn dec_orientation(var: &mut Variation, orient: crate::variations::ReadOrientation) {
    match orient {
        crate::variations::ReadOrientation::Unpaired => {}
        crate::variations::ReadOrientation::F1R2 => {
            var.f1r2 = var.f1r2.saturating_sub(1);
        }
        crate::variations::ReadOrientation::F2R1 => {
            var.f2r1 = var.f2r1.saturating_sub(1);
        }
        crate::variations::ReadOrientation::DuplexBalanced => {
            var.duplex_cnt = var.duplex_cnt.saturating_sub(1);
        }
    }
}

/// Add a read's contribution and [`crate::variations::ReadOrientation`] to `var`.
#[inline]
#[expect(
    clippy::too_many_arguments,
    reason = "ports VariationUtils.addCnt scalar parameters plus ReadOrientation without heap allocation"
)]
pub fn add_cnt(
    var: &mut Variation,
    is_reverse: bool,
    read_pos: i32,
    base_qual: f64,
    map_qual: i32,
    nm: f64,
    goodq: f64,
    orient: crate::variations::ReadOrientation,
) {
    var.add_cnt(is_reverse, read_pos, base_qual, map_qual, nm, goodq);
    inc_orientation(var, orient);
}

/// Subtract a read's contribution and [`crate::variations::ReadOrientation`] from `var`.
#[inline]
#[expect(
    clippy::too_many_arguments,
    reason = "ports VariationUtils.subCnt scalar parameters plus ReadOrientation without heap allocation"
)]
pub fn sub_cnt(
    var: &mut Variation,
    is_reverse: bool,
    read_pos: i32,
    base_qual: f64,
    map_qual: i32,
    nm: f64,
    goodq: f64,
    orient: crate::variations::ReadOrientation,
) {
    var.sub_cnt(is_reverse, read_pos, base_qual, map_qual, nm, goodq);
    dec_orientation(var, orient);
}

#[inline]
fn scale_sub_u32(val: u32, factor_f: f64) -> u32 {
    i64::from(val)
        .saturating_sub((factor_f * f64::from(val)) as i64)
        .clamp(0, i64::from(u32::MAX)) as u32
}

#[inline]
fn scale_sub_u64(val: u64, factor_f: f64) -> u64 {
    if val == 0 {
        return 0;
    }
    let delta = factor_f * (val as f64);
    if !delta.is_finite() {
        return val;
    }
    if delta >= 0.0 {
        val.saturating_sub(delta as u64)
    } else {
        val.saturating_add((-delta) as u64)
    }
}

/// Chan, Golub, & LeVeque (1979, 1983) parallel Welford $M_2$ merge of disjoint accumulators
/// `(n_a, sum_a, m2_a)` and `(n_b, sum_b, m2_b)`.
#[inline]
pub(crate) fn chan_combine_m2(
    n_a: i32,
    sum_a: f64,
    m2_a: f64,
    n_b: i32,
    sum_b: f64,
    m2_b: f64,
) -> f64 {
    let clean_a = if n_a > 1 && m2_a.is_finite() {
        m2_a.max(0.0)
    } else {
        0.0
    };
    let clean_b = if n_b > 1 && m2_b.is_finite() {
        m2_b.max(0.0)
    } else {
        0.0
    };
    if n_b <= 0 {
        return clean_a;
    }
    if n_a <= 0 {
        return clean_b;
    }
    let na = f64::from(n_a);
    let nb = f64::from(n_b);
    let nab = na + nb;
    let delta = (sum_b / nb) - (sum_a / na);
    let cross = delta * delta * (na * nb / nab);
    let out = clean_a
        + clean_b
        + if cross.is_finite() && cross > 0.0 {
            cross
        } else {
            0.0
        };
    if out.is_finite() {
        out.max(0.0)
    } else {
        0.0
    }
}

/// Inverse Chan parallel Welford $M_2$ downdate removing sub-sample `(nb_eff, sum_b, m2_b)`
/// from `(n_ab, sum_ab, m2_ab)` leaving `n_a_new` observations.
#[inline]
pub(crate) fn chan_remove_m2(
    n_ab: i32,
    sum_ab: f64,
    m2_ab: f64,
    n_a_new: i32,
    nb_eff: f64,
    sum_b: f64,
    m2_b: f64,
) -> f64 {
    if n_a_new <= 1 || !m2_ab.is_finite() || m2_ab <= 0.0 {
        return 0.0;
    }
    if !nb_eff.is_finite() || nb_eff <= 0.0 || n_ab <= n_a_new {
        return m2_ab.max(0.0);
    }
    let na = f64::from(n_a_new);
    let nab = na + nb_eff;
    let sum_a = sum_ab - sum_b;
    let delta = (sum_b / nb_eff) - (sum_a / na);
    let cross = delta * delta * (na * nb_eff / nab);
    let clean_b = if m2_b.is_finite() && m2_b > 0.0 {
        m2_b
    } else {
        0.0
    };
    let clean_cross = if cross.is_finite() && cross > 0.0 {
        cross
    } else {
        0.0
    };
    let out = m2_ab - clean_b - clean_cross;
    if out.is_finite() && out > 0.0 {
        out
    } else {
        0.0
    }
}

/// Combine exact integer `(pos, qual)` moments (or fall back per channel to [`chan_combine_m2`])
/// **before** `dst.cnt = dst.cnt.saturating_add(src.cnt)` and `dst.pmean += src.pmean;
/// dst.qmean += src.qmean` (`Issue #230`, `Switch 48`).
#[inline]
pub(crate) fn combine_pos_qual_moments(dst: &mut Variation, src: &Variation) {
    let next_cnt_opt = if dst.cnt >= 0 && src.cnt >= 0 {
        dst.cnt
            .checked_add(src.cnt)
            .filter(|&c| c < i32::MAX || dst.cnt == 0 || src.cnt == 0)
    } else {
        None
    };

    let dst_p_ok = dst.is_p_exact_empty() || dst.is_p_exact_valid();
    let src_p_ok = src.is_p_exact_empty() || src.is_p_exact_valid();
    let p_combined = if let (true, true, Some(next_cnt)) = (dst_p_ok, src_p_ok, next_cnt_opt) {
        if let (Some(next_sum), Some(next_sq)) = (
            dst.p_sum_int.checked_add(src.p_sum_int),
            dst.p_sq_u128().checked_add(src.p_sq_u128()),
        ) {
            let valid = if next_cnt == 0 {
                next_sum == 0 && next_sq == 0
            } else if next_cnt == 1 {
                let s128 = u128::from(next_sum);
                s128.checked_mul(s128) == Some(next_sq)
            } else {
                Variation::exact_m2_num_u128(next_cnt, next_sum, next_sq).is_some()
            };
            if valid {
                dst.p_sum_int = next_sum;
                dst.set_p_sq_u128(next_sq);
                dst.p_exact_cnt = next_cnt as u32;
                dst.p_m2 = Variation::exact_m2_f64(next_cnt, next_sum, next_sq);
                dst.p_int_exact = true;
                true
            } else {
                false
            }
        } else {
            false
        }
    } else {
        false
    };
    if !p_combined {
        let dst_pm2 = if dst.is_p_exact_valid() {
            Variation::exact_m2_f64(dst.cnt, dst.p_sum_int, dst.p_sq_u128())
        } else {
            dst.p_m2
        };
        let src_pm2 = if src.is_p_exact_valid() {
            Variation::exact_m2_f64(src.cnt, src.p_sum_int, src.p_sq_u128())
        } else {
            src.p_m2
        };
        dst.p_int_exact = false;
        dst.p_m2 = chan_combine_m2(dst.cnt, dst.pmean, dst_pm2, src.cnt, src.pmean, src_pm2);
    }

    let dst_q_ok = dst.is_q_exact_empty() || dst.is_q_exact_valid();
    let src_q_ok = src.is_q_exact_empty() || src.is_q_exact_valid();
    let q_combined = if let (true, true, Some(next_cnt)) = (dst_q_ok, src_q_ok, next_cnt_opt) {
        if let (Some(next_sum), Some(next_sq)) = (
            dst.q_sum_int.checked_add(src.q_sum_int),
            dst.q_sq_int.checked_add(src.q_sq_int),
        ) {
            let next_sq128 = u128::from(next_sq);
            let valid = if next_cnt == 0 {
                next_sum == 0 && next_sq == 0
            } else if next_cnt == 1 {
                let s128 = u128::from(next_sum);
                s128.checked_mul(s128) == Some(next_sq128)
            } else {
                Variation::exact_m2_num_u128(next_cnt, next_sum, next_sq128).is_some()
            };
            if valid {
                dst.q_sum_int = next_sum;
                dst.q_sq_int = next_sq;
                dst.q_exact_cnt = next_cnt as u32;
                dst.q_m2 = Variation::exact_m2_f64(next_cnt, next_sum, next_sq128);
                dst.q_int_exact = true;
                true
            } else {
                false
            }
        } else {
            false
        }
    } else {
        false
    };
    if !q_combined {
        let dst_qm2 = if dst.is_q_exact_valid() {
            Variation::exact_m2_f64(dst.cnt, dst.q_sum_int, u128::from(dst.q_sq_int))
        } else {
            dst.q_m2
        };
        let src_qm2 = if src.is_q_exact_valid() {
            Variation::exact_m2_f64(src.cnt, src.q_sum_int, u128::from(src.q_sq_int))
        } else {
            src.q_m2
        };
        dst.q_int_exact = false;
        dst.q_m2 = chan_combine_m2(dst.cnt, dst.qmean, dst_qm2, src.cnt, src.qmean, src_qm2);
    }
}

/// Subtract `sub_var`'s exact integer `(pos, qual)` moments from `ref_var` leaving `next_ref_cnt`
/// observations (or fall back per channel to [`chan_remove_m2`] whenever Cauchy-Schwarz or subset
/// invariants fail) **before** `ref_var.cnt = next_ref_cnt` and `ref_var.pmean -= sub_var.pmean`
/// (`Issue #230`, `Switch 48`).
#[inline]
pub(crate) fn remove_pos_qual_moments(
    ref_var: &mut Variation,
    sub_var: &Variation,
    next_ref_cnt: i32,
) {
    let exact_cnt_match = ref_var.cnt >= 0
        && sub_var.cnt >= 0
        && ref_var.cnt >= sub_var.cnt
        && next_ref_cnt == ref_var.cnt - sub_var.cnt;

    let ref_p_ok = ref_var.is_p_exact_empty() || ref_var.is_p_exact_valid();
    let sub_p_ok = sub_var.is_p_exact_empty() || sub_var.is_p_exact_valid();
    let p_removed = if exact_cnt_match && ref_p_ok && sub_p_ok {
        if let (Some(next_sum), Some(next_sq)) = (
            ref_var.p_sum_int.checked_sub(sub_var.p_sum_int),
            ref_var.p_sq_u128().checked_sub(sub_var.p_sq_u128()),
        ) {
            let valid = if next_ref_cnt == 0 {
                next_sum == 0 && next_sq == 0
            } else if next_ref_cnt == 1 {
                let s128 = u128::from(next_sum);
                s128.checked_mul(s128) == Some(next_sq)
            } else {
                Variation::exact_m2_num_u128(next_ref_cnt, next_sum, next_sq).is_some()
            };
            if valid {
                ref_var.p_sum_int = next_sum;
                ref_var.set_p_sq_u128(next_sq);
                ref_var.p_exact_cnt = next_ref_cnt as u32;
                ref_var.p_m2 = Variation::exact_m2_f64(next_ref_cnt, next_sum, next_sq);
                ref_var.p_int_exact = true;
                true
            } else {
                false
            }
        } else {
            false
        }
    } else {
        false
    };
    if !p_removed {
        let ref_pm2 = if ref_var.is_p_exact_valid() {
            Variation::exact_m2_f64(ref_var.cnt, ref_var.p_sum_int, ref_var.p_sq_u128())
        } else {
            ref_var.p_m2
        };
        let sub_pm2_raw = if sub_var.is_p_exact_valid() {
            Variation::exact_m2_f64(sub_var.cnt, sub_var.p_sum_int, sub_var.p_sq_u128())
        } else {
            sub_var.p_m2
        };
        let sub_pm2 = if sub_var.cnt > 1 && sub_pm2_raw.is_finite() {
            sub_pm2_raw.max(0.0)
        } else {
            0.0
        };
        ref_var.p_int_exact = false;
        ref_var.p_m2 = chan_remove_m2(
            ref_var.cnt,
            ref_var.pmean,
            ref_pm2,
            next_ref_cnt,
            f64::from(sub_var.cnt),
            sub_var.pmean,
            sub_pm2,
        );
    }

    let ref_q_ok = ref_var.is_q_exact_empty() || ref_var.is_q_exact_valid();
    let sub_q_ok = sub_var.is_q_exact_empty() || sub_var.is_q_exact_valid();
    let q_removed = if exact_cnt_match && ref_q_ok && sub_q_ok {
        if let (Some(next_sum), Some(next_sq)) = (
            ref_var.q_sum_int.checked_sub(sub_var.q_sum_int),
            ref_var.q_sq_int.checked_sub(sub_var.q_sq_int),
        ) {
            let next_sq128 = u128::from(next_sq);
            let valid = if next_ref_cnt == 0 {
                next_sum == 0 && next_sq == 0
            } else if next_ref_cnt == 1 {
                let s128 = u128::from(next_sum);
                s128.checked_mul(s128) == Some(next_sq128)
            } else {
                Variation::exact_m2_num_u128(next_ref_cnt, next_sum, next_sq128).is_some()
            };
            if valid {
                ref_var.q_sum_int = next_sum;
                ref_var.q_sq_int = next_sq;
                ref_var.q_exact_cnt = next_ref_cnt as u32;
                ref_var.q_m2 = Variation::exact_m2_f64(next_ref_cnt, next_sum, next_sq128);
                ref_var.q_int_exact = true;
                true
            } else {
                false
            }
        } else {
            false
        }
    } else {
        false
    };
    if !q_removed {
        let ref_qm2 = if ref_var.is_q_exact_valid() {
            Variation::exact_m2_f64(ref_var.cnt, ref_var.q_sum_int, u128::from(ref_var.q_sq_int))
        } else {
            ref_var.q_m2
        };
        let sub_qm2_raw = if sub_var.is_q_exact_valid() {
            Variation::exact_m2_f64(sub_var.cnt, sub_var.q_sum_int, u128::from(sub_var.q_sq_int))
        } else {
            sub_var.q_m2
        };
        let sub_qm2 = if sub_var.cnt > 1 && sub_qm2_raw.is_finite() {
            sub_qm2_raw.max(0.0)
        } else {
            0.0
        };
        ref_var.q_int_exact = false;
        ref_var.q_m2 = chan_remove_m2(
            ref_var.cnt,
            ref_var.qmean,
            ref_qm2,
            next_ref_cnt,
            f64::from(sub_var.cnt),
            sub_var.qmean,
            sub_qm2,
        );
    }
}

/// Correct counts for negative values.
///
/// Ports `VariationUtils.correctCnt`.
pub fn correct_cnt(var_to_correct: &mut Variation) {
    let clamped_cnt = var_to_correct.cnt < 0;
    let clamped_pmean = var_to_correct.pmean < 0.0;
    let clamped_qmean = var_to_correct.qmean < 0.0;
    if clamped_cnt || clamped_pmean || clamped_qmean {
        var_to_correct.invalidate_exact_moments();
    }
    if clamped_cnt {
        var_to_correct.cnt = 0;
    }
    if var_to_correct.hicnt < 0 {
        var_to_correct.hicnt = 0;
    }
    if var_to_correct.locnt < 0 {
        var_to_correct.locnt = 0;
    }
    if clamped_pmean {
        var_to_correct.pmean = 0.0;
    }
    if clamped_qmean {
        var_to_correct.qmean = 0.0;
    }
    if var_to_correct.mqmean < 0.0 {
        var_to_correct.mqmean = 0.0;
    }
    if var_to_correct.get_dir(true) < 0 {
        var_to_correct.rev = 0;
    }
    if var_to_correct.get_dir(false) < 0 {
        var_to_correct.fwd = 0;
    }
    if var_to_correct.cnt <= 0 {
        var_to_correct.p_exact_cnt = 0;
        var_to_correct.q_exact_cnt = 0;
        var_to_correct.p_sum_int = 0;
        var_to_correct.p_sq_int = [0, 0];
        var_to_correct.q_sum_int = 0;
        var_to_correct.q_sq_int = 0;
        var_to_correct.p_int_exact = !clamped_cnt
            && !clamped_pmean
            && var_to_correct.pmean == 0.0
            && var_to_correct.p_int_exact;
        var_to_correct.q_int_exact = !clamped_cnt
            && !clamped_qmean
            && var_to_correct.qmean == 0.0
            && var_to_correct.q_int_exact;
    }
    if var_to_correct.cnt <= 1 || !var_to_correct.p_m2.is_finite() || var_to_correct.p_m2 < 0.0 {
        var_to_correct.p_m2 = 0.0;
    }
    if var_to_correct.cnt <= 1 || !var_to_correct.q_m2.is_finite() || var_to_correct.q_m2 < 0.0 {
        var_to_correct.q_m2 = 0.0;
    }
}

/// Merge `src` pileup/sub-interval accumulators into `dst`, combining exact integer moments
/// and Welford `(p_m2, q_m2)` via [`combine_pos_qual_moments`] **before** `cnt.saturating_add`.
#[inline]
pub(crate) fn merge_variation_accum(dst: &mut Variation, src: &Variation) {
    combine_pos_qual_moments(dst, src);
    dst.cnt = dst.cnt.saturating_add(src.cnt);
    dst.fwd = dst.fwd.saturating_add(src.fwd);
    dst.rev = dst.rev.saturating_add(src.rev);
    dst.pmean += src.pmean;
    dst.qmean += src.qmean;
    dst.mqmean += src.mqmean;
    dst.nm += src.nm;
    dst.hicnt = dst.hicnt.saturating_add(src.hicnt);
    dst.locnt = dst.locnt.saturating_add(src.locnt);
    dst.extracnt = dst.extracnt.saturating_add(src.extracnt);
    if src.pstd {
        dst.pstd = true;
    }
    if src.qstd {
        dst.qstd = true;
    }
    dst.pp = dst.pp.saturating_add(src.pp);
    dst.pq += src.pq;
    dst.pre_anchored_dup |= src.pre_anchored_dup;
    dst.tile_planted |= src.tile_planted;
    dst.overlap_agreed_pairs = dst
        .overlap_agreed_pairs
        .saturating_add(src.overlap_agreed_pairs);
    dst.f1r2 = dst.f1r2.saturating_add(src.f1r2);
    dst.f2r1 = dst.f2r1.saturating_add(src.f2r1);
    dst.duplex_cnt = dst.duplex_cnt.saturating_add(src.duplex_cnt);
    dst.hp1 = dst.hp1.saturating_add(src.hp1);
    dst.hp2 = dst.hp2.saturating_add(src.hp2);
    dst.ps.merge(&src.ps);
    dst.meth_prob_sum = dst.meth_prob_sum.saturating_add(src.meth_prob_sum);
    dst.meth_cnt = dst.meth_cnt.saturating_add(src.meth_cnt);
}

/// Subtract `sub_var` counts, sums, orientations, and Welford `(p_m2, q_m2)` (via
/// [`chan_remove_m2`] **before** `cnt.saturating_sub`) from `ref_var`, then clamp via
/// [`correct_cnt`]. When `sub_nm` is `false` (`VariationRealigner.rmCnt`), `ref_var.nm` is preserved.
pub(crate) fn sub_variation_from_ref(ref_var: &mut Variation, sub_var: &Variation, sub_nm: bool) {
    let old_ref_cnt = ref_var.cnt;
    let next_ref_cnt = old_ref_cnt.saturating_sub(sub_var.cnt);
    remove_pos_qual_moments(ref_var, sub_var, next_ref_cnt);
    ref_var.cnt = next_ref_cnt;
    ref_var.hicnt = ref_var.hicnt.saturating_sub(sub_var.hicnt);
    ref_var.locnt = ref_var.locnt.saturating_sub(sub_var.locnt);
    ref_var.pmean -= sub_var.pmean;
    ref_var.qmean -= sub_var.qmean;
    ref_var.mqmean -= sub_var.mqmean;
    if sub_nm {
        ref_var.nm -= sub_var.nm;
    }
    ref_var.sub_dir(true, sub_var.get_dir(true));
    ref_var.sub_dir(false, sub_var.get_dir(false));
    ref_var.overlap_agreed_pairs = ref_var
        .overlap_agreed_pairs
        .saturating_sub(sub_var.overlap_agreed_pairs);
    ref_var.f1r2 = ref_var.f1r2.saturating_sub(sub_var.f1r2);
    ref_var.f2r1 = ref_var.f2r1.saturating_sub(sub_var.f2r1);
    ref_var.duplex_cnt = ref_var.duplex_cnt.saturating_sub(sub_var.duplex_cnt);
    ref_var.hp1 = ref_var.hp1.saturating_sub(sub_var.hp1);
    ref_var.hp2 = ref_var.hp2.saturating_sub(sub_var.hp2);
    ref_var.ps.sub(&sub_var.ps);
    ref_var.meth_cnt = ref_var.meth_cnt.saturating_sub(sub_var.meth_cnt);
    ref_var.meth_prob_sum = ref_var
        .meth_prob_sum
        .saturating_sub(sub_var.meth_prob_sum)
        .min(ref_var.meth_cnt.saturating_mul(255));
    correct_cnt(ref_var);
}

/// Adjust the count.
/// If `reference_var` is not None, the count for reference is also adjusted.
/// Variant counts of `variant` are added to `var_to_add` and removed from `reference_var`.
///
/// Ports `VariationUtils.adjCnt`.
pub fn adj_cnt(
    var_to_add: &mut Variation,
    variant: &Variation,
    reference_var: Option<&mut Variation>,
) {
    combine_pos_qual_moments(var_to_add, variant);
    var_to_add.cnt = var_to_add.cnt.saturating_add(variant.cnt);
    var_to_add.extracnt = var_to_add.extracnt.saturating_add(variant.cnt);
    var_to_add.hicnt = var_to_add.hicnt.saturating_add(variant.hicnt);
    var_to_add.locnt = var_to_add.locnt.saturating_add(variant.locnt);
    var_to_add.pmean += variant.pmean;
    var_to_add.qmean += variant.qmean;
    var_to_add.mqmean += variant.mqmean;
    var_to_add.nm += variant.nm;
    var_to_add.pstd = true;
    var_to_add.qstd = true;
    var_to_add.add_dir(true, variant.get_dir(true));
    var_to_add.add_dir(false, variant.get_dir(false));
    var_to_add.overlap_agreed_pairs = var_to_add
        .overlap_agreed_pairs
        .saturating_add(variant.overlap_agreed_pairs);
    var_to_add.f1r2 = var_to_add.f1r2.saturating_add(variant.f1r2);
    var_to_add.f2r1 = var_to_add.f2r1.saturating_add(variant.f2r1);
    var_to_add.duplex_cnt = var_to_add.duplex_cnt.saturating_add(variant.duplex_cnt);
    var_to_add.hp1 = var_to_add.hp1.saturating_add(variant.hp1);
    var_to_add.hp2 = var_to_add.hp2.saturating_add(variant.hp2);
    var_to_add.ps.merge(&variant.ps);
    var_to_add.meth_prob_sum = var_to_add
        .meth_prob_sum
        .saturating_add(variant.meth_prob_sum);
    var_to_add.meth_cnt = var_to_add.meth_cnt.saturating_add(variant.meth_cnt);

    if let Some(ref_var) = reference_var {
        sub_variation_from_ref(ref_var, variant, true);
    }
}

/// Adjust a variation by a given factor.
///
/// Ports `VariationRealigner.adjRefFactor`.
pub fn adj_ref_factor(ref_var: &mut Variation, mut factor_f: f64) {
    if factor_f > 1.0 {
        factor_f = 1.0;
    }
    if factor_f < -1.0 {
        return;
    }

    ref_var.invalidate_exact_moments();
    let old_vars_count = ref_var.cnt;
    ref_var.cnt = ref_var
        .cnt
        .saturating_sub((factor_f * (old_vars_count as f64)) as i32);
    ref_var.hicnt = ref_var
        .hicnt
        .saturating_sub((factor_f * (ref_var.hicnt as f64)) as i32);
    ref_var.locnt = ref_var
        .locnt
        .saturating_sub((factor_f * (ref_var.locnt as f64)) as i32);

    let mut factor_cnt = if old_vars_count != 0 {
        ((i64::from(ref_var.cnt) - i64::from(old_vars_count)).abs() as f64)
            / (old_vars_count as f64)
    } else {
        1.0
    };

    if (factor_f < 0.0 && factor_cnt > 0.0) || (factor_f > 0.0 && factor_cnt < 0.0) {
        factor_cnt = -factor_cnt;
    }

    ref_var.pmean -= ref_var.pmean * factor_cnt;
    ref_var.qmean -= ref_var.qmean * factor_cnt;
    ref_var.mqmean -= ref_var.mqmean * factor_cnt;
    if ref_var.cnt <= 1 {
        ref_var.p_m2 = 0.0;
        ref_var.q_m2 = 0.0;
    } else {
        ref_var.p_m2 -= ref_var.p_m2 * factor_cnt;
        ref_var.q_m2 -= ref_var.q_m2 * factor_cnt;
    }

    ref_var.nm -= factor_f * ref_var.nm;
    ref_var.sub_dir(true, (factor_f * (ref_var.get_dir(true) as f64)) as i32);
    ref_var.sub_dir(false, (factor_f * (ref_var.get_dir(false) as f64)) as i32);
    ref_var.overlap_agreed_pairs = scale_sub_u32(ref_var.overlap_agreed_pairs, factor_f);
    ref_var.f1r2 = scale_sub_u32(ref_var.f1r2, factor_f);
    ref_var.f2r1 = scale_sub_u32(ref_var.f2r1, factor_f);
    ref_var.duplex_cnt = scale_sub_u32(ref_var.duplex_cnt, factor_f);
    ref_var.hp1 = scale_sub_u32(ref_var.hp1, factor_f);
    ref_var.hp2 = scale_sub_u32(ref_var.hp2, factor_f);
    ref_var.ps.scale_sub(factor_f);
    let old_meth_cnt = ref_var.meth_cnt;
    ref_var.meth_cnt = scale_sub_u64(old_meth_cnt, factor_f);
    ref_var.meth_prob_sum = if ref_var.meth_cnt == 0 || old_meth_cnt == 0 {
        0
    } else if ref_var.meth_cnt == old_meth_cnt {
        ref_var
            .meth_prob_sum
            .min(ref_var.meth_cnt.saturating_mul(255))
    } else {
        let v = u128::from(ref_var.meth_prob_sum);
        let nc = u128::from(ref_var.meth_cnt);
        let oc = u128::from(old_meth_cnt);
        (((v.saturating_mul(nc).saturating_add(oc / 2)) / oc) as u64)
            .min(ref_var.meth_cnt.saturating_mul(255))
    };

    correct_cnt(ref_var);
}

/// Adjust reference count by factor.
///
/// Ports `VariationRealigner.adjRefCnt`.
pub fn adj_ref_cnt(tv: &Variation, ref_var: &mut Variation, len: i32) {
    let f = if tv.pmean != 0.0 && tv.cnt != 0 {
        ((tv.pmean / (tv.cnt as f64)) - (len as f64) + 1.0) / (tv.pmean / (tv.cnt as f64))
    } else {
        0.0
    };
    let mut f = f;
    if f < 0.0 {
        return;
    }
    if f > 1.0 {
        f = 1.0;
    }

    ref_var.invalidate_exact_moments();
    let old_ref_cnt = ref_var.cnt;
    let old_ref_pmean = ref_var.pmean;
    let old_ref_qmean = ref_var.qmean;
    ref_var.cnt = ref_var.cnt.saturating_sub((f * (tv.cnt as f64)) as i32);
    if tv.cnt > 0 && f > 0.0 {
        let nb_eff = f * f64::from(tv.cnt);
        let sub_pm2 = if tv.cnt > 1 && tv.p_m2.is_finite() {
            f * tv.p_m2.max(0.0)
        } else {
            0.0
        };
        let sub_qm2 = if tv.cnt > 1 && tv.q_m2.is_finite() {
            f * tv.q_m2.max(0.0)
        } else {
            0.0
        };
        ref_var.p_m2 = chan_remove_m2(
            old_ref_cnt,
            old_ref_pmean,
            ref_var.p_m2,
            ref_var.cnt,
            nb_eff,
            f * tv.pmean,
            sub_pm2,
        );
        ref_var.q_m2 = chan_remove_m2(
            old_ref_cnt,
            old_ref_qmean,
            ref_var.q_m2,
            ref_var.cnt,
            nb_eff,
            f * tv.qmean,
            sub_qm2,
        );
    } else if ref_var.cnt <= 1 {
        ref_var.p_m2 = 0.0;
        ref_var.q_m2 = 0.0;
    }
    ref_var.hicnt = ref_var.hicnt.saturating_sub((f * (tv.hicnt as f64)) as i32);
    ref_var.locnt = ref_var.locnt.saturating_sub((f * (tv.locnt as f64)) as i32);
    ref_var.pmean -= f * tv.pmean;
    ref_var.qmean -= f * tv.qmean;
    ref_var.mqmean -= f * tv.mqmean;
    ref_var.nm -= f * tv.nm;
    ref_var.sub_dir(true, (f * (tv.get_dir(true) as f64)) as i32);
    ref_var.sub_dir(false, (f * (tv.get_dir(false) as f64)) as i32);
    ref_var.overlap_agreed_pairs = ref_var
        .overlap_agreed_pairs
        .saturating_sub((f * f64::from(tv.overlap_agreed_pairs)) as u32);
    ref_var.f1r2 = ref_var.f1r2.saturating_sub((f * f64::from(tv.f1r2)) as u32);
    ref_var.f2r1 = ref_var.f2r1.saturating_sub((f * f64::from(tv.f2r1)) as u32);
    ref_var.duplex_cnt = ref_var
        .duplex_cnt
        .saturating_sub((f * f64::from(tv.duplex_cnt)) as u32);
    ref_var.hp1 = ref_var.hp1.saturating_sub((f * f64::from(tv.hp1)) as u32);
    ref_var.hp2 = ref_var.hp2.saturating_sub((f * f64::from(tv.hp2)) as u32);
    ref_var.ps.sub_scaled(&tv.ps, f);
    ref_var.meth_cnt = ref_var
        .meth_cnt
        .saturating_sub((f * (tv.meth_cnt as f64)) as u64);
    ref_var.meth_prob_sum = ref_var
        .meth_prob_sum
        .saturating_sub((f * (tv.meth_prob_sum as f64)) as u64)
        .min(ref_var.meth_cnt.saturating_mul(255));
    correct_cnt(ref_var);
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use crate::realign::{find_35_match, find_35_match_compat, Match35};
    use crate::variations::{Sclip, Variation};
    use std::collections::BTreeMap;

    fn find_35_match_exact_legacy(seq5: &[u8], seq3: &[u8], verbose: bool) -> Match35 {
        let long_mismatch = 2;
        let mut max_matched_length = 0;
        let mut b3 = 0;
        let mut b5 = 0;

        let len5 = seq5.len();
        let len3 = seq3.len();

        if len5 < 8 || len3 < 8 {
            return Match35 {
                matched_5_end: 0,
                matched_3_end: 0,
                max_matched_length: 0,
            };
        }

        for i in 0..(len5 - 8) {
            for j in 1..(len3 - 8) {
                let mut number_of_mismatch = 0;
                let mut total_length = 0;
                while total_length + j <= len3 && i + total_length < len5 {
                    let idx3 = len3 - j - total_length;
                    if seq3[idx3] != seq5[i + total_length] {
                        number_of_mismatch += 1;
                    }
                    if number_of_mismatch > long_mismatch {
                        break;
                    }
                    total_length += 1;
                }
                let score = total_length as i32 - number_of_mismatch;
                if score > max_matched_length
                    && score > 8
                    && (number_of_mismatch as f64) / (total_length as f64) < 0.1
                    && (total_length + j >= len3 || i + total_length >= len5)
                {
                    max_matched_length = score;
                    b3 = j as i32;
                    b5 = i as i32;
                    if verbose {
                        crate::verbose_eprintln!(
                            "      Found 35 Match, seq5_len={}, seq3_len={}, total_length={}, mismatch={}, i={}, j={}",
                            len5, len3, total_length, number_of_mismatch, i, j
                        );
                    }
                    return Match35 {
                        matched_5_end: b5,
                        matched_3_end: b3,
                        max_matched_length,
                    };
                }
            }
        }
        Match35 {
            matched_5_end: b5,
            matched_3_end: b3,
            max_matched_length,
        }
    }

    fn find_35_match_legacy(seq5: &[u8], seq3: &[u8], verbose: bool) -> Match35 {
        let long_mismatch = 2;
        let mut max_matched_length = 0;
        let mut b3 = 0;
        let mut b5 = 0;

        let len5 = seq5.len();
        let len3 = seq3.len();

        if len5 < 8 || len3 < 8 {
            return Match35 {
                matched_5_end: 0,
                matched_3_end: 0,
                max_matched_length: 0,
            };
        }

        for i in 0..(len5 - 8) {
            for j in 1..(len3 - 8) {
                let mut number_of_mismatch = 0;
                let mut total_length = 0;
                while total_length + j <= len3 && i + total_length <= len5 {
                    let match_char = if i + total_length < len5 {
                        let idx3 = len3 - j - total_length;
                        seq3[idx3] == seq5[i + total_length]
                    } else {
                        false
                    };
                    if !match_char {
                        number_of_mismatch += 1;
                    }
                    if number_of_mismatch > long_mismatch {
                        break;
                    }
                    total_length += 1;
                }
                let score = total_length as i32 - number_of_mismatch;
                if score > max_matched_length
                    && score > 8
                    && (number_of_mismatch as f64) / (total_length as f64) < 0.1
                    && (total_length + j >= len3 || i + total_length >= len5)
                {
                    max_matched_length = score;
                    b3 = j as i32;
                    b5 = i as i32;
                    if verbose {
                        crate::verbose_eprintln!(
                            "      Found 35 Match, seq5_len={}, seq3_len={}, total_length={}, mismatch={}, i={}, j={}",
                            len5, len3, total_length, number_of_mismatch, i, j
                        );
                    }
                    return Match35 {
                        matched_5_end: b5,
                        matched_3_end: b3,
                        max_matched_length,
                    };
                }
            }
        }
        Match35 {
            matched_5_end: b5,
            matched_3_end: b3,
            max_matched_length,
        }
    }

    pub(crate) fn run_find_35_match_diff_suite() {
        // 1. Short boundary cases (< 8, == 8, == 9)
        for l5 in 0..=10 {
            for l3 in 0..=10 {
                let s5 = vec![b'A'; l5];
                let s3 = vec![b'A'; l3];
                assert_eq!(
                    find_35_match(&s5, &s3, false),
                    find_35_match_legacy(&s5, &s3, false),
                    "short boundary mismatch at l5={l5}, l3={l3}"
                );
            }
        }

        // 2. Adversarial boundary cases for rem5 < rem3, rem5 == rem3, rem3 < rem5
        //    specifically exercising the sentinel iteration at i + total_length == len5
        //    with 0, 1, 2, 3, 4 mismatches before the sentinel.
        let base_motif = b"ACGTACGTACGTACGTACGTACGTACGT";
        for rem5_len in 9..=22 {
            for rem3_len in 9..=22 {
                for mm_count in 0..=4 {
                    let s5_prefix = &base_motif[..rem5_len];
                    let mut s5 = s5_prefix.to_vec();
                    let s5_len = s5.len();
                    for k in 0..mm_count.min(s5_len) {
                        s5[k * 2 % s5_len] = b'N';
                    }
                    // Build s3 so that reversed prefix of length rem3_len aligns with s5_prefix
                    let mut s3_rev = vec![b'T'; rem3_len];
                    let copy_len = rem5_len.min(rem3_len);
                    s3_rev[..copy_len].copy_from_slice(&base_motif[..copy_len]);
                    let s3: Vec<u8> = s3_rev.into_iter().rev().collect();
                    assert_eq!(
                        find_35_match(&s5, &s3, false),
                        find_35_match_legacy(&s5, &s3, false),
                        "adversarial mismatch at rem5={rem5_len}, rem3={rem3_len}, mm={mm_count}"
                    );
                }
            }
        }

        // 3. 50,000 seeded random pairs (random & synthetic reverse overlaps with 0..=4 mismatches)
        const ALPHABET: &[u8; 5] = b"ACGTN";
        let mut state: u64 = 0x9E37_79B9_7F4A_7C15;
        let mut next_u64 = || -> u64 {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state
        };

        for case_idx in 0..50_000 {
            let len5 = (next_u64() as usize) % 60;
            let len3 = (next_u64() as usize) % 60;
            let mut s5: Vec<u8> = (0..len5)
                .map(|_| ALPHABET[(next_u64() as usize) % 5])
                .collect();
            let mut s3: Vec<u8> = (0..len3)
                .map(|_| ALPHABET[(next_u64() as usize) % 5])
                .collect();

            if case_idx % 2 == 1 && len5 >= 10 && len3 >= 10 {
                // Inject a reverse-matching segment with 0..=4 mismatches
                let max_ov = (len5 - 1).min(len3 - 1);
                let ov = 8 + ((next_u64() as usize) % (max_ov - 7).max(1));
                let i_off = (next_u64() as usize) % (len5 - ov).max(1);
                let j_off = 1 + ((next_u64() as usize) % (len3 - ov).max(1));
                for t in 0..ov {
                    if i_off + t < len5 && j_off + t <= len3 {
                        s3[len3 - j_off - t] = s5[i_off + t];
                    }
                }
                let mm = (next_u64() as usize) % 5;
                for _ in 0..mm {
                    let t = (next_u64() as usize) % ov;
                    if i_off + t < len5 {
                        s5[i_off + t] ^= 0x01;
                    }
                }
            }

            let actual = find_35_match(&s5, &s3, false);
            let expected = find_35_match_legacy(&s5, &s3, false);
            assert_eq!(actual, expected, "random case {case_idx} failed");
        }

        // 4. Stack-to-heap spill boundary cases (510..=600) and high-bit byte values (0x80..=0xFF)
        for &l3 in &[510usize, 512, 513, 521, 522, 600] {
            for &l5 in &[16usize, 512, 522] {
                let mut s5: Vec<u8> = (0..l5)
                    .map(|idx| 0x80u8.wrapping_add((idx as u8).wrapping_mul(31)))
                    .collect();
                let mut s3: Vec<u8> = (0..l3)
                    .map(|idx| 0x80u8.wrapping_add((idx as u8).wrapping_mul(17)))
                    .collect();
                // Plant a 14-bp reverse match with 1 high-bit mismatch near the tail
                for t in 0..14 {
                    s3[t] = s5[l5 - 14 + t];
                }
                s5[l5 - 7] ^= 0x81;
                assert_eq!(
                    find_35_match(&s5, &s3, false),
                    find_35_match_legacy(&s5, &s3, false),
                    "spill/high-bit mismatch at l5={l5}, l3={l3}"
                );
            }
        }

        // 5. Explicit length grid, exact IEEE-754 0.1 ratio boundaries, and multi-candidate rev3
        let motif_non_rep: Vec<u8> = (0..200)
            .map(|k| b"ACGT"[(k * 7 + (k / 4) * 3 + (k / 16)) % 4])
            .collect();
        for &l5 in &[8usize, 9, 10, 11, 20, 30, 31] {
            for &l3 in &[9usize, 10, 11, 24, 25, 64, 73, 145] {
                for mm_in_w0 in 0..=2usize {
                    let mut s5 = motif_non_rep[..l5].to_vec();
                    let copy_len = l5.min(l3);
                    let mut s3_rev = vec![b'N'; l3];
                    s3_rev[..copy_len].copy_from_slice(&motif_non_rep[..copy_len]);
                    for m in 0..mm_in_w0.min(copy_len) {
                        s5[m * 3 % copy_len] = b'N';
                    }
                    let s3: Vec<u8> = s3_rev.into_iter().rev().collect();
                    assert_eq!(
                        find_35_match(&s5, &s3, false),
                        find_35_match_legacy(&s5, &s3, false),
                        "grid mismatch at l5={l5}, l3={l3}, mm_in_w0={mm_in_w0}"
                    );
                }
            }
        }

        // Exact IEEE-754 0.1 mismatch ratio boundaries: 1/10, 1/11, 2/20, 2/21, 3/30, 3/31
        // Case A: rem5 < rem3 (sentinel adds +1 mismatch; +1 total_length when pre-sentinel mm < 2)
        for &(real_mm_w0, l5, l3) in &[
            (0usize, 9usize, 15usize), // 1/10 == 0.1 (reject)
            (0, 10, 15),               // 1/11 <  0.1 (accept)
            (1, 19, 25),               // 2/20 == 0.1 (reject)
            (1, 20, 25),               // 2/21 <  0.1 (accept)
            (2, 30, 35),               // 3/30 == 0.1 (reject)
            (2, 31, 35),               // 3/31 <  0.1 (accept)
        ] {
            let mut s5 = motif_non_rep[..l5].to_vec();
            let mut s3_rev = vec![b'N'; l3];
            s3_rev[..l5].copy_from_slice(&motif_non_rep[..l5]);
            for m in 0..real_mm_w0 {
                s5[m * 2] = b'N';
            }
            let s3: Vec<u8> = s3_rev.into_iter().rev().collect();
            assert_eq!(
                find_35_match(&s5, &s3, false),
                find_35_match_legacy(&s5, &s3, false),
                "0.1 ratio rem5<rem3 mismatch at real_mm_w0={real_mm_w0}, l5={l5}, l3={l3}"
            );
        }

        // Case B: rem5 >= rem3 (no sentinel; l5 == l3 and l5 > l3)
        for &(mm_w0, extra_mm_tail, target_len) in &[
            (1usize, false, 10usize), // 1/10 == 0.1 (reject)
            (1, false, 11),           // 1/11 <  0.1 (accept)
            (2, false, 20),           // 2/20 == 0.1 (reject)
            (2, false, 21),           // 2/21 <  0.1 (accept)
            (2, true, 30),            // 3/30 == 0.1 (reject)
            (2, true, 31),            // 3/31 <  0.1 (accept)
        ] {
            let l3 = if extra_mm_tail {
                target_len + 1
            } else {
                target_len
            };
            for &l5 in &[l3, l3 + 5] {
                let mut s5 = motif_non_rep[..l5].to_vec();
                let mut s3_rev = motif_non_rep[..l3].to_vec();
                for m in 0..mm_w0 {
                    s5[m * 2] = b'N';
                }
                if extra_mm_tail {
                    s3_rev[target_len] = b'N';
                }
                let s3: Vec<u8> = s3_rev.into_iter().rev().collect();
                assert_eq!(
                    find_35_match(&s5, &s3, false),
                    find_35_match_legacy(&s5, &s3, false),
                    "0.1 ratio rem5>=rem3 mismatch at mm_w0={mm_w0}, tail={extra_mm_tail}, l5={l5}, l3={l3}"
                );
            }
        }

        // Multi-candidate rev3: j_idx = 0 has mm0 <= 2 in [0..8] but fails extension,
        // while a later j_idx = 12 succeeds cleanly (tested on ACGTN and high-bit 0x80..=0xFF).
        {
            let s5 = b"ACGTTGCATGCAACGTTGCA".to_vec(); // 20 bp
            let mut s3_rev = vec![b'N'; 40];
            // j_idx = 0: first 8 bytes have 1 mismatch vs s5[..8], then 4 mismatches so extension fails
            s3_rev[..8].copy_from_slice(&s5[..8]);
            s3_rev[3] = b'N';
            // j_idx = 12 (j = 13): exact 20-bp match to s5[..20] reaching i + total_length == len5
            s3_rev[12..32].copy_from_slice(&s5);
            let s3: Vec<u8> = s3_rev.into_iter().rev().collect();
            let actual = find_35_match(&s5, &s3, false);
            let expected = find_35_match_legacy(&s5, &s3, false);
            assert_eq!(actual, expected, "multi-candidate ACGTN mismatch");
            assert_eq!(actual.matched_3_end, 13);
            assert!(actual.max_matched_length > 8);

            let s5_hi: Vec<u8> = (0..20u8).map(|k| 0x80u8.wrapping_add(k * 5)).collect();
            let mut s3_rev_hi = vec![0xFFu8; 40];
            s3_rev_hi[..8].copy_from_slice(&s5_hi[..8]);
            s3_rev_hi[2] ^= 0x03;
            s3_rev_hi[5] ^= 0x07;
            s3_rev_hi[14..34].copy_from_slice(&s5_hi);
            let s3_hi: Vec<u8> = s3_rev_hi.into_iter().rev().collect();
            let actual_hi = find_35_match(&s5_hi, &s3_hi, false);
            let expected_hi = find_35_match_legacy(&s5_hi, &s3_hi, false);
            assert_eq!(actual_hi, expected_hi, "multi-candidate high-bit mismatch");
            assert_eq!(actual_hi.matched_3_end, 15);
            assert!(actual_hi.max_matched_length > 8);
        }
    }

    #[test]
    fn find_35_match_matches_legacy_on_random_and_adversarial_corpus() {
        run_find_35_match_diff_suite();
    }

    pub(crate) fn run_find_35_match_exact_diff_suite() {
        let assert_both = |s5: &[u8], s3: &[u8], ctx: &str| {
            let legacy_vj = find_35_match_legacy(s5, s3, false);
            assert_eq!(
                find_35_match_compat(s5, s3, false, false),
                legacy_vj,
                "compat(false) vs legacy mismatch: {ctx}"
            );
            assert_eq!(
                find_35_match(s5, s3, false),
                legacy_vj,
                "find_35_match vs legacy mismatch: {ctx}"
            );
            assert_eq!(
                find_35_match_compat(s5, s3, false, true),
                find_35_match_exact_legacy(s5, s3, false),
                "compat(true) vs exact_legacy mismatch: {ctx}"
            );
        };

        for l5 in 0..=12 {
            for l3 in 0..=12 {
                let s5 = vec![b'A'; l5];
                let s3 = vec![b'A'; l3];
                assert_both(&s5, &s3, &format!("short l5={l5}, l3={l3}"));
            }
        }

        let base_motif = b"ACGTACGTACGTACGTACGTACGTACGTACGTACGT";
        for rem5_len in 8..=32 {
            for rem3_len in 9..=35 {
                for mm_count in 0..=4 {
                    let mut s5 = base_motif[..rem5_len].to_vec();
                    for k in 0..mm_count.min(rem5_len) {
                        s5[k * 2 % rem5_len] = b'N';
                    }
                    let mut s3_rev = vec![b'T'; rem3_len];
                    let copy_len = rem5_len.min(rem3_len);
                    s3_rev[..copy_len].copy_from_slice(&base_motif[..copy_len]);
                    let s3: Vec<u8> = s3_rev.into_iter().rev().collect();
                    assert_both(
                        &s5,
                        &s3,
                        &format!("adversarial rem5={rem5_len}, rem3={rem3_len}, mm={mm_count}"),
                    );
                }
            }
        }

        const ALPHABET: &[u8; 5] = b"ACGTN";
        let mut state: u64 = 0xD1B5_4A32_D192_ED03;
        let mut next_u64 = || -> u64 {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state
        };
        for case_idx in 0..10_000 {
            let len5 = (next_u64() as usize) % 60;
            let len3 = (next_u64() as usize) % 60;
            let mut s5: Vec<u8> = (0..len5)
                .map(|_| ALPHABET[(next_u64() as usize) % 5])
                .collect();
            let mut s3: Vec<u8> = (0..len3)
                .map(|_| ALPHABET[(next_u64() as usize) % 5])
                .collect();
            if case_idx % 2 == 1 && len5 >= 9 && len3 >= 10 {
                let max_ov = len5.min(len3 - 1);
                let ov = 8 + ((next_u64() as usize) % (max_ov - 7).max(1));
                let i_off = (next_u64() as usize) % (len5.saturating_sub(ov)).max(1);
                let j_off = 1 + ((next_u64() as usize) % (len3.saturating_sub(ov)).max(1));
                for t in 0..ov {
                    if i_off + t < len5 && j_off + t <= len3 {
                        s3[len3 - j_off - t] = s5[i_off + t];
                    }
                }
                let mm = (next_u64() as usize) % 5;
                for _ in 0..mm {
                    let t = (next_u64() as usize) % ov;
                    if i_off + t < len5 {
                        s5[i_off + t] ^= 0x01;
                    }
                }
            }
            assert_both(&s5, &s3, &format!("random #{case_idx}"));
        }
    }

    #[test]
    fn compat_off_exact_35_overlap_rescues_rem5_lt_rem3_assemblies() {
        let motif: Vec<u8> = (0..60)
            .map(|k| b"ACGT"[(k * 7 + (k / 4) * 3 + (k / 16)) % 4])
            .collect();

        // (a1) mm0 == 2 on a 25-bp overlap with rem5 = 25 < rem3 = 35 (2 / 25 = 0.08 < 0.1),
        // mismatches at indices 6 and 7 inside the first 8-byte word (mm0 == 2).
        // Under COMPAT_VARDICTJAVA_1_8_3, i = 0..=6 is killed by realign.rs:5160 (`rem5 < 31`)
        // and :5196 (`mm = 3 > 2`), and i = 7 is killed by :5161 (`rem5 = 18 < 20`), so it
        // misses the full overlap at (0, 1) and falls through to truncated (8, 9, 17).
        let mut s5_25_mm0_2 = motif[..25].to_vec();
        let mut s3_rev_35 = motif[..35].to_vec();
        s3_rev_35[34] = b'G'; // Ensure non-low-complexity 35-bp 3' consensus ending in 'G' (distinct from 'T' ref).
        s5_25_mm0_2[6] = b'N';
        s5_25_mm0_2[7] = b'N';
        let s3_35: Vec<u8> = s3_rev_35.iter().copied().rev().collect();
        assert_eq!(
            find_35_match_compat(&s5_25_mm0_2, &s3_35, false, false),
            Match35 {
                matched_5_end: 8,
                matched_3_end: 9,
                max_matched_length: 17,
            },
            "COMPAT_VARDICTJAVA_1_8_3 must skip i=0..=7 via :5160/:5161/:5196 sentinel and truncate to (8, 9, 17)"
        );
        assert_eq!(
            find_35_match_compat(&s5_25_mm0_2, &s3_35, false, true),
            Match35 {
                matched_5_end: 0,
                matched_3_end: 1,
                max_matched_length: 23,
            },
            "COMPAT_OFF must rescue full mm0=2, rem5=25 < rem3=35 overlap at (0, 1, 23)"
        );

        // (a2) 2-mismatch 25-bp overlap (mismatches at indices 6 and 16, rem5 = 25 < rem3 = 35):
        // Under COMPAT_VARDICTJAVA_1_8_3, killed across ALL i by :5196 (`mm = 3 > 2`) and :5161,
        // returning (0, 0, 0) and dropping the realignlgins30 assembly completely.
        let mut s5_25 = motif[..25].to_vec();
        s5_25[6] = b'N';
        s5_25[16] = b'N';
        assert_eq!(
            find_35_match_compat(&s5_25, &s3_35, false, false),
            Match35 {
                matched_5_end: 0,
                matched_3_end: 0,
                max_matched_length: 0,
            },
            "COMPAT_VARDICTJAVA_1_8_3 must drop 2-mismatch rem5=25 < rem3=35 assembly via :5196 sentinel"
        );
        assert_eq!(
            find_35_match_compat(&s5_25, &s3_35, false, true),
            Match35 {
                matched_5_end: 0,
                matched_3_end: 1,
                max_matched_length: 23,
            },
            "COMPAT_OFF must rescue 2-mismatch rem5=25 < rem3=35 (2/25 = 0.08 < 0.1, score = 23)"
        );

        // Verify end-to-end realignlgins30 wiring of config.compat.exact_35_overlap:
        let run_lgins30 = |compat: crate::config::CompatProfile| -> bool {
            let mut reference = crate::reference::Reference::new();
            reference
                .reference_sequences
                .insert("chr1".to_string(), vec![b'T'; 1000]);
            reference
                .loaded_regions
                .push(crate::reference::LoadedRegion {
                    chr: "chr1".to_string(),
                    sequence_start: 1,
                    sequence_end: 1000,
                });
            reference.region_sequences.push(vec![b'T'; 1000]);
            let region = crate::regions::Region {
                chr: "chr1".to_string(),
                start: crate::types::Pos1(100),
                end: crate::types::Pos1(900),
                gene: String::new(),
                amplicon: None,
            };
            let config = crate::config::Config {
                compat,
                ..crate::config::Config::default()
            };
            let mut non_ins = crate::javamap::JavaHashMap::new();
            let mut ins = crate::javamap::JavaHashMap::new();
            let mut cov = rustc_hash::FxHashMap::default();
            let mut sc5_map = BTreeMap::new();
            let mut sc3_map = BTreeMap::new();

            let mut sc5 = Sclip::new();
            sc5.variation.cnt = 8;
            sc5.variation.hicnt = 8;
            sc5.variation.qmean = 280.0;
            sc5.variation.mqmean = 480.0;
            sc5.variation.pmean = 160.0;
            sc5.sequence = Some(s5_25.clone());
            sc5_map.insert(500, sc5);

            let mut sc3 = Sclip::new();
            sc3.variation.cnt = 8;
            sc3.variation.hicnt = 8;
            sc3.variation.qmean = 280.0;
            sc3.variation.mqmean = 480.0;
            sc3.variation.pmean = 160.0;
            sc3.sequence = Some(s3_35.clone());
            sc3_map.insert(500, sc3);

            crate::realign::realignlgins30(
                None,
                &mut reference,
                "chr1",
                1000,
                &region,
                &config,
                &mut non_ins,
                &mut ins,
                &mut cov,
                &mut sc5_map,
                &mut sc3_map,
                150,
            );
            !ins.is_empty()
        };
        assert!(
            !run_lgins30(crate::config::COMPAT_VARDICTJAVA_1_8_3),
            "realignlgins30 under COMPAT_VARDICTJAVA_1_8_3 must drop rem5=25 < rem3=35 2-mismatch assembly"
        );
        assert!(
            run_lgins30(crate::config::COMPAT_OFF),
            "realignlgins30 under COMPAT_OFF must rescue rem5=25 < rem3=35 2-mismatch assembly"
        );

        // (b) mm0 == 1 on a 15-bp overlap with rem5 = 15 < rem3 = 25 (1 / 15 < 0.1).
        // Mismatch at index 6 (inside first 8-byte word -> mm0 == 1; for i >= 7, rem5 <= 8).
        // Under COMPAT_VARDICTJAVA_1_8_3, killed by :5161 (`mm0 == 1 && rem5 < rem3 && rem5 < 20`)
        // and sentinel `2 / 16 = 0.125 >= 0.1`.
        let mut s5_15 = motif[..15].to_vec();
        s5_15[6] = b'N';
        let s3_25: Vec<u8> = motif[..25].iter().copied().rev().collect();
        assert_eq!(
            find_35_match_compat(&s5_15, &s3_25, false, false),
            Match35 {
                matched_5_end: 0,
                matched_3_end: 0,
                max_matched_length: 0,
            },
            "COMPAT_VARDICTJAVA_1_8_3 must reject mm0=1, rem5=15 < rem3=25 via sentinel"
        );
        assert_eq!(
            find_35_match_compat(&s5_15, &s3_25, false, true),
            Match35 {
                matched_5_end: 0,
                matched_3_end: 1,
                max_matched_length: 14,
            },
            "COMPAT_OFF must rescue mm0=1, rem5=15 < rem3=25 (1/15 < 0.1, score = 14)"
        );

        // (c) Full diff suite confirming find_35_match_compat(..., false) stays 100% identical
        // to find_35_match_legacy and find_35_match_compat(..., true) matches find_35_match_exact_legacy.
        run_find_35_match_diff_suite();
        run_find_35_match_exact_diff_suite();
    }

    #[test]
    fn realignlgins30_hoisted_distance_and_sc5_used_match_behavior() {
        let mut reference = crate::reference::Reference::new();
        reference
            .reference_sequences
            .insert("chr1".to_string(), vec![b'A'; 5000]);
        let region = crate::regions::Region {
            chr: "chr1".to_string(),
            start: crate::types::Pos1(100),
            end: crate::types::Pos1(4000),
            gene: String::new(),
            amplicon: None,
        };
        let config = crate::config::Config::default();
        let mut non_ins = crate::javamap::JavaHashMap::new();
        let mut ins = crate::javamap::JavaHashMap::new();
        let mut ref_cov = rustc_hash::FxHashMap::default();
        let mut sclip5 = BTreeMap::new();
        let mut sclip3 = BTreeMap::new();

        // Populate a 5' softclip at p5 = 1000 whose consensus is >12bp of 'A' (low complexity),
        // which causes `find_conseq` to mark `sc5.used = true` on the first in-range `p3`.
        let mut sc5 = Sclip::new();
        sc5.variation.cnt = 5;
        for idx in 0..15 {
            let mut nt = BTreeMap::new();
            nt.insert(b'A', 10);
            sc5.nt.insert(idx, nt);
        }
        sclip5.insert(1000, sc5);

        // Add an out-of-range 3' softclip (p3 = 200, distance 800 > 150 * 2.5 = 375) with higher cnt
        // so it sorts first in `tmp3`; distance hoisting must skip it without touching `sc5` or `sc3`.
        let mut sc3_far = Sclip::new();
        sc3_far.variation.cnt = 10;
        for idx in 0..15 {
            let mut nt = BTreeMap::new();
            nt.insert(b'T', 10);
            sc3_far.nt.insert(idx, nt);
        }
        sclip3.insert(200, sc3_far);

        // Add two in-range 3' softclips (p3 = 1010 and p3 = 1020).
        // The first in-range p3 (1010) triggers `find_conseq` on `sc5` (setting `sc5.used = true`)
        // and on `sc3[1010]`, then continues; the second in-range p3 (1020) must immediately hit
        // `if sc5_used { break; }` and leave `sc3[1020].sequence` as `None`.
        for (pos, cnt) in [(1010, 8), (1020, 4)] {
            let mut sc3 = Sclip::new();
            sc3.variation.cnt = cnt;
            for idx in 0..15 {
                let mut nt = BTreeMap::new();
                nt.insert(b'C', 10);
                sc3.nt.insert(idx, nt);
            }
            sclip3.insert(pos, sc3);
        }

        crate::realign::realignlgins30(
            None,
            &mut reference,
            "chr1",
            5000,
            &region,
            &config,
            &mut non_ins,
            &mut ins,
            &mut ref_cov,
            &mut sclip5,
            &mut sclip3,
            150,
        );

        assert!(sclip5.get(&1000).unwrap().used);
        assert!(
            sclip3.get(&200).unwrap().sequence.is_none(),
            "far p3=200 should be skipped by distance filter before find_conseq"
        );
        assert!(
            sclip3.get(&1010).unwrap().sequence.is_some(),
            "first in-range p3=1010 should run find_conseq"
        );
        assert!(
            sclip3.get(&1020).unwrap().sequence.is_none(),
            "second in-range p3=1020 should be skipped because sc5_used broke out of the loop"
        );
    }

    #[test]
    #[expect(deprecated, reason = "verifies 1.0.x SemVer shim find_conseq")]
    fn test_findconseq() {
        let mut sc = Sclip::new();
        // nv map at position 0: 'A' -> 10, 'T' -> 1
        let mut nt0 = BTreeMap::new();
        nt0.insert(b'A', 10);
        nt0.insert(b'T', 1);
        sc.nt.insert(0, nt0);

        // nv map at position 1: 'A' -> 12
        let mut nt1 = BTreeMap::new();
        nt1.insert(b'A', 12);
        sc.nt.insert(1, nt1);

        // nv map at position 2: 'G' -> 11
        let mut nt2 = BTreeMap::new();
        nt2.insert(b'G', 11);
        sc.nt.insert(2, nt2);

        let adaptor_forward = BTreeMap::new();
        let adaptor_reverse = BTreeMap::new();

        let consensus = find_conseq(&mut sc, 3, &adaptor_forward, &adaptor_reverse);
        // total: 11 + 12 + 11 = 34
        // match: 10 + 12 + 11 = 33
        // match / total = 33 / 34 = 0.97 > 0.9
        // seq len = 3. nt_size = 3.
        // seq_len / 1.5 = 2. nt_size - seq_len = 0.
        // 2 > 0.
        // seq_len / nt_size = 1.0 > 0.8
        // So consensus is accepted: "AAG"
        assert_eq!(consensus, b"AAG");
        assert_eq!(sc.sequence, Some(b"AAG".to_vec()));
    }

    #[test]
    #[expect(deprecated, reason = "verifies 1.0.x SemVer shim find_conseq")]
    fn test_findconseq_rejected() {
        let mut sc = Sclip::new();
        let mut nt0 = BTreeMap::new();
        nt0.insert(b'A', 5);
        nt0.insert(b'T', 5);
        sc.nt.insert(0, nt0);

        let adaptor_forward = BTreeMap::new();
        let adaptor_reverse = BTreeMap::new();

        let consensus = find_conseq(&mut sc, 3, &adaptor_forward, &adaptor_reverse);
        assert_eq!(consensus, b"");
    }

    #[test]
    #[expect(deprecated, reason = "verifies 1.0.x SemVer shim find_conseq")]
    fn find_conseq_caches_empty_consensus_without_recomputing() {
        let mut sc = Sclip::new();
        let mut nt0 = BTreeMap::new();
        nt0.insert(b'A', 5);
        nt0.insert(b'T', 5);
        sc.nt.insert(0, nt0);

        let adaptor_forward = BTreeMap::new();
        let adaptor_reverse = BTreeMap::new();

        let first = find_conseq(&mut sc, 3, &adaptor_forward, &adaptor_reverse);
        assert!(first.is_empty());
        assert_eq!(sc.sequence, Some(Vec::new()));

        // Populate a valid consensus into `sc.nt` without clearing `sc.sequence`.
        // Because `sc.sequence` is already `Some(vec![])`, a second `find_conseq`
        // call must return the cached empty consensus without recomputing from `sc.nt`.
        sc.nt.clear();
        for pos in 0..3 {
            let mut nt = BTreeMap::new();
            nt.insert(b'G', 12);
            sc.nt.insert(pos, nt);
        }
        let second = find_conseq(&mut sc, 3, &adaptor_forward, &adaptor_reverse);
        assert!(
            second.is_empty(),
            "expected cached empty consensus Some(vec![]) to be returned without recomputing"
        );

        // Ports VariationUtils.java:136-148 (`softClip.sequence = SEQ`): when a consensus
        // (>=6bp) is cleared by direction-specific adaptor matching (`dir=3` or `dir=5`
        // in realignlgdel), `sc.sequence` is cached as `Some(vec![])` (`""`) so subsequent
        // `dir=0` calls in realignlgins30 / realignlgins also see `""` instead of
        // re-promoting the adaptor-contaminated soft-clip into a large insertion.
        let mut sc_adapt = Sclip::new();
        for pos in 0..8 {
            let mut nt = BTreeMap::new();
            nt.insert(b'C', 12);
            sc_adapt.nt.insert(pos, nt);
        }
        let mut fwd_adapt = BTreeMap::new();
        fwd_adapt.insert(b"CCCCCC".to_vec(), 1);
        let dir3 = find_conseq(&mut sc_adapt, 3, &fwd_adapt, &adaptor_reverse);
        assert!(
            dir3.is_empty(),
            "dir=3 should be cleared by forward adaptor"
        );
        assert_eq!(
            sc_adapt.sequence,
            Some(Vec::new()),
            "adaptor-cleared consensus must cache empty sequence per VariationUtils.java:148"
        );
        let dir0 = find_conseq(&mut sc_adapt, 0, &fwd_adapt, &adaptor_reverse);
        assert!(
            dir0.is_empty(),
            "subsequent dir=0 call must return cached empty consensus"
        );
    }

    #[test]
    fn test_is_low_complex_seq() {
        assert!(is_low_complex_seq(b"AAAAAAAAAAAAA"));
        assert!(is_low_complex_seq(b"A"));
        assert!(is_low_complex_seq(b"AT"));
        assert!(!is_low_complex_seq(b"ATGC"));
    }

    #[test]
    fn test_strand_bias() {
        assert_eq!(strand_bias(5, 5, 0.05, 2), 2);
        assert_eq!(strand_bias(5, 0, 0.05, 2), 0);
        assert_eq!(strand_bias(10, 10, 0.05, 2), 2);
        assert_eq!(strand_bias(20, 0, 0.05, 2), 1);
    }

    #[test]
    fn test_correct_cnt() {
        let mut v = Variation::new();
        v.cnt = -5;
        v.pmean = -1.0;
        v.add_dir(true, -3);
        correct_cnt(&mut v);
        assert_eq!(v.cnt, 0);
        assert_eq!(v.pmean, 0.0);
        assert_eq!(v.get_dir(true), 0);
    }

    #[test]
    fn test_adj_cnt() {
        let mut v1 = Variation::new();
        let mut v2 = Variation::new();
        v2.cnt = 5;
        v2.hicnt = 3;
        v2.add_dir(true, 4);

        adj_cnt(&mut v1, &v2, None);
        assert_eq!(v1.cnt, 5);
        assert_eq!(v1.hicnt, 3);
        assert_eq!(v1.get_dir(true), 4);
    }

    #[test]
    fn test_adj_ref_cnt() {
        let mut tv = Variation::new();
        tv.cnt = 10;
        tv.hicnt = 10;
        tv.pmean = 100.0; // mean pos is 100.0 / 10 = 10
        tv.add_dir(true, 10);

        let mut ref_var = Variation::new();
        ref_var.cnt = 20;
        ref_var.hicnt = 20;
        ref_var.pmean = 200.0;
        ref_var.add_dir(true, 20);

        // len = 5
        // tv.pmean / tv.cnt = 10
        // f = (10 - 5 + 1) / 10 = 6 / 10 = 0.6
        // ref.cnt -= 0.6 * 10 = 6 => 14
        adj_ref_cnt(&tv, &mut ref_var, 5);
        assert_eq!(ref_var.cnt, 14);
        assert_eq!(ref_var.hicnt, 14);
    }

    #[test]
    fn extreme_strand_bias_correct_cnt_and_adj_ref_factor_no_overflow() {
        assert_eq!(strand_bias(i32::MAX, i32::MAX, 0.05, 2), 2);
        assert_eq!(strand_bias(1_000_000, -1_000_000, 0.05, 2), 0);

        let mut v_min = Variation::new();
        v_min.cnt = i32::MIN;
        v_min.fwd = i32::MIN;
        v_min.rev = i32::MIN;
        v_min.hicnt = i32::MIN;
        v_min.locnt = i32::MIN;
        correct_cnt(&mut v_min);
        assert_eq!(v_min.cnt, 0);
        assert_eq!(v_min.fwd, 0);
        assert_eq!(v_min.rev, 0);
        assert_eq!(v_min.hicnt, 0);
        assert_eq!(v_min.locnt, 0);

        let mut ref_var = Variation::new();
        ref_var.cnt = i32::MIN;
        ref_var.hicnt = 100;
        ref_var.locnt = 50;
        ref_var.fwd = 60;
        ref_var.rev = 40;
        ref_var.pmean = 200.0;
        ref_var.overlap_agreed_pairs = u32::MAX;
        adj_ref_factor(&mut ref_var, -1.0);
        assert_eq!(ref_var.overlap_agreed_pairs, u32::MAX);
        adj_ref_factor(&mut ref_var, f64::INFINITY);
        assert_eq!(ref_var.overlap_agreed_pairs, 0);
        assert_eq!(ref_var.cnt, 0);
        assert!(ref_var.pmean.is_finite());

        ref_var.cnt = i32::MAX;
        adj_ref_factor(&mut ref_var, -1.0);
        assert_eq!(ref_var.cnt, i32::MAX);

        let mut dst = Variation::new();
        dst.cnt = i32::MAX - 2;
        dst.hicnt = i32::MAX - 1;
        let mut add = Variation::new();
        add.cnt = 10;
        add.hicnt = 10;
        adj_cnt(&mut dst, &add, None);
        assert_eq!(dst.cnt, i32::MAX);
        assert_eq!(dst.hicnt, i32::MAX);
    }

    #[test]
    fn find_conseq_sets_lockstep_matches_sparse_interleaved_seq_qualities() {
        let mut sc = Sclip::new();
        // Position -1 in `seq` only (before any `nt` key): must be skipped cleanly.
        let mut seq_neg = BTreeMap::new();
        let mut v_neg = Variation::new();
        v_neg.qmean = 99.0;
        seq_neg.insert(b'A', v_neg);
        sc.seq.insert(-1, seq_neg);

        // Position 0: equal counts A=6, G=6; `seq` has 'C' (absent from `nt`), 'A' (qmean=25), 'G' (qmean=32 -> wins via mean_qual > max_quality), 'T' (absent from `nt`).
        let mut nt0 = BTreeMap::new();
        nt0.insert(b'A', 6);
        nt0.insert(b'G', 6);
        sc.nt.insert(0, nt0);
        let mut seq0 = BTreeMap::new();
        for (b, q) in [(b'A', 25.0), (b'C', 90.0), (b'G', 32.0), (b'T', 95.0)] {
            let mut v = Variation::new();
            v.qmean = q;
            seq0.insert(b, v);
        }
        sc.seq.insert(0, seq0);

        // Positions 1..=5: clean 'T' with count 20 so overall match_cnt / total > 0.9; position 3 has no `seq` entry at all (`has_seq_qual == None`).
        for pos in 1..=5 {
            let mut nt = BTreeMap::new();
            nt.insert(b'T', 20);
            sc.nt.insert(pos, nt);
            if pos != 3 {
                let mut seq_m = BTreeMap::new();
                let mut v = Variation::new();
                v.qmean = 30.0;
                seq_m.insert(b'T', v);
                sc.seq.insert(pos, seq_m);
            }
        }

        let adapt = crate::realign::AdaptorSet::default();
        let consensus = find_conseq_sets(&mut sc, 0, &adapt, &adapt, false);
        assert_eq!(consensus, b"GTTTTT");
    }

    #[test]
    #[expect(
        deprecated,
        reason = "verifies legacy find_conseq parity vs sclip_majority_count_first"
    )]
    fn wave6_lane1_switch33_find_conseq_majority_count_first_and_tie_breakers() {
        let adapt = crate::realign::AdaptorSet::default();
        let empty_bt = BTreeMap::new();

        // 1. 20 reads 'A' (mean_qual = 33.0) + 1 error read 'T' (mean_qual = 38.0) across a 10-bp soft-clip:
        //    - Legacy `find_conseq` / `majority_count_first = false` lets single 'T' overwrite 'A' via
        //      `38.0 > 33.0`, tripping the 2-mismatch break and destroying consensus to `b""`.
        //    - `majority_count_first = true` keeps 20-read 'A' majority (`200/210 = 95.2% > 90%`) -> `b"AAAAAAAAAA"`.
        let build_20a_1t_sclip = || -> Sclip {
            let mut sc = Sclip::new();
            sc.variation.cnt = 21;
            for pos in 0..10 {
                sc.nt.insert(pos, BTreeMap::from([(b'A', 20), (b'T', 1)]));
                let mut va = Variation::new();
                va.qmean = 33.0;
                let mut vt = Variation::new();
                vt.qmean = 38.0;
                sc.seq.insert(pos, BTreeMap::from([(b'A', va), (b'T', vt)]));
            }
            sc
        };

        let mut sc_legacy_pub = build_20a_1t_sclip();
        assert_eq!(
            find_conseq(&mut sc_legacy_pub, 0, &empty_bt, &empty_bt),
            b"",
            "deprecated find_conseq must preserve VarDictJava v1.8.3 behavior"
        );
        let mut sc_legacy = build_20a_1t_sclip();
        assert_eq!(
            find_conseq_sets(&mut sc_legacy, 0, &adapt, &adapt, false),
            b""
        );

        let mut sc_majority = build_20a_1t_sclip();
        assert_eq!(
            find_conseq_slice(&mut sc_majority, 0, &adapt, &adapt, true),
            b"AAAAAAAAAA"
        );

        // 2. Equal-count tie-breaker: 5 'A' (Q30) vs 5 'G' (Q35) at pos 0 (with clean 'A'x20 at 1..10
        //    so overall match_cnt / total = 185 / 190 > 0.9) must pick higher-quality 'G'.
        let mut sc_tie_qual = Sclip::new();
        sc_tie_qual.variation.cnt = 20;
        sc_tie_qual
            .nt
            .insert(0, BTreeMap::from([(b'A', 5), (b'G', 5)]));
        let mut va_q30 = Variation::new();
        va_q30.qmean = 30.0;
        let mut vg_q35 = Variation::new();
        vg_q35.qmean = 35.0;
        sc_tie_qual
            .seq
            .insert(0, BTreeMap::from([(b'A', va_q30), (b'G', vg_q35)]));
        for pos in 1..10 {
            sc_tie_qual.nt.insert(pos, BTreeMap::from([(b'A', 20)]));
            let mut va = Variation::new();
            va.qmean = 35.0;
            sc_tie_qual.seq.insert(pos, BTreeMap::from([(b'A', va)]));
        }
        assert_eq!(
            find_conseq_sets(&mut sc_tie_qual, 0, &adapt, &adapt, true),
            b"GAAAAAAAAA"
        );

        // 3. Exact equal-count AND equal-quality tie: 5 'C' (Q35) vs 5 'T' (Q35) at pos 0
        //    must deterministically keep lexicographically first 'C' (`mean_qual > max_quality` is strict `>`).
        let mut sc_tie_lex = Sclip::new();
        sc_tie_lex.variation.cnt = 20;
        sc_tie_lex
            .nt
            .insert(0, BTreeMap::from([(b'C', 5), (b'T', 5)]));
        let mut vc_q35 = Variation::new();
        vc_q35.qmean = 35.0;
        let mut vt_q35 = Variation::new();
        vt_q35.qmean = 35.0;
        sc_tie_lex
            .seq
            .insert(0, BTreeMap::from([(b'C', vc_q35), (b'T', vt_q35)]));
        for pos in 1..10 {
            sc_tie_lex.nt.insert(pos, BTreeMap::from([(b'A', 20)]));
            let mut va = Variation::new();
            va.qmean = 35.0;
            sc_tie_lex.seq.insert(pos, BTreeMap::from([(b'A', va)]));
        }
        assert_eq!(
            find_conseq_sets(&mut sc_tie_lex, 0, &adapt, &adapt, true),
            b"CAAAAAAAAA"
        );
    }

    /// Real-data provenance:
    /// - ENA `PRJNA412416` `SRR6109255` (`PF1` CRISPR-DS *TP53* capture processed with `fgumi 0.9.0`)
    ///   duplex consensus locus `chr17:7669304 A>T` (`PF1:40562` `aD=11,bD=9`, `PF1:40577` `aD=10,bD=9`,
    ///   `alt_duplex_cnt=13`, `ref_duplex_cnt=223` in `v120_real_read_tuples.json`).
    /// - FDA `SEQC2` `FFX_IL_T_24h_1` 24h FFPE WES locus `chr12:6983641 G>A`
    ///   (`K00169R:81:HNH35BBXX:8:1212:21724:48069` `FLAG=147`, `alt_f1r2=4, alt_f2r1=0`,
    ///   `ref_f1r2=12, ref_f2r1=107`).
    #[test]
    fn v120_orientation_counts_propagate_across_add_sub_adj_and_ref_factor() {
        use crate::variations::ReadOrientation;

        let mut ffpe_alt = Variation::new();
        for read_pos in [44, 40, 34, 14] {
            add_cnt(
                &mut ffpe_alt,
                true,
                read_pos,
                38.0,
                60,
                1.0,
                22.5,
                ReadOrientation::F1R2,
            );
        }
        add_cnt(
            &mut ffpe_alt,
            false,
            18,
            38.0,
            60,
            1.0,
            22.5,
            ReadOrientation::F2R1,
        );
        sub_cnt(
            &mut ffpe_alt,
            false,
            18,
            38.0,
            60,
            1.0,
            22.5,
            ReadOrientation::F2R1,
        );
        assert_eq!(ffpe_alt.cnt, 4);
        assert_eq!(
            (ffpe_alt.f1r2, ffpe_alt.f2r1, ffpe_alt.duplex_cnt),
            (4, 0, 0)
        );

        let mut ffpe_ref = Variation::new();
        ffpe_ref.cnt = 123;
        ffpe_ref.hicnt = 123;
        ffpe_ref.fwd = 12;
        ffpe_ref.rev = 111;
        ffpe_ref.f1r2 = 16;
        ffpe_ref.f2r1 = 107;

        let mut realigned_dst = Variation::new();
        adj_cnt(&mut realigned_dst, &ffpe_alt, Some(&mut ffpe_ref));
        assert_eq!(realigned_dst.cnt, 4);
        assert_eq!(
            (
                realigned_dst.f1r2,
                realigned_dst.f2r1,
                realigned_dst.duplex_cnt
            ),
            (4, 0, 0)
        );
        assert_eq!(ffpe_ref.cnt, 119);
        assert_eq!(
            (ffpe_ref.f1r2, ffpe_ref.f2r1, ffpe_ref.duplex_cnt),
            (12, 107, 0)
        );

        let mut duplex_tv = Variation::new();
        for _ in 0..10 {
            add_cnt(
                &mut duplex_tv,
                false,
                20,
                60.0,
                60,
                0.0,
                22.5,
                ReadOrientation::DuplexBalanced,
            );
        }
        let mut duplex_ref = Variation::new();
        duplex_ref.cnt = 223;
        duplex_ref.hicnt = 223;
        duplex_ref.fwd = 223;
        duplex_ref.pmean = 4460.0;
        duplex_ref.f1r2 = 20;
        duplex_ref.f2r1 = 10;
        duplex_ref.duplex_cnt = 200;

        // tv mean pos = 20.0, len = 11 -> f = (20 - 11 + 1) / 20 = 0.5
        adj_ref_cnt(&duplex_tv, &mut duplex_ref, 11);
        assert_eq!(duplex_ref.duplex_cnt, 195);

        adj_ref_factor(&mut duplex_ref, 0.2);
        assert_eq!(duplex_ref.f1r2, 16);
        assert_eq!(duplex_ref.f2r1, 8);
        assert_eq!(duplex_ref.duplex_cnt, 156);

        let mut sat_ref = Variation::new();
        sat_ref.f1r2 = u32::MAX;
        sat_ref.f2r1 = u32::MAX;
        sat_ref.duplex_cnt = u32::MAX;
        adj_ref_factor(&mut sat_ref, -1.0);
        assert_eq!(
            (sat_ref.f1r2, sat_ref.f2r1, sat_ref.duplex_cnt),
            (u32::MAX, u32::MAX, u32::MAX)
        );
        adj_ref_factor(&mut sat_ref, f64::INFINITY);
        assert_eq!((sat_ref.f1r2, sat_ref.f2r1, sat_ref.duplex_cnt), (0, 0, 0));
    }

    /// Real-data provenance: GIAB `HG002` GRCh38 `2x250` `chr20:19263033` & `chr20:23748918`
    /// read-position and Phred-quality observations (`batch_a` aligned pileup + `batch_b`
    /// soft-clip realigned overhang).
    #[test]
    fn wave8_switch48_chan_parallel_welford_adj_cnt_ref_factor_and_correct_cnt() {
        use crate::variations::ReadOrientation;

        let batch_a: [(i32, f64); 3] = [(38, 36.0), (74, 38.0), (108, 39.0)];
        let batch_b: [(i32, f64); 2] = [(55, 37.0), (95, 40.0)];

        let mut var_a = Variation::new();
        for &(tp, q) in &batch_a {
            add_cnt(
                &mut var_a,
                false,
                tp,
                q,
                70,
                1.0,
                22.5,
                ReadOrientation::F1R2,
            );
        }
        let mut var_b = Variation::new();
        for &(tp, q) in &batch_b {
            add_cnt(
                &mut var_b,
                true,
                tp,
                q,
                70,
                1.0,
                22.5,
                ReadOrientation::F2R1,
            );
        }
        let mut combined_single = Variation::new();
        for &(tp, q) in batch_a.iter().chain(batch_b.iter()) {
            add_cnt(
                &mut combined_single,
                false,
                tp,
                q,
                70,
                1.0,
                22.5,
                ReadOrientation::Unpaired,
            );
        }

        let want_a_pm2 = var_a.p_m2;
        let want_a_qm2 = var_a.q_m2;
        let mut ref_superset = combined_single.clone();
        let mut dst = var_a.clone();
        adj_cnt(&mut dst, &var_b, Some(&mut ref_superset));

        assert_eq!(dst.cnt, 5);
        assert!(
            (dst.p_m2 - combined_single.p_m2).abs() < 1e-10,
            "Chan merge p_m2={}, want {}",
            dst.p_m2,
            combined_single.p_m2
        );
        assert!(
            (dst.q_m2 - combined_single.q_m2).abs() < 1e-10,
            "Chan merge q_m2={}, want {}",
            dst.q_m2,
            combined_single.q_m2
        );
        assert_eq!(ref_superset.cnt, 3);
        assert!(
            (ref_superset.p_m2 - want_a_pm2).abs() < 1e-10,
            "Chan inverse downdate ref p_m2={}, want {want_a_pm2}",
            ref_superset.p_m2
        );
        assert!(
            (ref_superset.q_m2 - want_a_qm2).abs() < 1e-10,
            "Chan inverse downdate ref q_m2={}, want {want_a_qm2}",
            ref_superset.q_m2
        );

        // adj_ref_cnt with len = 1 (f = 1.0) matches exact Chan subset downdate
        let mut ref_for_cnt = combined_single.clone();
        adj_ref_cnt(&var_b, &mut ref_for_cnt, 1);
        assert_eq!(ref_for_cnt.cnt, 3);
        assert!((ref_for_cnt.p_m2 - want_a_pm2).abs() < 1e-10);
        assert!((ref_for_cnt.q_m2 - want_a_qm2).abs() < 1e-10);

        // adj_ref_factor scales M2 proportionally with remaining count and zeroes at cnt <= 1
        let mut ref_scaled = combined_single.clone();
        adj_ref_factor(&mut ref_scaled, 0.4); // 5 -> 3 (factor_cnt = 0.4)
        assert_eq!(ref_scaled.cnt, 3);
        assert!((ref_scaled.p_m2 - combined_single.p_m2 * 0.6).abs() < 1e-10);
        assert!((ref_scaled.q_m2 - combined_single.q_m2 * 0.6).abs() < 1e-10);
        adj_ref_factor(&mut ref_scaled, 0.8); // 3 -> 1 -> zeroes M2
        assert_eq!(
            (ref_scaled.cnt, ref_scaled.p_m2, ref_scaled.q_m2),
            (1, 0.0, 0.0)
        );

        // correct_cnt clamps negative / non-finite / cnt <= 1 M2 to 0.0
        let mut bad = Variation::new();
        bad.cnt = 4;
        bad.p_m2 = -5.0;
        bad.q_m2 = f64::NAN;
        correct_cnt(&mut bad);
        assert_eq!((bad.p_m2, bad.q_m2), (0.0, 0.0));
        bad.cnt = 1;
        bad.p_m2 = 42.0;
        bad.q_m2 = f64::INFINITY;
        correct_cnt(&mut bad);
        assert_eq!((bad.p_m2, bad.q_m2), (0.0, 0.0));
    }

    /// Real-data provenance:
    /// - NIST GIAB `HG008` PacBio Revio HiFi tumor CRAM
    ///   (`P10/C15-D3_HG008_Revio_HiFi_T_106x.cram`, GRCh38 `chr1:30923 G>T`, `--preset hifi`):
    ///   verbatim 16 ALT-supporting CCS read tuples (`15 x Q40 + 1 x Q35`, with
    ///   `m84101_240226_232018_s3/230362263/ccs` at index `11`, `tp = 2115`, `Phred = 35`).
    #[test]
    fn issue230_switch48_combine_remove_roundtrip_nonsubset_and_scaling_invalidation() {
        use crate::types::round_half_even_compat;
        use crate::variations::ReadOrientation;

        let hg008_tuples: [(bool, i32, f64, i32, f64); 16] = [
            (false, 9_512, 40.0, 13, 183.0),
            (false, 9_731, 40.0, 15, 194.0),
            (true, 2_441, 40.0, 11, 158.0),
            (true, 5_879, 40.0, 10, 175.0),
            (true, 1_639, 40.0, 10, 165.0),
            (false, 1_965, 40.0, 12, 160.0),
            (false, 2_416, 40.0, 13, 161.0),
            (false, 142, 40.0, 13, 153.0),
            (false, 4_246, 40.0, 11, 164.0),
            (true, 1_106, 40.0, 12, 157.0),
            (true, 2_168, 40.0, 14, 161.0),
            (true, 2_115, 35.0, 11, 161.0), // m84101_240226_232018_s3/230362263/ccs
            (false, 1_405, 40.0, 10, 158.0),
            (false, 3_856, 40.0, 10, 164.0),
            (true, 3_084, 40.0, 10, 161.0),
            (false, 182, 40.0, 12, 34.0),
        ];

        let mut full = Variation::new();
        for &(rev, tp, bq, mq, nm) in &hg008_tuples {
            add_cnt(
                &mut full,
                rev,
                tp,
                bq,
                mq,
                nm,
                20.0,
                ReadOrientation::Unpaired,
            );
        }
        assert_eq!(round_half_even_compat(full.sample_qstd_sd(), 1, true), 1.2);

        // 1. Every split k in 0..=16 merged in BOTH (left, right) and (right, left) orders via
        //    merge_variation_accum and adj_cnt, plus sub_variation_from_ref exact round-trip.
        for split_k in 0..=16usize {
            let mut left = Variation::new();
            for &(rev, tp, bq, mq, nm) in &hg008_tuples[..split_k] {
                add_cnt(
                    &mut left,
                    rev,
                    tp,
                    bq,
                    mq,
                    nm,
                    20.0,
                    ReadOrientation::Unpaired,
                );
            }
            let mut right = Variation::new();
            for &(rev, tp, bq, mq, nm) in &hg008_tuples[split_k..] {
                add_cnt(
                    &mut right,
                    rev,
                    tp,
                    bq,
                    mq,
                    nm,
                    20.0,
                    ReadOrientation::Unpaired,
                );
            }

            let mut lr = left.clone();
            merge_variation_accum(&mut lr, &right);
            let mut rl = right.clone();
            merge_variation_accum(&mut rl, &left);

            assert!(lr.is_p_exact_valid() && lr.is_q_exact_valid());
            assert!(rl.is_p_exact_valid() && rl.is_q_exact_valid());
            assert_eq!(lr.p_sum_int, rl.p_sum_int);
            assert_eq!(lr.p_sq_u128(), rl.p_sq_u128());
            assert_eq!(lr.q_sum_int, 635);
            assert_eq!(lr.q_sq_int, 25_225);
            assert_eq!(
                lr.sample_pstd_sd().to_bits(),
                full.sample_pstd_sd().to_bits()
            );
            assert_eq!(
                rl.sample_pstd_sd().to_bits(),
                full.sample_pstd_sd().to_bits()
            );
            assert_eq!(round_half_even_compat(lr.sample_qstd_sd(), 1, true), 1.2);
            assert_eq!(round_half_even_compat(rl.sample_qstd_sd(), 1, true), 1.2);

            let mut adj_dst = left.clone();
            let mut ref_rem = lr.clone();
            adj_cnt(&mut adj_dst, &right, Some(&mut ref_rem));
            assert!(adj_dst.is_p_exact_valid() && adj_dst.is_q_exact_valid());
            assert_eq!(
                round_half_even_compat(adj_dst.sample_qstd_sd(), 1, true),
                1.2
            );
            assert_eq!(ref_rem.cnt, left.cnt);
            assert_eq!(ref_rem.p_sum_int, left.p_sum_int);
            assert_eq!(ref_rem.p_sq_u128(), left.p_sq_u128());
            assert_eq!(ref_rem.q_sum_int, left.q_sum_int);
            assert_eq!(ref_rem.q_sq_int, left.q_sq_int);
            if left.cnt == 0 {
                assert!(ref_rem.is_p_exact_empty() && ref_rem.is_q_exact_empty());
            } else {
                assert!(ref_rem.is_p_exact_valid() && ref_rem.is_q_exact_valid());
                assert_eq!(
                    ref_rem.sample_pstd_sd().to_bits(),
                    left.sample_pstd_sd().to_bits()
                );
                assert_eq!(
                    ref_rem.sample_qstd_sd().to_bits(),
                    left.sample_qstd_sd().to_bits()
                );
            }
        }

        // 2. Non-subset subtraction ([10, 10, 10, 10, 40] - [5, 5, 5]):
        //    next_cnt = 2, next_sum = 65, next_sq = 1925 -> 2 * 1925 = 3850 < 65^2 = 4225
        //    violates Cauchy-Schwarz and must gracefully transition to Chan fallback.
        let mut sup = Variation::new();
        for v in [10_i32, 10, 10, 10, 40] {
            add_cnt(
                &mut sup,
                false,
                v,
                f64::from(v),
                60,
                0.0,
                20.0,
                ReadOrientation::Unpaired,
            );
        }
        let mut non_sub = Variation::new();
        for v in [5_i32, 5, 5] {
            add_cnt(
                &mut non_sub,
                false,
                v,
                f64::from(v),
                60,
                0.0,
                20.0,
                ReadOrientation::Unpaired,
            );
        }
        assert!(sup.is_p_exact_valid() && non_sub.is_p_exact_valid());
        sub_variation_from_ref(&mut sup, &non_sub, true);
        assert_eq!(sup.cnt, 2);
        assert!(
            !sup.p_int_exact && !sup.q_int_exact,
            "Cauchy-Schwarz violation must invalidate exact integer flags"
        );
        assert!(sup.p_m2.is_finite() && sup.p_m2 >= 0.0);
        assert!(sup.sample_pstd_sd().is_finite() && sup.sample_qstd_sd().is_finite());

        // 3. Scaling via adj_ref_factor and adj_ref_cnt invalidates exact flags while preserving scaled M2.
        let mut scaled_factor = full.clone();
        adj_ref_factor(&mut scaled_factor, 0.25);
        assert!(!scaled_factor.p_int_exact && !scaled_factor.q_int_exact);
        assert!(scaled_factor.sample_pstd_sd() > 0.0 && scaled_factor.sample_qstd_sd() > 0.0);

        let mut scaled_cnt = full.clone();
        let mut sub_two = Variation::new();
        add_cnt(
            &mut sub_two,
            false,
            100,
            40.0,
            60,
            0.0,
            20.0,
            ReadOrientation::Unpaired,
        );
        add_cnt(
            &mut sub_two,
            true,
            120,
            40.0,
            60,
            0.0,
            20.0,
            ReadOrientation::Unpaired,
        );
        adj_ref_cnt(&sub_two, &mut scaled_cnt, 50);
        assert!(!scaled_cnt.p_int_exact && !scaled_cnt.q_int_exact);
    }
}
