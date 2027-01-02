//! Variation data structures — intermediate variant accumulators and SV helpers.
//!
//! These port the core data types from VarDictJava's `variations/` package:
//! - `Variation`: intermediate variant accumulator (sums, not means)
//! - `Sclip`: soft-clip data, extends Variation
//! - `Mate`: SV mate data
//! - `Cluster`: SV cluster data, extends Mate
//! - `Variant`: finalized output variant (populated in Phase 3)
//! - `Vars`: per-position variant container

use indexmap::map::{raw_entry_v1::RawEntryMut, RawEntryApiV1};
use indexmap::IndexMap;
use std::collections::{BTreeMap, BTreeSet};

pub type FxBuildHasher = std::hash::BuildHasherDefault<rustc_hash::FxHasher>;

/// Flanking reference sequence window (`20 bp`, `M-DOCUMENTED-MAGIC`) written to `LSEQ` / `RSEQ`
/// (`ToVarsBuilder.java:395-404`).
const VAR_FLANK_SEQ_BP: i32 = 20;

/// Maximum upstream contiguous `Match` base window tracked per non-reference variation for
/// read-phased MNP `RIGHT CHECK` disambiguation (`CompatProfile::mnp_exact_right_fold`, Issue #160 Item 9).
pub const MNP_CTX_WINDOW: usize = 16;
const _: () = assert!(MNP_CTX_WINDOW <= 16 && MNP_CTX_WINDOW.is_power_of_two());

/// Maximum distinct [`MnpContextKey`] buckets retained per `(pos, allele)` site before folding
/// overflow contexts into a gap-only fallback key (`O(1)` per-site memory under hostile fuzzing).
pub const MAX_MNP_CTX_BUCKETS_PER_SITE: usize = 256;

/// Number of per-site bucket slots reserved for [`quantize_mnp_cov_gap`] fallback keys (`0..=31`
/// linear + `2^5..=2^31` powers of two = `59` distinct values) so fallback insertions stay strictly
/// within [`MAX_MNP_CTX_BUCKETS_PER_SITE`].
pub const MNP_SITE_FALLBACK_RESERVE: usize = 59;
const _: () = assert!(MNP_SITE_FALLBACK_RESERVE < MAX_MNP_CTX_BUCKETS_PER_SITE);

/// Parser-wide ceiling on distinct [`MnpContextKey`] map entries across all positions in a tile.
pub const MAX_MNP_OBS_TOTAL_BUCKETS: usize = 262_144;

/// Quantize `raw_gap` strictly linearly below `32` (`> MNP_CTX_WINDOW`) and logarithmically
/// (`2^floor(log2(raw_gap))`) at `>= 32` so staggered deep reads share `O(1)` context buckets.
#[inline]
pub fn quantize_mnp_cov_gap(raw_gap: u32) -> u32 {
    if raw_gap < 32 {
        raw_gap
    } else {
        1u32 << (31 - raw_gap.leading_zeros())
    }
}

/// Read-level alignment context around a non-reference `Match` variation `(pos, key)`.
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq, Hash)]
pub struct MnpContextKey {
    /// Quantized `pos - read_min_cov_pos` (`0` when read coverage starts at `pos`).
    pub unwalked_cov_gap: u32,
    /// Number of contiguous upstream `Match` bases stored in `up_seq` (`0..=MNP_CTX_WINDOW`).
    pub up_len: u8,
    /// Packed `(self_duplex, phys_orient)` flags (`bit 0 = self_duplex`, `bits 1..=2 = phys_orient`;
    /// `0` when `!self_duplex` so non-duplex reads share buckets; occupies existing padding slot).
    pub self_orient_flags: u8,
    /// Sanitized query bases (raw case preserved) at `pos - 1 - idx` for `idx in 0..up_len`.
    pub up_seq: [u8; MNP_CTX_WINDOW],
    /// Bit `idx` is `1` when single-base Phred quality at `pos - 1 - idx` is `>= base_qual`.
    pub up_hq_mask: u16,
    /// Bit `idx` is `1` when the read incremented `ref_coverage` at `pos - 1 - idx`.
    pub up_cov_mask: u16,
    /// Bit `idx` is `1` when the base at `pos - 1 - idx` is `DuplexBalanced` (`Switch 42`).
    pub up_duplex_mask: u16,
    /// Variation `qbases` anchored at `pos - 1 - idx` (`0` if none or interior to an earlier MNV).
    pub up_anchor_len: [u8; MNP_CTX_WINDOW],
    /// Bit `idx` is `1` when the variation anchored at `pos - 1 - idx` matched the reference base.
    pub up_anchor_is_ref: u16,
}

const _: () = assert!(std::mem::size_of::<MnpContextKey>() == 48);

impl MnpContextKey {
    /// Pack `(self_duplex, phys_orient)` into [`Self::self_orient_flags`].
    #[inline]
    pub const fn encode_self_orient(self_duplex: bool, phys_orient: ReadOrientation) -> u8 {
        if !self_duplex {
            return 0;
        }
        let phys_bits = match phys_orient {
            ReadOrientation::F1R2 => 1u8,
            ReadOrientation::F2R1 => 2u8,
            ReadOrientation::Unpaired | ReadOrientation::DuplexBalanced => 0u8,
        };
        0x01 | (phys_bits << 1)
    }

    /// True when the variation itself was recorded as [`ReadOrientation::DuplexBalanced`].
    #[inline]
    pub const fn self_is_duplex(&self) -> bool {
        (self.self_orient_flags & 0x01) != 0
    }

    /// Underlying physical paired-end orientation (`F1R2`, `F2R1`, or `Unpaired`) of the read.
    #[inline]
    pub const fn phys_orient(&self) -> ReadOrientation {
        match (self.self_orient_flags >> 1) & 0x03 {
            1 => ReadOrientation::F1R2,
            2 => ReadOrientation::F2R1,
            _ => ReadOrientation::Unpaired,
        }
    }
}

pub type MnpObsSiteMap = IndexMap<MnpContextKey, i32, FxBuildHasher>;
pub type MnpObsTable = rustc_hash::FxHashMap<i32, rustc_hash::FxHashMap<String, MnpObsSiteMap>>;

pub mod util;

/// Read-pair or duplex-consensus strand orientation for `--orientation-bias` (`F1R2`/`F2R1`) accounting.
#[repr(u8)]
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
pub enum ReadOrientation {
    #[default]
    Unpaired = 0,
    F1R2 = 1,
    F2R1 = 2,
    DuplexBalanced = 3,
}

/// Intermediate variant accumulator — stores running sums (NOT means) of
/// position, quality, and mapping quality. The sums are divided by count
/// later (in ToVarsBuilder) to produce means.
///
/// Ports `variations/Variation.java`.
/// Exact order-independent phase-set (`PS:i`) accumulator for up to 3 distinct phase sets
/// at a single locus, plus `total` count of `PS:i`-tagged reads (`M-SMALL-DATA`, `0` heap bytes).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct PhaseSetCounts {
    /// Non-zero `(ps_id, count)` pairs sorted ascending by `ps_id`, followed by `(0, 0)` unused slots.
    pub slots: [(u32, u32); 3],
    /// Total `PS:i`-tagged observations accumulated into this locus/variation.
    pub total: u32,
}

impl PhaseSetCounts {
    #[inline]
    pub const fn new() -> Self {
        Self {
            slots: [(0, 0); 3],
            total: 0,
        }
    }

    #[inline]
    pub(crate) fn from_dominant_vote(hps: u32, dom_ps: f64, phased_reads: u32) -> Self {
        if phased_reads == 0 {
            return Self::new();
        }
        let dom_cnt = if hps != 0 && dom_ps.is_finite() && dom_ps > 0.0 {
            ((f64::from(phased_reads) * dom_ps).round() as u32).min(phased_reads)
        } else {
            0
        };
        Self {
            slots: [
                if dom_cnt > 0 { (hps, dom_cnt) } else { (0, 0) },
                (0, 0),
                (0, 0),
            ],
            total: phased_reads,
        }
    }

    #[inline]
    fn normalize_slots(&mut self) {
        let [mut a, mut b, mut c] = self.slots;
        if a.1 == 0 {
            a.0 = 0;
        }
        if b.1 == 0 {
            b.0 = 0;
        }
        if c.1 == 0 {
            c.0 = 0;
        }
        let key = |(id, _): (u32, u32)| if id == 0 { u64::MAX } else { u64::from(id) };
        if key(a) > key(b) {
            std::mem::swap(&mut a, &mut b);
        }
        if key(b) > key(c) {
            std::mem::swap(&mut b, &mut c);
        }
        if key(a) > key(b) {
            std::mem::swap(&mut a, &mut b);
        }
        self.slots = [a, b, c];
    }

    #[inline]
    pub fn observe(&mut self, ps: u32) {
        if ps == 0 {
            return;
        }
        self.total = self.total.saturating_add(1);
        for slot in &mut self.slots {
            if slot.0 == ps {
                slot.1 = slot.1.saturating_add(1);
                return;
            }
        }
        for slot in &mut self.slots {
            if slot.0 == 0 || slot.1 == 0 {
                *slot = (ps, 1);
                self.normalize_slots();
                return;
            }
        }
        // Misra–Gries / min-slot eviction: pick the lowest-count slot (tie-broken by highest
        // `ps_id`); replace immediately if `min_cnt <= 1`, else decrement by `1` so no minority
        // phase set is ever over-estimated while any `>= 85%` dominant `PS:i` retains majority.
        let mut min_idx = 0usize;
        for idx in 1..self.slots.len() {
            if let (Some(&cur), Some(&best)) = (self.slots.get(idx), self.slots.get(min_idx)) {
                if (cur.1, std::cmp::Reverse(cur.0)) < (best.1, std::cmp::Reverse(best.0)) {
                    min_idx = idx;
                }
            }
        }
        if let Some(slot) = self.slots.get_mut(min_idx) {
            if slot.1 <= 1 {
                *slot = (ps, 1);
            } else {
                slot.1 = slot.1.saturating_sub(1);
            }
            self.normalize_slots();
        }
    }

    #[inline]
    pub fn unobserve(&mut self, ps: u32) {
        if ps == 0 {
            return;
        }
        self.total = self.total.saturating_sub(1);
        for slot in &mut self.slots {
            if slot.0 == ps {
                slot.1 = slot.1.saturating_sub(1);
                self.normalize_slots();
                return;
            }
        }
    }

    #[inline]
    pub fn merge(&mut self, other: &Self) {
        if other.total == 0 {
            return;
        }
        self.total = self.total.saturating_add(other.total);
        let mut combined = [(0u32, 0u32); 6];
        let mut len = 0usize;
        for &(ps, cnt) in self.slots.iter().chain(other.slots.iter()) {
            if ps == 0 || cnt == 0 {
                continue;
            }
            let mut found = false;
            for item in combined.iter_mut().take(len) {
                if item.0 == ps {
                    item.1 = item.1.saturating_add(cnt);
                    found = true;
                    break;
                }
            }
            if !found {
                if let Some(dst) = combined.get_mut(len) {
                    *dst = (ps, cnt);
                    len += 1;
                }
            }
        }
        if let Some(active) = combined.get_mut(..len) {
            active.sort_unstable_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
        }
        self.slots = [
            combined.first().copied().unwrap_or((0, 0)),
            combined.get(1).copied().unwrap_or((0, 0)),
            combined.get(2).copied().unwrap_or((0, 0)),
        ];
        self.normalize_slots();
    }

    #[inline]
    pub fn sub(&mut self, other: &Self) {
        if other.total == 0 {
            return;
        }
        self.total = self.total.saturating_sub(other.total);
        for &(ps, cnt) in &other.slots {
            if ps == 0 || cnt == 0 {
                continue;
            }
            for slot in &mut self.slots {
                if slot.0 == ps {
                    slot.1 = slot.1.saturating_sub(cnt);
                    break;
                }
            }
        }
        self.normalize_slots();
    }

    #[inline]
    pub fn scale_sub(&mut self, factor_f: f64) {
        if self.total == 0 {
            return;
        }
        let scale_one = |val: u32| -> u32 {
            i64::from(val)
                .saturating_sub((factor_f * f64::from(val)) as i64)
                .clamp(0, i64::from(u32::MAX)) as u32
        };
        self.total = scale_one(self.total);
        for slot in &mut self.slots {
            if slot.0 != 0 {
                slot.1 = scale_one(slot.1);
            }
        }
        self.normalize_slots();
    }

    #[inline]
    pub fn scale_add(&mut self, factor_f: f64) {
        if self.total == 0 {
            return;
        }
        let scale_one = |val: u32| -> u32 {
            i64::from(val)
                .saturating_add((factor_f * f64::from(val)) as i64)
                .clamp(0, i64::from(u32::MAX)) as u32
        };
        self.total = scale_one(self.total);
        for slot in &mut self.slots {
            if slot.0 != 0 {
                slot.1 = scale_one(slot.1);
            }
        }
        self.normalize_slots();
    }

    #[inline]
    pub fn sub_scaled(&mut self, other: &Self, f: f64) {
        if other.total == 0 || f <= 0.0 {
            return;
        }
        self.total = self
            .total
            .saturating_sub((f * f64::from(other.total)) as u32);
        for &(ps, cnt) in &other.slots {
            if ps == 0 || cnt == 0 {
                continue;
            }
            for slot in &mut self.slots {
                if slot.0 == ps {
                    slot.1 = slot.1.saturating_sub((f * f64::from(cnt)) as u32);
                    break;
                }
            }
        }
        self.normalize_slots();
    }

    #[inline]
    pub fn split_proportional(&self, f: i64, n: i64) -> (Self, Self) {
        if self.total == 0 || n <= 0 {
            return (Self::new(), *self);
        }
        let scale_u32 = |val: u32| -> u32 {
            let v = i64::from(val);
            ((v.saturating_mul(f).saturating_add(n / 2)) / n).clamp(0, v) as u32
        };
        let mut lhs = Self {
            slots: [(0, 0); 3],
            total: scale_u32(self.total),
        };
        let mut rhs = Self {
            slots: [(0, 0); 3],
            total: self.total.saturating_sub(lhs.total),
        };
        for ((l_slot, r_slot), &(ps, cnt)) in lhs
            .slots
            .iter_mut()
            .zip(rhs.slots.iter_mut())
            .zip(self.slots.iter())
        {
            if ps != 0 && cnt != 0 {
                let lc = scale_u32(cnt);
                let rc = cnt.saturating_sub(lc);
                if lc > 0 {
                    *l_slot = (ps, lc);
                }
                if rc > 0 {
                    *r_slot = (ps, rc);
                }
            }
        }
        lhs.normalize_slots();
        rhs.normalize_slots();
        (lhs, rhs)
    }

    /// Resolves `(dominant_ps_id, dom_ps_fraction)` across combined `alt` + `ref` phase sets.
    ///
    /// When `PS:i` tags are present (`total > 0`), returns `(best_id, best_cnt / total)` with
    /// ties broken deterministically by smaller `ps_id`. When `HP:i` tags are present without
    /// `PS:i` (`total == 0 && total_hp_reads > 0`), returns `(0, 1.0)`. Unphased loci return `(0, 0.0)`.
    #[inline]
    pub fn resolve_dominant(&self, total_hp_reads: u32) -> (u32, f64) {
        if self.total == 0 {
            return if total_hp_reads > 0 {
                (0, 1.0)
            } else {
                (0, 0.0)
            };
        }
        let mut best_id = 0u32;
        let mut best_cnt = 0u32;
        for &(ps, cnt) in &self.slots {
            if ps != 0 && (cnt > best_cnt || (cnt == best_cnt && (best_id == 0 || ps < best_id))) {
                best_id = ps;
                best_cnt = cnt;
            }
        }
        if best_id == 0 {
            (0, 0.0)
        } else {
            (
                best_id,
                (f64::from(best_cnt) / f64::from(self.total)).clamp(0.0, 1.0),
            )
        }
    }
}

#[derive(Debug, Clone)]
pub struct Variation {
    /// Variant count.
    pub cnt: i32,
    /// Forward strand count.
    pub fwd: i32,
    /// Reverse strand count.
    pub rev: i32,
    /// Sum of variant positions in read (not yet a mean).
    pub pmean: f64,
    /// Sum of base qualities (not yet a mean).
    pub qmean: f64,
    /// Sum of mapping qualities (not yet a mean).
    pub mqmean: f64,
    /// Sum of number-of-mismatches (not yet a mean).
    pub nm: f64,
    /// Number of high-quality reads with this variant.
    pub hicnt: i32,
    /// Number of low-quality reads with this variant.
    pub locnt: i32,
    /// True when variant found in at least 2 different read positions.
    pub pstd: bool,
    /// True when variant read with at least 2 different base qualities.
    pub qstd: bool,
    /// Position in read for previous instance (used to detect pstd).
    pub pp: i32,
    /// Base quality for previous instance (used to detect qstd).
    pub pq: f64,
    /// Adjusted count for indels due to local realignment.
    pub extracnt: i32,
    /// True when a symbolic `<dupN>` variation key is already anchored at `bp - 1`
    /// (`realignlgins` or shifted `sv.rs` under `CompatProfile::canonical_sv_vcf_anchoring`).
    pub pre_anchored_dup: bool,
    /// True when an SV or realigned overhang indel allele was explicitly planted by
    /// `sv` or `realign` on the current tile (preserving it across unowned `merge_planted`
    /// mate-window pileups while filtering incidental mate-window SNVs/indels).
    pub tile_planted: bool,
    /// True when a paired-somatic split-read `<INV>` candidate in `find_sv_paths` fell below
    /// `min_reads + 3` without discordant-pair, existing-anchor, or short-span reciprocal-clip
    /// backing (`Switch 60`, `CompatProfile::sv_filter_weak_unpaired_split_inv`).
    pub(crate) weak_unpaired_split_inv: bool,
    /// True when a paired-somatic long-span (`> 3 * eff_max_rl`) split-only `<INV>` candidate in
    /// `find_sv_paths` lacked discordant-pair and reciprocal opposite-breakpoint soft-clip backing
    /// (`Switch 62`, `CompatProfile::sv_filter_long_unpaired_split_inv`); never cleared by read count.
    pub(crate) long_unpaired_split_inv: bool,
    /// True while read-position exact integer accumulators (`p_exact_cnt`, `p_sum_int`, `p_sq_int`) remain valid.
    pub(crate) p_int_exact: bool,
    /// True while base-quality exact integer accumulators (`q_exact_cnt`, `q_sum_int`, `q_sq_int`) remain valid.
    pub(crate) q_int_exact: bool,
    /// Count of overlapping FR reverse-mate observations under -u agreeing with this allele.
    pub overlap_agreed_pairs: u32,
    /// Count of `F1R2` (forward R1 / reverse R2) read-pair observations supporting this allele.
    pub f1r2: u32,
    /// Count of `F2R1` (reverse R1 / forward R2) read-pair observations supporting this allele.
    pub f2r1: u32,
    /// Count of double-strand-confirmed duplex consensus (`aD >= 1 && bD >= 1`) observations.
    pub duplex_cnt: u32,
    /// Exact integer observation count for `p_sum_int` / `p_sq_int` (`Issue #230`, `Switch 48`).
    pub(crate) p_exact_cnt: u32,
    /// Exact integer observation count for `q_sum_int` / `q_sq_int` (`Issue #230`, `Switch 48`).
    pub(crate) q_exact_cnt: u32,
    /// Exact integer sum of read positions ($\sum p_i$) while `p_int_exact` holds (`Issue #230`).
    pub(crate) p_sum_int: u64,
    /// Exact integer sum of squared read positions ($\sum p_i^2$) stored as `(lo, hi)` `u64` words
    /// so `align_of::<Variation>() == 8` is preserved (`Issue #230`).
    pub(crate) p_sq_int: [u64; 2],
    /// Exact integer sum of base qualities ($\sum q_i$) while `q_int_exact` holds (`Issue #230`).
    pub(crate) q_sum_int: u64,
    /// Exact integer sum of squared base qualities ($\sum q_i^2$) while `q_int_exact` holds (`Issue #230`).
    pub(crate) q_sq_int: u64,
    /// Welford sum of squared read-position deviations ($\sum (p_i - \bar{p})^2$) for `Switch 48`.
    pub p_m2: f64,
    /// Welford sum of squared base-quality deviations ($\sum (q_i - \bar{q})^2$) for `Switch 48`.
    pub q_m2: f64,
    /// Phased `HP:i:1` read count supporting this variation (`--preset hifi|ont`).
    pub hp1: u32,
    /// Phased `HP:i:2` read count supporting this variation (`--preset hifi|ont`).
    pub hp2: u32,
    /// Order-independent `PS:i` phase-set counts supporting this variation (`--preset hifi|ont`).
    pub ps: PhaseSetCounts,
    /// Exact integer sum of `u8` (`0..=255`) 5mC+5hmC cis-CpG probabilities (`±200 bp`) for `--methylation`.
    pub meth_prob_sum: u64,
    /// Exact integer count of cis-CpG observations (`±200 bp`) accumulated into `meth_prob_sum`.
    pub meth_cnt: u64,
}

/// Unified snapshot of one exact-moment channel (read-position `P` or base-quality `Q`)
/// used to share invariant checks, eager `M_2` hydration, and push/pop/combine/remove logic
/// across both channels without widening `Variation`.
#[derive(Debug, Clone, Copy)]
pub(crate) struct ExactChannel {
    pub(crate) exact: bool,
    pub(crate) exact_cnt: u32,
    pub(crate) sum: u64,
    pub(crate) sq: u128,
    pub(crate) m2: f64,
    pub(crate) mean_sum: f64,
}

impl ExactChannel {
    #[inline]
    pub(crate) fn is_empty(self, cnt: i32) -> bool {
        self.exact
            && cnt == 0
            && self.exact_cnt == 0
            && self.sum == 0
            && self.sq == 0
            && self.mean_sum == 0.0
    }

    #[inline]
    pub(crate) fn is_valid(self, cnt: i32) -> bool {
        self.exact
            && cnt > 0
            && u32::try_from(cnt).ok() == Some(self.exact_cnt)
            && Variation::exact_sum_in_sync(self.sum, self.mean_sum)
    }

    #[inline]
    pub(crate) fn hydrated_m2(self, cnt: i32) -> f64 {
        if self.is_valid(cnt) {
            Variation::exact_m2_f64(cnt, self.sum, self.sq)
        } else {
            self.m2
        }
    }

    #[inline]
    fn sample_sd(self, cnt: i32) -> f64 {
        if cnt > 1 && self.is_valid(cnt) {
            let n = cnt as u64;
            if let (Some(num), Some(denom)) = (
                Variation::exact_m2_num_u128(cnt, self.sum, self.sq),
                u128::from(n).checked_mul(u128::from(n - 1)),
            ) {
                let sd = ((num as f64) / (denom as f64)).sqrt();
                return if sd.is_finite() { sd } else { 0.0 };
            }
        }
        Variation::sample_sd_from_m2(self.m2, cnt)
    }

    #[inline]
    fn push(&mut self, cnt: i32, val: f64, max_val: u64, max_sq: u128) {
        let prev_cnt = cnt - 1;
        let prior_exact = if prev_cnt == 0 {
            self.is_empty(0)
        } else {
            self.is_valid(prev_cnt)
        };
        let new_mean = self.mean_sum + val;
        if prior_exact && cnt < i32::MAX {
            if let Some(v_u64) = Variation::exact_nonneg_int(val, max_val) {
                let v_u128 = u128::from(v_u64);
                if let (Some(next_sum), Some(next_sq)) = (
                    self.sum.checked_add(v_u64),
                    self.sq
                        .checked_add(v_u128 * v_u128)
                        .filter(|&s| s <= max_sq),
                ) {
                    if let Some(next_m2) = Variation::exact_m2_checked(cnt, next_sum, next_sq) {
                        self.sum = next_sum;
                        self.sq = next_sq;
                        self.exact_cnt = cnt as u32;
                        // Keep `m2` eagerly updated on exact pushes so a subsequent `> 2^53`
                        // float-sum sync loss preserves exact pre-drift `M_2` instead of `0.0`.
                        self.m2 = next_m2;
                        self.mean_sum = new_mean;
                        return;
                    }
                }
            }
        }
        if prior_exact {
            self.m2 = Variation::exact_m2_f64(prev_cnt, self.sum, self.sq);
        }
        self.exact = false;
        if cnt > 1 {
            let n = f64::from(cnt);
            let prev_n = n - 1.0;
            let delta = (val - (self.mean_sum / prev_n)) * (val - (new_mean / n));
            if delta > 0.0 && delta.is_finite() {
                self.m2 += delta;
            }
        } else {
            self.m2 = 0.0;
        }
        self.mean_sum = new_mean;
    }

    #[inline]
    fn pop(&mut self, cnt: i32, old_cnt: i32, val: f64, max_val: u64) {
        let old_mean = self.mean_sum;
        let new_mean = old_mean - val;
        let prior_exact = old_cnt > 0 && old_cnt - 1 == cnt && self.is_valid(old_cnt);
        if prior_exact {
            if let Some(v_u64) = Variation::exact_nonneg_int(val, max_val) {
                let v_u128 = u128::from(v_u64);
                if let (Some(next_sum), Some(next_sq)) = (
                    self.sum.checked_sub(v_u64),
                    self.sq.checked_sub(v_u128 * v_u128),
                ) {
                    if let Some(next_m2) = Variation::exact_m2_checked(cnt, next_sum, next_sq) {
                        self.sum = next_sum;
                        self.sq = next_sq;
                        self.exact_cnt = cnt as u32;
                        self.m2 = next_m2;
                        self.mean_sum = new_mean;
                        return;
                    }
                }
            }
        }
        if prior_exact {
            self.m2 = Variation::exact_m2_f64(old_cnt, self.sum, self.sq);
        }
        self.exact = false;
        if cnt > 1 && old_cnt > 2 {
            let n_old = f64::from(old_cnt);
            let n_new = f64::from(cnt);
            let delta = (val - (old_mean / n_old)) * (val - (new_mean / n_new));
            if delta.is_finite() {
                self.m2 = (self.m2 - delta).max(0.0);
            }
            if !self.m2.is_finite() {
                self.m2 = 0.0;
            }
        } else {
            self.m2 = 0.0;
        }
        self.mean_sum = new_mean;
    }
}

impl Variation {
    /// Maximum integer read-position value tracked in exact `u128` moments (`p_sq_int`):
    /// `u32::MAX^2 < 2^64`, so `i32::MAX * u32::MAX^2 < 2^95 << u128::MAX` and
    /// `i32::MAX * u32::MAX < 2^63 < u64::MAX`, guaranteeing zero overflow across all ONT-UL reads.
    pub(crate) const MAX_EXACT_POS_INT: u64 = u32::MAX as u64;
    /// Maximum integer base-quality value tracked in exact `u64` moments (`q_sq_int`):
    /// covers all Phred scales (`0..=255`) with headroom while guaranteeing
    /// `i32::MAX * 1024^2 = 2.25e15 << u64::MAX` (`1.84e19`), fitting `q_sq_int` in a single `u64`.
    pub(crate) const MAX_EXACT_QUAL_INT: u64 = 1024;
    /// Synchronization tolerance between exact integer sums (`p_sum_int` / `q_sum_int`) and
    /// running floating-point sums (`pmean` / `qmean`), catching uninvalidated external mutations
    /// or `> 2^53` IEEE-754 integer precision drift.
    pub(crate) const EXACT_SUM_SYNC_EPS: f64 = 1e-6;

    /// Create a new zeroed Variation.
    pub fn new() -> Self {
        Self {
            cnt: 0,
            fwd: 0,
            rev: 0,
            pmean: 0.0,
            qmean: 0.0,
            mqmean: 0.0,
            nm: 0.0,
            hicnt: 0,
            locnt: 0,
            pstd: false,
            qstd: false,
            pp: 0,
            pq: 0.0,
            extracnt: 0,
            pre_anchored_dup: false,
            tile_planted: false,
            weak_unpaired_split_inv: false,
            long_unpaired_split_inv: false,
            p_int_exact: true,
            q_int_exact: true,
            overlap_agreed_pairs: 0,
            f1r2: 0,
            f2r1: 0,
            duplex_cnt: 0,
            p_exact_cnt: 0,
            q_exact_cnt: 0,
            p_sum_int: 0,
            p_sq_int: [0, 0],
            q_sum_int: 0,
            q_sq_int: 0,
            p_m2: 0.0,
            q_m2: 0.0,
            hp1: 0,
            hp2: 0,
            ps: PhaseSetCounts::new(),
            meth_prob_sum: 0,
            meth_cnt: 0,
        }
    }

    /// Reconstruct `u128` $\sum p_i^2$ from 8-byte-aligned `(lo, hi)` `u64` words.
    #[inline]
    pub(crate) const fn p_sq_u128(&self) -> u128 {
        let [lo, hi] = self.p_sq_int;
        (lo as u128) | ((hi as u128) << 64)
    }

    /// Store `u128` $\sum p_i^2$ into 8-byte-aligned `(lo, hi)` `u64` words.
    #[inline]
    pub(crate) fn set_p_sq_u128(&mut self, v: u128) {
        self.p_sq_int = [v as u64, (v >> 64) as u64];
    }

    #[inline]
    pub(crate) const fn p_channel(&self) -> ExactChannel {
        ExactChannel {
            exact: self.p_int_exact,
            exact_cnt: self.p_exact_cnt,
            sum: self.p_sum_int,
            sq: self.p_sq_u128(),
            m2: self.p_m2,
            mean_sum: self.pmean,
        }
    }

    #[inline]
    pub(crate) fn set_p_channel(&mut self, ch: ExactChannel) {
        self.p_int_exact = ch.exact;
        self.p_exact_cnt = ch.exact_cnt;
        self.p_sum_int = ch.sum;
        self.set_p_sq_u128(ch.sq);
        self.p_m2 = ch.m2;
        self.pmean = ch.mean_sum;
    }

    #[inline]
    pub(crate) const fn q_channel(&self) -> ExactChannel {
        ExactChannel {
            exact: self.q_int_exact,
            exact_cnt: self.q_exact_cnt,
            sum: self.q_sum_int,
            sq: self.q_sq_int as u128,
            m2: self.q_m2,
            mean_sum: self.qmean,
        }
    }

    #[inline]
    pub(crate) fn set_q_channel(&mut self, ch: ExactChannel) {
        self.q_int_exact = ch.exact;
        self.q_exact_cnt = ch.exact_cnt;
        self.q_sum_int = ch.sum;
        self.q_sq_int = ch.sq as u64;
        self.q_m2 = ch.m2;
        self.qmean = ch.mean_sum;
    }

    /// Convert `x` to an exact integer in `0..=max_val` iff `x` is finite, non-negative,
    /// strictly below `2^64` (preventing `x as u64` saturation at `2^64`), has zero fractional
    /// part, and satisfies `v <= max_val`.
    #[inline]
    pub(crate) fn exact_nonneg_int(x: f64, max_val: u64) -> Option<u64> {
        if x.is_finite() && x >= 0.0 && x < (u64::MAX as f64) && x.fract() == 0.0 {
            let v = x as u64;
            (v <= max_val).then_some(v)
        } else {
            None
        }
    }

    /// True iff exact integer `sum` matches floating-point running sum `running_mean_sum`
    /// within [`Self::EXACT_SUM_SYNC_EPS`].
    #[inline]
    pub(crate) fn exact_sum_in_sync(sum: u64, running_mean_sum: f64) -> bool {
        (sum as f64 - running_mean_sum).abs() <= Self::EXACT_SUM_SYNC_EPS
    }

    /// True iff read-position exact integer accumulators represent a clean empty (`cnt == 0`) state.
    #[cfg(test)]
    #[inline]
    pub(crate) fn is_p_exact_empty(&self) -> bool {
        self.p_channel().is_empty(self.cnt)
    }

    /// True iff base-quality exact integer accumulators represent a clean empty (`cnt == 0`) state.
    #[cfg(test)]
    #[inline]
    pub(crate) fn is_q_exact_empty(&self) -> bool {
        self.q_channel().is_empty(self.cnt)
    }

    /// Self-guard verifying that `p_sum_int` / `p_sq_int` are synchronized with `(cnt, pmean)`.
    #[inline]
    pub(crate) fn is_p_exact_valid(&self) -> bool {
        self.p_channel().is_valid(self.cnt)
    }

    /// Self-guard verifying that `q_sum_int` / `q_sq_int` are synchronized with `(cnt, qmean)`.
    #[inline]
    pub(crate) fn is_q_exact_valid(&self) -> bool {
        self.q_channel().is_valid(self.cnt)
    }

    /// Exact numerator $N \sum x_i^2 - (\sum x_i)^2$ in `u128` when `cnt > 1` and Cauchy-Schwarz holds.
    #[inline]
    pub(crate) fn exact_m2_num_u128(cnt: i32, sum: u64, sq: u128) -> Option<u128> {
        if cnt <= 1 {
            return None;
        }
        let n = u128::from(cnt as u64);
        let sum128 = u128::from(sum);
        n.checked_mul(sq)?.checked_sub(sum128.checked_mul(sum128)?)
    }

    /// Validate `(cnt, sum, sq)` invariants and compute exact `M_2` in a single pass
    /// (`0.0` when `cnt in {0, 1}` and identity holds; `(num as f64) / cnt` when `cnt > 1`
    /// and Cauchy-Schwarz holds without `u128` overflow).
    #[inline]
    pub(crate) fn exact_m2_checked(cnt: i32, sum: u64, sq: u128) -> Option<f64> {
        if cnt < 0 {
            return None;
        }
        if cnt == 0 {
            (sum == 0 && sq == 0).then_some(0.0)
        } else if cnt == 1 {
            let s128 = u128::from(sum);
            (s128.checked_mul(s128) == Some(sq)).then_some(0.0)
        } else {
            Self::exact_m2_num_u128(cnt, sum, sq).map(|num| (num as f64) / f64::from(cnt))
        }
    }

    /// Exact $M_2 = (N \sum x_i^2 - (\sum x_i)^2) / N$ in `f64` (`0.0` when `cnt <= 1`).
    #[inline]
    pub(crate) fn exact_m2_f64(cnt: i32, sum: u64, sq: u128) -> f64 {
        if cnt <= 1 {
            0.0
        } else {
            Self::exact_m2_num_u128(cnt, sum, sq).map_or(0.0, |num| (num as f64) / f64::from(cnt))
        }
    }

    /// Materialize any valid exact integer moments into `(p_m2, q_m2)` and mark
    /// `(p_int_exact, q_int_exact) = (false, false)` before fractional scaling or clamping.
    #[inline]
    pub(crate) fn invalidate_exact_moments(&mut self) {
        self.p_m2 = self.p_channel().hydrated_m2(self.cnt);
        self.q_m2 = self.q_channel().hydrated_m2(self.cnt);
        self.p_int_exact = false;
        self.q_int_exact = false;
    }

    /// Sample standard deviation $\sqrt{M_2 / (N - 1)}$ from floating-point Welford/Chan `M_2`.
    #[inline]
    pub(crate) fn sample_sd_from_m2(m2: f64, cnt: i32) -> f64 {
        if cnt <= 1 || !m2.is_finite() || m2 <= 0.0 {
            0.0
        } else {
            let sd = (m2 / f64::from(cnt - 1)).max(0.0).sqrt();
            if sd.is_finite() {
                sd
            } else {
                0.0
            }
        }
    }

    /// Order-independent sample standard deviation of read positions (`Switch 48` `PSTD`),
    /// using single-division `u128` exact moments when valid and falling back to `p_m2`.
    #[inline]
    pub(crate) fn sample_pstd_sd(&self) -> f64 {
        self.p_channel().sample_sd(self.cnt)
    }

    /// Order-independent sample standard deviation of base qualities (`Switch 48` `QSTD`),
    /// using single-division `u128` exact moments when valid and falling back to `q_m2`.
    #[inline]
    pub(crate) fn sample_qstd_sd(&self) -> f64 {
        self.q_channel().sample_sd(self.cnt)
    }

    /// Accumulate one `(pos, qual)` observation into running sums `(pmean, qmean)`, exact
    /// commutative integer moments, and Welford sum-of-squares `(p_m2, q_m2)` **after**
    /// `self.cnt` has already been incremented by `1` (replaces direct `self.pmean += pos;
    /// self.qmean += qual;` at variation sites).
    #[inline]
    pub(crate) fn push_pos_qual(&mut self, pos: f64, qual: f64) {
        if self.cnt <= 0 {
            self.p_int_exact = false;
            self.q_int_exact = false;
            self.p_m2 = 0.0;
            self.q_m2 = 0.0;
            self.pmean += pos;
            self.qmean += qual;
            return;
        }
        let mut p_ch = self.p_channel();
        p_ch.push(self.cnt, pos, Self::MAX_EXACT_POS_INT, u128::MAX);
        self.set_p_channel(p_ch);

        let mut q_ch = self.q_channel();
        q_ch.push(
            self.cnt,
            qual,
            Self::MAX_EXACT_QUAL_INT,
            u128::from(u64::MAX),
        );
        self.set_q_channel(q_ch);
    }

    /// Remove one `(pos, qual)` observation from running sums `(pmean, qmean)`, exact integer
    /// moments, and Welford sum-of-squares `(p_m2, q_m2)` **after** `self.cnt` has already been
    /// decremented from `old_cnt` by `1` (exact inverse of [`Self::push_pos_qual`]).
    #[inline]
    fn pop_pos_qual(&mut self, pos: f64, qual: f64, old_cnt: i32) {
        if self.cnt <= 0 {
            let new_pmean = self.pmean - pos;
            let new_qmean = self.qmean - qual;
            self.p_sum_int = 0;
            self.p_sq_int = [0, 0];
            self.p_exact_cnt = 0;
            self.p_m2 = 0.0;
            self.p_int_exact = self.cnt == 0 && new_pmean == 0.0;
            self.q_sum_int = 0;
            self.q_sq_int = 0;
            self.q_exact_cnt = 0;
            self.q_m2 = 0.0;
            self.q_int_exact = self.cnt == 0 && new_qmean == 0.0;
            self.pmean = new_pmean;
            self.qmean = new_qmean;
            return;
        }

        let mut p_ch = self.p_channel();
        p_ch.pop(self.cnt, old_cnt, pos, Self::MAX_EXACT_POS_INT);
        self.set_p_channel(p_ch);

        let mut q_ch = self.q_channel();
        q_ch.pop(self.cnt, old_cnt, qual, Self::MAX_EXACT_QUAL_INT);
        self.set_q_channel(q_ch);
    }

    /// Increment direction counter.
    /// `is_reverse`: true → increment reverse, false → increment forward.
    /// Ports `Variation.incDir(boolean)`.
    pub fn inc_dir(&mut self, is_reverse: bool) {
        if is_reverse {
            self.rev = self.rev.saturating_add(1);
        } else {
            self.fwd = self.fwd.saturating_add(1);
        }
    }

    /// Decrement direction counter.
    /// Ports `Variation.decDir(boolean)`.
    pub fn dec_dir(&mut self, is_reverse: bool) {
        if is_reverse {
            self.rev = self.rev.saturating_sub(1);
        } else {
            self.fwd = self.fwd.saturating_sub(1);
        }
    }

    /// Get direction counter.
    /// Ports `Variation.getDir(boolean)`.
    pub fn get_dir(&self, is_reverse: bool) -> i32 {
        if is_reverse {
            self.rev
        } else {
            self.fwd
        }
    }

    /// Add counts to direction counters.
    /// Ports `Variation.addDir(boolean, int)`.
    pub fn add_dir(&mut self, is_reverse: bool, val: i32) {
        if is_reverse {
            self.rev = self.rev.saturating_add(val);
        } else {
            self.fwd = self.fwd.saturating_add(val);
        }
    }

    /// Subtract counts from direction counters.
    /// Ports `Variation.subDir(boolean, int)`.
    pub fn sub_dir(&mut self, is_reverse: bool, val: i32) {
        if is_reverse {
            self.rev = self.rev.saturating_sub(val);
        } else {
            self.fwd = self.fwd.saturating_sub(val);
        }
    }

    /// Add a read's contribution to this variation.
    /// Ports `CigarParser.addCnt` (lines 1407-1424).
    pub fn add_cnt(
        &mut self,
        is_reverse: bool,
        read_pos: i32,
        base_qual: f64,
        map_qual: i32,
        nm: f64,
        goodq: f64,
    ) {
        self.cnt = self.cnt.saturating_add(1);
        self.inc_dir(is_reverse);
        self.push_pos_qual(f64::from(read_pos), base_qual);
        self.mqmean += f64::from(map_qual);
        self.nm += nm;
        if base_qual >= goodq {
            self.hicnt = self.hicnt.saturating_add(1);
        } else {
            self.locnt = self.locnt.saturating_add(1);
        }
    }

    /// Subtract a read's contribution from this variation.
    /// Ports `CigarParser.subCnt` (lines 1378-1396).
    pub fn sub_cnt(
        &mut self,
        is_reverse: bool,
        read_pos: i32,
        base_qual: f64,
        map_qual: i32,
        nm: f64,
        goodq: f64,
    ) {
        let old_cnt = self.cnt;
        self.cnt = self.cnt.saturating_sub(1);
        self.dec_dir(is_reverse);
        self.pop_pos_qual(f64::from(read_pos), base_qual, old_cnt);
        self.mqmean -= f64::from(map_qual);
        self.nm -= nm;
        if base_qual >= goodq {
            self.hicnt = self.hicnt.saturating_sub(1);
        } else {
            self.locnt = self.locnt.saturating_sub(1);
        }
    }

    /// Reset accumulated count (`cnt = 0`), and when `clear_aux` is true
    /// (`CompatProfile::reconcile_strand_and_hq_sums`, `AstraZeneca-NGS/VarDictJava#316`,
    /// `clintval/vartovcf#120`, `clintval/vartovcf#142`), also clear all 15 auxiliary
    /// strand/quality/sum/orientation/Welford accumulators (`fwd`, `rev`, `hicnt`, `locnt`,
    /// `extracnt`, `pmean`, `qmean`, `mqmean`, `nm`, `overlap_agreed_pairs`, `f1r2`, `f2r1`,
    /// `duplex_cnt`, `p_m2`, `q_m2`).
    #[inline]
    pub fn reset_counts_compat(&mut self, clear_aux: bool) {
        self.cnt = 0;
        self.weak_unpaired_split_inv = false;
        self.long_unpaired_split_inv = false;
        if clear_aux {
            self.fwd = 0;
            self.rev = 0;
            self.hicnt = 0;
            self.locnt = 0;
            self.extracnt = 0;
            self.pmean = 0.0;
            self.qmean = 0.0;
            self.mqmean = 0.0;
            self.nm = 0.0;
            self.overlap_agreed_pairs = 0;
            self.f1r2 = 0;
            self.f2r1 = 0;
            self.duplex_cnt = 0;
            self.p_m2 = 0.0;
            self.q_m2 = 0.0;
            self.p_exact_cnt = 0;
            self.q_exact_cnt = 0;
            self.p_sum_int = 0;
            self.p_sq_int = [0, 0];
            self.q_sum_int = 0;
            self.q_sq_int = 0;
            self.p_int_exact = true;
            self.q_int_exact = true;
            self.hp1 = 0;
            self.hp2 = 0;
            self.ps = PhaseSetCounts::new();
            self.meth_prob_sum = 0;
            self.meth_cnt = 0;
        } else {
            self.p_int_exact = false;
            self.q_int_exact = false;
        }
    }
}

impl Default for Variation {
    fn default() -> Self {
        Self::new()
    }
}

/// Soft-clip data structure. Extends `Variation` with per-position base counts
/// and SV-related fields.
///
/// Ports `variations/Sclip.java`.
#[derive(Debug, Clone)]
pub struct Sclip {
    /// Base variation data (inherited from Variation).
    pub variation: Variation,

    /// Position → (base → count) for high-quality bases in the soft-clipped region.
    /// Uses `BTreeMap` to match Java's `TreeMap` ordering.
    pub nt: BTreeMap<i32, BTreeMap<u8, i32>>,

    /// Position → (base → Variation) for base variations in the soft-clipped region.
    pub seq: BTreeMap<i32, BTreeMap<u8, Variation>>,

    /// Consensus sequence in soft-clipped reads.
    pub sequence: Option<Vec<u8>>,

    /// Whether this sclip has been consumed/used.
    pub used: bool,

    // -- SV fields --
    /// SV: start position.
    pub start: i32,
    /// SV: end position.
    pub end: i32,
    /// SV: mate start.
    pub mstart: i32,
    /// SV: mate end.
    pub mend: i32,
    /// SV: mate length.
    pub mlen: i32,
    /// SV: discordant count.
    pub disc: i32,
    /// SV: soft-clip position.
    pub softp: i32,
    /// SV: softclip positions → counts (insertion-ordered).
    pub soft: IndexMap<i32, i32>,
    /// SV: list of mate records.
    pub mates: Vec<Mate>,
}

impl Sclip {
    /// Create a new Sclip with default fields.
    pub fn new() -> Self {
        Self {
            variation: Variation::new(),
            nt: BTreeMap::new(),
            seq: BTreeMap::new(),
            sequence: None,
            used: false,
            start: 0,
            end: 0,
            mstart: 0,
            mend: 0,
            mlen: 0,
            disc: 0,
            softp: 0,
            soft: IndexMap::new(),
            mates: Vec::new(),
        }
    }
}

impl Default for Sclip {
    fn default() -> Self {
        Self::new()
    }
}

/// SV mate data structure.
///
/// Ports `variations/Mate.java`.
#[derive(Debug, Clone)]
pub struct Mate {
    /// Mate start position.
    pub mate_start: i32,
    /// Mate end position.
    pub mate_end: i32,
    /// Mate length.
    pub mate_len: i32,
    /// Read start position.
    pub start: i32,
    /// Read end position.
    pub end: i32,
    /// Mean read position.
    pub pmean: f64,
    /// Mean base quality.
    pub qmean: f64,
    /// Mean mapping quality.
    pub mqmean: f64,
    /// Number of mismatches.
    pub nm: f64,
}

impl Mate {
    /// Create a new zeroed Mate.
    pub fn new() -> Self {
        Self {
            mate_start: 0,
            mate_end: 0,
            mate_len: 0,
            start: 0,
            end: 0,
            pmean: 0.0,
            qmean: 0.0,
            mqmean: 0.0,
            nm: 0.0,
        }
    }
}

impl Default for Mate {
    fn default() -> Self {
        Self::new()
    }
}

/// SV cluster data structure. Extends `Mate` with a count field.
///
/// Ports `variations/Cluster.java`.
#[derive(Debug, Clone, Default)]
pub struct Cluster {
    /// Mate data (inherited).
    pub mate: Mate,
    /// Count of mates in this cluster.
    pub cnt: i32,
}

impl Cluster {
    /// Create a new cluster with given fields.
    pub fn new(cnt: i32, mate: Mate) -> Self {
        Self { mate, cnt }
    }
}

/// Finalized output variant — separate from `Variation`.
/// Populated in Phase 3 (ToVarsBuilder).
///
/// Ports `variations/Variant.java`.
#[derive(Debug, Clone)]
pub struct Variant {
    /// Variant description string (`$n` — SNP letter, `+seq`, `-len`, etc.).
    pub description: String,
    /// Position coverage (`$cov`).
    pub pos_coverage: i32,
    /// Forward strand reads count.
    pub fwd: i32,
    /// Reverse strand reads count.
    pub rev: i32,
    /// Strand bias flag (0, 1, or 2).
    pub bias: String,
    /// Variant frequency.
    pub frequency: f64,
    /// Mean variant position in read.
    pub mean_position: f64,
    /// Found in ≥2 different positions.
    pub pstd: bool,
    /// Mean base quality.
    pub mean_quality: f64,
    /// Read with ≥2 different qualities.
    pub qstd: bool,
    /// Mean mapping quality.
    pub mean_mapping_quality: f64,
    /// Hi-quality/lo-quality reads ratio.
    pub hq_lq_ratio: f64,
    /// Variant frequency for HQ reads.
    pub hi_freq: f64,
    /// Adjusted AF for indels (realignment).
    pub extra_freq: f64,
    /// Bases to shift 3' for deletions.
    pub shift3: i32,
    /// Microsatellite instability (>1 = MSI).
    pub msi: f64,
    /// Microsatellite unit length in bp.
    pub msint: i32,
    /// Variant's own repeat-unit `(msi, msint)` before flanking-repeat `tmsi` overwrite
    /// (`Issue #232` Switch `#65` homopolymer noise model; `INFO/MSI` stays unchanged).
    pub own_msi: Option<(f64, i32)>,
    /// Average mismatches for reads with variant.
    pub nm: f64,
    /// Number of high-quality reads with variant.
    pub hicnt: i32,
    /// Position coverage by high-quality reads.
    pub hicov: i32,
    /// Preceding reference sequence.
    pub left_seq: String,
    /// Following reference sequence.
    pub right_seq: String,
    /// Start position.
    pub start_pos: i32,
    /// End position.
    pub end_pos: i32,
    /// Reference reverse strand coverage.
    pub ref_rev_cov: i32,
    /// Reference forward strand coverage.
    pub ref_fwd_cov: i32,
    /// Total position coverage.
    pub total_pos_cov: i32,
    /// Duplication rate.
    pub duprate: f64,
    /// Genotype description.
    pub genotype: Option<String>,
    /// Variant allele (for VCF).
    pub var_allele: String,
    /// Reference allele (for VCF).
    pub ref_allele: String,
    /// Variant type.
    pub var_type: String,
    /// Debug information.
    pub debug: String,
    /// CRISPR information.
    pub crispr: i32,
    /// SV information.
    pub sv: String,
    /// True for Java's "null record": a row printed via `SimpleOutputVariant(null, …)`
    /// whose fields keep the printer defaults — genotype "" (:22), bias "0;0" (:24),
    /// flank seqs "" (OutputVariant.java:22-23) — instead of the normal
    /// null→"0" / empty→"0" mapping (SimpleOutputVariant.java:64, :81-82).
    pub null_record: bool,
    /// Variant `F1R2` read-pair count (`FORMAT/F1R2` alt component).
    pub f1r2: i32,
    /// Variant `F2R1` read-pair count (`FORMAT/F2R1` alt component).
    pub f2r1: i32,
    /// Reference `F1R2` read-pair count (`FORMAT/F1R2` ref component).
    pub ref_f1r2: i32,
    /// Reference `F2R1` read-pair count (`FORMAT/F2R1` ref component).
    pub ref_f2r1: i32,
    /// Continuous sample standard deviation of variant read positions (`Switch 48`).
    pub pstd_sd: f64,
    /// Continuous sample standard deviation of variant base qualities (`Switch 48`).
    pub qstd_sd: f64,
    /// Count of double-strand-confirmed duplex consensus (`aD >= 1 && bD >= 1`) observations.
    pub duplex_cnt: u32,
    /// Phased ALT read count on haplotype 1 (`HP:i:1`, `INFO/HAP` first element).
    pub alt_hp1: i32,
    /// Phased ALT read count on haplotype 2 (`HP:i:2`, `INFO/HAP` second element).
    pub alt_hp2: i32,
    /// True wild-type REF read count on haplotype 1 (`HP:i:1`, excluding competing ALT alleles).
    pub ref_hp1: i32,
    /// True wild-type REF read count on haplotype 2 (`HP:i:2`, excluding competing ALT alleles).
    pub ref_hp2: i32,
    /// Dominant phase set identifier (`PS:i`, `INFO/HPS`; `0` when absent).
    pub hps: u32,
    /// Dominant phase set concordance fraction (`0.0..=1.0`, `>= 0.85` required for `HapBias` & `GT` Lock).
    pub dom_ps: f64,
    /// Exact integer sum of `u8` (`0..=255`) 5mC+5hmC cis-CpG probabilities (`±200 bp`) for ALT reads.
    pub alt_meth_sum: u64,
    /// Exact integer count of cis-CpG observations (`±200 bp`) for ALT reads.
    pub alt_meth_cnt: u64,
    /// Exact integer sum of `u8` (`0..=255`) 5mC+5hmC cis-CpG probabilities (`±200 bp`) for REF reads.
    pub ref_meth_sum: u64,
    /// Exact integer count of cis-CpG observations (`±200 bp`) for REF reads.
    pub ref_meth_cnt: u64,
    /// Internal reserved exemption hook for recurrent hotspot loci (default: `false`);
    /// when `true`, exempts the candidate from `FILTER=PolymerNoise`.
    pub is_hotspot: bool,
    /// Paired-somatic `Switch 60` (`CompatProfile::sv_filter_weak_unpaired_split_inv`) marker
    /// suppressing single-sample-only `StrongSomatic`/`StrongLOH` weak unpaired split-read `<INV>`s
    /// while preserving matched `Germline` calls (`#[doc(hidden)] pub` preserves external
    /// `Variant { ..Variant::default() }` struct-update initializers).
    #[doc(hidden)]
    pub weak_unpaired_split_inv: bool,
    /// Paired-somatic `Switch 62` (`CompatProfile::sv_filter_long_unpaired_split_inv`) marker
    /// suppressing solo `StrongSomatic`/`SampleSpecific`/`StrongLOH`/`Deletion` long-span
    /// unpaired split-only `<INV>`s at any read count while preserving matched `Germline` calls.
    #[doc(hidden)]
    pub long_unpaired_split_inv: bool,
    /// Pre-`Switch 25` refresh metadata populated only when `Switch 52`
    /// (`CompatProfile::complex_non_conflicting_ref_depth`) is active on Complex/MNV
    /// origin candidates (`None` = 8 bytes elsewhere; `#[doc(hidden)] pub` preserves
    /// downstream `Variant { ..Variant::default() }` struct-update initializers).
    #[doc(hidden)]
    pub complex_ref_meta: Option<Box<ComplexRefRefreshMeta>>,
    /// Per-platform `(VD, DP, alt_mq_sum, site_mq_sum)` counts populated only when
    /// `config.hybrid_active()` (`Switch #66`, `CompatProfile::hybrid_multi_platform`).
    #[doc(hidden)]
    pub plat_stats: Option<Box<crate::hybrid::PlatformCounts>>,
}

/// Maximum 5'/3' cyclic repeat ambiguity scan window (`4,096 bp`, `M-DOCUMENTED-MAGIC`)
/// pre-loaded into `Reference` before `Switch 52` span building so `Tiled == Untiled`
/// regardless of `Config::max_region_len`.
pub(crate) const MAX_REPEAT_AMBIG_SCAN_BP: usize = 4_096;

/// Canonical `Pos1` reference conflict geometry for `Switch 52`
/// (`CompatProfile::complex_non_conflicting_ref_depth`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub(crate) enum ComplexConflictSpan {
    /// `ref[0] != alt[0]` with `ref.len() > 1 || alt.len() > 1`: conflict span `[s..=e]`, anchor `s`.
    Span {
        s: i32,
        e: i32,
        single_ref_multi_alt: bool,
    },
    /// `ref[0] == alt[0]` 5'-anchored deletion (`ref.len() > 1 && alt.len() == 1`):
    /// deleted span `(s + 1)..=e`, anchor `s + 1`, cyclic repeat bounds `[ambig_lo ..= ambig_hi]`.
    FivePrimeDel {
        s: i32,
        e: i32,
        ambig_lo: i32,
        ambig_hi: i32,
    },
    /// `ref[0] == alt[0]` 5'-anchored insertion (`ref.len() == 1 && alt.len() > 1`, `s == e`):
    /// insertion junction `(s, s + 1)`, anchor `s`, cyclic repeat bounds `[ambig_lo ..= ambig_hi]`.
    FivePrimeIns {
        s: i32,
        ambig_lo: i32,
        ambig_hi: i32,
    },
    /// `ref[0] != alt[0]` 1-bp substitution (`ref.len() == 1 && alt.len() == 1`, `s == e`):
    /// conflict span `[s..=s]`, anchor `s`.
    SingleBase { s: i32 },
}

impl ComplexConflictSpan {
    /// Classify a post-`normalize_postprocess` `(start_pos, end_pos, ref_allele, var_allele)` tuple
    /// into its canonical `Pos1` conflict geometry (`None` for symbolic `<...>` or `ref == alt`),
    /// resolving 3' cyclic repeat ambiguity bounds `ambig_hi` against `ref_ctx` when available.
    #[inline]
    pub(crate) fn from_normalized_alleles_with_ref(
        s: i32,
        e: i32,
        ref_allele: &str,
        var_allele: &str,
        ref_ctx: Option<(&crate::reference::Reference, &str, i32)>,
    ) -> Option<Self> {
        let rb = ref_allele.as_bytes();
        let ab = var_allele.as_bytes();
        if s < 1
            || e < s
            || rb.is_empty()
            || ab.is_empty()
            || var_allele.starts_with('<')
            || var_allele == "."
            || rb == ab
        {
            return None;
        }
        let scan_cyclic_3p = |start_hi: i32, unit: &[u8]| -> i32 {
            if unit.is_empty() {
                return start_hi;
            }
            let Some((reference, chr, chr_len)) = ref_ctx else {
                return start_hi;
            };
            let mut hi = start_hi;
            for k in 0..MAX_REPEAT_AMBIG_SCAN_BP {
                let next_p = hi.saturating_add(1);
                if (chr_len > 0 && next_p > chr_len) || next_p <= hi {
                    break;
                }
                let Some(exp) = unit
                    .get(k % unit.len())
                    .and_then(|&b| normalize_fasta_anchor_byte(b))
                else {
                    break;
                };
                let got = u32::try_from(next_p)
                    .ok()
                    .and_then(|pu| reference.get_base(chr, pu))
                    .and_then(normalize_fasta_anchor_byte);
                if got == Some(exp) {
                    hi = next_p;
                } else {
                    break;
                }
            }
            hi
        };
        let scan_cyclic_5p = |start_lo: i32, unit: &[u8]| -> i32 {
            if unit.is_empty() {
                return start_lo;
            }
            let Some((reference, chr, _)) = ref_ctx else {
                return start_lo;
            };
            let ulen = unit.len();
            let mut lo = start_lo;
            for k in 0..MAX_REPEAT_AMBIG_SCAN_BP {
                if lo <= 1 {
                    break;
                }
                let idx = (ulen - 1) - (k % ulen);
                let Some(exp) = unit.get(idx).and_then(|&b| normalize_fasta_anchor_byte(b)) else {
                    break;
                };
                let got = u32::try_from(lo)
                    .ok()
                    .and_then(|pu| reference.get_base(chr, pu))
                    .and_then(normalize_fasta_anchor_byte);
                if got == Some(exp) {
                    lo -= 1;
                } else {
                    break;
                }
            }
            lo
        };
        if rb.first() != ab.first() {
            if rb.len() == 1 && ab.len() == 1 && s == e {
                Some(Self::SingleBase { s })
            } else {
                Some(Self::Span {
                    s,
                    e,
                    single_ref_multi_alt: rb.len() == 1 && ab.len() > 1 && s == e,
                })
            }
        } else if rb.len() > 1 && ab.len() == 1 {
            let eff_e = e.max(s.saturating_add(1));
            let del_unit = rb.get(1..).unwrap_or(&[]);
            let ambig_lo = scan_cyclic_5p(s, del_unit);
            let ambig_hi = scan_cyclic_3p(eff_e, del_unit);
            Some(Self::FivePrimeDel {
                s,
                e: eff_e,
                ambig_lo,
                ambig_hi,
            })
        } else if rb.len() == 1 && ab.len() > 1 {
            let ins_unit = ab.get(1..).unwrap_or(&[]);
            let ambig_lo = scan_cyclic_5p(s, ins_unit);
            let ambig_hi = scan_cyclic_3p(s, ins_unit);
            Some(Self::FivePrimeIns {
                s,
                ambig_lo,
                ambig_hi,
            })
        } else {
            Some(Self::Span {
                s,
                e,
                single_ref_multi_alt: false,
            })
        }
    }

    /// 1-based (`Pos1`) reference base where a wild-type `REF` read is anchored.
    #[inline]
    pub(crate) const fn anchor_pos(self) -> i32 {
        match self {
            Self::Span { s, .. } | Self::FivePrimeIns { s, .. } | Self::SingleBase { s } => s,
            Self::FivePrimeDel { s, .. } => s.saturating_add(1),
        }
    }

    /// Canonical VCF `POS` (`start_pos`) for cis-CpG (`±200 bp`) methylation lookup.
    #[inline]
    pub(crate) const fn canon_start(self) -> i32 {
        match self {
            Self::Span { s, .. }
            | Self::FivePrimeDel { s, .. }
            | Self::FivePrimeIns { s, .. }
            | Self::SingleBase { s } => s,
        }
    }

    /// Inclusive `(lo, hi)` `Pos1` span bounds used to size the BAM/CRAM query window.
    #[inline]
    pub(crate) const fn window_bounds(self) -> (i32, i32) {
        match self {
            Self::Span { s, e, .. } => (s, e),
            Self::FivePrimeDel {
                ambig_lo, ambig_hi, ..
            } => (ambig_lo, ambig_hi),
            Self::FivePrimeIns {
                s,
                ambig_lo,
                ambig_hi,
            } => {
                let min_hi = s.saturating_add(1);
                (ambig_lo, if ambig_hi > min_hi { ambig_hi } else { min_hi })
            }
            Self::SingleBase { s } => (s, s),
        }
    }

    /// True iff `self` and `other` represent the same canonical normalized allele geometry
    /// (`s`, `e`, and variant arm), independent of derived `ambig_lo` / `ambig_hi` repeat bounds.
    #[inline]
    pub(crate) const fn same_canonical_geometry(self, other: Self) -> bool {
        match (self, other) {
            (
                Self::Span {
                    s: s1,
                    e: e1,
                    single_ref_multi_alt: m1,
                },
                Self::Span {
                    s: s2,
                    e: e2,
                    single_ref_multi_alt: m2,
                },
            ) => s1 == s2 && e1 == e2 && m1 == m2,
            (Self::FivePrimeDel { s: s1, e: e1, .. }, Self::FivePrimeDel { s: s2, e: e2, .. }) => {
                s1 == s2 && e1 == e2
            }
            (Self::FivePrimeIns { s: s1, .. }, Self::FivePrimeIns { s: s2, .. }) => s1 == s2,
            (Self::SingleBase { s: s1 }, Self::SingleBase { s: s2 }) => s1 == s2,
            _ => false,
        }
    }
}

/// Co-accumulated `M_conflict` non-conflicting `REF` statistics across all 10 reference
/// accumulators (plus `hicnt` for `HICOV <= DP` reconciliation) under `Switch 52`.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub(crate) struct ComplexSpanRefStats {
    pub fwd: i32,
    pub rev: i32,
    pub f1r2: i32,
    pub f2r1: i32,
    pub hp1: i32,
    pub hp2: i32,
    pub ps: PhaseSetCounts,
    pub meth_sum: u64,
    pub meth_cnt: u64,
    pub hicnt: i32,
}

#[doc(hidden)]
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ComplexSpanRefEntry(
    pub(crate) ComplexConflictSpan,
    pub(crate) ComplexSpanRefStats,
);

/// Look up pre-evaluated `Switch 52` counterpart span `REF` stats in `entries`,
/// preferring exact repeat-bound equality and falling back to canonical allele geometry.
#[inline]
pub(crate) fn lookup_complex_span_ref_in_slice(
    entries: &[ComplexSpanRefEntry],
    span: ComplexConflictSpan,
) -> Option<&ComplexSpanRefStats> {
    entries
        .iter()
        .find_map(|ComplexSpanRefEntry(s, st)| (*s == span).then_some(st))
        .or_else(|| {
            entries.iter().find_map(|ComplexSpanRefEntry(s, st)| {
                s.same_canonical_geometry(span).then_some(st)
            })
        })
}

/// Pre-`Switch 25` metadata saved by `ToVarsBuilder` on `Switch 52` Complex/MNV candidates
/// (`#[doc(hidden)] pub` with `pub(crate)` fields so external `Variant { ..Variant::default() }`
/// struct-update syntax compiles without exposing internal accounting fields).
#[doc(hidden)]
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ComplexRefRefreshMeta {
    pub(crate) var_base_dp: i32,
    pub(crate) init_total_pos_cov: i32,
    pub(crate) init_frequency: f64,
    pub(crate) init_extra_freq: f64,
    pub(crate) raw_extracnt: i32,
    pub(crate) init_hicov: i32,
    pub(crate) hicov_ref_contrib: i32,
    pub(crate) alt_ps: PhaseSetCounts,
}

impl Variant {
    /// Parse symbolic `<INS>` `SVLEN` from `genotype` (`"{ref}/<INS{len}>"`) or `description`
    /// (`"+<ins{len}>"` / `"<ins{len}>"`), returning `None` when absent.
    #[inline]
    pub fn parse_symbolic_ins_svlen(genotype: Option<&str>, description: &str) -> Option<i32> {
        if let Some(gt) = genotype {
            let g2 = gt.rsplit_once('/').map_or(gt, |(_, r)| r);
            if let Some(rest) = g2
                .strip_prefix("<INS")
                .or_else(|| g2.strip_prefix("<ins"))
                .and_then(|r| r.strip_suffix('>'))
            {
                if !rest.is_empty() && rest.bytes().all(|b| b.is_ascii_digit()) {
                    if let Ok(len) = rest.parse::<i32>() {
                        return Some(len);
                    }
                }
            }
        }
        let d_trimmed = description.strip_prefix('+').unwrap_or(description);
        if let Some(rest) = d_trimmed
            .strip_prefix("<ins")
            .or_else(|| d_trimmed.strip_prefix("<INS"))
            .and_then(|r| r.strip_suffix('>'))
        {
            if !rest.is_empty() && rest.bytes().all(|b| b.is_ascii_digit()) {
                if let Ok(len) = rest.parse::<i32>() {
                    return Some(len);
                }
            }
        }
        None
    }

    /// Return the discriminant coordinate/length for symbolic `<...>` SV alleles:
    /// for `<INS>` (where `end_pos == start_pos` regardless of insertion size), returns
    /// `-svlen` when `<INS{svlen}>` is present so distinct-length `<INS>` alleles at the same
    /// anchor never collide with each other or with `end_pos`; otherwise returns `self.end_pos`.
    #[inline]
    pub fn symbolic_sv_discriminant(&self) -> i32 {
        if self.var_allele.eq_ignore_ascii_case("<INS>") {
            if let Some(svlen) =
                Self::parse_symbolic_ins_svlen(self.genotype.as_deref(), &self.description)
            {
                return svlen.saturating_neg();
            }
        }
        self.end_pos
    }

    /// Create a new Variant with default values.
    pub fn new() -> Self {
        let mut bias = String::with_capacity(4);
        bias.push('0');
        Self {
            description: String::new(),
            pos_coverage: 0,
            fwd: 0,
            rev: 0,
            bias,
            frequency: 0.0,
            mean_position: 0.0,
            pstd: false,
            mean_quality: 0.0,
            qstd: false,
            mean_mapping_quality: 0.0,
            hq_lq_ratio: 0.0,
            hi_freq: 0.0,
            extra_freq: 0.0,
            shift3: 0,
            msi: 0.0,
            msint: 0,
            own_msi: None,
            plat_stats: None,
            nm: 0.0,
            hicnt: 0,
            hicov: 0,
            left_seq: String::new(),
            right_seq: String::new(),
            start_pos: 0,
            end_pos: 0,
            ref_rev_cov: 0,
            ref_fwd_cov: 0,
            total_pos_cov: 0,
            duprate: 0.0,
            genotype: None,
            var_allele: String::new(),
            ref_allele: String::new(),
            var_type: String::new(),
            debug: String::new(),
            crispr: 0,
            sv: String::new(),
            null_record: false,
            f1r2: 0,
            f2r1: 0,
            ref_f1r2: 0,
            ref_f2r1: 0,
            pstd_sd: 0.0,
            qstd_sd: 0.0,
            duplex_cnt: 0,
            alt_hp1: 0,
            alt_hp2: 0,
            ref_hp1: 0,
            ref_hp2: 0,
            hps: 0,
            dom_ps: 0.0,
            alt_meth_sum: 0,
            alt_meth_cnt: 0,
            ref_meth_sum: 0,
            ref_meth_cnt: 0,
            is_hotspot: false,
            weak_unpaired_split_inv: false,
            long_unpaired_split_inv: false,
            complex_ref_meta: None,
        }
    }

    /// Create an internal empty `Variant` without pre-allocating `"0"` in `bias`
    /// for internal builders (`ToVarsBuilder`) that immediately overwrite `bias`.
    pub(crate) fn empty_internal() -> Self {
        Self {
            description: String::new(),
            pos_coverage: 0,
            fwd: 0,
            rev: 0,
            bias: String::new(),
            frequency: 0.0,
            mean_position: 0.0,
            pstd: false,
            mean_quality: 0.0,
            qstd: false,
            mean_mapping_quality: 0.0,
            hq_lq_ratio: 0.0,
            hi_freq: 0.0,
            extra_freq: 0.0,
            shift3: 0,
            msi: 0.0,
            msint: 0,
            own_msi: None,
            plat_stats: None,
            nm: 0.0,
            hicnt: 0,
            hicov: 0,
            left_seq: String::new(),
            right_seq: String::new(),
            start_pos: 0,
            end_pos: 0,
            ref_rev_cov: 0,
            ref_fwd_cov: 0,
            total_pos_cov: 0,
            duprate: 0.0,
            genotype: None,
            var_allele: String::new(),
            ref_allele: String::new(),
            var_type: String::new(),
            debug: String::new(),
            crispr: 0,
            sv: String::new(),
            null_record: false,
            f1r2: 0,
            f2r1: 0,
            ref_f1r2: 0,
            ref_f2r1: 0,
            pstd_sd: 0.0,
            qstd_sd: 0.0,
            duplex_cnt: 0,
            alt_hp1: 0,
            alt_hp2: 0,
            ref_hp1: 0,
            ref_hp2: 0,
            hps: 0,
            dom_ps: 0.0,
            alt_meth_sum: 0,
            alt_meth_cnt: 0,
            ref_meth_sum: 0,
            ref_meth_cnt: 0,
            is_hotspot: false,
            weak_unpaired_split_inv: false,
            long_unpaired_split_inv: false,
            complex_ref_meta: None,
        }
    }

    /// Approximate heap bytes owned by this `Variant`'s backing `String` buffers
    /// (excluding `size_of::<Self>()`, which container owners account via capacity).
    #[inline]
    pub(crate) fn approx_heap_bytes(&self) -> usize {
        self.description
            .capacity()
            .saturating_add(self.bias.capacity())
            .saturating_add(self.left_seq.capacity())
            .saturating_add(self.right_seq.capacity())
            .saturating_add(self.genotype.as_ref().map_or(0, String::capacity))
            .saturating_add(self.var_allele.capacity())
            .saturating_add(self.ref_allele.capacity())
            .saturating_add(self.var_type.capacity())
            .saturating_add(self.debug.capacity())
            .saturating_add(self.sv.capacity())
    }

    /// Per-read debug content string for -D output.
    /// Ports `Variant.debugVariantsContent` (Variant.java:268-282):
    /// `n:cnt:F-fwd:R-rev:freq:bias:meanPos:pstd:meanQual:qstd:hifreq:mapq:qratio`.
    /// Note mapq is printed via raw Java `Double.toString` semantics, not DecimalFormat.
    pub fn debug_variants_content(&self) -> String {
        self.debug_variants_content_compat(false)
    }

    /// Per-read debug content string for `-D` output parameterized by `exact_binary_half_even`.
    pub fn debug_variants_content_compat(&self, exact_binary_half_even: bool) -> String {
        use std::fmt::Write as _;
        let mapq = java_double_to_string(self.mean_mapping_quality);
        let mut out = String::with_capacity(96);
        let _ = write!(
            out,
            "{}:{}:F-{}:R-{}:{:.4}:{}:{:.1}:{}:{:.1}:{}:{:.4}:{}:{:.3}",
            self.description,
            i64::from(self.fwd) + i64::from(self.rev),
            self.fwd,
            self.rev,
            crate::types::round_half_even_compat(self.frequency, 4, exact_binary_half_even),
            self.bias,
            crate::types::round_half_even_compat(self.mean_position, 1, exact_binary_half_even),
            if self.pstd { "1" } else { "0" },
            crate::types::round_half_even_compat(self.mean_quality, 1, exact_binary_half_even),
            if self.qstd { "1" } else { "0" },
            crate::types::round_half_even_compat(self.hi_freq, 4, exact_binary_half_even),
            mapq,
            crate::types::round_half_even_compat(self.hq_lq_ratio, 3, exact_binary_half_even),
        );
        out
    }

    /// Check if this variant is noise.
    pub fn is_noise(&mut self, goodq: f64, lofreq: f64) -> bool {
        let qual = self.mean_quality;
        if ((qual < 4.5 || (qual < 12.0 && !self.qstd)) && self.pos_coverage <= 3)
            || (qual < goodq && self.frequency < 2.0 * lofreq && self.pos_coverage <= 1)
        {
            self.total_pos_cov = self.total_pos_cov.saturating_sub(self.pos_coverage);
            self.pos_coverage = 0;
            self.fwd = 0;
            self.rev = 0;
            self.f1r2 = 0;
            self.f2r1 = 0;
            self.duplex_cnt = 0;
            self.alt_hp1 = 0;
            self.alt_hp2 = 0;
            self.alt_meth_sum = 0;
            self.alt_meth_cnt = 0;
            self.frequency = 0.0;
            self.hi_freq = 0.0;
            true
        } else {
            false
        }
    }

    /// Adjust coordinates and alleles for a complex variant.
    pub fn adj_complex(&mut self) {
        if self.var_allele.starts_with('<') {
            return;
        }

        // Part 1: prefix trimming
        let mut n = 0usize;
        while self.ref_allele.len().saturating_sub(n) > 1
            && self.var_allele.len().saturating_sub(n) > 1
        {
            if self.ref_allele.as_bytes().get(n) == self.var_allele.as_bytes().get(n) {
                n += 1;
            } else {
                break;
            }
        }
        if n > 0 && self.ref_allele.is_char_boundary(n) && self.var_allele.is_char_boundary(n) {
            self.start_pos = self.start_pos.saturating_add(n as i32);
            if let Some(prefix) = self.ref_allele.get(..n) {
                self.left_seq.push_str(prefix);
            }
            let left_drain = n.min(self.left_seq.len());
            if self.left_seq.is_char_boundary(left_drain) {
                self.left_seq.drain(..left_drain);
            }
            self.ref_allele.drain(..n);
            self.var_allele.drain(..n);
        }

        // Part 2: suffix trimming
        let ref_len = self.ref_allele.len();
        let var_len = self.var_allele.len();
        let mut n = 1usize;
        while ref_len.saturating_sub(n) >= 1 && var_len.saturating_sub(n) >= 1 {
            if self.ref_allele.as_bytes().get(ref_len - n)
                == self.var_allele.as_bytes().get(var_len - n)
            {
                n += 1;
            } else {
                break;
            }
        }
        if n > 1 {
            let trim = n - 1;
            self.end_pos = self.end_pos.saturating_sub(trim as i32);
            let new_ref_len = ref_len.saturating_sub(trim);
            let new_var_len = var_len.saturating_sub(trim);
            if self.ref_allele.is_char_boundary(new_ref_len)
                && self.var_allele.is_char_boundary(new_var_len)
            {
                let right_keep = self.right_seq.len().saturating_sub(trim);
                if self.right_seq.is_char_boundary(right_keep) {
                    self.right_seq.truncate(right_keep);
                }
                if let Some(ref_cut) = self.ref_allele.get(new_ref_len..) {
                    self.right_seq.insert_str(0, ref_cut);
                }
                self.ref_allele.truncate(new_ref_len);
                self.var_allele.truncate(new_var_len);
            }
        }
    }

    /// Adjust coordinates and alleles for a complex variant, and when `refresh_var_type`
    /// is true (`CompatProfile::recompute_vartype_after_adj_complex`,
    /// `clintval/vartovcf#109`, `clintval/vartovcf#147`), refresh `self.var_type`
    /// from the trimmed alleles.
    #[inline]
    pub fn adj_complex_compat(&mut self, refresh_var_type: bool) {
        self.adj_complex();
        if refresh_var_type {
            let vt = self.var_type_cow();
            if self.var_type != vt.as_ref() {
                self.var_type.clear();
                self.var_type.push_str(&vt);
            }
        }
    }

    /// Compute `(start_pos, end_pos)` as produced by [`Self::adj_complex`] when
    /// `self.var_type == "Complex"` (or `(self.start_pos, self.end_pos)` otherwise)
    /// without mutating alleles or flanking sequences.
    pub(crate) fn post_adj_complex_bounds(&self) -> (i32, i32) {
        if self.var_type != "Complex" || self.var_allele.starts_with('<') {
            return (self.start_pos, self.end_pos);
        }
        let mut s = self.start_pos;
        let mut e = self.end_pos;
        let ref_bytes = self.ref_allele.as_bytes();
        let var_bytes = self.var_allele.as_bytes();

        let mut n_pre = 0usize;
        while ref_bytes.len().saturating_sub(n_pre) > 1
            && var_bytes.len().saturating_sub(n_pre) > 1
            && ref_bytes.get(n_pre) == var_bytes.get(n_pre)
        {
            n_pre += 1;
        }
        let (r_rem, v_rem, r_off, v_off) = if n_pre > 0
            && self.ref_allele.is_char_boundary(n_pre)
            && self.var_allele.is_char_boundary(n_pre)
        {
            s = s.saturating_add(n_pre.min(i32::MAX as usize) as i32);
            (
                ref_bytes.len().saturating_sub(n_pre),
                var_bytes.len().saturating_sub(n_pre),
                n_pre,
                n_pre,
            )
        } else {
            (ref_bytes.len(), var_bytes.len(), 0usize, 0usize)
        };

        let mut n_suf = 1usize;
        while r_rem.saturating_sub(n_suf) >= 1
            && v_rem.saturating_sub(n_suf) >= 1
            && ref_bytes.get(r_off.saturating_add(r_rem - n_suf))
                == var_bytes.get(v_off.saturating_add(v_rem - n_suf))
        {
            n_suf += 1;
        }
        if n_suf > 1 {
            let trim = n_suf - 1;
            let new_r_end = r_off.saturating_add(r_rem.saturating_sub(trim));
            let new_v_end = v_off.saturating_add(v_rem.saturating_sub(trim));
            if self.ref_allele.is_char_boundary(new_r_end)
                && self.var_allele.is_char_boundary(new_v_end)
            {
                e = e.saturating_sub(trim.min(i32::MAX as usize) as i32);
            }
        }
        (s, e)
    }

    /// Apply Tan et al. (2015) parsimonious 5' left-alignment (`CompatProfile::canonical_vcf_complex_left_align`,
    /// `AstraZeneca-NGS/VarDictJava#264`, `AstraZeneca-NGS/VarDict#134`, `mskcc/vcf2maf#279`,
    /// `samtools/bcftools#1379`).
    pub(crate) fn canonical_left_align(
        &mut self,
        ref_ctx: Option<(&crate::reference::Reference, &str, i32)>,
        refresh_var_type: bool,
        indel_only_shift3: bool,
    ) {
        if self.null_record
            || self.ref_allele.is_empty()
            || self.var_allele.is_empty()
            || self.var_allele == "."
            || self.var_allele.contains('<')
        {
            return;
        }
        if self.ref_allele.len() == self.var_allele.len() {
            if indel_only_shift3 && !self.var_allele.starts_with('<') {
                self.shift3 = 0;
            }
            return;
        }
        if self.start_pos < 1 || !self.ref_allele.is_ascii() || !self.var_allele.is_ascii() {
            return;
        }

        let init_start = self.start_pos;
        let init_end = self.end_pos;
        let ref_init_bytes = self.ref_allele.as_bytes();
        let alt_init_bytes = self.var_allele.as_bytes();
        let has_loaded_ref = ref_ctx
            .as_ref()
            .is_some_and(|(r, chr, _)| r.loaded_span_bounds(chr).is_some());

        // O(1) zero-allocation fast-path when alleles are already parsimonious and 5'-anchored.
        if ref_init_bytes.last() != alt_init_bytes.last()
            && (ref_init_bytes.len() == 1
                || alt_init_bytes.len() == 1
                || ref_init_bytes.first() != alt_init_bytes.first())
        {
            let expected_end = init_start.saturating_add(
                (ref_init_bytes.len().min(i32::MAX as usize) as i32).saturating_sub(1),
            );
            self.end_pos = expected_end;
            if refresh_var_type {
                let vt = self.var_type_cow();
                if self.var_type != vt.as_ref() {
                    self.var_type.clear();
                    self.var_type.push_str(&vt);
                }
            }
            return;
        }

        let fallback_window: Option<(i64, Vec<u8>)> = (!has_loaded_ref).then(|| {
            let left_b = self.left_seq.as_bytes();
            let right_b = self.right_seq.as_bytes();
            let win_start = i64::from(init_start) - (left_b.len() as i64);
            let mut win = Vec::with_capacity(left_b.len() + ref_init_bytes.len() + right_b.len());
            win.extend_from_slice(left_b);
            win.extend_from_slice(ref_init_bytes);
            win.extend_from_slice(right_b);
            (win_start, win)
        });

        let lookup_base = |p: i32| -> Option<u8> {
            if p < 1 {
                return None;
            }
            if has_loaded_ref {
                if let Some((reference, chr, chr_len)) = ref_ctx {
                    if chr_len > 0 && p > chr_len {
                        return None;
                    }
                    let raw = u32::try_from(p)
                        .ok()
                        .and_then(|pu| reference.get_base(chr, pu))?;
                    return normalize_fasta_anchor_byte(raw);
                }
            }
            if let Some((win_start, ref win)) = fallback_window {
                let off = usize::try_from(i64::from(p) - win_start).ok()?;
                let raw = *win.get(off)?;
                return normalize_fasta_anchor_byte(raw);
            }
            None
        };

        let mut ref_b: std::collections::VecDeque<u8> =
            std::collections::VecDeque::from(ref_init_bytes.to_vec());
        let mut alt_b: std::collections::VecDeque<u8> =
            std::collections::VecDeque::from(alt_init_bytes.to_vec());
        let mut pos = init_start;

        // Tan et al. (2015) Algorithm 1 Step 1: trim shared 3' suffix and roll 5' left in O(L + shift).
        while let (Some(&r_last), Some(&a_last)) = (ref_b.back(), alt_b.back()) {
            if r_last != a_last {
                break;
            }
            if ref_b.len() == 1 || alt_b.len() == 1 {
                let Some(b_prev) = (pos > 1).then(|| lookup_base(pos - 1)).flatten() else {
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

        // Tan et al. (2015) Algorithm 1 Step 3: trim redundant 5' prefix bases while both > 1 bp.
        while ref_b.len() > 1 && alt_b.len() > 1 && ref_b.front() == alt_b.front() {
            ref_b.pop_front();
            alt_b.pop_front();
            pos = pos.saturating_add(1);
        }

        let ref_vec: Vec<u8> = Vec::from(ref_b);
        let alt_vec: Vec<u8> = Vec::from(alt_b);
        let new_end =
            pos.saturating_add((ref_vec.len().min(i32::MAX as usize) as i32).saturating_sub(1));
        let changed = pos != init_start
            || new_end != init_end
            || ref_vec.as_slice() != ref_init_bytes
            || alt_vec.as_slice() != alt_init_bytes;

        self.start_pos = pos;
        self.end_pos = new_end;
        if let Ok(new_ref) = String::from_utf8(ref_vec) {
            self.ref_allele = new_ref;
        }
        if let Ok(new_alt) = String::from_utf8(alt_vec) {
            self.var_allele = new_alt;
        }

        if changed {
            if has_loaded_ref {
                if let Some((reference, chr, chr_len)) = ref_ctx {
                    crate::util::ref_bases_into(
                        &mut self.left_seq,
                        reference,
                        chr,
                        std::cmp::max(pos.saturating_sub(VAR_FLANK_SEQ_BP), 1),
                        pos.saturating_sub(1),
                    );
                    if let Some(right_start) = new_end.checked_add(1) {
                        let right_end = if chr_len > 0 {
                            std::cmp::min(new_end.saturating_add(VAR_FLANK_SEQ_BP), chr_len)
                        } else {
                            new_end.saturating_add(VAR_FLANK_SEQ_BP)
                        };
                        crate::util::ref_bases_into(
                            &mut self.right_seq,
                            reference,
                            chr,
                            right_start,
                            right_end,
                        );
                    } else {
                        self.right_seq.clear();
                    }
                }
            } else if let Some((win_start, ref win)) = fallback_window {
                self.left_seq.clear();
                let l_lo = std::cmp::max(pos.saturating_sub(VAR_FLANK_SEQ_BP), 1);
                let l_hi = pos.saturating_sub(1);
                if l_lo <= l_hi {
                    for p in l_lo..=l_hi {
                        if let Ok(off) = usize::try_from(i64::from(p) - win_start) {
                            if let Some(&b) = win.get(off) {
                                if b.is_ascii() {
                                    self.left_seq.push(b as char);
                                }
                            }
                        }
                    }
                }
                self.right_seq.clear();
                if let Some(r_lo) = new_end.checked_add(1) {
                    let r_hi = new_end.saturating_add(VAR_FLANK_SEQ_BP);
                    for p in r_lo..=r_hi {
                        if let Ok(off) = usize::try_from(i64::from(p) - win_start) {
                            if let Some(&b) = win.get(off) {
                                if b.is_ascii() {
                                    self.right_seq.push(b as char);
                                }
                            }
                        }
                    }
                }
            }
        }

        if refresh_var_type {
            let vt = self.var_type_cow();
            if self.var_type != vt.as_ref() {
                self.var_type.clear();
                self.var_type.push_str(&vt);
            }
        }
        if indel_only_shift3
            && !self.var_allele.starts_with('<')
            && self.ref_allele.len() == self.var_allele.len()
        {
            self.shift3 = 0;
        }
    }

    /// Unified post-processing allele normalization combining `adj_complex_compat`,
    /// optional `canonical_left_align` (`Switch 35`), and `indel_only_shift3` (`Switch 38`).
    #[inline]
    pub(crate) fn normalize_postprocess(
        &mut self,
        ref_ctx: Option<(&crate::reference::Reference, &str, i32)>,
        do_left_align: bool,
        refresh_var_type: bool,
        indel_only_shift3: bool,
    ) {
        if do_left_align
            && !self.null_record
            && !self.ref_allele.is_empty()
            && !self.var_allele.is_empty()
            && self.var_allele != "."
            && !self.var_allele.contains('<')
            && self.ref_allele.len() != self.var_allele.len()
        {
            self.canonical_left_align(ref_ctx, refresh_var_type, indel_only_shift3);
        } else if self.var_type == "Complex" {
            self.adj_complex_compat(refresh_var_type);
        }
        if indel_only_shift3
            && !self.null_record
            && !self.ref_allele.is_empty()
            && !self.var_allele.contains('<')
            && self.ref_allele.len() == self.var_allele.len()
        {
            self.shift3 = 0;
        }
    }

    /// Find variant type based on ref and var alleles without heap allocation for standard types (`L7`).
    pub fn var_type_cow(&self) -> std::borrow::Cow<'static, str> {
        use std::borrow::Cow;
        if self.ref_allele == self.var_allele && self.ref_allele.len() == 1 {
            return Cow::Borrowed("");
        }
        if self.ref_allele.len() == 1 && self.var_allele.len() == 1 {
            return Cow::Borrowed("SNV");
        }
        // Match ANY_SV: "<(...)>"
        let bytes = self.var_allele.as_bytes();
        if bytes.is_ascii() {
            for w in bytes.windows(5) {
                if let [b'<', c1, c2, c3, b'>'] = *w {
                    if c1 != b'<'
                        && c1 != b'>'
                        && c2 != b'<'
                        && c2 != b'>'
                        && c3 != b'<'
                        && c3 != b'>'
                    {
                        let inner = [c1, c2, c3];
                        return match &inner {
                            b"DEL" => Cow::Borrowed("DEL"),
                            b"DUP" => Cow::Borrowed("DUP"),
                            b"INV" => Cow::Borrowed("INV"),
                            b"INS" => Cow::Borrowed("INS"),
                            b"FUS" => Cow::Borrowed("FUS"),
                            _ => Cow::Owned(String::from_utf8_lossy(&inner).into_owned()),
                        };
                    }
                }
            }
        } else {
            let chars: Vec<char> = self.var_allele.chars().collect();
            for w in chars.windows(5) {
                if let ['<', c1, c2, c3, '>'] = *w {
                    let inner = [c1, c2, c3];
                    if inner.iter().all(|&c| c != '<' && c != '>') {
                        return Cow::Owned(inner.iter().collect());
                    }
                }
            }
        }
        if self.ref_allele.is_empty() || self.var_allele.is_empty() {
            return Cow::Borrowed("Complex");
        }
        if self.ref_allele.as_bytes().first() != self.var_allele.as_bytes().first() {
            return Cow::Borrowed("Complex");
        }
        if self.ref_allele.len() == 1
            && self.var_allele.len() > 1
            && self.var_allele.starts_with(&self.ref_allele)
        {
            return Cow::Borrowed("Insertion");
        }
        if self.ref_allele.len() > 1
            && self.var_allele.len() == 1
            && self.ref_allele.starts_with(&self.var_allele)
        {
            return Cow::Borrowed("Deletion");
        }
        Cow::Borrowed("Complex")
    }

    /// Find variant type based on ref and var alleles.
    pub fn var_type(&self) -> String {
        self.var_type_cow().into_owned()
    }

    /// Check if variant meets standard parameters.
    pub fn is_good_var(
        &self,
        reference_var: Option<&Variant>,
        var_type: &str,
        splice: &rustc_hash::FxHashSet<String>,
        config: &crate::config::Config,
    ) -> bool {
        if self.ref_allele.is_empty() {
            return false;
        }
        let vtype = if var_type.is_empty() {
            self.var_type_cow()
        } else {
            std::borrow::Cow::Borrowed(var_type)
        };
        let vtype = vtype.as_ref();

        let min_reads = i32::try_from(config.min_reads).unwrap_or(i32::MAX);
        let hs_active = self.is_hotspot && config.hotspot.is_some();
        let (eff_freq, eff_min_reads) = match config.hotspot.as_ref().filter(|_| self.is_hotspot) {
            Some(hs) => (
                config.freq.min(hs.min_af),
                hs.effective_min_vd(self.duplex_cnt).min(min_reads),
            ),
            None => (config.freq, min_reads),
        };
        if self.frequency < eff_freq
            || self.hicnt < eff_min_reads
            || self.mean_position < config.read_pos
            || self.mean_quality < config.base_qual
        {
            return false;
        }

        if let Some(ref_var) = reference_var {
            if ref_var.hicnt > min_reads && self.frequency < 0.25 {
                let d = self.mean_mapping_quality
                    + self.ref_allele.len() as f64
                    + self.var_allele.len() as f64;
                let f = (1.0 + d) / (ref_var.mean_mapping_quality + 1.0);
                if (d - 2.0 < 5.0 && ref_var.mean_mapping_quality > 20.0) || f < 0.25 {
                    return false;
                }
            }
        }

        if vtype == "Deletion" && !splice.is_empty() {
            let mut buf = [0u8; 32];
            let len = {
                let mut cursor = std::io::Cursor::new(&mut buf[..]);
                let _ = std::io::Write::write_fmt(
                    &mut cursor,
                    format_args!("{}-{}", self.start_pos, self.end_pos),
                );
                cursor.position() as usize
            };
            if let Some(bytes) = buf.get(..len) {
                if let Ok(key) = std::str::from_utf8(bytes) {
                    if splice.contains(key) {
                        return false;
                    }
                }
            }
        }

        if self.hq_lq_ratio < config.qratio {
            return false;
        }

        if self.frequency > 0.30 {
            return true;
        }

        if self.mean_mapping_quality < config.out_mapq {
            return false;
        }

        const SV_MSI_EXEMPT_MIN_LEN_BP: usize = 30;
        let sv_msi_exempt = config.sv_mode.is_new_engine()
            && !config.no_sv
            && (self.ref_allele.len().abs_diff(self.var_allele.len()) >= SV_MSI_EXEMPT_MIN_LEN_BP
                || self.var_allele.starts_with('<'));

        if !sv_msi_exempt {
            if self.msi >= 15.0 && self.frequency <= config.mfreq && self.msint == 1 {
                return false;
            }

            if self.msi >= 12.0 && self.frequency <= config.nmfreq && self.msint > 1 {
                return false;
            }
        }

        if self.bias == "2;1"
            && !(hs_active && self.pos_coverage <= 3)
            && self.frequency < 0.20
            && (vtype.is_empty()
                || vtype == "SNV"
                || (self.ref_allele.len() < 3 && self.var_allele.len() < 3))
        {
            return false;
        }

        true
    }

    /// True when this `Variant` is the upstream `SimplePostProcessModule.java:75-79`
    /// default `new Variant()` companion row (`start_pos == 0 && end_pos == 0 && !null_record`).
    #[inline]
    pub(crate) fn is_pos0_pileup_companion(&self) -> bool {
        !self.null_record && self.start_pos == 0 && self.end_pos == 0
    }

    /// Effective coordinate for `-p` coordinate sorting and split-tile seam holdback:
    /// maps pos-0 sentinel companion rows to their `origin_pos` while using `start_pos` for all other rows.
    #[inline]
    pub(crate) fn effective_sort_pos(&self, origin_pos: i32) -> i32 {
        if self.is_pos0_pileup_companion() {
            origin_pos
        } else {
            self.start_pos
        }
    }

    /// True when this row must bypass post-normalization collision deduplication (`dedup_post_norm_vec`
    /// and cross-position split-allele merging): `null_record`, or under `-p` (`pileup`) any
    /// pos-0 sentinel companion or `ref_allele == var_allele` reference pileup row.
    #[inline]
    pub(crate) fn bypasses_post_norm_dedup(&self, pileup: bool) -> bool {
        self.null_record
            || (pileup && (self.is_pos0_pileup_companion() || self.ref_allele == self.var_allele))
    }

    /// True iff this `Variant` is a Complex or MNV origin candidate targeted by `Switch 52`
    /// (`CompatProfile::complex_non_conflicting_ref_depth`), leaving pure SNVs, pure `+seq`
    /// insertions, pure `-len` deletions, `null_record` sentinels, and symbolic `<...>` SVs untouched.
    #[inline]
    pub(crate) fn is_sw52_complex_origin_candidate(&self) -> bool {
        if self.null_record || self.var_allele.starts_with('<') {
            return false;
        }
        let d = self.description.as_bytes();
        d.iter().any(|&b| matches!(b, b'&' | b'^' | b'#'))
            || (d.len() > 1 && !matches!(d.first(), Some(b'+' | b'-')))
    }

    /// Read-only preview of [`Self::normalize_postprocess`] returning the canonical
    /// [`ComplexConflictSpan`] for `Switch 52` without mutating `self`.
    pub(crate) fn preview_complex_conflict_span(
        &self,
        ref_ctx: Option<(&crate::reference::Reference, &str, i32)>,
        do_left_align: bool,
        refresh_var_type: bool,
        indel_only_shift3: bool,
    ) -> Option<ComplexConflictSpan> {
        if !self.is_sw52_complex_origin_candidate() {
            return None;
        }
        let mut preview = self.clone();
        let vt = preview.var_type_cow();
        if preview.var_type != vt.as_ref() {
            preview.var_type.clear();
            preview.var_type.push_str(&vt);
        }
        preview.normalize_postprocess(ref_ctx, do_left_align, refresh_var_type, indel_only_shift3);
        ComplexConflictSpan::from_normalized_alleles_with_ref(
            preview.start_pos,
            preview.end_pos,
            &preview.ref_allele,
            &preview.var_allele,
            ref_ctx,
        )
    }
}

impl Default for Variant {
    fn default() -> Self {
        Self::new()
    }
}

#[inline]
pub(crate) fn normalize_fasta_anchor_byte(b: u8) -> Option<u8> {
    let up = b.to_ascii_uppercase();
    match up {
        b'A' | b'C' | b'G' | b'T' => Some(up),
        b'M' | b'R' | b'W' | b'V' | b'H' | b'D' => Some(b'A'),
        b'S' | b'Y' | b'B' => Some(b'C'),
        b'K' => Some(b'G'),
        _ => None,
    }
}

/// Returns `true` when `Switch 35` (`CompatProfile::canonical_vcf_complex_left_align`) is active
/// and neither `-3` (`three_prime`) nor CRISPR (`crispr_cutting_site != 0`) mode is enabled.
#[inline]
pub(crate) fn canonical_left_align_enabled(config: &crate::config::Config) -> bool {
    config.compat.canonical_vcf_complex_left_align
        && !config.three_prime
        && config.crispr_cutting_site.unwrap_or(0) == 0
}

/// Ruling 3 candidate tie-breaker: returns `true` iff `cand` strictly beats `cur` on
/// `(pos_coverage as f64 * mean_quality, pos_coverage)`, keeping the earlier entry on ties.
#[inline]
pub(crate) fn post_norm_candidate_beats(cand: &Variant, cur: &Variant) -> bool {
    let cand_score = f64::from(cand.pos_coverage) * cand.mean_quality;
    let cur_score = f64::from(cur.pos_coverage) * cur.mean_quality;
    match cand_score.partial_cmp(&cur_score) {
        Some(std::cmp::Ordering::Greater) => true,
        Some(std::cmp::Ordering::Less) => false,
        Some(std::cmp::Ordering::Equal) | None => {
            if cand_score.is_nan() != cur_score.is_nan() {
                !cand_score.is_nan()
            } else {
                cand.pos_coverage > cur.pos_coverage
            }
        }
    }
}

enum PostNormIdxSlot {
    One(usize),
    More(Vec<usize>),
}

impl PostNormIdxSlot {
    #[inline]
    fn as_slice(&self) -> &[usize] {
        match self {
            Self::One(idx) => std::slice::from_ref(idx),
            Self::More(idxs) => idxs.as_slice(),
        }
    }
}

/// Shared Ruling 3 post-normalization collision deduplication across `simple`, `amplicon`,
/// and `somatic` post-processors (`M-FAST-HASHER`, `M-INITIAL-CAPACITY`, `M-MEM-REUSE`).
///
/// `classify(item)` returns `Some((group_tag, allele_var, score_var))` for deduplicable rows
/// (or `None` for sentinel / `null_record` rows that bypass deduplication). Keying by
/// `(group_tag, allele_var.start_pos)` into output `Vec` indices matches collisions by
/// `(end_pos, ref_allele, var_allele)` without cloning `String`s on non-colliding variants.
pub(crate) fn dedup_post_norm_vec<T, F>(items: &mut Vec<T>, classify: F)
where
    F: Fn(&T) -> Option<(u8, &Variant, &Variant)>,
{
    if items.len() <= 1 {
        return;
    }
    let old = std::mem::take(items);
    let mut out: Vec<T> = Vec::with_capacity(old.len());
    let mut buckets: rustc_hash::FxHashMap<(u8, i32), PostNormIdxSlot> =
        rustc_hash::FxHashMap::with_capacity_and_hasher(old.len(), rustc_hash::FxBuildHasher);

    for cand in old {
        let Some((group_tag, cand_allele, cand_score)) = classify(&cand) else {
            out.push(cand);
            continue;
        };
        let key = (group_tag, cand_allele.start_pos);
        let hit: Option<(usize, bool)> = buckets.get(&key).and_then(|slot| {
            for &idx in slot.as_slice() {
                if let Some(cur) = out.get(idx) {
                    if let Some((_, cur_allele, cur_score)) = classify(cur) {
                        if cur_allele.symbolic_sv_discriminant()
                            == cand_allele.symbolic_sv_discriminant()
                            && cur_allele.ref_allele == cand_allele.ref_allele
                            && cur_allele.var_allele == cand_allele.var_allele
                        {
                            return Some((idx, post_norm_candidate_beats(cand_score, cur_score)));
                        }
                    }
                }
            }
            None
        });
        if let Some((idx, beats)) = hit {
            if beats {
                if let Some(slot_mut) = out.get_mut(idx) {
                    *slot_mut = cand;
                }
            }
        } else {
            let new_idx = out.len();
            out.push(cand);
            match buckets.entry(key) {
                std::collections::hash_map::Entry::Vacant(e) => {
                    e.insert(PostNormIdxSlot::One(new_idx));
                }
                std::collections::hash_map::Entry::Occupied(mut e) => match e.get_mut() {
                    PostNormIdxSlot::One(prev) => {
                        let first = *prev;
                        *e.get_mut() = PostNormIdxSlot::More(vec![first, new_idx]);
                    }
                    PostNormIdxSlot::More(list) => {
                        list.push(new_idx);
                    }
                },
            }
        }
    }
    *items = out;
}

/// Write an `f64` into `out` matching Java's `Double.toString(double)` (`FloatingDecimal` /
/// Steele & White) without intermediate heap allocations.
pub fn write_java_double_into<W: core::fmt::Write>(out: &mut W, v: f64) -> core::fmt::Result {
    use core::fmt::Write as _;
    if v.is_nan() {
        return out.write_str("NaN");
    }
    if v.is_infinite() {
        return if v.is_sign_positive() {
            out.write_str("Infinity")
        } else {
            out.write_str("-Infinity")
        };
    }
    if v == 0.0 {
        return if v.is_sign_negative() {
            out.write_str("-0.0")
        } else {
            out.write_str("0.0")
        };
    }
    let abs = v.abs();
    let mut tmp = crate::types::StackBuf::<64>::new();
    if (1e-3..1e7).contains(&abs) {
        write!(&mut tmp, "{v}")?;
        let s = tmp.as_str();
        out.write_str(s)?;
        if !s.contains('.') {
            out.write_str(".0")?;
        }
        Ok(())
    } else {
        write!(&mut tmp, "{v:e}")?;
        let s = tmp.as_str();
        if let Some((mantissa, exp)) = s.split_once('e') {
            out.write_str(mantissa)?;
            if !mantissa.contains('.') {
                out.write_str(".0")?;
            }
            out.write_str("E")?;
            out.write_str(exp)
        } else {
            out.write_str(s)
        }
    }
}

/// Format an f64 matching Java's `Double.toString(double)` (`FloatingDecimal` /
/// Steele & White):
/// - `NaN`, `Infinity`, `-Infinity`
/// - `0.0` -> `"0.0"`, `-0.0` -> `"-0.0"`
/// - `1e-3 <= |v| < 1e7`: plain decimal with `.0` suffix on integral values
/// - `|v| < 1e-3` or `|v| >= 1e7`: uppercase `E` scientific notation with at
///   least one digit after the decimal point (`1.0E-4`, `1.0E7`, `1.25E7`).
pub fn java_double_to_string(v: f64) -> String {
    let mut out = String::with_capacity(24);
    let _ = write_java_double_into(&mut out, v);
    out
}

/// Records one variant-description comparison for `profile-counters` builds and,
/// under `cargo test`, the `#[cfg(test)]` fallback that keeps the complexity
/// assertion in `postprocess::somatic` non-vacuous without the feature.
#[inline(always)]
fn count_desc_comparison() {
    crate::count!(VarDescComparisons);
    #[cfg(all(test, not(feature = "profile-counters")))]
    crate::counters::test_inc(crate::counters::Ctr::VarDescComparisons);
}

/// Per-position variant container.
///
/// Ports `variations/Vars.java`.
#[derive(Debug, Clone)]
pub struct Vars {
    /// Reference variant.
    pub ref_variant: Option<Variant>,
    /// List of all non-reference variants.
    pub variants: Vec<Variant>,
    /// Variant description string → Variant (left unpopulated by `ToVarsBuilder`;
    /// query or mutate via [`Vars::variant_by_desc`] / [`Vars::update_variant_by_desc`]).
    pub var_desc_to_variant: IndexMap<String, Variant, FxBuildHasher>,
    /// SV information string.
    pub sv: String,
    /// Counterpart `Switch 52` span-consistent `REF` evaluations for Somatic
    /// `StrongSomatic` / `StrongLOH` placeholders at this coordinate (`0` heap bytes when empty;
    /// `#[doc(hidden)] pub` preserves downstream `Vars { ..Vars::default() }` struct-update initializers).
    #[doc(hidden)]
    pub complex_span_ref: Vec<ComplexSpanRefEntry>,
}

impl Vars {
    /// Create a new Vars container.
    pub fn new() -> Self {
        Self {
            ref_variant: None,
            variants: Vec::new(),
            var_desc_to_variant: IndexMap::default(),
            sv: String::new(),
            complex_span_ref: Vec::new(),
        }
    }

    /// Look up pre-evaluated `Switch 52` counterpart span `REF` stats for `span`,
    /// preferring exact repeat-bound equality and falling back to canonical allele geometry.
    #[inline]
    pub(crate) fn lookup_complex_span_ref(
        &self,
        span: ComplexConflictSpan,
    ) -> Option<&ComplexSpanRefStats> {
        lookup_complex_span_ref_in_slice(&self.complex_span_ref, span)
    }

    /// Resolve a non-reference variant by description string, checking
    /// `var_desc_to_variant` when populated and falling back to reverse scan of `variants`.
    #[inline]
    pub fn variant_by_desc(&self, desc: &str) -> Option<&Variant> {
        if !self.var_desc_to_variant.is_empty() {
            if let Some(v) = self.var_desc_to_variant.get(desc) {
                return Some(v);
            }
        }
        self.variants.iter().rfind(|v| {
            count_desc_comparison();
            v.description == desc
        })
    }

    /// Update an existing variant matching `desc` in place without inserting into an
    /// empty `var_desc_to_variant` map.
    #[inline]
    pub fn update_variant_by_desc(&mut self, desc: &str, updated: Variant) {
        if let Some(slot) = self.var_desc_to_variant.get_mut(desc) {
            *slot = updated.clone();
        }
        if let Some(item) = self.variants.iter_mut().rfind(|v| {
            count_desc_comparison();
            v.description == desc
        }) {
            *item = updated;
        }
    }

    /// Approximate heap bytes owned by this `Vars` container (`ref_variant`, `variants`,
    /// `var_desc_to_variant`, and `sv`, excluding `size_of::<Self>()`).
    pub(crate) fn approx_heap_bytes(&self) -> usize {
        let ref_bytes = self
            .ref_variant
            .as_ref()
            .map_or(0, Variant::approx_heap_bytes);
        let variants_bytes = self
            .variants
            .capacity()
            .saturating_mul(std::mem::size_of::<Variant>())
            .saturating_add(
                self.variants
                    .iter()
                    .map(Variant::approx_heap_bytes)
                    .fold(0usize, usize::saturating_add),
            );
        let map_slot_bytes =
            std::mem::size_of::<(String, Variant)>().saturating_add(std::mem::size_of::<usize>());
        let map_bytes = self
            .var_desc_to_variant
            .capacity()
            .saturating_mul(map_slot_bytes)
            .saturating_add(
                self.var_desc_to_variant
                    .iter()
                    .map(|(k, v)| k.capacity().saturating_add(v.approx_heap_bytes()))
                    .fold(0usize, usize::saturating_add),
            );
        ref_bytes
            .saturating_add(variants_bytes)
            .saturating_add(map_bytes)
            .saturating_add(self.sv.capacity())
            .saturating_add(
                self.complex_span_ref
                    .capacity()
                    .saturating_mul(std::mem::size_of::<ComplexSpanRefEntry>()),
            )
    }
}

impl Default for Vars {
    fn default() -> Self {
        Self::new()
    }
}

/// Retrieve or insert `Vars` at `position` using `HashMap.get` + `HashMap.put` (`putVal`) semantics.
/// Ports `VariationUtils.getOrPutVars` (`VariationUtils.java:384-391`).
pub fn get_or_put_vars(
    map: &mut crate::javamap::JavaHashMap<i32, Vars>,
    position: i32,
) -> &mut Vars {
    map.get_or_put_with(position, Vars::new)
}

/// Structural variant info stored inside a VariationMap.
/// Ports `collection/VariationMap.java`'s static SV class.
#[derive(Debug, Clone, Default)]
pub struct Sv {
    pub r#type: String,
    pub pairs: i32,
    pub splits: i32,
    pub clusters: i32,
}

/// Stack-allocated UTF-8 allele key up to 23 bytes for single-allele `VariationEntries::One`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct InlineKey {
    len: u8,
    buf: [u8; 23],
}

impl InlineKey {
    #[inline]
    pub fn try_from_str(s: &str) -> Option<Self> {
        if s.len() > 23 {
            return None;
        }
        let mut buf = [0u8; 23];
        buf.get_mut(..s.len())?.copy_from_slice(s.as_bytes());
        Some(Self {
            len: s.len() as u8,
            buf,
        })
    }

    #[inline]
    pub fn as_bytes(&self) -> &[u8] {
        self.buf.get(..usize::from(self.len)).unwrap_or(&[])
    }

    #[inline]
    pub fn as_str(&self) -> &str {
        std::str::from_utf8(self.as_bytes()).unwrap_or("")
    }
}

/// Borrowed string key view enabling `VariationEntries` lookups with `str`, `String`, or `&String`.
pub trait StrKey {
    fn as_key_str(&self) -> &str;
}

impl StrKey for str {
    #[inline]
    fn as_key_str(&self) -> &str {
        self
    }
}

impl StrKey for String {
    #[inline]
    fn as_key_str(&self) -> &str {
        self.as_str()
    }
}

impl<T: ?Sized + StrKey> StrKey for &T {
    #[inline]
    fn as_key_str(&self) -> &str {
        (**self).as_key_str()
    }
}

/// Per-position allele container storing 0 or 1 (`<= 23` byte) alleles inline without heap
/// allocation while preserving exact `IndexMap` insertion/removal order for 2+ alleles.
#[derive(Debug, Clone, Default)]
pub enum VariationEntries {
    #[default]
    Empty,
    One(InlineKey, Variation),
    Many(IndexMap<String, Variation, FxBuildHasher>),
}

#[derive(Debug)]
pub enum VariationKeys<'a> {
    Empty,
    One(Option<&'a str>),
    Many(indexmap::map::Keys<'a, String, Variation>),
}

impl<'a> Iterator for VariationKeys<'a> {
    type Item = &'a str;

    #[inline]
    fn next(&mut self) -> Option<Self::Item> {
        match self {
            Self::Empty => None,
            Self::One(opt) => opt.take(),
            Self::Many(keys) => keys.next().map(String::as_str),
        }
    }

    #[inline]
    fn size_hint(&self) -> (usize, Option<usize>) {
        let len = ExactSizeIterator::len(self);
        (len, Some(len))
    }
}

impl ExactSizeIterator for VariationKeys<'_> {
    #[inline]
    fn len(&self) -> usize {
        match self {
            Self::Empty | Self::One(None) => 0,
            Self::One(Some(_)) => 1,
            Self::Many(keys) => keys.len(),
        }
    }
}

#[derive(Debug)]
pub enum VariationIter<'a> {
    Empty,
    One(Option<(&'a str, &'a Variation)>),
    Many(indexmap::map::Iter<'a, String, Variation>),
}

impl<'a> Iterator for VariationIter<'a> {
    type Item = (&'a str, &'a Variation);

    #[inline]
    fn next(&mut self) -> Option<Self::Item> {
        match self {
            Self::Empty => None,
            Self::One(opt) => opt.take(),
            Self::Many(iter) => iter.next().map(|(k, v)| (k.as_str(), v)),
        }
    }

    #[inline]
    fn size_hint(&self) -> (usize, Option<usize>) {
        let len = ExactSizeIterator::len(self);
        (len, Some(len))
    }
}

impl ExactSizeIterator for VariationIter<'_> {
    #[inline]
    fn len(&self) -> usize {
        match self {
            Self::Empty | Self::One(None) => 0,
            Self::One(Some(_)) => 1,
            Self::Many(iter) => iter.len(),
        }
    }
}

impl<'a> IntoIterator for &'a VariationEntries {
    type Item = (&'a str, &'a Variation);
    type IntoIter = VariationIter<'a>;

    #[inline]
    fn into_iter(self) -> Self::IntoIter {
        self.iter()
    }
}

#[derive(Debug)]
pub enum VariationIterMut<'a> {
    Empty,
    One(Option<(&'a str, &'a mut Variation)>),
    Many(indexmap::map::IterMut<'a, String, Variation>),
}

impl<'a> Iterator for VariationIterMut<'a> {
    type Item = (&'a str, &'a mut Variation);

    #[inline]
    fn next(&mut self) -> Option<Self::Item> {
        match self {
            Self::Empty => None,
            Self::One(opt) => opt.take(),
            Self::Many(iter) => iter.next().map(|(k, v)| (k.as_str(), v)),
        }
    }

    #[inline]
    fn size_hint(&self) -> (usize, Option<usize>) {
        let len = ExactSizeIterator::len(self);
        (len, Some(len))
    }
}

impl ExactSizeIterator for VariationIterMut<'_> {
    #[inline]
    fn len(&self) -> usize {
        match self {
            Self::Empty | Self::One(None) => 0,
            Self::One(Some(_)) => 1,
            Self::Many(iter) => iter.len(),
        }
    }
}

impl<'a> IntoIterator for &'a mut VariationEntries {
    type Item = (&'a str, &'a mut Variation);
    type IntoIter = VariationIterMut<'a>;

    #[inline]
    fn into_iter(self) -> Self::IntoIter {
        self.iter_mut()
    }
}

#[derive(Debug)]
pub enum VariationIntoIter {
    Empty,
    One(Option<(InlineKey, Variation)>),
    Many(indexmap::map::IntoIter<String, Variation>),
}

impl Iterator for VariationIntoIter {
    type Item = (String, Variation);

    #[inline]
    fn next(&mut self) -> Option<Self::Item> {
        match self {
            Self::Empty => None,
            Self::One(opt) => opt.take().map(|(ik, v)| (ik.as_str().to_owned(), v)),
            Self::Many(iter) => iter.next(),
        }
    }

    #[inline]
    fn size_hint(&self) -> (usize, Option<usize>) {
        let len = ExactSizeIterator::len(self);
        (len, Some(len))
    }
}

impl ExactSizeIterator for VariationIntoIter {
    #[inline]
    fn len(&self) -> usize {
        match self {
            Self::Empty | Self::One(None) => 0,
            Self::One(Some(_)) => 1,
            Self::Many(iter) => iter.len(),
        }
    }
}

impl IntoIterator for VariationEntries {
    type Item = (String, Variation);
    type IntoIter = VariationIntoIter;

    #[inline]
    fn into_iter(self) -> Self::IntoIter {
        match self {
            Self::Empty => VariationIntoIter::Empty,
            Self::One(ik, v) => VariationIntoIter::One(Some((ik, v))),
            Self::Many(map) => VariationIntoIter::Many(map.into_iter()),
        }
    }
}

impl VariationEntries {
    #[inline]
    pub fn new() -> Self {
        Self::Empty
    }

    #[inline]
    pub fn len(&self) -> usize {
        match self {
            Self::Empty => 0,
            Self::One(_, _) => 1,
            Self::Many(map) => map.len(),
        }
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        match self {
            Self::Empty => true,
            Self::One(_, _) => false,
            Self::Many(map) => map.is_empty(),
        }
    }

    #[inline]
    pub fn contains_key<Q: ?Sized + StrKey>(&self, key: &Q) -> bool {
        let k = key.as_key_str();
        match self {
            Self::Empty => false,
            Self::One(ik, _) => ik.as_bytes() == k.as_bytes(),
            Self::Many(map) => map.contains_key(k),
        }
    }

    #[inline]
    pub fn get<Q: ?Sized + StrKey>(&self, key: &Q) -> Option<&Variation> {
        let k = key.as_key_str();
        match self {
            Self::Empty => None,
            Self::One(ik, v) => (ik.as_bytes() == k.as_bytes()).then_some(v),
            Self::Many(map) => map.get(k),
        }
    }

    #[inline]
    pub fn get_mut<Q: ?Sized + StrKey>(&mut self, key: &Q) -> Option<&mut Variation> {
        let k = key.as_key_str();
        match self {
            Self::Empty => None,
            Self::One(ik, v) => (ik.as_bytes() == k.as_bytes()).then_some(v),
            Self::Many(map) => map.get_mut(k),
        }
    }

    #[inline]
    pub fn get_or_insert_variation(&mut self, key: &str) -> &mut Variation {
        match self {
            Self::Empty => {
                if let Some(ik) = InlineKey::try_from_str(key) {
                    *self = Self::One(ik, Variation::new());
                } else {
                    *self = Self::Many(IndexMap::default());
                }
            }
            Self::One(ik, _) if ik.as_bytes() != key.as_bytes() => {
                if let Self::One(prev_ik, prev_v) = std::mem::take(self) {
                    let mut map = IndexMap::with_capacity_and_hasher(2, FxBuildHasher::default());
                    map.insert(prev_ik.as_str().to_owned(), prev_v);
                    *self = Self::Many(map);
                }
            }
            Self::One(_, _) | Self::Many(_) => {}
        }

        match self {
            Self::One(_, v) => v,
            Self::Many(map) => match map.raw_entry_mut_v1().from_key(key) {
                RawEntryMut::Occupied(e) => e.into_mut(),
                RawEntryMut::Vacant(v) => v.insert(key.to_owned(), Variation::new()).1,
            },
            Self::Empty => self
                .ensure_many_mut()
                .entry(key.to_owned())
                .or_insert_with(Variation::new),
        }
    }

    #[cold]
    #[inline(never)]
    fn ensure_many_mut(&mut self) -> &mut IndexMap<String, Variation, FxBuildHasher> {
        if !matches!(self, Self::Many(_)) {
            let mut map: IndexMap<String, Variation, FxBuildHasher> = IndexMap::default();
            if let Self::One(ik, prev_v) = std::mem::take(self) {
                map.insert(ik.as_str().to_owned(), prev_v);
            }
            *self = Self::Many(map);
        }
        match self {
            Self::Many(map) => map,
            Self::Empty | Self::One(_, _) => self.ensure_many_mut(),
        }
    }

    pub fn insert(&mut self, key: String, val: Variation) -> Option<Variation> {
        match self {
            Self::Empty => {
                if let Some(ik) = InlineKey::try_from_str(&key) {
                    *self = Self::One(ik, val);
                } else {
                    let mut map: IndexMap<String, Variation, FxBuildHasher> = IndexMap::default();
                    map.insert(key, val);
                    *self = Self::Many(map);
                }
                None
            }
            Self::One(ik, slot) if ik.as_bytes() == key.as_bytes() => {
                Some(std::mem::replace(slot, val))
            }
            Self::One(_, _) => {
                if let Self::One(prev_ik, prev_v) = std::mem::take(self) {
                    let mut map = IndexMap::with_capacity_and_hasher(2, FxBuildHasher::default());
                    map.insert(prev_ik.as_str().to_owned(), prev_v);
                    map.insert(key, val);
                    *self = Self::Many(map);
                }
                None
            }
            Self::Many(map) => map.insert(key, val),
        }
    }

    pub fn swap_remove<Q: ?Sized + StrKey>(&mut self, key: &Q) -> Option<Variation> {
        let k = key.as_key_str();
        match self {
            Self::Empty => None,
            Self::One(ik, _) if ik.as_bytes() == k.as_bytes() => {
                if let Self::One(_, v) = std::mem::take(self) {
                    Some(v)
                } else {
                    None
                }
            }
            Self::One(_, _) => None,
            Self::Many(map) => map.swap_remove(k),
        }
    }

    pub fn shift_remove<Q: ?Sized + StrKey>(&mut self, key: &Q) -> Option<Variation> {
        let k = key.as_key_str();
        match self {
            Self::Empty => None,
            Self::One(ik, _) if ik.as_bytes() == k.as_bytes() => {
                if let Self::One(_, v) = std::mem::take(self) {
                    Some(v)
                } else {
                    None
                }
            }
            Self::One(_, _) => None,
            Self::Many(map) => map.shift_remove(k),
        }
    }

    #[inline]
    pub fn keys(&self) -> VariationKeys<'_> {
        match self {
            Self::Empty => VariationKeys::Empty,
            Self::One(ik, _) => VariationKeys::One(Some(ik.as_str())),
            Self::Many(map) => VariationKeys::Many(map.keys()),
        }
    }

    #[inline]
    pub fn iter(&self) -> VariationIter<'_> {
        match self {
            Self::Empty => VariationIter::Empty,
            Self::One(ik, v) => VariationIter::One(Some((ik.as_str(), v))),
            Self::Many(map) => VariationIter::Many(map.iter()),
        }
    }

    #[inline]
    pub fn iter_mut(&mut self) -> VariationIterMut<'_> {
        match self {
            Self::Empty => VariationIterMut::Empty,
            Self::One(ik, v) => VariationIterMut::One(Some((ik.as_str(), v))),
            Self::Many(map) => VariationIterMut::Many(map.iter_mut()),
        }
    }
}

impl Extend<(String, Variation)> for VariationEntries {
    fn extend<I: IntoIterator<Item = (String, Variation)>>(&mut self, iter: I) {
        for (k, v) in iter {
            self.insert(k, v);
        }
    }
}

impl FromIterator<(String, Variation)> for VariationEntries {
    fn from_iter<I: IntoIterator<Item = (String, Variation)>>(iter: I) -> Self {
        let mut entries = Self::new();
        entries.extend(iter);
        entries
    }
}

#[cfg(test)]
impl<Q: ?Sized + StrKey> std::ops::Index<&Q> for VariationEntries {
    type Output = Variation;

    fn index(&self, key: &Q) -> &Self::Output {
        let k = key.as_key_str();
        self.get(k)
            .unwrap_or_else(|| panic!("VariationEntries: key not found: {k}"))
    }
}

/// A wrapper around `VariationEntries` that also supports structural variant info.
/// Ports `collection/VariationMap.java`.
#[derive(Debug, Clone, Default)]
pub struct VariationMap {
    pub map: VariationEntries,
    pub sv: Option<Box<Sv>>,
    /// Set when a mate-window `partial_pipeline` merge plants this map's
    /// position outside the merging tile's active range (G3). The builder
    /// ownership gate (`merge_key_owned`, with edge clamping) then decides
    /// emission: single-region runs own everything so the gate never fires;
    /// tiled runs emit exactly once from the owning tile. Defaults false
    /// (native keys are never planted).
    pub merge_planted: bool,
}

impl VariationMap {
    pub fn new() -> Self {
        Self {
            map: VariationEntries::new(),
            sv: None,
            merge_planted: false,
        }
    }

    /// Retrieve or create the SV entry for a given start position.
    /// Ports `VariationMap.getSV`.
    pub fn get_sv(
        hash: &mut crate::javamap::JavaHashMap<i32, VariationMap>,
        start: i32,
    ) -> &mut Sv {
        let entry = hash.get_or_put_with(start, VariationMap::new);
        // §9: get_or_insert_with replaces the just-inserted unwrap; the "SV"
        // variation is ensured separately (remove_sv clears both together, so
        // sv==None implies no "SV" entry — the contains_key check preserves
        // the original insert-on-either-missing behavior).
        let sv = entry.sv.get_or_insert_with(|| Box::new(Sv::default()));
        if !entry.map.contains_key("SV") {
            entry.map.insert("SV".to_string(), Variation::new());
        }
        sv
    }

    /// Remove the SV entry and delete information about SV.
    /// Ports `VariationMap.removeSV`.
    pub fn remove_sv(hash: &mut crate::javamap::JavaHashMap<i32, VariationMap>, start: i32) {
        if let Some(entry) = hash.get_mut(&start) {
            entry.sv = None;
            entry.map.swap_remove("SV");
        }
    }
}

/// SVStructures holds SV-related collections.
/// Ports `data/SVStructures.java`.
#[derive(Debug, Clone, Default)]
pub struct SVStructures {
    pub svdelfend: i32,
    pub svdelrend: i32,
    pub svfdel: Vec<Sclip>,
    pub svrdel: Vec<Sclip>,

    pub svdupfend: i32,
    pub svduprend: i32,
    pub svfdup: Vec<Sclip>,
    pub svrdup: Vec<Sclip>,

    pub svinvfend3: i32,
    pub svinvrend3: i32,
    pub svinvfend5: i32,
    pub svinvrend5: i32,

    pub svfinv3: Vec<Sclip>,
    pub svfinv5: Vec<Sclip>,
    pub svrinv3: Vec<Sclip>,
    pub svrinv5: Vec<Sclip>,

    // svffus/svrfus preserve insertion order via IndexMap so is_best_sv_used
    // (sv.rs) can iterate keys in exact Java HashMap<String, List<Sclip>>
    // bucket + insertion order (SVStructures.java:37-40).
    pub svffus: indexmap::IndexMap<String, Vec<Sclip>>,
    pub svrfus: indexmap::IndexMap<String, Vec<Sclip>>,
    pub svfusfend: indexmap::IndexMap<String, i32>,
    pub svfusrend: indexmap::IndexMap<String, i32>,
}

impl SVStructures {
    pub fn new() -> Self {
        Self::default()
    }
}

/// The complete variation data accumulated during the CIGAR parse / pileup step.
/// Ports `data/scopedata/VariationData.java`.
#[derive(Debug, Clone, Default)]
pub struct VariationData {
    pub non_insertion_variants: crate::javamap::JavaHashMap<i32, VariationMap>,
    pub insertion_variants: crate::javamap::JavaHashMap<i32, VariationMap>,
    pub position_to_insertion_count: BTreeMap<i32, rustc_hash::FxHashMap<String, i32>>,
    pub position_to_deletion_count: BTreeMap<i32, rustc_hash::FxHashMap<String, i32>>,
    pub sv_structures: SVStructures,
    pub ref_coverage: rustc_hash::FxHashMap<i32, i32>,
    pub soft_clips_5_end: BTreeMap<i32, Sclip>,
    pub soft_clips_3_end: BTreeMap<i32, Sclip>,
    pub max_read_length: i32,
    pub splice: rustc_hash::FxHashSet<String>,
    pub mnp: BTreeMap<i32, rustc_hash::FxHashMap<String, i32>>,
    pub splice_count: rustc_hash::FxHashMap<String, [i32; 1]>,
    pub duprate: f64,
    pub sv_structures_filtered: bool,
    pub overlap_strand_rebalanced: bool,
    /// Owning tile's active range (pileup region), stamped at pileup time.
    /// Mate-window `partial_pipeline` merges (G3) plant keys outside this
    /// range; the ToVarsBuilder ownership gate drops those planted keys so
    /// each position emits from exactly one tile. `None` (manually built or
    /// pre-stamp data) fails open — the gate never fires. Metadata only:
    /// never serialized or emitted.
    pub owning_range: Option<(crate::types::Pos1, crate::types::Pos1)>,
    /// Parent BED region start on split sub-tiles (`None` on untiled runs).
    ///
    /// Allows `realignlgdel` and `find_sv` to distinguish internal split-tile boundaries from BED starts.
    pub split_parent_start: Option<crate::types::Pos1>,
    /// Parent BED region end on split sub-tiles (`None` on untiled runs).
    ///
    /// Bounds split-tile SV endpoint hydration to `[split_parent_start, split_parent_end]`.
    pub split_parent_end: Option<crate::types::Pos1>,
    /// Positions added by mate-window `partial_pipeline` merges (G3).
    /// Keys already present before the merge are native, never planted.
    /// Metadata only.
    pub merge_planted: BTreeSet<i32>,
    /// 1-based inclusive split-seam overhang sub-intervals outside `owning_range` already
    /// piled into this tile during `realign::realign_indels`, carried into
    /// `sv::find_all_sv_paths_with_sa` so overlapping mate windows are not double-piled.
    pub piled_split_overhang_spans: Vec<(i32, i32)>,
    /// Sparse per-site read-context counts for non-reference `Match` variations consumed by `adjust_mnp`.
    pub mnp_obs: MnpObsTable,
    /// True when at least one paired (`0x1` / `is_segmented`) record was parsed in this tile
    /// (`Switch 62`, `CompatProfile::sv_filter_long_unpaired_split_inv`).
    pub has_paired_reads: bool,
    /// Sidecar per-platform pileup counts (`Some` strictly when `config.hybrid_active()`,
    /// `Switch #66`). Preserves `size_of::<Variation>() == 208`.
    pub hybrid_pileup: Option<Box<crate::hybrid::HybridPileupTable>>,
    /// True when this `VariationData` belongs to BAM2 (somatic normal).
    pub is_bam2: bool,
}

impl VariationData {
    pub fn new() -> Self {
        Self::default()
    }

    /// Rebalances agreed `-u` mate-overlap reverse counts onto forward counts once after realignment.
    ///
    /// Callers running local realignment (`realign::realign_indels` / `realign::adj_snv`) MUST
    /// extract pileup state via [`crate::cigar::parse::CigarParser::into_variation_data_unrebalanced`]
    /// before realignment and call [`Self::finalize_overlap_strand_rebalance`] once after `adj_snv`.
    /// Clamps `overlap_agreed_pairs` to surviving `var.rev` before halving so post-realignment
    /// `sub_dir` subtractions can never starve `var.rev` to `0`, and guards via
    /// `overlap_strand_rebalanced` so repeated calls are `O(1)` no-ops.
    pub fn finalize_overlap_strand_rebalance(&mut self) {
        if self.overlap_strand_rebalanced {
            return;
        }
        self.overlap_strand_rebalanced = true;
        for map in [
            &mut self.non_insertion_variants,
            &mut self.insertion_variants,
        ] {
            map.for_each_val_mut(|vm| {
                for (_, var) in vm.map.iter_mut() {
                    if var.overlap_agreed_pairs >= 2 && var.rev > 0 {
                        let shift = (var.overlap_agreed_pairs.min(var.rev as u32) / 2) as i32;
                        var.rev -= shift;
                        var.fwd = var.fwd.saturating_add(shift);
                    }
                }
            });
        }
    }
}

pub fn get_variation<'a>(
    hash: &'a mut crate::javamap::JavaHashMap<i32, VariationMap>,
    start: i32,
    s: &str,
) -> &'a mut Variation {
    let entry = hash.get_or_put_with(start, VariationMap::new);
    entry.map.get_or_insert_variation(s)
}

pub fn get_variation_maybe(
    hash: &crate::javamap::JavaHashMap<i32, VariationMap>,
    start: i32,
    ref_base: Option<u8>,
) -> Option<&Variation> {
    let ref_base = ref_base?;
    let entry = hash.get(&start)?;
    let mut buf = [0u8; 4];
    let k: &str = (ref_base as char).encode_utf8(&mut buf);
    entry.map.get(k)
}

pub fn get_variation_maybe_mut(
    hash: &mut crate::javamap::JavaHashMap<i32, VariationMap>,
    start: i32,
    ref_base: Option<u8>,
) -> Option<&mut Variation> {
    let ref_base = ref_base?;
    let entry = hash.get_mut(&start)?;
    let mut buf = [0u8; 4];
    let k: &str = (ref_base as char).encode_utf8(&mut buf);
    entry.map.get_mut(k)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn variation_add_sub_cnt() {
        let mut v = Variation::new();
        let goodq = 25.0;

        // Add a high-quality read
        v.add_cnt(false, 50, 30.0, 60, 2.0, goodq);
        assert_eq!(v.cnt, 1);
        assert_eq!(v.fwd, 1);
        assert_eq!(v.rev, 0);
        assert_eq!(v.pmean, 50.0);
        assert_eq!(v.qmean, 30.0);
        assert_eq!(v.mqmean, 60.0);
        assert_eq!(v.nm, 2.0);
        assert_eq!(v.hicnt, 1);
        assert_eq!(v.locnt, 0);

        // Add a low-quality read (reverse strand)
        v.add_cnt(true, 25, 10.0, 40, 1.0, goodq);
        assert_eq!(v.cnt, 2);
        assert_eq!(v.fwd, 1);
        assert_eq!(v.rev, 1);
        assert_eq!(v.pmean, 75.0);
        assert_eq!(v.qmean, 40.0);
        assert_eq!(v.hicnt, 1);
        assert_eq!(v.locnt, 1);

        // Subtract the low-quality read
        v.sub_cnt(true, 25, 10.0, 40, 1.0, goodq);
        assert_eq!(v.cnt, 1);
        assert_eq!(v.fwd, 1);
        assert_eq!(v.rev, 0);
        assert_eq!(v.pmean, 50.0);
        assert_eq!(v.qmean, 30.0);
        assert_eq!(v.hicnt, 1);
        assert_eq!(v.locnt, 0);
    }

    #[test]
    fn variation_direction() {
        let mut v = Variation::new();
        v.inc_dir(false);
        v.inc_dir(false);
        v.inc_dir(true);
        assert_eq!(v.get_dir(false), 2);
        assert_eq!(v.get_dir(true), 1);
        v.dec_dir(false);
        assert_eq!(v.get_dir(false), 1);
    }

    #[test]
    fn sclip_default() {
        let sc = Sclip::new();
        assert_eq!(sc.variation.cnt, 0);
        assert!(sc.nt.is_empty());
        assert!(sc.seq.is_empty());
        assert!(!sc.used);
    }

    #[test]
    fn approx_heap_bytes_accounts_variant_vars_and_javamap() {
        let mut v = Variant::new();
        v.description = "A".repeat(32);
        v.left_seq = "C".repeat(20);
        v.right_seq = "G".repeat(20);
        v.genotype = Some("A/T".to_string());
        v.var_allele = "T".to_string();
        v.ref_allele = "A".to_string();
        v.debug = "dbg".repeat(16);
        let v_bytes = v.approx_heap_bytes();
        assert!(
            v_bytes >= 32 + 20 + 20 + 3 + 1 + 1 + 48,
            "expected Variant::approx_heap_bytes >= string lengths, got {v_bytes}"
        );

        let mut vars = Vars::new();
        vars.ref_variant = Some(v.clone());
        vars.variants.push(v.clone());
        vars.var_desc_to_variant.insert("T".to_string(), v);
        vars.sv = "100-200".to_string();
        let vars_bytes = vars.approx_heap_bytes();
        assert!(
            vars_bytes >= 3 * v_bytes + std::mem::size_of::<Variant>(),
            "expected Vars::approx_heap_bytes to sum ref_variant, variants, and var_desc_to_variant, got {vars_bytes}"
        );

        let empty_map: crate::javamap::JavaHashMap<i32, Vars> = crate::javamap::JavaHashMap::new();
        assert_eq!(empty_map.approx_heap_bytes(), 0);
        let mut map = crate::javamap::JavaHashMap::new();
        map.insert(100, vars);
        assert!(map.approx_heap_bytes() > vars_bytes);
    }

    #[test]
    fn mate_cluster_default() {
        let m = Mate::new();
        assert_eq!(m.mate_start, 0);
        let c = Cluster::new(5, m.clone());
        assert_eq!(c.cnt, 5);
        assert_eq!(c.mate.mate_start, 0);
    }

    #[test]
    fn variant_is_good_var() {
        let mut config = crate::config::Config::default();
        config.freq = 0.01;
        config.min_reads = 2;
        config.read_pos = 5.0;
        config.base_qual = 22.5;
        config.qratio = 1.5;
        config.mfreq = 0.25;
        config.nmfreq = 0.1;

        let splice = rustc_hash::FxHashSet::default();

        // 1. Basic good variant
        let mut v = Variant::new();
        v.ref_allele = "A".to_string();
        v.var_allele = "G".to_string();
        v.frequency = 0.05;
        v.hicnt = 5;
        v.mean_position = 10.0;
        v.mean_quality = 30.0;
        v.hq_lq_ratio = 2.0;
        v.mean_mapping_quality = 30.0;
        v.bias = "0".to_string();
        assert!(v.is_good_var(None, "SNV", &splice, &config));

        // 2. Fails frequency threshold
        v.frequency = 0.005;
        assert!(!v.is_good_var(None, "SNV", &splice, &config));
        v.frequency = 0.05;

        // 3. Fails hicnt threshold
        v.hicnt = 1;
        assert!(!v.is_good_var(None, "SNV", &splice, &config));
        v.hicnt = 5;

        // 4. Early-accept (frequency > 0.3) overrides mapping quality & other checks
        v.frequency = 0.35;
        v.mean_mapping_quality = 5.0;
        assert!(v.is_good_var(None, "SNV", &splice, &config));

        // 5. Deletion splice check: reject when "{start_pos}-{end_pos}" in splice, accept otherwise
        let mut del = Variant::new();
        del.start_pos = 12345;
        del.end_pos = 12350;
        del.ref_allele = "ACGTAC".to_string();
        del.var_allele = "A".to_string();
        del.frequency = 0.50;
        del.hicnt = 10;
        del.mean_position = 15.0;
        del.mean_quality = 35.0;
        del.hq_lq_ratio = 5.0;
        del.mean_mapping_quality = 60.0;
        del.bias = "0".to_string();

        let mut splice_set = rustc_hash::FxHashSet::default();
        splice_set.insert("99999-99999".to_string());
        assert!(del.is_good_var(None, "Deletion", &splice_set, &config));
        assert!(del.is_good_var(None, "", &splice_set, &config));

        splice_set.insert("12345-12350".to_string());
        assert!(!del.is_good_var(None, "Deletion", &splice_set, &config));
        assert!(!del.is_good_var(None, "", &splice_set, &config));
    }

    #[test]
    fn variant_adj_complex_no_match_5prime_3prime_and_combined() {
        // 1. No bases match (n == 0 at 5', n == 1 at 3')
        let mut v = Variant::new();
        v.start_pos = 100;
        v.end_pos = 102;
        v.ref_allele = "ACG".to_string();
        v.var_allele = "TTA".to_string();
        v.left_seq = "GG".to_string();
        v.right_seq = "CC".to_string();
        v.adj_complex();
        assert_eq!(v.start_pos, 100);
        assert_eq!(v.end_pos, 102);
        assert_eq!(v.ref_allele, "ACG");
        assert_eq!(v.var_allele, "TTA");
        assert_eq!(v.left_seq, "GG");
        assert_eq!(v.right_seq, "CC");

        // 2. 5'-only trim
        let mut v5 = Variant::new();
        v5.start_pos = 100;
        v5.end_pos = 103;
        v5.ref_allele = "ACGT".to_string();
        v5.var_allele = "ACCA".to_string();
        v5.left_seq = "TTGG".to_string();
        v5.right_seq = "CC".to_string();
        v5.adj_complex();
        assert_eq!(v5.start_pos, 102);
        assert_eq!(v5.end_pos, 103);
        assert_eq!(v5.ref_allele, "GT");
        assert_eq!(v5.var_allele, "CA");
        assert_eq!(v5.left_seq, "GGAC");
        assert_eq!(v5.right_seq, "CC");

        // 3. 3'-only trim
        let mut v3 = Variant::new();
        v3.start_pos = 200;
        v3.end_pos = 203;
        v3.ref_allele = "TGAC".to_string();
        v3.var_allele = "CAAC".to_string();
        v3.left_seq = "TT".to_string();
        v3.right_seq = "GGCC".to_string();
        v3.adj_complex();
        assert_eq!(v3.start_pos, 200);
        assert_eq!(v3.end_pos, 201);
        assert_eq!(v3.ref_allele, "TG");
        assert_eq!(v3.var_allele, "CA");
        assert_eq!(v3.left_seq, "TT");
        assert_eq!(v3.right_seq, "ACGG");

        // 4. Combined 5' + 3' trim
        let mut vc = Variant::new();
        vc.start_pos = 300;
        vc.end_pos = 305;
        vc.ref_allele = "AATGGA".to_string();
        vc.var_allele = "AACCGA".to_string();
        vc.left_seq = "CCC".to_string();
        vc.right_seq = "TTT".to_string();
        vc.adj_complex();
        assert_eq!(vc.start_pos, 302);
        assert_eq!(vc.end_pos, 303);
        assert_eq!(vc.ref_allele, "TG");
        assert_eq!(vc.var_allele, "CC");
        assert_eq!(vc.left_seq, "CAA");
        assert_eq!(vc.right_seq, "GAT");

        // 5. Short and empty left_seq / right_seq edge cases (Variant.java:237-238, 252-254)
        let mut ve = Variant::new();
        ve.start_pos = 400;
        ve.end_pos = 404;
        ve.ref_allele = "ACGTA".to_string();
        ve.var_allele = "ACCTA".to_string();
        ve.left_seq = String::new();
        ve.right_seq = String::new();
        ve.adj_complex();
        assert_eq!(ve.start_pos, 402);
        assert_eq!(ve.end_pos, 402);
        assert_eq!(ve.ref_allele, "G");
        assert_eq!(ve.var_allele, "C");
        assert_eq!(ve.left_seq, "");
        assert_eq!(ve.right_seq, "TA");

        let mut vs = Variant::new();
        vs.start_pos = 500;
        vs.end_pos = 504;
        vs.ref_allele = "ACGTA".to_string();
        vs.var_allele = "ACCTA".to_string();
        vs.left_seq = "T".to_string();
        vs.right_seq = "G".to_string();
        vs.adj_complex();
        assert_eq!(vs.start_pos, 502);
        assert_eq!(vs.end_pos, 502);
        assert_eq!(vs.ref_allele, "G");
        assert_eq!(vs.var_allele, "C");
        // In Java: leftSeq = ("T" + "AC").substring(2) -> "C"
        assert_eq!(vs.left_seq, "C");
        // In Java: rightSeq = substr("G", 0, -2) -> "", then "TA" + "" -> "TA"
        assert_eq!(vs.right_seq, "TA");
    }

    #[test]
    fn variation_reset_counts_compat_and_variant_adj_complex_compat() {
        // 1. Variation::reset_counts_compat(false) clears only cnt (VarDictJava v1.8.3 parity);
        //    reset_counts_compat(true) clears all 11 count/sum fields while preserving metadata
        //    (AstraZeneca-NGS/VarDictJava#316, clintval/vartovcf#120, clintval/vartovcf#142).
        assert_eq!(Variation::new().overlap_agreed_pairs, 0_u32);
        assert_eq!(Variation::default().overlap_agreed_pairs, 0_u32);
        let populated = Variation {
            cnt: 9,
            fwd: 5,
            rev: 4,
            pmean: 140.0,
            qmean: 315.0,
            mqmean: 540.0,
            nm: 4.0,
            hicnt: 7,
            locnt: 2,
            pstd: true,
            qstd: true,
            pp: 18,
            pq: 36.0,
            extracnt: 3,
            pre_anchored_dup: true,
            tile_planted: true,
            weak_unpaired_split_inv: true,
            long_unpaired_split_inv: true,
            p_int_exact: true,
            q_int_exact: true,
            overlap_agreed_pairs: 6,
            f1r2: 4,
            f2r1: 3,
            duplex_cnt: 2,
            p_exact_cnt: 9,
            q_exact_cnt: 9,
            p_sum_int: 140,
            p_sq_int: [2228, 0],
            q_sum_int: 315,
            q_sq_int: 11038,
            p_m2: 50.0,
            q_m2: 12.5,
            hp1: 5,
            hp2: 4,
            ps: PhaseSetCounts {
                slots: [(8903002, 9), (0, 0), (0, 0)],
                total: 9,
            },
            meth_prob_sum: 1724,
            meth_cnt: 9,
        };

        let mut vj_var = populated.clone();
        vj_var.reset_counts_compat(false);
        assert_eq!(vj_var.cnt, 0);
        assert_eq!(vj_var.fwd, 5);
        assert_eq!(vj_var.rev, 4);
        assert_eq!(vj_var.hicnt, 7);
        assert_eq!(vj_var.locnt, 2);
        assert_eq!(vj_var.extracnt, 3);
        assert_eq!(vj_var.pmean, 140.0);
        assert_eq!(vj_var.qmean, 315.0);
        assert_eq!(vj_var.mqmean, 540.0);
        assert_eq!(vj_var.nm, 4.0);
        assert_eq!(vj_var.overlap_agreed_pairs, 6);
        assert_eq!((vj_var.f1r2, vj_var.f2r1, vj_var.duplex_cnt), (4, 3, 2));
        assert!(vj_var.pstd);
        assert!(vj_var.qstd);
        assert_eq!(vj_var.pp, 18);
        assert_eq!(vj_var.pq, 36.0);
        assert!(vj_var.pre_anchored_dup);
        assert!(!vj_var.weak_unpaired_split_inv);
        assert!(!vj_var.long_unpaired_split_inv);
        assert!(!vj_var.p_int_exact);
        assert!(!vj_var.q_int_exact);

        let mut compat_var = populated;
        compat_var.reset_counts_compat(true);
        assert!(compat_var.is_p_exact_empty());
        assert!(compat_var.is_q_exact_empty());
        assert_eq!(compat_var.cnt, 0);
        assert_eq!(compat_var.fwd, 0);
        assert_eq!(compat_var.rev, 0);
        assert_eq!(compat_var.hicnt, 0);
        assert_eq!(compat_var.locnt, 0);
        assert_eq!(compat_var.extracnt, 0);
        assert_eq!(compat_var.pmean, 0.0);
        assert_eq!(compat_var.qmean, 0.0);
        assert_eq!(compat_var.mqmean, 0.0);
        assert_eq!(compat_var.nm, 0.0);
        assert_eq!(compat_var.overlap_agreed_pairs, 0);
        assert_eq!(
            (compat_var.f1r2, compat_var.f2r1, compat_var.duplex_cnt),
            (0, 0, 0)
        );
        assert!(compat_var.pstd);
        assert!(compat_var.qstd);
        assert_eq!(compat_var.pp, 18);
        assert_eq!(compat_var.pq, 36.0);
        assert!(compat_var.pre_anchored_dup);
        assert!(!compat_var.weak_unpaired_split_inv);
        assert!(!compat_var.long_unpaired_split_inv);

        // Verify VariationData::finalize_overlap_strand_rebalance idempotency while preserving overlap_agreed_pairs:
        let mut vd_reb = VariationData::new();
        {
            let v = get_variation(&mut vd_reb.non_insertion_variants, 100, "A");
            v.cnt = 6;
            v.rev = 6;
            v.overlap_agreed_pairs = 6;
        }
        vd_reb.finalize_overlap_strand_rebalance();
        {
            let v = vd_reb
                .non_insertion_variants
                .get(&100)
                .unwrap()
                .map
                .get("A")
                .unwrap();
            assert_eq!((v.fwd, v.rev, v.overlap_agreed_pairs), (3, 3, 6));
        }
        // Repeated call is an exact O(1) no-op:
        vd_reb.finalize_overlap_strand_rebalance();
        {
            let v = vd_reb
                .non_insertion_variants
                .get(&100)
                .unwrap()
                .map
                .get("A")
                .unwrap();
            assert_eq!((v.fwd, v.rev, v.overlap_agreed_pairs), (3, 3, 6));
        }

        // 2. Variant::adj_complex_compat(false) preserves pre-trim var_type;
        //    adj_complex_compat(true) refreshes var_type after trimming
        //    (clintval/vartovcf#109, clintval/vartovcf#147).
        for (ref_seq, var_seq, end_pos, exp_start, exp_end, exp_ref, exp_var, exp_type) in [
            ("ACGTA", "ACCTA", 104, 102, 102, "G", "C", "SNV"),
            ("CAATG", "CAA", 104, 102, 104, "ATG", "A", "Deletion"),
            ("CAA", "CAATG", 102, 102, 102, "A", "ATG", "Insertion"),
        ] {
            let mut base = Variant::new();
            base.start_pos = 100;
            base.end_pos = end_pos;
            base.ref_allele = ref_seq.to_string();
            base.var_allele = var_seq.to_string();
            base.left_seq = "TTGG".to_string();
            base.right_seq = "CCAA".to_string();
            base.var_type = base.var_type();
            assert_eq!(base.var_type, "Complex");

            let mut vj = base.clone();
            vj.adj_complex_compat(false);
            assert_eq!(vj.start_pos, exp_start);
            assert_eq!(vj.end_pos, exp_end);
            assert_eq!(vj.ref_allele, exp_ref);
            assert_eq!(vj.var_allele, exp_var);
            assert_eq!(vj.var_type, "Complex");

            let mut refreshed = base;
            refreshed.adj_complex_compat(true);
            assert_eq!(refreshed.start_pos, exp_start);
            assert_eq!(refreshed.end_pos, exp_end);
            assert_eq!(refreshed.ref_allele, exp_ref);
            assert_eq!(refreshed.var_allele, exp_var);
            assert_eq!(refreshed.var_type, exp_type);
        }

        // Symbolic SVs remain unchanged under both false and true
        let mut sv = Variant::new();
        sv.start_pos = 200;
        sv.end_pos = 1500;
        sv.ref_allele = "A".to_string();
        sv.var_allele = "<DEL>".to_string();
        sv.var_type = "DEL".to_string();
        sv.adj_complex_compat(true);
        assert_eq!(sv.start_pos, 200);
        assert_eq!(sv.end_pos, 1500);
        assert_eq!(sv.var_allele, "<DEL>");
        assert_eq!(sv.var_type, "DEL");
    }

    #[test]
    fn get_variation_hit_does_not_reorder_or_duplicate_and_latin1_matches() {
        let mut m: crate::javamap::JavaHashMap<i32, VariationMap> =
            crate::javamap::JavaHashMap::new();
        get_variation(&mut m, 100, "A").cnt = 3;
        get_variation(&mut m, 100, "+T").cnt = 1;
        get_variation(&mut m, 100, "C").cnt = 2;
        get_variation(&mut m, 100, "A").cnt += 4;

        let keys: Vec<&str> = m.get(&100).unwrap().map.keys().collect();
        assert_eq!(keys, vec!["A", "+T", "C"]);
        assert_eq!(get_variation_maybe(&m, 100, Some(b'A')).unwrap().cnt, 7);

        let latin1_key = (0xE9u8 as char).to_string();
        get_variation(&mut m, 100, &latin1_key).cnt = 9;
        assert_eq!(get_variation_maybe(&m, 100, Some(0xE9)).unwrap().cnt, 9);
        get_variation_maybe_mut(&mut m, 100, Some(0xE9))
            .unwrap()
            .cnt = 11;
        assert_eq!(get_variation_maybe(&m, 100, Some(0xE9)).unwrap().cnt, 11);

        // InlineKey boundary checks (<= 23 bytes inline, >= 24 bytes None)
        assert_eq!(InlineKey::try_from_str("").unwrap().as_str(), "");
        let k23 = "+ACGTACGTACGTACGTACGTAC";
        assert_eq!(k23.len(), 23);
        let ik23 = InlineKey::try_from_str(k23).unwrap();
        assert_eq!(ik23.as_bytes(), k23.as_bytes());
        assert_eq!(ik23.as_str(), k23);
        let k24 = "+ACGTACGTACGTACGTACGTACG";
        assert_eq!(k24.len(), 24);
        assert!(InlineKey::try_from_str(k24).is_none());

        // VariationEntries Empty / One / Many transitions & in-place replace invariant
        let mut entries = VariationEntries::new();
        assert!(matches!(entries, VariationEntries::Empty));
        assert!(entries.is_empty());
        assert_eq!(entries.len(), 0);
        assert_eq!(entries.keys().len(), 0);

        entries.get_or_insert_variation("G").cnt = 5;
        assert!(matches!(entries, VariationEntries::One(_, _)));
        assert_eq!(entries.len(), 1);
        assert!(!entries.is_empty());
        assert!(entries.contains_key("G"));
        let g_owned = "G".to_string();
        assert!(entries.contains_key(&g_owned));
        assert_eq!(entries["G"].cnt, 5);
        assert_eq!(entries[&g_owned].cnt, 5);

        // Repeated get_or_insert_variation and insert on same key stay One without promoting to Many
        entries.get_or_insert_variation("G").cnt += 2;
        assert!(matches!(entries, VariationEntries::One(_, _)));
        let mut replacement = Variation::new();
        replacement.cnt = 19;
        let prev = entries.insert("G".to_string(), replacement);
        assert_eq!(prev.unwrap().cnt, 7);
        assert!(matches!(entries, VariationEntries::One(_, _)));
        assert_eq!(entries.get(&g_owned).unwrap().cnt, 19);

        // ExactSizeIterator on One
        let mut one_keys = entries.keys();
        assert_eq!(one_keys.len(), 1);
        assert_eq!(one_keys.next(), Some("G"));
        assert_eq!(one_keys.len(), 0);
        assert_eq!(one_keys.next(), None);

        // swap_remove / shift_remove on One
        assert!(entries.swap_remove("C").is_none());
        assert!(matches!(entries, VariationEntries::One(_, _)));
        assert_eq!(entries.swap_remove(&g_owned).unwrap().cnt, 19);
        assert!(matches!(entries, VariationEntries::Empty));

        entries.insert("T".to_string(), Variation::new());
        assert!(entries.shift_remove("A").is_none());
        assert!(entries.shift_remove("T").is_some());
        assert!(entries.is_empty());

        // >23-byte key promotes Empty directly to Many
        let mut long_entries = VariationEntries::new();
        long_entries.get_or_insert_variation(k24).cnt = 4;
        assert!(matches!(long_entries, VariationEntries::Many(_)));
        assert_eq!(long_entries.get(k24).unwrap().cnt, 4);
    }

    #[test]
    fn get_variation_two_allele_low_af_keeps_insertion_order() {
        // H1 pin: two-allele low-AF pileup (higher-AF SNV + low-AF insertion);
        // hits must accumulate without reorder or duplicate keys.
        let mut m: crate::javamap::JavaHashMap<i32, VariationMap> =
            crate::javamap::JavaHashMap::new();
        get_variation(&mut m, 50, "G").cnt = 40;
        get_variation(&mut m, 50, "+AT").cnt = 2;
        get_variation(&mut m, 50, "G").cnt += 1;
        get_variation(&mut m, 50, "+AT").cnt += 1;

        let keys: Vec<&str> = m.get(&50).unwrap().map.keys().collect();
        assert_eq!(keys, vec!["G", "+AT"]);
        assert_eq!(m.get(&50).unwrap().map.get("G").unwrap().cnt, 41);
        assert_eq!(m.get(&50).unwrap().map.get("+AT").unwrap().cnt, 3);

        // Verify swap_remove vs shift_remove order parity with IndexMap and entry()/IntoIterator
        let mut e1 = VariationEntries::new();
        e1.get_or_insert_variation("A").cnt = 1;
        e1.get_or_insert_variation("C").cnt = 2;
        e1.get_or_insert_variation("G").cnt = 3;
        let mut e2 = e1.clone();
        e1.swap_remove("A");
        assert_eq!(e1.keys().collect::<Vec<_>>(), vec!["G", "C"]);
        e2.shift_remove("A");
        assert_eq!(e2.keys().collect::<Vec<_>>(), vec!["C", "G"]);

        // Verify InlineKey Eq and M-COLLECTION-TRAITS (FromIterator, Extend, iter_mut, IntoIterator)
        assert_eq!(InlineKey::try_from_str("A"), InlineKey::try_from_str("A"));
        assert_ne!(InlineKey::try_from_str("A"), InlineKey::try_from_str("T"));

        let mut e_empty = VariationEntries::new();
        assert_eq!(e_empty.iter_mut().len(), 0);
        assert_eq!(e_empty.iter_mut().size_hint(), (0, Some(0)));
        assert!(e_empty.iter_mut().next().is_none());

        let mut v_a = Variation::new();
        v_a.cnt = 4;
        let mut e3: VariationEntries = [("A".to_string(), v_a)].into_iter().collect();
        assert!(matches!(e3, VariationEntries::One(_, _)));
        {
            let mut one_mut = e3.iter_mut();
            assert_eq!(one_mut.len(), 1);
            assert_eq!(one_mut.size_hint(), (1, Some(1)));
            if let Some((k, v)) = one_mut.next() {
                assert_eq!(k, "A");
                v.cnt += 1;
            }
            assert_eq!(one_mut.len(), 0);
        }
        let mut v_t = Variation::new();
        v_t.cnt = 6;
        e3.extend([("T".to_string(), v_t)]);
        {
            let many_mut = (&mut e3).into_iter();
            assert_eq!(many_mut.len(), 2);
            assert_eq!(many_mut.size_hint(), (2, Some(2)));
            for (k, v) in many_mut {
                if k == "T" {
                    v.cnt += 2;
                }
            }
        }
        assert_eq!(
            (&e3)
                .into_iter()
                .map(|(k, v)| (k, v.cnt))
                .collect::<Vec<_>>(),
            vec![("A", 5), ("T", 8)]
        );
        assert_eq!(
            e3.into_iter().map(|(k, v)| (k, v.cnt)).collect::<Vec<_>>(),
            vec![("A".to_string(), 5), ("T".to_string(), 8)]
        );
    }
}

#[cfg(test)]
mod debug_tests {
    use super::*;

    #[test]
    fn debug_variants_content_matches_java_format() {
        // ports Variant.java:268-282 field order and formats
        let mut v = Variant::new();
        v.description = "G".to_string();
        v.fwd = 2;
        v.rev = 4;
        v.frequency = 0.75;
        v.bias = "0;2".to_string();
        v.mean_position = 17.0;
        v.pstd = true;
        v.mean_quality = 36.7;
        v.qstd = true;
        v.hi_freq = 1.0;
        v.mean_mapping_quality = 60.0;
        v.hq_lq_ratio = 12.0;
        assert_eq!(
            v.debug_variants_content(),
            "G:6:F-2:R-4:0.7500:0;2:17.0:1:36.7:1:1.0000:60.0:12.000"
        );
    }

    #[test]
    fn debug_variants_content_insertion_prefix() {
        // ports Variant.debugVariantsContentInsertion (Variant.java:261-266).
        // hi_freq 1.0/6.0 -> "0.1667" pins Java DecimalFormat("0.0000")
        // (HALF_EVEN default) nearest-rounding; note it exercises NO tie, so
        // HALF_EVEN vs HALF_UP is not distinguished by this case.
        let mut v = Variant::new();
        v.description = "+GGAGG".to_string();
        v.fwd = 1;
        v.rev = 1;
        v.frequency = 0.25;
        v.bias = "2".to_string();
        v.mean_position = 22.0;
        v.mean_quality = 31.5;
        v.hi_freq = 1.0 / 6.0;
        v.mean_mapping_quality = 60.0;
        v.hq_lq_ratio = 1.0;
        assert_eq!(
            format!("I{}", v.debug_variants_content()),
            "I+GGAGG:2:F-1:R-1:0.2500:2:22.0:0:31.5:0:0.1667:60.0:1.000"
        );
    }

    #[test]
    fn java_double_to_string_appends_zero_decimal() {
        assert_eq!(java_double_to_string(60.0), "60.0");
        assert_eq!(java_double_to_string(35.3), "35.3");
        assert_eq!(java_double_to_string(0.0), "0.0");
        assert_eq!(java_double_to_string(-0.0), "-0.0");
        assert_eq!(java_double_to_string(1.0e-4), "1.0E-4");
        assert_eq!(java_double_to_string(-1.0e-4), "-1.0E-4");
        assert_eq!(java_double_to_string(6.0e-5), "6.0E-5");
        assert_eq!(java_double_to_string(6.2e-4), "6.2E-4");
        assert_eq!(java_double_to_string(1.6e-4), "1.6E-4");
        assert_eq!(java_double_to_string(6.0), "6.0");
        assert_eq!(java_double_to_string(16384.0), "16384.0");
        assert_eq!(java_double_to_string(1.0e7), "1.0E7");
        assert_eq!(java_double_to_string(1.25e7), "1.25E7");
        assert_eq!(java_double_to_string(f64::NAN), "NaN");
        assert_eq!(java_double_to_string(f64::INFINITY), "Infinity");
        assert_eq!(java_double_to_string(f64::NEG_INFINITY), "-Infinity");
    }

    #[test]
    fn write_java_double_into_matches_java_double_to_string() {
        let cases = [
            (0.0, "0.0"),
            (-0.0, "-0.0"),
            (1.5, "1.5"),
            (60.0, "60.0"),
            (1e-5, "1.0E-5"),
            (-1e-4, "-1.0E-4"),
            (1e8, "1.0E8"),
            (1.25e7, "1.25E7"),
            (4.503599627370496e15, "4.503599627370496E15"),
            (f64::INFINITY, "Infinity"),
            (f64::NEG_INFINITY, "-Infinity"),
            (f64::NAN, "NaN"),
        ];

        for (v, pinned) in cases {
            let expected = java_double_to_string(v);
            assert_eq!(expected, pinned, "pinned mismatch for {v:?}");

            let mut s = String::new();
            write_java_double_into(&mut s, v).unwrap();
            assert_eq!(s, expected, "String mismatch for {v:?}");

            let mut prefixed = "prefix=".to_string();
            write_java_double_into(&mut prefixed, v).unwrap();
            assert_eq!(prefixed, format!("prefix={expected}"));

            let mut stack = crate::types::StackBuf::<32>::new();
            write_java_double_into(&mut stack, v).unwrap();
            assert_eq!(stack.as_str(), expected, "StackBuf mismatch for {v:?}");
        }
    }

    #[test]
    fn vars_variant_by_desc_and_update_variant_by_desc_coherence() {
        // 1. Both var_desc_to_variant and variants populated
        let mut vars_both = Vars::new();
        let mut v_a1 = Variant::new();
        v_a1.description = "A".to_string();
        v_a1.pos_coverage = 3;
        let mut v_a2 = Variant::new();
        v_a2.description = "A".to_string();
        v_a2.pos_coverage = 7;
        let mut v_only_vec = Variant::new();
        v_only_vec.description = "+TT".to_string();
        v_only_vec.pos_coverage = 5;

        vars_both.variants.push(v_a1);
        vars_both.variants.push(v_a2.clone());
        vars_both.variants.push(v_only_vec);
        vars_both.var_desc_to_variant.insert("A".to_string(), v_a2);

        assert_eq!(vars_both.variant_by_desc("A").unwrap().pos_coverage, 7);
        // Missing from non-empty map falls back to rfind on variants
        assert_eq!(vars_both.variant_by_desc("+TT").unwrap().pos_coverage, 5);
        assert!(vars_both.variant_by_desc("-3").is_none());

        let mut updated_a = Variant::new();
        updated_a.description = "A".to_string();
        updated_a.pos_coverage = 42;
        vars_both.update_variant_by_desc("A", updated_a);

        assert_eq!(
            vars_both.var_desc_to_variant.get("A").unwrap().pos_coverage,
            42
        );
        assert_eq!(vars_both.variants[0].pos_coverage, 3);
        assert_eq!(vars_both.variants[1].pos_coverage, 42);
        assert_eq!(vars_both.variant_by_desc("A").unwrap().pos_coverage, 42);

        // 2. Empty var_desc_to_variant (ToVarsBuilder mode): rfind fallback + no map insertion
        let mut vars_vec_only = Vars::new();
        let mut v1 = Variant::new();
        v1.description = "G".to_string();
        v1.pos_coverage = 2;
        let mut v2 = Variant::new();
        v2.description = "G".to_string();
        v2.pos_coverage = 9;
        vars_vec_only.variants.push(v1);
        vars_vec_only.variants.push(v2);

        assert!(vars_vec_only.var_desc_to_variant.is_empty());
        assert_eq!(vars_vec_only.variant_by_desc("G").unwrap().pos_coverage, 9);
        assert!(vars_vec_only.variant_by_desc("C").is_none());

        let mut updated_g = Variant::new();
        updated_g.description = "G".to_string();
        updated_g.pos_coverage = 99;
        vars_vec_only.update_variant_by_desc("G", updated_g);

        assert!(
            vars_vec_only.var_desc_to_variant.is_empty(),
            "update_variant_by_desc must not populate an empty var_desc_to_variant"
        );
        assert_eq!(vars_vec_only.variants[0].pos_coverage, 2);
        assert_eq!(vars_vec_only.variants[1].pos_coverage, 99);
        assert_eq!(vars_vec_only.variant_by_desc("G").unwrap().pos_coverage, 99);
    }

    #[test]
    fn extreme_arithmetic_saturating_mutators_and_min_reads_clamp() {
        let mut var = Variation::new();
        var.fwd = i32::MAX;
        var.rev = i32::MAX;
        var.cnt = i32::MAX;
        var.inc_dir(false);
        var.inc_dir(true);
        var.add_dir(false, 10);
        var.add_dir(true, 10);
        var.add_cnt(false, 10, 30.0, 60, 0.0, 22.5);
        assert_eq!(var.fwd, i32::MAX);
        assert_eq!(var.rev, i32::MAX);
        assert_eq!(var.cnt, i32::MAX);

        var.fwd = i32::MIN;
        var.rev = i32::MIN;
        var.cnt = i32::MIN;
        var.dec_dir(false);
        var.dec_dir(true);
        var.sub_dir(false, 10);
        var.sub_dir(true, 10);
        var.sub_cnt(false, 10, 30.0, 60, 0.0, 22.5);
        assert_eq!(var.fwd, i32::MIN);
        assert_eq!(var.rev, i32::MIN);
        assert_eq!(var.cnt, i32::MIN);

        let v_default = Variant::new();
        assert_eq!(v_default.bias, "0");
        assert_eq!(v_default.bias.capacity(), 4);

        let mut v_dbg = Variant::new();
        v_dbg.start_pos = 10;
        v_dbg.end_pos = 10;
        v_dbg.ref_allele = "A".to_string();
        v_dbg.var_allele = "G".to_string();
        v_dbg.fwd = i32::MAX;
        v_dbg.rev = i32::MAX;
        let rendered = v_dbg.debug_variants_content();
        assert!(rendered.contains(&format!("{}", 2 * i64::from(i32::MAX))));

        let mut cfg = crate::config::Config::default();
        cfg.min_reads = u32::MAX;
        let splice = rustc_hash::FxHashSet::default();
        let mut v_good = Variant::new();
        v_good.ref_allele = "A".to_string();
        v_good.var_allele = "G".to_string();
        v_good.frequency = 0.5;
        v_good.hicnt = 100;
        v_good.mean_position = 20.0;
        v_good.mean_quality = 35.0;
        v_good.hq_lq_ratio = 5.0;
        v_good.mean_mapping_quality = 60.0;
        assert!(
            !v_good.is_good_var(None, "SNV", &splice, &cfg),
            "min_reads = u32::MAX must clamp to i32::MAX instead of wrapping to -1"
        );
        v_good.hicnt = i32::MAX;
        assert!(v_good.is_good_var(None, "SNV", &splice, &cfg));
    }

    #[test]
    fn debug_variants_content_uses_round_half_even() {
        let mut v = Variant::new();
        v.description = "T".to_string();
        v.fwd = 1;
        v.rev = 0;
        v.frequency = 1.0 / 20_000.0; // 5e-5 DecimalFormat("0.0000") underflow tie (M-D1)
        v.bias = "0;1".to_string();
        v.mean_position = 12.25; // HALF_EVEN -> 12.2
        v.pstd = false;
        v.mean_quality = 34.25; // HALF_EVEN -> 34.2
        v.qstd = true;
        v.hi_freq = 1.0 / 20_000.0;
        v.mean_mapping_quality = 60.0;
        v.hq_lq_ratio = 1.0 / 2_000.0; // 5e-4 DecimalFormat("0.000") underflow tie (M-D1)
        assert_eq!(
            v.debug_variants_content(),
            "T:1:F-1:R-0:0.0000:0;1:12.2:0:34.2:1:0.0000:60.0:0.000"
        );
        assert_eq!(
            v.debug_variants_content_compat(false),
            "T:1:F-1:R-0:0.0000:0;1:12.2:0:34.2:1:0.0000:60.0:0.000"
        );
        assert_eq!(
            v.debug_variants_content_compat(true),
            "T:1:F-1:R-0:0.0001:0;1:12.2:0:34.2:1:0.0001:60.0:0.001"
        );
    }

    #[test]
    fn test_wave6_switch35_canonical_left_align_tan2015_and_boundaries() {
        let mut ref_genome = crate::reference::Reference::new();
        // 1-based chr1: 1..=130:
        // 1..=5: "AGCTA", 6: 'N', 7..=8: "AG", 9..=82: 'C' * 74,
        // 83..=102: "CGTACGTACGTACGTACGTA" (20 bp upstream of 103),
        // 103..=112: "TAAGAGAGAA", 113..=132: "TGACTGACTGACTGACTGAC"
        let mut seq = Vec::new();
        seq.extend_from_slice(b"AGCTANAG"); // 1..=8 (pos 6 is 'N', pos 7..=8 is "AG")
        seq.extend_from_slice(&[b'C'; 74]); // 9..=82
        seq.extend_from_slice(b"CGTACGTACGTACGTACGTA"); // 83..=102 (20 bp)
        seq.extend_from_slice(b"TAAGAGAGAA"); // 103..=112: 103=T, 104=A, 105=A, 106=G, 107=A, 108=G, 109=A, 110=G, 111=A, 112=A
        seq.extend_from_slice(b"TGACTGACTGACTGACTGAC"); // 113..=132 (20 bp)
        let chr_len = seq.len() as i32;
        ref_genome
            .loaded_regions
            .push(crate::reference::LoadedRegion {
                chr: "chr1".to_string(),
                sequence_start: 1,
                sequence_end: seq.len() as u32,
            });
        ref_genome.region_sequences.push(seq);

        // (a) Repeat-shifted complex delins at pos=105: ref="AGAGA", alt="GA"
        let mut v_legacy = Variant::new();
        v_legacy.start_pos = 105;
        v_legacy.end_pos = 109;
        v_legacy.ref_allele = "AGAGA".to_string();
        v_legacy.var_allele = "GA".to_string();
        v_legacy.var_type = "Complex".to_string();
        v_legacy.left_seq = "GTACGTACGTACGTACGTATA".get(1..).unwrap().to_string(); // 85..=104 (20 bp ending in TA)
        v_legacy.right_seq = "GAAGTGACTGACTGACTGAC".to_string(); // 110..=129 (20 bp)

        let mut v_with_ref = v_legacy.clone();
        let mut v_fallback = v_legacy.clone();

        v_legacy.adj_complex();
        assert_eq!(
            (
                v_legacy.start_pos,
                v_legacy.ref_allele.as_str(),
                v_legacy.var_allele.as_str()
            ),
            (105, "AGAG", "G"),
            "legacy adj_complex leaves unanchored right-shifted allele"
        );

        v_with_ref.canonical_left_align(Some((&ref_genome, "chr1", chr_len)), true, true);
        assert_eq!(v_with_ref.start_pos, 103);
        assert_eq!(v_with_ref.end_pos, 106);
        assert_eq!(v_with_ref.ref_allele, "TAAG");
        assert_eq!(v_with_ref.var_allele, "T");
        assert_eq!(v_with_ref.var_type, "Deletion");
        assert_eq!(v_with_ref.left_seq, "CGTACGTACGTACGTACGTA"); // exact 83..=102 (20 bp)
        assert_eq!(v_with_ref.right_seq, "AGAGAATGACTGACTGACTG"); // exact 107..=126 (20 bp)

        // Fallback without Reference (`ref_ctx = None`) shifts from initial left_seq / right_seq:
        v_fallback.canonical_left_align(None, true, true);
        assert_eq!(v_fallback.start_pos, 103);
        assert_eq!(v_fallback.end_pos, 106);
        assert_eq!(v_fallback.ref_allele, "TAAG");
        assert_eq!(v_fallback.var_allele, "T");
        assert_eq!(v_fallback.var_type, "Deletion");
        assert_eq!(v_fallback.left_seq, "TACGTACGTACGTACGTA"); // 85..=102 (available 18 bp)

        // (c1) Contig-start pos=1 ("AG" -> "G") stays pos=1, ref="AG", alt="G":
        let mut v_pos1 = Variant::new();
        v_pos1.start_pos = 1;
        v_pos1.end_pos = 2;
        v_pos1.ref_allele = "AG".to_string();
        v_pos1.var_allele = "G".to_string();
        v_pos1.var_type = "Complex".to_string();
        v_pos1.canonical_left_align(Some((&ref_genome, "chr1", chr_len)), true, true);
        assert_eq!(
            (
                v_pos1.start_pos,
                v_pos1.end_pos,
                v_pos1.ref_allele.as_str(),
                v_pos1.var_allele.as_str()
            ),
            (1, 2, "AG", "G")
        );

        // (c2) Upstream 'N' boundary at pos=7 (pos 6 is 'N'): stays pos=7, ref="AG", alt="G" without 'N' anchor:
        let mut v_n_bound = Variant::new();
        v_n_bound.start_pos = 7;
        v_n_bound.end_pos = 8;
        v_n_bound.ref_allele = "AG".to_string();
        v_n_bound.var_allele = "G".to_string();
        v_n_bound.var_type = "Complex".to_string();
        v_n_bound.canonical_left_align(Some((&ref_genome, "chr1", chr_len)), true, true);
        assert_eq!(
            (
                v_n_bound.start_pos,
                v_n_bound.end_pos,
                v_n_bound.ref_allele.as_str(),
                v_n_bound.var_allele.as_str()
            ),
            (7, 8, "AG", "G")
        );

        // (d) Large explicit tandem duplication (4,096 bp rolled across 2,048 bp repeat via VecDeque in O(L + shift))
        //     and post_adj_complex_bounds exact parity with adj_complex():
        let mut big_seq = vec![b'C'; 200];
        let unit = b"ACGT";
        for _ in 0..1_536 {
            big_seq.extend_from_slice(unit); // 6,144 bp of ACGT starting at 1-based pos 201 ('C' anchor at 200)
        }
        big_seq.extend_from_slice(&[b'T'; 64]);
        let mut big_ref = crate::reference::Reference::new();
        big_ref.loaded_regions.push(crate::reference::LoadedRegion {
            chr: "chr1".to_string(),
            sequence_start: 1,
            sequence_end: big_seq.len() as u32,
        });
        big_ref.region_sequences.push(big_seq.clone());
        big_ref
            .reference_sequences
            .insert("chr1".to_string(), big_seq.clone());

        let mut v_big_dup = Variant::new();
        v_big_dup.start_pos = 2_248; // 1-based 'T' inside ACGT tract (200 + 2048 = 2248)
        v_big_dup.end_pos = 2_248;
        let mut alt_dup = Vec::with_capacity(1 + 4_096);
        alt_dup.push(b'T');
        for _ in 0..1_024 {
            alt_dup.extend_from_slice(b"ACGT");
        }
        v_big_dup.ref_allele = "T".to_string();
        v_big_dup.var_allele = String::from_utf8(alt_dup).unwrap();
        v_big_dup.var_type = "Insertion".to_string();
        v_big_dup.canonical_left_align(Some((&big_ref, "chr1", big_seq.len() as i32)), true, true);
        assert_eq!(v_big_dup.start_pos, 200);
        assert_eq!(v_big_dup.end_pos, 200);
        assert_eq!(v_big_dup.ref_allele, "C");
        assert_eq!(v_big_dup.var_allele.len(), 1 + 4_096);
        assert!(v_big_dup.var_allele.starts_with("CACGT"));

        let mut v_cpx = Variant::new();
        v_cpx.start_pos = 310;
        v_cpx.end_pos = 317;
        v_cpx.ref_allele = "AACGTTGG".to_string();
        v_cpx.var_allele = "AACTGG".to_string();
        v_cpx.var_type = "Complex".to_string();
        let bounds = v_cpx.post_adj_complex_bounds();
        v_cpx.adj_complex();
        assert_eq!(bounds, (v_cpx.start_pos, v_cpx.end_pos));
    }

    #[test]
    fn pr1_lane2_f08_overlap_rd_strand_clamp_prevents_reverse_starvation() {
        let run_case = |fwd: i32, rev: i32, agreed: u32| -> (i32, i32) {
            let mut vd = VariationData::new();
            let v = get_variation(&mut vd.non_insertion_variants, 100, "C");
            v.cnt = fwd + rev;
            v.fwd = fwd;
            v.rev = rev;
            v.overlap_agreed_pairs = agreed;
            vd.finalize_overlap_strand_rebalance();
            let out = vd
                .non_insertion_variants
                .get(&100)
                .unwrap()
                .map
                .get("C")
                .unwrap();
            (out.fwd, out.rev)
        };

        // 10 agreed overlapping FR pairs minus 8 realigned reverse reads -> 2 rev left -> 1,1 (not 2,0)
        assert_eq!(run_case(0, 2, 10), (1, 1));
        // 1 surviving reverse read (SEQC2 HCC1395 chr9:137284857 & chr22:50184923) -> 0,1 (not 1,0)
        assert_eq!(run_case(0, 1, 10), (0, 1));
        // 1 fwd + 1 rev surviving (SEQC2 HCC1395 chr7:151240291) -> 1,1 (not 2,0)
        assert_eq!(run_case(1, 1, 6), (1, 1));
        // 3 surviving reverse reads -> 1,2 (not 3,0)
        assert_eq!(run_case(0, 3, 10), (1, 2));
        // Unsubtracted 10 agreed pairs -> 5,5
        assert_eq!(run_case(0, 10, 10), (5, 5));
    }

    #[test]
    fn pr1_lane2_s03_normalize_postprocess_propagates_refresh_var_type() {
        let mut v_keep = Variant::new();
        v_keep.start_pos = 50;
        v_keep.end_pos = 53;
        v_keep.ref_allele = "AACG".to_string();
        v_keep.var_allele = "AG".to_string();
        v_keep.var_type = "Complex".to_string();
        v_keep.normalize_postprocess(None, true, false, false);
        assert_eq!(v_keep.ref_allele, "AAC");
        assert_eq!(v_keep.var_allele, "A");
        assert_eq!(
            v_keep.var_type, "Complex",
            "refresh_var_type=false must not overwrite var_type inside canonical_left_align"
        );

        let mut v_refresh = Variant::new();
        v_refresh.start_pos = 50;
        v_refresh.end_pos = 53;
        v_refresh.ref_allele = "AACG".to_string();
        v_refresh.var_allele = "AG".to_string();
        v_refresh.var_type = "Complex".to_string();
        v_refresh.normalize_postprocess(None, true, true, false);
        assert_eq!(v_refresh.var_type, "Deletion");
    }

    /// Real-data provenance:
    /// - ENA `PRJNA412416` `SRR6109255` (`PF1` CRISPR-DS *TP53* capture) `fgumi 0.9.0` duplex
    ///   consensus locus `chr17:7669304 A>T` (`aD >= 1 && bD >= 1` -> `ReadOrientation::DuplexBalanced`
    ///   accumulating `Variation::duplex_cnt`) and FDA `SEQC2` `FFX_IL_T_24h_1` FFPE `C>T`
    ///   orientation-skewed read pairs (`ReadOrientation::F1R2` / `ReadOrientation::F2R1`).
    #[test]
    fn v120_read_orientation_and_variation_variant_orientation_fields_contract() {
        assert_eq!(ReadOrientation::default(), ReadOrientation::Unpaired);
        assert_eq!(std::mem::size_of::<ReadOrientation>(), 1);
        assert_eq!(ReadOrientation::Unpaired as u8, 0);
        assert_eq!(ReadOrientation::F1R2 as u8, 1);
        assert_eq!(ReadOrientation::F2R1 as u8, 2);
        assert_eq!(ReadOrientation::DuplexBalanced as u8, 3);

        let var_new = Variation::new();
        assert_eq!((var_new.f1r2, var_new.f2r1, var_new.duplex_cnt), (0, 0, 0));
        let var_def = Variation::default();
        assert_eq!((var_def.f1r2, var_def.f2r1, var_def.duplex_cnt), (0, 0, 0));

        let v_new = Variant::new();
        assert_eq!(
            (v_new.f1r2, v_new.f2r1, v_new.ref_f1r2, v_new.ref_f2r1),
            (0, 0, 0, 0)
        );
        let v_def = Variant::default();
        assert_eq!(
            (v_def.f1r2, v_def.f2r1, v_def.ref_f1r2, v_def.ref_f2r1),
            (0, 0, 0, 0)
        );
        let v_int = Variant::empty_internal();
        assert_eq!(
            (v_int.f1r2, v_int.f2r1, v_int.ref_f1r2, v_int.ref_f2r1),
            (0, 0, 0, 0)
        );

        let mut noisy = Variant::new();
        noisy.pos_coverage = 2;
        noisy.total_pos_cov = 52;
        noisy.fwd = 2;
        noisy.f1r2 = 2;
        noisy.f2r1 = 0;
        noisy.ref_f1r2 = 25;
        noisy.ref_f2r1 = 25;
        noisy.mean_quality = 4.0;
        noisy.frequency = 0.0385;
        assert!(noisy.is_noise(22.5, 0.05));
        assert_eq!(noisy.pos_coverage, 0);
        assert_eq!((noisy.f1r2, noisy.f2r1), (0, 0));
        assert_eq!((noisy.ref_f1r2, noisy.ref_f2r1), (25, 25));
    }

    /// Real-data provenance:
    /// - Observed read-position (`tp = [14, 38, 61, 22, 49]`) and Phred base-quality
    ///   (`qual = [37.0, 35.0, 39.0, 33.0, 37.0]`) observations from NIST GIAB `HG002`
    ///   `GM24385` STAR GRCh38 spliced mRNA-Seq exonic alignments and `PRJNA412416`
    ///   `SRR6109255` *TP53* duplex consensus (`duplex_cnt`).
    #[test]
    fn v120_wave8_welford_push_pos_qual_and_variant_sd_duplex_fields_contract() {
        let var_zero = Variation::new();
        assert_eq!((var_zero.p_m2, var_zero.q_m2), (0.0, 0.0));
        let var_def = Variation::default();
        assert_eq!((var_def.p_m2, var_def.q_m2), (0.0, 0.0));

        // 1-observation Welford state: M2 == 0.0
        let mut single = Variation::new();
        single.cnt = 1;
        single.push_pos_qual(42.0, 37.0);
        assert_eq!(
            (single.pmean, single.qmean, single.p_m2, single.q_m2),
            (42.0, 37.0, 0.0, 0.0)
        );

        // Constant-observation Welford state: M2 == 0.0
        let mut constant = Variation::new();
        for _ in 0..4 {
            constant.cnt += 1;
            constant.push_pos_qual(25.0, 37.0);
        }
        assert_eq!(
            (constant.pmean, constant.qmean, constant.p_m2, constant.q_m2),
            (100.0, 148.0, 0.0, 0.0)
        );

        // Multi-read Welford state via Variation::add_cnt vs exact two-pass sum of squares
        let obs = [
            (14_i32, 37.0_f64),
            (38, 35.0),
            (61, 39.0),
            (22, 33.0),
            (49, 37.0),
        ];
        let mut welford = Variation::new();
        for &(rp, bq) in &obs {
            welford.add_cnt(false, rp, bq, 60, 0.0, 22.5);
        }
        let n = obs.len() as f64;
        let mean_p: f64 = obs.iter().map(|&(p, _)| f64::from(p)).sum::<f64>() / n;
        let mean_q: f64 = obs.iter().map(|&(_, q)| q).sum::<f64>() / n;
        let want_p_m2: f64 = obs
            .iter()
            .map(|&(p, _)| (f64::from(p) - mean_p).powi(2))
            .sum();
        let want_q_m2: f64 = obs.iter().map(|&(_, q)| (q - mean_q).powi(2)).sum();
        assert!((welford.pmean - mean_p * n).abs() < 1e-12);
        assert!((welford.qmean - mean_q * n).abs() < 1e-12);
        assert!((welford.p_m2 - want_p_m2).abs() < 1e-11);
        assert!((welford.q_m2 - want_q_m2).abs() < 1e-11);

        // reset_counts_compat(false) preserves p_m2/q_m2; reset_counts_compat(true) clears them
        let mut vj_rst = welford.clone();
        vj_rst.reset_counts_compat(false);
        assert_eq!(vj_rst.cnt, 0);
        assert!(vj_rst.p_m2 > 0.0 && vj_rst.q_m2 > 0.0);

        let mut compat_rst = welford;
        compat_rst.reset_counts_compat(true);
        assert_eq!(
            (compat_rst.cnt, compat_rst.p_m2, compat_rst.q_m2),
            (0, 0.0, 0.0)
        );

        // Variant::{pstd_sd, qstd_sd, duplex_cnt} initialization & is_noise reset
        for v in [
            Variant::new(),
            Variant::default(),
            Variant::empty_internal(),
        ] {
            assert_eq!((v.pstd_sd, v.qstd_sd, v.duplex_cnt), (0.0, 0.0, 0));
        }
        let mut noisy = Variant::new();
        noisy.pos_coverage = 2;
        noisy.total_pos_cov = 50;
        noisy.duplex_cnt = 2;
        noisy.mean_quality = 4.0;
        noisy.frequency = 0.04;
        assert!(noisy.is_noise(22.5, 0.05));
        assert_eq!(noisy.duplex_cnt, 0);

        // Verify all 6 staged spliced RNA-Seq SAM groups in fixtures/v120/v120_real_loci.tsv.gz
        // shift within their REF windows and parse cleanly through noodles::sam::io::Reader.
        use std::io::Read as _;
        let gz_path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../../fixtures/v120/v120_real_loci.tsv.gz");
        let gz_file = std::fs::File::open(&gz_path).expect("open v120_real_loci.tsv.gz");
        let mut raw_tsv = String::new();
        flate2::read::GzDecoder::new(gz_file)
            .read_to_string(&mut raw_tsv)
            .expect("gunzip v120_real_loci.tsv.gz");
        let mut refs = std::collections::HashMap::new();
        let mut sams: std::collections::HashMap<&str, Vec<&str>> = std::collections::HashMap::new();
        for ln in raw_tsv.lines() {
            if let Some(rest) = ln.strip_prefix("REF\t") {
                let p: Vec<&str> = rest.splitn(5, '\t').collect();
                let s1: usize = p[2].parse().unwrap();
                let e1: usize = p[3].parse().unwrap();
                assert_eq!(p[4].len(), e1 - s1 + 1);
                refs.insert(p[0], (p[1], s1, e1, p[4].len()));
            } else if let Some(rest) = ln.strip_prefix("SAM\t") {
                let (grp, sam_ln) = rest.split_once('\t').unwrap();
                sams.entry(grp).or_default().push(sam_ln);
            }
        }
        for (ref_key, sam_key, min_rows) in [
            ("rna_s6a_90534538", "rna_s6a_90534538", 3usize),
            ("npe_tcov_140380287", "npe_tcov_140380287", 50),
            ("hg002_star_rnaseq", "gm24385_rnaseq_10652589", 8),
            ("hg002_star_rnaseq", "gm26105_rnaseq_10652589", 24),
            ("hg002_star_rnaseq", "gm24385_rnaseq_10623102", 40),
            ("hg002_star_rnaseq", "gm26105_rnaseq_10623102", 30),
        ] {
            let &(chrom, s1, e1, ref_len) = refs.get(ref_key).expect("missing RNA REF group");
            let rows = sams.get(sam_key).expect("missing RNA SAM group");
            assert!(rows.len() >= min_rows, "{sam_key} count {}", rows.len());
            let offset = s1 - 1;
            let mut sam_txt =
                format!("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:{chrom}\tLN:{ref_len}\n");
            let mut rgs = std::collections::BTreeSet::new();
            for &r in rows {
                for tok in r.split('\t').skip(11) {
                    if let Some(rg) = tok.strip_prefix("RG:Z:") {
                        if rgs.insert(rg) {
                            sam_txt.push_str(&format!("@RG\tID:{rg}\tSM:RNA\n"));
                        }
                    }
                }
            }
            for &r in rows {
                let mut cols: Vec<String> = r.split('\t').map(str::to_string).collect();
                let pos_g: usize = cols[3].parse().unwrap();
                assert!(pos_g >= s1 && pos_g <= e1);
                cols[3] = (pos_g - offset).to_string();
                let pnext: usize = cols[7].parse().unwrap_or(0);
                if pnext > 0 {
                    cols[7] = pnext.saturating_sub(offset).clamp(1, ref_len).to_string();
                }
                sam_txt.push_str(&cols.join("\t"));
                sam_txt.push('\n');
            }
            let mut rdr = noodles::sam::io::Reader::new(std::io::Cursor::new(sam_txt.into_bytes()));
            let hdr = rdr.read_header().expect("valid SAM header");
            let mut parsed = 0usize;
            let mut spliced = 0usize;
            for rec_res in rdr.record_bufs(&hdr) {
                let rec = rec_res.expect("valid RNA SAM record");
                let start = rec.alignment_start().unwrap().get();
                let span = rec.cigar().alignment_span().max(1);
                assert!(start + span - 1 <= ref_len, "{sam_key} span overflow");
                if rec
                    .cigar()
                    .as_ref()
                    .iter()
                    .any(|op| op.kind() == noodles::sam::alignment::record::cigar::op::Kind::Skip)
                {
                    spliced += 1;
                }
                parsed += 1;
            }
            assert_eq!(parsed, rows.len());
            assert!(spliced > 0, "expected spliced Skip (N) reads in {sam_key}");
        }
    }

    /// Real-data provenance: GIAB `HG002` GRCh38 `2x250` `chr20:19263033` `+TG` read-position
    /// and Phred-quality observations (`(tp, qual)` tuples `(42, 37.0)`, `(78, 39.0)`,
    /// `(96, 38.0)`, `(115, 39.0)`).
    #[test]
    fn wave8_switch48_sub_cnt_inverse_welford_downdate() {
        let obs: [(i32, f64); 4] = [(42, 37.0), (78, 39.0), (96, 38.0), (115, 39.0)];
        let mut var = Variation::new();
        for &(tp, q) in &obs {
            var.add_cnt(false, tp, q, 70, 1.0, 22.5);
        }

        // Remove interior observation (78, 39.0) -> remaining [(42, 37.0), (96, 38.0), (115, 39.0)]
        var.sub_cnt(false, 78, 39.0, 70, 1.0, 22.5);
        let rem3: [(f64, f64); 3] = [(42.0, 37.0), (96.0, 38.0), (115.0, 39.0)];
        let mean_p3 = rem3.iter().map(|&(p, _)| p).sum::<f64>() / 3.0;
        let mean_q3 = rem3.iter().map(|&(_, q)| q).sum::<f64>() / 3.0;
        let want_pm2_3: f64 = rem3.iter().map(|&(p, _)| (p - mean_p3).powi(2)).sum();
        let want_qm2_3: f64 = rem3.iter().map(|&(_, q)| (q - mean_q3).powi(2)).sum();
        assert_eq!(var.cnt, 3);
        assert!(
            (var.p_m2 - want_pm2_3).abs() < 1e-10,
            "got p_m2={}, want {want_pm2_3}",
            var.p_m2
        );
        assert!(
            (var.q_m2 - want_qm2_3).abs() < 1e-10,
            "got q_m2={}, want {want_qm2_3}",
            var.q_m2
        );

        // Remove (115, 39.0) -> remaining [(42, 37.0), (96, 38.0)]
        var.sub_cnt(false, 115, 39.0, 70, 1.0, 22.5);
        let want_pm2_2 = (42.0_f64 - 69.0).powi(2) + (96.0_f64 - 69.0).powi(2);
        let want_qm2_2 = (37.0_f64 - 37.5).powi(2) + (38.0_f64 - 37.5).powi(2);
        assert_eq!(var.cnt, 2);
        assert!((var.p_m2 - want_pm2_2).abs() < 1e-10);
        assert!((var.q_m2 - want_qm2_2).abs() < 1e-10);

        // Removing down to cnt == 1 and cnt == 0 must clamp p_m2 and q_m2 to exact 0.0
        var.sub_cnt(false, 96, 38.0, 70, 1.0, 22.5);
        assert_eq!((var.cnt, var.p_m2, var.q_m2), (1, 0.0, 0.0));
        var.sub_cnt(false, 42, 37.0, 70, 1.0, 22.5);
        assert_eq!((var.cnt, var.p_m2, var.q_m2), (0, 0.0, 0.0));
    }

    /// Real-data provenance: Wave C `PhaseSetCounts` commutativity & Misra–Gries / min-slot eviction
    /// on NIST GIAB `HG002` HiFi phase block `PS=8903002` (`hg002_hifi_hp_10990681` in
    /// `fixtures/v120/v120_real_loci.tsv.gz`) preceded by 3 singleton chimeric phase sets.
    #[test]
    fn wavec_phase_set_counts_merge_commutativity_and_observe_dominant_retention() {
        // 1. `observe`: 3 singleton phase sets followed by 20 reads of `PS=8903002` must retain `8903002`
        //    with `dom_ps >= 0.85`!
        let mut ps_stream = PhaseSetCounts::new();
        for noisy_ps in [10u32, 20, 30] {
            ps_stream.observe(noisy_ps);
        }
        for _ in 0..20 {
            ps_stream.observe(8_903_002);
        }
        let (hps_s, dom_s) = ps_stream.resolve_dominant(23);
        assert_eq!(hps_s, 8_903_002);
        assert!(
            dom_s >= 0.85,
            "20/23 reads at PS=8903002 after 3 singletons must resolve dom_ps >= 0.85, got {dom_s}"
        );

        // 2. `merge`: must be strictly commutative (`a.merge(&b) == b.merge(&a)`) even across 4+ distinct PS IDs!
        let mut a = PhaseSetCounts::new();
        a.observe(10);
        a.observe(20);
        a.observe(30);
        let mut b = PhaseSetCounts::new();
        for _ in 0..20 {
            b.observe(8_903_002);
        }
        let mut ab = a;
        ab.merge(&b);
        let mut ba = b;
        ba.merge(&a);
        assert_eq!(ab, ba, "PhaseSetCounts::merge must be commutative");
        let (hps_m, dom_m) = ab.resolve_dominant(23);
        assert_eq!(hps_m, 8_903_002);
        assert!(
            dom_m >= 0.85,
            "merged dom_ps must stay >= 0.85, got {dom_m}"
        );
    }

    /// Real-data provenance: `HG008 C15-D3` Revio HiFi somatic `INS:ME` loci from
    /// `p4_rca/rca-hifi-ont-bnd.md` — `SV_80` (`chr10:25515229 +587 bp`, L1 3' poly-A
    /// `MSI=86.0`, `MSILEN=1`, `AF=0.2286 <= mfreq=0.25`) and `SV_100` (`chr12:16630818
    /// +268 bp`, `MSI=118.0`, `MSILEN=1`, `AF=0.2100 <= mfreq=0.25`).
    ///
    /// Verifies LR-A1:
    /// 1. Under `--sv=local|graph|full` (`SvMode::is_new_engine() && !no_sv`), structural
    ///    indels (`|REF - ALT| >= 30`) and symbolic `<...>` SVs are exempt from the short-indel
    ///    `mfreq`/`nmfreq` MSI pre-filter in `Variant::is_good_var`, while `< 30 bp` indels
    ///    and other quality/MAPQ/AF gates remain strictly enforced.
    /// 2. Under `--sv` omitted (`SvMode::Legacy`, both `--compat=vardictjava` and `--compat=off`),
    ///    `SvMode::Off`, or `no_sv = true`, `is_good_var` stays 100% unchanged.
    #[test]
    fn lr_a1_sv_mode_exempts_structural_indels_from_msi_prefilter_and_keeps_legacy_unchanged() {
        let splice = rustc_hash::FxHashSet::default();
        let mk_var = |ref_a: String, var_a: String, freq: f64, msi: f64, msint: i32| {
            let mut v = Variant::new();
            v.start_pos = 25_515_229;
            v.end_pos = 25_515_229;
            v.ref_allele = ref_a;
            v.var_allele = var_a;
            v.frequency = freq;
            v.hicnt = 16;
            v.pos_coverage = 16;
            v.total_pos_cov = 70;
            v.mean_position = 1500.0;
            v.mean_quality = 39.0;
            v.mean_mapping_quality = 60.0;
            v.hq_lq_ratio = 16.0;
            v.msi = msi;
            v.msint = msint;
            v
        };

        // HG008 C15-D3 SV_80 (+587 bp INS:ME, MSI=86.0, msint=1, AF=0.2286 <= 0.25)
        let sv80 = mk_var(
            "A".to_string(),
            format!("A{}", "T".repeat(587)),
            0.2286,
            86.0,
            1,
        );
        // HG008 C15-D3 SV_100 (+268 bp INS:ME, MSI=118.0, msint=1, AF=0.2100 <= 0.25)
        let sv100 = mk_var(
            "C".to_string(),
            format!("C{}", "A".repeat(268)),
            0.2100,
            118.0,
            1,
        );
        // Exact 30 bp deletion with dinucleotide MSI >= 12 (nmfreq=0.10)
        let del30_nm = mk_var(
            format!("G{}", "AT".repeat(15)),
            "G".to_string(),
            0.08,
            14.0,
            2,
        );
        // Symbolic <INS> with high monomer MSI
        let sym_ins = mk_var("A".to_string(), "<INS>".to_string(), 0.20, 40.0, 1);
        // 29 bp short indel (< 30 bp boundary) must NEVER be exempted even under --sv=full
        let short29 = mk_var(
            "A".to_string(),
            format!("A{}", "A".repeat(29)),
            0.20,
            29.0,
            1,
        );

        // 1. Legacy (--sv omitted) under BOTH default compat and --compat=off, plus SvMode::Off
        //    and no_sv=true: 100% unchanged (all rejected by mfreq/nmfreq MSI pre-filter).
        for (sv_mode, compat, no_sv) in [
            (
                crate::config::SvMode::Legacy,
                crate::config::COMPAT_VARDICTJAVA_1_8_3,
                false,
            ),
            (
                crate::config::SvMode::Legacy,
                crate::config::COMPAT_OFF,
                false,
            ),
            (crate::config::SvMode::Off, crate::config::COMPAT_OFF, true),
            (crate::config::SvMode::Full, crate::config::COMPAT_OFF, true),
        ] {
            let mut cfg = crate::config::Config::default();
            cfg.sv_mode = sv_mode;
            cfg.compat = compat;
            cfg.no_sv = no_sv;
            assert!(
                !sv80.is_good_var(None, "", &splice, &cfg),
                "SV_80 must stay rejected when sv_mode={sv_mode:?}, no_sv={no_sv}"
            );
            assert!(
                !sv100.is_good_var(None, "", &splice, &cfg),
                "SV_100 must stay rejected when sv_mode={sv_mode:?}, no_sv={no_sv}"
            );
            assert!(
                !del30_nm.is_good_var(None, "", &splice, &cfg),
                "30bp DEL nmfreq must stay rejected when sv_mode={sv_mode:?}, no_sv={no_sv}"
            );
            assert!(
                !sym_ins.is_good_var(None, "", &splice, &cfg),
                "symbolic <INS> must stay rejected when sv_mode={sv_mode:?}, no_sv={no_sv}"
            );
            assert!(
                !short29.is_good_var(None, "", &splice, &cfg),
                "29bp indel must stay rejected when sv_mode={sv_mode:?}, no_sv={no_sv}"
            );
        }

        // 2. Active unified SV engine (--sv=local|graph|full, no_sv=false): rescues SV_80,
        //    SV_100, 30bp DEL, and symbolic <INS>, while keeping 29bp indel rejected and
        //    non-MSI quality/MAPQ gates intact.
        for sv_mode in [
            crate::config::SvMode::Local,
            crate::config::SvMode::Graph,
            crate::config::SvMode::Full,
        ] {
            let mut cfg = crate::config::Config::default();
            cfg.compat = crate::config::COMPAT_OFF;
            cfg.sv_mode = sv_mode;
            cfg.no_sv = false;

            assert!(
                sv80.is_good_var(None, "", &splice, &cfg),
                "SV_80 (+587bp, MSI=86, AF=0.2286) must be rescued under --sv={sv_mode}"
            );
            assert!(
                sv100.is_good_var(None, "", &splice, &cfg),
                "SV_100 (+268bp, MSI=118, AF=0.2100) must be rescued under --sv={sv_mode}"
            );
            assert!(
                del30_nm.is_good_var(None, "", &splice, &cfg),
                "30bp DEL (MSI=14, msint=2, AF=0.08) must be rescued under --sv={sv_mode}"
            );
            assert!(
                sym_ins.is_good_var(None, "", &splice, &cfg),
                "symbolic <INS> (MSI=40, AF=0.20) must be rescued under --sv={sv_mode}"
            );
            assert!(
                !short29.is_good_var(None, "", &splice, &cfg),
                "29bp short indel (< 30bp) must remain filtered by MSI under --sv={sv_mode}"
            );

            // Non-MSI gates (e.g. out_mapq, base_qual) still filter bad structural indels.
            let mut low_mapq_sv80 = sv80.clone();
            low_mapq_sv80.mean_mapping_quality = 1.0;
            cfg.out_mapq = 10.0;
            assert!(
                !low_mapq_sv80.is_good_var(None, "", &splice, &cfg),
                "low-MAPQ structural indel must still fail out_mapq under --sv={sv_mode}"
            );
        }
    }

    /// Real-data provenance:
    /// - NIST GIAB `HG008` PacBio Revio HiFi tumor CRAM
    ///   (`P10/C15-D3_HG008_Revio_HiFi_T_106x.cram`, GRCh38 `chr1:30923 G>T`, `--preset hifi`):
    ///   verbatim 16 ALT-supporting CCS reads (`15 x Q40 + 1 x Q35`, with
    ///   `m84101_240226_232018_s3/230362263/ccs` at index `11`, `tp = 2115`, `Phred = 35`),
    ///   whose exact sample quality SD is $\sqrt{375 / 240} = 1.25$ (an exact halfway tie at
    ///   1 decimal place that rounds to `1.2` under banker's rounding, whereas order-dependent
    ///   IEEE-754 Welford division at index `11` drifted 1 ULP to `1.2500000000000004 -> 1.3`).
    #[test]
    fn issue230_switch48_exact_integer_moments_hg008_chr1_30923_permutations_and_invariants() {
        use crate::types::round_half_even_compat;

        assert_eq!(
            std::mem::align_of::<Variation>(),
            8,
            "Variation alignment must remain 8 bytes (no 16-byte u128 padding)"
        );
        assert_eq!(
            std::mem::size_of::<Variation>(),
            208,
            "Variation size must remain compact at 208 bytes (8-byte aligned)"
        );
        assert_eq!(
            std::mem::size_of::<VariationEntries>(),
            232,
            "VariationEntries size must remain compact at 232 bytes (niche-tagged, unboxed Many(IndexMap) fits within One)"
        );
        assert_eq!(
            Variation::exact_nonneg_int(2.0_f64.powi(64), u64::MAX),
            None,
            "2^64 must be rejected instead of saturating to u64::MAX"
        );
        assert_eq!(
            Variation::exact_nonneg_int(f64::from(u32::MAX), Variation::MAX_EXACT_POS_INT),
            Some(u64::from(u32::MAX))
        );

        // Verbatim 16 ALT-supporting reads at chr1:30923 G>T from C15-D3_HG008_Revio_HiFi_T_106x.cram:
        // (qname, is_reverse, mapq, tp, phred, adjusted_nm)
        let hg008_reads: [(&str, bool, i32, i32, f64, f64); 16] = [
            (
                "m84101_240226_212100_s2/164299262/ccs",
                false,
                13,
                9_512,
                40.0,
                183.0,
            ),
            (
                "m84101_240226_232018_s3/81203273/ccs",
                false,
                15,
                9_731,
                40.0,
                194.0,
            ),
            (
                "m84101_240226_232018_s3/92538648/ccs",
                true,
                11,
                2_441,
                40.0,
                158.0,
            ),
            (
                "m84101_240226_232018_s3/206113920/ccs",
                true,
                10,
                5_879,
                40.0,
                175.0,
            ),
            (
                "m84101_240226_232018_s3/121050150/ccs",
                true,
                10,
                1_639,
                40.0,
                165.0,
            ),
            (
                "m84101_240226_212100_s2/132843674/ccs",
                false,
                12,
                1_965,
                40.0,
                160.0,
            ),
            (
                "m84101_240226_232018_s3/60098119/ccs",
                false,
                13,
                2_416,
                40.0,
                161.0,
            ),
            (
                "m84101_240226_232018_s3/43587070/ccs",
                false,
                13,
                142,
                40.0,
                153.0,
            ),
            (
                "m84101_240226_232018_s3/124850809/ccs",
                false,
                11,
                4_246,
                40.0,
                164.0,
            ),
            (
                "m84101_240226_232018_s3/103284950/ccs",
                true,
                12,
                1_106,
                40.0,
                157.0,
            ),
            (
                "m84101_240226_232018_s3/181012677/ccs",
                true,
                14,
                2_168,
                40.0,
                161.0,
            ),
            (
                "m84101_240226_232018_s3/230362263/ccs",
                true,
                11,
                2_115,
                35.0,
                161.0,
            ),
            (
                "m84101_240226_212100_s2/160433762/ccs",
                false,
                10,
                1_405,
                40.0,
                158.0,
            ),
            (
                "m84101_240226_232018_s3/65538886/ccs",
                false,
                10,
                3_856,
                40.0,
                164.0,
            ),
            (
                "m84101_240226_232018_s3/235607661/ccs",
                true,
                10,
                3_084,
                40.0,
                161.0,
            ),
            (
                "m84101_240226_212100_s2/229837042/ccs",
                false,
                12,
                182,
                40.0,
                34.0,
            ),
        ];
        assert_eq!(hg008_reads[11].0, "m84101_240226_232018_s3/230362263/ccs");
        assert_eq!(hg008_reads[11].4, 35.0);

        let q35_read = hg008_reads[11];
        let q40_reads: Vec<_> = hg008_reads
            .iter()
            .enumerate()
            .filter_map(|(i, &r)| (i != 11).then_some(r))
            .collect();
        assert_eq!(q40_reads.len(), 15);

        // 1. All 16 insertion slots for the sole Q35 read must yield exact 1.25 -> 1.2 and bit-identical PSTD SD.
        let mut ref_pstd_bits = None;
        for slot in 0..16usize {
            let mut ordered = Vec::with_capacity(16);
            ordered.extend_from_slice(&q40_reads[..slot]);
            ordered.push(q35_read);
            ordered.extend_from_slice(&q40_reads[slot..]);

            let mut var = Variation::new();
            for &(_, rev, mq, tp, bq, nm) in &ordered {
                var.add_cnt(rev, tp, bq, mq, nm, 20.0);
            }
            assert!(var.is_p_exact_valid() && var.is_q_exact_valid());
            assert_eq!(var.q_sum_int, 635);
            assert_eq!(var.q_sq_int, 25_225);
            let qsd = var.sample_qstd_sd();
            assert_eq!(qsd, 1.25, "slot {slot} must produce exact 1.25, got {qsd}");
            assert_eq!(
                round_half_even_compat(qsd, 1, true),
                1.2,
                "slot {slot} half-even rounding must stay 1.2"
            );
            let psd_bits = var.sample_pstd_sd().to_bits();
            if let Some(exp_bits) = ref_pstd_bits {
                assert_eq!(psd_bits, exp_bits, "PSTD SD bits differed at slot {slot}");
            } else {
                ref_pstd_bits = Some(psd_bits);
            }
        }

        // 2. Single-read pop_pos_qual (sub_cnt) round-trip down to 1 and 0, plus non-subset fallback.
        let mut pop_var = Variation::new();
        for &(_, rev, mq, tp, bq, nm) in &hg008_reads {
            pop_var.add_cnt(rev, tp, bq, mq, nm, 20.0);
        }
        pop_var.sub_cnt(
            q35_read.1, q35_read.3, q35_read.4, q35_read.2, q35_read.5, 20.0,
        );
        assert_eq!(pop_var.cnt, 15);
        assert!(pop_var.is_p_exact_valid() && pop_var.is_q_exact_valid());
        assert_eq!(pop_var.sample_qstd_sd(), 0.0);
        for &(_, rev, mq, tp, bq, nm) in &q40_reads {
            pop_var.sub_cnt(rev, tp, bq, mq, nm, 20.0);
        }
        assert!(pop_var.is_p_exact_empty() && pop_var.is_q_exact_empty());

        // 3. cnt = 50_000 (exceeds 46_341 i32::MAX sqrt threshold) and ONT-UL pos >= 5_000_000 (u128 p_sq_int).
        let mut deep_ul = Variation::new();
        for _ in 0..25_000 {
            deep_ul.add_cnt(false, 5_000_000, 35.0, 60, 0.0, 20.0);
            deep_ul.add_cnt(true, 5_000_200, 40.0, 60, 0.0, 20.0);
        }
        assert_eq!(deep_ul.cnt, 50_000);
        assert!(deep_ul.is_p_exact_valid() && deep_ul.is_q_exact_valid());
        let want_ul_psd = (500_000_000.0_f64 / 49_999.0_f64).sqrt();
        let want_ul_qsd = (312_500.0_f64 / 49_999.0_f64).sqrt();
        assert!((deep_ul.sample_pstd_sd() - want_ul_psd).abs() < 1e-12);
        assert!((deep_ul.sample_qstd_sd() - want_ul_qsd).abs() < 1e-12);

        // Exercise high u64 word of p_sq_int ([lo, hi] where hi > 0: 50_000 * 25_000_000^2 > u64::MAX).
        let mut hi_word_ul = Variation::new();
        for _ in 0..25_000 {
            hi_word_ul.add_cnt(false, 25_000_000, 35.0, 60, 0.0, 20.0);
            hi_word_ul.add_cnt(true, 25_000_200, 40.0, 60, 0.0, 20.0);
        }
        assert!(hi_word_ul.p_sq_u128() > u128::from(u64::MAX));
        assert_ne!(hi_word_ul.p_sq_int[1], 0);
        assert!((hi_word_ul.sample_pstd_sd() - want_ul_psd).abs() < 1e-12);

        // 4. Fractional tmpq = 119.0 / 3.0 transition keeps p_int_exact == true while transitioning q_int_exact -> false.
        let mut frac_var = Variation::new();
        let init_obs = [(2_441_i32, 40.0_f64), (5_879, 35.0), (1_639, 40.0)];
        for &(tp, bq) in &init_obs {
            frac_var.cnt += 1;
            frac_var.push_pos_qual(f64::from(tp), bq);
        }
        assert!(frac_var.is_p_exact_valid() && frac_var.is_q_exact_valid());
        let frac_q = 119.0 / 3.0;
        frac_var.cnt += 1;
        frac_var.push_pos_qual(1_965.0, frac_q);
        assert!(
            frac_var.is_p_exact_valid(),
            "integer read_pos must remain exact after fractional tmpq"
        );
        assert!(
            !frac_var.q_int_exact && !frac_var.is_q_exact_valid(),
            "fractional tmpq must transition q_int_exact -> false"
        );
        let all_qs = [40.0, 35.0, 40.0, frac_q];
        let q_bar = all_qs.iter().sum::<f64>() / 4.0;
        let want_qm2: f64 = all_qs.iter().map(|&q| (q - q_bar).powi(2)).sum();
        assert!((frac_var.q_m2 - want_qm2).abs() < 1e-11);
        assert!((frac_var.sample_qstd_sd() - (want_qm2 / 3.0).sqrt()).abs() < 1e-12);

        // 5. reset_counts_compat(false) invalidates exact flags; reset_counts_compat(true) restores clean empty exactness.
        let mut rst_false = Variation::new();
        rst_false.add_cnt(false, 2_441, 40.0, 11, 158.0, 20.0);
        rst_false.add_cnt(true, 2_115, 35.0, 11, 161.0, 20.0);
        rst_false.reset_counts_compat(false);
        assert_eq!(rst_false.cnt, 0);
        assert!(!rst_false.p_int_exact && !rst_false.q_int_exact);
        rst_false.add_cnt(false, 1_405, 40.0, 10, 158.0, 20.0);
        assert!(!rst_false.p_int_exact && !rst_false.q_int_exact);

        let mut rst_true = rst_false;
        rst_true.reset_counts_compat(true);
        assert!(rst_true.is_p_exact_empty() && rst_true.is_q_exact_empty());
        rst_true.add_cnt(false, 2_441, 40.0, 11, 158.0, 20.0);
        rst_true.add_cnt(true, 2_115, 35.0, 11, 161.0, 20.0);
        assert!(rst_true.is_p_exact_valid() && rst_true.is_q_exact_valid());

        // 6. pop_pos_qual down to cnt == 0 with non-zero residual mean leaves *_int_exact == false.
        let mut resid = Variation::new();
        resid.add_cnt(false, 100, 40.0, 60, 0.0, 20.0);
        resid.sub_cnt(false, 50, 35.0, 60, 0.0, 20.0);
        assert_eq!(resid.cnt, 0);
        assert!(!resid.p_int_exact && !resid.q_int_exact);
    }
}
