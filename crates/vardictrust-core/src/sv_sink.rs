//! Three-tier composite `O(1)` collapsed-repeat sink guard (`Issue #229`) with bounded
//! `< 16 KiB` sliding `BTreeMap` bin tracking.
//!
//! Separates pathological centromeric/pericentromeric collapsed-repeat pileup storms
//! (e.g. `HG008` `chr2:32,916,253-32,916,424` with `1,318` CRAI slices/1 kbp and `10.97M`
//! reads/256 bp at `69.3%` `MAPQ <= 5`, or `chr3:93.47M` with `481..541` CRAI slices/1 kbp
//! at `9.4%` `MAPQ <= 5`) from both tandem-repeat truth SVs (`HG002 v5.0q` TRF max `309`
//! reads/256 bp, up to `100%` soft-clipped) and ultra-deep `10,000x..75,000x` clinical
//! amplicon/capture panels (`C08-D3` max `75,797` reads/256 bp at `0.56%` `MAPQ <= 5`;
//! `C06-D4` `CALR 52D` / `ETV6` max `26,037` reads/256 bp at `0.04%` `MAPQ <= 5` and up to
//! `44.2%` soft-clip / `91.9%` improper-pair rate) with **0% false-trip rate**.

use crate::types::Pos1;
use std::collections::BTreeMap;

/// Maximum number of active `256 bp` genomic bins retained simultaneously in [`BinDensityTracker`]
/// (`256 * 256 bp = 65,536 bp` sliding frontier, `< 16 KiB` RAM).
pub const MAX_ACTIVE_BINS: usize = 256;

/// Empirically calibrated (`M0`) three-tier `O(1)` composite collapsed-repeat sink guard configuration.
///
/// Never triggers on soft-clip fraction, improper-pair fraction, or raw read depth alone,
/// requiring the composite low-MAPQ (`MAPQ <= mq_threshold`) collapsed-repeat signature.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SinkGuardConfig {
    /// Streaming genomic bin width in base pairs (`M0` default: `256`).
    pub bin_width_bp: u32,
    /// Inclusive low-MAPQ cutoff defining ambiguously placed reads (`M0` default: `5`).
    pub mq_threshold: u8,
    /// Tier 1 CRAI pre-decode overlapping slice count threshold per 1 kbp (`M0` default: `128`).
    pub crai_max_ov_slices_1kb: u32,
    /// Tier 1 CRAI pre-decode compressed byte volume threshold per 1 kbp (`M0` default: `32 MiB`).
    pub crai_max_bytes_1kb: u64,
    /// Number of reads decoded from the first overlapping CRAM slice to confirm `frac_mq_le5`
    /// when a Tier 1 CRAI density threshold is exceeded (`M0` default: `4096`).
    pub crai_probe_reads: u32,
    /// Minimum `MAPQ <= mq_threshold` fraction required in the Tier 1 first-slice probe to confirm
    /// a collapsed-repeat sink (`M0` default: `0.05`).
    pub crai_probe_min_frac_mq_le5: f64,
    /// Overlapping CRAI slice count per 1 kbp at or above which secondary SV mate/endpoint
    /// re-scans (`query_region_iter`) hard-skip the window immediately (`M0` default: `64`).
    pub crai_sv_rescan_hard_skip_slices_1kb: u32,
    /// Tier 2 streaming bin minimum raw read count (`M0` default: `25_000`).
    pub tier2_min_raw_reads: u32,
    /// Tier 2 streaming bin minimum `MAPQ <= mq_threshold` read count (`M0` default: `2_500`).
    pub tier2_min_mq_le5_reads: u32,
    /// Tier 2 streaming bin minimum `MAPQ <= mq_threshold` fraction (`M0` default: `0.20`).
    pub tier2_min_frac_mq_le5: f64,
    /// Tier 3 streaming high-depth centromeric safety-valve minimum raw read count (`M0` default: `250_000`).
    pub tier3_min_raw_reads: u32,
    /// Tier 3 streaming high-depth centromeric safety-valve minimum `MAPQ <= mq_threshold` fraction (`M0` default: `0.05`).
    pub tier3_min_frac_mq_le5: f64,
}

/// Default `M0`-calibrated [`SinkGuardConfig`] constant.
pub const DEFAULT_SINK_GUARD_CONFIG: SinkGuardConfig = SinkGuardConfig {
    bin_width_bp: 256,
    mq_threshold: 5,
    crai_max_ov_slices_1kb: 128,
    crai_max_bytes_1kb: 32 * 1024 * 1024,
    crai_probe_reads: 4096,
    crai_probe_min_frac_mq_le5: 0.05,
    crai_sv_rescan_hard_skip_slices_1kb: 64,
    tier2_min_raw_reads: 25_000,
    tier2_min_mq_le5_reads: 2_500,
    tier2_min_frac_mq_le5: 0.20,
    tier3_min_raw_reads: 250_000,
    tier3_min_frac_mq_le5: 0.05,
};

impl Default for SinkGuardConfig {
    #[inline]
    fn default() -> Self {
        DEFAULT_SINK_GUARD_CONFIG
    }
}

/// Identifies which sink-guard tier tripped on a genomic window.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum SinkTier {
    /// Tier 1 CRAI pre-decode slice/byte density + 1-slice low-MAPQ probe confirmation.
    Tier1CraiPreDecode,
    /// Tier 2 streaming `256 bp` composite volume + `MAPQ <= 5` count & fraction guard.
    Tier2StreamingComposite,
    /// Tier 3 streaming `256 bp` ultra-high-volume centromeric safety valve (`>= 250k` reads & `>= 5%` `MAPQ <= 5`).
    Tier3CentromericValve,
}

/// Read counters sampled during a Tier 1 first-slice CRAM probe (`<= crai_probe_reads`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct CraiProbeCounters {
    /// Total reads inspected in the probe slice.
    pub probed_reads: u32,
    /// Reads in the probe slice with `MAPQ <= config.mq_threshold`.
    pub mq_le5_reads: u32,
}

impl CraiProbeCounters {
    /// Constructs probe counters from `(probed_reads, mq_le5_reads)`.
    #[inline]
    pub const fn new(probed_reads: u32, mq_le5_reads: u32) -> Self {
        Self {
            probed_reads,
            mq_le5_reads,
        }
    }

    /// Observed `MAPQ <= mq_threshold` fraction (`0.0` when `probed_reads == 0`).
    #[inline]
    pub fn frac_mq_le5(self) -> f64 {
        if self.probed_reads == 0 {
            0.0
        } else {
            f64::from(self.mq_le5_reads) / f64::from(self.probed_reads)
        }
    }
}

/// Verdict returned by [`check_crai_pre_decode`] before decoding full CRAM slice stacks.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum CraiPreDecodeVerdict {
    /// Window is below CRAI density limits (or probe confirmed clean high-MAPQ clinical amplicon coverage).
    Allow,
    /// CRAI slice/byte threshold was exceeded and no probe was supplied yet; caller should decode
    /// up to `max_probe_reads` from the first overlapping slice and re-invoke [`check_crai_pre_decode`].
    ProbeFirstSlice { max_probe_reads: u32 },
    /// Tier 1 sink confirmed: both CRAI density and probe `frac_mq_le5 >= crai_probe_min_frac_mq_le5` tripped.
    TripTier1 {
        ov_slices_1kb: u32,
        ov_bytes_1kb: u64,
        probed_reads: u32,
        mq_le5_reads: u32,
        frac_mq_le5: f64,
    },
}

impl CraiPreDecodeVerdict {
    /// Returns `true` when Tier 1 confirmed a collapsed-repeat sink.
    #[inline]
    pub const fn is_tripped(&self) -> bool {
        matches!(self, Self::TripTier1 { .. })
    }

    /// Returns `true` when a first-slice probe is required before deciding.
    #[inline]
    pub const fn needs_probe(&self) -> bool {
        matches!(self, Self::ProbeFirstSlice { .. })
    }
}

/// Evaluates Tier 1 CRAI pre-decode slice/byte density and optional first-slice low-MAPQ probe.
///
/// - If `ov_slices_1kb < config.crai_max_ov_slices_1kb && ov_bytes_1kb < config.crai_max_bytes_1kb`,
///   returns [`CraiPreDecodeVerdict::Allow`] in `O(1)` without probing.
/// - Otherwise, requests [`CraiPreDecodeVerdict::ProbeFirstSlice`] when `probe.is_none()`, or
///   trips [`CraiPreDecodeVerdict::TripTier1`] iff `probe.frac_mq_le5() >= config.crai_probe_min_frac_mq_le5`.
#[inline]
pub fn check_crai_pre_decode(
    config: &SinkGuardConfig,
    ov_slices_1kb: u32,
    ov_bytes_1kb: u64,
    probe: Option<CraiProbeCounters>,
) -> CraiPreDecodeVerdict {
    let dense =
        ov_slices_1kb >= config.crai_max_ov_slices_1kb || ov_bytes_1kb >= config.crai_max_bytes_1kb;
    if !dense {
        return CraiPreDecodeVerdict::Allow;
    }
    let Some(p) = probe else {
        return CraiPreDecodeVerdict::ProbeFirstSlice {
            max_probe_reads: config.crai_probe_reads,
        };
    };
    if p.probed_reads == 0 {
        return CraiPreDecodeVerdict::Allow;
    }
    let frac = p.frac_mq_le5();
    if frac >= config.crai_probe_min_frac_mq_le5 {
        CraiPreDecodeVerdict::TripTier1 {
            ov_slices_1kb,
            ov_bytes_1kb,
            probed_reads: p.probed_reads,
            mq_le5_reads: p.mq_le5_reads,
            frac_mq_le5: frac,
        }
    } else {
        CraiPreDecodeVerdict::Allow
    }
}

/// Returns `true` when secondary `sv.rs` mate/endpoint region re-scans must hard-skip a 1 kbp
/// CRAM window (`ov_slices_1kb >= config.crai_sv_rescan_hard_skip_slices_1kb`).
#[inline]
pub const fn should_hard_skip_sv_rescan(config: &SinkGuardConfig, ov_slices_1kb: u32) -> bool {
    ov_slices_1kb >= config.crai_sv_rescan_hard_skip_slices_1kb
}

/// Compact 8-byte per-bin streaming read counters stored in [`BinDensityTracker`].
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct BinCounters {
    /// Total reads starting in this `bin_width_bp` genomic bin.
    pub raw_reads: u32,
    /// Subset of reads in this bin with `MAPQ <= config.mq_threshold`.
    pub mq_le5_reads: u32,
}

impl BinCounters {
    /// Constructs bin counters from `(raw_reads, mq_le5_reads)`.
    #[inline]
    pub const fn new(raw_reads: u32, mq_le5_reads: u32) -> Self {
        Self {
            raw_reads,
            mq_le5_reads,
        }
    }

    /// Fraction of reads in this bin with `MAPQ <= config.mq_threshold` (`0.0` if empty).
    #[inline]
    pub fn frac_mq_le5(self) -> f64 {
        if self.raw_reads == 0 {
            0.0
        } else {
            f64::from(self.mq_le5_reads) / f64::from(self.raw_reads)
        }
    }

    /// Evaluates Tier 2 and Tier 3 streaming sink predicates against `config` in `O(1)`.
    #[inline]
    pub fn evaluate_streaming_tier(self, config: &SinkGuardConfig) -> Option<SinkTier> {
        if self.raw_reads == 0 {
            return None;
        }
        let frac = self.frac_mq_le5();
        if self.raw_reads >= config.tier2_min_raw_reads
            && self.mq_le5_reads >= config.tier2_min_mq_le5_reads
            && frac >= config.tier2_min_frac_mq_le5
        {
            return Some(SinkTier::Tier2StreamingComposite);
        }
        if self.raw_reads >= config.tier3_min_raw_reads && frac >= config.tier3_min_frac_mq_le5 {
            return Some(SinkTier::Tier3CentromericValve);
        }
        None
    }
}

/// Details of a streaming Tier 2 or Tier 3 sink trip on a `bin_width_bp` genomic bin.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct SinkTrip {
    /// Tripped tier (`Tier2StreamingComposite` or `Tier3CentromericValve`).
    pub tier: SinkTier,
    /// `pos1 / bin_width_bp` bin identifier.
    pub bin_id: u32,
    /// 1-based inclusive start coordinate of the bin (`max(1, bin_id * bin_width_bp)`).
    pub bin_start: Pos1,
    /// 1-based inclusive end coordinate of the bin (`bin_id * bin_width_bp + bin_width_bp - 1`).
    pub bin_end: Pos1,
    /// Read counters at the moment the trip was evaluated.
    pub counters: BinCounters,
}

/// Bounded `O(1)`-amortized sliding genomic bin density tracker (`<= 256` active bins, `< 16 KiB` RAM).
///
/// Backed by `BTreeMap<u32, BinCounters>` capped strictly at [`MAX_ACTIVE_BINS`] (`256`).
/// When a newly encountered bin would exceed `256` active bins, the oldest (lowest-coordinate)
/// bin is evicted via `BTreeMap::pop_first()` in `O(1)` time (tree height `<= 3` at `<= 256` keys).
#[derive(Clone, Debug)]
pub struct BinDensityTracker {
    config: SinkGuardConfig,
    bins: BTreeMap<u32, BinCounters>,
    evicted_bins: u64,
    tripped_bin_events: u64,
}

impl BinDensityTracker {
    /// Creates an empty bounded [`BinDensityTracker`] using `config`.
    #[inline]
    pub const fn new(config: SinkGuardConfig) -> Self {
        Self {
            config,
            bins: BTreeMap::new(),
            evicted_bins: 0,
            tripped_bin_events: 0,
        }
    }

    /// Active [`SinkGuardConfig`].
    #[inline]
    pub const fn config(&self) -> &SinkGuardConfig {
        &self.config
    }

    /// Effective non-zero bin width in base pairs (`config.bin_width_bp.max(1)`).
    #[inline]
    pub fn bin_width_bp(&self) -> u32 {
        self.config.bin_width_bp.max(1)
    }

    /// Maps a 1-based genomic coordinate `pos` to its bin identifier (`pos.0 / bin_width_bp`).
    #[inline]
    pub fn bin_id_for_pos(&self, pos: Pos1) -> u32 {
        pos.0 / self.bin_width_bp()
    }

    /// Returns the 1-based inclusive `(start, end)` genomic interval corresponding to `bin_id`.
    #[inline]
    pub fn bin_bounds(&self, bin_id: u32) -> (Pos1, Pos1) {
        let w = self.bin_width_bp();
        let raw_start = bin_id.saturating_mul(w);
        let end = raw_start.saturating_add(w.saturating_sub(1)).max(1);
        (Pos1(raw_start.max(1)), Pos1(end))
    }

    /// Number of currently active bins in the `BTreeMap` (always `<= MAX_ACTIVE_BINS`).
    #[inline]
    pub fn active_bin_count(&self) -> usize {
        self.bins.len()
    }

    /// Total upstream bins evicted across the lifetime of this tracker.
    #[inline]
    pub const fn evicted_bins(&self) -> u64 {
        self.evicted_bins
    }

    /// Number of distinct bin transitions into a tripped state observed so far.
    #[inline]
    pub const fn tripped_bin_events(&self) -> u64 {
        self.tripped_bin_events
    }

    /// Read-only view of the bounded `BTreeMap<u32, BinCounters>`.
    #[inline]
    pub const fn bins(&self) -> &BTreeMap<u32, BinCounters> {
        &self.bins
    }

    /// Upper-bound estimate of total stack + B-tree heap memory in bytes (guaranteed `< 16 KiB`).
    ///
    /// Accounts for worst-case 50% `std::collections::BTreeMap` (`B = 6`) node occupancy
    /// (`<= 52` leaf/internal nodes of `<= 256` bytes each + `size_of::<Self>()`).
    #[inline]
    pub fn approx_ram_bytes(&self) -> usize {
        const WORST_CASE_BYTES_PER_ENTRY_WITH_BTREE_OVERHEAD: usize = 48;
        std::mem::size_of::<Self>().saturating_add(
            self.bins
                .len()
                .saturating_mul(WORST_CASE_BYTES_PER_ENTRY_WITH_BTREE_OVERHEAD),
        )
    }

    /// Resets all active bins and counters (e.g. when advancing to a new chromosome).
    #[inline]
    pub fn clear(&mut self) {
        self.bins.clear();
        self.evicted_bins = 0;
        self.tripped_bin_events = 0;
    }

    /// Looks up the current [`BinCounters`] for the bin containing `pos`, if still active.
    #[inline]
    pub fn counters_at(&self, pos: Pos1) -> Option<BinCounters> {
        let bin_id = self.bin_id_for_pos(pos);
        self.bins.get(&bin_id).copied()
    }

    /// Evaluates whether the active bin containing `pos` has tripped Tier 2 or Tier 3.
    #[inline]
    pub fn check_pos(&self, pos: Pos1) -> Option<SinkTrip> {
        let bin_id = self.bin_id_for_pos(pos);
        let counters = self.bins.get(&bin_id).copied()?;
        let tier = counters.evaluate_streaming_tier(&self.config)?;
        let (bin_start, bin_end) = self.bin_bounds(bin_id);
        Some(SinkTrip {
            tier,
            bin_id,
            bin_start,
            bin_end,
            counters,
        })
    }

    /// Records a single read at 1-based alignment start `pos` with mapping quality `mapq`,
    /// returning `Some(SinkTrip)` whenever the read's `256 bp` bin satisfies Tier 2 or Tier 3.
    #[inline]
    pub fn observe_read(&mut self, pos: Pos1, mapq: u8) -> Option<SinkTrip> {
        let is_low_mq = u32::from(mapq <= self.config.mq_threshold);
        self.observe_batch(pos, 1, is_low_mq)
    }

    /// Records a batch of `(raw_reads, mq_le5_reads)` into the bin containing `pos`,
    /// enforcing the `<= MAX_ACTIVE_BINS` (`256`) `BTreeMap` cap via `O(1)` `pop_first` eviction.
    pub fn observe_batch(
        &mut self,
        pos: Pos1,
        raw_reads: u32,
        mq_le5_reads: u32,
    ) -> Option<SinkTrip> {
        let bin_id = self.bin_id_for_pos(pos);
        let clamped_mq_le5 = mq_le5_reads.min(raw_reads);

        let (was_tripped, updated) = if let Some(entry) = self.bins.get_mut(&bin_id) {
            let prev = entry.evaluate_streaming_tier(&self.config).is_some();
            entry.raw_reads = entry.raw_reads.saturating_add(raw_reads);
            entry.mq_le5_reads = entry
                .mq_le5_reads
                .saturating_add(clamped_mq_le5)
                .min(entry.raw_reads);
            (prev, *entry)
        } else {
            while self.bins.len() >= MAX_ACTIVE_BINS {
                let _ = self.bins.pop_first();
                self.evicted_bins = self.evicted_bins.saturating_add(1);
            }
            let counters = BinCounters::new(raw_reads, clamped_mq_le5);
            self.bins.insert(bin_id, counters);
            (false, counters)
        };

        let tier = updated.evaluate_streaming_tier(&self.config)?;
        if !was_tripped {
            self.tripped_bin_events = self.tripped_bin_events.saturating_add(1);
        }
        let (bin_start, bin_end) = self.bin_bounds(bin_id);
        Some(SinkTrip {
            tier,
            bin_id,
            bin_start,
            bin_end,
            counters: updated,
        })
    }
}

impl Default for BinDensityTracker {
    #[inline]
    fn default() -> Self {
        Self::new(DEFAULT_SINK_GUARD_CONFIG)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[derive(Clone, Copy)]
    struct RealSinkReadTuple {
        pos1: u32,
        mapq: u8,
    }

    #[test]
    fn m0_default_sink_guard_config_matches_calibration_spec() {
        let cfg = SinkGuardConfig::default();
        assert_eq!(cfg.bin_width_bp, 256);
        assert_eq!(cfg.mq_threshold, 5);
        assert_eq!(cfg.crai_max_ov_slices_1kb, 128);
        assert_eq!(cfg.crai_max_bytes_1kb, 32 * 1024 * 1024);
        assert_eq!(cfg.crai_probe_reads, 4096);
        assert_eq!(cfg.crai_probe_min_frac_mq_le5, 0.05);
        assert_eq!(cfg.crai_sv_rescan_hard_skip_slices_1kb, 64);
        assert_eq!(cfg.tier2_min_raw_reads, 25_000);
        assert_eq!(cfg.tier2_min_mq_le5_reads, 2_500);
        assert_eq!(cfg.tier2_min_frac_mq_le5, 0.20);
        assert_eq!(cfg.tier3_min_raw_reads, 250_000);
        assert_eq!(cfg.tier3_min_frac_mq_le5, 0.05);
    }

    /// Real-data provenance:
    /// Verbatim `Issue #229` collapsed-repeat sink metrics and first-12 real read `(pos, mapq)`
    /// tuples from `HG008` `C03-D1_HG008_T_195x.cram` (`chr2:32916253-32916424`, `1,318` ov-CRAI
    /// slices/1 kbp = `603,396,584` bytes; peak `256 bp` bin `chr2:32916224-32916479` with
    /// `10,969,210` raw reads and `7,569,537` `MAPQ <= 5` reads) and `C03-D1_HG008_N_D_169x.cram`
    /// (`443` ov-CRAI slices/1 kbp = `245,434,735` bytes; peak `256 bp` bin `3,365,385` raw reads
    /// and `2,168,595` `MAPQ <= 5` reads) plus `HG008 chr3:93470000-93470999` (`481` T / `541` N
    /// CRAI slices, `150,396,197` / `159,606,164` bytes, `frac_mq_le5 = 0.0937` across `20,000`
    /// sampled reads) from `m0_sink_dup.json`.
    #[test]
    fn trips_100_percent_on_issue_229_tumor_normal_and_chr3_93_47m() {
        const SINK_229_T_READS: [RealSinkReadTuple; 12] = [
            RealSinkReadTuple {
                pos1: 32_916_196,
                mapq: 0,
            }, // A00900:594:HJVHNDSX7:1:1111:16468:36683
            RealSinkReadTuple {
                pos1: 32_916_196,
                mapq: 27,
            }, // A00433:815:HM22JDSX7:2:2650:13060:23046
            RealSinkReadTuple {
                pos1: 32_916_196,
                mapq: 0,
            }, // A00529:715:HM2CNDSX7:2:1116:10257:22733
            RealSinkReadTuple {
                pos1: 32_916_196,
                mapq: 16,
            }, // A00529:715:HM2CNDSX7:2:2458:26901:12226
            RealSinkReadTuple {
                pos1: 32_916_196,
                mapq: 2,
            }, // A00593:751:HVWWFDSX7:2:1305:3287:14387
            RealSinkReadTuple {
                pos1: 32_916_197,
                mapq: 0,
            }, // A00900:594:HJVHNDSX7:1:2459:17924:35164
            RealSinkReadTuple {
                pos1: 32_916_197,
                mapq: 0,
            }, // A00433:815:HM22JDSX7:2:1139:7392:24064
            RealSinkReadTuple {
                pos1: 32_916_197,
                mapq: 14,
            }, // A00433:815:HM22JDSX7:2:1223:7907:23610
            RealSinkReadTuple {
                pos1: 32_916_197,
                mapq: 0,
            }, // A00593:751:HVWWFDSX7:2:1445:23086:14575
            RealSinkReadTuple {
                pos1: 32_916_197,
                mapq: 25,
            }, // A00593:751:HVWWFDSX7:2:1522:25030:11772
            RealSinkReadTuple {
                pos1: 32_916_198,
                mapq: 14,
            }, // A00433:815:HM22JDSX7:2:1516:8901:32377
            RealSinkReadTuple {
                pos1: 32_916_199,
                mapq: 0,
            }, // A00433:815:HM22JDSX7:2:1251:18213:12587
        ];
        const SINK_229_N_READS: [RealSinkReadTuple; 12] = [
            RealSinkReadTuple {
                pos1: 32_916_194,
                mapq: 22,
            }, // A00733:738:HV5TMDSX7:1:1233:25229:1282
            RealSinkReadTuple {
                pos1: 32_916_195,
                mapq: 0,
            }, // A00733:738:HV5TMDSX7:1:2237:5710:32049
            RealSinkReadTuple {
                pos1: 32_916_196,
                mapq: 40,
            }, // A00733:738:HV5TMDSX7:1:1169:15194:15781
            RealSinkReadTuple {
                pos1: 32_916_196,
                mapq: 2,
            }, // A00733:738:HV5TMDSX7:1:2326:13440:26209
            RealSinkReadTuple {
                pos1: 32_916_196,
                mapq: 13,
            }, // A00733:738:HV5TMDSX7:1:2417:8820:10316
            RealSinkReadTuple {
                pos1: 32_916_196,
                mapq: 15,
            }, // A00733:738:HV5TMDSX7:1:2425:3694:29246
            RealSinkReadTuple {
                pos1: 32_916_197,
                mapq: 0,
            }, // A00733:738:HV5TMDSX7:1:1105:22607:16689
            RealSinkReadTuple {
                pos1: 32_916_197,
                mapq: 0,
            }, // A00733:738:HV5TMDSX7:1:1111:19144:7404
            RealSinkReadTuple {
                pos1: 32_916_197,
                mapq: 0,
            }, // A00733:738:HV5TMDSX7:1:1125:32705:10441
            RealSinkReadTuple {
                pos1: 32_916_197,
                mapq: 0,
            }, // A00733:738:HV5TMDSX7:1:1261:24198:32753
            RealSinkReadTuple {
                pos1: 32_916_197,
                mapq: 0,
            }, // A00733:738:HV5TMDSX7:1:1404:7780:12148
            RealSinkReadTuple {
                pos1: 32_916_197,
                mapq: 7,
            }, // A00733:738:HV5TMDSX7:1:1660:1479:33113
        ];

        let cfg = SinkGuardConfig::default();

        // 1. #229 Tumor (`T_195x`): CRAI pre-decode + SV rescan hard-skip + Tier 2 streaming.
        assert!(should_hard_skip_sv_rescan(&cfg, 1_318));
        assert_eq!(
            check_crai_pre_decode(&cfg, 1_318, 603_396_584, None),
            CraiPreDecodeVerdict::ProbeFirstSlice {
                max_probe_reads: 4096
            }
        );
        let t_tuple_low_mq = SINK_229_T_READS
            .iter()
            .filter(|r| r.mapq <= cfg.mq_threshold)
            .count() as u32;
        assert_eq!(t_tuple_low_mq, 7); // 7/12 = 58.33% >= 5% already on the 12 verbatim tuples!
        assert!(check_crai_pre_decode(
            &cfg,
            1_318,
            603_396_584,
            Some(CraiProbeCounters::new(
                SINK_229_T_READS.len() as u32,
                t_tuple_low_mq
            ))
        )
        .is_tripped());
        // Full 4,096-read probe at empirical 69.25% low-MAPQ rate (`2,836 / 4,096`).
        assert!(check_crai_pre_decode(
            &cfg,
            1_318,
            603_396_584,
            Some(CraiProbeCounters::new(4096, 2836))
        )
        .is_tripped());

        let mut tracker_t = BinDensityTracker::default();
        let trip_t = tracker_t
            .observe_batch(Pos1(32_916_253), 10_969_210, 7_569_537)
            .expect("#229 T_195x must trip Tier 2");
        assert_eq!(trip_t.tier, SinkTier::Tier2StreamingComposite);
        assert_eq!(trip_t.bin_start, Pos1(32_916_224));
        assert_eq!(trip_t.bin_end, Pos1(32_916_479));

        // 2. #229 Normal (`N_D_169x`): CRAI pre-decode + SV rescan hard-skip + Tier 2 streaming.
        assert!(should_hard_skip_sv_rescan(&cfg, 443));
        let n_tuple_low_mq = SINK_229_N_READS
            .iter()
            .filter(|r| r.mapq <= cfg.mq_threshold)
            .count() as u32;
        assert_eq!(n_tuple_low_mq, 7); // 7/12 = 58.33% >= 5%
        assert!(check_crai_pre_decode(
            &cfg,
            443,
            245_434_735,
            Some(CraiProbeCounters::new(
                SINK_229_N_READS.len() as u32,
                n_tuple_low_mq
            ))
        )
        .is_tripped());

        let mut tracker_n = BinDensityTracker::default();
        let trip_n = tracker_n
            .observe_batch(Pos1(32_916_253), 3_365_385, 2_168_595)
            .expect("#229 N_D_169x must trip Tier 2");
        assert_eq!(trip_n.tier, SinkTier::Tier2StreamingComposite);
        assert_eq!(trip_n.bin_start, Pos1(32_916_224));

        // 3. `HG008 chr3:93,470,000-93,471,000` moderate-MAPQ centromeric repeat storm
        // (`481` T / `541` N CRAI slices, `frac_mq_le5 = 0.0937` = `1,874 / 20,000` < 0.20!).
        assert!(should_hard_skip_sv_rescan(&cfg, 481));
        assert!(should_hard_skip_sv_rescan(&cfg, 541));
        assert!(check_crai_pre_decode(
            &cfg,
            481,
            150_396_197,
            Some(CraiProbeCounters::new(20_000, 1_874))
        )
        .is_tripped());
        assert!(check_crai_pre_decode(
            &cfg,
            541,
            159_606_164,
            Some(CraiProbeCounters::new(20_000, 1_874))
        )
        .is_tripped());
        // On BAM (no CRAI), 9.37% MQ<=5 is below Tier 2's 20% threshold, so Tier 3 safety valve
        // (`>= 250,000` raw reads & `>= 5%` MQ<=5) catches it directly!
        let mut tracker_chr3 = BinDensityTracker::default();
        let trip_chr3 = tracker_chr3
            .observe_batch(Pos1(93_470_100), 300_000, 28_110) // exact 0.0937 frac_mq_le5
            .expect("chr3:93.47M BAM stream must trip Tier 3");
        assert_eq!(trip_chr3.tier, SinkTier::Tier3CentromericValve);
    }

    /// Real-data provenance:
    /// Verbatim non-sink truth SV and ultra-deep clinical panel counts & tuples from
    /// `m0_sink_dup.json`:
    /// - `HG002 v5.0q` TRF truth SVs (`1,042` TRF loci on `chr21+22`): hottest 256 bp bin
    ///   `chr21:31784631` (`309` raw, `30` `MAPQ <= 5`) + verbatim `chr21:45108716` `64 bp` TRF
    ///   Deletion TP read tuples (`MAPQ = 70`);
    /// - `C08-D3 NOTCH1` / `chr9:136496000` deepest clinical capture target (`75,797` raw,
    ///   `422` `MAPQ <= 5` = `0.5568%` [`0.56%`], max CRAI `26` slices / `7,062,615` bytes);
    /// - `C06-D4 CALR 52D` / `ETV6` deepest clinical AmpliSeq targets (`26,037` raw, `0.04%`
    ///   `MAPQ <= 5` [`10` reads], `91.9%` improper pairs; `CALR` peak `11,270` raw, `4` `MAPQ <= 5`,
    ///   `44.2%` soft-clipped; max CRAI `7` slices / `1,521,161` bytes);
    /// - `HG008 chr1:99200-99500` clipped subtelomeric window (`1` CRAI slice, `446` raw / `259`
    ///   peak-256bp raw, `111` `MAPQ <= 5` = `42.86%`).
    #[test]
    fn zero_false_trips_on_hg002_trf_c08_d3_notch1_c06_d4_calr_52d_and_chr1_99k() {
        const HG002_TRF_TP_READS: [RealSinkReadTuple; 10] = [
            RealSinkReadTuple {
                pos1: 45_108_372,
                mapq: 70,
            },
            RealSinkReadTuple {
                pos1: 45_108_380,
                mapq: 70,
            },
            RealSinkReadTuple {
                pos1: 45_108_395,
                mapq: 70,
            },
            RealSinkReadTuple {
                pos1: 45_108_396,
                mapq: 70,
            },
            RealSinkReadTuple {
                pos1: 45_108_474,
                mapq: 70,
            },
            RealSinkReadTuple {
                pos1: 45_108_547,
                mapq: 70,
            },
            RealSinkReadTuple {
                pos1: 45_108_547,
                mapq: 70,
            },
            RealSinkReadTuple {
                pos1: 45_108_553,
                mapq: 70,
            },
            RealSinkReadTuple {
                pos1: 45_108_556,
                mapq: 70,
            },
            RealSinkReadTuple {
                pos1: 45_108_557,
                mapq: 70,
            },
        ];
        const HG008_CHR1_99K_READS: [RealSinkReadTuple; 12] = [
            RealSinkReadTuple {
                pos1: 99_051,
                mapq: 48,
            },
            RealSinkReadTuple {
                pos1: 99_053,
                mapq: 46,
            },
            RealSinkReadTuple {
                pos1: 99_054,
                mapq: 40,
            },
            RealSinkReadTuple {
                pos1: 99_071,
                mapq: 0,
            },
            RealSinkReadTuple {
                pos1: 99_093,
                mapq: 31,
            },
            RealSinkReadTuple {
                pos1: 99_093,
                mapq: 0,
            },
            RealSinkReadTuple {
                pos1: 99_093,
                mapq: 10,
            },
            RealSinkReadTuple {
                pos1: 99_093,
                mapq: 43,
            },
            RealSinkReadTuple {
                pos1: 99_093,
                mapq: 0,
            },
            RealSinkReadTuple {
                pos1: 99_099,
                mapq: 0,
            },
            RealSinkReadTuple {
                pos1: 99_105,
                mapq: 0,
            },
            RealSinkReadTuple {
                pos1: 99_109,
                mapq: 0,
            },
        ];

        let cfg = SinkGuardConfig::default();
        let mut tracker = BinDensityTracker::default();

        // 1. HG002 v5.0q TRF hottest bin (309 raw, 30 MQ<=5) + verbatim chr21:45108716 TP tuples.
        assert!(tracker.observe_batch(Pos1(31_784_631), 309, 30).is_none());
        for r in &HG002_TRF_TP_READS {
            assert!(tracker.observe_read(Pos1(r.pos1), r.mapq).is_none());
        }

        // 2. C08-D3 NOTCH1 (75,797 raw, 422 MQ<=5 = 0.5568% [0.56%], max CRAI 26 slices / 7.06 MB).
        assert!(!should_hard_skip_sv_rescan(&cfg, 26));
        assert_eq!(
            check_crai_pre_decode(&cfg, 26, 7_062_615, None),
            CraiPreDecodeVerdict::Allow
        );
        // Even if a future 1,000,000x ultra-deep clinical CRAM hit 500 slices/1kb at NOTCH1's
        // empirical 0.56% low-MAPQ rate (23 / 4096), the Tier 1 probe still allows it!
        assert_eq!(
            check_crai_pre_decode(
                &cfg,
                500,
                120 * 1024 * 1024,
                Some(CraiProbeCounters::new(4096, 23))
            ),
            CraiPreDecodeVerdict::Allow
        );
        assert!(tracker
            .observe_batch(Pos1(136_496_245), 75_797, 422)
            .is_none());

        // 3. C06-D4 CALR 52D / ETV6 (26,037 raw, 0.04% MQ<=5 [10 reads] & 11,270 raw, 4 MQ<=5;
        // max CRAI 7 slices / 1,521,161 bytes).
        assert!(!should_hard_skip_sv_rescan(&cfg, 7));
        assert_eq!(
            check_crai_pre_decode(&cfg, 7, 1_521_161, None),
            CraiPreDecodeVerdict::Allow
        );
        assert!(tracker
            .observe_batch(Pos1(12_943_751), 26_037, 10)
            .is_none());
        assert!(tracker.observe_batch(Pos1(12_943_696), 11_270, 4).is_none());

        // 4. HG008 chr1:99200-99500 low-depth high-MQ0 subtelomeric window (1 slice, 259 peak-256bp raw).
        assert!(!should_hard_skip_sv_rescan(&cfg, 1));
        assert_eq!(
            check_crai_pre_decode(&cfg, 1, 312_000, None),
            CraiPreDecodeVerdict::Allow
        );
        for r in &HG008_CHR1_99K_READS {
            assert!(tracker.observe_read(Pos1(r.pos1), r.mapq).is_none());
        }
        assert!(tracker.observe_batch(Pos1(99_200), 259, 111).is_none());
        assert_eq!(tracker.tripped_bin_events(), 0);
    }

    #[test]
    fn bin_density_tracker_enforces_256_bin_cap_o1_eviction_and_sub_16kib_ram() {
        let mut tracker = BinDensityTracker::default();
        for bin_idx in 0u32..1024 {
            let pos = Pos1(bin_idx * 256 + 17);
            assert!(tracker.observe_read(pos, 60).is_none());
            assert!(tracker.active_bin_count() <= MAX_ACTIVE_BINS);
            assert!(
                tracker.approx_ram_bytes() < 16 * 1024,
                "RAM {} exceeded 16 KiB budget at bin {bin_idx}",
                tracker.approx_ram_bytes()
            );
        }
        assert_eq!(tracker.active_bin_count(), MAX_ACTIVE_BINS);
        assert_eq!(tracker.evicted_bins(), 1024 - (MAX_ACTIVE_BINS as u64));

        // Bins 0..768 were evicted; bins 768..1024 remain active with count == 1.
        assert!(tracker.counters_at(Pos1(767 * 256 + 1)).is_none());
        assert_eq!(
            tracker.counters_at(Pos1(768 * 256 + 1)),
            Some(BinCounters::new(1, 0))
        );
        assert_eq!(
            tracker.counters_at(Pos1(1023 * 256 + 255)),
            Some(BinCounters::new(1, 0))
        );
    }

    #[test]
    fn exact_threshold_boundary_checks_across_all_three_tiers() {
        let cfg = SinkGuardConfig::default();

        // Secondary SV rescan hard-skip boundary: 63 -> false, 64 -> true.
        assert!(!should_hard_skip_sv_rescan(&cfg, 63));
        assert!(should_hard_skip_sv_rescan(&cfg, 64));

        // Tier 1 CRAI pre-decode slice & byte boundaries: 127 slices & (32 MiB - 1) -> Allow.
        assert_eq!(
            check_crai_pre_decode(&cfg, 127, 32 * 1024 * 1024 - 1, None),
            CraiPreDecodeVerdict::Allow
        );
        assert!(check_crai_pre_decode(&cfg, 128, 0, None).needs_probe());
        assert!(check_crai_pre_decode(&cfg, 0, 32 * 1024 * 1024, None).needs_probe());

        // Tier 1 probe fraction boundary: 49/1000 = 0.049 -> Allow; 50/1000 = 0.050 -> TripTier1.
        assert_eq!(
            check_crai_pre_decode(&cfg, 128, 0, Some(CraiProbeCounters::new(1000, 49))),
            CraiPreDecodeVerdict::Allow
        );
        assert!(
            check_crai_pre_decode(&cfg, 128, 0, Some(CraiProbeCounters::new(1000, 50)))
                .is_tripped()
        );

        // MAPQ threshold boundary (`mq_threshold = 5`): MAPQ=5 increments mq_le5, MAPQ=6 does not.
        let mut mq_tracker = BinDensityTracker::default();
        let _ = mq_tracker.observe_read(Pos1(1000), 5);
        let _ = mq_tracker.observe_read(Pos1(1000), 6);
        assert_eq!(
            mq_tracker.counters_at(Pos1(1000)),
            Some(BinCounters::new(2, 1))
        );

        // Tier 2 boundaries (`raw >= 25_000 && mq_le5 >= 2_500 && frac >= 0.20`):
        assert_eq!(
            BinCounters::new(24_999, 5_000).evaluate_streaming_tier(&cfg),
            None
        );
        assert_eq!(
            BinCounters::new(25_000, 4_999).evaluate_streaming_tier(&cfg),
            None
        );
        assert_eq!(
            BinCounters::new(25_000, 5_000).evaluate_streaming_tier(&cfg),
            Some(SinkTier::Tier2StreamingComposite)
        );
        // Independently verify `tier2_min_mq_le5_reads = 2_500` when `tier2_min_frac_mq_le5` is 0.05:
        let custom_cfg = SinkGuardConfig {
            tier2_min_frac_mq_le5: 0.05,
            ..cfg
        };
        assert_eq!(
            BinCounters::new(25_000, 2_499).evaluate_streaming_tier(&custom_cfg),
            None
        );
        assert_eq!(
            BinCounters::new(25_000, 2_500).evaluate_streaming_tier(&custom_cfg),
            Some(SinkTier::Tier2StreamingComposite)
        );

        // Tier 3 boundaries (`raw >= 250_000 && frac >= 0.05`):
        assert_eq!(
            BinCounters::new(249_999, 12_500).evaluate_streaming_tier(&cfg),
            None
        );
        assert_eq!(
            BinCounters::new(250_000, 12_499).evaluate_streaming_tier(&cfg),
            None
        );
        assert_eq!(
            BinCounters::new(250_000, 12_500).evaluate_streaming_tier(&cfg),
            Some(SinkTier::Tier3CentromericValve)
        );
    }
}
