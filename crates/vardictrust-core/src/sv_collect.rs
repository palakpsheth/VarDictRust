//! Bounded window-sliced local SV and placed-OEA read collector.
//!
//! Partitions a genomic tile into overlapping local assembly windows backed strictly by
//! [`BTreeMap`] / [`BTreeSet`] (zero `HashMap` / `HashSet` iteration) with hard memory ceilings:
//! - [`MAX_READ_LEN_BP`] (`4,096 bp`) per read,
//! - [`MAX_WINDOW_BYTES`] (`2 MiB`) per local window,
//! - [`MAX_TILE_BYTES`] (`16 MiB`) across the entire tile, and
//! - [`MAX_LOGICAL_WINDOWS`] (`16,384`) logical windows per tile (pre-reserving persistent
//!   per-window cutoff metadata within [`MAX_TILE_BYTES`]).
//!
//! Each window and tile maintains **disjoint stratified `SV` vs `WT` priority reservoirs**
//! keyed by deterministic fixed-seed 128-bit hashes (`FNV-1a` + `SplitMix64`), guaranteeing:
//! 1. **Low-AF retention under ultra-deep WT pressure:** subclonal SV/ITD junction reads
//!    (e.g. `C08-D3 SRR15006484` `1.6%` `57 bp` *FLT3*-ITD under `18,984x` WT amplicon/capture
//!    coverage) are **never** evicted by wildtype background reads;
//! 2. **Arrival-order determinism:** canonical priority-prefix cutoff tracking yields
//!    1-pass permutation-invariant retained read sets for single-window variable-size streams and
//!    multi-window uniform-size streams, and deterministic retention under fixed coordinate-sorted
//!    stream order for multi-window mixed-length streams (where simultaneous two-level byte caps
//!    `used_win <= W` and `used_tile <= T` make 1-pass variable-size permutation invariance
//!    information-theoretically impossible: e.g. for `W = 500, T = 800` and
//!    `R_0_hi(w=0, k=10, 360 B), R_0_med(w=0, k=20, 480 B), R_1(w=1, k=30, 360 B)`, retaining
//!    `{R_0_med}` on `[R_0_med, R_1]` already discards `R_1` before `R_0_hi` arrives);
//! 3. **Placed-OEA deduplication:** opt-in placed one-end-anchored (`0x4` unmapped, mate mapped)
//!    reads are deduplicated per window inside the `SV` reservoir by `(qname_hash, flags & 0xC0)`
//!    per [`SampleColor`] after acceptance validation; and
//! 4. **Zero-allocation quality views:** retained numeric Phred scores (`0..=93`, or `&[]` for
//!    `QUAL = *`) borrow directly as [`QualSlice::Raw`] (`DEFAULT_MIN_BASE_Q = 10`).
//!
//! Not yet wired into the `lib.rs` calling loop (wired in PR 2b behind `--sv=local`).

use crate::bam::{
    is_placed_oea_flags_with_dup, mate_reference_is_equal, query_region_iter_with_prefilter,
    BamPreFilter, SamRecord, MAX_PLACED_OEA_SEQ_LEN,
};
use crate::config::Config;
use crate::sv_kmer::{scan_read_kmer_jumps, QualSlice, RefKmerIndex, DEFAULT_MIN_BASE_Q};
use crate::types::{Pos0, Pos1, VardictError};
use noodles::sam::alignment::record::cigar::op::Kind as CigarKind;
use std::collections::{BTreeMap, BTreeSet};
use std::ops::Bound::{Excluded, Unbounded};
use std::path::Path;

/// Hard per-read sequence length cap (`4,096 bp`) for local SV collection.
pub const MAX_READ_LEN_BP: usize = 4_096;

/// Hard per-window retained memory cap (`2 MiB`).
pub const MAX_WINDOW_BYTES: usize = 2 * 1024 * 1024;

/// Hard per-tile retained memory cap (`16 MiB`) across all active windows, OEA dedup state,
/// and persistent per-window priority cutoffs.
pub const MAX_TILE_BYTES: usize = 16 * 1024 * 1024;

/// Hard logical window count cap (`16,384` windows) per tile for [`LocalSvCollector`].
///
/// Bounds persistent per-window priority cutoff metadata (`2 * num_windows` entries at
/// `64 B` each, `<= 2 MiB` worst case) cleanly inside [`MAX_TILE_BYTES`] (`16 MiB`).
pub const MAX_LOGICAL_WINDOWS: u32 = 16_384;

/// Minimum core genomic window width (`64 bp`) permitted by [`CollectorConfig::validate`].
pub const MIN_WINDOW_SIZE_BP: u32 = 64;

/// Default local assembly core window width (`1,024 bp`).
pub const DEFAULT_WINDOW_SIZE_BP: u32 = 1_024;

/// Default symmetric overlap halo (`128 bp`) around each core assembly window.
///
/// Ensures seam-spanning split and soft-clipped read pairs share a common assembly window.
pub const DEFAULT_WINDOW_HALO_BP: u32 = 128;

/// Default minimum soft/hard-clip length (`6 bp`) promoting a read to [`ReadStratum::SvCandidate`].
///
/// Retains short `12S` and `14S` subclonal ITD anchors such as `C08-D3 SRR15006376` (`126 bp` ITD).
pub const DEFAULT_MIN_CLIP_BP: u32 = 6;

/// Minimum soft-clip overhang length (`3 bp`) retained as recount-only evidence for
/// post-confirmation exact-junction short-overhang recounting (`C08-A2`) when opted in via
/// [`CollectorConfig::recount_min_clip_bp`].
pub const DEFAULT_RECOUNT_MIN_CLIP_BP: u32 = 3;

/// Default minimum CIGAR `I`/`D` length (`3 bp`) promoting a read into [`ReadStratum::SvCandidate`].
pub const DEFAULT_MIN_INDEL_BP: u32 = 3;

/// Default `NM` edit-distance threshold (`8`) promoting unclipped high-mismatch reads into
/// [`ReadStratum::SvCandidate`].
pub const DEFAULT_MIN_NM_FOR_SV: i32 = 8;

/// Default share (`75%`) of window and tile byte budgets dedicated strictly to [`ReadStratum::SvCandidate`].
pub const DEFAULT_SV_BUDGET_PERCENT: u8 = 75;

/// Fixed 64-bit reservoir priority seed (`"VDR_SV2A"`).
pub const DEFAULT_RESERVOIR_SEED: u64 = 0x5644_525f_5356_3241;

/// Fixed 64-bit FNV-1a offset basis used for deterministic `QNAME` hashing.
pub const OEA_QNAME_HASH_SEED: u64 = 0xcbf2_9ce4_8422_2325;

const FNV1A_64_PRIME: u64 = 0x0000_0100_0000_01b3;
const DOMAIN_PRIORITY: u64 = 0x9e37_79b9_7f4a_7c15;
const DOMAIN_TIE: u64 = 0x517c_c1b7_2722_0a95;
const REJECT_NON_PRIMARY_QC_MASK: u16 = 0x0100 | 0x0200;
const SAM_FLAG_DUP: u16 = 0x0400;
const BTREE_ENTRY_OVERHEAD_BYTES: usize = crate::sv::SV_BTREE_NODE_OVERHEAD_BYTES;
const WINDOW_CUTOFF_ENTRY_BYTES: usize = 64;
const OEA_DEDUP_ENTRY_BYTES: usize = 32;
const MAX_OEA_DEDUP_BUDGET_BYTES: usize = 512 * 1024;
const MIN_OEA_TILE_BYTES: usize = 32 * OEA_DEDUP_ENTRY_BYTES;
const MAX_SPAN_WINDOWS: usize = 68;

type OeaDedupKey = (SampleColor, u64, u16);

#[inline]
const fn mix64(mut z: u64) -> u64 {
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    z ^ (z >> 31)
}

#[inline]
const fn fnv1a_step(state: u64, byte: u8) -> u64 {
    (state ^ (byte as u64)).wrapping_mul(FNV1A_64_PRIME)
}

#[inline]
fn fnv1a_bytes(mut state: u64, bytes: &[u8]) -> u64 {
    state = fnv1a_u64(state, bytes.len() as u64);
    for &b in bytes {
        state = fnv1a_step(state, b);
    }
    state
}

#[inline]
const fn fnv1a_u64(mut state: u64, val: u64) -> u64 {
    let bytes = val.to_le_bytes();
    let mut rem: &[u8] = &bytes;
    while let [b, rest @ ..] = rem {
        state = fnv1a_step(state, *b);
        rem = rest;
    }
    state
}

#[inline]
fn fnv1a_qual(mut state: u64, qual: QualSlice<'_>) -> u64 {
    let n = qual.len();
    state = fnv1a_u64(state, n as u64);
    for i in 0..n {
        if let Some(q) = qual.phred_at(i) {
            state = fnv1a_step(state, q);
        }
    }
    state
}

/// Computes a deterministic, platform-independent 64-bit hash (`FNV-1a` + `SplitMix64`) of `qname`.
#[inline]
#[must_use]
pub fn hash_qname(qname: &[u8]) -> u64 {
    mix64(fnv1a_bytes(OEA_QNAME_HASH_SEED, qname))
}

/// Returns the deterministic placed-OEA deduplication key `(qname_hash, flags & 0xC0)`.
#[inline]
#[must_use]
pub fn oea_dedup_key(qname: &[u8], flags: u16) -> (u64, u16) {
    (hash_qname(qname), flags & 0x00C0)
}

/// Sample origin label (`Lancet`-style colored assembly/scoring provenance).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum SampleColor {
    /// Tumor (or single-sample case) BAM/CRAM.
    Tumor,
    /// Matched normal control BAM/CRAM.
    Normal,
}

impl SampleColor {
    /// Returns `true` when `self == SampleColor::Tumor`.
    #[inline]
    #[must_use]
    pub const fn is_tumor(self) -> bool {
        matches!(self, Self::Tumor)
    }

    /// Returns `true` when `self == SampleColor::Normal`.
    #[inline]
    #[must_use]
    pub const fn is_normal(self) -> bool {
        matches!(self, Self::Normal)
    }

    #[inline]
    const fn tag_byte(self) -> u8 {
        match self {
            Self::Tumor => 1,
            Self::Normal => 2,
        }
    }
}

/// Reservoir stratum isolating SV-evidence reads from high-depth wildtype background reads.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum ReadStratum {
    /// Split, clipped, indel-bearing, discordant/OEA, high-mismatch, or k-mer-jump read.
    SvCandidate,
    /// Colinear wildtype background read.
    Wildtype,
}

/// Outcome returned when observing a single candidate read.
#[non_exhaustive]
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum ObserveOutcome {
    /// Read was retained in `windows_inserted >= 1` window reservoir(s) (or matched an identical already-retained entry).
    Accepted {
        stratum: ReadStratum,
        windows_inserted: u8,
    },
    /// Placed OEA read matched an already-observed `(SampleColor, qname_hash, flags & 0xC0)` key.
    DuplicateOea,
    /// Valid read was downsampled out by its stratum's deterministic hash priority reservoir.
    EvictedByReservoir { stratum: ReadStratum },
    /// Rejected due to SAM flags (`0x100`/`0x200`, `0x400` when `reject_dup == true`, or `0x4` when `allow_placed_oea == false` or non-OEA unmapped).
    FilteredFlagsOrUnmapped,
    /// Mapped read rejected because `mapq < config.min_mapq`.
    FilteredLowMapq,
    /// Rejected because `SEQ` is empty / `"*"`, `seq.len() > MAX_READ_LEN_BP` (`4,096`), or OEA `seq.len() > MAX_PLACED_OEA_SEQ_LEN` (`2,048`).
    RejectedEmptyOrOversized,
    /// Rejected due to invalid coordinates (`pos == 0` or `> i32::MAX`) or inconsistent CIGAR/QUAL lengths.
    RejectedInvalidCoordsOrCigar,
    /// Read alignment span does not overlap `[tile_start, tile_end]`.
    OutsideTile,
}

/// Configuration for [`LocalSvCollector`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct CollectorConfig {
    /// Core genomic window width in base pairs (default: [`DEFAULT_WINDOW_SIZE_BP`] = `1,024`).
    pub window_size_bp: u32,
    /// Symmetric capture overlap halo in base pairs around each core window (default: [`DEFAULT_WINDOW_HALO_BP`] = `128`).
    pub window_halo_bp: u32,
    /// Maximum retained bytes per window (`1..=MAX_WINDOW_BYTES`, default: [`MAX_WINDOW_BYTES`] = `2 MiB`).
    pub max_window_bytes: usize,
    /// Maximum retained bytes across the entire tile (`1..=MAX_TILE_BYTES`, default: [`MAX_TILE_BYTES`] = `16 MiB`).
    pub max_tile_bytes: usize,
    /// Percentage (`50..=95`) of window and tile budgets reserved exclusively for [`ReadStratum::SvCandidate`]
    /// (default: [`DEFAULT_SV_BUDGET_PERCENT`] = `75`).
    pub sv_budget_percent: u8,
    /// Minimum raw Phred base quality for k-mer jump scanning (default: [`DEFAULT_MIN_BASE_Q`] = `10`).
    pub min_base_q: u8,
    /// Minimum mapping quality for mapped (`0x4 == 0`) reads.
    ///
    /// Bypassed for valid placed OEA reads when `allow_placed_oea == true`.
    pub min_mapq: u8,
    /// Opt-in flag enabling placed OEA (`0x4`, mate mapped) collection (default: `false`).
    pub allow_placed_oea: bool,
    /// Minimum soft/hard-clip length in bp classifying a read as [`ReadStratum::SvCandidate`] (default: `6`).
    pub min_clip_bp: u32,
    /// Minimum soft-clip length in bp (`1..=min_clip_bp`, default: `6`) retained in a low-priority
    /// recount-only tier of the `SV` reservoir so `3..5 bp` exact-junction overhangs survive
    /// ultra-deep `Wildtype` downsampling without participating in candidate discovery.
    pub recount_min_clip_bp: u32,
    /// Minimum CIGAR `I`/`D` length in bp classifying a read as [`ReadStratum::SvCandidate`] (default: `3`).
    pub min_indel_bp: u32,
    /// Minimum `NM` edit distance classifying an unclipped read as [`ReadStratum::SvCandidate`] (default: `8`).
    pub min_nm_for_sv: i32,
    /// Fixed 64-bit hash seed for deterministic priority reservoir sampling.
    pub reservoir_seed: u64,
    /// Optional tighter per-window `Wildtype` retained byte cap (clamped to `<= raw_win_wt`)
    /// preventing tile-wide WT eviction from leaking across split-tile boundaries (`Tiled == Untiled`).
    pub max_window_wt_bytes: Option<usize>,
    /// Optional wider capture halo (clamped to `>= window_halo_bp`, validated `<= window_size_bp / 2`)
    /// applied exclusively to placed one-end-anchored (`0x4`, mate mapped) reads so large-insertion
    /// OEA anchors spanning `> window_halo_bp` from a window seam remain visible to assembly.
    pub oea_window_halo_bp: Option<u32>,
    /// Whether to reject PCR/optical duplicate reads (`FLAG & 0x400`, default: `true`).
    /// Pipeline callers set `(config.flag_filter & 0x400) != 0` so `-F 0x104` / `-F 0` /
    /// `--preset amplicon` rescue `0x400`-marked alignments consistently across SNV and SV paths.
    pub reject_dup: bool,
}

impl Default for CollectorConfig {
    #[inline]
    fn default() -> Self {
        Self {
            window_size_bp: DEFAULT_WINDOW_SIZE_BP,
            window_halo_bp: DEFAULT_WINDOW_HALO_BP,
            max_window_bytes: MAX_WINDOW_BYTES,
            max_tile_bytes: MAX_TILE_BYTES,
            sv_budget_percent: DEFAULT_SV_BUDGET_PERCENT,
            min_base_q: DEFAULT_MIN_BASE_Q,
            min_mapq: 0,
            allow_placed_oea: false,
            min_clip_bp: DEFAULT_MIN_CLIP_BP,
            recount_min_clip_bp: DEFAULT_MIN_CLIP_BP,
            min_indel_bp: DEFAULT_MIN_INDEL_BP,
            min_nm_for_sv: DEFAULT_MIN_NM_FOR_SV,
            reservoir_seed: DEFAULT_RESERVOIR_SEED,
            max_window_wt_bytes: None,
            oea_window_halo_bp: None,
            reject_dup: true,
        }
    }
}

impl CollectorConfig {
    #[inline]
    const fn oea_dedup_budget_and_entries(&self) -> (usize, usize) {
        if self.allow_placed_oea {
            let scaled = self.max_tile_bytes / 32;
            let raw_budget = if scaled < MAX_OEA_DEDUP_BUDGET_BYTES {
                scaled
            } else {
                MAX_OEA_DEDUP_BUDGET_BYTES
            };
            let entries = raw_budget / OEA_DEDUP_ENTRY_BYTES;
            (entries.saturating_mul(OEA_DEDUP_ENTRY_BYTES), entries)
        } else {
            (0, 0)
        }
    }

    /// Validates all configuration bounds against hard ceilings.
    ///
    /// # Errors
    /// Returns [`VardictError::Parse`] if `window_size_bp < 64`,
    /// `window_halo_bp > window_size_bp / 2`, `max_window_bytes` is outside `1..=MAX_WINDOW_BYTES`,
    /// `max_tile_bytes` is outside `1..=MAX_TILE_BYTES`, `max_window_bytes > max_tile_bytes`,
    /// `sv_budget_percent` is outside `50..=95`, or `allow_placed_oea` is enabled with
    /// `max_oea_dedup_entries < 1` (`max_tile_bytes < 1024`).
    pub fn validate(&self) -> Result<(), VardictError> {
        if self.window_size_bp < MIN_WINDOW_SIZE_BP {
            return Err(VardictError::Parse(format!(
                "CollectorConfig::window_size_bp ({}) must be >= {MIN_WINDOW_SIZE_BP}",
                self.window_size_bp
            )));
        }
        let max_halo = self.window_size_bp / 2;
        if self.window_halo_bp > max_halo {
            return Err(VardictError::Parse(format!(
                "CollectorConfig::window_halo_bp ({}) must be <= window_size_bp / 2 ({max_halo})",
                self.window_halo_bp
            )));
        }
        if self.max_window_bytes == 0 || self.max_window_bytes > MAX_WINDOW_BYTES {
            return Err(VardictError::Parse(format!(
                "CollectorConfig::max_window_bytes ({}) must be in 1..={MAX_WINDOW_BYTES}",
                self.max_window_bytes
            )));
        }
        if self.max_tile_bytes == 0 || self.max_tile_bytes > MAX_TILE_BYTES {
            return Err(VardictError::Parse(format!(
                "CollectorConfig::max_tile_bytes ({}) must be in 1..={MAX_TILE_BYTES}",
                self.max_tile_bytes
            )));
        }
        if self.max_window_bytes > self.max_tile_bytes {
            return Err(VardictError::Parse(format!(
                "CollectorConfig::max_window_bytes ({}) cannot exceed max_tile_bytes ({})",
                self.max_window_bytes, self.max_tile_bytes
            )));
        }
        if !(50..=95).contains(&self.sv_budget_percent) {
            return Err(VardictError::Parse(format!(
                "CollectorConfig::sv_budget_percent ({}) must be in 50..=95",
                self.sv_budget_percent
            )));
        }
        if self.allow_placed_oea && self.oea_dedup_budget_and_entries().1 < 1 {
            return Err(VardictError::Parse(format!(
                "CollectorConfig::max_tile_bytes ({}) must be >= {MIN_OEA_TILE_BYTES} when allow_placed_oea is enabled (max_oea_dedup_entries >= 1)",
                self.max_tile_bytes
            )));
        }
        if matches!(self.max_window_wt_bytes, Some(0)) {
            return Err(VardictError::Parse(
                "CollectorConfig::max_window_wt_bytes must be >= 1 when specified".to_string(),
            ));
        }
        if let Some(oea_halo) = self.oea_window_halo_bp {
            if oea_halo > max_halo {
                return Err(VardictError::Parse(format!(
                    "CollectorConfig::oea_window_halo_bp ({oea_halo}) must be <= window_size_bp / 2 ({max_halo})"
                )));
            }
        }
        Ok(())
    }
}

/// Zero-copy borrowed read view for streaming ingestion into [`LocalSvCollector`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct BorrowedSvRead<'a> {
    /// Raw SAM/BAM/CRAM read template name (`QNAME`).
    pub qname: &'a [u8],
    /// SAM bitwise `FLAG`.
    pub flags: u16,
    /// 1-based alignment (or placed-OEA mate anchor) start coordinate (`POS`).
    pub pos: Pos1,
    /// Mapping quality (`MAPQ`; `255` when unavailable; forced to `0` when `0x4` unmapped).
    pub mapq: u8,
    /// Optional mate mapping quality from the SAM `MQ` auxiliary tag.
    pub mate_mapq: Option<u8>,
    /// Decoded CIGAR operations (`&[]` for `CIGAR = *`).
    pub cigar: &'a [(u32, CigarKind)],
    /// ASCII DNA sequence (`SEQ`).
    pub seq: &'a [u8],
    /// Zero-alloc numeric or Phred+33 quality slice (`&[]` for `QUAL = *`).
    pub qual: QualSlice<'a>,
    /// `true` when an `SA:Z` chimeric split-alignment tag is present and non-empty.
    pub sa_present: bool,
    /// `true` when paired with a mapped mate on a different reference contig.
    pub inter_chrom_mate: bool,
    /// Optional `NM` edit distance tag.
    pub nm: Option<i32>,
    /// Tumor vs Normal sample origin.
    pub color: SampleColor,
    /// Optional sequencing platform tag (`Some` strictly when `config.hybrid_active()`).
    pub platform: Option<crate::hybrid::PlatformTag>,
}

/// Deterministic 128-bit hash + tier + scalar priority key ordering reads inside a reservoir [`BTreeMap`].
///
/// `recount_tier` (`0` = discovery, `1` = `3..5 bp` recount-only) sits first in tuple comparison
/// order while occupying existing struct padding (`size_of::<ReservoirKey>() == 24`), guaranteeing
/// **0% collision** between full-range 64-bit discovery priorities (`0..=u64::MAX`) and low-tier
/// short-clip recount-only reads.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
struct ReservoirKey {
    recount_tier: u8,
    priority: u64,
    tie_hash: u64,
    pos: u32,
    flags: u16,
    color_tag: u8,
}

const _: () = assert!(std::mem::size_of::<ReservoirKey>() == 24);

impl ReservoirKey {
    #[inline]
    fn compute_tiered(seed: u64, read: &BorrowedSvRead<'_>, short_clip_recount_only: bool) -> Self {
        let mut key = Self::compute(seed, read);
        key.recount_tier = u8::from(short_clip_recount_only);
        key
    }

    #[inline]
    fn compute(seed: u64, read: &BorrowedSvRead<'_>) -> Self {
        let eff_mapq = if (read.flags & 0x0004) != 0 {
            0
        } else {
            read.mapq
        };
        let hash_with_domain = |domain: u64| -> u64 {
            let mut st = OEA_QNAME_HASH_SEED ^ seed ^ domain;
            st = fnv1a_step(st, read.color.tag_byte());
            st = fnv1a_u64(st, u64::from(read.flags));
            st = fnv1a_u64(st, u64::from(read.pos.0));
            st = fnv1a_step(st, eff_mapq);
            st = fnv1a_bytes(st, read.qname);
            st = fnv1a_bytes(st, read.seq);
            st = fnv1a_qual(st, read.qual);
            mix64(st)
        };
        Self {
            recount_tier: 0,
            priority: hash_with_domain(DOMAIN_PRIORITY),
            tie_hash: hash_with_domain(DOMAIN_TIE),
            pos: read.pos.0,
            flags: read.flags,
            color_tag: read.color.tag_byte(),
        }
    }
}

/// Compact retained SV/WT read owned by [`SvWindow`].
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct CollectedSvRead {
    pos: Pos1,
    end_pos: Pos1,
    qname_hash: u64,
    flags: u16,
    mapq: u8,
    mate_mapq: Option<u8>,
    color: SampleColor,
    stratum: ReadStratum,
    packed_flags: u8,
    platform: Option<crate::hybrid::PlatformTag>,
    lead_soft_clip_bp: u16,
    trail_soft_clip_bp: u16,
    seq: Box<[u8]>,
    raw_qual: Box<[u8]>,
}

const _: () = assert!(CollectedSvRead::estimated_bytes_for(116, 116) == 384);

#[inline]
fn extract_cigar_soft_clip_summary(cigar: &[(u32, CigarKind)]) -> (u16, u16, bool) {
    if cigar.is_empty() {
        return (0, 0, false);
    }
    let mut idx = 0usize;
    let mut lead_soft = 0u32;
    let mut has_hc_or_indel = false;
    while let Some(&(len, kind)) = cigar.get(idx) {
        match kind {
            CigarKind::SoftClip => {
                lead_soft = lead_soft.saturating_add(len);
                idx = idx.saturating_add(1);
            }
            CigarKind::HardClip => {
                has_hc_or_indel = true;
                idx = idx.saturating_add(1);
            }
            CigarKind::Pad => {
                idx = idx.saturating_add(1);
            }
            _ => break,
        }
    }
    let mut end_excl = cigar.len();
    let mut trail_soft = 0u32;
    while end_excl > idx {
        let Some(&(len, kind)) = cigar.get(end_excl - 1) else {
            break;
        };
        match kind {
            CigarKind::SoftClip => {
                trail_soft = trail_soft.saturating_add(len);
                end_excl -= 1;
            }
            CigarKind::HardClip => {
                has_hc_or_indel = true;
                end_excl -= 1;
            }
            CigarKind::Pad => {
                end_excl -= 1;
            }
            _ => break,
        }
    }
    if let Some(mid) = cigar.get(idx..end_excl) {
        for &(len, kind) in mid {
            if len > 0
                && matches!(
                    kind,
                    CigarKind::Insertion
                        | CigarKind::Deletion
                        | CigarKind::Skip
                        | CigarKind::SoftClip
                        | CigarKind::HardClip
                )
            {
                has_hc_or_indel = true;
                break;
            }
        }
    }
    (
        u16::try_from(lead_soft).unwrap_or(u16::MAX),
        u16::try_from(trail_soft).unwrap_or(u16::MAX),
        has_hc_or_indel,
    )
}

impl CollectedSvRead {
    /// Exact accounted memory footprint (struct + `BTreeMap`/`BTreeSet` overhead + exact boxed slices).
    #[inline]
    #[must_use]
    pub const fn estimated_bytes_for(seq_len: usize, qual_len: usize) -> usize {
        std::mem::size_of::<ReservoirKey>()
            .saturating_add(std::mem::size_of::<Self>())
            .saturating_add(BTREE_ENTRY_OVERHEAD_BYTES)
            .saturating_add(seq_len)
            .saturating_add(qual_len)
    }

    #[inline]
    fn from_borrowed(
        read: &BorrowedSvRead<'_>,
        end_pos: Pos1,
        qname_hash: u64,
        stratum: ReadStratum,
        is_placed_oea: bool,
        is_short_clip_recount_only: bool,
        clip_summary: (u16, u16, bool),
    ) -> Self {
        let seq: Box<[u8]> = read.seq.into();
        let raw_qual: Box<[u8]> = match read.qual {
            QualSlice::Raw(q) => q.into(),
            QualSlice::Phred33(q) => q.iter().map(|&b| b.saturating_sub(33)).collect(),
        };
        let eff_mapq = if (read.flags & 0x0004) != 0 {
            0
        } else {
            read.mapq
        };

        let packed_flags = u8::from((read.flags & 0x0010) != 0)
            | (u8::from(is_placed_oea) << 1)
            | (u8::from(is_short_clip_recount_only) << 2)
            | (u8::from(clip_summary.2) << 3);

        Self {
            pos: read.pos,
            end_pos,
            qname_hash,
            flags: read.flags,
            mapq: eff_mapq,
            mate_mapq: read.mate_mapq,
            color: read.color,
            stratum,
            packed_flags,
            platform: read.platform,
            lead_soft_clip_bp: clip_summary.0,
            trail_soft_clip_bp: clip_summary.1,
            seq,
            raw_qual,
        }
    }

    /// Accounted byte footprint of `self`.
    #[inline]
    #[must_use]
    pub fn byte_footprint(&self) -> usize {
        Self::estimated_bytes_for(self.seq.len(), self.raw_qual.len())
    }

    /// Retained ASCII DNA sequence (`1..=MAX_READ_LEN_BP`).
    #[inline]
    #[must_use]
    pub fn seq(&self) -> &[u8] {
        &self.seq
    }

    /// Zero-allocation raw numeric Phred (`0..=93`) view (`QualSlice::Raw(&[])` when `QUAL = *`).
    #[inline]
    #[must_use]
    pub fn qual_slice(&self) -> QualSlice<'_> {
        QualSlice::Raw(&self.raw_qual)
    }

    /// Returns `true` when per-base quality scores are present (`false` when `QUAL = *`).
    #[inline]
    #[must_use]
    pub fn has_qual(&self) -> bool {
        !self.raw_qual.is_empty()
    }

    /// Sample origin (`Tumor` or `Normal`).
    #[inline]
    #[must_use]
    pub const fn color(&self) -> SampleColor {
        self.color
    }

    /// Stratum (`SvCandidate` or `Wildtype`).
    #[inline]
    #[must_use]
    pub const fn stratum(&self) -> ReadStratum {
        self.stratum
    }

    /// 1-based start coordinate.
    #[inline]
    #[must_use]
    pub const fn pos(&self) -> Pos1 {
        self.pos
    }

    /// 1-based inclusive end coordinate (`pos` for placed OEA reads).
    #[inline]
    #[must_use]
    pub const fn end_pos(&self) -> Pos1 {
        self.end_pos
    }

    /// SAM bitwise `FLAG`.
    #[inline]
    #[must_use]
    pub const fn flags(&self) -> u16 {
        self.flags
    }

    /// Mapping quality (`MAPQ`; `0` for `0x4` unmapped placed-OEA reads).
    #[inline]
    #[must_use]
    pub const fn mapq(&self) -> u8 {
        self.mapq
    }

    /// Optional mate mapping quality from the SAM `MQ` auxiliary tag.
    #[inline]
    #[must_use]
    pub const fn mate_mapq(&self) -> Option<u8> {
        self.mate_mapq
    }

    /// `true` when reverse-complemented (`(flags & 0x10) != 0`).
    #[inline]
    #[must_use]
    pub const fn is_rev(&self) -> bool {
        (self.packed_flags & (1 << 0)) != 0
    }

    /// `true` when collected via opt-in placed-OEA pass-through.
    #[inline]
    #[must_use]
    pub const fn is_placed_oea(&self) -> bool {
        (self.packed_flags & (1 << 1)) != 0
    }

    /// Deterministic 64-bit `QNAME` digest.
    #[inline]
    #[must_use]
    pub const fn qname_hash(&self) -> u64 {
        self.qname_hash
    }

    /// `true` when retained exclusively for post-confirmation short-overhang recounting (`C08-A2`)
    /// rather than De Bruijn graph candidate discovery.
    #[inline]
    #[must_use]
    pub const fn is_short_clip_recount_only(&self) -> bool {
        (self.packed_flags & (1 << 2)) != 0
    }

    /// `true` when the CIGAR contained any hard-clip or internal indel/skip operation.
    #[inline]
    #[must_use]
    pub const fn has_internal_indel_or_hard_clip(&self) -> bool {
        (self.packed_flags & (1 << 3)) != 0
    }

    /// Optional sequencing platform tag (`Some` strictly when `config.hybrid_active()`).
    #[inline]
    #[must_use]
    pub const fn platform(&self) -> Option<crate::hybrid::PlatformTag> {
        self.platform
    }

    /// Leading 5' soft-clip length in bp (`0` for unclipped or placed-OEA reads).
    #[inline]
    #[must_use]
    pub const fn lead_soft_clip_bp(&self) -> u16 {
        self.lead_soft_clip_bp
    }

    /// Trailing 3' soft-clip length in bp (`0` for unclipped or placed-OEA reads).
    #[inline]
    #[must_use]
    pub const fn trail_soft_clip_bp(&self) -> u16 {
        self.trail_soft_clip_bp
    }
}

#[derive(Clone, Debug, Default)]
struct StratumReservoir {
    reads: BTreeMap<ReservoirKey, CollectedSvRead>,
    used_bytes: usize,
}

#[derive(Clone, Debug, Default)]
struct TileStratumState {
    index: BTreeSet<(ReservoirKey, u32)>,
    used_bytes: usize,
    cutoff: Option<(ReservoirKey, u32)>,
}

impl TileStratumState {
    #[inline]
    fn update_cutoff(&mut self, evicted_key: (ReservoirKey, u32)) {
        self.cutoff = Some(match self.cutoff {
            Some(cur) if cur <= evicted_key => cur,
            _ => evicted_key,
        });
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum WindowInsertResult {
    Inserted,
    DuplicateOea,
    Rejected,
}

#[derive(Clone, Copy, Debug, Default)]
struct WindowSvSeenCounts {
    total_tumor: u64,
    total_normal: u64,
    discovery_tumor: u64,
    discovery_normal: u64,
}

/// One genomic window inside [`LocalSvCollector`] holding stratified `SV` and `WT` reservoirs.
#[derive(Clone, Debug)]
pub struct SvWindow {
    window_index: u32,
    core_start: Pos1,
    core_end: Pos1,
    capture_start: Pos1,
    capture_end: Pos1,
    sv_seen_tumor: u64,
    sv_seen_normal: u64,
    discovery_sv_seen_tumor: u64,
    discovery_sv_seen_normal: u64,
    sv: StratumReservoir,
    wt: StratumReservoir,
    oea_seen: BTreeMap<OeaDedupKey, ReservoirKey>,
    oea_by_priority: BTreeSet<(ReservoirKey, OeaDedupKey)>,
}

impl SvWindow {
    #[inline]
    fn new(
        window_index: u32,
        core_start: Pos1,
        core_end: Pos1,
        capture_start: Pos1,
        capture_end: Pos1,
        seen: WindowSvSeenCounts,
    ) -> Self {
        Self {
            window_index,
            core_start,
            core_end,
            capture_start,
            capture_end,
            sv_seen_tumor: seen.total_tumor,
            sv_seen_normal: seen.total_normal,
            discovery_sv_seen_tumor: seen.discovery_tumor,
            discovery_sv_seen_normal: seen.discovery_normal,
            sv: StratumReservoir::default(),
            wt: StratumReservoir::default(),
            oea_seen: BTreeMap::new(),
            oea_by_priority: BTreeSet::new(),
        }
    }

    #[inline]
    fn remove_read_entry(
        &mut self,
        stratum: ReadStratum,
        ev_k: &ReservoirKey,
    ) -> Option<(CollectedSvRead, bool)> {
        let sr = self.stratum_mut(stratum);
        let ev_read = sr.reads.remove(ev_k)?;
        let ev_b = ev_read.byte_footprint();
        sr.used_bytes = sr.used_bytes.saturating_sub(ev_b);
        let mut removed_oea = false;
        if ev_read.is_placed_oea() {
            let ev_dedup = (ev_read.color, ev_read.qname_hash, ev_read.flags & 0x00C0);
            if self.oea_seen.remove(&ev_dedup).is_some() {
                removed_oea = true;
            }
            self.oea_by_priority.remove(&(*ev_k, ev_dedup));
        }
        Some((ev_read, removed_oea))
    }

    #[inline]
    fn stratum_ref(&self, stratum: ReadStratum) -> &StratumReservoir {
        match stratum {
            ReadStratum::SvCandidate => &self.sv,
            ReadStratum::Wildtype => &self.wt,
        }
    }

    #[inline]
    fn stratum_mut(&mut self, stratum: ReadStratum) -> &mut StratumReservoir {
        match stratum {
            ReadStratum::SvCandidate => &mut self.sv,
            ReadStratum::Wildtype => &mut self.wt,
        }
    }

    /// 0-based window index within the parent tile.
    #[inline]
    #[must_use]
    pub const fn window_index(&self) -> u32 {
        self.window_index
    }

    /// 1-based inclusive core genomic start of this window.
    #[inline]
    #[must_use]
    pub const fn core_start(&self) -> Pos1 {
        self.core_start
    }

    /// 1-based inclusive core genomic end of this window.
    #[inline]
    #[must_use]
    pub const fn core_end(&self) -> Pos1 {
        self.core_end
    }

    /// 1-based inclusive halo-expanded read-capture start of this window.
    #[inline]
    #[must_use]
    pub const fn capture_start(&self) -> Pos1 {
        self.capture_start
    }

    /// 1-based inclusive halo-expanded read-capture end of this window.
    #[inline]
    #[must_use]
    pub const fn capture_end(&self) -> Pos1 {
        self.capture_end
    }

    /// Number of retained [`ReadStratum::SvCandidate`] reads in this window.
    #[inline]
    #[must_use]
    pub fn sv_count(&self) -> usize {
        self.sv.reads.len()
    }

    /// Number of retained discovery-eligible (`!is_short_clip_recount_only`) `SV` reads in this window.
    #[inline]
    #[must_use]
    pub fn discovery_sv_count(&self) -> usize {
        self.sv
            .reads
            .values()
            .filter(|r| !r.is_short_clip_recount_only())
            .count()
    }

    /// Valid `SV`-stratum reads observed for `color` in this window before downsampling.
    #[inline]
    #[must_use]
    pub const fn sv_seen(&self, color: SampleColor) -> u64 {
        match color {
            SampleColor::Tumor => self.sv_seen_tumor,
            SampleColor::Normal => self.sv_seen_normal,
        }
    }

    /// Valid discovery-eligible (`!is_short_clip_recount_only`) `SV` reads observed for `color`
    /// in this window before downsampling.
    #[inline]
    #[must_use]
    pub const fn discovery_sv_seen(&self, color: SampleColor) -> u64 {
        match color {
            SampleColor::Tumor => self.discovery_sv_seen_tumor,
            SampleColor::Normal => self.discovery_sv_seen_normal,
        }
    }

    /// Retained `SV`-stratum reads for `color` currently held in this window.
    #[inline]
    #[must_use]
    pub fn sv_retained_count(&self, color: SampleColor) -> usize {
        self.sv.reads.values().filter(|r| r.color == color).count()
    }

    /// Retained discovery-eligible (`!is_short_clip_recount_only`) `SV` reads for `color`
    /// currently held in this window.
    #[inline]
    #[must_use]
    pub fn discovery_sv_retained_count(&self, color: SampleColor) -> usize {
        self.sv
            .reads
            .values()
            .filter(|r| r.color == color && !r.is_short_clip_recount_only())
            .count()
    }

    /// Number of retained [`ReadStratum::Wildtype`] reads in this window.
    #[inline]
    #[must_use]
    pub fn wt_count(&self) -> usize {
        self.wt.reads.len()
    }

    /// Total retained reads (`sv_count() + wt_count()`) in this window.
    #[inline]
    #[must_use]
    pub fn total_count(&self) -> usize {
        self.sv.reads.len().saturating_add(self.wt.reads.len())
    }

    /// Returns `true` when zero reads remain in either reservoir.
    #[inline]
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.sv.reads.is_empty() && self.wt.reads.is_empty()
    }

    /// Accounted bytes currently used by the `SV` reservoir in this window.
    #[inline]
    #[must_use]
    pub const fn sv_bytes(&self) -> usize {
        self.sv.used_bytes
    }

    /// Accounted bytes currently used by the `WT` reservoir in this window.
    #[inline]
    #[must_use]
    pub const fn wt_bytes(&self) -> usize {
        self.wt.used_bytes
    }

    /// Total accounted bytes (`sv_bytes() + wt_bytes() <= max_window_bytes <= MAX_WINDOW_BYTES`).
    #[inline]
    #[must_use]
    pub const fn used_bytes(&self) -> usize {
        self.sv.used_bytes.saturating_add(self.wt.used_bytes)
    }

    /// Deterministically ordered iterator over retained `SV` reads (by `ReservoirKey`).
    #[inline]
    #[must_use]
    pub fn sv_reads(&self) -> impl ExactSizeIterator<Item = &CollectedSvRead> {
        self.sv.reads.values()
    }

    /// Deterministically ordered iterator over retained `WT` reads (by `ReservoirKey`).
    #[inline]
    #[must_use]
    pub fn wt_reads(&self) -> impl ExactSizeIterator<Item = &CollectedSvRead> {
        self.wt.reads.values()
    }

    /// Returns all retained reads sorted in canonical arrival-order-independent coordinate order.
    ///
    /// Orders `SV` before `WT` at identical coordinates and breaks ties deterministically.
    #[must_use]
    pub fn ordered_reads(&self) -> Vec<&CollectedSvRead> {
        let mut out: Vec<(&ReservoirKey, &CollectedSvRead)> =
            Vec::with_capacity(self.total_count());
        out.extend(self.sv.reads.iter());
        out.extend(self.wt.reads.iter());
        out.sort_by_key(|(k, r)| {
            (
                r.pos,
                r.end_pos,
                r.stratum,
                r.color,
                r.is_placed_oea(),
                r.flags,
                r.qname_hash,
                **k,
            )
        });
        out.into_iter().map(|(_, r)| r).collect()
    }
}

/// Diagnostic stream counters accumulated by [`LocalSvCollector`].
#[non_exhaustive]
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct CollectorStats {
    /// Total input records examined.
    pub records_observed: u64,
    /// Valid [`ReadStratum::SvCandidate`] reads observed before reservoir downsampling.
    pub sv_candidates_seen: u64,
    /// Discovery-eligible (`!is_short_clip_recount_only`) `SV` reads observed before downsampling.
    pub discovery_sv_seen: u64,
    /// Low-tier `3..5 bp` recount-only `SV` reads observed before downsampling.
    pub recount_only_sv_seen: u64,
    /// Valid [`ReadStratum::Wildtype`] reads observed before reservoir downsampling.
    pub wt_reads_seen: u64,
    /// Valid placed OEA reads accepted (post-dedup, before reservoir downsampling).
    pub placed_oea_seen: u64,
    /// Duplicate placed OEA reads dropped by `(SampleColor, qname_hash, flags & 0xC0)` dedup.
    pub duplicate_oea_dropped: u64,
    /// Reads dropped due to `SV` reservoir byte caps (`window` or `tile`).
    pub sv_evicted_or_skipped: u64,
    /// Discovery-eligible (`!is_short_clip_recount_only`) `SV` reads dropped due to byte caps.
    pub discovery_sv_evicted_or_skipped: u64,
    /// Low-tier `3..5 bp` recount-only `SV` reads dropped due to byte caps.
    pub recount_only_sv_evicted_or_skipped: u64,
    /// Reads dropped due to `WT` reservoir byte caps (`window` or `tile`).
    pub wt_evicted_or_skipped: u64,
    /// Reads rejected due to empty/`*` `SEQ` or exceeding [`MAX_READ_LEN_BP`] / [`MAX_PLACED_OEA_SEQ_LEN`].
    pub rejected_empty_or_oversized: u64,
    pub span_windows_truncated: u64,
    /// Reads rejected due to SAM flags, low `MAPQ`, invalid coordinates/CIGAR, or outside tile.
    pub rejected_filtered_or_outside: u64,
}

/// Window-sliced, byte-bounded, deterministic local SV read collector.
///
/// Enforces strict two-level byte caps (`used_win <= max_window_bytes` and
/// `used_tile <= max_tile_bytes`). Retained read sets are 1-pass permutation-invariant for
/// single-window variable-size and multi-window uniform-size streams, and deterministic under
/// fixed coordinate-sorted stream order for multi-window mixed-length streams (where simultaneous
/// `used_win <= W` and `used_tile <= T` caps make 1-pass variable-size permutation invariance
/// impossible without violating `W` or `T`).
#[derive(Clone, Debug)]
pub struct LocalSvCollector {
    chr: String,
    tile_start: Pos1,
    tile_end: Pos1,
    num_windows: u32,
    config: CollectorConfig,
    win_sv_budget: usize,
    win_wt_budget: usize,
    tile_sv_budget: usize,
    tile_wt_budget: usize,
    max_oea_dedup_entries: usize,
    total_oea_dedup_entries: usize,
    windows: BTreeMap<u32, SvWindow>,
    /// Persistent per-window priority cutoffs keyed by `(w_idx, stratum)` (`0 <= w_idx < num_windows`).
    /// Never deleted on `windows.remove` (required for deterministic retention); strictly bounded
    /// to `<= 2 * num_windows <= 2 * MAX_LOGICAL_WINDOWS` entries and pre-reserved in `cutoff_budget`.
    window_cutoffs: BTreeMap<(u32, ReadStratum), ReservoirKey>,
    /// Persistent per-window total and discovery-only `SV` seen counters (`0 <= w_idx < num_windows`).
    window_sv_seen: BTreeMap<u32, WindowSvSeenCounts>,
    window_cutoff_entries: usize,
    tile_sv: TileStratumState,
    tile_wt: TileStratumState,
    stats: CollectorStats,
}

impl LocalSvCollector {
    /// Creates a bounded collector over 1-based inclusive `[tile_start, tile_end]` on `chr`.
    ///
    /// # Errors
    /// Returns [`VardictError::Parse`] if `chr` is empty, `tile_start.0 == 0`,
    /// `tile_start > tile_end`, `tile_end.0 > i32::MAX as u32`, `config.validate()` fails,
    /// the logical window count exceeds [`MAX_LOGICAL_WINDOWS`], or the pre-reserved persistent
    /// cutoff metadata budget (`2 * num_windows * 64 B`) leaves no read capacity within
    /// `config.max_tile_bytes` (after any placed-OEA dedup reservation).
    pub fn new(
        chr: impl Into<String>,
        tile_start: Pos1,
        tile_end: Pos1,
        mut config: CollectorConfig,
    ) -> Result<Self, VardictError> {
        let chr = chr.into();
        if chr.is_empty() {
            return Err(VardictError::Parse(
                "LocalSvCollector::new requires non-empty chromosome name".to_string(),
            ));
        }
        if tile_start.0 == 0 || tile_start.0 > tile_end.0 {
            return Err(VardictError::Parse(format!(
                "LocalSvCollector invalid 1-based tile interval {}..={}",
                tile_start.0, tile_end.0
            )));
        }
        if u64::from(tile_end.0) > i32::MAX as u64 {
            return Err(VardictError::Parse(format!(
                "LocalSvCollector tile_end ({}) exceeds i32::MAX",
                tile_end.0
            )));
        }
        config.validate()?;
        config.max_window_bytes = config.max_window_bytes.min(MAX_WINDOW_BYTES);
        config.max_tile_bytes = config.max_tile_bytes.min(MAX_TILE_BYTES);
        config.max_window_bytes = config.max_window_bytes.min(config.max_tile_bytes);

        let span_minus_1 = tile_end.0 - tile_start.0;
        let num_windows = (span_minus_1 / config.window_size_bp).saturating_add(1);
        if num_windows > MAX_LOGICAL_WINDOWS {
            return Err(VardictError::Parse(format!(
                "LocalSvCollector logical window count ({num_windows}) exceeds MAX_LOGICAL_WINDOWS ({MAX_LOGICAL_WINDOWS}); increase window_size_bp or split tile"
            )));
        }

        let (oea_dedup_budget, max_oea_dedup_entries) = config.oea_dedup_budget_and_entries();
        let rem_tile_cap = config.max_tile_bytes.saturating_sub(oea_dedup_budget);
        let cutoff_budget = (num_windows as usize)
            .saturating_mul(2)
            .saturating_mul(WINDOW_CUTOFF_ENTRY_BYTES);
        if cutoff_budget >= rem_tile_cap {
            return Err(VardictError::Parse(format!(
                "LocalSvCollector cutoff_budget ({cutoff_budget} B for num_windows = {num_windows}) must be < rem_tile_cap ({rem_tile_cap} B after {oea_dedup_budget} B OEA dedup reservation; increase max_tile_bytes or window_size_bp)"
            )));
        }

        let sv_pct = usize::from(config.sv_budget_percent);
        let win_sv_budget = ((config.max_window_bytes.saturating_mul(sv_pct)) / 100)
            .max(usize::from(config.max_window_bytes > 0));
        let raw_win_wt_budget = config.max_window_bytes.saturating_sub(win_sv_budget);
        let win_wt_budget = config
            .max_window_wt_bytes
            .map_or(raw_win_wt_budget, |cap| raw_win_wt_budget.min(cap));

        let tile_read_cap = rem_tile_cap.saturating_sub(cutoff_budget);
        let tile_sv_budget =
            ((tile_read_cap.saturating_mul(sv_pct)) / 100).max(usize::from(tile_read_cap > 0));
        let tile_wt_budget = tile_read_cap.saturating_sub(tile_sv_budget);

        Ok(Self {
            chr,
            tile_start,
            tile_end,
            num_windows,
            config,
            win_sv_budget,
            win_wt_budget,
            tile_sv_budget,
            tile_wt_budget,
            max_oea_dedup_entries,
            total_oea_dedup_entries: 0,
            windows: BTreeMap::new(),
            window_cutoffs: BTreeMap::new(),
            window_sv_seen: BTreeMap::new(),
            window_cutoff_entries: 0,
            tile_sv: TileStratumState::default(),
            tile_wt: TileStratumState::default(),
            stats: CollectorStats::default(),
        })
    }

    /// Creates a bounded collector over `[tile_start, tile_end]` using [`CollectorConfig::default`].
    ///
    /// # Errors
    /// Propagates validation errors from [`Self::new`].
    pub fn with_defaults(
        chr: impl Into<String>,
        tile_start: Pos1,
        tile_end: Pos1,
    ) -> Result<Self, VardictError> {
        Self::new(chr, tile_start, tile_end, CollectorConfig::default())
    }

    /// Chromosome name of this tile.
    #[inline]
    #[must_use]
    pub fn chr(&self) -> &str {
        &self.chr
    }

    /// 1-based inclusive tile start coordinate.
    #[inline]
    #[must_use]
    pub const fn tile_start(&self) -> Pos1 {
        self.tile_start
    }

    /// 1-based inclusive tile end coordinate.
    #[inline]
    #[must_use]
    pub const fn tile_end(&self) -> Pos1 {
        self.tile_end
    }

    /// Total logical window slots covering `[tile_start, tile_end]`.
    #[inline]
    #[must_use]
    pub const fn num_windows(&self) -> u32 {
        self.num_windows
    }

    /// Active collector configuration.
    #[inline]
    #[must_use]
    pub const fn config(&self) -> &CollectorConfig {
        &self.config
    }

    /// Diagnostic collection counters.
    #[inline]
    #[must_use]
    pub const fn stats(&self) -> &CollectorStats {
        &self.stats
    }

    /// Ordered map of non-empty genomic windows (`BTreeMap<u32, SvWindow>`).
    #[inline]
    #[must_use]
    pub const fn windows(&self) -> &BTreeMap<u32, SvWindow> {
        &self.windows
    }

    /// Looks up a populated genomic window by 0-based `window_index`.
    #[inline]
    #[must_use]
    pub fn window(&self, window_index: u32) -> Option<&SvWindow> {
        self.windows.get(&window_index)
    }

    /// Returns `true` when any [`ReadStratum::Wildtype`] read was evicted or downsampled out of
    /// `window_index` (either by `window_cutoffs` or `tile_wt.cutoff`).
    #[inline]
    #[must_use]
    pub fn window_wt_downsampled(&self, window_index: u32) -> bool {
        self.tile_wt.cutoff.is_some()
            || self
                .window_cutoffs
                .contains_key(&(window_index, ReadStratum::Wildtype))
    }

    /// Returns up to [`crate::counters::MAX_SV_CAP_EXAMPLE_LOCI`] (`3`) lexicographically-smallest
    /// `chrom:start-end` window/tile loci where [`ReadStratum::SvCandidate`] reads were evicted.
    ///
    /// Allocates nothing when `self.stats.sv_evicted_or_skipped == 0`.
    #[must_use]
    pub fn sv_evicted_example_loci(&self) -> BTreeSet<String> {
        let mut out = BTreeSet::new();
        if self.stats.sv_evicted_or_skipped == 0 {
            return out;
        }
        for &(w_idx, stratum) in self.window_cutoffs.keys() {
            if stratum != ReadStratum::SvCandidate {
                continue;
            }
            let (core_start, core_end, _, _) = self.window_bounds(w_idx);
            let loc = format!("{}:{}-{}", self.chr, core_start.0, core_end.0);
            if out.len() < crate::counters::MAX_SV_CAP_EXAMPLE_LOCI {
                out.insert(loc);
            } else if out.last().is_some_and(|max_cur| loc < *max_cur) {
                out.pop_last();
                out.insert(loc);
            }
        }
        if out.is_empty() {
            out.insert(format!(
                "{}:{}-{}",
                self.chr, self.tile_start.0, self.tile_end.0
            ));
        }
        out
    }

    /// Returns up to [`crate::counters::MAX_SV_CAP_EXAMPLE_LOCI`] (`3`) lexicographically-smallest
    /// `chrom:start-end` window/tile loci where discovery-eligible (`!is_short_clip_recount_only`)
    /// [`ReadStratum::SvCandidate`] reads were evicted or skipped.
    ///
    /// Allocates nothing when `self.stats.discovery_sv_evicted_or_skipped == 0`.
    #[must_use]
    pub fn discovery_sv_evicted_example_loci(&self) -> BTreeSet<String> {
        let mut out = BTreeSet::new();
        if self.stats.discovery_sv_evicted_or_skipped == 0 {
            return out;
        }
        for (&(w_idx, stratum), cutoff_key) in &self.window_cutoffs {
            if stratum != ReadStratum::SvCandidate || cutoff_key.recount_tier != 0 {
                continue;
            }
            let (core_start, core_end, _, _) = self.window_bounds(w_idx);
            let loc = format!("{}:{}-{}", self.chr, core_start.0, core_end.0);
            if out.len() < crate::counters::MAX_SV_CAP_EXAMPLE_LOCI {
                out.insert(loc);
            } else if out.last().is_some_and(|max_cur| loc < *max_cur) {
                out.pop_last();
                out.insert(loc);
            }
        }
        if out.is_empty() {
            out.insert(format!(
                "{}:{}-{}",
                self.chr, self.tile_start.0, self.tile_end.0
            ));
        }
        out
    }

    /// Maps a 1-based coordinate inside `[tile_start, tile_end]` to its core 0-based window index.
    #[inline]
    #[must_use]
    pub const fn window_index_for_pos(&self, pos: Pos1) -> Option<u32> {
        if pos.0 < self.tile_start.0 || pos.0 > self.tile_end.0 {
            return None;
        }
        Some((pos.0 - self.tile_start.0) / self.config.window_size_bp)
    }

    /// Accounted bytes of active per-window placed-OEA deduplication entries
    /// (subsumed within [`Self::used_tile_bytes`] reservoir B-tree overhead).
    #[inline]
    #[must_use]
    pub const fn oea_dedup_bytes(&self) -> usize {
        self.total_oea_dedup_entries
            .saturating_mul(OEA_DEDUP_ENTRY_BYTES)
    }

    /// Accounted bytes of active persistent per-window priority cutoff entries
    /// (`window_cutoffs.len() * 64 B`).
    ///
    /// Strictly bounded by the pre-reserved cutoff metadata budget
    /// `2 * num_windows * 64 B` (`<= 2 * MAX_LOGICAL_WINDOWS * 64 B = 2 MiB`) and included in
    /// [`Self::used_tile_bytes`].
    #[inline]
    #[must_use]
    pub const fn window_cutoff_bytes(&self) -> usize {
        self.window_cutoff_entries
            .saturating_mul(WINDOW_CUTOFF_ENTRY_BYTES)
    }

    /// Total accounted bytes across all windows (`SV + WT`) plus persistent per-window
    /// priority cutoff metadata ([`Self::window_cutoff_bytes`]).
    ///
    /// Guaranteed never to exceed `config.max_tile_bytes <= MAX_TILE_BYTES` because
    /// `tile_sv_budget + tile_wt_budget + oea_dedup_budget + cutoff_budget <= config.max_tile_bytes`
    /// and `window_cutoffs.len() <= 2 * num_windows`.
    #[inline]
    #[must_use]
    pub const fn used_tile_bytes(&self) -> usize {
        self.tile_sv
            .used_bytes
            .saturating_add(self.tile_wt.used_bytes)
            .saturating_add(self.window_cutoff_bytes())
    }

    /// Classifies `read` into [`ReadStratum::SvCandidate`] vs [`ReadStratum::Wildtype`].
    #[must_use]
    pub fn classify_stratum(
        &self,
        read: &BorrowedSvRead<'_>,
        is_placed_oea: bool,
        index: Option<&RefKmerIndex>,
    ) -> ReadStratum {
        if is_placed_oea
            || (read.flags & 0x0800) != 0
            || ((read.flags & 0x0001) != 0 && (read.flags & 0x0008) != 0)
            || read.sa_present
            || read.inter_chrom_mate
        {
            return ReadStratum::SvCandidate;
        }

        for &(op_len, kind) in read.cigar {
            match kind {
                CigarKind::SoftClip | CigarKind::HardClip if op_len >= self.config.min_clip_bp => {
                    return ReadStratum::SvCandidate;
                }
                CigarKind::Insertion | CigarKind::Deletion
                    if op_len >= self.config.min_indel_bp =>
                {
                    return ReadStratum::SvCandidate;
                }
                _ => {}
            }
        }

        if let Some(nm) = read.nm {
            if nm >= self.config.min_nm_for_sv {
                return ReadStratum::SvCandidate;
            }
        }

        if let Some(idx) = index {
            if !scan_read_kmer_jumps(read.seq, Some(read.qual), self.config.min_base_q, idx)
                .is_empty()
            {
                return ReadStratum::SvCandidate;
            }
        }

        ReadStratum::Wildtype
    }

    /// Streams all intersecting records from an indexed BAM or CRAM file into `self`.
    ///
    /// Uses `BamPreFilter::from_config(bam_config).with_allow_placed_oea(self.config.allow_placed_oea)`
    /// so placed OEA reads are passed symmetrically on BAM and CRAM **only** when opted in.
    ///
    /// # Errors
    /// Propagates alignment or index I/O errors from [`query_region_iter_with_prefilter`].
    pub fn collect_region(
        &mut self,
        alignment_path: impl AsRef<Path>,
        color: SampleColor,
        bam_config: &Config,
        index: Option<&RefKmerIndex>,
    ) -> Result<u64, VardictError> {
        let prefilter = BamPreFilter::from_config(bam_config)
            .with_allow_placed_oea(self.config.allow_placed_oea);
        let mut feed = query_region_iter_with_prefilter(
            alignment_path.as_ref(),
            &self.chr,
            self.tile_start.to_zero_based(),
            Pos0(self.tile_end.0),
            bam_config,
            prefilter,
        )?;
        let mut rec = SamRecord::new();
        let mut accepted = 0u64;
        while feed.next_into(&mut rec)? {
            if matches!(
                self.observe_sam_record_with_index(&rec, color, index),
                ObserveOutcome::Accepted { .. }
            ) {
                accepted = accepted.saturating_add(1);
            }
        }
        Ok(accepted)
    }

    /// Ingests a decoded [`SamRecord`] without a [`RefKmerIndex`].
    #[inline]
    pub fn observe_sam_record(&mut self, record: &SamRecord, color: SampleColor) -> ObserveOutcome {
        self.observe_sam_record_with_index(record, color, None)
    }

    /// Ingests a decoded [`SamRecord`] with an optional [`RefKmerIndex`] for k-mer jump promotion.
    pub fn observe_sam_record_with_index(
        &mut self,
        record: &SamRecord,
        color: SampleColor,
        index: Option<&RefKmerIndex>,
    ) -> ObserveOutcome {
        self.observe_sam_record_inner(record, color, index, false)
    }

    /// Ingests a decoded [`SamRecord`] strictly as post-confirmation short-overhang recount
    /// evidence (`is_short_clip_recount_only = true`), never promoting it to discovery/assembly.
    pub fn observe_sam_record_recount_only(
        &mut self,
        record: &SamRecord,
        color: SampleColor,
    ) -> ObserveOutcome {
        self.observe_sam_record_inner(record, color, None, true)
    }

    fn observe_sam_record_inner(
        &mut self,
        record: &SamRecord,
        color: SampleColor,
        index: Option<&RefKmerIndex>,
        force_recount_only: bool,
    ) -> ObserveOutcome {
        if record.platform == Some(crate::hybrid::PlatformTag::Rna) {
            return ObserveOutcome::FilteredFlagsOrUnmapped;
        }
        match record.reference_name.as_deref() {
            Some(rn) if rn == self.chr => {}
            _ => {
                self.stats.records_observed = self.stats.records_observed.saturating_add(1);
                self.stats.rejected_filtered_or_outside =
                    self.stats.rejected_filtered_or_outside.saturating_add(1);
                return ObserveOutcome::OutsideTile;
            }
        }
        let Some(pos) = record.alignment_start else {
            self.stats.records_observed = self.stats.records_observed.saturating_add(1);
            self.stats.rejected_filtered_or_outside =
                self.stats.rejected_filtered_or_outside.saturating_add(1);
            return ObserveOutcome::RejectedInvalidCoordsOrCigar;
        };

        let paired_mate_mapped = (record.flags & 0x0001) != 0 && (record.flags & 0x0008) == 0;
        let inter_chrom_mate = paired_mate_mapped
            && record
                .mate_reference_name
                .as_deref()
                .is_some_and(|mr| !mr.is_empty() && mr != "*" && !mate_reference_is_equal(record));
        let sa_present = record.sa.as_deref().is_some_and(|s| !s.is_empty());

        let qual = if record.quality_scores.is_empty()
            || (record.sequence.len() != 1 && record.quality_scores.as_slice() == b"*")
        {
            QualSlice::Phred33(&[])
        } else {
            QualSlice::Phred33(&record.quality_scores)
        };

        let mapq = if (record.flags & 0x0004) != 0 {
            0
        } else {
            record.mapping_quality.unwrap_or(255)
        };

        let borrowed = BorrowedSvRead {
            qname: &record.name,
            flags: record.flags,
            pos,
            mapq,
            mate_mapq: record.mq,
            cigar: &record.cigar,
            seq: &record.sequence,
            qual,
            sa_present,
            inter_chrom_mate,
            nm: record.nm,
            color,
            platform: record.platform,
        };
        self.observe_read_inner(borrowed, index, force_recount_only)
    }

    /// Validates, classifies, deduplicates, and inserts `read` into overlapping window reservoirs.
    pub fn observe_read(
        &mut self,
        read: BorrowedSvRead<'_>,
        index: Option<&RefKmerIndex>,
    ) -> ObserveOutcome {
        self.observe_read_inner(read, index, false)
    }

    fn observe_read_inner(
        &mut self,
        mut read: BorrowedSvRead<'_>,
        index: Option<&RefKmerIndex>,
        force_recount_only: bool,
    ) -> ObserveOutcome {
        self.stats.records_observed = self.stats.records_observed.saturating_add(1);

        if read.seq.is_empty() || read.seq == b"*" || read.seq.len() > MAX_READ_LEN_BP {
            self.stats.rejected_empty_or_oversized =
                self.stats.rejected_empty_or_oversized.saturating_add(1);
            return ObserveOutcome::RejectedEmptyOrOversized;
        }

        if read.pos.0 == 0 || u64::from(read.pos.0) > i32::MAX as u64 {
            self.stats.rejected_filtered_or_outside =
                self.stats.rejected_filtered_or_outside.saturating_add(1);
            return ObserveOutcome::RejectedInvalidCoordsOrCigar;
        }

        if !read.qual.is_empty() && read.qual.len() != read.seq.len() {
            self.stats.rejected_filtered_or_outside =
                self.stats.rejected_filtered_or_outside.saturating_add(1);
            return ObserveOutcome::RejectedInvalidCoordsOrCigar;
        }

        let reject_mask = if self.config.reject_dup {
            REJECT_NON_PRIMARY_QC_MASK | SAM_FLAG_DUP
        } else {
            REJECT_NON_PRIMARY_QC_MASK
        };
        if (read.flags & reject_mask) != 0 {
            self.stats.rejected_filtered_or_outside =
                self.stats.rejected_filtered_or_outside.saturating_add(1);
            return ObserveOutcome::FilteredFlagsOrUnmapped;
        }

        let is_unmapped = (read.flags & 0x0004) != 0;
        let is_placed_oea = if is_unmapped {
            read.mapq = 0;
            if !self.config.allow_placed_oea
                || !is_placed_oea_flags_with_dup(read.flags, self.config.reject_dup)
            {
                self.stats.rejected_filtered_or_outside =
                    self.stats.rejected_filtered_or_outside.saturating_add(1);
                return ObserveOutcome::FilteredFlagsOrUnmapped;
            }
            if read.seq.len() > MAX_PLACED_OEA_SEQ_LEN {
                self.stats.rejected_empty_or_oversized =
                    self.stats.rejected_empty_or_oversized.saturating_add(1);
                return ObserveOutcome::RejectedEmptyOrOversized;
            }
            true
        } else {
            if read.mapq < self.config.min_mapq {
                self.stats.rejected_filtered_or_outside =
                    self.stats.rejected_filtered_or_outside.saturating_add(1);
                return ObserveOutcome::FilteredLowMapq;
            }
            false
        };

        let Some(end_pos) =
            compute_validated_end_pos(read.pos, read.cigar, read.seq.len(), is_placed_oea)
        else {
            self.stats.rejected_filtered_or_outside =
                self.stats.rejected_filtered_or_outside.saturating_add(1);
            return ObserveOutcome::RejectedInvalidCoordsOrCigar;
        };

        if end_pos.0 < self.tile_start.0 || read.pos.0 > self.tile_end.0 {
            self.stats.rejected_filtered_or_outside =
                self.stats.rejected_filtered_or_outside.saturating_add(1);
            return ObserveOutcome::OutsideTile;
        }

        let (qname_hash, flag_mate_bits) = oea_dedup_key(read.qname, read.flags);
        let dedup_tuple = (read.color, qname_hash, flag_mate_bits);

        let eff_cigar = if is_placed_oea { &[] } else { read.cigar };
        let clip_summary = extract_cigar_soft_clip_summary(eff_cigar);
        let (target_windows, target_len, span_trunc) = self
            .overlapping_windows_for_span_with_trunc(read.pos, end_pos, eff_cigar, is_placed_oea);
        if span_trunc {
            self.stats.span_windows_truncated = self.stats.span_windows_truncated.saturating_add(1);
        }

        if is_placed_oea
            && target_windows
                .get(..target_len)
                .unwrap_or(&[])
                .iter()
                .any(|&w_idx| {
                    self.windows
                        .get(&w_idx)
                        .is_some_and(|w| w.oea_seen.contains_key(&dedup_tuple))
                })
        {
            self.stats.duplicate_oea_dropped = self.stats.duplicate_oea_dropped.saturating_add(1);
            return ObserveOutcome::DuplicateOea;
        }

        if is_placed_oea {
            self.stats.placed_oea_seen = self.stats.placed_oea_seen.saturating_add(1);
        }
        let max_soft_clip = u32::from(clip_summary.0.max(clip_summary.1));
        let min_recount_clip = self.config.recount_min_clip_bp.max(1);
        let (stratum, is_short_clip_recount_only) = if force_recount_only {
            if !is_placed_oea && max_soft_clip >= min_recount_clip {
                (ReadStratum::SvCandidate, true)
            } else {
                (ReadStratum::Wildtype, false)
            }
        } else {
            let base_stratum = self.classify_stratum(&read, is_placed_oea, index);
            if base_stratum == ReadStratum::Wildtype
                && !is_placed_oea
                && self.config.recount_min_clip_bp < self.config.min_clip_bp
                && max_soft_clip >= min_recount_clip
            {
                (ReadStratum::SvCandidate, true)
            } else {
                (base_stratum, false)
            }
        };
        let key = ReservoirKey::compute_tiered(
            self.config.reservoir_seed,
            &read,
            is_short_clip_recount_only,
        );
        match stratum {
            ReadStratum::SvCandidate => {
                self.stats.sv_candidates_seen = self.stats.sv_candidates_seen.saturating_add(1);
                if is_short_clip_recount_only {
                    self.stats.recount_only_sv_seen =
                        self.stats.recount_only_sv_seen.saturating_add(1);
                } else {
                    self.stats.discovery_sv_seen = self.stats.discovery_sv_seen.saturating_add(1);
                }
            }
            ReadStratum::Wildtype => {
                self.stats.wt_reads_seen = self.stats.wt_reads_seen.saturating_add(1);
            }
        }

        let read_bytes = CollectedSvRead::estimated_bytes_for(read.seq.len(), read.qual.len());

        let mut windows_inserted = 0u8;
        let mut saw_duplicate_oea = false;
        for &w_idx in target_windows.get(..target_len).unwrap_or(&[]) {
            match self.try_insert_window_read(
                w_idx,
                stratum,
                key,
                read_bytes,
                &read,
                end_pos,
                qname_hash,
                dedup_tuple,
                (is_placed_oea, is_short_clip_recount_only, clip_summary),
            ) {
                WindowInsertResult::Inserted => {
                    windows_inserted = windows_inserted.saturating_add(1);
                }
                WindowInsertResult::DuplicateOea => {
                    saw_duplicate_oea = true;
                }
                WindowInsertResult::Rejected => {}
            }
        }

        if windows_inserted > 0 {
            ObserveOutcome::Accepted {
                stratum,
                windows_inserted,
            }
        } else if saw_duplicate_oea {
            self.stats.duplicate_oea_dropped = self.stats.duplicate_oea_dropped.saturating_add(1);
            ObserveOutcome::DuplicateOea
        } else {
            match stratum {
                ReadStratum::SvCandidate => {
                    self.stats.sv_evicted_or_skipped =
                        self.stats.sv_evicted_or_skipped.saturating_add(1);
                    if is_short_clip_recount_only {
                        self.stats.recount_only_sv_evicted_or_skipped = self
                            .stats
                            .recount_only_sv_evicted_or_skipped
                            .saturating_add(1);
                    } else {
                        self.stats.discovery_sv_evicted_or_skipped =
                            self.stats.discovery_sv_evicted_or_skipped.saturating_add(1);
                    }
                }
                ReadStratum::Wildtype => {
                    self.stats.wt_evicted_or_skipped =
                        self.stats.wt_evicted_or_skipped.saturating_add(1);
                }
            }
            ObserveOutcome::EvictedByReservoir { stratum }
        }
    }

    #[inline]
    fn window_bounds(&self, window_index: u32) -> (Pos1, Pos1, Pos1, Pos1) {
        let offset = u64::from(window_index).saturating_mul(u64::from(self.config.window_size_bp));
        let core_start_u64 = u64::from(self.tile_start.0).saturating_add(offset);
        let core_start = u32::try_from(core_start_u64)
            .unwrap_or(self.tile_end.0)
            .min(self.tile_end.0);
        let core_end = core_start
            .saturating_add(self.config.window_size_bp.saturating_sub(1))
            .min(self.tile_end.0);
        let capture_start = core_start
            .saturating_sub(self.config.window_halo_bp)
            .max(self.tile_start.0);
        let capture_end = core_end
            .saturating_add(self.config.window_halo_bp)
            .min(self.tile_end.0);
        (
            Pos1(core_start),
            Pos1(core_end),
            Pos1(capture_start),
            Pos1(capture_end),
        )
    }

    fn evict_window_entry(&mut self, w_idx: u32, stratum: ReadStratum, ev_k: ReservoirKey) {
        let tile_has_remaining = match stratum {
            ReadStratum::SvCandidate => {
                self.tile_sv.index.remove(&(ev_k, w_idx));
                self.tile_sv
                    .index
                    .range((ev_k, 0)..=(ev_k, u32::MAX))
                    .next()
                    .is_some()
            }
            ReadStratum::Wildtype => {
                self.tile_wt.index.remove(&(ev_k, w_idx));
                self.tile_wt
                    .index
                    .range((ev_k, 0)..=(ev_k, u32::MAX))
                    .next()
                    .is_some()
            }
        };
        let mut remove_empty_win = false;
        let mut actually_removed = false;
        if let Some(win) = self.windows.get_mut(&w_idx) {
            if let Some((ev_read, removed_oea)) = win.remove_read_entry(stratum, &ev_k) {
                actually_removed = true;
                let ev_b = ev_read.byte_footprint();
                match stratum {
                    ReadStratum::SvCandidate => {
                        self.tile_sv.used_bytes = self.tile_sv.used_bytes.saturating_sub(ev_b);
                    }
                    ReadStratum::Wildtype => {
                        self.tile_wt.used_bytes = self.tile_wt.used_bytes.saturating_sub(ev_b);
                    }
                }
                if removed_oea {
                    self.total_oea_dedup_entries = self.total_oea_dedup_entries.saturating_sub(1);
                }
            }
            remove_empty_win = win.is_empty();
        }
        if remove_empty_win {
            self.windows.remove(&w_idx);
        }
        if actually_removed && !tile_has_remaining {
            match stratum {
                ReadStratum::SvCandidate => {
                    self.stats.sv_evicted_or_skipped =
                        self.stats.sv_evicted_or_skipped.saturating_add(1);
                    if ev_k.recount_tier == 0 {
                        self.stats.discovery_sv_evicted_or_skipped =
                            self.stats.discovery_sv_evicted_or_skipped.saturating_add(1);
                    } else {
                        self.stats.recount_only_sv_evicted_or_skipped = self
                            .stats
                            .recount_only_sv_evicted_or_skipped
                            .saturating_add(1);
                    }
                }
                ReadStratum::Wildtype => {
                    self.stats.wt_evicted_or_skipped =
                        self.stats.wt_evicted_or_skipped.saturating_add(1);
                }
            }
        }
    }

    /// Records or lowers the persistent priority cutoff for `(w_idx, stratum)`.
    ///
    /// Entries are never deleted when a window empties (required for deterministic retention);
    /// because `w_idx < self.num_windows` and `ReadStratum` has 2 variants,
    /// `self.window_cutoffs.len() <= 2 * self.num_windows` is strictly bounded and its byte
    /// footprint (`<= cutoff_budget`) is pre-reserved out of `config.max_tile_bytes` in [`Self::new`].
    #[inline]
    fn update_window_cutoff(
        &mut self,
        w_idx: u32,
        stratum: ReadStratum,
        evicted_key: ReservoirKey,
    ) {
        use std::collections::btree_map::Entry;
        match self.window_cutoffs.entry((w_idx, stratum)) {
            Entry::Occupied(mut occ) => {
                if evicted_key < *occ.get() {
                    *occ.get_mut() = evicted_key;
                }
            }
            Entry::Vacant(vac) => {
                vac.insert(evicted_key);
                self.window_cutoff_entries = self.window_cutoff_entries.saturating_add(1);
            }
        }
    }

    /// Computes overlapping window indices on the stack without per-read heap allocation,
    /// splitting ONLY across `CigarKind::Skip` (`N`) or deletions `> window_size_bp`.
    #[inline]
    #[cfg(test)]
    fn overlapping_windows_for_span(
        &self,
        start: Pos1,
        end: Pos1,
        cigar: &[(u32, CigarKind)],
    ) -> ([u32; MAX_SPAN_WINDOWS], usize) {
        let (out, len, _) = self.overlapping_windows_for_span_with_trunc(start, end, cigar, false);
        (out, len)
    }

    #[inline]
    fn overlapping_windows_for_span_with_trunc(
        &self,
        start: Pos1,
        end: Pos1,
        cigar: &[(u32, CigarKind)],
        is_placed_oea: bool,
    ) -> ([u32; MAX_SPAN_WINDOWS], usize, bool) {
        let halo = if is_placed_oea {
            self.config
                .oea_window_halo_bp
                .map_or(self.config.window_halo_bp, |h| {
                    h.max(self.config.window_halo_bp)
                        .min(self.config.window_size_bp / 2)
                })
        } else {
            self.config.window_halo_bp
        };
        let ws = self.config.window_size_bp;
        let max_w = self.num_windows.saturating_sub(1);
        let mut out = [0u32; MAX_SPAN_WINDOWS];
        let mut len = 0usize;
        let mut truncated = false;
        let mut last_w: Option<u32> = None;

        let mut emit_segment = |seg_s: u32, seg_e: u32| {
            if seg_e < self.tile_start.0 || seg_s > self.tile_end.0 {
                return;
            }
            let cs = seg_s.max(self.tile_start.0);
            let ce = seg_e.min(self.tile_end.0);
            let lo_pos = cs.saturating_sub(halo).max(self.tile_start.0);
            let hi_pos = ce.saturating_add(halo).min(self.tile_end.0);
            let w_lo = ((lo_pos - self.tile_start.0) / ws).min(max_w);
            let w_hi = ((hi_pos - self.tile_start.0) / ws).min(max_w);
            let first_w = match last_w {
                Some(lw) => w_lo.max(lw.saturating_add(1)),
                None => w_lo,
            };
            if first_w <= w_hi {
                for w in first_w..=w_hi {
                    if let Some(slot) = out.get_mut(len) {
                        *slot = w;
                        len = len.saturating_add(1);
                        last_w = Some(w);
                    } else {
                        truncated = true;
                        return;
                    }
                }
            }
        };

        if cigar.is_empty() {
            emit_segment(start.0, end.0);
            return (out, len, truncated);
        }

        let mut cur_ref = start.0;
        let mut seg_start: Option<u32> = None;
        let mut seg_end = start.0;
        let mut any_emitted = false;

        for &(op_len, kind) in cigar {
            if op_len == 0 {
                continue;
            }
            match kind {
                CigarKind::Skip => {
                    if let Some(s) = seg_start.take() {
                        emit_segment(s, seg_end);
                        any_emitted = true;
                    }
                    cur_ref = cur_ref.saturating_add(op_len);
                }
                CigarKind::Deletion if op_len > ws => {
                    if let Some(s) = seg_start.take() {
                        emit_segment(s, seg_end);
                        any_emitted = true;
                    }
                    cur_ref = cur_ref.saturating_add(op_len);
                }
                CigarKind::Match
                | CigarKind::SequenceMatch
                | CigarKind::SequenceMismatch
                | CigarKind::Deletion => {
                    if seg_start.is_none() {
                        seg_start = Some(cur_ref);
                    }
                    seg_end = cur_ref.saturating_add(op_len - 1);
                    cur_ref = cur_ref.saturating_add(op_len);
                }
                CigarKind::Insertion => {
                    if seg_start.is_none() {
                        seg_start = Some(cur_ref);
                        seg_end = cur_ref;
                    }
                }
                CigarKind::SoftClip | CigarKind::HardClip | CigarKind::Pad => {}
            }
        }

        if let Some(s) = seg_start {
            emit_segment(s, seg_end);
        } else if !any_emitted {
            emit_segment(start.0, end.0);
        }
        (out, len, truncated)
    }

    #[expect(
        clippy::too_many_arguments,
        reason = "internal reservoir insertion threads precomputed key, footprint, dedup tuple, and endpoint scalars"
    )]
    fn try_insert_window_read(
        &mut self,
        w_idx: u32,
        stratum: ReadStratum,
        key: ReservoirKey,
        read_bytes: usize,
        read: &BorrowedSvRead<'_>,
        end_pos: Pos1,
        qname_hash: u64,
        dedup_tuple: OeaDedupKey,
        (is_placed_oea, is_short_clip_recount_only, clip_summary): (bool, bool, (u16, u16, bool)),
    ) -> WindowInsertResult {
        if let Some(win) = self.windows.get(&w_idx) {
            if is_placed_oea && win.oea_seen.contains_key(&dedup_tuple) {
                return WindowInsertResult::DuplicateOea;
            }
            if win.stratum_ref(stratum).reads.contains_key(&key) {
                return WindowInsertResult::Inserted;
            }
        }

        let (win_budget, tile_budget) = match stratum {
            ReadStratum::SvCandidate => (self.win_sv_budget, self.tile_sv_budget),
            ReadStratum::Wildtype => (self.win_wt_budget, self.tile_wt_budget),
        };
        let global_key = (key, w_idx);

        // Immediately reject unfittable reads WITHOUT modifying window/tile cutoffs or `oea_seen`.
        if read_bytes > win_budget || read_bytes > tile_budget {
            return WindowInsertResult::Rejected;
        }
        if is_placed_oea && self.max_oea_dedup_entries == 0 {
            return WindowInsertResult::Rejected;
        }

        if stratum == ReadStratum::SvCandidate {
            let entry = self.window_sv_seen.entry(w_idx).or_default();
            match read.color {
                SampleColor::Tumor => {
                    entry.total_tumor = entry.total_tumor.saturating_add(1);
                    if !is_short_clip_recount_only {
                        entry.discovery_tumor = entry.discovery_tumor.saturating_add(1);
                    }
                }
                SampleColor::Normal => {
                    entry.total_normal = entry.total_normal.saturating_add(1);
                    if !is_short_clip_recount_only {
                        entry.discovery_normal = entry.discovery_normal.saturating_add(1);
                    }
                }
            }
            if let Some(win) = self.windows.get_mut(&w_idx) {
                win.sv_seen_tumor = entry.total_tumor;
                win.sv_seen_normal = entry.total_normal;
                win.discovery_sv_seen_tumor = entry.discovery_tumor;
                win.discovery_sv_seen_normal = entry.discovery_normal;
            }
        }

        // Fast O(1) priority-prefix cutoff checks before any allocation, OEA mutation, or eviction.
        {
            let tile_state = match stratum {
                ReadStratum::SvCandidate => &self.tile_sv,
                ReadStratum::Wildtype => &self.tile_wt,
            };
            if tile_state.cutoff.is_some_and(|tc| global_key >= tc) {
                return WindowInsertResult::Rejected;
            }
        }
        if self
            .window_cutoffs
            .get(&(w_idx, stratum))
            .is_some_and(|&wc| key >= wc)
        {
            return WindowInsertResult::Rejected;
        }

        // Per-window OEA sub-cap pre-check (scoped strictly to `w_idx`, never mutating before acceptance).
        let mut oea_cap_evict: Option<(ReservoirKey, usize)> = None;
        if is_placed_oea {
            if let Some(win) = self.windows.get(&w_idx) {
                if win.oea_seen.len() >= self.max_oea_dedup_entries {
                    let Some(&(worst_oea_k, worst_oea_dedup)) = win.oea_by_priority.last() else {
                        return WindowInsertResult::Rejected;
                    };
                    if (key, dedup_tuple) >= (worst_oea_k, worst_oea_dedup) {
                        return WindowInsertResult::Rejected;
                    }
                    let oea_ev_b = win
                        .sv
                        .reads
                        .get(&worst_oea_k)
                        .map_or(0, CollectedSvRead::byte_footprint);
                    oea_cap_evict = Some((worst_oea_k, oea_ev_b));
                }
            }
        }
        let oea_ev_k_opt = oea_cap_evict.map(|(k, _)| k);
        let oea_ev_bytes = oea_cap_evict.map_or(0, |(_, b)| b);

        // Pre-check Step 1 (`win_budget`) feasibility without mutating state yet.
        let mut step1_evict_count = 0usize;
        let mut step1_evict_bytes = 0usize;
        let mut step1_min_ev_k: Option<ReservoirKey> = None;
        let mut step1_feasible = true;
        if let Some(win) = self.windows.get(&w_idx) {
            let sr = win.stratum_ref(stratum);
            let mut w_rem = sr.used_bytes.saturating_sub(oea_ev_bytes);
            if w_rem.saturating_add(read_bytes) > win_budget {
                for (&ev_k, ev_read) in sr.reads.range((Excluded(key), Unbounded)).rev() {
                    if Some(ev_k) == oea_ev_k_opt {
                        continue;
                    }
                    let ev_b = ev_read.byte_footprint();
                    w_rem = w_rem.saturating_sub(ev_b);
                    step1_evict_count = step1_evict_count.saturating_add(1);
                    step1_evict_bytes = step1_evict_bytes.saturating_add(ev_b);
                    step1_min_ev_k = Some(ev_k);
                    if w_rem.saturating_add(read_bytes) <= win_budget {
                        break;
                    }
                }
                if w_rem.saturating_add(read_bytes) > win_budget {
                    step1_feasible = false;
                }
            }
        }

        if !step1_feasible {
            // `key` itself overflows window `w_idx`'s canonical prefix: evict all `ev_k > key`
            // in `w_idx` and lower `window_cutoffs[(w_idx, stratum)]` to `key` (leaving `tile_state.cutoff` untouched).
            loop {
                let max_k_opt = self
                    .windows
                    .get(&w_idx)
                    .and_then(|w| w.stratum_ref(stratum).reads.keys().next_back().copied());
                let Some(max_k) = max_k_opt else {
                    break;
                };
                if max_k <= key {
                    break;
                }
                self.evict_window_entry(w_idx, stratum, max_k);
            }
            self.update_window_cutoff(w_idx, stratum, key);
            return WindowInsertResult::Rejected;
        }

        // Pre-check Step 2 (`tile_budget`) feasibility BEFORE mutating OEA dedup or Step 1 (`win_budget`).
        let mut step2_feasible = true;
        {
            let tile_state = match stratum {
                ReadStratum::SvCandidate => &self.tile_sv,
                ReadStratum::Wildtype => &self.tile_wt,
            };
            let mut t_rem = tile_state
                .used_bytes
                .saturating_sub(oea_ev_bytes)
                .saturating_sub(step1_evict_bytes);
            if t_rem.saturating_add(read_bytes) > tile_budget {
                for &(ev_k, ev_w) in tile_state
                    .index
                    .range((Excluded(global_key), Unbounded))
                    .rev()
                {
                    if ev_w == w_idx
                        && (Some(ev_k) == oea_ev_k_opt
                            || step1_min_ev_k.is_some_and(|mk| ev_k >= mk))
                    {
                        continue;
                    }
                    let ev_b = self
                        .windows
                        .get(&ev_w)
                        .and_then(|w| w.stratum_ref(stratum).reads.get(&ev_k))
                        .map_or(0, CollectedSvRead::byte_footprint);
                    t_rem = t_rem.saturating_sub(ev_b);
                    if t_rem.saturating_add(read_bytes) <= tile_budget {
                        break;
                    }
                }
                if t_rem.saturating_add(read_bytes) > tile_budget {
                    step2_feasible = false;
                }
            }
        }

        if !step2_feasible {
            // `global_key` overflows the tile's canonical prefix: evict all tile items `> global_key`
            // and lower `tile_state.cutoff` to `global_key` WITHOUT mutating `window_cutoffs`.
            loop {
                let max_gk = match stratum {
                    ReadStratum::SvCandidate => self.tile_sv.index.last().copied(),
                    ReadStratum::Wildtype => self.tile_wt.index.last().copied(),
                };
                let Some(gk) = max_gk else {
                    break;
                };
                if gk <= global_key {
                    break;
                }
                self.evict_window_entry(gk.1, stratum, gk.0);
            }
            match stratum {
                ReadStratum::SvCandidate => self.tile_sv.update_cutoff(global_key),
                ReadStratum::Wildtype => self.tile_wt.update_cutoff(global_key),
            }
            return WindowInsertResult::Rejected;
        }

        // Acceptance confirmed: commit per-window OEA sub-cap eviction first (if any),
        // without lowering `window_cutoffs` or `tile_state.cutoff`.
        if let Some((oea_ev_k, _)) = oea_cap_evict {
            self.evict_window_entry(w_idx, stratum, oea_ev_k);
        }

        // Commit Step 1 (`win_budget`) evictions.
        if step1_evict_count > 0 {
            for _ in 0..step1_evict_count {
                let max_k_opt = self
                    .windows
                    .get(&w_idx)
                    .and_then(|w| w.stratum_ref(stratum).reads.keys().next_back().copied());
                let Some(max_k) = max_k_opt else {
                    break;
                };
                self.evict_window_entry(w_idx, stratum, max_k);
            }
            if let Some(min_ev_k) = step1_min_ev_k {
                self.update_window_cutoff(w_idx, stratum, min_ev_k);
            }
        }

        // Commit Step 2 (`tile_budget`) evictions until `tile_state.used_bytes + read_bytes <= tile_budget`.
        loop {
            let used = match stratum {
                ReadStratum::SvCandidate => self.tile_sv.used_bytes,
                ReadStratum::Wildtype => self.tile_wt.used_bytes,
            };
            if used.saturating_add(read_bytes) <= tile_budget {
                break;
            }
            let max_gk = match stratum {
                ReadStratum::SvCandidate => self.tile_sv.index.last().copied(),
                ReadStratum::Wildtype => self.tile_wt.index.last().copied(),
            };
            let Some(gk) = max_gk else {
                break;
            };
            match stratum {
                ReadStratum::SvCandidate => self.tile_sv.update_cutoff(gk),
                ReadStratum::Wildtype => self.tile_wt.update_cutoff(gk),
            }
            self.evict_window_entry(gk.1, stratum, gk.0);
        }

        // Step 3: Materialize exact-length `CollectedSvRead` and insert (recording per-window OEA dedup).
        let collected = CollectedSvRead::from_borrowed(
            read,
            end_pos,
            qname_hash,
            stratum,
            is_placed_oea,
            is_short_clip_recount_only,
            clip_summary,
        );

        let bounds = self.window_bounds(w_idx);
        let seen_counts = self.window_sv_seen.get(&w_idx).copied().unwrap_or_default();
        let win = self.windows.entry(w_idx).or_insert_with(|| {
            SvWindow::new(w_idx, bounds.0, bounds.1, bounds.2, bounds.3, seen_counts)
        });
        if is_placed_oea {
            if win.oea_seen.insert(dedup_tuple, key).is_none() {
                self.total_oea_dedup_entries = self.total_oea_dedup_entries.saturating_add(1);
            }
            win.oea_by_priority.insert((key, dedup_tuple));
        }
        let sr = win.stratum_mut(stratum);
        sr.reads.insert(key, collected);
        sr.used_bytes = sr.used_bytes.saturating_add(read_bytes);

        let tile_state = match stratum {
            ReadStratum::SvCandidate => &mut self.tile_sv,
            ReadStratum::Wildtype => &mut self.tile_wt,
        };
        tile_state.index.insert(global_key);
        tile_state.used_bytes = tile_state.used_bytes.saturating_add(read_bytes);
        WindowInsertResult::Inserted
    }
}

#[inline]
fn compute_validated_end_pos(
    pos: Pos1,
    cigar: &[(u32, CigarKind)],
    seq_len: usize,
    is_placed_oea: bool,
) -> Option<Pos1> {
    if is_placed_oea {
        return Some(pos);
    }
    if cigar.is_empty() {
        return None;
    }
    let mut query_consumed = 0u64;
    let mut ref_consumed = 0u64;
    for &(op_len, kind) in cigar {
        let n = u64::from(op_len);
        match kind {
            CigarKind::Match | CigarKind::SequenceMatch | CigarKind::SequenceMismatch => {
                query_consumed = query_consumed.checked_add(n)?;
                ref_consumed = ref_consumed.checked_add(n)?;
            }
            CigarKind::Insertion | CigarKind::SoftClip => {
                query_consumed = query_consumed.checked_add(n)?;
            }
            CigarKind::Deletion | CigarKind::Skip => {
                ref_consumed = ref_consumed.checked_add(n)?;
            }
            CigarKind::HardClip | CigarKind::Pad => {}
        }
    }
    if query_consumed != seq_len as u64 {
        return None;
    }
    if ref_consumed == 0 {
        return Some(pos);
    }
    let end_u64 = u64::from(pos.0).checked_add(ref_consumed)?.checked_sub(1)?;
    if end_u64 > i32::MAX as u64 {
        return None;
    }
    u32::try_from(end_u64).ok().map(Pos1)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::sv_kmer::decode_phred33;
    use noodles::core::Position;
    use noodles::sam::alignment::record::cigar::Op;
    use noodles::sam::alignment::record::{Flags, MappingQuality};
    use noodles::sam::alignment::record_buf::{Cigar, QualityScores, RecordBuf, Sequence};
    use std::path::PathBuf;

    /// Real-data provenance:
    /// Reference slice `chr13:28033853-28034320` (`468 bp`, `GRCh38.d1.vd1.fa`, *FLT3* exons 14–15)
    /// extracted verbatim from `m0_itd_calr.json`.
    const FLT3_EX14_15_START1: Pos1 = Pos1(28_033_853);
    const FLT3_EX14_15_SEQ: &[u8] = b"GCATCTTTGTTGCTGTCCTTCCACTATACTGTACCTTTCAGCATTTTGACGGCAACCTGGATTGAGACTCCTGTTTTGCTAATTCCATAAGCTGTTGCGTTCATCACTTTTCCAAAAGCACCTGATCCTAGTACCTTCCCTGCAAAGACAAATGGTGAGTACGTGCATTTTAAAGATTTTCCAATGGAAAAGAAATGCTGCAGAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTACCATCTGTAGCTGGCTTTCATACCTAAATTGCTTCAGAGATGAAATGATGAGTCAGTTAGGAATAGGCAGTTCTGCAGATAGAGGAAAGAATAATGAATTTTTACCTTTGCTTTTACCTTTTTGTACTTGTGACAAA";

    /// Real-data provenance:
    /// Reference slice `chr19:12943650-12943938` (`289 bp`, `GRCh38.d1.vd1.fa`, *CALR* exon 9)
    /// extracted verbatim from `m0_itd_calr.json`.
    const CALR_EX9_SEQ: &[u8] = b"TGATGTCGGGGGCGGGCAGGGCTGGCAGGGGGCAAGGCCCTGAGGTGTGTGCTCTGCCTGCAGGCAGCAGAGAAACAAATGAAGGACAAACAGGACGAGGAGCAGAGGCTTAAGGAGGAGGAAGAAGACAAGAAACGCAAAGAGGAGGAGGAGGCAGAGGACAAGGAGGATGATGAGGACAAAGATGAGGATGAGGAGGATGAGGAGGACAAGGAGGAAGATGAGGAGGAAGATGTCCCCGGCCAGGCCAAGGACGAGCTGTAGAGAGGCCTGCCTCCAGGGCTGGACT";

    #[derive(Clone, Copy)]
    struct VerbatimRead {
        qname: &'static str,
        flags: u16,
        pos: u32,
        mapq: u8,
        cigar: &'static [(u32, CigarKind)],
        seq: &'static [u8],
        qual: &'static [u8],
        sa_present: bool,
        nm: i32,
    }

    /// Verbatim `C08-D3 SRR15006484` `57 bp` *FLT3*-ITD (`AR = 0.016`) mutant junction reads
    /// (`m0_itd_calr.json`).
    const SRR15006484_MUT: [VerbatimRead; 6] = [
        VerbatimRead {
            qname: "SRR15006484.3789326",
            flags: 83,
            pos: 28_034_106,
            mapq: 60,
            cigar: &[(77, CigarKind::Match), (43, CigarKind::SoftClip)],
            seq: b"ACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGG",
            qual: b"EEEEEAEEEEEEEEEEEEEAAEAEEAEEEAAAEEEEEAAE<EEEEEEE<EEEEEEEEEEEEEEEAEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA",
            sa_present: true,
            nm: 0,
        },
        VerbatimRead {
            qname: "SRR15006484.4704274",
            flags: 99,
            pos: 28_034_109,
            mapq: 60,
            cigar: &[(74, CigarKind::Match), (45, CigarKind::SoftClip)],
            seq: b"CCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAG",
            qual: b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEAEEEEEEEEEEEEEEEEEEE/EEEEEEEEE//EEEE6EEAEE/E/EEEEE//<AEEA/EE<AEE/A6AAAEEEEEEEE<AEE",
            sa_present: true,
            nm: 0,
        },
        VerbatimRead {
            qname: "SRR15006484.3273711",
            flags: 83,
            pos: 28_034_106,
            mapq: 60,
            cigar: &[(77, CigarKind::Match), (43, CigarKind::SoftClip)],
            seq: b"ACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGG",
            qual: b"AEA<EEEAE/EEEEEEEEE/AAEEAEEEEEEEEEEEAEAEEEEAE<EEEAEEEEEEAEAEE<EE<<EEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA",
            sa_present: true,
            nm: 0,
        },
        VerbatimRead {
            qname: "SRR15006484.4398611",
            flags: 83,
            pos: 28_034_106,
            mapq: 60,
            cigar: &[(77, CigarKind::Match), (43, CigarKind::SoftClip)],
            seq: b"ACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGG",
            qual: b"EEAE<<E</<<EAEEEEEEEEEA/EEE/EEE/EEEE/EAE/EE/EE/EEEEEEEEEEAE6E/EEE6/A6/EEEEE/EEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEAAAAA",
            sa_present: true,
            nm: 0,
        },
        VerbatimRead {
            qname: "SRR15006484.4311935",
            flags: 99,
            pos: 28_034_110,
            mapq: 60,
            cigar: &[(73, CigarKind::Match), (46, CigarKind::SoftClip)],
            seq: b"CCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGC",
            qual: b"/AAAAEEEEAEEEEEEEE/EEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEAEEEEEEEEEEEEEE/AEEEEA/<E////A/EEEEE//AEEEA</EE/EE<EEEEE//",
            sa_present: true,
            nm: 0,
        },
        VerbatimRead {
            qname: "SRR15006484.3963661",
            flags: 83,
            pos: 28_034_106,
            mapq: 60,
            cigar: &[(77, CigarKind::Match), (43, CigarKind::SoftClip)],
            seq: b"ACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGG",
            qual: b"/EEAE///EEEE<EA/EEEEE/AE/AE/A/EEEAEE/AAE/AE6A<EE</A/AEEEEEEAAEEEAAEE//EAEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEAEAAAAA",
            sa_present: true,
            nm: 0,
        },
    ];

    /// Verbatim `C08-D3 SRR15006484` & `SRR15006418` wildtype reads (`m0_itd_calr.json`).
    const FLT3_WT: [VerbatimRead; 6] = [
        VerbatimRead {
            qname: "SRR15006484.418899",
            flags: 163,
            pos: 28_033_739,
            mapq: 60,
            cigar: &[(118, CigarKind::Match)],
            seq: b"GGTTGACACCCCAATCCACTCCATTTTTAGCCTTGAAACAAGGCAAACAGTAACCATTAAAAGGATGGAAAAGAGAAGAAGGCATGGGTGGGAAACTGTGCCTCCCATTTTTGGGCAT",
            qual: b"AAAAAAEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEE",
            sa_present: false,
            nm: 2,
        },
        VerbatimRead {
            qname: "SRR15006484.3964316",
            flags: 99,
            pos: 28_033_757,
            mapq: 60,
            cigar: &[(119, CigarKind::Match)],
            seq: b"CTCCATTTTTAGCCTTGAAACAAGGCAAACAGTAACCATTAAAAGGATGGAAAAGAGAAGAAGGCATGGGTGGGAAACTGTGCCTCCCATTTTTGGGCATCTTTGTTGCTGTCCTTCCA",
            qual: b"AAAAAEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEE<EEEEE<AEEEAAEAAEEEEEEEEEAEAEEAEEEEA",
            sa_present: false,
            nm: 2,
        },
        VerbatimRead {
            qname: "SRR15006484.2149331",
            flags: 99,
            pos: 28_033_780,
            mapq: 60,
            cigar: &[(120, CigarKind::Match)],
            seq: b"GGCAAACAGTAACCATTAAAAGGATGGAAAAGAGAAGAAGGCATGGGTGGGAAACTGTGCCTCCCATTTTTGGGCATCTTTGTTGCTGTCCTTCCACTATACTGTACCTTTCAGCATTTT",
            qual: b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEE",
            sa_present: false,
            nm: 1,
        },
        VerbatimRead {
            qname: "SRR15006484.256584",
            flags: 163,
            pos: 28_033_790,
            mapq: 60,
            cigar: &[(119, CigarKind::Match)],
            seq: b"AACCATTAAAAGGATGGAAAAGAGAAGAAGGCATGGGTGGGAAACTGTGCCTCCCATTTTTGGGCATCTTTGTTGCTGTCCTTCCACTATACTGTACCTTTCAGCATTTTGACGGCAAC",
            qual: b"AAAAAEEEEEEEEEEEEEAEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAEEAEEEEEEEEEEEEEEEEEEEA<EEEEAEEEE",
            sa_present: false,
            nm: 1,
        },
        VerbatimRead {
            qname: "SRR15006418.10213772",
            flags: 147,
            pos: 28_034_081,
            mapq: 60,
            cigar: &[(101, CigarKind::Match)],
            seq: b"CCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTG",
            qual: b"AEEEEEEEEEEEEEEEEEEEE<EEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA",
            sa_present: false,
            nm: 0,
        },
        VerbatimRead {
            qname: "SRR15006418.10610291",
            flags: 147,
            pos: 28_034_081,
            mapq: 60,
            cigar: &[(101, CigarKind::Match)],
            seq: b"CCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTG",
            qual: b"EEEEEEEEAEEEEEAEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEAEEAEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA",
            sa_present: false,
            nm: 0,
        },
    ];

    /// Verbatim `C08-D3 SRR15006376` `126 bp` ITD short-clip reads (`128M12S` and `14S101M`, `SA=None`)
    /// plus `C06-D4 SRR30868984` `CALR 52D` (`55M52D95M`, `SA=None`) read (`m0_itd_calr.json`).
    const SUBTLE_SV_READS: [VerbatimRead; 3] = [
        VerbatimRead {
            qname: "SRR15006376.189522",
            flags: 83,
            pos: 28_034_052,
            mapq: 60,
            cigar: &[(128, CigarKind::Match), (12, CigarKind::SoftClip)],
            seq: b"GCAGAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCGGAAACATTTGG",
            qual: b"EEEEEEEEEEEEAEEEEEAEEEEEEAE/EEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA",
            sa_present: false,
            nm: 0,
        },
        VerbatimRead {
            qname: "SRR15006376.1338164",
            flags: 147,
            pos: 28_034_055,
            mapq: 60,
            cigar: &[(14, CigarKind::SoftClip), (101, CigarKind::Match)],
            seq: b"GGAGCCGGTCACCGGAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTAC",
            qual: b"AE<AEAAAEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA",
            sa_present: false,
            nm: 0,
        },
        VerbatimRead {
            qname: "SRR30868984.322329",
            flags: 99,
            pos: 12_943_696,
            mapq: 60,
            cigar: &[
                (55, CigarKind::Match),
                (52, CigarKind::Deletion),
                (95, CigarKind::Match),
            ],
            seq: b"GTGTGCTCTGCCTGCAGGCAGCAGAGAAACAAATGAAGGACAAACAGGACGAGGAGCAGAGGACAAGGAGGATGATGAGGACAAAGATGAGGATGAGGAGGATGAGGAGGACAAGGAGGAAGATGAGGAGGAAGATGTCCCCGGCCAGGC",
            qual: b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF",
            sa_present: false,
            nm: 52,
        },
    ];

    fn write_indexed_bam_and_cram(
        dir: &Path,
        stem: &str,
        contig: &str,
        ref_seq: &[u8],
        records: &[RecordBuf],
    ) -> (PathBuf, PathBuf, PathBuf) {
        use noodles::sam::header::record::value::{
            map::ReferenceSequence as RefSeqMap, Map as HeaderMap,
        };
        let rs = HeaderMap::<RefSeqMap>::builder()
            .set_length(std::num::NonZeroUsize::new(ref_seq.len()).unwrap())
            .build()
            .unwrap();
        let header = noodles::sam::Header::builder()
            .add_reference_sequence(contig, rs)
            .build();
        crate::bam::tests::write_indexed_bam_and_cram_from_bufs(
            dir, stem, contig, ref_seq, &header, records,
        )
    }

    /// Real-data provenance:
    /// Verbatim `C08-D3 SRR15006484` `57 bp` *FLT3*-ITD (`Q = 14` Illumina 6-level binning),
    /// `SRR15006418` WT reads, and `GRCh38` `FLT3_EX14_15_SEQ` (`m0_itd_calr.json`).
    #[test]
    fn config_validation_sample_color_qual_slice_and_rejection_guards() {
        assert_eq!(MAX_READ_LEN_BP, 4_096);
        assert_eq!(MAX_WINDOW_BYTES, 2 * 1024 * 1024);
        assert_eq!(MAX_TILE_BYTES, 16 * 1024 * 1024);
        assert!(SampleColor::Tumor.is_tumor());
        assert!(!SampleColor::Tumor.is_normal());
        assert!(SampleColor::Normal.is_normal());
        assert!(!SampleColor::Normal.is_tumor());

        // Invalid constructor & config inputs.
        assert!(LocalSvCollector::with_defaults("", Pos1(1), Pos1(100)).is_err());
        assert!(LocalSvCollector::with_defaults("chr13", Pos1(0), Pos1(100)).is_err());
        assert!(LocalSvCollector::with_defaults("chr13", Pos1(200), Pos1(100)).is_err());
        assert!(
            LocalSvCollector::with_defaults("chr13", Pos1(1), Pos1((i32::MAX as u32) + 1)).is_err()
        );
        assert!(CollectorConfig {
            window_size_bp: 0,
            ..CollectorConfig::default()
        }
        .validate()
        .is_err());
        assert!(CollectorConfig {
            max_window_bytes: 0,
            ..CollectorConfig::default()
        }
        .validate()
        .is_err());
        assert!(CollectorConfig {
            max_window_bytes: MAX_WINDOW_BYTES + 1,
            ..CollectorConfig::default()
        }
        .validate()
        .is_err());
        assert!(CollectorConfig {
            max_tile_bytes: 0,
            ..CollectorConfig::default()
        }
        .validate()
        .is_err());
        assert!(CollectorConfig {
            max_tile_bytes: MAX_TILE_BYTES + 1,
            ..CollectorConfig::default()
        }
        .validate()
        .is_err());
        assert!(CollectorConfig {
            max_window_bytes: 8_192,
            max_tile_bytes: 4_096,
            ..CollectorConfig::default()
        }
        .validate()
        .is_err());
        assert!(CollectorConfig {
            sv_budget_percent: 40,
            ..CollectorConfig::default()
        }
        .validate()
        .is_err());
        assert!(CollectorConfig {
            sv_budget_percent: 99,
            ..CollectorConfig::default()
        }
        .validate()
        .is_err());
        assert!(CollectorConfig {
            window_size_bp: 63,
            window_halo_bp: 16,
            ..CollectorConfig::default()
        }
        .validate()
        .is_err());
        assert!(CollectorConfig {
            window_halo_bp: u32::MAX,
            ..CollectorConfig::default()
        }
        .validate()
        .is_err());
        assert!(CollectorConfig {
            allow_placed_oea: true,
            max_window_bytes: 512,
            max_tile_bytes: 1_023,
            ..CollectorConfig::default()
        }
        .validate()
        .is_err());

        let mut col = LocalSvCollector::new(
            "chr13",
            Pos1(28_033_700),
            Pos1(28_034_500),
            CollectorConfig {
                min_mapq: 10,
                allow_placed_oea: true,
                ..CollectorConfig::default()
            },
        )
        .unwrap();
        assert_eq!(col.chr(), "chr13");
        assert_eq!(col.tile_start(), Pos1(28_033_700));
        assert_eq!(col.tile_end(), Pos1(28_034_500));
        assert_eq!(col.num_windows(), 1);
        assert_eq!(col.window_index_for_pos(Pos1(28_033_699)), None);
        assert_eq!(col.window_index_for_pos(Pos1(28_034_501)), None);
        assert_eq!(col.window_index_for_pos(Pos1(28_034_106)), Some(0));

        let base_r = &SRR15006484_MUT[0];
        let mk_borrowed = |seq: &'static [u8], qual: QualSlice<'static>| BorrowedSvRead {
            qname: base_r.qname.as_bytes(),
            flags: base_r.flags,
            pos: Pos1(base_r.pos),
            mapq: base_r.mapq,
            mate_mapq: None,
            cigar: base_r.cigar,
            seq,
            qual,
            sa_present: base_r.sa_present,
            inter_chrom_mate: false,
            nm: Some(base_r.nm),
            color: SampleColor::Tumor,
            platform: None,
        };

        // Empty, `*`, and `> MAX_READ_LEN_BP` (`4,097 bp` cycled real FLT3) rejected.
        assert_eq!(
            col.observe_read(mk_borrowed(b"", QualSlice::Raw(&[])), None),
            ObserveOutcome::RejectedEmptyOrOversized
        );
        assert_eq!(
            col.observe_read(mk_borrowed(b"*", QualSlice::Raw(&[])), None),
            ObserveOutcome::RejectedEmptyOrOversized
        );
        let oversized_4097: Vec<u8> = FLT3_EX14_15_SEQ
            .iter()
            .copied()
            .cycle()
            .take(MAX_READ_LEN_BP + 1)
            .collect();
        assert_eq!(
            col.observe_read(
                BorrowedSvRead {
                    seq: &oversized_4097,
                    qual: QualSlice::Raw(&[]),
                    cigar: &[],
                    ..mk_borrowed(base_r.seq, QualSlice::Raw(&[]))
                },
                None
            ),
            ObserveOutcome::RejectedEmptyOrOversized
        );

        // Oversized placed OEA (`2,049 bp > MAX_PLACED_OEA_SEQ_LEN`) rejected.
        let oversized_oea_2049: Vec<u8> = FLT3_EX14_15_SEQ
            .iter()
            .copied()
            .cycle()
            .take(MAX_PLACED_OEA_SEQ_LEN + 1)
            .collect();
        assert_eq!(
            col.observe_read(
                BorrowedSvRead {
                    flags: 0x0045,
                    cigar: &[],
                    seq: &oversized_oea_2049,
                    qual: QualSlice::Raw(&[]),
                    ..mk_borrowed(base_r.seq, QualSlice::Raw(&[]))
                },
                None
            ),
            ObserveOutcome::RejectedEmptyOrOversized
        );

        // Invalid coords, mismatched QUAL length, corrupt CIGAR query consumption, flags, low MAPQ, outside tile.
        assert_eq!(
            col.observe_read(
                BorrowedSvRead {
                    pos: Pos1(0),
                    ..mk_borrowed(base_r.seq, QualSlice::Raw(&[]))
                },
                None
            ),
            ObserveOutcome::RejectedInvalidCoordsOrCigar
        );
        assert_eq!(
            col.observe_read(
                BorrowedSvRead {
                    qual: QualSlice::Phred33(&base_r.qual[..10]),
                    ..mk_borrowed(base_r.seq, QualSlice::Raw(&[]))
                },
                None
            ),
            ObserveOutcome::RejectedInvalidCoordsOrCigar
        );
        assert_eq!(
            col.observe_read(
                BorrowedSvRead {
                    cigar: &[(200, CigarKind::Match)],
                    ..mk_borrowed(base_r.seq, QualSlice::Raw(&[]))
                },
                None
            ),
            ObserveOutcome::RejectedInvalidCoordsOrCigar
        );
        assert_eq!(
            col.observe_read(
                BorrowedSvRead {
                    flags: base_r.flags | 0x0400,
                    ..mk_borrowed(base_r.seq, QualSlice::Raw(&[]))
                },
                None
            ),
            ObserveOutcome::FilteredFlagsOrUnmapped
        );
        assert_eq!(
            col.observe_read(
                BorrowedSvRead {
                    flags: 0x004D, // 0x1 | 0x4 | 0x8 | 0x40 (both mates unmapped)
                    cigar: &[],
                    ..mk_borrowed(base_r.seq, QualSlice::Raw(&[]))
                },
                None
            ),
            ObserveOutcome::FilteredFlagsOrUnmapped
        );
        assert_eq!(
            col.observe_read(
                BorrowedSvRead {
                    mapq: 5,
                    ..mk_borrowed(base_r.seq, QualSlice::Raw(&[]))
                },
                None
            ),
            ObserveOutcome::FilteredLowMapq
        );
        assert_eq!(
            col.observe_read(
                BorrowedSvRead {
                    pos: Pos1(28_030_000),
                    ..mk_borrowed(base_r.seq, QualSlice::Raw(&[]))
                },
                None
            ),
            ObserveOutcome::OutsideTile
        );

        // Zero-alloc `QualSlice::Raw` vs `QualSlice::Phred33` and `QUAL = *` (`&[]`) handling
        // on real Illumina 6-level `Q = 14` (`'/'`) read (`SRR15006484.4704274`).
        let r_q14 = &SRR15006484_MUT[1];
        let decoded_q14 = decode_phred33(r_q14.qual);
        assert!(decoded_q14.contains(&14));
        assert_eq!(
            col.observe_read(
                BorrowedSvRead {
                    qname: b"q14_phred33",
                    flags: r_q14.flags,
                    pos: Pos1(r_q14.pos),
                    mapq: r_q14.mapq,
                    mate_mapq: Some(60),
                    cigar: r_q14.cigar,
                    seq: r_q14.seq,
                    qual: QualSlice::Phred33(r_q14.qual),
                    sa_present: true,
                    inter_chrom_mate: false,
                    nm: Some(0),
                    color: SampleColor::Tumor,
                    platform: None,
                },
                None
            ),
            ObserveOutcome::Accepted {
                stratum: ReadStratum::SvCandidate,
                windows_inserted: 1,
            }
        );
        assert_eq!(
            col.observe_read(
                BorrowedSvRead {
                    qname: b"q14_raw",
                    flags: r_q14.flags,
                    pos: Pos1(r_q14.pos),
                    mapq: r_q14.mapq,
                    mate_mapq: None,
                    cigar: r_q14.cigar,
                    seq: r_q14.seq,
                    qual: QualSlice::Raw(&decoded_q14),
                    sa_present: true,
                    inter_chrom_mate: false,
                    nm: Some(0),
                    color: SampleColor::Normal,
                    platform: None,
                },
                None
            ),
            ObserveOutcome::Accepted {
                stratum: ReadStratum::SvCandidate,
                windows_inserted: 1,
            }
        );
        assert_eq!(
            col.observe_read(
                BorrowedSvRead {
                    qname: b"qual_star",
                    flags: r_q14.flags,
                    pos: Pos1(r_q14.pos),
                    mapq: r_q14.mapq,
                    mate_mapq: None,
                    cigar: r_q14.cigar,
                    seq: r_q14.seq,
                    qual: QualSlice::Raw(&[]),
                    sa_present: true,
                    inter_chrom_mate: false,
                    nm: Some(0),
                    color: SampleColor::Tumor,
                    platform: None,
                },
                None
            ),
            ObserveOutcome::Accepted {
                stratum: ReadStratum::SvCandidate,
                windows_inserted: 1,
            }
        );

        let win = col.window(0).unwrap();
        let reads = win.ordered_reads();
        assert_eq!(reads.len(), 3);
        let p33_stored = reads
            .iter()
            .copied()
            .find(|r| r.qname_hash() == hash_qname(b"q14_phred33"))
            .unwrap();
        let raw_stored = reads
            .iter()
            .copied()
            .find(|r| r.qname_hash() == hash_qname(b"q14_raw"))
            .unwrap();
        let star_stored = reads
            .iter()
            .copied()
            .find(|r| r.qname_hash() == hash_qname(b"qual_star"))
            .unwrap();
        assert!(p33_stored.has_qual());
        assert_eq!(p33_stored.qual_slice(), QualSlice::Raw(&decoded_q14));
        assert_eq!(p33_stored.qual_slice(), raw_stored.qual_slice());
        assert_eq!(p33_stored.mate_mapq(), Some(60));
        assert_eq!(raw_stored.mate_mapq(), None);
        assert!(!star_stored.has_qual());
        assert!(star_stored.qual_slice().is_empty());
        assert_eq!(
            p33_stored.byte_footprint(),
            CollectedSvRead::estimated_bytes_for(r_q14.seq.len(), r_q14.qual.len())
        );
        assert_eq!(
            star_stored.byte_footprint(),
            CollectedSvRead::estimated_bytes_for(r_q14.seq.len(), 0)
        );
        assert_eq!(p33_stored.seq(), r_q14.seq);
        assert_eq!(p33_stored.color(), SampleColor::Tumor);
        assert_eq!(raw_stored.color(), SampleColor::Normal);
        assert_eq!(p33_stored.stratum(), ReadStratum::SvCandidate);
        assert_eq!(p33_stored.pos(), Pos1(r_q14.pos));
        assert_eq!(p33_stored.end_pos(), Pos1(r_q14.pos + 74 - 1));
        assert_eq!(p33_stored.flags(), r_q14.flags);
        assert_eq!(p33_stored.mapq(), r_q14.mapq);
        assert!(!p33_stored.is_rev());
        assert!(!p33_stored.is_placed_oea());
        assert!(win.sv_bytes() > 0);
        assert_eq!(win.wt_bytes(), 0);
        assert_eq!(win.wt_reads().count(), 0);
        assert!(!win.is_empty());
        assert_eq!(col.config().min_mapq, 10);

        // Exercise `observe_sam_record` branches directly (wrong contig, missing pos, literal
        // `QUAL = "*"`, inter-chromosomal mate, and high `NM >= 8` promotion).
        let mut sam_rec = SamRecord {
            name: b"sam_wrong_chr".to_vec(),
            flags: 99,
            reference_name: Some("chr19".to_string()),
            alignment_start: Some(Pos1(r_q14.pos)),
            mapping_quality: Some(60),
            cigar: vec![(FLT3_WT[4].seq.len() as u32, CigarKind::Match)],
            sequence: FLT3_WT[4].seq.to_vec(),
            quality_scores: b"*".to_vec(),
            mate_reference_name: Some("chr1".to_string()),
            nm: Some(0),
            ..SamRecord::new()
        };
        assert_eq!(
            col.observe_sam_record(&sam_rec, SampleColor::Tumor),
            ObserveOutcome::OutsideTile
        );
        sam_rec.reference_name = Some("chr13".to_string());
        sam_rec.alignment_start = None;
        assert_eq!(
            col.observe_sam_record(&sam_rec, SampleColor::Tumor),
            ObserveOutcome::RejectedInvalidCoordsOrCigar
        );
        sam_rec.alignment_start = Some(Pos1(FLT3_WT[4].pos));
        assert_eq!(
            col.observe_sam_record(&sam_rec, SampleColor::Tumor),
            ObserveOutcome::Accepted {
                stratum: ReadStratum::SvCandidate, // inter_chrom_mate == true
                windows_inserted: 1,
            }
        );
        sam_rec.name = b"sam_high_nm".to_vec();
        sam_rec.mate_reference_name = Some("=".to_string());
        sam_rec.nm = Some(9);
        assert_eq!(
            col.observe_sam_record(&sam_rec, SampleColor::Normal),
            ObserveOutcome::Accepted {
                stratum: ReadStratum::SvCandidate, // nm >= 8
                windows_inserted: 1,
            }
        );
    }

    /// Real-data provenance:
    /// - Verbatim `C08-D3 SRR15006484` `57 bp` *FLT3*-ITD + `SRR15006418` WT reads (`m0_itd_calr.json`);
    /// - Git-tracked `fixtures/pr402/pr402.bam` (`chr7:1-600`, `30` `142M` WT + `1` `9D` indel read).
    ///
    /// Verifies opt-in placed-OEA BAM/CRAM pass vs default drop, OEA dedup by `(qname_hash, flags & 0xC0)`
    /// (deduplicating repeated `(QNAME, R1)` while keeping `(QNAME, R2)` and `SampleColor::Normal`
    /// self-paired control distinct), `RefKmerIndex` jump promotion, and git-tracked BAM streaming.
    #[test]
    fn opt_in_oea_bam_cram_pass_vs_default_drop_oea_dedup_and_git_tracked_pr402_bam() {
        // 1. Git-tracked `fixtures/pr402/pr402.bam` end-to-end streaming check.
        let manifest_dir = Path::new(env!("CARGO_MANIFEST_DIR"));
        let pr402_bam = manifest_dir.join("../../fixtures/pr402/pr402.bam");
        let pr402_ref = manifest_dir.join("../../fixtures/pr402/ref.fa");
        assert!(pr402_bam.exists(), "missing git-tracked pr402.bam");
        let bam_cfg_pr402 = Config {
            reference: pr402_ref.to_string_lossy().into_owned(),
            ..Config::default()
        };
        let mut pr402_col = LocalSvCollector::with_defaults("chr7", Pos1(1), Pos1(600)).unwrap();
        let n_pr402 = pr402_col
            .collect_region(&pr402_bam, SampleColor::Tumor, &bam_cfg_pr402, None)
            .unwrap();
        assert_eq!(n_pr402, 31);
        let pr402_win = pr402_col.window(0).unwrap();
        assert_eq!(
            pr402_win.sv_count(),
            1,
            "bad_read with 9D must be SvCandidate"
        );
        assert_eq!(pr402_win.wt_count(), 30, "30 142M reads must be Wildtype");

        // 2. Subtle SV classification (`128M12S`, `14S101M`, `55M52D95M`, and unclipped k-mer jump).
        let flt3_idx = RefKmerIndex::build(FLT3_EX14_15_SEQ, FLT3_EX14_15_START1, 31).unwrap();
        let flt3_col =
            LocalSvCollector::with_defaults("chr13", Pos1(28_033_853), Pos1(28_034_320)).unwrap();
        for sr in &SUBTLE_SV_READS[..2] {
            let b = BorrowedSvRead {
                qname: sr.qname.as_bytes(),
                flags: sr.flags,
                pos: Pos1(sr.pos),
                mapq: sr.mapq,
                mate_mapq: None,
                cigar: sr.cigar,
                seq: sr.seq,
                qual: QualSlice::Phred33(sr.qual),
                sa_present: sr.sa_present,
                inter_chrom_mate: false,
                nm: Some(sr.nm),
                color: SampleColor::Tumor,
                platform: None,
            };
            assert_eq!(
                flt3_col.classify_stratum(&b, false, None),
                ReadStratum::SvCandidate
            );
        }
        // Even if an aligner forced a `120M` CIGAR without `SA` or `NM >= 8` on an ITD junction read,
        // passing `Some(&flt3_idx)` promotes it via `scan_read_kmer_jumps`!
        let unclipped_itd = BorrowedSvRead {
            qname: SRR15006484_MUT[0].qname.as_bytes(),
            flags: 99,
            pos: Pos1(28_034_106),
            mapq: 60,
            mate_mapq: None,
            cigar: &[(120, CigarKind::Match)],
            seq: SRR15006484_MUT[0].seq,
            qual: QualSlice::Phred33(SRR15006484_MUT[0].qual),
            sa_present: false,
            inter_chrom_mate: false,
            nm: Some(0),
            color: SampleColor::Tumor,
            platform: None,
        };
        assert_eq!(
            flt3_col.classify_stratum(&unclipped_itd, false, None),
            ReadStratum::Wildtype
        );
        assert_eq!(
            flt3_col.classify_stratum(&unclipped_itd, false, Some(&flt3_idx)),
            ReadStratum::SvCandidate
        );

        let calr_col =
            LocalSvCollector::with_defaults("chr19", Pos1(12_943_650), Pos1(12_943_938)).unwrap();
        let calr_r = &SUBTLE_SV_READS[2];
        assert_eq!(
            calr_col.classify_stratum(
                &BorrowedSvRead {
                    qname: calr_r.qname.as_bytes(),
                    flags: calr_r.flags,
                    pos: Pos1(calr_r.pos),
                    mapq: calr_r.mapq,
                    mate_mapq: None,
                    cigar: calr_r.cigar,
                    seq: calr_r.seq,
                    qual: QualSlice::Phred33(calr_r.qual),
                    sa_present: false,
                    inter_chrom_mate: false,
                    nm: Some(calr_r.nm),
                    color: SampleColor::Tumor,
                    platform: None,
                },
                false,
                None
            ),
            ReadStratum::SvCandidate
        );
        assert_eq!(CALR_EX9_SEQ.len(), 289);

        // 3. Build indexed BAM + CRAM from verbatim `FLT3_EX14_15_SEQ` and real `SRR15006418` WT +
        //    `SRR15006484` ITD placed-OEA reads (including duplicate `(qname, 0x40)` OEA and
        //    distinct `(qname, 0x80)` R2 OEA).
        let pos_229 = Position::new(229).unwrap();
        let pos_254 = Position::new(254).unwrap();
        let to_q = |ascii: &[u8]| -> QualityScores { decode_phred33(ascii).into() };
        let wt = &FLT3_WT[4];
        let mut1 = &SRR15006484_MUT[0];
        let mut2 = &SRR15006484_MUT[1];

        let mk_oea_buf = |qname: &str, flags: u16, seq: &[u8], qual_ascii: &[u8]| -> RecordBuf {
            RecordBuf::builder()
                .set_name(qname)
                .set_flags(Flags::from(flags))
                .set_reference_sequence_id(0)
                .set_alignment_start(pos_229)
                .set_mapping_quality(MappingQuality::new(0).unwrap())
                .set_mate_reference_sequence_id(0)
                .set_mate_alignment_start(pos_229)
                .set_cigar(Cigar::default())
                .set_sequence(Sequence::from(seq.to_vec()))
                .set_quality_scores(to_q(qual_ascii))
                .build()
        };

        let records = vec![
            RecordBuf::builder()
                .set_name(wt.qname)
                .set_flags(Flags::from(99u16))
                .set_reference_sequence_id(0)
                .set_alignment_start(pos_229)
                .set_mapping_quality(MappingQuality::new(60).unwrap())
                .set_mate_reference_sequence_id(0)
                .set_mate_alignment_start(pos_229)
                .set_cigar(Cigar::from(vec![Op::new(CigarKind::Match, wt.seq.len())]))
                .set_sequence(Sequence::from(wt.seq.to_vec()))
                .set_quality_scores(to_q(wt.qual))
                .build(),
            // Duplicate R1 placed OEA (`flags & 0xC0 == 0x40`) with identical QNAME:
            mk_oea_buf("SRR15006484.oea_dup_pair", 0x0045, mut1.seq, mut1.qual),
            mk_oea_buf(
                "SRR15006484.oea_dup_pair",
                0x0045 | 0x0020,
                mut1.seq,
                mut1.qual,
            ),
            // Same QNAME on R2 (`flags & 0xC0 == 0x80`) MUST NOT collide with R1 (`0x40`):
            mk_oea_buf("SRR15006484.oea_dup_pair", 0x0085, mut2.seq, mut2.qual),
            RecordBuf::builder()
                .set_name(mut1.qname)
                .set_flags(Flags::from(mut1.flags))
                .set_reference_sequence_id(0)
                .set_alignment_start(pos_254)
                .set_mapping_quality(MappingQuality::new(60).unwrap())
                .set_mate_reference_sequence_id(0)
                .set_mate_alignment_start(pos_229)
                .set_cigar(Cigar::from(vec![
                    Op::new(CigarKind::Match, 77),
                    Op::new(CigarKind::SoftClip, 43),
                ]))
                .set_sequence(Sequence::from(mut1.seq.to_vec()))
                .set_quality_scores(to_q(mut1.qual))
                .build(),
        ];

        assert_eq!(
            oea_dedup_key(b"SRR15006484.oea_dup_pair", 0x0045),
            oea_dedup_key(b"SRR15006484.oea_dup_pair", 0x0045 | 0x0020)
        );
        assert_ne!(
            oea_dedup_key(b"SRR15006484.oea_dup_pair", 0x0045),
            oea_dedup_key(b"SRR15006484.oea_dup_pair", 0x0085)
        );

        let dir = tempfile::tempdir().unwrap();
        let (ref_fa, bam_path, cram_path) = write_indexed_bam_and_cram(
            dir.path(),
            "flt3_collect",
            "chr13",
            FLT3_EX14_15_SEQ,
            &records,
        );
        let bam_cfg = Config {
            reference: ref_fa.to_string_lossy().into_owned(),
            map_qual: Some(10),
            ..Config::default()
        };

        // Default `allow_placed_oea == false`: placed OEA reads dropped on BOTH BAM and CRAM.
        for path in [&bam_path, &cram_path] {
            let mut col_def = LocalSvCollector::with_defaults("chr13", Pos1(1), Pos1(468)).unwrap();
            let accepted = col_def
                .collect_region(path, SampleColor::Tumor, &bam_cfg, None)
                .unwrap();
            assert_eq!(
                accepted, 2,
                "only 2 mapped reads must pass by default on {path:?}"
            );
            assert_eq!(col_def.stats().placed_oea_seen, 0);
            let w = col_def.window(0).unwrap();
            assert_eq!(w.sv_count(), 1);
            assert_eq!(w.wt_count(), 1);
            assert!(w.sv_reads().all(|r| !r.is_placed_oea()));
        }

        // Opt-in `allow_placed_oea == true`: 2 unique OEA reads pass, 1 duplicate OEA dropped,
        // and BAM vs CRAM yield 100% identical retained reads!
        let mut col_bam = LocalSvCollector::new(
            "chr13",
            Pos1(1),
            Pos1(468),
            CollectorConfig {
                allow_placed_oea: true,
                min_mapq: 10,
                ..CollectorConfig::default()
            },
        )
        .unwrap();
        let mut col_cram = LocalSvCollector::new(
            "chr13",
            Pos1(1),
            Pos1(468),
            CollectorConfig {
                allow_placed_oea: true,
                min_mapq: 10,
                ..CollectorConfig::default()
            },
        )
        .unwrap();

        assert_eq!(
            col_bam
                .collect_region(&bam_path, SampleColor::Tumor, &bam_cfg, None)
                .unwrap(),
            4
        );
        assert_eq!(
            col_cram
                .collect_region(&cram_path, SampleColor::Tumor, &bam_cfg, None)
                .unwrap(),
            4
        );
        assert_eq!(col_bam.stats().placed_oea_seen, 2);
        assert_eq!(col_bam.stats().duplicate_oea_dropped, 1);
        assert_eq!(col_cram.stats(), col_bam.stats());
        assert_eq!(
            col_bam.window(0).unwrap().ordered_reads(),
            col_cram.window(0).unwrap().ordered_reads()
        );

        // Self-paired Normal control (`SampleColor::Normal`) keeps its own OEA copy without
        // colliding with `SampleColor::Tumor` OEA dedup, while duplicate Normal OEA still dedups!
        assert_eq!(
            col_bam
                .collect_region(&bam_path, SampleColor::Normal, &bam_cfg, None)
                .unwrap(),
            4
        );
        assert_eq!(col_bam.stats().placed_oea_seen, 4);
        assert_eq!(col_bam.stats().duplicate_oea_dropped, 2);
    }

    /// Real-data provenance:
    /// Simulates the exact `C08-D3 SRR15006484` (`AR = 0.016`, `18,984x` WT depth) clinical locus
    /// using verbatim `SRR15006484` `57 bp` *FLT3*-ITD mutant junction reads and `SRR15006484` /
    /// `SRR15006418` WT reads under an aggressive `128 KiB` window cap (`32 KiB` WT reservoir vs
    /// `18,984` WT reads = `~7.1 MiB` raw WT volume, `> 220x` WT reservoir oversubscription!).
    ///
    /// Proves:
    /// 1. **100% of low-AF `SRR15006484` ITD reads are retained** (`0` evicted) under `18,984x` WT flood;
    /// 2. **Exact arrival-order determinism**: forward (SV-first), reverse (WT-first), and
    ///    pseudo-randomly shuffled interleavings produce **byte-for-byte identical** retained `SV`
    ///    and `WT` read sets and window memory footprints.
    #[test]
    fn stratified_low_af_srr15006484_retention_under_18984x_wt_pressure_and_arrival_determinism() {
        const WT_DEPTH: usize = 18_984;
        const TIGHT_WIN_CAP: usize = 128 * 1024; // 96 KiB SV + 32 KiB WT (~85 WT reads out of 18,984!)

        #[derive(Clone)]
        struct OwnedInput {
            qname: Vec<u8>,
            template: VerbatimRead,
        }

        let mut stream: Vec<OwnedInput> = Vec::with_capacity(WT_DEPTH + 30);
        // 30 subclonal 1.6% `SRR15006484` 57 bp ITD reads (5 biological replicates × 6 verbatim tuples):
        for rep in 0..5usize {
            for (i, m) in SRR15006484_MUT.iter().copied().enumerate() {
                stream.push(OwnedInput {
                    qname: format!("{}_itd_{rep}_{i}", m.qname).into_bytes(),
                    template: m,
                });
            }
        }
        // 18,984 WT background reads cycling verbatim `FLT3_WT` tuples with distinct SRA template IDs:
        for idx in 0..WT_DEPTH {
            let w = FLT3_WT[idx % FLT3_WT.len()];
            stream.push(OwnedInput {
                qname: format!("{}_wt_{idx}", w.qname).into_bytes(),
                template: w,
            });
        }

        let run_with_order = |indices: &[usize]| -> LocalSvCollector {
            let mut col = LocalSvCollector::new(
                "chr13",
                Pos1(28_033_700),
                Pos1(28_034_450),
                CollectorConfig {
                    window_size_bp: 1_024,
                    window_halo_bp: 128,
                    max_window_bytes: TIGHT_WIN_CAP,
                    max_tile_bytes: TIGHT_WIN_CAP,
                    ..CollectorConfig::default()
                },
            )
            .unwrap();
            for &i in indices {
                let item = &stream[i];
                let t = &item.template;
                let _ = col.observe_read(
                    BorrowedSvRead {
                        qname: &item.qname,
                        flags: t.flags,
                        pos: Pos1(t.pos),
                        mapq: t.mapq,
                        mate_mapq: None,
                        cigar: t.cigar,
                        seq: t.seq,
                        qual: QualSlice::Phred33(t.qual),
                        sa_present: t.sa_present,
                        inter_chrom_mate: false,
                        nm: Some(t.nm),
                        color: SampleColor::Tumor,
                        platform: None,
                    },
                    None,
                );
            }
            col
        };

        let fwd_order: Vec<usize> = (0..stream.len()).collect();
        let rev_order: Vec<usize> = (0..stream.len()).rev().collect();
        // Deterministic bijective permutation (`(i * 7919 + 104729) % len` when coprime):
        let n = stream.len();
        let mut step = 7_919usize;
        while {
            let (mut a, mut b) = (step, n);
            while b != 0 {
                let r = a % b;
                a = b;
                b = r;
            }
            a != 1
        } {
            step += 2;
        }
        let shuf_order: Vec<usize> = (0..n).map(|i| (i * step + 17) % n).collect();

        let col_fwd = run_with_order(&fwd_order);
        let col_rev = run_with_order(&rev_order);
        let col_shuf = run_with_order(&shuf_order);

        let w_fwd = col_fwd.window(0).unwrap();
        let w_rev = col_rev.window(0).unwrap();
        let w_shuf = col_shuf.window(0).unwrap();

        // All 30 subclonal 1.6% ITD reads MUST survive untouched!
        assert_eq!(w_fwd.sv_count(), 30);
        assert_eq!(col_fwd.stats().sv_candidates_seen, 30);
        assert_eq!(col_fwd.stats().sv_evicted_or_skipped, 0);
        assert_eq!(col_fwd.stats().wt_reads_seen, WT_DEPTH as u64);
        assert!(col_fwd.stats().wt_evicted_or_skipped > 18_000);
        assert!(w_fwd.wt_count() > 50);
        assert!(w_fwd.used_bytes() <= TIGHT_WIN_CAP);
        assert!(col_fwd.used_tile_bytes() <= TIGHT_WIN_CAP);

        // Exact arrival-order invariance across forward, reverse, and shuffled permutations!
        assert_eq!(w_fwd.ordered_reads(), w_rev.ordered_reads());
        assert_eq!(w_fwd.ordered_reads(), w_shuf.ordered_reads());
        assert_eq!(w_fwd.used_bytes(), w_rev.used_bytes());
        assert_eq!(w_fwd.used_bytes(), w_shuf.used_bytes());
    }

    /// Real-data provenance:
    /// Exercises actual [`MAX_WINDOW_BYTES`] (`2 MiB`) and [`MAX_TILE_BYTES`] (`16 MiB`) hard
    /// ceilings directly using verbatim `C08-D3 SRR15006484` / `SRR15006376` / `CALR` reads across
    /// a `16`-window tile (`16 * 1,024 bp = 16,384 bp`), plus spliced `100,000N` endpoint-only
    /// window assignment.
    #[test]
    fn hard_2mib_window_and_16mib_tile_caps_and_spliced_span_endpoint_windows() {
        // 1. Spliced `60M20000N60M` read on a `32 kbp` tile touches ONLY endpoint windows,
        //    never cloning into intermediate intronic windows.
        let mut splice_col = LocalSvCollector::new(
            "chr13",
            Pos1(1),
            Pos1(32_768),
            CollectorConfig {
                window_size_bp: 1_024,
                window_halo_bp: 128,
                ..CollectorConfig::default()
            },
        )
        .unwrap();
        let m0 = &SRR15006484_MUT[0];
        let outcome = splice_col.observe_read(
            BorrowedSvRead {
                qname: m0.qname.as_bytes(),
                flags: m0.flags,
                pos: Pos1(500),
                mapq: 60,
                mate_mapq: None,
                cigar: &[
                    (60, CigarKind::Match),
                    (20_000, CigarKind::Skip),
                    (60, CigarKind::Match),
                ],
                seq: m0.seq,
                qual: QualSlice::Phred33(m0.qual),
                sa_present: false,
                inter_chrom_mate: false,
                nm: Some(0),
                color: SampleColor::Tumor,
                platform: None,
            },
            None,
        );
        assert_eq!(
            outcome,
            ObserveOutcome::Accepted {
                stratum: ReadStratum::Wildtype,
                windows_inserted: 3,
            }
        );
        // Exon 1 (`500..=559`) overlaps window 0 (`capture 1..=1152`), while Exon 2
        // (`20560..=20619`) overlaps windows 19 (`capture 19329..=20608`) and 20 (`capture 20353..=21632`);
        // all 18 intermediate intronic windows `1..=18` remain untouched.
        assert_eq!(splice_col.windows().len(), 3);
        assert!(splice_col.window(0).is_some());
        assert!(splice_col.window(19).is_some());
        assert!(splice_col.window(20).is_some());
        for intronic_w in 1..=18u32 {
            assert!(splice_col.window(intronic_w).is_none());
        }

        // 2. Full `2 MiB` (`MAX_WINDOW_BYTES`) and `16 MiB` (`MAX_TILE_BYTES`) hard-cap stress test:
        //    Push > 24 MiB of real reads across 12 non-overlapping `1,024 bp` windows (`halo = 0`)
        //    including > 3.5 MiB into window 0 alone, verifying `window.used_bytes() <= 2 MiB` on
        //    every window and `collector.used_tile_bytes() <= 16 MiB` across the tile!
        let mut cap_col = LocalSvCollector::new(
            "chr13",
            Pos1(1),
            Pos1(12 * 1_024),
            CollectorConfig {
                window_size_bp: 1_024,
                window_halo_bp: 0,
                max_window_bytes: MAX_WINDOW_BYTES,
                max_tile_bytes: MAX_TILE_BYTES,
                allow_placed_oea: true,
                ..CollectorConfig::default()
            },
        )
        .unwrap();

        let mut qname_buf = Vec::with_capacity(32);
        // Flood Window 0 with 8,000 SV + 4,000 WT reads (~4.5 MiB > 2 MiB MAX_WINDOW_BYTES):
        for i in 0..12_000usize {
            qname_buf.clear();
            let (tmpl, is_sv) = if i < 8_000 {
                (&SRR15006484_MUT[i % SRR15006484_MUT.len()], true)
            } else {
                (&FLT3_WT[i % FLT3_WT.len()], false)
            };
            qname_buf.extend_from_slice(tmpl.qname.as_bytes());
            qname_buf.push(b'_');
            qname_buf.extend_from_slice(i.to_string().as_bytes());
            let _ = cap_col.observe_read(
                BorrowedSvRead {
                    qname: &qname_buf,
                    flags: tmpl.flags,
                    pos: Pos1(100),
                    mapq: 60,
                    mate_mapq: None,
                    cigar: tmpl.cigar,
                    seq: tmpl.seq,
                    qual: QualSlice::Phred33(tmpl.qual),
                    sa_present: is_sv,
                    inter_chrom_mate: false,
                    nm: Some(tmpl.nm),
                    color: SampleColor::Tumor,
                    platform: None,
                },
                None,
            );
            assert!(
                cap_col.window(0).unwrap().used_bytes() <= MAX_WINDOW_BYTES,
                "window 0 exceeded MAX_WINDOW_BYTES at i={i}"
            );
        }
        let w0 = cap_col.window(0).unwrap();
        assert!(
            w0.used_bytes() <= MAX_WINDOW_BYTES && w0.used_bytes() > (MAX_WINDOW_BYTES * 9) / 10,
            "window 0 should saturate near 2 MiB without exceeding it (got {} B)",
            w0.used_bytes()
        );

        // Now flood Windows 1..12 with 5,500 SV + 2,000 WT reads each (> 28 MiB total across tile > 16 MiB):
        for w_idx in 1..12u32 {
            let win_pos = Pos1(w_idx * 1_024 + 100);
            for i in 0..7_500usize {
                qname_buf.clear();
                let (tmpl, is_sv) = if i < 5_500 {
                    (&SRR15006484_MUT[i % SRR15006484_MUT.len()], true)
                } else {
                    (&FLT3_WT[i % FLT3_WT.len()], false)
                };
                qname_buf.extend_from_slice(b"tile_w");
                qname_buf.extend_from_slice(w_idx.to_string().as_bytes());
                qname_buf.push(b'_');
                qname_buf.extend_from_slice(i.to_string().as_bytes());
                let _ = cap_col.observe_read(
                    BorrowedSvRead {
                        qname: &qname_buf,
                        flags: tmpl.flags,
                        pos: win_pos,
                        mapq: 60,
                        mate_mapq: None,
                        cigar: tmpl.cigar,
                        seq: tmpl.seq,
                        qual: QualSlice::Phred33(tmpl.qual),
                        sa_present: is_sv,
                        inter_chrom_mate: false,
                        nm: Some(tmpl.nm),
                        color: SampleColor::Tumor,
                        platform: None,
                    },
                    None,
                );
            }
            assert!(
                cap_col.used_tile_bytes() <= MAX_TILE_BYTES,
                "tile exceeded MAX_TILE_BYTES after window {w_idx} (got {} B)",
                cap_col.used_tile_bytes()
            );
        }

        for (&idx, win) in cap_col.windows() {
            assert!(
                win.used_bytes() <= MAX_WINDOW_BYTES,
                "window {idx} exceeded 2 MiB ({} B)",
                win.used_bytes()
            );
            assert_eq!(win.window_index(), idx);
            assert!(win.core_start().0 <= win.core_end().0);
            assert!(win.capture_start().0 <= win.capture_end().0);
        }
        assert!(
            cap_col.used_tile_bytes() <= MAX_TILE_BYTES
                && cap_col.used_tile_bytes() > (MAX_TILE_BYTES * 9) / 10,
            "tile should saturate near 16 MiB without exceeding it (got {} B)",
            cap_col.used_tile_bytes()
        );
        assert!(cap_col.stats().sv_evicted_or_skipped > 0);
        assert!(cap_col.stats().wt_evicted_or_skipped > 0);
    }

    /// Real-data provenance:
    /// Verbatim `GRCh38` *FLT3* exons 14–15 (`FLT3_EX14_15_SEQ`) and `C08-D3 SRR15006484`
    /// `57 bp` *FLT3*-ITD junction sequence/qualities (`m0_itd_calr.json`).
    ///
    /// Verifies `CollectorConfig::validate()` bounds (`window_size_bp >= 64`,
    /// `window_halo_bp <= window_size_bp / 2` including `window_halo_bp = u32::MAX`, and
    /// `max_oea_dedup_entries >= 1` when `allow_placed_oea` is enabled) and contiguous
    /// `1900M200I1900M` long-read retention across ALL overlapped middle windows vs splitting
    /// strictly on `CigarKind::Skip` (`N`) or deletions `> window_size_bp`.
    #[test]
    fn wave_d2_config_validation_and_long_contiguous_1900m200i1900m_middle_windows() {
        // Boundary validation passes & rejections:
        assert!(CollectorConfig {
            window_size_bp: 64,
            window_halo_bp: 32,
            ..CollectorConfig::default()
        }
        .validate()
        .is_ok());
        assert!(CollectorConfig {
            window_size_bp: 64,
            window_halo_bp: 33,
            ..CollectorConfig::default()
        }
        .validate()
        .is_err());
        assert!(CollectorConfig {
            window_size_bp: 1_024,
            window_halo_bp: 513,
            ..CollectorConfig::default()
        }
        .validate()
        .is_err());
        assert!(LocalSvCollector::new(
            "chr13",
            Pos1(1),
            Pos1(4_096),
            CollectorConfig {
                window_halo_bp: u32::MAX,
                ..CollectorConfig::default()
            }
        )
        .is_err());
        assert!(CollectorConfig {
            allow_placed_oea: true,
            max_window_bytes: 512,
            max_tile_bytes: 1_024,
            ..CollectorConfig::default()
        }
        .validate()
        .is_ok());
        assert!(CollectorConfig {
            allow_placed_oea: false,
            max_window_bytes: 512,
            max_tile_bytes: 512,
            ..CollectorConfig::default()
        }
        .validate()
        .is_ok());

        // Contiguous `1900M 200I 1900M` (`4,000 bp <= MAX_READ_LEN_BP = 4,096`) read starting at
        // `Pos1(200)` (`200..=3999`) MUST populate ALL 4 overlapped windows `[0, 1, 2, 3]`,
        // including middle windows `1` and `2` where the `200I` insertion (`pos = 2100`) resides!
        let mut col = LocalSvCollector::new(
            "chr13",
            Pos1(1),
            Pos1(8_192),
            CollectorConfig {
                window_size_bp: 1_024,
                window_halo_bp: 128,
                ..CollectorConfig::default()
            },
        )
        .unwrap();

        let long_seq_4000: Vec<u8> = FLT3_EX14_15_SEQ
            .iter()
            .chain(SRR15006484_MUT[0].seq.iter())
            .copied()
            .cycle()
            .take(4_000)
            .collect();
        let long_qual_4000: Vec<u8> = SRR15006484_MUT[0]
            .qual
            .iter()
            .copied()
            .cycle()
            .take(4_000)
            .collect();
        let cigar_1900_200i_1900 = [
            (1_900, CigarKind::Match),
            (200, CigarKind::Insertion),
            (1_900, CigarKind::Match),
        ];
        let (wins, win_len) =
            col.overlapping_windows_for_span(Pos1(200), Pos1(3_999), &cigar_1900_200i_1900);
        assert_eq!(&wins[..win_len], &[0, 1, 2, 3, 4]);

        let out = col.observe_read(
            BorrowedSvRead {
                qname: b"SRR15006484.long_1900M200I1900M",
                flags: 0,
                pos: Pos1(200),
                mapq: 60,
                mate_mapq: None,
                cigar: &cigar_1900_200i_1900,
                seq: &long_seq_4000,
                qual: QualSlice::Phred33(&long_qual_4000),
                sa_present: false,
                inter_chrom_mate: false,
                nm: Some(200),
                color: SampleColor::Tumor,
                platform: None,
            },
            None,
        );
        assert_eq!(
            out,
            ObserveOutcome::Accepted {
                stratum: ReadStratum::SvCandidate,
                windows_inserted: 5,
            }
        );
        for w_idx in 0..=4u32 {
            let win = col
                .window(w_idx)
                .unwrap_or_else(|| panic!("missing middle/endpoint window {w_idx}"));
            assert_eq!(win.sv_count(), 1);
        }

        // Conversely, a `60M 3000D 60M` deletion (`3,000 > window_size_bp = 1,024`) splits across
        // the large deleted interval and populates ONLY endpoint windows `0` and `3`.
        let mut del_col = LocalSvCollector::new(
            "chr13",
            Pos1(1),
            Pos1(8_192),
            CollectorConfig {
                window_size_bp: 1_024,
                window_halo_bp: 128,
                ..CollectorConfig::default()
            },
        )
        .unwrap();
        let m0 = &SRR15006484_MUT[0];
        let large_del_cigar = [
            (60, CigarKind::Match),
            (3_000, CigarKind::Deletion),
            (60, CigarKind::Match),
        ];
        assert_eq!(
            del_col.observe_read(
                BorrowedSvRead {
                    qname: m0.qname.as_bytes(),
                    flags: m0.flags,
                    pos: Pos1(200),
                    mapq: 60,
                    mate_mapq: None,
                    cigar: &large_del_cigar,
                    seq: m0.seq,
                    qual: QualSlice::Phred33(m0.qual),
                    sa_present: false,
                    inter_chrom_mate: false,
                    nm: Some(3_000),
                    color: SampleColor::Tumor,
                    platform: None,
                },
                None
            ),
            ObserveOutcome::Accepted {
                stratum: ReadStratum::SvCandidate,
                windows_inserted: 2,
            }
        );
        assert!(del_col.window(0).is_some());
        assert!(del_col.window(1).is_none());
        assert!(del_col.window(2).is_none());
        assert!(del_col.window(3).is_some());
    }

    /// Real-data provenance:
    /// Verbatim `C08-D3 SRR15006484` `57 bp` *FLT3*-ITD, `SRR15006376` `126 bp` ITD,
    /// `C06-D4 SRR30868984` `CALR 52D`, and `GRCh38` `FLT3_EX14_15_SEQ` templates (`m0_itd_calr.json`).
    ///
    /// Verifies all 3 arrival-order determinism fixes:
    /// (a) Persistent `window_cutoffs` survive `windows.remove` when a window is emptied by tile pressure;
    /// (b) Unfittable reads (`read_bytes > win_budget || read_bytes > tile_budget`) with higher
    ///     priority keys NEVER poison `window_cutoffs` or `tile_sv.cutoff`;
    /// (c) Pre-checking Step 2 (`tile_budget`) before mutating Step 1 (`win_budget`) and clean
    ///     variable-size cutoff updates produce identical retained sets across 20 permutations.
    #[test]
    fn wave_d2_unfittable_read_cutoff_isolation_and_variable_size_permutation_determinism() {
        // Part 1: Unfittable reads (`2,000 bp`, `read_bytes > win_sv_budget = 1,200 B`) with
        // smaller `ReservoirKey` than fittable `120 bp` `SRR15006484_MUT` reads MUST NOT poison cutoffs.
        let tight_cfg = CollectorConfig {
            window_size_bp: 1_024,
            window_halo_bp: 0,
            max_window_bytes: 1_600,
            max_tile_bytes: 1_600 + 2 * WINDOW_CUTOFF_ENTRY_BYTES,
            sv_budget_percent: 75, // win_sv_budget = tile_sv_budget = 1,200 B
            ..CollectorConfig::default()
        };
        let unfittable_seq: Vec<u8> = FLT3_EX14_15_SEQ
            .iter()
            .copied()
            .cycle()
            .take(2_000)
            .collect();
        let unfittable_qual: Vec<u8> = SRR15006484_MUT[0]
            .qual
            .iter()
            .copied()
            .cycle()
            .take(2_000)
            .collect();
        let unfittable_cigar = [(1_950, CigarKind::Match), (50, CigarKind::SoftClip)];

        let mut min_unfittable_prio: Option<ReservoirKey> = None;
        let mut unfittable_qnames: Vec<Vec<u8>> = Vec::with_capacity(32);
        for i in 0..32usize {
            let qn = format!("SRR15006484.unfittable_{i}").into_bytes();
            let br = BorrowedSvRead {
                qname: &qn,
                flags: 83,
                pos: Pos1(100),
                mapq: 60,
                mate_mapq: None,
                cigar: &unfittable_cigar,
                seq: &unfittable_seq,
                qual: QualSlice::Phred33(&unfittable_qual),
                sa_present: true,
                inter_chrom_mate: false,
                nm: Some(0),
                color: SampleColor::Tumor,
                platform: None,
            };
            let k = ReservoirKey::compute(tight_cfg.reservoir_seed, &br);
            min_unfittable_prio = Some(min_unfittable_prio.map_or(k, |cur| cur.min(k)));
            unfittable_qnames.push(qn);
        }

        let mut min_fittable_prio: Option<ReservoirKey> = None;
        for m in &SRR15006484_MUT {
            let k = ReservoirKey::compute(
                tight_cfg.reservoir_seed,
                &BorrowedSvRead {
                    qname: m.qname.as_bytes(),
                    flags: m.flags,
                    pos: Pos1(100),
                    mapq: m.mapq,
                    mate_mapq: None,
                    cigar: m.cigar,
                    seq: m.seq,
                    qual: QualSlice::Phred33(m.qual),
                    sa_present: true,
                    inter_chrom_mate: false,
                    nm: Some(0),
                    color: SampleColor::Tumor,
                    platform: None,
                },
            );
            min_fittable_prio = Some(min_fittable_prio.map_or(k, |cur| cur.min(k)));
        }
        assert!(
            min_unfittable_prio.unwrap() < min_fittable_prio.unwrap(),
            "at least one unfittable read must outrank every fittable read to stress cutoff isolation"
        );

        let mut col_unfit_first =
            LocalSvCollector::new("chr13", Pos1(1), Pos1(1_024), tight_cfg).unwrap();
        for qn in &unfittable_qnames {
            assert_eq!(
                col_unfit_first.observe_read(
                    BorrowedSvRead {
                        qname: qn,
                        flags: 83,
                        pos: Pos1(100),
                        mapq: 60,
                        mate_mapq: None,
                        cigar: &unfittable_cigar,
                        seq: &unfittable_seq,
                        qual: QualSlice::Phred33(&unfittable_qual),
                        sa_present: true,
                        inter_chrom_mate: false,
                        nm: Some(0),
                        color: SampleColor::Tumor,
                        platform: None,
                    },
                    None
                ),
                ObserveOutcome::EvictedByReservoir {
                    stratum: ReadStratum::SvCandidate
                }
            );
        }
        for m in &SRR15006484_MUT {
            let _ = col_unfit_first.observe_read(
                BorrowedSvRead {
                    qname: m.qname.as_bytes(),
                    flags: m.flags,
                    pos: Pos1(100),
                    mapq: m.mapq,
                    mate_mapq: None,
                    cigar: m.cigar,
                    seq: m.seq,
                    qual: QualSlice::Phred33(m.qual),
                    sa_present: true,
                    inter_chrom_mate: false,
                    nm: Some(0),
                    color: SampleColor::Tumor,
                    platform: None,
                },
                None,
            );
        }

        let mut col_unfit_last =
            LocalSvCollector::new("chr13", Pos1(1), Pos1(1_024), tight_cfg).unwrap();
        for m in &SRR15006484_MUT {
            let _ = col_unfit_last.observe_read(
                BorrowedSvRead {
                    qname: m.qname.as_bytes(),
                    flags: m.flags,
                    pos: Pos1(100),
                    mapq: m.mapq,
                    mate_mapq: None,
                    cigar: m.cigar,
                    seq: m.seq,
                    qual: QualSlice::Phred33(m.qual),
                    sa_present: true,
                    inter_chrom_mate: false,
                    nm: Some(0),
                    color: SampleColor::Tumor,
                    platform: None,
                },
                None,
            );
        }
        for qn in &unfittable_qnames {
            let _ = col_unfit_last.observe_read(
                BorrowedSvRead {
                    qname: qn,
                    flags: 83,
                    pos: Pos1(100),
                    mapq: 60,
                    mate_mapq: None,
                    cigar: &unfittable_cigar,
                    seq: &unfittable_seq,
                    qual: QualSlice::Phred33(&unfittable_qual),
                    sa_present: true,
                    inter_chrom_mate: false,
                    nm: Some(0),
                    color: SampleColor::Tumor,
                    platform: None,
                },
                None,
            );
        }
        assert!(col_unfit_first.window(0).unwrap().sv_count() >= 2);
        assert_eq!(
            col_unfit_first.window(0).unwrap().ordered_reads(),
            col_unfit_last.window(0).unwrap().ordered_reads()
        );

        // Part 2: Variable-size multi-window + single-window permutation determinism across 20 orders
        // (exercising empty-window `windows.remove` cutoff persistence AND Step 1 / Step 2 variable-size pre-check).
        #[derive(Clone)]
        struct VarReadSpec {
            qname: Vec<u8>,
            pos: Pos1,
            cigar: Vec<(u32, CigarKind)>,
            seq: Vec<u8>,
            qual: Vec<u8>,
        }

        // Single-window variable-size stress (`115 bp`, `150 bp`, `468 bp`, `720 bp`, `2000 bp` unfittable):
        let lengths = [115usize, 150, 468, 720, 2_000];
        let mut var_1w: Vec<VarReadSpec> = Vec::new();
        for (idx, &len) in lengths.iter().cycle().take(25).enumerate() {
            let seq: Vec<u8> = FLT3_EX14_15_SEQ
                .iter()
                .chain(CALR_EX9_SEQ.iter())
                .copied()
                .cycle()
                .take(len)
                .collect();
            let qual: Vec<u8> = SUBTLE_SV_READS[idx % SUBTLE_SV_READS.len()]
                .qual
                .iter()
                .copied()
                .cycle()
                .take(len)
                .collect();
            let m_len = (len - 20) as u32;
            var_1w.push(VarReadSpec {
                qname: format!("SRR15006484.var1w_{idx}_len{len}").into_bytes(),
                pos: Pos1(120),
                cigar: vec![(m_len, CigarKind::Match), (20, CigarKind::SoftClip)],
                seq,
                qual,
            });
        }

        let cfg_var_1w = CollectorConfig {
            window_size_bp: 1_024,
            window_halo_bp: 0,
            max_window_bytes: 3_200,
            max_tile_bytes: 3_200 + 2 * WINDOW_CUTOFF_ENTRY_BYTES,
            sv_budget_percent: 75, // 2,400 B SV budget
            ..CollectorConfig::default()
        };
        let run_1w = |order: &[usize]| -> Vec<CollectedSvRead> {
            let mut c = LocalSvCollector::new("chr13", Pos1(1), Pos1(1_024), cfg_var_1w).unwrap();
            for &i in order {
                let r = &var_1w[i];
                let _ = c.observe_read(
                    BorrowedSvRead {
                        qname: &r.qname,
                        flags: 99,
                        pos: r.pos,
                        mapq: 60,
                        mate_mapq: None,
                        cigar: &r.cigar,
                        seq: &r.seq,
                        qual: QualSlice::Phred33(&r.qual),
                        sa_present: true,
                        inter_chrom_mate: false,
                        nm: Some(0),
                        color: SampleColor::Tumor,
                        platform: None,
                    },
                    None,
                );
            }
            c.window(0)
                .map(|w| w.ordered_reads().into_iter().cloned().collect())
                .unwrap_or_default()
        };

        let n1 = var_1w.len();
        let baseline_1w = run_1w(&(0..n1).collect::<Vec<_>>());
        assert!(!baseline_1w.is_empty());
        assert_eq!(run_1w(&(0..n1).rev().collect::<Vec<_>>()), baseline_1w);
        for seed in 1..=18u64 {
            let mut perm: Vec<usize> = (0..n1).collect();
            let mut st = seed.wrapping_mul(0x9e37_79b9_7f4a_7c15);
            for i in (1..n1).rev() {
                st = mix64(st);
                let j = (st as usize) % (i + 1);
                perm.swap(i, j);
            }
            assert_eq!(
                run_1w(&perm),
                baseline_1w,
                "variable-size 1w permutation seed={seed} diverged"
            );
        }

        // Multi-window empty-window wipe stress (`4` windows, `max_window_bytes = 1,100`,
        // `max_tile_bytes = 1,600 + 512 B cutoff_budget` -> `win_sv_budget = 825` [2 reads/win],
        // `tile_sv_budget = 1,200` [3 reads/tile], forcing at least one populated window to be
        // completely emptied via `windows.remove`!):
        let mut mw_reads: Vec<VarReadSpec> = Vec::new();
        for w_idx in 0..4u32 {
            let pos = Pos1(w_idx * 1_024 + 100);
            for j in 0..6usize {
                let tmpl = &SRR15006484_MUT[j % SRR15006484_MUT.len()];
                mw_reads.push(VarReadSpec {
                    qname: format!("{}_mw_w{w_idx}_{j}", tmpl.qname).into_bytes(),
                    pos,
                    cigar: tmpl.cigar.to_vec(),
                    seq: tmpl.seq.to_vec(),
                    qual: tmpl.qual.to_vec(),
                });
            }
        }
        let cfg_mw = CollectorConfig {
            window_size_bp: 1_024,
            window_halo_bp: 0,
            max_window_bytes: 1_100,
            max_tile_bytes: 1_600 + 4 * 2 * WINDOW_CUTOFF_ENTRY_BYTES,
            sv_budget_percent: 75,
            ..CollectorConfig::default()
        };
        let run_mw = |order: &[usize]| -> Vec<(u32, Vec<CollectedSvRead>)> {
            let mut c = LocalSvCollector::new("chr13", Pos1(1), Pos1(4_096), cfg_mw).unwrap();
            for &i in order {
                let r = &mw_reads[i];
                let _ = c.observe_read(
                    BorrowedSvRead {
                        qname: &r.qname,
                        flags: 83,
                        pos: r.pos,
                        mapq: 60,
                        mate_mapq: None,
                        cigar: &r.cigar,
                        seq: &r.seq,
                        qual: QualSlice::Phred33(&r.qual),
                        sa_present: true,
                        inter_chrom_mate: false,
                        nm: Some(0),
                        color: SampleColor::Tumor,
                        platform: None,
                    },
                    None,
                );
            }
            assert!(c.used_tile_bytes() <= cfg_mw.max_tile_bytes);
            c.windows()
                .iter()
                .map(|(&w, win)| (w, win.ordered_reads().into_iter().cloned().collect()))
                .collect()
        };

        let nm = mw_reads.len();
        let baseline_mw = run_mw(&(0..nm).collect::<Vec<_>>());
        assert!(
            baseline_mw.len() <= 3,
            "3-read tile cap across 4 windows guarantees >= 1 window was emptied"
        );
        assert_eq!(run_mw(&(0..nm).rev().collect::<Vec<_>>()), baseline_mw);
        for seed in 1..=18u64 {
            let mut perm: Vec<usize> = (0..nm).collect();
            let mut st = seed.wrapping_mul(0x517c_c1b7_2722_0a95);
            for i in (1..nm).rev() {
                st = mix64(st);
                let j = (st as usize) % (i + 1);
                perm.swap(i, j);
            }
            assert_eq!(
                run_mw(&perm),
                baseline_mw,
                "multi-window wipe permutation seed={seed} diverged"
            );
        }
    }

    /// Real-data provenance:
    /// Verbatim `C08-D3 SRR15006484` `57 bp` *FLT3*-ITD junction reads (`m0_itd_calr.json`).
    ///
    /// Verifies deterministic priority-based OEA deduplication eviction at `max_oea_dedup_entries`
    /// (retaining the top-priority OEA entries regardless of arrival order rather than FIFO) and
    /// rejection of `0x800` supplementary placed-OEA flags.
    #[test]
    fn wave_d2_oea_dedup_priority_eviction_and_0x800_rejection() {
        // `max_tile_bytes = 2,048 + 128 B cutoff_budget` (`2,176`) -> `raw_budget = 68` -> `max_oea_dedup_entries = 2`,
        // while `tile_sv_budget = 1,488 B` has byte room for 3+ `120 bp` OEA reads (`~392 B` each),
        // isolating the `max_oea_dedup_entries = 2` priority cap directly.
        let oea_cap_cfg = CollectorConfig {
            allow_placed_oea: true,
            max_window_bytes: 2_048,
            max_tile_bytes: 2_048 + 2 * WINDOW_CUTOFF_ENTRY_BYTES,
            ..CollectorConfig::default()
        };

        let mut check_0x800 =
            LocalSvCollector::new("chr13", Pos1(1), Pos1(1_024), oea_cap_cfg).unwrap();
        let m0 = &SRR15006484_MUT[0];
        assert_eq!(
            check_0x800.observe_read(
                BorrowedSvRead {
                    qname: m0.qname.as_bytes(),
                    flags: 0x0045 | 0x0800, // supplementary OEA -> rejected per SAMv1 §1.4
                    pos: Pos1(229),
                    mapq: 0,
                    mate_mapq: Some(60),
                    cigar: &[],
                    seq: m0.seq,
                    qual: QualSlice::Phred33(m0.qual),
                    sa_present: false,
                    inter_chrom_mate: false,
                    nm: None,
                    color: SampleColor::Tumor,
                    platform: None,
                },
                None
            ),
            ObserveOutcome::FilteredFlagsOrUnmapped
        );

        let oea_qnames: Vec<Vec<u8>> = (0..10usize)
            .map(|i| format!("SRR15006484.oea_prio_{i}").into_bytes())
            .collect();
        let mut keyed: Vec<(ReservoirKey, usize)> = oea_qnames
            .iter()
            .enumerate()
            .map(|(i, qn)| {
                let tmpl = &SRR15006484_MUT[i % SRR15006484_MUT.len()];
                let br = BorrowedSvRead {
                    qname: qn,
                    flags: 0x0045,
                    pos: Pos1(229),
                    mapq: 0,
                    mate_mapq: Some(60),
                    cigar: &[],
                    seq: tmpl.seq,
                    qual: QualSlice::Phred33(tmpl.qual),
                    sa_present: false,
                    inter_chrom_mate: false,
                    nm: None,
                    color: SampleColor::Tumor,
                    platform: None,
                };
                (ReservoirKey::compute(oea_cap_cfg.reservoir_seed, &br), i)
            })
            .collect();
        keyed.sort_by_key(|&(k, _)| k);
        let expected_top2_hashes: BTreeSet<u64> = keyed[..2]
            .iter()
            .map(|&(_, idx)| hash_qname(&oea_qnames[idx]))
            .collect();
        // Verify the top-2 priority reads are NOT trivially `{0, 1}` AND `{8, 9}` so FIFO would fail!
        let fifo_fwd: BTreeSet<u64> = [hash_qname(&oea_qnames[0]), hash_qname(&oea_qnames[1])]
            .into_iter()
            .collect();
        let fifo_rev: BTreeSet<u64> = [hash_qname(&oea_qnames[9]), hash_qname(&oea_qnames[8])]
            .into_iter()
            .collect();
        assert!(expected_top2_hashes != fifo_fwd || expected_top2_hashes != fifo_rev);

        let run_oea_order = |order: &[usize]| -> (Vec<CollectedSvRead>, CollectorStats) {
            let mut c = LocalSvCollector::new("chr13", Pos1(1), Pos1(1_024), oea_cap_cfg).unwrap();
            for &i in order {
                let tmpl = &SRR15006484_MUT[i % SRR15006484_MUT.len()];
                let _ = c.observe_read(
                    BorrowedSvRead {
                        qname: &oea_qnames[i],
                        flags: 0x0045,
                        pos: Pos1(229),
                        mapq: 255, // forced to 0 on 0x4 unmapped
                        mate_mapq: Some(60),
                        cigar: &[],
                        seq: tmpl.seq,
                        qual: QualSlice::Phred33(tmpl.qual),
                        sa_present: false,
                        inter_chrom_mate: false,
                        nm: None,
                        color: SampleColor::Tumor,
                        platform: None,
                    },
                    None,
                );
            }
            // Re-observing the top-2 winning OEA keys MUST hit `DuplicateOea`.
            for &(_, top_idx) in &keyed[..2] {
                let tmpl = &SRR15006484_MUT[top_idx % SRR15006484_MUT.len()];
                assert_eq!(
                    c.observe_read(
                        BorrowedSvRead {
                            qname: &oea_qnames[top_idx],
                            flags: 0x0045 | 0x0020,
                            pos: Pos1(229),
                            mapq: 0,
                            mate_mapq: Some(60),
                            cigar: &[],
                            seq: tmpl.seq,
                            qual: QualSlice::Phred33(tmpl.qual),
                            sa_present: false,
                            inter_chrom_mate: false,
                            nm: None,
                            color: SampleColor::Tumor,
                            platform: None,
                        },
                        None
                    ),
                    ObserveOutcome::DuplicateOea
                );
            }
            let retained: Vec<CollectedSvRead> = c
                .window(0)
                .unwrap()
                .ordered_reads()
                .into_iter()
                .cloned()
                .collect();
            (retained, *c.stats())
        };

        let (ret_fwd, st_fwd) = run_oea_order(&(0..10).collect::<Vec<_>>());
        let (ret_rev, st_rev) = run_oea_order(&(0..10).rev().collect::<Vec<_>>());
        let (ret_shuf, st_shuf) = run_oea_order(&[4, 9, 1, 7, 0, 6, 2, 8, 3, 5]);

        assert_eq!(ret_fwd.len(), 2);
        let actual_hashes: BTreeSet<u64> =
            ret_fwd.iter().map(CollectedSvRead::qname_hash).collect();
        assert_eq!(actual_hashes, expected_top2_hashes);
        assert_eq!(ret_fwd, ret_rev);
        assert_eq!(ret_fwd, ret_shuf);
        assert_eq!(st_fwd, st_rev);
        assert_eq!(st_fwd, st_shuf);
    }

    /// Real-data provenance:
    /// Verbatim `GRCh38` *FLT3* exons 14–15 (`FLT3_EX14_15_SEQ`), `C08-D3 SRR15006484` `57 bp`
    /// *FLT3*-ITD reads, and `C08-D3 SRR15006418` WT reads (`m0_itd_calr.json`).
    ///
    /// Verifies BAM vs CRAM OEA symmetry when `MAPQ = *` (`None` -> `255` in BAM vs `0` in CRAM)
    /// or non-zero `MAPQ`, `MQ` mate-MAPQ tag propagation (`CollectedSvRead::mate_mapq`),
    /// `compute_validated_end_pos` symmetry on placed OEA with non-empty CIGAR vs mapped `CIGAR = *`
    /// rejection, custom `-F` flag enforcement via `collect_region`, and `BorrowedSvRead` /
    /// `ObserveOutcome` trait derives (`PartialEq`, `Eq`, `Hash`).
    #[test]
    fn wave_d2_bam_cram_oea_mapq_star_cigar_symmetry_mate_mapq_and_custom_flag_filter() {
        use noodles::sam::alignment::record::data::field::Tag;
        use noodles::sam::alignment::record_buf::data::field::Value as DataValue;
        use noodles::sam::alignment::record_buf::Data;
        use std::collections::HashSet;

        let pos_229 = Position::new(229).unwrap();
        let to_q = |ascii: &[u8]| -> QualityScores { decode_phred33(ascii).into() };
        let wt = &FLT3_WT[4];
        let mut1 = &SRR15006484_MUT[0];
        let mut2 = &SRR15006484_MUT[1];

        let mq_data = |mq_val: i32| -> Data {
            [(Tag::MATE_MAPPING_QUALITY, DataValue::from(mq_val))]
                .into_iter()
                .collect()
        };

        let records = vec![
            // 1. Mapped anchor WT read (`MAPQ = 60`, `MQ:i:60`):
            RecordBuf::builder()
                .set_name(wt.qname)
                .set_flags(Flags::from(99u16))
                .set_reference_sequence_id(0)
                .set_alignment_start(pos_229)
                .set_mapping_quality(MappingQuality::new(60).unwrap())
                .set_mate_reference_sequence_id(0)
                .set_mate_alignment_start(pos_229)
                .set_cigar(Cigar::from(vec![Op::new(CigarKind::Match, wt.seq.len())]))
                .set_sequence(Sequence::from(wt.seq.to_vec()))
                .set_quality_scores(to_q(wt.qual))
                .set_data(mq_data(60))
                .build(),
            // 2. Placed OEA R1 with `MAPQ = *` (`None` -> `255` in BAM vs `0` in CRAM!) + `MQ:i:60`:
            RecordBuf::builder()
                .set_name("SRR15006484.oea_mapq_star_r1")
                .set_flags(Flags::from(0x0045u16))
                .set_reference_sequence_id(0)
                .set_alignment_start(pos_229)
                .set_mate_reference_sequence_id(0)
                .set_mate_alignment_start(pos_229)
                .set_cigar(Cigar::default())
                .set_sequence(Sequence::from(mut1.seq.to_vec()))
                .set_quality_scores(to_q(mut1.qual))
                .set_data(mq_data(60))
                .build(),
            // 3. Placed OEA R2 with non-zero `MAPQ = 37` in BAM (`0` in CRAM) + `MQ:i:42`:
            RecordBuf::builder()
                .set_name("SRR15006484.oea_mapq37_r2")
                .set_flags(Flags::from(0x0085u16))
                .set_reference_sequence_id(0)
                .set_alignment_start(pos_229)
                .set_mapping_quality(MappingQuality::new(37).unwrap())
                .set_mate_reference_sequence_id(0)
                .set_mate_alignment_start(pos_229)
                .set_cigar(Cigar::default())
                .set_sequence(Sequence::from(mut2.seq.to_vec()))
                .set_quality_scores(to_q(mut2.qual))
                .set_data(mq_data(42))
                .build(),
            // 4. Placed OEA R1 on reverse strand (`0x0055`, `MAPQ = *`, no `MQ` tag):
            RecordBuf::builder()
                .set_name("SRR15006484.oea_rev_0x10")
                .set_flags(Flags::from(0x0055u16))
                .set_reference_sequence_id(0)
                .set_alignment_start(pos_229)
                .set_mate_reference_sequence_id(0)
                .set_mate_alignment_start(pos_229)
                .set_cigar(Cigar::default())
                .set_sequence(Sequence::from(mut1.seq.to_vec()))
                .set_quality_scores(to_q(mut1.qual))
                .build(),
            // 5. Supplementary placed OEA (`0x0845`) -> MUST be rejected in both BAM & CRAM:
            RecordBuf::builder()
                .set_name("SRR15006484.oea_supp_0x800")
                .set_flags(Flags::from(0x0845u16))
                .set_reference_sequence_id(0)
                .set_alignment_start(pos_229)
                .set_mate_reference_sequence_id(0)
                .set_mate_alignment_start(pos_229)
                .set_cigar(Cigar::default())
                .set_sequence(Sequence::from(mut1.seq.to_vec()))
                .set_quality_scores(to_q(mut1.qual))
                .set_data(mq_data(60))
                .build(),
        ];

        let dir = tempfile::tempdir().unwrap();
        let (ref_fa, bam_path, cram_path) = write_indexed_bam_and_cram(
            dir.path(),
            "flt3_oea_sym",
            "chr13",
            FLT3_EX14_15_SEQ,
            &records,
        );
        let bam_cfg = Config {
            reference: ref_fa.to_string_lossy().into_owned(),
            map_qual: Some(10),
            ..Config::default()
        };
        let oea_cfg = CollectorConfig {
            allow_placed_oea: true,
            min_mapq: 10,
            ..CollectorConfig::default()
        };

        let mut col_bam = LocalSvCollector::new("chr13", Pos1(1), Pos1(468), oea_cfg).unwrap();
        let mut col_cram = LocalSvCollector::new("chr13", Pos1(1), Pos1(468), oea_cfg).unwrap();
        // Exercise `impl AsRef<Path>` with `PathBuf` by value and `&PathBuf`:
        assert_eq!(
            col_bam
                .collect_region(bam_path.clone(), SampleColor::Tumor, &bam_cfg, None)
                .unwrap(),
            4
        );
        assert_eq!(
            col_cram
                .collect_region(&cram_path, SampleColor::Tumor, &bam_cfg, None)
                .unwrap(),
            4
        );
        assert_eq!(col_bam.stats(), col_cram.stats());
        let bam_reads = col_bam.window(0).unwrap().ordered_reads();
        let cram_reads = col_cram.window(0).unwrap().ordered_reads();
        assert_eq!(bam_reads, cram_reads);

        for r in &bam_reads {
            if r.is_placed_oea() {
                assert_eq!(r.mapq(), 0, "placed OEA MAPQ must be normalized to 0");
                assert_eq!(r.end_pos(), r.pos());
            } else {
                assert_eq!(r.mapq(), 60);
                assert_eq!(r.mate_mapq(), Some(60));
            }
        }
        let r_star = bam_reads
            .iter()
            .copied()
            .find(|r| r.qname_hash() == hash_qname(b"SRR15006484.oea_mapq_star_r1"))
            .unwrap();
        let r_37 = bam_reads
            .iter()
            .copied()
            .find(|r| r.qname_hash() == hash_qname(b"SRR15006484.oea_mapq37_r2"))
            .unwrap();
        let r_rev = bam_reads
            .iter()
            .copied()
            .find(|r| r.qname_hash() == hash_qname(b"SRR15006484.oea_rev_0x10"))
            .unwrap();
        assert_eq!(r_star.mate_mapq(), Some(60));
        assert_eq!(r_37.mate_mapq(), Some(42));
        assert_eq!(r_rev.mate_mapq(), None);
        assert!(r_rev.is_rev());

        // Custom `-F` (`0x0514` adding `0x0010` reverse-strand filter) drops `oea_rev_0x10`
        // symmetrically on BAM and CRAM while retaining the two forward-strand OEA reads:
        let custom_f_cfg = Config {
            reference: ref_fa.to_string_lossy().into_owned(),
            map_qual: Some(10),
            flag_filter: 0x0504 | 0x0010,
            ..Config::default()
        };
        let mut col_bam_f = LocalSvCollector::new("chr13", Pos1(1), Pos1(468), oea_cfg).unwrap();
        let mut col_cram_f = LocalSvCollector::new("chr13", Pos1(1), Pos1(468), oea_cfg).unwrap();
        assert_eq!(
            col_bam_f
                .collect_region(&bam_path, SampleColor::Tumor, &custom_f_cfg, None)
                .unwrap(),
            3
        );
        assert_eq!(
            col_cram_f
                .collect_region(&cram_path, SampleColor::Tumor, &custom_f_cfg, None)
                .unwrap(),
            3
        );
        assert_eq!(
            col_bam_f.window(0).unwrap().ordered_reads(),
            col_cram_f.window(0).unwrap().ordered_reads()
        );

        // Placed OEA with non-empty leftover BAM CIGAR normalizes `end_pos == pos` matching CRAM,
        // whereas a MAPPED read (`0x4 == 0`) with empty `CIGAR = *` is rejected!
        let mut check_cigar = LocalSvCollector::new("chr13", Pos1(1), Pos1(468), oea_cfg).unwrap();
        let oea_with_cigar = BorrowedSvRead {
            qname: b"oea_spurious_cigar",
            flags: 0x0045,
            pos: Pos1(229),
            mapq: 255,
            mate_mapq: Some(60),
            cigar: mut1.cigar,
            seq: mut1.seq,
            qual: QualSlice::Phred33(mut1.qual),
            sa_present: false,
            inter_chrom_mate: false,
            nm: None,
            color: SampleColor::Tumor,
            platform: None,
        };
        assert_eq!(oea_with_cigar, oea_with_cigar.clone());
        let accepted_out = check_cigar.observe_read(oea_with_cigar, None);
        assert_eq!(
            accepted_out,
            ObserveOutcome::Accepted {
                stratum: ReadStratum::SvCandidate,
                windows_inserted: 1,
            }
        );
        let stored_oea = check_cigar.window(0).unwrap().ordered_reads()[0];
        assert_eq!(stored_oea.pos(), Pos1(229));
        assert_eq!(stored_oea.end_pos(), Pos1(229));
        assert_eq!(stored_oea.mapq(), 0);
        assert_eq!(stored_oea.mate_mapq(), Some(60));

        let mapped_empty_cigar = BorrowedSvRead {
            qname: b"mapped_cigar_star",
            flags: 99,
            pos: Pos1(229),
            mapq: 60,
            mate_mapq: Some(60),
            cigar: &[],
            seq: wt.seq,
            qual: QualSlice::Phred33(wt.qual),
            sa_present: false,
            inter_chrom_mate: false,
            nm: Some(0),
            color: SampleColor::Tumor,
            platform: None,
        };
        let rejected_out = check_cigar.observe_read(mapped_empty_cigar, None);
        assert_eq!(rejected_out, ObserveOutcome::RejectedInvalidCoordsOrCigar);

        let mut outcome_set = HashSet::new();
        outcome_set.insert(accepted_out);
        outcome_set.insert(rejected_out);
        assert_eq!(outcome_set.len(), 2);
    }

    /// Real-data provenance:
    /// Verbatim `C08-D3 SRR15006484` `57 bp` *FLT3*-ITD junction reads and `GRCh38` *FLT3*
    /// exons 14–15 (`FLT3_EX14_15_SEQ`) (`m0_itd_calr.json`).
    ///
    /// Regression for Wave D2 Finding #1(a):
    /// 1. An incoming placed-OEA read rejected by `window_cutoffs` or `read_bytes > win_sv_budget`
    ///    must NEVER evict an already-retained OEA read or leave a dead entry in `oea_seen`;
    /// 2. When a retained OEA read is later evicted by higher-priority mapped SV reads, its OEA
    ///    dedup entry is removed so subsequent valid OEA reads are not blocked by dead state.
    #[test]
    fn wave_d3_rejected_incoming_oea_preserves_live_oea_and_leaves_no_dead_dedup_entry() {
        // `max_window_bytes = 1_067, max_tile_bytes = 2_016, allow_placed_oea = true`:
        // `win_sv_budget = 800 B` (2 x 384 B reads/window), `max_oea_dedup_entries = 1`
        // (`32 B` OEA dedup + `256 B` cutoff_budget -> `tile_sv_budget = 1,296 B`, 3 x 384 B reads/tile).
        let cfg = CollectorConfig {
            window_size_bp: 1_024,
            window_halo_bp: 0,
            max_window_bytes: 1_067,
            max_tile_bytes: 2_016,
            sv_budget_percent: 75,
            allow_placed_oea: true,
            ..CollectorConfig::default()
        };
        let seq_116 = &SRR15006484_MUT[0].seq[..116];
        let qual_116 = &SRR15006484_MUT[0].qual[..116];
        let cigar_116 = [(76, CigarKind::Match), (40, CigarKind::SoftClip)];
        assert_eq!(CollectedSvRead::estimated_bytes_for(116, 116), 384);

        let pick_key_after = |prefix: &str,
                              flags: u16,
                              pos: Pos1,
                              cigar: &[(u32, CigarKind)],
                              seq: &[u8],
                              qual: &[u8],
                              after: Option<ReservoirKey>,
                              pick_max: bool|
         -> (Vec<u8>, ReservoirKey) {
            let mut best: Option<(Vec<u8>, ReservoirKey)> = None;
            for i in 0..128usize {
                let qn = format!("SRR15006484.{prefix}_{i}").into_bytes();
                let br = BorrowedSvRead {
                    qname: &qn,
                    flags,
                    pos,
                    mapq: if (flags & 0x0004) != 0 { 0 } else { 60 },
                    mate_mapq: Some(60),
                    cigar,
                    seq,
                    qual: QualSlice::Phred33(qual),
                    sa_present: (flags & 0x0004) == 0,
                    inter_chrom_mate: false,
                    nm: Some(0),
                    color: SampleColor::Tumor,
                    platform: None,
                };
                let k = ReservoirKey::compute(cfg.reservoir_seed, &br);
                if after.is_some_and(|lo| k <= lo) {
                    continue;
                }
                let replace = match &best {
                    None => true,
                    Some((_, bk)) => {
                        if pick_max {
                            k > *bk
                        } else {
                            k < *bk
                        }
                    }
                };
                if replace {
                    best = Some((qn, k));
                }
            }
            best.unwrap()
        };

        // Case 1: Window 0 is saturated by 2 high-priority mapped SV reads (+ 1 evicted mapped read
        // establishing `window_cutoffs[(0, SV)] = k_map_2`), while Window 1 holds `oea_live_w1`
        // with worse key `k_oea_live > k_oea_rejected > k_map_2`.
        let (qn_map0, k_map0) = pick_key_after(
            "m0",
            83,
            Pos1(100),
            &cigar_116,
            seq_116,
            qual_116,
            None,
            false,
        );
        let (qn_map1, k_map1) = pick_key_after(
            "m1",
            83,
            Pos1(110),
            &cigar_116,
            seq_116,
            qual_116,
            Some(k_map0),
            false,
        );
        let (qn_map2, k_map2) = pick_key_after(
            "m2",
            83,
            Pos1(120),
            &cigar_116,
            seq_116,
            qual_116,
            Some(k_map1),
            false,
        );
        let (qn_oea_rej, k_oea_rej) = pick_key_after(
            "oea_rej_w0",
            0x0045,
            Pos1(130),
            &[],
            seq_116,
            qual_116,
            Some(k_map2),
            false,
        );
        let (qn_oea_live, k_oea_live) = pick_key_after(
            "oea_live_w1",
            0x0045,
            Pos1(1_200),
            &[],
            seq_116,
            qual_116,
            Some(k_oea_rej),
            true,
        );
        assert!(k_map0 < k_map1 && k_map1 < k_map2 && k_map2 < k_oea_rej && k_oea_rej < k_oea_live);

        let mut col = LocalSvCollector::new("chr13", Pos1(1), Pos1(2_048), cfg).unwrap();
        for (qn, pos) in [
            (&qn_map0, Pos1(100)),
            (&qn_map1, Pos1(110)),
            (&qn_map2, Pos1(120)),
        ] {
            let _ = col.observe_read(
                BorrowedSvRead {
                    qname: qn,
                    flags: 83,
                    pos,
                    mapq: 60,
                    mate_mapq: Some(60),
                    cigar: &cigar_116,
                    seq: seq_116,
                    qual: QualSlice::Phred33(qual_116),
                    sa_present: true,
                    inter_chrom_mate: false,
                    nm: Some(0),
                    color: SampleColor::Tumor,
                    platform: None,
                },
                None,
            );
        }
        assert_eq!(
            col.observe_read(
                BorrowedSvRead {
                    qname: &qn_oea_live,
                    flags: 0x0045,
                    pos: Pos1(1_200),
                    mapq: 0,
                    mate_mapq: Some(60),
                    cigar: &[],
                    seq: seq_116,
                    qual: QualSlice::Phred33(qual_116),
                    sa_present: false,
                    inter_chrom_mate: false,
                    nm: None,
                    color: SampleColor::Tumor,
                    platform: None,
                },
                None
            ),
            ObserveOutcome::Accepted {
                stratum: ReadStratum::SvCandidate,
                windows_inserted: 1,
            }
        );

        // `oea_rej_w0` is rejected by `window_cutoffs[(0, SV)] = k_map2`: it MUST NOT evict
        // `oea_live_w1` in window 1 and MUST NOT leave a dead `oea_seen` entry in window 0!
        assert_eq!(
            col.observe_read(
                BorrowedSvRead {
                    qname: &qn_oea_rej,
                    flags: 0x0045,
                    pos: Pos1(130),
                    mapq: 0,
                    mate_mapq: Some(60),
                    cigar: &[],
                    seq: seq_116,
                    qual: QualSlice::Phred33(qual_116),
                    sa_present: false,
                    inter_chrom_mate: false,
                    nm: None,
                    color: SampleColor::Tumor,
                    platform: None,
                },
                None
            ),
            ObserveOutcome::EvictedByReservoir {
                stratum: ReadStratum::SvCandidate,
            }
        );
        let w1 = col
            .window(1)
            .expect("rejected OEA in window 0 must not destroy live OEA in window 1");
        assert_eq!(w1.sv_count(), 1);
        assert_eq!(w1.ordered_reads()[0].qname_hash(), hash_qname(&qn_oea_live));

        // Re-observing the rejected OEA read in window 0 must NOT report `DuplicateOea` (no dead dedup entry).
        assert_eq!(
            col.observe_read(
                BorrowedSvRead {
                    qname: &qn_oea_rej,
                    flags: 0x0045,
                    pos: Pos1(130),
                    mapq: 0,
                    mate_mapq: Some(60),
                    cigar: &[],
                    seq: seq_116,
                    qual: QualSlice::Phred33(qual_116),
                    sa_present: false,
                    inter_chrom_mate: false,
                    nm: None,
                    color: SampleColor::Tumor,
                    platform: None,
                },
                None
            ),
            ObserveOutcome::EvictedByReservoir {
                stratum: ReadStratum::SvCandidate,
            }
        );

        // Case 2 (same-window unfittable OEA): an oversized-for-budget OEA read (`900 bp` -> `1,952 B > 800 B`)
        // in window 1 with `key < k_oea_live` MUST NOT evict `oea_live_w1` or insert a dead entry!
        let big_seq_900: Vec<u8> = FLT3_EX14_15_SEQ.iter().copied().cycle().take(900).collect();
        let big_qual_900: Vec<u8> = qual_116.iter().copied().cycle().take(900).collect();
        let (qn_big_oea, k_big_oea) = pick_key_after(
            "oea_unfit_w1",
            0x0045,
            Pos1(1_200),
            &[],
            &big_seq_900,
            &big_qual_900,
            None,
            false,
        );
        assert!(k_big_oea < k_oea_live);
        assert_eq!(
            col.observe_read(
                BorrowedSvRead {
                    qname: &qn_big_oea,
                    flags: 0x0045,
                    pos: Pos1(1_200),
                    mapq: 0,
                    mate_mapq: Some(60),
                    cigar: &[],
                    seq: &big_seq_900,
                    qual: QualSlice::Phred33(&big_qual_900),
                    sa_present: false,
                    inter_chrom_mate: false,
                    nm: None,
                    color: SampleColor::Tumor,
                    platform: None,
                },
                None
            ),
            ObserveOutcome::EvictedByReservoir {
                stratum: ReadStratum::SvCandidate,
            }
        );
        assert_eq!(col.window(1).unwrap().sv_count(), 1);
        assert_eq!(
            col.window(1).unwrap().ordered_reads()[0].qname_hash(),
            hash_qname(&qn_oea_live)
        );
        assert_eq!(col.oea_dedup_bytes(), OEA_DEDUP_ENTRY_BYTES);

        // Case 3: When 2 higher-priority mapped SV reads in window 1 legitimately evict
        // `oea_live_w1`, its OEA dedup entry is also deleted (`oea_dedup_bytes() == 0`).
        let (qn_w1_m0, k_w1_m0) = pick_key_after(
            "w1_m0",
            83,
            Pos1(1_100),
            &cigar_116,
            seq_116,
            qual_116,
            None,
            false,
        );
        let (qn_w1_m1, k_w1_m1) = pick_key_after(
            "w1_m1",
            83,
            Pos1(1_110),
            &cigar_116,
            seq_116,
            qual_116,
            Some(k_w1_m0),
            false,
        );
        assert!(k_w1_m0 < k_w1_m1 && k_w1_m1 < k_oea_live);
        // Raise tile budget so window 1's 2-read budget (not tile budget) evicts `oea_live_w1`:
        col.tile_sv_budget = 10_000;
        for (qn, pos) in [(&qn_w1_m0, Pos1(1_100)), (&qn_w1_m1, Pos1(1_110))] {
            let _ = col.observe_read(
                BorrowedSvRead {
                    qname: qn,
                    flags: 83,
                    pos,
                    mapq: 60,
                    mate_mapq: Some(60),
                    cigar: &cigar_116,
                    seq: seq_116,
                    qual: QualSlice::Phred33(qual_116),
                    sa_present: true,
                    inter_chrom_mate: false,
                    nm: Some(0),
                    color: SampleColor::Tumor,
                    platform: None,
                },
                None,
            );
        }
        assert_eq!(col.oea_dedup_bytes(), 0);
        assert!(col
            .window(1)
            .unwrap()
            .sv_reads()
            .all(|r| !r.is_placed_oea()));
    }

    /// Real-data provenance:
    /// Verbatim `C08-D3 SRR15006484` `57 bp` *FLT3*-ITD junction reads (`m0_itd_calr.json`).
    ///
    /// Regression for Wave D2 Finding #1(b):
    /// Exact `win_sv_budget = 800, tile_sv_budget = 10_000, max_oea_dedup_entries = 1` equal-size
    /// (`384 B`) 4-read stream `[OEA_hi(w=1, k=10), OEA_lo(w=0, k=15), Mapped_0(w=0, k=20),
    /// Mapped_1(w=0, k=25)]` must produce byte-for-byte identical retained read sets and stats
    /// across BOTH arrival orders and all `4! = 24` permutations (plus same-window OEA replacement).
    #[test]
    fn wave_d3_oea_cross_window_and_same_window_equal_size_permutation_invariance() {
        let base_cfg = CollectorConfig {
            window_size_bp: 1_024,
            window_halo_bp: 0,
            max_window_bytes: 1_067, // win_sv_budget = 800 B (2 x 384 B reads)
            max_tile_bytes: 14_000,
            sv_budget_percent: 75,
            allow_placed_oea: true,
            ..CollectorConfig::default()
        };
        let seq_116 = &SRR15006484_MUT[0].seq[..116];
        let qual_116 = &SRR15006484_MUT[0].qual[..116];
        let cigar_116 = [(76, CigarKind::Match), (40, CigarKind::SoftClip)];
        assert_eq!(CollectedSvRead::estimated_bytes_for(116, 116), 384);

        let pick_after = |tag: &str,
                          flags: u16,
                          pos: Pos1,
                          after: Option<ReservoirKey>|
         -> (Vec<u8>, ReservoirKey) {
            let mut best: Option<(Vec<u8>, ReservoirKey)> = None;
            for i in 0..128usize {
                let qn = format!("SRR15006484.d3_{tag}_{i}").into_bytes();
                let is_oea = (flags & 0x0004) != 0;
                let br = BorrowedSvRead {
                    qname: &qn,
                    flags,
                    pos,
                    mapq: if is_oea { 0 } else { 60 },
                    mate_mapq: Some(60),
                    cigar: if is_oea { &[] } else { &cigar_116 },
                    seq: seq_116,
                    qual: QualSlice::Phred33(qual_116),
                    sa_present: !is_oea,
                    inter_chrom_mate: false,
                    nm: if is_oea { None } else { Some(0) },
                    color: SampleColor::Tumor,
                    platform: None,
                };
                let k = ReservoirKey::compute(base_cfg.reservoir_seed, &br);
                if after.is_some_and(|lo| k <= lo) {
                    continue;
                }
                if best.as_ref().is_none_or(|(_, bk)| k < *bk) {
                    best = Some((qn, k));
                }
            }
            best.unwrap()
        };

        let (qn_oea_hi, k_oea_hi) = pick_after("oea_hi_w1", 0x0045, Pos1(1_200), None);
        let (qn_oea_lo, k_oea_lo) = pick_after("oea_lo_w0", 0x0045, Pos1(200), Some(k_oea_hi));
        let (qn_map_0, k_map_0) = pick_after("map_0_w0", 83, Pos1(210), Some(k_oea_lo));
        let (qn_map_1, k_map_1) = pick_after("map_1_w0", 83, Pos1(220), Some(k_map_0));
        assert!(k_oea_hi < k_oea_lo && k_oea_lo < k_map_0 && k_map_0 < k_map_1);

        let inputs: [(Vec<u8>, u16, Pos1); 4] = [
            (qn_oea_hi, 0x0045, Pos1(1_200)),
            (qn_oea_lo, 0x0045, Pos1(200)),
            (qn_map_0, 83, Pos1(210)),
            (qn_map_1, 83, Pos1(220)),
        ];

        let run_order = |order: &[usize; 4]| -> (Vec<(u32, Vec<CollectedSvRead>)>, CollectorStats) {
            let mut col = LocalSvCollector::new("chr13", Pos1(1), Pos1(2_048), base_cfg).unwrap();
            col.win_sv_budget = 800;
            col.tile_sv_budget = 10_000;
            col.max_oea_dedup_entries = 1;

            for &idx in order {
                let (ref qn, flags, pos) = inputs[idx];
                let is_oea = (flags & 0x0004) != 0;
                let _ = col.observe_read(
                    BorrowedSvRead {
                        qname: qn,
                        flags,
                        pos,
                        mapq: if is_oea { 0 } else { 60 },
                        mate_mapq: Some(60),
                        cigar: if is_oea { &[] } else { &cigar_116 },
                        seq: seq_116,
                        qual: QualSlice::Phred33(qual_116),
                        sa_present: !is_oea,
                        inter_chrom_mate: false,
                        nm: if is_oea { None } else { Some(0) },
                        color: SampleColor::Tumor,
                        platform: None,
                    },
                    None,
                );
            }
            let snap = col
                .windows()
                .iter()
                .map(|(&w, win)| (w, win.ordered_reads().into_iter().cloned().collect()))
                .collect();
            (snap, *col.stats())
        };

        // Check the two adversarial orders from Wave D2 Finding #1(b) first:
        let (ret_a, st_a) = run_order(&[0, 1, 2, 3]);
        let (ret_b, st_b) = run_order(&[1, 2, 3, 0]);
        assert_eq!(ret_a, ret_b, "Order [OEA_hi, OEA_lo, Mapped_0, Mapped_1] vs [OEA_lo, Mapped_0, Mapped_1, OEA_hi] diverged");
        assert_eq!(st_a, st_b);

        // Exhaustively check all 24 (`4!`) permutations:
        for a in 0..4usize {
            for b in 0..4usize {
                if b == a {
                    continue;
                }
                for c in 0..4usize {
                    if c == a || c == b {
                        continue;
                    }
                    let d = 6 - a - b - c;
                    let (ret_p, st_p) = run_order(&[a, b, c, d]);
                    assert_eq!(ret_p, ret_a, "permutation [{a},{b},{c},{d}] diverged");
                    assert_eq!(
                        st_p, st_a,
                        "stats for permutation [{a},{b},{c},{d}] diverged"
                    );
                }
            }
        }

        // Part 2 (same-window OEA replacement `[OEA_hi(w=0), OEA_lo(w=0), Mapped_mid(w=0)]`):
        // When `[OEA_lo, Mapped_mid]` fills `win_sv_budget = 800 B` (`768 B`) and `OEA_hi` arrives
        // third with `max_oea_dedup_entries = 1`, `OEA_hi` must evict `OEA_lo` without evicting
        // `Mapped_mid`, matching `[OEA_hi, OEA_lo, Mapped_mid]` across all `3! = 6` permutations.
        let (qn_sw_oea_hi, k_sw_oea_hi) = pick_after("sw_oea_hi", 0x0045, Pos1(300), None);
        let (qn_sw_oea_lo, k_sw_oea_lo) =
            pick_after("sw_oea_lo", 0x0045, Pos1(310), Some(k_sw_oea_hi));
        let (qn_sw_map_mid, k_sw_map_mid) =
            pick_after("sw_map_mid", 83, Pos1(320), Some(k_sw_oea_lo));
        assert!(k_sw_oea_hi < k_sw_oea_lo && k_sw_oea_lo < k_sw_map_mid);
        let sw_inputs: [(Vec<u8>, u16, Pos1); 3] = [
            (qn_sw_oea_hi, 0x0045, Pos1(300)),
            (qn_sw_oea_lo, 0x0045, Pos1(310)),
            (qn_sw_map_mid, 83, Pos1(320)),
        ];
        let run_sw = |ord: &[usize; 3]| -> (Vec<CollectedSvRead>, CollectorStats) {
            let mut c = LocalSvCollector::new("chr13", Pos1(1), Pos1(1_024), base_cfg).unwrap();
            c.win_sv_budget = 800;
            c.tile_sv_budget = 10_000;
            c.max_oea_dedup_entries = 1;
            for &i in ord {
                let (ref qn, flags, pos) = sw_inputs[i];
                let is_oea = (flags & 0x0004) != 0;
                let _ = c.observe_read(
                    BorrowedSvRead {
                        qname: qn,
                        flags,
                        pos,
                        mapq: if is_oea { 0 } else { 60 },
                        mate_mapq: Some(60),
                        cigar: if is_oea { &[] } else { &cigar_116 },
                        seq: seq_116,
                        qual: QualSlice::Phred33(qual_116),
                        sa_present: !is_oea,
                        inter_chrom_mate: false,
                        nm: if is_oea { None } else { Some(0) },
                        color: SampleColor::Tumor,
                        platform: None,
                    },
                    None,
                );
            }
            (
                c.window(0)
                    .unwrap()
                    .ordered_reads()
                    .into_iter()
                    .cloned()
                    .collect(),
                *c.stats(),
            )
        };
        let (sw_base, sw_st_base) = run_sw(&[0, 1, 2]);
        assert_eq!(sw_base.len(), 2);
        for perm in [[0, 2, 1], [1, 0, 2], [1, 2, 0], [2, 0, 1], [2, 1, 0]] {
            let (sw_p, sw_st_p) = run_sw(&perm);
            assert_eq!(sw_p, sw_base, "same-window OEA perm {perm:?} diverged");
            assert_eq!(sw_st_p, sw_st_base);
        }
    }

    /// Real-data provenance:
    /// Verbatim `C08-D3 SRR15006484` `57 bp` *FLT3*-ITD and `GRCh38` `FLT3_EX14_15_SEQ`
    /// (`m0_itd_calr.json`).
    ///
    /// Locks down Wave D1 #5(a) / Wave D2 Finding #2 coordinate-sorted multi-window mixed-length
    /// behavior (`win_sv_budget = 500`, `tile_sv_budget = 800`, `R_0_hi(w=0, 360 B)`,
    /// `R_0_med(w=0, 480 B)`, `R_1(w=1, 360 B)` with `k(R_0_hi) < k(R_0_med) < k(R_1)`),
    /// confirming strict `used_win <= 500` and `used_tile <= 800` enforcement.
    #[test]
    fn wave_d3_multi_window_mixed_length_coordinate_sorted_determinism_and_two_level_caps() {
        let cfg = CollectorConfig {
            window_size_bp: 1_024,
            window_halo_bp: 0,
            max_window_bytes: 1_000, // win_sv_budget = 500 B
            max_tile_bytes: 1_600 + 2 * 2 * WINDOW_CUTOFF_ENTRY_BYTES, // tile_sv_budget = 800 B (+ 256 B cutoff_budget)
            sv_budget_percent: 50,
            allow_placed_oea: false,
            ..CollectorConfig::default()
        };

        let seq_104 = &SRR15006484_MUT[0].seq[..104];
        let qual_104 = &SRR15006484_MUT[0].qual[..104];
        let cigar_104 = [(74, CigarKind::Match), (30, CigarKind::SoftClip)];
        assert_eq!(CollectedSvRead::estimated_bytes_for(104, 104), 360);

        let seq_164 = &FLT3_EX14_15_SEQ[..164];
        let qual_164: Vec<u8> = SRR15006484_MUT[0]
            .qual
            .iter()
            .copied()
            .cycle()
            .take(164)
            .collect();
        let cigar_164 = [(134, CigarKind::Match), (30, CigarKind::SoftClip)];
        assert_eq!(CollectedSvRead::estimated_bytes_for(164, 164), 480);

        let pick = |tag: &str,
                    pos: Pos1,
                    cigar: &[(u32, CigarKind)],
                    seq: &[u8],
                    qual: &[u8],
                    after: Option<ReservoirKey>|
         -> (Vec<u8>, ReservoirKey) {
            let mut best: Option<(Vec<u8>, ReservoirKey)> = None;
            for i in 0..128usize {
                let qn = format!("SRR15006484.mw_mix_{tag}_{i}").into_bytes();
                let br = BorrowedSvRead {
                    qname: &qn,
                    flags: 83,
                    pos,
                    mapq: 60,
                    mate_mapq: None,
                    cigar,
                    seq,
                    qual: QualSlice::Phred33(qual),
                    sa_present: true,
                    inter_chrom_mate: false,
                    nm: Some(0),
                    color: SampleColor::Tumor,
                    platform: None,
                };
                let k = ReservoirKey::compute(cfg.reservoir_seed, &br);
                if after.is_some_and(|lo| k <= lo) {
                    continue;
                }
                if best.as_ref().is_none_or(|(_, bk)| k < *bk) {
                    best = Some((qn, k));
                }
            }
            best.unwrap()
        };

        let (qn_0_hi, k_0_hi) = pick("r0_hi", Pos1(100), &cigar_104, seq_104, qual_104, None);
        let (qn_0_med, k_0_med) = pick(
            "r0_med",
            Pos1(120),
            &cigar_164,
            seq_164,
            &qual_164,
            Some(k_0_hi),
        );
        let (qn_1, k_1) = pick(
            "r1",
            Pos1(1_124),
            &cigar_104,
            seq_104,
            qual_104,
            Some(k_0_med),
        );
        assert!(k_0_hi < k_0_med && k_0_med < k_1);

        // Coordinate-sorted stream (`Pos1(100) < Pos1(120) < Pos1(1_124)`) deterministically
        // retains `{R_0_hi, R_1}` (`720 B <= 800 B`, `360 B <= 500 B` per window).
        let run_coord_sorted = || -> LocalSvCollector {
            let mut col = LocalSvCollector::new("chr13", Pos1(1), Pos1(2_048), cfg).unwrap();
            assert_eq!(col.win_sv_budget, 500);
            assert_eq!(col.tile_sv_budget, 800);
            for (qn, pos, cigar, seq, qual) in [
                (&qn_0_hi, Pos1(100), &cigar_104[..], seq_104, qual_104),
                (&qn_0_med, Pos1(120), &cigar_164[..], seq_164, &qual_164[..]),
                (&qn_1, Pos1(1_124), &cigar_104[..], seq_104, qual_104),
            ] {
                let _ = col.observe_read(
                    BorrowedSvRead {
                        qname: qn,
                        flags: 83,
                        pos,
                        mapq: 60,
                        mate_mapq: None,
                        cigar,
                        seq,
                        qual: QualSlice::Phred33(qual),
                        sa_present: true,
                        inter_chrom_mate: false,
                        nm: Some(0),
                        color: SampleColor::Tumor,
                        platform: None,
                    },
                    None,
                );
                for win in col.windows().values() {
                    assert!(win.sv_bytes() <= 500);
                }
                assert!(col.tile_sv.used_bytes <= 800);
                assert!(col.used_tile_bytes() <= cfg.max_tile_bytes);
            }
            col
        };

        let c1 = run_coord_sorted();
        let c2 = run_coord_sorted();
        assert_eq!(
            c1.window(0).unwrap().ordered_reads(),
            c2.window(0).unwrap().ordered_reads()
        );
        assert_eq!(
            c1.window(1).unwrap().ordered_reads(),
            c2.window(1).unwrap().ordered_reads()
        );
        assert_eq!(c1.window(0).unwrap().sv_count(), 1);
        assert_eq!(c1.window(1).unwrap().sv_count(), 1);
        assert_eq!(c1.window_cutoff_bytes(), WINDOW_CUTOFF_ENTRY_BYTES);
        assert_eq!(c1.used_tile_bytes(), 720 + WINDOW_CUTOFF_ENTRY_BYTES);
        assert_eq!(c1.stats(), c2.stats());
    }

    /// Real-data provenance:
    /// Verbatim `GRCh38` `FLT3_EX14_15_SEQ` and `C08-D3 SRR15006484` `57 bp` *FLT3*-ITD
    /// (`m0_itd_calr.json`).
    ///
    /// Regression for Wave D2 Finding #3:
    /// Contiguous `4,000 bp` reads at valid `window_size_bp = 64` (`halo = 32`, spanning `64`
    /// windows) and `window_size_bp = 512` (`halo = 256`, spanning `10` windows) must populate
    /// EVERY overlapped window without truncation at the former `MAX_SPAN_WINDOWS = 8` cap.
    #[test]
    fn wave_d3_contiguous_4000bp_read_spans_all_windows_at_ws64_and_ws512() {
        let seq_4000: Vec<u8> = FLT3_EX14_15_SEQ
            .iter()
            .chain(SRR15006484_MUT[0].seq.iter())
            .copied()
            .cycle()
            .take(4_000)
            .collect();
        let qual_4000: Vec<u8> = SRR15006484_MUT[0]
            .qual
            .iter()
            .copied()
            .cycle()
            .take(4_000)
            .collect();
        let cigar_4000 = [(3_960, CigarKind::Match), (40, CigarKind::SoftClip)];

        // 1. `window_size_bp = 64, window_halo_bp = 32`:
        // Alignment `Pos1(40)..=Pos1(3_999)` -> halo-expanded `8..=4_031` -> windows `0..=62` (`63` windows).
        let mut col_64 = LocalSvCollector::new(
            "chr13",
            Pos1(1),
            Pos1(4_096),
            CollectorConfig {
                window_size_bp: 64,
                window_halo_bp: 32,
                max_window_bytes: MAX_WINDOW_BYTES,
                max_tile_bytes: MAX_TILE_BYTES,
                ..CollectorConfig::default()
            },
        )
        .unwrap();
        assert_eq!(
            col_64.observe_read(
                BorrowedSvRead {
                    qname: b"SRR15006484.ws64_4000bp",
                    flags: 0,
                    pos: Pos1(40),
                    mapq: 60,
                    mate_mapq: None,
                    cigar: &cigar_4000,
                    seq: &seq_4000,
                    qual: QualSlice::Phred33(&qual_4000),
                    sa_present: true,
                    inter_chrom_mate: false,
                    nm: Some(0),
                    color: SampleColor::Tumor,
                    platform: None,
                },
                None
            ),
            ObserveOutcome::Accepted {
                stratum: ReadStratum::SvCandidate,
                windows_inserted: 63,
            }
        );
        assert_eq!(col_64.windows().len(), 63);
        for w_idx in 0..=62u32 {
            assert!(
                col_64.window(w_idx).is_some(),
                "ws=64 dropped window {w_idx}"
            );
        }

        // 2. `window_size_bp = 512, window_halo_bp = 256`:
        // Alignment `Pos1(400)..=Pos1(4_359)` -> halo-expanded `144..=4_615` -> windows `0..=9` (`10` windows).
        let mut col_512 = LocalSvCollector::new(
            "chr13",
            Pos1(1),
            Pos1(8_192),
            CollectorConfig {
                window_size_bp: 512,
                window_halo_bp: 256,
                max_window_bytes: MAX_WINDOW_BYTES,
                max_tile_bytes: MAX_TILE_BYTES,
                ..CollectorConfig::default()
            },
        )
        .unwrap();
        assert_eq!(
            col_512.observe_read(
                BorrowedSvRead {
                    qname: b"SRR15006484.ws512_4000bp",
                    flags: 0,
                    pos: Pos1(400),
                    mapq: 60,
                    mate_mapq: None,
                    cigar: &cigar_4000,
                    seq: &seq_4000,
                    qual: QualSlice::Phred33(&qual_4000),
                    sa_present: true,
                    inter_chrom_mate: false,
                    nm: Some(0),
                    color: SampleColor::Tumor,
                    platform: None,
                },
                None
            ),
            ObserveOutcome::Accepted {
                stratum: ReadStratum::SvCandidate,
                windows_inserted: 10,
            }
        );
        assert_eq!(col_512.windows().len(), 10);
        for w_idx in 0..=9u32 {
            assert!(
                col_512.window(w_idx).is_some(),
                "ws=512 dropped window {w_idx}"
            );
        }
    }

    /// Real-data provenance:
    /// Exercises [`LocalSvCollector::new`] logical window-count validation against
    /// [`MAX_LOGICAL_WINDOWS`] (`16,384` windows) on `chr13` coordinates.
    #[test]
    fn copilot_5059734561_rejects_logical_windows_above_max_logical_windows() {
        assert_eq!(MAX_LOGICAL_WINDOWS, 16_384);

        // Exact boundary (`num_windows == MAX_LOGICAL_WINDOWS`) succeeds with default 16 MiB budget
        // (`cutoff_budget = 16_384 * 2 * 64 = 2 MiB < 16 MiB`).
        let max_span_end = Pos1(MAX_LOGICAL_WINDOWS * DEFAULT_WINDOW_SIZE_BP);
        let at_limit = LocalSvCollector::with_defaults("chr13", Pos1(1), max_span_end)
            .expect("exact MAX_LOGICAL_WINDOWS must succeed");
        assert_eq!(at_limit.num_windows(), MAX_LOGICAL_WINDOWS);
        assert_eq!(at_limit.window_cutoff_bytes(), 0);
        assert_eq!(at_limit.used_tile_bytes(), 0);

        // One window past `MAX_LOGICAL_WINDOWS` at default `window_size_bp = 1,024` fails with `Parse`.
        let over_default =
            LocalSvCollector::with_defaults("chr13", Pos1(1), Pos1(max_span_end.0 + 1));
        assert!(
            matches!(
                over_default,
                Err(VardictError::Parse(ref msg)) if msg.contains("MAX_LOGICAL_WINDOWS")
            ),
            "expected VardictError::Parse naming MAX_LOGICAL_WINDOWS, got {over_default:?}"
        );

        // Also rejected at minimum `window_size_bp = 64` when `num_windows == MAX_LOGICAL_WINDOWS + 1`.
        let over_ws64 = LocalSvCollector::new(
            "chr13",
            Pos1(1),
            Pos1(MAX_LOGICAL_WINDOWS * MIN_WINDOW_SIZE_BP + 1),
            CollectorConfig {
                window_size_bp: MIN_WINDOW_SIZE_BP,
                window_halo_bp: 0,
                ..CollectorConfig::default()
            },
        );
        assert!(
            matches!(
                over_ws64,
                Err(VardictError::Parse(ref msg)) if msg.contains("MAX_LOGICAL_WINDOWS")
            ),
            "expected VardictError::Parse for ws=64 over MAX_LOGICAL_WINDOWS, got {over_ws64:?}"
        );
    }

    /// Real-data provenance:
    /// Exercises [`LocalSvCollector::new`] persistent cutoff metadata budget reservation
    /// (`cutoff_budget = 2 * num_windows * WINDOW_CUTOFF_ENTRY_BYTES < rem_tile_cap`).
    #[test]
    fn copilot_5059734561_rejects_cutoff_budget_exhausting_remaining_tile_cap() {
        // Exact exhaustion: `4` windows -> `cutoff_budget = 4 * 2 * 64 = 512 B == rem_tile_cap`.
        let exact_err = LocalSvCollector::new(
            "chr13",
            Pos1(1),
            Pos1(4 * DEFAULT_WINDOW_SIZE_BP),
            CollectorConfig {
                max_window_bytes: 512,
                max_tile_bytes: 512,
                allow_placed_oea: false,
                ..CollectorConfig::default()
            },
        );
        assert!(
            matches!(
                exact_err,
                Err(VardictError::Parse(ref msg))
                    if msg.contains("num_windows")
                        && msg.contains("cutoff_budget")
                        && msg.contains("rem_tile_cap")
            ),
            "expected VardictError::Parse naming num_windows/cutoff_budget/rem_tile_cap, got {exact_err:?}"
        );

        // With `allow_placed_oea = true`, `max_tile_bytes = 1_024` reserves `32 B` for OEA dedup
        // (`rem_tile_cap = 992 B`), so `8` windows (`cutoff_budget = 1_024 B >= 992 B`) MUST fail,
        // while `1` window (`cutoff_budget = 128 B < 992 B`) MUST succeed.
        let oea_cfg_1024 = CollectorConfig {
            allow_placed_oea: true,
            max_window_bytes: 512,
            max_tile_bytes: 1_024,
            ..CollectorConfig::default()
        };
        let oea_over = LocalSvCollector::new(
            "chr13",
            Pos1(1),
            Pos1(8 * DEFAULT_WINDOW_SIZE_BP),
            oea_cfg_1024,
        );
        assert!(
            matches!(
                oea_over,
                Err(VardictError::Parse(ref msg))
                    if msg.contains("num_windows")
                        && msg.contains("cutoff_budget")
                        && msg.contains("rem_tile_cap")
            ),
            "expected VardictError::Parse when cutoff_budget exceeds OEA-adjusted rem_tile_cap, got {oea_over:?}"
        );
        let oea_ok_1w =
            LocalSvCollector::new("chr13", Pos1(1), Pos1(DEFAULT_WINDOW_SIZE_BP), oea_cfg_1024)
                .expect("1-window collector with max_tile_bytes = 1,024 must succeed");
        let (oea_budget, _) = oea_cfg_1024.oea_dedup_budget_and_entries();
        let cutoff_budget_1w = 2 * WINDOW_CUTOFF_ENTRY_BYTES;
        assert!(
            oea_ok_1w.tile_sv_budget + oea_ok_1w.tile_wt_budget + oea_budget + cutoff_budget_1w
                <= oea_cfg_1024.max_tile_bytes
        );

        // `max_tile_bytes = 1,023` with `allow_placed_oea = true` must still fail with `Parse`.
        let oea_1023 = LocalSvCollector::new(
            "chr13",
            Pos1(1),
            Pos1(DEFAULT_WINDOW_SIZE_BP),
            CollectorConfig {
                allow_placed_oea: true,
                max_window_bytes: 512,
                max_tile_bytes: 1_023,
                ..CollectorConfig::default()
            },
        );
        assert!(matches!(oea_1023, Err(VardictError::Parse(_))));

        // Single byte above `cutoff_budget` (`513 B > 512 B` for 4 windows) succeeds cleanly.
        let just_above = LocalSvCollector::new(
            "chr13",
            Pos1(1),
            Pos1(4 * DEFAULT_WINDOW_SIZE_BP),
            CollectorConfig {
                max_window_bytes: 512,
                max_tile_bytes: 513,
                allow_placed_oea: false,
                ..CollectorConfig::default()
            },
        )
        .expect("cutoff_budget < rem_tile_cap by 1 byte must succeed");
        assert_eq!(just_above.tile_sv_budget + just_above.tile_wt_budget, 1);
    }

    /// Real-data provenance:
    /// Verbatim `C08-D3 SRR15006484` `57 bp` *FLT3*-ITD (`SRR15006484_MUT[0]`, `120 bp`) and
    /// `SRR15006418` wildtype (`FLT3_WT[4]`, `101 bp`) reads (`m0_itd_calr.json`).
    ///
    /// Regression for PR #237 Copilot comment `5059734561`:
    /// Emptied windows (`windows.remove`) retain their deterministic `window_cutoffs`, those
    /// persistent cutoffs are accounted in [`LocalSvCollector::window_cutoff_bytes`] and
    /// [`LocalSvCollector::used_tile_bytes`], `used_tile_bytes() <= config.max_tile_bytes` holds
    /// unconditionally at every step, and uniform-size multi-window permutation determinism is
    /// preserved without deleting cutoffs.
    #[test]
    fn copilot_5059734561_emptied_window_cutoffs_accounted_in_used_tile_bytes_under_cap() {
        const NUM_WINS: u32 = 8;
        let cutoff_budget = (NUM_WINS as usize) * 2 * WINDOW_CUTOFF_ENTRY_BYTES; // 1,024 B
                                                                                 // `tile_read_cap = 2,000 B` -> `tile_sv_budget = 1,200 B` (3 x 392 B SV reads across 8 windows),
                                                                                 // `tile_wt_budget = 800 B` (2 x 354 B WT reads across 8 windows);
                                                                                 // `win_sv_budget = 600 B` (1 x 392 B SV read/win), `win_wt_budget = 400 B` (1 x 354 B WT read/win).
        let cfg = CollectorConfig {
            window_size_bp: DEFAULT_WINDOW_SIZE_BP,
            window_halo_bp: 0,
            max_window_bytes: 1_000,
            max_tile_bytes: 2_000 + cutoff_budget,
            sv_budget_percent: 60,
            allow_placed_oea: false,
            ..CollectorConfig::default()
        };

        let sv_tmpl = &SRR15006484_MUT[0];
        let wt_tmpl = &FLT3_WT[4];
        assert_eq!(
            CollectedSvRead::estimated_bytes_for(sv_tmpl.seq.len(), sv_tmpl.qual.len()),
            392
        );
        assert_eq!(
            CollectedSvRead::estimated_bytes_for(wt_tmpl.seq.len(), wt_tmpl.qual.len()),
            354
        );

        #[derive(Clone)]
        struct AttackRead {
            qname: Vec<u8>,
            pos: Pos1,
            is_sv: bool,
            key: ReservoirKey,
        }

        // Build 3 SV + 3 WT reads per window (`8` windows) and sort windows by descending best key
        // so successively higher-priority reads in later windows repeatedly empty earlier windows
        // AFTER each earlier window has established persistent `window_cutoffs` for both strata.
        let mut per_win: Vec<(ReservoirKey, Vec<AttackRead>)> =
            Vec::with_capacity(NUM_WINS as usize);
        for w_idx in 0..NUM_WINS {
            let pos = Pos1(w_idx * DEFAULT_WINDOW_SIZE_BP + 100);
            let mut win_reads = Vec::with_capacity(6);
            let mut best_sv: Option<ReservoirKey> = None;
            for j in 0..3usize {
                let qn_sv = format!("{}_c5059_sv_w{w_idx}_{j}", sv_tmpl.qname).into_bytes();
                let br_sv = BorrowedSvRead {
                    qname: &qn_sv,
                    flags: sv_tmpl.flags,
                    pos,
                    mapq: 60,
                    mate_mapq: None,
                    cigar: sv_tmpl.cigar,
                    seq: sv_tmpl.seq,
                    qual: QualSlice::Phred33(sv_tmpl.qual),
                    sa_present: true,
                    inter_chrom_mate: false,
                    nm: Some(0),
                    color: SampleColor::Tumor,
                    platform: None,
                };
                let k_sv = ReservoirKey::compute(cfg.reservoir_seed, &br_sv);
                best_sv = Some(best_sv.map_or(k_sv, |cur| cur.min(k_sv)));
                win_reads.push(AttackRead {
                    qname: qn_sv,
                    pos,
                    is_sv: true,
                    key: k_sv,
                });

                let qn_wt = format!("{}_c5059_wt_w{w_idx}_{j}", wt_tmpl.qname).into_bytes();
                let br_wt = BorrowedSvRead {
                    qname: &qn_wt,
                    flags: wt_tmpl.flags,
                    pos,
                    mapq: 60,
                    mate_mapq: None,
                    cigar: wt_tmpl.cigar,
                    seq: wt_tmpl.seq,
                    qual: QualSlice::Phred33(wt_tmpl.qual),
                    sa_present: false,
                    inter_chrom_mate: false,
                    nm: Some(0),
                    color: SampleColor::Tumor,
                    platform: None,
                };
                let k_wt = ReservoirKey::compute(cfg.reservoir_seed, &br_wt);
                win_reads.push(AttackRead {
                    qname: qn_wt,
                    pos,
                    is_sv: false,
                    key: k_wt,
                });
            }
            // Within each window, present reads worst-to-best so each window overflows its local
            // budget and populates `window_cutoffs` before later windows wipe it.
            win_reads.sort_by_key(|r| std::cmp::Reverse(r.key));
            per_win.push((best_sv.unwrap(), win_reads));
        }
        // Present worst windows first and highest-priority windows last.
        per_win.sort_by_key(|w| std::cmp::Reverse(w.0));
        let stream: Vec<AttackRead> = per_win.into_iter().flat_map(|(_, v)| v).collect();

        let run_stream = |items: &[AttackRead]| -> LocalSvCollector {
            let mut col = LocalSvCollector::new(
                "chr13",
                Pos1(1),
                Pos1(NUM_WINS * DEFAULT_WINDOW_SIZE_BP),
                cfg,
            )
            .unwrap();
            for item in items {
                let (flags, cigar, seq, qual, sa_present) = if item.is_sv {
                    (
                        sv_tmpl.flags,
                        sv_tmpl.cigar,
                        sv_tmpl.seq,
                        sv_tmpl.qual,
                        true,
                    )
                } else {
                    (
                        wt_tmpl.flags,
                        wt_tmpl.cigar,
                        wt_tmpl.seq,
                        wt_tmpl.qual,
                        false,
                    )
                };
                let _ = col.observe_read(
                    BorrowedSvRead {
                        qname: &item.qname,
                        flags,
                        pos: item.pos,
                        mapq: 60,
                        mate_mapq: None,
                        cigar,
                        seq,
                        qual: QualSlice::Phred33(qual),
                        sa_present,
                        inter_chrom_mate: false,
                        nm: Some(0),
                        color: SampleColor::Tumor,
                        platform: None,
                    },
                    None,
                );
                assert!(
                    col.used_tile_bytes() <= cfg.max_tile_bytes,
                    "used_tile_bytes ({}) exceeded max_tile_bytes ({})",
                    col.used_tile_bytes(),
                    cfg.max_tile_bytes
                );
                assert!(col.window_cutoff_bytes() <= cutoff_budget);
                assert_eq!(
                    col.used_tile_bytes(),
                    col.tile_sv.used_bytes + col.tile_wt.used_bytes + col.window_cutoff_bytes()
                );
            }
            col
        };

        let col_fwd = run_stream(&stream);
        let rev_stream: Vec<AttackRead> = stream.iter().rev().cloned().collect();
        let col_rev = run_stream(&rev_stream);

        // Multiple windows were completely emptied (`windows.remove`) yet retain persistent cutoffs.
        let emptied_with_cutoffs = (0..NUM_WINS)
            .filter(|w| {
                col_fwd.window(*w).is_none()
                    && (col_fwd
                        .window_cutoffs
                        .contains_key(&(*w, ReadStratum::SvCandidate))
                        || col_fwd
                            .window_cutoffs
                            .contains_key(&(*w, ReadStratum::Wildtype)))
            })
            .count();
        assert!(
            emptied_with_cutoffs >= 3,
            "expected >= 3 emptied windows with persisted cutoffs, got {emptied_with_cutoffs}"
        );
        assert_eq!(
            col_fwd.window_cutoff_bytes(),
            col_fwd.window_cutoffs.len() * WINDOW_CUTOFF_ENTRY_BYTES
        );
        assert!(col_fwd.window_cutoff_bytes() >= emptied_with_cutoffs * WINDOW_CUTOFF_ENTRY_BYTES);
        assert!(
            col_fwd.used_tile_bytes() > col_fwd.tile_sv.used_bytes + col_fwd.tile_wt.used_bytes
        );
        assert!(col_fwd.used_tile_bytes() <= cfg.max_tile_bytes);

        // Retained reads remain 100% arrival-order invariant across forward vs reverse streams.
        let snap = |c: &LocalSvCollector| -> Vec<(u32, Vec<CollectedSvRead>)> {
            c.windows()
                .iter()
                .map(|(&w, win)| (w, win.ordered_reads().into_iter().cloned().collect()))
                .collect()
        };
        assert_eq!(snap(&col_fwd), snap(&col_rev));
    }

    /// Real-data provenance:
    /// Verbatim `C08-D3 SRR15006484` `57 bp` *FLT3*-ITD (`SRR15006484_MUT`) and `SRR15006418`
    /// wildtype (`FLT3_WT`) reads (`m0_itd_calr.json`). Verifies per-window, per-color
    /// `SvWindow::sv_seen` and `SvWindow::sv_retained_count` across reservoir eviction, clean
    /// non-evicting sibling windows, wildtype exclusion, and duplicate placed-OEA deduplication.
    #[test]
    fn wave_d2_per_window_per_color_sv_seen_and_retained_across_eviction() {
        let mut_r = &SRR15006484_MUT[0];
        let wt_r = &FLT3_WT[4];
        let read_b = CollectedSvRead::estimated_bytes_for(mut_r.seq.len(), mut_r.qual.len());
        // Allow at most 2 SV reads in `win_sv_budget` (`75%` of `1,100 = 825 B` -> `2 * 392 = 784 B`).
        let cfg = CollectorConfig {
            window_size_bp: 1_024,
            window_halo_bp: 64,
            max_window_bytes: 1_100,
            max_tile_bytes: 16_384,
            sv_budget_percent: 75,
            allow_placed_oea: true,
            ..CollectorConfig::default()
        };
        assert!(2 * read_b <= 825 && 3 * read_b > 825);

        let mut col = LocalSvCollector::new("chr13", Pos1(1), Pos1(3_072), cfg).unwrap();

        // Window 0 (`200`): 5 Tumor SV reads + 3 Normal SV reads + 1 WT read + 1 duplicate OEA.
        for idx in 0..5u32 {
            let qn = format!("w0_tumor_sv_{idx}");
            let _ = col.observe_read(
                BorrowedSvRead {
                    qname: qn.as_bytes(),
                    flags: mut_r.flags,
                    pos: Pos1(200 + idx),
                    mapq: mut_r.mapq,
                    mate_mapq: Some(60),
                    cigar: mut_r.cigar,
                    seq: mut_r.seq,
                    qual: QualSlice::Phred33(mut_r.qual),
                    sa_present: true,
                    inter_chrom_mate: false,
                    nm: Some(0),
                    color: SampleColor::Tumor,
                    platform: None,
                },
                None,
            );
        }
        for idx in 0..3u32 {
            let qn = format!("w0_normal_sv_{idx}");
            let _ = col.observe_read(
                BorrowedSvRead {
                    qname: qn.as_bytes(),
                    flags: mut_r.flags,
                    pos: Pos1(220 + idx),
                    mapq: mut_r.mapq,
                    mate_mapq: Some(60),
                    cigar: mut_r.cigar,
                    seq: mut_r.seq,
                    qual: QualSlice::Phred33(mut_r.qual),
                    sa_present: true,
                    inter_chrom_mate: false,
                    nm: Some(0),
                    color: SampleColor::Normal,
                    platform: None,
                },
                None,
            );
        }
        // Wildtype read in Window 0 must NOT increment `sv_seen`.
        let _ = col.observe_read(
            BorrowedSvRead {
                qname: b"w0_wt_0",
                flags: wt_r.flags,
                pos: Pos1(250),
                mapq: wt_r.mapq,
                mate_mapq: Some(60),
                cigar: wt_r.cigar,
                seq: wt_r.seq,
                qual: QualSlice::Phred33(wt_r.qual),
                sa_present: false,
                inter_chrom_mate: false,
                nm: Some(0),
                color: SampleColor::Tumor,
                platform: None,
            },
            None,
        );

        // Window 2 (`2,400`, disjoint from Window 0): 1 Tumor placed-OEA read observed twice
        // (second is `DuplicateOea`) + 1 Normal mapped SV read -> zero eviction in Window 2!
        for _ in 0..2 {
            let _ = col.observe_read(
                BorrowedSvRead {
                    qname: b"w2_oea_dup",
                    flags: 0x0045,
                    pos: Pos1(2_400),
                    mapq: 0,
                    mate_mapq: Some(60),
                    cigar: &[],
                    seq: mut_r.seq,
                    qual: QualSlice::Phred33(mut_r.qual),
                    sa_present: false,
                    inter_chrom_mate: false,
                    nm: None,
                    color: SampleColor::Tumor,
                    platform: None,
                },
                None,
            );
        }
        let _ = col.observe_read(
            BorrowedSvRead {
                qname: b"w2_normal_sv",
                flags: mut_r.flags,
                pos: Pos1(2_420),
                mapq: mut_r.mapq,
                mate_mapq: Some(60),
                cigar: mut_r.cigar,
                seq: mut_r.seq,
                qual: QualSlice::Phred33(mut_r.qual),
                sa_present: true,
                inter_chrom_mate: false,
                nm: Some(0),
                color: SampleColor::Normal,
                platform: None,
            },
            None,
        );

        let w0 = col.window(0).expect("window 0");
        assert_eq!(w0.sv_seen(SampleColor::Tumor), 5);
        assert_eq!(w0.sv_seen(SampleColor::Normal), 3);
        assert_eq!(
            w0.sv_retained_count(SampleColor::Tumor) + w0.sv_retained_count(SampleColor::Normal),
            w0.sv_count()
        );
        assert_eq!(w0.sv_count(), 2);
        assert!(w0.sv_seen(SampleColor::Tumor) > w0.sv_retained_count(SampleColor::Tumor) as u64);

        let w2 = col.window(2).expect("window 2");
        assert_eq!(w2.sv_seen(SampleColor::Tumor), 1);
        assert_eq!(w2.sv_retained_count(SampleColor::Tumor), 1);
        assert_eq!(w2.sv_seen(SampleColor::Normal), 1);
        assert_eq!(w2.sv_retained_count(SampleColor::Normal), 1);
    }

    /// Real-data provenance: verbatim `C08-D3 SRR15006503` `30 bp` *FLT3*-ITD `3S98M` forward
    /// exact-junction reads (`SRR15006503.2302201`, `.3224812`), `22S76M` `>=6S` discovery reads
    /// (`SRR15006503.381797`), and `101M` wildtype reads (`SRR15006532.683026`).
    ///
    /// Verifies `C08-A2` short-clip recount-only reservoir tiering & `window_wt_downsampled`:
    /// 1. `CollectedSvRead::estimated_bytes_for(116, 116) == 384` (zero struct size bloat);
    /// 2. With `recount_min_clip_bp = 3` (`< min_clip_bp = 6`), `3S98M` reads survive massive
    ///    `Wildtype` downsampling (`window_wt_downsampled(0) == true`), populate exact
    ///    `lead_soft_clip_bp() == 3`, `is_short_clip_recount_only() == true`, and do NOT
    ///    increment `discovery_sv_count()`;
    /// 3. Under `SV` reservoir byte pressure, standard `>= 6 bp` `SvCandidate` reads strictly
    ///    outrank `is_short_clip_recount_only` reads (`0` discovery reads evicted by `3..5S`).
    #[test]
    fn c08_a2_short_clip_recount_tier_survives_wt_flood_without_evicting_discovery_sv_reads() {
        assert_eq!(CollectedSvRead::estimated_bytes_for(116, 116), 384);

        const SEQ_3S98M: &[u8] = b"CCCGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTACCATCTGTAGCTGGCTT";
        const QUAL_3S98M: &[u8] = b"AAAAA//EEEEEEAEEEAEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEAEEEEEEEEA<AEEAEEEEEAEEEAEEEEEEEAEEEEEEEEE";
        const CIG_3S98M: &[(u32, CigarKind)] = &[(3, CigarKind::SoftClip), (98, CigarKind::Match)];

        const SEQ_22S76M: &[u8] = b"CATTTGAGATCATATTCATCCCGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCAC";
        const QUAL_22S76M: &[u8] = b"AAAAAEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEE";
        const CIG_22S76M: &[(u32, CigarKind)] =
            &[(22, CigarKind::SoftClip), (76, CigarKind::Match)];

        const SEQ_WT101: &[u8] = b"AAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTACCATCTG";
        const QUAL_WT101: &[u8] = b"AEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEAEEEEEEEEEEAAAAA";
        const CIG_WT101: &[(u32, CigarKind)] = &[(101, CigarKind::Match)];

        // 1. Tight `max_window_bytes = 8_192` (`WT` budget `2_048 B` ~ 5 reads): flood with 80 WT
        //    reads so `window_wt_downsampled(0)` trips while both `3S98M` recount reads survive.
        let mut col = LocalSvCollector::new(
            "chr13",
            Pos1(28_033_853),
            Pos1(28_034_320),
            CollectorConfig {
                max_window_bytes: 8_192,
                max_tile_bytes: 16_384,
                sv_budget_percent: 75,
                min_clip_bp: DEFAULT_MIN_CLIP_BP,
                recount_min_clip_bp: DEFAULT_RECOUNT_MIN_CLIP_BP,
                ..CollectorConfig::default()
            },
        )
        .expect("collector init");
        assert!(!col.window_wt_downsampled(0));

        for qn in [
            b"SRR15006503.2302201".as_slice(),
            b"SRR15006503.3224812".as_slice(),
        ] {
            let out = col.observe_read(
                BorrowedSvRead {
                    qname: qn,
                    flags: 163,
                    pos: Pos1(28_034_103),
                    mapq: 60,
                    mate_mapq: Some(60),
                    cigar: CIG_3S98M,
                    seq: SEQ_3S98M,
                    qual: QualSlice::Phred33(QUAL_3S98M),
                    sa_present: false,
                    inter_chrom_mate: false,
                    nm: Some(0),
                    color: SampleColor::Tumor,
                    platform: None,
                },
                None,
            );
            assert!(matches!(
                out,
                ObserveOutcome::Accepted {
                    stratum: ReadStratum::SvCandidate,
                    ..
                }
            ));
        }
        for i in 0..80u32 {
            let qn = format!("SRR15006532.wt.{i}");
            let _ = col.observe_read(
                BorrowedSvRead {
                    qname: qn.as_bytes(),
                    flags: 147,
                    pos: Pos1(28_034_090),
                    mapq: 60,
                    mate_mapq: Some(60),
                    cigar: CIG_WT101,
                    seq: SEQ_WT101,
                    qual: QualSlice::Phred33(QUAL_WT101),
                    sa_present: false,
                    inter_chrom_mate: false,
                    nm: Some(0),
                    color: SampleColor::Tumor,
                    platform: None,
                },
                None,
            );
        }

        assert!(col.window_wt_downsampled(0));
        let w0 = col.window(0).expect("window 0");
        assert_eq!(
            w0.discovery_sv_count(),
            0,
            "3S98M recount-only reads must NOT count toward discovery_sv_count"
        );
        assert_eq!(
            w0.sv_count(),
            2,
            "both 3S98M reads must survive 80x WT eviction"
        );
        for r in w0.sv_reads() {
            assert!(r.is_short_clip_recount_only());
            assert_eq!(r.lead_soft_clip_bp(), 3);
            assert_eq!(r.trail_soft_clip_bp(), 0);
            assert!(!r.has_internal_indel_or_hard_clip());
        }

        // 2. Under tight `SV` reservoir cap (`win_sv_budget` fits exactly 8 reads), 8 genuine
        //    `22S76M` discovery reads — specifically selected from the TOP `6.25%` (`>= 0xF000...`)
        //    of raw 64-bit hashes that previously collided with `0xF000_0000_0000_0000` — MUST
        //    achieve **0% collision** against `3S98M` recount-only reads (`recount_tier 0 < 1`),
        //    evicting all recount-only reads while keeping `discovery_sv_evicted_or_skipped == 0`
        //    and `discovery_sv_seen == discovery_sv_retained_count == 8`.
        let sv22_b = CollectedSvRead::estimated_bytes_for(SEQ_22S76M.len(), QUAL_22S76M.len());
        let cap_win = ((sv22_b * 8 * 100) / 75) + 32;
        let mut tight_sv_col = LocalSvCollector::new(
            "chr13",
            Pos1(28_033_853),
            Pos1(28_034_320),
            CollectorConfig {
                max_window_bytes: cap_win,
                max_tile_bytes: cap_win * 2,
                sv_budget_percent: 75,
                min_clip_bp: DEFAULT_MIN_CLIP_BP,
                recount_min_clip_bp: DEFAULT_RECOUNT_MIN_CLIP_BP,
                ..CollectorConfig::default()
            },
        )
        .expect("tight sv collector");
        let mut min_recount_key: Option<ReservoirKey> = None;
        for i in 0..64u32 {
            let qn = format!("recount_3s_{i}");
            let br_rec = BorrowedSvRead {
                qname: qn.as_bytes(),
                flags: 163,
                pos: Pos1(28_034_103),
                mapq: 60,
                mate_mapq: Some(60),
                cigar: CIG_3S98M,
                seq: SEQ_3S98M,
                qual: QualSlice::Phred33(QUAL_3S98M),
                sa_present: false,
                inter_chrom_mate: false,
                nm: Some(0),
                color: SampleColor::Tumor,
                platform: None,
            };
            let rk = ReservoirKey::compute_tiered(DEFAULT_RESERVOIR_SEED, &br_rec, true);
            min_recount_key = Some(min_recount_key.map_or(rk, |cur| cur.min(rk)));
            let _ = tight_sv_col.observe_read(br_rec, None);
        }
        let best_recount_k = min_recount_key.expect("min recount key");
        let mut high_hash_inserted = 0usize;
        let mut probe_idx = 0u32;
        while high_hash_inserted < 8 {
            let qn = format!("SRR15006503.disc22s.{probe_idx}");
            probe_idx += 1;
            let br = BorrowedSvRead {
                qname: qn.as_bytes(),
                flags: 163,
                pos: Pos1(28_034_103),
                mapq: 60,
                mate_mapq: Some(60),
                cigar: CIG_22S76M,
                seq: SEQ_22S76M,
                qual: QualSlice::Phred33(QUAL_22S76M),
                sa_present: false,
                inter_chrom_mate: false,
                nm: Some(0),
                color: SampleColor::Tumor,
                platform: None,
            };
            let dk = ReservoirKey::compute_tiered(DEFAULT_RESERVOIR_SEED, &br, false);
            assert!(
                dk < best_recount_k,
                "every >=6S discovery key ({dk:?}) must strictly precede every 3..5S recount key ({best_recount_k:?})"
            );
            if dk.priority >= 0xF000_0000_0000_0000 {
                let out = tight_sv_col.observe_read(br, None);
                assert!(
                    matches!(
                        out,
                        ObserveOutcome::Accepted {
                            stratum: ReadStratum::SvCandidate,
                            ..
                        }
                    ),
                    "high-hash >=6S discovery read must never be rejected by 3..5S recount cutoff"
                );
                high_hash_inserted += 1;
            }
        }
        let tw0 = tight_sv_col.window(0).expect("tight window 0");
        assert_eq!(
            tw0.discovery_sv_count(),
            8,
            "all 8 high-hash >=6bp discovery SV reads must evict low-tier 3S98M recount-only reads"
        );
        assert_eq!(tw0.discovery_sv_seen(SampleColor::Tumor), 8);
        assert_eq!(tw0.discovery_sv_retained_count(SampleColor::Tumor), 8);
        assert_eq!(tw0.sv_seen(SampleColor::Tumor), 72);
        assert_eq!(tight_sv_col.stats().discovery_sv_seen, 8);
        assert_eq!(tight_sv_col.stats().recount_only_sv_seen, 64);
        assert_eq!(tight_sv_col.stats().discovery_sv_evicted_or_skipped, 0);
        assert_eq!(tight_sv_col.stats().recount_only_sv_evicted_or_skipped, 64);
        assert_eq!(tight_sv_col.stats().sv_evicted_or_skipped, 64);
        assert!(
            tight_sv_col.discovery_sv_evicted_example_loci().is_empty(),
            "recount-only churn must not report false discovery eviction loci"
        );
        let evicted_loci = tight_sv_col.sv_evicted_example_loci();
        assert_eq!(evicted_loci.len(), 1);
        assert!(evicted_loci.iter().next().unwrap().starts_with("chr13:"));
    }

    /// Real-data provenance:
    /// Uses verbatim `GRCh38` *FLT3* exon 14-15 prefix (`FLT3_EX14_15_SEQ`) to verify per-window
    /// WT byte-cap isolation across differing tile budgets and placed-OEA seam halo capture.
    #[test]
    fn pr4_per_window_wt_cap_and_oea_window_halo_isolation() {
        let base_cfg = CollectorConfig::default();
        assert!(CollectorConfig {
            max_window_wt_bytes: Some(0),
            ..base_cfg
        }
        .validate()
        .is_err());
        assert!(CollectorConfig {
            oea_window_halo_bp: Some(base_cfg.window_size_bp / 2 + 1),
            ..base_cfg
        }
        .validate()
        .is_err());

        // Per-window WT cap isolates WT retention across differing `max_tile_bytes` budgets.
        const SEQ_101: &[u8] = b"AAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTACCATCTG";
        const QUAL_101: &[u8] = b"AEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEAEEEEEEEEEEAAAAA";
        const CIG_101M: &[(u32, CigarKind)] = &[(101, CigarKind::Match)];

        let run_wt_tile = |max_tile_bytes: usize| -> usize {
            let mut col = LocalSvCollector::new(
                "chr1",
                Pos1(1),
                Pos1(4_096),
                CollectorConfig {
                    max_window_bytes: 65_536,
                    max_tile_bytes,
                    max_window_wt_bytes: Some(1_024),
                    oea_window_halo_bp: Some(512),
                    ..CollectorConfig::default()
                },
            )
            .expect("wt cap collector");
            // Seed window 0 with one SV-candidate read so it activates, then flood WT.
            let _ = col.observe_read(
                BorrowedSvRead {
                    qname: b"sv_seed",
                    flags: 99,
                    pos: Pos1(100),
                    mapq: 60,
                    mate_mapq: Some(60),
                    cigar: &[(20, CigarKind::SoftClip), (81, CigarKind::Match)],
                    seq: SEQ_101,
                    qual: QualSlice::Phred33(QUAL_101),
                    sa_present: false,
                    inter_chrom_mate: false,
                    nm: Some(0),
                    color: SampleColor::Tumor,
                    platform: None,
                },
                None,
            );
            for i in 0..30u32 {
                let qn = format!("wt_{i}");
                let _ = col.observe_read(
                    BorrowedSvRead {
                        qname: qn.as_bytes(),
                        flags: 99,
                        pos: Pos1(200 + i),
                        mapq: 60,
                        mate_mapq: Some(60),
                        cigar: CIG_101M,
                        seq: SEQ_101,
                        qual: QualSlice::Phred33(QUAL_101),
                        sa_present: false,
                        inter_chrom_mate: false,
                        nm: Some(0),
                        color: SampleColor::Tumor,
                        platform: None,
                    },
                    None,
                );
            }
            col.window(0).expect("win 0").wt_count()
        };
        let small_tile_wt = run_wt_tile(65_536);
        let large_tile_wt = run_wt_tile(1_048_576);
        assert_eq!(small_tile_wt, large_tile_wt);
        assert!(small_tile_wt > 0 && small_tile_wt < 10);

        // `oea_window_halo_bp = Some(512)` captures placed OEA reads 350 bp from window seam
        // into the adjacent window without widening mapped-read `window_halo_bp = 128`.
        let col = LocalSvCollector::new(
            "chr1",
            Pos1(1),
            Pos1(2_048),
            CollectorConfig {
                window_size_bp: 1_024,
                window_halo_bp: 128,
                oea_window_halo_bp: Some(512),
                ..CollectorConfig::default()
            },
        )
        .expect("halo collector");
        let (mapped_wins, mapped_len, _) =
            col.overlapping_windows_for_span_with_trunc(Pos1(650), Pos1(750), CIG_101M, false);
        assert_eq!(&mapped_wins[..mapped_len], &[0]);
        let (oea_wins, oea_len, _) =
            col.overlapping_windows_for_span_with_trunc(Pos1(650), Pos1(750), &[], true);
        assert_eq!(&oea_wins[..oea_len], &[0, 1]);
    }

    #[test]
    fn gap_b_reject_dup_controls_mapped_and_placed_oea() {
        const SEQ_101: &[u8] = b"AAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTACCATCTG";
        const QUAL_101: &[u8] = b"AEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEAEEEEEEEEEEAAAAA";
        const CIG_101M: &[(u32, CigarKind)] = &[(101, CigarKind::Match)];

        let run_pair = |reject_dup: bool| -> (ObserveOutcome, ObserveOutcome) {
            let mut col = LocalSvCollector::new(
                "chr1",
                Pos1(1),
                Pos1(2_048),
                CollectorConfig {
                    allow_placed_oea: true,
                    reject_dup,
                    ..CollectorConfig::default()
                },
            )
            .expect("collector");
            let mapped = col.observe_read(
                BorrowedSvRead {
                    qname: b"dup_mapped",
                    flags: 99 | 0x0400,
                    pos: Pos1(100),
                    mapq: 60,
                    mate_mapq: Some(60),
                    cigar: CIG_101M,
                    seq: SEQ_101,
                    qual: QualSlice::Phred33(QUAL_101),
                    sa_present: false,
                    inter_chrom_mate: false,
                    nm: Some(0),
                    color: SampleColor::Tumor,
                    platform: None,
                },
                None,
            );
            let oea = col.observe_read(
                BorrowedSvRead {
                    qname: b"dup_oea",
                    flags: 0x0001 | 0x0004 | 0x0040 | 0x0400,
                    pos: Pos1(100),
                    mapq: 0,
                    mate_mapq: Some(60),
                    cigar: &[],
                    seq: SEQ_101,
                    qual: QualSlice::Phred33(QUAL_101),
                    sa_present: false,
                    inter_chrom_mate: false,
                    nm: None,
                    color: SampleColor::Tumor,
                    platform: None,
                },
                None,
            );
            (mapped, oea)
        };

        let (m_rej, o_rej) = run_pair(true);
        assert_eq!(m_rej, ObserveOutcome::FilteredFlagsOrUnmapped);
        assert_eq!(o_rej, ObserveOutcome::FilteredFlagsOrUnmapped);
        let (m_keep, o_keep) = run_pair(false);
        assert_ne!(m_keep, ObserveOutcome::FilteredFlagsOrUnmapped);
        assert_ne!(o_keep, ObserveOutcome::FilteredFlagsOrUnmapped);
    }
}
