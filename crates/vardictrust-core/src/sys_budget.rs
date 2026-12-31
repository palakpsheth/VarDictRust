//! Host- and container-aware runtime I/O and cache budgets (`Issue #245`, `M11`).
//!
//! Reads effective available memory (the minimum of any finite Linux cgroup v2/v1 limit
//! and `/proc/meminfo`'s `MemAvailable`, falling back to `8 GiB` when unavailable) and
//! thread count to derive clamped, deterministic cache/spill/reader/batch budgets.
//!
//! All budgets are strictly performance/memory-residency knobs and **never** alter
//! variant-calling output (`Tiled == Untiled`, `Spill == Unspilled`, `-th 1 == -th N`).

use std::sync::OnceLock;

const MIB: u64 = 1024 * 1024;
const GIB: u64 = 1024 * MIB;

/// Fallback effective memory (`8 GiB`) when neither cgroup limits nor `/proc/meminfo` are readable.
pub const FALLBACK_AVAIL_MEMORY_BYTES: u64 = 8 * GIB;

/// Minimum/maximum bounds for the shared CRAM FASTA sequence cache (`128 MiB ..= 512 MiB`).
pub const FASTA_CACHE_MIN_BYTES: usize = 128 * 1024 * 1024;
pub const FASTA_CACHE_MAX_BYTES: usize = 512 * 1024 * 1024;

/// Minimum/maximum bounds for the decoded CRAM container cache (`64 MiB ..= 160 MiB`).
pub const CRAM_CACHE_MIN_BYTES: usize = 64 * 1024 * 1024;
pub const CRAM_CACHE_MAX_BYTES: usize = 160 * 1024 * 1024;

/// Minimum per-shard CRAM container cache budget (`16 MiB`, matching `bam.rs::MAX_CACHED_CRAM_CONTAINER_BYTES`)
/// so standard Illumina CRAM containers remain cacheable on high-core / low-RAM containers.
pub const CRAM_MIN_SHARD_BYTES: usize = 16 * 1024 * 1024;

/// Maximum per-thread cached FASTA readers (`2 ..= 8`, divided across `threads` from a
/// `64`-FD global ceiling so multi-FASTA runs never scale as `O(threads * host_cores)`).
pub const FASTA_READERS_GLOBAL_FD_BUDGET: usize = 64;
pub const FASTA_READERS_MIN_PER_THREAD: usize = 2;
pub const FASTA_READERS_MAX_PER_THREAD: usize = 8;

/// Minimum/maximum power-of-two shard counts for the decoded CRAM container cache (`4 ..= 64`).
pub const CRAM_CACHE_SHARDS_MIN: usize = 4;
pub const CRAM_CACHE_SHARDS_MAX: usize = 64;

/// Minimum/maximum bounds for the external VCF spill threshold (`8 MiB ..= 128 MiB`).
pub const VCF_SPILL_MIN_BYTES: usize = 8 * 1024 * 1024;
pub const VCF_SPILL_MAX_BYTES: usize = 128 * 1024 * 1024;

/// Minimum/maximum bounds for out-of-order runner backpressure bytes (`32 MiB ..= 256 MiB`).
pub const MAX_PENDING_MIN_BYTES: usize = 32 * 1024 * 1024;
pub const MAX_PENDING_MAX_BYTES: usize = 256 * 1024 * 1024;

/// Minimum/maximum bounds for the global two-pass SV breakpoint graph (`128 MiB ..= 512 MiB`).
pub const GLOBAL_SV_GRAPH_MIN_BYTES: usize = 128 * 1024 * 1024;
pub const GLOBAL_SV_GRAPH_MAX_BYTES: usize = 512 * 1024 * 1024;

/// Clamped, host-aware cache and I/O budgets computed from `(avail_bytes, threads)`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct SysBudget {
    pub avail_memory_bytes: u64,
    pub threads: usize,
    pub fasta_cache_bytes: usize,
    pub cram_cache_bytes: usize,
    pub cram_cache_shards: usize,
    pub cram_shard_max_bytes: usize,
    pub vcf_spill_bytes: usize,
    pub max_pending_bytes: usize,
    pub global_sv_graph_bytes: usize,
    pub fasta_readers: usize,
}

impl SysBudget {
    /// Derives deterministic, clamped budgets from an explicit `(avail_bytes, threads)` pair.
    #[must_use]
    pub fn from_available(avail_bytes: u64, threads: usize) -> Self {
        let eff_avail = if avail_bytes == 0 {
            FALLBACK_AVAIL_MEMORY_BYTES
        } else {
            avail_bytes
        };
        let eff_threads = threads.max(1);
        let to_usize_sat = |v: u64| usize::try_from(v).unwrap_or(usize::MAX);

        let fasta_cache_bytes =
            to_usize_sat(eff_avail / 32).clamp(FASTA_CACHE_MIN_BYTES, FASTA_CACHE_MAX_BYTES);
        let cram_cache_bytes =
            to_usize_sat(eff_avail / 64).clamp(CRAM_CACHE_MIN_BYTES, CRAM_CACHE_MAX_BYTES);
        let max_shards_for_mem = {
            let raw = (cram_cache_bytes / CRAM_MIN_SHARD_BYTES).max(1);
            1usize
                << (usize::BITS
                    .saturating_sub(1)
                    .saturating_sub(raw.leading_zeros()))
        };
        let min_shards = CRAM_CACHE_SHARDS_MIN.min(max_shards_for_mem);
        let max_shards = CRAM_CACHE_SHARDS_MAX
            .min(max_shards_for_mem)
            .max(min_shards);
        let cram_cache_shards = eff_threads
            .checked_next_power_of_two()
            .unwrap_or(max_shards)
            .clamp(min_shards, max_shards);
        let cram_shard_max_bytes = (cram_cache_bytes / cram_cache_shards).max(1);
        let vcf_spill_bytes =
            to_usize_sat(eff_avail / 64).clamp(VCF_SPILL_MIN_BYTES, VCF_SPILL_MAX_BYTES);
        let max_pending_bytes =
            to_usize_sat(eff_avail / 32).clamp(MAX_PENDING_MIN_BYTES, MAX_PENDING_MAX_BYTES);
        let global_sv_graph_bytes = to_usize_sat(eff_avail / 32)
            .clamp(GLOBAL_SV_GRAPH_MIN_BYTES, GLOBAL_SV_GRAPH_MAX_BYTES);
        let fasta_readers = (FASTA_READERS_GLOBAL_FD_BUDGET / eff_threads)
            .clamp(FASTA_READERS_MIN_PER_THREAD, FASTA_READERS_MAX_PER_THREAD);

        Self {
            avail_memory_bytes: eff_avail,
            threads: eff_threads,
            fasta_cache_bytes,
            cram_cache_bytes,
            cram_cache_shards,
            cram_shard_max_bytes,
            vcf_spill_bytes,
            max_pending_bytes,
            global_sv_graph_bytes,
            fasta_readers,
        }
    }

    /// Detects host/cgroup memory once per process and computes budgets for `threads`.
    #[must_use]
    pub fn detect(threads: usize) -> Self {
        Self::from_available(detected_available_memory_bytes(), threads)
    }

    /// Computes dynamic batch size `(total_regions / (8 * threads)).clamp(1, 8)`.
    #[must_use]
    pub fn max_batch_tiles(total_regions: usize, threads: usize) -> usize {
        let denom = threads.max(1).saturating_mul(8);
        (total_regions / denom).clamp(1, 8)
    }
}

/// Process-wide cached detected available memory (reads cgroup v2/v1 + `/proc/meminfo` once).
#[must_use]
pub fn detected_available_memory_bytes() -> u64 {
    static AVAIL_BYTES: OnceLock<u64> = OnceLock::new();
    *AVAIL_BYTES.get_or_init(probe_available_memory_bytes)
}

/// Default detected host thread count used when initializing process-wide shared caches
/// before a specific `Config` is passed.
#[must_use]
pub fn detected_host_threads() -> usize {
    std::thread::available_parallelism()
        .map(std::num::NonZeroUsize::get)
        .unwrap_or(4)
        .max(1)
}

/// Convenience helper for the process-wide default [`SysBudget`].
#[must_use]
pub fn default_budget() -> SysBudget {
    SysBudget::detect(detected_host_threads())
}

fn parse_cgroup_limit_bytes(raw: &str) -> Option<u64> {
    let trimmed = raw.trim();
    if trimmed.is_empty() || trimmed.eq_ignore_ascii_case("max") {
        return None;
    }
    let val = trimmed.parse::<u64>().ok()?;
    // Ignore sentinel "unlimited" values (~i64::MAX / page-rounded u64::MAX) emitted by cgroup v1.
    if val == 0 || val >= (1u64 << 60) {
        return None;
    }
    Some(val)
}

fn parse_meminfo_available_bytes(content: &str) -> Option<u64> {
    for line in content.lines() {
        if let Some(rest) = line.strip_prefix("MemAvailable:") {
            let kib_str = rest.split_whitespace().next()?;
            let kib = kib_str.parse::<u64>().ok()?;
            return (kib > 0).then(|| kib.saturating_mul(1024));
        }
    }
    None
}

fn compute_effective_available_memory(
    cg_v2_max: Option<&str>,
    cg_v2_cur: Option<&str>,
    cg_v1_limit: Option<&str>,
    meminfo: Option<&str>,
) -> u64 {
    let cg_v2_avail = cg_v2_max.and_then(parse_cgroup_limit_bytes).map(|max| {
        let cur = cg_v2_cur
            .and_then(|s| s.trim().parse::<u64>().ok())
            .unwrap_or(0);
        // Keep finite cgroup v2 ceilings active even under pressure (`cur >= max`):
        // returning `1` clamps budgets to safe minimums instead of falling back to host RAM.
        max.saturating_sub(cur).max(1)
    });
    let cg_v1_avail = cg_v1_limit.and_then(parse_cgroup_limit_bytes);
    let proc_avail = meminfo.and_then(parse_meminfo_available_bytes);

    let mut best: Option<u64> = None;
    for cand in [cg_v2_avail, cg_v1_avail, proc_avail].into_iter().flatten() {
        if cand > 0 {
            best = Some(best.map_or(cand, |b| b.min(cand)));
        }
    }
    best.unwrap_or(FALLBACK_AVAIL_MEMORY_BYTES)
}

fn probe_available_memory_bytes() -> u64 {
    #[cfg(target_os = "linux")]
    {
        let cg_v2_max = std::fs::read_to_string("/sys/fs/cgroup/memory.max").ok();
        let cg_v2_cur = std::fs::read_to_string("/sys/fs/cgroup/memory.current").ok();
        let cg_v1_limit =
            std::fs::read_to_string("/sys/fs/cgroup/memory/memory.limit_in_bytes").ok();
        let meminfo = std::fs::read_to_string("/proc/meminfo").ok();
        compute_effective_available_memory(
            cg_v2_max.as_deref(),
            cg_v2_cur.as_deref(),
            cg_v1_limit.as_deref(),
            meminfo.as_deref(),
        )
    }
    #[cfg(not(target_os = "linux"))]
    {
        FALLBACK_AVAIL_MEMORY_BYTES
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn budget_scaling_container_vs_hpc_and_thread_edges() {
        // 8 GiB, 16 vCPU container
        let c = SysBudget::from_available(8 * GIB, 16);
        assert_eq!(c.fasta_cache_bytes, 256 * 1024 * 1024);
        assert_eq!(c.cram_cache_bytes, 128 * 1024 * 1024);
        assert_eq!(c.cram_cache_shards, 8);
        assert_eq!(c.cram_shard_max_bytes, 16 * 1024 * 1024);
        assert_eq!(c.vcf_spill_bytes, 128 * 1024 * 1024);
        assert_eq!(c.max_pending_bytes, 256 * 1024 * 1024);
        assert_eq!(c.global_sv_graph_bytes, 256 * 1024 * 1024);
        assert_eq!(c.fasta_readers, 4);

        // High-vCPU / low-RAM containers keep shard budget >= 16 MiB (CRAM_MIN_SHARD_BYTES)
        let c2 = SysBudget::from_available(2 * GIB, 32);
        assert_eq!(c2.cram_cache_bytes, 64 * 1024 * 1024);
        assert_eq!(c2.cram_cache_shards, 4);
        assert_eq!(c2.cram_shard_max_bytes, 16 * 1024 * 1024);
        assert_eq!(c2.fasta_readers, 2);

        let c8 = SysBudget::from_available(8 * GIB, 64);
        assert_eq!(c8.cram_cache_bytes, 128 * 1024 * 1024);
        assert_eq!(c8.cram_cache_shards, 8);
        assert_eq!(c8.cram_shard_max_bytes, 16 * 1024 * 1024);
        assert_eq!(c8.fasta_readers, 2);

        // 256 GiB, 64 core HPC (bounded at origin/main 512 MiB FASTA + 160 MiB CRAM envelope)
        let h = SysBudget::from_available(256 * GIB, 64);
        assert_eq!(h.fasta_cache_bytes, FASTA_CACHE_MAX_BYTES);
        assert_eq!(h.cram_cache_bytes, CRAM_CACHE_MAX_BYTES);
        assert_eq!(h.cram_cache_shards, 8);
        assert_eq!(h.cram_shard_max_bytes, 20 * 1024 * 1024);
        assert_eq!(h.vcf_spill_bytes, VCF_SPILL_MAX_BYTES);
        assert_eq!(h.max_pending_bytes, MAX_PENDING_MAX_BYTES);
        assert_eq!(h.global_sv_graph_bytes, GLOBAL_SV_GRAPH_MAX_BYTES);
        assert_eq!(h.fasta_readers, 2);

        // Low-RAM (4 GiB) clamps global SV graph budget to 128 MiB; 16 GiB reaches 512 MiB
        let low4 = SysBudget::from_available(4 * GIB, 8);
        assert_eq!(low4.global_sv_graph_bytes, GLOBAL_SV_GRAPH_MIN_BYTES);
        let mid16 = SysBudget::from_available(16 * GIB, 8);
        assert_eq!(mid16.global_sv_graph_bytes, GLOBAL_SV_GRAPH_MAX_BYTES);

        // Tiny memory clamps to safe minimums (`64 MiB / 16 MiB = 4` shards)
        let tiny = SysBudget::from_available(64 * MIB, 0);
        assert_eq!(tiny.threads, 1);
        assert_eq!(tiny.fasta_cache_bytes, FASTA_CACHE_MIN_BYTES);
        assert_eq!(tiny.cram_cache_bytes, CRAM_CACHE_MIN_BYTES);
        assert_eq!(tiny.cram_cache_shards, 4);
        assert_eq!(tiny.cram_shard_max_bytes, 16 * 1024 * 1024);
        assert_eq!(tiny.vcf_spill_bytes, VCF_SPILL_MIN_BYTES);
        assert_eq!(tiny.max_pending_bytes, MAX_PENDING_MIN_BYTES);
        assert_eq!(tiny.global_sv_graph_bytes, GLOBAL_SV_GRAPH_MIN_BYTES);
        assert_eq!(tiny.fasta_readers, 8);

        // Huge thread count caps shards to 8 (160 MiB / 16 MiB) and per-thread readers to 2
        let many = SysBudget::from_available(64 * GIB, 128);
        assert_eq!(many.cram_cache_shards, 8);
        assert_eq!(many.cram_shard_max_bytes, 20 * 1024 * 1024);
        assert_eq!(many.fasta_readers, 2);

        // Dynamic batch tiles
        assert_eq!(SysBudget::max_batch_tiles(0, 8), 1);
        assert_eq!(SysBudget::max_batch_tiles(100, 0), 8);
        assert_eq!(SysBudget::max_batch_tiles(128, 4), 4);
        assert_eq!(SysBudget::max_batch_tiles(10_000, 4), 8);
    }

    #[test]
    fn parse_cgroup_and_meminfo_fallbacks() {
        // cgroup v2 "max" ignored -> uses MemAvailable
        let v = compute_effective_available_memory(
            Some("max\n"),
            Some("1000\n"),
            None,
            Some("MemTotal:       32000000 kB\nMemAvailable:   16777216 kB\n"),
        );
        assert_eq!(v, 16 * GIB);

        // cgroup v2 finite tighter than MemAvailable -> uses max - current
        let v2 = compute_effective_available_memory(
            Some("8589934592\n"), // 8 GiB
            Some("2147483648\n"), // 2 GiB
            None,
            Some("MemAvailable:   67108864 kB\n"), // 64 GiB
        );
        assert_eq!(v2, 6 * GIB);

        // cgroup v2 finite limit under pressure (current >= max) must clamp to 1, never fall back to host RAM
        let v2_full = compute_effective_available_memory(
            Some("4294967296\n"), // 4 GiB
            Some("4500000000\n"), // >= max (reclaimable page cache)
            None,
            Some("MemAvailable:   67108864 kB\n"), // 64 GiB host
        );
        assert_eq!(v2_full, 1);
        let pressured = SysBudget::from_available(v2_full, 8);
        assert_eq!(pressured.fasta_cache_bytes, FASTA_CACHE_MIN_BYTES);
        assert_eq!(pressured.cram_cache_bytes, CRAM_CACHE_MIN_BYTES);

        // cgroup v1 sentinel unlimited ignored
        let v1_unlim = compute_effective_available_memory(
            None,
            None,
            Some("9223372036854771712\n"),
            Some("MemAvailable:    4194304 kB\n"),
        );
        assert_eq!(v1_unlim, 4 * GIB);

        // Malformed / missing -> safe 8 GiB fallback
        let bad = compute_effective_available_memory(
            Some("bogus"),
            Some("nan"),
            Some("0"),
            Some("MemAvailable: notanumber kB\n"),
        );
        assert_eq!(bad, FALLBACK_AVAIL_MEMORY_BYTES);
    }
}
