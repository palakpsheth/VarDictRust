#!/usr/bin/env python3
"""
benchmarks/clinical-v2-study/scripts/plane0_conveyor.py

Pure Python 3 standard-library Plane-0 Cloud-First Ephemeral Transform Conveyor
for the VarDictRust pre-v2.0.0 clinical validation study.

Subcommands:
  start       Launch detached vardictrust-plane0-conveyor in system.slice
  run-worker  Execute sequential, checkpointed Plane-0 pre-bake under flock
  status      Inspect systemd unit state, worker telemetry, and disk headroom
  stop        Stop vardictrust-plane0-conveyor (and legacy vardictrust-a1-prestage)
  verify      Validate schema-v2 manifest invariants and staged artifacts
  sweep-tmp   Reclaim prestage/tmp + prestage/a1_fastq, prune orphan HPC1_*.crai,
              and rename C10-D3_HG005_mrna -> C17-D2_HG005_gm24631
"""

from __future__ import annotations

import argparse
import contextlib
import dataclasses
import datetime
import fcntl
import gzip
import hashlib
import io
import json
import math
import os
import pathlib
import re
import secrets
import shlex
import shutil
import signal
import socket
import subprocess
import sys
import threading
import time
import urllib.error
import urllib.parse
import urllib.request
import zipfile
from typing import Any, Callable, Literal, Mapping, Sequence

SCRIPT_PATH = pathlib.Path(__file__).resolve()
STUDY_DIR = SCRIPT_PATH.parent.parent
REPO_ROOT = STUDY_DIR.parent.parent
DEFAULT_MANIFEST = STUDY_DIR / "config" / "plane0_pods_manifest.json"
DEFAULT_CACHE_DIR = pathlib.Path("/mnt/media_backups/vardictrust-clinical-v2-study-cache")

UNIT_NAME = "vardictrust-plane0-conveyor"
LEGACY_UNIT_NAME = "vardictrust-a1-prestage"
USER_AGENT = "VarDictRust-Bench/1.0"

DEFAULT_MIN_FREE_GB = 300.0
DEFAULT_MIN_AVAIL_MEM_GB = 4.0
MAX_TMP_BYTES_PER_ITEM = 45 * (1024**3)
MAX_SUBPOD_ACTIVE_BYTES = 506 * (1024**3)

LARGE_SRA_CHUNK_THRESHOLD_BYTES = 20 * (1024**3)
LARGE_SRA_PAIRS_PER_CHUNK = 80_000_000


def _resolve_large_sra_chunk_threshold_bytes(env: Mapping[str, str] | None = None) -> int:
    """Resolve large SRA chunking threshold in bytes (env override VARDICTRUST_LARGE_SRA_CHUNK_BYTES)."""
    raw = (env or {}).get("VARDICTRUST_LARGE_SRA_CHUNK_BYTES")
    if raw is None:
        raw = os.environ.get("VARDICTRUST_LARGE_SRA_CHUNK_BYTES")
    if raw is not None and str(raw).strip():
        val = int(str(raw).strip())
        if val < 0:
            raise ValueError(f"VARDICTRUST_LARGE_SRA_CHUNK_BYTES must be >= 0, got {raw!r}")
        return val
    return int(LARGE_SRA_CHUNK_THRESHOLD_BYTES)


def _resolve_large_sra_pairs_per_chunk(env: Mapping[str, str] | None = None) -> int:
    """Resolve read-pair count per compressed FASTQ chunk (env override VARDICTRUST_LARGE_SRA_PAIRS_PER_CHUNK)."""
    raw = (env or {}).get("VARDICTRUST_LARGE_SRA_PAIRS_PER_CHUNK")
    if raw is None:
        raw = os.environ.get("VARDICTRUST_LARGE_SRA_PAIRS_PER_CHUNK")
    if raw is not None and str(raw).strip():
        val = int(str(raw).strip())
        if val < 1:
            raise ValueError(f"VARDICTRUST_LARGE_SRA_PAIRS_PER_CHUNK must be >= 1, got {raw!r}")
        return val
    return int(LARGE_SRA_PAIRS_PER_CHUNK)

DEFAULT_FGUMI_BIN = "/home/palak/miniconda3/envs/g4-tools/bin/fgumi"
MEDIA_BACKUPS_PREFIX = "/mnt/media_backups/"
NCBI_TRACES_REFSEQ_BASE = "https://sra-download.ncbi.nlm.nih.gov/traces/refseq"
_REFSEQ_ID_RE = re.compile(r"^[A-Za-z0-9_]+(?:\.\d+)?$")

VALID_PODS = frozenset(
    [f"P{i}" for i in range(11)]
    + [
        "P4a",
        "P4b",
        "P5a",
        "P5b",
        "P6a",
        "P6b",
        "P8a",
        "P8b",
        "P8c",
        "P10a",
        "P10b",
    ]
)


def pod_sort_key(pod_id: str) -> tuple[int, str]:
    """Return deterministic ordering key for coarse and lettered sub-pods (P0 < ... < P4a < P4b < ... < P10b)."""
    if pod_id == "PERMANENT":
        return (999, "z")
    m = re.match(r"^P(\d+)([a-z]?)$", pod_id)
    if not m:
        return (998, pod_id)
    return (int(m.group(1)), m.group(2))


VALID_RECIPES = frozenset(
    {
        "INPLACE_SYMLINK",
        "STATIC_DOWNLOAD",
        "DIRECT_CRAM",
        "HTTP_RANGE_EXOME_CRAM_M",
        "PER_CONTIG_HTTPS_CRAM",
        "BAM_REHEADER_COLLATE_BWA_CRAM",
        "SRA_STREAM_BWA_CRAM",
        "SRA_STREAM_MINIMAP2_SR_CRAM",
        "SRA_SAMDUMP_RX_CRAM",
        "SRA_HISAT2_CRAM",
        "SRA_MINIMAP2_SPLICE_CRAM",
        "SRA_FGUMI_DUPLEX_CRAM",
        "SRA_FGUMI_SIMPLEX_CRAM",
        "SRA_TECH_FGUMI_SIMPLEX_CRAM",
    }
)
VALID_POST_ACTIONS = frozenset(
    {
        "gunzip_faidx",
        "hisat2_build",
        "liftover_bed",
        "normalize_colo829_sv_truth",
        "append_is_decoys",
        "merge_exome_plus_drivers_bed",
    }
)
REQUIRED_REFERENCES = frozenset(
    {
        "GRCh38.d1.vd1",
        "GRCh38_GIABv3",
        "GRCh38.d1.vd1_plus_IS_decoys",
        "hs37d5",
    }
)


class AlreadyRunningError(RuntimeError):
    """Raised when another study worker holds study_compute.lock."""


class SingleInstanceLock:
    """Non-blocking exclusive flock guard."""

    def __init__(self, lock_path: pathlib.Path) -> None:
        self.lock_path = lock_path
        self._fd: int | None = None

    def __enter__(self) -> "SingleInstanceLock":
        self.lock_path.parent.mkdir(parents=True, exist_ok=True)
        fd = os.open(str(self.lock_path), os.O_CREAT | os.O_RDWR, 0o644)
        try:
            fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as exc:
            os.close(fd)
            raise AlreadyRunningError(f"Lock already held: {self.lock_path}") from exc
        os.ftruncate(fd, 0)
        os.write(fd, f"{os.getpid()}\n".encode("ascii"))
        os.fsync(fd)
        self._fd = fd
        return self

    def __exit__(self, exc_type: Any, exc: Any, tb: Any) -> None:
        if self._fd is not None:
            try:
                fcntl.flock(self._fd, fcntl.LOCK_UN)
            finally:
                os.close(self._fd)
                self._fd = None


def validate_media_backups_path(raw_path: pathlib.Path | str, label: str = "path") -> pathlib.Path:
    """Resolve path (following symlinks) and enforce strict /mnt/media_backups containment."""
    p = pathlib.Path(raw_path)
    resolved = p.resolve()
    resolved_str = str(resolved)
    if not resolved_str.startswith(MEDIA_BACKUPS_PREFIX):
        raise ValueError(
            f"{label} must reside strictly under /mnt/media_backups/, got {raw_path!r} -> {resolved_str!r}"
        )
    return resolved


def resolve_cache_paths(cache_dir: pathlib.Path | str) -> tuple[pathlib.Path, pathlib.Path]:
    """Accept either $CACHE or $CACHE/prestage and return (study_cache_root, prestage_dir)."""
    resolved = validate_media_backups_path(cache_dir, label="cache_dir")
    if resolved.name == "prestage":
        study_root = validate_media_backups_path(resolved.parent, label="study_cache_root")
        return study_root, resolved
    return resolved, resolved / "prestage"


class StudySandboxEnv:
    """
    Zero-spill execution sandbox confining HOME, TMPDIR, NCBI VDB, htslib REF_CACHE,
    XDG dirs, JVM options, conda package cache, and gsutil BOTO_CONFIG to /mnt/media_backups.
    """

    def __init__(
        self,
        cache_dir: pathlib.Path | str,
        base_env: Mapping[str, str] | None = None,
        materialize: bool = True,
    ) -> None:
        self.study_cache_root, self.prestage_dir = resolve_cache_paths(cache_dir)
        self.home_dir = self.study_cache_root / "sandbox_home"
        self.tmp_dir = self.study_cache_root / "tmp"
        self.prestage_tmp_dir = self.prestage_dir / "tmp"
        self.xdg_cache_home = self.study_cache_root / "xdg_cache"
        self.xdg_config_home = self.study_cache_root / "xdg_config"
        self.xdg_runtime_dir = self.study_cache_root / "xdg_runtime"
        self.conda_pkgs_dirs = self.study_cache_root / "conda-pkgs"
        self.ref_cache_dir = self.study_cache_root / "hts_ref_cache"
        self.gsutil_state_dir = self.study_cache_root / "gsutil_state"
        self.ncbi_settings_path = self.study_cache_root / "ncbi" / "user-settings.mkfg"
        self.ncbi_public_dir = self.study_cache_root / "ncbi" / "public"
        self.boto_config_path = self.study_cache_root / "boto" / "boto.cfg"
        self.rclone_config_path = self.xdg_config_home / "rclone" / "rclone.conf"

        for candidate in (
            self.home_dir,
            self.tmp_dir,
            self.prestage_tmp_dir,
            self.xdg_cache_home,
            self.xdg_config_home,
            self.xdg_runtime_dir,
            self.conda_pkgs_dirs,
            self.ref_cache_dir,
            self.gsutil_state_dir,
            self.ncbi_settings_path,
            self.ncbi_public_dir,
            self.boto_config_path,
            self.rclone_config_path,
        ):
            validate_media_backups_path(candidate, label=candidate.name)

        if materialize:
            self.materialize()

        src_env = dict(os.environ if base_env is None else base_env)
        prepend_bins = [
            str(self.study_cache_root / "conda-cli" / "bin"),
            str(self.study_cache_root / "conda-clair3" / "bin"),
            "/home/palak/miniconda3/envs/g4-tools/bin",
            "/home/palak/miniconda3/envs/truvari-env/bin",
            "/home/palak/google-cloud-sdk/bin",
        ]
        existing_path = [
            entry
            for entry in src_env.get("PATH", "/usr/local/bin:/usr/bin:/bin").split(os.pathsep)
            if entry and entry not in prepend_bins
        ]
        merged_path = os.pathsep.join(prepend_bins + existing_path)
        ref_pattern = f"{self.ref_cache_dir}/%2s/%2s/%s"
        java_opts = (
            f"-Xmx3500m -XX:MaxMetaspaceSize=384m -XX:+UseSerialGC "
            f"-Djava.io.tmpdir={self.tmp_dir}"
        )

        src_env.pop("VDB_CONFIG", None)
        src_env.update(
            {
                "PATH": merged_path,
                "HOME": str(self.home_dir),
                "TMPDIR": str(self.tmp_dir),
                "TMP": str(self.tmp_dir),
                "TEMP": str(self.tmp_dir),
                "FGUMI_TMP_DIRS": str(self.tmp_dir),
                "NCBI_SETTINGS": str(self.ncbi_settings_path),
                "REF_CACHE": ref_pattern,
                "REF_PATH": ref_pattern,
                "XDG_CACHE_HOME": str(self.xdg_cache_home),
                "XDG_CONFIG_HOME": str(self.xdg_config_home),
                "XDG_RUNTIME_DIR": str(self.xdg_runtime_dir),
                "JAVA_TOOL_OPTIONS": java_opts,
                "CONDA_PKGS_DIRS": str(self.conda_pkgs_dirs),
                "BOTO_CONFIG": str(self.boto_config_path),
                "RCLONE_CONFIG": str(self.rclone_config_path),
                "RCLONE_TEMP_DIR": str(self.tmp_dir),
            }
        )
        self.env: dict[str, str] = src_env

    def materialize(self) -> None:
        for d in (
            self.study_cache_root,
            self.prestage_dir,
            self.home_dir,
            self.tmp_dir,
            self.prestage_tmp_dir,
            self.xdg_cache_home,
            self.xdg_config_home,
            self.xdg_runtime_dir,
            self.conda_pkgs_dirs,
            self.ref_cache_dir,
            self.gsutil_state_dir,
            self.ncbi_settings_path.parent,
            self.ncbi_public_dir / "refseq",
            self.ncbi_public_dir / "sra",
            self.boto_config_path.parent,
        ):
            d.mkdir(parents=True, exist_ok=True)
        try:
            os.chmod(self.xdg_runtime_dir, 0o700)
        except OSError:
            pass

        ncbi_payload = (
            '/LIBS/GUID = "vardictrust-plane0-conveyor"\n'
            '/repository/remote/main/SDL.2/resolver-cgi = "https://locate.ncbi.nlm.nih.gov/sdl/2/retrieve"\n'
            f'/repository/user/main/public/root = "{self.ncbi_public_dir}"\n'
            '/repository/user/main/public/apps/refseq/volumes/refseq = "refseq"\n'
            '/repository/user/main/public/apps/sra/volumes/sraFlat = "sra"\n'
            '/tools/prefetch/download_to_cache = "false"\n'
        )
        self.ncbi_settings_path.write_text(ncbi_payload, encoding="utf-8")

        boto_payload = (
            "[GSUtil]\n"
            f"state_dir = {self.gsutil_state_dir}\n"
            "parallel_process_count = 1\n"
            "parallel_thread_count = 4\n"
        )
        self.boto_config_path.write_text(boto_payload, encoding="utf-8")

    def systemd_setenv_args(self) -> list[str]:
        exported_keys = (
            "PATH",
            "HOME",
            "TMPDIR",
            "TMP",
            "TEMP",
            "FGUMI_TMP_DIRS",
            "NCBI_SETTINGS",
            "REF_CACHE",
            "REF_PATH",
            "XDG_CACHE_HOME",
            "XDG_CONFIG_HOME",
            "XDG_RUNTIME_DIR",
            "JAVA_TOOL_OPTIONS",
            "CONDA_PKGS_DIRS",
            "BOTO_CONFIG",
            "RCLONE_CONFIG",
            "RCLONE_TEMP_DIR",
        )
        return [f"--setenv={k}={self.env[k]}" for k in exported_keys]


def read_mem_available_bytes() -> int:
    """Read MemAvailable from /proc/meminfo in bytes."""
    try:
        with open("/proc/meminfo", "r", encoding="ascii") as fh:
            for line in fh:
                if line.startswith("MemAvailable:"):
                    kb = int(line.split()[1])
                    return kb * 1024
    except OSError:
        pass
    return 8 * (1024**3)


def read_mem_total_gib() -> int:
    """Read MemTotal from /proc/meminfo rounded down to whole GiB (fallback 12)."""
    try:
        with open("/proc/meminfo", "r", encoding="ascii") as fh:
            for line in fh:
                if line.startswith("MemTotal:"):
                    kb = int(line.split()[1])
                    return max(4, kb // (1024 * 1024))
    except OSError:
        pass
    return 12


def evaluate_headroom(
    free_disk_bytes: int,
    avail_mem_bytes: int,
    est_dest_bytes: int = 0,
    est_tmp_bytes: int = 0,
    min_free_gb: float = DEFAULT_MIN_FREE_GB,
    min_avail_mem_gb: float = DEFAULT_MIN_AVAIL_MEM_GB,
) -> tuple[bool, str]:
    """Check whether starting an item preserves disk and RAM safety floors after est_dest + est_tmp."""
    reserved = max(0, int(est_dest_bytes)) + max(0, int(est_tmp_bytes))
    projected_free = int(free_disk_bytes) - reserved
    min_free_bytes = int(min_free_gb * (1024**3))
    if projected_free < min_free_bytes:
        return (
            False,
            (
                f"LOW_DISK_FREE: projected {projected_free / 1024**3:.2f} GiB < floor {min_free_gb:.1f} GiB "
                f"(free={free_disk_bytes / 1024**3:.2f} GiB, est_dest={est_dest_bytes}, est_tmp={est_tmp_bytes})"
            ),
        )
    min_mem_bytes = int(min_avail_mem_gb * (1024**3))
    if int(avail_mem_bytes) < min_mem_bytes:
        return (
            False,
            f"LOW_MEM_AVAIL: {avail_mem_bytes / 1024**3:.2f} GiB < floor {min_avail_mem_gb:.1f} GiB",
        )
    return True, "OK"


def check_statvfs_headroom(
    path: pathlib.Path | str,
    est_dest_bytes: int = 0,
    est_tmp_bytes: int = 0,
    min_free_gb: float = DEFAULT_MIN_FREE_GB,
    min_avail_mem_gb: float = DEFAULT_MIN_AVAIL_MEM_GB,
) -> tuple[bool, str]:
    """Query os.statvfs dynamically on /mnt/media_backups and subtract est_dest_bytes + est_tmp_bytes."""
    probe = validate_media_backups_path(path, label="statvfs_path")
    while not probe.exists() and probe != probe.parent:
        probe = probe.parent
    st = os.statvfs(str(probe))
    free_bytes = int(st.f_bavail) * int(st.f_frsize)
    avail_mem = read_mem_available_bytes()
    return evaluate_headroom(
        free_disk_bytes=free_bytes,
        avail_mem_bytes=avail_mem,
        est_dest_bytes=est_dest_bytes,
        est_tmp_bytes=est_tmp_bytes,
        min_free_gb=min_free_gb,
        min_avail_mem_gb=min_avail_mem_gb,
    )


def _parse_hhmm(hhmm: str) -> tuple[int, int]:
    hh_s, mm_s = hhmm.strip().split(":", 1)
    return int(hh_s), int(mm_s)


def compute_projected_blackout_sleep(
    now: datetime.datetime,
    est_duration_sec: float | int = 0,
    start_hhmm: str = "03:35",
    end_hhmm: str = "05:20",
) -> tuple[bool, int]:
    """
    Return (overlaps_blackout, sleep_seconds_until_blackout_end) if the projected
    interval [now, now + est_duration_sec] intersects the daily local [03:35, 05:20) window.
    """
    dur_s = max(0.0, float(est_duration_sec))
    t_end = now + datetime.timedelta(seconds=dur_s)
    sh, sm = _parse_hhmm(start_hhmm)
    eh, em = _parse_hhmm(end_hhmm)

    max_days = int(dur_s // 86400) + 2
    for day_offset in range(max_days + 1):
        d = (now + datetime.timedelta(days=day_offset)).date()
        win_start = datetime.datetime(d.year, d.month, d.day, sh, sm, 0, tzinfo=now.tzinfo)
        win_end = datetime.datetime(d.year, d.month, d.day, eh, em, 0, tzinfo=now.tzinfo)
        if win_end <= win_start:
            win_end += datetime.timedelta(days=1)
        if win_end <= now:
            continue
        # Check intersection between [now, max(now, t_end)] and [win_start, win_end)
        if win_start <= now < win_end:
            return True, max(1, int(math.ceil((win_end - now).total_seconds())))
        if now < win_start and t_end > win_start:
            return True, max(1, int(math.ceil((win_end - now).total_seconds())))
    return False, 0


def compute_blackout_sleep(
    now: datetime.datetime,
    start_hhmm: str = "03:35",
    end_hhmm: str = "05:20",
) -> tuple[bool, int]:
    """Point-in-time wrapper around compute_projected_blackout_sleep."""
    return compute_projected_blackout_sleep(now, 0, start_hhmm=start_hhmm, end_hhmm=end_hhmm)


# ---------------------------------------------------------------------------
# Pure-Stdlib Read-Only Media-Stack & DOMAIN_BACKUP QoS Governor
# ---------------------------------------------------------------------------

DEFAULT_MEDIA_QOS_STATE_PATHS: tuple[pathlib.Path, ...] = (
    pathlib.Path("/dev/shm/media_streaming_state.json"),
    pathlib.Path("/tmp/media_streaming_state.json"),
)
DEFAULT_MINIMAL_MODE_PATHS: tuple[pathlib.Path, ...] = (
    pathlib.Path("/dev/shm/media_stack_minimal_mode.flag"),
    pathlib.Path("/home/palak/Documents/.minimal_mode_state.json"),
)
DEFAULT_MEDIA_LOCK_DIR = pathlib.Path("/dev/shm/locks")
BACKUP_ENGINE_LOCK_NAME = "media_stack_backup_engine.lock"
NIGHTLY_MAINT_LOCK_NAME = "stack_nightly_maintenance.lock"
DEFAULT_PROC_LOCKS_PATH = pathlib.Path("/proc/locks")
MEDIA_QOS_MAX_STALE_SEC = 90.0
MEDIA_QOS_HYSTERESIS_SEC = 45.0
MEDIA_QOS_RPC_POLL_SEC = 5.0
GRACEFUL_RELOAD_FLAG_NAME = "plane0_graceful_reload.flag"

QoSTier = Literal[
    "minimal_sprint",
    "normal_idle",
    "interactive_tv_or_lan",
    "tier1_single_remote",
    "tier2_multi_remote",
    "tier3_livetv_or_4k",
    "paused_bus_or_backup",
]

_QOS_TIER_SEVERITY: dict[str, int] = {
    "minimal_sprint": 0,
    "normal_idle": 1,
    "interactive_tv_or_lan": 2,
    "tier1_single_remote": 3,
    "tier2_multi_remote": 4,
    "tier3_livetv_or_4k": 5,
    "paused_bus_or_backup": 6,
}


@dataclasses.dataclass(frozen=True)
class MediaQoSSnapshot:
    """18-field read-only snapshot of live media-stack & DOMAIN_BACKUP QoS telemetry."""

    state_fresh: bool
    state_age_sec: float | None
    minimal_mode_active: bool
    is_video_streaming: bool
    audio_only_abs_excluded: bool
    remote_video_count: int
    local_video_count: int
    livetv_count: int
    high_bitrate_4k_count: int
    video_transcode_count: int
    teamviewer_active: bool
    load_1min: float
    load_shed_applied: bool
    domain_backup_saturated: bool
    domain_backup_util_pct: float
    domain_backup_total_mb_s: float
    backup_or_maintenance_lock_active: bool
    in_maintenance_blackout: bool


@dataclasses.dataclass(frozen=True)
class StudyNetworkQoSBudget:
    """Solved 7-tier network, concurrency, and heavy-I/O pacing budget for all study workers."""

    tier: QoSTier
    download_mb_s: int
    upload_kib_s: int
    rclone_bwlimit: str
    max_connections: int
    rclone_transfers: int
    rclone_checkers: int
    rclone_tpslimit: float
    samtools_threads: int
    defer_heavy_io: bool
    reason: str


def _is_pid_alive(pid: int) -> bool:
    if pid <= 0:
        return False
    try:
        os.kill(pid, 0)
        return True
    except PermissionError:
        return True
    except OSError:
        return False


def _probe_readonly_locks_active(
    lock_dir: pathlib.Path | str = DEFAULT_MEDIA_LOCK_DIR,
    lock_names: Sequence[str] = (BACKUP_ENGINE_LOCK_NAME, NIGHTLY_MAINT_LOCK_NAME),
    proc_locks_path: pathlib.Path | str = DEFAULT_PROC_LOCKS_PATH,
    pid_alive_fn: Callable[[int], bool] | None = None,
) -> bool:
    """
    Detect active kernel flock/fcntl locks strictly read-only via os.stat() inode matching
    against /proc/locks + PID liveness. Never opens lock files for write or creates files.
    """
    base_dir = pathlib.Path(lock_dir)
    target_inodes: set[tuple[int, int, int]] = set()
    for name in lock_names:
        cand = base_dir / name
        try:
            st = os.stat(cand)
        except OSError:
            continue
        target_inodes.add((os.major(st.st_dev), os.minor(st.st_dev), int(st.st_ino)))

    if not target_inodes:
        return False

    check_alive = pid_alive_fn or _is_pid_alive
    try:
        with open(proc_locks_path, "r", encoding="ascii", errors="replace") as fh:
            for raw in fh:
                parts = raw.split()
                if len(parts) < 6 or parts[1] == "->":
                    continue
                dev_ino_parts = parts[5].split(":")
                if len(dev_ino_parts) != 3:
                    continue
                try:
                    maj = int(dev_ino_parts[0], 16)
                    minor = int(dev_ino_parts[1], 16)
                    ino = int(dev_ino_parts[2], 10)
                except ValueError:
                    continue
                if (maj, minor, ino) not in target_inodes:
                    continue
                try:
                    lock_pid = int(parts[4])
                except ValueError:
                    continue
                if lock_pid == -1 or check_alive(lock_pid):
                    return True
    except OSError:
        return False
    return False


def _probe_minimal_mode_active(
    minimal_mode_paths: Sequence[pathlib.Path | str] = DEFAULT_MINIMAL_MODE_PATHS,
) -> bool:
    """Read-only probe of media-stack minimal mode flag and persistent JSON fallback."""
    for raw_path in minimal_mode_paths:
        p = pathlib.Path(raw_path)
        try:
            if not p.is_file():
                continue
            raw_txt = p.read_text(encoding="utf-8", errors="replace").strip()
        except OSError:
            continue
        if not raw_txt:
            continue
        try:
            parsed = json.loads(raw_txt)
        except ValueError:
            if raw_txt.lower() not in ("0", "false", "off", "inactive", "no"):
                return True
            continue
        if isinstance(parsed, dict):
            if "active" in parsed:
                if bool(parsed["active"]):
                    return True
                continue
            if "exited_at" not in parsed and bool(parsed.get("entered_at")):
                return True
            continue
        elif isinstance(parsed, bool):
            if parsed:
                return True
        elif isinstance(parsed, str):
            if parsed.strip().lower() not in ("", "0", "false", "off", "inactive", "no"):
                return True
        elif parsed:
            return True
    return False


def _read_first_json_dict(paths: Sequence[pathlib.Path | str]) -> dict[str, Any] | None:
    for raw_path in paths:
        p = pathlib.Path(raw_path)
        try:
            if not p.is_file():
                continue
            with open(p, "r", encoding="utf-8") as fh:
                data = json.load(fh)
            if isinstance(data, dict):
                return data
        except (OSError, ValueError):
            continue
    return None


def _is_abs_or_audio_only_stream(stream: Mapping[str, Any]) -> bool:
    svc = str(stream.get("service", "")).strip().lower()
    if svc in ("audiobookshelf", "abs"):
        return True
    if bool(stream.get("is_livetv")):
        return False
    if stream.get("is_video") is False:
        return True
    return False


def _stream_is_livetv(stream: Mapping[str, Any]) -> bool:
    svc = str(stream.get("service", "")).strip().lower()
    return bool(stream.get("is_livetv")) or svc in ("threadfin", "tunarr")


def _stream_is_high_bitrate_4k_wan(stream: Mapping[str, Any]) -> bool:
    if bool(stream.get("is_local", False)):
        return False
    if bool(stream.get("is_4k")):
        return True
    res = str(stream.get("video_resolution") or stream.get("resolution") or "").strip().lower()
    if res in ("4k", "2160", "2160p", "uhd"):
        return True
    try:
        height = int(stream.get("video_height") or stream.get("height") or 0)
    except (TypeError, ValueError):
        height = 0
    if height >= 2160:
        return True
    try:
        bw_kbps = int(stream.get("bandwidth_kbps") or 0)
    except (TypeError, ValueError):
        bw_kbps = 0
    return bw_kbps >= 30000


def _safe_float_qos(val: Any, default: float = 0.0) -> float:
    try:
        if val is None or isinstance(val, bool):
            return default
        f = float(val)
        return default if (math.isnan(f) or math.isinf(f)) else f
    except (TypeError, ValueError):
        return default


def _safe_int_qos(val: Any, default: int = 0) -> int:
    try:
        if val is None or isinstance(val, bool):
            return default
        return int(val)
    except (TypeError, ValueError):
        return default


def _read_host_load1() -> float:
    try:
        return float(os.getloadavg()[0])
    except (OSError, AttributeError):
        return 0.0


def _is_truthy_env(val: str | None) -> bool:
    return str(val or "").strip().lower() in ("1", "true", "yes", "on")


def _should_ignore_blackout(explicit: bool = False) -> bool:
    if explicit:
        return True
    for key in ("SKIP_BLACKOUT", "VARDICTRUST_CLOUD_BURST"):
        if _is_truthy_env(os.environ.get(key)):
            return True
    return False


def probe_media_qos_snapshot(
    *,
    state_paths: Sequence[pathlib.Path | str] = DEFAULT_MEDIA_QOS_STATE_PATHS,
    minimal_mode_paths: Sequence[pathlib.Path | str] = DEFAULT_MINIMAL_MODE_PATHS,
    lock_dir: pathlib.Path | str = DEFAULT_MEDIA_LOCK_DIR,
    lock_names: Sequence[str] = (BACKUP_ENGINE_LOCK_NAME, NIGHTLY_MAINT_LOCK_NAME),
    proc_locks_path: pathlib.Path | str = DEFAULT_PROC_LOCKS_PATH,
    max_stale_sec: float = MEDIA_QOS_MAX_STALE_SEC,
    now_epoch: float | None = None,
    now_dt: datetime.datetime | None = None,
    ignore_blackout: bool = False,
    pid_alive_fn: Callable[[int], bool] | None = None,
    loadavg_fn: Callable[[], float] | None = None,
) -> MediaQoSSnapshot:
    """
    Probe read-only media-stack QoS telemetry, minimal-mode state, kernel /proc/locks
    for backup/maintenance locks, host loadavg, and 03:35-05:20 local blackout window.
    Stale (>90s), missing, or corrupt state files fail open cleanly.
    """
    now_ts = time.time() if now_epoch is None else float(now_epoch)
    raw_state = _read_first_json_dict(state_paths)

    state_fresh = False
    state_age_sec: float | None = None
    if raw_state is not None:
        ts = _safe_float_qos(raw_state.get("updated_at") or raw_state.get("timestamp"), 0.0)
        if ts > 0.0:
            state_age_sec = now_ts - ts
            if ts <= (now_ts + 30.0) and state_age_sec <= float(max_stale_sec):
                state_fresh = True

    state: dict[str, Any] = raw_state if (state_fresh and raw_state is not None) else {}

    minimal_mode_active = _probe_minimal_mode_active(minimal_mode_paths)
    backup_lock_active = _probe_readonly_locks_active(
        lock_dir=lock_dir,
        lock_names=lock_names,
        proc_locks_path=proc_locks_path,
        pid_alive_fn=pid_alive_fn,
    )
    if _should_ignore_blackout(ignore_blackout):
        in_blackout = False
    else:
        dt = datetime.datetime.now() if now_dt is None else now_dt
        in_blackout = compute_blackout_sleep(dt)[0]

    is_video_streaming = False
    audio_only_abs_excluded = False
    remote_video_count = 0
    local_video_count = 0
    livetv_count = 0
    high_bitrate_4k_count = 0
    video_transcode_count = 0
    teamviewer_active = False
    load_shed_applied = False
    domain_backup_saturated = False
    domain_backup_util_pct = 0.0
    domain_backup_total_mb_s = 0.0

    if state_fresh:
        raw_streams = state.get("streams")
        streams = [s for s in raw_streams if isinstance(s, dict)] if isinstance(raw_streams, list) else []
        active_streams = [
            s for s in streams if str(s.get("state", "playing")).strip().lower() in ("playing", "buffering")
        ]

        if streams:
            active_video = [s for s in active_streams if not _is_abs_or_audio_only_stream(s)]
            active_audio_abs = [s for s in active_streams if _is_abs_or_audio_only_stream(s)]
            livetv_count = sum(1 for s in active_video if _stream_is_livetv(s))
            remote_video_count = sum(1 for s in active_video if not bool(s.get("is_local", False)))
            local_video_count = sum(1 for s in active_video if bool(s.get("is_local", False)))
            video_transcode_count = sum(1 for s in active_video if bool(s.get("is_video_transcode", False)))
            high_bitrate_4k_count = sum(1 for s in active_video if _stream_is_high_bitrate_4k_wan(s))
            if high_bitrate_4k_count == 0 and remote_video_count > 0:
                total_remote_bw = sum(
                    _safe_int_qos(s.get("bandwidth_kbps"), 0)
                    for s in active_video
                    if not bool(s.get("is_local", False))
                )
                if total_remote_bw >= 30000:
                    high_bitrate_4k_count = 1
            if active_video:
                is_video_streaming = True
                audio_only_abs_excluded = False
            elif active_audio_abs:
                # Blanket ABS exclusion: audio/Audiobookshelf sessions NEVER assert video QoS
                is_video_streaming = False
                audio_only_abs_excluded = True
            else:
                # All listed streams paused; honor daemon cooldown flag ONLY if non-ABS video service present
                non_abs_services = [
                    str(svc).strip().lower()
                    for svc in (state.get("active_services") or [])
                    if str(svc).strip().lower() not in ("audiobookshelf", "abs")
                ]
                is_video_streaming = bool(state.get("is_streaming", False)) and bool(non_abs_services)
        else:
            raw_svcs = [str(svc).strip().lower() for svc in (state.get("active_services") or []) if str(svc).strip()]
            abs_only_services = bool(raw_svcs) and all(svc in ("audiobookshelf", "abs") for svc in raw_svcs)
            vid_cnt = _safe_int_qos(state.get("video_stream_count"), 0)
            aud_cnt = _safe_int_qos(state.get("audio_stream_count"), 0)
            if abs_only_services and vid_cnt == 0:
                is_video_streaming = False
                audio_only_abs_excluded = aud_cnt > 0 or True
            else:
                remote_video_count = _safe_int_qos(state.get("remote_video_count"), 0)
                local_video_count = _safe_int_qos(state.get("local_video_count"), 0)
                livetv_count = _safe_int_qos(state.get("livetv_count"), 0)
                high_bitrate_4k_count = _safe_int_qos(state.get("high_bitrate_4k_count"), 0)
                video_transcode_count = _safe_int_qos(state.get("video_transcode_count"), 0)
                is_video_streaming = bool(
                    state.get("is_streaming", False)
                    or remote_video_count > 0
                    or local_video_count > 0
                    or livetv_count > 0
                )
                if not is_video_streaming and aud_cnt > 0:
                    audio_only_abs_excluded = True

        teamviewer_active = bool(state.get("teamviewer_active") or state.get("teamviewer_throttle_applied"))
        load_shed_applied = bool(state.get("load_shed_applied", False))

        bus_metrics = state.get("storage_bus_metrics")
        if isinstance(bus_metrics, dict):
            backup_bus = bus_metrics.get("DOMAIN_BACKUP")
            if isinstance(backup_bus, dict):
                domain_backup_saturated = bool(backup_bus.get("saturated", False))
                domain_backup_util_pct = _safe_float_qos(backup_bus.get("peak_util_pct"), 0.0)
                domain_backup_total_mb_s = _safe_float_qos(backup_bus.get("total_mb_s"), 0.0)

    if loadavg_fn is not None:
        load_1min = float(loadavg_fn())
    elif state_fresh and state.get("load_1min") is not None:
        load_1min = _safe_float_qos(state.get("load_1min"), 0.0)
    else:
        load_1min = _read_host_load1()

    return MediaQoSSnapshot(
        state_fresh=state_fresh,
        state_age_sec=state_age_sec,
        minimal_mode_active=minimal_mode_active,
        is_video_streaming=is_video_streaming,
        audio_only_abs_excluded=audio_only_abs_excluded,
        remote_video_count=remote_video_count,
        local_video_count=local_video_count,
        livetv_count=livetv_count,
        high_bitrate_4k_count=high_bitrate_4k_count,
        video_transcode_count=video_transcode_count,
        teamviewer_active=teamviewer_active,
        load_1min=load_1min,
        load_shed_applied=load_shed_applied,
        domain_backup_saturated=domain_backup_saturated,
        domain_backup_util_pct=domain_backup_util_pct,
        domain_backup_total_mb_s=domain_backup_total_mb_s,
        backup_or_maintenance_lock_active=backup_lock_active,
        in_maintenance_blackout=in_blackout,
    )


def solve_study_network_qos(snap: MediaQoSSnapshot) -> StudyNetworkQoSBudget:
    """Resolve a MediaQoSSnapshot into one of the 7 deterministic StudyNetworkQoSBudget tiers."""
    pause_reasons: list[str] = []
    if snap.in_maintenance_blackout:
        pause_reasons.append("maintenance_blackout_0335_0520")
    if snap.backup_or_maintenance_lock_active:
        pause_reasons.append("backup_or_maintenance_lock_active")
    if snap.domain_backup_saturated:
        pause_reasons.append(
            f"domain_backup_saturated(util={snap.domain_backup_util_pct:.1f}%,mb_s={snap.domain_backup_total_mb_s:.1f})"
        )
    if snap.load_shed_applied:
        pause_reasons.append(f"load_shed_applied(load={snap.load_1min:.2f})")

    if pause_reasons:
        return StudyNetworkQoSBudget(
            tier="paused_bus_or_backup",
            download_mb_s=1,
            upload_kib_s=128,
            rclone_bwlimit="128k:512k",
            max_connections=1,
            rclone_transfers=1,
            rclone_checkers=1,
            rclone_tpslimit=1.0,
            samtools_threads=1,
            defer_heavy_io=True,
            reason="+".join(pause_reasons),
        )

    wan_score = float(snap.remote_video_count) + (0.25 * float(snap.local_video_count))
    if snap.livetv_count > 0 or snap.high_bitrate_4k_count > 0 or snap.remote_video_count >= 3 or wan_score >= 3.0:
        t3_reasons: list[str] = []
        if snap.livetv_count > 0:
            t3_reasons.append(f"livetv={snap.livetv_count}")
        if snap.high_bitrate_4k_count > 0:
            t3_reasons.append(f"4k_wan={snap.high_bitrate_4k_count}")
        if snap.remote_video_count >= 3 or wan_score >= 3.0:
            t3_reasons.append(f"remote_video={snap.remote_video_count}")
        return StudyNetworkQoSBudget(
            tier="tier3_livetv_or_4k",
            download_mb_s=2,
            upload_kib_s=256,
            rclone_bwlimit="256k:2M",
            max_connections=1,
            rclone_transfers=1,
            rclone_checkers=2,
            rclone_tpslimit=2.0,
            samtools_threads=1,
            defer_heavy_io=False,
            reason="+".join(t3_reasons),
        )

    if snap.remote_video_count >= 2 or (snap.remote_video_count > 0 and wan_score > 1.0):
        return StudyNetworkQoSBudget(
            tier="tier2_multi_remote",
            download_mb_s=5,
            upload_kib_s=768,
            rclone_bwlimit="768k:5M",
            max_connections=1,
            rclone_transfers=1,
            rclone_checkers=2,
            rclone_tpslimit=2.0,
            samtools_threads=2,
            defer_heavy_io=False,
            reason=f"multi_remote_video(remote={snap.remote_video_count},local={snap.local_video_count})",
        )

    if snap.remote_video_count >= 1:
        return StudyNetworkQoSBudget(
            tier="tier1_single_remote",
            download_mb_s=10,
            upload_kib_s=1536,
            rclone_bwlimit="1536k:10M",
            max_connections=2,
            rclone_transfers=1,
            rclone_checkers=2,
            rclone_tpslimit=3.0,
            samtools_threads=2,
            defer_heavy_io=False,
            reason=f"single_remote_video(remote={snap.remote_video_count})",
        )

    if snap.teamviewer_active or snap.local_video_count > 0 or snap.is_video_streaming:
        tv_lan_reasons: list[str] = []
        if snap.teamviewer_active:
            tv_lan_reasons.append("teamviewer_active")
        if snap.local_video_count > 0:
            tv_lan_reasons.append(f"local_video={snap.local_video_count}")
        if not tv_lan_reasons and snap.is_video_streaming:
            tv_lan_reasons.append("video_streaming_cooldown")
        return StudyNetworkQoSBudget(
            tier="interactive_tv_or_lan",
            download_mb_s=10,
            upload_kib_s=4096,
            rclone_bwlimit="4M:10M",
            max_connections=2,
            rclone_transfers=1,
            rclone_checkers=2,
            rclone_tpslimit=3.0,
            samtools_threads=2,
            defer_heavy_io=False,
            reason="+".join(tv_lan_reasons),
        )

    if _is_truthy_env(os.environ.get("VARDICTRUST_CLOUD_BURST")):
        return StudyNetworkQoSBudget(
            tier="minimal_sprint",
            download_mb_s=500,
            upload_kib_s=524288,
            rclone_bwlimit="off",
            max_connections=8,
            rclone_transfers=4,
            rclone_checkers=8,
            rclone_tpslimit=4.0,
            samtools_threads=8,
            defer_heavy_io=False,
            reason="cloud_burst_unthrottled",
        )

    if snap.minimal_mode_active:
        return StudyNetworkQoSBudget(
            tier="minimal_sprint",
            download_mb_s=50,
            upload_kib_s=32768,
            rclone_bwlimit="32M:64M",
            max_connections=6,
            rclone_transfers=3,
            rclone_checkers=6,
            rclone_tpslimit=6.0,
            samtools_threads=4,
            defer_heavy_io=False,
            reason="minimal_mode_active" + ("+abs_excluded" if snap.audio_only_abs_excluded else ""),
        )

    return StudyNetworkQoSBudget(
        tier="normal_idle",
        download_mb_s=25,
        upload_kib_s=16384,
        rclone_bwlimit="16M:30M",
        max_connections=4,
        rclone_transfers=2,
        rclone_checkers=4,
        rclone_tpslimit=4.0,
        samtools_threads=4,
        defer_heavy_io=False,
        reason=(
            "idle_abs_excluded"
            if snap.audio_only_abs_excluded
            else ("idle_state_fail_open" if not snap.state_fresh else "idle")
        ),
    )


class QoSHysteresisController:
    """
    Asymmetric QoS rate-shaping controller:
    - Tightens (more restrictive tier) IMMEDIATELY with zero delay.
    - Holds the tighter tier for `cooldown_sec` (default 45.0s) continuous relaxation
      before ramping back up to a less restrictive tier.
    """

    def __init__(
        self,
        cooldown_sec: float = MEDIA_QOS_HYSTERESIS_SEC,
        monotonic_fn: Callable[[], float] | None = None,
    ) -> None:
        self.cooldown_sec = max(0.0, float(cooldown_sec))
        self._monotonic = monotonic_fn or time.monotonic
        self._active_budget: StudyNetworkQoSBudget | None = None
        self._pending_relax_since: float | None = None
        self._pending_relax_budget: StudyNetworkQoSBudget | None = None

    @property
    def current_budget(self) -> StudyNetworkQoSBudget | None:
        return self._active_budget

    def cooldown_remaining_sec(self, now_mono: float | None = None) -> float:
        if self._pending_relax_since is None or self.cooldown_sec <= 0.0:
            return 0.0
        now = self._monotonic() if now_mono is None else float(now_mono)
        return max(0.0, self.cooldown_sec - (now - self._pending_relax_since))

    def update(
        self,
        target: StudyNetworkQoSBudget,
        now_mono: float | None = None,
    ) -> StudyNetworkQoSBudget:
        now = self._monotonic() if now_mono is None else float(now_mono)
        if self._active_budget is None:
            self._active_budget = target
            self._pending_relax_since = None
            self._pending_relax_budget = None
            return target

        cur_sev = _QOS_TIER_SEVERITY[self._active_budget.tier]
        tgt_sev = _QOS_TIER_SEVERITY[target.tier]

        if tgt_sev >= cur_sev:
            # Immediate tighten (or refresh at equal severity)
            self._active_budget = target
            self._pending_relax_since = None
            self._pending_relax_budget = None
            return self._active_budget

        # Relaxation requested (tgt_sev < cur_sev)
        if self.cooldown_sec <= 0.0:
            self._active_budget = target
            self._pending_relax_since = None
            self._pending_relax_budget = None
            return self._active_budget

        if self._pending_relax_since is None:
            self._pending_relax_since = now
            self._pending_relax_budget = target
            return self._active_budget

        if (
            self._pending_relax_budget is not None
            and _QOS_TIER_SEVERITY[target.tier] > _QOS_TIER_SEVERITY[self._pending_relax_budget.tier]
        ):
            # Target partially worsened mid-cooldown -> restart stabilization timer
            self._pending_relax_since = now

        self._pending_relax_budget = target
        if (now - self._pending_relax_since) >= self.cooldown_sec:
            self._active_budget = target
            self._pending_relax_since = None
            self._pending_relax_budget = None
            return self._active_budget

        return self._active_budget

    def evaluate(
        self,
        snap: MediaQoSSnapshot,
        now_mono: float | None = None,
    ) -> StudyNetworkQoSBudget:
        return self.update(solve_study_network_qos(snap), now_mono=now_mono)


def wait_for_media_qos_clear(
    *,
    poll_sec: float = 15.0,
    max_wait_sec: float | None = None,
    block_tiers: Sequence[QoSTier] = ("paused_bus_or_backup",),
    probe_fn: Callable[[], MediaQoSSnapshot] | None = None,
    sleep_fn: Callable[[float], None] | None = None,
    monotonic_fn: Callable[[], float] | None = None,
    on_pause: Callable[[StudyNetworkQoSBudget, MediaQoSSnapshot], None] | None = None,
    ignore_blackout: bool = False,
) -> StudyNetworkQoSBudget:
    """
    Poll MediaQoSSnapshot until the solved tier exits `block_tiers` (default:
    `paused_bus_or_backup`, i.e., defer_heavy_io=True), or until `max_wait_sec` expires.
    """
    get_snap = probe_fn or (lambda: probe_media_qos_snapshot(ignore_blackout=ignore_blackout))
    do_sleep = sleep_fn or time.sleep
    get_mono = monotonic_fn or time.monotonic
    blocked = frozenset(block_tiers)
    deadline = (get_mono() + float(max_wait_sec)) if max_wait_sec is not None else None

    while True:
        snap = get_snap()
        if ignore_blackout and snap.in_maintenance_blackout:
            snap = dataclasses.replace(snap, in_maintenance_blackout=False)
        budget = solve_study_network_qos(snap)
        if budget.tier not in blocked:
            return budget
        if on_pause is not None:
            on_pause(budget, snap)
        if deadline is not None:
            rem = deadline - get_mono()
            if rem <= 0.0:
                return budget
            do_sleep(min(max(0.01, float(poll_sec)), rem))
        else:
            do_sleep(max(0.01, float(poll_sec)))


def _wrap_low_priority_cmd(
    cmd: Sequence[str],
    env: Mapping[str, str] | None = None,
) -> list[str]:
    """Prepend `nice -n 19` and `ionice -c 3` when available on PATH (bypassed when VARDICTRUST_CLOUD_BURST=1)."""
    if (env or os.environ).get("VARDICTRUST_CLOUD_BURST") == "1":
        return [str(tok) for tok in cmd]
    prefix: list[str] = []
    search_path = (env or os.environ).get("PATH")
    nice_bin = shutil.which("nice", path=search_path) or shutil.which("nice")
    if nice_bin:
        prefix.extend([nice_bin, "-n", "19"])
    ionice_bin = shutil.which("ionice", path=search_path) or shutil.which("ionice")
    if ionice_bin:
        prefix.extend([ionice_bin, "-c", "3"])
    return [*prefix, *(str(tok) for tok in cmd)]


class ProcessGroupSupervisor:
    """
    Tracks active child process groups (launched with start_new_session=True) and
    in-flight temporary paths so SIGTERM/SIGINT kills entire child pipelines cleanly
    via os.killpg and unlinks partial artifacts.
    """

    def __init__(self) -> None:
        self._lock = threading.Lock()
        self._procs: dict[int, subprocess.Popen[Any]] = {}
        self._temp_paths: set[pathlib.Path] = set()
        self.interrupted = False

    def register_temp_path(self, path: pathlib.Path) -> None:
        with self._lock:
            self._temp_paths.add(path)

    def unregister_temp_path(self, path: pathlib.Path) -> None:
        with self._lock:
            self._temp_paths.discard(path)

    def popen(self, cmd: Sequence[str], **kwargs: Any) -> subprocess.Popen[Any]:
        kwargs.setdefault("start_new_session", True)
        proc = subprocess.Popen(list(cmd), **kwargs)
        with self._lock:
            self._procs[proc.pid] = proc
        return proc

    def run(
        self,
        cmd: Sequence[str],
        env: Mapping[str, str] | None = None,
        text: bool = True,
    ) -> subprocess.CompletedProcess[str]:
        proc = self.popen(
            cmd,
            env=dict(env) if env is not None else None,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=text,
        )
        try:
            out, err = proc.communicate()
        finally:
            with self._lock:
                self._procs.pop(proc.pid, None)
        return subprocess.CompletedProcess(list(cmd), proc.returncode, out or "", err or "")

    def terminate_all(self, sig: int = signal.SIGTERM, grace_sec: float = 2.0) -> None:
        with self._lock:
            procs = list(self._procs.values())
            temp_paths = list(self._temp_paths)
            self._temp_paths.clear()

        live_pgids: list[tuple[int, subprocess.Popen[Any]]] = []
        for proc in procs:
            if proc.poll() is None:
                try:
                    pgid = os.getpgid(proc.pid)
                except ProcessLookupError:
                    pgid = proc.pid
                try:
                    os.killpg(pgid, sig)
                    live_pgids.append((pgid, proc))
                except (ProcessLookupError, PermissionError):
                    pass

        deadline = time.monotonic() + grace_sec
        for _pgid, proc in live_pgids:
            rem = max(0.05, deadline - time.monotonic())
            try:
                proc.wait(timeout=rem)
            except subprocess.TimeoutExpired:
                pass

        for pgid, proc in live_pgids:
            if proc.poll() is None:
                try:
                    os.killpg(pgid, signal.SIGKILL)
                except (ProcessLookupError, PermissionError):
                    pass
                try:
                    proc.wait(timeout=1.0)
                except subprocess.TimeoutExpired:
                    pass

        for p in temp_paths:
            _remove_path_and_aria2(p)

    def handle_signal(self, signum: int, _frame: Any) -> None:
        self.interrupted = True
        self.terminate_all(sig=signal.SIGTERM)
        raise SystemExit(128 + int(signum))


def _remove_path_and_aria2(path: pathlib.Path) -> None:
    aria2_sidecar = pathlib.Path(str(path) + ".aria2")
    crai_sidecar = pathlib.Path(str(path) + ".crai")
    for candidate in (path, aria2_sidecar, crai_sidecar):
        try:
            if candidate.is_symlink() or candidate.is_file():
                candidate.unlink()
            elif candidate.is_dir():
                shutil.rmtree(candidate, ignore_errors=True)
        except OSError:
            pass


def make_url_part_path(tmp_dir: pathlib.Path, dest_name: str, url: str) -> pathlib.Path:
    """Return collision-isolated partial download path <name>.<url_sha8>.part."""
    url_sha8 = hashlib.sha256(url.encode("utf-8")).hexdigest()[:8]
    safe_name = pathlib.Path(dest_name).name
    return tmp_dir / f"{safe_name}.{url_sha8}.part"


def compute_file_md5(path: pathlib.Path, chunk_size: int = 16 * 1024 * 1024) -> str:
    """Compute streaming MD5 without buffering large files in RAM."""
    h = hashlib.md5()
    with open(path, "rb") as fh:
        while True:
            buf = fh.read(chunk_size)
            if not buf:
                break
            h.update(buf)
    return h.hexdigest()


def extract_sq_m5_map(
    bam_or_cram: pathlib.Path,
    env: Mapping[str, str] | None = None,
) -> dict[str, str]:
    """Extract @SQ SN -> lowercase M5 map from BAM/CRAM header via samtools view -H."""
    samtools = _resolve_tool("samtools", env)
    res = subprocess.run(
        [samtools, "view", "-H", str(bam_or_cram)],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        env=dict(env) if env is not None else None,
        check=False,
    )
    if res.returncode != 0:
        raise RuntimeError(f"samtools view -H failed on {bam_or_cram}: {res.stderr.strip()}")
    sq_m5: dict[str, str] = {}
    for line in res.stdout.splitlines():
        if not line.startswith("@SQ\t"):
            continue
        fields = dict(tok.split(":", 1) for tok in line.split("\t")[1:] if ":" in tok)
        sn = fields.get("SN")
        m5 = fields.get("M5")
        if sn and m5:
            sq_m5[sn] = m5.strip().lower()
    return sq_m5


def validate_cram_or_bam(
    path: pathlib.Path,
    expected_sq_md5: Mapping[str, str] | None = None,
    expected_mapped_reads: int | None = None,
    min_mapped_reads: int = 0,
    env: Mapping[str, str] | None = None,
) -> tuple[bool, str]:
    """
    Run samtools quickcheck, verify @SQ M5 subset expectations, and verify
    samtools idxstats mapped read counts on a BAM or CRAM artifact.
    """
    if not path.exists():
        return False, f"missing alignment file: {path}"
    if path.stat().st_size <= 0:
        return False, f"empty alignment file (0 bytes): {path}"

    samtools = _resolve_tool("samtools", env)
    run_env = dict(env) if env is not None else None

    qc = subprocess.run(
        [samtools, "quickcheck", str(path)],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        env=run_env,
        check=False,
    )
    if qc.returncode != 0:
        return False, f"samtools quickcheck failed: {qc.stderr.strip()}"

    if expected_sq_md5:
        try:
            actual_m5 = extract_sq_m5_map(path, env=env)
        except RuntimeError as exc:
            return False, str(exc)
        for contig, exp_digest in expected_sq_md5.items():
            got_digest = actual_m5.get(contig)
            if not got_digest:
                return False, f"@SQ M5 missing on contig {contig!r} (expected {exp_digest})"
            if got_digest.lower() != exp_digest.lower():
                return (
                    False,
                    f"@SQ M5 mismatch on contig {contig!r}: expected {exp_digest.lower()}, got {got_digest}",
                )

    if expected_mapped_reads is not None or min_mapped_reads > 0:
        idx_res = subprocess.run(
            [samtools, "idxstats", str(path)],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            env=run_env,
            check=False,
        )
        if idx_res.returncode != 0:
            return False, f"samtools idxstats failed: {idx_res.stderr.strip()}"
        total_mapped = 0
        for ln in idx_res.stdout.splitlines():
            parts = ln.split("\t")
            if len(parts) >= 3:
                total_mapped += int(parts[2])
        if expected_mapped_reads is not None and total_mapped != int(expected_mapped_reads):
            return (
                False,
                f"samtools idxstats mapped read-count mismatch: expected {expected_mapped_reads}, got {total_mapped}",
            )
        if total_mapped < int(min_mapped_reads):
            return (
                False,
                f"samtools idxstats mapped reads {total_mapped} < minimum {min_mapped_reads}",
            )
        return True, f"OK (mapped={total_mapped})"

    return True, "OK"


def verify_artifact(
    path: pathlib.Path,
    expected_md5: str | None = None,
    check_md5: bool = True,
    expected_sq_md5: Mapping[str, str] | None = None,
    env: Mapping[str, str] | None = None,
) -> tuple[bool, str]:
    """Validate non-empty size, optional MD5, gzip header magic, and BAM/CRAM integrity."""
    if not path.exists():
        return False, "missing output file"
    if path.stat().st_size <= 0:
        return False, "empty file (0 bytes)"

    if expected_md5 and check_md5:
        actual = compute_file_md5(path)
        if actual.lower() != expected_md5.lower():
            return False, f"MD5 mismatch: expected {expected_md5}, got {actual}"

    name = path.name
    if name.endswith((".gz", ".bgz")):
        with open(path, "rb") as fh:
            magic = fh.read(2)
        if magic != b"\x1f\x8b":
            return False, f"invalid gzip header magic: {magic!r}"

    if name.endswith((".bam", ".cram")):
        return validate_cram_or_bam(path, expected_sq_md5=expected_sq_md5, env=env)

    return True, "OK"


def _resolve_tool(tool_name: str, env: Mapping[str, str] | None = None) -> str:
    search_path = (env or os.environ).get("PATH")
    found = shutil.which(tool_name, path=search_path)
    if found:
        return found
    for fallback_dir in (
        DEFAULT_CACHE_DIR / "conda-cli" / "bin",
        pathlib.Path("/home/palak/miniconda3/envs/g4-tools/bin"),
        pathlib.Path("/home/palak/miniconda3/envs/truvari-env/bin"),
        pathlib.Path("/home/palak/google-cloud-sdk/bin"),
    ):
        cand = fallback_dir / tool_name
        try:
            if cand.exists():
                return str(cand)
        except OSError:
            continue
    return tool_name


def normalize_gcs_to_https_url(url_or_path: str | pathlib.Path) -> str:
    """Convert gs://<bucket>/<object> to https://storage.googleapis.com/<bucket>/<object> for samtools -X."""
    raw = str(url_or_path)
    if raw.startswith("gs://"):
        return "https://storage.googleapis.com/" + raw[len("gs://") :]
    return raw


def _url_hostname(url: str) -> str:
    """Return lowercased RFC-parsed hostname from URL (empty string if absent/invalid)."""
    try:
        return (urllib.parse.urlsplit(str(url)).hostname or "").lower()
    except ValueError:
        return ""


def _is_ebi_mirror_url(url: str) -> bool:
    """Return True iff the parsed URL host is EBI's mirror (ftp.sra.ebi.ac.uk)."""
    return _url_hostname(url) == "ftp.sra.ebi.ac.uk"


def _is_loopback_http_url(url: str) -> bool:
    """Return True iff the parsed URL targets a local loopback HTTP endpoint."""
    try:
        parsed = urllib.parse.urlsplit(str(url))
    except ValueError:
        return False
    return parsed.scheme.lower() == "http" and (parsed.hostname or "").lower() in (
        "127.0.0.1",
        "localhost",
        "::1",
    )


def slice_bam_exome_to_cram(
    bam_source: str | pathlib.Path,
    bai_path: pathlib.Path,
    bed_path: pathlib.Path,
    ref_fasta: pathlib.Path,
    out_cram: pathlib.Path,
    env: Mapping[str, str] | None = None,
    supervisor: ProcessGroupSupervisor | None = None,
    cmd_recorder: list[list[str]] | None = None,
    qos_probe_fn: Callable[[], MediaQoSSnapshot] | None = None,
    qos_sleep_fn: Callable[[float], None] | None = None,
    ignore_blackout: bool = False,
) -> tuple[bool, str]:
    """
    Slice target intervals from an indexed local or remote HTTPS BAM using
    `samtools view -@ <qos_threads> -M -L <bed> -X <bam> <bai> -T <ref> -O cram,version=3.1,use_tok=0 --write-index`,
    gated by `wait_for_media_qos_clear()` and wrapped in `nice -n 19 ionice -c 3`.
    Note: `use_tok=0` disables CRAM 3.1 `name_tokenizer` so htslib never emits `tok_dup` -> `DZLen` (`ty=4`),
    which triggers `noodles-cram 0.103.0` `unimplemented!()` / `bam.rs:8464` on Element AVITI QNAMEs under frozen `v1.3.0`.
    """
    budget = wait_for_media_qos_clear(
        probe_fn=qos_probe_fn,
        sleep_fn=qos_sleep_fn,
        ignore_blackout=ignore_blackout,
    )
    sam_threads = max(1, min(4, int(budget.samtools_threads)))
    out_cram.parent.mkdir(parents=True, exist_ok=True)
    samtools = _resolve_tool("samtools", env)
    bam_target = normalize_gcs_to_https_url(bam_source)
    cmd = _wrap_low_priority_cmd(
        [
            samtools,
            "view",
            "-@",
            str(sam_threads),
            "-M",
            "-L",
            str(bed_path),
            "-X",
            bam_target,
            str(bai_path),
            "-T",
            str(ref_fasta),
            "-O",
            "cram,version=3.1,use_tok=0",
            "--write-index",
            "-o",
            str(out_cram),
        ],
        env=env,
    )
    if cmd_recorder is not None:
        cmd_recorder.append(list(cmd))

    sup = supervisor or ProcessGroupSupervisor()
    sup.register_temp_path(out_cram)
    try:
        res = sup.run(cmd, env=env)
    finally:
        sup.unregister_temp_path(out_cram)

    if res.returncode != 0:
        _remove_path_and_aria2(out_cram)
        return False, f"samtools view -M -L -X failed (rc={res.returncode}): {res.stderr.strip()[-300:]}"

    crai = pathlib.Path(str(out_cram) + ".crai")
    if not crai.exists() or crai.stat().st_size <= 0:
        _remove_path_and_aria2(out_cram)
        return False, "missing .crai index from samtools view --write-index"

    return True, "OK"


@dataclasses.dataclass(frozen=True)
class PipelineStep:
    """Single serialized command step (never mixing heavy aligner + Rust fgumi in one pipe)."""

    label: str
    argv: tuple[str, ...] | None = None
    shell_cmd: str | None = None
    unlink_paths: tuple[pathlib.Path, ...] = ()

    def rendered_command(self) -> str:
        if self.shell_cmd is not None:
            return self.shell_cmd
        assert self.argv is not None
        return " ".join(shlex.quote(x) for x in self.argv)

    def tokens(self) -> list[str]:
        if self.argv is not None:
            return list(self.argv)
        assert self.shell_cmd is not None
        return shlex.split(self.shell_cmd)


def _split_read_structures(umi_read_structure: str | Sequence[str] | None, expected_count: int) -> list[str]:
    if umi_read_structure is None:
        if expected_count == 3:
            return ["+T", "10M", "+T"]
        return ["8M+T", "8M+T"]
    if isinstance(umi_read_structure, str):
        parts = [tok for tok in umi_read_structure.strip().split() if tok]
    else:
        parts = [str(tok).strip() for tok in umi_read_structure if str(tok).strip()]
    if not parts:
        return ["+T", "10M", "+T"] if expected_count == 3 else ["8M+T", "8M+T"]
    return parts


@dataclasses.dataclass(frozen=True)
class RecipeThreadPlan:
    threads: int
    mem_gib: int
    align_threads: int
    minimap2_threads: int
    sort_threads: int
    sort_mem_mib: int
    view_threads: int
    dump_threads: int
    pigz_threads: int
    fgumi_threads: int
    fgumi_group_cons_threads: int
    fgumi_max_mem_mib: int
    bwa_explicit_batch_bases: int | None
    demux_pigz_threads: int
    fasterq_mem_mb: int = 100
    minimap2_index_size: str = "500M"
    minimap2_batch_size: str = "25M"


def solve_recipe_thread_plan(threads: int = 4, mem_gib: int = 12) -> RecipeThreadPlan:
    """Compute RAM-bounded per-stage thread plan; threads <= 4 reproduces exact legacy Plane 0 args."""
    t = max(1, int(threads))
    m_gib = max(4, int(mem_gib))
    if t <= 4:
        return RecipeThreadPlan(
            threads=t,
            mem_gib=m_gib,
            align_threads=4,
            minimap2_threads=3,
            sort_threads=4,
            sort_mem_mib=512,
            view_threads=2,
            dump_threads=2,
            pigz_threads=2,
            fgumi_threads=4,
            fgumi_group_cons_threads=2,
            fgumi_max_mem_mib=256,
            bwa_explicit_batch_bases=None,
            demux_pigz_threads=0,
            fasterq_mem_mb=100,
            minimap2_index_size="500M",
            minimap2_batch_size="25M",
        )
    align_t = max(4, t - 1) if t <= 8 else max(4, t - 2)
    if m_gib >= 32:
        minimap2_t = min(14, align_t)
        mm2_index_sz = "4G"
        mm2_batch_sz = "200M"
    else:
        minimap2_t = min(8, align_t)
        mm2_index_sz = "500M"
        mm2_batch_sz = "25M"
    sort_t = min(8, max(4, t // 3))
    sort_mem_m = max(128, min(512, int((m_gib * 1024 * 0.25) // sort_t)))
    view_t = min(8, max(4, t // 4))
    dump_t = min(8, max(2, t // 3))
    pigz_t = min(8, max(2, t // 3))
    fgumi_t = min(16, max(4, t - 2))
    fgumi_gc_t = min(16, max(4, t // 2))
    fgumi_mm = 2048 if m_gib >= 16 else (1024 if m_gib >= 12 else 512)
    demux_pz_t = min(4, max(2, t // 6))
    fasterq_mm = 2048 if m_gib >= 24 else (1024 if m_gib >= 16 else 512)
    return RecipeThreadPlan(
        threads=t,
        mem_gib=m_gib,
        align_threads=align_t,
        minimap2_threads=minimap2_t,
        sort_threads=sort_t,
        sort_mem_mib=sort_mem_m,
        view_threads=view_t,
        dump_threads=dump_t,
        pigz_threads=pigz_t,
        fgumi_threads=fgumi_t,
        fgumi_group_cons_threads=fgumi_gc_t,
        fgumi_max_mem_mib=fgumi_mm,
        bwa_explicit_batch_bases=40_000_000,
        demux_pigz_threads=demux_pz_t,
        fasterq_mem_mb=fasterq_mm,
        minimap2_index_size=mm2_index_sz,
        minimap2_batch_size=mm2_batch_sz,
    )


def resolve_worker_thread_plan(
    threads: int | None = None,
    mem_gib: int | None = None,
    env: Mapping[str, str] | None = None,
) -> RecipeThreadPlan:
    """Resolve per-worker thread/memory plan (cloud burst scales to os.cpu_count/MemTotal; local stays 4/12)."""
    env_map = os.environ if env is None else env
    cloud_burst = _is_truthy_env(env_map.get("VARDICTRUST_CLOUD_BURST"))
    if threads is not None and int(threads) > 0:
        eff_threads = int(threads)
    else:
        eff_threads = (os.cpu_count() or 4) if cloud_burst else 4
    if mem_gib is not None and int(mem_gib) > 0:
        eff_mem_gib = int(mem_gib)
    else:
        eff_mem_gib = read_mem_total_gib() if cloud_burst else 12
    return solve_recipe_thread_plan(threads=eff_threads, mem_gib=eff_mem_gib)


def _build_post_fq_fgumi_steps(
    *,
    recipe: str,
    fq_inputs: Sequence[pathlib.Path],
    interleaved_input: bool,
    work_dir: pathlib.Path,
    ref_fasta: pathlib.Path,
    bwa_prefix: pathlib.Path,
    out_cram: pathlib.Path,
    sample_name: str,
    library_id: str,
    umi_read_structure: str | Sequence[str] | None,
    min_reads: int = 1,
    fgumi_bin: str = DEFAULT_FGUMI_BIN,
    env: Mapping[str, str] | None = None,
    thread_plan: RecipeThreadPlan | None = None,
) -> list[PipelineStep]:
    """
    Build strictly serialized native-Rust fgumi + bwa mem steps starting from
    compressed .fq.gz inputs (ZERO JVM flags, RAM-bounded sort, fgumi strictly
    after bwa mem exits, ZERO uncompressed .fastq on disk).
    """
    for banned in ("-Xmx", "-Xms", "-XX:", "java"):
        if banned in fgumi_bin:
            raise ValueError(f"JVM launcher/flag forbidden for native Rust fgumi: {fgumi_bin}")

    plan = thread_plan if thread_plan is not None else solve_recipe_thread_plan(4, 12)
    fg_t = str(plan.fgumi_threads)
    fg_gc_t = str(plan.fgumi_group_cons_threads)
    fg_mm = f"{plan.fgumi_max_mem_mib}M"
    s_t = str(plan.sort_threads)
    s_m = f"{plan.sort_mem_mib}M"
    bwa_t = str(plan.align_threads)
    v_t = str(plan.view_threads)
    cram_v_t = str(max(4, plan.view_threads))

    bwa = _resolve_tool("bwa", env)
    samtools = _resolve_tool("samtools", env)
    pigz = _resolve_tool("pigz", env)

    expected_rs = 3 if recipe == "SRA_TECH_FGUMI_SIMPLEX_CRAM" else 2
    read_structs = _split_read_structures(umi_read_structure, expected_rs)
    is_duplex = recipe == "SRA_FGUMI_DUPLEX_CRAM"
    group_strategy = "paired" if is_duplex else "adjacency"
    consensus_subcmd = "duplex" if is_duplex else "simplex"

    ubam = work_dir / "01_extracted.ubam.bam"
    qname_ubam = work_dir / "02_qname.ubam.bam"
    align_fq_gz = work_dir / "03_align_input.fq.gz"
    raw_mapped_bam = work_dir / "04_bwa_raw.bam"
    mapped_qname_bam = work_dir / "05_bwa_qname.bam"
    zipped_bam = work_dir / "06_zipped.bam"
    tc_sorted_bam = work_dir / "07_template_coord.bam"
    grouped_bam = work_dir / "08_grouped.bam"
    cons_ubam = work_dir / "09_consensus.ubam.bam"
    cons_qname_ubam = work_dir / "10_consensus_qname.ubam.bam"
    cons_fq_gz = work_dir / "11_consensus_input.fq.gz"
    cons_raw_mapped_bam = work_dir / "12_consensus_bwa_raw.bam"
    cons_mapped_qname_bam = work_dir / "13_consensus_bwa_qname.bam"
    cons_zipped_bam = work_dir / "14_consensus_zipped.bam"
    cons_filtered_bam = work_dir / "15_consensus_filtered.bam"
    cons_coord_bam = work_dir / "16_consensus_coord.bam"
    fgumi_tmp = work_dir / "fgumi_spill"

    extract_argv: list[str] = [fgumi_bin, "extract"]
    if interleaved_input:
        extract_argv.extend(["--interleaved", "--inputs", str(fq_inputs[0])])
    else:
        extract_argv.extend(["--inputs", *(str(p) for p in fq_inputs)])
    extract_argv.extend(
        [
            "--output",
            str(ubam),
            "--read-structures",
            *read_structs,
            "--sample",
            sample_name,
            "--library",
            library_id,
            "--threads",
            fg_t,
            "--max-memory",
            fg_mm,
        ]
    )

    bwa_pass1_shell = (
        f"set -euo pipefail; "
        f"{shlex.quote(pigz)} -dc {shlex.quote(str(align_fq_gz))} | "
        f"{shlex.quote(bwa)} mem -t {bwa_t} -p -K 100000000 -Y {shlex.quote(str(bwa_prefix))} - | "
        f"{shlex.quote(samtools)} view -@ {v_t} -b -1 -o {shlex.quote(str(raw_mapped_bam))} -"
    )
    bwa_pass2_shell = (
        f"set -euo pipefail; "
        f"{shlex.quote(pigz)} -dc {shlex.quote(str(cons_fq_gz))} | "
        f"{shlex.quote(bwa)} mem -t {bwa_t} -p -K 100000000 -Y {shlex.quote(str(bwa_prefix))} - | "
        f"{shlex.quote(samtools)} view -@ {v_t} -b -1 -o {shlex.quote(str(cons_raw_mapped_bam))} -"
    )

    steps: list[PipelineStep] = [
        PipelineStep(
            label="fgumi_extract_ubam",
            argv=tuple(extract_argv),
            unlink_paths=tuple(fq_inputs),
        ),
        PipelineStep(
            label="fgumi_sort_ubam_qname",
            argv=(
                fgumi_bin,
                "sort",
                "-i",
                str(ubam),
                "-o",
                str(qname_ubam),
                "--order",
                "queryname",
                "-@",
                s_t,
                "-m",
                s_m,
                "-T",
                str(fgumi_tmp),
            ),
            unlink_paths=(ubam,),
        ),
        PipelineStep(
            label="fgumi_fastq_bgzf_pass1",
            argv=(
                fgumi_bin,
                "fastq",
                "-i",
                str(qname_ubam),
                "-o",
                str(align_fq_gz),
                "-@",
                fg_t,
                "--max-memory",
                fg_mm,
            ),
        ),
        PipelineStep(
            label="bwa_mem_pass1_isolated",
            shell_cmd=bwa_pass1_shell,
            unlink_paths=(align_fq_gz,),
        ),
        PipelineStep(
            label="fgumi_sort_mapped_qname_pass1",
            argv=(
                fgumi_bin,
                "sort",
                "-i",
                str(raw_mapped_bam),
                "-o",
                str(mapped_qname_bam),
                "--order",
                "queryname",
                "-@",
                s_t,
                "-m",
                s_m,
                "-T",
                str(fgumi_tmp),
            ),
            unlink_paths=(raw_mapped_bam,),
        ),
        PipelineStep(
            label="fgumi_zipper_pass1",
            argv=(
                fgumi_bin,
                "zipper",
                "-i",
                str(mapped_qname_bam),
                "-u",
                str(qname_ubam),
                "-r",
                str(ref_fasta),
                "-o",
                str(zipped_bam),
                "-t",
                fg_t,
            ),
            unlink_paths=(mapped_qname_bam, qname_ubam),
        ),
        PipelineStep(
            label="fgumi_sort_template_coord",
            argv=(
                fgumi_bin,
                "sort",
                "-i",
                str(zipped_bam),
                "-o",
                str(tc_sorted_bam),
                "--order",
                "template-coordinate",
                "-@",
                s_t,
                "-m",
                s_m,
                "-T",
                str(fgumi_tmp),
            ),
            unlink_paths=(zipped_bam,),
        ),
        PipelineStep(
            label="fgumi_group_umi",
            argv=(
                fgumi_bin,
                "group",
                "-i",
                str(tc_sorted_bam),
                "-o",
                str(grouped_bam),
                "--strategy",
                group_strategy,
                "--edits",
                "1",
                "--threads",
                fg_gc_t,
                "--max-memory",
                fg_mm,
            ),
            unlink_paths=(tc_sorted_bam,),
        ),
        PipelineStep(
            label=f"fgumi_{consensus_subcmd}_call",
            argv=(
                fgumi_bin,
                consensus_subcmd,
                "-i",
                str(grouped_bam),
                "-o",
                str(cons_ubam),
                "--min-reads",
                str(int(min_reads)),
                "--threads",
                fg_gc_t,
                "--max-memory",
                fg_mm,
            ),
            unlink_paths=(grouped_bam,),
        ),
        PipelineStep(
            label="fgumi_sort_consensus_ubam_qname",
            argv=(
                fgumi_bin,
                "sort",
                "-i",
                str(cons_ubam),
                "-o",
                str(cons_qname_ubam),
                "--order",
                "queryname",
                "-@",
                s_t,
                "-m",
                s_m,
                "-T",
                str(fgumi_tmp),
            ),
            unlink_paths=(cons_ubam,),
        ),
        PipelineStep(
            label="fgumi_fastq_bgzf_pass2",
            argv=(
                fgumi_bin,
                "fastq",
                "-i",
                str(cons_qname_ubam),
                "-o",
                str(cons_fq_gz),
                "-@",
                fg_t,
                "--max-memory",
                fg_mm,
            ),
        ),
        PipelineStep(
            label="bwa_mem_pass2_isolated",
            shell_cmd=bwa_pass2_shell,
            unlink_paths=(cons_fq_gz,),
        ),
        PipelineStep(
            label="fgumi_sort_consensus_mapped_qname",
            argv=(
                fgumi_bin,
                "sort",
                "-i",
                str(cons_raw_mapped_bam),
                "-o",
                str(cons_mapped_qname_bam),
                "--order",
                "queryname",
                "-@",
                s_t,
                "-m",
                s_m,
                "-T",
                str(fgumi_tmp),
            ),
            unlink_paths=(cons_raw_mapped_bam,),
        ),
        PipelineStep(
            label="fgumi_zipper_consensus",
            argv=(
                fgumi_bin,
                "zipper",
                "-i",
                str(cons_mapped_qname_bam),
                "-u",
                str(cons_qname_ubam),
                "-r",
                str(ref_fasta),
                "--tags-to-reverse",
                "Consensus",
                "--tags-to-revcomp",
                "Consensus",
                "-o",
                str(cons_zipped_bam),
                "-t",
                fg_t,
            ),
            unlink_paths=(cons_mapped_qname_bam, cons_qname_ubam),
        ),
        PipelineStep(
            label="fgumi_filter_consensus",
            argv=(
                fgumi_bin,
                "filter",
                "-i",
                str(cons_zipped_bam),
                "-o",
                str(cons_filtered_bam),
                "-r",
                str(ref_fasta),
                "-M",
                str(int(min_reads)),
                "--threads",
                fg_t,
                "--max-memory",
                fg_mm,
            ),
            unlink_paths=(cons_zipped_bam,),
        ),
        PipelineStep(
            label="fgumi_sort_coordinate",
            argv=(
                fgumi_bin,
                "sort",
                "-i",
                str(cons_filtered_bam),
                "-o",
                str(cons_coord_bam),
                "--order",
                "coordinate",
                "-@",
                s_t,
                "-m",
                s_m,
                "-T",
                str(fgumi_tmp),
            ),
            unlink_paths=(cons_filtered_bam,),
        ),
        PipelineStep(
            label="samtools_cram31_encode",
            argv=(
                samtools,
                "view",
                "-@",
                cram_v_t,
                "-T",
                str(ref_fasta),
                "-O",
                "cram,version=3.1,use_tok=0",
                "--write-index",
                "-o",
                str(out_cram),
                str(cons_coord_bam),
            ),
            unlink_paths=(cons_coord_bam,),
        ),
    ]
    return steps


def build_fgumi_serialized_steps(
    *,
    recipe: str,
    sra_path: pathlib.Path,
    work_dir: pathlib.Path,
    ref_fasta: pathlib.Path,
    bwa_prefix: pathlib.Path,
    out_cram: pathlib.Path,
    sample_name: str,
    library_id: str,
    umi_read_structure: str | Sequence[str] | None = None,
    min_reads: int = 1,
    fgumi_bin: str = DEFAULT_FGUMI_BIN,
    env: Mapping[str, str] | None = None,
    thread_plan: RecipeThreadPlan | None = None,
) -> list[PipelineStep]:
    """
    Build complete SRA -> compressed .fq.gz (+ immediate .sra unlink) -> serialized
    native-Rust fgumi consensus -> CRAM 3.1 step sequence with zero uncompressed .fastq.
    """
    plan = thread_plan if thread_plan is not None else solve_recipe_thread_plan(4, 12)
    fasterq = _resolve_tool("fasterq-dump", env)
    sra_tmp = work_dir / "fasterq_tmp"
    demux_pz_flag = f" --pigz-threads {plan.demux_pigz_threads}" if plan.demux_pigz_threads > 0 else ""

    if recipe == "SRA_TECH_FGUMI_SIMPLEX_CRAM":
        r1_gz = work_dir / "00_tech_r1.fq.gz"
        r2_gz = work_dir / "00_tech_r2_umi.fq.gz"
        r3_gz = work_dir / "00_tech_r3.fq.gz"
        demux_shell = (
            f"set -euo pipefail; "
            f"{shlex.quote(fasterq)} {shlex.quote(str(sra_path))} "
            f"--split-spot --include-technical --stdout -m {plan.fasterq_mem_mb}MB --size-check off "
            f"--seq-defline '@$ac.$si/$ri' --qual-defline '+' "
            f"-t {shlex.quote(str(sra_tmp))} -e {plan.dump_threads} | "
            f"{shlex.quote(sys.executable)} {shlex.quote(str(SCRIPT_PATH))} "
            f"_demux-spots-gz --count 3{demux_pz_flag} "
            f"--outputs {shlex.quote(str(r1_gz))} {shlex.quote(str(r2_gz))} {shlex.quote(str(r3_gz))}"
        )
        dump_step = PipelineStep(
            label="fasterq_dump_tech3_to_gz",
            shell_cmd=demux_shell,
            unlink_paths=(sra_path,),
        )
        fq_inputs: Sequence[pathlib.Path] = (r1_gz, r2_gz, r3_gz)
        interleaved = False
    else:
        r1_gz = work_dir / "00_fg_r1.fq.gz"
        r2_gz = work_dir / "00_fg_r2.fq.gz"
        dump_shell = (
            f"set -euo pipefail; "
            f"{shlex.quote(fasterq)} {shlex.quote(str(sra_path))} "
            f"--split-spot --stdout -m {plan.fasterq_mem_mb}MB --size-check off "
            f"--seq-defline '@$ac.$si/$ri' --qual-defline '+' "
            f"-t {shlex.quote(str(sra_tmp))} -e {plan.dump_threads} | "
            f"{shlex.quote(sys.executable)} {shlex.quote(str(SCRIPT_PATH))} "
            f"_demux-spots-gz --count 2{demux_pz_flag} "
            f"--outputs {shlex.quote(str(r1_gz))} {shlex.quote(str(r2_gz))}"
        )
        dump_step = PipelineStep(
            label="fasterq_dump_pair_demux_gz",
            shell_cmd=dump_shell,
            unlink_paths=(sra_path,),
        )
        fq_inputs = (r1_gz, r2_gz)
        interleaved = False

    tail_steps = _build_post_fq_fgumi_steps(
        recipe=recipe,
        fq_inputs=fq_inputs,
        interleaved_input=interleaved,
        work_dir=work_dir,
        ref_fasta=ref_fasta,
        bwa_prefix=bwa_prefix,
        out_cram=out_cram,
        sample_name=sample_name,
        library_id=library_id,
        umi_read_structure=umi_read_structure,
        min_reads=min_reads,
        fgumi_bin=fgumi_bin,
        env=env,
        thread_plan=thread_plan,
    )
    return [dump_step, *tail_steps]


_MARKDUP_ELIGIBLE_RECIPES: frozenset[str] = frozenset(
    {
        "SRA_STREAM_BWA_CRAM",
        "SRA_STREAM_MINIMAP2_SR_CRAM",
        "SRA_HISAT2_CRAM",
        "SRA_SAMDUMP_RX_CRAM",
        "BAM_REHEADER_COLLATE_BWA_CRAM",
    }
)
_MARKDUP_EXCLUDED_LIBRARY_PREPS: frozenset[str] = frozenset(
    {
        "TWO_PRIMER_AMPLICON",
        "CRISPR_AMPLICON",
        "HIFI_SMRTBELL",
        "ONT_LSK114_UL",
    }
)
_MARKDUP_EXCLUDED_DATASETS: frozenset[str] = frozenset(
    {
        "C06-D1",
        "C06-D2",
        "C06-D3",
        "C06-D4",
        "C13-D1",
        "C13-D2",
        "C13-D3",
        "C17-D4",  # Single-end RNA-seq (PE=0.00): 78.7% natural transcripts (Bansal het test), 99.4% ACTB wipeout.
        "C18-D1",
        "C18-D2",
        "HPC-7",
    }
)

# <0.5% dup Element AVITI PCR-free WGS (~100% natural collisions); skip auto-markdup to avoid wasted compute.
_LOW_DUP_AVITI_DATASETS: frozenset[str] = frozenset(
    {
        "C01-D1",
        "C01-D2",
        "C01-D4",
        "C12-D3",
        "C11-D3",
    }
)


_EXTERNAL_AUTO_MARKDUP_RECIPES: frozenset[str] = frozenset(
    {
        "PER_CONTIG_HTTPS_CRAM",
        "DIRECT_CRAM",
        "HTTP_RANGE_EXOME_CRAM_M",
    }
)


def should_auto_markdup_external(
    dataset_id: str,
    recipe: str,
    library_prep: str | None = None,
) -> bool:
    """
    Return True iff an external upstream-aligned CRAM from `recipe` for `dataset_id`
    should be probed for `0x400` and losslessly duplicate-marked (`samtools markdup -S -d 2500`,
    NO `-r`) whenever `0x400 == 0`. Excludes Tier-3 long reads, PCR/CRISPR amplicons,
    UMI-collapsed cohorts, single-end RNA-seq (`C17-D4`), and `<0.5%`-dup Element AVITI
    PCR-free WGS (`C01-D1/D2/D4`, `C12-D3`, `C11-D3`).
    """
    rec = (recipe or "").strip().upper()
    if rec not in _EXTERNAL_AUTO_MARKDUP_RECIPES:
        return False
    prep = (library_prep or "").strip().upper()
    if prep in _MARKDUP_EXCLUDED_LIBRARY_PREPS:
        return False
    ds = (dataset_id or "").strip().upper()
    if ds.startswith(("C05-", "C09-")) or ds in _MARKDUP_EXCLUDED_DATASETS or ds in _LOW_DUP_AVITI_DATASETS:
        return False
    return True


def _probe_and_markdup_cram_if_unmarked(
    cram_path: pathlib.Path,
    *,
    ref_fasta: pathlib.Path,
    work_dir: pathlib.Path,
    env: Mapping[str, str] | None = None,
    supervisor: ProcessGroupSupervisor | None = None,
    thread_plan: RecipeThreadPlan | None = None,
    max_probe_reads: int = 50_000,
) -> tuple[bool, str]:
    """
    Probe up to `max_probe_reads` primary mapped reads (`-F 0x904`) on `cram_path`.
    If any read already carries `0x400` (or no reads are present), leave `cram_path` untouched.
    Otherwise run lossless `collate -u -O | fixmate -m -u | sort -u | markdup -S` (NO `-r`),
    verify `quickcheck`, `.crai > 0`, and `after_total == before_total`, then atomically replace.
    """
    samtools = _resolve_tool("samtools", env)
    probe_cmd = [samtools, "view", "-F", "0x904", "-T", str(ref_fasta), str(cram_path)]
    run_env = dict(env) if env is not None else os.environ.copy()
    proc = subprocess.Popen(
        probe_cmd,
        stdout=subprocess.PIPE,
        stderr=subprocess.DEVNULL,
        text=True,
        env=run_env,
    )
    tot = 0
    dup = 0
    try:
        assert proc.stdout is not None
        for line in proc.stdout:
            parts = line.split("\t", 2)
            if len(parts) < 2:
                continue
            try:
                flag = int(parts[1])
            except ValueError:
                continue
            tot += 1
            if flag & 0x400:
                dup += 1
                break
            if tot >= max_probe_reads:
                break
    finally:
        proc.terminate()
        try:
            proc.wait(timeout=5)
        except Exception:
            proc.kill()

    if tot == 0 or dup > 0:
        return True, "already_marked_upstream"

    threads = thread_plan.sort_threads if thread_plan is not None else max(1, min(8, os.cpu_count() or 2))
    sort_mem_mib = thread_plan.sort_mem_mib if thread_plan is not None else 512

    def _run_checked(argv: Sequence[str], *, shell: bool = False) -> subprocess.CompletedProcess[str]:
        cmd_arg: Any = _wrap_low_priority_cmd(["bash", "-c", argv[0]] if shell else list(argv), env=env)
        if supervisor is not None:
            return supervisor.run(cmd_arg, env=env)
        return subprocess.run(cmd_arg, capture_output=True, text=True, env=run_env, check=False)

    cnt_before = _run_checked([samtools, "view", "-@", str(threads), "-c", "-T", str(ref_fasta), str(cram_path)])
    if cnt_before.returncode != 0:
        return False, f"pre-markdup read count failed: {cnt_before.stderr.strip()[-300:]}"
    try:
        before_total = int(cnt_before.stdout.strip())
    except ValueError:
        return False, f"invalid pre-markdup read count: {cnt_before.stdout.strip()!r}"

    work_dir.mkdir(parents=True, exist_ok=True)
    tmp_col = work_dir / "ext_md_col"
    tmp_sort = work_dir / "ext_md_sort"
    tmp_md = work_dir / "ext_md_tmp"
    md_out = work_dir / f"{cram_path.name}.md.cram"
    md_crai = pathlib.Path(f"{md_out}.crai")
    md_stats = pathlib.Path(f"{cram_path}.markdup.stats.txt")
    md_out.unlink(missing_ok=True)
    md_crai.unlink(missing_ok=True)

    st_q = shlex.quote(samtools)
    ref_q = shlex.quote(str(ref_fasta))
    in_q = shlex.quote(str(cram_path))
    out_q = shlex.quote(str(md_out))
    md_shell = (
        f"set -euo pipefail; "
        f"{st_q} collate -@ {threads} -u -O --reference {ref_q} {in_q} {shlex.quote(str(tmp_col))} | "
        f"{st_q} fixmate -@ {threads} -m -u - - | "
        f"{st_q} sort -@ {threads} -m {sort_mem_mib}M -u -T {shlex.quote(str(tmp_sort))} - | "
        f"{st_q} markdup -@ {threads} -S -d 2500 -f {shlex.quote(str(md_stats))} "
        f"-T {shlex.quote(str(tmp_md))} --reference {ref_q} "
        f"-O cram,version=3.1,use_tok=0 --write-index - {out_q}"
    )
    md_res = _run_checked([md_shell], shell=True)
    if md_res.returncode != 0:
        md_out.unlink(missing_ok=True)
        md_crai.unlink(missing_ok=True)
        return False, f"external markdup failed: {md_res.stderr.strip()[-300:]}"

    qc_res = _run_checked([samtools, "quickcheck", str(md_out)])
    if qc_res.returncode != 0:
        return False, f"external markdup quickcheck failed: {qc_res.stderr.strip()[-200:]}"
    if not md_crai.is_file() or md_crai.stat().st_size <= 0:
        idx_res = _run_checked([samtools, "index", "-@", str(threads), str(md_out), str(md_crai)])
        if idx_res.returncode != 0 or not md_crai.is_file() or md_crai.stat().st_size <= 0:
            return False, f"external markdup index failed: {idx_res.stderr.strip()[-200:]}"

    cnt_after = _run_checked([samtools, "view", "-@", str(threads), "-c", "-T", str(ref_fasta), str(md_out)])
    if cnt_after.returncode != 0:
        return False, f"post-markdup read count failed: {cnt_after.stderr.strip()[-300:]}"
    try:
        after_total = int(cnt_after.stdout.strip())
    except ValueError:
        return False, f"invalid post-markdup read count: {cnt_after.stdout.strip()!r}"
    if after_total != before_total:
        return False, f"external markdup read count mismatch: before={before_total} != after={after_total}"

    dest_crai = pathlib.Path(f"{cram_path}.crai")
    if os.stat(md_out).st_dev == os.stat(cram_path.parent).st_dev:
        os.replace(md_crai, dest_crai)
        os.replace(md_out, cram_path)
    else:
        stage_cram = cram_path.with_name(f".{cram_path.name}.mdstage")
        stage_crai = pathlib.Path(f"{stage_cram}.crai")
        stage_cram.unlink(missing_ok=True)
        stage_crai.unlink(missing_ok=True)
        shutil.copy2(md_out, stage_cram)
        shutil.copy2(md_crai, stage_crai)
        os.replace(stage_crai, dest_crai)
        os.replace(stage_cram, cram_path)
        md_out.unlink(missing_ok=True)
        md_crai.unlink(missing_ok=True)
    return True, f"external_markdup_ok reads={after_total}"


def should_mark_duplicates(
    dataset_id: str,
    recipe: str,
    library_prep: str | None = None,
) -> bool:
    """
    Return True iff an alignment produced by `recipe` for `dataset_id` should receive
    lossless flag-only `samtools fixmate -m` + `samtools markdup -S` (NO `-r`).
    Excludes PCR/CRISPR amplicons, UMI-collapsed `fgumi` recipes, long reads, and
    direct/static/symlinked upstream alignments.
    """
    rec = (recipe or "").strip().upper()
    if rec not in _MARKDUP_ELIGIBLE_RECIPES:
        return False
    prep = (library_prep or "").strip().upper()
    if prep in _MARKDUP_EXCLUDED_LIBRARY_PREPS:
        return False
    ds = (dataset_id or "").strip().upper()
    if ds.startswith(("C05-", "C09-")) or ds in _MARKDUP_EXCLUDED_DATASETS:
        return False
    return True


def build_sra_align_steps(
    *,
    recipe: str,
    sra_path: pathlib.Path,
    work_dir: pathlib.Path,
    ref_fasta: pathlib.Path,
    align_index: pathlib.Path,
    out_cram: pathlib.Path,
    sample_name: str,
    library_id: str,
    paired: bool = True,
    env: Mapping[str, str] | None = None,
    thread_plan: RecipeThreadPlan | None = None,
    mark_duplicates: bool = False,
) -> list[PipelineStep]:
    """
    Build zero-uncompressed-FASTQ streaming SRA -> aligner -> unsorted.bam (+ .sra unlink)
    followed by serialized samtools sort -> CRAM 3.1.
    """
    plan = thread_plan if thread_plan is not None else solve_recipe_thread_plan(4, 12)
    bwa_k_flag = f"-K {plan.bwa_explicit_batch_bases} " if plan.bwa_explicit_batch_bases is not None else ""
    demux_pz_flag = f" --pigz-threads {plan.demux_pigz_threads}" if plan.demux_pigz_threads > 0 else ""

    fasterq = _resolve_tool("fasterq-dump", env)
    samtools = _resolve_tool("samtools", env)
    pigz = _resolve_tool("pigz", env)
    sra_tmp = work_dir / "fasterq_tmp"
    unsorted_bam = work_dir / "01_unsorted.bam"
    sort_tmp = work_dir / "samtools_sort"
    rg_str = f"@RG\\tID:{library_id}\\tSM:{sample_name}\\tLB:{library_id}\\tPL:ILLUMINA"

    steps: list[PipelineStep] = []

    if recipe == "SRA_STREAM_BWA_CRAM":
        bwa = _resolve_tool("bwa", env)
        pe_flag = "-p " if paired else ""
        cleanup_trap = f"rm -rf -- {shlex.quote(str(sra_tmp))}"
        stream_align_shell = (
            f"set -euo pipefail; "
            f"trap {shlex.quote(cleanup_trap)} EXIT; "
            f"{shlex.quote(fasterq)} {shlex.quote(str(sra_path))} --split-spot --stdout -m {plan.fasterq_mem_mb}MB --size-check off "
            f"--seq-defline '@$ac.$si/$ri' --qual-defline '+' -t {shlex.quote(str(sra_tmp))} -e {plan.dump_threads} | "
            f"{shlex.quote(bwa)} mem -t {plan.align_threads} {pe_flag}{bwa_k_flag}-Y -R {shlex.quote(rg_str)} "
            f"{shlex.quote(str(align_index))} - | "
            f"{shlex.quote(samtools)} view -@ {plan.view_threads} -b -1 -o {shlex.quote(str(unsorted_bam))} -"
        )
        steps.append(
            PipelineStep(
                label="sra_bwa_stream_align",
                shell_cmd=stream_align_shell,
                unlink_paths=(sra_path, sra_tmp),
            )
        )

    elif recipe == "SRA_STREAM_MINIMAP2_SR_CRAM":
        mm2 = _resolve_tool("minimap2", env)
        mm2_fq_gz = work_dir / "00_mm2_sr.fq.gz"
        mm2_split_prefix = work_dir / "mm2_sr_split"
        frag_flag = "--frag=yes " if paired else ""
        dump_shell = (
            f"set -euo pipefail; "
            f"{shlex.quote(fasterq)} {shlex.quote(str(sra_path))} --split-spot --stdout -m {plan.fasterq_mem_mb}MB --size-check off "
            f"--seq-defline '@$ac.$si/$ri' --qual-defline '+' -t {shlex.quote(str(sra_tmp))} -e {plan.dump_threads} | "
            f"{shlex.quote(pigz)} -1 -p {plan.pigz_threads} > {shlex.quote(str(mm2_fq_gz))}"
        )
        steps.append(PipelineStep(label="sra_mm2_sr_dump_gz", shell_cmd=dump_shell, unlink_paths=(sra_path,)))
        align_shell = (
            f"set -euo pipefail; "
            f"{shlex.quote(mm2)} -ax sr {frag_flag}--eqx --split-prefix={shlex.quote(str(mm2_split_prefix))} "
            f"-t {plan.minimap2_threads} -I {plan.minimap2_index_size} -K {plan.minimap2_batch_size} -Y -R {shlex.quote(rg_str)} "
            f"{shlex.quote(str(ref_fasta))} {shlex.quote(str(mm2_fq_gz))} | "
            f"{shlex.quote(samtools)} view -@ {plan.view_threads} -b -1 -T {shlex.quote(str(ref_fasta))} -o {shlex.quote(str(unsorted_bam))} -"
        )
        steps.append(PipelineStep(label="sra_mm2_sr_align", shell_cmd=align_shell, unlink_paths=(mm2_fq_gz,)))

    elif recipe == "SRA_MINIMAP2_SPLICE_CRAM":
        mm2 = _resolve_tool("minimap2", env)
        mm2_splice_gz = work_dir / "00_mm2_splice.fq.gz"
        mm2_split_prefix = work_dir / "mm2_sp_split"
        dump_shell = (
            f"set -euo pipefail; "
            f"{shlex.quote(fasterq)} {shlex.quote(str(sra_path))} --split-spot --stdout -m {plan.fasterq_mem_mb}MB --size-check off "
            f"-t {shlex.quote(str(sra_tmp))} -e {plan.dump_threads} | "
            f"{shlex.quote(pigz)} -1 -p {plan.pigz_threads} > {shlex.quote(str(mm2_splice_gz))}"
        )
        steps.append(PipelineStep(label="sra_mm2_splice_dump_gz", shell_cmd=dump_shell, unlink_paths=(sra_path,)))
        align_shell = (
            f"set -euo pipefail; "
            f"{shlex.quote(mm2)} -ax splice:hq -uf --eqx --split-prefix={shlex.quote(str(mm2_split_prefix))} "
            f"-t {plan.minimap2_threads} -I {plan.minimap2_index_size} -K {plan.minimap2_batch_size} -Y -R {shlex.quote(rg_str)} "
            f"{shlex.quote(str(ref_fasta))} {shlex.quote(str(mm2_splice_gz))} | "
            f"{shlex.quote(samtools)} view -@ {plan.view_threads} -b -1 -T {shlex.quote(str(ref_fasta))} -o {shlex.quote(str(unsorted_bam))} -"
        )
        steps.append(PipelineStep(label="sra_mm2_splice_align", shell_cmd=align_shell, unlink_paths=(mm2_splice_gz,)))

    elif recipe == "SRA_HISAT2_CRAM":
        hisat2 = _resolve_tool("hisat2", env)
        ref_fai = pathlib.Path(str(ref_fasta) + ".fai")
        r1_gz = work_dir / "00_rna_1.fq.gz"
        r2_gz = work_dir / "00_rna_2.fq.gz"
        remap_pipe = (
            f"{shlex.quote(sys.executable)} {shlex.quote(str(SCRIPT_PATH))} "
            f"_remap-sam-to-fai --fai {shlex.quote(str(ref_fai))}"
        )
        if paired:
            demux = (
                f"set -euo pipefail; "
                f"{shlex.quote(fasterq)} {shlex.quote(str(sra_path))} --split-spot --stdout -m {plan.fasterq_mem_mb}MB --size-check off "
                f"--seq-defline '@$ac.$si/$ri' --qual-defline '+' -t {shlex.quote(str(sra_tmp))} -e {plan.dump_threads} | "
                f"{shlex.quote(sys.executable)} {shlex.quote(str(SCRIPT_PATH))} "
                f"_demux-spots-gz --count 2{demux_pz_flag} --outputs {shlex.quote(str(r1_gz))} {shlex.quote(str(r2_gz))}"
            )
            steps.append(PipelineStep(label="sra_hisat2_demux_gz", shell_cmd=demux, unlink_paths=(sra_path,)))
            hs_shell = (
                f"set -euo pipefail; "
                f"{shlex.quote(hisat2)} -p {plan.align_threads} --dta --rg-id {shlex.quote(library_id)} --rg SM:{shlex.quote(sample_name)} "
                f"-x {shlex.quote(str(align_index))} -1 {shlex.quote(str(r1_gz))} -2 {shlex.quote(str(r2_gz))} | "
                f"{remap_pipe} | "
                f"{shlex.quote(samtools)} view -@ {plan.view_threads} -b -1 -T {shlex.quote(str(ref_fasta))} -o {shlex.quote(str(unsorted_bam))} -"
            )
            steps.append(PipelineStep(label="hisat2_align_pe", shell_cmd=hs_shell, unlink_paths=(r1_gz, r2_gz)))
        else:
            se_pigz_t = max(4, plan.pigz_threads)
            dump_se = (
                f"set -euo pipefail; "
                f"{shlex.quote(fasterq)} {shlex.quote(str(sra_path))} --split-spot --stdout -m {plan.fasterq_mem_mb}MB --size-check off "
                f"-t {shlex.quote(str(sra_tmp))} -e {plan.dump_threads} | "
                f"{shlex.quote(pigz)} -1 -p {se_pigz_t} > {shlex.quote(str(r1_gz))}"
            )
            steps.append(PipelineStep(label="sra_hisat2_se_gz", shell_cmd=dump_se, unlink_paths=(sra_path,)))
            hs_shell = (
                f"set -euo pipefail; "
                f"{shlex.quote(hisat2)} -p {plan.align_threads} --dta --rg-id {shlex.quote(library_id)} --rg SM:{shlex.quote(sample_name)} "
                f"-x {shlex.quote(str(align_index))} -U {shlex.quote(str(r1_gz))} | "
                f"{remap_pipe} | "
                f"{shlex.quote(samtools)} view -@ {plan.view_threads} -b -1 -T {shlex.quote(str(ref_fasta))} -o {shlex.quote(str(unsorted_bam))} -"
            )
            steps.append(PipelineStep(label="hisat2_align_se", shell_cmd=hs_shell, unlink_paths=(r1_gz,)))

    elif recipe == "SRA_SAMDUMP_RX_CRAM":
        samdump = _resolve_tool("sam-dump", env)
        bwa = _resolve_tool("bwa", env)
        rx_fq_gz = work_dir / "00_samdump_rx.fq.gz"
        col_prefix = work_dir / "collate_rx"
        dump_rx = (
            f"set -euo pipefail; "
            f"{shlex.quote(samdump)} -u {shlex.quote(str(sra_path))} | "
            f"{shlex.quote(samtools)} collate -@ {plan.view_threads} -u -O - {shlex.quote(str(col_prefix))} | "
            f"{shlex.quote(samtools)} fastq -@ {plan.view_threads} -T RX,QX,MI -N -0 /dev/null -s /dev/null - | "
            f"{shlex.quote(pigz)} -1 -p {plan.pigz_threads} > {shlex.quote(str(rx_fq_gz))}"
        )
        steps.append(PipelineStep(label="samdump_rx_to_gz", shell_cmd=dump_rx, unlink_paths=(sra_path,)))
        align_rx = (
            f"set -euo pipefail; "
            f"{shlex.quote(pigz)} -dc {shlex.quote(str(rx_fq_gz))} | "
            f"{shlex.quote(bwa)} mem -t {plan.align_threads} -p -C {bwa_k_flag}-Y -R {shlex.quote(rg_str)} {shlex.quote(str(align_index))} - | "
            f"{shlex.quote(samtools)} view -@ {plan.view_threads} -b -1 -o {shlex.quote(str(unsorted_bam))} -"
        )
        steps.append(PipelineStep(label="bwa_mem_rx_tags", shell_cmd=align_rx, unlink_paths=(rx_fq_gz,)))
    else:
        raise ValueError(f"Unsupported SRA alignment recipe: {recipe}")

    if mark_duplicates:
        md_stats = pathlib.Path(f"{out_cram}.markdup.stats.txt")
        md_tmp = work_dir / "markdup_tmp"
        markdup_shell = (
            f"set -euo pipefail; "
            f"{shlex.quote(samtools)} fixmate -@ {plan.view_threads} -m -u {shlex.quote(str(unsorted_bam))} - | "
            f"{shlex.quote(samtools)} sort -@ {plan.sort_threads} -m {plan.sort_mem_mib}M "
            f"-u -T {shlex.quote(str(sort_tmp))} - | "
            f"{shlex.quote(samtools)} markdup -@ {plan.sort_threads} -S -d 2500 -f {shlex.quote(str(md_stats))} "
            f"-T {shlex.quote(str(md_tmp))} --reference {shlex.quote(str(ref_fasta))} "
            f"-O cram,version=3.1,use_tok=0 --write-index - {shlex.quote(str(out_cram))}"
        )
        steps.append(
            PipelineStep(
                label="samtools_fixmate_sort_markdup_cram31",
                shell_cmd=markdup_shell,
                unlink_paths=(unsorted_bam,),
            )
        )
    else:
        steps.append(
            PipelineStep(
                label="samtools_sort_cram31",
                argv=(
                    samtools,
                    "sort",
                    "-@",
                    str(plan.sort_threads),
                    "-m",
                    f"{plan.sort_mem_mib}M",
                    "-T",
                    str(sort_tmp),
                    "-O",
                    "cram,version=3.1,use_tok=0",
                    "--reference",
                    str(ref_fasta),
                    "--write-index",
                    "-o",
                    str(out_cram),
                    str(unsorted_bam),
                ),
                unlink_paths=(unsorted_bam,),
            )
        )
    return steps


def execute_serialized_steps(
    steps: Sequence[PipelineStep],
    work_dir: pathlib.Path,
    env: Mapping[str, str] | None = None,
    supervisor: ProcessGroupSupervisor | None = None,
    event_log: list[tuple[str, float, float]] | None = None,
    qos_probe_fn: Callable[[], MediaQoSSnapshot] | None = None,
    qos_sleep_fn: Callable[[float], None] | None = None,
    on_qos_pause: Callable[[str, StudyNetworkQoSBudget, MediaQoSSnapshot], None] | None = None,
    ignore_blackout: bool = False,
) -> tuple[bool, str]:
    """Execute PipelineSteps one at a time, yielding on PAUSED_MEDIA_QOS between steps and unlinking intermediates."""
    work_dir.mkdir(parents=True, exist_ok=True)
    (work_dir / "fgumi_spill").mkdir(parents=True, exist_ok=True)
    (work_dir / "fasterq_tmp").mkdir(parents=True, exist_ok=True)
    sup = supervisor or ProcessGroupSupervisor()

    for step in steps:
        wait_for_media_qos_clear(
            probe_fn=qos_probe_fn,
            sleep_fn=qos_sleep_fn,
            on_pause=(
                (lambda b, s, lbl=step.label: on_qos_pause(lbl, b, s))
                if on_qos_pause is not None
                else None
            ),
            ignore_blackout=ignore_blackout,
        )
        t_start = time.monotonic()
        cmd: Sequence[str] = step.argv if step.argv is not None else ("bash", "-c", step.shell_cmd or "")
        res = sup.run(cmd, env=env)
        t_end = time.monotonic()
        if event_log is not None:
            event_log.append((step.label, t_start, t_end))
        if res.returncode != 0:
            _remove_path_and_aria2(work_dir / "fasterq_tmp")
            return False, f"step {step.label} failed (rc={res.returncode}): {res.stderr.strip()[-400:]}"
        for p in step.unlink_paths:
            _remove_path_and_aria2(p)
    return True, "OK"


def _ensure_ref_with_dict(
    ref_fasta: pathlib.Path,
    work_dir: pathlib.Path,
    env: Mapping[str, str] | None = None,
) -> pathlib.Path:
    """Ensure a FASTA reference has a companion .dict file required by `fgumi zipper`."""
    stem_dict = ref_fasta.with_suffix(".dict")
    full_dict = pathlib.Path(str(ref_fasta) + ".dict")
    if stem_dict.exists() or full_dict.exists():
        return ref_fasta
    work_dir.mkdir(parents=True, exist_ok=True)
    linked_ref = work_dir / ref_fasta.name
    if not linked_ref.exists():
        os.symlink(ref_fasta.resolve(), linked_ref)
    fai_src = pathlib.Path(str(ref_fasta) + ".fai")
    linked_fai = pathlib.Path(str(linked_ref) + ".fai")
    if fai_src.exists() and not linked_fai.exists():
        os.symlink(fai_src.resolve(), linked_fai)
    samtools = _resolve_tool("samtools", env)
    dict_res = subprocess.run(
        [samtools, "dict", str(linked_ref)],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        env=dict(env) if env is not None else None,
        check=False,
    )
    if dict_res.returncode == 0:
        linked_ref.with_suffix(".dict").write_text(dict_res.stdout, encoding="utf-8")
        pathlib.Path(str(linked_ref) + ".dict").write_text(dict_res.stdout, encoding="utf-8")
    return linked_ref


def run_fgumi_from_interleaved_fq_gz(
    *,
    recipe: str,
    interleaved_fq_gz: pathlib.Path,
    work_dir: pathlib.Path,
    ref_fasta: pathlib.Path,
    bwa_prefix: pathlib.Path,
    out_cram: pathlib.Path,
    sample_name: str,
    library_id: str,
    umi_read_structure: str | Sequence[str] | None = None,
    min_reads: int = 1,
    fgumi_bin: str = DEFAULT_FGUMI_BIN,
    env: Mapping[str, str] | None = None,
    supervisor: ProcessGroupSupervisor | None = None,
    event_log: list[tuple[str, float, float]] | None = None,
) -> tuple[bool, str]:
    """Execute serialized native-Rust fgumi consensus calling from a compressed .fq.gz."""
    work_dir.mkdir(parents=True, exist_ok=True)
    out_cram.parent.mkdir(parents=True, exist_ok=True)
    staged_fq = work_dir / "00_input.fq.gz"
    if interleaved_fq_gz.resolve() != staged_fq.resolve():
        shutil.copy2(interleaved_fq_gz, staged_fq)
    ref_with_dict = _ensure_ref_with_dict(ref_fasta, work_dir / "ref_dict", env=env)
    steps = _build_post_fq_fgumi_steps(
        recipe=recipe,
        fq_inputs=(staged_fq,),
        interleaved_input=True,
        work_dir=work_dir,
        ref_fasta=ref_with_dict,
        bwa_prefix=bwa_prefix,
        out_cram=out_cram,
        sample_name=sample_name,
        library_id=library_id,
        umi_read_structure=umi_read_structure,
        min_reads=min_reads,
        fgumi_bin=fgumi_bin,
        env=env,
    )
    return execute_serialized_steps(steps, work_dir=work_dir, env=env, supervisor=supervisor, event_log=event_log)


def _parse_spot_header_index(header_line: bytes) -> tuple[str, int] | None:
    """Parse '@<spot_key>/<ri>' from fasterq-dump deflines, returning (spot_key, ri) or None."""
    tok = header_line.decode("ascii", errors="replace").strip().split()[0]
    if not tok.startswith("@") or "/" not in tok:
        return None
    spot_key, suffix = tok[1:].rsplit("/", 1)
    if not spot_key or not suffix.isdigit():
        return None
    ri = int(suffix)
    if ri < 1:
        return None
    return spot_key, ri


def _demux_spots_to_gzip(
    spot_count: int,
    out_paths: Sequence[pathlib.Path],
    in_stream: io.BufferedIOBase | Any | None = None,
    *,
    pigz_threads: int = 0,
    env: Mapping[str, str] | None = None,
) -> int:
    """Stream 4-line FASTQ records into N gzipped files with spot-ID synchronization and zero disk temp."""
    if len(out_paths) != spot_count or spot_count < 1:
        raise ValueError(f"Expected {spot_count} outputs, got {len(out_paths)}")
    src = in_stream if in_stream is not None else sys.stdin.buffer
    pz_t = max(0, int(pigz_threads))
    pigz_bin = (
        shutil.which("pigz", path=(env or os.environ).get("PATH")) or shutil.which("pigz")
        if pz_t > 0
        else None
    )
    pigz_procs: list[subprocess.Popen[bytes]] = []
    out_raw_fhs: list[Any] = []
    if pigz_bin is not None:
        proc_env = dict(env) if env is not None else None
        try:
            for p in out_paths:
                ofh = open(p, "wb")
                out_raw_fhs.append(ofh)
                proc = subprocess.Popen(
                    [pigz_bin, "-1", "-p", str(pz_t), "-c"],
                    stdin=subprocess.PIPE,
                    stdout=ofh,
                    stderr=subprocess.PIPE,
                    env=proc_env,
                )
                pigz_procs.append(proc)
            handles: list[Any] = [proc.stdin for proc in pigz_procs]
        except Exception:
            for proc in pigz_procs:
                try:
                    proc.kill()
                    proc.wait(timeout=5)
                except Exception:
                    pass
            for ofh in out_raw_fhs:
                try:
                    ofh.close()
                except Exception:
                    pass
            raise
    else:
        handles = [gzip.open(p, "wb", compresslevel=1) for p in out_paths]

    body_exc: BaseException | None = None
    try:
        total_records = 0
        emitted_tuples = 0
        spot_mode: bool | None = None
        cur_spot: str | None = None
        spot_buf: dict[int, tuple[bytes, bytes, bytes, bytes]] = {}

        def _flush_spot() -> None:
            nonlocal emitted_tuples
            if not spot_buf:
                return
            if all(
                idx in spot_buf and len(spot_buf[idx][1].strip()) > 0
                for idx in range(1, spot_count + 1)
            ):
                for idx in range(1, spot_count + 1):
                    fh = handles[idx - 1]
                    for part in spot_buf[idx]:
                        fh.write(part)
                emitted_tuples += 1
            spot_buf.clear()

        while True:
            l1 = src.readline()
            if not l1:
                break
            l2 = src.readline()
            l3 = src.readline()
            l4 = src.readline()
            if not l4:
                raise RuntimeError("Truncated 4-line FASTQ record on stdin during spot demux")
            if spot_mode is None:
                spot_mode = _parse_spot_header_index(l1) is not None
            if spot_mode:
                parsed = _parse_spot_header_index(l1)
                if parsed is None:
                    raise RuntimeError(f"Mixed spot-suffixed and unsuffixed FASTQ headers: {l1!r}")
                skey, ri = parsed
                if cur_spot is not None and skey != cur_spot:
                    _flush_spot()
                cur_spot = skey
                if 1 <= ri <= spot_count and ri not in spot_buf:
                    spot_buf[ri] = (l1, l2, l3, l4)
            else:
                fh = handles[total_records % spot_count]
                fh.write(l1)
                fh.write(l2)
                fh.write(l3)
                fh.write(l4)
                if (total_records + 1) % spot_count == 0:
                    emitted_tuples += 1
            total_records += 1

        if spot_mode:
            _flush_spot()
            if total_records > 0 and emitted_tuples == 0:
                raise RuntimeError(
                    f"Zero complete {spot_count}-read spots found across {total_records} FASTQ records"
                )
        elif total_records % spot_count != 0:
            raise RuntimeError(
                f"Unbalanced FASTQ stream: {total_records} records not divisible by spot_count={spot_count}"
            )
    except BaseException as exc:
        body_exc = exc
        raise
    finally:
        for fh in handles:
            if fh is not None:
                try:
                    fh.close()
                except Exception:
                    pass
        pigz_errs: list[str] = []
        for idx, proc in enumerate(pigz_procs):
            err_b = b""
            try:
                if proc.stderr is not None:
                    err_b = proc.stderr.read()
                    proc.stderr.close()
                rc = proc.wait()
                if rc != 0:
                    pigz_errs.append(f"pigz[{idx}] rc={rc}: {err_b.decode('utf-8', errors='replace').strip()[:200]}")
            except Exception as exc:
                pigz_errs.append(f"pigz[{idx}] wait error: {exc}")
        for ofh in out_raw_fhs:
            try:
                ofh.close()
            except Exception:
                pass
        if body_exc is None and pigz_errs:
            raise RuntimeError("; ".join(pigz_errs))
    return 0


def _validate_fastq_4lines(
    h: bytes,
    seq: bytes,
    plus: bytes,
    qual: bytes,
    pair_idx: int,
    mate_label: str,
) -> tuple[bytes, bytes, bytes, bytes]:
    """Validate one 4-line FASTQ read record and ensure trailing newlines."""
    if not h or not seq or not plus or not qual:
        raise RuntimeError(f"Truncated 4-line FASTQ record at pair {pair_idx} ({mate_label})")
    if not h.startswith(b"@"):
        raise RuntimeError(
            f"Invalid FASTQ header (missing '@') at pair {pair_idx} ({mate_label}): {h[:40]!r}"
        )
    if not plus.startswith(b"+"):
        raise RuntimeError(
            f"Invalid FASTQ separator (missing '+') at pair {pair_idx} ({mate_label}): {plus[:40]!r}"
        )
    seq_body = seq.rstrip(b"\r\n")
    qual_body = qual.rstrip(b"\r\n")
    if len(seq_body) != len(qual_body):
        raise RuntimeError(
            f"Truncated or mismatched FASTQ seq/qual lengths ({len(seq_body)} != {len(qual_body)}) "
            f"at pair {pair_idx} ({mate_label})"
        )
    if len(seq_body) == 0 and not qual.endswith(b"\n"):
        raise RuntimeError(f"Truncated empty FASTQ quality line at pair {pair_idx} ({mate_label})")
    h_out = h if h.endswith(b"\n") else (h + b"\n")
    seq_out = seq if seq.endswith(b"\n") else (seq + b"\n")
    plus_out = plus if plus.endswith(b"\n") else (plus + b"\n")
    qual_out = qual if qual.endswith(b"\n") else (qual + b"\n")
    return h_out, seq_out, plus_out, qual_out


def _split_interleaved_fq_to_gzip(
    *,
    pairs_per_chunk: int,
    out_dir: pathlib.Path,
    done_sentinel: pathlib.Path,
    in_stream: io.BufferedIOBase | Any | None = None,
    pigz_threads: int = 0,
    verify_pair_ids: bool = False,
    env: Mapping[str, str] | None = None,
) -> dict[str, Any]:
    """
    Stream interleaved paired FASTQ from stdin (8 lines = 1 pair = 2 reads of 4 lines each)
    into compressed `chunk_000.fq.gz`, `chunk_001.fq.gz`, ... via `pigz -1 -p P` (or `gzip`
    fallback) using `.tmp` + atomic `os.replace` per chunk.
    Fails closed on truncated records, odd read counts, or 0 pairs, and atomically writes
    `done_sentinel` JSON ONLY on clean EOF.
    """
    ppc = int(pairs_per_chunk)
    if ppc < 1:
        raise ValueError(f"--pairs-per-chunk must be >= 1, got {pairs_per_chunk}")
    pz_t = max(0, int(pigz_threads))
    src = in_stream if in_stream is not None else sys.stdin.buffer

    out_dir.mkdir(parents=True, exist_ok=True)
    done_sentinel.parent.mkdir(parents=True, exist_ok=True)
    done_sentinel.unlink(missing_ok=True)
    for stale in list(out_dir.glob("chunk_*.fq.gz*")) + list(out_dir.glob(".chunk_*.fq.gz*")):
        _remove_path_and_aria2(stale)

    search_path = env.get("PATH", "") if env is not None else os.environ.get("PATH")
    pigz_bin = shutil.which("pigz", path=search_path) if pz_t > 0 else None
    proc_env = dict(env) if env is not None else None

    cur_chunk_idx = 0
    cur_chunk_pairs = 0
    cur_stem: str | None = None
    cur_final_path: pathlib.Path | None = None
    cur_tmp_path: pathlib.Path | None = None
    cur_raw_fh: Any | None = None
    cur_pigz_proc: subprocess.Popen[bytes] | None = None
    cur_gz_fh: Any | None = None
    cur_writer: Any | None = None
    write_buf: list[bytes] = []
    buffered_pairs = 0
    chunks_meta: list[dict[str, Any]] = []
    total_pairs = 0

    def _open_chunk(idx: int) -> None:
        nonlocal cur_stem, cur_final_path, cur_tmp_path, cur_raw_fh, cur_pigz_proc, cur_gz_fh, cur_writer
        cur_stem = f"chunk_{idx:03d}"
        cur_final_path = out_dir / f"{cur_stem}.fq.gz"
        cur_tmp_path = out_dir / f"{cur_stem}.fq.gz.tmp"
        _remove_path_and_aria2(cur_tmp_path)
        _remove_path_and_aria2(cur_final_path)
        cur_raw_fh = open(cur_tmp_path, "wb")
        if pigz_bin is not None:
            cur_pigz_proc = subprocess.Popen(
                [pigz_bin, "-1", "-p", str(pz_t), "-c"],
                stdin=subprocess.PIPE,
                stdout=cur_raw_fh,
                stderr=subprocess.PIPE,
                env=proc_env,
            )
            cur_writer = cur_pigz_proc.stdin
        else:
            cur_gz_fh = gzip.GzipFile(filename="", mode="wb", fileobj=cur_raw_fh, compresslevel=1)
            cur_writer = cur_gz_fh

    def _flush_write_buf() -> None:
        nonlocal buffered_pairs
        if write_buf and cur_writer is not None:
            cur_writer.write(b"".join(write_buf))
            write_buf.clear()
            buffered_pairs = 0

    def _commit_chunk() -> None:
        nonlocal cur_chunk_idx, cur_chunk_pairs, cur_stem, cur_final_path, cur_tmp_path
        nonlocal cur_raw_fh, cur_pigz_proc, cur_gz_fh, cur_writer
        if cur_writer is None or cur_tmp_path is None or cur_final_path is None or cur_stem is None:
            return
        _flush_write_buf()
        if cur_pigz_proc is not None:
            proc = cur_pigz_proc
            cur_pigz_proc = None
            cur_writer = None
            if proc.stdin is not None:
                proc.stdin.close()
            err_b = b""
            if proc.stderr is not None:
                err_b = proc.stderr.read()
                proc.stderr.close()
            rc = proc.wait()
            if cur_raw_fh is not None:
                cur_raw_fh.flush()
                os.fsync(cur_raw_fh.fileno())
                cur_raw_fh.close()
                cur_raw_fh = None
            if rc != 0:
                raise RuntimeError(
                    f"pigz failed on {cur_stem} (rc={rc}): "
                    f"{err_b.decode('utf-8', errors='replace').strip()[:200]}"
                )
        else:
            assert cur_gz_fh is not None
            cur_gz_fh.close()
            cur_gz_fh = None
            cur_writer = None
            if cur_raw_fh is not None:
                cur_raw_fh.flush()
                os.fsync(cur_raw_fh.fileno())
                cur_raw_fh.close()
                cur_raw_fh = None

        if not cur_tmp_path.is_file() or cur_tmp_path.stat().st_size <= 0:
            raise RuntimeError(f"Empty or missing compressed FASTQ temp chunk: {cur_tmp_path}")
        os.replace(cur_tmp_path, cur_final_path)
        chunks_meta.append(
            {
                "stem": cur_stem,
                "filename": cur_final_path.name,
                "pairs": cur_chunk_pairs,
            }
        )
        cur_stem = None
        cur_final_path = None
        cur_tmp_path = None
        cur_chunk_pairs = 0
        cur_chunk_idx += 1

    try:
        while True:
            l1 = src.readline()
            if not l1:
                break
            l2 = src.readline()
            l3 = src.readline()
            l4 = src.readline()
            r1_lines = _validate_fastq_4lines(l1, l2, l3, l4, total_pairs, "R1")

            l5 = src.readline()
            if not l5:
                raise RuntimeError(
                    f"Odd FASTQ read count on stdin: unpaired trailing read after {total_pairs} pair(s)"
                )
            l6 = src.readline()
            l7 = src.readline()
            l8 = src.readline()
            r2_lines = _validate_fastq_4lines(l5, l6, l7, l8, total_pairs, "R2")

            if verify_pair_ids:
                id1 = r1_lines[0].split(None, 1)[0]
                id2 = r2_lines[0].split(None, 1)[0]
                if not (id1.endswith(b"/1") and id2.endswith(b"/2") and id1[:-2] == id2[:-2]):
                    raise RuntimeError(
                        f"Mismatched interleaved pair IDs at pair {total_pairs}: {id1!r} vs {id2!r}"
                    )

            if cur_writer is None:
                _open_chunk(cur_chunk_idx)
            assert cur_writer is not None
            write_buf.extend((*r1_lines, *r2_lines))
            buffered_pairs += 1
            total_pairs += 1
            cur_chunk_pairs += 1
            if cur_chunk_pairs >= ppc:
                _commit_chunk()
            elif buffered_pairs >= 2048:
                _flush_write_buf()

        if total_pairs <= 0:
            raise RuntimeError("Zero paired FASTQ records read from stdin")

        if cur_writer is not None:
            _commit_chunk()

        sentinel_payload: dict[str, Any] = {
            "chunk_count": len(chunks_meta),
            "pair_count": total_pairs,
            "total_pairs": total_pairs,
            "pairs_per_chunk": ppc,
            "chunks": [c["stem"] for c in chunks_meta],
            "chunk_files": [c["filename"] for c in chunks_meta],
            "chunk_pairs": {c["stem"]: c["pairs"] for c in chunks_meta},
        }
        _atomic_write_json(done_sentinel, sentinel_payload)
        return sentinel_payload
    except BaseException:
        write_buf.clear()
        if cur_pigz_proc is not None:
            try:
                if cur_pigz_proc.stdin is not None:
                    cur_pigz_proc.stdin.close()
            except Exception:
                pass
            try:
                cur_pigz_proc.kill()
                cur_pigz_proc.wait(timeout=5)
            except Exception:
                pass
            try:
                if cur_pigz_proc.stderr is not None:
                    cur_pigz_proc.stderr.close()
            except Exception:
                pass
        if cur_gz_fh is not None:
            try:
                cur_gz_fh.close()
            except Exception:
                pass
        if cur_raw_fh is not None:
            try:
                cur_raw_fh.close()
            except Exception:
                pass
        if cur_tmp_path is not None:
            _remove_path_and_aria2(cur_tmp_path)
        done_sentinel.unlink(missing_ok=True)
        raise


def _item_resume_dir(tmp_dir: pathlib.Path, item_id: str) -> pathlib.Path:
    """Return deterministic persistent resume work directory `tmp_dir / f'resume_{safe_item_id}'`."""
    safe_iid = re.sub(r"[^A-Za-z0-9_.-]+", "_", str(item_id))
    return tmp_dir / f"resume_{safe_iid}"


def _run_resume_dir(
    item_resume_dir: pathlib.Path,
    acc_idx: int,
    acc: str,
    total_accs: int,
) -> pathlib.Path:
    """Return per-accession resume directory (flat `resume_<item_id>` when single-run; sub-dir when multi-run)."""
    if total_accs <= 1:
        return item_resume_dir
    safe_acc = re.sub(r"[^A-Za-z0-9_.-]+", "_", str(acc))
    return item_resume_dir / f"run_{acc_idx:03d}_{safe_acc}"


def _cram_passes_quickcheck(
    cram_path: pathlib.Path,
    samtools: str,
    env: Mapping[str, str] | None,
    supervisor: ProcessGroupSupervisor,
) -> bool:
    """Return True iff `cram_path` is a non-empty regular file passing `samtools quickcheck`."""
    if not cram_path.is_file():
        return False
    try:
        if cram_path.stat().st_size <= 0:
            return False
    except OSError:
        return False
    qc = supervisor.run([samtools, "quickcheck", str(cram_path)], env=env)
    return qc.returncode == 0


def _load_valid_split_done(
    split_done_path: pathlib.Path,
    chunks_dir: pathlib.Path,
    samtools: str,
    env: Mapping[str, str] | None,
    supervisor: ProcessGroupSupervisor,
) -> dict[str, Any] | None:
    """
    Validate `.split_done` JSON and verify every listed `chunk_NNN` has either a
    `samtools quickcheck`-verified `chunk_NNN.cram` or a non-empty `chunk_NNN.fq.gz`.
    """
    if not split_done_path.is_file() or not chunks_dir.is_dir():
        return None
    try:
        raw = json.loads(split_done_path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None
    if not isinstance(raw, dict):
        return None
    try:
        chunk_count = int(raw.get("chunk_count") or 0)
        pair_val = raw.get("pair_count") if raw.get("pair_count") is not None else raw.get("total_pairs")
        pair_count = int(pair_val or 0)
    except (TypeError, ValueError):
        return None
    if chunk_count < 1 or pair_count < 1:
        return None

    raw_chunks = raw.get("chunks")
    if isinstance(raw_chunks, list) and raw_chunks:
        chunks = [str(x).strip() for x in raw_chunks if str(x).strip()]
    else:
        chunks = [f"chunk_{idx:03d}" for idx in range(chunk_count)]

    if len(chunks) != chunk_count:
        return None

    for stem in chunks:
        if not re.fullmatch(r"chunk_\d+", stem):
            return None
        cram_p = chunks_dir / f"{stem}.cram"
        fq_p = chunks_dir / f"{stem}.fq.gz"
        if _cram_passes_quickcheck(cram_p, samtools, env, supervisor):
            continue
        try:
            if fq_p.is_file() and fq_p.stat().st_size > 0:
                continue
        except OSError:
            pass
        return None

    normalized = dict(raw)
    normalized["chunk_count"] = chunk_count
    normalized["pair_count"] = pair_count
    normalized["total_pairs"] = pair_count
    normalized["chunks"] = chunks
    return normalized


def _has_existing_chunk_crams(
    chunks_dir: pathlib.Path,
    samtools: str,
    env: Mapping[str, str] | None,
    supervisor: ProcessGroupSupervisor,
) -> bool:
    """Return True if `chunks_dir` already holds at least one valid `chunk_*.cram`."""
    if not chunks_dir.is_dir():
        return False
    for cram_p in sorted(chunks_dir.glob("chunk_*.cram")):
        if _cram_passes_quickcheck(cram_p, samtools, env, supervisor):
            return True
    return False


def _is_reusable_sra_archive(
    sra_path: pathlib.Path,
    *,
    expected_sra_md5: str | None = None,
    expected_sra_bytes: int | None = None,
    vdb_val: str | None = None,
    env: Mapping[str, str] | None = None,
    supervisor: ProcessGroupSupervisor | None = None,
) -> bool:
    """
    Verify an existing `resume_<item_id>/<acc>.sra` is a complete, non-partial archive
    (not a `.part`, no `.aria2` sidecar, > 0 bytes, optional size/MD5 match, and passes
    `vdb-validate` when present on PATH).
    """
    if sra_path.name.endswith((".part", ".aria2")) or sra_path.is_symlink() or not sra_path.is_file():
        return False
    if pathlib.Path(f"{sra_path}.aria2").exists():
        return False
    try:
        st = sra_path.stat()
        sz = st.st_size
        mtime_ns = st.st_mtime_ns
    except OSError:
        return False
    if sz <= 0:
        return False
    if expected_sra_bytes is not None and int(expected_sra_bytes) > 0 and sz != int(expected_sra_bytes):
        return False
    if expected_sra_md5:
        try:
            if compute_file_md5(sra_path).lower() != str(expected_sra_md5).lower():
                return False
        except OSError:
            return False
    if vdb_val is not None:
        vdb_stamp = pathlib.Path(f"{sra_path}.vdb_ok")
        if vdb_stamp.is_file():
            try:
                meta = json.loads(vdb_stamp.read_text(encoding="utf-8"))
                if (
                    isinstance(meta, dict)
                    and meta.get("size") == sz
                    and meta.get("mtime_ns") == mtime_ns
                ):
                    return True
            except (OSError, json.JSONDecodeError, ValueError):
                pass
        sup = supervisor or ProcessGroupSupervisor()
        vr = sup.run([vdb_val, str(sra_path)], env=env)
        if vr.returncode != 0:
            vdb_stamp.unlink(missing_ok=True)
            return False
        _atomic_write_json(vdb_stamp, {"size": sz, "mtime_ns": mtime_ns})
    return True


def _probe_fasterq_chunk_split_eligible(
    *,
    sra_path: pathlib.Path,
    fasterq_tmp: pathlib.Path,
    fq_threads: int,
    fq_mem_arg: str,
    fq_buf_arg: str,
    fq_cache_arg: str,
    env: Mapping[str, str] | None,
    supervisor: ProcessGroupSupervisor,
) -> str | None:
    """
    Probe whether `fasterq-dump` can safely stream 2x paired biological reads from `sra_path`
    via `--size-check only -x`. Returns resolved `fasterq-dump` binary path when eligible,
    else `None` (caller falls back to `sam-dump`).
    """
    search_path = env.get("PATH", "") if env is not None else os.environ.get("PATH")
    fasterq_bin = shutil.which("fasterq-dump", path=search_path)
    if fasterq_bin is None:
        return None
    fasterq_tmp.parent.mkdir(parents=True, exist_ok=True)
    shutil.rmtree(fasterq_tmp, ignore_errors=True)
    try:
        res = supervisor.run(
            [
                fasterq_bin,
                str(sra_path),
                "--split-spot",
                "--stdout",
                "--size-check",
                "only",
                "-x",
                "-e",
                str(fq_threads),
                "-m",
                fq_mem_arg,
                "-b",
                fq_buf_arg,
                "-c",
                fq_cache_arg,
                "-t",
                str(fasterq_tmp),
            ],
            env=env,
        )
    finally:
        shutil.rmtree(fasterq_tmp, ignore_errors=True)
    if res.returncode != 0:
        return None
    combined = f"{res.stdout}\n{res.stderr}"
    m_bio = re.search(r"SEQ\.avg_bio_reads_per_spot\s*=\s*([0-9.]+)", combined)
    if m_bio is not None and abs(float(m_bio.group(1)) - 2.0) >= 1e-9:
        return None
    m_tech = re.search(r"SEQ\.avg_tech_reads_per_spot\s*=\s*([0-9.]+)", combined)
    if m_tech is not None and abs(float(m_tech.group(1))) >= 1e-9:
        return None
    return fasterq_bin


def run_chunked_sra_bwa_cram(
    *,
    sra_path: pathlib.Path | None,
    resume_dir: pathlib.Path,
    ref_fasta: pathlib.Path,
    align_index: pathlib.Path,
    out_cram: pathlib.Path,
    sample_name: str,
    library_id: str,
    preserve_rx_tags: bool = False,
    expected_sq_md5: Mapping[str, str] | None = None,
    env: Mapping[str, str] | None = None,
    supervisor: ProcessGroupSupervisor | None = None,
    thread_plan: RecipeThreadPlan | None = None,
    event_log: list[tuple[str, float, float]] | None = None,
    qos_probe_fn: Callable[[], MediaQoSSnapshot] | None = None,
    qos_sleep_fn: Callable[[float], None] | None = None,
    on_qos_pause: Callable[[str, StudyNetworkQoSBudget, MediaQoSSnapshot], None] | None = None,
    ignore_blackout: bool = False,
    mark_duplicates: bool = False,
) -> tuple[bool, str, int]:
    """
    Execute Spot-preemption-resilient, disk-bounded chunked paired-end `SRA_STREAM_BWA_CRAM`
    or `SRA_SAMDUMP_RX_CRAM` (`preserve_rx_tags=True`, propagating `RX,QX,MI` tags via `-T`/`-C`):
      Phase A: `sam-dump -u | samtools view -u -F 0x900 | samtools collate -u -O | samtools fastq [-T RX,QX,MI] -N -0 /dev/null -s /dev/null | _split-interleaved-fq-gz`,
               committing `chunks/.split_done` only after clean pipeline exit and unlinking `<sra>` + `<col_prefix>*`.
      Phase B: For each `chunk_NNN` in `.split_done`, skip if `chunk_NNN.cram` passes `samtools quickcheck`;
               else align (`bwa mem -p [-C]`)+sort to `chunk_NNN.cram.tmp`, `samtools quickcheck`, `os.replace` to `chunk_NNN.cram`,
               and unlink `chunk_NNN.fq.gz` + `<chunk_sort_tmp>*`.
      Phase C: Index single chunk or `samtools merge -c -p -O cram,version=3.1,use_tok=0 --reference <ref> --write-index`
               multi-chunks into `.tmp`, verify via `validate_cram_or_bam`, atomically commit `.crai` + `.cram`,
               and remove `resume_dir`.
    """
    plan = thread_plan if thread_plan is not None else solve_recipe_thread_plan(4, 12)
    sup = supervisor or ProcessGroupSupervisor()
    samtools = _resolve_tool("samtools", env)
    bwa_mem2_sel = _resolve_bwa_mem2_for_chunked(align_index, env)
    if bwa_mem2_sel is not None:
        aligner_bin, effective_align_index = bwa_mem2_sel
    else:
        aligner_bin, effective_align_index = _resolve_tool("bwa", env), align_index
    search_path = env.get("PATH", "") if env is not None else os.environ.get("PATH")
    pigz_found = shutil.which("pigz", path=search_path)
    decomp_cmd = (
        f"{shlex.quote(pigz_found)} -dc"
        if pigz_found
        else f"{shlex.quote(_resolve_tool('gzip', env))} -dc"
    )

    resume_dir.mkdir(parents=True, exist_ok=True)
    chunks_dir = resume_dir / "chunks"
    chunks_dir.mkdir(parents=True, exist_ok=True)
    split_done_path = chunks_dir / ".split_done"
    split_pending_path = chunks_dir / ".split_done.pending"
    col_prefix = resume_dir / "collate_sra"
    fasterq_tmp = resume_dir / "fasterq_tmp"

    # Phase A: Split SRA into bounded compressed interleaved FASTQ chunks if .split_done is absent/invalid
    split_meta = _load_valid_split_done(split_done_path, chunks_dir, samtools, env, sup)
    if split_meta is None:
        if sra_path is None or not sra_path.is_file() or sra_path.stat().st_size <= 0:
            return False, f"missing SRA archive for chunked split: {sra_path}", 0

        shutil.rmtree(chunks_dir, ignore_errors=True)
        chunks_dir.mkdir(parents=True, exist_ok=True)
        for stale_col in resume_dir.glob("collate_sra*"):
            _remove_path_and_aria2(stale_col)
        shutil.rmtree(fasterq_tmp, ignore_errors=True)

        pairs_per_chunk = _resolve_large_sra_pairs_per_chunk(env)
        pz_t = max(1, int(plan.pigz_threads))
        v_t = int(plan.view_threads)

        wait_for_media_qos_clear(
            probe_fn=qos_probe_fn,
            sleep_fn=qos_sleep_fn,
            on_pause=(
                (lambda b, s: on_qos_pause("sra_chunked_split_fq_gz", b, s))
                if on_qos_pause is not None
                else None
            ),
            ignore_blackout=ignore_blackout,
        )

        fq_threads = min(16, max(int(plan.dump_threads), int(plan.threads) // 2))
        fq_total_budget_mib = max(256, min(16 * 1024, int(int(plan.mem_gib) * 1024 * 0.15)))
        fq_per_thread_mib = max(100, min(1024, fq_total_budget_mib // max(1, fq_threads)))
        fq_mem_arg = (
            f"{fq_per_thread_mib // 1024}G"
            if fq_per_thread_mib >= 1024 and fq_per_thread_mib % 1024 == 0
            else f"{fq_per_thread_mib}M"
        )
        fq_buf_arg = "4M" if int(plan.mem_gib) >= 32 else "1M"
        fq_cache_arg = "50M" if int(plan.mem_gib) >= 32 else "10M"

        fasterq_bin: str | None = None
        if not preserve_rx_tags:
            fasterq_bin = _probe_fasterq_chunk_split_eligible(
                sra_path=sra_path,
                fasterq_tmp=fasterq_tmp,
                fq_threads=fq_threads,
                fq_mem_arg=fq_mem_arg,
                fq_buf_arg=fq_buf_arg,
                fq_cache_arg=fq_cache_arg,
                env=env,
                supervisor=sup,
            )

        used_fasterq = False
        res_a: subprocess.CompletedProcess[str] | None = None
        t_a0 = time.monotonic()

        if fasterq_bin is not None:
            cleanup_trap = f"rm -rf -- {shlex.quote(str(fasterq_tmp))}"
            fasterq_phase_a_shell = (
                f"set -uo pipefail; "
                f"trap {shlex.quote(cleanup_trap)} EXIT; "
                f"{shlex.quote(fasterq_bin)} {shlex.quote(str(sra_path))} "
                f"--split-spot --stdout -m {fq_mem_arg} -b {fq_buf_arg} -c {fq_cache_arg} "
                f"--size-check off --seq-defline '@$ac.$si/$ri' --qual-defline '+' "
                f"-t {shlex.quote(str(fasterq_tmp))} -e {fq_threads} | "
                f"{shlex.quote(sys.executable)} {shlex.quote(str(SCRIPT_PATH))} _split-interleaved-fq-gz "
                f"--verify-pair-ids --pairs-per-chunk {pairs_per_chunk} --pigz-threads {pz_t} "
                f"--out-dir {shlex.quote(str(chunks_dir))} "
                f"--done-sentinel {shlex.quote(str(split_pending_path))}; "
                f"ps=(\"${{PIPESTATUS[@]}}\"); "
                f"if [ \"${{ps[0]}}\" -eq 130 ] || [ \"${{ps[0]}}\" -eq 143 ]; then exit \"${{ps[0]}}\"; fi; "
                f"if [ \"${{ps[1]}}\" -eq 130 ] || [ \"${{ps[1]}}\" -eq 143 ]; then exit \"${{ps[1]}}\"; fi; "
                f"if [ \"${{ps[0]}}\" -ne 0 ] && [ \"${{ps[0]}}\" -ne 141 ]; then exit \"${{ps[0]}}\"; fi; "
                f"exit \"${{ps[1]}}\""
            )
            sup.register_temp_path(split_pending_path)
            try:
                res_a = sup.run(_wrap_low_priority_cmd(["bash", "-c", fasterq_phase_a_shell], env=env), env=env)
            finally:
                sup.unregister_temp_path(split_pending_path)
                shutil.rmtree(fasterq_tmp, ignore_errors=True)

            if res_a.returncode == 0:
                used_fasterq = True
            elif res_a.returncode in (130, 143, -2, -15):
                _remove_path_and_aria2(split_pending_path)
                _remove_path_and_aria2(split_done_path)
                shutil.rmtree(chunks_dir, ignore_errors=True)
                shutil.rmtree(fasterq_tmp, ignore_errors=True)
                for stale_col in resume_dir.glob("collate_sra*"):
                    _remove_path_and_aria2(stale_col)
                return (
                    False,
                    f"step sra_chunked_split_fq_gz failed (rc={res_a.returncode}): {res_a.stderr.strip()[-400:]}",
                    0,
                )
            else:
                print(
                    f"WARNING: fasterq-dump chunk split failed (rc={res_a.returncode}) for {sra_path.name}; "
                    f"falling back to sam-dump: {res_a.stderr.strip()[-300:]}",
                    file=sys.stderr,
                )
                _remove_path_and_aria2(split_pending_path)
                shutil.rmtree(chunks_dir, ignore_errors=True)
                shutil.rmtree(fasterq_tmp, ignore_errors=True)
                chunks_dir.mkdir(parents=True, exist_ok=True)
                res_a = None

        if res_a is None:
            samdump = _resolve_tool("sam-dump", env)
            fastq_tag_flag = "-T RX,QX,MI " if preserve_rx_tags else ""
            phase_a_shell = (
                f"set -euo pipefail; "
                f"{shlex.quote(samdump)} -u {shlex.quote(str(sra_path))} | "
                f"{shlex.quote(samtools)} view -@ {v_t} -u -F 0x900 - | "
                f"{shlex.quote(samtools)} collate -@ {v_t} -u -O - {shlex.quote(str(col_prefix))} | "
                f"{shlex.quote(samtools)} fastq -@ {v_t} {fastq_tag_flag}-N -0 /dev/null -s /dev/null - | "
                f"{shlex.quote(sys.executable)} {shlex.quote(str(SCRIPT_PATH))} _split-interleaved-fq-gz "
                f"--pairs-per-chunk {pairs_per_chunk} --pigz-threads {pz_t} "
                f"--out-dir {shlex.quote(str(chunks_dir))} "
                f"--done-sentinel {shlex.quote(str(split_pending_path))}"
            )
            sup.register_temp_path(split_pending_path)
            try:
                res_a = sup.run(_wrap_low_priority_cmd(["bash", "-c", phase_a_shell], env=env), env=env)
            finally:
                sup.unregister_temp_path(split_pending_path)

        t_a1 = time.monotonic()
        if event_log is not None:
            event_log.append(("sra_chunked_split_fq_gz", t_a0, t_a1))

        if res_a.returncode != 0:
            _remove_path_and_aria2(split_pending_path)
            _remove_path_and_aria2(split_done_path)
            shutil.rmtree(chunks_dir, ignore_errors=True)
            shutil.rmtree(fasterq_tmp, ignore_errors=True)
            for stale_col in resume_dir.glob("collate_sra*"):
                _remove_path_and_aria2(stale_col)
            return (
                False,
                f"step sra_chunked_split_fq_gz failed (rc={res_a.returncode}): {res_a.stderr.strip()[-400:]}",
                0,
            )

        if not split_pending_path.is_file():
            shutil.rmtree(fasterq_tmp, ignore_errors=True)
            for stale_col in resume_dir.glob("collate_sra*"):
                _remove_path_and_aria2(stale_col)
            return False, "step sra_chunked_split_fq_gz did not produce pending sentinel", 0

        os.replace(split_pending_path, split_done_path)
        split_meta = _load_valid_split_done(split_done_path, chunks_dir, samtools, env, sup)
        if split_meta is None:
            _remove_path_and_aria2(split_done_path)
            shutil.rmtree(fasterq_tmp, ignore_errors=True)
            for stale_col in resume_dir.glob("collate_sra*"):
                _remove_path_and_aria2(stale_col)
            return False, "step sra_chunked_split_fq_gz produced invalid .split_done metadata", 0

        _remove_path_and_aria2(sra_path)
        pathlib.Path(f"{sra_path}.vdb_ok").unlink(missing_ok=True)
        shutil.rmtree(fasterq_tmp, ignore_errors=True)
        for stale_col in resume_dir.glob("collate_sra*"):
            _remove_path_and_aria2(stale_col)
        _ = used_fasterq
    else:
        if sra_path is not None and sra_path.exists():
            _remove_path_and_aria2(sra_path)
        if sra_path is not None:
            pathlib.Path(f"{sra_path}.vdb_ok").unlink(missing_ok=True)
        shutil.rmtree(fasterq_tmp, ignore_errors=True)
        for stale_col in resume_dir.glob("collate_sra*"):
            _remove_path_and_aria2(stale_col)

    # Phase B: Per-chunk BWA-MEM alignment + coordinate CRAM 3.1 sort with resume skip
    bwa_c_flag = "-C " if preserve_rx_tags else ""
    bwa_k_flag = f"-K {plan.bwa_explicit_batch_bases} " if plan.bwa_explicit_batch_bases is not None else ""
    rg_str = f"@RG\\tID:{library_id}\\tSM:{sample_name}\\tLB:{library_id}\\tPL:ILLUMINA"
    chunk_stems: list[str] = list(split_meta["chunks"])
    chunk_crams: list[pathlib.Path] = []

    for chunk_stem in chunk_stems:
        chunk_fq = chunks_dir / f"{chunk_stem}.fq.gz"
        chunk_cram = chunks_dir / f"{chunk_stem}.cram"
        chunk_cram_tmp = chunks_dir / f"{chunk_stem}.cram.tmp"
        chunk_sort_tmp = chunks_dir / f"sort_{chunk_stem}"

        if _cram_passes_quickcheck(chunk_cram, samtools, env, sup):
            if chunk_fq.exists():
                _remove_path_and_aria2(chunk_fq)
            if chunk_cram_tmp.exists():
                _remove_path_and_aria2(chunk_cram_tmp)
            for stale_st in chunks_dir.glob(f"sort_{chunk_stem}*"):
                _remove_path_and_aria2(stale_st)
            if event_log is not None:
                now_m = time.monotonic()
                event_log.append((f"sra_bwa_chunk_resume_skip_{chunk_stem}", now_m, now_m))
            chunk_crams.append(chunk_cram)
            continue

        if chunk_cram.exists():
            _remove_path_and_aria2(chunk_cram)
        _remove_path_and_aria2(chunk_cram_tmp)
        for stale_st in chunks_dir.glob(f"sort_{chunk_stem}*"):
            _remove_path_and_aria2(stale_st)

        if not chunk_fq.is_file() or chunk_fq.stat().st_size <= 0:
            return False, f"missing FASTQ chunk {chunk_fq} for unaligned {chunk_stem}", 0

        step_lbl = f"sra_bwa_chunk_align_{chunk_stem}"
        wait_for_media_qos_clear(
            probe_fn=qos_probe_fn,
            sleep_fn=qos_sleep_fn,
            on_pause=(
                (lambda b, s, lbl=step_lbl: on_qos_pause(lbl, b, s))
                if on_qos_pause is not None
                else None
            ),
            ignore_blackout=ignore_blackout,
        )

        fixmate_pipe = (
            f"{shlex.quote(samtools)} fixmate -@ {plan.view_threads} -m -u - - | "
            if mark_duplicates
            else ""
        )
        chunk_shell = (
            f"set -euo pipefail; "
            f"{decomp_cmd} {shlex.quote(str(chunk_fq))} | "
            f"{shlex.quote(aligner_bin)} mem -t {plan.align_threads} -p {bwa_c_flag}{bwa_k_flag}-Y -R {shlex.quote(rg_str)} "
            f"{shlex.quote(str(effective_align_index))} - | "
            f"{fixmate_pipe}"
            f"{shlex.quote(samtools)} sort -@ {plan.sort_threads} -m {plan.sort_mem_mib}M "
            f"-T {shlex.quote(str(chunk_sort_tmp))} -O cram,version=3.1,use_tok=0 "
            f"--reference {shlex.quote(str(ref_fasta))} -o {shlex.quote(str(chunk_cram_tmp))} -"
        )
        t_b0 = time.monotonic()
        sup.register_temp_path(chunk_cram_tmp)
        try:
            res_b = sup.run(_wrap_low_priority_cmd(["bash", "-c", chunk_shell], env=env), env=env)
        finally:
            sup.unregister_temp_path(chunk_cram_tmp)
        t_b1 = time.monotonic()
        if event_log is not None:
            event_log.append((step_lbl, t_b0, t_b1))

        if res_b.returncode != 0:
            _remove_path_and_aria2(chunk_cram_tmp)
            for stale_st in chunks_dir.glob(f"sort_{chunk_stem}*"):
                _remove_path_and_aria2(stale_st)
            return (
                False,
                f"step {step_lbl} failed (rc={res_b.returncode}): {res_b.stderr.strip()[-400:]}",
                0,
            )

        if not _cram_passes_quickcheck(chunk_cram_tmp, samtools, env, sup):
            _remove_path_and_aria2(chunk_cram_tmp)
            for stale_st in chunks_dir.glob(f"sort_{chunk_stem}*"):
                _remove_path_and_aria2(stale_st)
            return False, f"samtools quickcheck failed on {chunk_cram_tmp.name}", 0

        os.replace(chunk_cram_tmp, chunk_cram)
        _remove_path_and_aria2(chunk_fq)
        for stale_st in chunks_dir.glob(f"sort_{chunk_stem}*"):
            _remove_path_and_aria2(stale_st)
        chunk_crams.append(chunk_cram)

    # Phase C: Finalize single chunk or merge >= 2 chunks into out_cram + .crai, validate, commit, and remove resume_dir
    out_cram.parent.mkdir(parents=True, exist_ok=True)
    out_crai = pathlib.Path(f"{out_cram}.crai")
    wait_for_media_qos_clear(
        probe_fn=qos_probe_fn,
        sleep_fn=qos_sleep_fn,
        on_pause=(
            (lambda b, s: on_qos_pause("sra_bwa_chunk_finalize", b, s))
            if on_qos_pause is not None
            else None
        ),
        ignore_blackout=ignore_blackout,
    )

    if len(chunk_crams) == 1 and not mark_duplicates:
        only_cram = chunk_crams[0]
        only_crai = pathlib.Path(f"{only_cram}.crai")
        _remove_path_and_aria2(only_crai)
        t_c0 = time.monotonic()
        sup.register_temp_path(only_crai)
        try:
            idx_res = sup.run(
                _wrap_low_priority_cmd(
                    [samtools, "index", "-@", str(plan.sort_threads), str(only_cram), str(only_crai)],
                    env=env,
                ),
                env=env,
            )
        finally:
            sup.unregister_temp_path(only_crai)
        t_c1 = time.monotonic()
        if event_log is not None:
            event_log.append(("sra_bwa_chunk_index_single", t_c0, t_c1))

        if idx_res.returncode != 0 or not only_crai.is_file() or only_crai.stat().st_size <= 0:
            _remove_path_and_aria2(only_crai)
            return (
                False,
                f"samtools index failed on single chunk (rc={idx_res.returncode}): {idx_res.stderr.strip()[-300:]}",
                0,
            )
        v_ok, v_msg = validate_cram_or_bam(
            only_cram,
            expected_sq_md5=expected_sq_md5,
            min_mapped_reads=1,
            env=env,
        )
        if not v_ok:
            _remove_path_and_aria2(only_crai)
            return False, v_msg, 0

        sz = only_cram.stat().st_size + only_crai.stat().st_size
        os.replace(only_crai, out_crai)
        os.replace(only_cram, out_cram)
        shutil.rmtree(resume_dir, ignore_errors=True)
        return True, v_msg, sz

    out_cram_tmp = resume_dir / f"{out_cram.name}.tmp"
    out_crai_tmp = pathlib.Path(f"{out_cram_tmp}.crai")
    _remove_path_and_aria2(out_cram_tmp)
    if mark_duplicates:
        md_stats = pathlib.Path(f"{out_cram}.markdup.stats.txt")
        md_tmp = resume_dir / "markdup_tmp"
        if len(chunk_crams) == 1:
            md_shell = (
                f"set -euo pipefail; "
                f"{shlex.quote(samtools)} markdup -@ {plan.sort_threads} -S -d 2500 "
                f"-f {shlex.quote(str(md_stats))} -T {shlex.quote(str(md_tmp))} "
                f"--reference {shlex.quote(str(ref_fasta))} -O cram,version=3.1,use_tok=0 "
                f"--write-index {shlex.quote(str(chunk_crams[0]))} {shlex.quote(str(out_cram_tmp))}"
            )
            c_evt = "sra_bwa_chunk_markdup_single"
        else:
            quoted_chunks = " ".join(shlex.quote(str(c)) for c in chunk_crams)
            md_shell = (
                f"set -euo pipefail; "
                f"{shlex.quote(samtools)} merge -c -p -@ {plan.sort_threads} -u -o - "
                f"--reference {shlex.quote(str(ref_fasta))} {quoted_chunks} | "
                f"{shlex.quote(samtools)} markdup -@ {plan.sort_threads} -S -d 2500 "
                f"-f {shlex.quote(str(md_stats))} -T {shlex.quote(str(md_tmp))} "
                f"--reference {shlex.quote(str(ref_fasta))} -O cram,version=3.1,use_tok=0 "
                f"--write-index - {shlex.quote(str(out_cram_tmp))}"
            )
            c_evt = "sra_bwa_chunk_merge_markdup_cram31"
        t_c0 = time.monotonic()
        sup.register_temp_path(out_cram_tmp)
        try:
            merge_res = sup.run(_wrap_low_priority_cmd(["bash", "-c", md_shell], env=env), env=env)
            if merge_res.returncode == 0 and (not out_crai_tmp.is_file() or out_crai_tmp.stat().st_size <= 0):
                idx_res = sup.run(
                    _wrap_low_priority_cmd(
                        [samtools, "index", "-@", str(plan.sort_threads), str(out_cram_tmp), str(out_crai_tmp)],
                        env=env,
                    ),
                    env=env,
                )
                if idx_res.returncode != 0:
                    _remove_path_and_aria2(out_cram_tmp)
                    return (
                        False,
                        f"samtools index fallback after markdup failed: {idx_res.stderr.strip()[-300:]}",
                        0,
                    )
        finally:
            sup.unregister_temp_path(out_cram_tmp)
        t_c1 = time.monotonic()
        if event_log is not None:
            event_log.append((c_evt, t_c0, t_c1))
    else:
        merge_argv = [
            samtools,
            "merge",
            "-c",
            "-p",
            "-@",
            str(plan.sort_threads),
            "-O",
            "cram,version=3.1,use_tok=0",
            "--reference",
            str(ref_fasta),
            "--write-index",
            "-o",
            str(out_cram_tmp),
            *(str(c) for c in chunk_crams),
        ]
        t_c0 = time.monotonic()
        sup.register_temp_path(out_cram_tmp)
        try:
            merge_res = sup.run(_wrap_low_priority_cmd(merge_argv, env=env), env=env)
            if merge_res.returncode == 0 and (not out_crai_tmp.is_file() or out_crai_tmp.stat().st_size <= 0):
                idx_res = sup.run(
                    _wrap_low_priority_cmd(
                        [samtools, "index", "-@", str(plan.sort_threads), str(out_cram_tmp), str(out_crai_tmp)],
                        env=env,
                    ),
                    env=env,
                )
                if idx_res.returncode != 0:
                    _remove_path_and_aria2(out_cram_tmp)
                    return (
                        False,
                        f"samtools index fallback after merge failed: {idx_res.stderr.strip()[-300:]}",
                        0,
                    )
        finally:
            sup.unregister_temp_path(out_cram_tmp)
        t_c1 = time.monotonic()
        if event_log is not None:
            event_log.append(("sra_bwa_chunk_merge_cram31", t_c0, t_c1))

    if merge_res.returncode != 0 or not out_cram_tmp.is_file() or not out_crai_tmp.is_file():
        _remove_path_and_aria2(out_cram_tmp)
        return (
            False,
            f"samtools merge failed (rc={merge_res.returncode}): {merge_res.stderr.strip()[-300:]}",
            0,
        )

    v_ok, v_msg = validate_cram_or_bam(
        out_cram_tmp,
        expected_sq_md5=expected_sq_md5,
        min_mapped_reads=1,
        env=env,
    )
    if not v_ok:
        _remove_path_and_aria2(out_cram_tmp)
        return False, v_msg, 0

    sz = out_cram_tmp.stat().st_size + out_crai_tmp.stat().st_size
    os.replace(out_crai_tmp, out_crai)
    os.replace(out_cram_tmp, out_cram)
    shutil.rmtree(resume_dir, ignore_errors=True)
    return True, v_msg, sz


def build_ensembl_to_fai_contig_map(fai_path: pathlib.Path) -> dict[str, int]:
    """Load target reference FASTA .fai contig -> length table."""
    fai_lens: dict[str, int] = {}
    with open(fai_path, "r", encoding="utf-8") as fh:
        for line in fh:
            if not line.strip():
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 2:
                fai_lens[parts[0]] = int(parts[1])
    return fai_lens


def _resolve_ensembl_contig(sn: str, ln_opt: int | None, fai_lens: Mapping[str, int]) -> str | None:
    """Resolve an Ensembl/HISAT2 contig name to its length-verified target .fai contig name."""
    if sn in fai_lens and (ln_opt is None or fai_lens[sn] == ln_opt):
        return sn
    chr_sn = f"chr{sn}"
    if chr_sn in fai_lens and (ln_opt is None or fai_lens[chr_sn] == ln_opt):
        return chr_sn
    if sn == "MT" and "chrM" in fai_lens and (ln_opt is None or fai_lens["chrM"] == ln_opt):
        return "chrM"
    if "." in sn:
        acc_tok = sn.replace(".", "v")
        matches = [
            c
            for c, clen in fai_lens.items()
            if (c == acc_tok or f"_{acc_tok}_" in c or c.endswith(f"_{acc_tok}"))
            and (ln_opt is None or clen == ln_opt)
        ]
        if len(matches) == 1:
            return matches[0]
    return None


def _remap_sam_stream_to_fai(
    fai_path: pathlib.Path,
    in_stream: Any | None = None,
    out_stream: Any | None = None,
) -> int:
    """Stream SAM from Ensembl contig names (e.g. HISAT2 grch38_snp_tran) to target .fai contigs."""
    fai_lens = build_ensembl_to_fai_contig_map(fai_path)
    src = in_stream if in_stream is not None else sys.stdin
    dst = out_stream if out_stream is not None else sys.stdout
    contig_map: dict[str, str] = {}

    for raw_line in src:
        if raw_line.startswith("@"):
            if raw_line.startswith("@SQ\t"):
                parts = raw_line.rstrip("\r\n").split("\t")
                sn: str | None = None
                ln_opt: int | None = None
                sn_idx: int | None = None
                for idx, tok in enumerate(parts[1:], start=1):
                    if tok.startswith("SN:"):
                        sn = tok[3:]
                        sn_idx = idx
                    elif tok.startswith("LN:") and tok[3:].isdigit():
                        ln_opt = int(tok[3:])
                if sn is None or sn_idx is None:
                    continue
                target_sn = _resolve_ensembl_contig(sn, ln_opt, fai_lens)
                if target_sn is None:
                    continue
                contig_map[sn] = target_sn
                parts[sn_idx] = f"SN:{target_sn}"
                dst.write("\t".join(parts) + "\n")
            else:
                dst.write(raw_line)
            continue

        fields = raw_line.rstrip("\r\n").split("\t")
        if len(fields) < 11:
            dst.write(raw_line)
            continue

        flag = int(fields[1])
        rname = fields[2]
        rnext = fields[6]

        if rname == "*":
            mapped_rname: str | None = "*"
        else:
            mapped_rname = contig_map.get(rname) or _resolve_ensembl_contig(rname, None, fai_lens)
            if mapped_rname is not None:
                contig_map[rname] = mapped_rname

        if mapped_rname is None:
            if flag & 0x900:
                continue
            flag = (flag | 0x4) & ~0x2
            fields[1] = str(flag)
            fields[2] = "*"
            fields[3] = "0"
            fields[4] = "0"
            fields[5] = "*"
            fields[8] = "0"
        else:
            fields[2] = mapped_rname

        if rnext == "*":
            pass
        elif rnext == "=":
            if mapped_rname is None or mapped_rname == "*":
                flag = (int(fields[1]) | 0x8) & ~0x2
                fields[1] = str(flag)
                fields[6] = "*"
                fields[7] = "0"
                fields[8] = "0"
        else:
            mapped_rnext = contig_map.get(rnext) or _resolve_ensembl_contig(rnext, None, fai_lens)
            if mapped_rnext is not None:
                contig_map[rnext] = mapped_rnext
            if mapped_rnext is None:
                flag = (int(fields[1]) | 0x8) & ~0x2
                fields[1] = str(flag)
                fields[6] = "*"
                fields[7] = "0"
                fields[8] = "0"
            else:
                fields[6] = "=" if (mapped_rnext == fields[2] and fields[2] != "*") else mapped_rnext

        if len(fields) > 11:
            new_tags: list[str] = []
            for tag in fields[11:]:
                if tag.startswith("SA:Z:"):
                    kept_sa: list[str] = []
                    for entry in tag[5:].split(";"):
                        if not entry:
                            continue
                        sa_cols = entry.split(",")
                        if sa_cols:
                            sa_ctg = contig_map.get(sa_cols[0]) or _resolve_ensembl_contig(
                                sa_cols[0], None, fai_lens
                            )
                            if sa_ctg is not None:
                                sa_cols[0] = sa_ctg
                                kept_sa.append(",".join(sa_cols))
                    if kept_sa:
                        new_tags.append("SA:Z:" + ";".join(kept_sa) + ";")
                else:
                    new_tags.append(tag)
            fields = fields[:11] + new_tags

        dst.write("\t".join(fields) + "\n")
    return 0


def _resolve_aria2_runtime_dir(
    part_path: pathlib.Path,
    env: Mapping[str, str] | None = None,
) -> pathlib.Path:
    """Resolve a 0700 runtime directory strictly under /mnt/media_backups/ for ephemeral 0600 aria2 RPC configs."""
    src_env = env or os.environ
    for cand_raw in (
        src_env.get("XDG_RUNTIME_DIR"),
        str(pathlib.Path(src_env["XDG_CONFIG_HOME"]).parent / "xdg_runtime")
        if src_env.get("XDG_CONFIG_HOME")
        else None,
        str(pathlib.Path(src_env["STUDY_CACHE_DIR"]) / "xdg_runtime")
        if src_env.get("STUDY_CACHE_DIR")
        else None,
    ):
        if cand_raw:
            try:
                rt = validate_media_backups_path(cand_raw, label="XDG_RUNTIME_DIR")
                rt.mkdir(parents=True, exist_ok=True)
                try:
                    os.chmod(rt, 0o700)
                except OSError:
                    pass
                return rt
            except ValueError:
                continue

    part_parent = validate_media_backups_path(part_path.parent, label="aria2_runtime_dir")
    part_parent.mkdir(parents=True, exist_ok=True)
    return part_parent


def _aria2_jsonrpc_call(
    rpc_port: int,
    rpc_secret: str,
    method: str,
    params: Sequence[Any] = (),
    timeout_sec: float = 2.0,
) -> dict[str, Any] | None:
    """Invoke aria2c loopback 127.0.0.1 JSON-RPC bypassing any HTTP proxy env vars."""
    payload = json.dumps(
        {
            "jsonrpc": "2.0",
            "id": "vrd",
            "method": method,
            "params": [f"token:{rpc_secret}", *params],
        }
    ).encode("utf-8")
    req = urllib.request.Request(
        f"http://127.0.0.1:{int(rpc_port)}/jsonrpc",
        data=payload,
        headers={"Content-Type": "application/json"},
        method="POST",
    )
    opener = urllib.request.build_opener(urllib.request.ProxyHandler({}))
    try:
        with opener.open(req, timeout=float(timeout_sec)) as resp:
            raw = resp.read().decode("utf-8", errors="replace")
        parsed = json.loads(raw)
        return parsed if isinstance(parsed, dict) else None
    except (urllib.error.URLError, TimeoutError, OSError, ValueError):
        return None


def _run_aria2_with_live_qos(
    *,
    aria2_bin: str,
    url: str,
    part_path: pathlib.Path,
    conns: str,
    initial_rate_mbps: int,
    max_rate_mbps: int,
    qos_ctrl: QoSHysteresisController,
    probe_fn: Callable[[], MediaQoSSnapshot],
    ignore_blackout: bool,
    qos_poll_sec: float,
    env: Mapping[str, str] | None,
    supervisor: ProcessGroupSupervisor,
) -> tuple[bool, str]:
    """
    Run aria2c with an ephemeral 0600 RPC conf file in $STUDY_CACHE_DIR/xdg_runtime/
    (zero CLI secret leak) and a 5s loopback JSON-RPC watcher updating
    `max-overall-download-limit` mid-download without aborting the transfer.
    """
    runtime_dir = _resolve_aria2_runtime_dir(part_path, env)
    rpc_secret = secrets.token_hex(24)
    with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as sock:
        sock.bind(("127.0.0.1", 0))
        rpc_port = int(sock.getsockname()[1])

    conf_path = runtime_dir / f"aria2_rpc_{os.getpid()}_{secrets.token_hex(6)}.conf"
    conf_body = (
        "enable-rpc=true\n"
        "rpc-listen-all=false\n"
        f"rpc-listen-port={rpc_port}\n"
        f"rpc-secret={rpc_secret}\n"
    ).encode("ascii")

    fd = os.open(str(conf_path), os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o600)
    try:
        os.write(fd, conf_body)
    finally:
        os.close(fd)
    try:
        os.chmod(conf_path, 0o600)
    except OSError:
        pass

    supervisor.register_temp_path(conf_path)
    aria_cmd = [
        aria2_bin,
        f"--conf-path={conf_path}",
        f"--stop-with-process={os.getpid()}",
        "--allow-overwrite=true",
        "--auto-file-renaming=false",
        "--continue=true",
        "-x",
        conns,
        "-s",
        conns,
        f"--max-overall-download-limit={int(initial_rate_mbps)}M",
        f"--user-agent={USER_AGENT}",
        "--file-allocation=none",
        "--connect-timeout=30",
        "--timeout=60",
        "--retry-wait=5",
        "--max-tries=10",
        "--console-log-level=warn",
        "--summary-interval=0",
        "-d",
        str(part_path.parent),
        "-o",
        part_path.name,
        url,
    ]
    aria_ctrl = pathlib.Path(str(part_path) + ".aria2")
    proc: subprocess.Popen[Any] | None = None
    stderr_chunks: list[str] = []

    try:
        proc = supervisor.popen(
            aria_cmd,
            env=dict(env) if env is not None else None,
            stdout=subprocess.DEVNULL,
            stderr=subprocess.PIPE,
            text=True,
        )

        def _drain_stderr(stream: Any) -> None:
            try:
                for chunk in stream:
                    if len(stderr_chunks) < 64:
                        stderr_chunks.append(chunk)
            except Exception:
                pass

        err_thread = threading.Thread(target=_drain_stderr, args=(proc.stderr,), daemon=True)
        err_thread.start()

        current_rate = int(initial_rate_mbps)
        poll_interval = max(0.05, float(qos_poll_sec))
        stat_poll_interval = min(1.0, max(0.2, poll_interval))
        tick_sleep = min(0.2, max(0.05, poll_interval / 2.0))
        last_qos_check = time.monotonic()
        last_stat_check = last_qos_check
        stopped_items: list[dict[str, Any]] | None = None

        while proc.poll() is None:
            now_mono = time.monotonic()
            if (now_mono - last_qos_check) >= poll_interval:
                last_qos_check = now_mono
                snap = probe_fn()
                if ignore_blackout and snap.in_maintenance_blackout:
                    snap = dataclasses.replace(snap, in_maintenance_blackout=False)
                new_budget = qos_ctrl.update(solve_study_network_qos(snap), now_mono=now_mono)
                new_rate = max(1, min(int(max_rate_mbps), int(new_budget.download_mb_s)))
                if new_rate != current_rate:
                    upd_res = _aria2_jsonrpc_call(
                        rpc_port,
                        rpc_secret,
                        "aria2.changeGlobalOption",
                        [{"max-overall-download-limit": f"{new_rate}M"}],
                    )
                    if isinstance(upd_res, dict) and upd_res.get("result") == "OK":
                        current_rate = new_rate

            if (now_mono - last_stat_check) >= stat_poll_interval:
                last_stat_check = now_mono
                stat_res = _aria2_jsonrpc_call(rpc_port, rpc_secret, "aria2.getGlobalStat")
                if isinstance(stat_res, dict) and isinstance(stat_res.get("result"), dict):
                    gstat = stat_res["result"]
                    num_active = _safe_int_qos(gstat.get("numActive"), 0)
                    num_waiting = _safe_int_qos(gstat.get("numWaiting"), 0)
                    num_stopped = _safe_int_qos(gstat.get("numStopped"), 0)
                    if num_active == 0 and num_waiting == 0 and num_stopped >= 1:
                        ts_res = _aria2_jsonrpc_call(rpc_port, rpc_secret, "aria2.tellStopped", [0, 10])
                        if isinstance(ts_res, dict) and isinstance(ts_res.get("result"), list):
                            stopped_items = [x for x in ts_res["result"] if isinstance(x, dict)]
                        _aria2_jsonrpc_call(rpc_port, rpc_secret, "aria2.forceShutdown")
                        try:
                            proc.wait(timeout=8.0)
                        except subprocess.TimeoutExpired:
                            try:
                                os.killpg(os.getpgid(proc.pid), signal.SIGTERM)
                            except OSError:
                                pass
                            try:
                                proc.wait(timeout=2.0)
                            except subprocess.TimeoutExpired:
                                pass
                        break

            time.sleep(tick_sleep)

        err_thread.join(timeout=1.0)
        if stopped_items is not None:
            dl_ok = bool(stopped_items) and all(
                str(it.get("status", "")).lower() == "complete"
                and str(it.get("errorCode", "0")) in ("0", "")
                for it in stopped_items
            )
            if dl_ok and part_path.exists() and not aria_ctrl.exists():
                return True, "aria2c OK"
            err_msg = "; ".join(
                f"code={it.get('errorCode')} {it.get('errorMessage', '')}".strip() for it in stopped_items
            )
            return False, f"aria2c RPC stopped with error: {err_msg}"

        if proc.returncode == 0 and part_path.exists() and not aria_ctrl.exists():
            return True, "aria2c OK"
        return False, f"aria2c failed (rc={proc.returncode}): {''.join(stderr_chunks).strip()[-250:]}"
    finally:
        if proc is not None:
            if proc.poll() is None:
                try:
                    pgid = os.getpgid(proc.pid)
                except OSError:
                    pgid = proc.pid
                try:
                    os.killpg(pgid, signal.SIGTERM)
                except OSError:
                    pass
                try:
                    proc.wait(timeout=2.0)
                except subprocess.TimeoutExpired:
                    try:
                        os.killpg(pgid, signal.SIGKILL)
                    except OSError:
                        pass
                    try:
                        proc.wait(timeout=2.0)
                    except subprocess.TimeoutExpired:
                        pass
            if proc.stderr is not None:
                try:
                    proc.stderr.close()
                except OSError:
                    pass
            with supervisor._lock:
                supervisor._procs.pop(proc.pid, None)
        supervisor.unregister_temp_path(conf_path)
        try:
            if conf_path.exists() or conf_path.is_symlink():
                conf_path.unlink()
        except OSError:
            pass


def download_single_url(
    url: str,
    part_path: pathlib.Path,
    max_rate_mbps: int = 50,
    env: Mapping[str, str] | None = None,
    supervisor: ProcessGroupSupervisor | None = None,
    qos_probe_fn: Callable[[], MediaQoSSnapshot] | None = None,
    qos_sleep_fn: Callable[[float], None] | None = None,
    qos_poll_sec: float = MEDIA_QOS_RPC_POLL_SEC,
    qos_cooldown_sec: float = MEDIA_QOS_HYSTERESIS_SEC,
    ignore_blackout: bool = False,
    allow_loopback_aria2: bool = False,
    resume_retries: int = 3,
    retry_delay_sec: float = 2.0,
) -> tuple[bool, str]:
    """Download a single Cloud-First URL into collision-isolated <name>.<url_sha8>.part with unified media-stack QoS."""
    part_path.parent.mkdir(parents=True, exist_ok=True)
    _remove_path_and_aria2(part_path)
    sup = supervisor or ProcessGroupSupervisor()
    sup.register_temp_path(part_path)

    probe_fn = qos_probe_fn or (lambda: probe_media_qos_snapshot(ignore_blackout=ignore_blackout))
    qos_ctrl = QoSHysteresisController(cooldown_sec=qos_cooldown_sec)
    initial_snap = probe_fn()
    if ignore_blackout and initial_snap.in_maintenance_blackout:
        initial_snap = dataclasses.replace(initial_snap, in_maintenance_blackout=False)
    initial_budget = qos_ctrl.update(solve_study_network_qos(initial_snap))
    eff_rate_mbps = max(1, min(int(max_rate_mbps), int(initial_budget.download_mb_s)))

    try:
        if url.startswith("gs://"):
            if initial_budget.tier == "minimal_sprint" and shutil.which(
                "gsutil", path=(env or os.environ).get("PATH")
            ):
                gsutil = _resolve_tool("gsutil", env)
                res = sup.run([gsutil, "-q", "cp", url, str(part_path)], env=env)
                if res.returncode == 0 and part_path.exists():
                    return True, "gsutil OK"
                _remove_path_and_aria2(part_path)
            # Route gs:// through HTTPS rate-capped aria2c/curl whenever tier != minimal_sprint (or on fallback)
            url = normalize_gcs_to_https_url(url)

        is_ebi = _is_ebi_mirror_url(url)
        aria2 = shutil.which("aria2c", path=(env or os.environ).get("PATH"))
        parsed_scheme = urllib.parse.urlsplit(url).scheme.lower()
        use_aria = (
            aria2 is not None
            and parsed_scheme in ("http", "https")
            and (allow_loopback_aria2 or not _is_loopback_http_url(url))
        )
        if use_aria:
            assert aria2 is not None
            conns = "1" if is_ebi else str(max(1, min(6, int(initial_budget.max_connections))))
            ok_ar, msg_ar = _run_aria2_with_live_qos(
                aria2_bin=aria2,
                url=url,
                part_path=part_path,
                conns=conns,
                initial_rate_mbps=eff_rate_mbps,
                max_rate_mbps=int(max_rate_mbps),
                qos_ctrl=qos_ctrl,
                probe_fn=probe_fn,
                ignore_blackout=ignore_blackout,
                qos_poll_sec=qos_poll_sec,
                env=env,
                supervisor=sup,
            )
            if ok_ar:
                return True, msg_ar
            _remove_path_and_aria2(part_path)
            # Re-check QoS clear & live qos_ctrl rate right before aria2c -> curl fallback
            fb_budget = wait_for_media_qos_clear(
                probe_fn=probe_fn,
                sleep_fn=qos_sleep_fn,
                ignore_blackout=ignore_blackout,
            )
            live_budget = qos_ctrl.update(fb_budget)
            eff_rate_mbps = max(1, min(int(max_rate_mbps), int(live_budget.download_mb_s)))

        curl_bin = _resolve_tool("curl", env)
        allow_resume = True
        last_rc = 1
        last_err = ""
        do_sleep = qos_sleep_fn or time.sleep
        max_attempts = max(1, 1 + int(resume_retries))

        for attempt in range(max_attempts):
            if attempt > 0:
                if retry_delay_sec > 0:
                    do_sleep(float(retry_delay_sec))
                retry_budget = wait_for_media_qos_clear(
                    probe_fn=probe_fn,
                    sleep_fn=qos_sleep_fn,
                    ignore_blackout=ignore_blackout,
                )
                live_retry_budget = qos_ctrl.update(retry_budget)
                eff_rate_mbps = max(1, min(int(max_rate_mbps), int(live_retry_budget.download_mb_s)))

            curl_cmd = [
                curl_bin,
                "-fsSL",
                "--connect-timeout",
                "30",
                "--retry",
                "3",
                "--retry-delay",
                "2",
                "--retry-connrefused",
                "--limit-rate",
                f"{eff_rate_mbps}M",
                "-A",
                USER_AGENT,
            ]
            if allow_resume:
                curl_cmd.extend(["-C", "-"])
            if url.startswith("ftp://"):
                curl_cmd.append("--ftp-pasv")
            curl_cmd.extend(["-o", str(part_path), url])
            res = sup.run(curl_cmd, env=env)
            if res.returncode == 0 and part_path.exists():
                return True, "curl OK"

            last_rc = res.returncode
            last_err = res.stderr.strip()[-250:]
            if res.returncode == 33 or "416" in last_err:
                allow_resume = False
                _remove_path_and_aria2(part_path)
                continue
            if res.returncode == 22 and any(
                code in last_err for code in (" 400", " 401", " 403", " 404", " 410")
            ):
                break

        _remove_path_and_aria2(part_path)
        return False, f"download failed for {url} (rc={last_rc}): {last_err}"
    finally:
        sup.unregister_temp_path(part_path)


def download_with_mirrors(
    urls: Sequence[str],
    tmp_dir: pathlib.Path,
    dest_name: str,
    max_rate_mbps: int = 50,
    expected_md5: str | None = None,
    env: Mapping[str, str] | None = None,
    supervisor: ProcessGroupSupervisor | None = None,
    qos_probe_fn: Callable[[], MediaQoSSnapshot] | None = None,
    qos_poll_sec: float = MEDIA_QOS_RPC_POLL_SEC,
    qos_cooldown_sec: float = MEDIA_QOS_HYSTERESIS_SEC,
    ignore_blackout: bool = False,
) -> tuple[bool, pathlib.Path | None, str]:
    """Try Cloud-First mirror URLs in priority order using URL-hashed .part files."""
    errors: list[str] = []
    for url in urls:
        part_path = make_url_part_path(tmp_dir, dest_name, url)
        ok, msg = download_single_url(
            url=url,
            part_path=part_path,
            max_rate_mbps=max_rate_mbps,
            env=env,
            supervisor=supervisor,
            qos_probe_fn=qos_probe_fn,
            qos_poll_sec=qos_poll_sec,
            qos_cooldown_sec=qos_cooldown_sec,
            ignore_blackout=ignore_blackout,
        )
        if not ok:
            errors.append(msg)
            continue
        if expected_md5:
            actual = compute_file_md5(part_path)
            if actual.lower() != expected_md5.lower():
                _remove_path_and_aria2(part_path)
                errors.append(f"MD5 mismatch from {url}: expected {expected_md5}, got {actual}")
                continue
        return True, part_path, msg
    return False, None, "; ".join(errors[-3:]) if errors else "no URLs supplied"


def extract_csra_refseq_ids(
    sra_path: pathlib.Path,
    env: Mapping[str, str] | None = None,
    supervisor: ProcessGroupSupervisor | None = None,
) -> list[str]:
    """
    Return deduplicated external VDB REFERENCE SEQ_IDs required by a local cSRA
    archive in first-seen order (or [] for unaligned/embedded-only archives).
    """
    search_path = (env or os.environ).get("PATH")
    sup = supervisor or ProcessGroupSupervisor()
    vdb_dump = shutil.which("vdb-dump", path=search_path)
    if vdb_dump is not None:
        enum_res = sup.run([vdb_dump, "-E", str(sra_path)], env=env)
        if enum_res.returncode == 0:
            if not re.search(r"\bREFERENCE\b", enum_res.stdout):
                return []
            proc = sup.popen(
                [vdb_dump, "-T", "REFERENCE", "-C", "SEQ_ID,CMP_READ", "-f", "tab", str(sra_path)],
                env=dict(env) if env is not None else None,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
            )
            seen: set[str] = set()
            refseq_ids: list[str] = []
            try:
                assert proc.stdout is not None
                for raw_line in proc.stdout:
                    line = raw_line.rstrip("\r\n")
                    if not line:
                        continue
                    parts = line.split("\t", 1)
                    seq_id = parts[0].strip()
                    cmp_read = parts[1].strip() if len(parts) > 1 else ""
                    if cmp_read:
                        continue
                    if _REFSEQ_ID_RE.fullmatch(seq_id) and seq_id not in seen:
                        seen.add(seq_id)
                        refseq_ids.append(seq_id)
                proc.stdout.close()
                if proc.stderr is not None:
                    proc.stderr.read()
                    proc.stderr.close()
                proc.wait()
            finally:
                with sup._lock:
                    sup._procs.pop(proc.pid, None)
            if proc.returncode == 0:
                return refseq_ids

    align_info = shutil.which("align-info", path=search_path)
    if align_info is not None:
        ai_res = sup.run([align_info, "-r", str(sra_path)], env=env)
        seen_ai: set[str] = set()
        ai_ids: list[str] = []
        for ln in ai_res.stdout.splitlines():
            parts = [p.strip() for p in ln.split(",")]
            if len(parts) < 4:
                continue
            seq_id, loc = parts[0], parts[3]
            if not (loc == "remote" or loc.startswith(("remote:", "local::"))):
                continue
            if _REFSEQ_ID_RE.fullmatch(seq_id) and seq_id not in seen_ai:
                seen_ai.add(seq_id)
                ai_ids.append(seq_id)
        return ai_ids

    return []


def ensure_csra_refseq_cache(
    sra_path: pathlib.Path,
    sandbox: StudySandboxEnv,
    work_dir: pathlib.Path,
    max_rate_mbps: int = 50,
    env: Mapping[str, str] | None = None,
    supervisor: ProcessGroupSupervisor | None = None,
    qos_probe_fn: Callable[[], MediaQoSSnapshot] | None = None,
    qos_sleep_fn: Callable[[float], None] | None = None,
    ignore_blackout: bool = False,
) -> tuple[bool, str]:
    """
    Detect external VDB REFERENCE SEQ_IDs required by a cSRA archive and
    pre-populate validated refseq objects under sandbox.ncbi_public_dir/refseq
    so fasterq-dump / sam-dump resolve locally without NCBI SDL-2 HTTP 500s.
    """
    run_env = dict(sandbox.env if env is None else env)
    sup = supervisor or ProcessGroupSupervisor()
    seq_ids = extract_csra_refseq_ids(sra_path, env=run_env, supervisor=sup)
    if not seq_ids:
        return True, "non-cSRA or embedded references only"

    refseq_dir = sandbox.ncbi_public_dir / "refseq"
    refseq_dir.mkdir(parents=True, exist_ok=True)
    stage_dir = work_dir / "refseq_stage"
    stage_dir.mkdir(parents=True, exist_ok=True)

    vdb_val = shutil.which("vdb-validate", path=run_env.get("PATH"))
    srapath_bin = shutil.which("srapath", path=run_env.get("PATH"))
    cached_count = 0
    downloaded_count = 0

    try:
        for seq_id in seq_ids:
            target = refseq_dir / seq_id
            if target.exists() and target.stat().st_size > 0:
                cached_count += 1
                continue

            budget = wait_for_media_qos_clear(
                probe_fn=qos_probe_fn,
                sleep_fn=qos_sleep_fn,
                ignore_blackout=ignore_blackout,
            )
            eff_rate = max(1, min(int(max_rate_mbps), int(budget.download_mb_s)))

            last_err = ""
            staged = False
            for attempt in range(2):
                candidate_urls = [f"{NCBI_TRACES_REFSEQ_BASE}/{seq_id}"]
                if attempt > 0 and srapath_bin is not None:
                    sp_res = sup.run([srapath_bin, seq_id], env=run_env)
                    if sp_res.returncode == 0 and sp_res.stdout.strip():
                        cand = sp_res.stdout.strip().splitlines()[0].strip()
                        parsed_scheme = urllib.parse.urlsplit(cand).scheme.lower()
                        if parsed_scheme in ("https", "http") and cand not in candidate_urls:
                            candidate_urls.append(cand)

                dl_ok, part_path, dl_msg = download_with_mirrors(
                    urls=candidate_urls,
                    tmp_dir=stage_dir,
                    dest_name=seq_id,
                    max_rate_mbps=eff_rate,
                    env=run_env,
                    supervisor=sup,
                    qos_probe_fn=qos_probe_fn,
                    ignore_blackout=ignore_blackout,
                )
                if not dl_ok or part_path is None or not part_path.exists() or part_path.stat().st_size <= 0:
                    last_err = f"refseq download failed for {seq_id}: {dl_msg}"
                    if part_path is not None:
                        _remove_path_and_aria2(part_path)
                    continue

                if vdb_val is not None:
                    vr = sup.run([vdb_val, str(part_path)], env=run_env)
                    if vr.returncode != 0:
                        last_err = f"vdb-validate failed for refseq {seq_id}: {vr.stderr.strip()[-250:]}"
                        _remove_path_and_aria2(part_path)
                        continue

                os.replace(part_path, target)
                downloaded_count += 1
                staged = True
                break

            if not staged:
                return False, last_err or f"failed to stage VDB refseq {seq_id}"
    finally:
        shutil.rmtree(stage_dir, ignore_errors=True)

    return True, f"cSRA refseq ready (total={len(seq_ids)}, cached={cached_count}, downloaded={downloaded_count})"


def _dir_regular_bytes(root: pathlib.Path) -> tuple[int, int]:
    """Return `(regular_file_bytes, regular_file_count)` beneath `root` without following symlinks."""
    if not root.exists():
        return 0, 0
    if not root.is_symlink() and root.is_file():
        try:
            return root.stat().st_size, 1
        except OSError:
            return 0, 0
    total_b = 0
    count_f = 0
    for dirpath, _dirnames, filenames in os.walk(root, followlinks=False):
        dp = pathlib.Path(dirpath)
        for fn in filenames:
            fp = dp / fn
            try:
                if not fp.is_symlink() and fp.is_file():
                    total_b += fp.stat().st_size
                    count_f += 1
            except OSError:
                pass
    return total_b, count_f


def sweep_dead_pid_item_orphans(
    tmp_dirs: pathlib.Path | Sequence[pathlib.Path],
    *,
    current_pid: int | None = None,
    proc_root: pathlib.Path = pathlib.Path("/proc"),
) -> dict[str, Any]:
    """
    Safely remove orphan `item_*_<pid>` scratch directories left behind by crashed or
    preempted conveyor workers across `tmp_dirs` (e.g. `<cache>/tmp` and `<cache>/prestage/tmp`).
    Unlinks ONLY when:
      1. basename matches `item_<id>_<numeric_pid>` (`numeric_pid > 0`),
      2. `numeric_pid != current_pid` (defaults to `os.getpid()`), AND
      3. `/proc/<numeric_pid>` does not exist (with `proc_root` mounted as a directory).
    """
    own_pid = os.getpid() if current_pid is None else int(current_pid)
    dirs: Sequence[pathlib.Path] = (
        (tmp_dirs,) if isinstance(tmp_dirs, pathlib.Path) else tuple(tmp_dirs)
    )
    removed_dirs: list[str] = []
    skipped_live_dirs: list[str] = []
    reclaimed_bytes = 0

    if not proc_root.is_dir():
        return {
            "reclaimed_bytes": 0,
            "reclaimed_gib": 0.0,
            "removed_dirs": removed_dirs,
            "skipped_live_dirs": skipped_live_dirs,
        }

    seen_dirs: set[pathlib.Path] = set()
    for raw_dir in dirs:
        validated_dir = validate_media_backups_path(raw_dir, label="orphan_tmp_dir")
        if validated_dir in seen_dirs or not validated_dir.is_dir():
            continue
        seen_dirs.add(validated_dir)
        try:
            children = sorted(validated_dir.iterdir(), key=lambda p: p.name)
        except OSError:
            continue
        for entry in children:
            name = entry.name
            if not name.startswith("item_"):
                continue
            prefix, sep, pid_str = name.rpartition("_")
            if not sep or len(prefix) <= len("item_") or not (pid_str.isascii() and pid_str.isdigit()):
                continue
            cand_pid = int(pid_str)
            if cand_pid <= 0:
                continue
            if cand_pid == own_pid or (proc_root / str(cand_pid)).exists():
                skipped_live_dirs.append(str(entry))
                continue
            b_entry, _ = _dir_regular_bytes(entry)
            _remove_path_and_aria2(entry)
            if not entry.exists() and not entry.is_symlink():
                reclaimed_bytes += b_entry
                removed_dirs.append(str(entry))

    return {
        "reclaimed_bytes": reclaimed_bytes,
        "reclaimed_gib": round(reclaimed_bytes / (1024**3), 3),
        "removed_dirs": removed_dirs,
        "skipped_live_dirs": skipped_live_dirs,
    }


def sweep_prestage_cache(cache_dir: pathlib.Path | str) -> dict[str, Any]:
    """
    Reclaim prestage/tmp/, dead-PID study_root/tmp/item_*_<pid> orphans, and
    prestage/a1_fastq/, delete ONLY orphan HPC1_*.crai missing their companion .cram,
    rename C10-D3_HG005_mrna.grch38.cram{,.crai}
    -> C17-D2_HG005_gm24631.mrna.grch38.cram{,.crai}, and preserve 100% of
    verified a1_cram/ and static/ artifacts.
    """
    study_root, prestage_dir = resolve_cache_paths(cache_dir)
    study_root.mkdir(parents=True, exist_ok=True)
    prestage_dir.mkdir(parents=True, exist_ok=True)

    with SingleInstanceLock(study_root / "study_compute.lock"):
        reclaimed_bytes = 0
        if (study_root / "tmp").exists():
            orphan_rep = sweep_dead_pid_item_orphans(study_root / "tmp")
            reclaimed_bytes += int(orphan_rep["reclaimed_bytes"])
        tmp_dir = prestage_dir / "tmp"
        if tmp_dir.exists():
            b_tmp, _ = _dir_regular_bytes(tmp_dir)
            reclaimed_bytes += b_tmp
            for child in list(tmp_dir.iterdir()):
                _remove_path_and_aria2(child)
        else:
            tmp_dir.mkdir(parents=True, exist_ok=True)

        fastq_dir = prestage_dir / "a1_fastq"
        if fastq_dir.exists():
            b_fq, _ = _dir_regular_bytes(fastq_dir)
            reclaimed_bytes += b_fq
            shutil.rmtree(fastq_dir)

        a1_cram_dir = prestage_dir / "a1_cram"
        orphan_crai_deleted: list[str] = []
        renamed_files: list[dict[str, str]] = []

        if a1_cram_dir.exists():
            for crai_path in sorted(a1_cram_dir.glob("HPC1_*.crai")):
                companion_cram = pathlib.Path(str(crai_path)[: -len(".crai")])
                if not companion_cram.exists() or companion_cram.stat().st_size <= 0:
                    reclaimed_bytes += crai_path.stat().st_size
                    crai_path.unlink()
                    orphan_crai_deleted.append(crai_path.name)

            for suffix in ("", ".crai"):
                old_p = a1_cram_dir / f"C10-D3_HG005_mrna.grch38.cram{suffix}"
                new_p = a1_cram_dir / f"C17-D2_HG005_gm24631.mrna.grch38.cram{suffix}"
                if old_p.exists() and not new_p.exists():
                    os.replace(old_p, new_p)
                    renamed_files.append({"from": old_p.name, "to": new_p.name})

        cram_kept_bytes, cram_kept_files = _dir_regular_bytes(a1_cram_dir)
        static_kept_bytes, static_kept_files = _dir_regular_bytes(prestage_dir / "static")
        kept_bytes = cram_kept_bytes + static_kept_bytes

        return {
            "study_cache_root": str(study_root),
            "prestage_dir": str(prestage_dir),
            "reclaimed_bytes": reclaimed_bytes,
            "reclaimed_gib": round(reclaimed_bytes / (1024**3), 3),
            "kept_bytes": kept_bytes,
            "kept_gib": round(kept_bytes / (1024**3), 3),
            "kept_a1_cram_files": cram_kept_files,
            "kept_static_files": static_kept_files,
            "orphan_crai_deleted": orphan_crai_deleted,
            "renamed_files": renamed_files,
        }


def _resolve_manifest_path(
    raw_path: str,
    study_cache_root: pathlib.Path,
    prestage_dir: pathlib.Path,
) -> pathlib.Path:
    p = pathlib.Path(raw_path)
    if p.is_absolute():
        return p
    if raw_path.startswith("prestage/"):
        return study_cache_root / raw_path
    if raw_path.startswith(("static/", "a1_cram/", "a1_local/", "pods/")):
        return prestage_dir / raw_path
    cand_prestage = prestage_dir / raw_path
    if cand_prestage.exists():
        return cand_prestage
    cand_repo = REPO_ROOT / raw_path
    if cand_repo.exists():
        return cand_repo
    return cand_prestage


def _resolve_dest_path(dest_rel: str, prestage_dir: pathlib.Path) -> pathlib.Path:
    cleaned = dest_rel[len("prestage/") :] if dest_rel.startswith("prestage/") else dest_rel
    rel_posix = pathlib.PurePosixPath(cleaned)
    if rel_posix.is_absolute() or ".." in rel_posix.parts or not rel_posix.parts:
        raise ValueError(f"item.dest must be a safe relative path under prestage/, got {dest_rel!r}")
    base = validate_media_backups_path(prestage_dir, label="prestage_dir")
    return base.joinpath(*rel_posix.parts)


BWA_INDEX_EXTS = (".amb", ".ann", ".bwt", ".pac", ".sa")
BWA_MEM2_INDEX_EXTS = (".0123", ".amb", ".ann", ".bwt.2bit.64", ".pac")
APPEND_DECOYS_SIDECARS = (".fai", *BWA_INDEX_EXTS)
MAX_REGION_DECOY_BYTES = 50 * 1024 * 1024
MAX_DECOY_MEMBER_BYTES = 100 * 1024 * 1024
MAX_APPEND_DECOYS_FASTA_BYTES = 4 * (1024**3)


def _has_complete_bwa_index(prefix: pathlib.Path) -> bool:
    return all(
        pathlib.Path(str(prefix) + ext).exists() and pathlib.Path(str(prefix) + ext).stat().st_size > 0
        for ext in BWA_INDEX_EXTS
    )


def _has_complete_bwa_mem2_index(prefix: pathlib.Path) -> bool:
    return all(
        pathlib.Path(str(prefix) + ext).exists() and pathlib.Path(str(prefix) + ext).stat().st_size > 0
        for ext in BWA_MEM2_INDEX_EXTS
    )


def _resolve_bwa_mem2_for_chunked(
    align_index: pathlib.Path,
    env: Mapping[str, str] | None,
) -> tuple[str, pathlib.Path] | None:
    cfg_env = env if env is not None else os.environ
    if cfg_env.get("VARDICTRUST_DISABLE_BWA_MEM2", "").strip().lower() in ("1", "true", "yes"):
        return None
    search_path = cfg_env.get("PATH", "")
    bwa_mem2_bin = shutil.which("bwa-mem2", path=search_path)
    if bwa_mem2_bin is None:
        return None
    for cand in (align_index.parent / "bwamem2" / align_index.name, align_index):
        if _has_complete_bwa_mem2_index(cand):
            return bwa_mem2_bin, cand
    return None


def ensure_bwa_index(
    ref_fasta: pathlib.Path,
    bwa_prefix: pathlib.Path,
    sandbox: StudySandboxEnv,
    supervisor: ProcessGroupSupervisor,
) -> pathlib.Path:
    """
    Return an existing BWA index prefix, or auto-build `<prefix>.{amb,ann,bwt,pac,sa}`
    strictly inside `<study_cache_root>/prestage/static/ref/` when missing
    (never writing index sidecars into external symlink target directories).
    """
    if _has_complete_bwa_index(bwa_prefix):
        return bwa_prefix

    cache_root_str = str(sandbox.study_cache_root) + os.sep
    parent_lexical = os.path.abspath(str(bwa_prefix.parent))
    if parent_lexical.startswith(cache_root_str) and not bwa_prefix.parent.is_symlink():
        target_prefix = bwa_prefix
    else:
        target_dir = sandbox.prestage_dir / "static" / "ref"
        target_dir.mkdir(parents=True, exist_ok=True)
        target_prefix = target_dir / bwa_prefix.name

    if _has_complete_bwa_index(target_prefix):
        return target_prefix

    target_prefix.parent.mkdir(parents=True, exist_ok=True)
    bwa = _resolve_tool("bwa", sandbox.env)
    res = supervisor.run([bwa, "index", "-p", str(target_prefix), str(ref_fasta)], env=sandbox.env)
    if res.returncode != 0 or not _has_complete_bwa_index(target_prefix):
        raise RuntimeError(f"bwa index failed for {ref_fasta} -> {target_prefix}: {res.stderr.strip()[-300:]}")
    return target_prefix


def _select_zip_decoy_member(zf: zipfile.ZipFile) -> zipfile.ZipInfo:
    """
    Select AccuGenomics IS spike-in decoy FASTA member inside SIST_REFS.zip without
    loading archive in RAM. Prefers `isref.is.region` / `*.is.region` / `*.region`
    (<= 50 MiB) FIRST, and raises RuntimeError for any candidate member > 100 MiB
    (rejecting the 3.15 GiB full-genome `ISREF.IS.fasta`).
    """
    candidates = [
        zi
        for zi in zf.infolist()
        if not zi.is_dir()
        and "__MACOSX" not in zi.filename
        and not pathlib.PurePosixPath(zi.filename).name.startswith("._")
    ]
    for zi in candidates:
        bname = pathlib.PurePosixPath(zi.filename).name.lower()
        if bname == "isref.is.region" and zi.file_size <= MAX_REGION_DECOY_BYTES:
            return zi
    for zi in candidates:
        bname = pathlib.PurePosixPath(zi.filename).name.lower()
        if bname.endswith(".is.region") and zi.file_size <= MAX_REGION_DECOY_BYTES:
            return zi
    for zi in candidates:
        bname = pathlib.PurePosixPath(zi.filename).name.lower()
        if bname.endswith(".region") and zi.file_size <= MAX_REGION_DECOY_BYTES:
            return zi

    for zi in candidates:
        bname = pathlib.PurePosixPath(zi.filename).name.lower()
        if bname.endswith(".region") and zi.file_size > MAX_REGION_DECOY_BYTES:
            raise RuntimeError(
                f"Decoy .region member {zi.filename!r} ({zi.file_size} B) exceeds 50 MiB cap"
            )

    fasta_matchers = (
        lambda b: b in ("isref.is.fasta", "isref.is.fa"),
        lambda b: "is" in b and b.endswith((".fasta", ".fa", ".fna")),
        lambda b: b.endswith((".fasta", ".fa", ".fna")),
    )
    for matcher in fasta_matchers:
        for zi in candidates:
            bname = pathlib.PurePosixPath(zi.filename).name.lower()
            if matcher(bname):
                if zi.file_size > MAX_DECOY_MEMBER_BYTES:
                    raise RuntimeError(
                        f"Refusing oversized decoy member {zi.filename!r} ({zi.file_size} B > 100 MiB; "
                        "full-genome FASTA rejected)"
                    )
                return zi
    raise RuntimeError("No decoy .region (<=50 MiB) or FASTA (<=100 MiB) member found inside ZIP archive")


def _write_sanitized_decoy_fasta(decoy_fh: Any, out_fh: Any) -> int:
    """
    Normalize decoy FASTA records in a streaming pass:
    - strip `\\r` (CRLF -> LF),
    - rewrite `><tok>...` headers not starting with `IS_` to `>IS_SpikeIn_<tok> ...`,
    - uppercase sequence lines.
    """
    contigs_written = 0
    for raw_line in decoy_fh:
        line = raw_line.decode("utf-8", errors="replace").replace("\r", "").strip()
        if not line:
            continue
        if line.startswith(">"):
            body = line[1:].strip()
            parts = body.split()
            if not parts:
                continue
            tok = parts[0]
            rest = " ".join(parts[1:])
            if not tok.startswith("IS_"):
                tok = f"IS_SpikeIn_{tok}"
            header_out = f">{tok} {rest}\n" if rest else f">{tok}\n"
            out_fh.write(header_out.encode("ascii"))
            contigs_written += 1
        else:
            out_fh.write(line.upper().encode("ascii") + b"\n")
    return contigs_written


def _resolve_hisat2_prefix(
    dest_path: pathlib.Path,
    item: Mapping[str, Any],
    references: Mapping[str, Any] | None,
    study_cache_root: pathlib.Path,
    prestage_dir: pathlib.Path,
) -> pathlib.Path:
    refs = references or {}
    ref_cfg = refs.get(item.get("ref_fasta_id", "GRCh38.d1.vd1"), {})
    hs_prefix_raw = (
        item.get("hisat2_prefix")
        or ref_cfg.get("hisat2_prefix")
        or str(dest_path.parent / "grch38_snp_tran/genome_snp_tran")
    )
    return _resolve_manifest_path(str(hs_prefix_raw), study_cache_root, prestage_dir)


def _verify_post_action_outputs(
    dest_path: pathlib.Path,
    item: Mapping[str, Any],
    references: Mapping[str, Any] | None = None,
    study_cache_root: pathlib.Path | None = None,
    prestage_dir: pathlib.Path | None = None,
) -> tuple[bool, str]:
    """
    Enforce post_action sidecar & size invariants shared by `_is_item_already_staged`
    and `verify_manifest_and_cache`:
    - `append_is_decoys`: dest size < 4 GiB + all 6 sidecars (.fai,.amb,.ann,.bwt,.pac,.sa) > 0 B
    - `gunzip_faidx`: dest (> 0 B) + uncompressed FASTA + `.fai` > 0 B
    - `hisat2_build`: dest (> 0 B) + `.1.ht2`..`.8.ht2` > 0 B
    """
    post_action = item.get("post_action")
    if not post_action:
        return True, "OK"

    if post_action == "append_is_decoys":
        if not dest_path.exists():
            return False, f"missing append_is_decoys FASTA: {dest_path}"
        sz = dest_path.stat().st_size
        if sz <= 0:
            return False, f"empty append_is_decoys FASTA: {dest_path}"
        if sz >= MAX_APPEND_DECOYS_FASTA_BYTES:
            return (
                False,
                f"append_is_decoys FASTA {dest_path} size {sz} >= 4 GiB cap ({MAX_APPEND_DECOYS_FASTA_BYTES})",
            )
        for ext in APPEND_DECOYS_SIDECARS:
            sc = pathlib.Path(str(dest_path) + ext)
            if not sc.exists() or sc.stat().st_size <= 0:
                return False, f"missing or empty append_is_decoys sidecar: {sc.name}"
        return True, "OK"

    if post_action == "gunzip_faidx":
        target_fa = (
            pathlib.Path(str(dest_path)[: -len(".gz")])
            if dest_path.name.endswith(".gz")
            else dest_path
        )
        if dest_path.exists() and dest_path.stat().st_size <= 0:
            return False, f"empty gunzip_faidx dest: {dest_path}"
        if not target_fa.exists() or target_fa.stat().st_size <= 0:
            return False, f"missing or empty gunzip_faidx FASTA: {target_fa}"
        fai_path = pathlib.Path(str(target_fa) + ".fai")
        if not fai_path.exists() or fai_path.stat().st_size <= 0:
            return False, f"missing or empty faidx sidecar: {fai_path.name}"
        return True, "OK"

    if post_action == "hisat2_build":
        if dest_path.exists() and dest_path.stat().st_size <= 0:
            return False, f"empty hisat2_build dest: {dest_path}"
        if prestage_dir is None or study_cache_root is None:
            anc = dest_path.resolve()
            inferred_prestage = next((p for p in anc.parents if p.name == "prestage"), None)
            eff_prestage = prestage_dir or inferred_prestage or dest_path.parent
            eff_root = study_cache_root or eff_prestage.parent
        else:
            eff_root = study_cache_root
            eff_prestage = prestage_dir
        hs_prefix = _resolve_hisat2_prefix(dest_path, item, references, eff_root, eff_prestage)
        for shard_idx in range(1, 9):
            ht2 = pathlib.Path(f"{hs_prefix}.{shard_idx}.ht2")
            if not ht2.exists() or ht2.stat().st_size <= 0:
                return False, f"missing or empty HISAT2 shard: {ht2.name}"
        return True, "OK"

    if post_action in ("liftover_bed", "merge_exome_plus_drivers_bed"):
        if not dest_path.exists() or dest_path.stat().st_size <= 0:
            return False, f"missing or empty {post_action} output: {dest_path}"
        if dest_path.name.endswith((".gz", ".bgz")):
            try:
                with open(dest_path, "rb") as fh:
                    magic = fh.read(2)
            except OSError as exc:
                return False, f"cannot read {post_action} output {dest_path}: {exc}"
            if magic != b"\x1f\x8b":
                return False, f"invalid gzip header magic on {post_action} output: {dest_path.name}"
        return True, "OK"

    if post_action == "normalize_colo829_sv_truth":
        if not dest_path.exists() or dest_path.stat().st_size <= 0:
            return False, f"missing or empty normalize_colo829_sv_truth output: {dest_path}"
        if dest_path.name.endswith(".gz"):
            try:
                with open(dest_path, "rb") as fh:
                    magic = fh.read(2)
            except OSError as exc:
                return False, f"cannot read normalize_colo829_sv_truth output {dest_path}: {exc}"
            if magic != b"\x1f\x8b":
                return False, f"invalid gzip header magic on normalize_colo829_sv_truth VCF: {dest_path.name}"
            tbi_path = pathlib.Path(str(dest_path) + ".tbi")
            if not tbi_path.exists() or tbi_path.stat().st_size <= 0:
                return False, f"missing or empty tabix sidecar: {tbi_path.name}"
        return True, "OK"

    return True, "OK"


def _run_post_action(
    action: str,
    source_input: pathlib.Path,
    dest_path: pathlib.Path,
    item: dict[str, Any],
    references: Mapping[str, Any],
    study_cache_root: pathlib.Path,
    prestage_dir: pathlib.Path,
    work_dir: pathlib.Path,
    env: Mapping[str, str],
    supervisor: ProcessGroupSupervisor,
) -> tuple[bool, str]:
    samtools = _resolve_tool("samtools", env)
    pigz = _resolve_tool("pigz", env)
    work_dir.mkdir(parents=True, exist_ok=True)
    dest_path.parent.mkdir(parents=True, exist_ok=True)

    if action == "gunzip_faidx":
        target_fa = (
            pathlib.Path(str(dest_path)[: -len(".gz")])
            if dest_path.name.endswith(".gz")
            else dest_path
        )
        part_fa = work_dir / f"{target_fa.name}.gunzip.part"
        with open(source_input, "rb") as fh:
            is_gz = fh.read(2) == b"\x1f\x8b"
        if is_gz:
            with open(part_fa, "wb") as out_fh:
                proc = supervisor.popen(
                    [pigz, "-dc", str(source_input)],
                    env=dict(env),
                    stdout=out_fh,
                    stderr=subprocess.PIPE,
                )
                _, err_bytes = proc.communicate()
            err_txt = (err_bytes or b"").decode("utf-8", errors="replace")
            # Legacy RAZF archives (e.g. 1000G hs37d5.fa.gz) append a random-access block table
            # after the valid gzip stream, causing pigz/gzip to exit 2 ("trailing garbage ignored").
            razf_ok = (
                proc.returncode == 2
                and "trailing garbage" in err_txt.lower()
                and part_fa.exists()
                and part_fa.stat().st_size > 0
            )
            if proc.returncode != 0 and not razf_ok:
                _remove_path_and_aria2(part_fa)
                return False, f"gunzip_faidx decompress failed (rc={proc.returncode}): {err_txt.strip()}"
            res_fai = supervisor.run([samtools, "faidx", str(part_fa)], env=env)
            if res_fai.returncode != 0:
                _remove_path_and_aria2(part_fa)
                return False, f"samtools faidx failed: {res_fai.stderr.strip()}"
            os.replace(pathlib.Path(str(part_fa) + ".fai"), pathlib.Path(str(target_fa) + ".fai"))
            os.replace(part_fa, target_fa)
        elif source_input.resolve() != target_fa.resolve():
            shutil.copy2(source_input, part_fa)
            res_fai = supervisor.run([samtools, "faidx", str(part_fa)], env=env)
            if res_fai.returncode != 0:
                _remove_path_and_aria2(part_fa)
                return False, f"samtools faidx failed: {res_fai.stderr.strip()}"
            os.replace(pathlib.Path(str(part_fa) + ".fai"), pathlib.Path(str(target_fa) + ".fai"))
            os.replace(part_fa, target_fa)
        else:
            res_fai = supervisor.run([samtools, "faidx", str(target_fa)], env=env)
            if res_fai.returncode != 0:
                return False, f"samtools faidx failed: {res_fai.stderr.strip()}"

        dict_res = supervisor.run([samtools, "dict", str(target_fa)], env=env)
        if dict_res.returncode == 0:
            target_fa.with_suffix(".dict").write_text(dict_res.stdout, encoding="utf-8")
            pathlib.Path(str(target_fa) + ".dict").write_text(dict_res.stdout, encoding="utf-8")
        return True, "gunzip_faidx OK"

    if action == "hisat2_build":
        hs_prefix = _resolve_hisat2_prefix(dest_path, item, references, study_cache_root, prestage_dir)
        hs_prefix.parent.mkdir(parents=True, exist_ok=True)
        if source_input.name.endswith((".tar.gz", ".tgz")):
            res = supervisor.run(["tar", "-xzf", str(source_input), "-C", str(hs_prefix.parent.parent)], env=env)
            if res.returncode != 0:
                return False, f"hisat2_build tar extract failed: {res.stderr.strip()}"
            return True, "hisat2 prebuilt index extracted"
        hisat2_build = _resolve_tool("hisat2-build", env)
        res = supervisor.run([hisat2_build, "-p", "4", str(source_input), str(hs_prefix)], env=env)
        if res.returncode != 0:
            return False, f"hisat2-build failed: {res.stderr.strip()}"
        return True, "hisat2-build OK"

    if action == "liftover_bed":
        liftover = _resolve_tool("liftOver", env)
        chain_raw = item.get("chain_path", "static/kb/hg19ToHg38.over.chain.gz")
        chain_path = _resolve_manifest_path(str(chain_raw), study_cache_root, prestage_dir)
        unmapped = work_dir / "liftover.unmapped.bed"
        lifted_tmp = work_dir / "lifted.raw.bed"
        in_bed = work_dir / "input_hg19.bed"
        with open(source_input, "rb") as fh:
            in_is_gz = fh.read(2) == b"\x1f\x8b"
        raw_text = (
            gzip.open(source_input, "rt", encoding="utf-8").read()
            if in_is_gz
            else source_input.read_text(encoding="utf-8")
        )
        norm_lines = []
        for ln in raw_text.splitlines():
            if not ln.strip() or ln.startswith(("#", "track", "browser")):
                continue
            cols = ln.split("\t")
            if not cols[0].startswith("chr"):
                cols[0] = "chrM" if cols[0] == "MT" else f"chr{cols[0]}"
            norm_lines.append("\t".join(cols))
        in_bed.write_text("\n".join(norm_lines) + "\n", encoding="utf-8")
        res = supervisor.run([liftover, str(in_bed), str(chain_path), str(lifted_tmp), str(unmapped)], env=env)
        if res.returncode != 0:
            return False, f"liftOver failed: {res.stderr.strip()}"
        sorted_lines = sorted(
            (ln for ln in lifted_tmp.read_text(encoding="utf-8").splitlines() if ln.strip()),
            key=lambda row: (row.split("\t")[0], int(row.split("\t")[1])),
        )
        out_text = "\n".join(sorted_lines) + "\n"
        part_out = work_dir / f"{dest_path.name}.sorted.part"
        if dest_path.name.endswith(".gz"):
            with gzip.open(part_out, "wt", encoding="utf-8") as gf:
                gf.write(out_text)
        else:
            part_out.write_text(out_text, encoding="utf-8")
        os.replace(part_out, dest_path)
        return True, "liftover_bed OK"

    if action == "normalize_colo829_sv_truth":
        return _normalize_colo829_sv_truth(
            src_vcf=source_input,
            dest_vcf=dest_path,
            item=item,
            references=references,
            study_cache_root=study_cache_root,
            prestage_dir=prestage_dir,
            work_dir=work_dir,
            env=env,
            supervisor=supervisor,
        )

    if action == "append_is_decoys":
        base_ref_id = item.get("base_ref_fasta_id", "GRCh38.d1.vd1")
        base_ref_raw = references.get(base_ref_id, {}).get("fasta_path", "static/ref/GRCh38.d1.vd1.fa")
        base_ref = _resolve_manifest_path(str(base_ref_raw), study_cache_root, prestage_dir)
        combined_part = work_dir / f"{dest_path.name}.combined.part"
        chunk_sz = 16 * 1024 * 1024
        try:
            with open(combined_part, "wb") as out_fh:
                with open(base_ref, "rb") as base_fh:
                    shutil.copyfileobj(base_fh, out_fh, length=chunk_sz)
                if out_fh.tell() > 0:
                    with open(base_ref, "rb") as tail_fh:
                        tail_fh.seek(-1, os.SEEK_END)
                        if tail_fh.read(1) != b"\n":
                            out_fh.write(b"\n")
                if zipfile.is_zipfile(source_input):
                    with zipfile.ZipFile(source_input, "r") as zf:
                        decoy_info = _select_zip_decoy_member(zf)
                        with zf.open(decoy_info, "r") as decoy_fh:
                            decoy_cnt = _write_sanitized_decoy_fasta(decoy_fh, out_fh)
                else:
                    if source_input.stat().st_size > MAX_DECOY_MEMBER_BYTES:
                        raise RuntimeError(
                            f"Refusing oversized decoy source {source_input} ({source_input.stat().st_size} B > 100 MiB)"
                        )
                    with open(source_input, "rb") as decoy_fh:
                        decoy_cnt = _write_sanitized_decoy_fasta(decoy_fh, out_fh)
                if decoy_cnt <= 0:
                    raise RuntimeError("Decoy FASTA source contained zero sequence records")
        except Exception as exc:  # noqa: BLE001
            _remove_path_and_aria2(combined_part)
            return False, f"append_is_decoys stream failed: {exc}"

        if combined_part.stat().st_size >= MAX_APPEND_DECOYS_FASTA_BYTES:
            _remove_path_and_aria2(combined_part)
            return (
                False,
                f"append_is_decoys combined FASTA size {combined_part.stat().st_size} >= 4 GiB cap",
            )

        res_fai = supervisor.run([samtools, "faidx", str(combined_part)], env=env)
        if res_fai.returncode != 0:
            _remove_path_and_aria2(combined_part)
            return False, f"append_is_decoys faidx failed: {res_fai.stderr.strip()}"
        bwa = _resolve_tool("bwa", env)
        res_bwa = supervisor.run([bwa, "index", str(combined_part)], env=env)
        if res_bwa.returncode != 0:
            for ext in APPEND_DECOYS_SIDECARS:
                _remove_path_and_aria2(pathlib.Path(str(combined_part) + ext))
            _remove_path_and_aria2(combined_part)
            return False, f"append_is_decoys bwa index failed: {res_bwa.stderr.strip()}"

        for ext in APPEND_DECOYS_SIDECARS:
            part_sc = pathlib.Path(str(combined_part) + ext)
            if not part_sc.exists() or part_sc.stat().st_size <= 0:
                return False, f"append_is_decoys missing or empty sidecar in work_dir: {part_sc.name}"

        for ext in APPEND_DECOYS_SIDECARS:
            os.replace(pathlib.Path(str(combined_part) + ext), pathlib.Path(str(dest_path) + ext))
        os.replace(combined_part, dest_path)
        return True, "append_is_decoys OK"

    if action == "merge_exome_plus_drivers_bed":
        extra_raw = item.get("extra_bed_path")
        if extra_raw:
            extra_p = pathlib.Path(str(extra_raw))
            extra_bed = extra_p if extra_p.is_absolute() else (
                STUDY_DIR / extra_p
                if (STUDY_DIR / extra_p).exists()
                else _resolve_manifest_path(str(extra_raw), study_cache_root, prestage_dir)
            )
        else:
            extra_bed = STUDY_DIR / "config" / "truth" / "grch38_clinical_noncoding_drivers_and_splice.bed"
        if not extra_bed.exists():
            return False, f"merge_exome_plus_drivers_bed missing extra_bed_path: {extra_bed}"

        intervals_by_chr: dict[str, list[tuple[int, int]]] = {}
        for bed_src in (source_input, extra_bed):
            with open(bed_src, "rb") as fh:
                is_gz = fh.read(2) == b"\x1f\x8b"
            opener = gzip.open if is_gz else open
            with opener(bed_src, "rt", encoding="utf-8") as bfh:
                for ln in bfh:
                    s = ln.strip()
                    if not s or s.startswith(("#", "track", "browser")):
                        continue
                    cols = s.split("\t")
                    if len(cols) < 3:
                        continue
                    chrom, st_i, en_i = cols[0], int(cols[1]), int(cols[2])
                    if en_i <= st_i:
                        continue
                    intervals_by_chr.setdefault(chrom, []).append((st_i, en_i))

        if not intervals_by_chr:
            return False, "merge_exome_plus_drivers_bed produced zero intervals"

        def _chr_order(c: str) -> tuple[int, int, str]:
            bare = c[3:] if c.startswith("chr") else c
            if bare.isdigit():
                return (0, int(bare), c)
            special = {"X": 23, "Y": 24, "M": 25, "MT": 25}
            if bare in special:
                return (0, special[bare], c)
            return (1, 0, c)

        merged_lines: list[str] = []
        for chrom in sorted(intervals_by_chr, key=_chr_order):
            spans = sorted(intervals_by_chr[chrom])
            cur_s, cur_e = spans[0]
            for st_i, en_i in spans[1:]:
                if st_i <= cur_e:
                    if en_i > cur_e:
                        cur_e = en_i
                else:
                    merged_lines.append(f"{chrom}\t{cur_s}\t{cur_e}")
                    cur_s, cur_e = st_i, en_i
            merged_lines.append(f"{chrom}\t{cur_s}\t{cur_e}")

        part_bed = work_dir / f"{dest_path.name}.merged.part"
        out_text = "\n".join(merged_lines) + "\n"
        if dest_path.name.endswith(".gz"):
            with gzip.open(part_bed, "wt", encoding="utf-8") as gf:
                gf.write(out_text)
        else:
            part_bed.write_text(out_text, encoding="utf-8")
        os.replace(part_bed, dest_path)
        return True, f"merge_exome_plus_drivers_bed OK ({len(merged_lines)} intervals)"

    return False, f"unsupported post_action: {action}"


def _normalize_colo829_sv_truth(
    *,
    src_vcf: pathlib.Path,
    dest_vcf: pathlib.Path,
    item: dict[str, Any],
    references: Mapping[str, Any],
    study_cache_root: pathlib.Path,
    prestage_dir: pathlib.Path,
    work_dir: pathlib.Path,
    env: Mapping[str, str],
    supervisor: ProcessGroupSupervisor,
) -> tuple[bool, str]:
    """Convert paired Valle-Inclan GRCh37 MATEID breakends (>=50 bp) to lifted GRCh38 symbolic SVs."""
    liftover = _resolve_tool("liftOver", env)
    bcftools = _resolve_tool("bcftools", env)
    samtools = _resolve_tool("samtools", env)
    chain_path = _resolve_manifest_path(
        str(item.get("chain_path", "static/kb/hg19ToHg38.over.chain.gz")),
        study_cache_root,
        prestage_dir,
    )
    ref_raw = references.get("GRCh38.d1.vd1", {}).get("fasta_path", "static/ref/GRCh38.d1.vd1.fa")
    ref_fa = _resolve_manifest_path(str(ref_raw), study_cache_root, prestage_dir)

    with open(src_vcf, "rb") as fh:
        src_is_gz = fh.read(2) == b"\x1f\x8b"
    raw_vcf = (
        gzip.open(src_vcf, "rt", encoding="utf-8").read()
        if src_is_gz
        else src_vcf.read_text(encoding="utf-8")
    )

    records_by_id: dict[str, tuple[str, int, str, str, dict[str, str]]] = {}
    for ln in raw_vcf.splitlines():
        if not ln.strip() or ln.startswith("#"):
            continue
        cols = ln.split("\t")
        chrom, pos_s, vid, ref_b, alt_b, _qual, flt, info_s = cols[:8]
        if flt not in ("PASS", "."):
            continue
        info_map = {}
        for tok in info_s.split(";"):
            if "=" in tok:
                k, v = tok.split("=", 1)
                info_map[k] = v
        records_by_id[vid] = (chrom, int(pos_s), ref_b, alt_b, info_map)

    seen_ids: set[str] = set()
    bed_queries: list[str] = []
    events: list[tuple[str, str, int]] = []
    for vid, (chrom, pos1, _ref_b, _alt_b, info_map) in records_by_id.items():
        if vid in seen_ids:
            continue
        svtype = info_map.get("SVTYPE", "")
        if svtype not in ("DEL", "DUP", "INV", "INS"):
            continue
        mate_id = info_map.get("MATEID", "")
        svlen_abs = abs(int(info_map.get("SVLEN", "0") or 0))
        hg19_chr = chrom if chrom.startswith("chr") else f"chr{chrom}"
        if svtype == "INS":
            if svlen_abs < 50:
                continue
            seen_ids.add(vid)
            bed_queries.append(f"{hg19_chr}\t{pos1 - 1}\t{pos1}\t{vid}__S")
            bed_queries.append(f"{hg19_chr}\t{pos1 - 1}\t{pos1}\t{vid}__E")
            events.append((vid, svtype, svlen_abs))
        elif mate_id in records_by_id:
            m_chrom, m_pos1, _, _, _ = records_by_id[mate_id]
            if m_chrom != chrom:
                continue
            span = abs(m_pos1 - pos1)
            eff_len = svlen_abs or span
            if eff_len < 50:
                continue
            seen_ids.update({vid, mate_id})
            s_pos, e_pos = min(pos1, m_pos1), max(pos1, m_pos1)
            bed_queries.append(f"{hg19_chr}\t{s_pos - 1}\t{s_pos}\t{vid}__S")
            bed_queries.append(f"{hg19_chr}\t{e_pos - 1}\t{e_pos}\t{vid}__E")
            events.append((vid, svtype, eff_len))

    q_bed = work_dir / "colo829_q.bed"
    l_bed = work_dir / "colo829_lifted.bed"
    u_bed = work_dir / "colo829_unmapped.bed"
    q_bed.write_text("\n".join(bed_queries) + "\n", encoding="utf-8")
    res = supervisor.run([liftover, str(q_bed), str(chain_path), str(l_bed), str(u_bed)], env=env)
    if res.returncode != 0:
        return False, f"COLO829 SV liftOver failed: {res.stderr.strip()}"

    lifted_coords: dict[str, tuple[str, int]] = {}
    for ln in l_bed.read_text(encoding="utf-8").splitlines():
        if not ln.strip():
            continue
        c, start0, _end0, key = ln.split("\t")[:4]
        lifted_coords[key] = (c, int(start0) + 1)

    fai_lines: list[str] = []
    fai_path = pathlib.Path(str(ref_fa) + ".fai")
    if fai_path.exists():
        for ln in fai_path.read_text(encoding="utf-8").splitlines():
            parts = ln.split("\t")
            if len(parts) >= 2 and parts[0].startswith("chr") and "_" not in parts[0]:
                fai_lines.append(f"##contig=<ID={parts[0]},length={parts[1]}>")

    vcf_rows: list[str] = [
        "##fileformat=VCFv4.2",
        *fai_lines,
        '##ALT=<ID=DEL,Description="Deletion">',
        '##ALT=<ID=DUP,Description="Tandem Duplication">',
        '##ALT=<ID=INV,Description="Inversion">',
        '##ALT=<ID=INS,Description="Insertion">',
        '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type of structural variant">',
        '##INFO=<ID=END,Number=1,Type=Integer,Description="End position of structural variant">',
        '##INFO=<ID=SVLEN,Number=A,Type=Integer,Description="Length of structural variant">',
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tCOLO829T",
    ]

    for vid, svtype, eff_len in events:
        s_coord = lifted_coords.get(f"{vid}__S")
        e_coord = lifted_coords.get(f"{vid}__E")
        if not s_coord or not e_coord or s_coord[0] != e_coord[0]:
            continue
        chrom38 = s_coord[0]
        pos38 = min(s_coord[1], e_coord[1])
        end38 = pos38 if svtype == "INS" else max(s_coord[1], e_coord[1])
        span38 = eff_len if svtype == "INS" else max(50, end38 - pos38)
        signed_len = -span38 if svtype == "DEL" else span38
        ref_base = "N"
        if ref_fa.exists():
            fa_res = supervisor.run([samtools, "faidx", str(ref_fa), f"{chrom38}:{pos38}-{pos38}"], env=env)
            if fa_res.returncode == 0:
                seq_lines = [s.strip().upper() for s in fa_res.stdout.splitlines() if not s.startswith(">")]
                if seq_lines and seq_lines[0]:
                    ref_base = seq_lines[0][0]
        info_field = f"SVTYPE={svtype};END={end38};SVLEN={signed_len}"
        vcf_rows.append(f"{chrom38}\t{pos38}\t{vid}\t{ref_base}\t<{svtype}>\t.\tPASS\t{info_field}\tGT\t0/1")

    unsorted_vcf = work_dir / "colo829_norm.unsorted.vcf"
    unsorted_vcf.write_text("\n".join(vcf_rows) + "\n", encoding="utf-8")
    out_fmt = "-Oz" if dest_vcf.name.endswith(".gz") else "-Ov"
    sorted_part = work_dir / f"sorted.part.{dest_vcf.name}"
    sort_res = supervisor.run([bcftools, "sort", out_fmt, "-o", str(sorted_part), str(unsorted_vcf)], env=env)
    if sort_res.returncode != 0:
        _remove_path_and_aria2(sorted_part)
        return False, f"bcftools sort failed on COLO829 SV truth: {sort_res.stderr.strip()}"
    if dest_vcf.name.endswith(".gz"):
        idx_res = supervisor.run([bcftools, "index", "-f", "-t", str(sorted_part)], env=env)
        sorted_tbi = pathlib.Path(f"{sorted_part}.tbi")
        if idx_res.returncode != 0 or not sorted_tbi.exists() or sorted_tbi.stat().st_size <= 0:
            _remove_path_and_aria2(sorted_part)
            _remove_path_and_aria2(sorted_tbi)
            return (
                False,
                f"bcftools index failed on COLO829 SV truth (rc={idx_res.returncode}): {idx_res.stderr.strip()}",
            )
        os.replace(sorted_tbi, pathlib.Path(f"{dest_vcf}.tbi"))
    os.replace(sorted_part, dest_vcf)
    return True, "normalize_colo829_sv_truth OK"


def _parse_sq_dict_lines(text: str) -> dict[str, tuple[int, str]]:
    """Parse `@SQ` header/dict lines into `{contig: (ln_int, m5_lower)}`."""
    out: dict[str, tuple[int, str]] = {}
    for line in str(text).splitlines():
        if not line.startswith("@SQ\t"):
            continue
        sn = ""
        ln_val = 0
        m5 = ""
        for tok in line.split("\t")[1:]:
            if tok.startswith("SN:"):
                sn = tok[3:].strip()
            elif tok.startswith("LN:"):
                raw_ln = tok[3:].strip()
                if raw_ln.isdigit():
                    ln_val = int(raw_ln)
            elif tok.startswith("M5:"):
                m5 = tok[3:].strip().lower()
        if sn and ln_val > 0 and m5:
            out[sn] = (ln_val, m5)
    return out


def _load_ref_sq_ln_m5(
    ref_fa: pathlib.Path,
    samtools: str,
    env: Mapping[str, str],
    supervisor: ProcessGroupSupervisor,
) -> dict[str, tuple[int, str]]:
    """Load `(LN, M5)` per contig from `<ref_fa>.dict`, `<ref_stem>.dict`, or `samtools dict`."""
    for dict_cand in (pathlib.Path(str(ref_fa) + ".dict"), ref_fa.with_suffix(".dict")):
        if dict_cand.is_file():
            try:
                parsed = _parse_sq_dict_lines(dict_cand.read_text(encoding="utf-8", errors="replace"))
            except OSError:
                parsed = {}
            if parsed:
                return parsed
    res = supervisor.run([samtools, "dict", str(ref_fa)], env=env)
    if res.returncode != 0:
        return {}
    return _parse_sq_dict_lines(res.stdout)


def _reconcile_same_length_sq_m5_header(
    raw_header_text: str,
    ref_sq_ln_m5: Mapping[str, tuple[int, str]],
    target_contigs: Sequence[str],
) -> tuple[str, list[str]]:
    """
    Reconcile masked-reference `@SQ M5` tags ONLY when contig length `LN` matches
    `ref_sq_ln_m5` identically. Fails closed (`ValueError`) on target-contig length
    mismatch, and preserves non-reference ALT `@SQ M5` tags untouched.
    """
    target_set = set(target_contigs)
    out_lines: list[str] = []
    reconciled_sqs: list[str] = []
    for line in str(raw_header_text).splitlines():
        if not line.startswith("@SQ\t"):
            out_lines.append(line)
            continue
        fields = line.split("\t")
        sn = ""
        ln_val: int | None = None
        m5_val: str | None = None
        for tok in fields[1:]:
            if tok.startswith("SN:"):
                sn = tok[3:].strip()
            elif tok.startswith("LN:"):
                raw_ln = tok[3:].strip()
                if raw_ln.isdigit():
                    ln_val = int(raw_ln)
            elif tok.startswith("M5:"):
                m5_val = tok[3:].strip()
        if sn in ref_sq_ln_m5:
            ref_ln, ref_m5 = ref_sq_ln_m5[sn]
            if ln_val != ref_ln:
                if sn in target_set:
                    raise ValueError(
                        f"Target contig {sn} length mismatch: remote LN={ln_val} != ref LN={ref_ln}"
                    )
                out_lines.append(line)
                continue
            if m5_val is not None and m5_val.lower() != ref_m5.lower():
                kept = [fields[0]]
                for tok in fields[1:]:
                    if not tok.startswith(("M5:", "UR:")):
                        kept.append(tok)
                kept.append(f"M5:{ref_m5.lower()}")
                out_lines.append("\t".join(kept))
                reconciled_sqs.append(sn)
                continue
        out_lines.append(line)
    return ("\n".join(out_lines) + "\n", reconciled_sqs)


def stage_per_contig_https_cram(
    *,
    item: Mapping[str, Any],
    urls: Sequence[str],
    ref_fa: pathlib.Path,
    expected_sq_md5: Mapping[str, str] | None,
    dest_path: pathlib.Path,
    work_dir: pathlib.Path,
    max_rate_mbps: int,
    env: Mapping[str, str],
    supervisor: ProcessGroupSupervisor,
    qos_probe_fn: Callable[[], MediaQoSSnapshot] | None = None,
    qos_sleep_fn: Callable[[float], None] | None = None,
    ignore_blackout: bool = False,
) -> tuple[bool, str, int]:
    """
    Stream a remote indexed BAM or CRAM into CRAM 3.1 in a single pass (zero 2x
    whole-genome ctg_*.cram duplication), writing the partial CRAM alongside dest_path
    so work_dir holds only the small index, with mirror failover and transient retries,
    honoring .crai index extensions on remote CRAMs, skipping remote idxstats on
    .cram/.crai sources, applying -x strip_tags, and enforcing media-stack QoS gating,
    dynamic `-@` clamping, and `nice -n 19 ionice -c 3`.
    """
    if not urls:
        return False, "PER_CONTIG_HTTPS_CRAM requires at least one URL", 0

    samtools = _resolve_tool("samtools", env)
    contigs = list(item.get("contigs") or [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"])
    dest_path.parent.mkdir(parents=True, exist_ok=True)
    part_cram = dest_path.with_name(f".{dest_path.name}.part.cram")
    part_crai = pathlib.Path(str(part_cram) + ".crai")
    strip_tags = str(item.get("strip_tags") or "").strip()

    supervisor.register_temp_path(part_cram)
    last_err = "no URLs succeeded"
    try:
        for url_idx, raw_u in enumerate(urls):
            wait_for_media_qos_clear(
                probe_fn=qos_probe_fn,
                sleep_fn=qos_sleep_fn,
                ignore_blackout=ignore_blackout,
            )
            u = normalize_gcs_to_https_url(raw_u)
            u_base = u.split("?", 1)[0].lower()
            is_cram_src = u_base.endswith(".cram")
            default_idx_url = u + (".crai" if is_cram_src else ".bai")
            explicit_idx = item.get("bai_url") or item.get("crai_url")
            if explicit_idx and url_idx == 0:
                idx_url = normalize_gcs_to_https_url(str(explicit_idx))
            elif explicit_idx and url_idx > 0:
                # Mirror-match custom index extension (e.g. SEQC2 .bai vs .bam.bai) on secondary URLs
                exp_s = str(explicit_idx)
                if exp_s.endswith(".bai") and not exp_s.endswith(".bam.bai") and u_base.endswith(".bam"):
                    idx_url = u[:-4] + ".bai"
                else:
                    idx_url = default_idx_url
            else:
                idx_url = default_idx_url
            idx_is_crai = is_cram_src or idx_url.split("?", 1)[0].lower().endswith(".crai")
            local_idx = work_dir / ("wgs_source.cram.crai" if idx_is_crai else "wgs_source.bam.bai")

            _remove_path_and_aria2(local_idx)
            ok_idx, msg_idx = download_single_url(
                idx_url,
                local_idx,
                max_rate_mbps=max_rate_mbps,
                env=env,
                supervisor=supervisor,
                qos_probe_fn=qos_probe_fn,
                ignore_blackout=ignore_blackout,
            )
            if not ok_idx:
                last_err = f"index download failed ({idx_url}): {msg_idx}"
                continue

            expected_sum: int | None = None
            if is_cram_src:
                target_contigs = contigs
            else:
                idx_remote = supervisor.run([samtools, "idxstats", "-X", u, str(local_idx)], env=env)
                if idx_remote.returncode != 0:
                    last_err = f"remote idxstats failed ({u}): {idx_remote.stderr.strip()}"
                    continue
                remote_counts = {
                    ln.split("\t")[0]: int(ln.split("\t")[2])
                    for ln in idx_remote.stdout.splitlines()
                    if len(ln.split("\t")) >= 3
                }
                target_contigs = [ctg for ctg in contigs if ctg in remote_counts]
                if not target_contigs:
                    last_err = f"no matching contigs found in remote BAM idxstats ({u})"
                    continue
                expected_sum = sum(remote_counts[ctg] for ctg in target_contigs)

            max_attempts = 2
            for _attempt in range(max_attempts):
                budget = wait_for_media_qos_clear(
                    probe_fn=qos_probe_fn,
                    sleep_fn=qos_sleep_fn,
                    ignore_blackout=ignore_blackout,
                )
                sam_threads = max(1, min(4, int(budget.samtools_threads)))
                view_cmd: list[str] = [samtools, "view", "-@", str(sam_threads), "-X", u, str(local_idx)]
                if strip_tags:
                    view_cmd.extend(["-x", strip_tags])
                view_cmd.extend(
                    [
                        "-T",
                        str(ref_fa),
                        "-O",
                        "cram,version=3.1,use_tok=0",
                        "--write-index",
                        "-o",
                        str(part_cram),
                        *target_contigs,
                    ]
                )
                wrapped_view_cmd = _wrap_low_priority_cmd(view_cmd, env=env)
                _remove_path_and_aria2(part_cram)
                res_view = supervisor.run(wrapped_view_cmd, env=env)
                if res_view.returncode != 0 and (
                    "validate_md5" in res_view.stderr or "M5 tag discrepancy" in res_view.stderr
                ):
                    hdr_res = supervisor.run([samtools, "view", "-H", "-X", u, str(local_idx)], env=env)
                    ref_sq_ln_m5 = _load_ref_sq_ln_m5(ref_fa, samtools, env, supervisor)
                    if hdr_res.returncode == 0 and ref_sq_ln_m5:
                        try:
                            reconciled_hdr, fixed_sqs = _reconcile_same_length_sq_m5_header(
                                hdr_res.stdout,
                                ref_sq_ln_m5,
                                target_contigs,
                            )
                        except ValueError as exc:
                            last_err = f"SQ M5 reconciliation rejected ({u}): {exc}"
                            break
                        if fixed_sqs:
                            clean_hdr_p = work_dir / "reconciled_sq_m5_header.sam"
                            clean_hdr_p.write_text(reconciled_hdr, encoding="utf-8")
                            stage1_cmd: list[str] = [samtools, "view", "-u", "-@", str(sam_threads)]
                            if strip_tags:
                                stage1_cmd.extend(["-x", strip_tags])
                            stage1_cmd.extend(["-X", u, str(local_idx), *target_contigs])
                            stage2_cmd: list[str] = [samtools, "reheader", "--no-PG", str(clean_hdr_p), "-"]
                            stage3_cmd: list[str] = [
                                samtools,
                                "view",
                                "-@",
                                str(sam_threads),
                                "-T",
                                str(ref_fa),
                                "-O",
                                "cram,version=3.1,use_tok=0",
                                "--write-index",
                                "-o",
                                str(part_cram),
                                "-",
                            ]
                            pipe_script = (
                                "set -euo pipefail; "
                                + " ".join(shlex.quote(tok) for tok in stage1_cmd)
                                + " | "
                                + " ".join(shlex.quote(tok) for tok in stage2_cmd)
                                + " | "
                                + " ".join(shlex.quote(tok) for tok in stage3_cmd)
                            )
                            _remove_path_and_aria2(part_cram)
                            try:
                                res_view = supervisor.run(
                                    _wrap_low_priority_cmd(["bash", "-c", pipe_script], env=env),
                                    env=env,
                                )
                            finally:
                                clean_hdr_p.unlink(missing_ok=True)
                if res_view.returncode != 0:
                    last_err = f"single-pass CRAM view failed ({u}): {res_view.stderr.strip()[-300:]}"
                    continue

                v_ok, v_msg = validate_cram_or_bam(
                    part_cram,
                    expected_sq_md5=expected_sq_md5,
                    expected_mapped_reads=expected_sum,
                    min_mapped_reads=(1 if expected_sum is None else 0),
                    env=env,
                )
                if not v_ok:
                    last_err = v_msg
                    continue

                sz = part_cram.stat().st_size + part_crai.stat().st_size
                os.replace(part_crai, pathlib.Path(str(dest_path) + ".crai"))
                os.replace(part_cram, dest_path)
                return True, v_msg, sz

        return False, last_err, 0
    finally:
        supervisor.unregister_temp_path(part_cram)
        _remove_path_and_aria2(part_cram)


def _atomic_write_json(path: pathlib.Path, payload: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f".{path.name}.tmp.{os.getpid()}")
    with open(tmp, "w", encoding="utf-8") as fh:
        json.dump(payload, fh, indent=2, sort_keys=True)
        fh.write("\n")
        fh.flush()
        os.fsync(fh.fileno())
    os.replace(tmp, path)


def _append_ledger(ledger_path: pathlib.Path, record: dict[str, Any]) -> None:
    ledger_path.parent.mkdir(parents=True, exist_ok=True)
    with open(ledger_path, "a", encoding="utf-8") as fh:
        fh.write(json.dumps(record, sort_keys=True) + "\n")
        fh.flush()
        os.fsync(fh.fileno())


def _load_completed_ids(*ledger_paths: pathlib.Path) -> set[str]:
    done: set[str] = set()
    for lp in ledger_paths:
        if not lp.exists():
            continue
        with open(lp, "r", encoding="utf-8") as fh:
            for line in fh:
                line = line.strip()
                if not line:
                    continue
                try:
                    rec = json.loads(line)
                    if rec.get("status") == "COMPLETED" and "id" in rec:
                        done.add(str(rec["id"]))
                except ValueError:
                    continue
    return done


def _is_item_already_staged(
    dest_path: pathlib.Path,
    item: dict[str, Any],
    done_ids: set[str],
    env: Mapping[str, str],
    references: Mapping[str, Any] | None = None,
    study_cache_root: pathlib.Path | None = None,
    prestage_dir: pathlib.Path | None = None,
) -> bool:
    recipe = item["transform_recipe"]
    if recipe in ("INPLACE_SYMLINK", "INPLACE_G4"):
        return dest_path.is_symlink() and dest_path.exists()
    post_action = item.get("post_action")
    if post_action in ("gunzip_faidx", "hisat2_build") and not dest_path.exists():
        pa_ok, _ = _verify_post_action_outputs(
            dest_path,
            item,
            references=references,
            study_cache_root=study_cache_root,
            prestage_dir=prestage_dir,
        )
        if not pa_ok:
            return False
        if post_action == "gunzip_faidx":
            target_fa = (
                pathlib.Path(str(dest_path)[: -len(".gz")])
                if dest_path.name.endswith(".gz")
                else dest_path
            )
            ok, _ = verify_artifact(target_fa, check_md5=False, env=env)
            return ok
        return True
    if not dest_path.exists() or dest_path.stat().st_size <= 0:
        return False
    pa_ok, _ = _verify_post_action_outputs(
        dest_path,
        item,
        references=references,
        study_cache_root=study_cache_root,
        prestage_dir=prestage_dir,
    )
    if not pa_ok:
        return False
    if dest_path.name.endswith(".cram"):
        crai = pathlib.Path(str(dest_path) + ".crai")
        if not crai.exists() or crai.stat().st_size <= 0:
            return False
        ok, _ = verify_artifact(dest_path, check_md5=False, env=env)
        return ok
    if item["id"] in done_ids:
        ok, _ = verify_artifact(dest_path, check_md5=False, env=env)
        return ok
    if item.get("md5"):
        ok, _ = verify_artifact(dest_path, expected_md5=item["md5"], check_md5=True, env=env)
        return ok
    ok, _ = verify_artifact(dest_path, check_md5=False, env=env)
    return ok


_RESERVED_TEST_HOSTS = frozenset({"example.com", "example.org", "example.net", "invalid", "test"})


def _probe_remote_content_length(
    url: str,
    timeout_sec: float = 10.0,
) -> int | None:
    """
    Best-effort HTTP/HTTPS Content-Length probe (HEAD with 1-byte Range GET fallback)
    so HTTP_RANGE_EXOME_CRAM_M can check local disk headroom before downloading a full BAM.
    """
    http_url = normalize_gcs_to_https_url(url)
    try:
        parsed = urllib.parse.urlsplit(http_url)
    except ValueError:
        return None
    scheme = parsed.scheme.lower()
    host = (parsed.hostname or "").lower()
    if scheme not in ("http", "https") or not host:
        return None
    if host in _RESERVED_TEST_HOSTS or host.endswith((".invalid", ".test", ".example")):
        return None

    headers = {"User-Agent": USER_AGENT}
    req_head = urllib.request.Request(http_url, headers=headers, method="HEAD")
    try:
        with urllib.request.urlopen(req_head, timeout=float(timeout_sec)) as resp:
            cl = resp.headers.get("Content-Length")
            if cl and cl.strip().isdigit() and int(cl.strip()) > 0:
                return int(cl.strip())
    except (urllib.error.URLError, TimeoutError, OSError, ValueError):
        pass

    req_range = urllib.request.Request(
        http_url,
        headers={**headers, "Range": "bytes=0-0"},
        method="GET",
    )
    try:
        with urllib.request.urlopen(req_range, timeout=float(timeout_sec)) as resp:
            cr = resp.headers.get("Content-Range") or ""
            if "/" in cr:
                total_tok = cr.rsplit("/", 1)[1].strip()
                if total_tok.isdigit() and int(total_tok) > 0:
                    return int(total_tok)
            cl = resp.headers.get("Content-Length")
            if getattr(resp, "status", None) == 200 and cl and cl.strip().isdigit() and int(cl.strip()) > 0:
                return int(cl.strip())
    except (urllib.error.URLError, TimeoutError, OSError, ValueError):
        pass
    return None


def _estimate_exome_bam_bytes(
    url: str,
    item: Mapping[str, Any],
    timeout_sec: float = 10.0,
) -> int:
    probed = _probe_remote_content_length(url, timeout_sec=timeout_sec)
    if probed is not None and probed > 0:
        return probed
    if item.get("est_source_bytes"):
        return max(1, int(item["est_source_bytes"]))
    est_tmp = max(0, int(item.get("est_tmp_bytes") or 0))
    est_dest = max(0, int(item.get("est_dest_bytes") or 0))
    if est_tmp > 0 or est_dest > 0:
        return max(est_tmp, est_dest * 3)
    return 8 * (1024**3)


def _can_fit_local_exome_bam(
    work_dir: pathlib.Path,
    required_bam_bytes: int,
    est_dest_bytes: int = 0,
    min_free_gb: float | None = None,
) -> tuple[bool, int, int]:
    """
    Return `(fits_locally, free_disk_bytes, projected_remaining_bytes)` checking whether
    `work_dir` can hold `required_bam_bytes + est_dest_bytes` above `min_free_gb`
    (default 2.0 GiB safety floor when unspecified).
    """
    probe = validate_media_backups_path(work_dir, label="exome_work_dir")
    while not probe.exists() and probe != probe.parent:
        probe = probe.parent
    st = os.statvfs(str(probe))
    free_bytes = int(st.f_bavail) * int(st.f_frsize)
    eff_floor_gb = 2.0 if min_free_gb is None else max(0.0, float(min_free_gb))
    floor_bytes = int(eff_floor_gb * (1024**3))
    needed_bytes = max(0, int(required_bam_bytes)) + max(0, int(est_dest_bytes))
    projected_free = free_bytes - needed_bytes
    return (projected_free >= floor_bytes), free_bytes, projected_free


def stage_http_range_exome_cram(
    *,
    item: Mapping[str, Any],
    urls: Sequence[str],
    bed_path: pathlib.Path,
    ref_fa: pathlib.Path,
    expected_sq_md5: Mapping[str, str] | None,
    dest_path: pathlib.Path,
    work_dir: pathlib.Path,
    max_rate_mbps: int,
    env: Mapping[str, str],
    supervisor: ProcessGroupSupervisor,
    qos_probe_fn: Callable[[], MediaQoSSnapshot] | None = None,
    qos_sleep_fn: Callable[[float], None] | None = None,
    ignore_blackout: bool = False,
    thread_plan: RecipeThreadPlan | None = None,
    min_free_gb: float | None = None,
    cmd_recorder: list[list[str]] | None = None,
) -> tuple[bool, str, int]:
    """
    Stage an exome-sliced CRAM 3.1 from a remote BAM:
    - Whenever local disk headroom can fit the full BAM, download it to `work_dir` via
      resilient HTTP (`aria2c` / `curl -C -` with retries), fetch `.bai` (or index locally
      via `samtools index` if unavailable), run local `samtools view -@ <threads> -M -L <bed>
      <local_bam> -T <ref> -O cram,version=3.1,use_tok=0 --write-index -o <part_cram>`, and
      delete the raw BAM (+ `.bai`) in `finally:`.
    - Fall back to remote multi-interval `samtools view -M -L <bed> -X ...` only when local
      disk space cannot fit the full BAM.
    """
    if not urls:
        return False, "no URLs", 0
    if not bed_path.exists():
        return False, f"missing bed_path for HTTP_RANGE_EXOME_CRAM_M: {bed_path}", 0

    work_dir.mkdir(parents=True, exist_ok=True)
    dest_path.parent.mkdir(parents=True, exist_ok=True)
    samtools = _resolve_tool("samtools", env)
    part_cram = work_dir / f"{dest_path.name}.part.cram"
    part_crai = pathlib.Path(str(part_cram) + ".crai")
    est_dest_bytes = max(0, int(item.get("est_dest_bytes") or 0))

    supervisor.register_temp_path(part_cram)
    last_err = "no URLs"
    try:
        for url_idx, u in enumerate(urls):
            _remove_path_and_aria2(part_cram)
            explicit_bai = item.get("bai_url")
            u_clean = str(u).split("?", 1)[0].lower()
            if explicit_bai and url_idx == 0:
                bai_url = str(explicit_bai)
            elif explicit_bai and url_idx > 0:
                exp_s = str(explicit_bai).split("?", 1)[0].lower()
                if exp_s.endswith(".bai") and not exp_s.endswith(".bam.bai") and u_clean.endswith(".bam"):
                    bai_url = str(u)[:-4] + ".bai"
                else:
                    bai_url = str(u) + ".bai"
            else:
                bai_url = str(u) + ".bai"

            req_bam_bytes = _estimate_exome_bam_bytes(str(u), item)
            fits_local, _free_b, _proj_b = _can_fit_local_exome_bam(
                work_dir=work_dir,
                required_bam_bytes=req_bam_bytes,
                est_dest_bytes=est_dest_bytes,
                min_free_gb=min_free_gb,
            )

            if fits_local:
                url_sha8 = hashlib.sha256(str(u).encode("utf-8")).hexdigest()[:8]
                local_bam = work_dir / f"local_exome.{url_sha8}.bam"
                local_bai = pathlib.Path(f"{local_bam}.bai")
                try:
                    ok_bam, msg_bam = download_single_url(
                        url=str(u),
                        part_path=local_bam,
                        max_rate_mbps=max_rate_mbps,
                        env=env,
                        supervisor=supervisor,
                        qos_probe_fn=qos_probe_fn,
                        qos_sleep_fn=qos_sleep_fn,
                        ignore_blackout=ignore_blackout,
                    )
                    if not ok_bam:
                        last_err = f"local bam download failed: {msg_bam}"
                        continue
                    supervisor.register_temp_path(local_bam)

                    budget = wait_for_media_qos_clear(
                        probe_fn=qos_probe_fn,
                        sleep_fn=qos_sleep_fn,
                        ignore_blackout=ignore_blackout,
                    )
                    if budget.tier not in ("minimal_sprint", "normal_idle"):
                        sam_threads = max(1, min(4, int(budget.samtools_threads)))
                    elif thread_plan is not None:
                        sam_threads = max(1, int(budget.samtools_threads), int(thread_plan.view_threads))
                    else:
                        sam_threads = max(1, min(8, int(budget.samtools_threads)))

                    ok_bai, _ = download_single_url(
                        url=bai_url,
                        part_path=local_bai,
                        max_rate_mbps=max_rate_mbps,
                        env=env,
                        supervisor=supervisor,
                        qos_probe_fn=qos_probe_fn,
                        qos_sleep_fn=qos_sleep_fn,
                        ignore_blackout=ignore_blackout,
                    )
                    if ok_bai and local_bai.exists() and local_bai.stat().st_size > 0:
                        supervisor.register_temp_path(local_bai)
                        try:
                            os.utime(local_bai, None)
                        except OSError:
                            pass
                    else:
                        _remove_path_and_aria2(local_bai)
                        supervisor.register_temp_path(local_bai)
                        idx_cmd = _wrap_low_priority_cmd(
                            [samtools, "index", "-@", str(sam_threads), str(local_bam), str(local_bai)],
                            env=env,
                        )
                        if cmd_recorder is not None:
                            cmd_recorder.append(list(idx_cmd))
                        idx_res = supervisor.run(idx_cmd, env=env)
                        if idx_res.returncode != 0 or not local_bai.exists() or local_bai.stat().st_size <= 0:
                            last_err = (
                                f"local samtools index failed (rc={idx_res.returncode}): "
                                f"{idx_res.stderr.strip()[-250:]}"
                            )
                            continue

                    view_cmd = _wrap_low_priority_cmd(
                        [
                            samtools,
                            "view",
                            "-@",
                            str(sam_threads),
                            "-M",
                            "-L",
                            str(bed_path),
                            str(local_bam),
                            "-T",
                            str(ref_fa),
                            "-O",
                            "cram,version=3.1,use_tok=0",
                            "--write-index",
                            "-o",
                            str(part_cram),
                        ],
                        env=env,
                    )
                    if cmd_recorder is not None:
                        cmd_recorder.append(list(view_cmd))
                    res_view = supervisor.run(view_cmd, env=env)
                    if res_view.returncode != 0:
                        _remove_path_and_aria2(part_cram)
                        last_err = (
                            f"local samtools view -M -L failed (rc={res_view.returncode}): "
                            f"{res_view.stderr.strip()[-300:]}"
                        )
                        continue
                    if not part_crai.exists() or part_crai.stat().st_size <= 0:
                        _remove_path_and_aria2(part_cram)
                        last_err = "missing .crai index from local samtools view --write-index"
                        continue
                finally:
                    supervisor.unregister_temp_path(local_bam)
                    supervisor.unregister_temp_path(local_bai)
                    _remove_path_and_aria2(local_bam)
                    _remove_path_and_aria2(local_bai)
            else:
                local_bai = work_dir / "remote_exome.bam.bai"
                try:
                    ok_bai, msg_bai = download_single_url(
                        bai_url,
                        local_bai,
                        max_rate_mbps=max_rate_mbps,
                        env=env,
                        supervisor=supervisor,
                        qos_probe_fn=qos_probe_fn,
                        qos_sleep_fn=qos_sleep_fn,
                        ignore_blackout=ignore_blackout,
                    )
                    if not ok_bai:
                        last_err = f"bai download failed: {msg_bai}"
                        continue
                    supervisor.register_temp_path(local_bai)
                    ok_sl, msg_sl = slice_bam_exome_to_cram(
                        bam_source=str(u),
                        bai_path=local_bai,
                        bed_path=bed_path,
                        ref_fasta=ref_fa,
                        out_cram=part_cram,
                        env=env,
                        supervisor=supervisor,
                        cmd_recorder=cmd_recorder,
                        qos_probe_fn=qos_probe_fn,
                        qos_sleep_fn=qos_sleep_fn,
                        ignore_blackout=ignore_blackout,
                    )
                    if not ok_sl:
                        last_err = msg_sl
                        continue
                finally:
                    supervisor.unregister_temp_path(local_bai)
                    _remove_path_and_aria2(local_bai)

            v_ok, v_msg = validate_cram_or_bam(
                part_cram,
                expected_sq_md5=expected_sq_md5,
                min_mapped_reads=1,
                env=env,
            )
            if v_ok:
                sz = part_cram.stat().st_size + part_crai.stat().st_size
                os.replace(part_crai, pathlib.Path(str(dest_path) + ".crai"))
                os.replace(part_cram, dest_path)
                return True, v_msg, sz
            last_err = v_msg

        return False, last_err, 0
    finally:
        supervisor.unregister_temp_path(part_cram)
        _remove_path_and_aria2(part_cram)


def _execute_item(
    *,
    item: dict[str, Any],
    dest_path: pathlib.Path,
    references: Mapping[str, Any],
    sandbox: StudySandboxEnv,
    max_rate_mbps: int,
    supervisor: ProcessGroupSupervisor,
    qos_probe_fn: Callable[[], MediaQoSSnapshot] | None = None,
    qos_sleep_fn: Callable[[float], None] | None = None,
    on_qos_pause: Callable[[str, StudyNetworkQoSBudget, MediaQoSSnapshot], None] | None = None,
    ignore_blackout: bool = False,
    thread_plan: RecipeThreadPlan | None = None,
    min_free_gb: float | None = None,
) -> tuple[bool, str, int]:
    """Execute one manifest item's transform_recipe (+ optional post_action) and promote atomically."""
    iid = str(item["id"])
    recipe = str(item["transform_recipe"])
    env = sandbox.env
    work_dir = sandbox.tmp_dir / f"item_{re.sub(r'[^A-Za-z0-9_.-]+', '_', iid)}_{os.getpid()}"
    work_dir.mkdir(parents=True, exist_ok=True)
    supervisor.register_temp_path(work_dir)

    ref_id = item.get("ref_fasta_id")
    ref_entry = references.get(ref_id, {}) if ref_id else {}
    ref_fa = (
        _resolve_manifest_path(str(ref_entry["fasta_path"]), sandbox.study_cache_root, sandbox.prestage_dir)
        if ref_entry.get("fasta_path")
        else None
    )
    bwa_prefix = (
        _resolve_manifest_path(
            str(ref_entry.get("bwa_prefix") or ref_entry.get("fasta_path")),
            sandbox.study_cache_root,
            sandbox.prestage_dir,
        )
        if ref_entry.get("bwa_prefix") or ref_entry.get("fasta_path")
        else ref_fa
    )
    hisat2_prefix = (
        _resolve_manifest_path(str(ref_entry["hisat2_prefix"]), sandbox.study_cache_root, sandbox.prestage_dir)
        if ref_entry.get("hisat2_prefix")
        else None
    )
    expected_sq_md5: Mapping[str, str] | None = (
        item.get("expected_sq_md5_subset") or ref_entry.get("expected_sq_md5_subset") or None
    )
    urls: list[str] = list(item.get("urls") or ([] if not item.get("url") else [item["url"]]))
    samtools = _resolve_tool("samtools", env)

    try:
        dest_path.parent.mkdir(parents=True, exist_ok=True)

        if recipe in ("INPLACE_SYMLINK", "INPLACE_G4"):
            src = _resolve_manifest_path(str(item["source_path"]), sandbox.study_cache_root, sandbox.prestage_dir)
            if not src.exists():
                return False, f"missing symlink source: {src}", 0
            tmp_link = dest_path.with_name(f".{dest_path.name}.tmp.{os.getpid()}")
            _remove_path_and_aria2(tmp_link)
            os.symlink(src, tmp_link)
            os.replace(tmp_link, dest_path)
            return True, "symlink OK", 0

        if recipe == "STATIC_DOWNLOAD":
            post_act = item.get("post_action")
            if not urls and post_act:
                if item.get("source_path"):
                    src_local = _resolve_manifest_path(
                        str(item["source_path"]), sandbox.study_cache_root, sandbox.prestage_dir
                    )
                elif post_act == "gunzip_faidx":
                    src_local = dest_path.with_name(dest_path.name + ".gz")
                else:
                    return False, f"STATIC_DOWNLOAD {iid} has empty urls and no source_path for {post_act}", 0
                if not src_local.exists():
                    return False, f"missing local source_path for {post_act}: {src_local}", 0
                pa_ok, pa_msg = _run_post_action(
                    str(post_act),
                    src_local,
                    dest_path,
                    item,
                    references,
                    sandbox.study_cache_root,
                    sandbox.prestage_dir,
                    work_dir,
                    env,
                    supervisor,
                )
                if not pa_ok:
                    return False, pa_msg, 0
                v_ok, v_msg = verify_artifact(dest_path, expected_md5=item.get("md5"), env=env)
                if not v_ok:
                    return False, v_msg, 0
                sc_ok, sc_msg = _verify_post_action_outputs(
                    dest_path,
                    item,
                    references=references,
                    study_cache_root=sandbox.study_cache_root,
                    prestage_dir=sandbox.prestage_dir,
                )
                if not sc_ok:
                    return False, sc_msg, 0
                return True, pa_msg, dest_path.stat().st_size if dest_path.exists() else 0

            if not urls and item.get("source_path"):
                src_local = _resolve_manifest_path(
                    str(item["source_path"]), sandbox.study_cache_root, sandbox.prestage_dir
                )
                if not src_local.exists():
                    return False, f"missing local source_path for STATIC_DOWNLOAD: {src_local}", 0
                part_file = work_dir / f"{dest_path.name}.local.part"
                shutil.copy2(src_local, part_file)
            else:
                dl_ok, part_file, dl_msg = download_with_mirrors(
                    urls=urls,
                    tmp_dir=work_dir,
                    dest_name=dest_path.name,
                    max_rate_mbps=max_rate_mbps,
                    expected_md5=item.get("md5"),
                    env=env,
                    supervisor=supervisor,
                    qos_probe_fn=qos_probe_fn,
                    ignore_blackout=ignore_blackout,
                )
                if not dl_ok or part_file is None:
                    return False, dl_msg, 0

            v_ok, v_msg = verify_artifact(part_file, expected_md5=item.get("md5"), env=env)
            if not v_ok:
                return False, v_msg, 0
            os.replace(part_file, dest_path)
            if post_act:
                pa_ok, pa_msg = _run_post_action(
                    str(post_act),
                    dest_path,
                    dest_path,
                    item,
                    references,
                    sandbox.study_cache_root,
                    sandbox.prestage_dir,
                    work_dir,
                    env,
                    supervisor,
                )
                if not pa_ok:
                    return False, pa_msg, 0
                sc_ok, sc_msg = _verify_post_action_outputs(
                    dest_path,
                    item,
                    references=references,
                    study_cache_root=sandbox.study_cache_root,
                    prestage_dir=sandbox.prestage_dir,
                )
                if not sc_ok:
                    return False, sc_msg, 0
            return True, "STATIC_DOWNLOAD OK", dest_path.stat().st_size if dest_path.exists() else 0

        if recipe == "DIRECT_CRAM":
            part_cram = work_dir / f"{dest_path.name}.part.cram"
            part_crai = pathlib.Path(str(part_cram) + ".crai")
            strip_tags = item.get("strip_tags")
            last_err = "no URLs supplied"
            for url_idx, u in enumerate(urls):
                _remove_path_and_aria2(part_cram)
                u_norm = normalize_gcs_to_https_url(u)
                u_base = u_norm.split("?", 1)[0].strip().lower()
                is_cram_src = u_base.endswith(".cram")
                if is_cram_src and not strip_tags and dest_path.name.lower().endswith(".cram"):
                    ok_dl, msg_dl = download_single_url(
                        u,
                        part_cram,
                        max_rate_mbps=max_rate_mbps,
                        env=env,
                        supervisor=supervisor,
                        qos_probe_fn=qos_probe_fn,
                        qos_sleep_fn=qos_sleep_fn,
                        ignore_blackout=ignore_blackout,
                    )
                    if not ok_dl:
                        last_err = msg_dl
                        continue
                    explicit_idx = item.get("bai_url") or item.get("crai_url")
                    if explicit_idx and url_idx == 0:
                        crai_url = normalize_gcs_to_https_url(str(explicit_idx))
                    elif "?" in u_norm:
                        base_part, query_part = u_norm.split("?", 1)
                        crai_url = f"{base_part}.crai?{query_part}"
                    else:
                        crai_url = u_norm + ".crai"
                    ok_idx, _ = download_single_url(
                        crai_url,
                        part_crai,
                        max_rate_mbps=max_rate_mbps,
                        env=env,
                        supervisor=supervisor,
                        qos_probe_fn=qos_probe_fn,
                        qos_sleep_fn=qos_sleep_fn,
                        ignore_blackout=ignore_blackout,
                    )
                    if not ok_idx or not part_crai.exists():
                        idx_r = supervisor.run([samtools, "index", str(part_cram)], env=env)
                        if idx_r.returncode != 0:
                            last_err = idx_r.stderr.strip()
                            continue
                else:
                    if ref_fa is None:
                        return False, f"DIRECT_CRAM transcode requires ref_fasta_id on {iid}", 0
                    budget = wait_for_media_qos_clear(
                        probe_fn=qos_probe_fn,
                        sleep_fn=qos_sleep_fn,
                        ignore_blackout=ignore_blackout,
                    )
                    eff_rate = max(1, min(int(max_rate_mbps), int(budget.download_mb_s)))
                    sam_threads = (
                        thread_plan.view_threads
                        if thread_plan is not None
                        else max(1, min(4, int(budget.samtools_threads)))
                    )
                    extra_x = f"-x {shlex.quote(str(strip_tags))} " if strip_tags else ""
                    if (
                        u.startswith("gs://")
                        and budget.tier == "minimal_sprint"
                        and shutil.which("gsutil", path=(env or os.environ).get("PATH"))
                    ):
                        src_stream = f"{shlex.quote(_resolve_tool('gsutil', env))} cat {shlex.quote(u)}"
                    else:
                        stream_u = normalize_gcs_to_https_url(u)
                        src_stream = (
                            f"curl -fsSL --retry 5 --retry-delay 5 --limit-rate {eff_rate}M "
                            f"-A {shlex.quote(USER_AGENT)} {shlex.quote(stream_u)}"
                        )
                    sh_cmd = (
                        f"set -euo pipefail; {src_stream} | "
                        f"{shlex.quote(samtools)} view -@ {sam_threads} {extra_x}-T {shlex.quote(str(ref_fa))} "
                        f"-O cram,version=3.1,use_tok=0 --write-index -o {shlex.quote(str(part_cram))} -"
                    )
                    res = supervisor.run(_wrap_low_priority_cmd(["bash", "-c", sh_cmd], env=env), env=env)
                    if res.returncode != 0:
                        last_err = res.stderr.strip()[-300:]
                        continue
                v_ok, v_msg = validate_cram_or_bam(part_cram, expected_sq_md5=expected_sq_md5, min_mapped_reads=1, env=env)
                if v_ok:
                    if ref_fa is not None and should_auto_markdup_external(
                        str(item.get("dataset_id") or ""),
                        recipe,
                        item.get("library_prep"),
                    ):
                        md_ok, md_msg = _probe_and_markdup_cram_if_unmarked(
                            part_cram,
                            ref_fasta=ref_fa,
                            work_dir=work_dir / "ext_md",
                            env=env,
                            supervisor=supervisor,
                            thread_plan=thread_plan,
                        )
                        if not md_ok:
                            return False, md_msg, 0
                    sz = part_cram.stat().st_size + part_crai.stat().st_size
                    os.replace(part_crai, pathlib.Path(str(dest_path) + ".crai"))
                    os.replace(part_cram, dest_path)
                    return True, v_msg, sz
                last_err = v_msg
            return False, last_err, 0

        if recipe == "HTTP_RANGE_EXOME_CRAM_M":
            if ref_fa is None or not item.get("bed_path"):
                return False, f"HTTP_RANGE_EXOME_CRAM_M requires ref_fasta_id and bed_path on {iid}", 0
            bed_path = _resolve_manifest_path(str(item["bed_path"]), sandbox.study_cache_root, sandbox.prestage_dir)
            ok_hr, msg_hr, sz_hr = stage_http_range_exome_cram(
                item=item,
                urls=urls,
                bed_path=bed_path,
                ref_fa=ref_fa,
                expected_sq_md5=expected_sq_md5,
                dest_path=dest_path,
                work_dir=work_dir,
                max_rate_mbps=max_rate_mbps,
                env=env,
                supervisor=supervisor,
                qos_probe_fn=qos_probe_fn,
                qos_sleep_fn=qos_sleep_fn,
                ignore_blackout=ignore_blackout,
                thread_plan=thread_plan,
                min_free_gb=min_free_gb,
            )
            if ok_hr and should_auto_markdup_external(
                str(item.get("dataset_id") or ""),
                recipe,
                item.get("library_prep"),
            ):
                md_ok, md_msg = _probe_and_markdup_cram_if_unmarked(
                    dest_path,
                    ref_fasta=ref_fa,
                    work_dir=work_dir / "ext_md",
                    env=env,
                    supervisor=supervisor,
                    thread_plan=thread_plan,
                )
                if not md_ok:
                    return False, md_msg, 0
                crai_p = pathlib.Path(str(dest_path) + ".crai")
                sz_hr = dest_path.stat().st_size + (crai_p.stat().st_size if crai_p.exists() else 0)
                msg_hr = f"{msg_hr}; {md_msg}"
            return ok_hr, msg_hr, sz_hr

        if recipe == "PER_CONTIG_HTTPS_CRAM":
            if ref_fa is None:
                return False, f"PER_CONTIG_HTTPS_CRAM requires ref_fasta_id on {iid}", 0
            ok_pc, msg_pc, sz_pc = stage_per_contig_https_cram(
                item=item,
                urls=urls,
                ref_fa=ref_fa,
                expected_sq_md5=expected_sq_md5,
                dest_path=dest_path,
                work_dir=work_dir,
                max_rate_mbps=max_rate_mbps,
                env=env,
                supervisor=supervisor,
                qos_probe_fn=qos_probe_fn,
                qos_sleep_fn=qos_sleep_fn,
                ignore_blackout=ignore_blackout,
            )
            if ok_pc and should_auto_markdup_external(
                str(item.get("dataset_id") or ""),
                recipe,
                item.get("library_prep"),
            ):
                md_ok, md_msg = _probe_and_markdup_cram_if_unmarked(
                    dest_path,
                    ref_fasta=ref_fa,
                    work_dir=work_dir / "ext_md",
                    env=env,
                    supervisor=supervisor,
                    thread_plan=thread_plan,
                )
                if not md_ok:
                    return False, md_msg, 0
                crai_p = pathlib.Path(str(dest_path) + ".crai")
                sz_pc = dest_path.stat().st_size + (crai_p.stat().st_size if crai_p.exists() else 0)
                msg_pc = f"{msg_pc}; {md_msg}"
            return ok_pc, msg_pc, sz_pc

        if recipe == "BAM_REHEADER_COLLATE_BWA_CRAM":
            if ref_fa is None or bwa_prefix is None:
                return False, f"BAM_REHEADER_COLLATE_BWA_CRAM requires ref_fasta_id on {iid}", 0
            try:
                bwa_prefix = ensure_bwa_index(ref_fa, bwa_prefix, sandbox, supervisor)
            except RuntimeError as exc:
                return False, str(exc), 0
            dl_ok, src_bam_part, dl_msg = download_with_mirrors(
                urls=urls,
                tmp_dir=work_dir,
                dest_name="input.bam",
                max_rate_mbps=max_rate_mbps,
                env=env,
                supervisor=supervisor,
                qos_probe_fn=qos_probe_fn,
                ignore_blackout=ignore_blackout,
            )
            if not dl_ok or src_bam_part is None:
                return False, dl_msg, 0
            fq_gz = work_dir / "collated.fq.gz"
            unsorted_bam = work_dir / "realigned.unsorted.bam"
            part_cram = work_dir / f"{dest_path.name}.part.cram"
            part_crai = pathlib.Path(str(part_cram) + ".crai")
            bwa = _resolve_tool("bwa", env)
            pigz = _resolve_tool("pigz", env)
            sample = str(item.get("sample_name") or item.get("dataset_id") or iid)
            rg = f"@RG\\tID:{iid}\\tSM:{sample}\\tLB:{iid}\\tPL:ILLUMINA"
            c_plan = thread_plan if thread_plan is not None else solve_recipe_thread_plan(4, 12)
            c_bwa_k = f"-K {c_plan.bwa_explicit_batch_bases} " if c_plan.bwa_explicit_batch_bases is not None else ""
            c_pigz_t = max(4, c_plan.pigz_threads)
            collate_steps = [
                PipelineStep(
                    label="collate_bam_to_fq_gz",
                    shell_cmd=(
                        f"set -euo pipefail; "
                        f"{shlex.quote(samtools)} collate -@ {c_plan.view_threads} -u -O {shlex.quote(str(src_bam_part))} {shlex.quote(str(work_dir / 'col'))} | "
                        f"{shlex.quote(samtools)} fastq -@ {c_plan.view_threads} -N -0 /dev/null -s /dev/null - | "
                        f"{shlex.quote(pigz)} -1 -p {c_pigz_t} > {shlex.quote(str(fq_gz))}"
                    ),
                    unlink_paths=(src_bam_part,),
                ),
                PipelineStep(
                    label="bwa_realign_grch38",
                    shell_cmd=(
                        f"set -euo pipefail; "
                        f"{shlex.quote(pigz)} -dc {shlex.quote(str(fq_gz))} | "
                        f"{shlex.quote(bwa)} mem -t {c_plan.align_threads} -p {c_bwa_k}-Y -R {shlex.quote(rg)} {shlex.quote(str(bwa_prefix))} - | "
                        f"{shlex.quote(samtools)} view -@ {c_plan.view_threads} -b -1 -o {shlex.quote(str(unsorted_bam))} -"
                    ),
                    unlink_paths=(fq_gz,),
                ),
                PipelineStep(
                    label="sort_markdup_realigned_cram31"
                    if should_mark_duplicates(str(item.get("dataset_id") or ""), recipe, item.get("library_prep"))
                    else "sort_realigned_cram31",
                    shell_cmd=(
                        f"set -euo pipefail; "
                        f"{shlex.quote(samtools)} fixmate -@ {c_plan.view_threads} -m -u {shlex.quote(str(unsorted_bam))} - | "
                        f"{shlex.quote(samtools)} sort -@ {c_plan.sort_threads} -m {c_plan.sort_mem_mib}M "
                        f"-u -T {shlex.quote(str(work_dir / 'sort'))} - | "
                        f"{shlex.quote(samtools)} markdup -@ {c_plan.sort_threads} -S -d 2500 "
                        f"-f {shlex.quote(str(dest_path) + '.markdup.stats.txt')} "
                        f"-T {shlex.quote(str(work_dir / 'markdup_tmp'))} "
                        f"--reference {shlex.quote(str(ref_fa))} -O cram,version=3.1,use_tok=0 "
                        f"--write-index - {shlex.quote(str(part_cram))}"
                    ),
                    unlink_paths=(unsorted_bam,),
                )
                if should_mark_duplicates(str(item.get("dataset_id") or ""), recipe, item.get("library_prep"))
                else PipelineStep(
                    label="sort_realigned_cram31",
                    argv=(
                        samtools,
                        "sort",
                        "-@",
                        str(c_plan.sort_threads),
                        "-m",
                        f"{c_plan.sort_mem_mib}M",
                        "-T",
                        str(work_dir / "sort"),
                        "-O",
                        "cram,version=3.1,use_tok=0",
                        "--reference",
                        str(ref_fa),
                        "--write-index",
                        "-o",
                        str(part_cram),
                        str(unsorted_bam),
                    ),
                    unlink_paths=(unsorted_bam,),
                ),
            ]
            ok_st, msg_st = execute_serialized_steps(
                collate_steps,
                work_dir=work_dir,
                env=env,
                supervisor=supervisor,
                qos_probe_fn=qos_probe_fn,
                qos_sleep_fn=qos_sleep_fn,
                on_qos_pause=on_qos_pause,
                ignore_blackout=ignore_blackout,
            )
            if not ok_st:
                return False, msg_st, 0
            v_ok, v_msg = validate_cram_or_bam(part_cram, expected_sq_md5=expected_sq_md5, min_mapped_reads=1, env=env)
            if not v_ok:
                return False, v_msg, 0
            sz = part_cram.stat().st_size + part_crai.stat().st_size
            os.replace(part_crai, pathlib.Path(str(dest_path) + ".crai"))
            os.replace(part_cram, dest_path)
            return True, v_msg, sz

        # SRA-based streaming / fgumi recipes
        if ref_fa is None:
            return False, f"{recipe} requires ref_fasta_id on {iid}", 0
        raw_accs = item.get("sra_accessions") or ([item["sra_accession"]] if item.get("sra_accession") else [])
        accessions = [str(a).strip() for a in raw_accs if str(a).strip()]
        if not accessions and urls:
            # Infer accession(s) from URL tail(s), preserving multi-run distinct URL stems
            inferred_accs: list[str] = []
            for raw_u in urls:
                stem = pathlib.Path(str(raw_u).split("?", 1)[0].rstrip("/")).name.split(".")[0]
                if stem and stem not in inferred_accs:
                    inferred_accs.append(stem)
            accessions = inferred_accs
        if not accessions:
            return False, f"{recipe} requires sra_accession(s) or urls on {iid}", 0

        sample = str(item.get("sample_name") or item.get("dataset_id") or iid)
        paired = bool(item.get("paired", True))
        per_acc_crams: list[pathlib.Path] = []
        vdb_val = shutil.which("vdb-validate", path=env.get("PATH"))
        item_resume_dir = _item_resume_dir(sandbox.tmp_dir, iid)
        used_item_resume_dir = item_resume_dir.is_dir()
        chunk_threshold_bytes = _resolve_large_sra_chunk_threshold_bytes(env)

        if recipe in (
            "SRA_STREAM_BWA_CRAM",
            "SRA_SAMDUMP_RX_CRAM",
            "SRA_FGUMI_DUPLEX_CRAM",
            "SRA_FGUMI_SIMPLEX_CRAM",
            "SRA_TECH_FGUMI_SIMPLEX_CRAM",
        ):
            if bwa_prefix is None:
                return False, f"{recipe} requires bwa_prefix/ref_fasta_id on {iid}", 0
            try:
                bwa_prefix = ensure_bwa_index(ref_fa, bwa_prefix, sandbox, supervisor)
            except RuntimeError as exc:
                return False, str(exc), 0

        preserve_rx_tags = recipe == "SRA_SAMDUMP_RX_CRAM"
        can_chunk_bwa = recipe in ("SRA_STREAM_BWA_CRAM", "SRA_SAMDUMP_RX_CRAM") and paired

        for acc_idx, acc in enumerate(accessions):
            safe_acc = re.sub(r"[^A-Za-z0-9_.-]+", "_", acc)
            run_resume_dir = _run_resume_dir(item_resume_dir, acc_idx, acc, len(accessions))
            chunks_dir = run_resume_dir / "chunks"
            split_done_path = chunks_dir / ".split_done"
            sra_resume_path = run_resume_dir / f"{acc}.sra"
            persisted_acc_cram = item_resume_dir / f"acc_{acc_idx:03d}_{safe_acc}.cram"
            persisted_acc_crai = pathlib.Path(f"{persisted_acc_cram}.crai")

            # Multi-run preemption resume: skip already-completed & validated per-run CRAMs
            if (
                len(accessions) > 1
                and can_chunk_bwa
                and persisted_acc_cram.is_file()
                and persisted_acc_crai.is_file()
                and persisted_acc_crai.stat().st_size > 0
            ):
                ok_prev, _ = validate_cram_or_bam(
                    persisted_acc_cram,
                    expected_sq_md5=expected_sq_md5,
                    min_mapped_reads=1,
                    env=env,
                )
                if ok_prev:
                    used_item_resume_dir = True
                    shutil.rmtree(run_resume_dir, ignore_errors=True)
                    per_acc_crams.append(persisted_acc_cram)
                    continue
                _remove_path_and_aria2(persisted_acc_cram)

            had_existing_resume_dir = run_resume_dir.is_dir()
            if had_existing_resume_dir:
                for aria2_p in list(run_resume_dir.glob("*.aria2")):
                    companion_p = pathlib.Path(str(aria2_p)[: -len(".aria2")])
                    _remove_path_and_aria2(companion_p)
                    _remove_path_and_aria2(aria2_p)
                for partial_p in list(run_resume_dir.glob("*.part")):
                    _remove_path_and_aria2(partial_p)

            has_valid_split = (
                can_chunk_bwa
                and _load_valid_split_done(split_done_path, chunks_dir, samtools, env, supervisor) is not None
            )

            sra_local: pathlib.Path | None = None
            use_chunked_bwa = False

            if has_valid_split:
                # .split_done already verified -> skip SRA download completely!
                use_chunked_bwa = True
                sra_local = sra_resume_path if sra_resume_path.exists() else None
            else:
                acc_urls = (
                    [u for u in urls if acc in u]
                    or (list(urls) if len(accessions) == 1 and urls else [])
                ) or [
                    f"https://sra-pub-run-odp.s3.amazonaws.com/sra/{acc}/{acc}",
                    f"https://sra-downloadb.be-md.ncbi.nlm.nih.gov/sos5/sra-pub-zq-11/SRR000/{acc}/{acc}.lite.1",
                ]

                reused_existing_sra = False
                if can_chunk_bwa and sra_resume_path.exists():
                    if _is_reusable_sra_archive(
                        sra_resume_path,
                        expected_sra_md5=(item.get("sra_md5") if len(accessions) == 1 else None),
                        expected_sra_bytes=(item.get("sra_bytes") if len(accessions) == 1 else None),
                        vdb_val=vdb_val,
                        env=env,
                        supervisor=supervisor,
                    ):
                        reused_existing_sra = True
                    else:
                        _remove_path_and_aria2(sra_resume_path)

                if reused_existing_sra:
                    use_chunked_bwa = True
                    sra_local = sra_resume_path
                else:
                    dl_ok, sra_part, dl_msg = download_with_mirrors(
                        urls=acc_urls,
                        tmp_dir=work_dir,
                        dest_name=f"{acc}.sra",
                        max_rate_mbps=max_rate_mbps,
                        env=env,
                        supervisor=supervisor,
                        qos_probe_fn=qos_probe_fn,
                        ignore_blackout=ignore_blackout,
                    )
                    if not dl_ok or sra_part is None:
                        return False, f"SRA download failed for {acc}: {dl_msg}", 0

                    if vdb_val is not None:
                        vr = supervisor.run([vdb_val, str(sra_part)], env=env)
                        if vr.returncode != 0:
                            _remove_path_and_aria2(sra_part)
                            return False, f"vdb-validate failed on {acc}: {vr.stderr.strip()[-250:]}", 0

                    has_chunk_crams = can_chunk_bwa and _has_existing_chunk_crams(
                        chunks_dir, samtools, env, supervisor
                    )
                    if can_chunk_bwa and (
                        sra_part.stat().st_size >= chunk_threshold_bytes
                        or has_chunk_crams
                        or had_existing_resume_dir
                    ):
                        use_chunked_bwa = True
                        run_resume_dir.mkdir(parents=True, exist_ok=True)
                        os.replace(sra_part, sra_resume_path)
                        sra_local = sra_resume_path
                    else:
                        sra_local = work_dir / f"{acc}.sra"
                        os.replace(sra_part, sra_local)

                assert sra_local is not None
                ok_refseq, msg_refseq = ensure_csra_refseq_cache(
                    sra_path=sra_local,
                    sandbox=sandbox,
                    work_dir=work_dir,
                    max_rate_mbps=max_rate_mbps,
                    env=env,
                    supervisor=supervisor,
                    qos_probe_fn=qos_probe_fn,
                    qos_sleep_fn=qos_sleep_fn,
                    ignore_blackout=ignore_blackout,
                )
                if not ok_refseq:
                    if not use_chunked_bwa:
                        _remove_path_and_aria2(sra_local)
                    return False, f"cSRA refseq pre-cache failed for {acc}: {msg_refseq}", 0

            if use_chunked_bwa:
                assert bwa_prefix is not None
                do_markdup = should_mark_duplicates(
                    str(item.get("dataset_id") or ""),
                    recipe,
                    item.get("library_prep"),
                )
                if len(accessions) == 1:
                    return run_chunked_sra_bwa_cram(
                        sra_path=sra_local,
                        resume_dir=run_resume_dir,
                        ref_fasta=ref_fa,
                        align_index=bwa_prefix,
                        out_cram=dest_path,
                        sample_name=sample,
                        library_id=f"{iid}_{acc}",
                        preserve_rx_tags=preserve_rx_tags,
                        expected_sq_md5=expected_sq_md5,
                        env=env,
                        supervisor=supervisor,
                        thread_plan=thread_plan,
                        qos_probe_fn=qos_probe_fn,
                        qos_sleep_fn=qos_sleep_fn,
                        on_qos_pause=on_qos_pause,
                        ignore_blackout=ignore_blackout,
                        mark_duplicates=do_markdup,
                    )

                # Multi-run item: persist any earlier legacy small-run CRAMs into item_resume_dir
                if not used_item_resume_dir:
                    item_resume_dir.mkdir(parents=True, exist_ok=True)
                    used_item_resume_dir = True
                    migrated_crams: list[pathlib.Path] = []
                    for prev_idx, prev_cram in enumerate(per_acc_crams):
                        if prev_cram.parent != item_resume_dir and prev_cram.exists():
                            prev_safe = re.sub(r"[^A-Za-z0-9_.-]+", "_", accessions[prev_idx])
                            dst_prev = item_resume_dir / f"acc_{prev_idx:03d}_{prev_safe}.cram"
                            prev_crai = pathlib.Path(f"{prev_cram}.crai")
                            if prev_crai.exists():
                                os.replace(prev_crai, pathlib.Path(f"{dst_prev}.crai"))
                            os.replace(prev_cram, dst_prev)
                            migrated_crams.append(dst_prev)
                        else:
                            migrated_crams.append(prev_cram)
                    per_acc_crams = migrated_crams

                ok_ch, msg_ch, _sz_ch = run_chunked_sra_bwa_cram(
                    sra_path=sra_local,
                    resume_dir=run_resume_dir,
                    ref_fasta=ref_fa,
                    align_index=bwa_prefix,
                    out_cram=persisted_acc_cram,
                    sample_name=sample,
                    library_id=f"{iid}_{acc}",
                    preserve_rx_tags=preserve_rx_tags,
                    expected_sq_md5=expected_sq_md5,
                    env=env,
                    supervisor=supervisor,
                    thread_plan=thread_plan,
                    qos_probe_fn=qos_probe_fn,
                    qos_sleep_fn=qos_sleep_fn,
                    on_qos_pause=on_qos_pause,
                    ignore_blackout=ignore_blackout,
                    mark_duplicates=do_markdup,
                )
                if not ok_ch:
                    return False, msg_ch, 0
                per_acc_crams.append(persisted_acc_cram)
                continue

            assert sra_local is not None
            acc_work = work_dir / f"run_{acc_idx}_{acc}"
            acc_cram = persisted_acc_cram if used_item_resume_dir else (work_dir / f"acc_{acc_idx}_{acc}.cram")
            if used_item_resume_dir:
                item_resume_dir.mkdir(parents=True, exist_ok=True)
            if recipe in ("SRA_FGUMI_DUPLEX_CRAM", "SRA_FGUMI_SIMPLEX_CRAM", "SRA_TECH_FGUMI_SIMPLEX_CRAM"):
                assert bwa_prefix is not None
                ref_with_dict = _ensure_ref_with_dict(ref_fa, acc_work / "ref_dict", env=env)
                steps = build_fgumi_serialized_steps(
                    recipe=recipe,
                    sra_path=sra_local,
                    work_dir=acc_work,
                    ref_fasta=ref_with_dict,
                    bwa_prefix=bwa_prefix,
                    out_cram=acc_cram,
                    sample_name=sample,
                    library_id=f"{iid}_{acc}",
                    umi_read_structure=item.get("umi_read_structure"),
                    min_reads=int(item.get("min_reads", 1)),
                    fgumi_bin=_resolve_tool("fgumi", env),
                    env=env,
                    thread_plan=thread_plan,
                )
            else:
                align_idx = hisat2_prefix if recipe == "SRA_HISAT2_CRAM" else (bwa_prefix or ref_fa)
                assert align_idx is not None
                steps = build_sra_align_steps(
                    recipe=recipe,
                    sra_path=sra_local,
                    work_dir=acc_work,
                    ref_fasta=ref_fa,
                    align_index=align_idx,
                    out_cram=acc_cram,
                    sample_name=sample,
                    library_id=f"{iid}_{acc}",
                    paired=paired,
                    env=env,
                    thread_plan=thread_plan,
                    mark_duplicates=should_mark_duplicates(
                        str(item.get("dataset_id") or ""),
                        recipe,
                        item.get("library_prep"),
                    ),
                )

            ok_run, msg_run = execute_serialized_steps(
                steps,
                work_dir=acc_work,
                env=env,
                supervisor=supervisor,
                qos_probe_fn=qos_probe_fn,
                qos_sleep_fn=qos_sleep_fn,
                on_qos_pause=on_qos_pause,
                ignore_blackout=ignore_blackout,
            )
            shutil.rmtree(acc_work, ignore_errors=True)
            if not ok_run:
                return False, msg_run, 0
            per_acc_crams.append(acc_cram)

        part_cram = work_dir / f"{dest_path.name}.final.part.cram"
        part_crai = pathlib.Path(str(part_cram) + ".crai")
        if len(per_acc_crams) == 1:
            os.replace(per_acc_crams[0], part_cram)
            os.replace(pathlib.Path(str(per_acc_crams[0]) + ".crai"), part_crai)
        else:
            merge_threads = str(
                thread_plan.sort_threads
                if (used_item_resume_dir and thread_plan is not None)
                else (max(4, thread_plan.view_threads) if thread_plan is not None else 4)
            )
            merge_res = supervisor.run(
                _wrap_low_priority_cmd(
                    [
                        samtools,
                        "merge",
                        "-@",
                        merge_threads,
                        "--reference",
                        str(ref_fa),
                        "-O",
                        "cram,version=3.1,use_tok=0",
                        "--write-index",
                        "-o",
                        str(part_cram),
                        *(str(c) for c in per_acc_crams),
                    ],
                    env=env,
                ),
                env=env,
            )
            if merge_res.returncode != 0:
                return False, f"samtools merge failed: {merge_res.stderr.strip()[-250:]}", 0

        v_ok, v_msg = validate_cram_or_bam(part_cram, expected_sq_md5=expected_sq_md5, min_mapped_reads=1, env=env)
        if not v_ok:
            return False, v_msg, 0
        sz = part_cram.stat().st_size + part_crai.stat().st_size
        os.replace(part_crai, pathlib.Path(str(dest_path) + ".crai"))
        os.replace(part_cram, dest_path)
        if used_item_resume_dir or item_resume_dir.exists():
            shutil.rmtree(item_resume_dir, ignore_errors=True)
        return True, v_msg, sz

    finally:
        supervisor.unregister_temp_path(work_dir)
        shutil.rmtree(work_dir, ignore_errors=True)


def run_conveyor_worker(
    cache_dir: pathlib.Path | str,
    manifest_path: pathlib.Path = DEFAULT_MANIFEST,
    min_free_gb: float | None = None,
    min_avail_mem_gb: float | None = None,
    max_rate_mbps: int = 50,
    pods: Sequence[str] | None = None,
    ignore_blackout: bool = False,
    only_ids: Sequence[str] | None = None,
    lock_held: bool = False,
    qos_probe_fn: Callable[[], MediaQoSSnapshot] | None = None,
    qos_sleep_fn: Callable[[float], None] | None = None,
    qos_poll_sec: float = 15.0,
    threads: int | None = None,
    mem_gib: int | None = None,
) -> dict[str, Any]:
    """Execute sequential, checkpointed Plane-0 pre-bake under study_compute.lock (skipping re-acquisition when lock_held=True)."""
    ignore_blackout = _should_ignore_blackout(ignore_blackout)
    sandbox = StudySandboxEnv(cache_dir)
    os.environ.update(sandbox.env)
    eff_thread_plan = resolve_worker_thread_plan(threads=threads, mem_gib=mem_gib, env=sandbox.env)

    log_dir = sandbox.prestage_dir / "logs"
    log_dir.mkdir(parents=True, exist_ok=True)
    log_path = log_dir / "plane0_conveyor.log"
    status_path = sandbox.prestage_dir / "plane0_status.json"
    legacy_ledger = sandbox.prestage_dir / "prestage_ledger.jsonl"
    ledger_path = sandbox.prestage_dir / "plane0_ledger.jsonl"
    lock_path = sandbox.study_cache_root / "study_compute.lock"

    supervisor = ProcessGroupSupervisor()
    prev_sigterm = signal.getsignal(signal.SIGTERM)
    prev_sigint = signal.getsignal(signal.SIGINT)
    signal.signal(signal.SIGTERM, supervisor.handle_signal)
    signal.signal(signal.SIGINT, supervisor.handle_signal)

    def log(msg: str) -> None:
        ts = datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")
        with open(log_path, "a", encoding="utf-8") as lf:
            lf.write(f"[{ts}] {msg}\n")
            lf.flush()

    try:
        lock_ctx = contextlib.nullcontext() if lock_held else SingleInstanceLock(lock_path)
        with lock_ctx:
            orphan_gc = sweep_dead_pid_item_orphans((sandbox.tmp_dir, sandbox.prestage_tmp_dir))
            if orphan_gc["removed_dirs"]:
                log(
                    f"Reclaimed {orphan_gc['reclaimed_gib']:.3f} GiB across "
                    f"{len(orphan_gc['removed_dirs'])} dead-PID orphan tmp dir(s): "
                    f"{orphan_gc['removed_dirs']}"
                )
            manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
            eff_min_free = float(
                min_free_gb if min_free_gb is not None else manifest.get("min_free_gb", DEFAULT_MIN_FREE_GB)
            )
            eff_min_mem = float(
                min_avail_mem_gb
                if min_avail_mem_gb is not None
                else manifest.get("min_avail_mem_gb", DEFAULT_MIN_AVAIL_MEM_GB)
            )
            b_win = manifest.get("blackout_window_local", {"start": "03:35", "end": "05:20"})
            only_set = (
                {tok.strip() for raw in only_ids for tok in str(raw).split(",") if tok.strip()}
                if only_ids
                else set()
            )
            references = manifest.get("references", {})
            all_items: list[dict[str, Any]] = manifest.get("items", [])
            if only_set:
                if pods is not None:
                    active_pods = set(pods)
                    selected_items = [
                        it
                        for it in all_items
                        if it.get("pod_id", "P0") in active_pods and it.get("id") in only_set
                    ]
                else:
                    selected_items = [it for it in all_items if it.get("id") in only_set]
                    active_pods = {str(it.get("pod_id", "P0")) for it in selected_items}
            else:
                active_pods = set(pods if pods is not None else manifest.get("prebake_pods", ["P0", "P1"]))
                selected_items = [it for it in all_items if it.get("pod_id", "P0") in active_pods]
            done_ids = _load_completed_ids(legacy_ledger, ledger_path)

            completed = 0
            skipped = 0
            failed = 0
            bytes_staged = 0
            started_ts = time.time()

            def write_status(
                state: str,
                current_item: str | None,
                pod_id: str | None,
                note: str = "",
                qos_budget: StudyNetworkQoSBudget | None = None,
            ) -> None:
                statvfs_target = sandbox.prestage_dir if sandbox.prestage_dir.exists() else sandbox.study_cache_root
                st = os.statvfs(str(statvfs_target))
                free_gb = (st.f_bavail * st.f_frsize) / (1024**3)
                payload: dict[str, Any] = {
                    "pid": os.getpid(),
                    "unit": UNIT_NAME,
                    "state": state,
                    "pod_id": pod_id,
                    "active_pods": sorted(active_pods),
                    "current_item": current_item,
                    "completed": completed,
                    "skipped": skipped,
                    "failed": failed,
                    "total_selected_items": len(selected_items),
                    "bytes_staged_gb": round(bytes_staged / (1024**3), 3),
                    "free_disk_gb": round(free_gb, 2),
                    "min_free_gb": eff_min_free,
                    "min_avail_mem_gb": eff_min_mem,
                    "threads": eff_thread_plan.threads,
                    "align_threads": eff_thread_plan.align_threads,
                    "elapsed_sec": round(time.time() - started_ts, 1),
                    "updated_at": datetime.datetime.now(datetime.timezone.utc).isoformat(),
                    "note": note,
                }
                if qos_budget is not None:
                    payload["qos_tier"] = qos_budget.tier
                    payload["qos_download_mb_s"] = qos_budget.download_mb_s
                _atomic_write_json(status_path, payload)

            reload_flag_candidates = (
                sandbox.prestage_dir / GRACEFUL_RELOAD_FLAG_NAME,
                sandbox.study_cache_root / GRACEFUL_RELOAD_FLAG_NAME,
            )

            def _consume_graceful_reload_flag() -> pathlib.Path | None:
                for rf in reload_flag_candidates:
                    if rf.exists() or rf.is_symlink():
                        try:
                            rf.unlink()
                        except OSError:
                            pass
                        return rf
                return None

            log(
                f"Starting {UNIT_NAME} pid={os.getpid()} selected={len(selected_items)}/{len(all_items)} "
                f"pods={sorted(active_pods)} threads={eff_thread_plan.threads} "
                f"align_threads={eff_thread_plan.align_threads} cache={sandbox.study_cache_root}"
            )
            write_status("RUNNING", None, "INIT")

            for item in selected_items:
                iid = str(item["id"])
                pod_id = str(item.get("pod_id", "P0"))
                recipe = str(item["transform_recipe"])

                consumed_flag = _consume_graceful_reload_flag()
                if consumed_flag is not None:
                    log(
                        f"Graceful reload requested via {GRACEFUL_RELOAD_FLAG_NAME} ({consumed_flag}) "
                        f"before {iid}; exiting cleanly"
                    )
                    write_status("RELOAD_REQUESTED", None, pod_id, f"consumed {GRACEFUL_RELOAD_FLAG_NAME}")
                    return {
                        "state": "RELOAD_REQUESTED",
                        "completed": completed,
                        "skipped": skipped,
                        "failed": failed,
                        "bytes_staged": bytes_staged,
                        "reload_requested": True,
                    }

                dest_path = _resolve_dest_path(str(item["dest"]), sandbox.prestage_dir)
                est_dest = int(item.get("est_dest_bytes") or 0)
                est_tmp = int(item.get("est_tmp_bytes") or 0)
                est_dur = float(item.get("est_duration_sec") or 0)

                if _is_item_already_staged(
                    dest_path,
                    item,
                    done_ids,
                    sandbox.env,
                    references=references,
                    study_cache_root=sandbox.study_cache_root,
                    prestage_dir=sandbox.prestage_dir,
                ):
                    leftover_resume = _item_resume_dir(sandbox.tmp_dir, iid)
                    if leftover_resume.exists():
                        shutil.rmtree(leftover_resume, ignore_errors=True)
                    skipped += 1
                    if dest_path.exists() and not dest_path.is_symlink():
                        bytes_staged += dest_path.stat().st_size
                    write_status("RUNNING", iid, pod_id, "already verified")
                    continue

                if not ignore_blackout:
                    eff_blk_dur = min(est_dur, 10800.0)
                    in_blk, sleep_s = compute_projected_blackout_sleep(
                        datetime.datetime.now(),
                        est_duration_sec=eff_blk_dur,
                        start_hhmm=b_win.get("start", "03:35"),
                        end_hhmm=b_win.get("end", "05:20"),
                    )
                    if in_blk and sleep_s > 0:
                        log(f"Projected blackout overlap on {iid} (est={est_dur}s); sleeping {sleep_s}s")
                        write_status("PAUSED_MAINTENANCE_BLACKOUT", iid, pod_id, f"sleeping {sleep_s}s")
                        time.sleep(sleep_s + 2)

                while True:
                    ok_hr, hr_reason = check_statvfs_headroom(
                        sandbox.prestage_dir,
                        est_dest_bytes=est_dest,
                        est_tmp_bytes=est_tmp,
                        min_free_gb=eff_min_free,
                        min_avail_mem_gb=eff_min_mem,
                    )
                    if ok_hr:
                        break
                    log(f"Headroom pause on {iid}: {hr_reason}; retrying in 300s")
                    write_status("PAUSED_LOW_HEADROOM", iid, pod_id, hr_reason)
                    if eff_min_free < 1.0:
                        break
                    time.sleep(300)

                def _on_item_qos_pause(
                    budget: StudyNetworkQoSBudget,
                    _snap: MediaQoSSnapshot,
                    _iid: str = iid,
                    _pod: str = pod_id,
                ) -> None:
                    log(f"PAUSED_MEDIA_QOS on {_iid}: {budget.reason}")
                    write_status("PAUSED_MEDIA_QOS", _iid, _pod, budget.reason, qos_budget=budget)

                item_budget = wait_for_media_qos_clear(
                    poll_sec=qos_poll_sec,
                    probe_fn=qos_probe_fn,
                    sleep_fn=qos_sleep_fn,
                    on_pause=_on_item_qos_pause,
                    ignore_blackout=ignore_blackout,
                )

                consumed_after_pause = _consume_graceful_reload_flag()
                if consumed_after_pause is not None:
                    log(
                        f"Graceful reload requested via {GRACEFUL_RELOAD_FLAG_NAME} ({consumed_after_pause}) "
                        f"before {iid}; exiting cleanly"
                    )
                    write_status("RELOAD_REQUESTED", None, pod_id, f"consumed {GRACEFUL_RELOAD_FLAG_NAME}")
                    return {
                        "state": "RELOAD_REQUESTED",
                        "completed": completed,
                        "skipped": skipped,
                        "failed": failed,
                        "bytes_staged": bytes_staged,
                        "reload_requested": True,
                    }

                def _on_step_qos_pause(
                    step_label: str,
                    budget: StudyNetworkQoSBudget,
                    _snap: MediaQoSSnapshot,
                    _iid: str = iid,
                    _pod: str = pod_id,
                ) -> None:
                    log(f"PAUSED_MEDIA_QOS on {_iid} step={step_label}: {budget.reason}")
                    write_status(
                        "PAUSED_MEDIA_QOS",
                        _iid,
                        _pod,
                        f"step={step_label}: {budget.reason}",
                        qos_budget=budget,
                    )

                write_status("RUNNING", iid, pod_id, f"executing {recipe}", qos_budget=item_budget)
                t0 = time.time()
                ok_item, msg_item, sz_bytes = _execute_item(
                    item=item,
                    dest_path=dest_path,
                    references=references,
                    sandbox=sandbox,
                    max_rate_mbps=max_rate_mbps,
                    supervisor=supervisor,
                    qos_probe_fn=qos_probe_fn,
                    qos_sleep_fn=qos_sleep_fn,
                    on_qos_pause=_on_step_qos_pause,
                    ignore_blackout=ignore_blackout,
                    thread_plan=eff_thread_plan,
                    min_free_gb=eff_min_free,
                )
                elapsed = round(time.time() - t0, 2)
                if ok_item:
                    completed += 1
                    bytes_staged += sz_bytes
                    done_ids.add(iid)
                    _append_ledger(
                        ledger_path,
                        {
                            "id": iid,
                            "pod_id": pod_id,
                            "recipe": recipe,
                            "status": "COMPLETED",
                            "dest": str(item["dest"]),
                            "bytes": sz_bytes,
                            "sec": elapsed,
                        },
                    )
                    log(f"OK {iid} [{pod_id}/{recipe}] ({sz_bytes / 1024**2:.1f} MiB in {elapsed}s): {msg_item}")
                else:
                    failed += 1
                    _append_ledger(
                        ledger_path,
                        {
                            "id": iid,
                            "pod_id": pod_id,
                            "recipe": recipe,
                            "status": "FAILED",
                            "reason": msg_item,
                            "sec": elapsed,
                        },
                    )
                    log(f"FAIL {iid} [{pod_id}/{recipe}]: {msg_item}")

            final_state = "COMPLETED" if failed == 0 else "COMPLETED_WITH_FAILURES"
            write_status(final_state, None, "DONE")
            log(f"Finished {UNIT_NAME}: state={final_state} completed={completed} skipped={skipped} failed={failed}")
            return {
                "state": final_state,
                "completed": completed,
                "skipped": skipped,
                "failed": failed,
                "bytes_staged": bytes_staged,
            }
    finally:
        signal.signal(signal.SIGTERM, prev_sigterm)
        signal.signal(signal.SIGINT, prev_sigint)


def verify_manifest_and_cache(
    cache_dir: pathlib.Path | str,
    manifest_path: pathlib.Path = DEFAULT_MANIFEST,
    allow_partial_matrix: bool = False,
    require_all_staged: bool = False,
    check_md5: bool = False,
) -> tuple[bool, dict[str, Any]]:
    """Validate schema_version:2 manifest invariants and audit all staged artifacts on disk."""
    sandbox = StudySandboxEnv(cache_dir, materialize=True)
    errors: list[str] = []

    if not manifest_path.exists():
        return False, {"valid": False, "errors": [f"Missing manifest: {manifest_path}"]}

    try:
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    except ValueError as exc:
        return False, {"valid": False, "errors": [f"Invalid JSON in {manifest_path}: {exc}"]}

    if manifest.get("schema_version") != 2:
        errors.append(f"Expected schema_version=2, got {manifest.get('schema_version')!r}")

    for top_key in ("min_free_gb", "min_avail_mem_gb", "blackout_window_local", "prebake_pods", "references", "items"):
        if top_key not in manifest:
            errors.append(f"Missing top-level key: {top_key}")

    prebake_pods = manifest.get("prebake_pods")
    if prebake_pods not in (["P0", "P1"], ["P0", "P1", "P2"]):
        errors.append(f"Expected prebake_pods=['P0', 'P1'] or ['P0', 'P1', 'P2'], got {prebake_pods!r}")

    refs = manifest.get("references") or {}
    missing_refs = sorted(REQUIRED_REFERENCES - set(refs.keys()))
    if missing_refs:
        errors.append(f"Missing required references keys: {missing_refs}")

    items = manifest.get("items")
    if not isinstance(items, list) or not items:
        errors.append("Manifest items must be a non-empty list")
        items = []

    seen_ids: set[str] = set()
    datasets_seen: set[str] = set()
    hpc_roots_seen: set[str] = set()
    staged_valid = 0
    staged_corrupt = 0
    pending_unstaged = 0
    declared_p0_dests: set[pathlib.Path] = set()
    for it_pre in items:
        if it_pre.get("pod_id") == "P0" and it_pre.get("dest"):
            try:
                declared_p0_dests.add(_resolve_dest_path(str(it_pre["dest"]), sandbox.prestage_dir))
            except ValueError:
                pass

    for idx, item in enumerate(items):
        iid = str(item.get("id") or f"<index_{idx}>")
        if iid in seen_ids:
            errors.append(f"Duplicate item id: {iid}")
        seen_ids.add(iid)

        pod_id = str(item.get("pod_id") or "")
        if pod_id not in VALID_PODS:
            errors.append(f"{iid}: invalid pod_id={pod_id!r}")

        retain = str(item.get("retain_until_pod") or "")
        if retain != "PERMANENT" and retain not in VALID_PODS:
            errors.append(f"{iid}: invalid retain_until_pod={retain!r}")
        elif pod_id in VALID_PODS and retain != "PERMANENT" and pod_sort_key(retain) < pod_sort_key(pod_id):
            errors.append(f"{iid}: retain_until_pod={retain!r} precedes pod_id={pod_id!r}")

        bed_raw = item.get("bed_path")
        if bed_raw:
            try:
                bed_resolved = _resolve_manifest_path(str(bed_raw), sandbox.study_cache_root, sandbox.prestage_dir)
                if not bed_resolved.exists() and bed_resolved not in declared_p0_dests:
                    errors.append(f"{iid}: bed_path={bed_raw!r} neither exists on disk nor matches a declared P0 dest")
            except ValueError as exc:
                errors.append(f"{iid}: invalid bed_path={bed_raw!r}: {exc}")

        recipe = str(item.get("transform_recipe") or "")
        if recipe not in VALID_RECIPES:
            errors.append(f"{iid}: invalid transform_recipe={recipe!r}")

        post_action = item.get("post_action")
        if post_action is not None and str(post_action) not in VALID_POST_ACTIONS:
            errors.append(f"{iid}: invalid post_action={post_action!r}")

        est_tmp = int(item.get("est_tmp_bytes") or 0)
        if est_tmp < 0 or est_tmp > MAX_TMP_BYTES_PER_ITEM:
            errors.append(f"{iid}: est_tmp_bytes={est_tmp} exceeds 45 GiB limit")

        est_dest = int(item.get("est_dest_bytes") or 0)
        if est_dest < 0:
            errors.append(f"{iid}: negative est_dest_bytes={est_dest}")

        ds_raw_values = [str(item.get("dataset_id") or "")]
        if isinstance(item.get("dataset_ids"), list):
            ds_raw_values.extend(str(x) for x in item["dataset_ids"])
        for ds_val in ds_raw_values:
            datasets_seen.add(ds_val)
            for c_tok in re.findall(r"C(?:0[1-9]|1[0-8])-D[1-4]", ds_val):
                datasets_seen.add(c_tok)
            for h_tok in re.findall(r"HPC-\d+", ds_val):
                hpc_roots_seen.add(h_tok)

        urls = item.get("urls") or []
        if urls:
            first_ebi = next((i for i, u in enumerate(urls) if _is_ebi_mirror_url(str(u))), None)
            last_cloud = max(
                (i for i, u in enumerate(urls) if not _is_ebi_mirror_url(str(u))),
                default=None,
            )
            if first_ebi is not None and last_cloud is not None and first_ebi < last_cloud:
                errors.append(f"{iid}: EBI fallback URL must appear after US Cloud-First mirrors")

        dest_raw = item.get("dest")
        if not dest_raw:
            errors.append(f"{iid}: missing dest")
            continue
        try:
            dest_path = _resolve_dest_path(str(dest_raw), sandbox.prestage_dir)
        except ValueError as exc:
            errors.append(f"{iid}: {exc}")
            continue

        if recipe == "INPLACE_SYMLINK":
            if dest_path.is_symlink():
                if dest_path.exists():
                    staged_valid += 1
                else:
                    staged_corrupt += 1
                    errors.append(f"{iid}: broken symlink at {dest_path}")
            elif dest_path.exists():
                staged_valid += 1
            else:
                pending_unstaged += 1
        elif dest_path.exists():
            v_ok, v_msg = verify_artifact(
                dest_path,
                expected_md5=item.get("md5"),
                check_md5=check_md5,
                env=sandbox.env,
            )
            if v_ok:
                pa_ok, pa_msg = _verify_post_action_outputs(
                    dest_path,
                    item,
                    references=refs,
                    study_cache_root=sandbox.study_cache_root,
                    prestage_dir=sandbox.prestage_dir,
                )
                if not pa_ok:
                    v_ok, v_msg = False, pa_msg
            if v_ok:
                staged_valid += 1
            else:
                staged_corrupt += 1
                errors.append(f"{iid}: corrupt staged artifact {dest_path}: {v_msg}")
        elif item.get("post_action") in ("gunzip_faidx", "hisat2_build"):
            pa_ok, _pa_msg = _verify_post_action_outputs(
                dest_path,
                item,
                references=refs,
                study_cache_root=sandbox.study_cache_root,
                prestage_dir=sandbox.prestage_dir,
            )
            if pa_ok:
                staged_valid += 1
            else:
                pending_unstaged += 1
        else:
            pending_unstaged += 1

    if not allow_partial_matrix:
        expected_72 = {f"C{c:02d}-D{d}" for c in range(1, 19) for d in range(1, 5)}
        missing_primary = sorted(expected_72 - datasets_seen)
        if missing_primary:
            errors.append(f"Missing primary C01-D1..C18-D4 datasets ({len(missing_primary)}): {missing_primary[:10]}")
        expected_hpc = {f"HPC-{i}" for i in range(1, 10)}
        missing_hpc = sorted(expected_hpc - hpc_roots_seen)
        if missing_hpc:
            errors.append(f"Missing HPC-1..9 companion suites: {missing_hpc}")

        # Verify every P3..P10b sub-pod satisfies <= 506 GiB active footprint (P0 + retained + active + peak tmp)
        subpods_p3_plus = sorted(
            {
                str(it.get("pod_id"))
                for it in items
                if str(it.get("pod_id")) in VALID_PODS and pod_sort_key(str(it.get("pod_id"))) >= (3, "")
            },
            key=pod_sort_key,
        )
        p0_bytes = sum(int(it.get("est_dest_bytes") or 0) for it in items if it.get("pod_id") == "P0")
        for sp_id in subpods_p3_plus:
            sp_key = pod_sort_key(sp_id)
            active_dest = sum(
                int(it.get("est_dest_bytes") or 0)
                for it in items
                if it.get("pod_id") != "P0"
                and str(it.get("pod_id")) in VALID_PODS
                and pod_sort_key(str(it.get("pod_id"))) <= sp_key
                and (
                    str(it.get("retain_until_pod")) == "PERMANENT"
                    or pod_sort_key(str(it.get("retain_until_pod"))) >= sp_key
                )
            )
            peak_tmp = max(
                (int(it.get("est_tmp_bytes") or 0) for it in items if it.get("pod_id") == sp_id),
                default=0,
            )
            total_sp_bytes = p0_bytes + active_dest + peak_tmp
            if total_sp_bytes > MAX_SUBPOD_ACTIVE_BYTES:
                errors.append(
                    f"Sub-pod {sp_id} active footprint {total_sp_bytes / (1024**3):.1f} GiB exceeds 506.0 GiB ceiling"
                )

    if require_all_staged and pending_unstaged > 0:
        errors.append(f"{pending_unstaged} items are not yet staged on disk")

    report = {
        "valid": len(errors) == 0,
        "manifest": str(manifest_path),
        "study_cache_root": str(sandbox.study_cache_root),
        "prestage_dir": str(sandbox.prestage_dir),
        "total_items": len(items),
        "staged_valid": staged_valid,
        "staged_corrupt": staged_corrupt,
        "pending_unstaged": pending_unstaged,
        "primary_datasets_covered": len(
            {ds for ds in datasets_seen if re.match(r"^C(?:0[1-9]|1[0-8])-D[1-4]$", ds)}
        ),
        "hpc_suites_covered": sorted(hpc_roots_seen),
        "errors": errors,
    }
    return report["valid"], report


def cmd_start(args: argparse.Namespace) -> int:
    try:
        sandbox = StudySandboxEnv(args.cache_dir, materialize=True)
    except ValueError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2

    (sandbox.prestage_dir / "logs").mkdir(parents=True, exist_ok=True)

    # Stop any legacy Task 0.5 EBI pre-stager before acquiring study_compute.lock
    subprocess.run(
        ["sudo", "-n", "systemctl", "stop", LEGACY_UNIT_NAME],
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
        check=False,
    )
    subprocess.run(
        ["sudo", "-n", "systemctl", "reset-failed", LEGACY_UNIT_NAME],
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
        check=False,
    )

    try:
        with SingleInstanceLock(sandbox.study_cache_root / "study_compute.lock"):
            pass
    except AlreadyRunningError as exc:
        print(f"Already running: {exc}")
        return 0

    subprocess.run(
        ["sudo", "-n", "systemctl", "reset-failed", UNIT_NAME],
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
        check=False,
    )

    cmd = [
        "sudo",
        "-n",
        "systemd-run",
        f"--unit={UNIT_NAME}",
        "--slice=system.slice",
        f"--uid={os.getuid()}",
        f"--gid={os.getgid()}",
        "--collect",
        "-p",
        "MemoryHigh=11G",
        "-p",
        "MemoryMax=14G",
        "-p",
        "MemorySwapMax=4G",
        "-p",
        "Nice=19",
        "-p",
        "IOSchedulingClass=idle",
        *sandbox.systemd_setenv_args(),
        "--",
        sys.executable,
        str(SCRIPT_PATH),
        "run-worker",
        "--cache-dir",
        str(sandbox.study_cache_root),
        "--manifest",
        str(pathlib.Path(args.manifest).resolve()),
        "--min-free-gb",
        str(args.min_free_gb),
        "--min-avail-mem-gb",
        str(args.min_avail_mem_gb),
        "--max-rate-mbps",
        str(args.max_rate_mbps),
    ]
    if args.pods:
        cmd.extend(["--pods", args.pods])
    if getattr(args, "ignore_blackout", False):
        cmd.append("--ignore-blackout")
    if getattr(args, "threads", None) is not None:
        cmd.extend(["--threads", str(args.threads)])
    if getattr(args, "mem_gib", None) is not None:
        cmd.extend(["--mem-gib", str(args.mem_gib)])
    for oid in args.only_ids or []:
        cmd.extend(["--only-id", oid])

    res = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, check=False)
    if res.returncode != 0:
        print(f"ERROR launching {UNIT_NAME}: {res.stderr.strip()}", file=sys.stderr)
        return res.returncode
    print(f"Launched detached unit {UNIT_NAME} in system.slice -> {sandbox.study_cache_root}")
    return 0


def cmd_status(args: argparse.Namespace) -> int:
    study_root, prestage_dir = resolve_cache_paths(args.cache_dir)
    status_path = prestage_dir / "plane0_status.json"
    log_path = prestage_dir / "logs" / "plane0_conveyor.log"

    svc = subprocess.run(
        ["systemctl", "is-active", UNIT_NAME],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        check=False,
    )
    legacy_svc = subprocess.run(
        ["systemctl", "is-active", LEGACY_UNIT_NAME],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        check=False,
    )
    probe = study_root
    while not probe.exists() and probe != probe.parent:
        probe = probe.parent
    st = os.statvfs(str(probe))
    systemd_active = svc.stdout.strip() or "inactive"
    info: dict[str, Any] = {
        "systemd_unit": UNIT_NAME,
        "systemd_active": systemd_active,
        "legacy_unit": LEGACY_UNIT_NAME,
        "legacy_active": legacy_svc.stdout.strip() or "inactive",
        "study_cache_root": str(study_root),
        "free_disk_gib": round((st.f_bavail * st.f_frsize) / (1024**3), 2),
        "media_qos": dataclasses.asdict(solve_study_network_qos(probe_media_qos_snapshot())),
    }
    worker_status: dict[str, Any] | None = None
    if status_path.exists():
        worker_status = json.loads(status_path.read_text(encoding="utf-8"))
        info["worker_status"] = worker_status

    worker_state = str(worker_status.get("state") or "") if isinstance(worker_status, dict) else ""
    if systemd_active != "active" and worker_state == "RUNNING":
        info["effective_state"] = "STOPPED_UNEXPECTEDLY"
        j_svc = subprocess.run(
            ["journalctl", "-u", UNIT_NAME, "--no-pager", "-n", "5"],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            check=False,
        )
        info["recent_journal"] = [ln for ln in j_svc.stdout.splitlines() if ln.strip()][-5:]
    elif worker_state:
        info["effective_state"] = worker_state
    else:
        info["effective_state"] = "ACTIVE" if systemd_active == "active" else "INACTIVE"

    if log_path.exists():
        lines = log_path.read_text(encoding="utf-8", errors="replace").splitlines()
        info["recent_log"] = lines[-10:]
    print(json.dumps(info, indent=2))
    return 0


def cmd_stop(args: argparse.Namespace) -> int:
    _ = resolve_cache_paths(args.cache_dir)
    for unit in (UNIT_NAME, LEGACY_UNIT_NAME):
        res = subprocess.run(
            ["sudo", "-n", "systemctl", "stop", unit],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            check=False,
        )
        print(f"Stopped {unit} (rc={res.returncode})")
    return 0


def cmd_verify(args: argparse.Namespace) -> int:
    ok, report = verify_manifest_and_cache(
        cache_dir=args.cache_dir,
        manifest_path=pathlib.Path(args.manifest),
        allow_partial_matrix=bool(args.allow_partial_matrix),
        require_all_staged=bool(args.require_all_staged),
        check_md5=bool(args.check_md5),
    )
    print(json.dumps(report, indent=2))
    return 0 if ok else 1


def cmd_sweep_tmp(args: argparse.Namespace) -> int:
    subprocess.run(
        ["sudo", "-n", "systemctl", "stop", LEGACY_UNIT_NAME],
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
        check=False,
    )
    report = sweep_prestage_cache(args.cache_dir)
    print(json.dumps(report, indent=2))
    return 0


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description="Plane-0 Cloud-First Ephemeral Transform Conveyor")
    sub = p.add_subparsers(dest="subcmd", required=True)

    for name in ("start", "run-worker"):
        sp = sub.add_parser(name)
        sp.add_argument("--cache-dir", default=str(DEFAULT_CACHE_DIR))
        sp.add_argument("--manifest", default=str(DEFAULT_MANIFEST))
        sp.add_argument("--min-free-gb", type=float, default=DEFAULT_MIN_FREE_GB)
        sp.add_argument("--min-avail-mem-gb", type=float, default=DEFAULT_MIN_AVAIL_MEM_GB)
        sp.add_argument("--max-rate-mbps", type=int, default=50)
        sp.add_argument("--pods", default=None, help="Optional comma-separated pod override (e.g. P0,P1,P2)")
        sp.add_argument(
            "--only-id",
            action="append",
            dest="only_ids",
            default=None,
            help="Optional repeatable manifest item ID filter for single-item recovery",
        )
        sp.add_argument(
            "--ignore-blackout",
            action="store_true",
            default=False,
            help=(
                "Bypass local 03:35-05:20 maintenance blackout window "
                "(also enabled via SKIP_BLACKOUT=1 or VARDICTRUST_CLOUD_BURST=1)"
            ),
        )
        sp.add_argument(
            "--threads",
            type=int,
            default=None,
            help="Explicit worker vCPU thread budget override (cloud burst auto-scales when omitted)",
        )
        sp.add_argument(
            "--mem-gib",
            type=int,
            default=None,
            help="Explicit worker RAM GiB budget override (cloud burst auto-scales when omitted)",
        )

    for name in ("status", "stop", "sweep-tmp"):
        sp = sub.add_parser(name)
        sp.add_argument("--cache-dir", default=str(DEFAULT_CACHE_DIR))

    vp = sub.add_parser("verify")
    vp.add_argument("--cache-dir", default=str(DEFAULT_CACHE_DIR))
    vp.add_argument("--manifest", default=str(DEFAULT_MANIFEST))
    vp.add_argument("--allow-partial-matrix", action="store_true")
    vp.add_argument("--require-all-staged", action="store_true")
    vp.add_argument("--check-md5", action="store_true")

    dp = sub.add_parser("_demux-spots-gz")
    dp.add_argument("--count", type=int, required=True)
    dp.add_argument("--pigz-threads", type=int, default=0)
    dp.add_argument("--outputs", nargs="+", required=True)

    sp_split = sub.add_parser("_split-interleaved-fq-gz")
    sp_split.add_argument("--pairs-per-chunk", type=int, required=True)
    sp_split.add_argument("--pigz-threads", type=int, default=0)
    sp_split.add_argument("--out-dir", required=True)
    sp_split.add_argument("--done-sentinel", required=True)
    sp_split.add_argument("--verify-pair-ids", action="store_true", default=False)

    rp = sub.add_parser("_remap-sam-to-fai")
    rp.add_argument("--fai", required=True)

    return p


def main(argv: Sequence[str] | None = None) -> int:
    args = build_parser().parse_args(list(argv) if argv is not None else None)
    if args.subcmd == "start":
        return cmd_start(args)
    if args.subcmd == "run-worker":
        pod_list = [tok.strip() for tok in args.pods.split(",") if tok.strip()] if args.pods else None
        run_conveyor_worker(
            cache_dir=args.cache_dir,
            manifest_path=pathlib.Path(args.manifest),
            min_free_gb=args.min_free_gb,
            min_avail_mem_gb=args.min_avail_mem_gb,
            max_rate_mbps=args.max_rate_mbps,
            pods=pod_list,
            ignore_blackout=bool(getattr(args, "ignore_blackout", False)),
            only_ids=args.only_ids,
            threads=getattr(args, "threads", None),
            mem_gib=getattr(args, "mem_gib", None),
        )
        return 0
    if args.subcmd == "status":
        return cmd_status(args)
    if args.subcmd == "stop":
        return cmd_stop(args)
    if args.subcmd == "verify":
        return cmd_verify(args)
    if args.subcmd == "sweep-tmp":
        return cmd_sweep_tmp(args)
    if args.subcmd == "_demux-spots-gz":
        return _demux_spots_to_gzip(
            args.count,
            [pathlib.Path(x) for x in args.outputs],
            pigz_threads=int(getattr(args, "pigz_threads", 0) or 0),
        )
    if args.subcmd == "_split-interleaved-fq-gz":
        try:
            _split_interleaved_fq_to_gzip(
                pairs_per_chunk=int(args.pairs_per_chunk),
                out_dir=pathlib.Path(args.out_dir),
                done_sentinel=pathlib.Path(args.done_sentinel),
                pigz_threads=int(getattr(args, "pigz_threads", 0) or 0),
                verify_pair_ids=bool(getattr(args, "verify_pair_ids", False)),
            )
        except (RuntimeError, ValueError, OSError) as exc:
            print(f"ERROR [_split-interleaved-fq-gz]: {exc}", file=sys.stderr)
            return 1
        return 0
    if args.subcmd == "_remap-sam-to-fai":
        return _remap_sam_stream_to_fai(pathlib.Path(args.fai))
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
