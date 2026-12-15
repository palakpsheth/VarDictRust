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
import shlex
import shutil
import signal
import subprocess
import sys
import threading
import time
import urllib.parse
import zipfile
from typing import Any, Mapping, Sequence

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
        self.conda_pkgs_dirs = self.study_cache_root / "conda-pkgs"
        self.ref_cache_dir = self.study_cache_root / "hts_ref_cache"
        self.gsutil_state_dir = self.study_cache_root / "gsutil_state"
        self.ncbi_settings_path = self.study_cache_root / "ncbi" / "user-settings.mkfg"
        self.ncbi_public_dir = self.study_cache_root / "ncbi" / "public"
        self.boto_config_path = self.study_cache_root / "boto" / "boto.cfg"

        for candidate in (
            self.home_dir,
            self.tmp_dir,
            self.prestage_tmp_dir,
            self.xdg_cache_home,
            self.xdg_config_home,
            self.conda_pkgs_dirs,
            self.ref_cache_dir,
            self.gsutil_state_dir,
            self.ncbi_settings_path,
            self.ncbi_public_dir,
            self.boto_config_path,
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
                "JAVA_TOOL_OPTIONS": java_opts,
                "CONDA_PKGS_DIRS": str(self.conda_pkgs_dirs),
                "BOTO_CONFIG": str(self.boto_config_path),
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
            self.conda_pkgs_dirs,
            self.ref_cache_dir,
            self.gsutil_state_dir,
            self.ncbi_settings_path.parent,
            self.ncbi_public_dir / "refseq",
            self.ncbi_public_dir / "sra",
            self.boto_config_path.parent,
        ):
            d.mkdir(parents=True, exist_ok=True)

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
            "JAVA_TOOL_OPTIONS",
            "CONDA_PKGS_DIRS",
            "BOTO_CONFIG",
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
        if cand.exists():
            return str(cand)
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
) -> tuple[bool, str]:
    """
    Slice target intervals from an indexed local or remote HTTPS BAM using
    `samtools view -M -L <bed> -X <bam> <bai> -T <ref> -O cram,version=3.1 --write-index`.
    """
    out_cram.parent.mkdir(parents=True, exist_ok=True)
    samtools = _resolve_tool("samtools", env)
    bam_target = normalize_gcs_to_https_url(bam_source)
    cmd = [
        samtools,
        "view",
        "-M",
        "-L",
        str(bed_path),
        "-X",
        bam_target,
        str(bai_path),
        "-T",
        str(ref_fasta),
        "-O",
        "cram,version=3.1",
        "--write-index",
        "-o",
        str(out_cram),
    ]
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
) -> list[PipelineStep]:
    """
    Build strictly serialized native-Rust fgumi + bwa mem steps starting from
    compressed .fq.gz inputs (ZERO JVM flags, sort -@ 4 -m 512M, fgumi strictly
    after bwa mem exits, ZERO uncompressed .fastq on disk).
    """
    for banned in ("-Xmx", "-Xms", "-XX:", "java"):
        if banned in fgumi_bin:
            raise ValueError(f"JVM launcher/flag forbidden for native Rust fgumi: {fgumi_bin}")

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
            "4",
            "--max-memory",
            "256M",
        ]
    )

    bwa_pass1_shell = (
        f"set -euo pipefail; "
        f"{shlex.quote(pigz)} -dc {shlex.quote(str(align_fq_gz))} | "
        f"{shlex.quote(bwa)} mem -t 4 -p -K 100000000 -Y {shlex.quote(str(bwa_prefix))} - | "
        f"{shlex.quote(samtools)} view -@ 2 -b -1 -o {shlex.quote(str(raw_mapped_bam))} -"
    )
    bwa_pass2_shell = (
        f"set -euo pipefail; "
        f"{shlex.quote(pigz)} -dc {shlex.quote(str(cons_fq_gz))} | "
        f"{shlex.quote(bwa)} mem -t 4 -p -K 100000000 -Y {shlex.quote(str(bwa_prefix))} - | "
        f"{shlex.quote(samtools)} view -@ 2 -b -1 -o {shlex.quote(str(cons_raw_mapped_bam))} -"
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
                "4",
                "-m",
                "512M",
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
                "4",
                "--max-memory",
                "256M",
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
                "4",
                "-m",
                "512M",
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
                "4",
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
                "4",
                "-m",
                "512M",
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
                "2",
                "--max-memory",
                "256M",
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
                "2",
                "--max-memory",
                "256M",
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
                "4",
                "-m",
                "512M",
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
                "4",
                "--max-memory",
                "256M",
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
                "4",
                "-m",
                "512M",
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
                "4",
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
                "4",
                "--max-memory",
                "256M",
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
                "4",
                "-m",
                "512M",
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
                "4",
                "-T",
                str(ref_fasta),
                "-O",
                "cram,version=3.1",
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
) -> list[PipelineStep]:
    """
    Build complete SRA -> compressed .fq.gz (+ immediate .sra unlink) -> serialized
    native-Rust fgumi consensus -> CRAM 3.1 step sequence with zero uncompressed .fastq.
    """
    fasterq = _resolve_tool("fasterq-dump", env)
    pigz = _resolve_tool("pigz", env)
    sra_tmp = work_dir / "fasterq_tmp"

    if recipe == "SRA_TECH_FGUMI_SIMPLEX_CRAM":
        r1_gz = work_dir / "00_tech_r1.fq.gz"
        r2_gz = work_dir / "00_tech_r2_umi.fq.gz"
        r3_gz = work_dir / "00_tech_r3.fq.gz"
        demux_shell = (
            f"set -euo pipefail; "
            f"{shlex.quote(fasterq)} {shlex.quote(str(sra_path))} "
            f"--split-spot --include-technical --stdout -m 100MB "
            f"--seq-defline '@$ac.$si/$ri' --qual-defline '+' "
            f"-t {shlex.quote(str(sra_tmp))} -e 2 | "
            f"{shlex.quote(sys.executable)} {shlex.quote(str(SCRIPT_PATH))} "
            f"_demux-spots-gz --count 3 "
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
            f"--split-spot --stdout -m 100MB "
            f"--seq-defline '@$ac.$si/$ri' --qual-defline '+' "
            f"-t {shlex.quote(str(sra_tmp))} -e 2 | "
            f"{shlex.quote(sys.executable)} {shlex.quote(str(SCRIPT_PATH))} "
            f"_demux-spots-gz --count 2 "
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
    )
    return [dump_step, *tail_steps]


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
) -> list[PipelineStep]:
    """
    Build zero-uncompressed-FASTQ streaming SRA -> aligner -> unsorted.bam (+ .sra unlink)
    followed by serialized samtools sort -> CRAM 3.1.
    """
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
        bwa_fq_gz = work_dir / "00_bwa.fq.gz"
        pe_flag = "-p " if paired else ""
        dump_shell = (
            f"set -euo pipefail; "
            f"{shlex.quote(fasterq)} {shlex.quote(str(sra_path))} --split-spot --stdout -m 100MB "
            f"--seq-defline '@$ac.$si/$ri' --qual-defline '+' -t {shlex.quote(str(sra_tmp))} -e 2 | "
            f"{shlex.quote(pigz)} -1 -p 2 > {shlex.quote(str(bwa_fq_gz))}"
        )
        steps.append(PipelineStep(label="sra_bwa_dump_gz", shell_cmd=dump_shell, unlink_paths=(sra_path,)))
        align_shell = (
            f"set -euo pipefail; "
            f"{shlex.quote(bwa)} mem -t 4 {pe_flag}-Y -R {shlex.quote(rg_str)} "
            f"{shlex.quote(str(align_index))} {shlex.quote(str(bwa_fq_gz))} | "
            f"{shlex.quote(samtools)} view -@ 2 -b -1 -o {shlex.quote(str(unsorted_bam))} -"
        )
        steps.append(PipelineStep(label="sra_bwa_align", shell_cmd=align_shell, unlink_paths=(bwa_fq_gz,)))

    elif recipe == "SRA_STREAM_MINIMAP2_SR_CRAM":
        mm2 = _resolve_tool("minimap2", env)
        mm2_fq_gz = work_dir / "00_mm2_sr.fq.gz"
        mm2_split_prefix = work_dir / "mm2_sr_split"
        frag_flag = "--frag=yes " if paired else ""
        dump_shell = (
            f"set -euo pipefail; "
            f"{shlex.quote(fasterq)} {shlex.quote(str(sra_path))} --split-spot --stdout -m 100MB "
            f"--seq-defline '@$ac.$si/$ri' --qual-defline '+' -t {shlex.quote(str(sra_tmp))} -e 2 | "
            f"{shlex.quote(pigz)} -1 -p 2 > {shlex.quote(str(mm2_fq_gz))}"
        )
        steps.append(PipelineStep(label="sra_mm2_sr_dump_gz", shell_cmd=dump_shell, unlink_paths=(sra_path,)))
        align_shell = (
            f"set -euo pipefail; "
            f"{shlex.quote(mm2)} -ax sr {frag_flag}--eqx --split-prefix={shlex.quote(str(mm2_split_prefix))} "
            f"-t 3 -I 500M -K 25M -Y -R {shlex.quote(rg_str)} "
            f"{shlex.quote(str(ref_fasta))} {shlex.quote(str(mm2_fq_gz))} | "
            f"{shlex.quote(samtools)} view -@ 2 -b -1 -T {shlex.quote(str(ref_fasta))} -o {shlex.quote(str(unsorted_bam))} -"
        )
        steps.append(PipelineStep(label="sra_mm2_sr_align", shell_cmd=align_shell, unlink_paths=(mm2_fq_gz,)))

    elif recipe == "SRA_MINIMAP2_SPLICE_CRAM":
        mm2 = _resolve_tool("minimap2", env)
        mm2_splice_gz = work_dir / "00_mm2_splice.fq.gz"
        mm2_split_prefix = work_dir / "mm2_sp_split"
        dump_shell = (
            f"set -euo pipefail; "
            f"{shlex.quote(fasterq)} {shlex.quote(str(sra_path))} --split-spot --stdout -m 100MB "
            f"-t {shlex.quote(str(sra_tmp))} -e 2 | "
            f"{shlex.quote(pigz)} -1 -p 2 > {shlex.quote(str(mm2_splice_gz))}"
        )
        steps.append(PipelineStep(label="sra_mm2_splice_dump_gz", shell_cmd=dump_shell, unlink_paths=(sra_path,)))
        align_shell = (
            f"set -euo pipefail; "
            f"{shlex.quote(mm2)} -ax splice:hq -uf --eqx --split-prefix={shlex.quote(str(mm2_split_prefix))} "
            f"-t 3 -I 500M -K 25M -Y -R {shlex.quote(rg_str)} "
            f"{shlex.quote(str(ref_fasta))} {shlex.quote(str(mm2_splice_gz))} | "
            f"{shlex.quote(samtools)} view -@ 2 -b -1 -T {shlex.quote(str(ref_fasta))} -o {shlex.quote(str(unsorted_bam))} -"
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
                f"{shlex.quote(fasterq)} {shlex.quote(str(sra_path))} --split-spot --stdout -m 100MB "
                f"--seq-defline '@$ac.$si/$ri' --qual-defline '+' -t {shlex.quote(str(sra_tmp))} -e 2 | "
                f"{shlex.quote(sys.executable)} {shlex.quote(str(SCRIPT_PATH))} "
                f"_demux-spots-gz --count 2 --outputs {shlex.quote(str(r1_gz))} {shlex.quote(str(r2_gz))}"
            )
            steps.append(PipelineStep(label="sra_hisat2_demux_gz", shell_cmd=demux, unlink_paths=(sra_path,)))
            hs_shell = (
                f"set -euo pipefail; "
                f"{shlex.quote(hisat2)} -p 4 --dta --rg-id {shlex.quote(library_id)} --rg SM:{shlex.quote(sample_name)} "
                f"-x {shlex.quote(str(align_index))} -1 {shlex.quote(str(r1_gz))} -2 {shlex.quote(str(r2_gz))} | "
                f"{remap_pipe} | "
                f"{shlex.quote(samtools)} view -@ 2 -b -1 -T {shlex.quote(str(ref_fasta))} -o {shlex.quote(str(unsorted_bam))} -"
            )
            steps.append(PipelineStep(label="hisat2_align_pe", shell_cmd=hs_shell, unlink_paths=(r1_gz, r2_gz)))
        else:
            dump_se = (
                f"set -euo pipefail; "
                f"{shlex.quote(fasterq)} {shlex.quote(str(sra_path))} --split-spot --stdout -m 100MB "
                f"-t {shlex.quote(str(sra_tmp))} -e 2 | "
                f"{shlex.quote(pigz)} -1 -p 4 > {shlex.quote(str(r1_gz))}"
            )
            steps.append(PipelineStep(label="sra_hisat2_se_gz", shell_cmd=dump_se, unlink_paths=(sra_path,)))
            hs_shell = (
                f"set -euo pipefail; "
                f"{shlex.quote(hisat2)} -p 4 --dta --rg-id {shlex.quote(library_id)} --rg SM:{shlex.quote(sample_name)} "
                f"-x {shlex.quote(str(align_index))} -U {shlex.quote(str(r1_gz))} | "
                f"{remap_pipe} | "
                f"{shlex.quote(samtools)} view -@ 2 -b -1 -T {shlex.quote(str(ref_fasta))} -o {shlex.quote(str(unsorted_bam))} -"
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
            f"{shlex.quote(samtools)} collate -@ 2 -u -O - {shlex.quote(str(col_prefix))} | "
            f"{shlex.quote(samtools)} fastq -@ 2 -T RX,QX,MI -N -0 /dev/null -s /dev/null - | "
            f"{shlex.quote(pigz)} -1 -p 2 > {shlex.quote(str(rx_fq_gz))}"
        )
        steps.append(PipelineStep(label="samdump_rx_to_gz", shell_cmd=dump_rx, unlink_paths=(sra_path,)))
        align_rx = (
            f"set -euo pipefail; "
            f"{shlex.quote(pigz)} -dc {shlex.quote(str(rx_fq_gz))} | "
            f"{shlex.quote(bwa)} mem -t 4 -p -C -Y -R {shlex.quote(rg_str)} {shlex.quote(str(align_index))} - | "
            f"{shlex.quote(samtools)} view -@ 2 -b -1 -o {shlex.quote(str(unsorted_bam))} -"
        )
        steps.append(PipelineStep(label="bwa_mem_rx_tags", shell_cmd=align_rx, unlink_paths=(rx_fq_gz,)))
    else:
        raise ValueError(f"Unsupported SRA alignment recipe: {recipe}")

    steps.append(
        PipelineStep(
            label="samtools_sort_cram31",
            argv=(
                samtools,
                "sort",
                "-@",
                "4",
                "-m",
                "512M",
                "-T",
                str(sort_tmp),
                "-O",
                "cram,version=3.1",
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
) -> tuple[bool, str]:
    """Execute PipelineSteps one at a time, verifying exit=0 and unlinking intermediates."""
    work_dir.mkdir(parents=True, exist_ok=True)
    (work_dir / "fgumi_spill").mkdir(parents=True, exist_ok=True)
    (work_dir / "fasterq_tmp").mkdir(parents=True, exist_ok=True)
    sup = supervisor or ProcessGroupSupervisor()

    for step in steps:
        t_start = time.monotonic()
        cmd: Sequence[str] = step.argv if step.argv is not None else ("bash", "-c", step.shell_cmd or "")
        res = sup.run(cmd, env=env)
        t_end = time.monotonic()
        if event_log is not None:
            event_log.append((step.label, t_start, t_end))
        if res.returncode != 0:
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
) -> int:
    """Stream 4-line FASTQ records into N gzipped files with spot-ID synchronization and zero disk temp."""
    if len(out_paths) != spot_count or spot_count < 1:
        raise ValueError(f"Expected {spot_count} outputs, got {len(out_paths)}")
    src = in_stream if in_stream is not None else sys.stdin.buffer
    handles = [gzip.open(p, "wb", compresslevel=1) for p in out_paths]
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
    finally:
        for fh in handles:
            fh.close()
    return 0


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


def download_single_url(
    url: str,
    part_path: pathlib.Path,
    max_rate_mbps: int = 50,
    env: Mapping[str, str] | None = None,
    supervisor: ProcessGroupSupervisor | None = None,
) -> tuple[bool, str]:
    """Download a single Cloud-First URL into collision-isolated <name>.<url_sha8>.part."""
    part_path.parent.mkdir(parents=True, exist_ok=True)
    _remove_path_and_aria2(part_path)
    sup = supervisor or ProcessGroupSupervisor()
    sup.register_temp_path(part_path)

    try:
        if url.startswith("gs://"):
            gsutil = _resolve_tool("gsutil", env)
            res = sup.run([gsutil, "-q", "cp", url, str(part_path)], env=env)
            if res.returncode == 0 and part_path.exists():
                return True, "gsutil OK"
            _remove_path_and_aria2(part_path)
            # Fallback to HTTPS storage.googleapis.com
            url = normalize_gcs_to_https_url(url)

        is_ebi = _is_ebi_mirror_url(url)
        aria2 = shutil.which("aria2c", path=(env or os.environ).get("PATH"))
        parsed_scheme = urllib.parse.urlsplit(url).scheme.lower()
        use_aria = (
            aria2 is not None
            and parsed_scheme in ("http", "https")
            and not _is_loopback_http_url(url)
        )
        if use_aria:
            conns = "1" if is_ebi else "6"
            aria_cmd = [
                aria2,
                "--allow-overwrite=true",
                "--auto-file-renaming=false",
                "--continue=true",
                "-x",
                conns,
                "-s",
                conns,
                f"--max-overall-download-limit={int(max_rate_mbps)}M",
                f"--user-agent={USER_AGENT}",
                "--file-allocation=none",
                "--retry-wait=5",
                "--max-tries=5",
                "--console-log-level=warn",
                "--summary-interval=0",
                "-d",
                str(part_path.parent),
                "-o",
                part_path.name,
                url,
            ]
            aria_ctrl = pathlib.Path(str(part_path) + ".aria2")
            res = sup.run(aria_cmd, env=env)
            if res.returncode == 0 and part_path.exists() and not aria_ctrl.exists():
                return True, "aria2c OK"
            _remove_path_and_aria2(part_path)

        curl_bin = _resolve_tool("curl", env)
        curl_cmd = [
            curl_bin,
            "-fsSL",
            "--retry",
            "5",
            "--retry-delay",
            "5",
            "--limit-rate",
            f"{int(max_rate_mbps)}M",
            "-A",
            USER_AGENT,
        ]
        if url.startswith("ftp://"):
            curl_cmd.append("--ftp-pasv")
        curl_cmd.extend(["-o", str(part_path), url])
        res = sup.run(curl_cmd, env=env)
        if res.returncode == 0 and part_path.exists():
            return True, "curl OK"
        _remove_path_and_aria2(part_path)
        return False, f"download failed for {url} (rc={res.returncode}): {res.stderr.strip()[-250:]}"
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
                    max_rate_mbps=max_rate_mbps,
                    env=run_env,
                    supervisor=sup,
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


def sweep_prestage_cache(cache_dir: pathlib.Path | str) -> dict[str, Any]:
    """
    Reclaim prestage/tmp/ and prestage/a1_fastq/, delete ONLY orphan HPC1_*.crai
    missing their companion .cram, rename C10-D3_HG005_mrna.grch38.cram{,.crai}
    -> C17-D2_HG005_gm24631.mrna.grch38.cram{,.crai}, and preserve 100% of
    verified a1_cram/ and static/ artifacts.
    """
    study_root, prestage_dir = resolve_cache_paths(cache_dir)
    study_root.mkdir(parents=True, exist_ok=True)
    prestage_dir.mkdir(parents=True, exist_ok=True)

    def _dir_regular_bytes(root: pathlib.Path) -> tuple[int, int]:
        if not root.exists():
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

    with SingleInstanceLock(study_root / "study_compute.lock"):
        reclaimed_bytes = 0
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
APPEND_DECOYS_SIDECARS = (".fai", *BWA_INDEX_EXTS)
MAX_REGION_DECOY_BYTES = 50 * 1024 * 1024
MAX_DECOY_MEMBER_BYTES = 100 * 1024 * 1024
MAX_APPEND_DECOYS_FASTA_BYTES = 4 * (1024**3)


def _has_complete_bwa_index(prefix: pathlib.Path) -> bool:
    return all(
        pathlib.Path(str(prefix) + ext).exists() and pathlib.Path(str(prefix) + ext).stat().st_size > 0
        for ext in BWA_INDEX_EXTS
    )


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
        if not dest_path.exists() or dest_path.stat().st_size <= 0:
            return False, f"missing or empty gunzip_faidx dest: {dest_path}"
        target_fa = (
            pathlib.Path(str(dest_path)[: -len(".gz")])
            if dest_path.name.endswith(".gz")
            else dest_path
        )
        if not target_fa.exists() or target_fa.stat().st_size <= 0:
            return False, f"missing or empty gunzip_faidx FASTA: {target_fa}"
        fai_path = pathlib.Path(str(target_fa) + ".fai")
        if not fai_path.exists() or fai_path.stat().st_size <= 0:
            return False, f"missing or empty faidx sidecar: {fai_path.name}"
        return True, "OK"

    if post_action == "hisat2_build":
        if not dest_path.exists() or dest_path.stat().st_size <= 0:
            return False, f"missing or empty hisat2_build dest: {dest_path}"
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
    sorted_part = work_dir / f"{dest_vcf.name}.sorted.part"
    sort_res = supervisor.run([bcftools, "sort", out_fmt, "-o", str(sorted_part), str(unsorted_vcf)], env=env)
    if sort_res.returncode != 0:
        return False, f"bcftools sort failed on COLO829 SV truth: {sort_res.stderr.strip()}"
    os.replace(sorted_part, dest_vcf)
    if dest_vcf.name.endswith(".gz"):
        supervisor.run([bcftools, "index", "-f", "-t", str(dest_vcf)], env=env)
    return True, "normalize_colo829_sv_truth OK"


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
) -> tuple[bool, str, int]:
    """
    Stream a remote indexed BAM or CRAM into CRAM 3.1 in a single pass (zero 2x
    whole-genome ctg_*.cram duplication), writing the partial CRAM alongside dest_path
    so work_dir holds only the small index, with mirror failover and transient retries,
    honoring .crai index extensions on remote CRAMs, skipping remote idxstats on
    .cram/.crai sources, and applying -x strip_tags.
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
                idx_url, local_idx, max_rate_mbps=max_rate_mbps, env=env, supervisor=supervisor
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

            view_cmd: list[str] = [samtools, "view", "-@", "4", "-X", u, str(local_idx)]
            if strip_tags:
                view_cmd.extend(["-x", strip_tags])
            view_cmd.extend(
                [
                    "-T",
                    str(ref_fa),
                    "-O",
                    "cram,version=3.1",
                    "--write-index",
                    "-o",
                    str(part_cram),
                    *target_contigs,
                ]
            )

            max_attempts = 2
            for _attempt in range(max_attempts):
                _remove_path_and_aria2(part_cram)
                res_view = supervisor.run(view_cmd, env=env)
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


def _execute_item(
    *,
    item: dict[str, Any],
    dest_path: pathlib.Path,
    references: Mapping[str, Any],
    sandbox: StudySandboxEnv,
    max_rate_mbps: int,
    supervisor: ProcessGroupSupervisor,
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
            for u in urls:
                _remove_path_and_aria2(part_cram)
                if u.endswith(".cram") and not strip_tags and dest_path.name.endswith(".cram"):
                    ok_dl, msg_dl = download_single_url(u, part_cram, max_rate_mbps=max_rate_mbps, env=env, supervisor=supervisor)
                    if not ok_dl:
                        last_err = msg_dl
                        continue
                    crai_url = item.get("bai_url") or (u + ".crai")
                    ok_idx, _ = download_single_url(crai_url, part_crai, max_rate_mbps=max_rate_mbps, env=env, supervisor=supervisor)
                    if not ok_idx or not part_crai.exists():
                        idx_r = supervisor.run([samtools, "index", str(part_cram)], env=env)
                        if idx_r.returncode != 0:
                            last_err = idx_r.stderr.strip()
                            continue
                else:
                    if ref_fa is None:
                        return False, f"DIRECT_CRAM transcode requires ref_fasta_id on {iid}", 0
                    extra_x = f"-x {shlex.quote(str(strip_tags))} " if strip_tags else ""
                    src_stream = (
                        f"{shlex.quote(_resolve_tool('gsutil', env))} cat {shlex.quote(u)}"
                        if u.startswith("gs://")
                        else f"curl -fsSL --retry 5 --retry-delay 5 --limit-rate {int(max_rate_mbps)}M -A {shlex.quote(USER_AGENT)} {shlex.quote(u)}"
                    )
                    sh_cmd = (
                        f"set -euo pipefail; {src_stream} | "
                        f"{shlex.quote(samtools)} view -@ 4 {extra_x}-T {shlex.quote(str(ref_fa))} "
                        f"-O cram,version=3.1 --write-index -o {shlex.quote(str(part_cram))} -"
                    )
                    res = supervisor.run(["bash", "-c", sh_cmd], env=env)
                    if res.returncode != 0:
                        last_err = res.stderr.strip()[-300:]
                        continue
                v_ok, v_msg = validate_cram_or_bam(part_cram, expected_sq_md5=expected_sq_md5, min_mapped_reads=1, env=env)
                if v_ok:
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
            part_cram = work_dir / f"{dest_path.name}.part.cram"
            part_crai = pathlib.Path(str(part_cram) + ".crai")
            last_err = "no URLs"
            for u in urls:
                bai_url = str(item.get("bai_url") or (u + ".bai"))
                local_bai = work_dir / "remote_exome.bam.bai"
                ok_bai, msg_bai = download_single_url(bai_url, local_bai, max_rate_mbps=max_rate_mbps, env=env, supervisor=supervisor)
                if not ok_bai:
                    last_err = f"bai download failed: {msg_bai}"
                    continue
                ok_sl, msg_sl = slice_bam_exome_to_cram(
                    bam_source=u,
                    bai_path=local_bai,
                    bed_path=bed_path,
                    ref_fasta=ref_fa,
                    out_cram=part_cram,
                    env=env,
                    supervisor=supervisor,
                )
                if not ok_sl:
                    last_err = msg_sl
                    continue
                v_ok, v_msg = validate_cram_or_bam(part_cram, expected_sq_md5=expected_sq_md5, min_mapped_reads=1, env=env)
                if v_ok:
                    sz = part_cram.stat().st_size + part_crai.stat().st_size
                    os.replace(part_crai, pathlib.Path(str(dest_path) + ".crai"))
                    os.replace(part_cram, dest_path)
                    return True, v_msg, sz
                last_err = v_msg
            return False, last_err, 0

        if recipe == "PER_CONTIG_HTTPS_CRAM":
            if ref_fa is None:
                return False, f"PER_CONTIG_HTTPS_CRAM requires ref_fasta_id on {iid}", 0
            return stage_per_contig_https_cram(
                item=item,
                urls=urls,
                ref_fa=ref_fa,
                expected_sq_md5=expected_sq_md5,
                dest_path=dest_path,
                work_dir=work_dir,
                max_rate_mbps=max_rate_mbps,
                env=env,
                supervisor=supervisor,
            )

        if recipe == "BAM_REHEADER_COLLATE_BWA_CRAM":
            if ref_fa is None or bwa_prefix is None:
                return False, f"BAM_REHEADER_COLLATE_BWA_CRAM requires ref_fasta_id on {iid}", 0
            try:
                bwa_prefix = ensure_bwa_index(ref_fa, bwa_prefix, sandbox, supervisor)
            except RuntimeError as exc:
                return False, str(exc), 0
            dl_ok, src_bam_part, dl_msg = download_with_mirrors(
                urls=urls, tmp_dir=work_dir, dest_name="input.bam", max_rate_mbps=max_rate_mbps, env=env, supervisor=supervisor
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
            collate_steps = [
                PipelineStep(
                    label="collate_bam_to_fq_gz",
                    shell_cmd=(
                        f"set -euo pipefail; "
                        f"{shlex.quote(samtools)} collate -@ 2 -u -O {shlex.quote(str(src_bam_part))} {shlex.quote(str(work_dir / 'col'))} | "
                        f"{shlex.quote(samtools)} fastq -@ 2 -N -0 /dev/null -s /dev/null - | "
                        f"{shlex.quote(pigz)} -1 -p 4 > {shlex.quote(str(fq_gz))}"
                    ),
                    unlink_paths=(src_bam_part,),
                ),
                PipelineStep(
                    label="bwa_realign_grch38",
                    shell_cmd=(
                        f"set -euo pipefail; "
                        f"{shlex.quote(pigz)} -dc {shlex.quote(str(fq_gz))} | "
                        f"{shlex.quote(bwa)} mem -t 4 -p -Y -R {shlex.quote(rg)} {shlex.quote(str(bwa_prefix))} - | "
                        f"{shlex.quote(samtools)} view -@ 2 -b -1 -o {shlex.quote(str(unsorted_bam))} -"
                    ),
                    unlink_paths=(fq_gz,),
                ),
                PipelineStep(
                    label="sort_realigned_cram31",
                    argv=(
                        samtools,
                        "sort",
                        "-@",
                        "4",
                        "-m",
                        "512M",
                        "-T",
                        str(work_dir / "sort"),
                        "-O",
                        "cram,version=3.1",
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
            ok_st, msg_st = execute_serialized_steps(collate_steps, work_dir=work_dir, env=env, supervisor=supervisor)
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
            # Infer accession from URL tail
            accessions = [pathlib.Path(urls[0].rstrip("/")).name.split(".")[0]]
        if not accessions:
            return False, f"{recipe} requires sra_accession(s) or urls on {iid}", 0

        sample = str(item.get("sample_name") or item.get("dataset_id") or iid)
        per_acc_crams: list[pathlib.Path] = []
        vdb_val = shutil.which("vdb-validate", path=env.get("PATH"))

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

        for acc_idx, acc in enumerate(accessions):
            acc_urls = [u for u in urls if acc in u] or [
                f"https://sra-pub-run-odp.s3.amazonaws.com/sra/{acc}/{acc}",
                f"https://sra-downloadb.be-md.ncbi.nlm.nih.gov/sos5/sra-pub-zq-11/SRR000/{acc}/{acc}.lite.1",
            ]
            dl_ok, sra_part, dl_msg = download_with_mirrors(
                urls=acc_urls,
                tmp_dir=work_dir,
                dest_name=f"{acc}.sra",
                max_rate_mbps=max_rate_mbps,
                env=env,
                supervisor=supervisor,
            )
            if not dl_ok or sra_part is None:
                return False, f"SRA download failed for {acc}: {dl_msg}", 0
            sra_local = work_dir / f"{acc}.sra"
            os.replace(sra_part, sra_local)

            if vdb_val is not None:
                vr = supervisor.run([vdb_val, str(sra_local)], env=env)
                if vr.returncode != 0:
                    _remove_path_and_aria2(sra_local)
                    return False, f"vdb-validate failed on {acc}: {vr.stderr.strip()[-250:]}", 0

            ok_refseq, msg_refseq = ensure_csra_refseq_cache(
                sra_path=sra_local,
                sandbox=sandbox,
                work_dir=work_dir,
                max_rate_mbps=max_rate_mbps,
                env=env,
                supervisor=supervisor,
            )
            if not ok_refseq:
                _remove_path_and_aria2(sra_local)
                return False, f"cSRA refseq pre-cache failed for {acc}: {msg_refseq}", 0

            acc_work = work_dir / f"run_{acc_idx}_{acc}"
            acc_cram = work_dir / f"acc_{acc_idx}_{acc}.cram"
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
                    paired=bool(item.get("paired", True)),
                    env=env,
                )

            ok_run, msg_run = execute_serialized_steps(steps, work_dir=acc_work, env=env, supervisor=supervisor)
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
            merge_res = supervisor.run(
                [
                    samtools,
                    "merge",
                    "-@",
                    "4",
                    "--reference",
                    str(ref_fa),
                    "-O",
                    "cram,version=3.1",
                    "--write-index",
                    "-o",
                    str(part_cram),
                    *(str(c) for c in per_acc_crams),
                ],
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
) -> dict[str, Any]:
    """Execute sequential, checkpointed Plane-0 pre-bake under study_compute.lock (skipping re-acquisition when lock_held=True)."""
    sandbox = StudySandboxEnv(cache_dir)
    os.environ.update(sandbox.env)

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

            def write_status(state: str, current_item: str | None, pod_id: str | None, note: str = "") -> None:
                st = os.statvfs(str(sandbox.study_cache_root))
                free_gb = (st.f_bavail * st.f_frsize) / (1024**3)
                _atomic_write_json(
                    status_path,
                    {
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
                        "elapsed_sec": round(time.time() - started_ts, 1),
                        "updated_at": datetime.datetime.now(datetime.timezone.utc).isoformat(),
                        "note": note,
                    },
                )

            log(
                f"Starting {UNIT_NAME} pid={os.getpid()} selected={len(selected_items)}/{len(all_items)} "
                f"pods={sorted(active_pods)} cache={sandbox.study_cache_root}"
            )
            write_status("RUNNING", None, "INIT")

            for item in selected_items:
                iid = str(item["id"])
                pod_id = str(item.get("pod_id", "P0"))
                recipe = str(item["transform_recipe"])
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
                        sandbox.study_cache_root,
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

                write_status("RUNNING", iid, pod_id, f"executing {recipe}")
                t0 = time.time()
                ok_item, msg_item, sz_bytes = _execute_item(
                    item=item,
                    dest_path=dest_path,
                    references=references,
                    sandbox=sandbox,
                    max_rate_mbps=max_rate_mbps,
                    supervisor=supervisor,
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
    dp.add_argument("--outputs", nargs="+", required=True)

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
            only_ids=args.only_ids,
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
        return _demux_spots_to_gzip(args.count, [pathlib.Path(x) for x in args.outputs])
    if args.subcmd == "_remap-sam-to-fai":
        return _remap_sam_stream_to_fai(pathlib.Path(args.fai))
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
