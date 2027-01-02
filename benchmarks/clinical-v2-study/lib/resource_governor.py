"""
Dynamic resource governor for VarDictRust clinical-v2-study:
- Zero-spill /mnt/media_backups sandbox path enforcement & disk headroom guard
- Non-disruptive study_compute.lock exclusive flock helper (with lock_held re-entrancy)
- Dynamic /proc/meminfo-tiered ComputeSlot wrapping courtesy.sh + sysscope.sh
- Multi-process flock+fsync CheckpointLedger with truncated-tail recovery
"""

from __future__ import annotations

import contextlib
import datetime
import fcntl
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import time
from typing import Any, Callable, Iterator, Literal, Mapping, Sequence

from lib._conveyor import (
    CONVEYOR_SCRIPT_PATH,
    REPO_ROOT,
    MediaQoSSnapshot,
    SingleInstanceLock,
    StudyNetworkQoSBudget,
    StudySandboxEnv,
    check_statvfs_headroom,
    compute_projected_blackout_sleep,
    probe_media_qos_snapshot,
    read_mem_available_bytes,
    resolve_cache_paths,
    solve_study_network_qos,
    validate_media_backups_path,
    wait_for_media_qos_clear,
)

WorkloadKind = Literal["short_read", "deep_or_long_read", "aardvark", "plane2a_shard"]
ComputeTier = Literal["qos_throttled", "baseline", "minimal_sprint"]

MINIMAL_SPRINT_MEM_BYTES = 22 * (1024**3)
MINIMAL_MODE_SPRINT_MEM_BYTES = 14 * (1024**3)
COMPUTE_QOS_LOAD_CEILING = 18.0
LEGACY_ARM_A_TIMEOUT_SEC = 5400
DEFAULT_BLACKOUT_SLEEP_CAP_SEC = 3 * 3600
COURTESY_RETRY_CODES = frozenset({3, 4, 5})
_WORKER_ID_RE = re.compile(r"^[A-Za-z0-9._-]+$")

_WORKLOAD_SPECS: dict[
    WorkloadKind,
    dict[str, tuple[str, int, tuple[str, ...], str | None]],
] = {
    "short_read": {
        "qos_throttled": ("4G", 2, ("-th", "2"), None),
        "baseline": ("6G", 6, ("-th", "6"), None),
        "minimal_sprint": ("12G", 10, ("-th", "10"), None),
    },
    "deep_or_long_read": {
        "qos_throttled": ("4G", 2, ("-th", "2"), None),
        "baseline": ("6G", 4, ("-th", "4"), None),
        "minimal_sprint": ("12G", 8, ("-th", "8"), None),
    },
    "aardvark": {
        "qos_throttled": ("4G", 1, ("--threads", "1"), None),
        "baseline": ("6800M", 2, ("--threads", "2"), None),
        "minimal_sprint": ("12G", 4, ("--threads", "4"), None),
    },
    "plane2a_shard": {
        "qos_throttled": ("800M", 1, (), "256MB"),
        "baseline": ("1200M", 2, (), "512MB"),
        "minimal_sprint": ("2G", 4, (), "1GB"),
    },
}


def _is_compute_qos_throttled(snap: MediaQoSSnapshot) -> bool:
    """Return True when active media compute/bus/load contention requires ComputeSlot throttling."""
    return bool(
        snap.backup_or_maintenance_lock_active
        or snap.domain_backup_saturated
        or snap.load_shed_applied
        or snap.video_transcode_count > 0
        or snap.livetv_count > 0
        or snap.high_bitrate_4k_count > 0
        or snap.load_1min >= COMPUTE_QOS_LOAD_CEILING
    )

_SANDBOX_EXPORT_KEYS: tuple[str, ...] = (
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
    "XDG_DATA_HOME",
    "XDG_RUNTIME_DIR",
    "MPLCONFIGDIR",
    "FONTCONFIG_CACHE",
    "CONDA_PKGS_DIRS",
    "BOTO_CONFIG",
    "RCLONE_CONFIG",
    "RCLONE_TEMP_DIR",
    "UV_CACHE_DIR",
    "UV_PYTHON_INSTALL_DIR",
    "UV_TOOL_DIR",
    "UV_PROJECT_ENVIRONMENT",
    "VIRTUAL_ENV",
    "CARGO_TARGET_DIR",
    "SEQREPO_DIR",
    "RTG_MEM",
)

_DONE_STATUSES = frozenset(
    {"done", "ok", "passed", "pass", "completed", "complete", "success", "succeeded"}
)
_NOT_DONE_STATUSES = frozenset(
    {"failed", "fail", "error", "running", "pending", "in_progress", "aborted", "cancelled"}
)


def ensure_media_backups_only_paths(
    cache_dir: Path | str,
    min_free_gb: float = 250.0,
) -> StudySandboxEnv:
    """
    Validate strict /mnt/media_backups containment, enforce free disk headroom,
    and materialize/extend StudySandboxEnv with uv, cargo, matplotlib, XDG,
    fontconfig, seqrepo, and RTG memory settings.
    """
    study_root, prestage_dir = resolve_cache_paths(cache_dir)
    if min_free_gb > 0:
        ok, msg = check_statvfs_headroom(
            prestage_dir,
            est_dest_bytes=0,
            est_tmp_bytes=0,
            min_free_gb=min_free_gb,
            min_avail_mem_gb=0.0,
        )
        if not ok:
            raise RuntimeError(msg)

    sandbox = StudySandboxEnv(study_root, materialize=True)

    extra_dirs: dict[str, Path] = {
        "UV_CACHE_DIR": study_root / "uv-cache",
        "UV_PYTHON_INSTALL_DIR": study_root / "uv-python",
        "UV_TOOL_DIR": study_root / "uv-tools",
        "UV_PROJECT_ENVIRONMENT": study_root / "venv",
        "VIRTUAL_ENV": study_root / "venv",
        "CARGO_TARGET_DIR": study_root / "cargo-target",
        "MPLCONFIGDIR": study_root / "mplconfig",
        "XDG_DATA_HOME": study_root / "xdg_data",
        "XDG_RUNTIME_DIR": study_root / "xdg_runtime",
        "FONTCONFIG_CACHE": study_root / "fontconfig_cache",
        "SEQREPO_DIR": study_root / "seqrepo",
    }

    for env_key, dir_path in extra_dirs.items():
        validated = validate_media_backups_path(dir_path, label=env_key)
        validated.mkdir(parents=True, exist_ok=True)
        if env_key == "XDG_RUNTIME_DIR":
            try:
                os.chmod(validated, 0o700)
            except OSError:
                pass
        sandbox.env[env_key] = str(validated)

    rclone_cfg = validate_media_backups_path(
        study_root / "xdg_config" / "rclone" / "rclone.conf",
        label="RCLONE_CONFIG",
    )
    sandbox.env["RCLONE_CONFIG"] = str(rclone_cfg)
    sandbox.env["RCLONE_TEMP_DIR"] = str(sandbox.tmp_dir)
    sandbox.env["RTG_MEM"] = "2G"

    venv_bin = str(validate_media_backups_path(study_root / "venv" / "bin", label="VENV_BIN"))
    path_parts = [p for p in sandbox.env.get("PATH", "").split(os.pathsep) if p]
    if venv_bin not in path_parts:
        sandbox.env["PATH"] = os.pathsep.join([venv_bin, *path_parts])

    return sandbox


@contextlib.contextmanager
def acquire_study_compute_lock(
    cache_dir: Path | str,
    stop_plane0: bool = False,
    lock_held: bool = False,
) -> Iterator[SingleInstanceLock | None]:
    """
    Acquire non-blocking exclusive flock on <study_root>/study_compute.lock.

    - When lock_held=True, yields None immediately without re-acquiring flock
      (prevents orchestrator -> child self-deadlock).
    - When stop_plane0=True (default False), stops plane0_conveyor before locking.
    """
    study_root, _ = resolve_cache_paths(cache_dir)
    if lock_held:
        yield None
        return

    if stop_plane0:
        subprocess.run(
            [sys.executable, str(CONVEYOR_SCRIPT_PATH), "stop", "--cache-dir", str(study_root)],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            check=False,
        )

    with SingleInstanceLock(study_root / "study_compute.lock") as lock:
        yield lock


class ComputeSlot:
    """
    Dynamic /proc/meminfo-tiered compute slot wrapping harness/courtesy.sh and
    harness/sysscope.sh with per-worker zero-spill sandbox environment variables.
    """

    def __init__(
        self,
        cache_dir: Path | str,
        workload: WorkloadKind,
        est_min: int = 15,
        mem_available_bytes: int | None = None,
        legacy_arm_a: bool = False,
        worker_id: str = "main",
        repo_root: Path | None = None,
        qos_snapshot: MediaQoSSnapshot | None = None,
    ) -> None:
        if workload not in _WORKLOAD_SPECS:
            raise ValueError(
                f"Unsupported workload {workload!r}; expected one of {sorted(_WORKLOAD_SPECS)}"
            )
        if not worker_id or not _WORKER_ID_RE.fullmatch(worker_id) or worker_id in (".", ".."):
            raise ValueError(f"Invalid worker_id {worker_id!r}")
        if int(est_min) <= 0:
            raise ValueError(f"est_min must be > 0, got {est_min!r}")

        self.study_root, _ = resolve_cache_paths(cache_dir)
        self.workload: WorkloadKind = workload
        self.est_min: int = int(est_min)
        self.mem_available_bytes: int = (
            read_mem_available_bytes() if mem_available_bytes is None else int(mem_available_bytes)
        )
        self.qos_snapshot: MediaQoSSnapshot = (
            qos_snapshot if qos_snapshot is not None else probe_media_qos_snapshot()
        )
        self.qos_budget: StudyNetworkQoSBudget = solve_study_network_qos(self.qos_snapshot)
        if _is_compute_qos_throttled(self.qos_snapshot):
            self.tier: ComputeTier = "qos_throttled"
        elif self.mem_available_bytes >= MINIMAL_SPRINT_MEM_BYTES or (
            self.qos_snapshot.minimal_mode_active
            and self.mem_available_bytes >= MINIMAL_MODE_SPRINT_MEM_BYTES
        ):
            self.tier = "minimal_sprint"
        else:
            self.tier = "baseline"
        mem_max, threads, thread_args, duckdb_mem = _WORKLOAD_SPECS[workload][self.tier]
        self.memory_max: str = mem_max
        self.swap_max: str = "1G"
        self.threads: int = threads
        self.thread_args: list[str] = list(thread_args)
        self.duckdb_memory_limit: str | None = duckdb_mem
        self.legacy_arm_a: bool = bool(legacy_arm_a)
        self.timeout_sec: int | None = LEGACY_ARM_A_TIMEOUT_SEC if self.legacy_arm_a else None
        self.worker_id: str = worker_id
        self.repo_root: Path = (repo_root or REPO_ROOT).resolve()
        self.courtesy_sh: Path = self.repo_root / "harness" / "courtesy.sh"
        self.sysscope_sh: Path = self.repo_root / "harness" / "sysscope.sh"
        self.worker_dir: Path = validate_media_backups_path(
            self.study_root / "tmp" / "workers" / self.worker_id,
            label="worker_dir",
        )
        self.worker_mplconfigdir: Path = validate_media_backups_path(
            self.worker_dir / "mplconfig",
            label="worker_mplconfigdir",
        )
        self.worker_xdg_runtime_dir: Path = validate_media_backups_path(
            self.worker_dir / "xdg_runtime",
            label="worker_xdg_runtime_dir",
        )

    def _scoped_sandbox_env(self, include_jvm_opts: bool = False) -> dict[str, str]:
        sandbox = ensure_media_backups_only_paths(self.study_root, min_free_gb=0.0)
        self.worker_mplconfigdir.mkdir(parents=True, exist_ok=True)
        self.worker_xdg_runtime_dir.mkdir(parents=True, exist_ok=True)
        try:
            os.chmod(self.worker_xdg_runtime_dir, 0o700)
        except OSError:
            pass

        scoped: dict[str, str] = {}
        for key in _SANDBOX_EXPORT_KEYS:
            if key in sandbox.env:
                scoped[key] = sandbox.env[key]
        scoped["MPLCONFIGDIR"] = str(self.worker_mplconfigdir)
        scoped["XDG_RUNTIME_DIR"] = str(self.worker_xdg_runtime_dir)

        if include_jvm_opts and self.workload != "plane2a_shard":
            scoped["JAVA_TOOL_OPTIONS"] = sandbox.env["JAVA_TOOL_OPTIONS"]
        return scoped

    def build_command(
        self,
        cmd: Sequence[str],
        include_jvm_opts: bool = False,
    ) -> list[str]:
        """
        Construct the courtesy.sh -> sysscope.sh -> scoped env -> cmd argv vector.
        NOTE: Never emits an extra `--` after sysscope.sh (sysscope.sh:14 already has `-- "$@"`).
        """
        cmd_list = [str(tok) for tok in cmd]
        if not cmd_list:
            raise ValueError("cmd must not be empty")

        scoped_env = self._scoped_sandbox_env(include_jvm_opts=include_jvm_opts)
        inner_env_pairs = [f"{k}={v}" for k, v in scoped_env.items()]

        return [
            "env",
            "MIN_AVAIL_GB=6",
            "MIN_FREE_GB=250",
            f"COURTESY_DIR={self.study_root}",
            f"EST_MIN={self.est_min}",
            f"SYSSCOPE_MEM_MAX={self.memory_max}",
            f"SYSSCOPE_SWAP_MAX={self.swap_max}",
            "bash",
            str(self.courtesy_sh),
            "bash",
            str(self.sysscope_sh),
            "env",
            *inner_env_pairs,
            *cmd_list,
        ]

    def run(
        self,
        cmd: Sequence[str],
        *,
        include_jvm_opts: bool = False,
        cwd: Path | str | None = None,
        check: bool = False,
        capture_output: bool = False,
        text: bool = True,
        max_retries: int = 5,
        retry_sleep_sec: float = 60.0,
        blackout_sleep_cap_sec: int = DEFAULT_BLACKOUT_SLEEP_CAP_SEC,
        now_fn: Callable[[], datetime.datetime] | None = None,
        sleep_fn: Callable[[float], None] | None = None,
        runner: Callable[..., subprocess.CompletedProcess[Any]] | None = None,
        qos_probe_fn: Callable[[], MediaQoSSnapshot] | None = None,
        qos_poll_sec: float = 15.0,
    ) -> subprocess.CompletedProcess[Any]:
        """
        Check projected blackout window (03:35-05:20, capped at 3h) and backup/bus QoS
        before launching courtesy.sh, retry on rc in (3, 4, 5) with sleep, and enforce
        5400s timeout strictly when legacy_arm_a=True.
        """
        get_now = now_fn or datetime.datetime.now
        do_sleep = sleep_fn or time.sleep
        exec_fn = runner or subprocess.run

        full_cmd = self.build_command(cmd, include_jvm_opts=include_jvm_opts)
        attempts = max(1, int(max_retries) + 1)
        last_res: subprocess.CompletedProcess[Any] | None = None

        for attempt in range(attempts):
            overlaps, blackout_sec = compute_projected_blackout_sleep(
                get_now(),
                est_duration_sec=self.est_min * 60,
                start_hhmm="03:35",
                end_hhmm="05:20",
            )
            if overlaps and blackout_sec > 0:
                do_sleep(min(int(blackout_sec), int(blackout_sleep_cap_sec)))

            wait_for_media_qos_clear(
                poll_sec=qos_poll_sec,
                probe_fn=qos_probe_fn,
                sleep_fn=do_sleep,
                ignore_blackout=True,
            )

            res = exec_fn(
                full_cmd,
                cwd=str(cwd) if cwd is not None else None,
                timeout=self.timeout_sec,
                capture_output=capture_output,
                text=text,
                check=False,
            )
            last_res = res
            if res.returncode not in COURTESY_RETRY_CODES or attempt + 1 >= attempts:
                break

            if res.returncode == 4:
                ov, bs = compute_projected_blackout_sleep(
                    get_now(),
                    est_duration_sec=self.est_min * 60,
                    start_hhmm="03:35",
                    end_hhmm="05:20",
                )
                wait_s = min(int(bs), int(blackout_sleep_cap_sec)) if ov and bs > 0 else float(retry_sleep_sec)
                do_sleep(wait_s)
            else:
                do_sleep(float(retry_sleep_sec))

        assert last_res is not None
        if check and last_res.returncode != 0:
            raise subprocess.CalledProcessError(
                last_res.returncode,
                full_cmd,
                output=last_res.stdout,
                stderr=last_res.stderr,
            )
        return last_res


def _locked_append_bytes(path: Path, payload: bytes) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fd = os.open(str(path), os.O_CREAT | os.O_APPEND | os.O_WRONLY, 0o644)
    try:
        fcntl.flock(fd, fcntl.LOCK_EX)
        view = memoryview(payload)
        total = 0
        while total < len(payload):
            written = os.write(fd, view[total:])
            if written <= 0:
                raise OSError(f"Short write appending to {path}")
            total += written
        os.fsync(fd)
    finally:
        try:
            fcntl.flock(fd, fcntl.LOCK_UN)
        finally:
            os.close(fd)


class CheckpointLedger:
    """Durable multi-process JSONL checkpoint ledger guarded by fcntl.flock + os.fsync."""

    def __init__(self, ledger_path: Path | str) -> None:
        self.ledger_path = Path(ledger_path)

    def record(self, entry: Mapping[str, Any]) -> None:
        payload = (json.dumps(dict(entry), sort_keys=True, separators=(",", ":")) + "\n").encode("utf-8")
        _locked_append_bytes(self.ledger_path, payload)

    def load_entries(self) -> list[dict[str, Any]]:
        if not self.ledger_path.is_file():
            return []
        entries: list[dict[str, Any]] = []
        with open(self.ledger_path, "r", encoding="utf-8", errors="replace") as fh:
            for raw_line in fh:
                line = raw_line.strip()
                if not line:
                    continue
                try:
                    obj = json.loads(line)
                except json.JSONDecodeError:
                    continue
                if isinstance(obj, dict):
                    entries.append(obj)
        return entries

    def is_done(self, key: str) -> bool:
        state = False
        for entry in self.load_entries():
            entry_key = (
                entry.get("key")
                if "key" in entry
                else entry.get("id", entry.get("item_id", entry.get("task_id")))
            )
            if entry_key != key:
                continue
            if "status" in entry and entry["status"] is not None:
                norm_status = str(entry["status"]).strip().lower()
                if norm_status in _DONE_STATUSES:
                    state = True
                elif norm_status in _NOT_DONE_STATUSES:
                    state = False
            elif "done" in entry:
                state = bool(entry["done"])
            elif "ok" in entry:
                state = bool(entry["ok"])
            else:
                state = True
        return state

    @staticmethod
    def append_sdd_progress(progress_md: Path | str, line: str) -> None:
        payload = (line.rstrip("\n") + "\n").encode("utf-8")
        _locked_append_bytes(Path(progress_md), payload)
