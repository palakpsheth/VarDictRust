#!/usr/bin/env python3
"""
Continuous Low-Rate Google Drive Priority-0 Sidecar Uploader for OCI Phase-1/2 Workers.

Incrementally backs up immutable (`mtime <= now - 30s`) final Priority-0 study outputs
while `Plane 1` variant calling and evaluation are running on Preemptible OCI workers,
protecting completed work against Spot reclamation without disturbing active callers
or tripping Google Drive cloud-IP rate/anti-bot gates.

Safety invariants:
- Uploads ONLY immutable final Priority-0 artifacts (`mtime <= now - 30s`):
  (a) `goldens/<pod>/**` ONLY when `goldens/<pod>/harvest_manifest.json` exists and
      has `all_gates_passed is True`.
  (b) `runs/<tag>/results/**` (excluding `.eval_prep/`, `.tmp`, `.part`, `.inprogress`,
      dot-prefixed temp files, `.shard_`, and raw `.cram`/`.bam`).
  (c) `runs/<tag>/stats/**/*.stats.json` (excluding `.shard_`, `.tmp`, `.part`, and
      dot-prefixed temp files).
  (d) Final merged `runs/<tag>/calls/*/*.vcf.gz` and `.vcf.gz.tbi` (strictly excluding
      any filename containing `.shard_`, `.tmp`, `.part`, `.inprogress`, or starting with `.`).
- Persists uploaded `(rel_path, bytes, mtime_int)` rows atomically in
  `<cache_dir>/logs/bg_drive_uploaded.jsonl` to skip unchanged files across cycles.
- Copies `$RCLONE_CONFIG` to a private `0600` temp file per `rclone` invocation (safe
  against concurrent 8-minute atomic OAuth token refreshes on RAM `tmpfs`) and runs
  `nice -n 19 ionice -c 3 rclone copyto` at `1 TPS / 10 MiB/s / 1 transfer`.
- Hard anti-bot / quota circuit breaker: immediately writes
  `/tmp/vardictrust_bg_drive_gate_halt.flag` (boot-disk per-VM instance scope,
  overridable via `halt_flag_path` / `--halt-flag`), logs `BG_UPLOAD_PAUSED_GATE`,
  and exits 0 (never retrying and never blocking variant calling) if any Google
  gate/quota token appears. Once tripped on a VM, that VM stays halted cleanly until
  terminated/preempted, while a fresh recovery VM mounting the same persistent block
  volume starts with a clean `/tmp`.
- Clean `SIGTERM` / `SIGINT` handling: terminates any in-flight child `rclone` process
  group cleanly, unlinks private `0600` temp config files, and exits 0.
"""

from __future__ import annotations

import argparse
import contextlib
from dataclasses import dataclass
import datetime
import fcntl
import json
import os
from pathlib import Path
import secrets
import select
import shutil
import signal
import subprocess
import sys
import threading
import time
from typing import Any, Callable, Iterator, Mapping, Sequence

_STUDY_DIR = Path(__file__).resolve().parent.parent
if str(_STUDY_DIR) not in sys.path:
    sys.path.insert(0, str(_STUDY_DIR))

from lib._conveyor import DEFAULT_CACHE_DIR, validate_media_backups_path  # noqa: E402
from lib.caller_arms import validate_engine_tag  # noqa: E402
from lib.drive_archive import (  # noqa: E402
    DEFAULT_RCLONE_REMOTE,
    DEFAULT_REMOTE_PREFIX,
    resolve_rclone_config_path,
)
from lib.modal_plane0_burst import redact_secret_text  # noqa: E402

DEFAULT_BG_INTERVAL_SEC: float = 600.0
DEFAULT_INITIAL_DELAY_SEC: float = 0.0
MIN_IMMUTABLE_AGE_SEC: float = 30.0

BG_UPLOADED_LEDGER_REL: str = "logs/bg_drive_uploaded.jsonl"
DEFAULT_HALT_FLAG_PATH: Path = Path("/tmp/vardictrust_bg_drive_gate_halt.flag")
BG_CYCLE_LOCK_REL: str = "logs/bg_drive_uploader.cycle.lock"

ANTI_BOT_AND_QUOTA_GATE_TOKENS: tuple[str, ...] = (
    "websearch/answer/86640",
    "automated queries",
    "userratelimitexceeded",
    "storagequotaexceeded",
    "daily limit",
    "750 gb",
)

_FORBIDDEN_SUBSTRINGS: tuple[str, ...] = (
    ".tmp",
    ".part",
    ".inprogress",
    ".shard_",
    ".aria2",
    ".lock",
    ".duckdb.wal",
)
_ALLOWED_MINIBAM_SUFFIXES: tuple[str, ...] = (
    ".closed.bam",
    ".minibam.bam",
)
_ALLOWED_MINIBAI_SUFFIXES: tuple[str, ...] = (
    ".closed.bam.bai",
    ".minibam.bam.bai",
)


@dataclass(frozen=True)
class UploadCandidate:
    """Single immutable Priority-0 file eligible for background Google Drive upload."""

    abs_path: Path
    rel_path: str
    size_bytes: int
    mtime_int: int


@dataclass(frozen=True)
class BgUploadCycleReport:
    """Structured summary of one background Priority-0 upload scan/transfer cycle."""

    discovered_count: int
    skipped_ledger_count: int
    uploaded_count: int
    uploaded_bytes: int
    failed_count: int
    halted_by_gate: bool
    stopped_by_signal: bool
    matched_gate_token: str | None = None


def _utc_now_iso() -> str:
    return datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def _log(msg: str) -> None:
    print(f"[{_utc_now_iso()}] [oci_bg_uploader] {msg}", flush=True)


def resolve_rclone_binary(cache_dir: Path | str) -> str:
    """Resolve `rclone` from `<cache_dir>/conda-cli/bin/rclone` falling back to `shutil.which('rclone')`."""
    conda_cand = Path(cache_dir) / "conda-cli" / "bin" / "rclone"
    if conda_cand.is_file() and os.access(conda_cand, os.X_OK):
        return str(conda_cand)
    found = shutil.which("rclone")
    if found:
        return found
    raise FileNotFoundError(
        f"rclone executable not found at {conda_cand} or in PATH"
    )


def resolve_halt_flag_path(halt_flag_path: Path | str | None = None) -> Path:
    """Resolve the per-VM boot-disk gate-halt flag path (default: `/tmp/vardictrust_bg_drive_gate_halt.flag`)."""
    if halt_flag_path is not None and str(halt_flag_path).strip():
        return Path(halt_flag_path)
    return DEFAULT_HALT_FLAG_PATH


def resolve_active_rclone_config(
    cache_dir: Path | str,
    rclone_config: Path | str | None = None,
    *,
    env: Mapping[str, str] | None = None,
) -> Path:
    """Resolve `$RCLONE_CONFIG` (or `<cache_dir>/xdg_config/rclone/rclone.conf`) under `/mnt/media_backups/`."""
    if rclone_config is not None and str(rclone_config).strip():
        return validate_media_backups_path(Path(rclone_config), label="rclone_config")
    eff_env = os.environ if env is None else env
    env_conf = str(eff_env.get("RCLONE_CONFIG") or "").strip()
    if env_conf:
        return validate_media_backups_path(Path(env_conf), label="rclone_config")
    return resolve_rclone_config_path(cache_dir)


@contextlib.contextmanager
def private_rclone_config_copy(
    src_conf: Path,
    *,
    fallback_tmp_dir: Path,
) -> Iterator[Path]:
    """
    Copy `src_conf` to a private `0600` temp file for a single `rclone` invocation,
    preferring `src_conf.parent` (RAM `tmpfs` on OCI VMs) so OAuth tokens never hit
    persistent disk and concurrent 8-minute atomic OAuth refreshes never race.
    """
    validated_src = validate_media_backups_path(src_conf, label="rclone_config")
    raw_bytes = validated_src.read_bytes()
    token = f"{os.getpid()}_{secrets.token_hex(6)}"
    fname = f".rclone_bg_{token}.conf"

    candidate_dirs = [validated_src.parent, validate_media_backups_path(fallback_tmp_dir, label="bg_tmp_dir")]
    tmp_conf: Path | None = None
    fd: int | None = None
    last_err: OSError | None = None
    for cand_dir in candidate_dirs:
        try:
            cand_dir.mkdir(parents=True, exist_ok=True)
            cand_path = cand_dir / fname
            fd = os.open(str(cand_path), os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600)
            tmp_conf = cand_path
            break
        except OSError as exc:
            last_err = exc
            continue

    if tmp_conf is None or fd is None:
        raise OSError(f"Unable to create private 0600 temp rclone config: {last_err}")

    try:
        with os.fdopen(fd, "wb") as fh:
            fh.write(raw_bytes)
        os.chmod(tmp_conf, 0o600)
        yield tmp_conf
    finally:
        for cleanup_p in (tmp_conf, Path(f"{tmp_conf}.tmp")):
            try:
                cleanup_p.unlink(missing_ok=True)
            except OSError:
                pass


def build_bg_rclone_copyto_cmd(
    *,
    rclone_bin: str,
    private_conf_path: Path | str,
    local_path: Path | str,
    remote: str,
    prefix: str,
    rel_path: str,
) -> list[str]:
    """Build exact low-rate `nice -n 19 ionice -c 3 rclone copyto` argv for one Priority-0 file."""
    clean_remote = str(remote or DEFAULT_RCLONE_REMOTE).strip().rstrip(":")
    clean_prefix = str(prefix or "").strip().strip("/")
    clean_rel = str(rel_path).lstrip("/")
    remote_dst = (
        f"{clean_remote}:{clean_prefix}/{clean_rel}"
        if clean_prefix
        else f"{clean_remote}:{clean_rel}"
    )
    return [
        "nice",
        "-n",
        "19",
        "ionice",
        "-c",
        "3",
        str(rclone_bin),
        "copyto",
        "--config",
        str(private_conf_path),
        "--tpslimit",
        "1",
        "--tpslimit-burst",
        "1",
        "--transfers",
        "1",
        "--checkers",
        "2",
        "--bwlimit",
        "10M",
        "--drive-chunk-size",
        "16M",
        "--timeout",
        "2m",
        "--contimeout",
        "30s",
        "--retries",
        "2",
        "--drive-stop-on-upload-limit",
        str(local_path),
        remote_dst,
    ]


def detect_gate_halt_token(output_text: str) -> str | None:
    """Return the matched anti-bot/quota gate token if `output_text` triggers the circuit breaker."""
    low = str(output_text or "").lower()
    if not low:
        return None
    for tok in ANTI_BOT_AND_QUOTA_GATE_TOKENS:
        if tok in low:
            return tok
    return None


def _write_gate_halt_flag(
    halt_flag_path: Path,
    *,
    matched_token: str,
    rel_path: str,
    returncode: int,
    output_excerpt: str,
) -> None:
    halt_flag_path.parent.mkdir(parents=True, exist_ok=True)
    payload = {
        "status": "BG_UPLOAD_PAUSED_GATE",
        "matched_token": matched_token,
        "rel_path": rel_path,
        "returncode": int(returncode),
        "timestamp_utc": _utc_now_iso(),
        "excerpt": redact_secret_text(output_excerpt)[-600:],
    }
    tmp_p = halt_flag_path.with_name(
        f".{halt_flag_path.name}.tmp.{os.getpid()}.{secrets.token_hex(4)}"
    )
    created_tmp = False
    try:
        fd = os.open(str(tmp_p), os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o644)
        created_tmp = True
        with os.fdopen(fd, "w", encoding="utf-8") as fh:
            fh.write(json.dumps(payload, indent=2, sort_keys=True) + "\n")
        os.replace(tmp_p, halt_flag_path)
    finally:
        if created_tmp:
            tmp_p.unlink(missing_ok=True)


def _is_forbidden_rel_parts(rel_parts: Sequence[str]) -> bool:
    """Return True if any path component or filename violates immutable Priority-0 safety filters."""
    if not rel_parts:
        return True
    if rel_parts[0] in ("prestage", "tmp", "docker-data-root", "xdg_config", "xdg_runtime"):
        return True
    for part in rel_parts:
        if not part or part.startswith("."):
            return True
        low_part = part.lower()
        if low_part == ".eval_prep":
            return True
        if any(tok in low_part for tok in _FORBIDDEN_SUBSTRINGS):
            return True

    low_name = rel_parts[-1].lower()
    if low_name.endswith((".cram", ".crai")):
        return True
    if low_name.endswith(".bam") and not low_name.endswith(_ALLOWED_MINIBAM_SUFFIXES):
        return True
    if low_name.endswith(".bai") and not low_name.endswith(_ALLOWED_MINIBAI_SUFFIXES):
        return True
    return False


def _is_verified_golden_pod_dir(pod_dir: Path) -> bool:
    """Return True iff `goldens/<pod>/harvest_manifest.json` exists as a regular file with `all_gates_passed == True`."""
    if pod_dir.is_symlink() or not pod_dir.is_dir() or pod_dir.name.startswith("."):
        return False
    hm_path = pod_dir / "harvest_manifest.json"
    if hm_path.is_symlink() or not hm_path.is_file():
        return False
    try:
        data = json.loads(hm_path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return False
    return isinstance(data, Mapping) and data.get("all_gates_passed") is True


def _walk_regular_files_sorted(root_dir: Path) -> Iterator[Path]:
    """Yield sorted regular non-symlink files under `root_dir`, pruning hidden/forbidden directories early."""
    if root_dir.is_symlink() or not root_dir.is_dir():
        return
    for cur_root, dirnames, filenames in os.walk(root_dir, topdown=True, followlinks=False):
        cur_p = Path(cur_root)
        dirnames[:] = sorted(
            d
            for d in dirnames
            if not d.startswith(".")
            and d.lower() != ".eval_prep"
            and not any(tok in d.lower() for tok in _FORBIDDEN_SUBSTRINGS)
            and not (cur_p / d).is_symlink()
        )
        for fname in sorted(filenames):
            fpath = cur_p / fname
            if fpath.is_symlink() or not fpath.is_file():
                continue
            yield fpath


def discover_eligible_priority0_files(
    cache_dir: Path | str,
    engine_tag: str,
    *,
    now: float | None = None,
    min_age_sec: float = MIN_IMMUTABLE_AGE_SEC,
) -> list[UploadCandidate]:
    """
    Discover all immutable (`mtime <= now - min_age_sec`) Priority-0 files under `cache_dir`
    in priority order:
      (a) `goldens/<pod>/**` (only when `harvest_manifest.json` has `all_gates_passed is True`)
      (b) `runs/<tag>/results/**`
      (c) `runs/<tag>/stats/**/*.stats.json`
      (d) `runs/<tag>/calls/*/*.vcf.gz` and `.vcf.gz.tbi` (final merged only; zero `.shard_`).
    """
    cache_root = validate_media_backups_path(cache_dir, label="bg_uploader_cache_dir")
    tag = validate_engine_tag(engine_tag)
    now_ts = time.time() if now is None else float(now)
    cutoff_mtime = now_ts - float(min_age_sec)

    candidates: list[UploadCandidate] = []
    seen_rel: set[str] = set()

    def _try_add(fpath: Path) -> None:
        if fpath.is_symlink():
            return
        try:
            rel = fpath.relative_to(cache_root)
        except ValueError:
            return
        rel_parts = rel.parts
        if _is_forbidden_rel_parts(rel_parts):
            return
        rel_posix = rel.as_posix()
        if rel_posix in seen_rel:
            return
        try:
            st = fpath.lstat()
        except OSError:
            return
        if not os.path.isfile(fpath) or os.path.islink(fpath):
            return
        if st.st_mtime > cutoff_mtime:
            return
        seen_rel.add(rel_posix)
        candidates.append(
            UploadCandidate(
                abs_path=fpath,
                rel_path=rel_posix,
                size_bytes=int(st.st_size),
                mtime_int=int(st.st_mtime),
            )
        )

    # (a) goldens/<pod>/** ONLY when goldens/<pod>/harvest_manifest.json has all_gates_passed == True
    goldens_root = cache_root / "goldens"
    if goldens_root.is_dir() and not goldens_root.is_symlink():
        for pod_dir in sorted(goldens_root.iterdir(), key=lambda p: p.name):
            if not _is_verified_golden_pod_dir(pod_dir):
                continue
            for fpath in _walk_regular_files_sorted(pod_dir):
                _try_add(fpath)

    run_root = cache_root / "runs" / tag

    # (b) runs/<tag>/results/** (excluding .eval_prep/, .tmp, .part, etc.)
    results_root = run_root / "results"
    for fpath in _walk_regular_files_sorted(results_root):
        _try_add(fpath)

    # (c) runs/<tag>/stats/**/*.stats.json
    stats_root = run_root / "stats"
    for fpath in _walk_regular_files_sorted(stats_root):
        if fpath.name.endswith(".stats.json"):
            _try_add(fpath)

    # (d) Final merged runs/<tag>/calls/*/*.vcf.gz and .vcf.gz.tbi
    calls_root = run_root / "calls"
    if calls_root.is_dir() and not calls_root.is_symlink():
        for ds_dir in sorted(calls_root.iterdir(), key=lambda p: p.name):
            if ds_dir.is_symlink() or not ds_dir.is_dir() or ds_dir.name.startswith("."):
                continue
            for entry in sorted(ds_dir.iterdir(), key=lambda p: p.name):
                if entry.is_symlink() or not entry.is_file():
                    continue
                ename = entry.name
                low_ename = ename.lower()
                if ename.startswith(".") or ".shard_" in low_ename or ".tmp" in low_ename:
                    continue
                if ename.endswith((".vcf.gz", ".vcf.gz.tbi")):
                    _try_add(entry)

    return candidates


def load_uploaded_ledger(ledger_path: Path) -> dict[str, tuple[int, int]]:
    """Load `<cache_dir>/logs/bg_drive_uploaded.jsonl` into `{rel_path: (bytes, mtime_int)}`."""
    uploaded: dict[str, tuple[int, int]] = {}
    if not ledger_path.is_file():
        return uploaded
    try:
        raw_text = ledger_path.read_text(encoding="utf-8", errors="replace")
    except OSError:
        return uploaded
    for raw_line in raw_text.splitlines():
        line = raw_line.strip()
        if not line:
            continue
        try:
            row = json.loads(line)
        except ValueError:
            continue
        if not isinstance(row, Mapping):
            continue
        rel_p = row.get("rel_path")
        b_val = row.get("bytes")
        m_val = row.get("mtime_int")
        if (
            isinstance(rel_p, str)
            and rel_p
            and isinstance(b_val, int)
            and not isinstance(b_val, bool)
            and isinstance(m_val, int)
            and not isinstance(m_val, bool)
        ):
            uploaded[rel_p] = (b_val, m_val)
    return uploaded


def append_uploaded_ledger_row(
    ledger_path: Path,
    *,
    rel_path: str,
    size_bytes: int,
    mtime_int: int,
    now_epoch: float | None = None,
) -> None:
    """Atomically append a `(rel_path, bytes, mtime_int)` JSONL receipt under `fcntl.flock`."""
    validated = validate_media_backups_path(ledger_path, label="bg_uploaded_ledger_path")
    validated.parent.mkdir(parents=True, exist_ok=True)
    lock_path = validated.with_suffix(validated.suffix + ".lock")
    ts = time.time() if now_epoch is None else float(now_epoch)
    payload = {
        "rel_path": str(rel_path),
        "bytes": int(size_bytes),
        "mtime_int": int(mtime_int),
        "uploaded_epoch": round(ts, 3),
    }
    encoded = (json.dumps(payload, sort_keys=True) + "\n").encode("utf-8")

    lock_fd = os.open(str(lock_path), os.O_CREAT | os.O_RDWR, 0o600)
    try:
        fcntl.flock(lock_fd, fcntl.LOCK_EX)
        out_fd = os.open(str(validated), os.O_WRONLY | os.O_CREAT | os.O_APPEND, 0o600)
        try:
            os.write(out_fd, encoded)
            os.fsync(out_fd)
        finally:
            os.close(out_fd)
    finally:
        try:
            fcntl.flock(lock_fd, fcntl.LOCK_UN)
        finally:
            os.close(lock_fd)


RcloneRunnerFn = Callable[[Sequence[str], Mapping[str, str], Path], tuple[int, str, str]]


class _LockFreeStopEvent:
    """Signal-handler-safe stop flag with lock-free pipe/select wakeup (zero threading.Lock)."""

    def __init__(self) -> None:
        self._flag: bool = False
        self._wake_w: int | None = None

    def is_set(self) -> bool:
        return self._flag

    def set(self) -> None:
        self._flag = True
        w_fd = self._wake_w
        if w_fd is not None:
            try:
                os.write(w_fd, b"\x01")
            except OSError:
                pass

    def wait(self, timeout: float | None = None) -> bool:
        if self._flag:
            return True
        r_fd, w_fd = os.pipe()
        try:
            os.set_blocking(r_fd, False)
            os.set_blocking(w_fd, False)
            self._wake_w = w_fd
            if self._flag:
                return True
            try:
                select.select([r_fd], [], [], timeout)
            except InterruptedError:
                pass
            return self._flag
        finally:
            self._wake_w = None
            for fd in (w_fd, r_fd):
                try:
                    os.close(fd)
                except OSError:
                    pass


class BgDriveUploader:
    """Signal-safe low-rate Google Drive background Priority-0 uploader."""

    def __init__(
        self,
        *,
        cache_dir: Path | str = DEFAULT_CACHE_DIR,
        engine_tag: str,
        remote: str = DEFAULT_RCLONE_REMOTE,
        prefix: str = DEFAULT_REMOTE_PREFIX,
        rclone_config: Path | str | None = None,
        halt_flag_path: Path | str | None = None,
        min_age_sec: float = MIN_IMMUTABLE_AGE_SEC,
        now_fn: Callable[[], float] = time.time,
        rclone_runner: RcloneRunnerFn | None = None,
    ) -> None:
        self.cache_dir = validate_media_backups_path(cache_dir, label="bg_uploader_cache_dir")
        self.engine_tag = validate_engine_tag(engine_tag)
        self.remote = str(remote or DEFAULT_RCLONE_REMOTE).strip()
        self.prefix = str(prefix or "").strip().strip("/")
        self.explicit_rclone_config = Path(rclone_config) if rclone_config is not None else None
        self.min_age_sec = float(min_age_sec)
        self.now_fn = now_fn
        self.rclone_runner = rclone_runner

        self.ledger_path = self.cache_dir / BG_UPLOADED_LEDGER_REL
        self.halt_flag_path = resolve_halt_flag_path(halt_flag_path)
        self.cycle_lock_path = self.cache_dir / BG_CYCLE_LOCK_REL

        self.stop_event = _LockFreeStopEvent()
        self.received_signal_name: str | None = None
        self._active_proc: subprocess.Popen[str] | None = None
        self._kill_timer: threading.Timer | None = None

    def request_stop(self, sig_name: str = "SIGTERM") -> None:
        """Request graceful stop and terminate any active child `rclone` process group."""
        self.received_signal_name = sig_name
        self.stop_event.set()
        self._terminate_active_child()

    def _cancel_kill_timer(self) -> None:
        prev_timer = self._kill_timer
        self._kill_timer = None
        if prev_timer is not None:
            prev_timer.cancel()

    def _terminate_active_child(self) -> None:
        proc = self._active_proc
        if proc is None or proc.poll() is not None:
            self._cancel_kill_timer()
            return
        self._cancel_kill_timer()
        try:
            os.killpg(proc.pid, signal.SIGTERM)
        except OSError:
            try:
                proc.terminate()
            except OSError:
                return

        def _escalate_sigkill() -> None:
            if proc.poll() is None:
                try:
                    os.killpg(proc.pid, signal.SIGKILL)
                except OSError:
                    try:
                        proc.kill()
                    except OSError:
                        pass

        timer = threading.Timer(3.0, _escalate_sigkill)
        timer.daemon = True
        self._kill_timer = timer
        timer.start()

    def _run_rclone_subprocess(
        self,
        cmd: Sequence[str],
        env: Mapping[str, str],
        _private_conf: Path,
    ) -> tuple[int, str, str]:
        proc = subprocess.Popen(
            list(cmd),
            env=dict(env),
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            stdin=subprocess.DEVNULL,
            text=True,
            start_new_session=True,
        )
        self._active_proc = proc
        if self.stop_event.is_set():
            self._terminate_active_child()
        try:
            stdout, stderr = proc.communicate()
            return int(proc.returncode), stdout or "", stderr or ""
        finally:
            self._cancel_kill_timer()
            self._active_proc = None

    @contextlib.contextmanager
    def _acquire_cycle_lock(self) -> Iterator[bool]:
        """Serialize `--loop` and `--once` cycles on the same cache_dir while staying responsive to SIGTERM."""
        self.cycle_lock_path.parent.mkdir(parents=True, exist_ok=True)
        fd = os.open(str(self.cycle_lock_path), os.O_CREAT | os.O_RDWR, 0o600)
        acquired = False
        try:
            while not self.stop_event.is_set():
                try:
                    fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
                    acquired = True
                    break
                except BlockingIOError:
                    self.stop_event.wait(timeout=0.25)
            yield acquired
        finally:
            if acquired:
                try:
                    fcntl.flock(fd, fcntl.LOCK_UN)
                except OSError:
                    pass
            os.close(fd)

    def run_cycle(self) -> BgUploadCycleReport:
        """Execute one Priority-0 discovery + incremental Drive upload pass."""
        if self.halt_flag_path.is_file():
            _log(f"BG_UPLOAD_PAUSED_GATE halt flag active ({self.halt_flag_path}); exiting 0")
            return BgUploadCycleReport(
                discovered_count=0,
                skipped_ledger_count=0,
                uploaded_count=0,
                uploaded_bytes=0,
                failed_count=0,
                halted_by_gate=True,
                stopped_by_signal=False,
            )

        with self._acquire_cycle_lock() as lock_ok:
            if not lock_ok or self.stop_event.is_set():
                return BgUploadCycleReport(
                    discovered_count=0,
                    skipped_ledger_count=0,
                    uploaded_count=0,
                    uploaded_bytes=0,
                    failed_count=0,
                    halted_by_gate=False,
                    stopped_by_signal=True,
                )

            if self.halt_flag_path.is_file():
                _log(f"BG_UPLOAD_PAUSED_GATE halt flag active ({self.halt_flag_path}); exiting 0")
                return BgUploadCycleReport(
                    discovered_count=0,
                    skipped_ledger_count=0,
                    uploaded_count=0,
                    uploaded_bytes=0,
                    failed_count=0,
                    halted_by_gate=True,
                    stopped_by_signal=False,
                )

            now_ts = float(self.now_fn())
            candidates = discover_eligible_priority0_files(
                self.cache_dir,
                self.engine_tag,
                now=now_ts,
                min_age_sec=self.min_age_sec,
            )
            uploaded_map = load_uploaded_ledger(self.ledger_path)

            pending: list[UploadCandidate] = []
            skipped_ledger = 0
            for cand in candidates:
                if uploaded_map.get(cand.rel_path) == (cand.size_bytes, cand.mtime_int):
                    skipped_ledger += 1
                else:
                    pending.append(cand)

            if not pending:
                return BgUploadCycleReport(
                    discovered_count=len(candidates),
                    skipped_ledger_count=skipped_ledger,
                    uploaded_count=0,
                    uploaded_bytes=0,
                    failed_count=0,
                    halted_by_gate=False,
                    stopped_by_signal=self.stop_event.is_set(),
                )

            try:
                src_conf = resolve_active_rclone_config(self.cache_dir, self.explicit_rclone_config)
            except ValueError as exc:
                _log(f"Invalid rclone config path ({redact_secret_text(str(exc))}); skipping cycle")
                return BgUploadCycleReport(
                    discovered_count=len(candidates),
                    skipped_ledger_count=skipped_ledger,
                    uploaded_count=0,
                    uploaded_bytes=0,
                    failed_count=len(pending),
                    halted_by_gate=False,
                    stopped_by_signal=self.stop_event.is_set(),
                )

            if not src_conf.is_file():
                _log(f"rclone config not yet present at {src_conf}; skipping cycle cleanly")
                return BgUploadCycleReport(
                    discovered_count=len(candidates),
                    skipped_ledger_count=skipped_ledger,
                    uploaded_count=0,
                    uploaded_bytes=0,
                    failed_count=0,
                    halted_by_gate=False,
                    stopped_by_signal=self.stop_event.is_set(),
                )

            try:
                rclone_bin = resolve_rclone_binary(self.cache_dir)
            except FileNotFoundError as exc:
                _log(f"{exc}; skipping cycle cleanly")
                return BgUploadCycleReport(
                    discovered_count=len(candidates),
                    skipped_ledger_count=skipped_ledger,
                    uploaded_count=0,
                    uploaded_bytes=0,
                    failed_count=len(pending),
                    halted_by_gate=False,
                    stopped_by_signal=self.stop_event.is_set(),
                )

            runner = self.rclone_runner or self._run_rclone_subprocess
            tmp_dir = self.cache_dir / "tmp"
            tmp_dir.mkdir(parents=True, exist_ok=True)

            uploaded_count = 0
            uploaded_bytes = 0
            failed_count = 0

            for cand in pending:
                if self.stop_event.is_set():
                    return BgUploadCycleReport(
                        discovered_count=len(candidates),
                        skipped_ledger_count=skipped_ledger,
                        uploaded_count=uploaded_count,
                        uploaded_bytes=uploaded_bytes,
                        failed_count=failed_count,
                        halted_by_gate=False,
                        stopped_by_signal=True,
                    )
                if self.halt_flag_path.is_file():
                    _log(f"BG_UPLOAD_PAUSED_GATE halt flag active ({self.halt_flag_path}); exiting 0")
                    return BgUploadCycleReport(
                        discovered_count=len(candidates),
                        skipped_ledger_count=skipped_ledger,
                        uploaded_count=uploaded_count,
                        uploaded_bytes=uploaded_bytes,
                        failed_count=failed_count,
                        halted_by_gate=True,
                        stopped_by_signal=False,
                    )

                # Re-verify immutability right before transfer
                try:
                    pre_st = cand.abs_path.lstat()
                except OSError:
                    continue
                if os.path.islink(cand.abs_path) or not os.path.isfile(cand.abs_path):
                    continue
                cur_now = float(self.now_fn())
                if pre_st.st_mtime > (cur_now - self.min_age_sec):
                    continue
                cur_bytes = int(pre_st.st_size)
                cur_mtime_int = int(pre_st.st_mtime)

                try:
                    with private_rclone_config_copy(src_conf, fallback_tmp_dir=tmp_dir) as priv_conf:
                        cmd = build_bg_rclone_copyto_cmd(
                            rclone_bin=rclone_bin,
                            private_conf_path=priv_conf,
                            local_path=cand.abs_path,
                            remote=self.remote,
                            prefix=self.prefix,
                            rel_path=cand.rel_path,
                        )
                        run_env = dict(os.environ)
                        run_env["RCLONE_CONFIG"] = str(priv_conf)
                        run_env["TMPDIR"] = str(tmp_dir)
                        run_env["RCLONE_TEMP_DIR"] = str(tmp_dir)
                        rc, out_txt, err_txt = runner(cmd, run_env, priv_conf)
                except OSError as exc:
                    failed_count += 1
                    _log(f"WARN transfer setup failed for {cand.rel_path}: {redact_secret_text(str(exc))}")
                    continue

                if self.stop_event.is_set():
                    return BgUploadCycleReport(
                        discovered_count=len(candidates),
                        skipped_ledger_count=skipped_ledger,
                        uploaded_count=uploaded_count,
                        uploaded_bytes=uploaded_bytes,
                        failed_count=failed_count,
                        halted_by_gate=False,
                        stopped_by_signal=True,
                    )

                combined_out = f"{out_txt}\n{err_txt}"
                gate_tok = detect_gate_halt_token(combined_out)
                if gate_tok is not None:
                    _write_gate_halt_flag(
                        self.halt_flag_path,
                        matched_token=gate_tok,
                        rel_path=cand.rel_path,
                        returncode=rc,
                        output_excerpt=combined_out,
                    )
                    _log(
                        f"BG_UPLOAD_PAUSED_GATE matched={gate_tok!r} rel_path={cand.rel_path} "
                        f"flag={self.halt_flag_path}; exiting 0 immediately"
                    )
                    return BgUploadCycleReport(
                        discovered_count=len(candidates),
                        skipped_ledger_count=skipped_ledger,
                        uploaded_count=uploaded_count,
                        uploaded_bytes=uploaded_bytes,
                        failed_count=failed_count,
                        halted_by_gate=True,
                        stopped_by_signal=False,
                        matched_gate_token=gate_tok,
                    )

                if rc != 0:
                    failed_count += 1
                    redacted_err = redact_secret_text((err_txt or out_txt).strip())[-300:]
                    _log(f"WARN copyto rc={rc} rel_path={cand.rel_path}: {redacted_err}")
                    continue

                try:
                    post_st = cand.abs_path.lstat()
                except OSError:
                    continue
                if int(post_st.st_size) == cur_bytes and int(post_st.st_mtime) == cur_mtime_int:
                    append_uploaded_ledger_row(
                        self.ledger_path,
                        rel_path=cand.rel_path,
                        size_bytes=cur_bytes,
                        mtime_int=cur_mtime_int,
                        now_epoch=float(self.now_fn()),
                    )
                    uploaded_map[cand.rel_path] = (cur_bytes, cur_mtime_int)
                    uploaded_count += 1
                    uploaded_bytes += cur_bytes

            if uploaded_count > 0 or failed_count > 0:
                _log(
                    f"cycle complete engine_tag={self.engine_tag} uploaded={uploaded_count} "
                    f"bytes={uploaded_bytes} skipped={skipped_ledger} failed={failed_count}"
                )
            return BgUploadCycleReport(
                discovered_count=len(candidates),
                skipped_ledger_count=skipped_ledger,
                uploaded_count=uploaded_count,
                uploaded_bytes=uploaded_bytes,
                failed_count=failed_count,
                halted_by_gate=False,
                stopped_by_signal=self.stop_event.is_set(),
            )

    @contextlib.contextmanager
    def _install_signal_handlers(self) -> Iterator[None]:
        if threading.current_thread() is not threading.main_thread():
            yield
            return

        prev_term = signal.getsignal(signal.SIGTERM)
        prev_int = signal.getsignal(signal.SIGINT)

        def _on_signal(signum: int, _frame: Any) -> None:
            try:
                sig_name = signal.Signals(signum).name
            except ValueError:
                sig_name = str(signum)
            self.request_stop(sig_name)

        signal.signal(signal.SIGTERM, _on_signal)
        signal.signal(signal.SIGINT, _on_signal)
        try:
            yield
        finally:
            signal.signal(signal.SIGTERM, prev_term)
            signal.signal(signal.SIGINT, prev_int)

    def run(
        self,
        *,
        loop: bool = False,
        interval_sec: float = DEFAULT_BG_INTERVAL_SEC,
        initial_delay_sec: float = DEFAULT_INITIAL_DELAY_SEC,
        max_cycles: int = 0,
    ) -> int:
        """Run `--once` or `--loop` background Drive Priority-0 uploader, always exiting 0 cleanly."""
        eff_interval = max(1.0, float(interval_sec))
        eff_delay = max(0.0, float(initial_delay_sec))

        with self._install_signal_handlers():
            if self.halt_flag_path.is_file():
                _log(f"BG_UPLOAD_PAUSED_GATE halt flag active ({self.halt_flag_path}); exiting 0")
                return 0

            _log(
                f"starting mode={'loop' if loop else 'once'} engine_tag={self.engine_tag} "
                f"remote={self.remote}:{self.prefix} interval_sec={eff_interval} initial_delay_sec={eff_delay}"
            )
            if eff_delay > 0.0:
                if self.stop_event.wait(timeout=eff_delay):
                    _log(f"stopped during initial delay ({self.received_signal_name or 'signal'}); exiting 0")
                    return 0

            cycles = 0
            while not self.stop_event.is_set():
                cycles += 1
                rep = self.run_cycle()
                if rep.halted_by_gate:
                    return 0
                if rep.stopped_by_signal or self.stop_event.is_set():
                    _log(f"stopped cleanly ({self.received_signal_name or 'signal'}); exiting 0")
                    return 0
                if not loop:
                    return 0
                if max_cycles > 0 and cycles >= max_cycles:
                    return 0
                if self.stop_event.wait(timeout=eff_interval):
                    _log(f"stopped cleanly ({self.received_signal_name or 'signal'}); exiting 0")
                    return 0
            _log(f"stopped cleanly ({self.received_signal_name or 'signal'}); exiting 0")
            return 0


def build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="python -m lib.oci_bg_uploader",
        description="Low-rate background Google Drive Priority-0 uploader for OCI Phase-1/2 workers.",
    )
    parser.add_argument("--cache-dir", required=True, help="Path to study cache directory.")
    parser.add_argument("--engine-tag", required=True, help="Isolated run engine tag (e.g. v1.3.x-baseline).")
    parser.add_argument("--remote", default=DEFAULT_RCLONE_REMOTE, help="rclone remote name.")
    parser.add_argument("--prefix", default=DEFAULT_REMOTE_PREFIX, help="Remote prefix folder under Drive root.")
    parser.add_argument(
        "--rclone-config",
        default=None,
        help="Optional explicit rclone.conf path (defaults to $RCLONE_CONFIG or <cache-dir>/xdg_config/rclone/rclone.conf).",
    )
    parser.add_argument(
        "--halt-flag",
        default=None,
        help=(
            "Optional explicit gate-halt flag path "
            f"(defaults to per-VM boot-disk {DEFAULT_HALT_FLAG_PATH})."
        ),
    )
    parser.add_argument(
        "--interval-sec",
        type=float,
        default=DEFAULT_BG_INTERVAL_SEC,
        help="Sleep interval in seconds between --loop cycles (default: 600).",
    )
    parser.add_argument(
        "--initial-delay-sec",
        type=float,
        default=DEFAULT_INITIAL_DELAY_SEC,
        help="Initial stagger delay in seconds before first scan (default: 0).",
    )
    mode_grp = parser.add_mutually_exclusive_group()
    mode_grp.add_argument("--once", action="store_true", help="Run a single flush cycle and exit 0.")
    mode_grp.add_argument("--loop", action="store_true", help="Run continuous periodic background cycles.")
    return parser


def _cli_main(argv: Sequence[str] | None = None) -> int:
    parser = build_arg_parser()
    ns = parser.parse_args(list(argv) if argv is not None else None)
    uploader = BgDriveUploader(
        cache_dir=ns.cache_dir,
        engine_tag=ns.engine_tag,
        remote=ns.remote,
        prefix=ns.prefix,
        rclone_config=ns.rclone_config,
        halt_flag_path=ns.halt_flag,
    )
    return uploader.run(
        loop=bool(ns.loop),
        interval_sec=float(ns.interval_sec),
        initial_delay_sec=float(ns.initial_delay_sec),
    )


if __name__ == "__main__":
    raise SystemExit(_cli_main())
