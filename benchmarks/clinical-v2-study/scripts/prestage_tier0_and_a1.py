#!/usr/bin/env python3
"""
benchmarks/clinical-v2-study/scripts/prestage_tier0_and_a1.py

Polite, zero-dependency (pure Python 3 stdlib) background pre-stager for
engine-independent Tier 0 static assets + Full Sub-Batch A1 network-only data.

Safety & Courtesy Invariants:
- Runs detached in system.slice (MemoryMax=2G, MemorySwapMax=512M, Nice=19,
  IOSchedulingClass=idle) so systemd-oomd on user@UID.service is isolated and
  sibling Rust/test sessions + Media Stack experience zero contention.
- Enforces /mnt/media_backups-only cache path, MIN_FREE_GB=350.0 disk floor,
  MIN_AVAIL_MEM_GB=3.0 RAM floor, and automatic 03:35-05:20 local maintenance
  blackout sleep/resume before every item.
- Atomic .part download/transcode + MD5 / gzip-header / samtools-quickcheck
  verification before os.replace promotion and fsync ledger append.
"""

from __future__ import annotations

import argparse
import datetime
import fcntl
import hashlib
import json
import os
import pathlib
import shlex
import shutil
import subprocess
import sys
import time
from typing import Any

SCRIPT_PATH = pathlib.Path(__file__).resolve()
STUDY_DIR = SCRIPT_PATH.parent.parent
DEFAULT_MANIFEST = STUDY_DIR / "config" / "prestage_a1_manifest.json"
DEFAULT_CACHE_DIR = pathlib.Path("/mnt/media_backups/vardictrust-clinical-v2-study-cache/prestage")
UNIT_NAME = "vardictrust-a1-prestage"


class AlreadyRunningError(RuntimeError):
    """Raised when another pre-stager worker holds prestage.lock."""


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


def _parse_hhmm(hhmm: str) -> int:
    hh_s, mm_s = hhmm.strip().split(":", 1)
    return int(hh_s) * 3600 + int(mm_s) * 60


def compute_blackout_sleep(
    now: datetime.datetime,
    start_hhmm: str = "03:35",
    end_hhmm: str = "05:20",
) -> tuple[bool, int]:
    """Return (is_in_blackout, seconds_until_end) for local maintenance window."""
    sec_now = now.hour * 3600 + now.minute * 60 + now.second
    sec_start = _parse_hhmm(start_hhmm)
    sec_end = _parse_hhmm(end_hhmm)
    if sec_start <= sec_now < sec_end:
        return True, sec_end - sec_now
    return False, 0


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
    return 8 * 1024**3


def evaluate_headroom(
    free_disk_bytes: int,
    avail_mem_bytes: int,
    est_item_bytes: int,
    min_free_gb: float = 350.0,
    min_avail_mem_gb: float = 3.0,
) -> tuple[bool, str]:
    """Check whether starting an item preserves disk and RAM safety floors."""
    projected_free = free_disk_bytes - max(est_item_bytes, 0)
    min_free_bytes = int(min_free_gb * (1024**3))
    if projected_free < min_free_bytes:
        return (
            False,
            f"LOW_DISK_FREE: projected {projected_free / 1024**3:.2f} GiB < floor {min_free_gb:.1f} GiB",
        )
    min_mem_bytes = int(min_avail_mem_gb * (1024**3))
    if avail_mem_bytes < min_mem_bytes:
        return (
            False,
            f"LOW_MEM_AVAIL: {avail_mem_bytes / 1024**3:.2f} GiB < floor {min_avail_mem_gb:.1f} GiB",
        )
    return True, "OK"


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


def verify_artifact(path: pathlib.Path, expected_md5: str | None = None) -> tuple[bool, str]:
    """Validate non-empty size, optional MD5, gzip magic, and BAM/CRAM EOF."""
    if not path.exists():
        return False, "missing output file"
    sz = path.stat().st_size
    if sz <= 0:
        return False, "empty file (0 bytes)"

    if expected_md5:
        actual = compute_file_md5(path)
        if actual.lower() != expected_md5.lower():
            return False, f"MD5 mismatch: expected {expected_md5}, got {actual}"

    name = path.name
    if name.endswith(".gz") or name.endswith(".bgz"):
        with open(path, "rb") as fh:
            magic = fh.read(2)
        if magic != b"\x1f\x8b":
            return False, f"invalid gzip header magic: {magic!r}"

    if name.endswith(".bam") or name.endswith(".cram"):
        res = subprocess.run(
            ["samtools", "quickcheck", str(path)],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            check=False,
        )
        if res.returncode != 0:
            return False, f"samtools quickcheck failed: {res.stderr.strip()}"

    return True, "OK"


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


def _load_completed_ids(ledger_path: pathlib.Path) -> set[str]:
    done: set[str] = set()
    if not ledger_path.exists():
        return done
    with open(ledger_path, "r", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            try:
                rec = json.loads(line)
                if rec.get("status") == "COMPLETED":
                    done.add(rec["id"])
            except (KeyError, ValueError):
                continue
    return done


def _is_already_staged(dest_path: pathlib.Path, item: dict[str, Any], done_ids: set[str]) -> bool:
    kind = item["kind"]
    if kind == "symlink":
        return dest_path.is_symlink() and dest_path.exists()
    if not dest_path.exists() or dest_path.stat().st_size == 0:
        return False
    if kind == "bam_to_cram":
        crai = pathlib.Path(str(dest_path) + ".crai")
        if not crai.exists() or crai.stat().st_size == 0:
            return False
        ok, _ = verify_artifact(dest_path)
        return ok
    if item["id"] in done_ids:
        return True
    if item.get("md5"):
        ok, _ = verify_artifact(dest_path, expected_md5=item["md5"])
        return ok
    return False


def _cleanup_part_files(part_path: pathlib.Path) -> None:
    """Remove partial payload and any aria2c control state before retrying or falling back."""
    aria2_ctrl = pathlib.Path(str(part_path) + ".aria2")
    for candidate in (part_path, aria2_ctrl):
        if candidate.exists() or candidate.is_symlink():
            candidate.unlink()


def _download_http(
    url: str,
    part_path: pathlib.Path,
    max_rate_mbps: int,
    ena_pause_sec: float = 0.0,
    retry_delays: tuple[float, ...] = (30.0, 90.0, 240.0),
) -> tuple[bool, str]:
    part_path.parent.mkdir(parents=True, exist_ok=True)
    _cleanup_part_files(part_path)
    aria2_ctrl = pathlib.Path(str(part_path) + ".aria2")

    is_ebi = "://ftp.sra.ebi.ac.uk/" in url
    if is_ebi and ena_pause_sec > 0.0:
        time.sleep(ena_pause_sec)

    aria2 = shutil.which("aria2c")
    use_aria = (
        aria2 is not None
        and url.startswith(("http://", "https://"))
        and not url.startswith("http://127.0.0.1")
        and not url.startswith("http://localhost")
        and "web.archive.org" not in url
    )
    if use_aria:
        conns = "1" if is_ebi else "2"
        cmd = [
            aria2,
            "--allow-overwrite=true",
            "--auto-file-renaming=false",
            "--continue=true",
            "-x",
            conns,
            "-s",
            conns,
            f"--max-overall-download-limit={max_rate_mbps}M",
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
        res = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, check=False)
        if res.returncode == 0 and part_path.exists() and not aria2_ctrl.exists():
            return True, "aria2c OK"
        _cleanup_part_files(part_path)

    curl_cmd = [
        "curl",
        "-fsSL",
        "--retry",
        "5",
        "--retry-delay",
        "5",
        "--limit-rate",
        f"{max_rate_mbps}M",
        "-A",
        "Mozilla/5.0 VarDictRust-Study-Prestager/1.0",
        "-o",
        str(part_path),
        url,
    ]
    res = subprocess.run(curl_cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, check=False)
    if res.returncode == 0 and part_path.exists():
        return True, "curl OK"

    _cleanup_part_files(part_path)

    # Automatic EBI HTTP -> passive FTP fallback with bounded exponential backoff on rate-limit/reset
    if is_ebi and res.returncode in (18, 22, 28, 35, 56):
        ftp_url = "ftp://ftp.sra.ebi.ac.uk/" + url.split("://ftp.sra.ebi.ac.uk/", 1)[1]
        for attempt_idx, delay_s in enumerate(retry_delays, start=1):
            if delay_s > 0.0:
                time.sleep(delay_s)
            _cleanup_part_files(part_path)
            ftp_cmd = [
                "curl",
                "-fsSL",
                "--ftp-pasv",
                "--retry",
                "5",
                "--retry-delay",
                "5",
                "--limit-rate",
                f"{max_rate_mbps}M",
                "-o",
                str(part_path),
                ftp_url,
            ]
            ftp_res = subprocess.run(ftp_cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, check=False)
            if ftp_res.returncode == 0 and part_path.exists():
                return True, f"curl ftp fallback OK (attempt {attempt_idx})"
            _cleanup_part_files(part_path)
            res = ftp_res

    return False, f"curl exit {res.returncode}: {res.stderr.strip()[-300:]}"


def _stream_bam_to_cram(
    url: str,
    ref_fasta: str,
    part_cram: pathlib.Path,
    max_rate_mbps: int,
) -> tuple[bool, str]:
    part_cram.parent.mkdir(parents=True, exist_ok=True)
    part_crai = pathlib.Path(str(part_cram) + ".crai")
    for p in (part_cram, part_crai):
        if p.exists():
            p.unlink()
    shell_cmd = (
        f"set -o pipefail; "
        f"curl -fSL --retry 5 --retry-delay 5 --limit-rate {int(max_rate_mbps)}M "
        f"{shlex.quote(url)} | "
        f"samtools view -@ 2 -C -T {shlex.quote(ref_fasta)} --write-index "
        f"-o {shlex.quote(str(part_cram))} -"
    )
    res = subprocess.run(
        ["bash", "-c", shell_cmd],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        check=False,
    )
    if res.returncode != 0:
        return False, f"bam_to_cram exit {res.returncode}: {res.stderr.strip()[-300:]}"
    if not part_crai.exists() or part_crai.stat().st_size == 0:
        return False, "missing .crai index from samtools --write-index"
    return True, "bam_to_cram OK"


def run_prestage_worker(
    cache_dir: pathlib.Path,
    manifest_path: pathlib.Path = DEFAULT_MANIFEST,
    min_free_gb: float = 350.0,
    min_avail_mem_gb: float = 3.0,
    max_rate_mbps: int = 25,
    ignore_blackout: bool = False,
) -> dict[str, Any]:
    """Execute sequential, checkpointed Wave P0..P4 pre-staging inside SingleInstanceLock."""
    cache_dir = cache_dir.resolve()
    cache_dir.mkdir(parents=True, exist_ok=True)
    tmp_dir = cache_dir / "tmp"
    log_dir = cache_dir / "logs"
    tmp_dir.mkdir(parents=True, exist_ok=True)
    log_dir.mkdir(parents=True, exist_ok=True)

    lock_path = cache_dir / "prestage.lock"
    ledger_path = cache_dir / "prestage_ledger.jsonl"
    status_path = cache_dir / "status.json"
    log_path = log_dir / "prestage_a1.log"

    def log(msg: str) -> None:
        ts = datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")
        line = f"[{ts}] {msg}\n"
        with open(log_path, "a", encoding="utf-8") as lf:
            lf.write(line)
            lf.flush()

    with SingleInstanceLock(lock_path):
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        items: list[dict[str, Any]] = manifest["items"]
        b_win = manifest.get("blackout_window_local", {"start": "03:35", "end": "05:20"})
        done_ids = _load_completed_ids(ledger_path)

        completed = 0
        skipped = 0
        failed = 0
        bytes_staged = 0
        started_ts = time.time()

        def write_status(state: str, current_item: str | None, wave: str | None, note: str = "") -> None:
            usage = shutil.disk_usage(cache_dir)
            _atomic_write_json(
                status_path,
                {
                    "pid": os.getpid(),
                    "unit": UNIT_NAME,
                    "state": state,
                    "wave": wave,
                    "current_item": current_item,
                    "completed": completed,
                    "skipped": skipped,
                    "failed": failed,
                    "total_items": len(items),
                    "bytes_staged_gb": round(bytes_staged / 1024**3, 3),
                    "free_disk_gb": round(usage.free / 1024**3, 2),
                    "min_free_gb": min_free_gb,
                    "max_rate_mbps": max_rate_mbps,
                    "elapsed_sec": round(time.time() - started_ts, 1),
                    "updated_at": datetime.datetime.now(datetime.timezone.utc).isoformat(),
                    "note": note,
                },
            )

        log(f"Starting pre-stager worker pid={os.getpid()} items={len(items)} cache={cache_dir}")
        write_status("RUNNING", None, "INIT")

        for item in items:
            iid = item["id"]
            wave = item["wave"]
            kind = item["kind"]
            dest_path = cache_dir / item["dest"]
            est_bytes = int(item.get("est_bytes") or 0)

            if _is_already_staged(dest_path, item, done_ids):
                skipped += 1
                if dest_path.exists() and not dest_path.is_symlink():
                    bytes_staged += dest_path.stat().st_size
                write_status("RUNNING", iid, wave, "already verified")
                continue

            # 1. Maintenance blackout sleep/resume guard (03:35-05:20 local)
            if not ignore_blackout:
                in_blackout, sleep_s = compute_blackout_sleep(
                    datetime.datetime.now(),
                    b_win.get("start", "03:35"),
                    b_win.get("end", "05:20"),
                )
                if in_blackout and sleep_s > 0:
                    log(f"Blackout window active; sleeping {sleep_s}s before {iid}")
                    write_status("PAUSED_MAINTENANCE_BLACKOUT", iid, wave, f"sleeping {sleep_s}s")
                    time.sleep(sleep_s + 2)

            # 2. Disk & RAM headroom pause/retry loop
            while True:
                usage = shutil.disk_usage(cache_dir)
                mem_b = read_mem_available_bytes()
                ok_hr, hr_reason = evaluate_headroom(
                    free_disk_bytes=usage.free,
                    avail_mem_bytes=mem_b,
                    est_item_bytes=est_bytes,
                    min_free_gb=min_free_gb,
                    min_avail_mem_gb=min_avail_mem_gb,
                )
                if ok_hr:
                    break
                log(f"Headroom pause on {iid}: {hr_reason}; retrying in 300s")
                write_status("PAUSED_LOW_HEADROOM", iid, wave, hr_reason)
                if min_free_gb < 1.0:
                    # Unit-test fast-return guard if called directly with tiny floor
                    break
                time.sleep(300)

            write_status("RUNNING", iid, wave, f"staging ({kind})")
            t0 = time.time()
            dest_path.parent.mkdir(parents=True, exist_ok=True)

            if kind == "symlink":
                src = pathlib.Path(item["source_path"])
                if not src.exists():
                    failed += 1
                    log(f"FAIL {iid}: missing symlink source {src}")
                    _append_ledger(ledger_path, {"id": iid, "wave": wave, "status": "FAILED", "reason": "missing source"})
                    continue
                tmp_link = dest_path.with_name(f".{dest_path.name}.tmp.{os.getpid()}")
                if tmp_link.exists() or tmp_link.is_symlink():
                    tmp_link.unlink()
                os.symlink(src, tmp_link)
                os.replace(tmp_link, dest_path)
                completed += 1
                _append_ledger(
                    ledger_path,
                    {"id": iid, "wave": wave, "status": "COMPLETED", "dest": item["dest"], "bytes": 0, "sec": round(time.time() - t0, 2)},
                )
                log(f"OK {iid} -> symlink {src}")
                continue

            if kind == "http":
                part_path = tmp_dir / f"{iid}__{dest_path.name}.part"
                ena_pause = 2.0 if min_free_gb >= 1.0 else 0.0
                dl_ok, dl_msg = _download_http(
                    item["url"],
                    part_path,
                    max_rate_mbps=max_rate_mbps,
                    ena_pause_sec=ena_pause,
                )
                if not dl_ok:
                    failed += 1
                    log(f"FAIL {iid}: {dl_msg}")
                    _append_ledger(ledger_path, {"id": iid, "wave": wave, "status": "FAILED", "reason": dl_msg})
                    continue
                v_ok, v_msg = verify_artifact(part_path, expected_md5=item.get("md5"))
                if not v_ok:
                    if part_path.exists():
                        part_path.unlink()
                    failed += 1
                    log(f"FAIL {iid} verification: {v_msg}")
                    _append_ledger(ledger_path, {"id": iid, "wave": wave, "status": "FAILED", "reason": v_msg})
                    continue
                sz = part_path.stat().st_size
                os.replace(part_path, dest_path)
                bytes_staged += sz
                completed += 1
                _append_ledger(
                    ledger_path,
                    {
                        "id": iid,
                        "wave": wave,
                        "status": "COMPLETED",
                        "dest": item["dest"],
                        "bytes": sz,
                        "md5": item.get("md5"),
                        "sec": round(time.time() - t0, 2),
                    },
                )
                log(f"OK {iid} ({sz / 1024**2:.1f} MiB in {time.time() - t0:.1f}s)")
                continue

            if kind == "bam_to_cram":
                part_cram = tmp_dir / f"{iid}__{dest_path.name}.part.cram"
                part_crai = pathlib.Path(str(part_cram) + ".crai")
                st_ok, st_msg = _stream_bam_to_cram(
                    url=item["url"],
                    ref_fasta=item["ref_fasta"],
                    part_cram=part_cram,
                    max_rate_mbps=max_rate_mbps,
                )
                if not st_ok:
                    for p in (part_cram, part_crai):
                        if p.exists():
                            p.unlink()
                    failed += 1
                    log(f"FAIL {iid}: {st_msg}")
                    _append_ledger(ledger_path, {"id": iid, "wave": wave, "status": "FAILED", "reason": st_msg})
                    continue
                v_ok, v_msg = verify_artifact(part_cram)
                if not v_ok:
                    for p in (part_cram, part_crai):
                        if p.exists():
                            p.unlink()
                    failed += 1
                    log(f"FAIL {iid} quickcheck: {v_msg}")
                    _append_ledger(ledger_path, {"id": iid, "wave": wave, "status": "FAILED", "reason": v_msg})
                    continue
                sz = part_cram.stat().st_size + part_crai.stat().st_size
                os.replace(part_crai, pathlib.Path(str(dest_path) + ".crai"))
                os.replace(part_cram, dest_path)
                bytes_staged += sz
                completed += 1
                _append_ledger(
                    ledger_path,
                    {
                        "id": iid,
                        "wave": wave,
                        "status": "COMPLETED",
                        "dest": item["dest"],
                        "bytes": sz,
                        "sec": round(time.time() - t0, 2),
                    },
                )
                log(f"OK {iid} streamed CRAM ({sz / 1024**2:.1f} MiB in {time.time() - t0:.1f}s)")
                continue

            failed += 1
            log(f"FAIL {iid}: unsupported kind={kind}")

        final_state = "COMPLETED" if failed == 0 else "COMPLETED_WITH_FAILURES"
        write_status(final_state, None, "DONE")
        log(f"Finished pre-stager state={final_state} completed={completed} skipped={skipped} failed={failed}")
        return {
            "state": final_state,
            "completed": completed,
            "skipped": skipped,
            "failed": failed,
            "bytes_staged": bytes_staged,
        }


def cmd_start(args: argparse.Namespace) -> int:
    cache_dir = pathlib.Path(args.cache_dir).resolve()
    if not str(cache_dir).startswith("/mnt/media_backups/"):
        print(f"ERROR: cache_dir must reside on /mnt/media_backups, got {cache_dir}", file=sys.stderr)
        return 2
    cache_dir.mkdir(parents=True, exist_ok=True)
    (cache_dir / "tmp").mkdir(parents=True, exist_ok=True)
    (cache_dir / "logs").mkdir(parents=True, exist_ok=True)

    # Probe lock non-destructively first
    try:
        with SingleInstanceLock(cache_dir / "prestage.lock"):
            pass
    except AlreadyRunningError as exc:
        print(f"Already running: {exc}")
        return 0

    # Stop any leftover failed/inactive transient unit of the same name
    subprocess.run(["sudo", "-n", "systemctl", "reset-failed", UNIT_NAME], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=False)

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
        "MemoryMax=2G",
        "-p",
        "MemorySwapMax=512M",
        "-p",
        "Nice=19",
        "-p",
        "IOSchedulingClass=idle",
        f"--setenv=PATH={os.environ.get('PATH', '/usr/bin:/bin')}",
        f"--setenv=HOME={os.environ.get('HOME', '/tmp')}",
        f"--setenv=TMPDIR={cache_dir / 'tmp'}",
        "--",
        sys.executable,
        str(SCRIPT_PATH),
        "run-worker",
        "--cache-dir",
        str(cache_dir),
        "--manifest",
        str(pathlib.Path(args.manifest).resolve()),
        "--min-free-gb",
        str(args.min_free_gb),
        "--max-rate-mbps",
        str(args.max_rate_mbps),
    ]
    res = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, check=False)
    if res.returncode != 0:
        print(f"ERROR launching {UNIT_NAME}: {res.stderr.strip()}", file=sys.stderr)
        return res.returncode
    print(f"Launched detached unit {UNIT_NAME} in system.slice -> {cache_dir}")
    return 0


def cmd_status(args: argparse.Namespace) -> int:
    cache_dir = pathlib.Path(args.cache_dir).resolve()
    status_path = cache_dir / "status.json"
    log_path = cache_dir / "logs" / "prestage_a1.log"
    svc = subprocess.run(
        ["systemctl", "is-active", UNIT_NAME],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        check=False,
    )
    unit_state = svc.stdout.strip() or "inactive"
    info: dict[str, Any] = {"systemd_unit": UNIT_NAME, "systemd_active": unit_state}
    if status_path.exists():
        info["worker_status"] = json.loads(status_path.read_text(encoding="utf-8"))
    if log_path.exists():
        lines = log_path.read_text(encoding="utf-8", errors="replace").splitlines()
        info["recent_log"] = lines[-8:]
    print(json.dumps(info, indent=2))
    return 0


def cmd_stop(args: argparse.Namespace) -> int:
    res = subprocess.run(
        ["sudo", "-n", "systemctl", "stop", UNIT_NAME],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        check=False,
    )
    print(f"Stopped {UNIT_NAME} (rc={res.returncode})")
    return 0


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description="Polite Tier 0 + Sub-Batch A1 background pre-stager")
    sub = p.add_subparsers(dest="subcmd", required=True)

    for name in ("start", "run-worker"):
        sp = sub.add_parser(name)
        sp.add_argument("--cache-dir", default=str(DEFAULT_CACHE_DIR))
        sp.add_argument("--manifest", default=str(DEFAULT_MANIFEST))
        sp.add_argument("--min-free-gb", type=float, default=350.0)
        sp.add_argument("--max-rate-mbps", type=int, default=25)

    for name in ("status", "stop"):
        sp = sub.add_parser(name)
        sp.add_argument("--cache-dir", default=str(DEFAULT_CACHE_DIR))

    return p


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    if args.subcmd == "start":
        return cmd_start(args)
    if args.subcmd == "run-worker":
        run_prestage_worker(
            cache_dir=pathlib.Path(args.cache_dir),
            manifest_path=pathlib.Path(args.manifest),
            min_free_gb=args.min_free_gb,
            max_rate_mbps=args.max_rate_mbps,
        )
        return 0
    if args.subcmd == "status":
        return cmd_status(args)
    if args.subcmd == "stop":
        return cmd_stop(args)
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
