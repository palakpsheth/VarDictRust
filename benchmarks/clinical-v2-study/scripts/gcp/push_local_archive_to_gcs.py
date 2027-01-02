#!/usr/bin/env python3
"""
QoS-Aware Local NVMe -> GCS Staging Uploader with Safe MD5-Verified Reclaim:
  $LOCAL_ARCHIVE_DIR/prestage/pods/
    -> gcs_stage:vardictrust-study-stage-us-west1/prestage/pods/

- Prioritizes P5/ (.crai first, then smallest CRAMs) so GCP Wave 1B gets 500+ MB/s
  same-region reads, then remaining pods' .crai, then remaining pod CRAMs smallest-first.
- Uploads 1 file at a time (`rclone copyto`) so each CRAM verifies and becomes reclaim-eligible
  immediately instead of blocking on Google Drive's 750 GB/24h cap.
- Enforces 2.0 TiB GCS staged ceiling (`PAUSED_GCS_BUDGET_CAP` until vt-gdrive-relay prunes).
- Live in-flight QoS rate actuation via `PalakPlexQoSGovernor` + `rclone rc core/bwlimit`
  on 127.0.0.1:5573 (distinct from Drive pusher's 5572).
- Safe local reclaim (Option 1 Drive-verified + Option 2 GCS-verified):
    * Strictly refuses to delete ANY file while `verify_pairs_fingerprint.py` is running.
    * Strictly restricted to non-symlink files inside `prestage/pods/` (NEVER `a1_cram/`).
    * Re-verifies exact remote size + MD5 live via `rclone lsf --hash md5` before unlinking.
    * Checks zero open file descriptors (`fuser` / `/proc/*/fd`) before unlinking.
    * NEVER deletes a `.cram.crai` while its paired `.cram` still exists locally.
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import os
import shutil
import subprocess
import sys
import time
import urllib.request
from pathlib import Path

def _load_qos_module():
    mod_path = Path(__file__).resolve().parent / "palak_plex_qos.py"
    spec = importlib.util.spec_from_file_location("palak_plex_qos", mod_path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Could not load QoS module from {mod_path}")
    mod = importlib.util.module_from_spec(spec)
    sys.modules["palak_plex_qos"] = mod
    spec.loader.exec_module(mod)
    return mod

_qos_mod = _load_qos_module()
PalakPlexQoSGovernor = _qos_mod.PalakPlexQoSGovernor
QoSDecision = _qos_mod.QoSDecision
UL_UNLIMITED_KIB = _qos_mod.UL_UNLIMITED_KIB

CACHE_DIR = Path("/mnt/media_backups/vardictrust-clinical-v2-study-cache")
RCLONE_BIN = str(CACHE_DIR / "conda-cli" / "bin" / "rclone")
RCLONE_CFG = str(CACHE_DIR / "xdg_config" / "rclone" / "rclone.conf")

ARCHIVE_ROOT = Path(os.environ.get("LOCAL_ARCHIVE_DIR", str(Path.home() / "vardictrust-cram-archive")))
PODS_LOCAL_ROOT = ARCHIVE_ROOT / "prestage" / "pods"
LOCAL_VERIFIED = ARCHIVE_ROOT / "local_archive_verified.jsonl"
GDRIVE_VERIFIED = ARCHIVE_ROOT / "gdrive_push_verified.jsonl"
GCS_VERIFIED = ARCHIVE_ROOT / "gcs_push_verified.jsonl"
TIER3_A1_QUEUE = ARCHIVE_ROOT / "tier3_a1_cram_gcs_queue.jsonl"
GCS_A1_VERIFIED = ARCHIVE_ROOT / "gcs_a1_cram_verified.jsonl"
RECLAIM_RECEIPTS = ARCHIVE_ROOT / "local_reclaim_receipts.jsonl"

GCS_BUCKET_REMOTE = "gcs_stage:vardictrust-study-stage-us-west1"
REMOTE_GCS_ROOT = f"{GCS_BUCKET_REMOTE}/prestage/pods"
REMOTE_GDRIVE_ROOT = "vardictrust_gdrive:clinical-v2-study/prestage/pods"

STATUS_PATH = CACHE_DIR / "logs" / "cram_gcs_push_status.json"
RCLONE_LOG_PATH = CACHE_DIR / "logs" / "cram_gcs_rclone.log"

RC_ADDR = "127.0.0.1:5573"
QOS_POLL_SEC = 5.0
GCS_STAGED_BUDGET_BYTES = int(2.0 * 1024**4)
GCS_BUDGET_CHECK_MIN_BYTES = 100 * 1000 * 1000
GCS_BUDGET_SLEEP_SEC = 1800.0
RCLONE_IO_TIMEOUT_SEC = 120.0
STALL_TIMEOUT_MIN_SEC = 7200.0
STALL_TIMEOUT_MAX_SEC = 10800.0
STATUS_REFRESH_SEC = 30.0
STALL_BACKOFF_SEC = 15.0
TERM_GRACE_SEC = 10.0


def log(msg: str) -> None:
    ts_utc = time.strftime("%Y-%m-%d %H:%M:%SZ", time.gmtime())
    print(f"[{ts_utc}] {msg}", flush=True)


def write_status(payload: dict) -> None:
    STATUS_PATH.parent.mkdir(parents=True, exist_ok=True)
    tmp = STATUS_PATH.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    os.replace(tmp, STATUS_PATH)


def append_jsonl(path: Path, rec: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "a", encoding="utf-8") as fh:
        fh.write(json.dumps(rec, sort_keys=True) + "\n")
        fh.flush()


def load_jsonl_by_rel(path: Path, key: str = "rel_path") -> dict[str, dict]:
    out: dict[str, dict] = {}
    if not path.is_file():
        return out
    for line in path.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        try:
            rec = json.loads(line)
            rel = rec.get(key)
            if rel:
                out[str(rel)] = rec
        except Exception:
            continue
    return out


def md5_file(path: Path) -> str:
    h = hashlib.md5()
    with open(path, "rb") as fh:
        while True:
            buf = fh.read(8 * 1024 * 1024)
            if not buf:
                break
            h.update(buf)
    return h.hexdigest()


def build_a1_upload_queue(a1_done: dict[str, dict]) -> list[dict]:
    """Load non-reclaimable Tier-3 a1_cram queue (Priority -1 ahead of P5/ pods)."""
    if not TIER3_A1_QUEUE.is_file():
        return []
    out: list[dict] = []
    for line in TIER3_A1_QUEUE.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        try:
            rec = json.loads(line)
        except Exception:
            continue
        gcs_rel = str(rec.get("gcs_rel") or "")
        if not gcs_rel or gcs_rel in a1_done:
            continue
        local_p = Path(str(rec.get("local_path") or ""))
        exp_sz = int(rec.get("bytes", -1))
        if not local_p.is_file() or local_p.stat().st_size != exp_sz:
            continue
        out.append({
            **rec,
            "is_tier3_a1": True,
            "reclaim_allowed": False,
            "rel_path": gcs_rel,
            "remote_root": GCS_BUCKET_REMOTE,
            "verified_ledger": str(GCS_A1_VERIFIED),
        })
    out.sort(key=lambda r: (
        0 if str(r.get("kind")) in ("crai", "stats") else 1,
        0 if str(r.get("dataset_id")) == "C04-D4" else 1,
        int(r.get("bytes", 0)),
        str(r.get("gcs_rel", "")),
    ))
    return out


def bwlimit_rate_str(kib: int) -> str:
    if kib < 0:
        return "off"
    return f"{max(1, int(kib))}Ki"


def set_rclone_live_bwlimit(kib: int) -> bool:
    rate_str = bwlimit_rate_str(kib)
    try:
        req = urllib.request.Request(
            f"http://{RC_ADDR}/core/bwlimit",
            data=json.dumps({"rate": rate_str}).encode("utf-8"),
            headers={"Content-Type": "application/json"},
            method="POST",
        )
        with urllib.request.urlopen(req, timeout=5) as resp:
            return int(resp.status) == 200
    except Exception:
        return False


def get_rclone_core_stats() -> dict | None:
    try:
        req = urllib.request.Request(
            f"http://{RC_ADDR}/core/stats",
            data=b"{}",
            headers={"Content-Type": "application/json"},
            method="POST",
        )
        with urllib.request.urlopen(req, timeout=5) as resp:
            if int(resp.status) != 200:
                return None
            data = json.loads(resp.read().decode("utf-8", errors="replace"))
            return data if isinstance(data, dict) else None
    except Exception:
        return None


def compute_stall_timeout_sec(
    eff_kib: int,
    chunk_kib: int = 16384,
    rclone_io_timeout_sec: float = RCLONE_IO_TIMEOUT_SEC,
) -> float:
    safe_kib = 10240 if eff_kib < 0 else max(1, int(eff_kib))
    chunk_transfer_sec = float(max(256, int(chunk_kib))) / float(safe_kib)
    scaled = (3.0 * float(rclone_io_timeout_sec)) + (4.0 * chunk_transfer_sec) + 120.0
    return round(max(STALL_TIMEOUT_MIN_SEC, min(STALL_TIMEOUT_MAX_SEC, scaled)), 1)


def read_log_tail(path: Path, max_bytes: int = 65536) -> str:
    try:
        with open(path, "rb") as fh:
            fh.seek(0, os.SEEK_END)
            size = fh.tell()
            fh.seek(max(0, size - max_bytes))
            return fh.read().decode("utf-8", errors="replace")
    except Exception:
        return ""


def terminate_rclone(proc: subprocess.Popen) -> None:
    if proc.poll() is not None:
        return
    try:
        proc.terminate()
    except ProcessLookupError:
        return
    try:
        proc.wait(timeout=TERM_GRACE_SEC)
    except subprocess.TimeoutExpired:
        log(f"STALL_FORCE_KILL pid={proc.pid} after {TERM_GRACE_SEC:.0f}s SIGTERM grace")
        try:
            proc.kill()
        except ProcessLookupError:
            return
        try:
            proc.wait(timeout=5)
        except subprocess.TimeoutExpired:
            pass


def remote_dir_listing(remote_root: str, parent: str) -> dict[str, tuple[int, str]]:
    target = remote_root if parent in ("", ".") else f"{remote_root}/{parent}"
    last_err = ""
    for attempt in range(1, 4):
        try:
            p = subprocess.run(
                [
                    RCLONE_BIN, "lsf", "--files-only", "--hash", "md5", "--format", "shp",
                    "--config", RCLONE_CFG, target,
                ],
                capture_output=True, text=True, timeout=90,
            )
        except (subprocess.TimeoutExpired, OSError) as exc:
            last_err = str(exc)
            if attempt < 3:
                log(f"LSF_RETRY attempt={attempt}/3 target={target} err={last_err[:200]}")
                time.sleep(10 * attempt)
                continue
            raise RuntimeError(f"rclone lsf transient failure for {target}: {last_err}") from exc
        if p.returncode == 0:
            out: dict[str, tuple[int, str]] = {}
            for line in p.stdout.splitlines():
                parts = line.strip().split(";", 2)
                if len(parts) == 3:
                    try:
                        out[parts[2]] = (int(parts[0]), parts[1].strip().lower())
                    except ValueError:
                        continue
            return out
        err_txt = (p.stderr or "").strip()
        low = err_txt.lower()
        if "directory not found" in low or "object not found" in low or "doesn't exist" in low:
            return {}
        last_err = f"rc={p.returncode} {err_txt[:200]}"
        if attempt < 3:
            log(f"LSF_RETRY attempt={attempt}/3 target={target} err={last_err}")
            time.sleep(10 * attempt)
    raise RuntimeError(f"rclone lsf transient failure for {target}: {last_err}")


def remote_size_and_md5(
    remote_root: str,
    rel_path: str,
    cache: dict[tuple[str, str], dict[str, tuple[int, str]]],
) -> tuple[int, str] | None:
    parent = str(Path(rel_path).parent)
    name = Path(rel_path).name
    key = (remote_root, parent)
    if key not in cache:
        cache[key] = remote_dir_listing(remote_root, parent)
    return cache[key].get(name)


def gcs_staged_bytes() -> int:
    p = subprocess.run(
        [RCLONE_BIN, "size", "--json", "--config", RCLONE_CFG, REMOTE_GCS_ROOT],
        capture_output=True, text=True, timeout=120,
    )
    if p.returncode != 0:
        err = (p.stderr or "").strip()
        if "directory not found" in err.lower() or "doesn't exist" in err.lower():
            return 0
        raise RuntimeError(f"rclone size failed for {REMOTE_GCS_ROOT}: rc={p.returncode} {err[:200]}")
    data = json.loads(p.stdout)
    return int(data.get("bytes", 0))


def is_safe_pod_file(local_p: Path) -> bool:
    if "a1_cram" in local_p.parts:
        return False
    if local_p.is_symlink():
        return False
    try:
        resolved_root = PODS_LOCAL_ROOT.resolve()
        resolved_p = local_p.resolve(strict=False)
        return resolved_p.is_relative_to(resolved_root)
    except Exception:
        return False


def is_fingerprint_audit_running() -> bool:
    p = subprocess.run(
        ["pgrep", "-f", "verify_pairs_fingerprint.py"],
        capture_output=True, text=True, check=False,
    )
    if p.returncode != 0:
        return False
    my_pid = str(os.getpid())
    pids = [ln.strip() for ln in p.stdout.splitlines() if ln.strip() and ln.strip() != my_pid]
    return bool(pids)


def has_open_handles(path: Path) -> bool:
    fuser_bin = shutil.which("fuser")
    if fuser_bin:
        p = subprocess.run([fuser_bin, str(path)], capture_output=True, text=True, check=False)
        if p.returncode == 0:
            return True
        if p.returncode == 1:
            return False
    # Fallback: scan /proc/*/fd
    target = str(path.resolve())
    for fd_dir in Path("/proc").glob("[0-9]*/fd"):
        try:
            for fd in fd_dir.iterdir():
                try:
                    if os.readlink(fd) == target:
                        return True
                except OSError:
                    continue
        except OSError:
            continue
    return False


def priority_key(rec: dict) -> tuple[int, int, str]:
    rel = str(rec.get("rel_path", ""))
    sz = int(rec.get("bytes", 0))
    if rel.startswith("P5/") and rel.endswith(".crai"):
        return (0, sz, rel)
    if rel.startswith("P5/"):
        return (1, sz, rel)
    if rel.endswith(".crai"):
        return (2, sz, rel)
    return (3, sz, rel)


def build_upload_queue(
    local_items: dict[str, dict],
    gdrive_items: dict[str, dict],
    gcs_items: dict[str, dict],
) -> list[dict]:
    pending: list[dict] = []
    for rel, rec in local_items.items():
        if rel in gcs_items:
            continue
        is_p5_crai = rel.startswith("P5/") and rel.endswith(".crai")
        if (rel in gdrive_items) and not is_p5_crai:
            continue
        local_p = Path(str(rec.get("local_path", "")))
        exp_sz = int(rec.get("bytes", 0))
        if not is_safe_pod_file(local_p):
            continue
        if not local_p.is_file() or local_p.stat().st_size != exp_sz:
            continue
        pending.append(rec)
    pending.sort(key=priority_key)
    return pending


def find_reclaim_candidates(
    local_items: dict[str, dict],
    gdrive_items: dict[str, dict],
    gcs_items: dict[str, dict],
) -> list[dict]:
    cands: list[dict] = []
    for rel in sorted(local_items):
        if rel.endswith(".crai") or not rel.endswith(".cram"):
            continue
        if rel not in gdrive_items and rel not in gcs_items:
            continue
        rec = local_items[rel]
        local_p = Path(str(rec.get("local_path", "")))
        if not is_safe_pod_file(local_p):
            continue
        if not local_p.is_file():
            continue
        if local_p.stat().st_size != int(rec.get("bytes", -1)):
            continue
        cands.append(rec)
    return cands


def _live_verify_remote_source(
    rel: str,
    exp_sz: int,
    exp_md5: str,
    gdrive_items: dict[str, dict],
    gcs_items: dict[str, dict],
    dir_cache: dict[tuple[str, str], dict[str, tuple[int, str]]],
) -> str | None:
    """Return 'gdrive' or 'gcs' if live size+MD5 matches, else None."""
    checks: list[tuple[str, str]] = []
    if rel in gdrive_items:
        checks.append(("gdrive", REMOTE_GDRIVE_ROOT))
    if rel in gcs_items:
        checks.append(("gcs", REMOTE_GCS_ROOT))
    for src_label, remote_root in checks:
        try:
            rem = remote_size_and_md5(remote_root, rel, dir_cache)
        except Exception as exc:
            log(f"RECLAIM_VERIFY_ERR src={src_label} rel={rel}: {exc}")
            continue
        if rem is not None and rem[0] == exp_sz and rem[1] == exp_md5:
            return src_label
    return None


def _nvme_free_gb() -> float:
    return round(shutil.disk_usage(ARCHIVE_ROOT).free / (1024**3), 2)


def maybe_reclaim_verified_local_crams(
    local_items: dict[str, dict],
    gdrive_items: dict[str, dict],
    gcs_items: dict[str, dict],
) -> tuple[int, float, int, float, str]:
    """
    Returns (reclaimed_count, reclaimed_gb, deferred_count, deferred_gb, deferred_reason).
    """
    cands = find_reclaim_candidates(local_items, gdrive_items, gcs_items)
    if not cands:
        return 0, 0.0, 0, 0.0, ""

    cand_bytes = sum(int(r.get("bytes", 0)) for r in cands)
    if is_fingerprint_audit_running():
        gb = round(cand_bytes / 1e9, 2)
        log(f"DEFER_RECLAIM_FINGERPRINT_ACTIVE eligible_crams={len(cands)} total={gb:.2f} GB")
        return 0, 0.0, len(cands), gb, "verify_pairs_fingerprint.py active"

    dir_cache: dict[tuple[str, str], dict[str, tuple[int, str]]] = {}
    reclaimed_count = 0
    reclaimed_bytes = 0
    deferred_count = 0
    deferred_bytes = 0
    reasons: set[str] = set()

    for rec in cands:
        rel = str(rec["rel_path"])
        exp_sz = int(rec["bytes"])
        exp_md5 = str(rec["md5"]).lower()
        local_p = Path(str(rec["local_path"]))
        if not is_safe_pod_file(local_p) or not local_p.is_file():
            continue
        if local_p.stat().st_size != exp_sz:
            deferred_count += 1
            deferred_bytes += exp_sz
            reasons.add("size_mismatch")
            continue
        verified_src = _live_verify_remote_source(rel, exp_sz, exp_md5, gdrive_items, gcs_items, dir_cache)
        if verified_src is None:
            log(f"RECLAIM_SKIP_REMOTE_UNVERIFIED {rel}")
            deferred_count += 1
            deferred_bytes += exp_sz
            reasons.add("remote_unverified")
            continue
        if has_open_handles(local_p):
            log(f"RECLAIM_SKIP_OPEN_HANDLE {rel}")
            deferred_count += 1
            deferred_bytes += exp_sz
            reasons.add("open_handle")
            continue

        # Safe unlink of verified .cram
        local_p.unlink()
        free_gb = _nvme_free_gb()
        reclaimed_count += 1
        reclaimed_bytes += exp_sz
        append_jsonl(RECLAIM_RECEIPTS, {
            "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "rel_path": rel,
            "local_path": str(local_p),
            "bytes": exp_sz,
            "md5": exp_md5,
            "verified_remote": verified_src,
            "nvme_free_gb_after": free_gb,
        })
        log(
            f"RECLAIMED_LOCAL_CRAM {rel} ({exp_sz/1e9:.2f} GB, verified={verified_src}, "
            f"nvme_free={free_gb:.1f} GiB)"
        )

        # Companion .crai: ONLY now that paired .cram is gone!
        crai_rel = f"{rel}.crai"
        crai_p = Path(f"{local_p}.crai")
        if (
            not local_p.exists()
            and crai_p.is_file()
            and is_safe_pod_file(crai_p)
            and crai_rel in local_items
        ):
            crai_rec = local_items[crai_rel]
            crai_sz = int(crai_rec.get("bytes", -1))
            crai_md5 = str(crai_rec.get("md5", "")).lower()
            if crai_p.stat().st_size == crai_sz and len(crai_md5) == 32:
                crai_src = _live_verify_remote_source(
                    crai_rel, crai_sz, crai_md5, gdrive_items, gcs_items, dir_cache
                )
                if crai_src is not None and not has_open_handles(crai_p):
                    crai_p.unlink()
                    free_gb_crai = _nvme_free_gb()
                    reclaimed_count += 1
                    reclaimed_bytes += crai_sz
                    append_jsonl(RECLAIM_RECEIPTS, {
                        "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
                        "rel_path": crai_rel,
                        "local_path": str(crai_p),
                        "bytes": crai_sz,
                        "md5": crai_md5,
                        "verified_remote": crai_src,
                        "nvme_free_gb_after": free_gb_crai,
                    })
                    log(f"RECLAIMED_LOCAL_CRAI {crai_rel} ({crai_sz} B, verified={crai_src})")

    return (
        reclaimed_count,
        round(reclaimed_bytes / 1e9, 3),
        deferred_count,
        round(deferred_bytes / 1e9, 3),
        ",".join(sorted(reasons)),
    )


def run_dry_run() -> int:
    local_items = load_jsonl_by_rel(LOCAL_VERIFIED)
    gdrive_items = load_jsonl_by_rel(GDRIVE_VERIFIED)
    gcs_items = load_jsonl_by_rel(GCS_VERIFIED)
    a1_done = load_jsonl_by_rel(GCS_A1_VERIFIED, key="gcs_rel")
    a1_queue = build_a1_upload_queue(a1_done)
    pod_queue = build_upload_queue(local_items, gdrive_items, gcs_items)
    queue = a1_queue + pod_queue
    reclaim = find_reclaim_candidates(local_items, gdrive_items, gcs_items)
    fp_active = is_fingerprint_audit_running()
    staged_b = gcs_staged_bytes()
    print(f"GCS_LIVE_OK staged={staged_b/1e9:.2f} GB / budget={GCS_STAGED_BUDGET_BYTES/1024**4:.2f} TiB")
    print(f"FINGERPRINT_ACTIVE={fp_active}")
    print(f"UPLOAD_QUEUE total={len(queue)} ({sum(int(r['bytes']) for r in queue)/1e9:.2f} GB) [tier3_a1={len(a1_queue)} pods={len(pod_queue)}]")
    for r in a1_queue[:10]:
        print(f"  UP  -1 {int(r['bytes'])/1e9:7.2f} GB  {r['gcs_rel']} (reclaim=False)")
    if len(a1_queue) > 10:
        print(f"  ... ({len(a1_queue)-10} more tier3_a1)")
    for r in pod_queue[:10]:
        print(f"  UP   {priority_key(r)[0]} {int(r['bytes'])/1e9:7.2f} GB  {r['rel_path']}")
    if len(pod_queue) > 10:
        print(f"  ... ({len(pod_queue)-10} more pods)")
    print(f"RECLAIM_CANDIDATES count={len(reclaim)} total={sum(int(r['bytes']) for r in reclaim)/1e9:.2f} GB (non-crai .cram only)")
    for r in reclaim:
        print(f"  FREE {int(r['bytes'])/1e9:7.2f} GB  {r['rel_path']}")
    # Explicit safety assertion: NEVER allow a1_cram into reclaim candidates
    assert not any("a1_cram" in str(r.get("local_path", "")) for r in reclaim)
    return 0


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dry-run", action="store_true", help="Print queue, reclaim candidates, and check GCS connectivity without transferring or deleting.")
    args = ap.parse_args()
    if args.dry_run:
        return run_dry_run()

    gov = PalakPlexQoSGovernor(ARCHIVE_ROOT)
    init_dec = gov.evaluate()
    log(
        f"START QoS-aware local NVMe -> GCS uploader "
        f"(dest={REMOTE_GCS_ROOT}, budget={GCS_STAGED_BUDGET_BYTES/1024**4:.2f} TiB, "
        f"init_ul={bwlimit_rate_str(init_dec.upload_kib)} reason={init_dec.reason}, rc={RC_ADDR})"
    )

    while True:
        local_items = load_jsonl_by_rel(LOCAL_VERIFIED)
        gdrive_items = load_jsonl_by_rel(GDRIVE_VERIFIED)
        gcs_items = load_jsonl_by_rel(GCS_VERIFIED)
        a1_done = load_jsonl_by_rel(GCS_A1_VERIFIED, key="gcs_rel")

        # Always evaluate safe local reclaim at loop start (Option 1 + prior Option 2; NEVER a1_cram).
        _, _, def_cnt, def_gb, def_reason = maybe_reclaim_verified_local_crams(
            local_items, gdrive_items, gcs_items
        )

        a1_queue = build_a1_upload_queue(a1_done)
        pod_queue = build_upload_queue(local_items, gdrive_items, gcs_items)
        queue = a1_queue + pod_queue
        done_gcs_gb = (
            sum(int(r.get("bytes", 0)) for r in gcs_items.values())
            + sum(int(r.get("bytes", 0)) for r in a1_done.values())
        ) / 1e9
        reclaim_meta = {
            "deferred_reclaim_count": def_cnt,
            "deferred_reclaim_gb": def_gb,
            "deferred_reason": def_reason,
            "nvme_free_gb": _nvme_free_gb(),
            "tier3_a1_pending_count": len(a1_queue),
            "tier3_a1_verified_count": len(a1_done),
        }

        if not queue:
            state = "WAITING_RECLAIM_DEFERRED" if def_cnt > 0 else "COMPLETE_ALL_UPLOADED"
            write_status({
                "mode": "local_nvme_to_gcs_qos",
                "state": state,
                "gcs_verified_count": len(gcs_items),
                "gcs_verified_gb": round(done_gcs_gb, 3),
                "pending_count": 0,
                **reclaim_meta,
                "updated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            })
            time.sleep(60)
            continue

        rec = queue[0]
        is_tier3_a1 = bool(rec.get("is_tier3_a1"))
        rel = str(rec["rel_path"])
        local_p = Path(str(rec["local_path"]))
        exp_sz = int(rec["bytes"])
        exp_md5 = str(rec.get("md5") or "").lower()
        active_remote_root = GCS_BUCKET_REMOTE if is_tier3_a1 else REMOTE_GCS_ROOT
        remote_target = f"{active_remote_root}/{rel}"

        # 1. Pre-check live GCS (compute local MD5 lazily for Tier-3 a1_cram)
        if is_tier3_a1 and len(exp_md5) != 32:
            exp_md5 = md5_file(local_p)
        dir_cache: dict[tuple[str, str], dict[str, tuple[int, str]]] = {}
        try:
            rem = remote_size_and_md5(active_remote_root, rel, dir_cache)
        except Exception as exc:
            log(f"PRE_VERIFY_TRANSIENT_ERR {rel} retrying in 60s: {exc}")
            time.sleep(60)
            continue

        if rem is not None and rem[0] == exp_sz and rem[1] == exp_md5:
            if is_tier3_a1:
                append_jsonl(GCS_A1_VERIFIED, {
                    "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
                    "gcs_rel": rel,
                    "dataset_id": rec.get("dataset_id", ""),
                    "local_path": str(local_p),
                    "bytes": exp_sz,
                    "md5": exp_md5,
                    "remote_target": remote_target,
                    "elapsed_sec": 0.0,
                    "avg_mb_s": 0.0,
                    "action": "skip_verified",
                    "reclaim_allowed": False,
                })
            else:
                append_jsonl(GCS_VERIFIED, {
                    "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
                    "rel_path": rel,
                    "bytes": exp_sz,
                    "md5": exp_md5,
                    "remote_target": remote_target,
                    "elapsed_sec": 0.0,
                    "avg_mb_s": 0.0,
                    "action": "skip_verified",
                })
            log(f"SKIP_ALREADY_IN_GCS {rel} ({exp_sz/1e9:.2f} GB, md5={exp_md5})")
            continue

        # 2. Enforce 2.0 TiB GCS staged cap for files > 100 MB
        if exp_sz > GCS_BUDGET_CHECK_MIN_BYTES:
            try:
                cur_staged = gcs_staged_bytes()
            except Exception as exc:
                log(f"GCS_SIZE_ERR retrying in 60s: {exc}")
                time.sleep(60)
                continue
            if cur_staged > GCS_STAGED_BUDGET_BYTES:
                msg = (
                    f"PAUSED_GCS_BUDGET_CAP: staged={cur_staged/1024**4:.3f} TiB "
                    f"> cap={GCS_STAGED_BUDGET_BYTES/1024**4:.2f} TiB (waiting for vt-gdrive-relay prune)"
                )
                log(msg)
                write_status({
                    "mode": "local_nvme_to_gcs_qos",
                    "state": "PAUSED_GCS_BUDGET_CAP",
                    "reason": msg,
                    "current_file": rel,
                    "gcs_staged_tb": round(cur_staged / 1024**4, 3),
                    "gcs_verified_count": len(gcs_items),
                    "gcs_verified_gb": round(done_gcs_gb, 3),
                    "pending_count": len(queue),
                    **reclaim_meta,
                    "updated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
                })
                time.sleep(GCS_BUDGET_SLEEP_SEC)
                continue

        # 3. Wait if DOMAIN_NVME saturated or playback pauses upload
        dec = gov.evaluate()
        while dec.pause_upload:
            log(f"QOS_WAIT_START {rel}: reason={dec.reason}")
            write_status({
                "mode": "local_nvme_to_gcs_qos",
                "state": "PAUSED_QOS",
                "current_file": rel,
                "current_size_gb": round(exp_sz / 1e9, 3),
                "qos_upload_kib": 0,
                "qos_reason": dec.reason,
                "gcs_verified_count": len(gcs_items),
                "gcs_verified_gb": round(done_gcs_gb, 3),
                "pending_count": len(queue),
                **reclaim_meta,
                "updated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            })
            time.sleep(QOS_POLL_SEC)
            dec = gov.evaluate()

        active_kib = UL_UNLIMITED_KIB if dec.upload_kib < 0 else max(1, dec.upload_kib)
        status_base = {
            "mode": "local_nvme_to_gcs_qos",
            "current_file": rel,
            "current_size_gb": round(exp_sz / 1e9, 3),
            "gcs_verified_count": len(gcs_items),
            "gcs_verified_gb": round(done_gcs_gb, 3),
            "pending_count": len(queue),
            "pending_gb": round(sum(int(r.get("bytes", 0)) for r in queue) / 1e9, 3),
            **reclaim_meta,
        }
        write_status({
            **status_base,
            "state": "RUNNING",
            "qos_upload_rate": bwlimit_rate_str(active_kib),
            "qos_upload_kib": active_kib,
            "qos_reason": dec.reason,
            "stall_timeout_sec": compute_stall_timeout_sec(active_kib),
            "uploaded_bytes": 0,
            "uploaded_pct": 0.0,
            "speed_mb_s": 0.0,
            "updated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        })

        log(
            f"UPLOAD_START {rel} ({exp_sz/1e9:.2f} GB, init_bwlimit={bwlimit_rate_str(active_kib)}, "
            f"reason={dec.reason}, queue={len(queue)})"
        )
        t0 = time.monotonic()
        RCLONE_LOG_PATH.parent.mkdir(parents=True, exist_ok=True)
        with open(RCLONE_LOG_PATH, "wb") as rclone_log_fh:
            hdr = (
                f"=== [{time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())}] "
                f"COPYTO {rel} ({exp_sz/1e9:.2f} GB) ===\n"
            )
            rclone_log_fh.write(hdr.encode("utf-8"))
            rclone_log_fh.flush()
            cmd = [
                "nice", "-n", "19", "ionice", "-c", "3",
                RCLONE_BIN, "copyto",
                "--config", RCLONE_CFG,
                "--rc",
                "--rc-addr", RC_ADDR,
                "--rc-no-auth",
                "--bwlimit", bwlimit_rate_str(active_kib),
                "--timeout", f"{int(RCLONE_IO_TIMEOUT_SEC)}s",
                "--contimeout", "30s",
                "--expect-continue-timeout", "15s",
                "--retries", "10",
                "--retries-sleep", "30s",
                "--low-level-retries", "50",
                "--log-level", "INFO",
                "--stats", "2m",
                "--stats-one-line",
                str(local_p),
                remote_target,
            ]
            proc = subprocess.Popen(cmd, stdout=rclone_log_fh, stderr=subprocess.STDOUT)

        last_bytes: int | None = None
        last_speed_mb_s = 0.0
        last_progress_ts = time.monotonic()
        last_status_ts = last_progress_ts
        min_kib_since_progress = active_kib
        was_paused = False
        stalled = False

        def _min_eff_kib(a: int, b: int) -> int:
            if a < 0 and b < 0:
                return UL_UNLIMITED_KIB
            if a < 0:
                return b
            if b < 0:
                return a
            return min(a, b)

        while proc.poll() is None:
            time.sleep(QOS_POLL_SEC)
            if proc.poll() is not None:
                break
            cur: QoSDecision = gov.evaluate()
            target_kib = 1 if cur.pause_upload else (UL_UNLIMITED_KIB if cur.upload_kib < 0 else max(1, cur.upload_kib))
            qos_shifted = False
            if target_kib != active_kib:
                if set_rclone_live_bwlimit(target_kib):
                    log(
                        f"QOS_UL_LIVE_SHIFT {rel}: "
                        f"{bwlimit_rate_str(active_kib)} -> {bwlimit_rate_str(target_kib)} ({cur.reason})"
                    )
                    active_kib = target_kib
                    qos_shifted = True

            now_mono = time.monotonic()
            if cur.pause_upload or target_kib == 1:
                was_paused = True
                last_progress_ts = now_mono
                min_kib_since_progress = active_kib
                if qos_shifted or (now_mono - last_status_ts) >= STATUS_REFRESH_SEC:
                    ub = last_bytes or 0
                    write_status({
                        **status_base,
                        "state": "THROTTLED_QOS" if cur.pause_upload else "RUNNING",
                        "qos_upload_rate": bwlimit_rate_str(active_kib),
                        "qos_upload_kib": active_kib,
                        "qos_reason": cur.reason,
                        "stall_timeout_sec": compute_stall_timeout_sec(min_kib_since_progress),
                        "uploaded_bytes": ub,
                        "uploaded_pct": round(100.0 * ub / max(1, exp_sz), 2),
                        "speed_mb_s": round(last_speed_mb_s, 3),
                        "updated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
                    })
                    last_status_ts = now_mono
                continue

            if was_paused:
                was_paused = False
                last_progress_ts = now_mono
                min_kib_since_progress = active_kib
            else:
                min_kib_since_progress = _min_eff_kib(min_kib_since_progress, _min_eff_kib(active_kib, target_kib))

            stats = get_rclone_core_stats()
            if stats is not None:
                try:
                    cur_bytes = int(stats.get("bytes", 0))
                    last_speed_mb_s = float(stats.get("speed", 0.0)) / 1e6
                except (TypeError, ValueError):
                    cur_bytes = None
                if cur_bytes is not None and cur_bytes != last_bytes:
                    last_bytes = cur_bytes
                    last_progress_ts = now_mono
                    min_kib_since_progress = active_kib

            stall_timeout_sec = compute_stall_timeout_sec(min_kib_since_progress)
            if qos_shifted or (now_mono - last_status_ts) >= STATUS_REFRESH_SEC:
                ub = last_bytes or 0
                write_status({
                    **status_base,
                    "state": "RUNNING",
                    "qos_upload_rate": bwlimit_rate_str(active_kib),
                    "qos_upload_kib": active_kib,
                    "qos_reason": cur.reason,
                    "stall_timeout_sec": stall_timeout_sec,
                    "uploaded_bytes": ub,
                    "uploaded_pct": round(100.0 * ub / max(1, exp_sz), 2),
                    "speed_mb_s": round(last_speed_mb_s, 3),
                    "updated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
                })
                last_status_ts = now_mono

            stall_age = now_mono - last_progress_ts
            if stall_age >= stall_timeout_sec:
                stalled = True
                log(
                    f"STALL_DETECTED {rel}: bytes={last_bytes} unchanged for "
                    f"{stall_age:.1f}s >= timeout={stall_timeout_sec:.1f}s; terminating pid={proc.pid}"
                )
                terminate_rclone(proc)
                break

        proc.wait()
        dt = max(0.1, time.monotonic() - t0)
        if stalled or proc.returncode != 0:
            log_tail = read_log_tail(RCLONE_LOG_PATH)
            log(f"UPLOAD_RETRY {rel} rc={proc.returncode} stalled={stalled}: {log_tail.strip()[-300:]}")
            time.sleep(STALL_BACKOFF_SEC if stalled else 60)
            continue

        # 4. Post-upload live MD5 verification on GCS
        dir_cache.clear()
        try:
            rem_post = remote_size_and_md5(active_remote_root, rel, dir_cache)
        except Exception as exc:
            log(f"POST_VERIFY_TRANSIENT_ERR {rel} retrying in 60s: {exc}")
            time.sleep(60)
            continue
        if rem_post is None or rem_post[0] != exp_sz or rem_post[1] != exp_md5:
            msg = f"VERIFY_MISMATCH {rel}: expected=({exp_sz},{exp_md5}) got={rem_post}"
            log(msg)
            write_status({
                **status_base,
                "state": "FAILED_VERIFY",
                "reason": msg,
                "updated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            })
            return 1

        avg_mb_s = (exp_sz / 1e6) / dt
        if is_tier3_a1:
            ver_rec = {
                "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
                "gcs_rel": rel,
                "dataset_id": rec.get("dataset_id", ""),
                "local_path": str(local_p),
                "bytes": exp_sz,
                "md5": exp_md5,
                "remote_target": remote_target,
                "elapsed_sec": round(dt, 1),
                "avg_mb_s": round(avg_mb_s, 3),
                "action": "uploaded_verified",
                "reclaim_allowed": False,
            }
            append_jsonl(GCS_A1_VERIFIED, ver_rec)
            a1_done[rel] = ver_rec
            log(f"VERIFIED_IN_GCS_A1 {rel} ({exp_sz/1e9:.2f} GB, md5={exp_md5}, {dt:.1f}s, {avg_mb_s:.2f} MB/s, reclaim=False)")
        else:
            ver_rec = {
                "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
                "rel_path": rel,
                "bytes": exp_sz,
                "md5": exp_md5,
                "remote_target": remote_target,
                "elapsed_sec": round(dt, 1),
                "avg_mb_s": round(avg_mb_s, 3),
                "action": "uploaded_verified",
            }
            append_jsonl(GCS_VERIFIED, ver_rec)
            gcs_items[rel] = ver_rec
            log(f"VERIFIED_IN_GCS {rel} ({exp_sz/1e9:.2f} GB, md5={exp_md5}, {dt:.1f}s, {avg_mb_s:.2f} MB/s)")
            # Immediately check safe reclaim ONLY for prestage/pods/ uploads (NEVER a1_cram)
            maybe_reclaim_verified_local_crams(local_items, gdrive_items, gcs_items)


if __name__ == "__main__":
    raise SystemExit(main())
