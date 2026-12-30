#!/usr/bin/env python3
"""
GCP Always Free e2-micro GCS (us-west1) -> Google Drive Trickle Relay & Pruner:
  gcs_stage:vardictrust-study-stage-us-west1/<gcs_rel>
    --($0 same-region GCS -> vt-gdrive-relay -> Drive API)-->
  vardictrust_gdrive:clinical-v2-study/<gcs_rel>

- Strictly uses Always Free e2-micro (`vt-gdrive-relay`, `us-west1-b`) via `gcloud compute ssh`
  with mandatory `CLOUDSDK_METRICS_ENVIRONMENT` attribution (`datacloud.antigravity`).
- Keeps `rclone.conf` and `vt_gcs_stage_sa.json` strictly inside RAM-only `~/vt_relay_ram` tmpfs (`0700`/`0600`).
- Runs each transfer detached on `vt-gdrive-relay` (`nohup` + `job.rc` sentinel) and polls.
- Scopes strictly to `prestage_markdup/`, `prestage/pods/`, and `oci_w04_p6_runs/`.
- Priority tiers:
    0: prestage_markdup/ (finished markdup'd CRAMs saved to separate Drive folder!)
    1: prestage/pods/P8/ and prestage/pods/P6/
    2: prestage/pods/P5/
    3: other prestage/pods/ (P3/, P4/, P4b/, P9/, P10/)
    4: oci_w04_p6_runs/
  Within each tier: `.crai` before `.cram`, then smallest size first.
- Enforces `680 GiB / 24h` rolling upload cap via `drive_upload_ledger.jsonl`.
- Fails closed (exit 3, `RestartPreventExitStatus=3`) on ANY Google Drive anti-bot / quota token.
- Verifies exact remote size + MD5 on Drive against GCS MD5, mirrors `prestage/pods/<rel>` receipts
  to `gdrive_push_verified.jsonl` when present in `local_archive_verified.jsonl`, and prunes each
  GCS object ONLY after Drive MD5-verification AND ONLY if not matched by `gcs_wave1b_keep_prefixes.txt`.
"""

from __future__ import annotations

import argparse
import base64
import json
import os
import subprocess
import time
from pathlib import Path

CACHE_DIR = Path("/mnt/media_backups/vardictrust-clinical-v2-study-cache")
RCLONE_BIN = str(CACHE_DIR / "conda-cli" / "bin" / "rclone")
RCLONE_CFG = CACHE_DIR / "xdg_config" / "rclone" / "rclone.conf"
GCS_SA_JSON = CACHE_DIR / "xdg_config" / "gcp" / "vt_gcs_stage_sa.json"
LEDGER_PATH = CACHE_DIR / "drive_upload_ledger.jsonl"
VERIFIED_PATH = CACHE_DIR / "logs" / "gcs_to_gdrive_verified.jsonl"
STATUS_PATH = CACHE_DIR / "logs" / "gcs_to_gdrive_status.json"
KEEP_PREFIXES_PATH = CACHE_DIR / "logs" / "gcs_wave1b_keep_prefixes.txt"

LOCAL_ARCHIVE_DIR = Path(os.environ.get("LOCAL_ARCHIVE_DIR", str(Path.home() / "vardictrust-cram-archive")))
LOCAL_ARCHIVE_VERIFIED = LOCAL_ARCHIVE_DIR / "local_archive_verified.jsonl"
LOCAL_GDRIVE_VERIFIED = LOCAL_ARCHIVE_DIR / "gdrive_push_verified.jsonl"

GCS_BUCKET = "vardictrust-study-stage-us-west1"
GCS_REMOTE = f"gcs_stage:{GCS_BUCKET}"
GDRIVE_ROOT = "vardictrust_gdrive:clinical-v2-study"
ALLOWED_PREFIXES = ("prestage_markdup/", "prestage/pods/", "prestage/a1_cram/", "oci_w04_p6_runs/")

GCLOUD_BIN = os.environ.get("GCLOUD_BIN") or shutil.which("gcloud") or "gcloud"
GCP_ACCOUNT = os.environ.get("RELAY_GCP_ACCOUNT", "")
GCP_PROJECT = os.environ.get("RELAY_GCP_PROJECT", "")
GCP_ZONE = os.environ.get("RELAY_GCP_ZONE", "us-west1-b")
GCP_INSTANCE = "vt-gdrive-relay"

MAX_DAILY_BYTES = 680 * 1024**3
POLL_SEC = 60.0
IDLE_SLEEP_SEC = 60.0
DAILY_CAP_SLEEP_SEC = 1800.0
TRANSFER_MAX_ATTEMPTS = 3

GATE_TOKENS = (
    "websearch/answer/86640",
    "automated queries",
    "userratelimitexceeded",
    "storagequotaexceeded",
    "daily limit",
    "750 gb",
)


def log(msg: str) -> None:
    ts = time.strftime("%Y-%m-%d %H:%M:%SZ", time.gmtime())
    print(f"[{ts}] {msg}", flush=True)


def gcloud_env() -> dict[str, str]:
    env = dict(os.environ)
    cur = env.get("CLOUDSDK_METRICS_ENVIRONMENT", "")
    tag = "datacloud.antigravity"
    if tag not in cur.split():
        env["CLOUDSDK_METRICS_ENVIRONMENT"] = f"{cur} {tag}".strip()
    return env


def gcloud_common() -> list[str]:
    return [
        f"--account={GCP_ACCOUNT}",
        f"--project={GCP_PROJECT}",
        f"--zone={GCP_ZONE}",
        "--quiet",
    ]


def gcloud_ssh(remote_cmd: str, timeout: int = 120) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [GCLOUD_BIN, "compute", "ssh", GCP_INSTANCE, *gcloud_common(), f"--command={remote_cmd}"],
        capture_output=True, text=True, timeout=timeout, env=gcloud_env(),
    )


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
            val = rec.get(key)
            if val:
                out[str(val)] = rec
        except Exception:
            continue
    return out


def load_keep_prefixes() -> list[str]:
    if not KEEP_PREFIXES_PATH.is_file():
        return []
    out: list[str] = []
    for raw in KEEP_PREFIXES_PATH.read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        out.append(line)
    return out


def is_keep_protected(gcs_rel: str, keep_prefixes: list[str]) -> bool:
    return any(gcs_rel.startswith(p) for p in keep_prefixes)


def rolling_24h_uploaded_bytes() -> int:
    cutoff = time.time() - 86400.0
    total = 0
    if not LEDGER_PATH.is_file():
        return 0
    for line in LEDGER_PATH.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        try:
            rec = json.loads(line)
            if float(rec.get("timestamp", 0.0)) >= cutoff:
                total += int(rec.get("bytes_uploaded", 0))
        except Exception:
            continue
    return total


def tier_sort_key(item: tuple[int, str, str]) -> tuple[int, int, int, str]:
    sz, _md5, rel = item
    if rel.startswith("prestage_markdup/"):
        tier = 0
    elif rel.startswith("prestage/pods/P8/") or rel.startswith("prestage/pods/P6/"):
        tier = 1
    elif rel.startswith("prestage/pods/P5/") or rel.startswith("prestage/a1_cram/"):
        tier = 2
    elif rel.startswith("prestage/pods/"):
        tier = 3
    else:
        tier = 4
    crai_rank = 0 if rel.endswith(".crai") else 1
    return (tier, crai_rank, sz, rel)


def list_gcs_objects() -> list[tuple[int, str, str]]:
    p = subprocess.run(
        [
            RCLONE_BIN, "lsf", "-R", "--files-only", "--hash", "md5", "--format", "shp",
            "--config", str(RCLONE_CFG), GCS_REMOTE,
        ],
        capture_output=True, text=True, timeout=180,
    )
    if p.returncode != 0:
        raise RuntimeError(f"rclone lsf GCS failed: rc={p.returncode} {p.stderr.strip()[-300:]}")
    items: list[tuple[int, str, str]] = []
    for line in p.stdout.splitlines():
        parts = line.strip().split(";", 2)
        if len(parts) != 3:
            continue
        try:
            sz = int(parts[0])
        except ValueError:
            continue
        md5 = parts[1].strip().lower()
        rel = parts[2].lstrip("/")
        if not any(rel.startswith(pref) for pref in ALLOWED_PREFIXES):
            continue
        if len(md5) != 32:
            continue
        items.append((sz, md5, rel))
    items.sort(key=tier_sort_key)
    return items


def gdrive_dir_listing(parent: str) -> dict[str, tuple[int, str]]:
    target = GDRIVE_ROOT if parent in ("", ".") else f"{GDRIVE_ROOT}/{parent}"
    last_err = ""
    for attempt in range(1, 4):
        try:
            p = subprocess.run(
                [
                    RCLONE_BIN, "lsf", "--files-only", "--hash", "md5", "--format", "shp",
                    "--config", str(RCLONE_CFG), target,
                ],
                capture_output=True, text=True, timeout=90,
            )
        except (subprocess.TimeoutExpired, OSError) as exc:
            last_err = str(exc)
            if attempt < 3:
                log(f"GDRIVE_LSF_RETRY attempt={attempt}/3 parent={parent} err={last_err[:200]}")
                time.sleep(15 * attempt)
                continue
            raise RuntimeError(f"rclone lsf Drive failed for {parent}: {last_err}") from exc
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
        if "directory not found" in err_txt.lower():
            return {}
        last_err = f"rc={p.returncode} {err_txt[:200]}"
        if attempt < 3:
            log(f"GDRIVE_LSF_RETRY attempt={attempt}/3 parent={parent} err={last_err}")
            time.sleep(15 * attempt)
    raise RuntimeError(f"rclone lsf Drive failed for {parent}: {last_err}")


def prune_gcs_object(gcs_rel: str, keep_prefixes: list[str]) -> str:
    if is_keep_protected(gcs_rel, keep_prefixes):
        log(f"KEEP_IN_GCS_WAVE1B {gcs_rel}")
        return "kept_wave1b"
    p = subprocess.run(
        [RCLONE_BIN, "deletefile", "--config", str(RCLONE_CFG), f"{GCS_REMOTE}/{gcs_rel}"],
        capture_output=True, text=True, timeout=90,
    )
    if p.returncode != 0:
        log(f"GCS_PRUNE_ERR {gcs_rel}: rc={p.returncode} {p.stderr.strip()[-200:]}")
        return "prune_error"
    log(f"PRUNED_FROM_GCS {gcs_rel}")
    return "pruned"


def maybe_mirror_to_local_gdrive_verified(
    gcs_rel: str,
    sz: int,
    md5: str,
    elapsed_sec: float,
    avg_mb_s: float,
    local_archive: dict[str, dict],
) -> None:
    if not gcs_rel.startswith("prestage/pods/"):
        return
    pod_rel = gcs_rel[len("prestage/pods/"):]
    if pod_rel not in local_archive:
        return
    if int(local_archive[pod_rel].get("bytes", -1)) != sz:
        return
    if str(local_archive[pod_rel].get("md5", "")).lower() != md5:
        return
    existing = load_jsonl_by_rel(LOCAL_GDRIVE_VERIFIED, key="rel_path")
    if pod_rel in existing:
        return
    append_jsonl(LOCAL_GDRIVE_VERIFIED, {
        "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "rel_path": pod_rel,
        "bytes": sz,
        "md5": md5,
        "remote_target": f"{GDRIVE_ROOT}/{gcs_rel}",
        "elapsed_sec": round(elapsed_sec, 1),
        "avg_mb_s": round(avg_mb_s, 3),
        "action": "gcs_to_gdrive_relay_verified",
    })
    log(f"MIRRORED_TO_LOCAL_NVME_LEDGER {pod_rel}")


def check_gate_tokens(text: str) -> str | None:
    low = text.lower()
    for tok in GATE_TOKENS:
        if tok in low:
            return tok
    return None


def ensure_gcp_relay_ready() -> None:
    check = gcloud_ssh(
        "test -x ~/rclone && mountpoint -q ~/vt_relay_ram && "
        "test -s ~/vt_relay_ram/vt_gcs_stage_sa.json && test -s ~/vt_relay_ram/rclone.conf && "
        "~/rclone --config ~/vt_relay_ram/rclone.conf lsd "
        f"{GCS_REMOTE} >/dev/null 2>&1 && echo GCS_RELAY_OK"
    )
    if check.returncode == 0 and "GCS_RELAY_OK" in check.stdout:
        return

    log("STAGING_GCP_RELAY configuring ~/vt_relay_ram/vt_gcs_stage_sa.json and [gcs_stage] on vt-gdrive-relay ...")
    prep = gcloud_ssh(
        "set -euo pipefail; "
        "mkdir -p ~/vt_relay_ram; "
        "mountpoint -q ~/vt_relay_ram || sudo mount -t tmpfs -o size=64m,mode=0700,uid=$(id -u),gid=$(id -g) tmpfs ~/vt_relay_ram; "
        "chmod 0700 ~/vt_relay_ram; "
        "if [ ! -x ~/rclone ]; then "
        "  command -v unzip >/dev/null 2>&1 || (sudo apt-get update -qq && sudo apt-get install -y -qq unzip curl >/dev/null); "
        "  cd /tmp && curl -fsSL https://downloads.rclone.org/v1.76.0/rclone-v1.76.0-linux-amd64.zip -o rclone.zip && "
        "  unzip -o -j rclone.zip 'rclone-v1.76.0-linux-amd64/rclone' -d ~ && rm -f rclone.zip && chmod 0755 ~/rclone; "
        "fi"
    )
    if prep.returncode != 0:
        raise RuntimeError(f"GCP relay prep failed: {prep.stderr.strip()[-300:]}")

    # Copy SA JSON strictly into RAM tmpfs
    cp_sa = subprocess.run(
        [GCLOUD_BIN, "compute", "scp", *gcloud_common(), str(GCS_SA_JSON), f"{GCP_INSTANCE}:~/vt_relay_ram/vt_gcs_stage_sa.json"],
        capture_output=True, text=True, timeout=120, env=gcloud_env(),
    )
    if cp_sa.returncode != 0:
        raise RuntimeError(f"GCP scp SA JSON failed: {cp_sa.stderr.strip()[-300:]}")

    # Build sanitized rclone.conf copy without local [gcs_stage] path
    cfg_lines = RCLONE_CFG.read_text(encoding="utf-8").splitlines()
    filtered_lines: list[str] = []
    skip_section = False
    for line in cfg_lines:
        stripped = line.strip()
        if stripped.startswith("[") and stripped.endswith("]"):
            skip_section = stripped == "[gcs_stage]"
        if not skip_section:
            filtered_lines.append(line)
    remote_cfg_tmp = CACHE_DIR / "tmp" / "vt_relay_rclone_gcs.conf"
    remote_cfg_tmp.parent.mkdir(parents=True, exist_ok=True)
    remote_cfg_tmp.write_text("\n".join(filtered_lines).rstrip("\n") + "\n", encoding="utf-8")
    os.chmod(remote_cfg_tmp, 0o600)
    try:
        cp_cfg = subprocess.run(
            [GCLOUD_BIN, "compute", "scp", *gcloud_common(), str(remote_cfg_tmp), f"{GCP_INSTANCE}:~/vt_relay_ram/rclone.conf"],
            capture_output=True, text=True, timeout=120, env=gcloud_env(),
        )
    finally:
        if remote_cfg_tmp.exists():
            remote_cfg_tmp.unlink()
    if cp_cfg.returncode != 0:
        raise RuntimeError(f"GCP scp rclone.conf failed: {cp_cfg.stderr.strip()[-300:]}")

    fin = gcloud_ssh(
        "set -euo pipefail; "
        "chmod 0600 ~/vt_relay_ram/vt_gcs_stage_sa.json ~/vt_relay_ram/rclone.conf; "
        "python3 - <<'PY'\n"
        "import os\n"
        "from pathlib import Path\n"
        "p = Path.home() / 'vt_relay_ram' / 'rclone.conf'\n"
        "sa = Path.home() / 'vt_relay_ram' / 'vt_gcs_stage_sa.json'\n"
        "lines = p.read_text(encoding='utf-8').splitlines()\n"
        "out, skip = [], False\n"
        "for ln in lines:\n"
        "    s = ln.strip()\n"
        "    if s.startswith('[') and s.endswith(']'):\n"
        "        skip = (s == '[gcs_stage]')\n"
        "    if not skip:\n"
        "        out.append(ln)\n"
        "out += ['', '[gcs_stage]', 'type = google cloud storage', f'service_account_file = {sa}', 'bucket_policy_only = true', 'location = us-west1', '']\n"
        "p.write_text('\\n'.join(out), encoding='utf-8')\n"
        "os.chmod(p, 0o600)\n"
        "PY\n"
        f"~/rclone --config ~/vt_relay_ram/rclone.conf lsd {GCS_REMOTE} >/dev/null && echo GCS_RELAY_OK"
    )
    if fin.returncode != 0 or "GCS_RELAY_OK" not in fin.stdout:
        raise RuntimeError(f"GCP relay finalize failed: {(fin.stdout + fin.stderr).strip()[-300:]}")
    log("GCS_RELAY_OK staged on vt-gdrive-relay (0600 tmpfs)")


def launch_and_wait_gcs_to_drive(gcs_rel: str, status_base: dict) -> tuple[bool, int, str, float]:
    remote_src = f"{GCS_REMOTE}/{gcs_rel}"
    remote_dst = f"{GDRIVE_ROOT}/{gcs_rel}"
    script = f"""#!/usr/bin/env bash
set -uo pipefail
date -u +"START %Y-%m-%dT%H:%M:%SZ"
~/rclone copyto \\
  --config ~/vt_relay_ram/rclone.conf \\
  --drive-chunk-size 64M \\
  --drive-upload-cutoff 64M \\
  --buffer-size 16M \\
  --transfers 1 \\
  --checkers 2 \\
  --tpslimit 2.0 \\
  --tpslimit-burst 2 \\
  --bwlimit 25M \\
  --timeout 120s \\
  --contimeout 30s \\
  --retries 5 \\
  --retries-sleep 30s \\
  --low-level-retries 50 \\
  --stats 30s \\
  --stats-one-line \\
  -v \\
  '{remote_src}' \\
  '{remote_dst}'
rc=$?
echo "$rc" > ~/vt_relay_ram/gcs_job.rc.tmp
mv ~/vt_relay_ram/gcs_job.rc.tmp ~/vt_relay_ram/gcs_job.rc
date -u +"END %Y-%m-%dT%H:%M:%SZ rc=$rc"
exit "$rc"
"""
    b64 = base64.b64encode(script.encode("utf-8")).decode("ascii")
    t0 = time.monotonic()
    launch = gcloud_ssh(
        "set -euo pipefail; "
        "rm -f ~/vt_relay_ram/gcs_job.log ~/vt_relay_ram/gcs_job.rc ~/vt_relay_ram/run_gcs_job.sh; "
        f"echo '{b64}' | base64 -d > ~/vt_relay_ram/run_gcs_job.sh; "
        "chmod 0700 ~/vt_relay_ram/run_gcs_job.sh; "
        "nohup bash ~/vt_relay_ram/run_gcs_job.sh </dev/null > ~/vt_relay_ram/gcs_job.log 2>&1 & "
        "echo JOB_PID=$!"
    )
    if launch.returncode != 0 or "JOB_PID=" not in launch.stdout:
        return False, -1, f"launch failed: {launch.stderr.strip()[-300:]}", time.monotonic() - t0

    while True:
        time.sleep(POLL_SEC)
        poll = gcloud_ssh(
            "echo '===RC==='; cat ~/vt_relay_ram/gcs_job.rc 2>/dev/null || echo RUNNING; "
            "echo '===TAIL==='; tail -n 12 ~/vt_relay_ram/gcs_job.log 2>/dev/null || true; "
            "echo '===MEM==='; free -m | awk 'NR==2{print $3\"/\"$2\"MiB avail=\"$7\"MiB\"}'"
        )
        if poll.returncode != 0:
            log(f"POLL_TRANSIENT_ERR {gcs_rel}: {poll.stderr.strip()[-200:]}")
            continue
        out = poll.stdout
        tail_txt = out.split("===TAIL===", 1)[-1].split("===MEM===", 1)[0].strip()
        mem_txt = out.split("===MEM===", 1)[-1].strip() if "===MEM===" in out else ""
        rc_line = out.split("===RC===", 1)[-1].split("===TAIL===", 1)[0].strip()
        last_progress = tail_txt.splitlines()[-1] if tail_txt else ""
        gate_hit = check_gate_tokens(tail_txt)
        if gate_hit is not None:
            gcloud_ssh("pkill -f 'gcs_stage:' || true")
            return False, 3, f"GATE_TOKEN={gate_hit}: {tail_txt[-400:]}", time.monotonic() - t0

        write_status({
            **status_base,
            "state": "RUNNING",
            "last_progress": last_progress,
            "relay_mem": mem_txt,
            "elapsed_sec": round(time.monotonic() - t0, 1),
            "updated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        })
        if rc_line != "RUNNING":
            try:
                rc = int(rc_line.splitlines()[0].strip())
            except ValueError:
                rc = 1
            full = gcloud_ssh("tail -n 60 ~/vt_relay_ram/gcs_job.log 2>/dev/null || true")
            full_txt = full.stdout if full.returncode == 0 else tail_txt
            gate_hit_full = check_gate_tokens(full_txt)
            if gate_hit_full is not None:
                return False, 3, f"GATE_TOKEN={gate_hit_full}: {full_txt[-400:]}", time.monotonic() - t0
            return rc == 0, rc, full_txt[-600:], time.monotonic() - t0


def run_dry_run() -> int:
    items = list_gcs_objects()
    keep = load_keep_prefixes()
    used_24h = rolling_24h_uploaded_bytes()
    rem_24h = max(0, MAX_DAILY_BYTES - used_24h)
    print(f"GCS_QUEUE count={len(items)} total={sum(x[0] for x in items)/1e9:.2f} GB")
    print(f"DRIVE_24H used={used_24h/1024**3:.2f} GiB rem={rem_24h/1024**3:.2f} GiB cap={MAX_DAILY_BYTES/1024**3:.0f} GiB")
    print(f"KEEP_PREFIXES={keep}")
    for sz, _md5, rel in items[:25]:
        prot = "KEEP" if is_keep_protected(rel, keep) else "PRUNE"
        tier = tier_sort_key((sz, "", rel))[0]
        print(f"  T{tier} {prot:5s} {sz/1e9:7.2f} GB  {rel}")
    if len(items) > 25:
        print(f"  ... ({len(items)-25} more)")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dry-run", action="store_true", help="List GCS queue and Drive cap status without running transfers.")
    args = ap.parse_args()
    if args.dry_run:
        return run_dry_run()

    log(
        f"START GCS->Google Drive trickle relay "
        f"(relay={GCP_INSTANCE}/{GCP_ZONE}, bucket={GCS_BUCKET}, cap={MAX_DAILY_BYTES/1024**3:.0f} GiB/24h)"
    )

    while True:
        try:
            items = list_gcs_objects()
        except Exception as exc:
            log(f"LIST_GCS_ERR retrying in 60s: {exc}")
            write_status({
                "mode": "gcs_to_gdrive_relay",
                "state": "RETRY_LIST_GCS",
                "error": str(exc)[:300],
                "updated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            })
            time.sleep(60)
            continue

        keep_prefixes = load_keep_prefixes()
        verified = load_jsonl_by_rel(VERIFIED_PATH, key="gcs_rel")
        local_archive = load_jsonl_by_rel(LOCAL_ARCHIVE_VERIFIED, key="rel_path")

        if not items:
            write_status({
                "mode": "gcs_to_gdrive_relay",
                "state": "IDLE_WAITING_GCS",
                "gcs_queue_count": 0,
                "verified_count": len(verified),
                "used_24h_gib": round(rolling_24h_uploaded_bytes() / 1024**3, 2),
                "cap_24h_gib": round(MAX_DAILY_BYTES / 1024**3, 1),
                "updated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            })
            time.sleep(IDLE_SLEEP_SEC)
            continue

        dir_cache: dict[str, dict[str, tuple[int, str]]] = {}
        used_24h = rolling_24h_uploaded_bytes()
        remaining_24h = max(0, MAX_DAILY_BYTES - used_24h)
        total_gcs_gb = sum(sz for sz, _, _ in items) / 1e9

        picked_and_ran = False
        unverified_remaining: list[tuple[int, str, str]] = []

        # Pass 1: Skip & prune anything already exact-MD5 verified on Drive
        for sz, gcs_md5, gcs_rel in items:
            parent = str(Path(gcs_rel).parent)
            name = Path(gcs_rel).name
            try:
                if parent not in dir_cache:
                    dir_cache[parent] = gdrive_dir_listing(parent)
            except Exception as exc:
                log(f"PRE_GDRIVE_LSF_ERR {parent}: {exc}")
                unverified_remaining.append((sz, gcs_md5, gcs_rel))
                continue

            rem = dir_cache[parent].get(name)
            if rem is not None and rem[0] == sz and rem[1] == gcs_md5:
                prune_state = prune_gcs_object(gcs_rel, keep_prefixes)
                if gcs_rel not in verified:
                    append_jsonl(VERIFIED_PATH, {
                        "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
                        "gcs_rel": gcs_rel,
                        "bytes": sz,
                        "md5": gcs_md5,
                        "remote_target": f"{GDRIVE_ROOT}/{gcs_rel}",
                        "elapsed_sec": 0.0,
                        "avg_mb_s": 0.0,
                        "action": "skip_already_on_drive",
                        "prune_state": prune_state,
                    })
                    verified[gcs_rel] = {"gcs_rel": gcs_rel, "bytes": sz, "md5": gcs_md5}
                maybe_mirror_to_local_gdrive_verified(gcs_rel, sz, gcs_md5, 0.0, 0.0, local_archive)
                continue
            unverified_remaining.append((sz, gcs_md5, gcs_rel))

        if not unverified_remaining:
            write_status({
                "mode": "gcs_to_gdrive_relay",
                "state": "IDLE_WAITING_GCS",
                "gcs_queue_count": len(items),
                "unverified_count": 0,
                "gcs_queue_gb": round(total_gcs_gb, 3),
                "verified_count": len(verified),
                "used_24h_gib": round(used_24h / 1024**3, 2),
                "cap_24h_gib": round(MAX_DAILY_BYTES / 1024**3, 1),
                "keep_prefixes": keep_prefixes,
                "updated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            })
            time.sleep(IDLE_SLEEP_SEC)
            continue

        # Pass 2: Pick highest-priority unverified object fitting remaining 24h Drive cap
        for sz, gcs_md5, gcs_rel in unverified_remaining:
            if sz > remaining_24h:
                continue
            picked_and_ran = True
            status_base = {
                "mode": "gcs_to_gdrive_relay",
                "current_file": gcs_rel,
                "current_size_gb": round(sz / 1e9, 3),
                "gcs_queue_count": len(unverified_remaining),
                "gcs_queue_gb": round(sum(x[0] for x in unverified_remaining) / 1e9, 3),
                "verified_count": len(verified),
                "used_24h_gib": round(used_24h / 1024**3, 2),
                "cap_24h_gib": round(MAX_DAILY_BYTES / 1024**3, 1),
                "keep_prefixes": keep_prefixes,
            }
            try:
                ensure_gcp_relay_ready()
            except Exception as exc:
                log(f"RELAY_PREP_ERR retrying in 60s: {exc}")
                write_status({**status_base, "state": "RETRY_RELAY_PREP", "error": str(exc)[:300], "updated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())})
                time.sleep(60)
                break

            ok = False
            last_err = ""
            dt = 0.0
            for attempt in range(1, TRANSFER_MAX_ATTEMPTS + 1):
                log(f"UPLOAD attempt={attempt}/{TRANSFER_MAX_ATTEMPTS} {gcs_rel} ({sz/1e9:.2f} GB) via {GCP_INSTANCE} ...")
                ok, rc, out_tail, dt = launch_and_wait_gcs_to_drive(gcs_rel, status_base)
                if rc == 3:
                    msg = f"PAUSED_DRIVE_GATE on {gcs_rel}: {out_tail}"
                    log(msg)
                    write_status({**status_base, "state": "PAUSED_DRIVE_GATE", "reason": msg[:500], "updated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())})
                    return 3
                if ok:
                    break
                last_err = f"rc={rc} {out_tail[-300:]}"
                log(f"UPLOAD_RETRY {gcs_rel} attempt={attempt} failed: {last_err}")
                time.sleep(30 * attempt)

            if not ok:
                write_status({**status_base, "state": "RETRY_UPLOAD", "error": last_err[:400], "updated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())})
                time.sleep(120)
                break

            parent = str(Path(gcs_rel).parent)
            name = Path(gcs_rel).name
            try:
                rem_post = gdrive_dir_listing(parent).get(name)
            except Exception as exc:
                log(f"POST_LSF_ERR {gcs_rel}: {exc}")
                time.sleep(60)
                break
            if rem_post is None or rem_post[0] != sz or rem_post[1] != gcs_md5:
                msg = f"VERIFY_MISMATCH {gcs_rel}: expected=({sz},{gcs_md5}) got={rem_post}"
                log(msg)
                write_status({**status_base, "state": "FAILED_VERIFY", "reason": msg, "updated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())})
                return 1

            avg_mb_s = (sz / 1e6) / max(0.1, dt)
            append_jsonl(LEDGER_PATH, {
                "timestamp": round(time.time(), 2),
                "item_id": f"gcs_to_gdrive_relay:{gcs_rel}",
                "bytes_uploaded": sz,
                "remote_path": f"{GDRIVE_ROOT}/{gcs_rel}",
                "source": "gcp-e2-micro-gcs-to-gdrive-relay",
            })
            prune_state = prune_gcs_object(gcs_rel, keep_prefixes)
            append_jsonl(VERIFIED_PATH, {
                "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
                "gcs_rel": gcs_rel,
                "bytes": sz,
                "md5": gcs_md5,
                "remote_target": f"{GDRIVE_ROOT}/{gcs_rel}",
                "elapsed_sec": round(dt, 1),
                "avg_mb_s": round(avg_mb_s, 3),
                "action": "uploaded_verified",
                "prune_state": prune_state,
            })
            maybe_mirror_to_local_gdrive_verified(gcs_rel, sz, gcs_md5, dt, avg_mb_s, local_archive)
            log(f"VERIFIED_ON_DRIVE {gcs_rel} ({sz/1e9:.2f} GB, md5={gcs_md5}, {dt:.1f}s, {avg_mb_s:.2f} MB/s, prune={prune_state})")
            break

        if not picked_and_ran:
            nxt_sz, _, nxt_rel = unverified_remaining[0]
            msg = (
                f"PAUSED_DAILY_CAP: used_24h={used_24h/1024**3:.1f} GiB, "
                f"rem={remaining_24h/1024**3:.1f} GiB, next={nxt_rel} ({nxt_sz/1024**3:.1f} GiB, cap=680 GiB/24h)"
            )
            log(msg)
            write_status({
                "mode": "gcs_to_gdrive_relay",
                "state": "PAUSED_DAILY_CAP",
                "reason": msg,
                "next_file": nxt_rel,
                "next_size_gb": round(nxt_sz / 1e9, 3),
                "gcs_queue_count": len(unverified_remaining),
                "gcs_queue_gb": round(sum(x[0] for x in unverified_remaining) / 1e9, 3),
                "verified_count": len(verified),
                "used_24h_gib": round(used_24h / 1024**3, 2),
                "cap_24h_gib": round(MAX_DAILY_BYTES / 1024**3, 1),
                "keep_prefixes": keep_prefixes,
                "updated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            })
            time.sleep(DAILY_CAP_SLEEP_SEC)


if __name__ == "__main__":
    raise SystemExit(main())
