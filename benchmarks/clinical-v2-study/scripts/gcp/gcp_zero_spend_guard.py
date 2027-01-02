#!/usr/bin/env python3
"""Local 5-minute fail-closed zero-out-of-pocket spend guard for GCP_PROJECT.

Hardcoded ceilings against the $300.00 Welcome credit (expiring 2027-03-29):
  - CREDIT_EXPIRY_HARD_STOP_EPOCH = 2027-03-27T00:00:00Z (48h before expiry -> Stage-3 unlink)
  - SPAWN_FREEZE_USD      = 250.00 -> spawn_allowed=False
  - STAGE1_VM_KILL_USD    = 265.00 -> delete all Compute Engine VMs + write emergency halt flag
  - STAGE2_DISK_PURGE_USD = 275.00 -> delete all unattached Persistent Disks
  - STAGE3_UNLINK_USD     = 280.00 -> unlink billing from GCP_PROJECT ($20 safety cushion)

Also instantly kills any live VM whose scheduling.provisioningModel != "SPOT"
or whose scheduling.maxRunDuration is unset, even at $0.00 spend.
"""

from __future__ import annotations

import argparse
import base64
import json
import os
import shutil
import subprocess
import sys
import time
import urllib.error
import urllib.request
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

PROJECT_ID = os.environ.get("GCP_PROJECT", "example-study-project")
BILLING_ACCOUNT = os.environ.get("GCP_BILLING_ACCOUNT", "")
GCP_ACCOUNT = os.environ.get("GCP_ACCOUNT", "")
GCLOUD_BIN = os.environ.get("GCLOUD_BIN") or shutil.which("gcloud") or "gcloud"
PUBSUB_SUB = os.environ.get("GCP_BUDGET_PUBSUB_SUB", "billing-budget-local-pull")
BQ_TABLE = os.environ.get("GCP_BQ_BILLING_TABLE", "")

LOGS_DIR = Path(os.environ.get("STUDY_CACHE_DIR", "/mnt/media_backups/vardictrust-clinical-v2-study-cache")) / "logs"
LEDGER_PATH = LOGS_DIR / "gcp_zero_spend_ledger.json"
STATUS_PATH = LOGS_DIR / "gcp_zero_spend_guard_status.json"
HALT_FLAG_PATH = LOGS_DIR / "gcp_emergency_halt.flag"

CREDIT_EXPIRY_HARD_STOP_EPOCH = int(datetime(2027, 3, 27, 0, 0, 0, tzinfo=timezone.utc).timestamp())
SPAWN_FREEZE_USD = 250.00
STAGE1_VM_KILL_USD = 265.00
STAGE2_DISK_PURGE_USD = 275.00
STAGE3_UNLINK_USD = 280.00
MAX_TICK_DELTA_SEC = 3600.0
RATE_SAFETY_MULT = 1.15

# Conservative baseline hourly USD per vCPU (pre-1.15x multiplier)
SPOT_VCPU_RATE = {
    "c2d": 0.013,
    "n2d": 0.014,
    "n2": 0.015,
    "c3": 0.018,
    "c2": 0.017,
    "e2": 0.011,
    "g2": 0.025,
    "n1": 0.012,
}
ONDEMAND_VCPU_RATE = {
    "c2d": 0.050,
    "n2d": 0.048,
    "n2": 0.052,
    "c3": 0.056,
    "c2": 0.056,
    "e2": 0.036,
    "g2": 0.085,
    "n1": 0.050,
}
GPU_HOURLY_SPOT = {"nvidia-l4": 0.30, "nvidia-tesla-t4": 0.15}
GPU_HOURLY_ONDEMAND = {"nvidia-l4": 0.75, "nvidia-tesla-t4": 0.40}
DISK_GB_MONTH_RATE = {
    "pd-standard": 0.045,
    "pd-balanced": 0.110,
    "pd-ssd": 0.187,
    "pd-extreme": 0.138,
}
ACTIVE_VM_STATUSES = {"PROVISIONING", "STAGING", "RUNNING", "REPAIRING", "SUSPENDING"}


def gcloud_env() -> dict[str, str]:
    env = dict(os.environ)
    cur = env.get("CLOUDSDK_METRICS_ENVIRONMENT", "")
    tag = "datacloud.antigravity"
    if tag not in cur.split():
        env["CLOUDSDK_METRICS_ENVIRONMENT"] = f"{cur} {tag}".strip()
    env["CLOUDSDK_BILLING_QUOTA_PROJECT"] = PROJECT_ID
    return env


def run_gcloud(args: list[str], timeout: int = 60) -> subprocess.CompletedProcess[str]:
    cmd = [
        GCLOUD_BIN,
        *args,
        f"--account={GCP_ACCOUNT}",
        f"--project={PROJECT_ID}",
        "--quiet",
    ]
    return subprocess.run(cmd, capture_output=True, text=True, timeout=timeout, env=gcloud_env())


def run_gcloud_no_project(args: list[str], timeout: int = 60) -> subprocess.CompletedProcess[str]:
    cmd = [GCLOUD_BIN, *args, f"--account={GCP_ACCOUNT}", "--quiet"]
    return subprocess.run(cmd, capture_output=True, text=True, timeout=timeout, env=gcloud_env())


def atomic_write_json(path: Path, payload: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    os.replace(tmp, path)


def _basename(url: str) -> str:
    return (url or "").rstrip("/").split("/")[-1]


def parse_machine_vcpus(machine_type: str) -> tuple[str, int]:
    name = _basename(machine_type).lower()
    parts = name.split("-")
    family = parts[0] if parts else "n2"
    vcpus = 4
    if parts and parts[-1].isdigit():
        vcpus = int(parts[-1])
    elif family == "e2" and name in ("e2-micro", "e2-small", "e2-medium"):
        vcpus = 2
    return family, max(1, vcpus)


def estimate_vm_hourly_usd(inst: dict[str, Any]) -> float:
    family, vcpus = parse_machine_vcpus(str(inst.get("machineType", "")))
    sched = inst.get("scheduling") or {}
    is_spot = str(sched.get("provisioningModel", "")).upper() == "SPOT" or bool(sched.get("preemptible"))
    rates = SPOT_VCPU_RATE if is_spot else ONDEMAND_VCPU_RATE
    hourly = vcpus * rates.get(family, 0.055 if not is_spot else 0.020)
    gpu_rates = GPU_HOURLY_SPOT if is_spot else GPU_HOURLY_ONDEMAND
    for acc in inst.get("guestAccelerators") or []:
        gtype = _basename(str(acc.get("acceleratorType", ""))).lower()
        count = int(acc.get("acceleratorCount", 1) or 1)
        hourly += count * gpu_rates.get(gtype, 0.80 if not is_spot else 0.35)
    return hourly * RATE_SAFETY_MULT


def estimate_disk_hourly_usd(disk: dict[str, Any]) -> float:
    dtype = _basename(str(disk.get("type", "pd-standard"))).lower()
    size_gb = float(disk.get("sizeGb", 0) or 0)
    monthly = DISK_GB_MONTH_RATE.get(dtype, 0.110) * size_gb
    return (monthly / 730.0) * RATE_SAFETY_MULT


def parse_iso_epoch(ts: str | None) -> float | None:
    if not ts:
        return None
    try:
        return datetime.fromisoformat(ts.replace("Z", "+00:00")).timestamp()
    except ValueError:
        return None


def is_rogue_vm(inst: dict[str, Any]) -> str | None:
    status = str(inst.get("status", "")).upper()
    if status not in ACTIVE_VM_STATUSES:
        return None
    sched = inst.get("scheduling") or {}
    prov = str(sched.get("provisioningModel", "")).upper()
    if prov != "SPOT":
        return f"non_spot:{prov or 'STANDARD'}"
    max_dur = sched.get("maxRunDuration")
    if not max_dur or (isinstance(max_dur, dict) and not max_dur.get("seconds")):
        return "missing_max_run_duration"
    return None


def fetch_bq_billing_totals() -> dict[str, Any]:
    tok_proc = run_gcloud_no_project(["auth", "print-access-token"], timeout=30)
    if tok_proc.returncode != 0 or not tok_proc.stdout.strip():
        return {"bq_table_ready": False, "bq_gross_usd": 0.0, "bq_credits_usd": 0.0, "error": "token_failed"}
    token = tok_proc.stdout.strip()
    sql = (
        f"SELECT IFNULL(SUM(cost), 0) AS gross_usd, "
        f"IFNULL(SUM((SELECT IFNULL(SUM(c.amount), 0) FROM UNNEST(credits) c)), 0) AS credits_usd "
        f"FROM `{BQ_TABLE}`"
    )
    body = json.dumps(
        {
            "query": sql,
            "useLegacySql": False,
            "labels": {"datacloud": "antigravity"},
        }
    ).encode("utf-8")
    req = urllib.request.Request(
        f"https://bigquery.googleapis.com/bigquery/v2/projects/{PROJECT_ID}/queries",
        data=body,
        headers={"Authorization": f"Bearer {token}", "Content-Type": "application/json"},
        method="POST",
    )
    try:
        with urllib.request.urlopen(req, timeout=30) as resp:
            data = json.loads(resp.read().decode("utf-8"))
        rows = data.get("rows") or []
        if not rows:
            return {"bq_table_ready": True, "bq_gross_usd": 0.0, "bq_credits_usd": 0.0}
        vals = rows[0].get("f") or []
        gross = float(vals[0].get("v") or 0.0) if len(vals) > 0 else 0.0
        credits = float(vals[1].get("v") or 0.0) if len(vals) > 1 else 0.0
        return {"bq_table_ready": True, "bq_gross_usd": round(gross, 6), "bq_credits_usd": round(credits, 6)}
    except urllib.error.HTTPError as exc:
        err_body = exc.read().decode("utf-8", errors="replace")
        if exc.code == 404 or "Not found: Table" in err_body:
            return {"bq_table_ready": False, "bq_gross_usd": 0.0, "bq_credits_usd": 0.0}
        return {"bq_table_ready": False, "bq_gross_usd": 0.0, "bq_credits_usd": 0.0, "error": f"http_{exc.code}"}
    except Exception as exc:
        return {"bq_table_ready": False, "bq_gross_usd": 0.0, "bq_credits_usd": 0.0, "error": str(exc)[:160]}


def fetch_pubsub_max_cost(prev_max: float) -> float:
    p = run_gcloud(
        ["pubsub", "subscriptions", "pull", PUBSUB_SUB, "--limit=20", "--auto-ack", "--format=json"],
        timeout=30,
    )
    if p.returncode != 0 or not p.stdout.strip():
        return prev_max
    try:
        msgs = json.loads(p.stdout)
    except json.JSONDecodeError:
        return prev_max
    best = prev_max
    for item in msgs or []:
        raw_b64 = ((item.get("message") or {}).get("data")) or ""
        if not raw_b64:
            continue
        try:
            payload = json.loads(base64.b64decode(raw_b64).decode("utf-8"))
            cost = float(payload.get("costAmount", 0.0))
            if cost > best:
                best = cost
        except Exception:
            continue
    return best


def delete_vm(zone: str, name: str, dry_run: bool) -> bool:
    if dry_run:
        return True
    p = run_gcloud(["compute", "instances", "delete", name, f"--zone={zone}"], timeout=120)
    return p.returncode == 0


def delete_disk(zone: str, name: str, dry_run: bool) -> bool:
    if dry_run:
        return True
    p = run_gcloud(["compute", "disks", "delete", name, f"--zone={zone}"], timeout=120)
    return p.returncode == 0


def unlink_billing(dry_run: bool) -> bool:
    if dry_run:
        return True
    p = run_gcloud_no_project(["billing", "projects", "unlink", PROJECT_ID], timeout=60)
    return p.returncode == 0


def evaluate_and_enforce(
    *,
    now_epoch: float,
    instances: list[dict[str, Any]],
    disks: list[dict[str, Any]],
    billing_enabled: bool,
    bq_info: dict[str, Any],
    pubsub_cost_usd: float,
    ledger: dict[str, Any],
    dry_run: bool = False,
) -> tuple[dict[str, Any], dict[str, Any]]:
    warnings: list[str] = []
    trigger_reasons: list[str] = []
    terminated_rogue_vms: list[str] = []
    terminated_vms: list[str] = []
    deleted_disks: list[str] = []
    billing_unlinked = False

    last_tick = float(ledger.get("last_tick_epoch", 0.0) or 0.0)
    seen_vms: dict[str, bool] = dict(ledger.get("seen_vms") or {})
    local_ledger_usd = float(ledger.get("local_ledger_usd", 0.0) or 0.0)

    active_vms = [i for i in instances if str(i.get("status", "")).upper() in ACTIVE_VM_STATUSES]
    live_hourly = sum(estimate_vm_hourly_usd(i) for i in active_vms) + sum(
        estimate_disk_hourly_usd(d) for d in disks
    )

    if last_tick > 0:
        dt = max(0.0, min(MAX_TICK_DELTA_SEC, now_epoch - last_tick))
        local_ledger_usd += live_hourly * (dt / 3600.0)

    # Floor accrued spend for any brand-new VM seen between ticks using creationTimestamp.
    for inst in active_vms:
        zone = _basename(str(inst.get("zone", "")))
        name = str(inst.get("name", ""))
        key = f"{zone}/{name}"
        if key not in seen_vms:
            created = parse_iso_epoch(inst.get("creationTimestamp"))
            if created is not None and now_epoch > created:
                floor_dt = min(MAX_TICK_DELTA_SEC, now_epoch - created)
                local_ledger_usd += estimate_vm_hourly_usd(inst) * (floor_dt / 3600.0)
            seen_vms[key] = True

    bq_gross_usd = float(bq_info.get("bq_gross_usd", 0.0) or 0.0)
    bq_credits_usd = float(bq_info.get("bq_credits_usd", 0.0) or 0.0)
    guarded_spend_usd = max(bq_gross_usd, pubsub_cost_usd, local_ledger_usd)

    # 1. Instant rogue-VM enforcement (even at $0 spend)
    rogue_keys: set[str] = set()
    for inst in active_vms:
        reason = is_rogue_vm(inst)
        if reason:
            zone = _basename(str(inst.get("zone", "")))
            name = str(inst.get("name", ""))
            key = f"{zone}/{name}"
            rogue_keys.add(key)
            warnings.append(f"rogue_vm:{key}:{reason}")
            if delete_vm(zone, name, dry_run):
                terminated_rogue_vms.append(key)

    spawn_allowed = billing_enabled and guarded_spend_usd < SPAWN_FREEZE_USD and now_epoch < CREDIT_EXPIRY_HARD_STOP_EPOCH

    if now_epoch >= CREDIT_EXPIRY_HARD_STOP_EPOCH:
        trigger_reasons.append("credit_expiry_hard_stop_2027_03_27")
    if guarded_spend_usd >= SPAWN_FREEZE_USD:
        trigger_reasons.append(f"spawn_freeze_ge_{SPAWN_FREEZE_USD:.2f}")
    if guarded_spend_usd >= STAGE1_VM_KILL_USD:
        trigger_reasons.append(f"stage1_vm_kill_ge_{STAGE1_VM_KILL_USD:.2f}")
    if guarded_spend_usd >= STAGE2_DISK_PURGE_USD:
        trigger_reasons.append(f"stage2_disk_purge_ge_{STAGE2_DISK_PURGE_USD:.2f}")
    if guarded_spend_usd >= STAGE3_UNLINK_USD:
        trigger_reasons.append(f"stage3_unlink_ge_{STAGE3_UNLINK_USD:.2f}")

    # 2. Stage-1 VM kill + halt flag
    stage1 = guarded_spend_usd >= STAGE1_VM_KILL_USD or now_epoch >= CREDIT_EXPIRY_HARD_STOP_EPOCH
    if stage1:
        if not dry_run:
            HALT_FLAG_PATH.parent.mkdir(parents=True, exist_ok=True)
            HALT_FLAG_PATH.write_text(
                json.dumps({"utc": datetime.fromtimestamp(now_epoch, timezone.utc).isoformat(), "reasons": trigger_reasons}) + "\n",
                encoding="utf-8",
            )
        for inst in active_vms:
            zone = _basename(str(inst.get("zone", "")))
            name = str(inst.get("name", ""))
            key = f"{zone}/{name}"
            if key in rogue_keys:
                continue
            if delete_vm(zone, name, dry_run):
                terminated_vms.append(key)

    # 3. Stage-2 unattached disk purge
    stage2 = guarded_spend_usd >= STAGE2_DISK_PURGE_USD or now_epoch >= CREDIT_EXPIRY_HARD_STOP_EPOCH
    if stage2:
        for disk in disks:
            users = disk.get("users") or []
            if users:
                continue
            zone = _basename(str(disk.get("zone", "")))
            name = str(disk.get("name", ""))
            if delete_disk(zone, name, dry_run):
                deleted_disks.append(f"{zone}/{name}")

    # 4. Stage-3 billing unlink
    stage3 = guarded_spend_usd >= STAGE3_UNLINK_USD or now_epoch >= CREDIT_EXPIRY_HARD_STOP_EPOCH
    if stage3 and billing_enabled:
        if unlink_billing(dry_run):
            billing_unlinked = True

    new_ledger = {
        "last_tick_epoch": round(now_epoch, 2),
        "local_ledger_usd": round(local_ledger_usd, 6),
        "pubsub_max_cost_usd": round(pubsub_cost_usd, 6),
        "seen_vms": seen_vms,
    }
    status = {
        "utc_now": datetime.fromtimestamp(now_epoch, timezone.utc).isoformat(),
        "project_id": PROJECT_ID,
        "billing_account": BILLING_ACCOUNT,
        "account": GCP_ACCOUNT,
        "dry_run": dry_run,
        "billing_enabled": billing_enabled and not billing_unlinked,
        "billing_unlinked": billing_unlinked,
        "spawn_allowed": spawn_allowed,
        "guarded_spend_usd": round(guarded_spend_usd, 6),
        "local_ledger_usd": round(local_ledger_usd, 6),
        "bq_gross_usd": round(bq_gross_usd, 6),
        "bq_credits_usd": round(bq_credits_usd, 6),
        "bq_table_ready": bool(bq_info.get("bq_table_ready")),
        "pubsub_max_cost_usd": round(pubsub_cost_usd, 6),
        "live_hourly_usd": round(live_hourly, 6),
        "live_vms": len(active_vms),
        "live_disks": len(disks),
        "ceilings_usd": {
            "spawn_freeze": SPAWN_FREEZE_USD,
            "stage1_vm_kill": STAGE1_VM_KILL_USD,
            "stage2_disk_purge": STAGE2_DISK_PURGE_USD,
            "stage3_unlink": STAGE3_UNLINK_USD,
        },
        "credit_expiry_hard_stop_utc": "2027-03-27T00:00:00+00:00",
        "terminated_rogue_vms": terminated_rogue_vms,
        "terminated_vms": terminated_vms,
        "deleted_disks": deleted_disks,
        "trigger_reasons": trigger_reasons,
        "warnings": warnings,
    }
    return status, new_ledger


def load_ledger() -> dict[str, Any]:
    if not LEDGER_PATH.is_file():
        return {}
    try:
        data = json.loads(LEDGER_PATH.read_text(encoding="utf-8"))
        return data if isinstance(data, dict) else {}
    except Exception:
        return {}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()

    now_epoch = time.time()
    ledger = load_ledger()

    p_inst = run_gcloud(["compute", "instances", "list", "--format=json"])
    if p_inst.returncode != 0:
        raise RuntimeError(f"instances list failed: {p_inst.stderr.strip()}")
    instances = json.loads(p_inst.stdout or "[]")

    p_disk = run_gcloud(["compute", "disks", "list", "--format=json"])
    if p_disk.returncode != 0:
        raise RuntimeError(f"disks list failed: {p_disk.stderr.strip()}")
    disks = json.loads(p_disk.stdout or "[]")

    p_bill = run_gcloud_no_project(["billing", "projects", "describe", PROJECT_ID, "--format=json"])
    if p_bill.returncode != 0:
        raise RuntimeError(f"billing describe failed: {p_bill.stderr.strip()}")
    billing_enabled = bool(json.loads(p_bill.stdout or "{}").get("billingEnabled"))

    bq_info = fetch_bq_billing_totals()
    prev_pubsub = float(ledger.get("pubsub_max_cost_usd", 0.0) or 0.0)
    pubsub_cost_usd = prev_pubsub if args.dry_run else fetch_pubsub_max_cost(prev_pubsub)

    status, new_ledger = evaluate_and_enforce(
        now_epoch=now_epoch,
        instances=instances,
        disks=disks,
        billing_enabled=billing_enabled,
        bq_info=bq_info,
        pubsub_cost_usd=pubsub_cost_usd,
        ledger=ledger,
        dry_run=args.dry_run,
    )
    if not args.dry_run:
        atomic_write_json(LEDGER_PATH, new_ledger)
        atomic_write_json(STATUS_PATH, status)
    print(json.dumps(status, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
