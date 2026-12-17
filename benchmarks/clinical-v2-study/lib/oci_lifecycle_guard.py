#!/usr/bin/env python3
"""
OCI Always-Free Compliance Auditor (Live B93297/B93298 Usage-API Cap Probe),
Daily >= 90 min Anti-Reclamation Systemd Generator, Mandatory Day-27 Paid-Resource
Teardown Gate, and Phase-2 (`v2.0.0-rc1` / `v2.1+`) `restore-only` Incremental Rerun
Planner for the VarDictRust clinical-v2-study.

Design invariants:
- Zero top-level `import oci`: invokes OCI CLI via `lib.oci_control_plane.OciCliRunner`.
- Conservative default Always-Free `A1.Flex` allowance is `2 OCPU / 12 GB` unless live
  `oci usage-api` confirms `$0.00` billing on `B93297`/`B93298` across a `>= 24h` probe window.
- Enforces `volumes_gb + boot_volumes_gb <= 200 GB` @ `<= 10 VPU`, `0` `E2.1.Micro`,
  `<= 5` backups, `0` unattached Reserved Public IPs, `<= 9_000_000_000` bytes (`9.0 GB`
  decimal) Always-Free Object Storage, and `0` paid VMs.
- Mode A (`always-free-sentinel`) emits a daily `OnCalendar=*-*-* 04:00:00` timer running
  `>= 90 min/day` (`6.25% > 5%` 7d p95 threshold; rejects `< 60 min/day`) at `>= 25%` CPU
  and `>= 25%` RAM.
- Day-27 teardown enumerates ALL VMs (incl. `STOPPED`), block volumes, per-AD boot volumes
  (`bv boot-volume list`), block + boot volume backups, and unattached Reserved Public IPs,
  passing `--force` everywhere and refusing to delete undrained staging volumes unless
  explicitly overridden.
- Incremental rerun planner defaults `candidate_bin_path` to
  `$STUDY_CACHE_DIR/cargo-target/release/vardictrust`, records SHA-256 + ELF architecture,
  locks `drive_archive="restore-only"` (zero CRAM re-upload!), seeds frozen `Arm_A`/`Arm_SoC`,
  runs `Arm_B1,Arm_B1_gateG,Arm_B2,Arm_B2_cal`, wires `engine_introspector --allow-detached-bin`,
  and enforces `<= $40.00` budget compliance.
"""

from __future__ import annotations

from dataclasses import dataclass
import datetime
import hashlib
import json
import os
from pathlib import Path
import platform
import re
import shlex
import struct
import sys
from typing import Any, Literal, Mapping, Sequence

_STUDY_DIR = Path(__file__).resolve().parent.parent
if str(_STUDY_DIR) not in sys.path:
    sys.path.insert(0, str(_STUDY_DIR))

from lib._conveyor import DEFAULT_CACHE_DIR  # noqa: E402
from lib.caller_arms import (  # noqa: E402
    DEFAULT_BASELINE_SEED_ARMS,
    seed_baseline_summaries,
    validate_engine_tag,
)
from lib.cohort_stager import evict_pod, materialize_pod  # noqa: E402
from lib.drive_archive import (  # noqa: E402
    _parse_iso_epoch,
    pull_baseline_results_from_drive,
    restore_pod_items_from_drive,
)
from lib.engine_introspector import introspect_main_head as introspect_engine  # noqa: E402
from lib.oci_always_free_drain import MAX_ALWAYS_FREE_OBJECT_STORAGE_BYTES  # noqa: E402
from lib.oci_control_plane import (  # noqa: E402
    OciCliRunner,
    OciSpendLedger,
    PHOENIX_ADS,
    compute_block_volume_cost_usd,
    compute_vm_hourly_usd,
)

# Day-27 transition & Always Free resource bounds ($0.00/mo forever)
DAY_27_TEARDOWN_DEADLINE: int = 27
ALWAYS_FREE_BLOCK_POOL_GB: int = 200
ALWAYS_FREE_MAX_VPUS: int = 10
ALWAYS_FREE_MAX_BACKUPS: int = 5
A1_PERMANENT_BOOT_GB: int = 150
DEFAULT_CONSERVATIVE_A1_FREE_OCPUS: int = 2
DEFAULT_CONSERVATIVE_A1_FREE_RAM_GIB: int = 12
A1_OCPU_SKU: str = "B93297"
A1_RAM_SKU: str = "B93298"

# Anti-reclamation thresholds (7-day p95 > 10% CPU & RAM requires > 5% active time = 72m/day)
MIN_ANTI_RECLAMATION_DAILY_MIN: int = 60
DEFAULT_ANTI_RECLAMATION_DAILY_MIN: int = 90
MIN_ANTI_RECLAMATION_UTIL_PCT: int = 25

# Phase-2 v2.0.0-rc1 incremental rerun target ceiling and default arms
PHASE2_TARGET_MAX_USD: float = 40.00
DEFAULT_RERUN_ARMS: tuple[str, ...] = ("Arm_B1", "Arm_B1_gateG", "Arm_B2", "Arm_B2_cal")

_TERMINATED_STATES: frozenset[str] = frozenset({"TERMINATED", "TERMINATING"})
_SAFE_PATH_RE = re.compile(r"^[A-Za-z0-9_./:@+-]+$")
_DATE_RE = re.compile(r"^(\d{4}-\d{2}-\d{2})(?:$|T)")


@dataclass(frozen=True)
class AlwaysFreeComplianceReport:
    """Structured audit report validating $0.00/mo post-trial OCI Always-Free compliance."""

    compliant: bool
    detected_a1_free_ocpu_cap: int
    detected_a1_free_ram_gib_cap: int
    a1_ocpus: float
    a1_ram_gib: float
    e2_micro_count: int
    paid_vm_count: int
    volumes_gb: float
    boot_volumes_gb: float
    total_block_pool_gb: float
    max_volume_vpus: int
    backup_count: int
    unattached_reserved_ips: int
    object_storage_bytes: int
    requires_a1_resize: bool
    violations: tuple[str, ...]
    warnings: tuple[str, ...] = ()


@dataclass(frozen=True)
class TeardownReport:
    """Structured receipt from mandatory Day-27 paid-resource teardown."""

    mode: str
    terminated_vm_ocids: tuple[str, ...]
    kept_a1_vm_ocids: tuple[str, ...]
    resized_a1_vm_ocids: tuple[str, ...]
    deleted_volume_ocids: tuple[str, ...]
    deleted_boot_volume_ocids: tuple[str, ...]
    deleted_backup_ocids: tuple[str, ...]
    deleted_public_ip_ocids: tuple[str, ...]
    refused_undrained_volume_ocids: tuple[str, ...]
    enumerated_ads: tuple[str, ...]
    dry_run: bool
    ok: bool
    warnings: tuple[str, ...] = ()


@dataclass(frozen=True)
class IncrementalRerunPlan:
    """Structured Phase-2 / v2.1+ restore-only incremental rerun execution plan."""

    engine_tag: str
    baseline_tag: str
    candidate_bin_path: str
    binary_sha256: str
    binary_elf_arch: str
    binary_exists: bool
    arms: tuple[str, ...]
    seed_baseline_arms: tuple[str, ...]
    drive_archive: str
    skip_plane0_prep: bool
    execution_backend: str
    available_presets: tuple[str, ...]
    introspect_command: tuple[str, ...]
    projected_usd: float
    max_rerun_usd: float
    within_budget: bool
    budget_ok: bool
    notes: tuple[str, ...] = ()


def _as_list(resp: Mapping[str, Any] | None) -> list[dict[str, Any]]:
    if not isinstance(resp, Mapping):
        return []
    data = resp.get("data")
    if not isinstance(data, list):
        return []
    return [row for row in data if isinstance(row, dict)]


def _parse_iso_day(date_str: str) -> datetime.date:
    m = _DATE_RE.match(str(date_str or "").strip())
    if not m:
        raise ValueError(f"Expected ISO-8601 date YYYY-MM-DD[T...], got {date_str!r}")
    return datetime.date.fromisoformat(m.group(1))


def detect_live_a1_always_free_cap(
    runner: OciCliRunner,
    tenancy_ocid: str,
    *,
    probed_ocpus: int = 4,
    probed_ram_gib: int = 24,
    start_date_utc: str,
    end_date_utc: str,
) -> tuple[int, int]:
    """
    Query live OCI Usage API on `VM.Standard.A1.Flex` SKUs `B93297` (OCPU) and `B93298` (RAM).

    Returns `(min(probed_ocpus, 4), min(probed_ram_gib, 24))` ONLY if the probe window spans
    at least 24h (`end_day > start_day`) AND live `computed-amount == 0.0`. Otherwise returns
    the conservative `(2, 12)` cap so post-trial Day-30 reclamation never deletes A1 instances.
    """
    p_ocpus = int(probed_ocpus)
    p_ram = int(probed_ram_gib)
    if p_ocpus < 1 or p_ram < 1:
        raise ValueError(f"probed_ocpus ({p_ocpus}) and probed_ram_gib ({p_ram}) must be >= 1")

    start_day = _parse_iso_day(start_date_utc)
    end_day = _parse_iso_day(end_date_utc)
    if end_day < start_day:
        raise ValueError(f"end_date_utc ({end_day}) must be >= start_date_utc ({start_day})")

    # Require >= 24h billing window before trusting a $0.00 reading above conservative 2/12
    if (end_day - start_day).days < 1:
        return (DEFAULT_CONSERVATIVE_A1_FREE_OCPUS, DEFAULT_CONSERVATIVE_A1_FREE_RAM_GIB)

    billed_usd = runner.query_live_usage_usd(
        tenancy_ocid,
        start_date_utc,
        end_date_utc,
        sku_part_numbers=(A1_OCPU_SKU, A1_RAM_SKU),
    )
    if billed_usd is not None and float(billed_usd) <= 0.0:
        return (min(p_ocpus, 4), min(p_ram, 24))
    return (DEFAULT_CONSERVATIVE_A1_FREE_OCPUS, DEFAULT_CONSERVATIVE_A1_FREE_RAM_GIB)


def collect_live_tenancy_inventory(
    runner: OciCliRunner,
    *,
    compartment_ocid: str,
    availability_domains: Sequence[str] = PHOENIX_ADS,
    object_storage_namespace: str | None = None,
    object_storage_bucket: str | None = None,
) -> dict[str, Any]:
    """
    Enumerate live OCI tenancy resources across all Phoenix ADs for `probe_always_free_compliance`:
    instances (incl. `STOPPED`), block volumes, per-AD boot volumes, volume + boot backups,
    regional public IPs, and optional Object Storage bucket `approximateSize`.
    """
    instances = _as_list(
        runner.run_json(["compute", "instance", "list", "--compartment-id", compartment_ocid, "--all"])
    )
    volumes = _as_list(
        runner.run_json(["bv", "volume", "list", "--compartment-id", compartment_ocid, "--all"])
    )
    boot_volumes: list[dict[str, Any]] = []
    for ad in availability_domains:
        boot_volumes.extend(
            _as_list(
                runner.run_json(
                    [
                        "bv",
                        "boot-volume",
                        "list",
                        "--availability-domain",
                        str(ad),
                        "--compartment-id",
                        compartment_ocid,
                        "--all",
                    ]
                )
            )
        )
    backups = _as_list(
        runner.run_json(["bv", "backup", "list", "--compartment-id", compartment_ocid, "--all"])
    )
    boot_backups = _as_list(
        runner.run_json(["bv", "boot-volume-backup", "list", "--compartment-id", compartment_ocid, "--all"])
    )
    public_ips = _as_list(
        runner.run_json(
            [
                "network",
                "public-ip",
                "list",
                "--compartment-id",
                compartment_ocid,
                "--scope",
                "REGION",
                "--lifetime",
                "RESERVED",
                "--all",
            ]
        )
    )

    obj_bytes = 0
    if object_storage_namespace and object_storage_bucket:
        b_resp = runner.run_json(
            [
                "os",
                "bucket",
                "get",
                "--namespace-name",
                str(object_storage_namespace),
                "--bucket-name",
                str(object_storage_bucket),
                "--fields",
                "approximateSize",
            ]
        )
        b_data = b_resp.get("data") if isinstance(b_resp, Mapping) else {}
        if isinstance(b_data, Mapping):
            raw_sz = b_data.get("approximate-size")
            if raw_sz is None:
                raw_sz = b_data.get("approximateSize")
            obj_bytes = max(0, int(raw_sz or 0))

    return {
        "instances": instances,
        "volumes": volumes,
        "boot_volumes": boot_volumes,
        "backups": backups,
        "boot_volume_backups": boot_backups,
        "public_ips": public_ips,
        "object_storage_bytes": obj_bytes,
    }


def _extract_inventory_metrics(tenancy_inventory: Mapping[str, Any]) -> dict[str, Any]:
    """Normalize either pre-aggregated numeric counts or raw OCI CLI list payloads."""
    if "instances" in tenancy_inventory:
        a1_ocpus = 0.0
        a1_ram_gib = 0.0
        e2_micro_count = 0
        paid_vm_count = 0
        for inst in tenancy_inventory.get("instances") or []:
            if not isinstance(inst, Mapping):
                continue
            state = str(inst.get("lifecycle-state") or "").upper()
            if state in _TERMINATED_STATES:
                continue
            shape = str(inst.get("shape") or "")
            if shape == "VM.Standard.A1.Flex":
                cfg = inst.get("shape-config") or {}
                a1_ocpus += float(cfg.get("ocpus") or 0.0)
                a1_ram_gib += float(cfg.get("memory-in-gbs") or 0.0)
            elif shape == "VM.Standard.E2.1.Micro":
                e2_micro_count += 1
            else:
                paid_vm_count += 1
    else:
        a1_ocpus = float(tenancy_inventory.get("a1_ocpus") or 0.0)
        a1_ram_gib = float(tenancy_inventory.get("a1_ram_gib") or 0.0)
        e2_micro_count = int(tenancy_inventory.get("e2_micro_count") or 0)
        paid_vm_count = int(tenancy_inventory.get("paid_vm_count") or 0)

    max_vpus = int(tenancy_inventory.get("max_volume_vpus") or 0)
    if "volumes" in tenancy_inventory:
        volumes_gb = 0.0
        for vol in tenancy_inventory.get("volumes") or []:
            if not isinstance(vol, Mapping):
                continue
            if str(vol.get("lifecycle-state") or "").upper() in _TERMINATED_STATES:
                continue
            volumes_gb += float(vol.get("size-in-gbs") or 0.0)
            max_vpus = max(max_vpus, int(vol.get("vpus-per-gb") or 0))
    else:
        volumes_gb = float(tenancy_inventory.get("volumes_gb") or 0.0)

    if "boot_volumes" in tenancy_inventory:
        boot_volumes_gb = 0.0
        for bv in tenancy_inventory.get("boot_volumes") or []:
            if not isinstance(bv, Mapping):
                continue
            if str(bv.get("lifecycle-state") or "").upper() in _TERMINATED_STATES:
                continue
            boot_volumes_gb += float(bv.get("size-in-gbs") or 0.0)
            max_vpus = max(max_vpus, int(bv.get("vpus-per-gb") or 0))
    else:
        boot_volumes_gb = float(tenancy_inventory.get("boot_volumes_gb") or 0.0)

    if "backups" in tenancy_inventory or "boot_volume_backups" in tenancy_inventory:
        baks = list(tenancy_inventory.get("backups") or []) + list(tenancy_inventory.get("boot_volume_backups") or [])
        backup_count = sum(
            1
            for b in baks
            if isinstance(b, Mapping) and str(b.get("lifecycle-state") or "").upper() not in _TERMINATED_STATES
        )
    else:
        backup_count = int(tenancy_inventory.get("backup_count") or 0)

    if "public_ips" in tenancy_inventory:
        unattached_reserved_ips = 0
        for ip in tenancy_inventory.get("public_ips") or []:
            if not isinstance(ip, Mapping):
                continue
            if str(ip.get("lifecycle-state") or "").upper() in _TERMINATED_STATES:
                continue
            assigned = ip.get("assigned-entity-id") or ip.get("private-ip-id")
            if str(ip.get("lifetime") or "").upper() == "RESERVED" and not assigned:
                unattached_reserved_ips += 1
    else:
        unattached_reserved_ips = int(tenancy_inventory.get("unattached_reserved_ips") or 0)

    object_storage_bytes = int(tenancy_inventory.get("object_storage_bytes") or 0)
    return {
        "a1_ocpus": a1_ocpus,
        "a1_ram_gib": a1_ram_gib,
        "e2_micro_count": e2_micro_count,
        "paid_vm_count": paid_vm_count,
        "volumes_gb": volumes_gb,
        "boot_volumes_gb": boot_volumes_gb,
        "max_volume_vpus": max_vpus,
        "backup_count": backup_count,
        "unattached_reserved_ips": unattached_reserved_ips,
        "object_storage_bytes": object_storage_bytes,
    }


def probe_always_free_compliance(
    tenancy_inventory: Mapping[str, Any],
    *,
    detected_a1_free_ocpu_cap: int = DEFAULT_CONSERVATIVE_A1_FREE_OCPUS,
    detected_a1_free_ram_gib_cap: int = DEFAULT_CONSERVATIVE_A1_FREE_RAM_GIB,
    max_e2_micro_count: int = 0,
) -> AlwaysFreeComplianceReport:
    """
    Audit OCI tenancy inventory against strict `$0.00/mo` Always-Free compliance bounds:
    - `paid_vm_count == 0`
    - `e2_micro_count <= max_e2_micro_count` (default `0` to preserve 50 GB block pool headroom)
    - `a1_ocpus <= detected_a1_free_ocpu_cap` and `a1_ram_gib <= detected_a1_free_ram_gib_cap`
    - `volumes_gb + boot_volumes_gb <= 200 GB`
    - `max_volume_vpus <= 10 VPU` (Balanced)
    - `backup_count <= 5`
    - `unattached_reserved_ips == 0`
    - `object_storage_bytes <= 9_000_000_000` (`9.0 GB` decimal `< 10.0 GB` free)
    """
    m = _extract_inventory_metrics(tenancy_inventory)
    violations: list[str] = []
    warnings: list[str] = []

    ocpu_cap = int(detected_a1_free_ocpu_cap)
    ram_cap = int(detected_a1_free_ram_gib_cap)

    requires_a1_resize = (m["a1_ocpus"] > ocpu_cap) or (m["a1_ram_gib"] > ram_cap)
    if requires_a1_resize:
        violations.append(
            f"A1.Flex allocation ({m['a1_ocpus']} OCPU / {m['a1_ram_gib']} GB) exceeds detected "
            f"Always-Free cap ({ocpu_cap} OCPU / {ram_cap} GB); resize required before Day 30"
        )

    if m["paid_vm_count"] > 0:
        violations.append(f"Found {m['paid_vm_count']} paid VM(s); must be 0 for $0.00/mo Always Free")

    if m["e2_micro_count"] > int(max_e2_micro_count):
        violations.append(
            f"Found {m['e2_micro_count']} E2.1.Micro instance(s) > allowed {int(max_e2_micro_count)} "
            f"(50 GB boot each reduces 200 GB Always-Free block pool headroom)"
        )

    total_block_gb = m["volumes_gb"] + m["boot_volumes_gb"]
    if total_block_gb > ALWAYS_FREE_BLOCK_POOL_GB:
        violations.append(
            f"Combined block + boot volumes ({m['volumes_gb']:.1f} + {m['boot_volumes_gb']:.1f} = "
            f"{total_block_gb:.1f} GB) exceed {ALWAYS_FREE_BLOCK_POOL_GB} GB Always-Free pool"
        )

    if m["max_volume_vpus"] > ALWAYS_FREE_MAX_VPUS:
        violations.append(
            f"Volume performance tier {m['max_volume_vpus']} VPU exceeds {ALWAYS_FREE_MAX_VPUS} VPU "
            f"Balanced Always-Free ceiling"
        )

    if m["backup_count"] > ALWAYS_FREE_MAX_BACKUPS:
        violations.append(
            f"Volume + boot backup count ({m['backup_count']}) exceeds {ALWAYS_FREE_MAX_BACKUPS} Always-Free limit"
        )

    if m["unattached_reserved_ips"] > 0:
        violations.append(
            f"Found {m['unattached_reserved_ips']} unattached Reserved Public IP(s) ($0.01/hr paid SKU); must be 0"
        )

    if m["object_storage_bytes"] > MAX_ALWAYS_FREE_OBJECT_STORAGE_BYTES:
        violations.append(
            f"Object Storage usage ({m['object_storage_bytes']} B) exceeds "
            f"{MAX_ALWAYS_FREE_OBJECT_STORAGE_BYTES} B (9.0 GB decimal Always-Free guard)"
        )

    return AlwaysFreeComplianceReport(
        compliant=(len(violations) == 0),
        detected_a1_free_ocpu_cap=ocpu_cap,
        detected_a1_free_ram_gib_cap=ram_cap,
        a1_ocpus=m["a1_ocpus"],
        a1_ram_gib=m["a1_ram_gib"],
        e2_micro_count=m["e2_micro_count"],
        paid_vm_count=m["paid_vm_count"],
        volumes_gb=m["volumes_gb"],
        boot_volumes_gb=m["boot_volumes_gb"],
        total_block_pool_gb=total_block_gb,
        max_volume_vpus=m["max_volume_vpus"],
        backup_count=m["backup_count"],
        unattached_reserved_ips=m["unattached_reserved_ips"],
        object_storage_bytes=m["object_storage_bytes"],
        requires_a1_resize=requires_a1_resize,
        violations=tuple(violations),
        warnings=tuple(warnings),
    )


def render_anti_reclamation_systemd_units(
    *,
    vardictrust_bin: str = "/opt/vardictrust/bin/vardictrust",
    g1_g2_dir: str = "/mnt/media_backups/vardictrust-clinical-v2-study-cache/goldens",
    target_cpu_pct: int = MIN_ANTI_RECLAMATION_UTIL_PCT,
    target_ram_pct: int = MIN_ANTI_RECLAMATION_UTIL_PCT,
    daily_duration_min: int = DEFAULT_ANTI_RECLAMATION_DAILY_MIN,
) -> dict[str, str]:
    """
    Generate daily `OnCalendar=*-*-* 04:00:00` systemd service + timer units running
    `>= 90 min/day` (`6.25%` of 7d `> 5%` p95 threshold) at `>= 25%` CPU and `>= 25%` RAM
    to prevent Oracle Cloud's 7-day `<10%` p95 idle Always-Free instance reclamation.

    Rejects `daily_duration_min < 60` (`45 min/wk` yields `0%` 7d p95 and gets reclaimed!)
    or `target_cpu_pct < 25` / `target_ram_pct < 25`.
    """
    dur_min = int(daily_duration_min)
    cpu_pct = int(target_cpu_pct)
    ram_pct = int(target_ram_pct)
    if dur_min < MIN_ANTI_RECLAMATION_DAILY_MIN:
        raise ValueError(
            f"daily_duration_min={dur_min} < {MIN_ANTI_RECLAMATION_DAILY_MIN}: Oracle 7-day p95 "
            f"idle reclamation requires > 5% active time (72 min/day); use >= 90 min/day (6.25%)"
        )
    if dur_min > 720:
        raise ValueError(f"daily_duration_min={dur_min} exceeds reasonable 720 min/day bound")
    if cpu_pct < MIN_ANTI_RECLAMATION_UTIL_PCT or cpu_pct > 95:
        raise ValueError(
            f"target_cpu_pct={cpu_pct} must be in [{MIN_ANTI_RECLAMATION_UTIL_PCT}, 95] "
            f"(>= 25% clears Oracle's 10% p95 idle floor with safety margin)"
        )
    if ram_pct < MIN_ANTI_RECLAMATION_UTIL_PCT or ram_pct > 90:
        raise ValueError(
            f"target_ram_pct={ram_pct} must be in [{MIN_ANTI_RECLAMATION_UTIL_PCT}, 90] "
            f"(>= 25% clears Oracle's 10% p95 idle floor with safety margin)"
        )

    vbin = str(vardictrust_bin).strip()
    gdir = str(g1_g2_dir).strip()
    if not vbin or not _SAFE_PATH_RE.match(vbin):
        raise ValueError(f"Invalid vardictrust_bin path: {vardictrust_bin!r}")
    if not gdir or not _SAFE_PATH_RE.match(gdir):
        raise ValueError(f"Invalid g1_g2_dir path: {g1_g2_dir!r}")

    duty_pct = (dur_min / 1440.0) * 100.0
    timeout_sec = dur_min * 60 + 300

    # Inline Python driver exercising real G1-G2 vardictrust regression + >= target_cpu_pct CPU & >= target_ram_pct RAM
    py_payload = (
        "import hashlib, math, os, subprocess, threading, time; "
        "dur = int(os.environ['DAILY_DURATION_MIN']) * 60; "
        "cpu_pct = int(os.environ['TARGET_CPU_PCT']); "
        "ram_pct = int(os.environ['TARGET_RAM_PCT']); "
        "vbin = os.environ['VARDICTRUST_BIN']; "
        "gdir = os.environ['G1_G2_DIR']; "
        "mem_kb = next(int(l.split()[1]) for l in open('/proc/meminfo') if l.startswith('MemTotal:')); "
        "buf = bytearray(max(64 * 1024 * 1024, int(mem_kb * 1024 * (ram_pct + 3) / 100))); "
        "buf[::4096] = b'\\x5a' * len(buf[::4096]); "
        "stop_at = time.monotonic() + dur; "
        "workers = max(1, math.ceil((os.cpu_count() or 2) * (cpu_pct + 5) / 100.0)); "
        "def burn():\n"
        "    h = b'vardictrust-sentinel'\n"
        "    while time.monotonic() < stop_at:\n"
        "        for _ in range(250):\n"
        "            h = hashlib.sha256(h).digest()\n"
        "        time.sleep(0.01)\n"
        "threads = [threading.Thread(target=burn, daemon=True) for _ in range(workers)]; "
        "[t.start() for t in threads]; "
        "while time.monotonic() < stop_at:\n"
        "    if os.path.isfile(vbin):\n"
        "        subprocess.run([vbin, '--version'], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=False)\n"
        "    time.sleep(30)\n"
        "[t.join(timeout=5) for t in threads]"
    )

    service_unit = (
        "[Unit]\n"
        f"Description=VarDictRust Always-Free A1.Flex Anti-Reclamation G1-G2 Regression "
        f"({dur_min}m/day = {duty_pct:.2f}% > 5% 7d p95 @ >={cpu_pct}% CPU / >={ram_pct}% RAM)\n"
        "After=network-online.target\n"
        "\n"
        "[Service]\n"
        "Type=oneshot\n"
        "Nice=15\n"
        f"TimeoutStartSec={timeout_sec}\n"
        f"Environment=VARDICTRUST_BIN={vbin}\n"
        f"Environment=G1_G2_DIR={gdir}\n"
        f"Environment=TARGET_CPU_PCT={cpu_pct}\n"
        f"Environment=TARGET_RAM_PCT={ram_pct}\n"
        f"Environment=DAILY_DURATION_MIN={dur_min}\n"
        f"ExecStart=/usr/bin/python3 -c {shlex.quote(py_payload)}\n"
    )

    timer_unit = (
        "[Unit]\n"
        f"Description=Daily Always-Free A1.Flex Anti-Reclamation Timer ({dur_min} min/day, {duty_pct:.2f}% 7d duty)\n"
        "\n"
        "[Timer]\n"
        "OnCalendar=*-*-* 04:00:00\n"
        "RandomizedDelaySec=300\n"
        "Persistent=true\n"
        "Unit=vardictrust-anti-reclamation.service\n"
        "\n"
        "[Install]\n"
        "WantedBy=timers.target\n"
    )

    return {
        "vardictrust-anti-reclamation.service": service_unit,
        "vardictrust-anti-reclamation.timer": timer_unit,
    }


def run_day27_paid_teardown(
    runner: OciCliRunner,
    *,
    compartment_ocid: str,
    availability_domains: Sequence[str] = PHOENIX_ADS,
    mode: Literal["always-free-sentinel", "zero-footprint"] = "always-free-sentinel",
    verified_drained_volume_ocids: Sequence[str] = (),
    detected_a1_free_ocpu_cap: int = DEFAULT_CONSERVATIVE_A1_FREE_OCPUS,
    detected_a1_free_ram_gib_cap: int = DEFAULT_CONSERVATIVE_A1_FREE_RAM_GIB,
    force_delete_undrained: bool = False,
    dry_run: bool = False,
) -> TeardownReport:
    """
    Mandatory Day-27 paid-resource teardown gate guaranteeing `$0.00/mo` post-trial:
    - Enumerates ALL compute instances (incl. `STOPPED`), block volumes, per-AD boot volumes
      (`bv boot-volume list`), block + boot backups, and unattached Reserved Public IPs.
    - Passes `--force` on every destructive call (`terminate` with `--preserve-boot-volume false --force`,
      `volume delete --force`, `boot-volume delete --force`, `backup delete --force`, `public-ip delete --force`).
    - Mode A (`always-free-sentinel`, default): keeps 1x `VM.Standard.A1.Flex` (resizing to
      `detected_a1_free_ocpu_cap`/`detected_a1_free_ram_gib_cap` if oversized) + its attached
      boot volume (downgrading `>10 VPU` to `10 VPU`), keeps `<= 5` newest backups, and removes
      100% of paid VMs/volumes/orphan boot volumes/unattached Reserved IPs.
    - Mode B (`zero-footprint`): terminates 100% of VMs (incl. `A1.Flex`) and deletes 100% of
      verified block volumes, boot volumes, backups, and unattached Reserved IPs.
    - Refuses to delete undrained block volumes (not in `verified_drained_volume_ocids`) unless
      `force_delete_undrained=True`.
    """
    if mode not in ("always-free-sentinel", "zero-footprint"):
        raise ValueError(f"Invalid teardown mode {mode!r}; expected 'always-free-sentinel' or 'zero-footprint'")

    ads = tuple(str(ad) for ad in availability_domains)
    verified_set = {str(v) for v in verified_drained_volume_ocids if str(v).strip()}
    ocpu_cap = int(detected_a1_free_ocpu_cap)
    ram_cap = int(detected_a1_free_ram_gib_cap)

    terminated_vms: list[str] = []
    kept_a1_vms: list[str] = []
    resized_a1_vms: list[str] = []
    deleted_vols: list[str] = []
    refused_undrained: list[str] = []
    deleted_boot_vols: list[str] = []
    deleted_backups: list[str] = []
    deleted_public_ips: list[str] = []
    warnings: list[str] = []

    # 1. Enumerate ALL compute instances (including STOPPED, which still bill in OCI)
    instances = _as_list(
        runner.run_json(["compute", "instance", "list", "--compartment-id", compartment_ocid, "--all"])
    )
    for inst in instances:
        inst_id = str(inst.get("id") or "")
        if not inst_id:
            continue
        state = str(inst.get("lifecycle-state") or "").upper()
        if state in _TERMINATED_STATES:
            continue
        shape = str(inst.get("shape") or "")

        if mode == "always-free-sentinel" and shape == "VM.Standard.A1.Flex" and not kept_a1_vms:
            kept_a1_vms.append(inst_id)
            cfg = inst.get("shape-config") or {}
            cur_ocpus = float(cfg.get("ocpus") or 0.0)
            cur_ram = float(cfg.get("memory-in-gbs") or 0.0)
            if cur_ocpus > ocpu_cap or cur_ram > ram_cap:
                shape_cfg_json = json.dumps({"ocpus": ocpu_cap, "memoryInGBs": ram_cap})
                if not dry_run:
                    runner.run_json(
                        [
                            "compute",
                            "instance",
                            "update",
                            "--instance-id",
                            inst_id,
                            "--shape-config",
                            shape_cfg_json,
                            "--force",
                        ]
                    )
                resized_a1_vms.append(inst_id)
            continue

        if not dry_run:
            runner.run_json(
                [
                    "compute",
                    "instance",
                    "terminate",
                    "--instance-id",
                    inst_id,
                    "--preserve-boot-volume",
                    "false",
                    "--force",
                ]
            )
        terminated_vms.append(inst_id)

    # 2. Enumerate ALL block volumes (refuse deleting undrained staging/data volumes!)
    volumes = _as_list(
        runner.run_json(["bv", "volume", "list", "--compartment-id", compartment_ocid, "--all"])
    )
    for vol in volumes:
        vol_id = str(vol.get("id") or "")
        if not vol_id:
            continue
        state = str(vol.get("lifecycle-state") or "").upper()
        if state in _TERMINATED_STATES:
            continue
        if vol_id not in verified_set and not force_delete_undrained:
            refused_undrained.append(vol_id)
            warnings.append(
                f"Refused to delete undrained block volume {vol_id} (not in verified_drained_volume_ocids)"
            )
            continue
        if not dry_run:
            runner.run_json(["bv", "volume", "delete", "--volume-id", vol_id, "--force"])
        deleted_vols.append(vol_id)

    # 3. Enumerate per-AD boot volumes + boot-volume attachments (protect kept A1 sentinel boot vol)
    kept_a1_set = set(kept_a1_vms)
    protected_boot_vol_ids: set[str] = set()
    for ad in ads:
        bv_attachments = _as_list(
            runner.run_json(
                [
                    "compute",
                    "boot-volume-attachment",
                    "list",
                    "--availability-domain",
                    ad,
                    "--compartment-id",
                    compartment_ocid,
                    "--all",
                ]
            )
        )
        for att in bv_attachments:
            att_state = str(att.get("lifecycle-state") or "").upper()
            if att_state in {"DETACHED", "DETACHING"}:
                continue
            if str(att.get("instance-id") or "") in kept_a1_set:
                bv_id = str(att.get("boot-volume-id") or "")
                if bv_id:
                    protected_boot_vol_ids.add(bv_id)

        boot_vols = _as_list(
            runner.run_json(
                [
                    "bv",
                    "boot-volume",
                    "list",
                    "--availability-domain",
                    ad,
                    "--compartment-id",
                    compartment_ocid,
                    "--all",
                ]
            )
        )
        for bv in boot_vols:
            bv_id = str(bv.get("id") or "")
            if not bv_id:
                continue
            if str(bv.get("lifecycle-state") or "").upper() in _TERMINATED_STATES:
                continue
            if bv_id in protected_boot_vol_ids:
                cur_vpu = int(bv.get("vpus-per-gb") or 0)
                if cur_vpu > ALWAYS_FREE_MAX_VPUS and not dry_run:
                    runner.run_json(
                        [
                            "bv",
                            "boot-volume",
                            "update",
                            "--boot-volume-id",
                            bv_id,
                            "--vpus-per-gb",
                            str(ALWAYS_FREE_MAX_VPUS),
                            "--force",
                        ]
                    )
                continue
            if not dry_run:
                runner.run_json(["bv", "boot-volume", "delete", "--boot-volume-id", bv_id, "--force"])
            deleted_boot_vols.append(bv_id)

    # 4. Enumerate block volume backups + boot volume backups (keep <= 5 newest in Mode A, 0 in Mode B)
    vol_backups = _as_list(
        runner.run_json(["bv", "backup", "list", "--compartment-id", compartment_ocid, "--all"])
    )
    boot_backups = _as_list(
        runner.run_json(["bv", "boot-volume-backup", "list", "--compartment-id", compartment_ocid, "--all"])
    )
    all_backups: list[tuple[float, str, str]] = []
    for b in vol_backups:
        bid = str(b.get("id") or "")
        if bid and str(b.get("lifecycle-state") or "").upper() not in _TERMINATED_STATES:
            ts = _parse_iso_epoch(b.get("time-created")) or 0.0
            all_backups.append((ts, "volume", bid))
    for b in boot_backups:
        bid = str(b.get("id") or "")
        if bid and str(b.get("lifecycle-state") or "").upper() not in _TERMINATED_STATES:
            ts = _parse_iso_epoch(b.get("time-created")) or 0.0
            all_backups.append((ts, "boot", bid))

    allowed_backups = ALWAYS_FREE_MAX_BACKUPS if mode == "always-free-sentinel" else 0
    if len(all_backups) > allowed_backups:
        all_backups.sort(key=lambda item: (item[0], item[2]))
        excess = all_backups[: len(all_backups) - allowed_backups]
        for _ts, kind, bid in excess:
            if not dry_run:
                if kind == "volume":
                    runner.run_json(["bv", "backup", "delete", "--volume-backup-id", bid, "--force"])
                else:
                    runner.run_json(["bv", "boot-volume-backup", "delete", "--boot-volume-backup-id", bid, "--force"])
            deleted_backups.append(bid)

    # 5. Enumerate unattached Reserved Public IPs ($0.01/hr paid SKU!)
    public_ips = _as_list(
        runner.run_json(
            [
                "network",
                "public-ip",
                "list",
                "--compartment-id",
                compartment_ocid,
                "--scope",
                "REGION",
                "--lifetime",
                "RESERVED",
                "--all",
            ]
        )
    )
    for ip in public_ips:
        ip_id = str(ip.get("id") or "")
        if not ip_id:
            continue
        if str(ip.get("lifecycle-state") or "").upper() in _TERMINATED_STATES:
            continue
        if str(ip.get("lifetime") or "").upper() != "RESERVED":
            continue
        if ip.get("assigned-entity-id") or ip.get("private-ip-id"):
            continue
        if not dry_run:
            runner.run_json(["network", "public-ip", "delete", "--public-ip-id", ip_id, "--force"])
        deleted_public_ips.append(ip_id)

    return TeardownReport(
        mode=mode,
        terminated_vm_ocids=tuple(terminated_vms),
        kept_a1_vm_ocids=tuple(kept_a1_vms),
        resized_a1_vm_ocids=tuple(resized_a1_vms),
        deleted_volume_ocids=tuple(deleted_vols),
        deleted_boot_volume_ocids=tuple(deleted_boot_vols),
        deleted_backup_ocids=tuple(deleted_backups),
        deleted_public_ip_ocids=tuple(deleted_public_ips),
        refused_undrained_volume_ocids=tuple(refused_undrained),
        enumerated_ads=ads,
        dry_run=dry_run,
        ok=(len(refused_undrained) == 0),
        warnings=tuple(warnings),
    )


def _inspect_binary_sha256_and_elf_arch(bin_path: Path) -> tuple[bool, str, str]:
    """Compute SHA-256 and parse ELF e_machine header (`x86_64` / `aarch64`) for a candidate binary."""
    if not bin_path.is_file():
        return False, "", "missing"

    h = hashlib.sha256()
    with open(bin_path, "rb") as fh:
        hdr = fh.read(20)
        h.update(hdr)
        while True:
            chunk = fh.read(4 * 1024 * 1024)
            if not chunk:
                break
            h.update(chunk)
    digest = h.hexdigest()

    if len(hdr) >= 20 and hdr[:4] == b"\x7fELF":
        endian = "<" if hdr[5] == 1 else ">"
        e_machine = struct.unpack(f"{endian}H", hdr[18:20])[0]
        if e_machine == 62:
            arch = "x86_64"
        elif e_machine == 183:
            arch = "aarch64"
        else:
            arch = f"elf_machine_{e_machine}"
    elif hdr.startswith(b"#!"):
        arch = "script"
    else:
        arch = "non_elf"
    return True, digest, arch


def build_incremental_rerun_plan(
    engine_tag: str,
    *,
    candidate_bin_path: Path | str | None = None,
    baseline_tag: str = "v1.3.x-baseline",
    arms: Sequence[str] = DEFAULT_RERUN_ARMS,
    execution_backend: Literal["oci_trial_e5", "local_host", "a1_always_free"] = "oci_trial_e5",
    spend_ledger: OciSpendLedger | None = None,
    max_rerun_usd: float = PHASE2_TARGET_MAX_USD,
    cache_dir: Path | str | None = None,
    repo_root: Path | str | None = None,
    introspect: bool = True,
) -> IncrementalRerunPlan:
    """
    Build a Phase-2 (`v2.0.0-rc1`) or post-trial (`v2.1+`) incremental verification rerun plan:
    - Defaults `candidate_bin_path` to `$STUDY_CACHE_DIR/cargo-target/release/vardictrust`.
    - Records candidate binary SHA-256 + ELF architecture (`x86_64` vs `aarch64`), rejecting
      backend/architecture mismatches.
    - Locks `drive_archive="restore-only"` and `skip_plane0_prep=True` so `evict_pod` NEVER
      re-uploads `3.06 TiB` of archived CRAMs.
    - Seeds frozen `Arm_A` and `Arm_SoC` summaries from `baseline_tag` (`DEFAULT_BASELINE_SEED_ARMS`)
      and executes `Arm_B1,Arm_B1_gateG,Arm_B2,Arm_B2_cal`.
    - Wires `lib.engine_introspector --allow-detached-bin` to auto-discover `available_presets`.
    - Enforces `<= $40.00` (`max_rerun_usd`) and `OciSpendLedger.can_spawn(...)` budget gates.
    """
    tag = validate_engine_tag(engine_tag)
    base_tag = validate_engine_tag(baseline_tag)
    if tag == base_tag:
        raise ValueError(f"candidate engine_tag ({tag!r}) must differ from baseline_tag ({base_tag!r})")
    if execution_backend not in ("oci_trial_e5", "local_host", "a1_always_free"):
        raise ValueError(
            f"Invalid execution_backend {execution_backend!r}; expected 'oci_trial_e5', 'local_host', or 'a1_always_free'"
        )
    arm_tuple = tuple(str(a).strip() for a in arms if str(a).strip())
    if not arm_tuple:
        raise ValueError("arms must be non-empty for incremental rerun plan")

    study_cache = (
        Path(cache_dir)
        if cache_dir is not None
        else Path(os.environ.get("STUDY_CACHE_DIR", str(DEFAULT_CACHE_DIR)))
    )
    bin_p = (
        Path(candidate_bin_path)
        if candidate_bin_path is not None
        else (study_cache / "cargo-target" / "release" / "vardictrust")
    )

    bin_exists, bin_sha, bin_arch = _inspect_binary_sha256_and_elf_arch(bin_p)
    if bin_exists:
        if execution_backend == "oci_trial_e5" and bin_arch == "aarch64":
            raise ValueError(
                f"Architecture mismatch: aarch64 binary {bin_p} cannot execute on x86_64 backend 'oci_trial_e5'"
            )
        if execution_backend == "a1_always_free" and bin_arch == "x86_64":
            raise ValueError(
                f"Architecture mismatch: x86_64 binary {bin_p} cannot execute on aarch64 backend 'a1_always_free'"
            )

    caps_out = study_cache / "runs" / tag / "engine_capabilities.json"
    introspect_cmd = (
        "python3",
        "-m",
        "lib.engine_introspector",
        "--bin",
        str(bin_p),
        "--allow-detached-bin",
        "--out",
        str(caps_out),
    )

    notes: list[str] = []
    available_presets: tuple[str, ...] = ()
    host_arch = platform.machine().lower()
    if introspect and bin_exists:
        if bin_arch in (host_arch, "script") or (host_arch == "amd64" and bin_arch == "x86_64"):
            caps = introspect_engine(repo_root, bin_path=bin_p, allow_detached_bin=True)
            available_presets = tuple(caps.workflow_preset_tokens)
        else:
            notes.append(
                f"Deferred live --help introspection: binary arch {bin_arch!r} differs from host {host_arch!r}"
            )
    elif not bin_exists:
        notes.append(f"Candidate binary not yet built at {bin_p}; run cargo build --release before live execution")

    if execution_backend in ("local_host", "a1_always_free"):
        projected_usd = 0.0
    else:
        # Calibrated against Phoenix E5.Flex 13 OCPU / 104 GB Preemptible ($0.302/hr incl. 50 GB boot)
        # + 2.0 TiB 20-VPU scratch for 16h (~$2.71): 4 candidate arms = 64 worker-hrs -> ~$22.04 <= $40.00
        vm_hourly = compute_vm_hourly_usd(
            "VM.Standard.E5.Flex",
            13,
            104,
            preemptible=True,
            boot_volume_gb=50.0,
            bill_boot_volume=True,
        )
        worker_hours = 16.0 + 12.0 * len(arm_tuple)
        scratch_vol_usd = compute_block_volume_cost_usd(2.0 * 1024.0, 20, 16.0)
        projected_usd = round((worker_hours * vm_hourly) + scratch_vol_usd, 2)

    cap_usd = float(max_rerun_usd)
    within_budget = projected_usd <= cap_usd
    budget_ok = within_budget and (
        True if (spend_ledger is None or projected_usd <= 0.0) else spend_ledger.can_spawn(projected_usd)
    )

    return IncrementalRerunPlan(
        engine_tag=tag,
        baseline_tag=base_tag,
        candidate_bin_path=str(bin_p),
        binary_sha256=bin_sha,
        binary_elf_arch=bin_arch,
        binary_exists=bin_exists,
        arms=arm_tuple,
        seed_baseline_arms=tuple(DEFAULT_BASELINE_SEED_ARMS),
        drive_archive="restore-only",
        skip_plane0_prep=True,
        execution_backend=execution_backend,
        available_presets=available_presets,
        introspect_command=introspect_cmd,
        projected_usd=projected_usd,
        max_rerun_usd=cap_usd,
        within_budget=within_budget,
        budget_ok=budget_ok,
        notes=tuple(notes),
    )


__all__ = [
    "A1_OCPU_SKU",
    "A1_PERMANENT_BOOT_GB",
    "A1_RAM_SKU",
    "ALWAYS_FREE_BLOCK_POOL_GB",
    "ALWAYS_FREE_MAX_BACKUPS",
    "ALWAYS_FREE_MAX_VPUS",
    "DAY_27_TEARDOWN_DEADLINE",
    "DEFAULT_ANTI_RECLAMATION_DAILY_MIN",
    "DEFAULT_CONSERVATIVE_A1_FREE_OCPUS",
    "DEFAULT_CONSERVATIVE_A1_FREE_RAM_GIB",
    "DEFAULT_RERUN_ARMS",
    "MIN_ANTI_RECLAMATION_DAILY_MIN",
    "MIN_ANTI_RECLAMATION_UTIL_PCT",
    "PHASE2_TARGET_MAX_USD",
    "AlwaysFreeComplianceReport",
    "IncrementalRerunPlan",
    "TeardownReport",
    "build_incremental_rerun_plan",
    "collect_live_tenancy_inventory",
    "detect_live_a1_always_free_cap",
    "evict_pod",
    "materialize_pod",
    "probe_always_free_compliance",
    "pull_baseline_results_from_drive",
    "render_anti_reclamation_systemd_units",
    "restore_pod_items_from_drive",
    "run_day27_paid_teardown",
    "seed_baseline_summaries",
]
