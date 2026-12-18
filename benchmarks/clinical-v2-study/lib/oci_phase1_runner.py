#!/usr/bin/env python3
"""
Preemptible-Only Live OCI Phase-1 Provisioner & Preemption-Resilient Supervisor
for the VarDictRust clinical-v2-study.

Design invariants:
- ZERO `import oci` SDK dependency: all OCI calls go through `lib.oci_control_plane.OciCliRunner`
  and battle-tested helpers from `lib.oci_smoke_runner`.
- STRICT PREEMPTIBLE-ONLY MAJOR COMPUTE (`preemptible_only=True` default): every major compute
  worker (Wave-0 `p0_bootstrap` and Wave-1 `w1..w4`) MUST launch with
  `--preemptible-instance-config '{"preemptionAction":{"type":"TERMINATE","preserveBootVolume":false}}'`
  (`-50%` compute rate, zero orphan boot volumes). Only the tiny `1 OCPU / 4 GB` Head drain VM
  (`$0.038/hr`) runs On-Demand.
- VM-FIRST, VOLUME-SECOND PLACEMENT: launches the Preemptible worker VM FIRST across Phoenix
  ADs (`PHX-AD-2 -> PHX-AD-3 -> PHX-AD-1`) and `x86_64` Flex shapes (`E5.Flex -> Standard3.Flex ->
  E3.Flex`) with `--no-retry` and `65s` inter-candidate spacing (respecting OCI's `1/65s`
  Free-Trial `LaunchInstance` bucket and spending `$0.00` on failed probes), and ONLY THEN
  creates & attaches the `20-VPU` Block Volume in the exact `chosen_ad` where the VM landed.
- BIND-MOUNTED BLOCK VOLUME STORAGE: bind-mounts `{prestage,runs,goldens,tmp,docker-data-root,
  ncbi,hts_ref_cache}` from the attached `20-VPU` Block Volume onto `$STUDY_CACHE_DIR/<subdir>`
  so heavy CRAMs, BWA indexes, and Docker layers never fill the `50 GB` boot disk and never
  shadow `conda-cli`, `oci-venv`, or the `0700` RAM `tmpfs` `xdg_config/rclone`.
- AUTOMATIC PREEMPTION RECOVERY: if OCI reclaims a Preemptible worker mid-chain, its `20-VPU`
  Block Volume survives intact; the home supervisor downgrades it `20 -> 0 VPU`, acquires a
  replacement Preemptible worker in `volume_ad`, upgrades `0 -> 20 VPU`, re-attaches without
  reformatting (`format_ext4=False`), purges `*.part*`/`*.aria2`/`prestage/tmp/*`, and resumes.
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass
import fcntl
import json
import os
from pathlib import Path
import re
import secrets
import shlex
import subprocess
import sys
import tarfile
import time
from typing import Any, Callable, Mapping, Sequence

_STUDY_DIR = Path(__file__).resolve().parent.parent
if str(_STUDY_DIR) not in sys.path:
    sys.path.insert(0, str(_STUDY_DIR))

from lib._conveyor import (  # noqa: E402
    DEFAULT_CACHE_DIR,
    DEFAULT_MANIFEST,
    REPO_ROOT,
    resolve_cache_paths,
    validate_media_backups_path,
)
from lib.cohort_stager import is_pod_completed_and_harvested  # noqa: E402
from lib.drive_archive import (  # noqa: E402
    DEFAULT_RCLONE_REMOTE,
    DEFAULT_REMOTE_PREFIX,
    RollingUploadLedger,
    _resolve_rclone_bin,
    resolve_rclone_config_path,
)
from lib.hypothesis_probes import run_hypothesis_probes  # noqa: E402
from lib.modal_plane0_burst import REF_PROVENANCE, redact_secret_text  # noqa: E402
from lib.oci_always_free_drain import (  # noqa: E402
    CoordinatedUploadLedger,
    run_priority0_fast_handoff,
)
from lib.oci_colocated_orchestrator import (  # noqa: E402
    ALL_COMPUTE_PODS,
    PILOT_PODS,
    _HG002_2X250_GIAB_S3_URLS,
    _remap_and_sanitize_oci_references,
    assert_pilot_gate_g_locked,
    build_global_plane2a_plan,
    handoff_completed_worker_to_drain,
    plan_p0_and_scratch_g4_bootstrap,
    run_global_plane2a_live,
)
from lib.oci_control_plane import (  # noqa: E402
    DEFAULT_PHOENIX_X86_64_IMAGE_OCID,
    MAX_OCI_BUDGET_USD,
    OCI_SHAPE_PRICING,
    PHOENIX_ADS,
    OciCliRunner,
    OciInfraManifest,
    OciSpendLedger,
    compute_vm_hourly_usd,
    enforce_zero_true_spend_guard,
    load_oci_infra_manifest,
    scale_block_volume_vpu,
)
from lib.oci_smoke_runner import (  # noqa: E402
    _STUDY_SYNC_ENTRIES,
    _TERMINATED_STATES,
    _as_list,
    _attach_paravirtualized_volume,
    _detach_volume_and_wait,
    _extract_data_dict,
    _find_existing_running_head_vm,
    _is_oci_capacity_or_preemptible_error,
    _launch_oci_vm,
    _poll_instance_terminated,
    _poll_volume_attachment_detached,
    _resolve_instance_ips,
    _run_ssh,
    _ssh_base_cmd,
    _stream_tar_gz_b64_to_vm,
    _tar_gz_b64_entries,
    _terminate_instance_and_wait,
    _wait_for_ssh_and_cloud_init,
    _wait_for_volume_available,
    resolve_object_storage_config,
)
from lib.oci_vm_bootstrap import (  # noqa: E402
    MAX_WORKER_DEADMAN_SEC,
    PINNED_OCI_CONTAINER_IMAGES,
    REMOTE_TMPFS_RCLONE_CONF,
    push_rclone_conf_and_ledgers_to_vm_tmpfs,
    render_worker_cloud_init,
)
from lib.resource_governor import CheckpointLedger  # noqa: E402

PREEMPTIBLE_ONLY_DEFAULT: bool = True
PHASE1_WORKER_BOOT_GB: int = 50
PHASE1_INTER_CANDIDATE_SLEEP_SEC: float = 65.0
PHASE1_REMOTE_CACHE_DIR: str = "/mnt/media_backups/vardictrust-clinical-v2-study-cache"
PHASE1_REMOTE_REPO_STUDY_DIR: str = f"{PHASE1_REMOTE_CACHE_DIR}/repo/benchmarks/clinical-v2-study"
PHASE1_BOOTSTRAP_ARCHIVE_REL: str = "_oci_bootstrap/binaries_and_gate_g.tar.zst"
PHASE1_ENGINE_TAG_DEFAULT: str = "v1.3.x-baseline"
MAX_CONCURRENT_PHASE1_WORKERS: int = 11
DISCOVERED_SPOT_CAP_TTL_SEC: float = 1800.0
ZERO_SPEND_GUARD_INTERVAL_SEC: float = 1800.0

# Per-AD compute shape ceilings (verified via `oci limits value list --service-name compute`)
_PER_AD_SHAPE_SPECS: tuple[tuple[str, int, int, int], ...] = (
    # (shape, max_ocpus_per_ad, target_mem_gbs, min_usable_ocpus)
    ("VM.Standard.E5.Flex", 13, 104, 2),
    ("VM.Standard3.Flex", 10, 96, 2),
    ("VM.Standard.E3.Flex", 16, 96, 2),
)

# Adaptive 4-rung Preemptible sizing ladder (None = full available AD OCPU pool >= 8)
_PREEMPTIBLE_SIZING_RUNGS: tuple[tuple[int | None, int | None, int], ...] = (
    # (target_ocpus, target_mem_gbs, min_avail_ocpus)
    (None, None, 8),   # Rung 1: full-AD Spot (12-13 E5 / 10 Std3 / 16 E3)
    (7, 56, 7),        # Rung 2: Trial-7 Spot (fits <=8 OCPU total alongside 1-OCPU Head)
    (4, 32, 4),        # Rung 3: Parallel-4 Spot (8 vCPU / 32 GB, multiple VMs per AD)
    (2, 16, 2),        # Rung 4: Compact-2 Spot (4 vCPU / 16 GB, max parallel Spot density)
)

_ALWAYS_FREE_SHAPES: frozenset[str] = frozenset({"VM.Standard.A1.Flex", "VM.Standard.E2.1.Micro"})


@dataclass(frozen=True)
class Phase1WorkerSpec:
    """Declarative specification for one Phase-1 Preemptible worker wave."""

    worker_id: str
    wave: int
    pods: tuple[str, ...]
    volume_gbs: int
    volume_role: str
    preferred_ad: str
    estimated_hours: float
    unseen_soc: bool = False
    pending_p1_only: bool = False
    runtime_max_sec: int = MAX_WORKER_DEADMAN_SEC
    min_ram_gbs: int = 32
    preferred_ram_gbs: int = 96


WAVE0_P0_SPEC: Phase1WorkerSpec = Phase1WorkerSpec(
    worker_id="p0_bootstrap",
    wave=0,
    pods=("P0",),
    volume_gbs=200,
    volume_role="p0_refs",
    preferred_ad="JkfB:PHX-AD-2",
    estimated_hours=1.5,
    unseen_soc=False,
    pending_p1_only=False,
    runtime_max_sec=21600,
)

# 11 maximal retention-safe parallel Spot work-units distributed round-robin across Phoenix ADs
WAVE1_WORKER_SPECS: tuple[Phase1WorkerSpec, ...] = (
    Phase1WorkerSpec(
        worker_id="w01_pilot",
        wave=1,
        pods=("P1", "P2", "P3", "P4a"),
        volume_gbs=1100,
        volume_role="staging",
        preferred_ad="JkfB:PHX-AD-2",
        estimated_hours=16.0,
        unseen_soc=False,
        pending_p1_only=True,
    ),
    Phase1WorkerSpec(
        worker_id="w02_p4b",
        wave=1,
        pods=("P4b",),
        volume_gbs=350,
        volume_role="staging",
        preferred_ad="JkfB:PHX-AD-3",
        estimated_hours=4.0,
    ),
    Phase1WorkerSpec(
        worker_id="w03_p5",
        wave=1,
        pods=("P5a", "P5b"),
        volume_gbs=650,
        volume_role="staging",
        preferred_ad="JkfB:PHX-AD-1",
        estimated_hours=8.0,
    ),
    Phase1WorkerSpec(
        worker_id="w04_soc_p6",
        wave=1,
        pods=("P6a", "P6b"),
        volume_gbs=650,
        volume_role="staging",
        preferred_ad="JkfB:PHX-AD-2",
        estimated_hours=9.0,
        unseen_soc=True,
        min_ram_gbs=56,
        preferred_ram_gbs=128,
    ),
    Phase1WorkerSpec(
        worker_id="w05_soc_p7",
        wave=1,
        pods=("P7",),
        volume_gbs=600,
        volume_role="staging",
        preferred_ad="JkfB:PHX-AD-3",
        estimated_hours=7.5,
        unseen_soc=True,
        min_ram_gbs=56,
        preferred_ram_gbs=128,
    ),
    Phase1WorkerSpec(
        worker_id="w06_p8a",
        wave=1,
        pods=("P8a",),
        volume_gbs=650,
        volume_role="staging",
        preferred_ad="JkfB:PHX-AD-1",
        estimated_hours=7.0,
    ),
    Phase1WorkerSpec(
        worker_id="w07_p8b",
        wave=1,
        pods=("P8b",),
        volume_gbs=400,
        volume_role="staging",
        preferred_ad="JkfB:PHX-AD-2",
        estimated_hours=4.5,
    ),
    Phase1WorkerSpec(
        worker_id="w08_p8c",
        wave=1,
        pods=("P8c",),
        volume_gbs=600,
        volume_role="staging",
        preferred_ad="JkfB:PHX-AD-3",
        estimated_hours=6.5,
    ),
    Phase1WorkerSpec(
        worker_id="w09_p9",
        wave=1,
        pods=("P9",),
        volume_gbs=450,
        volume_role="staging",
        preferred_ad="JkfB:PHX-AD-1",
        estimated_hours=4.5,
    ),
    Phase1WorkerSpec(
        worker_id="w10_p10a",
        wave=1,
        pods=("P10a",),
        volume_gbs=350,
        volume_role="staging",
        preferred_ad="JkfB:PHX-AD-2",
        estimated_hours=4.0,
    ),
    Phase1WorkerSpec(
        worker_id="w11_p10b",
        wave=1,
        pods=("P10b",),
        volume_gbs=450,
        volume_role="staging",
        preferred_ad="JkfB:PHX-AD-3",
        estimated_hours=5.0,
    ),
)


def _atomic_write_json(path: Path, payload: Mapping[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f".{path.name}.tmp.{os.getpid()}.{secrets.token_hex(4)}")
    tmp.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    os.replace(tmp, path)


def load_phase1_state(state_path: Path) -> dict[str, Any]:
    if not state_path.is_file():
        return {"schema_version": 1, "workers": {}, "head": {}, "gate_g_locked": False, "global_plane2a_done": False}
    try:
        data = json.loads(state_path.read_text(encoding="utf-8"))
        if isinstance(data, dict):
            data.setdefault("workers", {})
            data.setdefault("head", {})
            return data
    except (OSError, ValueError):
        pass
    return {"schema_version": 1, "workers": {}, "head": {}, "gate_g_locked": False, "global_plane2a_done": False}


def save_phase1_state(state_path: Path, state: Mapping[str, Any]) -> None:
    validate_media_backups_path(state_path, label="oci_phase1_state_path")
    out = dict(state)
    out["updated_epoch"] = round(time.time(), 3)
    _atomic_write_json(state_path, out)


def _summarize_oci_service_error(exc: Exception) -> str:
    """Extract verbatim OCI ServiceError status/code/message without truncating before `message`."""
    raw = redact_secret_text(str(exc)).strip()
    m_start = raw.find("{")
    m_end = raw.rfind("}")
    if m_start != -1 and m_end > m_start:
        try:
            obj = json.loads(raw[m_start : m_end + 1])
            if isinstance(obj, Mapping):
                status = obj.get("status")
                code = obj.get("code")
                msg = obj.get("message")
                if code or msg:
                    return f"status={status} code={code} message={msg}"
        except ValueError:
            pass
    # Regex fallback for partially truncated ServiceError text
    code_m = re.search(r'"code"\s*:\s*"([^"]+)"', raw)
    msg_m = re.search(r'"message"\s*:\s*"([^"]+)"', raw)
    st_m = re.search(r'"status"\s*:\s*(\d+)', raw)
    if code_m or msg_m:
        return (
            f"status={st_m.group(1) if st_m else '?'} "
            f"code={code_m.group(1) if code_m else '?'} "
            f"message={msg_m.group(1) if msg_m else raw[-240:]}"
        )
    if len(raw) <= 460:
        return raw
    return f"{raw[:200]} ... {raw[-240:]}"


def assert_only_head_is_on_demand(
    oci_runner: OciCliRunner,
    compartment_ocid: str,
) -> dict[str, Any]:
    """
    Fail-closed live compartment invariant verifier: ONLY the tiny drain head VM
    (`vardictrust_role == "drain_head"` with `<= 2` OCPUs) or Always-Free shapes
    (`VM.Standard.A1.Flex`, `VM.Standard.E2.1.Micro`) may run without `preemptible-instance-config`.
    """
    if oci_runner.dry_run:
        return {"ok": True, "checked": 0, "preemptible_workers": 0, "head_on_demand": 0}
    instances = _as_list(
        oci_runner.run_json(["compute", "instance", "list", "--compartment-id", compartment_ocid, "--all"])
    )
    preempt_count = 0
    head_od_count = 0
    violations: list[str] = []
    for inst in instances:
        state = str(inst.get("lifecycle-state") or "").upper()
        if state in _TERMINATED_STATES:
            continue
        p_cfg = inst.get("preemptible-instance-config")
        if p_cfg is not None:
            preempt_count += 1
            continue
        shape = str(inst.get("shape") or "").strip()
        if shape in _ALWAYS_FREE_SHAPES:
            continue
        tags = inst.get("freeform-tags") if isinstance(inst.get("freeform-tags"), Mapping) else {}
        role = str(tags.get("vardictrust_role") or "").strip()
        cfg = inst.get("shape-config") if isinstance(inst.get("shape-config"), Mapping) else {}
        ocpus = float(cfg.get("ocpus") or 1.0)
        if role == "drain_head" and ocpus <= 2.0:
            head_od_count += 1
            continue
        violations.append(
            f"{inst.get('display-name') or inst.get('id')} ({shape}, {ocpus} OCPU, role={role!r}, state={state})"
        )
    if violations:
        raise RuntimeError(
            "Non-Head On-Demand compute instance(s) detected in compartment "
            "(only tiny drain_head <=2 OCPU may be On-Demand): " + "; ".join(violations)
        )
    return {
        "ok": True,
        "checked": len(instances),
        "preemptible_workers": preempt_count,
        "head_on_demand": head_od_count,
    }


def collect_active_ocpus_by_ad_shape(
    oci_runner: OciCliRunner,
    compartment_ocid: str,
) -> dict[tuple[str, str], int]:
    """Count currently active (non-TERMINATED/TERMINATING) OCPUs per (availability_domain, shape)."""
    instances = _as_list(
        oci_runner.run_json(["compute", "instance", "list", "--compartment-id", compartment_ocid, "--all"])
    )
    usage: dict[tuple[str, str], int] = {}
    for inst in instances:
        state = str(inst.get("lifecycle-state") or "").upper()
        if state in _TERMINATED_STATES:
            continue
        ad = str(inst.get("availability-domain") or "").strip()
        shape = str(inst.get("shape") or "").strip()
        if not ad or not shape:
            continue
        cfg = inst.get("shape-config") if isinstance(inst.get("shape-config"), Mapping) else {}
        ocpus = int(round(float(cfg.get("ocpus") or 1)))
        key = (ad, shape)
        usage[key] = usage.get(key, 0) + max(1, ocpus)
    return usage


def _active_discovered_spot_cap(
    raw_cap: Any,
    *,
    now_epoch: float | None = None,
    ttl_sec: float = DISCOVERED_SPOT_CAP_TTL_SEC,
) -> dict[str, int]:
    """
    Return cached `(max_ocpus, max_mem_gbs)` cap ONLY while younger than `ttl_sec` (default 30m),
    so pending PAYG account upgrades automatically re-probe full-AD Rung 1 (`10-16 OCPU / 96-128 GB`).
    """
    if not isinstance(raw_cap, Mapping):
        return {}
    if raw_cap.get("max_ocpus") is None or raw_cap.get("discovered_at_epoch") is None:
        return {}
    now = time.time() if now_epoch is None else float(now_epoch)
    try:
        discovered_at = float(raw_cap["discovered_at_epoch"])
        max_oc = int(raw_cap["max_ocpus"])
        max_mem = int(raw_cap.get("max_mem_gbs") or (max_oc * 8))
    except (TypeError, ValueError):
        return {}
    if (now - discovered_at) >= float(ttl_sec):
        return {}
    return {"max_ocpus": max_oc, "max_mem_gbs": max_mem}


def build_preemptible_worker_candidates(
    preferred_ad: str,
    *,
    active_ocpus_by_ad_shape: Mapping[tuple[str, str], int] | None = None,
    allowed_ads: Sequence[str] | None = None,
    min_ram_gbs: int = 96,
    hard_min_ram_gbs: int = 16,
    max_ocpu_cap: int | None = None,
    max_mem_cap_gbs: int | None = None,
    preemptible_only: bool = PREEMPTIBLE_ONLY_DEFAULT,
) -> list[tuple[str, str, int, int, bool]]:
    """
    Build strictly Preemptible (`preemptible=True`) `(shape, ad, ocpus, memory_gbs, preemptible)`
    candidates across a 4-rung adaptive parallel Spot sizing ladder (`full-AD -> 7 OCPU/56 GB ->
    4 OCPU/32 GB -> 2 OCPU/16 GB`), ordered per rung by shape (`E5.Flex -> Standard3.Flex ->
    E3.Flex`) and AD (`preferred_ad` first, then remaining Phoenix ADs), subtracting already-active
    OCPUs in `(ad, shape)` so multiple parallel Spot workers pack cleanly inside every AD/shape pool.
    """
    if not preemptible_only:
        raise ValueError("Major compute workers require preemptible_only=True (Spot/Preemptible enforced)")
    usage = dict(active_ocpus_by_ad_shape or {})
    default_ad_order = ("JkfB:PHX-AD-2", "JkfB:PHX-AD-3", "JkfB:PHX-AD-1")
    pool_ads = tuple(allowed_ads) if allowed_ads else default_ad_order
    if set(pool_ads) == set(default_ad_order) and allowed_ads is not None:
        pool_ads = default_ad_order
    ordered_ads: list[str] = []
    if preferred_ad in pool_ads:
        ordered_ads.append(preferred_ad)
    for ad in pool_ads:
        if ad not in ordered_ads:
            ordered_ads.append(ad)

    candidates: list[tuple[str, str, int, int, bool]] = []
    seen: set[tuple[str, str, int, int]] = set()
    for rung_ocpus, rung_mem, rung_min_avail in _PREEMPTIBLE_SIZING_RUNGS:
        for shape, max_ocpus, default_mem, min_ocpus in _PER_AD_SHAPE_SPECS:
            pricing = OCI_SHAPE_PRICING.get(shape)
            if pricing is not None and not pricing.supports_preemptible:
                continue
            for ad in ordered_ads:
                used = int(usage.get((ad, shape), 0))
                avail = max_ocpus - used
                if avail < max(min_ocpus, rung_min_avail):
                    continue
                if rung_ocpus is None:
                    eff_ocpus = avail
                    eff_mem = min(eff_ocpus * 16, max(min_ram_gbs, min(default_mem, avail * 8)))
                else:
                    eff_ocpus = min(avail, rung_ocpus)
                    eff_mem = int(rung_mem or max(16, eff_ocpus * 8))
                if max_ocpu_cap is not None and eff_ocpus > int(max_ocpu_cap):
                    continue
                if max_mem_cap_gbs is not None and eff_mem > int(max_mem_cap_gbs):
                    eff_mem = min(eff_mem, int(max_mem_cap_gbs))
                if pricing is not None:
                    eff_mem = min(eff_mem, pricing.max_mem_gbs_per_ad)
                eff_mem = max(eff_ocpus * 2, eff_mem)
                if eff_mem < int(hard_min_ram_gbs):
                    continue
                key = (shape, ad, eff_ocpus, eff_mem)
                if key in seen:
                    continue
                seen.add(key)
                candidates.append((shape, ad, eff_ocpus, eff_mem, True))
    return candidates


def build_oci_remapped_manifest(
    manifest_path: Path | str,
    oci_cache_dir: Path | str = PHASE1_REMOTE_CACHE_DIR,
    *,
    pending_p1_only: bool = False,
    local_cache_dir_for_p1: Path | str | None = None,
) -> dict[str, Any]:
    """
    Build an OCI-ready copy of `plane0_pods_manifest.json`:
    - Remaps `references` to `<oci_cache_dir>/prestage/static/ref/...`
    - Rewrites `P0` `INPLACE_SYMLINK` items to point to their Drive-restored `prestage/<dest>` paths
    - Rewrites `P3_C08D4_HG002_2x250_{bam,bai}` to `STATIC_DOWNLOAD` from public GIAB S3
    - Optionally filters `P1` down to ONLY pending `P1_tail` items absent from `local_cache_dir_for_p1`
    - Sets `min_free_gb = 25.0` and removes `blackout_window_local`
    """
    oci_root, oci_prestage = resolve_cache_paths(oci_cache_dir)
    raw = json.loads(Path(manifest_path).read_text(encoding="utf-8"))
    out = dict(raw)
    out["references"] = _remap_and_sanitize_oci_references(raw.get("references") or {}, oci_prestage)
    out["min_free_gb"] = 25.0
    out.pop("blackout_window_local", None)

    local_prestage: Path | None = None
    if pending_p1_only and local_cache_dir_for_p1 is not None:
        _, local_prestage = resolve_cache_paths(local_cache_dir_for_p1)

    new_items: list[dict[str, Any]] = []
    for raw_it in raw.get("items") or []:
        it = dict(raw_it)
        iid = str(it.get("id") or "")
        pod_id = str(it.get("pod_id") or "")
        dest_rel = str(it.get("dest") or "").lstrip("/")

        if iid in _HG002_2X250_GIAB_S3_URLS:
            it["transform_recipe"] = "STATIC_DOWNLOAD"
            it["urls"] = list(_HG002_2X250_GIAB_S3_URLS[iid])
            it.pop("source_path", None)
            new_items.append(it)
            continue

        if pod_id == "P0" and str(it.get("transform_recipe") or "") == "INPLACE_SYMLINK" and dest_rel:
            # Restored as a real file on OCI from Drive or NCBI/GIAB S3; rewrite to STATIC_DOWNLOAD
            # so `_is_item_already_staged` recognizes the materialized regular file without replacing
            # it with a broken self-symlink loop.
            it["transform_recipe"] = "STATIC_DOWNLOAD"
            it["urls"] = []
            it.pop("source_path", None)
            new_items.append(it)
            continue

        if pending_p1_only and pod_id == "P1" and local_prestage is not None and dest_rel:
            # Always keep P1 items retained into P2/P3 (e.g. C14D1 FFX, C10D1 MAS-seq) so w01_pilot
            # materializes or restores them for P2/P3 Plane 1 calling.
            ret_pod = str(it.get("retain_until_pod") or "P1").strip()
            if ret_pod == "P1":
                local_p = local_prestage / dest_rel
                if local_p.name.endswith(".cram"):
                    crai_p = Path(f"{local_p}.crai")
                    if local_p.is_file() and local_p.stat().st_size > 0 and crai_p.is_file() and crai_p.stat().st_size > 0:
                        continue
                elif local_p.is_file() and local_p.stat().st_size > 0:
                    continue

        new_items.append(it)

    out["items"] = new_items
    return out


def _is_gate_g_receipt_live_valid(cache_root: Path) -> tuple[bool, dict[str, Any] | None]:
    res_p = cache_root / "perf_budget_issue185" / "perf_budget_result.json"
    if not res_p.is_file():
        return False, None
    try:
        data = json.loads(res_p.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return False, None
    if not isinstance(data, dict):
        return False, None
    prov = str(data.get("provenance") or data.get("binary_provenance") or "").strip()
    if data.get("perf_budget_passed") is True and prov and "schema_smoke" not in prov.lower():
        return True, data
    return False, data


def ensure_local_gate_g_and_seed_drive_bootstrap(
    cache_dir: Path | str = DEFAULT_CACHE_DIR,
    manifest_path: Path | str = DEFAULT_MANIFEST,
    *,
    vardictrust_bin: Path | str = "/mnt/media_backups/VarDictRust/target/release/vardictrust",
    repo_root: Path | str = REPO_ROOT,
    remote: str = DEFAULT_RCLONE_REMOTE,
    remote_prefix: str = DEFAULT_REMOTE_PREFIX,
    rclone_config: Path | str | None = None,
    subprocess_runner: Callable[..., subprocess.CompletedProcess[str]] = subprocess.run,
) -> dict[str, Any]:
    """
    Run live local Stage-1 Gate G (`HP-14`, `Colo829-18_S3-sort.bam`, `repeats=3`) if not already
    verified with live binary provenance, upload any missing `40` `scratch/g4` `P0` symlink truth
    files to Google Drive, and upload `_oci_bootstrap/binaries_and_gate_g.tar.zst`.
    """
    cache_root = validate_media_backups_path(cache_dir, label="phase1_cache_dir")
    rr = Path(repo_root)
    vt_bin = Path(vardictrust_bin)
    if not vt_bin.is_file():
        raise FileNotFoundError(f"Missing release vardictrust binary: {vt_bin}")

    # 1. Live Stage-1 Gate G (HP-14)
    gate_ok, gate_data = _is_gate_g_receipt_live_valid(cache_root)
    gate_ran_now = False
    if not gate_ok:
        gate_out_dir = cache_root / "runs" / PHASE1_ENGINE_TAG_DEFAULT / "results" / "gate_g"
        probe_inputs = {
            "HP-14": {
                "name": "issue185_colo829_s3_live",
                "bam_path": str(
                    rr / "VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests/Colo829-18_S3-sort.bam"
                ),
                "bed_path": str(rr / "harness/slices/s3.bed"),
                "fasta_path": str(rr / "VarDictJava/testdata/fastas/hg19.fa"),
                "repeats": 3,
            }
        }
        run_hypothesis_probes(
            cache_dir=cache_root,
            out_dir=gate_out_dir,
            hypothesis_ids=["HP-14"],
            probe_inputs=probe_inputs,
            bin_path=vt_bin,
            repo_root=rr,
            tolerance_pct=10.0,
        )
        gate_ran_now = True
        gate_ok, gate_data = _is_gate_g_receipt_live_valid(cache_root)
        if not gate_ok:
            raise RuntimeError(
                f"Live Stage-1 Gate G (HP-14) failed or lacked live provenance: {gate_data}"
            )

    # 2. Seed any missing P0 scratch/g4 symlink truths to Drive (skip public-mirror FASTAs
    #    that Wave-0 p0_bootstrap fetches directly at 10 Gbps with pinned SHA-256 verification).
    _PUBLIC_REF_SYMLINK_IDS = frozenset(
        {"P0_ref_d1vd1_fa", "P0_ref_d1vd1_fai", "P0_ref_giabv3_fa", "P0_ref_giabv3_fai"}
    )
    conf_p = resolve_rclone_config_path(cache_root, rclone_config)
    rc_bin = _resolve_rclone_bin()
    pfx = remote_prefix.strip("/")
    static_remote_root = f"{remote}:{pfx}/prestage/static"

    ls_res = subprocess_runner(
        [rc_bin, "lsf", "--config", str(conf_p), "-R", "--files-only", static_remote_root],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        timeout=120,
        check=False,
    )
    existing_static: set[str] = set()
    if ls_res.returncode == 0:
        for ln in (ls_res.stdout or "").splitlines():
            s = ln.strip()
            if s:
                existing_static.add(s)

    p0_plan = plan_p0_and_scratch_g4_bootstrap(manifest_path, cache_root)
    upload_ledger = RollingUploadLedger(cache_root / "drive_upload_ledger.jsonl")
    uploaded_truths: list[str] = []
    skipped_truths = 0
    uploaded_bytes = 0

    for it in p0_plan.p0_inplace_symlink_items:
        iid = str(it.get("id") or "")
        if iid in _PUBLIC_REF_SYMLINK_IDS:
            skipped_truths += 1
            continue
        dest_rel = str(it.get("dest") or "").lstrip("/")
        src_p = Path(str(it.get("source_path") or ""))
        if not dest_rel or not src_p.is_file():
            continue
        rel_under_static = dest_rel[len("static/") :] if dest_rel.startswith("static/") else ""
        if rel_under_static and rel_under_static in existing_static:
            skipped_truths += 1
            continue
        remote_dst = f"{remote}:{pfx}/prestage/{dest_rel}"
        cp_res = subprocess_runner(
            [
                rc_bin,
                "copyto",
                "--config",
                str(conf_p),
                "--drive-chunk-size",
                "64M",
                str(src_p),
                remote_dst,
            ],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            timeout=1800,
            check=False,
        )
        if cp_res.returncode != 0:
            err = redact_secret_text((cp_res.stderr or "").strip()[-300:])
            raise RuntimeError(f"Failed uploading P0 truth {src_p.name} to {remote_dst}: {err}")
        sz = src_p.stat().st_size
        upload_ledger.record_upload(iid or src_p.name, remote_dst, sz, tier=0)
        uploaded_truths.append(dest_rel)
        uploaded_bytes += sz

    # 3. Package & upload binaries + Gate G receipt to _oci_bootstrap/binaries_and_gate_g.tar.zst
    tmp_dir = cache_root / "tmp"
    tmp_dir.mkdir(parents=True, exist_ok=True)
    tar_path = tmp_dir / f"binaries_and_gate_g_{os.getpid()}.tar"
    zst_path = tmp_dir / f"binaries_and_gate_g_{os.getpid()}.tar.zst"
    try:
        with tarfile.open(tar_path, mode="w") as tf:
            tf.add(vt_bin, arcname="cargo-target/release/vardictrust")
            pb_dir = cache_root / "perf_budget_issue185"
            if pb_dir.is_dir():
                for sub_name in ("perf_budget_result.json", "baseline", "candidate"):
                    sp = pb_dir / sub_name
                    if sp.exists():
                        tf.add(sp, arcname=f"perf_budget_issue185/{sub_name}")
            main_vdj = Path("/mnt/media_backups/VarDictRust/VarDictJava")
            for rel_vdj in ("build/install/VarDict", "VarDict"):
                vp = main_vdj / rel_vdj
                if vp.exists():
                    tf.add(vp, arcname=f"VarDictJava/{rel_vdj}")
            g_vcf = rr / "golden" / "vardict.simple.vcf"
            if g_vcf.is_file():
                tf.add(g_vcf, arcname="gate_g_fixtures/vardict.simple.vcf")

        zstd_bin = str(cache_root / "conda-cli" / "bin" / "zstd")
        if not Path(zstd_bin).is_file():
            zstd_bin = "zstd"
        z_res = subprocess_runner(
            [zstd_bin, "-q", "-f", "-3", str(tar_path), "-o", str(zst_path)],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            timeout=300,
            check=False,
        )
        if z_res.returncode != 0:
            raise RuntimeError(f"zstd compression of bootstrap archive failed: {(z_res.stderr or '')[-200:]}")
        zst_bytes = zst_path.stat().st_size
        remote_boot = f"{remote}:{pfx}/{PHASE1_BOOTSTRAP_ARCHIVE_REL}"
        up_res = subprocess_runner(
            [
                rc_bin,
                "copyto",
                "--config",
                str(conf_p),
                "--drive-chunk-size",
                "64M",
                str(zst_path),
                remote_boot,
            ],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            timeout=600,
            check=False,
        )
        if up_res.returncode != 0:
            err = redact_secret_text((up_res.stderr or "").strip()[-300:])
            raise RuntimeError(f"Failed uploading bootstrap archive to {remote_boot}: {err}")
        upload_ledger.record_upload("OCI_BOOTSTRAP_BINARIES", remote_boot, zst_bytes, tier=0)
        uploaded_bytes += zst_bytes
    finally:
        tar_path.unlink(missing_ok=True)
        zst_path.unlink(missing_ok=True)

    return {
        "gate_g_ok": True,
        "gate_g_ran_now": gate_ran_now,
        "gate_g_provenance": (gate_data or {}).get("provenance"),
        "gate_g_wall_overhead_pct": (gate_data or {}).get("wall_overhead_pct"),
        "gate_g_rss_overhead_pct": (gate_data or {}).get("rss_overhead_pct"),
        "p0_truths_uploaded_count": len(uploaded_truths),
        "p0_truths_skipped_existing_count": skipped_truths,
        "bootstrap_archive_remote": f"{remote}:{pfx}/{PHASE1_BOOTSTRAP_ARCHIVE_REL}",
        "total_uploaded_bytes": uploaded_bytes,
    }


def _create_phase1_block_volume(
    oci_runner: OciCliRunner,
    compartment_ocid: str,
    availability_domain: str,
    *,
    worker_id: str,
    size_gbs: int,
    vpus_per_gb: int,
    volume_role: str,
    pods: Sequence[str],
) -> str:
    tags = json.dumps(
        {
            "vardictrust_role": volume_role,
            "vardictrust_worker": worker_id,
            "vardictrust_pod": ",".join(pods),
        },
        separators=(",", ":"),
    )
    resp = oci_runner.run_json(
        [
            "bv",
            "volume",
            "create",
            "--compartment-id",
            compartment_ocid,
            "--availability-domain",
            availability_domain,
            "--display-name",
            f"vardictrust-p1-{worker_id}",
            "--size-in-gbs",
            str(int(size_gbs)),
            "--vpus-per-gb",
            str(int(vpus_per_gb)),
            "--freeform-tags",
            tags,
            "--wait-for-state",
            "AVAILABLE",
        ],
        timeout_sec=300.0,
    )
    vol_id = str(_extract_data_dict(resp).get("id") or "").strip()
    if not vol_id.startswith("ocid1."):
        raise RuntimeError(f"OCI bv volume create failed to return volume OCID: {resp}")
    return vol_id


def _build_bind_mount_volume_script(
    worker_id: str,
    device_hint: str,
    *,
    format_ext4: bool,
) -> str:
    vol_mnt = f"/mnt/media_backups/oci_volumes/{worker_id}"
    vol_lbl = f"vt_{worker_id}"[:16]
    q_mnt = shlex.quote(vol_mnt)
    q_dev = shlex.quote(device_hint)
    q_lbl = shlex.quote(vol_lbl)
    q_cache = shlex.quote(PHASE1_REMOTE_CACHE_DIR)
    fmt_line = f'sudo mkfs.ext4 -F -m 0 -L {q_lbl} "$DEV"\n' if format_ext4 else ""
    subdirs = ("prestage", "runs", "goldens", "tmp", "docker-data-root", "ncbi", "hts_ref_cache")
    bind_lines = "\n".join(
        [
            f'mkdir -p "$VOL_MNT/{sd}" "$CACHE/{sd}"\n'
            f'mountpoint -q "$CACHE/{sd}" || sudo mount --bind "$VOL_MNT/{sd}" "$CACHE/{sd}"'
            for sd in subdirs
        ]
    )
    return (
        "set -euo pipefail\n"
        f"VOL_MNT={q_mnt}\n"
        f"CACHE={q_cache}\n"
        f"DEV_HINT={q_dev}\n"
        'DEV=""\n'
        'for _attempt in $(seq 1 15); do\n'
        '  if [ -n "$DEV_HINT" ] && [ -b "$DEV_HINT" ]; then DEV="$DEV_HINT"; fi\n'
        f'  if [ -z "$DEV" ] && [ -b "/dev/disk/by-label/{vol_lbl}" ]; then DEV="/dev/disk/by-label/{vol_lbl}"; fi\n'
        '  if [ -z "$DEV" ]; then\n'
        '    ROOT_SRC="$(findmnt -n -o SOURCE /)"\n'
        '    ROOT_PK="$(lsblk -no PKNAME "$ROOT_SRC" 2>/dev/null || basename "$ROOT_SRC")"\n'
        '    for cand in $(lsblk -dn -o NAME,TYPE | awk \'$2=="disk"{print $1}\'); do\n'
        '      if [ "$cand" != "$ROOT_PK" ]; then DEV="/dev/$cand"; break; fi\n'
        '    done\n'
        '  fi\n'
        '  if [ -n "$DEV" ] && [ -b "$DEV" ]; then break; fi\n'
        '  sudo udevadm settle 2>/dev/null || true\n'
        '  sleep 1\n'
        'done\n'
        'test -n "$DEV" && test -b "$DEV"\n'
        f"{fmt_line}"
        'sudo mkdir -p "$VOL_MNT"\n'
        'mountpoint -q "$VOL_MNT" || sudo mount "$DEV" "$VOL_MNT"\n'
        'sudo chown ubuntu:ubuntu "$VOL_MNT"\n'
        'sudo systemctl stop docker 2>/dev/null || true\n'
        f"{bind_lines}\n"
        'sudo chown -R ubuntu:ubuntu "$VOL_MNT" "$CACHE/logs" 2>/dev/null || true\n'
        'sudo systemctl start docker 2>/dev/null || true\n'
        'find "$CACHE/prestage" -type f \\( -name "*.part*" -o -name "*.aria2" \\) -delete 2>/dev/null || true\n'
        'rm -rf "$CACHE/prestage/tmp/"* 2>/dev/null || true\n'
        'echo "BIND_MOUNT_OK"\n'
    )


def _render_p0_bootstrap_worker_script(remote: str, remote_prefix: str) -> str:
    pfx = remote_prefix.strip("/")
    d1 = REF_PROVENANCE["GRCh38.d1.vd1"]
    giab = REF_PROVENANCE["GRCh38_GIABv3"]
    giab_urls_quoted = " ".join(shlex.quote(u) for u in giab["fasta_gz_urls"])
    return f"""#!/usr/bin/env bash
set -euo pipefail
export STUDY_CACHE_DIR="{PHASE1_REMOTE_CACHE_DIR}"
export PYTHONPATH="{PHASE1_REMOTE_REPO_STUDY_DIR}"
export PATH="$STUDY_CACHE_DIR/conda-cli/bin:$STUDY_CACHE_DIR/oci-venv/bin:/opt/vardictrust/bin:$PATH"
export RCLONE_CONFIG="{REMOTE_TMPFS_RCLONE_CONF}"
export VARDICTRUST_CLOUD_BURST=1
export SKIP_BLACKOUT=1
export STUDY_OCI_PATH_OVERRIDE=1
export TMPDIR="$STUDY_CACHE_DIR/tmp"
export RTG_TALKBACK=false
STATUS_FILE="$STUDY_CACHE_DIR/logs/phase1_worker_status.json"
REMOTE={shlex.quote(remote)}
PREFIX={shlex.quote(pfx)}

write_status() {{
  local st="$1"
  local detail="$2"
  "$STUDY_CACHE_DIR/conda-cli/bin/python" - "$STATUS_FILE" "$st" "$detail" <<'PY'
import json, os, sys, time
p, st, detail = sys.argv[1:4]
tmp = p + ".tmp"
with open(tmp, "w", encoding="utf-8") as fh:
    json.dump({{"worker_id": "p0_bootstrap", "state": st, "detail": detail, "updated_epoch": round(time.time(), 2)}}, fh, sort_keys=True)
os.replace(tmp, p)
PY
}}

trap 'rc=$?; if [ "$rc" -ne 0 ]; then write_status "FAILED" "exit_code=$rc"; fi' EXIT

write_status "RUNNING" "restoring_bootstrap_binaries_and_static_drive"
mkdir -p "$STUDY_CACHE_DIR/prestage/static/ref" "$STUDY_CACHE_DIR/prestage/static/truth" "$STUDY_CACHE_DIR/logs"

rclone copyto --config "$RCLONE_CONFIG" "${{REMOTE}}:${{PREFIX}}/{PHASE1_BOOTSTRAP_ARCHIVE_REL}" "$STUDY_CACHE_DIR/tmp/binaries_and_gate_g.tar.zst"
zstd -d -f "$STUDY_CACHE_DIR/tmp/binaries_and_gate_g.tar.zst" -o "$STUDY_CACHE_DIR/tmp/binaries_and_gate_g.tar"
tar -xf "$STUDY_CACHE_DIR/tmp/binaries_and_gate_g.tar" -C "$STUDY_CACHE_DIR"
rm -f "$STUDY_CACHE_DIR/tmp/binaries_and_gate_g.tar.zst" "$STUDY_CACHE_DIR/tmp/binaries_and_gate_g.tar"
chmod 0755 "$STUDY_CACHE_DIR/cargo-target/release/vardictrust"
ln -sf "$STUDY_CACHE_DIR/cargo-target/release/vardictrust" /opt/vardictrust/bin/vardictrust 2>/dev/null || true

rclone copy --config "$RCLONE_CONFIG" --transfers 8 --checkers 16 "${{REMOTE}}:${{PREFIX}}/prestage/static" "$STUDY_CACHE_DIR/prestage/static"
rclone copy --config "$RCLONE_CONFIG" --transfers 8 --checkers 16 "${{REMOTE}}:${{PREFIX}}/ncbi/public/refseq" "$STUDY_CACHE_DIR/ncbi/public/refseq" 2>/dev/null || true

REF_DIR="$STUDY_CACHE_DIR/prestage/static/ref"
write_status "RUNNING" "materializing_grch38_d1_vd1_and_giabv3"

if [ ! -s "$REF_DIR/GRCh38.d1.vd1.fa" ]; then
  mkdir -p "$REF_DIR/.ext_d1_fa"
  if [ -s "$STUDY_CACHE_DIR/tmp/ext_d1_fa/GRCh38.d1.vd1.fa" ] && [ ! -s "$REF_DIR/.ext_d1_fa/GRCh38.d1.vd1.fa.download" ]; then
    mv -f "$STUDY_CACHE_DIR/tmp/ext_d1_fa/GRCh38.d1.vd1.fa" "$REF_DIR/.ext_d1_fa/GRCh38.d1.vd1.fa.download"
  elif [ -s "$STUDY_CACHE_DIR/tmp/GRCh38.d1.vd1.fa.download" ] && [ ! -s "$REF_DIR/.ext_d1_fa/GRCh38.d1.vd1.fa.download" ]; then
    mv -f "$STUDY_CACHE_DIR/tmp/GRCh38.d1.vd1.fa.download" "$REF_DIR/.ext_d1_fa/GRCh38.d1.vd1.fa.download"
  fi
  if [ ! -s "$REF_DIR/.ext_d1_fa/GRCh38.d1.vd1.fa.download" ]; then
    aria2c -c -x 8 -s 8 -d "$REF_DIR/.ext_d1_fa" -o GRCh38.d1.vd1.fa.download {shlex.quote(d1["fasta_archive_url"])}
  fi
  echo {shlex.quote(f'{d1["fasta_archive_sha256"]}  GRCh38.d1.vd1.fa.download')} | (cd "$REF_DIR/.ext_d1_fa" && sha256sum -c -)
  "$STUDY_CACHE_DIR/conda-cli/bin/python" - "$REF_DIR/.ext_d1_fa/GRCh38.d1.vd1.fa.download" "$REF_DIR/.ext_d1_fa" "$REF_DIR/GRCh38.d1.vd1.fa" <<'PY'
import os, shutil, sys
from pathlib import Path
from lib.modal_plane0_burst import _resolve_downloaded_d1vd1_fasta
dl_p, ext_d, out_fa = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
resolved = _resolve_downloaded_d1vd1_fasta(dl_p, ext_d)
out_part = out_fa.with_name(out_fa.name + ".part")
shutil.move(str(resolved), str(out_part))
os.replace(out_part, out_fa)
shutil.rmtree(ext_d, ignore_errors=True)
PY
fi
if [ ! -s "$REF_DIR/GRCh38.d1.vd1.fa.bwt" ]; then
  aria2c -c -x 8 -s 8 -d "$STUDY_CACHE_DIR/tmp" -o GRCh38.d1.vd1_BWA.tar.gz {shlex.quote(d1["bwa_archive_url"])}
  echo {shlex.quote(f'{d1["bwa_archive_sha256"]}  GRCh38.d1.vd1_BWA.tar.gz')} | (cd "$STUDY_CACHE_DIR/tmp" && sha256sum -c -)
  rm -rf "$STUDY_CACHE_DIR/tmp/ext_d1_bwa" && mkdir -p "$STUDY_CACHE_DIR/tmp/ext_d1_bwa"
  tar -xzf "$STUDY_CACHE_DIR/tmp/GRCh38.d1.vd1_BWA.tar.gz" -C "$STUDY_CACHE_DIR/tmp/ext_d1_bwa"
  rm -f "$STUDY_CACHE_DIR/tmp/GRCh38.d1.vd1_BWA.tar.gz"
  for ext in .amb .ann .bwt .pac .sa; do
    found="$(find "$STUDY_CACHE_DIR/tmp/ext_d1_bwa" -type f -name "*${{ext}}" | head -n 1)"
    test -n "$found"
    mv -f "$found" "$REF_DIR/GRCh38.d1.vd1.fa${{ext}}"
  done
  rm -rf "$STUDY_CACHE_DIR/tmp/ext_d1_bwa"
fi
if [ ! -s "$REF_DIR/GRCh38_GIABv3.fasta" ]; then
  GIAB_DL_OK=0
  for _giab_url in {giab_urls_quoted}; do
    rm -f "$STUDY_CACHE_DIR/tmp/GRCh38_GIABv3.fasta.gz" "$STUDY_CACHE_DIR/tmp/GRCh38_GIABv3.fasta.gz.aria2"
    if aria2c -x 8 -s 8 -d "$STUDY_CACHE_DIR/tmp" -o GRCh38_GIABv3.fasta.gz "$_giab_url"; then
      if echo {shlex.quote(f'{giab["fasta_gz_sha256"]}  GRCh38_GIABv3.fasta.gz')} | (cd "$STUDY_CACHE_DIR/tmp" && sha256sum -c -); then
        GIAB_DL_OK=1
        break
      fi
    fi
  done
  test "$GIAB_DL_OK" -eq 1
  pigz -dc "$STUDY_CACHE_DIR/tmp/GRCh38_GIABv3.fasta.gz" > "$REF_DIR/GRCh38_GIABv3.fasta.part"
  rm -f "$STUDY_CACHE_DIR/tmp/GRCh38_GIABv3.fasta.gz"
  mv -f "$REF_DIR/GRCh38_GIABv3.fasta.part" "$REF_DIR/GRCh38_GIABv3.fasta"
fi

write_status "RUNNING" "indexing_4_reference_fastas"
for fa in "$REF_DIR/GRCh38.d1.vd1.fa" "$REF_DIR/GRCh38.d1.vd1_plus_IS_decoys.fa" "$REF_DIR/GRCh38_GIABv3.fasta" "$REF_DIR/hs37d5.fa"; do
  test -s "$fa"
  [ -s "${{fa}}.fai" ] || samtools faidx "$fa"
  dict_p="${{fa%.*}}.dict"
  [ -s "$dict_p" ] || samtools dict "$fa" -o "$dict_p"
  [ -s "${{fa}}.dict" ] || cp -f "$dict_p" "${{fa}}.dict"
  [ -s "${{fa}}.bwt" ] || bwa index "$fa"
  [ -f "${{fa}}.sdf/mainIndex" ] || {{ rm -rf "${{fa}}.sdf"; RTG_TALKBACK=false rtg format -o "${{fa}}.sdf" "$fa"; }}
done

write_status "RUNNING" "materializing_p0_350_static_truths"
"$STUDY_CACHE_DIR/conda-cli/bin/python" "{PHASE1_REMOTE_REPO_STUDY_DIR}/scripts/plane0_conveyor.py" run-worker \\
  --cache-dir "$STUDY_CACHE_DIR" \\
  --manifest "$STUDY_CACHE_DIR/config/manifest_oci.json" \\
  --min-free-gb 20 \\
  --max-rate-mbps 500 \\
  --pods P0

write_status "RUNNING" "archiving_built_reference_indexes_to_drive"
rclone copy --config "$RCLONE_CONFIG" --transfers 8 --checkers 16 --max-duration 40m --cutoff-mode=soft --drive-chunk-size 64M \\
  --exclude '*.tar.gz' --exclude '*.fa.gz' --exclude '*.zip' \\
  "$REF_DIR" "${{REMOTE}}:${{PREFIX}}/prestage/static/ref"

write_status "COMPLETED" "p0_refs_and_truths_ready"
"""


def _render_chain_worker_script(
    spec: Phase1WorkerSpec,
    remote: str,
    remote_prefix: str,
    engine_tag: str = PHASE1_ENGINE_TAG_DEFAULT,
) -> str:
    pfx = remote_prefix.strip("/")
    pods_csv = " ".join(spec.pods)
    docker_pull_block = (
        f"write_status RUNNING pulling_unseen_soc_containers\n"
        f"docker pull {shlex.quote(PINNED_OCI_CONTAINER_IMAGES['deepsomatic'])}\n"
        f"docker pull {shlex.quote(PINNED_OCI_CONTAINER_IMAGES['clairs'])}\n"
        if spec.unseen_soc
        else ""
    )
    p1_tail_upload_block = ""
    if spec.pending_p1_only and "P1" in spec.pods:
        p1_tail_upload_block = """
write_status "RUNNING" "materializing_p1_tail_35_items"
"$PY" "$REPO/scripts/plane0_conveyor.py" run-worker --cache-dir "$STUDY_CACHE_DIR" --manifest "$STUDY_CACHE_DIR/config/manifest_oci.json" --min-free-gb 20 --max-rate-mbps 500 --pods P1
write_status "RUNNING" "uploading_p1_tail_to_drive_for_local_p1_plane1"
rclone copy --config "$RCLONE_CONFIG" --max-duration 40m --cutoff-mode=soft --drive-chunk-size 64M "$STUDY_CACHE_DIR/prestage/a1_cram" "${REMOTE}:${PREFIX}/prestage/a1_cram"
touch "$STUDY_CACHE_DIR/logs/p1_tail_uploaded.flag"
write_status "RUNNING" "p1_tail_uploaded"
"""
    pilot_pods = [p for p in spec.pods if p in ("P2", "P3")]
    non_pilot_pods = [p for p in spec.pods if p not in ("P1", "P2", "P3")]
    non_pilot_csv = " ".join(non_pilot_pods)
    pilot_block = "\n".join(
        [
            f'write_status "RUNNING" "plane0_and_plane1_{p}"\n'
            f'"$PY" "$REPO/scripts/plane0_conveyor.py" run-worker --cache-dir "$STUDY_CACHE_DIR" --manifest "$STUDY_CACHE_DIR/config/manifest_oci.json" --min-free-gb 20 --max-rate-mbps 500 --pods {p}\n'
            f'"$PY" -m lib.oci_colocated_orchestrator compute-pod --pod {p} --manifest "$STUDY_CACHE_DIR/config/manifest_oci.json" --cache-dir "$STUDY_CACHE_DIR" --engine-tag {shlex.quote(engine_tag)} --vardictrust-bin "$STUDY_CACHE_DIR/cargo-target/release/vardictrust" --drive-archive off'
            for p in pilot_pods
        ]
    )
    if pilot_pods:
        pilot_block += '\ntouch "$STUDY_CACHE_DIR/logs/pilot_p2_p3_completed.flag"\nwrite_status "RUNNING" "pilot_p2_p3_completed"\n'

    plane0_non_pilot_block = "\n".join(
        [
            f'write_status "RUNNING" "plane0_{p}"\n'
            f'"$PY" "$REPO/scripts/plane0_conveyor.py" run-worker --cache-dir "$STUDY_CACHE_DIR" --manifest "$STUDY_CACHE_DIR/config/manifest_oci.json" --min-free-gb 20 --max-rate-mbps 500 --pods {p}'
            for p in non_pilot_pods
        ]
    )
    plane1_non_pilot_block = "\n".join(
        [
            f'write_status "RUNNING" "plane1_{p}"\n'
            f'"$PY" -m lib.oci_colocated_orchestrator compute-pod --pod {p} --manifest "$STUDY_CACHE_DIR/config/manifest_oci.json" --cache-dir "$STUDY_CACHE_DIR" --engine-tag {shlex.quote(engine_tag)} --vardictrust-bin "$STUDY_CACHE_DIR/cargo-target/release/vardictrust" --drive-archive off'
            for p in non_pilot_pods
        ]
    )
    archive_pods = [p for p in spec.pods if p != "P0"]
    archive_pods_csv = " ".join(archive_pods)
    return f"""#!/usr/bin/env bash
set -euo pipefail
export STUDY_CACHE_DIR="{PHASE1_REMOTE_CACHE_DIR}"
export REPO="{PHASE1_REMOTE_REPO_STUDY_DIR}"
export PYTHONPATH="$REPO"
export PATH="$STUDY_CACHE_DIR/conda-cli/bin:$STUDY_CACHE_DIR/oci-venv/bin:/opt/vardictrust/bin:$PATH"
export RCLONE_CONFIG="{REMOTE_TMPFS_RCLONE_CONF}"
export VARDICTRUST_CLOUD_BURST=1
export SKIP_BLACKOUT=1
export STUDY_OCI_PATH_OVERRIDE=1
export TMPDIR="$STUDY_CACHE_DIR/tmp"
export RTG_TALKBACK=false
PY="$STUDY_CACHE_DIR/conda-cli/bin/python"
STATUS_FILE="$STUDY_CACHE_DIR/logs/phase1_worker_status.json"
REMOTE={shlex.quote(remote)}
PREFIX={shlex.quote(pfx)}
WORKER_ID={shlex.quote(spec.worker_id)}

write_status() {{
  local st="$1"
  local detail="$2"
  "$PY" - "$STATUS_FILE" "$WORKER_ID" "$st" "$detail" <<'PY'
import json, os, sys, time
from pathlib import Path
p, wid, st, detail = sys.argv[1:5]
logs = Path(p).parent
payload = {{
    "worker_id": wid,
    "state": st,
    "detail": detail,
    "p1_tail_uploaded": (logs / "p1_tail_uploaded.flag").is_file(),
    "pilot_p2_p3_completed": (logs / "pilot_p2_p3_completed.flag").is_file(),
    "drive_archived": (logs / "worker_drive_archived.flag").is_file(),
    "updated_epoch": round(time.time(), 2),
}}
tmp = p + ".tmp"
with open(tmp, "w", encoding="utf-8") as fh:
    json.dump(payload, fh, sort_keys=True)
os.replace(tmp, p)
PY
}}

trap 'rc=$?; if [ "$rc" -ne 0 ]; then write_status "FAILED" "exit_code=$rc"; fi' EXIT

write_status "RUNNING" "restoring_bootstrap_and_p0_static"
rclone copyto --config "$RCLONE_CONFIG" "${{REMOTE}}:${{PREFIX}}/{PHASE1_BOOTSTRAP_ARCHIVE_REL}" "$STUDY_CACHE_DIR/tmp/binaries_and_gate_g.tar.zst"
zstd -d -f "$STUDY_CACHE_DIR/tmp/binaries_and_gate_g.tar.zst" -o "$STUDY_CACHE_DIR/tmp/binaries_and_gate_g.tar"
tar -xf "$STUDY_CACHE_DIR/tmp/binaries_and_gate_g.tar" -C "$STUDY_CACHE_DIR"
rm -f "$STUDY_CACHE_DIR/tmp/binaries_and_gate_g.tar.zst" "$STUDY_CACHE_DIR/tmp/binaries_and_gate_g.tar"
chmod 0755 "$STUDY_CACHE_DIR/cargo-target/release/vardictrust"
ln -sf "$STUDY_CACHE_DIR/cargo-target/release/vardictrust" /opt/vardictrust/bin/vardictrust 2>/dev/null || true

rclone copy --config "$RCLONE_CONFIG" --transfers 8 --checkers 16 "${{REMOTE}}:${{PREFIX}}/prestage/static" "$STUDY_CACHE_DIR/prestage/static"
rclone copy --config "$RCLONE_CONFIG" --transfers 8 --checkers 16 "${{REMOTE}}:${{PREFIX}}/ncbi/public/refseq" "$STUDY_CACHE_DIR/ncbi/public/refseq" 2>/dev/null || true
"$PY" "$REPO/scripts/plane0_conveyor.py" run-worker --cache-dir "$STUDY_CACHE_DIR" --manifest "$STUDY_CACHE_DIR/config/manifest_oci.json" --min-free-gb 20 --max-rate-mbps 500 --pods P0

{docker_pull_block}
{p1_tail_upload_block}
{pilot_block}
{plane0_non_pilot_block}

if [ -n "{non_pilot_csv}" ]; then
  write_status "WAITING_GATE_G" "awaiting_gate_g_locked_json"
  while [ ! -f "$STUDY_CACHE_DIR/logs/gate_g_locked.json" ]; do
    sleep 30
  done
  {plane1_non_pilot_block}
fi

write_status "RUNNING" "archiving_completed_pods_to_drive"
ARCHIVE_OK=1
for _pod in {archive_pods_csv}; do
  "$PY" -m lib.drive_archive push-pod --pod "$_pod" --cache-dir "$STUDY_CACHE_DIR" --manifest "$STUDY_CACHE_DIR/config/manifest_oci.json" --remote "$REMOTE" || ARCHIVE_OK=0
done
"$PY" -m lib.drive_archive push-run --engine-tag {shlex.quote(engine_tag)} --cache-dir "$STUDY_CACHE_DIR" --remote "$REMOTE" || ARCHIVE_OK=0
"$PY" -c 'import sys; from lib.drive_archive import sync_goldens_to_drive; r=sync_goldens_to_drive(cache_dir=sys.argv[1], remote=sys.argv[2]); raise SystemExit(0 if r.get("ok") else 1)' "$STUDY_CACHE_DIR" "$REMOTE" || ARCHIVE_OK=0
if [ "$ARCHIVE_OK" -eq 1 ]; then
  touch "$STUDY_CACHE_DIR/logs/worker_drive_archived.flag"
fi

write_status "COMPLETED" "pods_completed:{pods_csv}"
"""


def _install_and_start_worker_service(
    vm_ip: str,
    ssh_key_path: Path,
    worker_script: str,
    *,
    subprocess_runner: Callable[..., subprocess.CompletedProcess[str]] = subprocess.run,
) -> None:
    unit_text = (
        "[Unit]\n"
        "Description=VarDictRust OCI Phase-1 Detached Preemptible Worker\n"
        "After=network-online.target\n\n"
        "[Service]\n"
        "Type=simple\n"
        "User=ubuntu\n"
        "Group=ubuntu\n"
        f"WorkingDirectory={PHASE1_REMOTE_CACHE_DIR}\n"
        f"ExecStart=/usr/bin/env bash {PHASE1_REMOTE_CACHE_DIR}/logs/run_phase1_worker.sh\n"
        f"StandardOutput=append:{PHASE1_REMOTE_CACHE_DIR}/logs/phase1_worker.log\n"
        f"StandardError=append:{PHASE1_REMOTE_CACHE_DIR}/logs/phase1_worker.log\n"
        "Restart=no\n\n"
        "[Install]\n"
        "WantedBy=multi-user.target\n"
    )
    install_cmd = (
        "set -euo pipefail\n"
        f"cat > {PHASE1_REMOTE_CACHE_DIR}/logs/run_phase1_worker.sh <<'VT_WORK_EOF'\n"
        f"{worker_script}\n"
        "VT_WORK_EOF\n"
        f"chmod 0755 {PHASE1_REMOTE_CACHE_DIR}/logs/run_phase1_worker.sh\n"
        "sudo tee /etc/systemd/system/vardictrust-phase1-worker.service >/dev/null <<'VT_UNIT_EOF'\n"
        f"{unit_text}"
        "VT_UNIT_EOF\n"
        "sudo systemctl daemon-reload\n"
        "sudo systemctl reset-failed vardictrust-phase1-worker.service 2>/dev/null || true\n"
        "sudo systemctl start vardictrust-phase1-worker.service\n"
        "sleep 2\n"
        "systemctl is-active --quiet vardictrust-phase1-worker.service || "
        f"{{ tail -n 50 {PHASE1_REMOTE_CACHE_DIR}/logs/phase1_worker.log >&2 || true; exit 1; }}\n"
        'echo "WORKER_SERVICE_ACTIVE"\n'
    )
    _run_ssh(vm_ip, ssh_key_path, install_cmd, timeout_sec=120.0, subprocess_runner=subprocess_runner)


def launch_preemptible_phase1_worker(
    spec: Phase1WorkerSpec,
    *,
    infra: OciInfraManifest,
    oci_runner: OciCliRunner,
    spend_ledger: OciSpendLedger,
    cache_dir: Path | str = DEFAULT_CACHE_DIR,
    manifest_path: Path | str = DEFAULT_MANIFEST,
    rclone_config: Path | str | None = None,
    remote: str = DEFAULT_RCLONE_REMOTE,
    remote_prefix: str = DEFAULT_REMOTE_PREFIX,
    engine_tag: str = PHASE1_ENGINE_TAG_DEFAULT,
    existing_volume_ocid: str | None = None,
    existing_volume_ad: str | None = None,
    max_ocpu_cap: int | None = None,
    max_mem_cap_gbs: int | None = None,
    preemptible_only: bool = PREEMPTIBLE_ONLY_DEFAULT,
    repo_root: Path | str | None = None,
    subprocess_runner: Callable[..., subprocess.CompletedProcess[str]] = subprocess.run,
    push_oauth_fn: Callable[..., dict[str, Any]] = push_rclone_conf_and_ledgers_to_vm_tmpfs,
    sleep_fn: Callable[[float], None] = time.sleep,
    monotonic_fn: Callable[[], float] = time.monotonic,
) -> dict[str, Any]:
    """
    Launch a strictly Preemptible (`preemptible_only=True`) Phase-1 worker VM FIRST across Phoenix
    ADs, shapes, and the 4-rung Spot sizing ladder, THEN create (or re-attach during preemption
    recovery) its `20-VPU` Block Volume in `chosen_ad`, bind-mount storage, push `0400` OAuth,
    and start detached worker execution.
    """
    if not preemptible_only:
        raise RuntimeError("Phase-1 major compute strictly enforces preemptible_only=True (Spot/Preemptible)")

    assert_only_head_is_on_demand(oci_runner, infra.compartment_ocid)
    cache_root = validate_media_backups_path(cache_dir, label="phase1_cache_dir")
    allowed_ads = (existing_volume_ad,) if existing_volume_ad else infra.availability_domains
    active_usage = collect_active_ocpus_by_ad_shape(oci_runner, infra.compartment_ocid)
    candidates = build_preemptible_worker_candidates(
        existing_volume_ad or spec.preferred_ad,
        active_ocpus_by_ad_shape=active_usage,
        allowed_ads=allowed_ads,
        min_ram_gbs=spec.preferred_ram_gbs,
        hard_min_ram_gbs=spec.min_ram_gbs,
        max_ocpu_cap=max_ocpu_cap,
        max_mem_cap_gbs=max_mem_cap_gbs,
        preemptible_only=True,
    )
    if not candidates:
        raise RuntimeError(
            f"No Preemptible x86_64 candidate shapes have >=2 free OCPUs across {allowed_ads} "
            f"(active_usage={active_usage}, max_ocpu_cap={max_ocpu_cap})"
        )

    # Budget gate before provisioning anything
    est_hourly = compute_vm_hourly_usd(
        candidates[0][0],
        candidates[0][2],
        candidates[0][3],
        preemptible=True,
        boot_volume_gb=PHASE1_WORKER_BOOT_GB,
    )
    est_usd = round(est_hourly * spec.estimated_hours, 4)
    if not spend_ledger.can_spawn(est_usd):
        raise RuntimeError(
            f"OCI spend watchdog blocked Phase-1 worker {spec.worker_id} (est=${est_usd:.2f}, "
            f"summary={spend_ledger.summary()})"
        )

    worker_ci = render_worker_cloud_init(
        "compute_x86",
        runtime_max_sec=spec.runtime_max_sec,
        include_unseen_soc_containers=False,
    )

    worker_ocid = ""
    chosen_shape = ""
    chosen_ad = ""
    chosen_ocpus = 0
    chosen_mem = 0
    probe_errors: list[str] = []
    limit_rejected_shapes: list[tuple[str, int, int]] = []
    saw_limit_exceeded = False

    for idx, (cand_shape, cand_ad, cand_ocpus, cand_mem, cand_preempt) in enumerate(candidates):
        if cand_preempt is not True:
            raise RuntimeError("Refusing non-preemptible launch for major compute worker")
        if any(
            (r_shape in (cand_shape, "*")) and cand_ocpus >= r_ocpus and cand_mem >= r_mem
            for r_shape, r_ocpus, r_mem in limit_rejected_shapes
        ):
            continue
        try:
            worker_ocid = _launch_oci_vm(
                oci_runner,
                infra,
                cache_root,
                display_name=f"vardictrust-p1-{spec.worker_id}",
                availability_domain=cand_ad,
                shape=cand_shape,
                ocpus=cand_ocpus,
                memory_gbs=cand_mem,
                image_ocid=infra.x86_64_image_ocid or DEFAULT_PHOENIX_X86_64_IMAGE_OCID,
                boot_volume_gb=PHASE1_WORKER_BOOT_GB,
                cloud_init_text=worker_ci,
                freeform_tags={
                    "vardictrust_role": "phase1_worker",
                    "vardictrust_worker": spec.worker_id,
                    "vardictrust_pod": ",".join(spec.pods),
                    "vardictrust_max_runtime_sec": str(spec.runtime_max_sec),
                },
                preemptible=True,
                sleep_fn=sleep_fn,
            )
            chosen_shape = cand_shape
            chosen_ad = cand_ad
            chosen_ocpus = cand_ocpus
            chosen_mem = cand_mem
            break
        except RuntimeError as exc:
            err_summary = _summarize_oci_service_error(exc)
            low_err = err_summary.lower()
            probe_errors.append(
                f"{cand_shape}@{cand_ad}({cand_ocpus}ocpu/{cand_mem}gb,preemptible=True): {err_summary}"
            )
            is_limit = "limitexceeded" in low_err or "limit exceeded" in low_err
            if is_limit:
                saw_limit_exceeded = True
                # Fail fast if OCI explicitly declares 0 preemptible quota on this tenancy
                if "preemptible" in low_err and re.search(r"\b0\b", low_err):
                    raise RuntimeError(
                        f"All Preemptible candidates failed for {spec.worker_id} ($0.00 spent, 0 volumes created): "
                        + " | ".join(probe_errors)
                    ) from exc
                # Fast-step down the sizing ladder instead of repeating the same oversized tier across ADs/shapes
                is_ad_local = any(tok in low_err for tok in ("phx-ad-", "availability domain", "availability-domain"))
                limit_rejected_shapes.append((cand_shape if is_ad_local else "*", cand_ocpus, cand_mem))

            remaining_viable = any(
                not any(
                    (r_shape in (cs, "*")) and co >= r_ocpus and cm >= r_mem
                    for r_shape, r_ocpus, r_mem in limit_rejected_shapes
                )
                for cs, _ca, co, cm, _cp in candidates[idx + 1 :]
            )
            if remaining_viable and _is_oci_capacity_or_preemptible_error(exc):
                sleep_fn(PHASE1_INTER_CANDIDATE_SLEEP_SEC)
                continue
            raise RuntimeError(
                f"All Preemptible candidates failed for {spec.worker_id} ($0.00 spent, 0 volumes created): "
                + " | ".join(probe_errors)
            ) from exc

    if not worker_ocid:
        raise RuntimeError(
            f"All Preemptible candidates failed for {spec.worker_id} ($0.00 spent, 0 volumes created): "
            + " | ".join(probe_errors)
        )

    vol_ocid = existing_volume_ocid or ""
    created_new_vol = False
    att_ocid = ""
    setup_ok = False
    try:
        if not vol_ocid:
            vol_ocid = _create_phase1_block_volume(
                oci_runner,
                infra.compartment_ocid,
                chosen_ad,
                worker_id=spec.worker_id,
                size_gbs=spec.volume_gbs,
                vpus_per_gb=20,
                volume_role=spec.volume_role,
                pods=spec.pods,
            )
            created_new_vol = True
        else:
            scale_block_volume_vpu(oci_runner, vol_ocid, 20)
            _wait_for_volume_available(oci_runner, vol_ocid, sleep_fn=sleep_fn, monotonic_fn=monotonic_fn)

        att_ocid, dev_hint = _attach_paravirtualized_volume(
            oci_runner, worker_ocid, vol_ocid, is_read_only=False, sleep_fn=sleep_fn
        )
        pub_ip, priv_ip = _resolve_instance_ips(oci_runner, infra.compartment_ocid, worker_ocid, infra.vcn_cidr)
        _wait_for_ssh_and_cloud_init(
            pub_ip,
            infra.ssh_private_key_path,
            subprocess_runner=subprocess_runner,
            sleep_fn=sleep_fn,
            monotonic_fn=monotonic_fn,
        )

        # Mount & bind-mount 20-VPU Block Volume
        _run_ssh(
            pub_ip,
            infra.ssh_private_key_path,
            _build_bind_mount_volume_script(spec.worker_id, dev_hint, format_ext4=created_new_vol),
            timeout_sec=300.0,
            subprocess_runner=subprocess_runner,
        )

        # Stream study Python code + OCI-remapped manifest
        study_src = (Path(repo_root) / "benchmarks" / "clinical-v2-study") if repo_root else _STUDY_DIR
        study_b64 = _tar_gz_b64_entries(study_src, _STUDY_SYNC_ENTRIES)
        _stream_tar_gz_b64_to_vm(
            pub_ip,
            infra.ssh_private_key_path,
            study_b64,
            PHASE1_REMOTE_REPO_STUDY_DIR,
            subprocess_runner=subprocess_runner,
        )
        remapped_mf = build_oci_remapped_manifest(
            manifest_path,
            PHASE1_REMOTE_CACHE_DIR,
            pending_p1_only=spec.pending_p1_only,
            local_cache_dir_for_p1=cache_root if spec.pending_p1_only else None,
        )
        _run_ssh(
            pub_ip,
            infra.ssh_private_key_path,
            f"mkdir -p {PHASE1_REMOTE_CACHE_DIR}/config && cat > {PHASE1_REMOTE_CACHE_DIR}/config/manifest_oci.json",
            input_text=json.dumps(remapped_mf, indent=2) + "\n",
            timeout_sec=120.0,
            subprocess_runner=subprocess_runner,
        )

        # Push 0400 OAuth + peer ledger to worker RAM tmpfs
        local_conf = resolve_rclone_config_path(cache_root, rclone_config)
        peer_ledgers = [p for p in (cache_root / "drive_upload_ledger.jsonl",) if p.is_file()]
        push_rec = push_oauth_fn(
            pub_ip,
            infra.ssh_private_key_path,
            local_conf,
            peer_ledger_paths=peer_ledgers,
            remote=remote,
            cache_dir=cache_root,
            runner=subprocess_runner,
        )
        if not bool(push_rec.get("ok")):
            raise RuntimeError(f"Initial OAuth push failed for {spec.worker_id} ({pub_ip})")

        # Render & start detached worker service
        script_txt = (
            _render_p0_bootstrap_worker_script(remote, remote_prefix)
            if spec.wave == 0
            else _render_chain_worker_script(spec, remote, remote_prefix, engine_tag=engine_tag)
        )
        _install_and_start_worker_service(
            pub_ip,
            infra.ssh_private_key_path,
            script_txt,
            subprocess_runner=subprocess_runner,
        )

        hourly_usd = compute_vm_hourly_usd(
            chosen_shape,
            chosen_ocpus,
            chosen_mem,
            preemptible=True,
            boot_volume_gb=PHASE1_WORKER_BOOT_GB,
        )
        spend_ledger.record(
            phase=f"phase1-{spec.worker_id}",
            resource_id=worker_ocid,
            shape_or_sku=f"{chosen_shape}(preemptible,{chosen_ocpus}ocpu/{chosen_mem}gb)+{spec.volume_gbs}gb",
            estimated_usd=round(hourly_usd * 0.25, 6),
            conservative_usd=round(hourly_usd * spec.estimated_hours, 6),
            elapsed_sec=0.0,
            boot_volume_gb=float(PHASE1_WORKER_BOOT_GB),
            status="RUNNING",
            note=f"ad={chosen_ad} vol={vol_ocid}",
        )
        setup_ok = True
        return {
            "worker_id": spec.worker_id,
            "wave": spec.wave,
            "pods": list(spec.pods),
            "instance_ocid": worker_ocid,
            "volume_ocid": vol_ocid,
            "attachment_ocid": att_ocid,
            "availability_domain": chosen_ad,
            "shape": chosen_shape,
            "ocpus": chosen_ocpus,
            "memory_gbs": chosen_mem,
            "preemptible": True,
            "hourly_usd": round(hourly_usd, 6),
            "volume_gbs": spec.volume_gbs,
            "public_ip": pub_ip,
            "private_ip": priv_ip,
            "state": "RUNNING",
            "launched_epoch": round(time.time(), 2),
            "probe_warnings": probe_errors,
            "reused_existing_volume": not created_new_vol,
            "discovered_spot_ocpus": chosen_ocpus if saw_limit_exceeded else None,
            "discovered_spot_mem_gbs": chosen_mem if saw_limit_exceeded else None,
        }
    finally:
        if not setup_ok:
            if att_ocid:
                try:
                    _detach_volume_and_wait(oci_runner, att_ocid, sleep_fn=sleep_fn, monotonic_fn=monotonic_fn)
                except Exception:  # noqa: BLE001
                    pass
            if worker_ocid:
                try:
                    _terminate_instance_and_wait(oci_runner, worker_ocid, sleep_fn=sleep_fn, monotonic_fn=monotonic_fn)
                except Exception:  # noqa: BLE001
                    pass
            if created_new_vol and vol_ocid:
                try:
                    oci_runner.run_json(["bv", "volume", "delete", "--volume-id", vol_ocid, "--force"])
                except Exception:  # noqa: BLE001
                    pass


def start_or_resume_live_phase1(
    *,
    infra: OciInfraManifest,
    cache_dir: Path | str = DEFAULT_CACHE_DIR,
    manifest_path: Path | str = DEFAULT_MANIFEST,
    oci_runner: OciCliRunner | None = None,
    spend_ledger: OciSpendLedger | None = None,
    vardictrust_bin: Path | str = "/mnt/media_backups/VarDictRust/target/release/vardictrust",
    remote: str = DEFAULT_RCLONE_REMOTE,
    remote_prefix: str = DEFAULT_REMOTE_PREFIX,
    engine_tag: str = PHASE1_ENGINE_TAG_DEFAULT,
    max_budget_usd: float = MAX_OCI_BUDGET_USD,
    max_parallel_spot_workers: int = MAX_CONCURRENT_PHASE1_WORKERS,
    preemptible_only: bool = PREEMPTIBLE_ONLY_DEFAULT,
    repo_root: Path | str = REPO_ROOT,
    subprocess_runner: Callable[..., subprocess.CompletedProcess[str]] = subprocess.run,
    push_oauth_fn: Callable[..., dict[str, Any]] = push_rclone_conf_and_ledgers_to_vm_tmpfs,
    sleep_fn: Callable[[float], None] = time.sleep,
    monotonic_fn: Callable[[], float] = time.monotonic,
) -> dict[str, Any]:
    """
    Idempotent live Phase-1 launcher:
    1. Verifies compartment-wide invariant that ONLY the tiny drain Head VM is On-Demand.
    2. Runs live local Stage-1 Gate G (HP-14) + seeds P0 scratch/g4 truths + binaries to Drive.
    3. Records kept Head VM metadata and max parallel Spot worker setting in `logs/oci_phase1_state.json`.
    4. Launches (or reuses if already RUNNING) strictly Preemptible Wave-0 `p0_bootstrap` worker.
    """
    if not preemptible_only:
        raise RuntimeError("Phase-1 major compute strictly requires preemptible_only=True")

    cache_root = validate_media_backups_path(cache_dir, label="phase1_cache_dir")
    runner = oci_runner or OciCliRunner(
        config_file=(
            cache_root / "xdg_config" / "oci" / "config"
            if (cache_root / "xdg_config" / "oci" / "config").is_file()
            else None
        ),
        dry_run=False,
    )
    ledger = spend_ledger or OciSpendLedger(
        cache_root / "logs" / "oci_spend_ledger.jsonl",
        max_budget_usd=float(max_budget_usd),
    )

    # 0. Enforce only tiny Head node may be On-Demand across compartment
    on_demand_audit = assert_only_head_is_on_demand(runner, infra.compartment_ocid)

    # 1. Local Gate G + Drive bootstrap assets
    local_boot = ensure_local_gate_g_and_seed_drive_bootstrap(
        cache_root,
        manifest_path,
        vardictrust_bin=vardictrust_bin,
        repo_root=repo_root,
        remote=remote,
        remote_prefix=remote_prefix,
        subprocess_runner=subprocess_runner,
    )

    state_path = cache_root / "logs" / "oci_phase1_state.json"
    state = load_phase1_state(state_path)
    state["engine_tag"] = engine_tag
    state["preemptible_only"] = True
    state["max_parallel_spot_workers"] = max(1, min(32, int(max_parallel_spot_workers)))
    state["local_bootstrap"] = local_boot

    # 2. Record Head VM if running
    head_inst = _find_existing_running_head_vm(runner, infra.compartment_ocid)
    if head_inst is not None:
        h_ocid = str(head_inst["id"])
        h_pub, h_priv = _resolve_instance_ips(runner, infra.compartment_ocid, h_ocid, infra.vcn_cidr)
        state["head"] = {
            "instance_ocid": h_ocid,
            "availability_domain": str(head_inst.get("availability-domain") or infra.availability_domains[0]),
            "public_ip": h_pub,
            "private_ip": h_priv,
            "shape": str(head_inst.get("shape") or "VM.Standard.E5.Flex"),
        }

    # 3. Launch or reuse Wave-0 Preemptible p0_bootstrap worker
    existing_p0 = state.get("workers", {}).get("p0_bootstrap")
    p0_already_active = False
    if isinstance(existing_p0, Mapping) and existing_p0.get("state") in ("RUNNING", "COMPLETED"):
        if existing_p0.get("state") == "COMPLETED":
            p0_already_active = True
        elif existing_p0.get("instance_ocid"):
            try:
                inst_data = _extract_data_dict(
                    runner.run_json(["compute", "instance", "get", "--instance-id", str(existing_p0["instance_ocid"])])
                )
                if str(inst_data.get("lifecycle-state") or "").upper() == "RUNNING":
                    p0_already_active = True
            except RuntimeError:
                p0_already_active = False

    if not p0_already_active:
        disc_cap = _active_discovered_spot_cap(state.get("discovered_spot_cap"))
        p0_rec = launch_preemptible_phase1_worker(
            WAVE0_P0_SPEC,
            infra=infra,
            oci_runner=runner,
            spend_ledger=ledger,
            cache_dir=cache_root,
            manifest_path=manifest_path,
            remote=remote,
            remote_prefix=remote_prefix,
            engine_tag=engine_tag,
            max_ocpu_cap=disc_cap.get("max_ocpus"),
            max_mem_cap_gbs=disc_cap.get("max_mem_gbs"),
            preemptible_only=True,
            repo_root=repo_root,
            subprocess_runner=subprocess_runner,
            push_oauth_fn=push_oauth_fn,
            sleep_fn=sleep_fn,
            monotonic_fn=monotonic_fn,
        )
        if p0_rec.get("discovered_spot_ocpus"):
            state["discovered_spot_cap"] = {
                "max_ocpus": int(p0_rec["discovered_spot_ocpus"]),
                "max_mem_gbs": int(p0_rec["discovered_spot_mem_gbs"]),
                "discovered_at_epoch": round(time.time(), 2),
            }
        elif int(p0_rec.get("ocpus") or 0) >= 8:
            state.pop("discovered_spot_cap", None)
        state["workers"]["p0_bootstrap"] = p0_rec
    save_phase1_state(state_path, state)
    return {
        "ok": True,
        "state_path": str(state_path),
        "preemptible_only": True,
        "max_parallel_spot_workers": state["max_parallel_spot_workers"],
        "only_head_on_demand_audit": on_demand_audit,
        "discovered_spot_cap": state.get("discovered_spot_cap"),
        "local_bootstrap": local_boot,
        "head": state.get("head"),
        "p0_bootstrap": state["workers"].get("p0_bootstrap"),
    }


def _poll_remote_worker_status(
    vm_ip: str,
    ssh_key_path: Path,
    *,
    subprocess_runner: Callable[..., subprocess.CompletedProcess[str]] = subprocess.run,
) -> dict[str, Any] | None:
    res = subprocess_runner(
        [
            *_ssh_base_cmd(vm_ip, ssh_key_path),
            f"cat {PHASE1_REMOTE_CACHE_DIR}/logs/phase1_worker_status.json 2>/dev/null || true",
        ],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        timeout=30.0,
        check=False,
    )
    txt = (res.stdout or "").strip()
    if not txt:
        return None
    try:
        parsed = json.loads(txt)
        return parsed if isinstance(parsed, dict) else None
    except ValueError:
        return None


def _sync_remote_dir_to_local(
    vm_ip: str,
    ssh_key_path: Path,
    remote_dir: str,
    local_dir: Path,
    *,
    subprocess_runner: Callable[..., subprocess.CompletedProcess[str]] = subprocess.run,
) -> None:
    local_dir.mkdir(parents=True, exist_ok=True)
    ssh_opt = (
        f"ssh -i {shlex.quote(str(ssh_key_path))} -o BatchMode=yes -o StrictHostKeyChecking=no "
        "-o UserKnownHostsFile=/dev/null -o ConnectTimeout=20"
    )
    subprocess_runner(
        ["rsync", "-az", "-e", ssh_opt, f"ubuntu@{vm_ip}:{remote_dir.rstrip('/')}/", f"{local_dir}/"],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        timeout=1800,
        check=False,
    )


def supervise_phase1_once(
    *,
    infra: OciInfraManifest,
    oci_runner: OciCliRunner,
    spend_ledger: OciSpendLedger,
    cache_dir: Path | str = DEFAULT_CACHE_DIR,
    manifest_path: Path | str = DEFAULT_MANIFEST,
    remote: str = DEFAULT_RCLONE_REMOTE,
    remote_prefix: str = DEFAULT_REMOTE_PREFIX,
    engine_tag: str = PHASE1_ENGINE_TAG_DEFAULT,
    max_parallel_spot_workers: int | None = None,
    preemptible_only: bool = PREEMPTIBLE_ONLY_DEFAULT,
    enforce_spend_guard: bool = False,
    repo_root: Path | str = REPO_ROOT,
    subprocess_runner: Callable[..., subprocess.CompletedProcess[str]] = subprocess.run,
    push_oauth_fn: Callable[..., dict[str, Any]] = push_rclone_conf_and_ledgers_to_vm_tmpfs,
    sleep_fn: Callable[[float], None] = time.sleep,
    monotonic_fn: Callable[[], float] = time.monotonic,
) -> dict[str, Any]:
    """
    Execute one idempotent reconciliation tick of the Phase-1 home supervisor:
    - Enforces PAYG `$0.00` true-spend circuit breaker (`enforce_spend_guard=True`),
    - Verifies compartment-wide invariant that ONLY the tiny drain Head VM is On-Demand,
    - Polls active Spot workers, recovers preempted workers on their surviving Block Volumes,
    - Transitions completed Wave-0 `p0_bootstrap` -> fans out up to 11 parallel Preemptible Wave-1 workers
      (re-probing expired `30m` `discovered_spot_cap` to auto-unlock PAYG `96-128 GB` capacity),
    - Triggers local `Pod P1` `Plane 1` once `P1_tail` uploads, locks `Gate G`,
    - Cleans up completed Spot workers (deleting direct-Drive-archived volumes immediately or
      downgrading `20 -> 0 VPU` without ever overflowing Head VM's `150 GB` boot disk),
    - Runs global `Plane 2A` once all `P1..P10b` complete and auto-terminates the On-Demand
      Head VM once all Wave-1 workers are archived and 0 staging volumes remain.
    """
    assert_only_head_is_on_demand(oci_runner, infra.compartment_ocid)
    cache_root = validate_media_backups_path(cache_dir, label="phase1_cache_dir")
    state_path = cache_root / "logs" / "oci_phase1_state.json"
    state = load_phase1_state(state_path)
    workers: dict[str, dict[str, Any]] = state.setdefault("workers", {})
    actions: list[str] = []
    now_wall = time.time()

    if enforce_spend_guard:
        last_guard = float(state.get("last_zero_spend_guard_epoch") or 0.0)
        if (now_wall - last_guard) >= ZERO_SPEND_GUARD_INTERVAL_SEC:
            guard_rep = enforce_zero_true_spend_guard(
                oci_runner,
                infra=infra,
                spend_ledger=spend_ledger,
                now_epoch=now_wall,
                query_usage_api=True,
            )
            state["last_zero_spend_guard_epoch"] = round(now_wall, 2)
            state["last_zero_spend_guard_summary"] = {
                "ok": bool(guard_rep.get("ok")),
                "guarded_spend_usd": guard_rep.get("guarded_spend_usd"),
                "spawn_allowed": bool(guard_rep.get("spawn_allowed")),
                "emergency_teardown_triggered": bool(guard_rep.get("emergency_teardown_triggered")),
                "trigger_reasons": guard_rep.get("trigger_reasons") or [],
            }
            if guard_rep.get("emergency_teardown_triggered"):
                for rec in workers.values():
                    if str(rec.get("state") or "").upper() in ("RUNNING", "WAITING_GATE_G"):
                        rec["state"] = "STOPPED_BUDGET_GUARD"
                actions.append("emergency_zero_spend_teardown")
                save_phase1_state(state_path, state)
                return {
                    "ok": False,
                    "emergency_teardown_triggered": True,
                    "trigger_reasons": guard_rep.get("trigger_reasons") or [],
                    "actions": actions,
                    "gate_g_locked": bool(state.get("gate_g_locked")),
                    "global_plane2a_done": bool(state.get("global_plane2a_done")),
                    "workers": {k: v.get("state") for k, v in workers.items()},
                }

    max_workers = max(
        1,
        min(
            32,
            int(
                max_parallel_spot_workers
                if max_parallel_spot_workers is not None
                else state.get("max_parallel_spot_workers", MAX_CONCURRENT_PHASE1_WORKERS)
            ),
        ),
    )
    disc_cap = _active_discovered_spot_cap(state.get("discovered_spot_cap"), now_epoch=now_wall)

    spec_by_id: dict[str, Phase1WorkerSpec] = {
        WAVE0_P0_SPEC.worker_id: WAVE0_P0_SPEC,
        **{s.worker_id: s for s in WAVE1_WORKER_SPECS},
    }

    # 1. Inspect every active worker for completion OR Spot/Preemptible eviction
    for wid, rec in list(workers.items()):
        w_state = str(rec.get("state") or "").upper()
        if w_state in ("COMPLETED", "HANDED_OFF", "FAILED"):
            continue
        inst_ocid = str(rec.get("instance_ocid") or "")
        vol_ocid = str(rec.get("volume_ocid") or "")
        pub_ip = str(rec.get("public_ip") or "")

        # Check OCI lifecycle state first (detects Preemptible eviction immediately)
        inst_lc = ""
        if inst_ocid:
            try:
                inst_lc = str(
                    _extract_data_dict(
                        oci_runner.run_json(["compute", "instance", "get", "--instance-id", inst_ocid])
                    ).get("lifecycle-state")
                    or ""
                ).upper()
            except RuntimeError:
                inst_lc = "TERMINATED"

        remote_st = (
            _poll_remote_worker_status(pub_ip, infra.ssh_private_key_path, subprocess_runner=subprocess_runner)
            if (inst_lc == "RUNNING" and pub_ip)
            else None
        )
        if remote_st:
            rec["remote_status"] = remote_st

        # Handle Spot/Preemptible reclamation mid-run -> recover on surviving Block Volume!
        if inst_lc in _TERMINATED_STATES and (not remote_st or remote_st.get("state") != "COMPLETED"):
            actions.append(f"preempted_recovery:{wid}")
            if rec.get("attachment_ocid"):
                _poll_volume_attachment_detached(
                    oci_runner, str(rec["attachment_ocid"]), sleep_fn=sleep_fn, monotonic_fn=monotonic_fn
                )
            if vol_ocid:
                scale_block_volume_vpu(oci_runner, vol_ocid, 0)
                _wait_for_volume_available(oci_runner, vol_ocid, sleep_fn=sleep_fn, monotonic_fn=monotonic_fn)
            spec = spec_by_id.get(wid)
            if spec is not None and vol_ocid:
                try:
                    recovered = launch_preemptible_phase1_worker(
                        spec,
                        infra=infra,
                        oci_runner=oci_runner,
                        spend_ledger=spend_ledger,
                        cache_dir=cache_root,
                        manifest_path=manifest_path,
                        remote=remote,
                        remote_prefix=remote_prefix,
                        engine_tag=engine_tag,
                        existing_volume_ocid=vol_ocid,
                        existing_volume_ad=str(rec.get("availability_domain") or spec.preferred_ad),
                        max_ocpu_cap=disc_cap.get("max_ocpus"),
                        max_mem_cap_gbs=disc_cap.get("max_mem_gbs"),
                        preemptible_only=preemptible_only,
                        repo_root=repo_root,
                        subprocess_runner=subprocess_runner,
                        push_oauth_fn=push_oauth_fn,
                        sleep_fn=sleep_fn,
                        monotonic_fn=monotonic_fn,
                    )
                    recovered["preemption_recoveries"] = int(rec.get("preemption_recoveries", 0)) + 1
                    workers[wid] = recovered
                    actions.append(f"recovered_preemptible_worker:{wid}:{recovered['instance_ocid']}")
                except RuntimeError as exc:
                    rec["state"] = "PREEMPTED_AWAITING_CAPACITY"
                    rec["last_error"] = redact_secret_text(str(exc))[:240]
            continue

        # Handle failed remote worker script: terminate immediately & park volume at 0 VPU (zero idle burn)
        if remote_st and str(remote_st.get("state") or "").upper() == "FAILED":
            detail = str(remote_st.get("detail") or "worker_failed")
            if inst_ocid and inst_lc not in _TERMINATED_STATES:
                _terminate_instance_and_wait(oci_runner, inst_ocid, sleep_fn=sleep_fn, monotonic_fn=monotonic_fn)
            if rec.get("attachment_ocid"):
                _poll_volume_attachment_detached(
                    oci_runner, str(rec["attachment_ocid"]), sleep_fn=sleep_fn, monotonic_fn=monotonic_fn
                )
            if vol_ocid:
                scale_block_volume_vpu(oci_runner, vol_ocid, 0)
            rec["state"] = "FAILED"
            rec["last_error"] = detail
            actions.append(f"failed_and_terminated_0vpu:{wid}:{detail}")
            continue

        # Handle clean completion
        if remote_st and remote_st.get("state") == "COMPLETED":
            if wid == "p0_bootstrap":
                _run_ssh(
                    pub_ip,
                    infra.ssh_private_key_path,
                    f"sync && sudo umount -l /mnt/media_backups/oci_volumes/{wid} 2>/dev/null || true",
                    allowed_rcs=(0, 1),
                    subprocess_runner=subprocess_runner,
                )
                _terminate_instance_and_wait(oci_runner, inst_ocid, sleep_fn=sleep_fn, monotonic_fn=monotonic_fn)
                if rec.get("attachment_ocid"):
                    _poll_volume_attachment_detached(
                        oci_runner, str(rec["attachment_ocid"]), sleep_fn=sleep_fn, monotonic_fn=monotonic_fn
                    )
                if vol_ocid:
                    scale_block_volume_vpu(oci_runner, vol_ocid, 0)
                rec["state"] = "COMPLETED"
                actions.append("completed_and_downgraded:p0_bootstrap")
            else:
                # Pull Priority-0 runs & goldens locally before handoff
                _sync_remote_dir_to_local(
                    pub_ip,
                    infra.ssh_private_key_path,
                    f"{PHASE1_REMOTE_CACHE_DIR}/runs/{engine_tag}",
                    cache_root / "runs" / engine_tag,
                    subprocess_runner=subprocess_runner,
                )
                _sync_remote_dir_to_local(
                    pub_ip,
                    infra.ssh_private_key_path,
                    f"{PHASE1_REMOTE_CACHE_DIR}/goldens",
                    cache_root / "goldens",
                    subprocess_runner=subprocess_runner,
                )
                head = state.get("head") or {}
                head_ad = str(head.get("availability_domain") or PHOENIX_ADS[0])
                head_priv = str(head.get("private_ip") or "")
                head_ocid = str(head.get("instance_ocid") or "")
                w_ad = str(rec.get("availability_domain") or "")
                w_priv = str(rec.get("private_ip") or "")
                drive_archived = bool(remote_st.get("drive_archived"))

                _run_ssh(
                    pub_ip,
                    infra.ssh_private_key_path,
                    f"sync && sudo umount -l /mnt/media_backups/oci_volumes/{wid} 2>/dev/null || true",
                    allowed_rcs=(0, 1),
                    subprocess_runner=subprocess_runner,
                )
                if drive_archived:
                    _terminate_instance_and_wait(oci_runner, inst_ocid, sleep_fn=sleep_fn, monotonic_fn=monotonic_fn)
                    if rec.get("attachment_ocid"):
                        _poll_volume_attachment_detached(
                            oci_runner, str(rec["attachment_ocid"]), sleep_fn=sleep_fn, monotonic_fn=monotonic_fn
                        )
                    if vol_ocid:
                        _wait_for_volume_available(oci_runner, vol_ocid, sleep_fn=sleep_fn, monotonic_fn=monotonic_fn)
                        oci_runner.run_json(["bv", "volume", "delete", "--volume-id", vol_ocid, "--force"])
                    rec["state"] = "HANDED_OFF"
                    actions.append(f"handed_off_direct_drive_and_deleted_vol:{wid}")
                elif w_ad == head_ad and head_ocid:
                    handoff_completed_worker_to_drain(
                        oci_runner,
                        instance_ocid=inst_ocid,
                        volume_ocid=vol_ocid,
                        worker_ad=w_ad,
                        worker_private_ip=w_priv,
                        drain_ad=head_ad,
                        drain_private_ip=head_priv,
                        drain_instance_ocid=head_ocid,
                    )
                    rec["state"] = "HANDED_OFF"
                    actions.append(f"handed_off_same_ad_0vpu:{wid}")
                else:
                    # Park cross-AD volume at 0 VPU instead of overflowing Head VM's 150 GB boot disk
                    _terminate_instance_and_wait(oci_runner, inst_ocid, sleep_fn=sleep_fn, monotonic_fn=monotonic_fn)
                    if rec.get("attachment_ocid"):
                        _poll_volume_attachment_detached(
                            oci_runner, str(rec["attachment_ocid"]), sleep_fn=sleep_fn, monotonic_fn=monotonic_fn
                        )
                    if vol_ocid:
                        scale_block_volume_vpu(oci_runner, vol_ocid, 0)
                    rec["state"] = "HANDED_OFF"
                    actions.append(f"handed_off_parked_0vpu:{wid}")

    # 2. If Wave-0 p0_bootstrap is COMPLETED, fan out up to `max_workers` parallel Preemptible Wave-1 workers
    p0_rec = workers.get("p0_bootstrap")
    if isinstance(p0_rec, Mapping) and p0_rec.get("state") == "COMPLETED":
        launched_this_tick = 0
        for wspec in WAVE1_WORKER_SPECS:
            if wspec.worker_id in workers:
                continue
            active_now = sum(
                1 for r in workers.values() if str(r.get("state") or "").upper() in ("RUNNING", "WAITING_GATE_G")
            )
            if active_now >= max_workers:
                break
            if launched_this_tick > 0:
                sleep_fn(PHASE1_INTER_CANDIDATE_SLEEP_SEC)
            try:
                w_rec = launch_preemptible_phase1_worker(
                    wspec,
                    infra=infra,
                    oci_runner=oci_runner,
                    spend_ledger=spend_ledger,
                    cache_dir=cache_root,
                    manifest_path=manifest_path,
                    remote=remote,
                    remote_prefix=remote_prefix,
                    engine_tag=engine_tag,
                    max_ocpu_cap=disc_cap.get("max_ocpus"),
                    max_mem_cap_gbs=disc_cap.get("max_mem_gbs"),
                    preemptible_only=preemptible_only,
                    repo_root=repo_root,
                    subprocess_runner=subprocess_runner,
                    push_oauth_fn=push_oauth_fn,
                    sleep_fn=sleep_fn,
                    monotonic_fn=monotonic_fn,
                )
                if w_rec.get("discovered_spot_ocpus"):
                    disc_cap = {
                        "max_ocpus": int(w_rec["discovered_spot_ocpus"]),
                        "max_mem_gbs": int(w_rec["discovered_spot_mem_gbs"]),
                        "discovered_at_epoch": round(time.time(), 2),
                    }
                    state["discovered_spot_cap"] = disc_cap
                elif int(w_rec.get("ocpus") or 0) >= 8:
                    state.pop("discovered_spot_cap", None)
                    disc_cap = {}
                workers[wspec.worker_id] = w_rec
                launched_this_tick += 1
                actions.append(
                    f"launched_wave1_preemptible:{wspec.worker_id}:{w_rec['shape']}@{w_rec['availability_domain']}({w_rec['ocpus']}ocpu)"
                )
            except RuntimeError as exc:
                actions.append(f"wave1_launch_deferred:{wspec.worker_id}:{_summarize_oci_service_error(exc)[:200]}")

    # 3. Check if w01_pilot (or legacy w1_pilot) uploaded P1_tail -> run local Pod P1 Plane 1 + harvest once
    w1_rec = workers.get("w01_pilot") or workers.get("w1_pilot")
    if (
        isinstance(w1_rec, Mapping)
        and isinstance(w1_rec.get("remote_status"), Mapping)
        and w1_rec["remote_status"].get("p1_tail_uploaded")
        and not state.get("local_p1_plane1_done")
    ):
        conf_p = resolve_rclone_config_path(cache_root)
        rc_bin = _resolve_rclone_bin()
        pfx = remote_prefix.strip("/")
        subprocess_runner(
            [rc_bin, "copy", "--config", str(conf_p), f"{remote}:{pfx}/prestage/a1_cram", str(cache_root / "prestage" / "a1_cram")],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            timeout=3600,
            check=False,
        )
        p1_res = subprocess_runner(
            [
                sys.executable,
                "-m",
                "lib.oci_colocated_orchestrator",
                "compute-pod",
                "--pod",
                "P1",
                "--manifest",
                str(manifest_path),
                "--cache-dir",
                str(cache_root),
                "--engine-tag",
                engine_tag,
                "--drive-archive",
                "off",
            ],
            cwd=str(_STUDY_DIR),
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            timeout=28800,
            check=False,
        )
        if p1_res.returncode == 0:
            state["local_p1_plane1_done"] = True
            actions.append("local_pod_p1_completed")

    # 4. Gate G causal lock once P1 (local) + P2, P3 (w1_pilot) are COMPLETED && HARVESTED
    if not state.get("gate_g_locked") and state.get("local_p1_plane1_done"):
        if (
            isinstance(w1_rec, Mapping)
            and isinstance(w1_rec.get("remote_status"), Mapping)
            and w1_rec["remote_status"].get("pilot_p2_p3_completed")
            and w1_rec.get("public_ip")
        ):
            _sync_remote_dir_to_local(
                str(w1_rec["public_ip"]),
                infra.ssh_private_key_path,
                f"{PHASE1_REMOTE_CACHE_DIR}/runs/{engine_tag}",
                cache_root / "runs" / engine_tag,
                subprocess_runner=subprocess_runner,
            )
            ledger_p = CheckpointLedger(cache_root / "runs" / engine_tag / "checkpoint_ledger.jsonl")
            if all(is_pod_completed_and_harvested(ledger_p, p) for p in PILOT_PODS):
                gate_lock = assert_pilot_gate_g_locked(cache_root, ledger_p)
                lock_file = cache_root / "logs" / "gate_g_locked.json"
                _atomic_write_json(lock_file, gate_lock)
                for wid, rec in workers.items():
                    if wid != "p0_bootstrap" and rec.get("public_ip") and rec.get("state") == "RUNNING":
                        _run_ssh(
                            str(rec["public_ip"]),
                            infra.ssh_private_key_path,
                            f"cat > {PHASE1_REMOTE_CACHE_DIR}/logs/gate_g_locked.json",
                            input_text=lock_file.read_text(encoding="utf-8"),
                            subprocess_runner=subprocess_runner,
                        )
                state["gate_g_locked"] = True
                actions.append("gate_g_locked_and_broadcast")

    # 5. Global Plane 2A once all P1..P10b are COMPLETED && HARVESTED
    if not state.get("global_plane2a_done"):
        ledger_p = CheckpointLedger(cache_root / "runs" / engine_tag / "checkpoint_ledger.jsonl")
        if all(is_pod_completed_and_harvested(ledger_p, p) for p in ALL_COMPUTE_PODS):
            g_plan = build_global_plane2a_plan(cache_dir=cache_root, engine_tag=engine_tag, ledger=ledger_p)
            run_global_plane2a_live(g_plan, lock_held=False, dry_run=False)
            bucket, ns = resolve_object_storage_config(cache_root)
            coord = CoordinatedUploadLedger(cache_root / "logs" / "oci_upload_ledger.jsonl")
            run_priority0_fast_handoff(
                engine_tag=engine_tag,
                cache_dir=cache_root,
                oci_runner=oci_runner,
                object_storage_bucket=bucket,
                object_storage_namespace=ns,
                rclone_config=resolve_rclone_config_path(cache_root),
                remote=remote,
                coordinated_ledger=coord,
                dry_run=False,
            )
            state["global_plane2a_done"] = True
            actions.append("global_plane2a_and_priority0_completed")

    # 6. Auto-terminate On-Demand Head VM ($0.038/hr -> $0.00/hr) once Phase 1 + archiving are 100% finished
    if state.get("global_plane2a_done"):
        head = state.get("head") if isinstance(state.get("head"), dict) else {}
        head_ocid = str(head.get("instance_ocid") or "").strip()
        head_state = str(head.get("state") or "RUNNING").upper()
        all_wave1_done = all(
            str((workers.get(s.worker_id) or {}).get("state") or "").upper() in ("COMPLETED", "HANDED_OFF")
            for s in WAVE1_WORKER_SPECS
        )
        if head_ocid and head_state not in _TERMINATED_STATES and all_wave1_done:
            live_vols = _as_list(
                oci_runner.run_json(["bv", "volume", "list", "--compartment-id", infra.compartment_ocid, "--all"])
            )
            remaining_staging = [
                v
                for v in live_vols
                if str(v.get("lifecycle-state") or "").upper() not in _TERMINATED_STATES
                and str((v.get("freeform-tags") or {}).get("vardictrust_role") or "").strip().lower() == "staging"
            ]
            if not remaining_staging:
                _terminate_instance_and_wait(oci_runner, head_ocid, sleep_fn=sleep_fn, monotonic_fn=monotonic_fn)
                head["state"] = "TERMINATED"
                state["head"] = head
                actions.append("auto_terminated_on_demand_head_zero_burn")

    save_phase1_state(state_path, state)
    return {
        "ok": True,
        "actions": actions,
        "gate_g_locked": bool(state.get("gate_g_locked")),
        "global_plane2a_done": bool(state.get("global_plane2a_done")),
        "workers": {k: v.get("state") for k, v in workers.items()},
    }


def run_phase1_supervisor_loop(
    *,
    cache_dir: Path | str = DEFAULT_CACHE_DIR,
    manifest_path: Path | str = DEFAULT_MANIFEST,
    max_budget_usd: float = MAX_OCI_BUDGET_USD,
    poll_interval_sec: float = 60.0,
    max_ticks: int = 0,
    max_parallel_spot_workers: int = MAX_CONCURRENT_PHASE1_WORKERS,
    engine_tag: str = PHASE1_ENGINE_TAG_DEFAULT,
    remote: str = DEFAULT_RCLONE_REMOTE,
    remote_prefix: str = DEFAULT_REMOTE_PREFIX,
) -> int:
    cache_root = validate_media_backups_path(cache_dir, label="phase1_cache_dir")
    lock_p = cache_root / "logs" / "oci_phase1_supervisor.lock"
    lock_p.parent.mkdir(parents=True, exist_ok=True)
    fd = os.open(str(lock_p), os.O_CREAT | os.O_RDWR, 0o600)
    try:
        fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except OSError:
        os.close(fd)
        raise RuntimeError(f"Another OCI Phase-1 supervisor already holds {lock_p}")

    try:
        infra = load_oci_infra_manifest(cache_dir=cache_root, enforce_mode_0600=True)
        cfg = cache_root / "xdg_config" / "oci" / "config"
        runner = OciCliRunner(config_file=cfg if cfg.is_file() else None, dry_run=False)
        ledger = OciSpendLedger(cache_root / "logs" / "oci_spend_ledger.jsonl", max_budget_usd=max_budget_usd)

        tick = 0
        while True:
            tick += 1
            rep = supervise_phase1_once(
                infra=infra,
                oci_runner=runner,
                spend_ledger=ledger,
                cache_dir=cache_root,
                manifest_path=manifest_path,
                remote=remote,
                remote_prefix=remote_prefix,
                engine_tag=engine_tag,
                max_parallel_spot_workers=max_parallel_spot_workers,
                preemptible_only=True,
                enforce_spend_guard=True,
            )
            print(json.dumps({"tick": tick, **rep}, sort_keys=True), flush=True)
            if rep.get("emergency_teardown_triggered"):
                return 0
            if rep.get("global_plane2a_done"):
                return 0
            if max_ticks > 0 and tick >= max_ticks:
                return 0
            time.sleep(float(poll_interval_sec))
    finally:
        try:
            fcntl.flock(fd, fcntl.LOCK_UN)
        finally:
            os.close(fd)


def _cli_main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Preemptible-only OCI Phase-1 supervisor and wave launcher.")
    sub = parser.add_subparsers(dest="subcmd", required=True)
    p_sup = sub.add_parser("supervise", help="Run continuous preemption-resilient Phase-1 supervisor.")
    p_sup.add_argument("--cache-dir", default=str(DEFAULT_CACHE_DIR))
    p_sup.add_argument("--manifest", default=str(DEFAULT_MANIFEST))
    p_sup.add_argument("--confirm-oci-budget-usd", type=float, default=MAX_OCI_BUDGET_USD)
    p_sup.add_argument("--poll-sec", type=float, default=60.0)
    p_sup.add_argument("--max-ticks", type=int, default=0)
    p_sup.add_argument("--max-parallel-spot-workers", type=int, default=MAX_CONCURRENT_PHASE1_WORKERS)
    p_sup.add_argument("--engine-tag", default=PHASE1_ENGINE_TAG_DEFAULT)
    p_sup.add_argument("--rclone-remote", default=DEFAULT_RCLONE_REMOTE)
    ns = parser.parse_args(list(argv) if argv is not None else None)
    if ns.subcmd == "supervise":
        return run_phase1_supervisor_loop(
            cache_dir=ns.cache_dir,
            manifest_path=ns.manifest,
            max_budget_usd=float(ns.confirm_oci_budget_usd),
            poll_interval_sec=float(ns.poll_sec),
            max_ticks=int(ns.max_ticks),
            max_parallel_spot_workers=int(ns.max_parallel_spot_workers),
            engine_tag=ns.engine_tag,
            remote=ns.rclone_remote,
        )
    return 2


if __name__ == "__main__":
    raise SystemExit(_cli_main())
