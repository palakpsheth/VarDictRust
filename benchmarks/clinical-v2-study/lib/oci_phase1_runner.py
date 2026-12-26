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
import math
import os
from pathlib import Path
import re
import secrets
import shlex
import shutil
import signal
import subprocess
import sys
import tarfile
import threading
import time
from typing import Any, Callable, Mapping, Sequence

_STUDY_DIR = Path(__file__).resolve().parent.parent
if str(_STUDY_DIR) not in sys.path:
    sys.path.insert(0, str(_STUDY_DIR))

from lib._conveyor import (  # noqa: E402
    APPEND_DECOYS_SIDECARS,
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
    classify_item_prep_tier,
    resolve_rclone_config_path,
)
from lib.hypothesis_probes import run_hypothesis_probes  # noqa: E402
from lib.modal_plane0_burst import REF_PROVENANCE, redact_secret_text  # noqa: E402
from lib.oci_always_free_drain import (  # noqa: E402
    CoordinatedUploadLedger,
    run_priority0_fast_handoff,
    transfer_cross_ad_volume_via_receiver,
)
from lib.vcn_prestage_peer import (  # noqa: E402
    probe_items_on_head_volumes,
    sync_vcn_ro_credentials_to_vm,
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
    OCI_EMERGENCY_HALT_FLAG_REL,
    OCI_SHAPE_PRICING,
    PHOENIX_ADS,
    POST_TERMINATION_USAGE_LAG_SEC,
    SPAWN_CUTOFF_OCI_USD,
    OciCliRunner,
    OciInfraManifest,
    OciSpendLedger,
    compute_block_volume_cost_usd,
    compute_vm_hourly_usd,
    enforce_zero_true_spend_guard,
    load_oci_infra_manifest,
    scale_block_volume_vpu,
)
from lib.oci_smoke_runner import (  # noqa: E402
    _REPO_HARNESS_SYNC_ENTRIES,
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
PHASE1_INTER_CANDIDATE_SLEEP_SEC: float = 8.0
PHASE1_REMOTE_CACHE_DIR: str = "/mnt/media_backups/vardictrust-clinical-v2-study-cache"
PHASE1_REMOTE_REPO_STUDY_DIR: str = f"{PHASE1_REMOTE_CACHE_DIR}/repo/benchmarks/clinical-v2-study"
PHASE1_BOOTSTRAP_ARCHIVE_REL: str = "_oci_bootstrap/binaries_and_gate_g.tar.zst"
PHASE1_ENGINE_TAG_DEFAULT: str = "v1.3.x-baseline"
MAX_CONCURRENT_PHASE1_WORKERS: int = 16
MAX_PREEMPTION_RECOVERIES: int = 12
CORE_RECOVERY_SPEND_CUTOFF_USD: float = 255.0
WGS_ONLY_RECOVERY_SPEND_CUTOFF_USD: float = 282.0
WGS_ONLY_RECOVERY_MAX_ACTIVE_WORKERS: int = 2
WGS_ONLY_RECOVERY_PRIORITY: tuple[str, ...] = ("w05_p7", "w08_p8c", "w11_p10b", "w04_p6")
WGS_ONLY_RECOVERY_WORKERS: frozenset[str] = frozenset(WGS_ONLY_RECOVERY_PRIORITY)
RC2_HEADROOM_GATE_USD: float = 185.0
UNSEEN_SOC_CANARY_CUTOFF_USD: float = 165.0
DISCOVERED_SPOT_CAP_TTL_SEC: float = 1800.0
ZERO_SPEND_GUARD_INTERVAL_SEC: float = 1800.0

_GIAB_S3_PREFIX: str = "https://giab.s3.amazonaws.com/"
_GIAB_NCBI_MIRROR_PREFIX: str = "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/"
_SEQC2_HG38_BED_ID_RE = re.compile(r"^P0_SEQC2_([A-Z0-9]+)_hg38_bed$")
_HG002_2X250_EXACT_BYTES: dict[str, tuple[int, int]] = {
    "P3_C08D4_HG002_2x250_bam": (130_770_531_934, 268_435_456),
    "P3_C08D4_HG002_2x250_bai": (9_451_360, 9_451_360),
}

# Per-AD PAYG compute shape ceilings (verified via `oci limits value list --service-name compute`)
# Decoupled from per-worker Rung-1 caps (16c/128GB standard; 32c/128GB w00 & unseen SoC).
_PER_AD_SHAPE_SPECS: tuple[tuple[str, int, int, int], ...] = (
    # (shape, max_ocpus_per_ad, max_mem_gbs_per_ad, min_usable_ocpus)
    ("VM.Standard.E5.Flex", 83, 1250, 2),
    ("VM.Standard3.Flex", 62, 1666, 2),
    ("VM.Standard.E3.Flex", 100, 1666, 2),
)

# Adaptive 4-rung Preemptible sizing ladder for standard 16c/128GB workers
_PREEMPTIBLE_SIZING_RUNGS: tuple[tuple[int, int, int], ...] = (
    # (target_ocpus, target_mem_gbs, min_avail_ocpus)
    (16, 128, 8),      # Rung 1: PAYG 16 OCPU / 128 GB Spot
    (8, 64, 8),        # Rung 2: 8 OCPU / 64 GB Spot
    (4, 32, 4),        # Rung 3: 4 OCPU / 32 GB Spot
    (2, 16, 2),        # Rung 4: 2 OCPU / 16 GB Spot
)

_ALWAYS_FREE_SHAPES: frozenset[str] = frozenset({"VM.Standard.A1.Flex", "VM.Standard.E2.1.Micro"})

P1_RETAINED_ITEM_IDS: tuple[str, ...] = (
    "P1_C10D1_HG002_MASseq_bai",
    "P1_C10D1_HG002_MASseq_bam",
    "P1_C10D1_HG002_mRNA",
    "P1_C14D1_FFX_IL_T6h",
    "P1_C14D1_FFX_IL_N2h",
    "P1_C14D1_FFX_IL_T1h",
    "P1_C14D1_FFX_IL_T2h",
    "P1_C14D1_FFX_IL_T24h",
    "P1_C14D1_FFX_IL_N24h",
    "P1_C14D1_FFX_IL_N6h",
)

P1_P3_RETAINED_ITEM_IDS: tuple[str, ...] = (
    "P1_C10D1_HG002_MASseq_bai",
    "P1_C10D1_HG002_MASseq_bam",
    "P1_C10D1_HG002_mRNA",
)

P8A_C03D1_ANCHOR_ITEM_IDS: tuple[str, ...] = (
    "P8_C03D1_HG008_BCM_ILMN_T_195x",
    "P8_C03D1_HG008_BCM_ILMN_N_D_169x",
)


@dataclass(frozen=True)
class Phase1WorkerSpec:
    """Declarative specification for one Phase-1 / Phase-2 Preemptible worker."""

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
    preferred_ram_gbs: int = 128
    target_ocpus: int = 16
    depends_on: tuple[str, ...] = ()
    restore_retained_item_ids: tuple[str, ...] = ()
    restore_only: bool = False
    arms_filter: str | None = None
    unseen_soc_mode: str | None = None
    unseen_soc_target_pair: str | None = None
    selective_arm_a_dataset: str | None = None
    run_rust_ablator_loo: bool = False
    priority_anchor_item_ids: tuple[str, ...] = ()
    anchor_fallback_direct_download: bool = False
    skip_bulk_cram_drain: bool = False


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
    min_ram_gbs=32,
    preferred_ram_gbs=128,
    target_ocpus=16,
)

# 12 right-sized Core Wave-1 workers (co-located in dynamic head_ad at launch, ZERO mid-chain eviction)
WAVE1_CORE_WORKER_SPECS: tuple[Phase1WorkerSpec, ...] = (
    Phase1WorkerSpec(
        worker_id="w00_p1_ablator",
        wave=1,
        pods=("P1",),
        volume_gbs=1000,
        volume_role="staging",
        preferred_ad="JkfB:PHX-AD-3",
        estimated_hours=5.0,
        unseen_soc=False,
        pending_p1_only=False,
        min_ram_gbs=64,
        preferred_ram_gbs=128,
        target_ocpus=32,
        run_rust_ablator_loo=True,
        skip_bulk_cram_drain=False,
    ),
    Phase1WorkerSpec(
        worker_id="w01_pilot",
        wave=1,
        pods=("P2",),
        volume_gbs=1250,
        volume_role="staging",
        preferred_ad="JkfB:PHX-AD-3",
        estimated_hours=6.0,
        unseen_soc=False,
        pending_p1_only=False,
        restore_retained_item_ids=P1_RETAINED_ITEM_IDS,
    ),
    Phase1WorkerSpec(
        worker_id="w01b_p3",
        wave=1,
        pods=("P3",),
        volume_gbs=950,
        volume_role="staging",
        preferred_ad="JkfB:PHX-AD-3",
        estimated_hours=8.0,
        unseen_soc=False,
        pending_p1_only=False,
        restore_retained_item_ids=P1_P3_RETAINED_ITEM_IDS,
    ),
    Phase1WorkerSpec(
        worker_id="w01c_p4a",
        wave=1,
        pods=("P4a",),
        volume_gbs=550,
        volume_role="staging",
        preferred_ad="JkfB:PHX-AD-3",
        estimated_hours=6.0,
        unseen_soc=False,
        pending_p1_only=False,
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
        volume_gbs=850,
        volume_role="staging",
        preferred_ad="JkfB:PHX-AD-3",
        estimated_hours=8.0,
    ),
    Phase1WorkerSpec(
        worker_id="w04_p6",
        wave=1,
        pods=("P6a", "P6b"),
        volume_gbs=1600,
        volume_role="staging",
        preferred_ad="JkfB:PHX-AD-3",
        estimated_hours=7.0,
        unseen_soc=False,
    ),
    Phase1WorkerSpec(
        worker_id="w05_p7",
        wave=1,
        pods=("P7",),
        volume_gbs=700,
        volume_role="staging",
        preferred_ad="JkfB:PHX-AD-3",
        estimated_hours=6.0,
        unseen_soc=False,
    ),
    Phase1WorkerSpec(
        worker_id="w06_p8a",
        wave=1,
        pods=("P8a",),
        volume_gbs=650,
        volume_role="staging",
        preferred_ad="JkfB:PHX-AD-3",
        estimated_hours=7.0,
        priority_anchor_item_ids=P8A_C03D1_ANCHOR_ITEM_IDS,
    ),
    Phase1WorkerSpec(
        worker_id="w07_p8b",
        wave=1,
        pods=("P8b",),
        volume_gbs=600,
        volume_role="staging",
        preferred_ad="JkfB:PHX-AD-3",
        estimated_hours=4.5,
        depends_on=("w06_p8a",),
        restore_retained_item_ids=P8A_C03D1_ANCHOR_ITEM_IDS,
        anchor_fallback_direct_download=True,
    ),
    Phase1WorkerSpec(
        worker_id="w08_p8c",
        wave=1,
        pods=("P8c",),
        volume_gbs=750,
        volume_role="staging",
        preferred_ad="JkfB:PHX-AD-3",
        estimated_hours=6.5,
        depends_on=("w06_p8a",),
        restore_retained_item_ids=P8A_C03D1_ANCHOR_ITEM_IDS,
        anchor_fallback_direct_download=True,
    ),
    Phase1WorkerSpec(
        worker_id="w09_p9",
        wave=1,
        pods=("P9",),
        volume_gbs=650,
        volume_role="staging",
        preferred_ad="JkfB:PHX-AD-3",
        estimated_hours=4.5,
        depends_on=("w06_p8a",),
        restore_retained_item_ids=P8A_C03D1_ANCHOR_ITEM_IDS,
        anchor_fallback_direct_download=True,
    ),
    Phase1WorkerSpec(
        worker_id="w10_p10a",
        wave=1,
        pods=("P10a",),
        volume_gbs=550,
        volume_role="staging",
        preferred_ad="JkfB:PHX-AD-3",
        estimated_hours=4.0,
        depends_on=("w06_p8a",),
        restore_retained_item_ids=P8A_C03D1_ANCHOR_ITEM_IDS,
        anchor_fallback_direct_download=True,
    ),
    Phase1WorkerSpec(
        worker_id="w11_p10b",
        wave=1,
        pods=("P10b",),
        volume_gbs=650,
        volume_role="staging",
        preferred_ad="JkfB:PHX-AD-3",
        estimated_hours=5.0,
        depends_on=("w06_p8a",),
        restore_retained_item_ids=P8A_C03D1_ANCHOR_ITEM_IDS,
        anchor_fallback_direct_download=True,
    ),
)

# 6 dedicated 32c/128GB restore-only unseen SoC (DeepSomatic + ClairS) workers (350 GB ILMN/HiFi, 450 GB ONT volumes)
WAVE1_UNSEEN_SOC_SPECS: tuple[Phase1WorkerSpec, ...] = (
    Phase1WorkerSpec(
        worker_id="w12_soc_colo829_ilmn",
        wave=1,
        pods=("P6a",),
        volume_gbs=350,
        volume_role="staging",
        preferred_ad="JkfB:PHX-AD-2",
        estimated_hours=4.0,
        unseen_soc=True,
        min_ram_gbs=64,
        preferred_ram_gbs=128,
        target_ocpus=32,
        depends_on=("w04_p6",),
        restore_retained_item_ids=("P6_C03D3_COLO829T_ERR2752450", "P6_C03D3_COLO829R_ERR2752449"),
        restore_only=True,
        arms_filter="Arm_SoC",
        unseen_soc_mode="auto-canary",
        unseen_soc_target_pair="COLO829_ilmn",
        skip_bulk_cram_drain=True,
    ),
    Phase1WorkerSpec(
        worker_id="w13_soc_colo829_hifi",
        wave=1,
        pods=("P6a",),
        volume_gbs=350,
        volume_role="staging",
        preferred_ad="JkfB:PHX-AD-3",
        estimated_hours=4.0,
        unseen_soc=True,
        min_ram_gbs=64,
        preferred_ram_gbs=128,
        target_ocpus=32,
        depends_on=("w04_p6",),
        restore_retained_item_ids=("P6_C15D4_COLO829_Revio_HiFi_T", "P6_C15D4_COLO829_Revio_HiFi_N"),
        restore_only=True,
        arms_filter="Arm_SoC",
        unseen_soc_mode="auto-canary",
        unseen_soc_target_pair="COLO829_hifi",
        skip_bulk_cram_drain=True,
    ),
    Phase1WorkerSpec(
        worker_id="w14_soc_colo829_ont",
        wave=1,
        pods=("P6a",),
        volume_gbs=450,
        volume_role="staging",
        preferred_ad="JkfB:PHX-AD-1",
        estimated_hours=4.0,
        unseen_soc=True,
        min_ram_gbs=64,
        preferred_ram_gbs=128,
        target_ocpus=32,
        depends_on=("w04_p6",),
        restore_retained_item_ids=("P6_C16D4_COLO829_ONT_SUP_T_PAU59949", "P6_C16D4_COLO829_ONT_SUP_N_PAU59807"),
        restore_only=True,
        arms_filter="Arm_SoC",
        unseen_soc_mode="auto-canary",
        unseen_soc_target_pair="COLO829_ont",
        skip_bulk_cram_drain=True,
    ),
    Phase1WorkerSpec(
        worker_id="w15_soc_hs578t_ilmn",
        wave=1,
        pods=("P7",),
        volume_gbs=350,
        volume_role="staging",
        preferred_ad="JkfB:PHX-AD-2",
        estimated_hours=4.0,
        unseen_soc=True,
        min_ram_gbs=64,
        preferred_ram_gbs=128,
        target_ocpus=32,
        depends_on=("w05_p7",),
        restore_retained_item_ids=("P7_C03D4_Hs578_Tumor_Illumina", "P7_C03D4_Hs578_Normal_Illumina"),
        restore_only=True,
        arms_filter="Arm_SoC",
        unseen_soc_mode="auto-canary",
        unseen_soc_target_pair="HS578T_ilmn",
        skip_bulk_cram_drain=True,
    ),
    Phase1WorkerSpec(
        worker_id="w16_soc_hs578t_hifi",
        wave=1,
        pods=("P7",),
        volume_gbs=350,
        volume_role="staging",
        preferred_ad="JkfB:PHX-AD-3",
        estimated_hours=4.0,
        unseen_soc=True,
        min_ram_gbs=64,
        preferred_ram_gbs=128,
        target_ocpus=32,
        depends_on=("w05_p7",),
        restore_retained_item_ids=("P7_HPC8a_Hs578_Tumor_HiFi", "P7_HPC8a_Hs578_Normal_HiFi"),
        restore_only=True,
        arms_filter="Arm_SoC",
        unseen_soc_mode="auto-canary",
        unseen_soc_target_pair="HS578T_hifi",
        skip_bulk_cram_drain=True,
    ),
    Phase1WorkerSpec(
        worker_id="w17_soc_hs578t_ont",
        wave=1,
        pods=("P7",),
        volume_gbs=450,
        volume_role="staging",
        preferred_ad="JkfB:PHX-AD-1",
        estimated_hours=4.0,
        unseen_soc=True,
        min_ram_gbs=64,
        preferred_ram_gbs=128,
        target_ocpus=32,
        depends_on=("w05_p7",),
        restore_retained_item_ids=("P7_HPC9b_Hs578_Tumor_ONT", "P7_HPC9b_Hs578_Normal_ONT"),
        restore_only=True,
        arms_filter="Arm_SoC",
        unseen_soc_mode="auto-canary",
        unseen_soc_target_pair="HS578T_ont",
        skip_bulk_cram_drain=True,
    ),
)

# 5 dedicated 16c/128GB restore-only selective full-autosome Arm A (VarDictJava v1.8.3) workers (300 GB volumes)
WAVE1_SELECTIVE_ARM_A_SPECS: tuple[Phase1WorkerSpec, ...] = (
    Phase1WorkerSpec(
        worker_id="w18_arma_c08d4",
        wave=1,
        pods=("P3",),
        volume_gbs=300,
        volume_role="staging",
        preferred_ad="JkfB:PHX-AD-2",
        estimated_hours=5.0,
        min_ram_gbs=32,
        preferred_ram_gbs=128,
        target_ocpus=16,
        depends_on=("w01b_p3",),
        restore_retained_item_ids=("P3_C08D4_HG002_2x250_bam", "P3_C08D4_HG002_2x250_bai"),
        restore_only=True,
        arms_filter="Arm_A",
        selective_arm_a_dataset="C08-D4",
        skip_bulk_cram_drain=True,
    ),
    Phase1WorkerSpec(
        worker_id="w19_arma_c03d1",
        wave=1,
        pods=("P8a",),
        volume_gbs=300,
        volume_role="staging",
        preferred_ad="JkfB:PHX-AD-3",
        estimated_hours=5.0,
        min_ram_gbs=32,
        preferred_ram_gbs=128,
        target_ocpus=16,
        depends_on=("w06_p8a",),
        restore_retained_item_ids=P8A_C03D1_ANCHOR_ITEM_IDS,
        restore_only=True,
        arms_filter="Arm_A",
        selective_arm_a_dataset="C03-D1",
        skip_bulk_cram_drain=True,
    ),
    Phase1WorkerSpec(
        worker_id="w20_arma_c03d2",
        wave=1,
        pods=("P5a",),
        volume_gbs=300,
        volume_role="staging",
        preferred_ad="JkfB:PHX-AD-1",
        estimated_hours=5.0,
        min_ram_gbs=32,
        preferred_ram_gbs=128,
        target_ocpus=16,
        depends_on=("w03_p5",),
        restore_retained_item_ids=("P5_C03D2_HCC1395_WGS_IL_T_1", "P5_C03D2_HCC1395_WGS_IL_N_1"),
        restore_only=True,
        arms_filter="Arm_A",
        selective_arm_a_dataset="C03-D2",
        skip_bulk_cram_drain=True,
    ),
    Phase1WorkerSpec(
        worker_id="w21_arma_c03d3",
        wave=1,
        pods=("P6a",),
        volume_gbs=300,
        volume_role="staging",
        preferred_ad="JkfB:PHX-AD-2",
        estimated_hours=5.0,
        min_ram_gbs=32,
        preferred_ram_gbs=128,
        target_ocpus=16,
        depends_on=("w04_p6",),
        restore_retained_item_ids=("P6_C03D3_COLO829T_ERR2752450", "P6_C03D3_COLO829R_ERR2752449"),
        restore_only=True,
        arms_filter="Arm_A",
        selective_arm_a_dataset="C03-D3",
        skip_bulk_cram_drain=True,
    ),
    Phase1WorkerSpec(
        worker_id="w22_arma_c03d4",
        wave=1,
        pods=("P7",),
        volume_gbs=300,
        volume_role="staging",
        preferred_ad="JkfB:PHX-AD-3",
        estimated_hours=5.0,
        min_ram_gbs=32,
        preferred_ram_gbs=128,
        target_ocpus=16,
        depends_on=("w05_p7",),
        restore_retained_item_ids=("P7_C03D4_Hs578_Tumor_Illumina", "P7_C03D4_Hs578_Normal_Illumina"),
        restore_only=True,
        arms_filter="Arm_A",
        selective_arm_a_dataset="C03-D4",
        skip_bulk_cram_drain=True,
    ),
)

# Full Wave-1 execution DAG: 12 Core + 6 Unseen SoC + 5 Selective Arm A = 23 specs
WAVE1_WORKER_SPECS: tuple[Phase1WorkerSpec, ...] = (
    *WAVE1_CORE_WORKER_SPECS,
    *WAVE1_UNSEEN_SOC_SPECS,
    *WAVE1_SELECTIVE_ARM_A_SPECS,
)


def build_phase2_rerun_worker_specs(
    engine_tag: str,
    *,
    preferred_ad: str = "JkfB:PHX-AD-3",
) -> tuple[Phase1WorkerSpec, ...]:
    """Build 8 parallel 16c/128GB `restore-only` Phase-2 rerun workers covering all 16 compute pods."""
    safe_tag = re.sub(r"[^A-Za-z0-9_.-]+", "_", str(engine_tag or "rerun")).strip("_") or "rerun"
    pod_groups: tuple[tuple[str, ...], ...] = (
        ("P1", "P2"),
        ("P3", "P4a"),
        ("P4b", "P5a"),
        ("P5b", "P6a"),
        ("P6b", "P7"),
        ("P8a", "P8b"),
        ("P8c", "P9"),
        ("P10a", "P10b"),
    )
    ad_cycle = (preferred_ad, *[a for a in PHOENIX_ADS if a != preferred_ad])
    specs: list[Phase1WorkerSpec] = []
    for idx, pods in enumerate(pod_groups, start=1):
        specs.append(
            Phase1WorkerSpec(
                worker_id=f"r{idx:02d}_{safe_tag}_{pods[0].lower()}_{pods[-1].lower()}",
                wave=2,
                pods=pods,
                volume_gbs=450,
                volume_role="staging",
                preferred_ad=ad_cycle[(idx - 1) % len(ad_cycle)],
                estimated_hours=4.0,
                unseen_soc=False,
                min_ram_gbs=32,
                preferred_ram_gbs=128,
                target_ocpus=16,
                restore_only=True,
                skip_bulk_cram_drain=True,
            )
        )
    return tuple(specs)


def can_launch_rc2_under_headroom(
    spend_ledger: OciSpendLedger,
    *,
    headroom_gate_usd: float = RC2_HEADROOM_GATE_USD,
) -> tuple[bool, float]:
    """Return `(allowed, effective_spent_usd)` enforcing `< $185.00` headroom gate before `v2.0.0-rc2`."""
    summary = spend_ledger.summary()
    eff_usd = float(summary.get("effective_spent_usd", 0.0))
    return (eff_usd < float(headroom_gate_usd), round(eff_usd, 4))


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


def _lifecycle_from_instance_get_error(exc: RuntimeError) -> str:
    """Return ``TERMINATED`` only for 404/NotFound instance-get errors; ``UNKNOWN`` for transient blips."""
    msg = str(exc)
    if "NotAuthorizedOrNotFound" in msg or '"status": 404' in msg or "status=404" in msg:
        return "TERMINATED"
    return "UNKNOWN"


def _audit_only_head_is_on_demand_with_instances(
    oci_runner: OciCliRunner,
    compartment_ocid: str,
) -> tuple[dict[str, Any], list[Mapping[str, Any]]]:
    """
    Fail-closed live compartment invariant verifier returning `(summary, instances)`:
    ONLY the tiny drain head VM (`vardictrust_role == "drain_head"` with `<= 2` OCPUs)
    or Always-Free shapes (`VM.Standard.A1.Flex`, `VM.Standard.E2.1.Micro`) may run
    without `preemptible-instance-config`.
    """
    if oci_runner.dry_run:
        return {"ok": True, "checked": 0, "preemptible_workers": 0, "head_on_demand": 0}, []
    raw_instances = _as_list(
        oci_runner.run_json(["compute", "instance", "list", "--compartment-id", compartment_ocid, "--all"])
    )
    instances: list[Mapping[str, Any]] = [inst for inst in raw_instances if isinstance(inst, Mapping)]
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
    }, instances


def assert_only_head_is_on_demand(
    oci_runner: OciCliRunner,
    compartment_ocid: str,
) -> dict[str, Any]:
    """
    Fail-closed live compartment invariant verifier: ONLY the tiny drain head VM
    (`vardictrust_role == "drain_head"` with `<= 2` OCPUs) or Always-Free shapes
    (`VM.Standard.A1.Flex`, `VM.Standard.E2.1.Micro`) may run without `preemptible-instance-config`.
    """
    summary, _instances = _audit_only_head_is_on_demand_with_instances(oci_runner, compartment_ocid)
    return summary


def _reap_untracked_unattached_worker_orphans(
    oci_runner: OciCliRunner,
    compartment_ocid: str,
    instances: Sequence[Mapping[str, Any]],
    tracked_ocids: set[str],
    *,
    sleep_fn: Callable[[float], None] = time.sleep,
    monotonic_fn: Callable[[], float] = time.monotonic,
) -> list[str]:
    """
    Terminate untracked `vardictrust-p1-*` orphan worker VMs left by an abrupt
    supervisor kill ONLY when verified to have zero active Block Volume attachments.
    """
    reaped: list[str] = []
    if oci_runner.dry_run:
        return reaped
    for inst in instances:
        state = str(inst.get("lifecycle-state") or "").upper()
        if state in _TERMINATED_STATES:
            continue
        inst_id = str(inst.get("id") or "").strip()
        if not inst_id or inst_id in tracked_ocids:
            continue
        tags = inst.get("freeform-tags") if isinstance(inst.get("freeform-tags"), Mapping) else {}
        role = str(tags.get("vardictrust_role") or "").strip()
        dname = str(inst.get("display-name") or "").strip()
        if role != "phase1_worker" and not dname.startswith("vardictrust-p1-"):
            continue
        atts = _as_list(
            oci_runner.run_json(
                [
                    "compute",
                    "volume-attachment",
                    "list",
                    "--compartment-id",
                    compartment_ocid,
                    "--instance-id",
                    inst_id,
                    "--all",
                ]
            )
        )
        has_active_att = any(
            isinstance(a, Mapping)
            and str(a.get("lifecycle-state") or "").upper() not in ("DETACHED", "DETACHING", "")
            for a in atts
        )
        if has_active_att:
            continue
        _terminate_instance_and_wait(oci_runner, inst_id, sleep_fn=sleep_fn, monotonic_fn=monotonic_fn)
        reaped.append(f"reaped_untracked_orphan_vm:{inst_id}")
    return reaped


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
    target_ocpus: int = 16,
    min_ram_gbs: int = 128,
    hard_min_ram_gbs: int = 16,
    max_ocpu_cap: int | None = None,
    max_mem_cap_gbs: int | None = None,
    prefer_same_ad: bool = False,
    preemptible_only: bool = PREEMPTIBLE_ONLY_DEFAULT,
) -> list[tuple[str, str, int, int, bool]]:
    """
    Build strictly Preemptible (`preemptible=True`) `(shape, ad, ocpus, memory_gbs, preemptible)`
    candidates decoupling PAYG AD quotas (`83 E5 / 62 Std3 / 100 E3`) from per-worker Rung-1 caps
    (`16c/128GB` standard; `32c/128GB` for `w00_p1_ablator` and unseen SoC), stepping down across
    `16 -> 8 -> 4 -> 2` (or `32 -> 16 -> 8 -> 4 -> 2`). When `prefer_same_ad=True`, exhausts all 3
    shapes in `preferred_ad` (`head_ad`) per rung before spilling cross-AD.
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

    req_ocpus = max(2, int(target_ocpus))
    req_ram = max(16, int(min_ram_gbs))
    high_ram_4ocpu: tuple[tuple[int, int, int], ...] = ((4, 64, 4),) if int(hard_min_ram_gbs) > 32 else ()
    if req_ocpus >= 32:
        rungs: tuple[tuple[int, int, int], ...] = (
            (32, req_ram, 16),
            (16, req_ram, 8),
            (8, 64, 8),
            *high_ram_4ocpu,
            (4, 32, 4),
            (2, 16, 2),
        )
    else:
        rungs = (
            (req_ocpus, req_ram, min(8, req_ocpus)),
            (8, 64, 8),
            *high_ram_4ocpu,
            (4, 32, 4),
            (2, 16, 2),
        )

    valid_shapes = [
        (shape, max_ocpus, max_mem, min_ocpus)
        for shape, max_ocpus, max_mem, min_ocpus in _PER_AD_SHAPE_SPECS
        if OCI_SHAPE_PRICING.get(shape) is None or OCI_SHAPE_PRICING[shape].supports_preemptible
    ]

    candidates: list[tuple[str, str, int, int, bool]] = []
    seen: set[tuple[str, str, int, int]] = set()
    for rung_ocpus, rung_mem, rung_min_avail in rungs:
        pairs = (
            [(ad, sh_spec) for ad in ordered_ads for sh_spec in valid_shapes]
            if prefer_same_ad
            else [(ad, sh_spec) for sh_spec in valid_shapes for ad in ordered_ads]
        )
        for ad, (shape, max_ocpus, max_shape_mem, min_ocpus) in pairs:
            pricing = OCI_SHAPE_PRICING.get(shape)
            used = int(usage.get((ad, shape), 0))
            avail = max_ocpus - used
            if avail < max(min_ocpus, rung_min_avail):
                continue
            eff_ocpus = min(avail, rung_ocpus)
            eff_mem = min(eff_ocpus * 16, int(rung_mem or max(16, eff_ocpus * 8)))
            if max_ocpu_cap is not None and eff_ocpus > int(max_ocpu_cap):
                continue
            if (
                max_mem_cap_gbs is not None
                and int(max_mem_cap_gbs) >= int(hard_min_ram_gbs)
                and eff_mem > int(max_mem_cap_gbs)
            ):
                eff_mem = min(eff_mem, int(max_mem_cap_gbs))
            if pricing is not None:
                eff_mem = min(eff_mem, pricing.max_mem_gbs_per_ad)
            eff_mem = min(eff_mem, max_shape_mem)
            eff_mem = max(eff_ocpus * 2, eff_mem)
            if eff_mem < int(hard_min_ram_gbs):
                continue
            key = (shape, ad, eff_ocpus, eff_mem)
            if key in seen:
                continue
            seen.add(key)
            candidates.append((shape, ad, eff_ocpus, eff_mem, True))
    return candidates


def _extracted_ref_archives_present(oci_prestage: Path) -> tuple[bool, bool]:
    ref_dir = oci_prestage / "static" / "ref"
    hs37d5_ready = (ref_dir / "hs37d5.fa").is_file() and (ref_dir / "hs37d5.fa.fai").is_file()
    sist_base = ref_dir / "GRCh38.d1.vd1_plus_IS_decoys.fa"
    sist_ready = sist_base.is_file() and all(
        (ref_dir / f"{sist_base.name}{ext}").is_file() for ext in APPEND_DECOYS_SIDECARS
    )
    return hs37d5_ready, sist_ready


def build_oci_remapped_manifest(
    manifest_path: Path | str,
    oci_cache_dir: Path | str = PHASE1_REMOTE_CACHE_DIR,
    *,
    pending_p1_only: bool = False,
    local_cache_dir_for_p1: Path | str | None = None,
    skip_extracted_raw_ref_archives: bool | None = None,
) -> dict[str, Any]:
    """
    Build an OCI-ready copy of `plane0_pods_manifest.json`:
    - Remaps `references` to `<oci_cache_dir>/prestage/static/ref/...`
    - Remaps all 7 `P0_SEQC2_<PANEL>_hg38_bed` `source_path`s to `$OCI_PRESTAGE/static/truth/SEQC2_<PANEL>_hg19.bed`
    - Appends `https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/...` fallbacks to all single-URL `giab.s3` items
    - Rewrites `P0` `INPLACE_SYMLINK` items to Drive-backed `STATIC_DOWNLOAD` (`urls=[]`)
    - Rewrites all 7 `P1` `INPLACE_SYMLINK` items to Drive-backed `STATIC_DOWNLOAD` when `pending_p1_only=False`
      (and drops them when `pending_p1_only=True`)
    - Rewrites `P3_C08D4_HG002_2x250_{bam,bai}` to `STATIC_DOWNLOAD` from public GIAB S3 with exact byte sizes
      (`130_770_531_934` / `9_451_360`)
    - Skips `P0_hs37d5_fa_gz` and `P0_AccuGenomics_SIST_REFS_zip` when extracted FASTAs+indexes already exist
      (or when `skip_extracted_raw_ref_archives=True`)
    - Sets `min_free_gb = 25.0` and removes `blackout_window_local`
    """
    oci_root, oci_prestage = resolve_cache_paths(oci_cache_dir)
    raw = json.loads(Path(manifest_path).read_text(encoding="utf-8"))
    out = dict(raw)
    out["references"] = _remap_and_sanitize_oci_references(raw.get("references") or {}, oci_prestage)
    out["min_free_gb"] = 25.0
    out.pop("blackout_window_local", None)

    if skip_extracted_raw_ref_archives is True:
        skip_hs37d5_gz, skip_sist_zip = True, True
    elif skip_extracted_raw_ref_archives is False:
        skip_hs37d5_gz, skip_sist_zip = False, False
    else:
        skip_hs37d5_gz, skip_sist_zip = _extracted_ref_archives_present(oci_prestage)

    local_prestage: Path | None = None
    if pending_p1_only and local_cache_dir_for_p1 is not None:
        _, local_prestage = resolve_cache_paths(local_cache_dir_for_p1)

    new_items: list[dict[str, Any]] = []
    for raw_it in raw.get("items") or []:
        it = dict(raw_it)
        iid = str(it.get("id") or "")
        pod_id = str(it.get("pod_id") or "")
        dest_rel = str(it.get("dest") or "").lstrip("/")
        recipe = str(it.get("transform_recipe") or "")

        if iid == "P0_hs37d5_fa_gz" and skip_hs37d5_gz:
            continue
        if iid == "P0_AccuGenomics_SIST_REFS_zip" and skip_sist_zip:
            continue

        m_seqc2 = _SEQC2_HG38_BED_ID_RE.match(iid)
        if m_seqc2 is not None:
            panel = m_seqc2.group(1)
            it["source_path"] = str(oci_prestage / "static" / "truth" / f"SEQC2_{panel}_hg19.bed")

        if iid in _HG002_2X250_GIAB_S3_URLS:
            it["transform_recipe"] = "STATIC_DOWNLOAD"
            it["urls"] = list(_HG002_2X250_GIAB_S3_URLS[iid])
            it.pop("source_path", None)
            if iid in _HG002_2X250_EXACT_BYTES:
                est_dest, est_tmp = _HG002_2X250_EXACT_BYTES[iid]
                it["est_dest_bytes"] = est_dest
                it["est_tmp_bytes"] = est_tmp

        urls = list(it.get("urls") or [])
        if len(urls) == 1 and str(urls[0]).startswith(_GIAB_S3_PREFIX):
            rel_giab = str(urls[0])[len(_GIAB_S3_PREFIX) :]
            it["urls"] = [urls[0], f"{_GIAB_NCBI_MIRROR_PREFIX}{rel_giab}"]

        if iid in _HG002_2X250_GIAB_S3_URLS:
            new_items.append(it)
            continue

        if pod_id == "P0" and recipe == "INPLACE_SYMLINK" and dest_rel:
            # Restored as a real file on OCI from Drive or NCBI/GIAB S3; rewrite to STATIC_DOWNLOAD
            # so `_is_item_already_staged` recognizes the materialized regular file without replacing
            # it with a broken self-symlink loop.
            it["transform_recipe"] = "STATIC_DOWNLOAD"
            it["urls"] = []
            it.pop("source_path", None)
            new_items.append(it)
            continue

        if pod_id == "P1" and recipe == "INPLACE_SYMLINK":
            if pending_p1_only:
                continue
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
            gate_g_candidates = (
                vt_bin.parent / "vardictrust-gate-g",
                cache_root / "cargo-target" / "release" / "vardictrust-gate-g",
                rr / "target" / "release" / "vardictrust-gate-g",
            )
            for gg_bin in gate_g_candidates:
                if gg_bin.is_file():
                    tf.add(gg_bin, arcname="cargo-target/release/vardictrust-gate-g")
                    break
            ablator_candidates = (
                vt_bin.parent / "rust_ablator",
                cache_root / "cargo-target" / "release" / "rust_ablator",
                rr / "benchmarks" / "clinical-v2-study" / "rust_ablator" / "target" / "release" / "rust_ablator",
                rr / "target" / "release" / "rust_ablator",
            )
            for ab_bin in ablator_candidates:
                if ab_bin.is_file():
                    tf.add(ab_bin, arcname="cargo-target/release/rust_ablator")
                    break
            for log_name in ("gate_g_locked.json", "engine_capabilities.json"):
                lp = cache_root / "logs" / log_name
                if lp.is_file():
                    tf.add(lp, arcname=f"logs/{log_name}")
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
    """
    Mount the Block Volume directly onto `$STUDY_CACHE_DIR` as a single `vfsmount` (zero `EXDEV`
    on `os.replace(tmp -> prestage)` and accurate `statvfs` on `prestage_dir`):
      1. Stop `docker.socket` + `docker.service` and lazy-unmount any existing tmpfs at `$CACHE/xdg_config/rclone`.
      2. Mount `$DEV` temporarily at `$VOL_MNT` and `rsync -a --exclude xdg_config/rclone` any missing
         boot-disk envs (`conda-cli`, `conda-truvari`, `conda-clair3`, `venv`) onto `$VOL_MNT`.
      3. `umount "$VOL_MNT"` and mount `$DEV` directly onto `$CACHE`.
      4. Recreate `16 MiB` `0700` RAM `tmpfs` at `$CACHE/xdg_config/rclone`, ensure `$CACHE/docker-data-root`
         is `root:root` (NEVER `chown -R`!), and restart Docker.
    """
    vol_mnt = f"/mnt/media_backups/oci_volumes/{worker_id}"
    vol_lbl = f"vt_{worker_id}"[:16]
    q_mnt = shlex.quote(vol_mnt)
    q_dev = shlex.quote(device_hint)
    q_lbl = shlex.quote(vol_lbl)
    q_cache = shlex.quote(PHASE1_REMOTE_CACHE_DIR)
    fmt_line = f'sudo mkfs.ext4 -F -m 0 -L {q_lbl} "$DEV"\n' if format_ext4 else ""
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
        'sudo systemctl stop docker.socket docker.service 2>/dev/null || true\n'
        'sudo umount -l "$CACHE/xdg_config/rclone" 2>/dev/null || true\n'
        f"{fmt_line}"
        'sudo mkdir -p "$VOL_MNT" "$CACHE"\n'
        'if ! mountpoint -q "$CACHE"; then\n'
        '  mountpoint -q "$VOL_MNT" || sudo mount "$DEV" "$VOL_MNT"\n'
        '  sudo chown ubuntu:ubuntu "$VOL_MNT"\n'
        '  for _env in conda-cli conda-truvari conda-clair3 venv; do\n'
        '    if [ -d "$CACHE/$_env" ] && [ ! -d "$VOL_MNT/$_env" ]; then\n'
        '      rsync -a --exclude xdg_config/rclone "$CACHE/$_env/" "$VOL_MNT/$_env/"\n'
        '    fi\n'
        '  done\n'
        '  sudo umount "$VOL_MNT"\n'
        '  sudo mount "$DEV" "$CACHE"\n'
        'fi\n'
        'sudo chown ubuntu:ubuntu "$CACHE"\n'
        'mkdir -p "$CACHE/prestage" "$CACHE/runs" "$CACHE/goldens" "$CACHE/tmp" "$CACHE/logs" "$CACHE/ncbi" "$CACHE/hts_ref_cache" "$CACHE/xdg_config/rclone"\n'
        'sudo mkdir -p "$CACHE/docker-data-root"\n'
        'sudo chown root:root "$CACHE/docker-data-root"\n'
        'mountpoint -q "$CACHE/xdg_config/rclone" || sudo mount -t tmpfs -o size=16m,mode=0700,uid=$(id -u ubuntu),gid=$(id -g ubuntu) tmpfs "$CACHE/xdg_config/rclone"\n'
        'sudo systemctl start docker.socket docker.service 2>/dev/null || sudo systemctl start docker 2>/dev/null || true\n'
        'find "$CACHE/prestage" -type f \\( -name "*.part*" -o -name "*.aria2" \\) -delete 2>/dev/null || true\n'
        'rm -rf "$CACHE/prestage/tmp/"* 2>/dev/null || true\n'
        'echo "BIND_MOUNT_OK"\n'
    )


def _build_unmount_volume_script(worker_id: str) -> str:
    """Stop worker, detached bg uploader, and Docker cleanly, then unmount tmpfs + `$CACHE` before detach."""
    q_cache = shlex.quote(PHASE1_REMOTE_CACHE_DIR)
    q_wid = shlex.quote(worker_id)
    return (
        "set -euo pipefail\n"
        f"CACHE={q_cache}\n"
        f"WORKER_ID={q_wid}\n"
        "sudo systemctl stop vardictrust-phase1-worker.service 2>/dev/null || true\n"
        "pkill -TERM -f '[l]ib\\.oci_bg_uploader' 2>/dev/null || true\n"
        "pkill -TERM -f '[.]rclone_bg_' 2>/dev/null || true\n"
        "sleep 2\n"
        "pkill -KILL -f '[l]ib\\.oci_bg_uploader' 2>/dev/null || true\n"
        "pkill -KILL -f '[.]rclone_bg_' 2>/dev/null || true\n"
        "sudo systemctl stop docker.socket docker.service 2>/dev/null || true\n"
        "sync\n"
        'if mountpoint -q "$CACHE/xdg_config/rclone" && mountpoint -q "$CACHE"; then\n'
        '  sudo umount "$CACHE/xdg_config/rclone" && sudo umount "$CACHE" || { sudo fuser -km "$CACHE" 2>/dev/null || true; sleep 1; if mountpoint -q "$CACHE/xdg_config/rclone"; then sudo umount "$CACHE/xdg_config/rclone"; fi; sudo umount "$CACHE"; }\n'
        "else\n"
        '  if mountpoint -q "$CACHE/xdg_config/rclone"; then sudo umount "$CACHE/xdg_config/rclone"; fi\n'
        '  if mountpoint -q "$CACHE"; then sudo umount "$CACHE" || { sudo fuser -km "$CACHE" 2>/dev/null || true; sleep 1; sudo umount "$CACHE"; }; fi\n'
        "fi\n"
        'echo "UNMOUNT_OK:${WORKER_ID}"\n'
    )


def _build_post_sync_env_bootstrap_script() -> str:
    """
    Post-sync worker environment bootstrap:
      1. `uv sync --project "$REPO" --frozen --no-install-project` into `$CACHE/venv`
      2. `micromamba install -y -p "$CACHE/conda-cli"` filtering out `aardvark` (preserving v1.3.0 symlink)
      3. `micromamba create/install -y -p "$CACHE/conda-clair3" -f "$REPO/env/study-clair3.yml"`
    """
    q_cache = shlex.quote(PHASE1_REMOTE_CACHE_DIR)
    q_repo = shlex.quote(PHASE1_REMOTE_REPO_STUDY_DIR)
    return (
        "set -euo pipefail\n"
        f"CACHE={q_cache}\n"
        f"REPO={q_repo}\n"
        'export PATH="$CACHE/venv/bin:$CACHE/conda-cli/bin:$CACHE/conda-clair3/bin:/opt/vardictrust/bin:/opt/vardictrust/oci-venv/bin:$HOME/.local/bin:$PATH"\n'
        'export UV_PROJECT_ENVIRONMENT="$CACHE/venv"\n'
        'if command -v uv >/dev/null 2>&1 && [ -f "$REPO/pyproject.toml" ]; then\n'
        '  uv sync --project "$REPO" --frozen --no-install-project\n'
        "fi\n"
        'MM_BIN="$(command -v micromamba || true)"\n'
        'if [ -n "$MM_BIN" ] && [ -f "$REPO/env/study-cli-tools.yml" ]; then\n'
        '  AARDVARK_LINK=""\n'
        '  if [ -L "$CACHE/conda-cli/bin/aardvark" ]; then\n'
        '    AARDVARK_LINK="$(readlink -f "$CACHE/conda-cli/bin/aardvark")"\n'
        "  fi\n"
        '  FILTERED_YML="$CACHE/tmp/study-cli-tools.no-aardvark.yml"\n'
        '  grep -v -E "^[[:space:]]*-[[:space:]]*aardvark([[:space:]=<>!]|$)" "$REPO/env/study-cli-tools.yml" > "$FILTERED_YML"\n'
        '  if [ -d "$CACHE/conda-cli" ]; then\n'
        '    "$MM_BIN" install -y -p "$CACHE/conda-cli" -f "$FILTERED_YML"\n'
        "  else\n"
        '    "$MM_BIN" create -y -p "$CACHE/conda-cli" -f "$FILTERED_YML"\n'
        "  fi\n"
        '  rm -f "$FILTERED_YML"\n'
        '  if [ -n "$AARDVARK_LINK" ] && [ -x "$AARDVARK_LINK" ]; then\n'
        '    ln -sf "$AARDVARK_LINK" "$CACHE/conda-cli/bin/aardvark"\n'
        "  fi\n"
        "fi\n"
        'if [ -n "$MM_BIN" ] && [ -f "$REPO/env/study-clair3.yml" ]; then\n'
        '  if [ -d "$CACHE/conda-clair3" ]; then\n'
        '    "$MM_BIN" install -y -p "$CACHE/conda-clair3" -f "$REPO/env/study-clair3.yml"\n'
        "  else\n"
        '    "$MM_BIN" create -y -p "$CACHE/conda-clair3" -f "$REPO/env/study-clair3.yml"\n'
        "  fi\n"
        "fi\n"
        'echo "POST_SYNC_ENV_OK"\n'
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
export PATH="$STUDY_CACHE_DIR/venv/bin:$STUDY_CACHE_DIR/conda-cli/bin:$STUDY_CACHE_DIR/conda-clair3/bin:$STUDY_CACHE_DIR/VarDictJava/build/install/VarDict/bin:$STUDY_CACHE_DIR/VarDictJava/VarDict:/opt/vardictrust/bin:/opt/vardictrust/oci-venv/bin:$PATH"
export RCLONE_CONFIG="{REMOTE_TMPFS_RCLONE_CONF}"
export VARDICTRUST_CLOUD_BURST=1
export SKIP_BLACKOUT=1
export STUDY_OCI_PATH_OVERRIDE=1
export TMPDIR="$STUDY_CACHE_DIR/tmp"
export RTG_TALKBACK=false
PY="$STUDY_CACHE_DIR/venv/bin/python"
[ -x "$PY" ] || PY="$STUDY_CACHE_DIR/conda-cli/bin/python"
STATUS_FILE="$STUDY_CACHE_DIR/logs/phase1_worker_status.json"
REMOTE={shlex.quote(remote)}
PREFIX={shlex.quote(pfx)}

write_status() {{
  local st="$1"
  local detail="$2"
  "$PY" - "$STATUS_FILE" "$st" "$detail" <<'PY'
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
for _bin in vardictrust vardictrust-gate-g rust_ablator; do
  if [ -f "$STUDY_CACHE_DIR/cargo-target/release/$_bin" ]; then
    chmod 0755 "$STUDY_CACHE_DIR/cargo-target/release/$_bin"
    ln -sf "$STUDY_CACHE_DIR/cargo-target/release/$_bin" "/opt/vardictrust/bin/$_bin" 2>/dev/null || true
  fi
done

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
  "$PY" - "$REF_DIR/.ext_d1_fa/GRCh38.d1.vd1.fa.download" "$REF_DIR/.ext_d1_fa" "$REF_DIR/GRCh38.d1.vd1.fa" <<'PY'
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
"$PY" "{PHASE1_REMOTE_REPO_STUDY_DIR}/scripts/plane0_conveyor.py" run-worker \\
  --cache-dir "$STUDY_CACHE_DIR" \\
  --manifest "$STUDY_CACHE_DIR/config/manifest_oci.json" \\
  --min-free-gb 20 \\
  --max-rate-mbps 500 \\
  --threads "$(nproc)" \\
  --pods P0

write_status "RUNNING" "archiving_built_reference_indexes_to_drive"
rclone copy --config "$RCLONE_CONFIG" --transfers 8 --checkers 16 --max-duration 40m --cutoff-mode=soft --drive-chunk-size 64M \\
  --exclude '*.tar.gz' --exclude '*.fa.gz' --exclude '*.zip' \\
  "$REF_DIR" "${{REMOTE}}:${{PREFIX}}/prestage/static/ref"

write_status "COMPLETED" "p0_refs_and_truths_ready"
"""


def render_phase1_worker_script(
    spec: Phase1WorkerSpec,
    remote: str,
    remote_prefix: str,
    engine_tag: str = PHASE1_ENGINE_TAG_DEFAULT,
    *,
    worker_total_hourly_usd: float | None = None,
) -> str:
    pfx = remote_prefix.strip("/")
    pods_csv = " ".join(spec.pods)
    q_tag = shlex.quote(engine_tag)

    docker_pull_block = (
        "write_status RUNNING pulling_unseen_soc_containers\n"
        f"docker pull {shlex.quote(PINNED_OCI_CONTAINER_IMAGES['deepsomatic'])}\n"
        f"docker pull {shlex.quote(PINNED_OCI_CONTAINER_IMAGES['clairs'])}\n"
        if spec.unseen_soc
        else ""
    )

    # Restore Drive/VCN-backed retained items (P1->P2/P3 retained, P8a C03-D1 anchor, SoC/Arm A targets)
    restore_retained_block = ""
    if spec.restore_retained_item_ids:
        ids_json = shlex.quote(json.dumps(list(spec.restore_retained_item_ids)))
        strict_restore_flag = "1" if spec.restore_only else "0"
        restore_retained_block = f"""
write_status "RUNNING" "restoring_retained_items_multi_tier"
"$PY" - "$STUDY_CACHE_DIR/config/manifest_oci.json" "$STUDY_CACHE_DIR" "$REMOTE" "$PREFIX" "$RCLONE_CONFIG" {ids_json} {strict_restore_flag} <<'PY'
import json, sys
from lib.vcn_prestage_peer import restore_retained_items_multi_tier
mf_p, cache_s, rem, pfx, conf, ids_raw, strict_flag = sys.argv[1:8]
target_ids = json.loads(ids_raw)
rep = restore_retained_items_multi_tier(
    target_ids,
    manifest_path=mf_p,
    cache_dir=cache_s,
    rclone_config=conf,
    remote=rem,
    remote_prefix=pfx,
    allow_direct_conveyor_fallback=True,
)
print(json.dumps(rep, sort_keys=True), flush=True)
if strict_flag == "1" and rep.get("still_missing"):
    raise SystemExit(f"restore_only missing retained files: {{rep['still_missing']}}")
PY
"""

    compute_extra_flags: list[str] = []
    if spec.unseen_soc:
        if spec.unseen_soc_mode:
            compute_extra_flags.extend(["--unseen-soc-mode", shlex.quote(spec.unseen_soc_mode)])
        compute_extra_flags.extend(["--unseen-soc-canary-cutoff-usd", f"{UNSEEN_SOC_CANARY_CUTOFF_USD:.2f}"])
        if worker_total_hourly_usd is not None and worker_total_hourly_usd > 0.0:
            compute_extra_flags.extend(["--vm-hourly-usd", f"{float(worker_total_hourly_usd):.6f}"])
    else:
        compute_extra_flags.append("--no-unseen-soc")
    if spec.arms_filter:
        compute_extra_flags.extend(["--arms", shlex.quote(spec.arms_filter)])
    drive_archive_mode = "restore-only" if spec.restore_only else "off"
    compute_extra_str = (" " + " ".join(compute_extra_flags)) if compute_extra_flags else ""

    # w00_p1_ablator: Drive-first restore of P1 + materialize missing tail + Plane 1 P1 + 57-switch rust_ablator LOO
    w00_ablator_block = ""
    if spec.run_rust_ablator_loo:
        p1_ret_json = shlex.quote(json.dumps(list(P1_RETAINED_ITEM_IDS)))
        w00_ablator_block = f"""
if [ ! -f "$STUDY_CACHE_DIR/logs/.p1_drive_restored.flag" ]; then
  write_status "RUNNING" "drive_first_restore_p1_a1_cram_and_local"
  rclone copy --config "$RCLONE_CONFIG" --transfers 8 --checkers 16 --ignore-existing "${{REMOTE}}:${{PREFIX}}/prestage/a1_cram" "$STUDY_CACHE_DIR/prestage/a1_cram" || true
  rclone copy --config "$RCLONE_CONFIG" --transfers 8 --checkers 16 --ignore-existing "${{REMOTE}}:${{PREFIX}}/prestage/a1_local" "$STUDY_CACHE_DIR/prestage/a1_local" || true
  touch "$STUDY_CACHE_DIR/logs/.p1_drive_restored.flag"
fi
write_status "RUNNING" "plane0_p1_missing_tail"
"$PY" "$REPO/scripts/plane0_conveyor.py" run-worker --cache-dir "$STUDY_CACHE_DIR" --manifest "$STUDY_CACHE_DIR/config/manifest_oci.json" --min-free-gb 20 --max-rate-mbps 500 --threads "$(nproc)" --pods P1
start_bg_uploader
write_status "RUNNING" "plane1_p1"
"$PY" -m lib.oci_colocated_orchestrator compute-pod --pod P1 --manifest "$STUDY_CACHE_DIR/config/manifest_oci.json" --cache-dir "$STUDY_CACHE_DIR" --engine-tag {q_tag} --vardictrust-bin "$STUDY_CACHE_DIR/cargo-target/release/vardictrust" --drive-archive off --no-unseen-soc
flush_bg_uploader_once
write_status "RUNNING" "running_57_switch_rust_ablator_loo"
ABL_OUT="$STUDY_CACHE_DIR/runs/{engine_tag}/ablation"
mkdir -p "$ABL_OUT"
ABL_BIN="$STUDY_CACHE_DIR/cargo-target/release/rust_ablator"
if [ -x "$ABL_BIN" ]; then
  "$ABL_BIN" --list > "$ABL_OUT/switch_inventory.json"
  if [ -s "$STUDY_CACHE_DIR/prestage/a1_local/C04-D1_HCC1395.bam" ] && [ -s "$STUDY_CACHE_DIR/prestage/a1_local/C04-D1_HCC1395BL.bam" ]; then
    ABL_BED="$STUDY_CACHE_DIR/prestage/static/truth/SEQC2_v1.2.1_HC.bed"
    [ -s "$ABL_BED" ] || ABL_BED="$STUDY_CACHE_DIR/prestage/static/truth/SEQC2_ILM_hg19.bed"
    if [ -s "$ABL_BED" ]; then
      "$ABL_BIN" --mode switch-loo --reference "$STUDY_CACHE_DIR/prestage/static/ref/GRCh38.d1.vd1.fa" \\
        --bam "$STUDY_CACHE_DIR/prestage/a1_local/C04-D1_HCC1395.bam|$STUDY_CACHE_DIR/prestage/a1_local/C04-D1_HCC1395BL.bam" \\
        --bed "$ABL_BED" --sample "HCC1395|HCC1395BL" --threads "$(nproc)" --out-dir "$ABL_OUT/c04d1_loo" --switches all --direction loo || true
    fi
  fi
fi
write_status "RUNNING" "uploading_p1_retained_items_to_drive"
"$PY" - "$STUDY_CACHE_DIR/config/manifest_oci.json" "$STUDY_CACHE_DIR" "$REMOTE" "$PREFIX" "$RCLONE_CONFIG" {p1_ret_json} <<'PY'
import json, os, shutil, subprocess, sys
from pathlib import Path
mf_p, cache_s, rem, pfx, conf, ids_raw = sys.argv[1:7]
target_ids = set(json.loads(ids_raw))
mf = json.loads(Path(mf_p).read_text(encoding="utf-8"))
prestage = Path(cache_s) / "prestage"
conf_p = Path(conf)
for it in mf.get("items") or []:
    if str(it.get("id") or "") not in target_ids:
        continue
    dest_rel = str(it.get("dest") or "").lstrip("/")
    if not dest_rel:
        continue
    rels = [dest_rel] + ([dest_rel + ".crai"] if dest_rel.endswith(".cram") else [])
    for rel in rels:
        src = prestage / rel
        if src.is_file() and src.stat().st_size > 0:
            tmp_conf = conf_p.parent / f".rclone_p1ret_{{os.getpid()}}_{{Path(rel).name}}.conf"
            shutil.copyfile(conf_p, tmp_conf)
            os.chmod(tmp_conf, 0o600)
            try:
                subprocess.run(
                    [
                        "rclone", "copyto", "--config", str(tmp_conf),
                        "--retries", "1", "--low-level-retries", "2",
                        "--drive-chunk-size", "64M",
                        str(src), f"{{rem}}:{{pfx}}/prestage/{{rel}}",
                    ],
                    check=False,
                )
            finally:
                tmp_conf.unlink(missing_ok=True)
PY
"""

    # w06_p8a: immediately elevate C03-D1 anchor to Drive with 128M chunks + per-invocation 0600 tmpfs copy
    priority_anchor_block = ""
    if spec.priority_anchor_item_ids:
        anchor_json = shlex.quote(json.dumps(list(spec.priority_anchor_item_ids)))
        priority_anchor_block = f"""
if [ ! -f "$STUDY_CACHE_DIR/logs/c03d1_anchor_uploaded.flag" ]; then
  write_status "RUNNING" "uploading_c03d1_priority_anchor_to_drive"
  "$PY" - "$STUDY_CACHE_DIR/config/manifest_oci.json" "$STUDY_CACHE_DIR" "$REMOTE" "$PREFIX" "$RCLONE_CONFIG" {anchor_json} <<'PY'
import json, os, shutil, subprocess, sys
from pathlib import Path
mf_p, cache_s, rem, pfx, conf, ids_raw = sys.argv[1:7]
target_ids = set(json.loads(ids_raw))
mf = json.loads(Path(mf_p).read_text(encoding="utf-8"))
prestage = Path(cache_s) / "prestage"
conf_p = Path(conf)
all_ok = True
for it in mf.get("items") or []:
    if str(it.get("id") or "") not in target_ids:
        continue
    dest_rel = str(it.get("dest") or "").lstrip("/")
    if not dest_rel:
        continue
    rels = [dest_rel] + ([dest_rel + ".crai"] if dest_rel.endswith(".cram") else [])
    for rel in rels:
        src = prestage / rel
        if not (src.is_file() and src.stat().st_size > 0):
            all_ok = False
            continue
        tmp_conf = conf_p.parent / f".rclone_anchor_{{os.getpid()}}_{{Path(rel).name}}.conf"
        shutil.copyfile(conf_p, tmp_conf)
        os.chmod(tmp_conf, 0o600)
        try:
            res = subprocess.run(
                [
                    "rclone", "copyto", "--config", str(tmp_conf),
                    "--retries", "1", "--low-level-retries", "2",
                    "--drive-chunk-size", "128M", "--drive-upload-cutoff", "128M",
                    str(src), f"{{rem}}:{{pfx}}/prestage/{{rel}}",
                ],
                check=False,
            )
            if res.returncode != 0:
                all_ok = False
        finally:
            tmp_conf.unlink(missing_ok=True)
if all_ok:
    (Path(cache_s) / "logs" / "c03d1_anchor_uploaded.flag").touch()
PY
fi
"""

    p1_tail_upload_block = ""
    if spec.pending_p1_only and "P1" in spec.pods and not spec.run_rust_ablator_loo:
        p1_tail_upload_block = """
write_status "RUNNING" "materializing_p1_tail_35_items"
"$PY" "$REPO/scripts/plane0_conveyor.py" run-worker --cache-dir "$STUDY_CACHE_DIR" --manifest "$STUDY_CACHE_DIR/config/manifest_oci.json" --min-free-gb 20 --max-rate-mbps 500 --threads "$(nproc)" --pods P1
write_status "RUNNING" "uploading_p1_tail_to_drive_for_local_p1_plane1"
rclone copy --config "$RCLONE_CONFIG" --max-duration 40m --cutoff-mode=soft --drive-chunk-size 64M "$STUDY_CACHE_DIR/prestage/a1_cram" "${REMOTE}:${PREFIX}/prestage/a1_cram"
touch "$STUDY_CACHE_DIR/logs/p1_tail_uploaded.flag"
write_status "RUNNING" "p1_tail_uploaded"
"""

    # Build pod execution blocks (ZERO mid-chain evict_pod on Wave-1 bulk-CRAM workers!)
    evict_after_pod = bool(spec.wave >= 2 and spec.restore_only)
    if spec.run_rust_ablator_loo:
        pilot_block = ""
        plane0_non_pilot_block = ""
        plane1_non_pilot_block = ""
        non_pilot_csv = ""
    elif spec.restore_only:
        pilot_block = ""
        plane0_non_pilot_block = ""
        non_pilot_pods = list(spec.pods)
        non_pilot_csv = " ".join(non_pilot_pods)
        lines: list[str] = []
        manifest_arg = "$STUDY_CACHE_DIR/config/manifest_oci.json"
        extra_compute_only = ""
        if spec.restore_retained_item_ids:
            scoped_ids_json = shlex.quote(json.dumps(list(spec.restore_retained_item_ids)))
            lines.append(
                f"""write_status "RUNNING" "scoping_worker_manifest"
"$PY" - "$STUDY_CACHE_DIR/config/manifest_oci.json" "$STUDY_CACHE_DIR/config/manifest_worker_scoped.json" {scoped_ids_json} <<'PY'
import json, sys
from pathlib import Path
src_p, dst_p, ids_raw = sys.argv[1:4]
keep_ids = set(json.loads(ids_raw))
mf = json.loads(Path(src_p).read_text(encoding="utf-8"))
mf["items"] = [
    it for it in (mf.get("items") or [])
    if str(it.get("pod_id") or "") == "P0" or str(it.get("id") or "") in keep_ids
]
Path(dst_p).write_text(json.dumps(mf, indent=2) + "\\n", encoding="utf-8")
PY"""
            )
            manifest_arg = "$STUDY_CACHE_DIR/config/manifest_worker_scoped.json"
            extra_compute_only = " --compute-only"
        for p in non_pilot_pods:
            lines.append(f'write_status "RUNNING" "restore_only_plane1_{p}"')
            lines.append(
                f'"$PY" -m lib.oci_colocated_orchestrator compute-pod --pod {p} '
                f'--manifest "{manifest_arg}" --cache-dir "$STUDY_CACHE_DIR" '
                f'--engine-tag {q_tag} --vardictrust-bin "$STUDY_CACHE_DIR/cargo-target/release/vardictrust" '
                f'--drive-archive {drive_archive_mode}{compute_extra_str}{extra_compute_only}'
            )
            lines.append("flush_bg_uploader_once")
            if evict_after_pod:
                lines.append(
                    f'"$PY" -c \'import sys; from lib.cohort_stager import evict_pod; '
                    f'evict_pod(sys.argv[1], manifest_path=sys.argv[2], cache_dir=sys.argv[3])\' '
                    f'{shlex.quote(p)} "$STUDY_CACHE_DIR/config/manifest_oci.json" "$STUDY_CACHE_DIR" || true'
                )
        plane1_non_pilot_block = "\n".join(lines)
    else:
        pilot_pods = [p for p in spec.pods if p in ("P2", "P3")]
        non_pilot_pods = [p for p in spec.pods if p not in ("P1", "P2", "P3")]
        non_pilot_csv = " ".join(non_pilot_pods)
        pilot_lines: list[str] = []
        for p in pilot_pods:
            pilot_lines.append(f'write_status "RUNNING" "plane0_and_plane1_{p}"')
            pilot_lines.append(
                f'"$PY" "$REPO/scripts/plane0_conveyor.py" run-worker --cache-dir "$STUDY_CACHE_DIR" '
                f'--manifest "$STUDY_CACHE_DIR/config/manifest_oci.json" --min-free-gb 20 --max-rate-mbps 500 --threads "$(nproc)" --pods {p}'
            )
            pilot_lines.append("start_bg_uploader")
            pilot_lines.append(f'write_status "RUNNING" "plane1_{p}"')
            pilot_lines.append(
                f'"$PY" -m lib.oci_colocated_orchestrator compute-pod --pod {p} '
                f'--manifest "$STUDY_CACHE_DIR/config/manifest_oci.json" --cache-dir "$STUDY_CACHE_DIR" '
                f'--engine-tag {q_tag} --vardictrust-bin "$STUDY_CACHE_DIR/cargo-target/release/vardictrust" '
                f'--drive-archive {drive_archive_mode}{compute_extra_str}'
            )
            pilot_lines.append("flush_bg_uploader_once")
        pilot_block = "\n".join(pilot_lines)
        if "P3" in pilot_pods:
            pilot_block += '\ntouch "$STUDY_CACHE_DIR/logs/pilot_p2_p3_completed.flag"\nwrite_status "RUNNING" "pilot_p2_p3_completed"\n'

        plane0_non_pilot_block = "\n".join(
            [
                f'write_status "RUNNING" "plane0_{p}"\n'
                f'"$PY" "$REPO/scripts/plane0_conveyor.py" run-worker --cache-dir "$STUDY_CACHE_DIR" '
                f'--manifest "$STUDY_CACHE_DIR/config/manifest_oci.json" --min-free-gb 20 --max-rate-mbps 500 --threads "$(nproc)" --pods {p}'
                for p in non_pilot_pods
            ]
        )
        plane1_non_pilot_block = "\n".join(
            [
                f'write_status "RUNNING" "plane1_{p}"\n'
                f'"$PY" -m lib.oci_colocated_orchestrator compute-pod --pod {p} '
                f'--manifest "$STUDY_CACHE_DIR/config/manifest_oci.json" --cache-dir "$STUDY_CACHE_DIR" '
                f'--engine-tag {q_tag} --vardictrust-bin "$STUDY_CACHE_DIR/cargo-target/release/vardictrust" '
                f'--drive-archive {drive_archive_mode}{compute_extra_str}\n'
                "flush_bg_uploader_once"
                for p in non_pilot_pods
            ]
        )

    # Priority-0 ONLY Drive upload on workers; bulk CRAMs drain asynchronously via 0-VPU re-attach on A1.Flex Head!
    flag_archived_block = (
        'if [ "$ARCHIVE_OK" -eq 1 ]; then\n  touch "$STUDY_CACHE_DIR/logs/worker_drive_archived.flag"\nfi\n'
        if spec.skip_bulk_cram_drain
        else ""
    )

    return f"""#!/usr/bin/env bash
set -euo pipefail
export STUDY_CACHE_DIR="{PHASE1_REMOTE_CACHE_DIR}"
export REPO="{PHASE1_REMOTE_REPO_STUDY_DIR}"
export PYTHONPATH="$REPO"
export PATH="$STUDY_CACHE_DIR/venv/bin:$STUDY_CACHE_DIR/conda-cli/bin:$STUDY_CACHE_DIR/conda-clair3/bin:$STUDY_CACHE_DIR/VarDictJava/build/install/VarDict/bin:$STUDY_CACHE_DIR/VarDictJava/VarDict:/opt/vardictrust/bin:/opt/vardictrust/oci-venv/bin:$PATH"
export RCLONE_CONFIG="{REMOTE_TMPFS_RCLONE_CONF}"
export VARDICTRUST_CLOUD_BURST=1
export SKIP_BLACKOUT=1
export STUDY_OCI_PATH_OVERRIDE=1
export TMPDIR="$STUDY_CACHE_DIR/tmp"
export RTG_TALKBACK=false
PY="$STUDY_CACHE_DIR/venv/bin/python"
[ -x "$PY" ] || PY="$STUDY_CACHE_DIR/conda-cli/bin/python"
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
    "c03d1_anchor_uploaded": (logs / "c03d1_anchor_uploaded.flag").is_file(),
    "drive_archived": (logs / "worker_drive_archived.flag").is_file(),
    "updated_epoch": round(time.time(), 2),
}}
tmp = p + ".tmp"
with open(tmp, "w", encoding="utf-8") as fh:
    json.dump(payload, fh, sort_keys=True)
os.replace(tmp, p)
PY
}}

BG_UPLOAD_PID=""
start_bg_uploader() {{
  if [ -n "${{BG_UPLOAD_PID:-}}" ] && kill -0 "$BG_UPLOAD_PID" 2>/dev/null; then
    return 0
  fi
  mkdir -p "$STUDY_CACHE_DIR/logs"
  "$PY" -m lib.oci_bg_uploader \\
    --cache-dir "$STUDY_CACHE_DIR" \\
    --engine-tag {q_tag} \\
    --remote "$REMOTE" \\
    --prefix "$PREFIX" \\
    --interval-sec 600 \\
    --loop </dev/null >> "$STUDY_CACHE_DIR/logs/bg_drive_upload.log" 2>&1 &
  BG_UPLOAD_PID=$!
}}

flush_bg_uploader_once() {{
  mkdir -p "$STUDY_CACHE_DIR/logs"
  "$PY" -m lib.oci_bg_uploader \\
    --cache-dir "$STUDY_CACHE_DIR" \\
    --engine-tag {q_tag} \\
    --remote "$REMOTE" \\
    --prefix "$PREFIX" \\
    --once >> "$STUDY_CACHE_DIR/logs/bg_drive_upload.log" 2>&1 || true
}}

stop_bg_uploader() {{
  if [ -n "${{BG_UPLOAD_PID:-}}" ]; then
    kill -TERM "$BG_UPLOAD_PID" 2>/dev/null || true
    wait "$BG_UPLOAD_PID" 2>/dev/null || true
    BG_UPLOAD_PID=""
  fi
}}

trap 'rc=$?; stop_bg_uploader; if [ "$rc" -ne 0 ] && [ "$rc" -ne 143 ]; then write_status "FAILED" "exit_code=$rc"; fi' EXIT

write_status "RUNNING" "restoring_bootstrap_and_p0_static"
if [ ! -x "$STUDY_CACHE_DIR/cargo-target/release/vardictrust" ]; then
  rclone copyto --config "$RCLONE_CONFIG" "${{REMOTE}}:${{PREFIX}}/{PHASE1_BOOTSTRAP_ARCHIVE_REL}" "$STUDY_CACHE_DIR/tmp/binaries_and_gate_g.tar.zst"
  zstd -d -f "$STUDY_CACHE_DIR/tmp/binaries_and_gate_g.tar.zst" -o "$STUDY_CACHE_DIR/tmp/binaries_and_gate_g.tar"
  tar -xf "$STUDY_CACHE_DIR/tmp/binaries_and_gate_g.tar" -C "$STUDY_CACHE_DIR"
  rm -f "$STUDY_CACHE_DIR/tmp/binaries_and_gate_g.tar.zst" "$STUDY_CACHE_DIR/tmp/binaries_and_gate_g.tar"
fi
for _bin in vardictrust vardictrust-gate-g rust_ablator; do
  if [ -f "$STUDY_CACHE_DIR/cargo-target/release/$_bin" ]; then
    chmod 0755 "$STUDY_CACHE_DIR/cargo-target/release/$_bin"
    ln -sf "$STUDY_CACHE_DIR/cargo-target/release/$_bin" "/opt/vardictrust/bin/$_bin" 2>/dev/null || true
  fi
done

if [ ! -s "$STUDY_CACHE_DIR/prestage/static/ref/GRCh38.d1.vd1.fa" ] || [ ! -s "$STUDY_CACHE_DIR/prestage/static/ref/hs37d5.fa" ]; then
  rclone copy --config "$RCLONE_CONFIG" --transfers 8 --checkers 16 "${{REMOTE}}:${{PREFIX}}/prestage/static" "$STUDY_CACHE_DIR/prestage/static"
  rclone copy --config "$RCLONE_CONFIG" --transfers 8 --checkers 16 "${{REMOTE}}:${{PREFIX}}/ncbi/public/refseq" "$STUDY_CACHE_DIR/ncbi/public/refseq" 2>/dev/null || true
fi
"$PY" "$REPO/scripts/plane0_conveyor.py" run-worker --cache-dir "$STUDY_CACHE_DIR" --manifest "$STUDY_CACHE_DIR/config/manifest_oci.json" --min-free-gb 20 --max-rate-mbps 500 --threads "$(nproc)" --pods P0

{docker_pull_block}
{restore_retained_block}
{w00_ablator_block}
{p1_tail_upload_block}
{pilot_block}
{plane0_non_pilot_block}
{priority_anchor_block}

if [ -n "{non_pilot_csv}" ]; then
  if [ ! -f "$STUDY_CACHE_DIR/logs/gate_g_locked.json" ]; then
    write_status "WAITING_GATE_G" "awaiting_gate_g_locked_json"
    while [ ! -f "$STUDY_CACHE_DIR/logs/gate_g_locked.json" ]; do
      sleep 30
    done
  fi
  start_bg_uploader
  {plane1_non_pilot_block}
fi

stop_bg_uploader
write_status "RUNNING" "archiving_priority0_runs_and_goldens_to_drive"
ARCHIVE_OK=1
"$PY" -m lib.drive_archive push-run --engine-tag {q_tag} --cache-dir "$STUDY_CACHE_DIR" --remote "$REMOTE" || ARCHIVE_OK=0
"$PY" -c 'import sys; from lib.drive_archive import sync_goldens_to_drive; r=sync_goldens_to_drive(cache_dir=sys.argv[1], remote=sys.argv[2]); raise SystemExit(0 if r.get("ok") else 1)' "$STUDY_CACHE_DIR" "$REMOTE" || ARCHIVE_OK=0
{flag_archived_block}
write_status "COMPLETED" "pods_completed:{pods_csv}"
"""


_render_chain_worker_script = render_phase1_worker_script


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
        "Restart=no\n"
        "OOMPolicy=continue\n\n"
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
        f"rm -f {PHASE1_REMOTE_CACHE_DIR}/logs/phase1_worker_status.json\n"
        "sudo systemctl start vardictrust-phase1-worker.service\n"
        "sleep 2\n"
        "systemctl is-active --quiet vardictrust-phase1-worker.service || "
        f"{{ tail -n 50 {PHASE1_REMOTE_CACHE_DIR}/logs/phase1_worker.log >&2 || true; exit 1; }}\n"
        'echo "WORKER_SERVICE_ACTIVE"\n'
    )
    _run_ssh(vm_ip, ssh_key_path, install_cmd, timeout_sec=120.0, subprocess_runner=subprocess_runner)


def _is_emergency_halt_active(cache_root: Path) -> bool:
    return (cache_root / OCI_EMERGENCY_HALT_FLAG_REL).is_file()


_PLANE1_COMPUTE_DETAIL_PREFIXES: tuple[str, ...] = (
    "plane1_",
    "restore_only_plane1_",
    "running_57_switch_",
    "uploading_p1_retained_items_to_drive",
    "pilot_p2_p3_completed",
    "archiving_",
    "pods_completed:",
)


def _is_plane1_compute_detail(detail: str) -> bool:
    """Return True iff `remote_status.detail` indicates post-Plane-0 compute/completion (strictly never `plane0_*`)."""
    d = str(detail or "").strip()
    if not d or d.lower().startswith("plane0_"):
        return False
    return d.startswith(_PLANE1_COMPUTE_DETAIL_PREFIXES)


def _target_recovery_volume_vpus(rec: Mapping[str, Any]) -> int:
    """Keep surviving Block Volumes at 0 VPU on active preemption recoveries so staging/calling volumes never re-bump to 20 VPU."""
    _ = rec
    return 0


_HARD_SAFETY_TRIGGER_TOKENS: tuple[str, ...] = (
    "rogue",
    "on_demand",
    "on-demand",
    "day27",
    "day_27",
    "day-27",
    "deadline",
    "emergency",
    "teardown",
    "kill",
    "halt",
    "egress",
    "budget_cap",
    "max_budget",
    "240",
)


def _is_core_wave1_recovery_eligible_worker(
    spec: Phase1WorkerSpec | None,
    vol_ocid: str | None,
) -> bool:
    """Return True iff `spec` is an already-started Core Wave-1 worker with a surviving Block Volume."""
    return bool(
        spec is not None
        and spec.wave == 1
        and not spec.unseen_soc
        and not spec.selective_arm_a_dataset
        and bool(str(vol_ocid or "").strip())
    )


def _is_spawn_cutoff_only_trigger_reason(reason: Any) -> bool:
    """Return True iff a spend-guard trigger reason is strictly a $215 spawn-cutoff notice (zero hard safety tokens)."""
    if not isinstance(reason, str):
        return False
    norm = reason.strip().lower()
    if not norm:
        return False
    if any(tok in norm for tok in _HARD_SAFETY_TRIGGER_TOKENS):
        return False
    return norm.startswith("spawn_cutoff") or norm == "spawn_allowed_false"


def _are_trigger_reasons_spawn_cutoff_only(raw_reasons: Any) -> bool:
    """Return True iff `raw_reasons` is empty/None or every entry is strictly spawn-cutoff-only."""
    if raw_reasons is None:
        return True
    if isinstance(raw_reasons, (str, bytes)):
        return False
    if not isinstance(raw_reasons, Sequence):
        return False
    return all(_is_spawn_cutoff_only_trigger_reason(r) for r in raw_reasons)


def _extract_rogue_on_demand_ocids(guard_summary: Mapping[str, Any] | None) -> list[str]:
    """Extract any terminated/detected rogue On-Demand instance OCIDs from a spend-guard report or summary."""
    if not isinstance(guard_summary, Mapping):
        return []
    found: list[str] = []
    for key in ("terminated_rogue_on_demand_ocids", "rogue_on_demand_ocids"):
        raw = guard_summary.get(key)
        if isinstance(raw, Sequence) and not isinstance(raw, (str, bytes)):
            for item in raw:
                s = str(item or "").strip()
                if s and s not in found:
                    found.append(s)
    accrual = guard_summary.get("accrual")
    if isinstance(accrual, Mapping):
        raw_acc = accrual.get("rogue_on_demand_ocids")
        if isinstance(raw_acc, Sequence) and not isinstance(raw_acc, (str, bytes)):
            for item in raw_acc:
                s = str(item or "").strip()
                if s and s not in found:
                    found.append(s)
    if guard_summary.get("rogue_on_demand") and "rogue_on_demand" not in found:
        found.append("rogue_on_demand")
    return found


def _can_worker_launch_under_spend_ledger(
    spend_ledger: OciSpendLedger,
    est_usd: float,
    *,
    allow_core_recovery_cutoff: bool = False,
    allow_wgs_only_recovery_cutoff: bool = False,
) -> bool:
    """
    Enforce `OciSpendLedger` budget gate:
    - Default (`allow_core_recovery_cutoff=False`): delegates strictly to `spend_ledger.can_spawn(est_usd)` (`< $215`).
    - Core Wave-1 preemption recovery (`allow_core_recovery_cutoff=True`): permits recovery in `[$215, $255)`
      (or `[$215, $282)` when `allow_wgs_only_recovery_cutoff=True` for `WGS_ONLY_RECOVERY_WORKERS`)
      while strictly enforcing `spent < recovery_cutoff`, `spent + est_usd <= max_budget_usd` (`$287`),
      and `egress < max_monthly_egress_bytes`.
    """
    if not allow_core_recovery_cutoff:
        return bool(spend_ledger.can_spawn(est_usd))
    summary = spend_ledger.summary()
    spent = float(summary.get("effective_spent_usd", 0.0))
    egress = int(summary.get("cumulative_egress_bytes", 0))
    max_egress = int(summary.get("max_monthly_egress_bytes", 0))
    max_budget = float(summary.get("max_budget_usd", MAX_OCI_BUDGET_USD))
    if egress >= max_egress if max_egress > 0 else egress > 0:
        return False
    raw_cutoff = (
        max(CORE_RECOVERY_SPEND_CUTOFF_USD, WGS_ONLY_RECOVERY_SPEND_CUTOFF_USD)
        if allow_wgs_only_recovery_cutoff
        else CORE_RECOVERY_SPEND_CUTOFF_USD
    )
    recovery_cutoff = min(raw_cutoff, max_budget)
    if spent >= recovery_cutoff:
        return False
    return (spent + max(0.0, float(est_usd))) <= max_budget


def _reconcile_worker_spend(
    spend_ledger: OciSpendLedger,
    rec: Mapping[str, Any],
    *,
    now_epoch: float | None = None,
    note: str = "",
) -> None:
    if not hasattr(spend_ledger, "reconcile_terminated_resource"):
        return
    rid = str(rec.get("instance_ocid") or "").strip()
    if not rid:
        return
    now = time.time() if now_epoch is None else float(now_epoch)
    try:
        launched = float(rec.get("launched_epoch") or now)
    except (TypeError, ValueError):
        launched = now
    elapsed_hrs = max(0.0, (now - launched) / 3600.0)
    try:
        hourly = max(0.0, float(rec.get("hourly_usd") or 0.0))
    except (TypeError, ValueError):
        hourly = 0.0
    vol_gb = float(rec.get("volume_gbs") or 0.0)
    vol_vpus = int(rec.get("volume_vpus_per_gb", 20))
    vol_cost = compute_block_volume_cost_usd(vol_gb, vol_vpus, elapsed_hrs) if vol_gb > 0.0 else 0.0
    actual_usd = round((hourly * elapsed_hrs) + vol_cost, 6)
    try:
        spend_ledger.reconcile_terminated_resource(
            rid,
            actual_accrued_usd=actual_usd,
            terminated_epoch=now,
            note=note,
        )
    except (OSError, ValueError):
        pass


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
    existing_volume_vpus: int = 20,
    existing_instance_ocid: str | None = None,
    allow_core_recovery_cutoff: bool = False,
    phase1_state: Mapping[str, Any] | None = None,
    preferred_ad_override: str | None = None,
    prefer_same_ad: bool | None = None,
    max_ocpu_cap: int | None = None,
    max_mem_cap_gbs: int | None = None,
    preemptible_only: bool = PREEMPTIBLE_ONLY_DEFAULT,
    repo_root: Path | str | None = None,
    subprocess_runner: Callable[..., subprocess.CompletedProcess[str]] = subprocess.run,
    push_oauth_fn: Callable[..., dict[str, Any]] = push_rclone_conf_and_ledgers_to_vm_tmpfs,
    on_bootstrapping_fn: Callable[[dict[str, Any]], None] | None = None,
    sleep_fn: Callable[[float], None] = time.sleep,
    monotonic_fn: Callable[[], float] = time.monotonic,
) -> dict[str, Any]:
    """
    Launch a strictly Preemptible (`preemptible_only=True`) Phase-1/2 worker VM FIRST across Phoenix
    ADs, shapes, and the decoupled PAYG Spot sizing ladder, THEN create (or re-attach during preemption
    recovery) its `20-VPU` Block Volume in `chosen_ad`, mount `$DEV` directly onto `$CACHE` (single
    vfsmount, 0 EXDEV), sync study + `REPO_ROOT/harness/`, run post-sync env bootstrap, push `0400`
    OAuth, and start detached worker execution.
    """
    if not preemptible_only:
        raise RuntimeError("Phase-1 major compute strictly enforces preemptible_only=True (Spot/Preemptible)")

    assert_only_head_is_on_demand(oci_runner, infra.compartment_ocid)
    cache_root = validate_media_backups_path(cache_dir, label="phase1_cache_dir")
    if _is_emergency_halt_active(cache_root):
        raise RuntimeError(
            f"Emergency halt flag active ({cache_root / OCI_EMERGENCY_HALT_FLAG_REL}); "
            f"refusing to launch {spec.worker_id}"
        )
    eff_core_recovery_cutoff = bool(
        allow_core_recovery_cutoff
        and _is_core_wave1_recovery_eligible_worker(spec, existing_volume_ocid)
    )
    eff_wgs_only_recovery_cutoff = bool(
        eff_core_recovery_cutoff and spec.worker_id in WGS_ONLY_RECOVERY_WORKERS
    )
    budget_state: Mapping[str, Any] = (
        phase1_state
        if isinstance(phase1_state, Mapping)
        else load_phase1_state(cache_root / "logs" / "oci_phase1_state.json")
    )
    ledger_summary_init = spend_ledger.summary()
    max_budget_usd_gate = float(
        ledger_summary_init.get("max_budget_usd", getattr(spend_ledger, "max_budget_usd", MAX_OCI_BUDGET_USD))
    )
    spawn_cutoff_usd_gate = float(
        ledger_summary_init.get("spawn_cutoff_usd", getattr(spend_ledger, "spawn_cutoff_usd", SPAWN_CUTOFF_OCI_USD))
    )
    budget_now = time.time()
    base_guarded_spend = _current_guarded_spend_usd(budget_state, spend_ledger, now_epoch=budget_now)

    def _is_candidate_hourly_within_budget(cand_hourly: float) -> bool:
        est_cand_usd = round(cand_hourly * spec.estimated_hours, 4)
        if not _can_worker_launch_under_spend_ledger(
            spend_ledger,
            est_cand_usd,
            allow_core_recovery_cutoff=eff_core_recovery_cutoff,
            allow_wgs_only_recovery_cutoff=eff_wgs_only_recovery_cutoff,
        ):
            return False
        if eff_core_recovery_cutoff:
            raw_cutoff_usd = (
                max(CORE_RECOVERY_SPEND_CUTOFF_USD, WGS_ONLY_RECOVERY_SPEND_CUTOFF_USD)
                if eff_wgs_only_recovery_cutoff
                else CORE_RECOVERY_SPEND_CUTOFF_USD
            )
            if base_guarded_spend >= min(raw_cutoff_usd, max_budget_usd_gate):
                return False
        elif base_guarded_spend >= min(spawn_cutoff_usd_gate, max_budget_usd_gate):
            return False
        if cand_hourly > 0.0:
            prospective_guarded = _prospective_guarded_spend_usd(
                budget_state,
                spend_ledger,
                now_epoch=budget_now,
                extra_hourly_usd=cand_hourly,
            )
            if prospective_guarded >= max_budget_usd_gate:
                return False
        return True

    existing_instance_id = str(existing_instance_ocid or "").strip()
    adopted_existing_vm = False
    worker_ocid = ""
    chosen_shape = ""
    chosen_ad = ""
    chosen_ocpus = 0
    chosen_mem = 0
    probe_errors: list[str] = []
    limit_rejected_shapes: list[tuple[str, int, int]] = []
    saw_limit_exceeded = False
    vol_ocid = existing_volume_ocid or ""
    created_new_vol = False
    upgraded_existing_vol = False
    att_ocid = ""
    setup_ok = False
    est_hourly = 0.0
    launched_epoch = round(time.time(), 2)

    prev_sigterm_handler: Any = None
    installed_sigterm = False
    if threading.current_thread() is threading.main_thread():
        def _sigterm_to_interrupt(_signum: int, _frame: Any) -> None:
            raise KeyboardInterrupt("SIGTERM received during Phase-1 worker bootstrap")

        prev_sigterm_handler = signal.getsignal(signal.SIGTERM)
        signal.signal(signal.SIGTERM, _sigterm_to_interrupt)
        installed_sigterm = True

    def _emit_bootstrapping() -> None:
        if on_bootstrapping_fn is None:
            return
        on_bootstrapping_fn(
            {
                "worker_id": spec.worker_id,
                "wave": spec.wave,
                "pods": list(spec.pods),
                "state": "BOOTSTRAPPING",
                "instance_ocid": worker_ocid,
                "volume_ocid": vol_ocid,
                "attachment_ocid": att_ocid,
                "availability_domain": chosen_ad,
                "shape": chosen_shape,
                "ocpus": chosen_ocpus,
                "memory_gbs": chosen_mem,
                "preemptible": True,
                "hourly_usd": round(est_hourly, 6),
                "volume_gbs": spec.volume_gbs,
                "launched_epoch": launched_epoch,
                "reused_existing_volume": bool(existing_volume_ocid),
            }
        )

    try:
        if existing_instance_id:
            inst_data = _extract_data_dict(
                oci_runner.run_json(["compute", "instance", "get", "--instance-id", existing_instance_id])
            )
            inst_lc = str(inst_data.get("lifecycle-state") or "").strip().upper()
            if inst_lc != "RUNNING":
                raise RuntimeError(
                    f"Cannot adopt {existing_instance_id} for {spec.worker_id}: lifecycle-state={inst_lc!r} != 'RUNNING'"
                )
            if inst_data.get("preemptible-instance-config") is None:
                raise RuntimeError(
                    f"Refusing non-preemptible adoption of {existing_instance_id} for {spec.worker_id}"
                )
            chosen_ad = str(inst_data.get("availability-domain") or "").strip()
            if existing_volume_ad and chosen_ad != existing_volume_ad:
                raise RuntimeError(
                    f"Cannot adopt {existing_instance_id} for {spec.worker_id}: ad={chosen_ad!r} != volume ad={existing_volume_ad!r}"
                )
            chosen_shape = str(inst_data.get("shape") or "").strip()
            sc = inst_data.get("shape-config") or {}
            chosen_ocpus = int(float(sc.get("ocpus") or 0))
            chosen_mem = int(float(sc.get("memory-in-gbs") or 0))
            if not chosen_shape or not chosen_ad or chosen_ocpus <= 0 or chosen_mem <= 0:
                raise RuntimeError(
                    f"Incomplete metadata on adopted instance {existing_instance_id}: "
                    f"shape={chosen_shape!r} ad={chosen_ad!r} ocpus={chosen_ocpus} mem={chosen_mem}"
                )
            est_hourly = compute_vm_hourly_usd(
                chosen_shape,
                chosen_ocpus,
                chosen_mem,
                preemptible=True,
                boot_volume_gb=PHASE1_WORKER_BOOT_GB,
            )
            est_usd = round(est_hourly * spec.estimated_hours, 4)
            if not _is_candidate_hourly_within_budget(est_hourly):
                raise RuntimeError(
                    f"OCI spend watchdog blocked Phase-1 worker {spec.worker_id} (est=${est_usd:.2f}, "
                    f"guarded=${base_guarded_spend:.2f}, summary={spend_ledger.summary()})"
                )
            worker_ocid = existing_instance_id
            adopted_existing_vm = True
        else:
            allowed_ads = (existing_volume_ad,) if existing_volume_ad else infra.availability_domains
            eff_preferred_ad = existing_volume_ad or preferred_ad_override or spec.preferred_ad
            eff_prefer_same_ad = (
                (spec.wave >= 1 and not spec.restore_only) if prefer_same_ad is None else bool(prefer_same_ad)
            )
            active_usage = collect_active_ocpus_by_ad_shape(oci_runner, infra.compartment_ocid)
            candidates = build_preemptible_worker_candidates(
                eff_preferred_ad,
                active_ocpus_by_ad_shape=active_usage,
                allowed_ads=allowed_ads,
                target_ocpus=spec.target_ocpus,
                min_ram_gbs=spec.preferred_ram_gbs,
                hard_min_ram_gbs=spec.min_ram_gbs,
                max_ocpu_cap=max_ocpu_cap,
                max_mem_cap_gbs=max_mem_cap_gbs,
                prefer_same_ad=eff_prefer_same_ad,
                preemptible_only=True,
            )
            if not candidates:
                raise RuntimeError(
                    f"No Preemptible x86_64 candidate shapes have >=2 free OCPUs across {allowed_ads} "
                    f"(active_usage={active_usage}, max_ocpu_cap={max_ocpu_cap})"
                )

            # Budget gate before provisioning anything (steps down candidate rungs whose 16h lag
            # projection would breach max_budget_usd, and rejects cleanly if no rung fits).
            first_cand_hourly = compute_vm_hourly_usd(
                candidates[0][0],
                candidates[0][2],
                candidates[0][3],
                preemptible=True,
                boot_volume_gb=PHASE1_WORKER_BOOT_GB,
            )
            candidates = [
                cand
                for cand in candidates
                if _is_candidate_hourly_within_budget(
                    compute_vm_hourly_usd(
                        cand[0],
                        cand[2],
                        cand[3],
                        preemptible=True,
                        boot_volume_gb=PHASE1_WORKER_BOOT_GB,
                    )
                )
            ]
            if not candidates:
                est_usd = round(first_cand_hourly * spec.estimated_hours, 4)
                raise RuntimeError(
                    f"OCI spend watchdog blocked Phase-1 worker {spec.worker_id} (est=${est_usd:.2f}, "
                    f"guarded=${base_guarded_spend:.2f}, summary={spend_ledger.summary()})"
                )
            est_hourly = compute_vm_hourly_usd(
                candidates[0][0],
                candidates[0][2],
                candidates[0][3],
                preemptible=True,
                boot_volume_gb=PHASE1_WORKER_BOOT_GB,
            )

            worker_ci = render_worker_cloud_init(
                "compute_x86",
                runtime_max_sec=spec.runtime_max_sec,
                include_unseen_soc_containers=False,
            )

            for idx, (cand_shape, cand_ad, cand_ocpus, cand_mem, cand_preempt) in enumerate(candidates):
                if cand_preempt is not True:
                    raise RuntimeError("Refusing non-preemptible launch for major compute worker")
                if _is_emergency_halt_active(cache_root):
                    raise RuntimeError(f"Emergency halt flag detected during capacity probing for {spec.worker_id}")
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

        est_hourly = compute_vm_hourly_usd(
            chosen_shape,
            chosen_ocpus,
            chosen_mem,
            preemptible=True,
            boot_volume_gb=PHASE1_WORKER_BOOT_GB,
        )
        launched_epoch = round(time.time(), 2)
        _emit_bootstrapping()

        if _is_emergency_halt_active(cache_root):
            raise RuntimeError(f"Emergency halt flag detected before volume provisioning for {spec.worker_id}")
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
            if int(existing_volume_vpus) > 0:
                scale_block_volume_vpu(oci_runner, vol_ocid, int(existing_volume_vpus))
                upgraded_existing_vol = True
            _wait_for_volume_available(oci_runner, vol_ocid, sleep_fn=sleep_fn, monotonic_fn=monotonic_fn)

        att_ocid, dev_hint = _attach_paravirtualized_volume(
            oci_runner, worker_ocid, vol_ocid, is_read_only=False, sleep_fn=sleep_fn
        )
        _emit_bootstrapping()
        pub_ip, priv_ip = _resolve_instance_ips(oci_runner, infra.compartment_ocid, worker_ocid, infra.vcn_cidr)
        _wait_for_ssh_and_cloud_init(
            pub_ip,
            infra.ssh_private_key_path,
            subprocess_runner=subprocess_runner,
            sleep_fn=sleep_fn,
            monotonic_fn=monotonic_fn,
        )

        # Single-vfsmount Block Volume mount directly onto $STUDY_CACHE_DIR (0 EXDEV)
        _run_ssh(
            pub_ip,
            infra.ssh_private_key_path,
            _build_bind_mount_volume_script(spec.worker_id, dev_hint, format_ext4=created_new_vol),
            timeout_sec=300.0,
            subprocess_runner=subprocess_runner,
        )

        # Stream study Python code + REPO_ROOT/harness/ + OCI-remapped manifest
        eff_repo_root = Path(repo_root) if repo_root else REPO_ROOT
        study_src = (eff_repo_root / "benchmarks" / "clinical-v2-study") if repo_root else _STUDY_DIR
        study_b64 = _tar_gz_b64_entries(study_src, _STUDY_SYNC_ENTRIES)
        _stream_tar_gz_b64_to_vm(
            pub_ip,
            infra.ssh_private_key_path,
            study_b64,
            PHASE1_REMOTE_REPO_STUDY_DIR,
            subprocess_runner=subprocess_runner,
        )
        harness_entries = [e for e in _REPO_HARNESS_SYNC_ENTRIES if (eff_repo_root / e).exists()]
        if harness_entries:
            harness_b64 = _tar_gz_b64_entries(eff_repo_root, harness_entries)
            _stream_tar_gz_b64_to_vm(
                pub_ip,
                infra.ssh_private_key_path,
                harness_b64,
                f"{PHASE1_REMOTE_CACHE_DIR}/repo",
                subprocess_runner=subprocess_runner,
            )

        # Post-sync uv + micromamba conda-cli (filtering aardvark) + conda-clair3 bootstrap
        _run_ssh(
            pub_ip,
            infra.ssh_private_key_path,
            _build_post_sync_env_bootstrap_script(),
            timeout_sec=900.0,
            subprocess_runner=subprocess_runner,
        )

        remapped_mf = build_oci_remapped_manifest(
            manifest_path,
            PHASE1_REMOTE_CACHE_DIR,
            pending_p1_only=spec.pending_p1_only,
            local_cache_dir_for_p1=cache_root if spec.pending_p1_only else None,
            skip_extracted_raw_ref_archives=(spec.wave >= 1),
        )
        _run_ssh(
            pub_ip,
            infra.ssh_private_key_path,
            f"mkdir -p {PHASE1_REMOTE_CACHE_DIR}/config && cat > {PHASE1_REMOTE_CACHE_DIR}/config/manifest_oci.json",
            input_text=json.dumps(remapped_mf, indent=2) + "\n",
            timeout_sec=120.0,
            subprocess_runner=subprocess_runner,
        )

        # Seed pre-locked gate_g_locked.json immediately if available locally
        local_gate_lock = cache_root / "logs" / "gate_g_locked.json"
        if local_gate_lock.is_file():
            _run_ssh(
                pub_ip,
                infra.ssh_private_key_path,
                f"mkdir -p {PHASE1_REMOTE_CACHE_DIR}/logs && cat > {PHASE1_REMOTE_CACHE_DIR}/logs/gate_g_locked.json",
                input_text=local_gate_lock.read_text(encoding="utf-8"),
                timeout_sec=60.0,
                subprocess_runner=subprocess_runner,
            )

        # Seed live cumulative OCI spend ledger so remote chr22 unseen-SoC canary accounts for spend to date
        raw_ledger_p = getattr(spend_ledger, "ledger_path", None)
        local_spend_ledger = Path(raw_ledger_p) if raw_ledger_p else (cache_root / "logs" / "oci_spend_ledger.jsonl")
        if not local_spend_ledger.is_file():
            local_spend_ledger = cache_root / "logs" / "oci_spend_ledger.jsonl"
        if local_spend_ledger.is_file():
            _run_ssh(
                pub_ip,
                infra.ssh_private_key_path,
                (
                    f"mkdir -p {PHASE1_REMOTE_CACHE_DIR}/logs && umask 0077 && "
                    f"cat > {PHASE1_REMOTE_CACHE_DIR}/logs/.oci_spend_ledger.jsonl.tmp && "
                    f"mv -f {PHASE1_REMOTE_CACHE_DIR}/logs/.oci_spend_ledger.jsonl.tmp "
                    f"{PHASE1_REMOTE_CACHE_DIR}/logs/oci_spend_ledger.jsonl"
                ),
                input_text=local_spend_ledger.read_text(encoding="utf-8"),
                timeout_sec=60.0,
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

        if subprocess_runner is subprocess.run and not oci_runner.dry_run:
            cur_st = load_phase1_state(cache_root / "logs" / "oci_phase1_state.json")
            head_priv = str((cur_st.get("head") or {}).get("private_ip") or "").strip()
            peer_privs: list[str] = [priv_ip] if priv_ip else []
            for _wrec in (cur_st.get("workers") or {}).values():
                if isinstance(_wrec, Mapping) and str(_wrec.get("state") or "").upper() in (
                    "BOOTSTRAPPING",
                    "RUNNING",
                    "WAITING_GATE_G",
                ):
                    _pip = str(_wrec.get("private_ip") or "").strip()
                    if _pip and _pip not in peer_privs:
                        peer_privs.append(_pip)
            sync_vcn_ro_credentials_to_vm(
                pub_ip,
                infra.ssh_private_key_path,
                cache_root,
                peer_privs,
                head_private_ip=head_priv,
            )

        hourly_usd = compute_vm_hourly_usd(
            chosen_shape,
            chosen_ocpus,
            chosen_mem,
            preemptible=True,
            boot_volume_gb=PHASE1_WORKER_BOOT_GB,
        )
        eff_vol_vpus = 20 if created_new_vol else max(0, int(existing_volume_vpus))
        vol_hourly_usd = compute_block_volume_cost_usd(spec.volume_gbs, eff_vol_vpus, 1.0) if spec.volume_gbs > 0 else 0.0

        # Render & start detached worker service
        script_txt = (
            _render_p0_bootstrap_worker_script(remote, remote_prefix)
            if spec.wave == 0
            else _render_chain_worker_script(
                spec,
                remote,
                remote_prefix,
                engine_tag=engine_tag,
                worker_total_hourly_usd=round(hourly_usd + vol_hourly_usd, 6),
            )
        )
        _install_and_start_worker_service(
            pub_ip,
            infra.ssh_private_key_path,
            script_txt,
            subprocess_runner=subprocess_runner,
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
            "volume_vpus_per_gb": eff_vol_vpus,
            "public_ip": pub_ip,
            "private_ip": priv_ip,
            "state": "RUNNING",
            "launched_epoch": launched_epoch,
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
            if worker_ocid and not adopted_existing_vm:
                try:
                    _terminate_instance_and_wait(oci_runner, worker_ocid, sleep_fn=sleep_fn, monotonic_fn=monotonic_fn)
                except Exception:  # noqa: BLE001
                    pass
                _reconcile_worker_spend(
                    spend_ledger,
                    {
                        "instance_ocid": worker_ocid,
                        "launched_epoch": launched_epoch,
                        "hourly_usd": est_hourly,
                        "volume_gbs": spec.volume_gbs if created_new_vol else 0,
                    },
                    note=f"setup_failed:{spec.worker_id}",
                )
            if created_new_vol and vol_ocid:
                try:
                    oci_runner.run_json(["bv", "volume", "delete", "--volume-id", vol_ocid, "--force"])
                except Exception:  # noqa: BLE001
                    pass
            elif upgraded_existing_vol and vol_ocid:
                try:
                    scale_block_volume_vpu(oci_runner, vol_ocid, 0)
                except Exception:  # noqa: BLE001
                    pass
        if installed_sigterm and prev_sigterm_handler is not None:
            signal.signal(signal.SIGTERM, prev_sigterm_handler)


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
        _record_post_guard_worker_launch(state, "p0_bootstrap", p0_rec)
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
    try:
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
    except (subprocess.TimeoutExpired, OSError):
        return None
    if int(getattr(res, "returncode", 1)) != 0:
        return None
    txt = (res.stdout or "").strip()
    if not txt:
        return None
    try:
        parsed = json.loads(txt)
        return parsed if isinstance(parsed, dict) else None
    except ValueError:
        return None


def _checkpoint_ledger_key(rec: Mapping[str, Any]) -> tuple[str, str, str]:
    primary = str(
        rec.get("key")
        or rec.get("id")
        or rec.get("item_id")
        or rec.get("task_id")
        or rec.get("pod_id")
        or ""
    )
    phase = str(rec.get("phase") or rec.get("pod_id") or "")
    status = str(rec.get("status") or "")
    return (primary, phase, status)


def union_merge_checkpoint_ledgers(
    master_ledger_path: Path | str,
    worker_ledger_paths: Sequence[Path | str],
) -> int:
    """
    Atomically union-merge one or more per-worker `checkpoint_ledger.jsonl` files into
    `master_ledger_path` under an exclusive `fcntl.flock`, deduplicating on
    `(key/id/item_id/task_id/pod_id, phase/pod_id, status)` and replacing via `os.fsync` + `os.replace`.
    """
    master_p = validate_media_backups_path(master_ledger_path, label="master_checkpoint_ledger_path")
    master_p.parent.mkdir(parents=True, exist_ok=True)
    lock_p = master_p.with_suffix(master_p.suffix + ".lock")
    fd = os.open(str(lock_p), os.O_CREAT | os.O_RDWR, 0o600)
    try:
        fcntl.flock(fd, fcntl.LOCK_EX)
        merged: dict[tuple[str, str, str], dict[str, Any]] = {}
        fallback_rows: dict[str, dict[str, Any]] = {}
        sources: list[Path] = []
        if master_p.is_file():
            sources.append(master_p)
        for wp in worker_ledger_paths:
            p = Path(wp)
            if p.is_file():
                sources.append(p)
        for src in sources:
            try:
                text = src.read_text(encoding="utf-8")
            except OSError:
                continue
            for raw_ln in text.splitlines():
                s = raw_ln.strip()
                if not s:
                    continue
                try:
                    rec = json.loads(s)
                except ValueError:
                    continue
                if not isinstance(rec, dict):
                    continue
                k = _checkpoint_ledger_key(rec)
                if any(k):
                    merged[k] = rec
                else:
                    fallback_rows[json.dumps(rec, sort_keys=True)] = rec

        all_rows = [*merged.values(), *fallback_rows.values()]
        tmp_p = master_p.with_name(f".{master_p.name}.tmp.{os.getpid()}.{secrets.token_hex(4)}")
        with open(tmp_p, "w", encoding="utf-8") as fh:
            for row in all_rows:
                fh.write(json.dumps(row, sort_keys=True) + "\n")
            fh.flush()
            os.fsync(fh.fileno())
        os.replace(tmp_p, master_p)
        return len(all_rows)
    finally:
        try:
            fcntl.flock(fd, fcntl.LOCK_UN)
        finally:
            os.close(fd)


HARVEST_RUNS_RSYNC_EXCLUDES: tuple[str, ...] = (
    "checkpoint_ledger.jsonl",
    "engine_capabilities.json",
    ".eval_prep/",
)


def _sync_remote_dir_to_local(
    vm_ip: str,
    ssh_key_path: Path,
    remote_dir: str,
    local_dir: Path,
    *,
    excludes: Sequence[str] = (),
    timeout_sec: float = 7200.0,
    subprocess_runner: Callable[..., subprocess.CompletedProcess[str]] = subprocess.run,
) -> None:
    local_dir.mkdir(parents=True, exist_ok=True)
    ssh_opt = (
        f"ssh -i {shlex.quote(str(ssh_key_path))} -o BatchMode=yes -o StrictHostKeyChecking=accept-new "
        "-o UserKnownHostsFile=/dev/null -o ConnectTimeout=20 "
        "-o ServerAliveInterval=30 -o ServerAliveCountMax=6 -c aes128-gcm@openssh.com"
    )
    cmd: list[str] = ["rsync", "-a", "--partial", "--timeout=180"]
    for ex in excludes:
        cmd.extend(["--exclude", str(ex)])
    cmd.extend(["-e", ssh_opt, f"ubuntu@{vm_ip}:{remote_dir.rstrip('/')}/", f"{local_dir}/"])
    try:
        res = subprocess_runner(
            cmd,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            timeout=timeout_sec,
            check=False,
        )
    except (subprocess.TimeoutExpired, OSError) as exc:
        err = redact_secret_text(str(exc))[-300:]
        raise RuntimeError(f"rsync failed syncing {remote_dir} from {vm_ip}: {err}") from exc
    if res.returncode != 0:
        err = redact_secret_text((res.stderr or res.stdout or "").strip()[-300:])
        raise RuntimeError(f"rsync failed (rc={res.returncode}) syncing {remote_dir} from {vm_ip}: {err}")


def _pull_and_merge_worker_checkpoint_ledger(
    vm_ip: str,
    ssh_key_path: Path,
    worker_id: str,
    cache_root: Path,
    engine_tag: str,
    *,
    merge_to_master: bool = True,
    strict_ssh: bool = False,
    subprocess_runner: Callable[..., subprocess.CompletedProcess[str]] = subprocess.run,
) -> int:
    try:
        res = subprocess_runner(
            [
                *_ssh_base_cmd(vm_ip, ssh_key_path),
                f"cat {PHASE1_REMOTE_CACHE_DIR}/runs/{shlex.quote(engine_tag)}/checkpoint_ledger.jsonl 2>/dev/null || true",
            ],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            timeout=60.0,
            check=False,
        )
    except (subprocess.TimeoutExpired, OSError) as exc:
        if strict_ssh:
            err = redact_secret_text(str(exc))[-300:]
            raise RuntimeError(
                f"SSH pull of checkpoint_ledger.jsonl from {worker_id} ({vm_ip}) failed: {err}"
            ) from exc
        return 0
    rc = int(getattr(res, "returncode", 1))
    if rc != 0:
        if strict_ssh:
            err = redact_secret_text((getattr(res, "stderr", "") or getattr(res, "stdout", "") or "").strip()[-300:])
            raise RuntimeError(
                f"SSH pull of checkpoint_ledger.jsonl from {worker_id} ({vm_ip}) exited rc={rc}: {err}"
            )
        return 0
    txt = (res.stdout or "").strip()
    if not txt:
        return 0
    w_dir = cache_root / "logs" / "worker_ledgers"
    w_dir.mkdir(parents=True, exist_ok=True)
    w_ledger = w_dir / f"{worker_id}.checkpoint_ledger.jsonl"
    w_ledger.write_text(txt + "\n", encoding="utf-8")
    if not merge_to_master:
        return len([ln for ln in txt.splitlines() if ln.strip()])
    master_ledger = cache_root / "runs" / engine_tag / "checkpoint_ledger.jsonl"
    return union_merge_checkpoint_ledgers(master_ledger, [w_ledger])


def _upload_ledger_dedup_key(rec: Mapping[str, Any]) -> tuple[str, float, str, str, int] | None:
    ts_raw = rec.get("timestamp", 0.0)
    b_raw = rec.get("bytes_uploaded", 0)
    if isinstance(ts_raw, bool) or isinstance(b_raw, bool):
        return None
    try:
        ts = float(ts_raw)
        b = int(b_raw)
    except (TypeError, ValueError):
        return None
    if math.isnan(ts) or math.isinf(ts) or ts <= 0.0 or b <= 0:
        return None
    return (
        str(rec.get("worker_id") or ""),
        round(ts, 3),
        str(rec.get("item_id") or ""),
        str(rec.get("remote_path") or ""),
        b,
    )


def union_merge_upload_ledgers(
    target_ledger_path: Path | str,
    records: Sequence[Mapping[str, Any]],
) -> int:
    """
    Atomically append unseen upload ledger rows into `target_ledger_path` under `fcntl.flock`,
    deduplicating on `(worker_id, round(timestamp, 3), item_id, remote_path, bytes_uploaded)`,
    and return newly appended `bytes_uploaded`.
    """
    target_p = validate_media_backups_path(target_ledger_path, label="upload_ledger_path")
    target_p.parent.mkdir(parents=True, exist_ok=True)
    lock_p = target_p.with_suffix(target_p.suffix + ".lock")
    fd = os.open(str(lock_p), os.O_CREAT | os.O_RDWR, 0o600)
    try:
        fcntl.flock(fd, fcntl.LOCK_EX)
        seen: set[tuple[str, float, str, str, int]] = set()
        if target_p.is_file():
            try:
                existing_txt = target_p.read_text(encoding="utf-8")
            except OSError:
                existing_txt = ""
            for raw_ln in existing_txt.splitlines():
                s = raw_ln.strip()
                if not s:
                    continue
                try:
                    existing_rec = json.loads(s)
                except ValueError:
                    continue
                if isinstance(existing_rec, Mapping):
                    k = _upload_ledger_dedup_key(existing_rec)
                    if k is not None:
                        seen.add(k)

        to_append: list[dict[str, Any]] = []
        added_bytes = 0
        for rec in records:
            if not isinstance(rec, Mapping):
                continue
            k = _upload_ledger_dedup_key(rec)
            if k is None or k in seen:
                continue
            seen.add(k)
            to_append.append(dict(rec))
            added_bytes += k[4]

        if to_append:
            with open(target_p, "a", encoding="utf-8") as fh:
                for row in to_append:
                    fh.write(json.dumps(row, sort_keys=True) + "\n")
                fh.flush()
                os.fsync(fh.fileno())
        return added_bytes
    finally:
        try:
            fcntl.flock(fd, fcntl.LOCK_UN)
        finally:
            os.close(fd)


def _pull_and_merge_worker_upload_ledger(
    vm_ip: str,
    ssh_key_path: Path,
    worker_id: str,
    cache_root: Path,
    *,
    head_public_ip: str = "",
    sync_to_head: bool = True,
    strict_ssh: bool = False,
    subprocess_runner: Callable[..., subprocess.CompletedProcess[str]] = subprocess.run,
) -> int:
    """Pull worker's `drive_upload_ledger.jsonl` before unmount and merge into home + OCI rolling ledgers."""
    try:
        res = subprocess_runner(
            [
                *_ssh_base_cmd(vm_ip, ssh_key_path),
                f"cat {PHASE1_REMOTE_CACHE_DIR}/drive_upload_ledger.jsonl 2>/dev/null || true",
            ],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            timeout=60.0,
            check=False,
        )
    except (subprocess.TimeoutExpired, OSError) as exc:
        if strict_ssh:
            err = redact_secret_text(str(exc))[-300:]
            raise RuntimeError(
                f"SSH pull of drive_upload_ledger.jsonl from {worker_id} ({vm_ip}) failed: {err}"
            ) from exc
        return 0
    rc = int(getattr(res, "returncode", 1))
    if rc != 0:
        if strict_ssh:
            err = redact_secret_text((getattr(res, "stderr", "") or getattr(res, "stdout", "") or "").strip()[-300:])
            raise RuntimeError(
                f"SSH pull of drive_upload_ledger.jsonl from {worker_id} ({vm_ip}) exited rc={rc}: {err}"
            )
        return 0
    txt = (res.stdout or "").strip()
    if not txt:
        return 0

    valid_records: list[dict[str, Any]] = []
    for raw_ln in txt.splitlines():
        s = raw_ln.strip()
        if not s:
            continue
        try:
            parsed = json.loads(s)
        except ValueError:
            continue
        if not isinstance(parsed, dict):
            continue
        stamped = dict(parsed)
        stamped["worker_id"] = worker_id
        if _upload_ledger_dedup_key(stamped) is None:
            continue
        valid_records.append(stamped)

    if not valid_records:
        return 0

    w_dir = cache_root / "logs" / "worker_ledgers"
    w_dir.mkdir(parents=True, exist_ok=True)
    w_ledger = w_dir / f"{worker_id}.drive_upload_ledger.jsonl"
    w_ledger.write_text("".join(json.dumps(r, sort_keys=True) + "\n" for r in valid_records), encoding="utf-8")

    home_ledger_p = cache_root / "drive_upload_ledger.jsonl"
    oci_ledger_p = cache_root / "logs" / "oci_upload_ledger.jsonl"
    added_home = union_merge_upload_ledgers(home_ledger_p, valid_records)
    added_oci = union_merge_upload_ledgers(oci_ledger_p, valid_records)
    added_bytes = max(added_home, added_oci)

    if added_bytes > 0 and sync_to_head and head_public_ip and home_ledger_p.is_file():
        remote_peer_dir = f"{PHASE1_REMOTE_CACHE_DIR}/logs/peer_ledgers"
        remote_peer_dst = f"{remote_peer_dir}/drive_upload_ledger.jsonl"
        peer_cmd = (
            "set -euo pipefail; "
            'tmpf=""; '
            'trap \'rm -f "${tmpf:-}"\' EXIT; '
            f"mkdir -p {shlex.quote(remote_peer_dir)}; "
            "umask 0077; "
            f'tmpf=$(mktemp {shlex.quote(remote_peer_dir + "/.drive_upload_ledger.jsonl.XXXXXX")}); '
            'cat > "$tmpf"; '
            'chmod 0600 "$tmpf"; '
            f'mv -f "$tmpf" {shlex.quote(remote_peer_dst)}'
        )
        try:
            subprocess_runner(
                [*_ssh_base_cmd(head_public_ip, ssh_key_path), peer_cmd],
                input=home_ledger_p.read_text(encoding="utf-8"),
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
                timeout=60.0,
                check=False,
            )
        except Exception:  # noqa: BLE001
            pass

    return added_bytes


def _push_master_checkpoint_ledger_to_drive(
    cache_root: Path,
    engine_tag: str,
    *,
    remote: str = DEFAULT_RCLONE_REMOTE,
    remote_prefix: str = DEFAULT_REMOTE_PREFIX,
    rclone_config: Path | str | None = None,
    subprocess_runner: Callable[..., subprocess.CompletedProcess[str]] = subprocess.run,
) -> bool:
    """Push the union-merged master `checkpoint_ledger.jsonl` to Drive via isolated 0600 tmp config."""
    master_ledger = cache_root / "runs" / engine_tag / "checkpoint_ledger.jsonl"
    if not master_ledger.is_file() or master_ledger.stat().st_size <= 0:
        return False
    conf_p = resolve_rclone_config_path(cache_root, rclone_config)
    if not conf_p.is_file():
        return False
    try:
        rc_bin = _resolve_rclone_bin()
    except FileNotFoundError:
        rc_bin = "rclone"
    pfx = remote_prefix.strip("/")
    remote_clean = remote.rstrip(":")
    remote_target = (
        f"{remote_clean}:{pfx}/runs/{engine_tag}/checkpoint_ledger.jsonl"
        if pfx
        else f"{remote_clean}:runs/{engine_tag}/checkpoint_ledger.jsonl"
    )
    tmp_conf = conf_p.parent / f".rclone_ckpt_{os.getpid()}_{secrets.token_hex(4)}.conf"
    try:
        shutil.copyfile(conf_p, tmp_conf)
        os.chmod(tmp_conf, 0o600)
        res = subprocess_runner(
            [
                rc_bin,
                "copyto",
                "--config",
                str(tmp_conf),
                "--retries",
                "2",
                "--low-level-retries",
                "3",
                str(master_ledger),
                remote_target,
            ],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            timeout=120.0,
            check=False,
        )
        return int(getattr(res, "returncode", 1)) == 0
    except (OSError, subprocess.TimeoutExpired):
        return False
    finally:
        tmp_conf.unlink(missing_ok=True)


def _probe_retained_items_ready_on_drive(
    item_ids: Sequence[str],
    *,
    manifest_items_by_id: Mapping[str, Mapping[str, Any]],
    rclone_conf: Path,
    remote: str,
    remote_prefix: str,
    state: dict[str, Any],
    now_epoch: float,
    negative_ttl_sec: float = 300.0,
    head_public_ip: str = "",
    ssh_key_path: Path | None = None,
    subprocess_runner: Callable[..., subprocess.CompletedProcess[str]] = subprocess.run,
) -> bool:
    """
    Verify all retained `item_ids` (and `.crai`/`.bai` sidecars) are either:
      - Tier-0 direct public downloads (immediately ready, no Drive wait),
      - present on Google Drive with non-zero size (cached forever in `drive_verified_item_ids`), or
      - present on mounted `drain_a1` staging volumes over private VCN (non-cached so Drive
        archival verification continues independently).
    Negative lookups are cached for `negative_ttl_sec`.
    """
    verified: set[str] = {str(x) for x in (state.get("drive_verified_item_ids") or []) if str(x)}
    raw_neg = state.get("drive_probe_negative_ts") or {}
    neg_ts: dict[str, float] = {str(k): float(v) for k, v in raw_neg.items()} if isinstance(raw_neg, Mapping) else {}
    pfx = remote_prefix.strip("/")
    try:
        rc_bin = _resolve_rclone_bin()
    except FileNotFoundError:
        rc_bin = "rclone"

    for raw_iid in item_ids:
        iid = str(raw_iid or "").strip()
        if not iid or iid in verified:
            continue
        it = manifest_items_by_id.get(iid)
        if isinstance(it, Mapping) and classify_item_prep_tier(it) == 0:
            verified.add(iid)
            neg_ts.pop(iid, None)
            state["drive_verified_item_ids"] = sorted(verified)
            state["drive_probe_negative_ts"] = neg_ts
            continue
        prev_fail = float(neg_ts.get(iid) or 0.0)
        if prev_fail > 0.0 and (float(now_epoch) - prev_fail) < float(negative_ttl_sec):
            return False
        dest_rel = str((it or {}).get("dest") or "").lstrip("/") if isinstance(it, Mapping) else ""
        if not dest_rel:
            neg_ts[iid] = round(float(now_epoch), 2)
            state["drive_probe_negative_ts"] = neg_ts
            return False

        rels = [dest_rel]
        if dest_rel.endswith(".cram"):
            rels.append(dest_rel + ".crai")
        elif dest_rel.endswith(".bam"):
            rels.append(dest_rel + ".bai")

        item_ok = True
        verified_on_drive = True
        for rel in rels:
            remote_target = f"{remote}:{pfx}/prestage/{rel}" if pfx else f"{remote}:prestage/{rel}"
            try:
                res = subprocess_runner(
                    [rc_bin, "lsjson", "--stat", "--config", str(rclone_conf), remote_target],
                    stdout=subprocess.PIPE,
                    stderr=subprocess.PIPE,
                    text=True,
                    timeout=30.0,
                    check=False,
                )
            except (OSError, subprocess.TimeoutExpired):
                item_ok = False
                verified_on_drive = False
                break
            if int(getattr(res, "returncode", 1)) != 0:
                item_ok = False
                verified_on_drive = False
                break
            try:
                parsed = json.loads(str(getattr(res, "stdout", "") or ""))
            except ValueError:
                item_ok = False
                verified_on_drive = False
                break
            if isinstance(parsed, list) and len(parsed) == 1 and isinstance(parsed[0], Mapping):
                parsed = parsed[0]
            if not isinstance(parsed, Mapping) or bool(parsed.get("IsDir")) or int(parsed.get("Size") or 0) <= 0:
                item_ok = False
                verified_on_drive = False
                break

        if not item_ok and head_public_ip and ssh_key_path is not None and subprocess_runner is subprocess.run:
            if probe_items_on_head_volumes(head_public_ip, ssh_key_path, rels):
                item_ok = True
                verified_on_drive = False

        if not item_ok:
            neg_ts[iid] = round(float(now_epoch), 2)
            state["drive_probe_negative_ts"] = neg_ts
            return False

        neg_ts.pop(iid, None)
        state["drive_probe_negative_ts"] = neg_ts
        if verified_on_drive:
            verified.add(iid)
            state["drive_verified_item_ids"] = sorted(verified)

    return True


def _is_selective_arm_a_satisfied_locally(
    spec: Phase1WorkerSpec,
    cache_root: Path,
    engine_tag: str,
) -> bool:
    """
    Return True iff a selective full-autosome `Arm_A` dataset (`w18..w22`) already has
    a verified 22-autosome `.Arm_A.vcf.gz`, `.tbi`, `shard_count >= 22` `.stats.json`,
    and `.summary.tsv` synced onto `cache_root` by its prerequisite Core worker.
    """
    ds_id = str(spec.selective_arm_a_dataset or "").strip()
    ret_ids = tuple(spec.restore_retained_item_ids or ())
    if not ds_id or not ret_ids:
        return False
    if ds_id == "C08-D4":
        unit_stem = ret_ids[0]
    elif len(ret_ids) >= 2:
        unit_stem = f"{ret_ids[0]}_vs_{ret_ids[1]}"
    else:
        return False

    run_root = cache_root / "runs" / engine_tag
    vcf_p = run_root / "calls" / ds_id / f"{unit_stem}.Arm_A.vcf.gz"
    tbi_p = Path(f"{vcf_p}.tbi")
    stats_p = run_root / "stats" / ds_id / f"{unit_stem}.Arm_A.stats.json"
    results_dir = run_root / "results"
    try:
        if not (vcf_p.is_file() and vcf_p.stat().st_size >= 28):
            return False
        with open(vcf_p, "rb") as fh:
            if fh.read(2) != b"\x1f\x8b":
                return False
        if not (tbi_p.is_file() and tbi_p.stat().st_size > 0):
            return False
        if not (stats_p.is_file() and stats_p.stat().st_size > 2):
            return False
        stats_obj = json.loads(stats_p.read_text(encoding="utf-8"))
        if not isinstance(stats_obj, Mapping) or int(stats_obj.get("shard_count") or 0) < 22:
            return False
        if not results_dir.is_dir():
            return False
        summary_matches = list(results_dir.glob(f"*/{ds_id}.{unit_stem}.Arm_A.summary.tsv"))
        if not any(p.is_file() and p.stat().st_size > 0 for p in summary_matches):
            return False
    except (OSError, ValueError, TypeError):
        return False
    return True


def _is_worker_dependency_satisfied(
    spec: Phase1WorkerSpec,
    workers: Mapping[str, Mapping[str, Any]],
    *,
    drive_item_probe_fn: Callable[[Sequence[str]], bool] | None = None,
) -> bool:
    for dep_wid in spec.depends_on:
        dep_rec = workers.get(dep_wid)
        if not isinstance(dep_rec, Mapping):
            return False
        dep_st = str(dep_rec.get("state") or "").upper()
        if dep_st in ("COMPLETED", "HANDED_OFF"):
            continue
        if spec.anchor_fallback_direct_download:
            if dep_st == "FAILED":
                continue
            rem = dep_rec.get("remote_status")
            if isinstance(rem, Mapping):
                if rem.get("c03d1_anchor_uploaded"):
                    continue
                rem_detail = str(rem.get("detail") or "").strip()
                if dep_rec.get("private_ip") and rem_detail.startswith(("plane1_", "archiving_")):
                    continue
        return False
    if spec.restore_only and spec.restore_retained_item_ids and drive_item_probe_fn is not None:
        return bool(drive_item_probe_fn(spec.restore_retained_item_ids))
    return True


def _all_core_wave1_workers_done(workers: Mapping[str, Mapping[str, Any]]) -> bool:
    """Return True iff every Core Wave-1 worker has state in ('COMPLETED', 'HANDED_OFF')."""
    for spec in WAVE1_WORKER_SPECS:
        if spec.unseen_soc or spec.selective_arm_a_dataset:
            continue
        rec = workers.get(spec.worker_id)
        if not isinstance(rec, Mapping):
            return False
        if str(rec.get("state") or "").upper() not in ("COMPLETED", "HANDED_OFF"):
            return False
    return True


def _parse_nonneg_finite_float(raw: Any) -> float | None:
    """Parse a non-negative finite float, rejecting None, bool, NaN, Inf, and negatives."""
    if raw is None or isinstance(raw, bool):
        return None
    try:
        parsed = float(raw)
    except (TypeError, ValueError):
        return None
    if math.isnan(parsed) or math.isinf(parsed) or parsed < 0.0:
        return None
    return parsed


def _record_post_guard_worker_launch(
    state: Mapping[str, Any],
    worker_id: str,
    rec: Mapping[str, Any] | float | int | None,
) -> None:
    """
    Record `worker_id -> hourly_usd` in `state["last_zero_spend_guard_summary"]["post_guard_launched_workers"]`
    when a guard summary dict is present, so intra-30m-window recoveries/spawns immediately reflect
    their 16h Usage-API lag burn before the next `enforce_zero_true_spend_guard` refresh.
    """
    if not isinstance(state, dict):
        return
    wid = str(worker_id or "").strip()
    if not wid:
        return
    guard_sum = state.get("last_zero_spend_guard_summary")
    if not isinstance(guard_sum, dict):
        return
    raw_hr = rec.get("hourly_usd") if isinstance(rec, Mapping) else rec
    hr = _parse_nonneg_finite_float(raw_hr)
    if hr is None:
        hr = 0.0
    launched = guard_sum.get("post_guard_launched_workers")
    if not isinstance(launched, dict):
        launched = {}
        guard_sum["post_guard_launched_workers"] = launched
    launched[wid] = round(hr, 6)


def _pop_post_guard_worker_launch(
    state: Mapping[str, Any],
    worker_id: str,
) -> None:
    """Remove `worker_id` from `post_guard_launched_workers` once terminated/preempted/completed/failed."""
    if not isinstance(state, dict):
        return
    wid = str(worker_id or "").strip()
    if not wid:
        return
    guard_sum = state.get("last_zero_spend_guard_summary")
    if not isinstance(guard_sum, dict):
        return
    launched = guard_sum.get("post_guard_launched_workers")
    if isinstance(launched, dict):
        launched.pop(wid, None)


def _min_worker_candidate_hourly_usd(spec: Phase1WorkerSpec | None) -> float:
    """Return the minimum Preemptible VM hourly burn USD across candidate rungs for `spec`."""
    if spec is None:
        return 0.0
    try:
        candidates = build_preemptible_worker_candidates(
            str(getattr(spec, "preferred_ad", PHOENIX_ADS[0]) or PHOENIX_ADS[0]),
            target_ocpus=int(getattr(spec, "target_ocpus", 16) or 16),
            min_ram_gbs=int(getattr(spec, "preferred_ram_gbs", 128) or 128),
            hard_min_ram_gbs=int(getattr(spec, "min_ram_gbs", 16) or 16),
            preemptible_only=True,
        )
    except (AttributeError, TypeError, ValueError):
        return 0.0
    if not candidates:
        return 0.0
    return min(
        compute_vm_hourly_usd(
            shape,
            ocpus,
            mem_gbs,
            preemptible=True,
            boot_volume_gb=PHASE1_WORKER_BOOT_GB,
        )
        for shape, _ad, ocpus, mem_gbs, _preempt in candidates
    )


def _current_guarded_spend_usd(
    state: Mapping[str, Any],
    spend_ledger: OciSpendLedger | None = None,
    *,
    now_epoch: float | None = None,
    extra_hourly_usd: float = 0.0,
) -> float:
    """
    Return latest guarded spend USD from `last_zero_spend_guard_summary` and/or live `spend_ledger`,
    projecting any post-guard launched workers and optional prospective `extra_hourly_usd` over
    `POST_TERMINATION_USAGE_LAG_SEC` (16.0h).
    """
    guard_sum = state.get("last_zero_spend_guard_summary") if isinstance(state, Mapping) else None
    guard_map = guard_sum if isinstance(guard_sum, Mapping) else None
    parsed_guarded = _parse_nonneg_finite_float(guard_map.get("guarded_spend_usd")) if guard_map is not None else None
    guarded_val = parsed_guarded if parsed_guarded is not None else 0.0

    ledger_val = 0.0
    if spend_ledger is not None and hasattr(spend_ledger, "effective_spent_usd"):
        try:
            parsed_ledger = _parse_nonneg_finite_float(spend_ledger.effective_spent_usd(now_epoch=now_epoch))
            if parsed_ledger is not None:
                ledger_val = parsed_ledger
        except (OSError, TypeError, ValueError):
            pass

    launched_hourly = 0.0
    if guard_map is not None:
        raw_launched = guard_map.get("post_guard_launched_workers")
        if isinstance(raw_launched, Mapping):
            for _wid, raw_hr in raw_launched.items():
                hr = _parse_nonneg_finite_float(raw_hr)
                if hr is not None and hr > 0.0:
                    launched_hourly += hr

    extra_hr = _parse_nonneg_finite_float(extra_hourly_usd) or 0.0
    added_hourly = launched_hourly + extra_hr
    if added_hourly > 0.0:
        lag_hours = float(POST_TERMINATION_USAGE_LAG_SEC) / 3600.0
        live_usage = _parse_nonneg_finite_float(guard_map.get("live_usage_usd")) if guard_map is not None else None
        active_burn = (
            _parse_nonneg_finite_float(guard_map.get("active_hourly_burn_usd"))
            if guard_map is not None
            else None
        )
        if live_usage is not None and active_burn is not None:
            projected_lag = round(live_usage + (active_burn + added_hourly) * lag_hours, 6)
            return max(guarded_val, ledger_val, projected_lag)
        if parsed_guarded is not None and guarded_val > 0.0:
            return max(round(guarded_val + added_hourly * lag_hours, 6), ledger_val)
    return max(guarded_val, ledger_val)


def _prospective_guarded_spend_usd(
    state: Mapping[str, Any],
    spend_ledger: OciSpendLedger | None = None,
    *,
    now_epoch: float | None = None,
    extra_hourly_usd: float = 0.0,
) -> float:
    """
    Project guarded spend USD when adding a prospective VM with `extra_hourly_usd` over
    `POST_TERMINATION_USAGE_LAG_SEC` (16.0h), enforcing `max(projected, base + extra_hourly_usd * 16.0h)`
    whether Usage-API lag or `OciSpendLedger`'s 16h post-termination floor dominates `base`.
    """
    base = _current_guarded_spend_usd(state, spend_ledger, now_epoch=now_epoch)
    extra_hr = _parse_nonneg_finite_float(extra_hourly_usd) or 0.0
    if extra_hr <= 0.0:
        return base
    projected = _current_guarded_spend_usd(
        state,
        spend_ledger,
        now_epoch=now_epoch,
        extra_hourly_usd=extra_hr,
    )
    lag_hours = float(POST_TERMINATION_USAGE_LAG_SEC) / 3600.0
    return max(projected, round(base + (extra_hr * lag_hours), 6))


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
    drive_item_probe_fn: Callable[[Sequence[str]], bool] | None = None,
    sleep_fn: Callable[[float], None] = time.sleep,
    monotonic_fn: Callable[[], float] = time.monotonic,
) -> dict[str, Any]:
    """
    Execute one idempotent reconciliation tick of the Phase-1 home supervisor:
    - Enforces `oci_emergency_halt.flag` and PAYG `$0.00` true-spend circuit breaker (`spawn_allowed`,
      `trigger_reasons`, `emergency_teardown_triggered`),
    - Persists `oci_phase1_state.json` via `save_phase1_state` immediately after EVERY state transition,
    - Polls active Spot workers, reconciles terminated resource spend, caps preemption recovery at
      `preemption_recoveries < 3` and `active_now < max_workers`,
    - Co-locates bulk-CRAM Wave-1 workers dynamically in `head_ad`, enforces `depends_on` (with
      `C03-D1` anchor direct-download fallback on `w07..w11`), union-merges checkpoint ledgers safely,
    - Unmounts single-vfsmount `$CACHE` cleanly before detach/termination, preserves Always-Free
      `VM.Standard.A1.Flex` Head at auto-teardown, and runs Global `Plane 2A` once all pods complete.
    """
    _, live_comp_instances = _audit_only_head_is_on_demand_with_instances(
        oci_runner, infra.compartment_ocid
    )
    cache_root = validate_media_backups_path(cache_dir, label="phase1_cache_dir")
    state_path = cache_root / "logs" / "oci_phase1_state.json"
    state = load_phase1_state(state_path)
    workers: dict[str, dict[str, Any]] = state.setdefault("workers", {})
    actions: list[str] = []
    now_wall = time.time()

    tracked_ocids: set[str] = set()
    head_rec_chk = state.get("head")
    if isinstance(head_rec_chk, Mapping) and head_rec_chk.get("instance_ocid"):
        tracked_ocids.add(str(head_rec_chk["instance_ocid"]).strip())
    for w_rec_chk in workers.values():
        if isinstance(w_rec_chk, Mapping) and w_rec_chk.get("instance_ocid"):
            tracked_ocids.add(str(w_rec_chk["instance_ocid"]).strip())
    actions.extend(
        _reap_untracked_unattached_worker_orphans(
            oci_runner,
            infra.compartment_ocid,
            live_comp_instances,
            tracked_ocids,
            sleep_fn=sleep_fn,
            monotonic_fn=monotonic_fn,
        )
    )

    emergency_halt_active = _is_emergency_halt_active(cache_root)
    spawns_allowed = not emergency_halt_active
    if emergency_halt_active:
        actions.append("emergency_halt_flag_active")

    active_guard_summary: Mapping[str, Any] = (
        state.get("last_zero_spend_guard_summary")
        if isinstance(state.get("last_zero_spend_guard_summary"), Mapping)
        else {}
    )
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
            rogue_od_ocids = _extract_rogue_on_demand_ocids(guard_rep)
            accrual_rep = guard_rep.get("accrual")
            state["last_zero_spend_guard_epoch"] = round(now_wall, 2)
            state["last_zero_spend_guard_summary"] = {
                "ok": bool(guard_rep.get("ok")),
                "guarded_spend_usd": guard_rep.get("guarded_spend_usd"),
                "live_usage_usd": guard_rep.get("live_usage_usd"),
                "active_hourly_burn_usd": (
                    accrual_rep.get("active_hourly_burn_usd")
                    if isinstance(accrual_rep, Mapping)
                    else None
                ),
                "post_guard_launched_workers": {},
                "spawn_allowed": bool(guard_rep.get("spawn_allowed")),
                "emergency_teardown_triggered": bool(guard_rep.get("emergency_teardown_triggered")),
                "trigger_reasons": list(guard_rep.get("trigger_reasons") or []),
                "terminated_rogue_on_demand_ocids": rogue_od_ocids,
            }
            active_guard_summary = guard_rep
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
            if (
                (not bool(guard_rep.get("spawn_allowed", True)))
                or bool(guard_rep.get("trigger_reasons"))
                or bool(rogue_od_ocids)
            ):
                spawns_allowed = False
                raw_reasons = list(guard_rep.get("trigger_reasons") or [])
                if rogue_od_ocids and not raw_reasons:
                    raw_reasons = ["rogue_on_demand"]
                reasons_str = ",".join(str(r) for r in (raw_reasons or ["spawn_allowed_false"]))
                actions.append(f"spawns_halted_by_spend_guard:{reasons_str}")
                save_phase1_state(state_path, state)
        else:
            prev_guard = state.get("last_zero_spend_guard_summary")
            if isinstance(prev_guard, Mapping):
                active_guard_summary = prev_guard
                if (
                    (not bool(prev_guard.get("spawn_allowed", True)))
                    or bool(prev_guard.get("trigger_reasons"))
                    or bool(_extract_rogue_on_demand_ocids(prev_guard))
                    or bool(prev_guard.get("emergency_teardown_triggered"))
                ):
                    spawns_allowed = False
                    actions.append("spawns_halted_by_cached_spend_guard")
    elif active_guard_summary:
        if (
            (not bool(active_guard_summary.get("spawn_allowed", True)))
            or bool(active_guard_summary.get("trigger_reasons"))
            or bool(_extract_rogue_on_demand_ocids(active_guard_summary))
            or bool(active_guard_summary.get("emergency_teardown_triggered"))
        ):
            spawns_allowed = False
            actions.append("spawns_halted_by_cached_spend_guard")

    if not emergency_halt_active and _is_emergency_halt_active(cache_root):
        emergency_halt_active = True
        spawns_allowed = False
        actions.append("emergency_halt_flag_active")

    for _wid_chk, _rec_chk in workers.items():
        if isinstance(_rec_chk, Mapping) and str(_rec_chk.get("state") or "").upper() in (
            "COMPLETED",
            "HANDED_OFF",
            "FAILED",
            "STOPPED_BUDGET_GUARD",
            "DEADMAN_EXPIRED",
            "PARKED_LOCAL",
            "TERMINATED",
            "PREEMPTED_AWAITING_CAPACITY",
        ):
            _pop_post_guard_worker_launch(state, _wid_chk)

    max_budget_usd = float(getattr(spend_ledger, "max_budget_usd", MAX_OCI_BUDGET_USD))
    spawn_cutoff_usd = float(getattr(spend_ledger, "spawn_cutoff_usd", SPAWN_CUTOFF_OCI_USD))
    max_egress_bytes = int(getattr(spend_ledger, "max_monthly_egress_bytes", 0))
    cur_egress_bytes = int(spend_ledger.cumulative_egress_bytes())
    egress_cap_exceeded = (
        cur_egress_bytes >= max_egress_bytes if max_egress_bytes > 0 else cur_egress_bytes > 0
    )
    lag_hours = float(POST_TERMINATION_USAGE_LAG_SEC) / 3600.0
    guarded_spend_usd = _current_guarded_spend_usd(state, spend_ledger, now_epoch=now_wall)
    emergency_teardown_triggered = bool(active_guard_summary.get("emergency_teardown_triggered"))
    rogue_on_demand_ocids = _extract_rogue_on_demand_ocids(active_guard_summary)
    raw_trigger_reasons = active_guard_summary.get("trigger_reasons")
    triggers_spawn_cutoff_only = _are_trigger_reasons_spawn_cutoff_only(raw_trigger_reasons)

    guard_blocks_spawns = (
        not spawns_allowed
        or emergency_halt_active
        or emergency_teardown_triggered
        or bool(rogue_on_demand_ocids)
        or egress_cap_exceeded
        or not triggers_spawn_cutoff_only
    )
    if guarded_spend_usd >= spawn_cutoff_usd or guard_blocks_spawns:
        spawns_allowed = False

    core_recovery_safety_ok = (
        not emergency_halt_active
        and not emergency_teardown_triggered
        and not bool(rogue_on_demand_ocids)
        and not egress_cap_exceeded
        and triggers_spawn_cutoff_only
    )
    core_recovery_cutoff_usd = min(CORE_RECOVERY_SPEND_CUTOFF_USD, max_budget_usd)
    wgs_only_recovery_cutoff_usd = min(WGS_ONLY_RECOVERY_SPEND_CUTOFF_USD, max_budget_usd)
    has_wgs_only_recovery_workers = any(wid in workers for wid in WGS_ONLY_RECOVERY_WORKERS)
    effective_max_core_recovery_cutoff_usd = (
        max(core_recovery_cutoff_usd, wgs_only_recovery_cutoff_usd)
        if has_wgs_only_recovery_workers
        else core_recovery_cutoff_usd
    )
    core_recovery_allowed = core_recovery_safety_ok and (
        guarded_spend_usd < effective_max_core_recovery_cutoff_usd
    )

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

    prepolled_inst_lc_by_ocid: dict[str, str] = {}
    for _p_wid, _p_rec in workers.items():
        if not isinstance(_p_rec, Mapping):
            continue
        _p_state = str(_p_rec.get("state") or "").upper()
        if _p_state not in ("BOOTSTRAPPING", "RUNNING", "WAITING_GATE_G"):
            continue
        _p_ocid = str(_p_rec.get("instance_ocid") or "").strip()
        if not _p_ocid:
            continue
        try:
            _p_lc = str(
                _extract_data_dict(
                    oci_runner.run_json(["compute", "instance", "get", "--instance-id", _p_ocid])
                ).get("lifecycle-state")
                or ""
            ).upper()
        except RuntimeError as exc:
            _p_lc = _lifecycle_from_instance_get_error(exc)
        prepolled_inst_lc_by_ocid[_p_ocid] = _p_lc
        if _p_lc in _TERMINATED_STATES:
            _pop_post_guard_worker_launch(state, _p_wid)

    def _active_worker_count(exclude_wid: str | None = None) -> int:
        active = 0
        for k, r in workers.items():
            if k == exclude_wid or not isinstance(r, Mapping):
                continue
            r_st = str(r.get("state") or "").upper()
            if r_st not in ("BOOTSTRAPPING", "RUNNING", "WAITING_GATE_G"):
                continue
            r_ocid = str(r.get("instance_ocid") or "").strip()
            if r_ocid and prepolled_inst_lc_by_ocid.get(r_ocid) in _TERMINATED_STATES:
                continue
            active += 1
        return active

    def _can_recover_worker_now(
        spec: Phase1WorkerSpec | None,
        vol_ocid: str | None,
    ) -> tuple[bool, bool]:
        if (
            spec is None
            or not str(vol_ocid or "").strip()
            or not core_recovery_safety_ok
            or _is_emergency_halt_active(cache_root)
        ):
            return (False, False)
        live_now = max(now_wall, time.time())
        live_spend = _current_guarded_spend_usd(state, spend_ledger, now_epoch=live_now)
        if live_spend >= effective_max_core_recovery_cutoff_usd:
            return (False, False)
        min_cand_hourly = _min_worker_candidate_hourly_usd(spec)
        if min_cand_hourly > 0.0:
            prospective_spend = _prospective_guarded_spend_usd(
                state,
                spend_ledger,
                now_epoch=live_now,
                extra_hourly_usd=min_cand_hourly,
            )
            if prospective_spend >= max_budget_usd:
                return (False, False)
        live_eg = int(spend_ledger.cumulative_egress_bytes())
        if live_eg >= max_egress_bytes if max_egress_bytes > 0 else live_eg > 0:
            return (False, False)
        if _is_core_wave1_recovery_eligible_worker(spec, vol_ocid):
            if live_spend < core_recovery_cutoff_usd:
                return (True, True)
            if (
                spec.worker_id in WGS_ONLY_RECOVERY_WORKERS
                and live_spend < wgs_only_recovery_cutoff_usd
                and _active_worker_count(spec.worker_id) < WGS_ONLY_RECOVERY_MAX_ACTIVE_WORKERS
            ):
                return (True, True)
            return (False, False)
        if guard_blocks_spawns or live_spend >= spawn_cutoff_usd:
            return (False, False)
        return (True, False)

    # 1. Inspect every active / bootstrapping / preempted-awaiting worker for completion OR Spot eviction.
    #    Iterate WGS_ONLY_RECOVERY_PRIORITY workers first (w05_p7 -> w08_p8c -> w11_p10b -> w04_p6),
    #    then remaining workers in existing order.
    ordered_worker_items: list[tuple[str, dict[str, Any]]] = [
        *[(wid, workers[wid]) for wid in WGS_ONLY_RECOVERY_PRIORITY if wid in workers],
        *[(wid, rec) for wid, rec in workers.items() if wid not in WGS_ONLY_RECOVERY_WORKERS],
    ]
    for wid, rec in ordered_worker_items:
        w_state = str(rec.get("state") or "").upper()
        if w_state in (
            "COMPLETED",
            "HANDED_OFF",
            "FAILED",
            "STOPPED_BUDGET_GUARD",
            "DEADMAN_EXPIRED",
            "PARKED_LOCAL",
        ):
            _pop_post_guard_worker_launch(state, wid)
            continue

        inst_ocid = str(rec.get("instance_ocid") or "")
        vol_ocid = str(rec.get("volume_ocid") or "")
        pub_ip = str(rec.get("public_ip") or "")

        if w_state == "BOOTSTRAPPING":
            if inst_ocid:
                try:
                    _terminate_instance_and_wait(
                        oci_runner, inst_ocid, sleep_fn=sleep_fn, monotonic_fn=monotonic_fn
                    )
                except RuntimeError:
                    pass
                _reconcile_worker_spend(
                    spend_ledger, rec, now_epoch=now_wall, note=f"interrupted_bootstrap:{wid}"
                )
            if rec.get("attachment_ocid"):
                _poll_volume_attachment_detached(
                    oci_runner, str(rec["attachment_ocid"]), sleep_fn=sleep_fn, monotonic_fn=monotonic_fn
                )
            _pop_post_guard_worker_launch(state, wid)
            if vol_ocid and bool(rec.get("reused_existing_volume")):
                scale_block_volume_vpu(oci_runner, vol_ocid, 0)
                rec["state"] = "PREEMPTED_AWAITING_CAPACITY"
                rec["instance_ocid"] = ""
                rec["attachment_ocid"] = ""
                actions.append(f"cleaned_interrupted_bootstrap_to_awaiting:{wid}")
                save_phase1_state(state_path, state)
            else:
                if vol_ocid:
                    try:
                        oci_runner.run_json(["bv", "volume", "delete", "--volume-id", vol_ocid, "--force"])
                    except Exception:  # noqa: BLE001
                        pass
                workers.pop(wid, None)
                actions.append(f"cleaned_interrupted_fresh_bootstrap:{wid}")
                save_phase1_state(state_path, state)
            continue

        # Retry PREEMPTED_AWAITING_CAPACITY workers when recovery is allowed (Core Wave-1 allowed up to
        # < CORE_RECOVERY_SPEND_CUTOFF_USD=$255.00 on spawn-cutoff-only triggers; non-Core strictly < $215.00),
        # active_now < max_workers, and preemption_recoveries < MAX_PREEMPTION_RECOVERIES (12).
        if w_state == "PREEMPTED_AWAITING_CAPACITY":
            _pop_post_guard_worker_launch(state, wid)
            recoveries = int(rec.get("preemption_recoveries", 0))
            if recoveries >= MAX_PREEMPTION_RECOVERIES:
                if vol_ocid:
                    scale_block_volume_vpu(oci_runner, vol_ocid, 0)
                rec["state"] = "FAILED"
                rec["last_error"] = f"exceeded_max_preemption_recoveries:{MAX_PREEMPTION_RECOVERIES}"
                actions.append(f"preemption_cap_reached_failed_0vpu:{wid}")
                save_phase1_state(state_path, state)
                continue
            spec = spec_by_id.get(wid)
            can_recover, is_core_recovery = _can_recover_worker_now(spec, vol_ocid)
            if not can_recover:
                actions.append(f"preempted_recovery_blocked:{wid}")
                continue
            if _active_worker_count(wid) >= max_workers:
                continue
            if spec is not None and vol_ocid:
                def _persist_awaiting_boot(b_rec: dict[str, Any]) -> None:
                    workers[wid] = {**b_rec, "preemption_recoveries": recoveries}
                    save_phase1_state(state_path, state)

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
                        existing_volume_vpus=_target_recovery_volume_vpus(rec),
                        allow_core_recovery_cutoff=is_core_recovery,
                        phase1_state=state,
                        max_ocpu_cap=disc_cap.get("max_ocpus"),
                        max_mem_cap_gbs=disc_cap.get("max_mem_gbs"),
                        preemptible_only=preemptible_only,
                        repo_root=repo_root,
                        subprocess_runner=subprocess_runner,
                        push_oauth_fn=push_oauth_fn,
                        on_bootstrapping_fn=_persist_awaiting_boot,
                        sleep_fn=sleep_fn,
                        monotonic_fn=monotonic_fn,
                    )
                    recovered["preemption_recoveries"] = recoveries + 1
                    workers[wid] = recovered
                    _record_post_guard_worker_launch(state, wid, recovered)
                    actions.append(f"recovered_preemptible_worker:{wid}:{recovered['instance_ocid']}")
                    save_phase1_state(state_path, state)
                except KeyboardInterrupt:
                    _pop_post_guard_worker_launch(state, wid)
                    workers[wid] = {
                        **rec,
                        "state": "PREEMPTED_AWAITING_CAPACITY",
                        "instance_ocid": "",
                        "attachment_ocid": "",
                        "volume_ocid": vol_ocid,
                        "preemption_recoveries": recoveries,
                    }
                    save_phase1_state(state_path, state)
                    raise
                except (RuntimeError, subprocess.TimeoutExpired, OSError) as exc:
                    _pop_post_guard_worker_launch(state, wid)
                    workers[wid] = {
                        **rec,
                        "state": "PREEMPTED_AWAITING_CAPACITY",
                        "instance_ocid": "",
                        "attachment_ocid": "",
                        "volume_ocid": vol_ocid,
                        "preemption_recoveries": recoveries,
                        "last_error": redact_secret_text(str(exc))[:240],
                    }
                    save_phase1_state(state_path, state)
            continue

        # Check OCI lifecycle state first (detects Preemptible eviction immediately)
        inst_lc = ""
        if inst_ocid:
            if inst_ocid in prepolled_inst_lc_by_ocid:
                inst_lc = prepolled_inst_lc_by_ocid[inst_ocid]
            else:
                try:
                    inst_lc = str(
                        _extract_data_dict(
                            oci_runner.run_json(["compute", "instance", "get", "--instance-id", inst_ocid])
                        ).get("lifecycle-state")
                        or ""
                    ).upper()
                except RuntimeError as exc:
                    inst_lc = _lifecycle_from_instance_get_error(exc)

        remote_st = (
            _poll_remote_worker_status(pub_ip, infra.ssh_private_key_path, subprocess_runner=subprocess_runner)
            if (inst_lc == "RUNNING" and pub_ip)
            else None
        )
        if remote_st:
            rec["remote_status"] = remote_st

        # Handle Spot/Preemptible reclamation mid-run -> recover on surviving Block Volume!
        if inst_lc in _TERMINATED_STATES and (not remote_st or remote_st.get("state") != "COMPLETED"):
            _reconcile_worker_spend(spend_ledger, rec, now_epoch=now_wall, note=f"preempted:{wid}")
            _pop_post_guard_worker_launch(state, wid)
            if rec.get("attachment_ocid"):
                _poll_volume_attachment_detached(
                    oci_runner, str(rec["attachment_ocid"]), sleep_fn=sleep_fn, monotonic_fn=monotonic_fn
                )
            if vol_ocid:
                scale_block_volume_vpu(oci_runner, vol_ocid, 0)
                rec["volume_vpus_per_gb"] = 0
                _wait_for_volume_available(oci_runner, vol_ocid, sleep_fn=sleep_fn, monotonic_fn=monotonic_fn)

            recoveries = int(rec.get("preemption_recoveries", 0))
            if recoveries >= MAX_PREEMPTION_RECOVERIES:
                rec["state"] = "FAILED"
                rec["last_error"] = f"exceeded_max_preemption_recoveries:{MAX_PREEMPTION_RECOVERIES}"
                actions.append(f"preemption_cap_reached_failed_0vpu:{wid}")
                save_phase1_state(state_path, state)
                continue

            spec = spec_by_id.get(wid)
            can_recover, is_core_recovery = _can_recover_worker_now(spec, vol_ocid)
            if not can_recover or _active_worker_count(wid) >= max_workers:
                rec["state"] = "PREEMPTED_AWAITING_CAPACITY"
                rec["instance_ocid"] = ""
                rec["attachment_ocid"] = ""
                rec["last_error"] = (
                    "recovery_blocked_by_spend_or_safety_guard"
                    if not can_recover
                    else "spawns_halted_or_at_concurrency_cap"
                )
                if not can_recover:
                    actions.append(f"preempted_recovery_blocked:{wid}")
                save_phase1_state(state_path, state)
                continue

            actions.append(f"preempted_recovery:{wid}")
            if spec is not None and vol_ocid:
                def _persist_evicted_boot(b_rec: dict[str, Any]) -> None:
                    workers[wid] = {**b_rec, "preemption_recoveries": recoveries}
                    save_phase1_state(state_path, state)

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
                        existing_volume_vpus=_target_recovery_volume_vpus(rec),
                        allow_core_recovery_cutoff=is_core_recovery,
                        phase1_state=state,
                        max_ocpu_cap=disc_cap.get("max_ocpus"),
                        max_mem_cap_gbs=disc_cap.get("max_mem_gbs"),
                        preemptible_only=preemptible_only,
                        repo_root=repo_root,
                        subprocess_runner=subprocess_runner,
                        push_oauth_fn=push_oauth_fn,
                        on_bootstrapping_fn=_persist_evicted_boot,
                        sleep_fn=sleep_fn,
                        monotonic_fn=monotonic_fn,
                    )
                    recovered["preemption_recoveries"] = recoveries + 1
                    workers[wid] = recovered
                    _record_post_guard_worker_launch(state, wid, recovered)
                    actions.append(f"recovered_preemptible_worker:{wid}:{recovered['instance_ocid']}")
                    save_phase1_state(state_path, state)
                except KeyboardInterrupt:
                    _pop_post_guard_worker_launch(state, wid)
                    workers[wid] = {
                        **rec,
                        "state": "PREEMPTED_AWAITING_CAPACITY",
                        "instance_ocid": "",
                        "attachment_ocid": "",
                        "volume_ocid": vol_ocid,
                        "preemption_recoveries": recoveries,
                    }
                    save_phase1_state(state_path, state)
                    raise
                except (RuntimeError, subprocess.TimeoutExpired, OSError) as exc:
                    _pop_post_guard_worker_launch(state, wid)
                    workers[wid] = {
                        **rec,
                        "state": "PREEMPTED_AWAITING_CAPACITY",
                        "instance_ocid": "",
                        "attachment_ocid": "",
                        "volume_ocid": vol_ocid,
                        "preemption_recoveries": recoveries,
                        "last_error": redact_secret_text(str(exc))[:240],
                    }
                    save_phase1_state(state_path, state)
            continue

        # Handle failed remote worker script: capture log tail, clean unmount, terminate immediately & park volume at 0 VPU
        if remote_st and str(remote_st.get("state") or "").upper() == "FAILED":
            detail = str(remote_st.get("detail") or "worker_failed")
            if pub_ip and inst_lc not in _TERMINATED_STATES:
                try:
                    tail_res = _run_ssh(
                        pub_ip,
                        infra.ssh_private_key_path,
                        f"tail -n 40 {PHASE1_REMOTE_CACHE_DIR}/logs/phase1_worker.log 2>/dev/null || true",
                        allowed_rcs=(0, 1),
                        subprocess_runner=subprocess_runner,
                    )
                    log_tail = redact_secret_text((tail_res.stdout or "").strip())[-1500:]
                    if log_tail:
                        rec["last_error_log_tail"] = log_tail
                except Exception:  # noqa: BLE001
                    pass
                try:
                    _run_ssh(
                        pub_ip,
                        infra.ssh_private_key_path,
                        _build_unmount_volume_script(wid),
                        allowed_rcs=(0, 1),
                        subprocess_runner=subprocess_runner,
                    )
                except Exception:  # noqa: BLE001
                    pass
            if inst_ocid and inst_lc not in _TERMINATED_STATES:
                _terminate_instance_and_wait(oci_runner, inst_ocid, sleep_fn=sleep_fn, monotonic_fn=monotonic_fn)
                _reconcile_worker_spend(spend_ledger, rec, now_epoch=now_wall, note=f"failed:{wid}")
            if rec.get("attachment_ocid"):
                _poll_volume_attachment_detached(
                    oci_runner, str(rec["attachment_ocid"]), sleep_fn=sleep_fn, monotonic_fn=monotonic_fn
                )
            if vol_ocid:
                scale_block_volume_vpu(oci_runner, vol_ocid, 0)
            rec["state"] = "FAILED"
            rec["last_error"] = detail
            _pop_post_guard_worker_launch(state, wid)
            actions.append(f"failed_and_terminated_0vpu:{wid}:{detail}")
            save_phase1_state(state_path, state)
            continue

        # Handle clean completion
        if remote_st and remote_st.get("state") == "COMPLETED":
            if wid == "p0_bootstrap":
                try:
                    _run_ssh(
                        pub_ip,
                        infra.ssh_private_key_path,
                        _build_unmount_volume_script(wid),
                        allowed_rcs=(0, 1),
                        subprocess_runner=subprocess_runner,
                    )
                except (RuntimeError, subprocess.TimeoutExpired, OSError) as exc:
                    actions.append(f"warn_unmount_ssh_failed:{wid}:{redact_secret_text(str(exc))[:200]}")
                _terminate_instance_and_wait(oci_runner, inst_ocid, sleep_fn=sleep_fn, monotonic_fn=monotonic_fn)
                _reconcile_worker_spend(spend_ledger, rec, now_epoch=now_wall, note="completed:p0_bootstrap")
                if rec.get("attachment_ocid"):
                    _poll_volume_attachment_detached(
                        oci_runner, str(rec["attachment_ocid"]), sleep_fn=sleep_fn, monotonic_fn=monotonic_fn
                    )
                if vol_ocid:
                    scale_block_volume_vpu(oci_runner, vol_ocid, 0)
                rec["state"] = "COMPLETED"
                _pop_post_guard_worker_launch(state, wid)
                actions.append("completed_and_downgraded:p0_bootstrap")
                save_phase1_state(state_path, state)
            else:
                # Pull Priority-0 runs & goldens locally via checked rsync excluding mutable ledgers,
                # then union-merge per-worker checkpoint_ledger.jsonl & drive_upload_ledger.jsonl
                # strictly BEFORE unmounting or deleting/detaching the worker Block Volume!
                done_spec = spec_by_id.get(wid)
                is_scoped_partial = bool(
                    done_spec is not None and done_spec.restore_only and done_spec.arms_filter
                )
                head = state.get("head") or {}
                head_ad = str(head.get("availability_domain") or PHOENIX_ADS[0])
                head_priv = str(head.get("private_ip") or "")
                head_pub = str(head.get("public_ip") or "")
                head_ocid = str(head.get("instance_ocid") or "")
                w_ad = str(rec.get("availability_domain") or "")
                w_priv = str(rec.get("private_ip") or "")
                try:
                    _sync_remote_dir_to_local(
                        pub_ip,
                        infra.ssh_private_key_path,
                        f"{PHASE1_REMOTE_CACHE_DIR}/runs/{engine_tag}",
                        cache_root / "runs" / engine_tag,
                        excludes=HARVEST_RUNS_RSYNC_EXCLUDES,
                        subprocess_runner=subprocess_runner,
                    )
                    _pull_and_merge_worker_checkpoint_ledger(
                        pub_ip,
                        infra.ssh_private_key_path,
                        wid,
                        cache_root,
                        engine_tag,
                        merge_to_master=(not is_scoped_partial),
                        strict_ssh=True,
                        subprocess_runner=subprocess_runner,
                    )
                    if not is_scoped_partial:
                        _push_master_checkpoint_ledger_to_drive(
                            cache_root,
                            engine_tag,
                            remote=remote,
                            remote_prefix=remote_prefix,
                            rclone_config=None,
                            subprocess_runner=subprocess_runner,
                        )
                    _sync_remote_dir_to_local(
                        pub_ip,
                        infra.ssh_private_key_path,
                        f"{PHASE1_REMOTE_CACHE_DIR}/goldens",
                        cache_root / "goldens",
                        subprocess_runner=subprocess_runner,
                    )
                    _pull_and_merge_worker_upload_ledger(
                        pub_ip,
                        infra.ssh_private_key_path,
                        wid,
                        cache_root,
                        head_public_ip=head_pub,
                        sync_to_head=(subprocess_runner is subprocess.run and not oci_runner.dry_run),
                        strict_ssh=True,
                        subprocess_runner=subprocess_runner,
                    )
                except (RuntimeError, subprocess.TimeoutExpired, OSError) as exc:
                    err_msg = redact_secret_text(str(exc))[:240]
                    rec["last_handoff_warning"] = err_msg
                    actions.append(f"deferred_completion_handoff:{wid}:{err_msg}")
                    save_phase1_state(state_path, state)
                    continue
                rec.pop("last_handoff_warning", None)
                drive_archived = bool(remote_st.get("drive_archived")) and (
                    done_spec is None or bool(done_spec.skip_bulk_cram_drain)
                )

                try:
                    _run_ssh(
                        pub_ip,
                        infra.ssh_private_key_path,
                        _build_unmount_volume_script(wid),
                        allowed_rcs=(0, 1),
                        subprocess_runner=subprocess_runner,
                    )
                except (RuntimeError, subprocess.TimeoutExpired, OSError) as exc:
                    actions.append(f"warn_unmount_ssh_failed:{wid}:{redact_secret_text(str(exc))[:200]}")
                if drive_archived:
                    _terminate_instance_and_wait(oci_runner, inst_ocid, sleep_fn=sleep_fn, monotonic_fn=monotonic_fn)
                    _reconcile_worker_spend(spend_ledger, rec, now_epoch=now_wall, note=f"completed_drive:{wid}")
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
                    if subprocess_runner is subprocess.run and not oci_runner.dry_run and head_pub and vol_ocid:
                        vol_lbl = f"vt_{wid}"[:16]
                        mnt_dir = f"/mnt/media_backups/oci_volumes/{wid}"
                        mount_now_sh = (
                            "set -euo pipefail\n"
                            f"MNT={shlex.quote(mnt_dir)}\n"
                            f"LBL={shlex.quote(vol_lbl)}\n"
                            'sudo mkdir -p "$MNT"\n'
                            'if ! mountpoint -q "$MNT"; then\n'
                            '  DEV=""\n'
                            '  for _i in $(seq 1 15); do\n'
                            '    if [ -b "/dev/disk/by-label/$LBL" ]; then DEV="/dev/disk/by-label/$LBL"; break; fi\n'
                            '    sudo udevadm settle 2>/dev/null || true\n'
                            '    sleep 1\n'
                            '  done\n'
                            '  if [ -n "$DEV" ] && [ -b "$DEV" ]; then sudo mount "$DEV" "$MNT"; fi\n'
                            'fi\n'
                        )
                        try:
                            _run_ssh(
                                head_pub,
                                infra.ssh_private_key_path,
                                mount_now_sh,
                                allowed_rcs=(0, 1),
                                subprocess_runner=subprocess_runner,
                            )
                        except (RuntimeError, subprocess.TimeoutExpired, OSError) as exc:
                            actions.append(f"warn_head_mount_ssh_failed:{wid}:{redact_secret_text(str(exc))[:200]}")
                    _reconcile_worker_spend(spend_ledger, rec, now_epoch=now_wall, note=f"handed_off_same_ad:{wid}")
                    rec["state"] = "HANDED_OFF"
                    actions.append(f"handed_off_same_ad_0vpu:{wid}")
                elif (
                    head_ocid
                    and head_ad
                    and head_priv
                    and head_pub
                    and w_priv
                    and bool(head.get("enable_cross_ad_receiver"))
                ):
                    # Cross-AD 10-VPU -> 0-VPU receiver fallback on Head VM
                    rcv = transfer_cross_ad_volume_via_receiver(
                        oci_runner,
                        compartment_ocid=infra.compartment_ocid,
                        source_worker_ip=w_priv,
                        source_worker_id=wid,
                        source_volume_ocid=vol_ocid,
                        head_instance_ocid=head_ocid,
                        head_ad=head_ad,
                        head_ssh_ip=head_pub,
                        ssh_key_path=infra.ssh_private_key_path,
                        size_gbs=int(rec.get("volume_gbs") or 350),
                        pods=list(rec.get("pods") or []),
                        subprocess_runner=subprocess_runner,
                    )
                    _terminate_instance_and_wait(oci_runner, inst_ocid, sleep_fn=sleep_fn, monotonic_fn=monotonic_fn)
                    _reconcile_worker_spend(spend_ledger, rec, now_epoch=now_wall, note=f"handed_off_cross_ad:{wid}")
                    if rec.get("attachment_ocid"):
                        _poll_volume_attachment_detached(
                            oci_runner, str(rec["attachment_ocid"]), sleep_fn=sleep_fn, monotonic_fn=monotonic_fn
                        )
                    if vol_ocid:
                        _wait_for_volume_available(oci_runner, vol_ocid, sleep_fn=sleep_fn, monotonic_fn=monotonic_fn)
                        oci_runner.run_json(["bv", "volume", "delete", "--volume-id", vol_ocid, "--force"])
                    rec["receiver_volume_ocid"] = rcv.get("receiver_volume_ocid")
                    rec["state"] = "HANDED_OFF"
                    actions.append(f"handed_off_cross_ad_receiver_0vpu:{wid}")
                else:
                    # Park cross-AD volume at 0 VPU instead of overflowing Head VM's boot disk
                    _terminate_instance_and_wait(oci_runner, inst_ocid, sleep_fn=sleep_fn, monotonic_fn=monotonic_fn)
                    _reconcile_worker_spend(spend_ledger, rec, now_epoch=now_wall, note=f"handed_off_parked:{wid}")
                    if rec.get("attachment_ocid"):
                        _poll_volume_attachment_detached(
                            oci_runner, str(rec["attachment_ocid"]), sleep_fn=sleep_fn, monotonic_fn=monotonic_fn
                        )
                    if vol_ocid:
                        scale_block_volume_vpu(oci_runner, vol_ocid, 0)
                        rec["volume_vpus_per_gb"] = 0
                    rec["state"] = "HANDED_OFF"
                    actions.append(f"handed_off_parked_0vpu:{wid}")
                _pop_post_guard_worker_launch(state, wid)
                save_phase1_state(state_path, state)
        elif w_state == "RUNNING" and inst_lc == "RUNNING" and vol_ocid:
            # Auto-downgrade 20 -> 0 VPU once Plane-0 staging completes and the worker enters
            # Plane-1 compute (strictly never while `remote_status.detail` starts with `plane0_`).
            raw_vpus = rec.get("volume_vpus_per_gb", 0)
            if isinstance(raw_vpus, bool) or raw_vpus is None:
                cur_vpus = 0
            else:
                try:
                    cur_vpus = int(raw_vpus)
                except (TypeError, ValueError):
                    cur_vpus = 0
            eff_rem = remote_st if isinstance(remote_st, Mapping) else rec.get("remote_status")
            rem_detail = str(eff_rem.get("detail") or "").strip() if isinstance(eff_rem, Mapping) else ""
            if cur_vpus > 0 and _is_plane1_compute_detail(rem_detail):
                try:
                    scale_block_volume_vpu(oci_runner, vol_ocid, 0)
                except Exception as exc:  # noqa: BLE001
                    err_msg = _summarize_oci_service_error(exc)[:200]
                    rec["last_vpu_downgrade_warning"] = err_msg
                    actions.append(f"warn_plane1_vpu_downgrade_failed:{wid}:{err_msg}")
                    save_phase1_state(state_path, state)
                else:
                    rec["volume_vpus_per_gb"] = 0
                    rec.pop("last_vpu_downgrade_warning", None)
                    actions.append(f"auto_downgraded_plane1_0vpu:{wid}:{rem_detail}")
                    save_phase1_state(state_path, state)

    # 2. If Wave-0 p0_bootstrap is COMPLETED, first record zero-VM selective Arm_A completions
    #    satisfied locally by Core workers (even at max_workers) and pre-gate Unseen-SoC & selective
    #    Arm_A workers when guarded spend >= UNSEEN_SOC_CANARY_CUTOFF_USD ($165.00), then fan out
    #    up to `max_workers` parallel Preemptible Wave-1 workers respecting `depends_on`,
    #    core-completion deferral for selective Arm_A, Drive readiness, `head_ad` co-location,
    #    and halt guards.
    def _record_unseen_soc_budget_skip(wspec: Phase1WorkerSpec, guarded_spend: float) -> None:
        workers[wspec.worker_id] = {
            "worker_id": wspec.worker_id,
            "state": "COMPLETED",
            "pods": list(wspec.pods),
            "hourly_usd": 0.0,
            "preemptible": True,
            "detail": f"skipped_unseen_soc_budget_cutoff:{guarded_spend:.2f}>={UNSEEN_SOC_CANARY_CUTOFF_USD:.2f}",
            "updated_epoch": round(now_wall, 2),
        }
        actions.append(f"skipped_unseen_soc_budget_cutoff:{wspec.worker_id}")
        save_phase1_state(state_path, state)

    def _record_selective_arm_a_budget_skip(wspec: Phase1WorkerSpec, guarded_spend: float) -> None:
        workers[wspec.worker_id] = {
            "worker_id": wspec.worker_id,
            "state": "COMPLETED",
            "pods": list(wspec.pods),
            "hourly_usd": 0.0,
            "preemptible": True,
            "detail": f"skipped_selective_arm_a_budget_cutoff:{guarded_spend:.2f}>={UNSEEN_SOC_CANARY_CUTOFF_USD:.2f}",
            "updated_epoch": round(now_wall, 2),
        }
        actions.append(f"skipped_selective_arm_a_budget_cutoff:{wspec.worker_id}")
        save_phase1_state(state_path, state)

    def _record_selective_arm_a_local_completion(wspec: Phase1WorkerSpec) -> None:
        workers[wspec.worker_id] = {
            "worker_id": wspec.worker_id,
            "state": "COMPLETED",
            "pods": list(wspec.pods),
            "hourly_usd": 0.0,
            "preemptible": True,
            "detail": f"satisfied_by_core_worker:{wspec.selective_arm_a_dataset}",
            "updated_epoch": round(now_wall, 2),
        }
        actions.append(f"completed_selective_arm_a_from_core:{wspec.worker_id}")
        save_phase1_state(state_path, state)

    p0_rec = workers.get("p0_bootstrap")
    if isinstance(p0_rec, Mapping) and p0_rec.get("state") == "COMPLETED":
        guarded_spend = _current_guarded_spend_usd(state, spend_ledger, now_epoch=now_wall)
        for wspec in WAVE1_WORKER_SPECS:
            if wspec.worker_id in workers:
                continue
            if not _is_worker_dependency_satisfied(wspec, workers):
                continue
            if wspec.unseen_soc and guarded_spend >= UNSEEN_SOC_CANARY_CUTOFF_USD:
                _record_unseen_soc_budget_skip(wspec, guarded_spend)
                continue
            if wspec.selective_arm_a_dataset:
                if _is_selective_arm_a_satisfied_locally(wspec, cache_root, engine_tag):
                    _record_selective_arm_a_local_completion(wspec)
                    continue
                if guarded_spend >= UNSEEN_SOC_CANARY_CUTOFF_USD:
                    _record_selective_arm_a_budget_skip(wspec, guarded_spend)
                    continue
    live_pre_fanout_spend = _current_guarded_spend_usd(
        state,
        spend_ledger,
        now_epoch=max(now_wall, time.time()),
    )
    spawns_allowed = (not guard_blocks_spawns) and (live_pre_fanout_spend < spawn_cutoff_usd)
    if spawns_allowed and not _is_emergency_halt_active(cache_root) and isinstance(p0_rec, Mapping) and p0_rec.get("state") == "COMPLETED":
        eff_drive_probe_fn = drive_item_probe_fn
        if eff_drive_probe_fn is None:
            try:
                rclone_conf_probe = resolve_rclone_config_path(cache_root, None)
                has_live_rclone = rclone_conf_probe.is_file() and "token" in rclone_conf_probe.read_text(
                    encoding="utf-8", errors="ignore"
                )
            except Exception:  # noqa: BLE001
                has_live_rclone = False
            if has_live_rclone:
                _cached_manifest_items_by_id: dict[str, Mapping[str, Any]] | None = None

                def _default_drive_probe(target_item_ids: Sequence[str]) -> bool:
                    nonlocal _cached_manifest_items_by_id
                    if _cached_manifest_items_by_id is None:
                        raw_mf = json.loads(Path(manifest_path).read_text(encoding="utf-8"))
                        _cached_manifest_items_by_id = {
                            str(it.get("id") or ""): it
                            for it in (raw_mf.get("items") or [])
                            if isinstance(it, Mapping) and it.get("id")
                        }
                    head_obj_probe = state.get("head") if isinstance(state.get("head"), Mapping) else {}
                    return _probe_retained_items_ready_on_drive(
                        target_item_ids,
                        manifest_items_by_id=_cached_manifest_items_by_id,
                        rclone_conf=rclone_conf_probe,
                        remote=remote,
                        remote_prefix=remote_prefix,
                        state=state,
                        now_epoch=now_wall,
                        head_public_ip=str(head_obj_probe.get("public_ip") or "").strip(),
                        ssh_key_path=(
                            infra.ssh_private_key_path
                            if (subprocess_runner is subprocess.run and not oci_runner.dry_run)
                            else None
                        ),
                        subprocess_runner=subprocess_runner,
                    )

                eff_drive_probe_fn = _default_drive_probe

        head_obj = state.get("head") if isinstance(state.get("head"), Mapping) else {}
        dynamic_head_ad = str(head_obj.get("availability_domain") or "").strip() or None
        launched_this_tick = 0
        for wspec in WAVE1_WORKER_SPECS:
            if wspec.worker_id in workers:
                continue
            if not _is_worker_dependency_satisfied(wspec, workers):
                continue
            if wspec.unseen_soc:
                live_guarded_spend = _current_guarded_spend_usd(state, spend_ledger, now_epoch=now_wall)
                if live_guarded_spend >= UNSEEN_SOC_CANARY_CUTOFF_USD:
                    _record_unseen_soc_budget_skip(wspec, live_guarded_spend)
                    continue
            if wspec.selective_arm_a_dataset:
                if _is_selective_arm_a_satisfied_locally(wspec, cache_root, engine_tag):
                    _record_selective_arm_a_local_completion(wspec)
                    continue
                live_guarded_spend = _current_guarded_spend_usd(state, spend_ledger, now_epoch=now_wall)
                if live_guarded_spend >= UNSEEN_SOC_CANARY_CUTOFF_USD:
                    _record_selective_arm_a_budget_skip(wspec, live_guarded_spend)
                    continue
                if not _all_core_wave1_workers_done(workers):
                    actions.append(f"deferred_selective_arm_a_until_core_done:{wspec.worker_id}")
                    continue
            live_now_spawn = max(now_wall, time.time())
            live_spawn_spend = _current_guarded_spend_usd(state, spend_ledger, now_epoch=live_now_spawn)
            if live_spawn_spend >= spawn_cutoff_usd:
                spawns_allowed = False
                actions.append(f"wave1_spawn_blocked_by_projected_spend:{wspec.worker_id}")
                continue
            min_spawn_hourly = _min_worker_candidate_hourly_usd(wspec)
            if min_spawn_hourly > 0.0:
                prospective_spawn_spend = _current_guarded_spend_usd(
                    state,
                    spend_ledger,
                    now_epoch=live_now_spawn,
                    extra_hourly_usd=min_spawn_hourly,
                )
                if (
                    prospective_spawn_spend >= max_budget_usd
                    or round(live_spawn_spend + (min_spawn_hourly * lag_hours), 6) >= max_budget_usd
                ):
                    actions.append(f"wave1_spawn_blocked_by_prospective_budget_cap:{wspec.worker_id}")
                    continue
            if _active_worker_count() >= max_workers:
                break
            if (
                eff_drive_probe_fn is not None
                and wspec.restore_only
                and wspec.restore_retained_item_ids
                and not _is_worker_dependency_satisfied(wspec, workers, drive_item_probe_fn=eff_drive_probe_fn)
            ):
                actions.append(f"awaiting_drive_drain:{wspec.worker_id}")
                continue
            if _is_emergency_halt_active(cache_root):
                actions.append("emergency_halt_flag_mid_fanout")
                break
            if launched_this_tick > 0:
                sleep_fn(PHASE1_INTER_CANDIDATE_SLEEP_SEC)
            def _persist_wave1_boot(b_rec: dict[str, Any]) -> None:
                workers[wspec.worker_id] = b_rec
                save_phase1_state(state_path, state)

            try:
                coloc_ad = dynamic_head_ad if (dynamic_head_ad and not wspec.restore_only) else None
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
                    preferred_ad_override=coloc_ad,
                    prefer_same_ad=(not wspec.restore_only),
                    phase1_state=state,
                    max_ocpu_cap=disc_cap.get("max_ocpus"),
                    max_mem_cap_gbs=disc_cap.get("max_mem_gbs"),
                    preemptible_only=preemptible_only,
                    repo_root=repo_root,
                    subprocess_runner=subprocess_runner,
                    push_oauth_fn=push_oauth_fn,
                    on_bootstrapping_fn=_persist_wave1_boot,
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
                _record_post_guard_worker_launch(state, wspec.worker_id, w_rec)
                launched_this_tick += 1
                actions.append(
                    f"launched_wave1_preemptible:{wspec.worker_id}:{w_rec['shape']}@{w_rec['availability_domain']}({w_rec['ocpus']}ocpu)"
                )
                save_phase1_state(state_path, state)
            except KeyboardInterrupt:
                workers.pop(wspec.worker_id, None)
                _pop_post_guard_worker_launch(state, wspec.worker_id)
                save_phase1_state(state_path, state)
                raise
            except (RuntimeError, subprocess.TimeoutExpired, OSError) as exc:
                workers.pop(wspec.worker_id, None)
                _pop_post_guard_worker_launch(state, wspec.worker_id)
                save_phase1_state(state_path, state)
                actions.append(f"wave1_launch_deferred:{wspec.worker_id}:{_summarize_oci_service_error(exc)[:200]}")

    # 3 & 4. Gate off obsolete blocking local Pod P1 + WAITING_GATE_G broadcast when w00_p1_ablator
    #        + pre-locked gate_g_locked.json are active.
    gate_lock_file = cache_root / "logs" / "gate_g_locked.json"
    if gate_lock_file.is_file() and not state.get("gate_g_locked"):
        state["gate_g_locked"] = True
    has_w00_ablator = any(s.worker_id == "w00_p1_ablator" for s in WAVE1_WORKER_SPECS)
    has_prelocked_gate_g = bool(state.get("gate_g_locked")) or gate_lock_file.is_file()
    legacy_local_p1_enabled = not (has_w00_ablator and has_prelocked_gate_g)

    w1_rec = workers.get("w01_pilot") or workers.get("w1_pilot")
    if (
        legacy_local_p1_enabled
        and isinstance(w1_rec, Mapping)
        and isinstance(w1_rec.get("remote_status"), Mapping)
        and w1_rec["remote_status"].get("p1_tail_uploaded")
        and not state.get("local_p1_plane1_done")
    ):
        conf_p = resolve_rclone_config_path(cache_root)
        rc_bin = _resolve_rclone_bin()
        pfx = remote_prefix.strip("/")
        try:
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
                save_phase1_state(state_path, state)
        except (subprocess.TimeoutExpired, OSError) as exc:
            actions.append(f"warn_local_p1_deferred:{redact_secret_text(str(exc))[:200]}")

    if legacy_local_p1_enabled and not state.get("gate_g_locked") and state.get("local_p1_plane1_done"):
        if (
            isinstance(w1_rec, Mapping)
            and isinstance(w1_rec.get("remote_status"), Mapping)
            and w1_rec["remote_status"].get("pilot_p2_p3_completed")
            and w1_rec.get("public_ip")
        ):
            try:
                _sync_remote_dir_to_local(
                    str(w1_rec["public_ip"]),
                    infra.ssh_private_key_path,
                    f"{PHASE1_REMOTE_CACHE_DIR}/runs/{engine_tag}",
                    cache_root / "runs" / engine_tag,
                    excludes=HARVEST_RUNS_RSYNC_EXCLUDES,
                    subprocess_runner=subprocess_runner,
                )
            except (RuntimeError, subprocess.TimeoutExpired, OSError) as exc:
                actions.append(f"warn_gate_g_sync_deferred:{redact_secret_text(str(exc))[:200]}")
            else:
                _pull_and_merge_worker_checkpoint_ledger(
                    str(w1_rec["public_ip"]),
                    infra.ssh_private_key_path,
                    str(w1_rec.get("worker_id") or "w01_pilot"),
                    cache_root,
                    engine_tag,
                    subprocess_runner=subprocess_runner,
                )
                ledger_p = CheckpointLedger(cache_root / "runs" / engine_tag / "checkpoint_ledger.jsonl")
                if all(is_pod_completed_and_harvested(ledger_p, p) for p in PILOT_PODS):
                    gate_lock = assert_pilot_gate_g_locked(cache_root, ledger_p)
                    _atomic_write_json(gate_lock_file, gate_lock)
                    for wid, rec in workers.items():
                        if wid != "p0_bootstrap" and rec.get("public_ip") and rec.get("state") in ("RUNNING", "WAITING_GATE_G"):
                            try:
                                _run_ssh(
                                    str(rec["public_ip"]),
                                    infra.ssh_private_key_path,
                                    f"cat > {PHASE1_REMOTE_CACHE_DIR}/logs/gate_g_locked.json",
                                    input_text=gate_lock_file.read_text(encoding="utf-8"),
                                    subprocess_runner=subprocess_runner,
                                )
                            except (RuntimeError, subprocess.TimeoutExpired, OSError) as exc:
                                actions.append(
                                    f"warn_gate_g_broadcast_ssh_failed:{wid}:{redact_secret_text(str(exc))[:200]}"
                                )
                    state["gate_g_locked"] = True
                    actions.append("gate_g_locked_and_broadcast")
                    save_phase1_state(state_path, state)

    # 5. Global Plane 2A once all P1..P10b are COMPLETED && HARVESTED AND all Wave-1 workers (including w12..w17 SoC) finished
    all_wave1_done = all(
        str((workers.get(s.worker_id) or {}).get("state") or "").upper() in ("COMPLETED", "HANDED_OFF")
        for s in WAVE1_WORKER_SPECS
    )
    if not state.get("global_plane2a_done") and all_wave1_done:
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
            save_phase1_state(state_path, state)

    # 6. Auto-terminate paid On-Demand Head VM ($0.038/hr -> $0.00/hr) once Phase 1 + archiving are 100% finished;
    #    NEVER terminate Always-Free `VM.Standard.A1.Flex` Head!
    if state.get("global_plane2a_done"):
        head = state.get("head") if isinstance(state.get("head"), dict) else {}
        head_ocid = str(head.get("instance_ocid") or "").strip()
        head_state = str(head.get("state") or "RUNNING").upper()
        head_shape = str(head.get("shape") or "").strip()
        if head_ocid and head_shape != "VM.Standard.A1.Flex" and head_state not in _TERMINATED_STATES and all_wave1_done:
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
                _reconcile_worker_spend(spend_ledger, head, now_epoch=now_wall, note="auto_terminated_head")
                head["state"] = "TERMINATED"
                state["head"] = head
                actions.append("auto_terminated_on_demand_head_zero_burn")

    # Sync intra-VCN read-only credentials across active fleet & drain head whenever peer membership changes
    if subprocess_runner is subprocess.run and not oci_runner.dry_run:
        head_rec = state.get("head") if isinstance(state.get("head"), Mapping) else {}
        head_pub = str(head_rec.get("public_ip") or "").strip()
        head_priv = str(head_rec.get("private_ip") or "").strip()
        active_targets: list[tuple[str, str]] = []
        active_privs: list[str] = []
        for _wrec in workers.values():
            if not isinstance(_wrec, Mapping):
                continue
            if str(_wrec.get("state") or "").upper() in ("BOOTSTRAPPING", "RUNNING", "WAITING_GATE_G"):
                _wpub = str(_wrec.get("public_ip") or "").strip()
                _wpriv = str(_wrec.get("private_ip") or "").strip()
                if _wpub:
                    active_targets.append((str(_wrec.get("worker_id") or ""), _wpub))
                if _wpriv and _wpriv not in active_privs:
                    active_privs.append(_wpriv)
        if head_pub and str(head_rec.get("state") or "RUNNING").upper() not in _TERMINATED_STATES:
            active_targets.insert(0, ("head", head_pub))
        peer_sig = json.dumps(
            {"head": head_priv, "peers": sorted(active_privs), "targets": sorted(t[0] for t in active_targets)},
            sort_keys=True,
        )
        if active_targets and state.get("vcn_peer_sync_signature") != peer_sig:
            all_synced = True
            for _label, _t_ip in active_targets:
                try:
                    sync_vcn_ro_credentials_to_vm(
                        _t_ip,
                        infra.ssh_private_key_path,
                        cache_root,
                        active_privs,
                        head_private_ip=head_priv,
                    )
                except Exception:  # noqa: BLE001
                    all_synced = False
            if all_synced:
                state["vcn_peer_sync_signature"] = peer_sig
                actions.append(f"synced_vcn_ro_peers:{len(active_targets)}")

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
