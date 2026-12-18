#!/usr/bin/env python3
"""
OCI Co-Located Phase-1 / Phase-2 Pod Orchestrator for the VarDictRust clinical-v2-study.

Responsibilities:
- Day 0-1 `P0` + `scratch/g4` bootstrapper (`4` reference FASTAs + BWA/HISAT2/RTG-SDF indexes,
  `350` `P0` Tier-0 static truths, `P0` `INPLACE_SYMLINK` truths/BEDs, `P3_C08D4_HG002_2x250_bam`
  public GIAB S3 resolution, and Gate G fixtures, remapping `manifest["references"]` away from
  home-only `scratch/g4`).
- Retention-coupled pod affinity wave planner (`P1` local `Plane 1` + `Gate G`; OCI chains
  `P1_tail->P2->P3->P4a`, `P4b`, `P5a->P5b`, `P6a->P6b`, `P7`, `P8a..P10b`).
- Deterministic `PHX-AD-1`-first shape/AD placement (`E5 -> E3 -> Standard3`, Preemptible -> OD,
  `preemption_preserve_boot_volume=False`).
- Causal `Option 3A` `Stage-1 Gate G` lock verifier (`perf_budget_issue185/perf_budget_result.json`
  with `perf_budget_passed is True`, live binary provenance `!= schema_smoke_default`, and
  `P1..P3` `COMPLETED && HARVESTED`).
- `chr22` CPU cost canary for unseen `Arm SoC` (`DeepSomatic:v1.11.0`, `ClairS:v0.4.1`) strictly
  confined to `UNSEEN_SOC_PODS = ("P6a", "P6b", "P7")` (`COLO829`, `Hs578T`; NEVER germline `P4a`).
- Concrete non-stub single-pod worker (`Plane 0` -> `Plane 1` -> `G1-G4` harvest to
  `$CACHE_DIR/goldens/<pod_id>`, writing `COMPLETED` and `HARVESTED` ledger markers, with ZERO
  per-pod `plane2a_claim_shards`).
- Pre-termination private-VCN (`10.42.*`) cross-AD sync (`AD-2/3 -> PHX-AD-1`) before terminating
  with `--preserve-boot-volume false --force --wait-for-state TERMINATED` and deleting source
  volumes, or direct `PHX-AD-1` `20 -> 0 VPU` downgrade.
- Single global post-`Plane 1` `Plane 2A` (`C01..C18`) planner/runner writing version-isolated
  claim shards into `$CACHE_DIR/runs/<engine_tag>/shards/` after all `P1..P10b` complete.
"""

from __future__ import annotations

import argparse
import dataclasses
from dataclasses import dataclass
import ipaddress
import json
import math
import os
from pathlib import Path, PurePosixPath
import re
import subprocess
import sys
import time
from typing import Any, Callable, Literal, Mapping, Sequence

_STUDY_DIR = Path(__file__).resolve().parent.parent
if str(_STUDY_DIR) not in sys.path:
    sys.path.insert(0, str(_STUDY_DIR))

from lib._conveyor import (  # noqa: E402
    DEFAULT_CACHE_DIR,
    DEFAULT_MANIFEST,
    REPO_ROOT,
    VALID_PODS,
    pod_sort_key,
    read_mem_available_bytes,
    resolve_cache_paths,
    validate_media_backups_path,
)
from lib.caller_arms import (  # noqa: E402
    ArmInvocation,
    DEFAULT_CONTIG_SPAN_BY_REF,
    build_arm_invocations,
    resolve_run_layout,
    seed_baseline_summaries,
    validate_engine_tag,
)
from lib.cohort_stager import (  # noqa: E402
    DEFAULT_CLAIMS_MATRIX,
    CohortRow,
    DriveArchiveMode,
    VALID_DRIVE_ARCHIVE_MODES,
    compute_pod_peak_bytes,
    evict_pod,
    is_pod_completed_and_harvested,
    load_claims_matrix,
    materialize_pod,
    record_pod_completed,
    record_pod_harvested,
    resolve_cohort_items,
    validate_sq_m5_preflight,
)
from lib.drive_archive import (  # noqa: E402
    DEFAULT_RCLONE_REMOTE,
    DEFAULT_REMOTE_PREFIX,
    _remap_references_for_staging,
    classify_item_prep_tier,
)
from lib import engine_introspector as _engine_introspector  # noqa: E402
from lib.golden_fixture_harvester import (  # noqa: E402
    HarvestCase,
    harvest_pod_goldens_and_fixtures,
)
from lib.modal_plane0_burst import (  # noqa: E402
    _detect_live_local_exclusions,
    _fetch_host_remote_preindex,
    cloud_unthrottled_qos_probe,
)
from lib.oci_control_plane import (  # noqa: E402
    OCI_SHAPE_PRICING,
    PHOENIX_ADS,
    SPAWN_CUTOFF_OCI_USD,
    OciCliRunner,
    OciInfraManifest,
    OciSpendLedger,
    compute_block_volume_cost_usd,
    compute_vm_hourly_usd,
    scale_block_volume_vpu,
)
from lib.oci_vm_bootstrap import (  # noqa: E402
    PINNED_OCI_CONTAINER_IMAGES,
    push_rclone_conf_and_ledgers_to_vm_tmpfs,
    render_worker_cloud_init,
)
from lib.resource_governor import CheckpointLedger  # noqa: E402
from lib.run_claim_shard import precompute_claim_shard  # noqa: E402

introspect_engine = getattr(
    _engine_introspector,
    "introspect_engine",
    _engine_introspector.introspect_main_head,
)

PILOT_PODS: tuple[str, ...] = ("P1", "P2", "P3")
ALL_COMPUTE_PODS: tuple[str, ...] = (
    "P1",
    "P2",
    "P3",
    "P4a",
    "P4b",
    "P5a",
    "P5b",
    "P6a",
    "P6b",
    "P7",
    "P8a",
    "P8b",
    "P8c",
    "P9",
    "P10a",
    "P10b",
)
RETENTION_AFFINITY_CHAINS: tuple[tuple[str, ...], ...] = (
    ("P1_tail", "P2", "P3", "P4a"),
    ("P4b",),
    ("P5a", "P5b"),
    ("P6a", "P6b"),
    ("P7",),
    ("P8a",),
    ("P8b",),
    ("P8c",),
    ("P9",),
    ("P10a",),
    ("P10b",),
)
UNSEEN_SOC_PODS: tuple[str, ...] = ("P6a", "P6b", "P7")
UNSEEN_SOC_TARGETS: tuple[str, ...] = ("COLO829", "Hs578T")
UNSEEN_SOC_CALLERS: tuple[str, ...] = ("DeepSomatic:v1.11.0", "ClairS:v0.4.1")
ALL_CLAIM_IDS: tuple[str, ...] = tuple(f"C{i:02d}" for i in range(1, 19))

_OCI_VCN_NETWORK = ipaddress.ip_network("10.42.0.0/16")

# GRCh38 primary autosome (chr1..chr22) vs chr22 & 320 Mb representative WGS stratum spans
_GRCH38_AUTOSOME_BP: float = 3_088_269_832.0
_GRCH38_CHR22_BP: float = 50_818_468.0
_WGS_REPRESENTATIVE_STRATUM_BP: float = 320_000_000.0
_WGS_REPRESENTATIVE_CONTIGS: str = "chr1,chr21,chr22"

_HG002_2X250_GIAB_S3_URLS: dict[str, tuple[str, ...]] = {
    "P3_C08D4_HG002_2x250_bam": (
        "https://giab.s3.amazonaws.com/data/AshkenazimTrio/HG002_NA24385_son/NIST_Illumina_2x250bps/novoalign_bams/HG002.GRCh38.2x250.bam",
        "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data/AshkenazimTrio/HG002_NA24385_son/NIST_Illumina_2x250bps/novoalign_bams/HG002.GRCh38.2x250.bam",
    ),
    "P3_C08D4_HG002_2x250_bai": (
        "https://giab.s3.amazonaws.com/data/AshkenazimTrio/HG002_NA24385_son/NIST_Illumina_2x250bps/novoalign_bams/HG002.GRCh38.2x250.bam.bai",
        "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data/AshkenazimTrio/HG002_NA24385_son/NIST_Illumina_2x250bps/novoalign_bams/HG002.GRCh38.2x250.bam.bai",
    ),
}

_CANDIDATE_X86_SHAPES: tuple[tuple[str, int, int], ...] = (
    ("VM.Standard.E5.Flex", 13, 104),
    ("VM.Standard.E3.Flex", 16, 96),
    ("VM.Standard3.Flex", 10, 96),
)


# ---------------------------------------------------------------------------
# Dataclasses
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class P0BootstrapPlan:
    """Day 0-1 OCI P0 + scratch/g4 reference, static truth, and HG002 S3 bootstrap plan."""

    oci_cache_dir: Path
    oci_prestage_dir: Path
    reference_fasta_ids: tuple[str, ...]
    remapped_references: dict[str, dict[str, Any]]
    reference_index_plan: dict[str, dict[str, Any]]
    p0_tier0_static_items: list[dict[str, Any]]
    p0_prepped_static_items: list[dict[str, Any]]
    p0_inplace_symlink_items: list[dict[str, Any]]
    hg002_s3_items: list[dict[str, Any]]
    gate_g_fixtures: list[dict[str, Any]]
    p0_static_total_bytes: int

    def to_dict(self) -> dict[str, Any]:
        return {
            "oci_cache_dir": str(self.oci_cache_dir),
            "oci_prestage_dir": str(self.oci_prestage_dir),
            "reference_fasta_ids": list(self.reference_fasta_ids),
            "remapped_references": self.remapped_references,
            "reference_index_plan": self.reference_index_plan,
            "p0_tier0_static_count": len(self.p0_tier0_static_items),
            "p0_prepped_static_count": len(self.p0_prepped_static_items),
            "p0_inplace_symlink_count": len(self.p0_inplace_symlink_items),
            "hg002_s3_items": self.hg002_s3_items,
            "gate_g_fixtures": self.gate_g_fixtures,
            "p0_static_total_bytes": self.p0_static_total_bytes,
        }


@dataclass(frozen=True)
class ShapePlacementCandidate:
    """Deterministic OCI compute shape + AD placement candidate."""

    shape: str
    availability_domain: str
    ocpus: int
    memory_gbs: int
    preemptible: bool
    hourly_usd: float
    preemption_preserve_boot_volume: bool = False
    arch: str = "x86_64"

    def to_oci_preemption_config(self) -> dict[str, Any] | None:
        if not self.preemptible:
            return None
        return {
            "type": "TERMINATE",
            "preserveBootVolume": False,
        }

    def to_dict(self) -> dict[str, Any]:
        return dataclasses.asdict(self)


@dataclass(frozen=True)
class OciAffinityWave:
    """Retention-coupled pod chain scheduled together on a single 20-VPU OCI Block Volume."""

    chain_id: str
    pods: tuple[str, ...]
    requires_gate_g_lock: bool
    includes_unseen_soc: bool
    pending_items_count: int
    total_dest_bytes: int
    peak_volume_gbs: int
    estimated_compute_hours: float
    estimated_preemptible_usd: float
    estimated_ondemand_usd: float
    placement_candidates: tuple[ShapePlacementCandidate, ...]

    def to_dict(self) -> dict[str, Any]:
        return {
            "chain_id": self.chain_id,
            "pods": list(self.pods),
            "requires_gate_g_lock": self.requires_gate_g_lock,
            "includes_unseen_soc": self.includes_unseen_soc,
            "pending_items_count": self.pending_items_count,
            "total_dest_bytes": self.total_dest_bytes,
            "peak_volume_gbs": self.peak_volume_gbs,
            "estimated_compute_hours": self.estimated_compute_hours,
            "estimated_preemptible_usd": self.estimated_preemptible_usd,
            "estimated_ondemand_usd": self.estimated_ondemand_usd,
            "primary_placement": self.placement_candidates[0].to_dict() if self.placement_candidates else None,
        }


@dataclass(frozen=True)
class OciPhase1Plan:
    """Side-effect-free Phase-1 retention-affinity execution and budget plan."""

    manifest_path: Path
    cache_dir: Path
    local_p1_plane1: bool
    local_pods: tuple[str, ...]
    waves: tuple[OciAffinityWave, ...]
    current_spent_usd: float
    projected_preemptible_added_usd: float
    projected_ondemand_added_usd: float
    projected_preemptible_total_usd: float
    projected_ondemand_total_usd: float
    within_spawn_cutoff: bool
    spawn_cutoff_usd: float
    max_budget_usd: float
    gcp_burst: str = "off"

    def to_dict(self) -> dict[str, Any]:
        return {
            "manifest_path": str(self.manifest_path),
            "cache_dir": str(self.cache_dir),
            "local_p1_plane1": self.local_p1_plane1,
            "local_pods": list(self.local_pods),
            "waves": [w.to_dict() for w in self.waves],
            "current_spent_usd": self.current_spent_usd,
            "projected_preemptible_added_usd": self.projected_preemptible_added_usd,
            "projected_ondemand_added_usd": self.projected_ondemand_added_usd,
            "projected_preemptible_total_usd": self.projected_preemptible_total_usd,
            "projected_ondemand_total_usd": self.projected_ondemand_total_usd,
            "within_spawn_cutoff": self.within_spawn_cutoff,
            "spawn_cutoff_usd": self.spawn_cutoff_usd,
            "max_budget_usd": self.max_budget_usd,
            "gcp_burst": self.gcp_burst,
        }


@dataclass(frozen=True)
class UnseenSocCanaryDecision:
    """chr22 CPU cost canary ruling for DeepSomatic v1.11.0 + ClairS v0.4.1 on P6a/P6b/P7."""

    selected_mode: Literal["full_autosome_oci", "stratum_320mb_oci"]
    approved_full_autosome: bool
    gcp_burst: str
    opt_in_alternative: str | None
    chr22_elapsed_sec: float
    pair_count: int
    vm_hourly_usd: float
    current_spent_usd: float
    projected_full_autosome_added_usd: float
    projected_full_autosome_total_usd: float
    projected_stratum_320mb_added_usd: float
    spawn_cutoff_usd: float
    pods: tuple[str, ...] = UNSEEN_SOC_PODS
    targets: tuple[str, ...] = UNSEEN_SOC_TARGETS
    callers: tuple[str, ...] = UNSEEN_SOC_CALLERS

    def to_dict(self) -> dict[str, Any]:
        return dataclasses.asdict(self)


@dataclass(frozen=True)
class ColocatedPodExecutionPlan:
    """Co-located Plane 0 + Plane 1 + G1-G4 harvest execution plan for a single pod (no Plane 2A)."""

    pod_id: str
    manifest_path: Path
    cache_dir: Path
    engine_tag: str
    vardictrust_bin: Path
    run_root: Path
    calls_dir: Path
    stats_dir: Path
    results_dir: Path
    soc_dir: Path
    goldens_out_dir: Path
    stages: tuple[str, ...]
    pod_items: tuple[dict[str, Any], ...]
    remapped_references: dict[str, dict[str, Any]]
    arm_invocations: tuple[ArmInvocation, ...]
    unseen_soc_enabled: bool
    unseen_soc_mode: Literal["full_autosome_oci", "stratum_320mb_oci"]
    unseen_soc_invocations: tuple[ArmInvocation, ...]
    gate_g_bin: Path | None
    gate_g_mask: str | None
    available_presets: tuple[str, ...] | None
    arm_a_wgs_stratum: str
    drive_archive: DriveArchiveMode = "off"
    rclone_remote: str = DEFAULT_RCLONE_REMOTE
    baseline_results_dir: Path | None = None

    def to_dict(self) -> dict[str, Any]:
        return {
            "pod_id": self.pod_id,
            "manifest_path": str(self.manifest_path),
            "cache_dir": str(self.cache_dir),
            "engine_tag": self.engine_tag,
            "vardictrust_bin": str(self.vardictrust_bin),
            "run_root": str(self.run_root),
            "results_dir": str(self.results_dir),
            "goldens_out_dir": str(self.goldens_out_dir),
            "stages": list(self.stages),
            "pod_items_count": len(self.pod_items),
            "arm_invocation_count": len(self.arm_invocations),
            "unseen_soc_enabled": self.unseen_soc_enabled,
            "unseen_soc_mode": self.unseen_soc_mode,
            "unseen_soc_invocation_count": len(self.unseen_soc_invocations),
            "gate_g_bin": str(self.gate_g_bin) if self.gate_g_bin else None,
            "gate_g_mask": self.gate_g_mask,
            "available_presets": list(self.available_presets) if self.available_presets is not None else None,
            "arm_a_wgs_stratum": self.arm_a_wgs_stratum,
            "drive_archive": self.drive_archive,
        }


@dataclass(frozen=True)
class GlobalPlane2APlan:
    """Single global post-Plane-1 Plane 2A execution plan writing 18 claim shards to $RUN_ROOT/shards."""

    engine_tag: str
    cache_dir: Path
    run_root: Path
    results_dir: Path
    shards_dir: Path
    claim_ids: tuple[str, ...]
    verified_pods: tuple[str, ...]
    expected_digest_paths: tuple[Path, ...]

    def to_dict(self) -> dict[str, Any]:
        return {
            "engine_tag": self.engine_tag,
            "cache_dir": str(self.cache_dir),
            "run_root": str(self.run_root),
            "results_dir": str(self.results_dir),
            "shards_dir": str(self.shards_dir),
            "claim_ids": list(self.claim_ids),
            "verified_pods": list(self.verified_pods),
            "expected_digest_paths": [str(p) for p in self.expected_digest_paths],
        }


# ---------------------------------------------------------------------------
# Internal Helpers
# ---------------------------------------------------------------------------


def _resolve_dest_under_prestage(dest_rel: str, prestage_dir: Path) -> Path:
    cleaned = dest_rel[len("prestage/") :] if dest_rel.startswith("prestage/") else dest_rel
    rel_posix = PurePosixPath(cleaned)
    if rel_posix.is_absolute() or ".." in rel_posix.parts or not rel_posix.parts:
        raise ValueError(f"Unsafe manifest dest path: {dest_rel!r}")
    return prestage_dir.joinpath(*rel_posix.parts)


def _lexical_remap_under_prestage(raw_path: str, old_prestage: Path, new_prestage: Path) -> str:
    if not raw_path:
        return raw_path
    abs_raw = PurePosixPath(os.path.abspath(raw_path))
    abs_old = PurePosixPath(os.path.abspath(str(old_prestage)))
    try:
        rel = abs_raw.relative_to(abs_old)
        return str(new_prestage.joinpath(*rel.parts))
    except ValueError:
        return raw_path


def _remap_and_sanitize_oci_references(
    raw_references: Mapping[str, Any],
    oci_prestage_dir: Path,
) -> dict[str, dict[str, Any]]:
    """
    Remap manifest["references"] into `<oci_cache_dir>/prestage` via `_remap_references_for_staging`
    (falling back to lexical non-dereferencing prefix remap when home-host FASTAs are INPLACE_SYMLINKs)
    and rewrite any residual home-host `scratch/g4` `bwa_prefix` onto the staged `fasta_path`.
    """
    default_prestage = Path(DEFAULT_CACHE_DIR) / "prestage"
    remapped_raw = _remap_references_for_staging(
        raw_references,
        default_prestage,
        oci_prestage_dir,
    )
    sanitized: dict[str, dict[str, Any]] = {}
    prestage_prefix = str(oci_prestage_dir)
    for ref_id, cfg in remapped_raw.items():
        if not isinstance(cfg, Mapping):
            continue
        entry = dict(cfg)
        for key in ("fasta_path", "bwa_prefix", "hisat2_prefix"):
            val = str(entry.get(key) or "")
            if val and not val.startswith(prestage_prefix):
                entry[key] = _lexical_remap_under_prestage(val, default_prestage, oci_prestage_dir)
        fa_path = str(entry.get("fasta_path") or "")
        bwa_pref = str(entry.get("bwa_prefix") or "")
        if fa_path and (not bwa_pref or "/scratch/g4/" in bwa_pref or not bwa_pref.startswith(prestage_prefix)):
            entry["bwa_prefix"] = fa_path
        hs_pref = str(entry.get("hisat2_prefix") or "")
        if hs_pref and not hs_pref.startswith(prestage_prefix):
            entry["hisat2_prefix"] = str(
                oci_prestage_dir / "static" / "ref" / "hisat2" / "grch38_snp_tran" / "genome_snp_tran"
            )
        sanitized[str(ref_id)] = entry
    return sanitized


def _resolve_default_vardictrust_bin(study_root: Path, explicit: Path | str | None = None) -> Path:
    if explicit is not None and str(explicit).strip():
        return Path(explicit)
    for cand in (
        study_root / "cargo-target" / "release" / "vardictrust",
        Path(DEFAULT_CACHE_DIR) / "cargo-target" / "release" / "vardictrust",
        REPO_ROOT / "target" / "release" / "vardictrust",
        _engine_introspector.READONLY_FALLBACK_BIN,
    ):
        if cand.is_file():
            return cand
    return study_root / "cargo-target" / "release" / "vardictrust"


def _is_pod_completed_in_ledger(ledger: CheckpointLedger, pod_id: str) -> bool:
    """Return True iff CheckpointLedger records durable COMPLETED status for pod_id."""
    completed = False
    neg_statuses = {"failed", "fail", "error", "running", "pending", "aborted", "cancelled", "false"}
    for entry in ledger.load_entries():
        entry_pod = entry.get("pod_id")
        entry_key = str(entry.get("key") or "")
        matches_pod = entry_pod == pod_id or entry_key in {
            pod_id,
            f"pod:{pod_id}",
            f"pod:{pod_id}:completed",
            f"{pod_id}:COMPLETED",
        }
        if not matches_pod:
            continue
        status_raw = str(entry.get("status") or "").strip().lower()
        phase_raw = str(entry.get("phase") or entry.get("stage") or "").strip().upper()
        state_raw = str(entry.get("state") or "").strip().upper()
        if "completed" in entry and entry["completed"] is not None:
            completed = bool(entry["completed"])
        elif (
            phase_raw == "COMPLETED"
            or status_raw == "completed"
            or state_raw in {"COMPLETED", "COMPLETED_AND_HARVESTED"}
            or entry_key.lower() == f"pod:{pod_id.lower()}:completed"
        ):
            completed = status_raw not in neg_statuses
    return completed


def _assert_private_vcn_ip(ip_str: str, *, label: str) -> str:
    cleaned = str(ip_str or "").strip()
    if not cleaned:
        raise ValueError(f"{label} must be a non-empty private VCN IP in 10.42.0.0/16 (10.42.*)")
    try:
        parsed = ipaddress.ip_address(cleaned)
    except ValueError as exc:
        raise ValueError(f"{label} {cleaned!r} is not a valid IPv4 address in 10.42.*") from exc
    if parsed not in _OCI_VCN_NETWORK:
        raise ValueError(
            f"{label} {cleaned!r} must reside strictly inside private VCN 10.42.0.0/16 (10.42.*); "
            "public/external IPs are forbidden to prevent Internet Hairpin egress billing"
        )
    return cleaned


# ---------------------------------------------------------------------------
# Public Orchestrator Functions (Task O3)
# ---------------------------------------------------------------------------


def plan_p0_and_scratch_g4_bootstrap(
    manifest_path: Path | str,
    oci_cache_dir: Path | str,
) -> P0BootstrapPlan:
    """
    Build the Day 0-1 P0 + scratch/g4 bootstrap plan covering all 4 reference FASTAs +
    BWA/HISAT2/RTG-SDF indexes, all 350 P0 Tier-0 static truths (~24.7 GiB), all P0
    INPLACE_SYMLINK truths/BEDs, P3_C08D4_HG002_2x250_bam from public GIAB S3, and Gate G
    VarDictJava fixtures, remapping manifest["references"] away from home-only scratch/g4.
    """
    oci_study_root, oci_prestage = resolve_cache_paths(oci_cache_dir)
    manifest = json.loads(Path(manifest_path).read_text(encoding="utf-8"))

    raw_refs = manifest.get("references") or {}
    remapped_refs = _remap_and_sanitize_oci_references(raw_refs, oci_prestage)
    ref_ids = tuple(remapped_refs.keys())

    ref_index_plan: dict[str, dict[str, Any]] = {}
    for ref_id, cfg in remapped_refs.items():
        fa_p = Path(str(cfg["fasta_path"]))
        bwa_p = Path(str(cfg["bwa_prefix"]))
        hs_raw = str(cfg.get("hisat2_prefix") or "")
        ref_index_plan[ref_id] = {
            "fasta_path": str(fa_p),
            "fai_path": f"{fa_p}.fai",
            "dict_path": str(fa_p.with_suffix(".dict")),
            "bwa_prefix": str(bwa_p),
            "bwa_sidecars": [f"{bwa_p}{ext}" for ext in (".amb", ".ann", ".bwt", ".pac", ".sa")],
            "hisat2_prefix": hs_raw,
            "hisat2_shards": [f"{hs_raw}.{i}.ht2" for i in range(1, 9)] if hs_raw else [],
            "rtg_sdf_dir": f"{fa_p}.sdf",
        }

    p0_tier0: list[dict[str, Any]] = []
    p0_prepped: list[dict[str, Any]] = []
    p0_symlinks: list[dict[str, Any]] = []
    hg002_s3: list[dict[str, Any]] = []

    for raw_it in manifest.get("items") or []:
        it = dict(raw_it)
        pod_id = str(it.get("pod_id") or "")
        iid = str(it.get("id") or "")
        recipe = str(it.get("transform_recipe") or "")

        if iid in _HG002_2X250_GIAB_S3_URLS:
            resolved_hg002 = dict(it)
            resolved_hg002["urls"] = list(_HG002_2X250_GIAB_S3_URLS[iid])
            resolved_hg002["oci_staged_dest"] = str(
                _resolve_dest_under_prestage(str(it["dest"]), oci_prestage)
            )
            resolved_hg002["bootstrap_source"] = "giab_public_s3"
            hg002_s3.append(resolved_hg002)
            continue

        if pod_id != "P0":
            continue

        it["oci_staged_dest"] = (
            str(_resolve_dest_under_prestage(str(it["dest"]), oci_prestage)) if it.get("dest") else ""
        )
        if recipe == "INPLACE_SYMLINK":
            p0_symlinks.append(it)
        if classify_item_prep_tier(it) == 0:
            p0_tier0.append(it)
        else:
            p0_prepped.append(it)

    p0_static_bytes = sum(
        max(0, int(it.get("est_dest_bytes") or 0)) for it in p0_tier0
    )

    gate_g_dir = validate_media_backups_path(oci_study_root / "gate_g_fixtures", label="gate_g_fixtures")
    gate_g_fixtures = [
        {
            "id": "gate_g_vardictjava_micro_integration",
            "source_dir": str(REPO_ROOT / "VarDictJava" / "tests" / "integration"),
            "golden_dir": str(REPO_ROOT / "golden"),
            "oci_staged_dir": str(gate_g_dir),
        }
    ]

    return P0BootstrapPlan(
        oci_cache_dir=oci_study_root,
        oci_prestage_dir=oci_prestage,
        reference_fasta_ids=ref_ids,
        remapped_references=remapped_refs,
        reference_index_plan=ref_index_plan,
        p0_tier0_static_items=p0_tier0,
        p0_prepped_static_items=p0_prepped,
        p0_inplace_symlink_items=p0_symlinks,
        hg002_s3_items=hg002_s3,
        gate_g_fixtures=gate_g_fixtures,
        p0_static_total_bytes=p0_static_bytes,
    )


def select_oci_shape_and_ad(
    preferred_ads: Sequence[str] = PHOENIX_ADS,
    *,
    ooc_blacklist: set[tuple[str, str, bool]] | None = None,
    min_ram_gib: int = 96,
    allow_preemptible: bool = True,
    preemptible_only: bool = True,
) -> list[ShapePlacementCandidate]:
    """
    Select deterministic x86_64 worker placement candidates (PHX-AD-1 first, E5 -> E3 -> Standard3,
    Preemptible-only by default across full-AD and parallel-swarm Spot tiers), unconditionally
    enforcing preemption_preserve_boot_volume=False. Only the tiny drain head node may be On-Demand.
    """
    ads = tuple(str(ad) for ad in preferred_ads if str(ad).strip()) or PHOENIX_ADS
    blacklist = ooc_blacklist or set()
    req_ram = max(16, int(min_ram_gib))

    if preemptible_only:
        if not allow_preemptible:
            raise ValueError("preemptible_only=True conflicts with allow_preemptible=False")
        preempt_tiers: tuple[bool, ...] = (True,)
    else:
        preempt_tiers = (True, False) if allow_preemptible else (False,)

    sizing_rungs: list[tuple[tuple[str, int, int], ...]] = [
        tuple((shape, default_ocpus, max(default_ram, req_ram)) for shape, default_ocpus, default_ram in _CANDIDATE_X86_SHAPES),
    ]
    if req_ram <= 96:
        sizing_rungs.append(
            tuple((shape, 4, 32) for shape, _default_ocpus, _default_ram in _CANDIDATE_X86_SHAPES)
        )

    candidates: list[ShapePlacementCandidate] = []
    for is_preempt in preempt_tiers:
        for rung in sizing_rungs:
            for shape, eff_ocpus, eff_ram in rung:
                pricing = OCI_SHAPE_PRICING.get(shape)
                max_ram = pricing.max_mem_gbs_per_ad if pricing is not None else 256
                if eff_ram > max_ram:
                    continue
                if is_preempt and pricing is not None and not pricing.supports_preemptible:
                    continue
                hourly = compute_vm_hourly_usd(
                    shape,
                    eff_ocpus,
                    eff_ram,
                    preemptible=is_preempt,
                    boot_volume_gb=50.0,
                    bill_boot_volume=True,
                )
                for ad in ads:
                    if (shape, ad, is_preempt) in blacklist or (ad, shape, is_preempt) in blacklist:
                        continue
                    candidates.append(
                        ShapePlacementCandidate(
                            shape=shape,
                            availability_domain=ad,
                            ocpus=eff_ocpus,
                            memory_gbs=eff_ram,
                            preemptible=is_preempt,
                            hourly_usd=round(hourly, 6),
                            preemption_preserve_boot_volume=False,
                            arch="x86_64",
                        )
                    )
    return candidates


def assert_pilot_gate_g_locked(
    cache_dir: Path | str,
    ledger: CheckpointLedger,
    *,
    pilot_pods: Sequence[str] = PILOT_PODS,
) -> dict[str, Any]:
    """
    Verify causal Stage-1 Gate G lock from `<cache_dir>/perf_budget_issue185/perf_budget_result.json`
    (`perf_budget_passed is True`, live binary provenance != `schema_smoke_default`) AND verify
    every pod in `pilot_pods` (`P1..P3`) is `COMPLETED && HARVESTED`.
    Records durable `gate_g:issue185:locked` in `CheckpointLedger` and returns `{"gate_g_bin", "gate_g_mask", ...}`.
    """
    study_root, _ = resolve_cache_paths(cache_dir)
    perf_dir = validate_media_backups_path(
        study_root / "perf_budget_issue185",
        label="perf_budget_issue185_dir",
    )
    result_path = perf_dir / "perf_budget_result.json"
    if not result_path.is_file():
        raise RuntimeError(
            f"Refusing Gate G lock: missing live Issue #185 receipt {result_path} (perf_budget_result.json)"
        )

    try:
        payload = json.loads(result_path.read_text(encoding="utf-8"))
    except ValueError as exc:
        raise RuntimeError(f"Refusing Gate G lock: malformed JSON in {result_path}: {exc}") from exc
    if not isinstance(payload, Mapping):
        raise RuntimeError(f"Refusing Gate G lock: expected JSON object in {result_path}")

    if payload.get("perf_budget_passed") is not True:
        raise RuntimeError(
            f"Refusing Gate G lock: perf_budget_passed must be True in {result_path}, "
            f"got {payload.get('perf_budget_passed')!r}"
        )

    provenance = str(
        payload.get("provenance") or payload.get("binary_provenance") or ""
    ).strip()
    if not provenance or provenance == "schema_smoke_default" or "schema_smoke" in provenance.lower():
        raise RuntimeError(
            f"Refusing Gate G lock: invalid or non-live binary provenance {provenance!r} "
            f"(schema_smoke_default is forbidden)"
        )

    for sub in ("baseline", "candidate"):
        sub_dir = perf_dir / sub
        if sub_dir.is_dir():
            for wl_file in sorted(sub_dir.glob("*.json")):
                try:
                    wl_data = json.loads(wl_file.read_text(encoding="utf-8"))
                except ValueError:
                    continue
                if isinstance(wl_data, Mapping):
                    wl_prov = str(wl_data.get("provenance") or "").strip()
                    if wl_prov == "schema_smoke_default" or "schema_smoke" in wl_prov.lower():
                        raise RuntimeError(
                            f"Refusing Gate G lock: workload receipt {wl_file} has schema_smoke_default provenance"
                        )

    incomplete_pilots = [
        pod for pod in pilot_pods if not is_pod_completed_and_harvested(ledger, str(pod))
    ]
    if incomplete_pilots:
        raise RuntimeError(
            f"Refusing Gate G lock: pilot pods not COMPLETED && HARVESTED: {incomplete_pilots}"
        )

    raw_bin = payload.get("gate_g_bin") or payload.get("vardictrust_bin") or payload.get("binary_path")
    gate_g_bin = str(raw_bin).strip() if raw_bin else str(_resolve_default_vardictrust_bin(study_root))
    raw_mask = payload.get("gate_g_mask", payload.get("recommended_gate_mask", "all"))
    gate_g_mask = str(raw_mask).strip() if raw_mask is not None and str(raw_mask).strip() else "all"

    ledger.record(
        {
            "key": "gate_g:issue185:locked",
            "phase": "GATE_G_LOCKED",
            "status": "LOCKED",
            "pilot_pods": [str(p) for p in pilot_pods],
            "gate_g_bin": gate_g_bin,
            "gate_g_mask": gate_g_mask,
            "provenance": provenance,
        }
    )
    return {
        "gate_g_bin": gate_g_bin,
        "gate_g_mask": gate_g_mask,
        "locked": True,
        "provenance": provenance,
        "pilot_pods": tuple(str(p) for p in pilot_pods),
        "perf_budget_result_path": str(result_path),
    }


def plan_oci_pod_waves(
    manifest_path: Path | str,
    cache_dir: Path | str,
    spend_ledger: OciSpendLedger,
    *,
    remote_preindex_map: Mapping[str, Mapping[str, Any]] | None = None,
    local_p1_plane1: bool = True,
) -> OciPhase1Plan:
    """
    Side-effect-free Phase-1 retention-affinity wave planner grouping P2..P10b + P1_tail
    into RETENTION_AFFINITY_CHAINS while keeping Pod P1 Plane 1 + Stage-1 Gate G local.
    """
    study_root, prestage_dir = resolve_cache_paths(cache_dir)
    mf_path = Path(manifest_path)
    manifest = json.loads(mf_path.read_text(encoding="utf-8"))
    remote_map = remote_preindex_map if remote_preindex_map is not None else {}
    current_local_item, active_local_tokens = _detect_live_local_exclusions(prestage_dir, study_root)

    items_by_pod: dict[str, list[dict[str, Any]]] = {}
    for raw_it in manifest.get("items") or []:
        p = str(raw_it.get("pod_id") or "")
        if p and p != "P0":
            items_by_pod.setdefault(p, []).append(dict(raw_it))

    def _is_already_materialized_or_archived(it: Mapping[str, Any]) -> bool:
        dest_rel = str(it.get("dest") or "").lstrip("/")
        if not dest_rel:
            return True
        local_dest = _resolve_dest_under_prestage(dest_rel, prestage_dir)
        if local_dest.name.endswith(".cram"):
            local_crai = Path(f"{local_dest}.crai")
            if (
                local_dest.is_file()
                and local_dest.stat().st_size > 0
                and local_crai.is_file()
                and local_crai.stat().st_size > 0
            ):
                return True
            rem_cram = remote_map.get(dest_rel)
            rem_crai = remote_map.get(f"{dest_rel}.crai")
            if (
                rem_cram
                and int(rem_cram.get("Size", 0)) > 0
                and rem_crai
                and int(rem_crai.get("Size", 0)) > 0
            ):
                return True
        elif local_dest.is_file() and local_dest.stat().st_size > 0:
            return True
        return False

    p1_tail_items: list[dict[str, Any]] = []
    for it in items_by_pod.get("P1", []):
        if classify_item_prep_tier(it) <= 0:
            continue
        iid = str(it.get("id") or "")
        if current_local_item and iid == current_local_item:
            continue
        safe_iid = re.sub(r"[^A-Za-z0-9_.-]+", "_", iid)
        dest_base = Path(str(it.get("dest") or "item")).name
        if any(safe_iid in tok or dest_base in tok for tok in active_local_tokens):
            continue
        if _is_already_materialized_or_archived(it):
            continue
        p1_tail_items.append(it)

    placements = tuple(select_oci_shape_and_ad())
    preempt_hr = placements[0].hourly_usd
    od_cand = next((c for c in placements if not c.preemptible), placements[-1])
    od_hr = od_cand.hourly_usd

    waves: list[OciAffinityWave] = []
    total_preempt_added = 0.0
    total_od_added = 0.0

    for idx, chain in enumerate(RETENTION_AFFINITY_CHAINS, start=1):
        pending_count = 0
        dest_bytes = 0
        duration_sec = 0.0
        peak_bytes = 0
        for pod_tok in chain:
            if pod_tok == "P1_tail":
                sub_items = p1_tail_items if local_p1_plane1 else items_by_pod.get("P1", [])
                pending_count += len(sub_items)
                dest_bytes += sum(max(0, int(x.get("est_dest_bytes") or 0)) for x in sub_items)
                duration_sec += sum(max(60.0, float(x.get("est_duration_sec") or 600.0)) for x in sub_items)
            else:
                pod_list = [x for x in items_by_pod.get(pod_tok, []) if not _is_already_materialized_or_archived(x)]
                pending_count += len(pod_list)
                dest_bytes += sum(max(0, int(x.get("est_dest_bytes") or 0)) for x in pod_list)
                duration_sec += sum(max(60.0, float(x.get("est_duration_sec") or 900.0)) for x in pod_list)
                if pod_tok in VALID_PODS:
                    peak_bytes = max(peak_bytes, compute_pod_peak_bytes(manifest, pod_tok))

        # Parallel 13-OCPU (26-vCPU) worker speedup + Plane 1 calling/harvest allowance
        real_pod_count = sum(1 for p in chain if p != "P1_tail")
        est_hours = round(max(0.5, (duration_sec / 3600.0) / 5.5 + 0.65 * real_pod_count), 3)
        peak_vol_gbs = max(500, int(math.ceil((max(peak_bytes, dest_bytes) * 1.20) / float(1024**3))))
        hot_vol_usd = compute_block_volume_cost_usd(peak_vol_gbs, 20, est_hours)
        cold_vol_usd = compute_block_volume_cost_usd(peak_vol_gbs, 0, 48.0)

        preempt_usd = round(est_hours * preempt_hr + hot_vol_usd + cold_vol_usd, 4)
        od_usd = round(est_hours * od_hr + hot_vol_usd + cold_vol_usd, 4)
        total_preempt_added += preempt_usd
        total_od_added += od_usd

        requires_gate_g = any(
            p in VALID_PODS and pod_sort_key(p) > pod_sort_key("P3") for p in chain
        )
        includes_soc = any(p in UNSEEN_SOC_PODS for p in chain)

        waves.append(
            OciAffinityWave(
                chain_id=f"chain_{idx}_{'->'.join(chain)}",
                pods=tuple(chain),
                requires_gate_g_lock=requires_gate_g,
                includes_unseen_soc=includes_soc,
                pending_items_count=pending_count,
                total_dest_bytes=dest_bytes,
                peak_volume_gbs=peak_vol_gbs,
                estimated_compute_hours=est_hours,
                estimated_preemptible_usd=preempt_usd,
                estimated_ondemand_usd=od_usd,
                placement_candidates=placements,
            )
        )

    # Read current spend without mutating or creating ledger files on disk
    ledger_p = getattr(spend_ledger, "ledger_path", None)
    if ledger_p is not None and not Path(ledger_p).exists():
        current_spent = 0.0
    else:
        current_spent = float(spend_ledger.effective_spent_usd())

    cutoff = float(getattr(spend_ledger, "spawn_cutoff_usd", SPAWN_CUTOFF_OCI_USD))
    max_budget = float(getattr(spend_ledger, "max_budget_usd", 240.0))
    proj_preempt_total = round(current_spent + total_preempt_added, 4)
    proj_od_total = round(current_spent + total_od_added, 4)
    within_cutoff = (proj_preempt_total <= cutoff) and (
        current_spent < cutoff and proj_preempt_total <= max_budget
    )

    return OciPhase1Plan(
        manifest_path=mf_path,
        cache_dir=study_root,
        local_p1_plane1=bool(local_p1_plane1),
        local_pods=("P1",) if local_p1_plane1 else (),
        waves=tuple(waves),
        current_spent_usd=round(current_spent, 4),
        projected_preemptible_added_usd=round(total_preempt_added, 4),
        projected_ondemand_added_usd=round(total_od_added, 4),
        projected_preemptible_total_usd=proj_preempt_total,
        projected_ondemand_total_usd=proj_od_total,
        within_spawn_cutoff=within_cutoff,
        spawn_cutoff_usd=cutoff,
        max_budget_usd=max_budget,
        gcp_burst="off",
    )


def evaluate_unseen_soc_chr22_canary(
    *,
    chr22_elapsed_sec: float,
    vm_hourly_usd: float,
    pair_count: int,
    spend_ledger: OciSpendLedger,
) -> UnseenSocCanaryDecision:
    """
    Project 6-pair COLO829/Hs578T DeepSomatic + ClairS CPU spend from a live chr22 canary.
    Approves `full_autosome_oci` iff projected total <= SPAWN_CUTOFF_OCI_USD ($215.00),
    otherwise auto-selects `stratum_320mb_oci` with `gcp_burst="off"` (never touching GCP credits).
    """
    if chr22_elapsed_sec < 0:
        raise ValueError(f"chr22_elapsed_sec must be >= 0, got {chr22_elapsed_sec}")
    if vm_hourly_usd < 0:
        raise ValueError(f"vm_hourly_usd must be >= 0, got {vm_hourly_usd}")
    if pair_count < 1:
        raise ValueError(f"pair_count must be >= 1, got {pair_count}")

    autosome_scale = _GRCH38_AUTOSOME_BP / _GRCH38_CHR22_BP
    stratum_scale = _WGS_REPRESENTATIVE_STRATUM_BP / _GRCH38_CHR22_BP

    chr22_hours = float(chr22_elapsed_sec) / 3600.0
    full_hours = chr22_hours * autosome_scale * int(pair_count)
    stratum_hours = chr22_hours * stratum_scale * int(pair_count)

    full_added_usd = round(full_hours * float(vm_hourly_usd), 4)
    stratum_added_usd = round(stratum_hours * float(vm_hourly_usd), 4)

    current_spent = float(spend_ledger.effective_spent_usd())
    cutoff = min(float(getattr(spend_ledger, "spawn_cutoff_usd", SPAWN_CUTOFF_OCI_USD)), SPAWN_CUTOFF_OCI_USD)
    projected_full_total = round(current_spent + full_added_usd, 4)

    approved = (projected_full_total <= cutoff) and bool(spend_ledger.can_spawn(full_added_usd))
    selected_mode: Literal["full_autosome_oci", "stratum_320mb_oci"] = (
        "full_autosome_oci" if approved else "stratum_320mb_oci"
    )
    return UnseenSocCanaryDecision(
        selected_mode=selected_mode,
        approved_full_autosome=approved,
        gcp_burst="off",
        opt_in_alternative=None if approved else "gcp_l4_gpu_opt_in",
        chr22_elapsed_sec=float(chr22_elapsed_sec),
        pair_count=int(pair_count),
        vm_hourly_usd=float(vm_hourly_usd),
        current_spent_usd=round(current_spent, 4),
        projected_full_autosome_added_usd=full_added_usd,
        projected_full_autosome_total_usd=projected_full_total,
        projected_stratum_320mb_added_usd=stratum_added_usd,
        spawn_cutoff_usd=cutoff,
    )


def _is_normal_unseen_soc_item(item: Mapping[str, Any]) -> bool:
    iid = str(item.get("id") or "")
    dest = str(item.get("dest") or "")
    combined = f"{iid} {dest}"
    return bool(
        re.search(r"(?:COLO829R|COLO829[-_]BL|_Normal_|_N(?:_|$|\.)|Hs578Bst)", combined)
    )


def _modality_tag_for_item(item: Mapping[str, Any]) -> str:
    combined = f"{item.get('id', '')} {item.get('dest', '')}".lower()
    if "hifi" in combined or "revio" in combined or "pacbio" in combined:
        return "hifi"
    if "ont" in combined or "dorado" in combined:
        return "ont"
    return "ilmn"


def _build_unseen_soc_invocations_for_pod(
    pod_id: str,
    *,
    manifest_items: Sequence[Mapping[str, Any]],
    prestage_dir: Path,
    soc_dir: Path,
    stats_dir: Path,
    references: Mapping[str, Any],
    unseen_soc_mode: Literal["full_autosome_oci", "stratum_320mb_oci"],
) -> list[ArmInvocation]:
    """
    Build DeepSomatic:v1.11.0 and ClairS:v0.4.1 somatic tumor-normal invocations strictly
    for COLO829 / Hs578T items active in `pod_id` (`P6a`, `P6b`, `P7`).
    """
    if pod_id not in UNSEEN_SOC_PODS:
        return []

    target_key = pod_sort_key(pod_id)
    active_soc_items: list[dict[str, Any]] = []
    for raw_it in manifest_items:
        it_pod = str(raw_it.get("pod_id") or "")
        it_ret = str(raw_it.get("retain_until_pod") or it_pod)
        if it_pod not in VALID_PODS or it_ret not in VALID_PODS:
            continue
        if not (pod_sort_key(it_pod) <= target_key <= pod_sort_key(it_ret)):
            continue
        dest_s = str(raw_it.get("dest") or "")
        if not dest_s.endswith((".cram", ".bam")):
            continue
        haystack = f"{raw_it.get('id', '')} {dest_s} {raw_it.get('dataset_id', '')}".upper()
        if not any(tok in haystack for tok in ("COLO829", "HS578T", "HS578")):
            continue
        active_soc_items.append(dict(raw_it))

    tumors = [it for it in active_soc_items if str(it.get("pod_id")) == pod_id and not _is_normal_unseen_soc_item(it)]
    normals = [it for it in active_soc_items if _is_normal_unseen_soc_item(it)]

    invocations: list[ArmInvocation] = []
    region_args_ds = (
        ["--regions", _WGS_REPRESENTATIVE_CONTIGS] if unseen_soc_mode == "stratum_320mb_oci" else []
    )
    region_args_cs = (
        ["--ctg_name", _WGS_REPRESENTATIVE_CONTIGS] if unseen_soc_mode == "stratum_320mb_oci" else []
    )

    ds_image = PINNED_OCI_CONTAINER_IMAGES["deepsomatic"]
    cs_image = PINNED_OCI_CONTAINER_IMAGES["clairs"]

    for t_it in tumors:
        t_mod = _modality_tag_for_item(t_it)
        t_ref = str(t_it.get("ref_fasta_id") or "GRCh38.d1.vd1")
        donor_tok = "COLO829" if "COLO829" in f"{t_it.get('id', '')} {t_it.get('dest', '')}".upper() else "HS578"
        matched_n = next(
            (
                n
                for n in normals
                if donor_tok in f"{n.get('id', '')} {n.get('dest', '')}".upper()
                and _modality_tag_for_item(n) == t_mod
                and str(n.get("ref_fasta_id") or t_ref) == t_ref
            ),
            None,
        )
        if matched_n is None:
            matched_n = next(
                (
                    n
                    for n in normals
                    if donor_tok in f"{n.get('id', '')} {n.get('dest', '')}".upper()
                    and str(n.get("ref_fasta_id") or t_ref) == t_ref
                ),
                None,
            )

        t_path = _resolve_dest_under_prestage(str(t_it["dest"]), prestage_dir)
        n_path = (
            _resolve_dest_under_prestage(str(matched_n["dest"]), prestage_dir)
            if matched_n is not None
            else t_path
        )
        ref_cfg = references.get(t_ref) or {}
        fasta_path = str(ref_cfg.get("fasta_path") or (prestage_dir / "static" / "ref" / "GRCh38.d1.vd1.fa"))
        ds_id = str(t_it.get("dataset_id") or pod_id)
        item_id = (
            f"{t_it['id']}_vs_{matched_n['id']}" if matched_n is not None else str(t_it["id"])
        )

        ds_model = {"ilmn": "WGS", "hifi": "PACBIO", "ont": "ONT"}[t_mod]
        cs_platform = {
            "ilmn": "ilmn",
            "hifi": "hifi_revio",
            "ont": "ont_r10_dorado_sup_5khz",
        }[t_mod]

        ds_out = soc_dir / ds_id / f"{item_id}.Arm_SoC_deepsomatic.vcf.gz"
        ds_stats = stats_dir / ds_id / f"{item_id}.Arm_SoC_deepsomatic.stats.json"
        avail_mem_gib = max(8, int(read_mem_available_bytes() // (1024**3)))
        mem_safe_threads = max(2, avail_mem_gib // 4)
        soc_threads = max(2, min(26, os.cpu_count() or 8, mem_safe_threads))
        invocations.append(
            ArmInvocation(
                arm_id="Arm_SoC_deepsomatic",
                dataset_id=ds_id,
                item_id=item_id,
                argv=[
                    "docker",
                    "run",
                    "--rm",
                    "-v",
                    "/mnt/media_backups:/mnt/media_backups",
                    ds_image,
                    "run_deepsomatic",
                    f"--model_type={ds_model}",
                    f"--ref={fasta_path}",
                    f"--reads_tumor={t_path}",
                    f"--reads_normal={n_path}",
                    f"--output_vcf={ds_out}",
                    f"--num_shards={soc_threads}",
                    *region_args_ds,
                ],
                out_path=ds_out,
                stats_json_path=ds_stats,
                expected_unsupported=False,
                mode="soc_unseen_oci",
                ref_fasta_id=t_ref,
                notes=f"DeepSomatic:v1.11.0 unseen SoC ({ds_image}, {unseen_soc_mode})",
            )
        )

        cs_out = soc_dir / ds_id / f"{item_id}.Arm_SoC_clairs.vcf.gz"
        cs_stats = stats_dir / ds_id / f"{item_id}.Arm_SoC_clairs.stats.json"
        invocations.append(
            ArmInvocation(
                arm_id="Arm_SoC_clairs",
                dataset_id=ds_id,
                item_id=item_id,
                argv=[
                    "docker",
                    "run",
                    "--rm",
                    "-v",
                    "/mnt/media_backups:/mnt/media_backups",
                    cs_image,
                    "/opt/bin/run_clairs",
                    "--tumor_bam_fn",
                    str(t_path),
                    "--normal_bam_fn",
                    str(n_path),
                    "--ref_fn",
                    fasta_path,
                    "--platform",
                    cs_platform,
                    "--threads",
                    str(soc_threads),
                    "--output_dir",
                    str(cs_out.parent),
                    *region_args_cs,
                ],
                out_path=cs_out,
                stats_json_path=cs_stats,
                expected_unsupported=False,
                mode="soc_unseen_oci",
                ref_fasta_id=t_ref,
                notes=f"ClairS:v0.4.1 unseen SoC ({cs_image}, {unseen_soc_mode})",
            )
        )

    return invocations


def build_colocated_pod_execution_plan(
    pod_id: str,
    *,
    manifest_path: Path | str,
    cache_dir: Path | str,
    engine_tag: str = "v1.3.x-baseline",
    gate_g_info: Mapping[str, Any] | None = None,
    available_presets: Sequence[str] | None = None,
    include_unseen_soc: bool = True,
    vardictrust_bin: Path | str | None = None,
    arms_filter: Sequence[str] | str | None = None,
    baseline_results_dir: Path | str | None = None,
    claims_matrix_path: Path | str = DEFAULT_CLAIMS_MATRIX,
    unseen_soc_mode: Literal["full_autosome_oci", "stratum_320mb_oci"] = "stratum_320mb_oci",
    drive_archive: DriveArchiveMode = "off",
    rclone_remote: str = DEFAULT_RCLONE_REMOTE,
) -> ColocatedPodExecutionPlan:
    """
    Build a co-located Plane 0 + Plane 1 + G1-G4 golden harvest execution plan for `pod_id`:
    - Threads `gate_g_bin`/`gate_g_mask` and `available_presets` into `build_arm_invocations`.
    - Enables unseen SoC (`DeepSomatic:v1.11.0`, `ClairS:v0.4.1`) ONLY on `UNSEEN_SOC_PODS`
      (`P6a`, `P6b`, `P7` — `COLO829`/`Hs578T`, NEVER germline `P4a`).
    - Routes golden harvest strictly to `$CACHE_DIR/goldens/<pod_id>`.
    - Excludes cross-pod `plane2a_claim_shards` from per-pod stages.
    """
    if pod_id not in VALID_PODS or pod_id == "P0":
        raise ValueError(f"Invalid compute pod_id {pod_id!r}; expected one of P1..P10b")
    if drive_archive not in VALID_DRIVE_ARCHIVE_MODES:
        raise ValueError(f"Invalid drive_archive mode {drive_archive!r}")

    study_root, prestage_dir = resolve_cache_paths(cache_dir)
    tag = validate_engine_tag(engine_tag)
    layout = resolve_run_layout(study_root, engine_tag=tag)
    mf_p = Path(manifest_path)
    manifest = json.loads(mf_p.read_text(encoding="utf-8"))
    all_items = [dict(it) for it in (manifest.get("items") or [])]
    pod_items = tuple(it for it in all_items if str(it.get("pod_id") or "") == pod_id)

    remapped_refs = _remap_and_sanitize_oci_references(manifest.get("references") or {}, prestage_dir)
    bin_p = _resolve_default_vardictrust_bin(study_root, vardictrust_bin)

    gg_bin: Path | None = None
    gg_mask: str | None = None
    if gate_g_info is not None:
        if gate_g_info.get("gate_g_bin"):
            gg_bin = Path(str(gate_g_info["gate_g_bin"]))
        if gate_g_info.get("gate_g_mask"):
            gg_mask = str(gate_g_info["gate_g_mask"])

    presets_tuple = tuple(str(p) for p in available_presets) if available_presets is not None else None
    cohorts = load_claims_matrix(claims_matrix_path)

    target_key = pod_sort_key(pod_id)
    active_manifest_for_pod = {
        "references": remapped_refs,
        "items": [
            it
            for it in all_items
            if str(it.get("pod_id") or "") in VALID_PODS
            and str(it.get("retain_until_pod") or it.get("pod_id") or "") in VALID_PODS
            and pod_sort_key(str(it["pod_id"]))
            <= target_key
            <= pod_sort_key(str(it.get("retain_until_pod") or it["pod_id"]))
        ],
    }

    arm_invocations: list[ArmInvocation] = []
    for cohort in cohorts:
        if pod_id not in cohort.pod_ids and pod_id not in cohort.retain_until_pods:
            continue
        resolved_items = resolve_cohort_items(cohort, active_manifest_for_pod)
        if not any(str(it.get("pod_id") or "") == pod_id for it in resolved_items):
            continue
        arm_invocations.extend(
            build_arm_invocations(
                cohort=cohort,
                item_entries=resolved_items,
                bin_path=bin_p,
                cache_dir=study_root,
                references=remapped_refs,
                gate_g_bin=gg_bin,
                gate_g_mask=gg_mask,
                engine_tag=tag,
                arms_filter=arms_filter,
                available_presets=presets_tuple,
            )
        )

    soc_requested_by_filter = True
    if arms_filter is not None:
        raw_tokens = (
            [t.strip() for t in arms_filter.split(",")]
            if isinstance(arms_filter, str)
            else [str(t).strip() for t in arms_filter]
        )
        soc_requested_by_filter = any(t == "Arm_SoC" or t.startswith("Arm_SoC_") for t in raw_tokens)

    unseen_soc_enabled = bool(include_unseen_soc and pod_id in UNSEEN_SOC_PODS and soc_requested_by_filter)
    unseen_soc_invocations = (
        tuple(
            _build_unseen_soc_invocations_for_pod(
                pod_id,
                manifest_items=all_items,
                prestage_dir=prestage_dir,
                soc_dir=layout["soc_dir"],
                stats_dir=layout["stats_dir"],
                references=remapped_refs,
                unseen_soc_mode=unseen_soc_mode,
            )
        )
        if unseen_soc_enabled
        else ()
    )

    goldens_out_dir = validate_media_backups_path(
        study_root / "goldens" / pod_id,
        label="goldens_out_dir",
    )

    stages_list = [
        "plane0_materialize",
        "plane1_engine_introspect",
        "plane1_arm_calling",
    ]
    if unseen_soc_enabled:
        stages_list.append("plane1_unseen_soc")
    stages_list.extend(
        [
            "plane1_confusion_eval",
            "harvest_g1_g4_goldens",
            "evict_expired_staged",
        ]
    )

    base_res_p = (
        validate_media_backups_path(baseline_results_dir, label="baseline_results_dir")
        if baseline_results_dir is not None
        else None
    )

    return ColocatedPodExecutionPlan(
        pod_id=pod_id,
        manifest_path=mf_p,
        cache_dir=study_root,
        engine_tag=tag,
        vardictrust_bin=bin_p,
        run_root=layout["run_root"],
        calls_dir=layout["calls_dir"],
        stats_dir=layout["stats_dir"],
        results_dir=layout["results_dir"],
        soc_dir=layout["soc_dir"],
        goldens_out_dir=goldens_out_dir,
        stages=tuple(stages_list),
        pod_items=pod_items,
        remapped_references=remapped_refs,
        arm_invocations=tuple(arm_invocations),
        unseen_soc_enabled=unseen_soc_enabled,
        unseen_soc_mode=unseen_soc_mode,
        unseen_soc_invocations=unseen_soc_invocations,
        gate_g_bin=gg_bin,
        gate_g_mask=gg_mask,
        available_presets=presets_tuple,
        arm_a_wgs_stratum="stratum_320mb_chr1_chr21_chr22",
        drive_archive=drive_archive,
        rclone_remote=rclone_remote,
        baseline_results_dir=base_res_p,
    )


def _derive_default_harvest_cases(plan: ColocatedPodExecutionPlan) -> list[HarvestCase]:
    """Derive deterministic G1-G4 HarvestCase entries from staged alignment items in `plan`."""
    _, prestage_dir = resolve_cache_paths(plan.cache_dir)
    cases: list[HarvestCase] = []
    for it in plan.pod_items:
        dest_s = str(it.get("dest") or "")
        if not dest_s.endswith((".cram", ".bam")):
            continue
        aln_path = _resolve_dest_under_prestage(dest_s, prestage_dir)
        ref_id = str(it.get("ref_fasta_id") or "GRCh38.d1.vd1")
        ref_cfg = plan.remapped_references.get(ref_id) or {}
        ref_fa = Path(str(ref_cfg.get("fasta_path") or (prestage_dir / "static" / "ref" / "GRCh38.d1.vd1.fa")))
        default_span = DEFAULT_CONTIG_SPAN_BY_REF.get(ref_id, "chr1:1-248956422")
        chrom = default_span.split(":", 1)[0]
        raw_id = re.sub(r"[^A-Za-z0-9._-]+", "_", str(it.get("id") or aln_path.stem))
        cases.append(
            HarvestCase(
                case_id=raw_id,
                source_bam=aln_path,
                ref_fa=ref_fa,
                chrom=chrom,
                start0=1_000_000,
                end0=1_150_000,
                sample_name=str(it.get("sample_name") or raw_id),
                region=f"{chrom}:1000001-1150000",
                check_slice_equivalence=True,
                check_switch50=(str(it.get("dataset_id") or "").startswith("C12")),
                check_switch49=True,
            )
        )
    return cases


def run_pod_compute_and_harvest_live(
    plan: ColocatedPodExecutionPlan,
    *,
    ledger: CheckpointLedger,
    dry_run: bool = False,
    arm_runner: Callable[[ArmInvocation], int] | None = None,
    harvest_cases: Sequence[HarvestCase] | None = None,
    compute_only: bool = False,
    harvest_only: bool = False,
    lock_held: bool = False,
) -> dict[str, Any]:
    """
    Concrete non-stub single-pod worker shared with `reproduce_study.sh`:
    - Materializes missing pod alignments via `materialize_pod` (unless already staged).
    - Seeds baseline `Arm_A`/`Arm_SoC` summaries when `plan.baseline_results_dir` is set.
    - Executes `Plane 1` arm invocations + unseen SoC invocations (fail-closed on non-zero exit).
    - Records durable `COMPLETED` in `CheckpointLedger` and writes per-pod Plane 1 receipt.
    - Harvests G1-G4 goldens strictly into `$CACHE_DIR/goldens/<pod_id>` via
      `harvest_pod_goldens_and_fixtures`, recording `HARVESTED` on 100% gate pass.
    - NEVER executes cross-pod `plane2a_claim_shards` per pod.
    """
    if compute_only and harvest_only:
        raise ValueError("compute_only and harvest_only cannot both be True")

    if dry_run:
        return {
            "pod_id": plan.pod_id,
            "engine_tag": plan.engine_tag,
            "dry_run": True,
            "stages": list(plan.stages),
            "run_root": str(plan.run_root),
            "results_dir": str(plan.results_dir),
            "goldens_out_dir": str(plan.goldens_out_dir),
            "arm_invocation_count": len(plan.arm_invocations),
            "unseen_soc_enabled": plan.unseen_soc_enabled,
            "unseen_soc_invocation_count": len(plan.unseen_soc_invocations),
            "plane2a_executed": False,
            "completed_recorded": False,
            "harvested_recorded": False,
        }

    _, prestage_dir = resolve_cache_paths(plan.cache_dir)
    for d in (plan.run_root, plan.calls_dir, plan.stats_dir, plan.results_dir, plan.soc_dir, plan.goldens_out_dir):
        validate_media_backups_path(d, label="worker_output_dir").mkdir(parents=True, exist_ok=True)

    def _default_arm_runner(inv: ArmInvocation) -> int:
        inv.out_path.parent.mkdir(parents=True, exist_ok=True)
        inv.stats_json_path.parent.mkdir(parents=True, exist_ok=True)
        proc = subprocess.run(inv.argv, capture_output=True, text=True, check=False)
        return int(proc.returncode)

    exec_fn = arm_runner or _default_arm_runner
    executed_arms = 0
    executed_unseen_soc = 0

    if not harvest_only:
        expected_staged = [
            _resolve_dest_under_prestage(str(it["dest"]), prestage_dir)
            for it in plan.pod_items
            if it.get("dest")
        ]
        if expected_staged and not all(p.exists() or p.is_symlink() for p in expected_staged):
            materialize_pod(
                plan.pod_id,
                plan.cache_dir,
                manifest_path=plan.manifest_path,
                dry_run=False,
                lock_held=lock_held,
                drive_archive=plan.drive_archive,
                rclone_remote=plan.rclone_remote,
                qos_probe_fn=cloud_unthrottled_qos_probe,
                ignore_blackout=True,
            )

        if plan.baseline_results_dir is not None and plan.baseline_results_dir.is_dir():
            seed_baseline_summaries(plan.baseline_results_dir, plan.results_dir)

        caps_path = plan.run_root / "engine_capabilities.json"
        if not caps_path.is_file() and plan.vardictrust_bin.is_file():
            caps = introspect_engine(REPO_ROOT, bin_path=plan.vardictrust_bin, allow_detached_bin=True)
            caps_path.write_text(caps.to_json() + "\n", encoding="utf-8")

        for inv in plan.arm_invocations:
            if not inv.argv or inv.mode == "soc_published":
                continue
            rc = int(exec_fn(inv))
            executed_arms += 1
            if inv.expected_unsupported:
                continue
            if rc != 0:
                raise RuntimeError(
                    f"Pod {plan.pod_id} Plane 1 arm {inv.arm_id!r} ({inv.item_id}) failed with exit code {rc}"
                )

        if plan.unseen_soc_enabled:
            for soc_inv in plan.unseen_soc_invocations:
                if not soc_inv.argv:
                    continue
                rc = int(exec_fn(soc_inv))
                executed_unseen_soc += 1
                if rc != 0:
                    raise RuntimeError(
                        f"Pod {plan.pod_id} unseen SoC {soc_inv.arm_id!r} ({soc_inv.item_id}) failed with exit code {rc}"
                    )

        summary_path = plan.results_dir / f"pod_{plan.pod_id}_plane1_summary.json"
        summary_payload = {
            "pod_id": plan.pod_id,
            "engine_tag": plan.engine_tag,
            "executed_arms": executed_arms,
            "executed_unseen_soc": executed_unseen_soc,
            "plane2a_executed": False,
        }
        summary_path.write_text(json.dumps(summary_payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        record_pod_completed(ledger, plan.pod_id)

    harvest_manifest_path: str | None = None
    if not compute_only:
        cases = list(harvest_cases) if harvest_cases is not None else _derive_default_harvest_cases(plan)
        if not cases:
            raise RuntimeError(f"Pod {plan.pod_id} resolved 0 alignment cases for G1-G4 golden harvest")
        h_manifest = harvest_pod_goldens_and_fixtures(
            plan.pod_id,
            plan.cache_dir,
            cases=cases,
            out_dir=plan.goldens_out_dir,
            ledger=ledger,
            vardictrust_bin=plan.vardictrust_bin,
            strict=True,
        )
        if h_manifest.all_gates_passed and not _is_pod_harvested_in_ledger(ledger, plan.pod_id):
            record_pod_harvested(ledger, plan.pod_id)
        harvest_manifest_path = str(h_manifest.manifest_path)

    return {
        "pod_id": plan.pod_id,
        "engine_tag": plan.engine_tag,
        "dry_run": False,
        "run_root": str(plan.run_root),
        "results_dir": str(plan.results_dir),
        "goldens_out_dir": str(plan.goldens_out_dir),
        "harvest_manifest_path": harvest_manifest_path,
        "executed_arms": executed_arms,
        "executed_unseen_soc": executed_unseen_soc,
        "plane2a_executed": False,
        "completed_recorded": _is_pod_completed_in_ledger(ledger, plan.pod_id),
        "harvested_recorded": is_pod_completed_and_harvested(ledger, plan.pod_id),
    }


def _is_pod_harvested_in_ledger(ledger: CheckpointLedger, pod_id: str) -> bool:
    for entry in ledger.load_entries():
        if entry.get("pod_id") == pod_id and str(entry.get("phase") or "").upper() == "HARVESTED":
            return True
    return False


def build_global_plane2a_plan(
    *,
    cache_dir: Path | str,
    engine_tag: str,
    ledger: CheckpointLedger,
    required_pods: Sequence[str] = ALL_COMPUTE_PODS,
    claim_ids: Sequence[str] = ALL_CLAIM_IDS,
) -> GlobalPlane2APlan:
    """
    Verify ALL P1..P10b compute pods are COMPLETED in `ledger` and construct the single
    global post-Plane-1 Plane 2A execution plan targeting C01..C18 into
    `$CACHE_DIR/runs/<engine_tag>/shards/`.
    """
    study_root, _ = resolve_cache_paths(cache_dir)
    tag = validate_engine_tag(engine_tag)
    missing = [str(p) for p in required_pods if not _is_pod_completed_in_ledger(ledger, str(p))]
    if missing:
        raise RuntimeError(
            f"Refusing global Plane 2A launch for engine_tag={tag!r}: "
            f"compute pod(s) not yet COMPLETED: {missing}"
        )

    layout = resolve_run_layout(study_root, engine_tag=tag)
    shards_dir = validate_media_backups_path(layout["run_root"] / "shards", label="global_plane2a_shards_dir")
    cids = tuple(str(c) for c in claim_ids)
    expected_digests = tuple(shards_dir / f"{cid}_digest.md" for cid in cids)

    return GlobalPlane2APlan(
        engine_tag=tag,
        cache_dir=study_root,
        run_root=layout["run_root"],
        results_dir=layout["results_dir"],
        shards_dir=shards_dir,
        claim_ids=cids,
        verified_pods=tuple(str(p) for p in required_pods),
        expected_digest_paths=expected_digests,
    )


def run_global_plane2a_live(
    plan: GlobalPlane2APlan,
    *,
    lock_held: bool = False,
    dry_run: bool = False,
    max_pileups: int = 3,
) -> dict[str, Any]:
    """Execute all 18 global Plane 2A claim shards into `plan.shards_dir` (`$RUN_ROOT/shards`)."""
    if dry_run:
        return {
            **plan.to_dict(),
            "dry_run": True,
            "digests_written": [],
        }

    plan.results_dir.mkdir(parents=True, exist_ok=True)
    plan.shards_dir.mkdir(parents=True, exist_ok=True)
    written: list[str] = []
    for cid in plan.claim_ids:
        dp = precompute_claim_shard(
            claim_id=cid,
            results_dir=plan.results_dir,
            cache_dir=plan.cache_dir,
            shards_dir=plan.shards_dir,
            max_pileups=max_pileups,
            lock_held=lock_held,
        )
        written.append(str(dp))
    return {
        **plan.to_dict(),
        "dry_run": False,
        "digests_written": written,
    }


def _is_not_found_oci_error(exc: Exception) -> bool:
    msg = str(exc).lower()
    return "404" in msg or "notauthorizedornotfound" in msg or "not found" in msg


def _terminate_instance_and_wait_handoff(
    runner: OciCliRunner,
    instance_ocid: str,
    *,
    timeout_sec: float = 300.0,
    poll_sec: float = 10.0,
) -> None:
    runner.run_json(
        [
            "compute",
            "instance",
            "terminate",
            "--instance-id",
            instance_ocid,
            "--preserve-boot-volume",
            "false",
            "--force",
        ]
    )
    deadline = time.monotonic() + float(timeout_sec)
    while time.monotonic() <= deadline:
        try:
            resp = runner.run_json(["compute", "instance", "get", "--instance-id", instance_ocid])
        except RuntimeError as exc:
            if _is_not_found_oci_error(exc):
                return
            raise
        data = resp.get("data") if isinstance(resp, Mapping) else {}
        state = str((data if isinstance(data, Mapping) else {}).get("lifecycle-state") or "").upper()
        if state in ("", "TERMINATED"):
            return
        time.sleep(float(poll_sec))
    raise RuntimeError(f"Instance {instance_ocid} did not reach TERMINATED within {timeout_sec}s")


def _detach_volume_and_wait_handoff(
    runner: OciCliRunner,
    attachment_ocid: str,
    *,
    timeout_sec: float = 300.0,
    poll_sec: float = 5.0,
) -> None:
    runner.run_json(
        [
            "compute",
            "volume-attachment",
            "detach",
            "--volume-attachment-id",
            attachment_ocid,
            "--force",
        ]
    )
    deadline = time.monotonic() + float(timeout_sec)
    while time.monotonic() <= deadline:
        try:
            resp = runner.run_json(
                ["compute", "volume-attachment", "get", "--volume-attachment-id", attachment_ocid]
            )
        except RuntimeError as exc:
            if _is_not_found_oci_error(exc):
                return
            raise
        data = resp.get("data") if isinstance(resp, Mapping) else {}
        state = str((data if isinstance(data, Mapping) else {}).get("lifecycle-state") or "").upper()
        if state in ("", "DETACHED"):
            return
        time.sleep(float(poll_sec))
    raise RuntimeError(f"Volume attachment {attachment_ocid} did not reach DETACHED within {timeout_sec}s")


def handoff_completed_worker_to_drain(
    runner: OciCliRunner,
    *,
    instance_ocid: str,
    volume_ocid: str,
    worker_ad: str,
    worker_private_ip: str,
    drain_ad: str = "JkfB:PHX-AD-1",
    drain_private_ip: str = "",
    sync_fn: Callable[[str, str], None] | None = None,
    drain_instance_ocid: str = "",
) -> dict[str, Any]:
    """
    Handoff a completed Phase-1 / Phase-2 worker VM and its 20-VPU staging Block Volume:
    - Cross-AD (`worker_ad != drain_ad`): strictly enforces private `10.42.*` VCN IPs on both
      endpoints, runs `sync_fn(worker_private_ip, drain_private_ip)` FIRST while the worker VM
      is still mounted, THEN terminates the worker VM with `--preserve-boot-volume false --force
      --wait-for-state TERMINATED` and deletes the remote `AD-2/3` source volume.
    - Same-AD (`worker_ad == drain_ad`, `PHX-AD-1`): terminates the worker VM with
      `--preserve-boot-volume false --force --wait-for-state TERMINATED`, polls
      `compute volume-attachment list`, scales the staging volume `20 -> 0 VPU`, and optionally
      direct-attaches it to `A1.Flex` when `drain_instance_ocid` is supplied.
    """
    if not str(instance_ocid).strip() or not str(volume_ocid).strip():
        raise ValueError("instance_ocid and volume_ocid must be non-empty")

    src_ip = _assert_private_vcn_ip(worker_private_ip, label="worker_private_ip")

    if worker_ad != drain_ad:
        dst_ip = _assert_private_vcn_ip(drain_private_ip, label="drain_private_ip")
        if sync_fn is None:
            raise ValueError(
                f"Cross-AD handoff ({worker_ad} -> {drain_ad}) requires sync_fn over private VCN 10.42.* "
                "before terminating worker or deleting source volume"
            )

        # 1. Pre-termination private-VCN sync FIRST while worker is still mounted
        sync_fn(src_ip, dst_ip)

        # 2. Terminate worker VM cleanly without preserving paid boot volume
        _terminate_instance_and_wait_handoff(runner, instance_ocid)

        # 3. Poll/detach any residual volume attachment, then delete remote AD-2/3 source volume
        att_resp = runner.run_json(
            [
                "compute",
                "volume-attachment",
                "list",
                "--instance-id",
                instance_ocid,
                "--all",
            ]
        )
        for att in att_resp.get("data") or []:
            if not isinstance(att, Mapping):
                continue
            if att.get("volume-id") == volume_ocid and str(att.get("lifecycle-state") or "").upper() not in (
                "",
                "DETACHED",
            ):
                _detach_volume_and_wait_handoff(runner, str(att["id"]))

        runner.run_json(
            [
                "bv",
                "volume",
                "delete",
                "--volume-id",
                volume_ocid,
                "--force",
                "--wait-for-state",
                "TERMINATED",
            ]
        )
        return {
            "mode": "cross_ad_vcn_sync",
            "worker_ad": worker_ad,
            "drain_ad": drain_ad,
            "worker_private_ip": src_ip,
            "drain_private_ip": dst_ip,
            "instance_ocid": instance_ocid,
            "volume_ocid": volume_ocid,
            "synced_before_terminate": True,
            "terminated": True,
            "source_volume_deleted": True,
            "downgraded_vpu": None,
        }

    # Same-AD (PHX-AD-1 -> PHX-AD-1): terminate -> poll attachments -> downgrade 20 -> 0 VPU -> direct attach
    if drain_private_ip:
        _assert_private_vcn_ip(drain_private_ip, label="drain_private_ip")

    _terminate_instance_and_wait_handoff(runner, instance_ocid)

    att_resp = runner.run_json(
        [
            "compute",
            "volume-attachment",
            "list",
            "--instance-id",
            instance_ocid,
            "--all",
        ]
    )
    for att in att_resp.get("data") or []:
        if not isinstance(att, Mapping):
            continue
        if att.get("volume-id") == volume_ocid and str(att.get("lifecycle-state") or "").upper() not in (
            "",
            "DETACHED",
        ):
            _detach_volume_and_wait_handoff(runner, str(att["id"]))

    scale_block_volume_vpu(runner, volume_ocid, 0)

    attached_target: str | None = None
    if str(drain_instance_ocid).strip():
        if not runner.dry_run:
            vol_deadline = time.monotonic() + 180.0
            while time.monotonic() <= vol_deadline:
                v_resp = runner.run_json(["bv", "volume", "get", "--volume-id", volume_ocid])
                v_data = v_resp.get("data") if isinstance(v_resp, Mapping) else {}
                v_state = str((v_data if isinstance(v_data, Mapping) else {}).get("lifecycle-state") or "").upper()
                if v_state in ("", "AVAILABLE"):
                    break
                time.sleep(5.0)
        for att_attempt in range(18):
            try:
                runner.run_json(
                    [
                        "compute",
                        "volume-attachment",
                        "attach",
                        "--instance-id",
                        str(drain_instance_ocid).strip(),
                        "--volume-id",
                        volume_ocid,
                        "--type",
                        "paravirtualized",
                        "--wait-for-state",
                        "ATTACHED",
                    ],
                    no_retry=True,
                )
                break
            except RuntimeError as exc:
                low = str(exc).lower()
                if att_attempt < 17 and any(
                    tok in low for tok in ("available volume matching id", "conflict", "incorrectstate")
                ):
                    time.sleep(5.0)
                    continue
                raise
        attached_target = str(drain_instance_ocid).strip()

    return {
        "mode": "same_ad_zero_copy_downgrade",
        "worker_ad": worker_ad,
        "drain_ad": drain_ad,
        "worker_private_ip": src_ip,
        "instance_ocid": instance_ocid,
        "volume_ocid": volume_ocid,
        "synced_before_terminate": False,
        "terminated": True,
        "source_volume_deleted": False,
        "downgraded_vpu": 0,
        "attached_to_drain_instance": attached_target,
    }


# ---------------------------------------------------------------------------
# Shared CLI Entrypoint for `reproduce_study.sh` Pod Compute / Harvest / Aggregate
# ---------------------------------------------------------------------------


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="OCI co-located pod worker, G1-G4 golden harvester, and global Plane 2A runner."
    )
    sub = parser.add_subparsers(dest="subcommand", required=True)

    p_comp = sub.add_parser("compute-pod", help="Execute Plane 1 calling/scoring (and optional harvest) for one pod.")
    p_comp.add_argument("--pod", required=True)
    p_comp.add_argument("--manifest", default=str(DEFAULT_MANIFEST))
    p_comp.add_argument("--cache-dir", default=str(DEFAULT_CACHE_DIR))
    p_comp.add_argument("--engine-tag", default="v1.3.x-baseline")
    p_comp.add_argument("--vardictrust-bin", default=None)
    p_comp.add_argument("--arms", default=None)
    p_comp.add_argument("--baseline-results-dir", default=None)
    p_comp.add_argument("--drive-archive", default="off", choices=sorted(VALID_DRIVE_ARCHIVE_MODES))
    p_comp.add_argument("--rclone-remote", default=DEFAULT_RCLONE_REMOTE)
    p_comp.add_argument("--compute-only", action="store_true")
    p_comp.add_argument("--lock-held", action="store_true")
    p_comp.add_argument("--dry-run", action="store_true")

    p_harv = sub.add_parser("harvest-goldens", help="Execute G1-G4 golden & fixture harvest for one pod.")
    p_harv.add_argument("--pod", required=True)
    p_harv.add_argument("--manifest", default=str(DEFAULT_MANIFEST))
    p_harv.add_argument("--cache-dir", default=str(DEFAULT_CACHE_DIR))
    p_harv.add_argument("--engine-tag", default="v1.3.x-baseline")
    p_harv.add_argument("--vardictrust-bin", default=None)
    p_harv.add_argument("--lock-held", action="store_true")
    p_harv.add_argument("--dry-run", action="store_true")

    p_agg = sub.add_parser("global-plane2a", help="Execute global post-Plane-1 Plane 2A 18-claim shard pass.")
    p_agg.add_argument("--cache-dir", default=str(DEFAULT_CACHE_DIR))
    p_agg.add_argument("--engine-tag", default="v1.3.x-baseline")
    p_agg.add_argument("--max-pileups", type=int, default=3)
    p_agg.add_argument("--lock-held", action="store_true")
    p_agg.add_argument("--dry-run", action="store_true")

    return parser


def main(argv: Sequence[str] | None = None) -> int:
    args = build_parser().parse_args(list(argv) if argv is not None else None)
    if args.subcommand == "compute-pod":
        layout = resolve_run_layout(args.cache_dir, engine_tag=args.engine_tag)
        ledger = CheckpointLedger(layout["ledger_path"])
        plan = build_colocated_pod_execution_plan(
            args.pod,
            manifest_path=args.manifest,
            cache_dir=args.cache_dir,
            engine_tag=args.engine_tag,
            vardictrust_bin=args.vardictrust_bin,
            arms_filter=args.arms,
            baseline_results_dir=args.baseline_results_dir,
            drive_archive=args.drive_archive,
            rclone_remote=args.rclone_remote,
        )
        res = run_pod_compute_and_harvest_live(
            plan,
            ledger=ledger,
            dry_run=bool(args.dry_run),
            compute_only=bool(args.compute_only),
            lock_held=bool(args.lock_held),
        )
        print(json.dumps(res, sort_keys=True))
        return 0

    if args.subcommand == "harvest-goldens":
        layout = resolve_run_layout(args.cache_dir, engine_tag=args.engine_tag)
        ledger = CheckpointLedger(layout["ledger_path"])
        plan = build_colocated_pod_execution_plan(
            args.pod,
            manifest_path=args.manifest,
            cache_dir=args.cache_dir,
            engine_tag=args.engine_tag,
            vardictrust_bin=args.vardictrust_bin,
        )
        res = run_pod_compute_and_harvest_live(
            plan,
            ledger=ledger,
            dry_run=bool(args.dry_run),
            harvest_only=True,
            lock_held=bool(args.lock_held),
        )
        print(json.dumps(res, sort_keys=True))
        return 0

    if args.subcommand == "global-plane2a":
        layout = resolve_run_layout(args.cache_dir, engine_tag=args.engine_tag)
        ledger = CheckpointLedger(layout["ledger_path"])
        g_plan = build_global_plane2a_plan(
            cache_dir=args.cache_dir,
            engine_tag=args.engine_tag,
            ledger=ledger,
        )
        res = run_global_plane2a_live(
            g_plan,
            lock_held=bool(args.lock_held),
            dry_run=bool(args.dry_run),
            max_pileups=int(args.max_pileups),
        )
        print(json.dumps(res, sort_keys=True))
        return 0

    return 2


__all__ = [
    "ALL_CLAIM_IDS",
    "ALL_COMPUTE_PODS",
    "ColocatedPodExecutionPlan",
    "GlobalPlane2APlan",
    "OciAffinityWave",
    "OciPhase1Plan",
    "P0BootstrapPlan",
    "PILOT_PODS",
    "RETENTION_AFFINITY_CHAINS",
    "ShapePlacementCandidate",
    "UNSEEN_SOC_CALLERS",
    "UNSEEN_SOC_PODS",
    "UNSEEN_SOC_TARGETS",
    "UnseenSocCanaryDecision",
    "assert_pilot_gate_g_locked",
    "build_colocated_pod_execution_plan",
    "build_global_plane2a_plan",
    "build_parser",
    "evaluate_unseen_soc_chr22_canary",
    "handoff_completed_worker_to_drain",
    "main",
    "plan_oci_pod_waves",
    "plan_p0_and_scratch_g4_bootstrap",
    "run_global_plane2a_live",
    "run_pod_compute_and_harvest_live",
    "select_oci_shape_and_ad",
]


if __name__ == "__main__":
    raise SystemExit(main())
