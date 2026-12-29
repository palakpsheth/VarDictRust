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
import concurrent.futures
import dataclasses
from dataclasses import dataclass, field
import gzip
import hashlib
import ipaddress
import json
import logging
import math
import os
from pathlib import Path, PurePosixPath
import re
import secrets
import shutil
import subprocess
import sys
import tempfile
import threading
import time
from typing import Any, Callable, Literal, Mapping, Sequence

import pysam

_STUDY_DIR = Path(__file__).resolve().parent.parent
if str(_STUDY_DIR) not in sys.path:
    sys.path.insert(0, str(_STUDY_DIR))

from lib._conveyor import (  # noqa: E402
    DEFAULT_CACHE_DIR,
    DEFAULT_MANIFEST,
    REPO_ROOT,
    VALID_PODS,
    load_harness_module,
    pod_sort_key,
    read_mem_available_bytes,
    resolve_cache_paths,
    validate_media_backups_path,
)
from lib.caller_arms import (  # noqa: E402
    ArmInvocation,
    C15_C16_METHYLATION_DMR_BED,
    DEFAULT_CONTIG_SPAN_BY_REF,
    GRCH38_PRIMARY_CONTIGS,
    GRCH38_STRATUM_3_CONTIGS,
    HS37D5_PRIMARY_CONTIGS,
    HS37D5_STRATUM_3_CONTIGS,
    PRIMARY_CANONICAL_CONTIGS,
    WGS_LIBRARY_PREPS,
    _extract_bam_spec_paths,
    _read_fai_lengths,
    _resolve_bed_path,
    _resolve_item_alignment_path,
    _vcf_index_has_non_stratum3_contigs,
    build_arm_invocations,
    discover_nonempty_idxstats_contigs,
    get_contig_spans_for_ref,
    harmonize_bed_for_reference,
    is_grch37_ref,
    resolve_run_layout,
    seed_baseline_summaries,
    validate_engine_tag,
)
from lib.cohort_stager import (  # noqa: E402
    C06D4_MOESM10_BED,
    C06D4_PRJNA754686_DEST_PREFIX,
    DEFAULT_CLAIMS_MATRIX,
    CohortRow,
    DriveArchiveMode,
    VALID_DRIVE_ARCHIVE_MODES,
    assess_pod_cohort_readiness,
    compute_pod_peak_bytes,
    evict_pod,
    is_pod_completed_and_harvested,
    load_claims_matrix,
    materialize_pod,
    record_pod_completed,
    record_pod_harvested,
    resolve_cohort_calling_items,
    resolve_cohort_items,
    validate_sq_m5_preflight,
)
from lib.confusion_eval import (  # noqa: E402
    _build_tool_env,
    evaluate_unit_arms,
    prepare_somatic_aardvark,
    run_aardvark_phase_compare,
    should_skip_aardvark_low_ram,
)
from lib.drive_archive import (  # noqa: E402
    DEFAULT_RCLONE_REMOTE,
    DEFAULT_REMOTE_PREFIX,
    _remap_references_for_staging,
    classify_item_prep_tier,
    resolve_rclone_config_path,
)
from lib import engine_introspector as _engine_introspector  # noqa: E402
from lib.forensics_extractor import extract_unit_forensics_and_minibam  # noqa: E402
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
    MAX_OCI_BUDGET_USD,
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
from lib.vcn_prestage_peer import restore_retained_items_multi_tier  # noqa: E402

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

_CONFUSION_RATCHET = load_harness_module("confusion_ratchet")
_LOGGER = logging.getLogger(__name__)

_OCI_VCN_NETWORK = ipaddress.ip_network("10.42.0.0/16")

# GRCh38 primary autosome (chr1..chr22) vs chr22 & 320 Mb representative WGS stratum spans
_GRCH38_AUTOSOME_BP: float = 3_088_269_832.0
_GRCH38_CHR22_BP: float = 50_818_468.0
_WGS_REPRESENTATIVE_STRATUM_BP: float = 320_000_000.0
_WGS_REPRESENTATIVE_CONTIGS: str = "chr1,chr21,chr22"
_WGS_REPRESENTATIVE_CONTIGS_SPACED: str = "chr1 chr21 chr22"
_GRCH38_AUTOSOMES_SPACED: str = " ".join(f"chr{i}" for i in range(1, 23))
_GRCH38_AUTOSOMES_CSV: str = ",".join(f"chr{i}" for i in range(1, 23))
_VALID_UNSEEN_SOC_MODES: tuple[str, ...] = ("auto-canary", "full_autosome_oci", "stratum_320mb_oci")
_PHASE_COMPARE_CLAIMS: frozenset[str] = frozenset({"C15", "C16"})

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
class EvaluationUnitSpec:
    """Per-calling-unit analytical evaluation & forensics specification for Plane 1."""

    claim_id: str
    dataset_id: str
    item_id: str
    cohort: CohortRow
    alignment_path: Path
    normal_alignment_path: Path | None
    ref_fasta_id: str
    ref_fasta_path: Path
    rtg_sdf_dir: Path
    truth_vcf: Path | None
    eval_bed: Path | None
    paired_somatic: bool
    is_wgs: bool
    is_wt_blank: bool
    single_primer: bool
    enable_phase_compare: bool
    arm_vcfs: dict[str, Path]
    arm_stats_jsons: dict[str, Path]
    arm_modes: dict[str, str]
    arm_notes: dict[str, str]
    arm_shard_contigs: dict[str, tuple[str, ...]] = field(default_factory=dict)

    def to_dict(self) -> dict[str, Any]:
        return {
            "claim_id": self.claim_id,
            "dataset_id": self.dataset_id,
            "item_id": self.item_id,
            "alignment_path": str(self.alignment_path),
            "normal_alignment_path": str(self.normal_alignment_path) if self.normal_alignment_path else None,
            "ref_fasta_id": self.ref_fasta_id,
            "ref_fasta_path": str(self.ref_fasta_path),
            "rtg_sdf_dir": str(self.rtg_sdf_dir),
            "truth_vcf": str(self.truth_vcf) if self.truth_vcf else None,
            "eval_bed": str(self.eval_bed) if self.eval_bed else None,
            "paired_somatic": self.paired_somatic,
            "is_wgs": self.is_wgs,
            "is_wt_blank": self.is_wt_blank,
            "single_primer": self.single_primer,
            "enable_phase_compare": self.enable_phase_compare,
            "arm_vcfs": {k: str(v) for k, v in self.arm_vcfs.items()},
        }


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
    unseen_soc_mode: Literal["auto-canary", "full_autosome_oci", "stratum_320mb_oci"]
    unseen_soc_invocations: tuple[ArmInvocation, ...]
    gate_g_bin: Path | None
    gate_g_mask: str | None
    available_presets: tuple[str, ...] | None
    arm_a_wgs_stratum: str
    drive_archive: DriveArchiveMode = "off"
    rclone_remote: str = DEFAULT_RCLONE_REMOTE
    baseline_results_dir: Path | None = None
    evaluation_units: tuple[EvaluationUnitSpec, ...] = ()
    required_retained_item_ids: tuple[str, ...] = ()
    arms_filter: tuple[str, ...] | None = None
    datasets_filter: tuple[str, ...] | None = None
    force_rerun: bool = False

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
            "evaluation_unit_count": len(self.evaluation_units),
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
    require_pilot_pods: bool = True,
) -> dict[str, Any]:
    """
    Verify causal Stage-1 Gate G lock from `<cache_dir>/perf_budget_issue185/perf_budget_result.json`
    (`perf_budget_passed is True`, live binary provenance != `schema_smoke_default`) AND, when
    `require_pilot_pods=True` (default), verify every pod in `pilot_pods` (`P1..P3`) is
    `COMPLETED && HARVESTED`. Set `require_pilot_pods=False` for pre-Wave-1 local Stage-1 lock.
    Records durable `gate_g:issue185:locked` in `CheckpointLedger` and returns
    `{"gate_g_bin", "gate_g_bin_rel", "gate_g_mask", ...}`.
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

    checked_pilots: tuple[str, ...] = tuple(str(p) for p in pilot_pods) if require_pilot_pods else ()
    if require_pilot_pods:
        incomplete_pilots = [
            pod for pod in pilot_pods if not is_pod_completed_and_harvested(ledger, str(pod))
        ]
        if incomplete_pilots:
            raise RuntimeError(
                f"Refusing Gate G lock: pilot pods not COMPLETED && HARVESTED: {incomplete_pilots}"
            )

    raw_bin_rel = str(payload.get("gate_g_bin_rel") or "").strip()
    raw_bin = payload.get("gate_g_bin") or payload.get("vardictrust_bin") or payload.get("binary_path")
    if raw_bin:
        gate_g_bin = str(raw_bin).strip()
    elif raw_bin_rel:
        rel_posix = PurePosixPath(raw_bin_rel.lstrip("/"))
        if ".." in rel_posix.parts or not rel_posix.parts:
            raise RuntimeError(f"Refusing Gate G lock: unsafe gate_g_bin_rel {raw_bin_rel!r}")
        gate_g_bin = str(study_root.joinpath(*rel_posix.parts))
    else:
        gate_g_bin = str(_resolve_default_vardictrust_bin(study_root))

    if raw_bin_rel:
        gate_g_bin_rel = raw_bin_rel.lstrip("/")
    else:
        try:
            gate_g_bin_rel = str(Path(gate_g_bin).resolve().relative_to(study_root.resolve()))
        except ValueError:
            gate_g_bin_rel = "cargo-target/release/vardictrust-gate-g"

    raw_mask = payload.get("gate_g_mask", payload.get("recommended_gate_mask", "all"))
    gate_g_mask = str(raw_mask).strip() if raw_mask is not None and str(raw_mask).strip() else "all"

    ledger.record(
        {
            "key": "gate_g:issue185:locked",
            "phase": "GATE_G_LOCKED",
            "status": "LOCKED",
            "pilot_pods": list(checked_pilots),
            "require_pilot_pods": bool(require_pilot_pods),
            "gate_g_bin": gate_g_bin,
            "gate_g_bin_rel": gate_g_bin_rel,
            "gate_g_mask": gate_g_mask,
            "provenance": provenance,
        }
    )
    return {
        "gate_g_bin": gate_g_bin,
        "gate_g_bin_rel": gate_g_bin_rel,
        "gate_g_mask": gate_g_mask,
        "locked": True,
        "gate_g_locked": True,
        "perf_budget_passed": True,
        "require_pilot_pods": bool(require_pilot_pods),
        "provenance": provenance,
        "pilot_pods": checked_pilots,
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
    max_budget = float(getattr(spend_ledger, "max_budget_usd", MAX_OCI_BUDGET_USD))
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
    canary_cutoff_usd: float | None = None,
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
    base_cutoff = min(
        float(getattr(spend_ledger, "spawn_cutoff_usd", SPAWN_CUTOFF_OCI_USD)),
        SPAWN_CUTOFF_OCI_USD,
    )
    cutoff = (
        min(base_cutoff, float(canary_cutoff_usd))
        if canary_cutoff_usd is not None
        else base_cutoff
    )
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


def _is_excluded_unseen_soc_item(item: Mapping[str, Any]) -> bool:
    """Return True for TiN / HPC-6 and C08-D2 items excluded from the 6 unseen SoC pairs."""
    ds_id = str(item.get("dataset_id") or "").strip()
    if ds_id == "C08-D2" or ds_id == "HPC-6" or ds_id.startswith("HPC-6"):
        return True
    combined = f"{item.get('id', '')} {item.get('dest', '')}"
    return bool(re.search(r"(?:^|[^A-Za-z0-9])TiN(?:[^A-Za-z0-9]|$)", combined, re.IGNORECASE))


def _unseen_soc_region_args(
    unseen_soc_mode: Literal["auto-canary", "full_autosome_oci", "stratum_320mb_oci", "canary_chr22"],
) -> tuple[list[str], list[str]]:
    if unseen_soc_mode in ("canary_chr22", "auto-canary"):
        return ["--regions", "chr22"], ["--ctg_name", "chr22"]
    if unseen_soc_mode == "full_autosome_oci":
        return ["--regions", _GRCH38_AUTOSOMES_SPACED], ["--ctg_name", _GRCH38_AUTOSOMES_CSV]
    return ["--regions", _WGS_REPRESENTATIVE_CONTIGS_SPACED], ["--ctg_name", _WGS_REPRESENTATIVE_CONTIGS]


def _build_unseen_soc_invocations_for_pod(
    pod_id: str,
    *,
    manifest_items: Sequence[Mapping[str, Any]],
    prestage_dir: Path,
    soc_dir: Path,
    stats_dir: Path,
    references: Mapping[str, Any],
    unseen_soc_mode: Literal["auto-canary", "full_autosome_oci", "stratum_320mb_oci", "canary_chr22"],
) -> list[ArmInvocation]:
    """
    Build DeepSomatic:v1.11.0 and ClairS:v0.4.1 somatic tumor-normal invocations strictly
    for the 6 COLO829 / Hs578T x ILMN/HiFi/ONT pairs active in `pod_id` (`P6a`, `P6b`, `P7`),
    filtering TiN (`HPC-6`) and `C08-D2` out BEFORE splitting into tumors and normals.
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
        if _is_excluded_unseen_soc_item(raw_it):
            continue
        haystack = f"{raw_it.get('id', '')} {dest_s} {raw_it.get('dataset_id', '')}".upper()
        if not any(tok in haystack for tok in ("COLO829", "HS578T", "HS578")):
            continue
        active_soc_items.append(dict(raw_it))

    tumors = [it for it in active_soc_items if str(it.get("pod_id")) == pod_id and not _is_normal_unseen_soc_item(it)]
    normals = [it for it in active_soc_items if _is_normal_unseen_soc_item(it)]

    invocations: list[ArmInvocation] = []
    region_args_ds, region_args_cs = _unseen_soc_region_args(unseen_soc_mode)

    ds_image = PINNED_OCI_CONTAINER_IMAGES["deepsomatic"]
    cs_image = PINNED_OCI_CONTAINER_IMAGES["clairs"]
    docker_user = f"{os.getuid()}:{os.getgid()}"

    avail_mem_gib = max(8, int(read_mem_available_bytes() // (1024**3)))
    soc_threads = min(os.cpu_count() or 8, max(2, avail_mem_gib // 2))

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
        invocations.append(
            ArmInvocation(
                arm_id="Arm_SoC_deepsomatic",
                dataset_id=ds_id,
                item_id=item_id,
                argv=[
                    "docker",
                    "run",
                    "--rm",
                    "--user",
                    docker_user,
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
        cs_work_dir = soc_dir / ds_id / f"{item_id}.clairs_work"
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
                    "--user",
                    docker_user,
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
                    str(cs_work_dir),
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


def _autoload_gate_g_locked(study_root: Path) -> dict[str, Any] | None:
    lock_p = study_root / "logs" / "gate_g_locked.json"
    if not lock_p.is_file():
        return None
    try:
        data = json.loads(lock_p.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None
    if not isinstance(data, Mapping):
        return None
    if not (data.get("locked") is True or data.get("gate_g_locked") is True):
        return None
    if data.get("perf_budget_passed") is False:
        return None
    prov = str(data.get("provenance") or data.get("binary_provenance") or "").strip()
    if "schema_smoke" in prov.lower():
        return None
    return dict(data)


def _autoload_available_presets(study_root: Path, run_root: Path) -> tuple[str, ...] | None:
    for cand in (study_root / "logs" / "engine_capabilities.json", run_root / "engine_capabilities.json"):
        if not cand.is_file():
            continue
        try:
            data = json.loads(cand.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            continue
        if not isinstance(data, Mapping):
            continue
        for key in ("workflow_preset_tokens", "live_help_preset_tokens", "workflow_presets"):
            raw_list = data.get(key)
            if isinstance(raw_list, list) and raw_list:
                toks = tuple(str(x).strip() for x in raw_list if str(x).strip())
                if toks:
                    return toks
    return None


def _resolve_gate_g_bin_path(gate_g_info: Mapping[str, Any] | None, study_root: Path) -> Path | None:
    if gate_g_info is None:
        return None
    raw_rel = str(gate_g_info.get("gate_g_bin_rel") or "").strip()
    if raw_rel:
        rel_posix = PurePosixPath(raw_rel.lstrip("/"))
        if ".." in rel_posix.parts or not rel_posix.parts:
            raise ValueError(f"Unsafe gate_g_bin_rel in gate_g_info: {raw_rel!r}")
        return study_root.joinpath(*rel_posix.parts)
    raw_abs = str(gate_g_info.get("gate_g_bin") or "").strip()
    if raw_abs:
        return Path(raw_abs)
    return None


def _harmonize_eval_bed_for_reference(
    eval_bed: Path,
    *,
    ref_fasta_path: Path,
    ref_fasta_id: str,
    study_root: Path,
) -> Path:
    """
    Harmonize an evaluation BED against `<ref_fasta_path>.fai` (stripping contigs such as
    GRCh38 `*_alt` scaffolds absent from no-alt `GRCh38.d1.vd1`). When running against a
    truncated subset `.fai` in unit tests (e.g. 7-contig `hg19.fa.fai`), preserve canonical
    primary contigs matching `ref_fasta_id` so synthetic WGS stratum tests keep `chr21`/`chr22`.
    """
    fai_lens = _read_fai_lengths(ref_fasta_path)
    if not fai_lens:
        return eval_bed
    prim_for_ref = (
        frozenset(HS37D5_PRIMARY_CONTIGS)
        if is_grch37_ref(ref_fasta_id)
        else frozenset(GRCH38_PRIMARY_CONTIGS)
    )
    extra_primary = frozenset() if prim_for_ref.issubset(fai_lens) else prim_for_ref
    return harmonize_bed_for_reference(
        eval_bed,
        fasta_path=ref_fasta_path,
        study_root=study_root,
        extra_allowed_contigs=extra_primary,
    )


def _resolve_unit_truth_and_eval_bed(
    cohort: CohortRow,
    unit_item: Mapping[str, Any],
    prestage_dir: Path,
    ref_fasta_id: str,
    study_root: Path,
    *,
    ref_fasta_path: Path | None = None,
) -> tuple[Path | None, Path | None]:
    """
    Resolve truth VCF and evaluation BED for a unit, defaulting eval_bed to:
      1. item's explicit eval_bed / bed_path (incl. C06-D4 MOESM10)
      2. cohort's staged truth HC BED under prestage/static/truth/
      3. fallback `.fai` autosome BED under `<study_root>/tmp/eval_beds/<ref_fasta_id>.autosomes.bed`.
    """
    truth_dir = prestage_dir / "static" / "truth"
    explicit_truth = unit_item.get("truth_vcf")
    truth_vcf: Path | None = Path(str(explicit_truth)) if explicit_truth else None

    explicit_bed_raw = unit_item.get("eval_bed") or unit_item.get("bed_path")
    dest_s = str(unit_item.get("dest") or "")
    item_id = str(unit_item.get("id") or "")
    if cohort.dataset_id == "C06-D4" and (
        dest_s.startswith(C06D4_PRJNA754686_DEST_PREFIX) or "SRR154615" in item_id
    ):
        explicit_bed_raw = str(C06D4_MOESM10_BED)
    item_bed = _resolve_bed_path(str(explicit_bed_raw) if explicit_bed_raw else None, prestage_dir)

    donor = cohort.donor_group_id
    is_sv = cohort.claim_id == "C08"
    use_37 = is_grch37_ref(ref_fasta_id)

    truth_candidates: list[tuple[str, str | None]] = []
    if donor == "HG002":
        if is_sv:
            truth_candidates.append(
                ("HG002_GRCh38_v5.0q_stvar.vcf.gz", "HG002_GRCh38_v5.0q_stvar.benchmark.bed")
            )
        truth_candidates.append(
            ("HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz", "HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed")
        )
    elif donor == "HG003":
        truth_candidates.append(
            ("HG003_GRCh38_1_22_v4.2.1_benchmark.vcf.gz", "HG003_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed")
        )
    elif donor == "HG004":
        truth_candidates.append(
            ("HG004_GRCh38_1_22_v4.2.1_benchmark.vcf.gz", "HG004_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed")
        )
    elif donor == "HG001":
        truth_candidates.append(
            ("HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz", "HG001_GRCh38_1_22_v4.2.1_benchmark.bed")
        )
    elif donor == "HG005":
        if use_37:
            truth_candidates.append(
                ("HG005_GRCh37_1_22_v4.2.1_benchmark.vcf.gz", "HG005_GRCh37_1_22_v4.2.1_benchmark.bed")
            )
        else:
            truth_candidates.append(
                ("HG005_GRCh38_1_22_v4.2.1_benchmark.vcf.gz", "HG005_GRCh38_1_22_v4.2.1_benchmark.bed")
            )
    elif donor == "HG008":
        if is_sv:
            truth_candidates.append(("HG008_V0.6_stvar_PASS.vcf.gz", "HG008_V0.6_clonal.bed"))
        truth_candidates.append(("HG008_v0.4_smvar.vcf.gz", "HG008_v0.4_smvar_all.bed"))
    elif donor == "HCC1395":
        truth_candidates.extend(
            [
                ("high-confidence_sINDEL_sSNV_in_HC_regions_v1.2.1.merged.vcf.gz", "SEQC2_v1.2.1_HC.bed"),
                ("SEQC2_v1.2.1_sSNV.vcf.gz", "SEQC2_v1.2.1_HC.bed"),
            ]
        )
    elif donor == "COLO829":
        if is_sv:
            truth_candidates.append(("truthset_somaticSVs_COLO829.grch38.normalized.vcf.gz", None))
        truth_candidates.append(
            ("COLO-829-NovaSeq--COLO-829BL-NovaSeq.snv.indel.final.v6.annotated.HighConfidence.final.vcf.gz", None)
        )
        truth_candidates.append(
            ("COLO-829-NovaSeq--COLO-829BL-NovaSeq.snv.indel.final.v6.annotated.vcf", None)
        )
    elif donor == "HS578T":
        truth_candidates.append(
            ("castle/Hs578_orthogonal-tools-benchmark_somatic-only.vcf.gz", "castle/Hs578_orthogonal-tools-benchmark.bed")
        )
    elif donor == "SEQC2_SAMN16786361":
        truth_candidates.append(("SEQC2_KnownPositives_hg19ToHg38.vcf.gz", None))
    elif donor == "HORIZON_HD780":
        truth_candidates.append(
            ("c07d1_horizon_hd780_cfdna_grch38.vcf", "c07d1_horizon_hd780_cfdna_grch38.bed")
        )
    elif donor == "HORIZON_HD829":
        truth_candidates.append(
            ("c06d2_horizon_hd829_myeloid_grch38.vcf", "c06d2_horizon_hd829_myeloid_grch38.bed")
        )
    elif donor == "CANARY_PRJNA417811":
        truth_candidates.append(
            ("HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz", "HG001_GRCh38_1_22_v4.2.1_benchmark.bed")
        )
    elif donor == "1000G_NON_EUR_N3":
        sample_hit = next(
            (sm for sm in ("NA19240", "HG00733", "HG02723") if sm in item_id or sm in dest_s),
            None,
        )
        if sample_hit:
            truth_candidates.append(
                (f"1000g_nygc/{sample_hit}.GRCh38.nygc_phased.vcf.gz", "1000g_nygc/GRCh38_1000g_strict_mask.bed")
            )

    repo_truth_dir = _STUDY_DIR / "config" / "truth"
    truth_hc_bed: Path | None = None
    for vcf_rel, bed_rel in truth_candidates:
        v_cand = truth_dir / vcf_rel
        if not v_cand.is_file():
            v_cand = repo_truth_dir / vcf_rel
        b_cand = (truth_dir / bed_rel) if bed_rel else None
        if b_cand is not None and not b_cand.is_file():
            b_cand = repo_truth_dir / bed_rel
        if truth_vcf is None and v_cand.is_file():
            truth_vcf = v_cand
        if truth_hc_bed is None and b_cand is not None and b_cand.is_file():
            truth_hc_bed = b_cand

    eval_bed: Path | None
    if unit_item.get("_auto_calling_bed") and item_bed is not None and item_bed.is_file():
        if (
            truth_hc_bed is not None
            and truth_hc_bed.is_file()
            and item_bed.resolve() != truth_hc_bed.resolve()
        ):
            pair_key = hashlib.sha256(
                f"{item_bed.resolve()}::{truth_hc_bed.resolve()}".encode("utf-8")
            ).hexdigest()[:10]
            intersect_dst = (
                study_root
                / "tmp"
                / "eval_beds"
                / f"{cohort.dataset_id}.{pair_key}.target_hc.bed"
            )
            if intersect_dst.is_file() and intersect_dst.stat().st_size > 0:
                eval_bed = intersect_dst
            else:
                eval_bed = _intersect_bed_files(item_bed, truth_hc_bed, intersect_dst)
        else:
            eval_bed = item_bed
    elif item_bed is not None and item_bed.is_file():
        eval_bed = item_bed
    elif truth_hc_bed is not None and truth_hc_bed.is_file():
        eval_bed = truth_hc_bed
    elif item_bed is not None:
        eval_bed = item_bed
    else:
        eval_bed = study_root / "tmp" / "eval_beds" / f"{ref_fasta_id}.autosomes.bed"

    if ref_fasta_path is not None and eval_bed is not None and eval_bed.is_file():
        eval_bed = _harmonize_eval_bed_for_reference(
            eval_bed,
            ref_fasta_path=ref_fasta_path,
            ref_fasta_id=ref_fasta_id,
            study_root=study_root,
        )

    return truth_vcf, eval_bed


_C06D2_HD829_BED: Path = _STUDY_DIR / "config" / "truth" / "c06d2_horizon_hd829_myeloid_grch38.bed"
_C07D1_HD780_BED: Path = _STUDY_DIR / "config" / "truth" / "c07d1_horizon_hd780_cfdna_grch38.bed"
_C08D3_FLT3_REGION_GRCH38: str = "chr13:28018200-28034600"
_TP53_DUPLEX_REGION_GRCH38: str = "chr17:7668400-7687600"
_BRCA2_ADAPTOR_REGION_GRCH38: str = "chr13:32683800-32684100"
_DEDUP_B2_MARKER: str = "[deduped_from_arm=Arm_B2]"
_DEDUP_FROM_ARM_RE = re.compile(r"\[deduped_from_arm=([A-Za-z0-9_.-]+)\]")
_SHARD_DEDUP_FROM_ARM_RE = re.compile(r"\[shard_deduped_from_arm=([A-Za-z0-9_.,-]+)\]")
_FILTERED_TARGET_BED_CACHE: dict[tuple[str, tuple[str, ...]], Path] = {}
_PARSED_BED_LINES_CACHE: dict[str, tuple[int, dict[str, list[str]]]] = {}


def _discover_non_wgs_covered_spans(
    aln_path: Path,
    fasta_path: Path | None = None,
    *,
    pad_bp: int = 500,
    merge_gap_bp: int = 50_000,
) -> list[tuple[str, int, int]]:
    """
    Discover non-empty 0-based `(contig, start0, end0)` intervals for a staged non-WGS
    CRAM/BAM strictly via O(1) `.crai` / `.bai` index metadata (zero read-stream decode),
    filtering out non-primary decoy/alt contigs and single-slice stray off-target noise.
    """
    if not aln_path.is_file():
        return []
    fai_lens = _read_fai_lengths(fasta_path)
    crai_p = Path(f"{aln_path}.crai")

    if aln_path.suffix.lower() == ".cram" and crai_p.is_file():
        try:
            with pysam.AlignmentFile(str(aln_path), "rc", check_sq=False) as af:
                refs = tuple(af.references)
                lens = tuple(af.lengths)
            raw_spans: dict[str, list[tuple[int, int]]] = {}
            slice_counts: dict[str, int] = {}
            excl_bytes: dict[str, int] = {}
            container_refs: dict[tuple[int, int], list[tuple[str, int]]] = {}
            ordered_ctgs: list[str] = []

            with gzip.open(crai_p, "rt", encoding="utf-8", errors="ignore") as gz:
                for line in gz:
                    parts = line.strip().split("\t")
                    if len(parts) < 3 or not parts[0] or parts[0] == "-1":
                        continue
                    try:
                        rid = int(parts[0])
                        aln_start = int(parts[1])
                        aln_span = int(parts[2])
                        cont_off = int(parts[3]) if len(parts) > 3 else 0
                        sl_off = int(parts[4]) if len(parts) > 4 else 0
                        sl_bytes = int(parts[5]) if len(parts) > 5 else 0
                    except ValueError:
                        continue
                    if not (0 <= rid < len(refs)) or aln_span <= 0:
                        continue
                    ctg = refs[rid]
                    clen = int(lens[rid])
                    if clen <= 0:
                        continue
                    eff_len = min(clen, fai_lens[ctg]) if (ctg in fai_lens and fai_lens[ctg] > 0) else clen
                    s0 = max(0, min(aln_start - 1, eff_len - 1))
                    e0 = max(s0 + 1, min(eff_len, aln_start - 1 + aln_span))
                    if ctg not in raw_spans:
                        ordered_ctgs.append(ctg)
                        raw_spans[ctg] = []
                    raw_spans[ctg].append((s0, e0))
                    slice_counts[ctg] = slice_counts.get(ctg, 0) + 1
                    container_refs.setdefault((cont_off, sl_off), []).append((ctg, max(0, sl_bytes)))

            for entries in container_refs.values():
                if len(entries) == 1:
                    ctg0, b0 = entries[0]
                    excl_bytes[ctg0] = excl_bytes.get(ctg0, 0) + b0

            prim_ctgs = [c for c in ordered_ctgs if c in PRIMARY_CANONICAL_CONTIGS]
            cand_ctgs = prim_ctgs if prim_ctgs else ordered_ctgs
            if len(cand_ctgs) > 1:
                max_slices = max(slice_counts.get(c, 0) for c in cand_ctgs)
                tot_excl = sum(excl_bytes.get(c, 0) for c in cand_ctgs)
                kept: list[str] = []
                for c in cand_ctgs:
                    sc = slice_counts.get(c, 0)
                    eb = excl_bytes.get(c, 0)
                    # Filter isolated single-slice off-target noise (<8 KiB and <0.5% of exclusive slice bytes)
                    if (
                        sc == 1
                        and max_slices >= 3
                        and tot_excl >= 32_768
                        and 0 < eb < 8192
                        and eb < tot_excl * 0.005
                    ):
                        continue
                    kept.append(c)
                if kept:
                    cand_ctgs = kept

            out_spans: list[tuple[str, int, int]] = []
            ref_len_map = {refs[i]: int(lens[i]) for i in range(len(refs))}
            for c in cand_ctgs:
                clen = ref_len_map.get(c, 0)
                eff_len = min(clen, fai_lens[c]) if (c in fai_lens and fai_lens[c] > 0) else clen
                padded = sorted(
                    (max(0, s0 - pad_bp), min(eff_len, e0 + pad_bp))
                    for s0, e0 in raw_spans[c]
                )
                merged: list[tuple[int, int]] = [padded[0]]
                for s0, e0 in padded[1:]:
                    if s0 <= merged[-1][1] + merge_gap_bp:
                        merged[-1] = (merged[-1][0], max(merged[-1][1], e0))
                    else:
                        merged.append((s0, e0))
                for s0, e0 in merged:
                    if e0 > s0:
                        out_spans.append((c, s0, e0))
            if out_spans:
                return out_spans
        except Exception:
            pass

    covered_idx = discover_nonempty_idxstats_contigs(aln_path, fasta_path=fasta_path, primary_only=True)
    return [(ctg, 0, int(clen)) for ctg, clen in covered_idx if int(clen) > 0]


def _write_non_wgs_spans_bed(
    spans: Sequence[tuple[str, int, int]],
    dst_bed: Path,
) -> Path:
    """Materialize an atomic 4-column 0-based target BED for non-WGS covered spans."""
    lines = [
        f"{ctg}\t{int(s0)}\t{int(e0)}\t{ctg}_{int(s0)}_{int(e0)}\n"
        for ctg, s0, e0 in spans
        if int(e0) > int(s0)
    ]
    payload = "".join(lines)
    if dst_bed.is_file():
        try:
            if dst_bed.read_text(encoding="utf-8") == payload:
                return dst_bed
        except OSError:
            pass
    dst_bed.parent.mkdir(parents=True, exist_ok=True)
    tmp = dst_bed.with_name(f".{dst_bed.name}.tmp.{os.getpid()}.{secrets.token_hex(4)}")
    try:
        tmp.write_text(payload, encoding="utf-8")
        os.replace(tmp, dst_bed)
    finally:
        tmp.unlink(missing_ok=True)
    return dst_bed


def _load_parsed_bed_lines_by_chrom(base_bed: Path) -> tuple[int, dict[str, list[str]], list[str]]:
    """Parse `base_bed` rows grouped by chromosome once per `(path, mtime_ns)` in memory."""
    resolved = str(base_bed.resolve())
    st_ns = base_bed.stat().st_mtime_ns
    cache_key = f"{resolved}::{st_ns}"
    cached = _PARSED_BED_LINES_CACHE.get(cache_key)
    if cached is not None:
        tot, by_c = cached
        return tot, by_c, list(by_c.keys())
    by_chrom: dict[str, list[str]] = {}
    total_rows = 0
    with open(base_bed, "r", encoding="utf-8") as fh:
        for raw in fh:
            ln = raw.strip()
            if not ln or ln.startswith(("#", "track ", "browser ")):
                continue
            cols = ln.split("\t", 3)
            if len(cols) < 3:
                continue
            total_rows += 1
            by_chrom.setdefault(cols[0], []).append(ln + "\n")
    _PARSED_BED_LINES_CACHE[cache_key] = (total_rows, by_chrom)
    return total_rows, by_chrom, list(by_chrom.keys())


def _cached_filter_target_bed_to_contigs(
    base_bed: Path,
    covered_ctgs: Sequence[str],
    study_root: Path,
) -> Path:
    """Filter `base_bed` to `covered_ctgs` once per unique contig subset under `<study_root>/tmp/`."""
    norm_ctgs = tuple(sorted({str(c).strip() for c in covered_ctgs if str(c).strip()}))
    if not norm_ctgs or not base_bed.is_file():
        return base_bed
    prim_all = set(GRCH38_PRIMARY_CONTIGS) | set(HS37D5_PRIMARY_CONTIGS)
    if not any(c in prim_all for c in norm_ctgs):
        return Path("")
    total_rows, by_chrom, ordered_chroms = _load_parsed_bed_lines_by_chrom(base_bed)
    exact_set = set(norm_ctgs)
    if ordered_chroms and all(c in exact_set for c in ordered_chroms):
        return base_bed
    sha10 = hashlib.sha256(",".join(norm_ctgs).encode("utf-8")).hexdigest()[:10]
    dst = study_root / "tmp" / "non_wgs_target_beds" / f"{base_bed.stem}.{sha10}.bed"
    cache_key = (str(dst), norm_ctgs)
    cached = _FILTERED_TARGET_BED_CACHE.get(cache_key)
    if cached is not None and cached.is_file():
        return cached
    if dst.is_file() and dst.stat().st_size > 0:
        _FILTERED_TARGET_BED_CACHE[cache_key] = dst
        return dst

    toggled_set = exact_set | {(c[3:] if c.startswith("chr") else f"chr{c}") for c in exact_set}
    exact_chunks = [by_chrom[c] for c in ordered_chroms if c in exact_set]
    chosen_chunks = exact_chunks if exact_chunks else [by_chrom[c] for c in ordered_chroms if c in toggled_set]
    chosen_count = sum(len(ch) for ch in chosen_chunks)
    if chosen_count == 0 or chosen_count >= total_rows:
        return base_bed

    dst.parent.mkdir(parents=True, exist_ok=True)
    tmp = dst.with_name(f".{dst.name}.tmp.{os.getpid()}.{secrets.token_hex(4)}")
    try:
        tmp.write_text("".join("".join(ch) for ch in chosen_chunks), encoding="utf-8")
        os.replace(tmp, dst)
    finally:
        tmp.unlink(missing_ok=True)
    _FILTERED_TARGET_BED_CACHE[cache_key] = dst
    return dst


def _resolve_non_wgs_calling_target(
    cohort: CohortRow,
    item: Mapping[str, Any],
    *,
    prestage_dir: Path,
    study_root: Path,
    remapped_refs: Mapping[str, Any],
) -> dict[str, Any]:
    """
    Prevent 24-contig WGS shard explosions and empty-contig scans on non-WGS cohorts
    (targeted panels, amplicons, UMI capture, CRISPR, RNA, WES) by resolving:
      1. Explicit item `bed_path` or `region` (preserved verbatim).
      2. Curated cohort/item panel BEDs or exact target regions.
      3. Indexed `.crai` / `.bai` covered-contig exome/driver BED or covered-span 4-col BED
         (or single `-R <contig>:<start>-<end>` when <=1 covered interval), so every non-WGS
         invocation runs unsharded (`contig_shards == ()`) with zero empty-contig scans.
    """
    enriched = dict(item)
    if cohort.library_prep in WGS_LIBRARY_PREPS:
        return enriched

    aln_p = _resolve_item_alignment_path(enriched, prestage_dir)
    ref_id = str(enriched.get("ref_fasta_id") or (cohort.ref_fasta_ids[0] if cohort.ref_fasta_ids else "GRCh38.d1.vd1"))
    ref_cfg = remapped_refs.get(ref_id) or {}
    ref_fa = Path(str(ref_cfg["fasta_path"])) if ref_cfg.get("fasta_path") else None

    def _harmonize_bed_str(raw_bp: str | Path) -> str:
        resolved_bp = _resolve_bed_path(str(raw_bp), prestage_dir)
        if resolved_bp is None or not resolved_bp.is_file():
            return str(raw_bp)
        harmonized = harmonize_bed_for_reference(
            resolved_bp,
            fasta_path=ref_fa,
            study_root=study_root,
            alignment_paths=(aln_p,) if aln_p is not None else (),
        )
        return str(harmonized) if harmonized != resolved_bp else str(raw_bp)

    if enriched.get("bed_path"):
        enriched["bed_path"] = _harmonize_bed_str(str(enriched["bed_path"]))
        return enriched
    if str(enriched.get("region") or "").strip():
        return enriched

    ds = cohort.dataset_id
    iid = str(enriched.get("id") or "")
    dest_s = str(enriched.get("dest") or "")
    if aln_p is None:
        return enriched

    # Tier 1: Curated panel BEDs & exact target regions
    if ds == "C06-D4" and C06D4_MOESM10_BED.is_file():
        enriched["bed_path"] = _harmonize_bed_str(C06D4_MOESM10_BED)
        return enriched
    if ds == "C06-D2" and _C06D2_HD829_BED.is_file():
        enriched["bed_path"] = _harmonize_bed_str(_C06D2_HD829_BED)
        return enriched
    if ds == "C07-D1" and _C07D1_HD780_BED.is_file():
        enriched["bed_path"] = _harmonize_bed_str(_C07D1_HD780_BED)
        return enriched
    if ds == "C08-D3":
        # Scope C08-D3 AML FLT3-ITD strictly to chr13 FLT3 exons unless non-canonical BAM/CRAM in test
        if not is_grch37_ref(ref_id):
            enriched["region"] = _C08D3_FLT3_REGION_GRCH38
            return enriched
    if ds == "C07-D2" and ("adaptor" in iid.lower() or "adaptor" in dest_s.lower()):
        adaptor_bed = prestage_dir / "static" / "truth" / "brca2_adaptor.bed"
        if adaptor_bed.is_file():
            enriched["bed_path"] = _harmonize_bed_str(adaptor_bed)
        else:
            enriched["region"] = _BRCA2_ADAPTOR_REGION_GRCH38
        return enriched
    if ds in ("C13-D1", "C18-D1"):
        enriched["region"] = _TP53_DUPLEX_REGION_GRCH38
        return enriched
    if ds == "C13-D2":
        idt_bed = prestage_dir / "static" / "truth" / "SEQC2_IDT_hg38.bed"
        if idt_bed.is_file():
            enriched["bed_path"] = _harmonize_bed_str(idt_bed)
            return enriched
    if ds == "C13-D3":
        qgn_bed = prestage_dir / "static" / "truth" / "qiaseq_spe_grch38.amp8.bed"
        if qgn_bed.is_file():
            enriched["bed_path"] = _harmonize_bed_str(qgn_bed)
            return enriched
    if ds == "C13-D4" and ("ILM2" in iid or "ILM2" in dest_s):
        ilm_bed = prestage_dir / "static" / "truth" / "SEQC2_ILM_hg38.bed"
        if ilm_bed.is_file():
            enriched["bed_path"] = _harmonize_bed_str(ilm_bed)
            return enriched
    if ds == "HPC-5":
        if "ILM" in iid or "ILM" in dest_s:
            ilm_bed = prestage_dir / "static" / "truth" / "SEQC2_ILM_hg38.bed"
            if ilm_bed.is_file():
                enriched["bed_path"] = _harmonize_bed_str(ilm_bed)
                return enriched
        elif "IDT" in iid or "IDT" in dest_s:
            idt_bed = prestage_dir / "static" / "truth" / "SEQC2_IDT_hg38.bed"
            if idt_bed.is_file():
                enriched["bed_path"] = _harmonize_bed_str(idt_bed)
                return enriched

    # Tier 2: Candidate exome/coding+driver BED (for non-CRISPR GRCh38 coding/panel/WES/RNA cohorts)
    #         narrowed strictly to `.crai`/`.bai` covered contigs, or covered-span BED / single `-R`
    cand_base_bed: Path | None = None
    if ds in ("C04-D1", "C04-D2", "C14-D1", "C14-D2"):
        cand_p = prestage_dir / "static" / "truth" / "seqc2_hg38.exome_regions.bed"
        if cand_p.is_file():
            cand_base_bed = cand_p
    if (
        cand_base_bed is None
        and not is_grch37_ref(ref_id)
        and cohort.claim_id != "C09"
        and ds != "HPC-7"
    ):
        cand_cds = prestage_dir / "static" / "truth" / "GRCh38_refseq_cds_plus_drivers.bed"
        if cand_cds.is_file():
            cand_base_bed = cand_cds

    covered_spans = _discover_non_wgs_covered_spans(aln_p, ref_fa)
    covered_ctgs = list(dict.fromkeys(ctg for ctg, _s0, _e0 in covered_spans))

    if covered_spans:
        if cand_base_bed is not None:
            filtered_bed = _cached_filter_target_bed_to_contigs(cand_base_bed, covered_ctgs, study_root)
            if filtered_bed.name and filtered_bed.is_file():
                enriched["bed_path"] = _harmonize_bed_str(filtered_bed)
                enriched["_auto_calling_bed"] = True
                return enriched
        if len(covered_spans) == 1:
            ctg0, s0, e0 = covered_spans[0]
            enriched["region"] = f"{ctg0}:{max(1, s0 + 1)}-{max(s0 + 1, e0)}"
            return enriched
        safe_id = re.sub(r"[^A-Za-z0-9._-]+", "_", iid or aln_p.stem)
        spans_bed = _write_non_wgs_spans_bed(
            covered_spans,
            study_root / "tmp" / "non_wgs_target_beds" / f"{ds}.{safe_id}.covered_spans.bed",
        )
        enriched["bed_path"] = _harmonize_bed_str(spans_bed)
        enriched["_auto_calling_bed"] = True
        return enriched

    if cand_base_bed is not None:
        enriched["bed_path"] = _harmonize_bed_str(cand_base_bed)
        enriched["_auto_calling_bed"] = True
    return enriched


def _extract_deduped_from_arm(notes: str | None) -> str | None:
    """Extract `<arm_id>` from `[deduped_from_arm=<arm_id>]` in `notes`, or None."""
    if not notes:
        return None
    m = _DEDUP_FROM_ARM_RE.search(notes)
    return m.group(1) if m else None


def _extract_all_dedup_parent_arms(inv: ArmInvocation) -> tuple[str, ...]:
    """Return ordered unique parent `arm_id`s referenced by full-arm or shard-level dedup markers."""
    parents: list[str] = []
    seen: set[str] = set()
    direct = _extract_deduped_from_arm(inv.notes)
    if direct and direct not in seen:
        seen.add(direct)
        parents.append(direct)
    for sh in inv.contig_shards:
        sh_src = _extract_deduped_from_arm(sh.notes)
        if sh_src and sh_src not in seen:
            seen.add(sh_src)
            parents.append(sh_src)
    if inv.notes:
        m = _SHARD_DEDUP_FROM_ARM_RE.search(inv.notes)
        if m:
            for tok in m.group(1).split(","):
                t = tok.strip()
                if t and t not in seen:
                    seen.add(t)
                    parents.append(t)
    return tuple(parents)


def _is_vardictrust_dedup_eligible(inv: ArmInvocation) -> bool:
    """Return True iff `inv` is a supported VarDictRust invocation (excluding `Arm_SoC_*`)."""
    if inv.expected_unsupported:
        return False
    if inv.arm_id.startswith("Arm_SoC"):
        return False
    if inv.mode in ("soc_unseen_oci", "soc_local", "soc_published"):
        return False
    return True


def _output_format_suffix(path: Path) -> str:
    name = path.name.lower()
    for suf in (".splice.tsv", ".pileup.var", ".header.var", ".vcf.gz", ".vcf.bgz", ".bgz", ".vcf"):
        if name.endswith(suf):
            return suf
    return path.suffix.lower()


def _dedup_notes_with_source(
    notes: str,
    src_arm_id: str,
    orig_argv: Sequence[str],
    *,
    was_sharded: bool = False,
) -> str:
    parts = [notes.strip()] if notes and notes.strip() else []
    marker = f"[deduped_from_arm={src_arm_id}]"
    if marker not in (notes or ""):
        parts.append(marker)
    if "--csi" in orig_argv and "[index=csi]" not in (notes or ""):
        parts.append("[index=csi]")
    elif (
        "--tbi" not in orig_argv
        and "--index" not in orig_argv
        and not was_sharded
        and "[index=none]" not in (notes or "")
    ):
        parts.append("[index=none]")
    return " ".join(parts)


def _normalized_arm_cli_signature(inv: ArmInvocation) -> tuple[str, ...]:
    """
    Normalize non-output CLI tokens of a VarDictRust invocation (stripping ONLY `--output`/`-o`
    and `--stats-json` while preserving `--tbi` vs `--csi` and all functional flags).
    """
    sig: list[str] = []
    skip_next = False
    for tok in inv.argv:
        if skip_next:
            skip_next = False
            continue
        if tok in ("--output", "-o", "--stats-json"):
            skip_next = True
            continue
        if tok.startswith(("--output=", "-o=", "--stats-json=")):
            continue
        if tok == "--index":
            sig.append("--tbi")
            continue
        sig.append(str(tok))
    return tuple(sig)


def _can_full_dedup_arm_from_source(src_inv: ArmInvocation, dst_inv: ArmInvocation) -> bool:
    """Return True iff `dst_inv` has 100% identical non-output CLI signature and shard layout to `src_inv`."""
    if src_inv.arm_id == dst_inv.arm_id:
        return False
    if not _is_vardictrust_dedup_eligible(src_inv) or not _is_vardictrust_dedup_eligible(dst_inv):
        return False
    if src_inv.dataset_id != dst_inv.dataset_id or src_inv.item_id != dst_inv.item_id:
        return False
    if src_inv.mode != dst_inv.mode:
        return False
    if _output_format_suffix(src_inv.out_path) != _output_format_suffix(dst_inv.out_path):
        return False
    if _extract_deduped_from_arm(dst_inv.notes) == src_inv.arm_id:
        return True
    if not src_inv.argv or not dst_inv.argv:
        return False
    if src_inv.contig != dst_inv.contig:
        return False
    if _normalized_arm_cli_signature(src_inv) != _normalized_arm_cli_signature(dst_inv):
        return False
    if len(src_inv.contig_shards) != len(dst_inv.contig_shards):
        return False
    for sh_src, sh_dst in zip(src_inv.contig_shards, dst_inv.contig_shards):
        if sh_src.contig != sh_dst.contig:
            return False
        if _normalized_arm_cli_signature(sh_src) != _normalized_arm_cli_signature(sh_dst):
            return False
    return True


def _can_dedup_arm_b2_cal_from_b2(b2_inv: ArmInvocation, cal_inv: ArmInvocation) -> bool:
    """Return True iff `Arm_B2_cal` has 100% identical non-output CLI flags to `Arm_B2`."""
    if b2_inv.arm_id != "Arm_B2" or cal_inv.arm_id != "Arm_B2_cal":
        return False
    return _can_full_dedup_arm_from_source(b2_inv, cal_inv)


def _strip_single_flag_token(sig: Sequence[str], flag: str) -> tuple[tuple[str, ...], int]:
    out: list[str] = []
    removed = 0
    for tok in sig:
        if tok == flag:
            removed += 1
        else:
            out.append(tok)
    return tuple(out), removed


def _has_non_nm005_calibration_flags(sig: Sequence[str]) -> bool:
    for tok in sig:
        if tok in ("--hotspot", "--orientation-bias", "--noise-model", "--vcf-all-alleles", "--all-alleles"):
            return True
        if tok.startswith(("--hotspot=", "--orientation-bias=", "--noise-model=")) and tok != "--noise-model=0.005":
            return True
    return False


def _is_wgs_nm005_only_arm_b2_cal(
    cal_inv: ArmInvocation,
    b2_inv: ArmInvocation | None,
) -> bool:
    """
    Return True iff `cal_inv` is a 24-contig WGS `Arm_B2_cal` that differs from `Arm_B2`
    strictly by `--noise-model=0.005` (with ZERO `--hotspot*`, `--orientation-bias*`,
    `--vcf-all-alleles`, or other extra calibration flags).
    """
    if cal_inv.arm_id != "Arm_B2_cal" or len(cal_inv.contig_shards) < 24:
        return False
    if not _is_wgs_arm_invocation(cal_inv):
        return False
    cal_sig = _normalized_arm_cli_signature(cal_inv)
    if _has_non_nm005_calibration_flags(cal_sig):
        return False

    if b2_inv is not None and b2_inv.argv:
        if _extract_invocation_preset(b2_inv.argv) != _extract_invocation_preset(cal_inv.argv):
            return False
        b2_sig = _normalized_arm_cli_signature(b2_inv)
        if "--noise-model=0.005" in b2_sig:
            return False
        cal_stripped, removed = _strip_single_flag_token(cal_sig, "--noise-model=0.005")
        if removed != 1 or cal_stripped != b2_sig:
            return False
        if len(b2_inv.contig_shards) != len(cal_inv.contig_shards):
            return False
        for sh_b2, sh_cal in zip(b2_inv.contig_shards, cal_inv.contig_shards):
            if sh_b2.contig != sh_cal.contig:
                return False
            sh_b2_sig = _normalized_arm_cli_signature(sh_b2)
            sh_cal_sig = _normalized_arm_cli_signature(sh_cal)
            if _has_non_nm005_calibration_flags(sh_cal_sig):
                return False
            sh_cal_stripped, sh_removed = _strip_single_flag_token(sh_cal_sig, "--noise-model=0.005")
            if sh_removed != 1 or sh_cal_stripped != sh_b2_sig:
                return False
        return True

    _, removed = _strip_single_flag_token(cal_sig, "--noise-model=0.005")
    if removed != 1:
        return False
    for sh_cal in cal_inv.contig_shards:
        sh_cal_sig = _normalized_arm_cli_signature(sh_cal)
        if _has_non_nm005_calibration_flags(sh_cal_sig):
            return False
        _, sh_removed = _strip_single_flag_token(sh_cal_sig, "--noise-model=0.005")
        if sh_removed != 1:
            return False
    return True


def _is_long_read_nm005_only_arm_b2_cal(
    cal_inv: ArmInvocation,
    b2_inv: ArmInvocation | None,
) -> bool:
    """Backwards-compatible predicate restricted to `--preset ont|hifi` subset of `_is_wgs_nm005_only_arm_b2_cal`."""
    if _extract_invocation_preset(cal_inv.argv) not in _LONG_READ_PRESETS:
        return False
    return _is_wgs_nm005_only_arm_b2_cal(cal_inv, b2_inv)


def _is_premerged_only_sharded_arm_on_disk(inv: ArmInvocation) -> bool:
    """
    Return True iff `inv` has `contig_shards`, its merged `inv.out_path` + `inv.stats_json_path`
    are already complete on disk, and none of its individual per-contig shard outputs or
    timeout/OOM receipts exist on disk (so full-arm dedup can reuse `inv.out_path`, whereas
    shard-level dedup cannot reuse absent per-contig shard files).
    """
    if not inv.contig_shards or not _is_arm_invocation_complete(inv):
        return False
    return not any(
        sh.out_path.is_file()
        or _is_arm_invocation_timed_out(sh)
        or _is_arm_invocation_oom_killed(sh)
        or _extract_deduped_from_arm(sh.notes) is not None
        for sh in inv.contig_shards
    )


def _has_complete_premerged_without_full_shards_on_disk(inv: ArmInvocation) -> bool:
    """
    Return True iff `inv` has `contig_shards`, its merged `inv.out_path` + `inv.stats_json_path`
    are already complete and up-to-date on disk, zero shards have retryable timeouts, and at least
    one individual per-contig shard output is absent on disk (preserving completed pre-merged
    24-contig VCFs even when 0 or only a partial subset of `.shard_*` files remain on disk).
    """
    if not inv.contig_shards or not _is_arm_invocation_complete(inv):
        return False
    if _is_premerged_only_sharded_arm_on_disk(inv):
        return True
    all_settled = all(
        (
            _is_arm_invocation_complete(sh)
            or _is_arm_invocation_timed_out(sh)
            or _is_arm_invocation_oom_killed(sh)
        )
        for sh in inv.contig_shards
    )
    if all_settled:
        return False
    if any(
        _read_recorded_shard_timeout_sec(sh)[0] and not _is_arm_invocation_timed_out(sh)
        for sh in inv.contig_shards
    ):
        return False
    try:
        merged_mtime = inv.out_path.stat().st_mtime
        newest_shard_mtime = max(
            (sh.out_path.stat().st_mtime for sh in inv.contig_shards if sh.out_path.is_file()),
            default=0.0,
        )
    except OSError:
        return False
    return merged_mtime >= newest_shard_mtime


def _are_all_24_shards_complete_on_disk(inv: ArmInvocation) -> bool:
    """Return True iff all 24 WGS contig shards (or their completed >3-contig / 24-contig merge) already exist on disk."""
    if len(inv.contig_shards) < 24:
        return False
    if all(
        (
            _is_arm_invocation_complete(sh)
            or _is_arm_invocation_timed_out(sh)
            or _is_arm_invocation_oom_killed(sh)
        )
        for sh in inv.contig_shards
    ) and any(_is_arm_invocation_complete(sh) for sh in inv.contig_shards):
        return True
    if _is_arm_invocation_complete(inv):
        stratum3_ctgs = (
            HS37D5_STRATUM_3_CONTIGS if is_grch37_ref(inv.ref_fasta_id) else GRCH38_STRATUM_3_CONTIGS
        )
        stratum3_set = set(stratum3_ctgs) | {
            (c[3:] if c.startswith("chr") else f"chr{c}") for c in stratum3_ctgs
        }
        if _vcf_index_has_non_stratum3_contigs(inv.out_path, stratum3_ctgs):
            return True
        try:
            st_obj = json.loads(inv.stats_json_path.read_text(encoding="utf-8"))
            if isinstance(st_obj, Mapping):
                raw_ctgs = st_obj.get("contigs")
                if isinstance(raw_ctgs, list) and raw_ctgs:
                    clean_ctgs = [str(c).strip() for c in raw_ctgs if str(c).strip()]
                    if clean_ctgs:
                        return len(clean_ctgs) >= 22 or any(c not in stratum3_set for c in clean_ctgs)
                if "shard_count" in st_obj:
                    return int(st_obj.get("shard_count") or 0) >= 22
                if not any(
                    sh.out_path.is_file()
                    or _is_arm_invocation_timed_out(sh)
                    or _is_arm_invocation_oom_killed(sh)
                    for sh in inv.contig_shards
                ):
                    return True
        except (OSError, ValueError, TypeError):
            pass
    return False


_are_all_gateg_24_shards_complete_on_disk = _are_all_24_shards_complete_on_disk


def _scope_invocation_to_stratum3(inv: ArmInvocation) -> ArmInvocation:
    """Scope a 24-contig WGS invocation to the 3 span-matched stratum contigs (`chr1,chr21,chr22` / `1,21,22`)."""
    stratum3 = set(
        HS37D5_STRATUM_3_CONTIGS if is_grch37_ref(inv.ref_fasta_id) else GRCH38_STRATUM_3_CONTIGS
    )
    scoped_shards = tuple(sh for sh in inv.contig_shards if sh.contig in stratum3)
    if len(scoped_shards) == 3:
        ctg_csv = ",".join(sh.contig for sh in scoped_shards if sh.contig)
        return dataclasses.replace(
            inv,
            contig_shards=scoped_shards,
            notes=f"{inv.notes} [stratum3={ctg_csv}]",
        )
    return inv


def _optimize_cohort_arm_invocations(
    cohort: CohortRow,
    cohort_invs: Sequence[ArmInvocation],
) -> tuple[list[ArmInvocation], dict[tuple[str, str], tuple[str, ...]]]:
    """
    Apply study-wide Plane-1 runtime optimizations to `cohort_invs`:
      1a. Un-preseted ONT `Arm_B1`: On ONT/nanopore WGS cohorts where `--preset ont` is NOT
          in `inv.argv`, scope `Arm_B1` to the 3 span-matched stratum contigs
          (`chr1,chr21,chr22` / `1,21,22`) UNLESS all 24 shards already exist on disk
          (preserving completed `P4b`/`P5a`/`P10b`).
      1b. Item 2a / Fix 3: On WGS cohorts, scope `Arm_B1_gateG` to the 3 span-matched
          stratum contigs (`chr1,chr21,chr22` / `1,21,22`) UNLESS 24-contig `Arm_B1_gateG`
          outputs are already complete on disk.
      1c. Item 2b / Item 5: On ANY WGS cohort where `Arm_B2_cal` differs from `Arm_B2`
          ONLY by `--noise-model=0.005` (e.g. `C11-D2` Ultima, `C11-D3`, `C15`/`C16`/`HPC-8`/`HPC-9`
          long-read), scope `Arm_B2_cal` to the 3-contig stratum (`chr1,chr21,chr22` / `1,21,22`)
          UNLESS 24-contig `Arm_B2_cal` outputs already exist on disk (keeping full 24 contigs
          whenever `--hotspot=*`, `--orientation-bias=*`, or `--vcf-all-alleles` is present).
      2.  Item 2: Generalized identical-argv dedup across all VarDictRust arms (excluding
          `Arm_SoC_*`, preserving `--tbi` vs `--csi` and all functional flags), supporting both
          full-arm dedup and per-contig shard-level dedup on the same `(item_id, shard_contig)`.
    Returns `(optimized_invocations, inherited_shard_contigs_by_item_and_arm)`.
    """
    is_wgs = cohort.library_prep in WGS_LIBRARY_PREPS
    raw_by_item: dict[str, dict[str, ArmInvocation]] = {}
    for inv in cohort_invs:
        raw_by_item.setdefault(inv.item_id, {})[inv.arm_id] = inv

    scoped_invs: list[ArmInvocation] = []
    for inv in cohort_invs:
        amap = raw_by_item.get(inv.item_id, {})

        # 1a. Un-preseted Arm_B1 on ONT/nanopore WGS: scope to 3-contig stratum unless 24 shards already on disk
        if (
            is_wgs
            and inv.arm_id == "Arm_B1"
            and len(inv.contig_shards) >= 24
            and _extract_invocation_preset(inv.argv) != "ont"
            and _is_ont_wgs_invocation(inv, cohort=cohort)
            and not _are_all_24_shards_complete_on_disk(inv)
        ):
            inv = _scope_invocation_to_stratum3(inv)

        # 1b. Item 2a / Fix 3: Scope 24-contig WGS Arm_B1_gateG to 3-contig span-matched stratum unless 24 shards already done
        if (
            is_wgs
            and inv.arm_id == "Arm_B1_gateG"
            and len(inv.contig_shards) >= 24
            and not _are_all_gateg_24_shards_complete_on_disk(inv)
        ):
            inv = _scope_invocation_to_stratum3(inv)

        # 1c. Item 2b / Item 5: Scope ANY WGS --noise-model=0.005-only Arm_B2_cal to 3-contig stratum unless 24 shards already done
        if (
            is_wgs
            and inv.arm_id == "Arm_B2_cal"
            and _is_wgs_nm005_only_arm_b2_cal(inv, amap.get("Arm_B2"))
            and not _are_all_24_shards_complete_on_disk(inv)
        ):
            inv = _scope_invocation_to_stratum3(inv)

        scoped_invs.append(inv)

    # 2. Item 2: Evaluate dedup in Plane-1 execution priority (modern arms ahead of deferred 22-autosome Arm_A)
    inherited_contigs: dict[tuple[str, str], tuple[str, ...]] = {}
    exec_indices = [
        idx
        for idx, inv in enumerate(scoped_invs)
        if not (inv.arm_id == "Arm_A" and len(inv.contig_shards) >= 22)
    ] + [
        idx
        for idx, inv in enumerate(scoped_invs)
        if inv.arm_id == "Arm_A" and len(inv.contig_shards) >= 22
    ]

    canonical_full_by_item: dict[
        str,
        dict[
            tuple[str, str, str | None, tuple[str, ...], tuple[tuple[str | None, tuple[str, ...]], ...]],
            ArmInvocation,
        ],
    ] = {}
    canonical_shard_by_item: dict[
        str,
        dict[tuple[str, str, str, tuple[str, ...]], ArmInvocation],
    ] = {}
    optimized_by_idx: dict[int, ArmInvocation] = {}

    for idx in exec_indices:
        inv = scoped_invs[idx]
        if not _is_vardictrust_dedup_eligible(inv) or not inv.argv:
            optimized_by_idx[idx] = inv
            continue

        item_full = canonical_full_by_item.setdefault(inv.item_id, {})
        item_shards = canonical_shard_by_item.setdefault(inv.item_id, {})
        out_fmt = _output_format_suffix(inv.out_path)
        parent_sig = _normalized_arm_cli_signature(inv)
        shards_sig = tuple((sh.contig, _normalized_arm_cli_signature(sh)) for sh in inv.contig_shards)
        full_key = (inv.mode, out_fmt, inv.contig, parent_sig, shards_sig)

        src_full = item_full.get(full_key)
        if src_full is not None and src_full.arm_id != inv.arm_id:
            if src_full.contig_shards:
                inherited_contigs[(inv.item_id, inv.arm_id)] = tuple(
                    sh.contig for sh in src_full.contig_shards if sh.contig
                )
            optimized_by_idx[idx] = dataclasses.replace(
                inv,
                argv=[],
                contig_shards=(),
                notes=_dedup_notes_with_source(
                    inv.notes,
                    src_full.arm_id,
                    inv.argv,
                    was_sharded=bool(inv.contig_shards),
                ),
            )
            continue

        # Single-contig unsharded arm (`inv.contig is not None`) matching an earlier shard on `(item_id, contig)`
        if not inv.contig_shards and inv.contig is not None:
            single_skey = (inv.mode, out_fmt, inv.contig, parent_sig)
            src_single_sh = item_shards.get(single_skey)
            if src_single_sh is not None and src_single_sh.arm_id != inv.arm_id:
                optimized_by_idx[idx] = dataclasses.replace(
                    inv,
                    argv=[],
                    notes=_dedup_notes_with_source(
                        inv.notes,
                        src_single_sh.arm_id,
                        inv.argv,
                        was_sharded=False,
                    ),
                )
                continue
            item_full.setdefault(full_key, inv)
            item_shards.setdefault(single_skey, inv)
            optimized_by_idx[idx] = inv
            continue

        if inv.contig_shards:
            if _has_complete_premerged_without_full_shards_on_disk(inv):
                item_full.setdefault(full_key, inv)
                optimized_by_idx[idx] = inv
                continue

            new_shards: list[ArmInvocation] = []
            matched_parents: list[str] = []
            for sh in inv.contig_shards:
                if sh.contig is not None and sh.argv and _is_vardictrust_dedup_eligible(sh):
                    skey = (
                        sh.mode,
                        _output_format_suffix(sh.out_path),
                        sh.contig,
                        _normalized_arm_cli_signature(sh),
                    )
                    src_sh = item_shards.get(skey)
                    if src_sh is not None and src_sh.arm_id != inv.arm_id:
                        if src_sh.arm_id not in matched_parents:
                            matched_parents.append(src_sh.arm_id)
                        new_shards.append(
                            dataclasses.replace(
                                sh,
                                argv=[],
                                notes=_dedup_notes_with_source(
                                    sh.notes,
                                    src_sh.arm_id,
                                    sh.argv,
                                    was_sharded=False,
                                ),
                            )
                        )
                        continue
                    item_shards.setdefault(skey, sh)
                new_shards.append(sh)

            item_full.setdefault(full_key, inv)
            if matched_parents:
                parents_csv = ",".join(matched_parents)
                inv = dataclasses.replace(
                    inv,
                    contig_shards=tuple(new_shards),
                    notes=f"{inv.notes} [shard_deduped_from_arm={parents_csv}]".strip(),
                )
            optimized_by_idx[idx] = inv
            continue

        item_full.setdefault(full_key, inv)
        optimized_by_idx[idx] = inv

    out_invs = [optimized_by_idx[i] for i in range(len(scoped_invs))]
    return out_invs, inherited_contigs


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
    datasets_filter: Sequence[str] | str | None = None,
    force_rerun: bool = False,
    baseline_results_dir: Path | str | None = None,
    claims_matrix_path: Path | str = DEFAULT_CLAIMS_MATRIX,
    unseen_soc_mode: Literal["auto-canary", "full_autosome_oci", "stratum_320mb_oci"] = "stratum_320mb_oci",
    drive_archive: DriveArchiveMode = "off",
    rclone_remote: str = DEFAULT_RCLONE_REMOTE,
) -> ColocatedPodExecutionPlan:
    """
    Build a co-located Plane 0 + Plane 1 + G1-G4 golden harvest execution plan for `pod_id`:
    - Auto-loads `logs/gate_g_locked.json` & `logs/engine_capabilities.json` when omitted,
      resolving `gate_g_bin_rel` relative to `study_root` while populating `gate_g_bin`.
    - Threads `gate_g_bin`/`gate_g_mask` and `available_presets` into `build_arm_invocations`.
    - Constructs per-unit `EvaluationUnitSpec` entries for serialized `rtg vcfeval`, `aardvark`,
      `evaluate_unit_arms`, and `extract_unit_forensics_and_minibam`.
    - Enables unseen SoC (`DeepSomatic:v1.11.0`, `ClairS:v0.4.1`) ONLY on `UNSEEN_SOC_PODS`
      (`P6a`, `P6b`, `P7` — 6 exact `COLO829`/`Hs578T` pairs, NEVER TiN / `C08-D2` / `P4a`).
    - Routes golden harvest strictly to `$CACHE_DIR/goldens/<pod_id>`.
    - Excludes cross-pod `plane2a_claim_shards` from per-pod stages.
    """
    if pod_id not in VALID_PODS or pod_id == "P0":
        raise ValueError(f"Invalid compute pod_id {pod_id!r}; expected one of P1..P10b")
    if drive_archive not in VALID_DRIVE_ARCHIVE_MODES:
        raise ValueError(f"Invalid drive_archive mode {drive_archive!r}")
    if unseen_soc_mode not in _VALID_UNSEEN_SOC_MODES:
        raise ValueError(f"Invalid unseen_soc_mode {unseen_soc_mode!r}; expected one of {_VALID_UNSEEN_SOC_MODES}")

    study_root, prestage_dir = resolve_cache_paths(cache_dir)
    tag = validate_engine_tag(engine_tag)
    layout = resolve_run_layout(study_root, engine_tag=tag)
    mf_p = Path(manifest_path)
    manifest = json.loads(mf_p.read_text(encoding="utf-8"))
    all_items = [dict(it) for it in (manifest.get("items") or [])]
    pod_items = tuple(it for it in all_items if str(it.get("pod_id") or "") == pod_id)

    remapped_refs = _remap_and_sanitize_oci_references(manifest.get("references") or {}, prestage_dir)
    bin_p = _resolve_default_vardictrust_bin(study_root, vardictrust_bin)

    eff_gate_g_info = gate_g_info if gate_g_info is not None else _autoload_gate_g_locked(study_root)
    gg_bin = _resolve_gate_g_bin_path(eff_gate_g_info, study_root)
    gg_mask: str | None = None
    if eff_gate_g_info is not None and eff_gate_g_info.get("gate_g_mask"):
        gg_mask = str(eff_gate_g_info["gate_g_mask"])

    if available_presets is not None:
        presets_tuple: tuple[str, ...] | None = tuple(str(p) for p in available_presets)
    else:
        presets_tuple = _autoload_available_presets(study_root, layout["run_root"])

    cohorts = load_claims_matrix(claims_matrix_path)
    cohort_by_ds: dict[str, CohortRow] = {c.dataset_id: c for c in cohorts}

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
    eval_units_acc: dict[tuple[str, str], dict[str, Any]] = {}
    required_retained_ids: list[str] = []
    seen_retained_ids: set[str] = set()

    datasets_filter_tuple: tuple[str, ...] | None = None
    if datasets_filter is not None:
        raw_ds_tokens = (
            [t.strip() for t in datasets_filter.split(",")]
            if isinstance(datasets_filter, str)
            else [str(t).strip() for t in datasets_filter]
        )
        clean_ds_tokens = tuple(dict.fromkeys(t for t in raw_ds_tokens if t))
        datasets_filter_tuple = clean_ds_tokens or None

    if datasets_filter_tuple is not None:
        matched_cohorts = [c for c in cohorts if c.dataset_id in datasets_filter_tuple]
        allowed_manifest_ds = {c.dataset_id for c in matched_cohorts} | {
            c.manifest_dataset_id for c in matched_cohorts
        }
        pod_items = tuple(it for it in pod_items if str(it.get("dataset_id") or "") in allowed_manifest_ds)

    for cohort in cohorts:
        if datasets_filter_tuple is not None and cohort.dataset_id not in datasets_filter_tuple:
            continue
        if pod_id not in cohort.pod_ids and pod_id not in cohort.retain_until_pods:
            continue
        owned_items = resolve_cohort_items(cohort, active_manifest_for_pod)
        if not any(str(it.get("pod_id") or "") == pod_id for it in owned_items):
            continue
        resolved_items = resolve_cohort_calling_items(
            cohort, active_manifest_for_pod, partner_source_items=all_items
        )
        for it in resolved_items:
            it_id = str(it.get("id") or "").strip()
            it_pod = str(it.get("pod_id") or "").strip()
            if it_id and it_pod not in ("", "P0", pod_id) and it_id not in seen_retained_ids:
                seen_retained_ids.add(it_id)
                required_retained_ids.append(it_id)
        calling_items = (
            [
                _resolve_non_wgs_calling_target(
                    cohort,
                    it,
                    prestage_dir=prestage_dir,
                    study_root=study_root,
                    remapped_refs=remapped_refs,
                )
                for it in resolved_items
            ]
            if cohort.library_prep not in WGS_LIBRARY_PREPS
            else resolved_items
        )
        item_lookup = {str(it.get("id") or ""): it for it in calling_items}
        raw_cohort_invs = build_arm_invocations(
            cohort=cohort,
            item_entries=calling_items,
            bin_path=bin_p,
            cache_dir=study_root,
            references=remapped_refs,
            gate_g_bin=gg_bin,
            gate_g_mask=gg_mask,
            engine_tag=tag,
            arms_filter=arms_filter,
            available_presets=presets_tuple,
        )
        cohort_invs, inherited_shard_contigs = _optimize_cohort_arm_invocations(cohort, raw_cohort_invs)
        arm_invocations.extend(cohort_invs)

        for inv in cohort_invs:
            ukey = (cohort.dataset_id, inv.item_id)
            if ukey not in eval_units_acc:
                primary_id = inv.item_id.split("_vs_", 1)[0]
                unit_item = item_lookup.get(primary_id) or (calling_items[0] if calling_items else {})
                bam_spec = ""
                if "-b" in inv.argv and inv.argv.index("-b") + 1 < len(inv.argv):
                    bam_spec = inv.argv[inv.argv.index("-b") + 1]
                elif "--input" in inv.argv and inv.argv.index("--input") + 1 < len(inv.argv):
                    bam_spec = inv.argv[inv.argv.index("--input") + 1]
                elif unit_item.get("dest"):
                    bam_spec = str(_resolve_dest_under_prestage(str(unit_item["dest"]), prestage_dir))
                b_parts = [p for p in bam_spec.split("|") if p]
                aln_p = Path(b_parts[0].split(":", 1)[0]) if b_parts else prestage_dir / "missing.cram"
                norm_p = Path(b_parts[1].split(":", 1)[0]) if len(b_parts) >= 2 else None
                ref_cfg = remapped_refs.get(inv.ref_fasta_id) or {}
                ref_fa = Path(
                    str(ref_cfg.get("fasta_path") or (prestage_dir / "static" / "ref" / "GRCh38.d1.vd1.fa"))
                )
                truth_vcf, eval_bed = _resolve_unit_truth_and_eval_bed(
                    cohort,
                    unit_item,
                    prestage_dir,
                    inv.ref_fasta_id,
                    study_root,
                    ref_fasta_path=ref_fa,
                )
                is_wt_blank = (
                    "WT" in inv.item_id.upper()
                    or "SAMPLEB" in inv.item_id.upper()
                    or "MOCK" in inv.item_id.upper()
                )
                eval_units_acc[ukey] = {
                    "claim_id": cohort.claim_id,
                    "dataset_id": cohort.dataset_id,
                    "item_id": inv.item_id,
                    "cohort": cohort,
                    "alignment_path": aln_p,
                    "normal_alignment_path": norm_p,
                    "ref_fasta_id": inv.ref_fasta_id,
                    "ref_fasta_path": ref_fa,
                    "rtg_sdf_dir": Path(f"{ref_fa}.sdf"),
                    "truth_vcf": truth_vcf,
                    "eval_bed": eval_bed,
                    "paired_somatic": norm_p is not None or inv.mode in ("somatic", "somatic_l0"),
                    "is_wgs": cohort.library_prep in WGS_LIBRARY_PREPS,
                    "is_wt_blank": is_wt_blank,
                    "single_primer": cohort.claim_id == "C06",
                    "enable_phase_compare": cohort.claim_id in _PHASE_COMPARE_CLAIMS
                    or cohort.dataset_id.startswith(("HPC-8", "HPC-9")),
                    "arm_vcfs": {},
                    "arm_stats_jsons": {},
                    "arm_modes": {},
                    "arm_notes": {},
                }
            acc = eval_units_acc[ukey]
            acc["arm_vcfs"][inv.arm_id] = inv.out_path
            acc["arm_stats_jsons"][inv.arm_id] = inv.stats_json_path
            acc["arm_modes"][inv.arm_id] = inv.mode
            acc["arm_notes"][inv.arm_id] = inv.notes
            if inv.contig_shards:
                acc.setdefault("arm_shard_contigs", {})[inv.arm_id] = tuple(
                    sh.contig for sh in inv.contig_shards if sh.contig
                )
            elif (inv.item_id, inv.arm_id) in inherited_shard_contigs:
                acc.setdefault("arm_shard_contigs", {})[inv.arm_id] = inherited_shard_contigs[
                    (inv.item_id, inv.arm_id)
                ]

    soc_requested_by_filter = True
    arms_filter_tuple: tuple[str, ...] | None = None
    if arms_filter is not None:
        raw_tokens = (
            [t.strip() for t in arms_filter.split(",")]
            if isinstance(arms_filter, str)
            else [str(t).strip() for t in arms_filter]
        )
        clean_tokens = tuple(t for t in raw_tokens if t)
        arms_filter_tuple = clean_tokens or None
        soc_requested_by_filter = any(t == "Arm_SoC" or t.startswith("Arm_SoC_") for t in clean_tokens)

    unseen_soc_enabled = bool(include_unseen_soc and pod_id in UNSEEN_SOC_PODS and soc_requested_by_filter)
    unseen_soc_invocations = (
        tuple(
            inv
            for inv in _build_unseen_soc_invocations_for_pod(
                pod_id,
                manifest_items=all_items,
                prestage_dir=prestage_dir,
                soc_dir=layout["soc_dir"],
                stats_dir=layout["stats_dir"],
                references=remapped_refs,
                unseen_soc_mode=unseen_soc_mode,
            )
            if datasets_filter_tuple is None or inv.dataset_id in datasets_filter_tuple
        )
        if unseen_soc_enabled
        else ()
    )

    # Wire unseen SoC VCFs onto matching EvaluationUnitSpecs
    for soc_inv in unseen_soc_invocations:
        ukey = (soc_inv.dataset_id, soc_inv.item_id)
        if ukey in eval_units_acc:
            acc = eval_units_acc[ukey]
            acc["arm_vcfs"][soc_inv.arm_id] = soc_inv.out_path
            acc["arm_stats_jsons"][soc_inv.arm_id] = soc_inv.stats_json_path
            acc["arm_modes"][soc_inv.arm_id] = soc_inv.mode
            acc["arm_notes"][soc_inv.arm_id] = soc_inv.notes
        else:
            cohort = cohort_by_ds.get(soc_inv.dataset_id)
            if cohort is None:
                cohort = next(
                    (c for c in cohorts if c.manifest_dataset_id == soc_inv.dataset_id and pod_id in c.pod_ids),
                    None,
                )
            if cohort is not None:
                primary_id = soc_inv.item_id.split("_vs_", 1)[0]
                normal_id = soc_inv.item_id.split("_vs_", 1)[1] if "_vs_" in soc_inv.item_id else ""
                unit_item = next((it for it in all_items if str(it.get("id") or "") == primary_id), {})
                norm_item = next(
                    (it for it in all_items if normal_id and str(it.get("id") or "") == normal_id),
                    {},
                )
                aln_p = (
                    _resolve_dest_under_prestage(str(unit_item["dest"]), prestage_dir)
                    if unit_item.get("dest")
                    else prestage_dir / "missing.cram"
                )
                norm_p = (
                    _resolve_dest_under_prestage(str(norm_item["dest"]), prestage_dir)
                    if norm_item.get("dest")
                    else None
                )
                ref_cfg = remapped_refs.get(soc_inv.ref_fasta_id) or {}
                ref_fa = Path(
                    str(ref_cfg.get("fasta_path") or (prestage_dir / "static" / "ref" / "GRCh38.d1.vd1.fa"))
                )
                truth_vcf, eval_bed = _resolve_unit_truth_and_eval_bed(
                    cohort,
                    unit_item,
                    prestage_dir,
                    soc_inv.ref_fasta_id,
                    study_root,
                    ref_fasta_path=ref_fa,
                )
                eval_units_acc[ukey] = {
                    "claim_id": cohort.claim_id,
                    "dataset_id": cohort.dataset_id,
                    "item_id": soc_inv.item_id,
                    "cohort": cohort,
                    "alignment_path": aln_p,
                    "normal_alignment_path": norm_p,
                    "ref_fasta_id": soc_inv.ref_fasta_id,
                    "ref_fasta_path": ref_fa,
                    "rtg_sdf_dir": Path(f"{ref_fa}.sdf"),
                    "truth_vcf": truth_vcf,
                    "eval_bed": eval_bed,
                    "paired_somatic": True,
                    "is_wgs": cohort.library_prep in WGS_LIBRARY_PREPS,
                    "is_wt_blank": False,
                    "single_primer": False,
                    "enable_phase_compare": cohort.claim_id in _PHASE_COMPARE_CLAIMS,
                    "arm_vcfs": {soc_inv.arm_id: soc_inv.out_path},
                    "arm_stats_jsons": {soc_inv.arm_id: soc_inv.stats_json_path},
                    "arm_modes": {soc_inv.arm_id: soc_inv.mode},
                    "arm_notes": {soc_inv.arm_id: soc_inv.notes},
                }

    evaluation_units = tuple(
        EvaluationUnitSpec(**acc) for acc in eval_units_acc.values()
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
        arm_a_wgs_stratum="selective_5_dataset_autosome_plus_3contig_stratum",
        drive_archive=drive_archive,
        rclone_remote=rclone_remote,
        baseline_results_dir=base_res_p,
        evaluation_units=evaluation_units,
        required_retained_item_ids=tuple(required_retained_ids),
        arms_filter=arms_filter_tuple,
        datasets_filter=datasets_filter_tuple,
        force_rerun=bool(force_rerun),
    )


def _derive_harvest_window_for_item(
    aln_path: Path,
    ref_fa: Path,
    ref_id: str,
    bed_path: Path | None,
) -> tuple[str, int, int]:
    """
    Derive a coverage-backed 0-based `[start0, end0)` harvest window from:
      1. `bed_path` (picking the first covered BED interval when alignment is staged)
      2. non-empty `idxstats` covered contigs (anchored on the first mapped primary read)
      3. fallback `DEFAULT_CONTIG_SPAN_BY_REF` only when neither BED nor alignment exists yet.
    """
    is_cram = aln_path.suffix.lower() == ".cram"
    open_mode = "rc" if is_cram else "rb"
    open_kwargs: dict[str, Any] = {"reference_filename": str(ref_fa)} if (is_cram and ref_fa.is_file()) else {}

    # 1. Target BED window
    if bed_path is not None and bed_path.is_file():
        bed_ivs = _CONFUSION_RATCHET.parse_bed_intervals(bed_path)
        ordered_ivs: list[tuple[str, int, int]] = [
            (ctg, st, en) for ctg, ivs in bed_ivs.items() for st, en in ivs if en > st
        ]
        if ordered_ivs:
            if aln_path.is_file():
                try:
                    with pysam.AlignmentFile(str(aln_path), open_mode, **open_kwargs) as af:
                        refs_set = set(af.references)
                        for ctg, st, en in ordered_ivs[:64]:
                            cand_ctg = ctg if ctg in refs_set else (
                                ctg[3:] if ctg.startswith("chr") and ctg[3:] in refs_set
                                else (f"chr{ctg}" if f"chr{ctg}" in refs_set else None)
                            )
                            if cand_ctg is None:
                                continue
                            if af.count(cand_ctg, st, en) > 0:
                                win_en = min(en, st + 150_000)
                                return cand_ctg, st, max(st + 1, win_en)
                except Exception:
                    pass
            ctg0, st0, en0 = ordered_ivs[0]
            return ctg0, st0, max(st0 + 1, min(en0, st0 + 150_000))

    # 2. Non-empty idxstats covered contigs anchored on real mapped reads
    if aln_path.is_file():
        covered = discover_nonempty_idxstats_contigs(aln_path, fasta_path=ref_fa if ref_fa.is_file() else None)
        if covered:
            try:
                with pysam.AlignmentFile(str(aln_path), open_mode, **open_kwargs) as af:
                    for ctg, clen in covered:
                        for read in af.fetch(ctg):
                            if read.is_unmapped or read.is_secondary or read.is_supplementary:
                                continue
                            if read.reference_start is not None and read.reference_start >= 0:
                                st0 = max(0, int(read.reference_start) - 1000)
                                en0 = min(int(clen), st0 + 150_000)
                                if en0 > st0:
                                    return ctg, st0, en0
            except Exception:
                ctg0, clen0 = covered[0]
                return ctg0, 0, min(int(clen0), 150_000)

    # 3. Fallback when alignment is not yet staged on disk
    default_span = DEFAULT_CONTIG_SPAN_BY_REF.get(ref_id, "chr1:1-248956422")
    chrom = default_span.split(":", 1)[0]
    return chrom, 1_000_000, 1_150_000


def _is_staged_alignment_ready(path: Path) -> bool:
    """Return True iff `path` exists on disk as a valid symlink target or non-empty file."""
    try:
        if path.is_symlink():
            return path.exists()
        return path.is_file() and path.stat().st_size > 0
    except OSError:
        return False


def _derive_default_harvest_cases(
    plan: ColocatedPodExecutionPlan,
    *,
    max_items_per_dataset: int = 2,
    require_staged: bool = False,
) -> list[HarvestCase]:
    """Derive deterministic G1-G4 HarvestCase entries from item `bed_path` or non-empty `idxstats` contigs."""
    _, prestage_dir = resolve_cache_paths(plan.cache_dir)
    aln_items = [
        (it, _resolve_dest_under_prestage(str(it["dest"]), prestage_dir))
        for it in plan.pod_items
        if str(it.get("dest") or "").endswith((".cram", ".bam"))
    ]
    filter_to_staged = require_staged or any(_is_staged_alignment_ready(p) for _it, p in aln_items)

    cases: list[HarvestCase] = []
    seen_per_group: dict[tuple[str, bool], int] = {}
    eff_threads = min(8, max(2, os.cpu_count() or 2))
    for it, aln_path in aln_items:
        if filter_to_staged and not _is_staged_alignment_ready(aln_path):
            _LOGGER.warning(
                "Pod %s G1-G4 harvest skipping missing/unstaged alignment item %s (%s)",
                plan.pod_id,
                it.get("id"),
                aln_path,
            )
            continue
        dest_s = str(it.get("dest") or "")
        ds_id = str(it.get("dataset_id") or "")
        raw_bed = it.get("bed_path")
        raw_id_orig = str(it.get("id") or "")
        if ds_id == "C06-D4" and (
            dest_s.startswith(C06D4_PRJNA754686_DEST_PREFIX) or "SRR154615" in raw_id_orig
        ):
            raw_bed = str(C06D4_MOESM10_BED)
        gkey = (ds_id, bool(raw_bed))
        if max_items_per_dataset > 0 and seen_per_group.get(gkey, 0) >= max_items_per_dataset:
            continue
        seen_per_group[gkey] = seen_per_group.get(gkey, 0) + 1
        ref_id = str(it.get("ref_fasta_id") or "GRCh38.d1.vd1")
        ref_cfg = plan.remapped_references.get(ref_id) or {}
        ref_fa = Path(str(ref_cfg.get("fasta_path") or (prestage_dir / "static" / "ref" / "GRCh38.d1.vd1.fa")))
        bed_path = _resolve_bed_path(str(raw_bed) if raw_bed else None, prestage_dir)
        chrom, start0, end0 = _derive_harvest_window_for_item(aln_path, ref_fa, ref_id, bed_path)
        raw_id = re.sub(r"[^A-Za-z0-9._-]+", "_", raw_id_orig or aln_path.stem)
        if ds_id.startswith(("C15", "HPC-8")):
            case_extra: tuple[str, ...] = ("--preset", "hifi")
            case_pad = 25_000
        elif ds_id.startswith(("C16", "HPC-9")):
            case_extra = ("--preset", "ont")
            case_pad = 25_000
        else:
            case_extra = ("--compat=off",)
            case_pad = 500
        cases.append(
            HarvestCase(
                case_id=raw_id,
                source_bam=aln_path,
                ref_fa=ref_fa,
                chrom=chrom,
                start0=start0,
                end0=end0,
                sample_name=str(it.get("sample_name") or raw_id),
                region=f"{chrom}:{start0 + 1}-{end0}",
                extra_args=case_extra,
                pad_bp=case_pad,
                check_slice_equivalence=True,
                check_switch50=ds_id.startswith("C12"),
                check_switch49=True,
                threads=eff_threads,
            )
        )
    return cases


_ARM_A_SHARD_TIMEOUT_SEC: float = 14400.0
_UNPRESETED_LONG_READ_ARM_B1_SHARD_TIMEOUT_SEC: float = 10800.0
_NON_WGS_SHARD_TIMEOUT_SEC: float = 36000.0
_SHORT_READ_WGS_SHARD_TIMEOUT_SEC: float = 14400.0
_LONG_READ_WGS_SHARD_TIMEOUT_SEC: float = 36000.0
_WGS_SHARD_TIMEOUT_SEC: float = _LONG_READ_WGS_SHARD_TIMEOUT_SEC
_MODERN_SHARD_TIMEOUT_SEC: float = _WGS_SHARD_TIMEOUT_SEC
_SHARD_TIMEOUT_EXIT_CODE: int = 124
_SHARD_OOM_EXIT_CODE: int = 137
_OOM_EXIT_CODES: frozenset[int] = frozenset({-9, 137})
_WGS_DATASET_CLASSIFICATION_CACHE: tuple[frozenset[str], frozenset[str]] | None = None
_WGS_CHEMISTRY_CLASSIFICATION_CACHE: tuple[frozenset[str], frozenset[str], frozenset[str]] | None = None
_NON_WGS_PRESETS: frozenset[str] = frozenset(
    {"wes", "amplicon", "ctdna", "umi-duplex", "crispr", "rna"}
)
_WGS_ONLY_PRESETS: frozenset[str] = frozenset({"wgs", "hifi", "ont"})
_LONG_READ_PRESETS: frozenset[str] = frozenset({"hifi", "ont"})
_NON_WGS_KEYWORD_RE = re.compile(
    r"(?:^|[^a-z0-9])(panel|amplicon|wes|exome|ctdna|crispr|rna|capture)(?:$|[^a-z0-9])",
    re.IGNORECASE,
)
_ONT_WGS_TOKEN_RE = re.compile(
    r"(?:^|[^a-z0-9])(ont|clinont|nanopore)(?:$|[^a-z0-9])",
    re.IGNORECASE,
)
_HIFI_WGS_TOKEN_RE = re.compile(
    r"(?:^|[^a-z0-9])(hifi|revio)(?:$|[^a-z0-9])",
    re.IGNORECASE,
)
_PACBIO_TOKEN_RE = re.compile(
    r"(?:^|[^a-z0-9])pacbio(?:$|[^a-z0-9])",
    re.IGNORECASE,
)
_ONSO_TOKEN_RE = re.compile(
    r"(?:^|[^a-z0-9])onso(?:$|[^a-z0-9])",
    re.IGNORECASE,
)
_LONG_READ_OR_NON_ILLUMINA_WGS_RE = re.compile(
    r"(?:^|[^a-z0-9])(ont|clinont|nanopore|hifi|pacbio|revio|ultima|ug[0-9]*|axelios[0-9]*|onso)(?:$|[^a-z0-9])",
    re.IGNORECASE,
)


def _extract_invocation_preset(argv: Sequence[str] | None) -> str | None:
    """Return normalized `--preset` value from `argv`, or None when `--preset` is absent."""
    toks = argv or ()
    for idx, tok in enumerate(toks):
        s = str(tok)
        if s == "--preset" and idx + 1 < len(toks):
            return str(toks[idx + 1]).strip().lower().replace("_", "-")
        if s.startswith("--preset="):
            return s.split("=", 1)[1].strip().lower().replace("_", "-")
    return None


def _get_wgs_dataset_classification() -> tuple[frozenset[str], frozenset[str]]:
    global _WGS_DATASET_CLASSIFICATION_CACHE
    if _WGS_DATASET_CLASSIFICATION_CACHE is not None:
        return _WGS_DATASET_CLASSIFICATION_CACHE
    wgs_ids: set[str] = set()
    non_wgs_ids: set[str] = set()
    try:
        for cohort in load_claims_matrix(DEFAULT_CLAIMS_MATRIX):
            target = wgs_ids if cohort.library_prep in WGS_LIBRARY_PREPS else non_wgs_ids
            target.add(cohort.dataset_id)
            if cohort.manifest_dataset_id:
                target.add(cohort.manifest_dataset_id)
    except Exception:
        pass
    non_wgs_ids -= wgs_ids
    _WGS_DATASET_CLASSIFICATION_CACHE = (frozenset(wgs_ids), frozenset(non_wgs_ids))
    return _WGS_DATASET_CLASSIFICATION_CACHE


def _get_chemistry_wgs_datasets() -> tuple[frozenset[str], frozenset[str], frozenset[str]]:
    """Return cached `(ont_wgs_ids, hifi_wgs_ids, non_illumina_sr_wgs_ids)` from claims_72_matrix.tsv."""
    global _WGS_CHEMISTRY_CLASSIFICATION_CACHE
    if _WGS_CHEMISTRY_CLASSIFICATION_CACHE is not None:
        return _WGS_CHEMISTRY_CLASSIFICATION_CACHE
    ont_ids: set[str] = set()
    hifi_ids: set[str] = set()
    non_ilmn_sr_ids: set[str] = set()
    try:
        rows = load_claims_matrix(DEFAULT_CLAIMS_MATRIX)
        mds_rows: dict[str, list[CohortRow]] = {}
        for cohort in rows:
            if cohort.manifest_dataset_id:
                mds_rows.setdefault(cohort.manifest_dataset_id, []).append(cohort)
            if cohort.library_prep not in WGS_LIBRARY_PREPS:
                continue
            chem = cohort.sequencer_chemistry.upper()
            if cohort.library_prep == "ONT_LSK114_UL" or "ONT" in chem:
                ont_ids.add(cohort.dataset_id)
            elif cohort.library_prep == "HIFI_SMRTBELL" or "HIFI" in chem:
                hifi_ids.add(cohort.dataset_id)
            elif chem in ("ULTIMA_UG100_PPMSEQ", "ROCHE_AXELIOS", "PACBIO_ONSO_SBB"):
                non_ilmn_sr_ids.add(cohort.dataset_id)
        for mds, group in mds_rows.items():
            if group and all(r.dataset_id in ont_ids for r in group):
                ont_ids.add(mds)
            elif group and all(r.dataset_id in hifi_ids for r in group):
                hifi_ids.add(mds)
    except Exception:
        pass
    _WGS_CHEMISTRY_CLASSIFICATION_CACHE = (
        frozenset(ont_ids),
        frozenset(hifi_ids),
        frozenset(non_ilmn_sr_ids),
    )
    return _WGS_CHEMISTRY_CLASSIFICATION_CACHE


def _is_wgs_arm_invocation(inv: ArmInvocation) -> bool:
    """Return True iff `inv` is a WGS shard invocation rather than a non-WGS / panel shard."""
    argv = inv.argv or []
    for idx, tok in enumerate(argv):
        s = str(tok)
        if s in ("-a", "-sp", "--amplicon", "--amplicon-single-primer") or s.startswith(
            ("-a=", "--amplicon=")
        ):
            return False
        if not s.startswith("-") and s.lower().endswith((".bed", ".bed.gz")):
            prev = str(argv[idx - 1]) if idx > 0 else ""
            if prev not in ("-G", "-b", "-N", "--output", "-o", "--stats-json", "-R", "--region"):
                return False

    wgs_ids, non_wgs_ids = _get_wgs_dataset_classification()
    ds_id = str(inv.dataset_id or "").strip()
    if ds_id in wgs_ids:
        return True
    if ds_id in non_wgs_ids:
        return False

    norm_p = _extract_invocation_preset(argv)
    if norm_p is not None:
        if norm_p in _NON_WGS_PRESETS:
            return False
        if norm_p in _WGS_ONLY_PRESETS:
            return True

    haystack = f"{ds_id} {inv.item_id} {inv.notes}"
    if "wgs" not in haystack.lower() and _NON_WGS_KEYWORD_RE.search(haystack):
        return False
    return True


def _invocation_chemistry_haystack(inv: ArmInvocation) -> str:
    argv = inv.argv or []
    return " ".join(
        [
            str(inv.dataset_id or ""),
            str(inv.item_id or ""),
            str(inv.notes or ""),
            " ".join(str(t) for t in argv if not str(t).startswith("-")),
        ]
    )


def _is_ont_wgs_invocation(inv: ArmInvocation, *, cohort: CohortRow | None = None) -> bool:
    """Return True iff `inv` targets an ONT/nanopore WGS dataset."""
    if cohort is not None:
        if cohort.library_prep not in WGS_LIBRARY_PREPS:
            return False
        if cohort.library_prep == "ONT_LSK114_UL" or "ONT" in cohort.sequencer_chemistry.upper():
            return True
    elif not _is_wgs_arm_invocation(inv):
        return False

    preset_val = _extract_invocation_preset(inv.argv)
    if preset_val == "ont":
        return True
    if preset_val == "hifi":
        return False

    ont_ids, hifi_ids, non_ilmn_sr_ids = _get_chemistry_wgs_datasets()
    ds_id = str(inv.dataset_id or "").strip()
    if ds_id in ont_ids:
        return True
    if ds_id in hifi_ids or ds_id in non_ilmn_sr_ids:
        return False

    return bool(_ONT_WGS_TOKEN_RE.search(_invocation_chemistry_haystack(inv)))


def _is_ont_or_hifi_long_read_wgs_invocation(inv: ArmInvocation) -> bool:
    """Return True iff `inv` targets an ONT or HiFi long-read WGS dataset (excluding Onso/Ultima/Axelios)."""
    if _is_ont_wgs_invocation(inv):
        return True
    if not _is_wgs_arm_invocation(inv):
        return False
    preset_val = _extract_invocation_preset(inv.argv)
    if preset_val in _LONG_READ_PRESETS:
        return True

    _ont_ids, hifi_ids, non_ilmn_sr_ids = _get_chemistry_wgs_datasets()
    ds_id = str(inv.dataset_id or "").strip()
    if ds_id in non_ilmn_sr_ids:
        return False
    if ds_id in hifi_ids:
        return True

    haystack = _invocation_chemistry_haystack(inv)
    if _ONSO_TOKEN_RE.search(haystack):
        return False
    return bool(_HIFI_WGS_TOKEN_RE.search(haystack) or _PACBIO_TOKEN_RE.search(haystack))


def _is_unpreseted_long_read_arm_b1_invocation(inv: ArmInvocation) -> bool:
    """Return True iff `inv` is an un-preseted `Arm_B1` or `Arm_B1_gateG` (no `--preset` flag) on ONT or HiFi WGS."""
    return (
        inv.arm_id in ("Arm_B1", "Arm_B1_gateG")
        and _extract_invocation_preset(inv.argv) is None
        and _is_ont_or_hifi_long_read_wgs_invocation(inv)
    )


def _is_long_read_or_non_illumina_wgs_invocation(inv: ArmInvocation) -> bool:
    """
    Return True when a WGS shard belongs to a preseted `--preset ont|hifi` (or ONT/HiFi
    long-read sub-arm) invocation that legitimately needs the 36000s (10h) per-shard ceiling
    (e.g. `w11_p10b` ONT_UL `chr1` at 9.55h), EXCEPT un-preseted `Arm_B1` / `Arm_B1_gateG`
    on ONT/HiFi (capped at 10800s / 3h). All short-read single-contig WGS shards
    (non-ONT/non-HiFi, including Illumina, AVITI, BGI, Ultima, Axelios, and Onso) return
    False so pathological hotspots like HG008 195x `chr2` fail-fast at 14400s (4h).
    """
    if _is_unpreseted_long_read_arm_b1_invocation(inv):
        return False
    return _is_ont_or_hifi_long_read_wgs_invocation(inv)


def _resolve_shard_timeout_sec(inv: ArmInvocation) -> float | None:
    """
    Return bounded per-contig shard timeout for VarDictRust shards (None for non-sharded/SoC):
      - `Arm_A`: 14400s (`VARDICTRUST_ARM_A_SHARD_TIMEOUT_SEC`)
      - Un-preseted `Arm_B1` / `Arm_B1_gateG` on ONT/HiFi WGS (no `--preset` flag):
        10800s (3h; `VARDICTRUST_UNPRESETED_LONG_READ_ARM_B1_SHARD_TIMEOUT_SEC` / `VARDICTRUST_WGS_SHARD_TIMEOUT_SEC` / `VARDICTRUST_SHARD_TIMEOUT_SEC`)
      - Preseted `--preset ont|hifi` & ONT/HiFi long-read WGS modern shards:
        36000s (10h; `VARDICTRUST_LONG_READ_WGS_SHARD_TIMEOUT_SEC` / `VARDICTRUST_WGS_SHARD_TIMEOUT_SEC` / `VARDICTRUST_SHARD_TIMEOUT_SEC`)
      - Short-read (non-ONT/non-HiFi) single-contig WGS modern shards:
        14400s (4h; `VARDICTRUST_SHORT_READ_WGS_SHARD_TIMEOUT_SEC` / `VARDICTRUST_WGS_SHARD_TIMEOUT_SEC` / `VARDICTRUST_SHARD_TIMEOUT_SEC`)
      - Non-WGS / panel shards: 36000s (10h; `VARDICTRUST_NON_WGS_SHARD_TIMEOUT_SEC` / `VARDICTRUST_SHARD_TIMEOUT_SEC`)
    """
    if inv.contig is None or inv.mode in ("soc_unseen_oci", "soc_local", "soc_published"):
        return None
    if inv.arm_id == "Arm_A":
        env_keys: tuple[str, ...] = ("VARDICTRUST_ARM_A_SHARD_TIMEOUT_SEC",)
        default_sec = _ARM_A_SHARD_TIMEOUT_SEC
    elif _is_wgs_arm_invocation(inv):
        if _is_unpreseted_long_read_arm_b1_invocation(inv):
            env_keys = (
                "VARDICTRUST_UNPRESETED_LONG_READ_ARM_B1_SHARD_TIMEOUT_SEC",
                "VARDICTRUST_WGS_SHARD_TIMEOUT_SEC",
                "VARDICTRUST_SHARD_TIMEOUT_SEC",
            )
            default_sec = _UNPRESETED_LONG_READ_ARM_B1_SHARD_TIMEOUT_SEC
        elif _is_long_read_or_non_illumina_wgs_invocation(inv):
            env_keys = (
                "VARDICTRUST_LONG_READ_WGS_SHARD_TIMEOUT_SEC",
                "VARDICTRUST_WGS_SHARD_TIMEOUT_SEC",
                "VARDICTRUST_SHARD_TIMEOUT_SEC",
            )
            default_sec = _LONG_READ_WGS_SHARD_TIMEOUT_SEC
        else:
            env_keys = (
                "VARDICTRUST_SHORT_READ_WGS_SHARD_TIMEOUT_SEC",
                "VARDICTRUST_WGS_SHARD_TIMEOUT_SEC",
                "VARDICTRUST_SHARD_TIMEOUT_SEC",
            )
            default_sec = _SHORT_READ_WGS_SHARD_TIMEOUT_SEC
    else:
        env_keys = ("VARDICTRUST_NON_WGS_SHARD_TIMEOUT_SEC", "VARDICTRUST_SHARD_TIMEOUT_SEC")
        default_sec = _NON_WGS_SHARD_TIMEOUT_SEC
    for env_key in env_keys:
        raw = str(os.environ.get(env_key) or "").strip()
        if raw:
            try:
                val = float(raw)
                return val if val > 0.0 else None
            except ValueError:
                pass
    return default_sec


def _read_recorded_shard_timeout_sec(inv: ArmInvocation) -> tuple[bool, float | None]:
    """
    Inspect `inv.stats_json_path` and return `(timed_out_flag, recorded_timeout_sec)`.
    Returns `(False, None)` when no timeout receipt is present or readable.
    """
    try:
        stats_p = inv.stats_json_path
        if not (stats_p.is_file() and stats_p.stat().st_size > 2):
            return False, None
        stats_obj = json.loads(stats_p.read_text(encoding="utf-8"))
        if not isinstance(stats_obj, Mapping) or stats_obj.get("timed_out") is not True:
            return False, None
        raw_to = stats_obj.get("timeout_sec")
        if raw_to is not None and not isinstance(raw_to, bool):
            rec_val = float(raw_to)
            if math.isfinite(rec_val) and rec_val > 0.0:
                return True, rec_val
        return True, None
    except (OSError, ValueError, TypeError):
        return False, None


def _is_arm_invocation_timed_out(
    inv: ArmInvocation,
    *,
    effective_timeout_sec: float | None | Literal["auto"] = "auto",
) -> bool:
    """
    Return True iff `inv.stats_json_path` explicitly records a prior bounded shard timeout
    whose recorded `timeout_sec >= effective_timeout_sec` (so increasing the effective
    timeout ceiling automatically retries previously timed-out shards).
    """
    was_timed_out, recorded_timeout = _read_recorded_shard_timeout_sec(inv)
    if not was_timed_out:
        return False
    eff_timeout = (
        _resolve_shard_timeout_sec(inv)
        if effective_timeout_sec == "auto"
        else effective_timeout_sec
    )
    if eff_timeout is None:
        return recorded_timeout is None
    if recorded_timeout is None:
        return False
    return recorded_timeout >= float(eff_timeout)


def _is_arm_invocation_oom_killed(inv: ArmInvocation) -> bool:
    """Return True iff `inv.stats_json_path` explicitly records a prior OOM kill (`oom_killed: true`)."""
    try:
        stats_p = inv.stats_json_path
        if not (stats_p.is_file() and stats_p.stat().st_size > 2):
            return False
        stats_obj = json.loads(stats_p.read_text(encoding="utf-8"))
        return isinstance(stats_obj, Mapping) and stats_obj.get("oom_killed") is True
    except (OSError, ValueError, TypeError):
        return False


def _cleanup_oom_partial_outputs(inv: ArmInvocation) -> None:
    """Remove truncated output, index, and `.tmp.*` artifacts left behind by a SIGKILL'd caller."""
    candidates: list[Path] = [
        inv.out_path,
        Path(f"{inv.out_path}.tmp"),
        Path(f"{inv.out_path}.tbi"),
        Path(f"{inv.out_path}.csi"),
    ]
    try:
        if inv.out_path.parent.is_dir():
            candidates.extend(inv.out_path.parent.glob(f"{inv.out_path.name}.tmp.*"))
    except OSError:
        pass
    for cand in candidates:
        try:
            cand.unlink(missing_ok=True)
        except OSError:
            pass


def _write_oom_killed_stats_json(
    inv: ArmInvocation,
    *,
    exit_code: int,
    wall_seconds: float,
) -> dict[str, Any]:
    """Atomically write an `oom_killed: true` telemetry record into `inv.stats_json_path`."""
    oom_rec: dict[str, Any] = {
        "arm_id": inv.arm_id,
        "dataset_id": inv.dataset_id,
        "item_id": inv.item_id,
        "contig": inv.contig,
        "oom_killed": True,
        "exit_code": int(exit_code),
        "wall_seconds": round(max(0.0, float(wall_seconds)), 3),
        "exceptions_caught": 1,
    }
    inv.stats_json_path.parent.mkdir(parents=True, exist_ok=True)
    tmp_st = inv.stats_json_path.with_name(
        f".{inv.stats_json_path.name}.tmp.{os.getpid()}.{secrets.token_hex(4)}"
    )
    try:
        tmp_st.write_text(json.dumps(oom_rec, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        os.replace(tmp_st, inv.stats_json_path)
    finally:
        tmp_st.unlink(missing_ok=True)
    return oom_rec


def _plan_has_retryable_timed_out_shards(plan: ColocatedPodExecutionPlan) -> bool:
    """
    Return True iff any planned arm/shard has a recorded timeout receipt with
    `recorded_timeout_sec < current effective_timeout_sec`.
    """
    for inv in plan.arm_invocations:
        targets = inv.contig_shards if inv.contig_shards else (inv,)
        for sh in targets:
            if not sh.argv and _extract_deduped_from_arm(sh.notes) is not None:
                continue
            was_timed_out, _ = _read_recorded_shard_timeout_sec(sh)
            if was_timed_out and not _is_arm_invocation_timed_out(sh):
                return True
    return False


def _extract_invocation_required_alignments(
    inv: ArmInvocation,
    unit_paths_by_key: Mapping[tuple[str, str], tuple[Path, ...]],
) -> tuple[Path, ...]:
    """Return every input alignment path required by `inv` (tumor, normal, or multi-BAM)."""
    argv = inv.argv or []
    paths: list[Path] = []
    for flag in ("-b", "--input"):
        if flag in argv and argv.index(flag) + 1 < len(argv):
            bam_spec = str(argv[argv.index(flag) + 1])
            for part in bam_spec.split("|"):
                for sub in part.split(":"):
                    if sub:
                        paths.append(Path(sub))
            break
    if not paths:
        for idx, tok in enumerate(argv):
            s = str(tok)
            if s.startswith(("--reads_tumor=", "--reads_normal=")):
                val = s.split("=", 1)[1]
                if val:
                    paths.append(Path(val))
            elif s in ("--tumor_bam_fn", "--normal_bam_fn") and idx + 1 < len(argv):
                val = str(argv[idx + 1])
                if val:
                    paths.append(Path(val))
    if paths:
        return tuple(paths)
    return unit_paths_by_key.get((inv.dataset_id, inv.item_id), ())


def _plan_has_newly_materialized_items(
    plan: ColocatedPodExecutionPlan,
    summary_path: Path,
    prestage_dir: Path,
) -> bool:
    """
    Return True when `summary_path` recorded a previous partial pod run with `missing_item_ids`
    and at least one of those previously missing pod items is now staged on disk.
    """
    try:
        prev = json.loads(summary_path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return False
    if not isinstance(prev, Mapping):
        return False
    prev_missing = {str(x) for x in (prev.get("missing_item_ids") or []) if str(x).strip()}
    if not prev_missing:
        return False
    for it in plan.pod_items:
        iid = str(it.get("id") or it.get("dest") or "")
        dest_s = str(it.get("dest") or "").strip()
        if iid in prev_missing and dest_s:
            if _is_staged_alignment_ready(_resolve_dest_under_prestage(dest_s, prestage_dir)):
                return True
    return False


def _canonical_arm_dedup_tier(arm_id: str) -> int:
    if arm_id == "Arm_B1":
        return 0
    if arm_id == "Arm_B1_gateG":
        return 1
    if arm_id == "Arm_B2":
        return 2
    if arm_id == "Arm_B2_cal":
        return 3
    if arm_id == "Arm_A":
        return 4
    if arm_id.startswith("SubArm_"):
        return 5
    if arm_id.startswith("UC-"):
        return 6
    return 7


def _order_plane1_arm_invocations(invs: Sequence[ArmInvocation]) -> list[ArmInvocation]:
    """
    Execute modern candidate arms ahead of selective 22-autosome legacy `Arm_A`
    parity runs so pathological `--compat=vardictjava` stalls never starve
    `Arm_B1`/`Arm_B1_gateG`/`Arm_B2`/`Arm_B2_cal` on the same pod, and guarantee
    every parent arm is ordered strictly before any deduped (full-arm or shard-level)
    dependent arm (as well as `Arm_B2` before `Arm_B2_cal`) for the same calling unit.
    """
    primary: list[ArmInvocation] = []
    deferred_arm_a: list[ArmInvocation] = []
    for inv in invs:
        if inv.arm_id == "Arm_A" and len(inv.contig_shards) >= 22:
            deferred_arm_a.append(inv)
        else:
            primary.append(inv)
    base_list = [*primary, *deferred_arm_a]

    by_unit_arm: dict[tuple[str, str, str], int] = {}
    unit_indices: dict[tuple[str, str], list[int]] = {}
    for idx, inv in enumerate(base_list):
        by_unit_arm.setdefault((inv.dataset_id, inv.item_id, inv.arm_id), idx)
        unit_indices.setdefault((inv.dataset_id, inv.item_id), []).append(idx)

    deps_by_idx: dict[int, list[int]] = {}
    for idx, inv in enumerate(base_list):
        parent_arms = list(_extract_all_dedup_parent_arms(inv))
        if inv.arm_id == "Arm_B2_cal" and "Arm_B2" not in parent_arms:
            parent_arms.append("Arm_B2")
        dep_indices: list[int] = []
        for p_arm in parent_arms:
            p_idx = by_unit_arm.get((inv.dataset_id, inv.item_id, p_arm))
            if p_idx is not None and p_idx != idx and p_idx not in dep_indices:
                dep_indices.append(p_idx)
        if dep_indices:
            deps_by_idx[idx] = dep_indices

    # Also enforce canonical parent-before-dedup ordering for raw (un-collapsed) invocations
    for u_idxs in unit_indices.values():
        if len(u_idxs) < 2:
            continue
        for pos_a, idx_a in enumerate(u_idxs):
            inv_a = base_list[idx_a]
            if not _is_vardictrust_dedup_eligible(inv_a) or not inv_a.argv:
                continue
            tier_a = _canonical_arm_dedup_tier(inv_a.arm_id)
            for idx_b in u_idxs[pos_a + 1 :]:
                inv_b = base_list[idx_b]
                if not _is_vardictrust_dedup_eligible(inv_b) or not inv_b.argv:
                    continue
                if inv_b.arm_id == "Arm_A" and len(inv_b.contig_shards) >= 22:
                    continue
                tier_b = _canonical_arm_dedup_tier(inv_b.arm_id)
                if tier_b >= tier_a:
                    continue
                if _can_full_dedup_arm_from_source(inv_b, inv_a):
                    deps = deps_by_idx.setdefault(idx_a, [])
                    if idx_b not in deps:
                        deps.append(idx_b)
                elif inv_a.contig_shards and inv_b.contig_shards:
                    b_shards_set = {
                        (sh.contig, _normalized_arm_cli_signature(sh))
                        for sh in inv_b.contig_shards
                        if sh.contig is not None and sh.argv
                    }
                    a_matches_b = any(
                        (sh.contig, _normalized_arm_cli_signature(sh)) in b_shards_set
                        for sh in inv_a.contig_shards
                        if sh.contig is not None and sh.argv
                    )
                    if a_matches_b and len(inv_b.contig_shards) >= len(inv_a.contig_shards):
                        deps = deps_by_idx.setdefault(idx_a, [])
                        if idx_b not in deps:
                            deps.append(idx_b)

    emitted: list[ArmInvocation] = []
    state: dict[int, int] = {}

    def _emit(i: int) -> None:
        st = state.get(i, 0)
        if st in (1, 2):
            return
        state[i] = 1
        for dep_i in deps_by_idx.get(i, ()):
            _emit(dep_i)
        state[i] = 2
        emitted.append(base_list[i])

    for i in range(len(base_list)):
        _emit(i)
    return emitted


def _link_or_copy_file_atomic(src: Path, dst: Path) -> None:
    """Atomically materialize `dst` from `src` via hardlink (falling back to `shutil.copy2`)."""
    dst.parent.mkdir(parents=True, exist_ok=True)
    if dst.is_file() and os.path.samefile(src, dst):
        return
    tmp = dst.with_name(f".{dst.name}.tmp.{os.getpid()}.{secrets.token_hex(4)}")
    try:
        try:
            os.link(src, tmp)
        except OSError:
            shutil.copy2(src, tmp)
        os.replace(tmp, dst)
    finally:
        tmp.unlink(missing_ok=True)


def _materialize_deduped_arm_outputs(src_inv: ArmInvocation, dst_inv: ArmInvocation) -> None:
    """
    Materialize `dst_inv` outputs (`.vcf.gz`/`.splice.tsv`/`.var`, `.tbi`/`.csi`, and `.stats.json`
    with `arm_id=dst_inv.arm_id` and `deduped_from_arm=src_inv.arm_id`) directly from `src_inv`.
    """
    if (
        _is_arm_invocation_complete(dst_inv)
        and src_inv.out_path.is_file()
        and dst_inv.out_path.stat().st_mtime >= src_inv.out_path.stat().st_mtime
    ):
        print(
            f"[arm_runner] RESUME-SKIP deduped complete arm={dst_inv.arm_id} item={dst_inv.item_id} shard={dst_inv.contig}",
            flush=True,
        )
        return
    if not src_inv.out_path.is_file():
        if dst_inv.expected_unsupported:
            return
        was_src_to, src_to_sec = _read_recorded_shard_timeout_sec(src_inv)
        if was_src_to:
            _cleanup_oom_partial_outputs(dst_inv)
            src_wall = 0.0
            try:
                src_st = json.loads(src_inv.stats_json_path.read_text(encoding="utf-8"))
                if isinstance(src_st, Mapping):
                    src_wall = float(src_st.get("wall_seconds") or 0.0)
            except (OSError, ValueError, TypeError):
                src_wall = 0.0
            dst_inv.stats_json_path.parent.mkdir(parents=True, exist_ok=True)
            to_payload = {
                "arm_id": dst_inv.arm_id,
                "dataset_id": dst_inv.dataset_id,
                "item_id": dst_inv.item_id,
                "contig": dst_inv.contig,
                "deduped_from_arm": src_inv.arm_id,
                "timed_out": True,
                "timeout_sec": src_to_sec,
                "wall_seconds": round(max(0.0, src_wall), 3),
                "exceptions_caught": 1,
            }
            tmp_to = dst_inv.stats_json_path.with_name(
                f".{dst_inv.stats_json_path.name}.tmp.{os.getpid()}.{secrets.token_hex(4)}"
            )
            try:
                tmp_to.write_text(json.dumps(to_payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
                os.replace(tmp_to, dst_inv.stats_json_path)
            finally:
                tmp_to.unlink(missing_ok=True)
            return
        if _is_arm_invocation_oom_killed(src_inv):
            _cleanup_oom_partial_outputs(dst_inv)
            dst_inv.stats_json_path.parent.mkdir(parents=True, exist_ok=True)
            oom_payload = {
                "arm_id": dst_inv.arm_id,
                "dataset_id": dst_inv.dataset_id,
                "item_id": dst_inv.item_id,
                "contig": dst_inv.contig,
                "deduped_from_arm": src_inv.arm_id,
                "oom_killed": True,
                "exceptions_caught": 1,
            }
            tmp_oom = dst_inv.stats_json_path.with_name(
                f".{dst_inv.stats_json_path.name}.tmp.{os.getpid()}.{secrets.token_hex(4)}"
            )
            try:
                tmp_oom.write_text(json.dumps(oom_payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
                os.replace(tmp_oom, dst_inv.stats_json_path)
            finally:
                tmp_oom.unlink(missing_ok=True)
            return
        raise FileNotFoundError(
            f"Cannot materialize deduped {dst_inv.arm_id!r} ({dst_inv.item_id}): "
            f"missing source {src_inv.arm_id!r} output {src_inv.out_path}"
        )

    _link_or_copy_file_atomic(src_inv.out_path, dst_inv.out_path)
    for idx_ext in (".tbi", ".csi"):
        src_idx = Path(f"{src_inv.out_path}{idx_ext}")
        if src_idx.is_file():
            _link_or_copy_file_atomic(src_idx, Path(f"{dst_inv.out_path}{idx_ext}"))

    base_stats: dict[str, Any] = {}
    if src_inv.stats_json_path.is_file():
        try:
            loaded = json.loads(src_inv.stats_json_path.read_text(encoding="utf-8"))
            if isinstance(loaded, Mapping):
                base_stats = dict(loaded)
        except (OSError, ValueError):
            base_stats = {}
    base_stats["arm_id"] = dst_inv.arm_id
    base_stats["deduped_from_arm"] = src_inv.arm_id

    dst_inv.stats_json_path.parent.mkdir(parents=True, exist_ok=True)
    tmp_st = dst_inv.stats_json_path.with_name(
        f".{dst_inv.stats_json_path.name}.tmp.{os.getpid()}.{secrets.token_hex(4)}"
    )
    try:
        tmp_st.write_text(json.dumps(base_stats, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        os.replace(tmp_st, dst_inv.stats_json_path)
    finally:
        tmp_st.unlink(missing_ok=True)


def _is_arm_invocation_complete(inv: ArmInvocation) -> bool:
    """Return True iff `inv` has non-empty, valid outputs, expected index, and stats JSON on disk."""
    if inv.expected_unsupported:
        return False
    try:
        stats_p = inv.stats_json_path
        if not (stats_p.is_file() and stats_p.stat().st_size > 2):
            return False
        stats_obj = json.loads(stats_p.read_text(encoding="utf-8"))
        if (
            not isinstance(stats_obj, Mapping)
            or stats_obj.get("timed_out") is True
            or stats_obj.get("oom_killed") is True
        ):
            return False

        out_p = inv.out_path
        if inv.mode == "soc_local" and out_p.is_dir():
            return any(p.is_file() and p.stat().st_size > 0 for p in out_p.rglob("*"))

        if not (out_p.is_file() and out_p.stat().st_size > 0):
            return False
        if out_p.name.endswith((".vcf.gz", ".bgz")):
            if out_p.stat().st_size < 28:
                return False
            with open(out_p, "rb") as fh:
                if fh.read(2) != b"\x1f\x8b":
                    return False
            notes_s = inv.notes or ""
            if "--csi" in inv.argv or "[index=csi]" in notes_s:
                csi_p = Path(f"{out_p}.csi")
                if not (csi_p.is_file() and csi_p.stat().st_size > 0):
                    return False
            elif (
                "--tbi" in inv.argv
                or "--index" in inv.argv
                or bool(inv.contig_shards)
                or inv.mode == "soc_unseen_oci"
                or (_extract_deduped_from_arm(notes_s) is not None and "[index=none]" not in notes_s)
            ):
                tbi_p = Path(f"{out_p}.tbi")
                if not (tbi_p.is_file() and tbi_p.stat().st_size > 0):
                    return False
    except (OSError, ValueError):
        return False
    return True


def _resolve_plane1_summary_path(plan: ColocatedPodExecutionPlan) -> Path:
    """Isolate scoped `--arms` / `--datasets` receipts so partial workers never overwrite full-pod summaries."""
    if plan.arms_filter is None and plan.datasets_filter is None:
        return plan.results_dir / f"pod_{plan.pod_id}_plane1_summary.json"
    slug_parts: list[str] = []
    if plan.arms_filter is not None:
        slug_parts.append("_".join(re.sub(r"[^A-Za-z0-9]+", "", a) for a in plan.arms_filter) or "arms")
    if plan.datasets_filter is not None:
        slug_parts.append("ds_" + "_".join(re.sub(r"[^A-Za-z0-9]+", "", d) for d in plan.datasets_filter))
    arms_slug = "_".join(slug_parts) or "scoped"
    items_joined = ",".join(sorted(str(it.get("id") or "") for it in plan.pod_items))
    items_sha8 = hashlib.sha256(items_joined.encode("utf-8")).hexdigest()[:8]
    return plan.results_dir / f"pod_{plan.pod_id}_scoped_{arms_slug}_{items_sha8}_plane1_summary.json"


def _cleanup_dataset_scoped_outputs(plan: ColocatedPodExecutionPlan) -> int:
    """
    Remove stale pre-rerun VCF/stats/result files strictly for invocations and evaluation
    units in `plan` (enforcing `plan.datasets_filter` containment when set).
    """
    allowed_ds = set(plan.datasets_filter) if plan.datasets_filter is not None else None
    removed = 0

    def _unlink_file(path: Path) -> None:
        nonlocal removed
        try:
            if path.is_file() or path.is_symlink():
                path.unlink()
                removed += 1
        except OSError:
            pass

    for inv in (*plan.arm_invocations, *plan.unseen_soc_invocations):
        if allowed_ds is not None and inv.dataset_id not in allowed_ds:
            continue
        targets = [inv, *inv.contig_shards]
        for target in targets:
            for cand in (
                target.out_path,
                Path(f"{target.out_path}.tmp"),
                Path(f"{target.out_path}.tbi"),
                Path(f"{target.out_path}.csi"),
                target.stats_json_path,
            ):
                _unlink_file(cand)

    for ev in plan.evaluation_units:
        if allowed_ds is not None and ev.dataset_id not in allowed_ds:
            continue
        claim_dir = plan.results_dir / ev.claim_id
        if claim_dir.is_dir():
            prefix = f"{ev.dataset_id}.{ev.item_id}."
            for p in claim_dir.iterdir():
                if p.name.startswith(prefix) and (p.is_file() or p.is_symlink()):
                    _unlink_file(p)
            av_dir = claim_dir / "aardvark"
            if av_dir.is_dir():
                for d in av_dir.iterdir():
                    if d.name.startswith(prefix) and d.is_dir():
                        shutil.rmtree(d, ignore_errors=True)
                        removed += 1
    return removed


def _intersect_bed_files(a_bed: Path, b_bed: Path, dst_bed: Path) -> Path:
    """Intersect two 0-based BED files and merge overlapping intervals atomically into `dst_bed`."""

    def _read_intervals(bed_p: Path) -> dict[str, list[tuple[int, int]]]:
        by_chr: dict[str, list[tuple[int, int]]] = {}
        with open(bed_p, "r", encoding="utf-8") as fh:
            for raw in fh:
                ln = raw.strip()
                if not ln or ln.startswith(("#", "track ", "browser ")):
                    continue
                cols = ln.split("\t")
                if len(cols) < 3:
                    continue
                try:
                    s0, e0 = int(cols[1]), int(cols[2])
                except ValueError:
                    continue
                if e0 <= s0:
                    continue
                by_chr.setdefault(cols[0], []).append((s0, e0))
        merged_chr: dict[str, list[tuple[int, int]]] = {}
        for ctg, spans in by_chr.items():
            spans.sort()
            merged: list[tuple[int, int]] = []
            for s0, e0 in spans:
                if merged and s0 <= merged[-1][1]:
                    merged[-1] = (merged[-1][0], max(merged[-1][1], e0))
                else:
                    merged.append((s0, e0))
            merged_chr[ctg] = merged
        return merged_chr

    ivs_a = _read_intervals(a_bed)
    ivs_b = _read_intervals(b_bed)
    out_lines: list[str] = []
    for ctg, b_spans in ivs_b.items():
        a_spans = ivs_a.get(ctg)
        if not a_spans:
            continue
        ia = ib = 0
        ctg_merged: list[tuple[int, int]] = []
        while ia < len(a_spans) and ib < len(b_spans):
            as0, ae0 = a_spans[ia]
            bs0, be0 = b_spans[ib]
            lo = max(as0, bs0)
            hi = min(ae0, be0)
            if hi > lo:
                if ctg_merged and lo <= ctg_merged[-1][1]:
                    ctg_merged[-1] = (ctg_merged[-1][0], max(ctg_merged[-1][1], hi))
                else:
                    ctg_merged.append((lo, hi))
            if ae0 < be0:
                ia += 1
            else:
                ib += 1
        for s0, e0 in ctg_merged:
            out_lines.append(f"{ctg}\t{s0}\t{e0}\n")

    if not out_lines:
        return b_bed
    dst_bed.parent.mkdir(parents=True, exist_ok=True)
    tmp = dst_bed.with_name(f".{dst_bed.name}.tmp.{os.getpid()}.{secrets.token_hex(4)}")
    try:
        tmp.write_text("".join(out_lines), encoding="utf-8")
        os.replace(tmp, dst_bed)
    finally:
        tmp.unlink(missing_ok=True)
    return dst_bed


def _filter_bed_to_contigs(
    src_bed: Path,
    allowed_contigs: Sequence[str],
    dst_bed: Path,
) -> Path:
    """Filter `src_bed` atomically to `allowed_contigs` when strictly narrower than `src_bed`."""
    exact_set = {str(c).strip() for c in allowed_contigs if str(c).strip()}
    if not exact_set or not src_bed.is_file():
        return src_bed
    toggled_set = exact_set | {
        (c[3:] if c.startswith("chr") else f"chr{c}") for c in exact_set
    }
    total_rows = 0
    exact_lines: list[str] = []
    toggled_lines: list[str] = []
    with open(src_bed, "r", encoding="utf-8") as fh:
        for raw in fh:
            ln = raw.strip()
            if not ln or ln.startswith(("#", "track ", "browser ")):
                continue
            cols = ln.split("\t")
            if len(cols) < 3:
                continue
            total_rows += 1
            ctg = cols[0]
            out_ln = ln + "\n"
            if ctg in exact_set:
                exact_lines.append(out_ln)
            if ctg in toggled_set:
                toggled_lines.append(out_ln)
    chosen = exact_lines if exact_lines else toggled_lines
    if not chosen or len(chosen) >= total_rows:
        return src_bed
    dst_bed.parent.mkdir(parents=True, exist_ok=True)
    tmp = dst_bed.with_name(f".{dst_bed.name}.tmp.{os.getpid()}.{secrets.token_hex(4)}")
    try:
        tmp.write_text("".join(chosen), encoding="utf-8")
        os.replace(tmp, dst_bed)
    finally:
        tmp.unlink(missing_ok=True)
    return dst_bed


def _merge_wgs_shard_vcfs(
    shard_invs: Sequence[ArmInvocation],
    merged_vcf: Path,
    *,
    env: Mapping[str, str],
    runner: Callable[..., subprocess.CompletedProcess[str]],
) -> Path:
    """Merge per-contig WGS shard VCFs via `bcftools concat -a -D -Oz` + `tabix -p vcf -f`."""
    shard_paths = [sh.out_path for sh in shard_invs if sh.out_path.is_file()]
    if not shard_paths:
        raise FileNotFoundError(f"No shard VCFs produced to merge into {merged_vcf}")

    merged_vcf.parent.mkdir(parents=True, exist_ok=True)
    bcftools_bin = shutil.which("bcftools", path=env.get("PATH")) or "bcftools"
    tabix_bin = shutil.which("tabix", path=env.get("PATH")) or "tabix"

    tmp_merged = merged_vcf.with_name(f".{merged_vcf.name}.tmp.{os.getpid()}.{secrets.token_hex(4)}.vcf.gz")
    try:
        cmd = [bcftools_bin, "concat", "-a", "-D", "-Oz", "-o", str(tmp_merged), *[str(p) for p in shard_paths]]
        proc = runner(cmd, env=dict(env), capture_output=True, text=True, check=False)
        if int(proc.returncode) != 0:
            raise RuntimeError(f"bcftools concat failed (rc={proc.returncode}): {(proc.stderr or '')[-300:]}")
        idx_proc = runner(
            [tabix_bin, "-p", "vcf", "-f", str(tmp_merged)],
            env=dict(env),
            capture_output=True,
            text=True,
            check=False,
        )
        if int(idx_proc.returncode) != 0:
            raise RuntimeError(f"tabix failed on merged VCF (rc={idx_proc.returncode}): {(idx_proc.stderr or '')[-300:]}")
        os.replace(tmp_merged, merged_vcf)
        tmp_tbi = Path(f"{tmp_merged}.tbi")
        if tmp_tbi.is_file():
            os.replace(tmp_tbi, Path(f"{merged_vcf}.tbi"))
    finally:
        tmp_merged.unlink(missing_ok=True)
        Path(f"{tmp_merged}.tbi").unlink(missing_ok=True)
    return merged_vcf


def _merge_wgs_shard_stats_json(
    shard_invs: Sequence[ArmInvocation],
    merged_stats_path: Path,
    *,
    timed_out_shards: Sequence[str] = (),
    oom_killed_shards: Sequence[str] = (),
    all_shards_oom: bool = False,
) -> dict[str, Any]:
    """Sum additive numeric fields and take max peak-RSS across per-contig shard `stats.json` files."""
    sum_keys = (
        "cpu_seconds",
        "wall_seconds",
        "elapsed_sec",
        "reads_processed",
        "variants_called",
        "variants_pass",
        "exceptions_caught",
        "tiles_processed",
    )
    max_keys = ("max_rss_kb", "peak_rss_kb")
    merged: dict[str, Any] = {
        "shard_count": len(shard_invs),
        "contigs": [sh.contig for sh in shard_invs if sh.contig],
    }
    if timed_out_shards:
        merged["timed_out_shards"] = list(timed_out_shards)
    if oom_killed_shards:
        merged["oom_killed_shards"] = list(oom_killed_shards)
    if all_shards_oom:
        merged["oom_killed"] = True
    loaded_any = False
    deduped_shards: dict[str, str] = {}
    for sh in shard_invs:
        if not sh.stats_json_path.is_file():
            continue
        try:
            data = json.loads(sh.stats_json_path.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            continue
        if not isinstance(data, Mapping):
            continue
        loaded_any = True
        dedup_src = data.get("deduped_from_arm")
        if isinstance(dedup_src, str) and dedup_src.strip():
            deduped_shards[str(sh.contig or sh.item_id)] = dedup_src.strip()
        for k in sum_keys:
            if k in data and isinstance(data[k], (int, float)) and not isinstance(data[k], bool):
                prev = merged.get(k, 0)
                merged[k] = prev + data[k]
        for k in max_keys:
            if k in data and isinstance(data[k], (int, float)) and not isinstance(data[k], bool):
                prev = merged.get(k, 0)
                merged[k] = max(prev, data[k])
    if deduped_shards:
        merged["deduped_shards"] = deduped_shards
        if shard_invs and len(deduped_shards) == len(shard_invs) and len(set(deduped_shards.values())) == 1:
            merged["deduped_from_arm"] = next(iter(deduped_shards.values()))
    if not loaded_any:
        merged.setdefault("cpu_seconds", 0.0)
        merged.setdefault("wall_seconds", 0.0)
        merged.setdefault("exceptions_caught", 0)

    merged_stats_path.parent.mkdir(parents=True, exist_ok=True)
    tmp = merged_stats_path.with_name(f".{merged_stats_path.name}.tmp.{os.getpid()}.{secrets.token_hex(4)}")
    try:
        tmp.write_text(json.dumps(merged, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        os.replace(tmp, merged_stats_path)
    finally:
        tmp.unlink(missing_ok=True)
    return merged


def _cleanup_clairs_work_dir(work_dir: Path, parent_dir: Path) -> None:
    try:
        resolved_wd = work_dir.resolve()
        resolved_parent = parent_dir.resolve()
        if resolved_wd != resolved_parent and resolved_wd.is_relative_to(resolved_parent) and work_dir.exists():
            shutil.rmtree(work_dir, ignore_errors=True)
    except OSError:
        pass


def _finalize_clairs_output(
    soc_inv: ArmInvocation,
    *,
    env: Mapping[str, str],
    runner: Callable[..., subprocess.CompletedProcess[str]],
) -> Path:
    """Rename/merge ClairS per-item `--output_dir` VCF + `.tbi` into `soc_inv.out_path`."""
    cs_out = soc_inv.out_path
    cs_out.parent.mkdir(parents=True, exist_ok=True)
    tabix_bin = shutil.which("tabix", path=env.get("PATH")) or "tabix"
    bcftools_bin = shutil.which("bcftools", path=env.get("PATH")) or "bcftools"
    work_dir = (
        Path(soc_inv.argv[soc_inv.argv.index("--output_dir") + 1])
        if "--output_dir" in soc_inv.argv
        else None
    )

    if cs_out.is_file():
        if not Path(f"{cs_out}.tbi").is_file():
            runner([tabix_bin, "-p", "vcf", "-f", str(cs_out)], env=dict(env), capture_output=True, text=True, check=False)
        if work_dir is not None and Path(f"{cs_out}.tbi").is_file():
            _cleanup_clairs_work_dir(work_dir, cs_out.parent)
        return cs_out

    if work_dir is None:
        return cs_out
    merged_cand = work_dir / "output.vcf.gz"
    if not merged_cand.is_file():
        split_vcfs = [p for p in (work_dir / "snv.vcf.gz", work_dir / "indel.vcf.gz") if p.is_file()]
        if split_vcfs:
            proc = runner(
                [bcftools_bin, "concat", "-a", "-D", "-Oz", "-o", str(merged_cand), *[str(p) for p in split_vcfs]],
                env=dict(env),
                capture_output=True,
                text=True,
                check=False,
            )
            if int(proc.returncode) != 0:
                raise RuntimeError(f"Failed merging ClairS split VCFs in {work_dir}: {(proc.stderr or '')[-300:]}")
            runner([tabix_bin, "-p", "vcf", "-f", str(merged_cand)], env=dict(env), capture_output=True, text=True, check=False)

    if merged_cand.is_file():
        cand_tbi = Path(f"{merged_cand}.tbi")
        if not cand_tbi.is_file():
            runner([tabix_bin, "-p", "vcf", "-f", str(merged_cand)], env=dict(env), capture_output=True, text=True, check=False)
        os.replace(merged_cand, cs_out)
        if cand_tbi.is_file():
            os.replace(cand_tbi, Path(f"{cs_out}.tbi"))
        if cs_out.is_file() and Path(f"{cs_out}.tbi").is_file():
            _cleanup_clairs_work_dir(work_dir, cs_out.parent)
    return cs_out


def _ensure_unseen_soc_index_and_stats(
    soc_inv: ArmInvocation,
    wall_sec: float,
    *,
    env: Mapping[str, str],
    runner: Callable[..., subprocess.CompletedProcess[str]],
) -> None:
    """Ensure unseen SoC VCF output has a `.tbi` index and atomic `.stats.json` completion receipt."""
    if not soc_inv.out_path.is_file():
        return
    if soc_inv.out_path.name.endswith((".vcf.gz", ".bgz")):
        tbi_p = Path(f"{soc_inv.out_path}.tbi")
        if not (tbi_p.is_file() and tbi_p.stat().st_size > 0):
            tabix_bin = shutil.which("tabix", path=env.get("PATH")) or "tabix"
            proc = runner(
                [tabix_bin, "-p", "vcf", "-f", str(soc_inv.out_path)],
                env=dict(env),
                capture_output=True,
                text=True,
                check=False,
            )
            if int(proc.returncode) != 0 or not (tbi_p.is_file() and tbi_p.stat().st_size > 0):
                raise RuntimeError(
                    f"tabix failed on unseen SoC VCF {soc_inv.out_path} (rc={proc.returncode}): "
                    f"{(proc.stderr or '')[-300:]}"
                )
    stats_p = soc_inv.stats_json_path
    if not (stats_p.is_file() and stats_p.stat().st_size > 2):
        stats_p.parent.mkdir(parents=True, exist_ok=True)
        payload = {
            "arm_id": soc_inv.arm_id,
            "dataset_id": soc_inv.dataset_id,
            "item_id": soc_inv.item_id,
            "mode": soc_inv.mode,
            "wall_seconds": round(float(wall_sec), 3),
            "exceptions_caught": 0,
        }
        tmp = stats_p.with_name(f".{stats_p.name}.tmp.{os.getpid()}.{secrets.token_hex(4)}")
        try:
            tmp.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
            os.replace(tmp, stats_p)
        finally:
            tmp.unlink(missing_ok=True)


def _ensure_autosome_eval_bed(
    eval_bed: Path | None,
    ref_fasta_path: Path,
    ref_fasta_id: str,
    study_root: Path,
) -> Path:
    """Return existing `eval_bed` harmonized to `<ref_fasta_path>.fai`, or materialize an autosome BED."""
    if eval_bed is not None and eval_bed.is_file():
        return _harmonize_eval_bed_for_reference(
            eval_bed,
            ref_fasta_path=ref_fasta_path,
            ref_fasta_id=ref_fasta_id,
            study_root=study_root,
        )
    dst = eval_bed if eval_bed is not None else (study_root / "tmp" / "eval_beds" / f"{ref_fasta_id}.autosomes.bed")
    dst.parent.mkdir(parents=True, exist_ok=True)
    fai_p = Path(f"{ref_fasta_path}.fai")
    lines: list[str] = []
    if fai_p.is_file():
        autosomes = {f"chr{i}" for i in range(1, 23)} | {str(i) for i in range(1, 23)}
        with open(fai_p, "r", encoding="utf-8") as fh:
            for raw in fh:
                cols = raw.strip().split("\t")
                if len(cols) >= 2 and cols[0] in autosomes and cols[1].isdigit():
                    lines.append(f"{cols[0]}\t0\t{int(cols[1])}\n")
    if not lines:
        for ctg, span in get_contig_spans_for_ref(ref_fasta_id, mode="autosome22", fasta_path=ref_fasta_path):
            end_bp = int(span.split("-", 1)[1])
            lines.append(f"{ctg}\t0\t{end_bp}\n")
    tmp = dst.with_name(f".{dst.name}.tmp.{os.getpid()}.{secrets.token_hex(4)}")
    try:
        tmp.write_text("".join(lines), encoding="utf-8")
        os.replace(tmp, dst)
    finally:
        tmp.unlink(missing_ok=True)
    return dst


def _ensure_bgzf_tabix_vcf(
    src_vcf: Path,
    work_dir: Path,
    *,
    env: Mapping[str, str],
    runner: Callable[..., subprocess.CompletedProcess[str]],
) -> Path:
    if src_vcf.name.endswith((".vcf.gz", ".bgz")) and Path(f"{src_vcf}.tbi").is_file():
        return src_vcf
    work_dir.mkdir(parents=True, exist_ok=True)
    dst = work_dir / (src_vcf.name if src_vcf.name.endswith((".vcf.gz", ".bgz")) else f"{src_vcf.name}.gz")
    bcftools_bin = shutil.which("bcftools", path=env.get("PATH")) or "bcftools"
    tabix_bin = shutil.which("tabix", path=env.get("PATH")) or "tabix"
    proc = runner(
        [bcftools_bin, "view", "-Oz", "-o", str(dst), str(src_vcf)],
        env=dict(env),
        capture_output=True,
        text=True,
        check=False,
    )
    if int(proc.returncode) != 0:
        return src_vcf
    runner([tabix_bin, "-p", "vcf", "-f", str(dst)], env=dict(env), capture_output=True, text=True, check=False)
    return dst


def _truth_vcf_needs_eval_normalization(src_vcf: Path, *, max_probe_records: int = 200) -> bool:
    """
    Return True when a baseline truth VCF cannot be scored directly by `rtg vcfeval` /
    `aardvark compare` without normalization:
    - sites-only VCF (`< 10` columns, e.g. SEQC2 v1.2.1 `sSNV`/`sINDEL`/`merged`),
    - multi-sample truth VCF (`> 10` columns, e.g. COLO829 tumor+normal truth),
    - single-sample truth VCF lacking a valid `GT` field (`FORMAT` without `GT`, or missing `./.`),
    - composite `PASS;` FILTER tokens (`PASS;HighConf`, `PASS;MedConf`) that `rtg vcfeval`
      rejects as non-PASS (`0 total baseline variants`).
    """
    try:
        with open(src_vcf, "rb") as raw_fh:
            is_gz = raw_fh.read(2) == b"\x1f\x8b"
        opener = (lambda p: gzip.open(p, "rt", encoding="utf-8", errors="replace")) if is_gz else (
            lambda p: open(p, "r", encoding="utf-8", errors="replace")
        )
        hdr_cols: list[str] = []
        probed = 0
        with opener(src_vcf) as fh:
            for line in fh:
                if line.startswith("##"):
                    continue
                if line.startswith("#CHROM"):
                    hdr_cols = line.rstrip("\r\n").split("\t")
                    if len(hdr_cols) != 10:
                        return True
                    continue
                if not line.strip():
                    continue
                cols = line.rstrip("\r\n").split("\t")
                if len(cols) != 10:
                    return True
                flt_tokens = [t.strip() for t in cols[6].split(";") if t.strip()]
                if len(flt_tokens) > 1 and "PASS" in flt_tokens:
                    return True
                fmt_keys = cols[8].split(":")
                if "GT" not in fmt_keys:
                    return True
                gt_idx = fmt_keys.index("GT")
                samp_vals = cols[9].split(":")
                gt_val = samp_vals[gt_idx] if gt_idx < len(samp_vals) else "."
                if gt_val in ("", ".", "./.", ".|."):
                    return True
                probed += 1
                if probed >= max_probe_records:
                    break
    except OSError:
        return False
    return False


def _prepare_truth_vcf_for_eval(
    src_vcf: Path,
    work_dir: Path,
    *,
    env: Mapping[str, str],
    runner: Callable[..., subprocess.CompletedProcess[str]],
) -> Path:
    """
    Prepare a baseline truth VCF for `rtg vcfeval` and `aardvark compare`.

    Standard single-sample GIAB/benchmark VCFs with `GT` and plain `PASS`/`.` FILTERs are
    passed directly through `_ensure_bgzf_tabix_vcf` unchanged. Sites-only (`SEQC2 v1.2.1`
    with `PASS;HighConf`/`PASS;MedConf`), multi-sample (`COLO829`), or `GT`-less somatic
    truth VCFs are normalized into a cached single-sample `TRUTH` BGZF+tabix VCF with
    `FORMAT=GT` (`0/1`) and composite `PASS;*` filters collapsed to `PASS` (while keeping
    genuinely filtered non-PASS records untouched).
    """
    if not _truth_vcf_needs_eval_normalization(src_vcf):
        return _ensure_bgzf_tabix_vcf(src_vcf, work_dir, env=env, runner=runner)

    work_dir.mkdir(parents=True, exist_ok=True)
    stem = src_vcf.name
    for suf in (".vcf.gz", ".vcf.bgz", ".vcf"):
        if stem.endswith(suf):
            stem = stem[: -len(suf)]
            break
    dst_gz = work_dir / f"{stem}.eval_norm.vcf.gz"
    dst_tbi = Path(f"{dst_gz}.tbi")
    if (
        dst_gz.is_file()
        and dst_gz.stat().st_size > 0
        and dst_tbi.is_file()
        and dst_tbi.stat().st_size > 0
        and dst_gz.stat().st_mtime >= src_vcf.stat().st_mtime
    ):
        return dst_gz

    plain_tmp = work_dir / f".{stem}.eval_norm.{os.getpid()}.{secrets.token_hex(4)}.vcf"
    gz_tmp = work_dir / f".{stem}.eval_norm.{os.getpid()}.{secrets.token_hex(4)}.vcf.gz"
    try:
        with open(src_vcf, "rb") as raw_fh:
            is_gz = raw_fh.read(2) == b"\x1f\x8b"
        opener = (lambda p: gzip.open(p, "rt", encoding="utf-8", errors="replace")) if is_gz else (
            lambda p: open(p, "r", encoding="utf-8", errors="replace")
        )
        saw_gt_header = False
        with opener(src_vcf) as src_fh, open(plain_tmp, "w", encoding="utf-8") as out_fh:
            for line in src_fh:
                if line.startswith("##"):
                    if line.startswith("##FORMAT=<ID=GT,"):
                        saw_gt_header = True
                    out_fh.write(line)
                    continue
                if line.startswith("#CHROM"):
                    if not saw_gt_header:
                        out_fh.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
                    out_fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTRUTH\n")
                    continue
                if not line.strip():
                    continue
                cols = line.rstrip("\r\n").split("\t")
                if len(cols) < 8:
                    continue
                flt_tokens = [t.strip() for t in cols[6].split(";") if t.strip()]
                if "PASS" in flt_tokens:
                    cols[6] = "PASS"
                out_fh.write("\t".join(cols[:8]) + "\tGT\t0/1\n")

        bcftools_bin = shutil.which("bcftools", path=env.get("PATH")) or "bcftools"
        bgzip_bin = shutil.which("bgzip", path=env.get("PATH")) or "bgzip"
        tabix_bin = shutil.which("tabix", path=env.get("PATH")) or "tabix"

        # Prefer bgzip + tabix (fast, preserves existing contig order); fall back to bcftools sort if needed
        compressed = False
        if shutil.which("bgzip", path=env.get("PATH")) is not None:
            with open(gz_tmp, "wb") as gz_fh:
                p_bgz = subprocess.run(
                    [bgzip_bin, "-c", str(plain_tmp)],
                    env=dict(env),
                    stdout=gz_fh,
                    stderr=subprocess.PIPE,
                    text=False,
                    check=False,
                )
            compressed = int(p_bgz.returncode) == 0 and gz_tmp.is_file() and gz_tmp.stat().st_size > 0
        if not compressed:
            p_bcf = runner(
                [bcftools_bin, "view", "-Oz", "-o", str(gz_tmp), str(plain_tmp)],
                env=dict(env),
                capture_output=True,
                text=True,
                check=False,
            )
            compressed = int(p_bcf.returncode) == 0 and gz_tmp.is_file() and gz_tmp.stat().st_size > 0
        if not compressed:
            with open(plain_tmp, "rb") as src_b, gzip.open(gz_tmp, "wb") as gz_b:
                shutil.copyfileobj(src_b, gz_b)

        p_tbi = runner(
            [tabix_bin, "-p", "vcf", "-f", str(gz_tmp)],
            env=dict(env),
            capture_output=True,
            text=True,
            check=False,
        )
        if int(p_tbi.returncode) != 0 and shutil.which("bcftools", path=env.get("PATH")) is not None:
            sorted_tmp = work_dir / f".{stem}.eval_norm_sorted.{os.getpid()}.{secrets.token_hex(4)}.vcf.gz"
            try:
                p_sort = runner(
                    [bcftools_bin, "sort", "-Oz", "-o", str(sorted_tmp), str(plain_tmp)],
                    env=dict(env),
                    capture_output=True,
                    text=True,
                    check=False,
                )
                if int(p_sort.returncode) == 0 and sorted_tmp.is_file() and sorted_tmp.stat().st_size > 0:
                    os.replace(sorted_tmp, gz_tmp)
                    runner([tabix_bin, "-p", "vcf", "-f", str(gz_tmp)], env=dict(env), capture_output=True, text=True, check=False)
            finally:
                sorted_tmp.unlink(missing_ok=True)

        os.replace(gz_tmp, dst_gz)
        tmp_tbi = Path(f"{gz_tmp}.tbi")
        if tmp_tbi.is_file():
            os.replace(tmp_tbi, dst_tbi)
        return dst_gz
    finally:
        plain_tmp.unlink(missing_ok=True)
        gz_tmp.unlink(missing_ok=True)
        Path(f"{gz_tmp}.tbi").unlink(missing_ok=True)


def _write_fallback_summary_tsv(summary_tsv: Path, eval_res: Any) -> None:
    """Write an Aardvark-compatible `*.summary.tsv` atomically from `UnitEvalResult` when Aardvark did not run."""
    q = eval_res.quadrants
    tp_b = int(q.get("tp_baseline", 0))
    tp_c = int(q.get("tp_call", 0))
    fp = int(q.get("fp", 0))
    fn = int(q.get("fn", 0))
    t_tot = tp_b + fn
    q_tot = tp_c + fp
    summary_tsv.parent.mkdir(parents=True, exist_ok=True)
    tmp_tsv = summary_tsv.with_name(
        f".{summary_tsv.name}.tmp.{os.getpid()}.{secrets.token_hex(4)}"
    )
    try:
        tmp_tsv.write_text(
            "##aardvark_version 1.3.0\n"
            "comparison\tregion_label\tvariant_type\ttruth_total\ttruth_tp\ttruth_fn\t"
            "query_total\tquery_tp\tquery_fp\tmetric_recall\tmetric_precision\tmetric_f1\n"
            f"GT\tALL\tALL\t{t_tot}\t{tp_b}\t{fn}\t{q_tot}\t{tp_c}\t{fp}\t"
            f"{eval_res.recall:.6f}\t{eval_res.precision:.6f}\t{eval_res.f1:.6f}\n",
            encoding="utf-8",
        )
        os.replace(tmp_tsv, summary_tsv)
    finally:
        tmp_tsv.unlink(missing_ok=True)


def _resolve_effective_wgs_eval_contigs(
    ev_unit: EvaluationUnitSpec,
    arm_id: str,
    arm_vcf: Path,
) -> tuple[str, ...]:
    """
    Resolve effective WGS evaluation contigs for `(ev_unit, arm_id)`:
    - Strictly returns the 3-contig stratum (`chr1,chr21,chr22` / `1,21,22`) for 3-contig
      `Arm_B1_gateG`, `--noise-model=0.005`-only `Arm_B2_cal`, and `SubArm_*`/`UC-*` arms so a
      3-contig callset is NEVER scored against full-genome truth.
    - Returns `()` (full-genome `eval_bed_path`) whenever the on-disk merged `arm_vcf` or its
      `stats.json` proves >3 / full-genome contigs (preserving already-completed 24-contig VCFs).
    """
    planned = tuple(ev_unit.arm_shard_contigs.get(arm_id, ()))
    stratum3_ctgs = (
        HS37D5_STRATUM_3_CONTIGS if is_grch37_ref(ev_unit.ref_fasta_id) else GRCH38_STRATUM_3_CONTIGS
    )
    if _vcf_index_has_non_stratum3_contigs(arm_vcf, stratum3_ctgs):
        return ()

    stats_p = ev_unit.arm_stats_jsons.get(arm_id)
    if stats_p is not None and stats_p.is_file() and stats_p.stat().st_size > 2:
        try:
            st_obj = json.loads(stats_p.read_text(encoding="utf-8"))
            if isinstance(st_obj, Mapping):
                raw_ctgs = st_obj.get("contigs")
                if isinstance(raw_ctgs, list) and raw_ctgs:
                    clean_ctgs = tuple(str(c).strip() for c in raw_ctgs if str(c).strip())
                    if clean_ctgs:
                        return () if len(clean_ctgs) >= 22 else clean_ctgs
                if "shard_count" in st_obj:
                    sc = int(st_obj.get("shard_count") or 0)
                    if sc >= 22:
                        return ()
                    if sc == 3 and not planned:
                        return stratum3_ctgs
        except (OSError, ValueError, TypeError):
            pass

    if len(planned) >= 22:
        return ()
    return planned


def _evaluate_and_extract_unit(
    ev_unit: EvaluationUnitSpec,
    *,
    results_dir: Path,
    study_root: Path,
    env: Mapping[str, str],
    eval_runner: Callable[..., subprocess.CompletedProcess[str]],
    eval_threads: int | None = None,
    mem_total_bytes_fn: Callable[[], int | None] | None = None,
) -> dict[str, Any]:
    """
    Run serialized `rtg vcfeval` + `aardvark v1.3.0` (`compare` + optional `phase-compare`),
    then invoke `evaluate_unit_arms` and `extract_unit_forensics_and_minibam` into
    `results_dir/<claim_id>/`.
    """
    eff_eval_threads = (
        max(1, int(eval_threads))
        if eval_threads is not None
        else min(16, max(2, os.cpu_count() or 2))
    )
    claim_out_dir = validate_media_backups_path(results_dir / ev_unit.claim_id, label="claim_results_dir")
    claim_out_dir.mkdir(parents=True, exist_ok=True)
    eval_bed_path = _ensure_autosome_eval_bed(
        ev_unit.eval_bed, ev_unit.ref_fasta_path, ev_unit.ref_fasta_id, study_root
    )

    prep_dir = claim_out_dir / ".eval_prep" / f"{ev_unit.dataset_id}.{ev_unit.item_id}"
    truth_vcf_gz: Path | None = None
    if ev_unit.truth_vcf is not None and ev_unit.truth_vcf.is_file():
        truth_vcf_gz = _prepare_truth_vcf_for_eval(ev_unit.truth_vcf, prep_dir, env=env, runner=eval_runner)

    rtg_bin = shutil.which("rtg", path=env.get("PATH")) or "rtg"
    aardvark_bin = shutil.which("aardvark", path=env.get("PATH")) or "aardvark"
    can_run_rtg = (shutil.which("rtg", path=env.get("PATH")) is not None) or (eval_runner is not subprocess.run)
    can_run_aardvark = (shutil.which("aardvark", path=env.get("PATH")) is not None) or (eval_runner is not subprocess.run)

    evaluated_arms = 0
    forensics_files: list[str] = []
    summary_tsvs: list[str] = []

    for arm_id, arm_vcf in sorted(ev_unit.arm_vcfs.items()):
        if not arm_vcf.is_file():
            continue
        if not arm_vcf.name.endswith((".vcf", ".vcf.gz", ".bgz")):
            continue

        stem = f"{ev_unit.dataset_id}.{ev_unit.item_id}.{arm_id}"
        summary_tsv = claim_out_dir / f"{stem}.summary.tsv"
        phase_tsv = claim_out_dir / f"{stem}.phase_summary.tsv"
        unfiltered_pq = claim_out_dir / f"{stem}.unfiltered.parquet"
        quadrants_json = claim_out_dir / f"{stem}.quadrants.json"
        rtg_dir = claim_out_dir / "rtg" / stem
        av_dir = claim_out_dir / "aardvark" / stem
        av_phase_dir = claim_out_dir / "aardvark_phase" / stem

        arm_vcf_mtime = arm_vcf.stat().st_mtime
        skip_aardvark_mem, av_skip_reason = should_skip_aardvark_low_ram(
            arm_vcf,
            env=env,
            mem_total_bytes_fn=mem_total_bytes_fn,
        )
        phase_needed = bool(
            ev_unit.enable_phase_compare
            and can_run_aardvark
            and truth_vcf_gz is not None
            and not skip_aardvark_mem
        )
        if (
            eval_runner is subprocess.run
            and summary_tsv.is_file()
            and summary_tsv.stat().st_size > 0
            and summary_tsv.stat().st_mtime >= arm_vcf_mtime
            and unfiltered_pq.is_file()
            and unfiltered_pq.stat().st_size > 0
            and unfiltered_pq.stat().st_mtime >= arm_vcf_mtime
            and quadrants_json.is_file()
            and quadrants_json.stat().st_size > 0
            and quadrants_json.stat().st_mtime >= arm_vcf_mtime
            and (not phase_needed or (phase_tsv.is_file() and phase_tsv.stat().st_size > 0))
        ):
            print(f"[eval] RESUME-SKIP complete arm={arm_id} item={ev_unit.item_id}", flush=True)
            summary_tsvs.append(str(summary_tsv))
            evaluated_arms += 1
            continue

        if skip_aardvark_mem:
            print(
                f"[eval] SKIP-AARDVARK-MEM-GUARD arm={arm_id} item={ev_unit.item_id} "
                f"vcf={arm_vcf} {av_skip_reason}",
                flush=True,
            )

        arm_eval_bed_path = eval_bed_path
        if (
            arm_id == "SubArm_methylation"
            and not is_grch37_ref(ev_unit.ref_fasta_id)
            and C15_C16_METHYLATION_DMR_BED.is_file()
        ):
            arm_eval_bed_path = _intersect_bed_files(
                eval_bed_path,
                C15_C16_METHYLATION_DMR_BED,
                prep_dir / f"{stem}.dmr_eval.bed",
            )
        elif ev_unit.is_wgs:
            sh_ctgs = _resolve_effective_wgs_eval_contigs(ev_unit, arm_id, arm_vcf)
            if 0 < len(sh_ctgs) < 22:
                arm_eval_bed_path = _filter_bed_to_contigs(
                    eval_bed_path,
                    sh_ctgs,
                    prep_dir / f"{stem}.stratum_eval.bed",
                )

        rtg_used: Path | None = None
        av_tsv_used: Path | None = None

        if truth_vcf_gz is not None and ev_unit.ref_fasta_path.is_file():
            query_for_eval = arm_vcf
            try:
                query_for_eval = prepare_somatic_aardvark(
                    arm_vcf,
                    ev_unit.ref_fasta_path,
                    prep_dir / f"{stem}.prep.vcf.gz",
                    paired_somatic=ev_unit.paired_somatic,
                    for_phase_compare=False,
                    env=env,
                )
            except Exception:
                query_for_eval = _ensure_bgzf_tabix_vcf(arm_vcf, prep_dir, env=env, runner=eval_runner)

            # 1. Serialized rtg vcfeval
            if can_run_rtg:
                sdf_path = ev_unit.rtg_sdf_dir
                if not sdf_path.exists() and shutil.which("rtg", path=env.get("PATH")):
                    sdf_path = study_root / "tmp" / "rtg_sdf" / f"{ev_unit.ref_fasta_path.name}.sdf"
                    if not sdf_path.exists():
                        sdf_path.parent.mkdir(parents=True, exist_ok=True)
                        eval_runner(
                            [rtg_bin, "format", "-o", str(sdf_path), str(ev_unit.ref_fasta_path)],
                            env=dict(env),
                            capture_output=True,
                            text=True,
                            check=False,
                        )
                if sdf_path.exists():
                    if rtg_dir.exists():
                        shutil.rmtree(rtg_dir, ignore_errors=True)
                    rtg_dir.parent.mkdir(parents=True, exist_ok=True)
                    rtg_cmd = [
                        rtg_bin,
                        "vcfeval",
                        "-b",
                        str(truth_vcf_gz),
                        "-c",
                        str(query_for_eval),
                        "-t",
                        str(sdf_path),
                        "-e",
                        str(arm_eval_bed_path),
                        "-o",
                        str(rtg_dir),
                        "--threads",
                        str(eff_eval_threads),
                    ]
                    if ev_unit.paired_somatic:
                        rtg_cmd.append("--squash-ploidy")
                    rtg_proc = eval_runner(rtg_cmd, env=dict(env), capture_output=True, text=True, check=False)
                    if int(rtg_proc.returncode) == 0 and (rtg_dir / "summary.txt").is_file():
                        rtg_used = rtg_dir

            # 2. Serialized aardvark v1.3.0 compare (guarded on low-RAM <=36 GiB hosts for >4 GiB VCFs)
            if can_run_aardvark and not skip_aardvark_mem:
                if av_dir.exists():
                    shutil.rmtree(av_dir, ignore_errors=True)
                av_dir.parent.mkdir(parents=True, exist_ok=True)
                av_cmd = [
                    aardvark_bin,
                    "compare",
                    "--reference",
                    str(ev_unit.ref_fasta_path),
                    "--truth-vcf",
                    str(truth_vcf_gz),
                    "--query-vcf",
                    str(query_for_eval),
                    "--regions",
                    str(arm_eval_bed_path),
                    "--output-dir",
                    str(av_dir),
                    "--threads",
                    str(eff_eval_threads),
                    "--compare-label",
                    f"{ev_unit.dataset_id}.{arm_id}",
                ]
                av_proc = eval_runner(av_cmd, env=dict(env), capture_output=True, text=True, check=False)
                if int(av_proc.returncode) == 0 and (av_dir / "summary.tsv").is_file():
                    av_tsv_used = av_dir / "summary.tsv"

            # 3. Serialized aardvark v1.3.0 phase-compare (when phased long-read / phasing cohort)
            if ev_unit.enable_phase_compare and can_run_aardvark and not skip_aardvark_mem:
                phase_query = query_for_eval
                try:
                    phase_query = prepare_somatic_aardvark(
                        arm_vcf,
                        ev_unit.ref_fasta_path,
                        prep_dir / f"{stem}.phase_prep.vcf.gz",
                        paired_somatic=ev_unit.paired_somatic,
                        for_phase_compare=True,
                        env=env,
                    )
                except Exception:
                    pass
                if av_phase_dir.exists():
                    shutil.rmtree(av_phase_dir, ignore_errors=True)
                av_phase_dir.parent.mkdir(parents=True, exist_ok=True)
                phase_cmd = [
                    aardvark_bin,
                    "phase-compare",
                    "--truth-vcf",
                    str(truth_vcf_gz),
                    "--query-vcf",
                    str(phase_query),
                    "--regions",
                    str(arm_eval_bed_path),
                    "--max-window-length",
                    "2500000" if ev_unit.is_wgs else "300",
                    "--output-dir",
                    str(av_phase_dir),
                ]
                ph_proc = eval_runner(phase_cmd, env=dict(env), capture_output=True, text=True, check=False)
                if int(ph_proc.returncode) == 0 and (av_phase_dir / "phase_summary.tsv").is_file():
                    tmp_phase = phase_tsv.with_name(
                        f".{phase_tsv.name}.tmp.{os.getpid()}.{secrets.token_hex(4)}"
                    )
                    try:
                        shutil.copy2(av_phase_dir / "phase_summary.tsv", tmp_phase)
                        os.replace(tmp_phase, phase_tsv)
                    finally:
                        tmp_phase.unlink(missing_ok=True)

        # 4. Invoke evaluate_unit_arms BEFORE finalizing summary_tsv so interrupted runs
        #    never leave a complete-looking summary_tsv without unfiltered.parquet + quadrants.json.
        arm_inv_stub = ArmInvocation(
            arm_id=arm_id,
            dataset_id=ev_unit.dataset_id,
            item_id=ev_unit.item_id,
            argv=[],
            out_path=arm_vcf,
            stats_json_path=ev_unit.arm_stats_jsons.get(arm_id, claim_out_dir / f"{stem}.stats.json"),
            expected_unsupported=False,
            mode=ev_unit.arm_modes.get(arm_id, "somatic" if ev_unit.paired_somatic else "simple"),
            ref_fasta_id=ev_unit.ref_fasta_id,
            notes=ev_unit.arm_notes.get(arm_id, ""),
        )
        eval_res = evaluate_unit_arms(
            ev_unit.cohort,
            arm_inv_stub,
            eval_bed=arm_eval_bed_path,
            out_dir=claim_out_dir,
            truth_vcf=truth_vcf_gz,
            ref_fa=ev_unit.ref_fasta_path if ev_unit.ref_fasta_path.is_file() else None,
            rtg_out_dir=rtg_used,
            aardvark_summary_tsv=av_tsv_used,
            is_wt_blank=ev_unit.is_wt_blank,
            aardvark_skipped_reason=av_skip_reason if skip_aardvark_mem else None,
            mem_total_bytes_fn=mem_total_bytes_fn,
            env=env,
        )
        if av_tsv_used is not None and av_tsv_used.is_file():
            tmp_sum = summary_tsv.with_name(
                f".{summary_tsv.name}.tmp.{os.getpid()}.{secrets.token_hex(4)}"
            )
            try:
                shutil.copy2(av_tsv_used, tmp_sum)
                os.replace(tmp_sum, summary_tsv)
            finally:
                tmp_sum.unlink(missing_ok=True)
        else:
            _write_fallback_summary_tsv(summary_tsv, eval_res)
        summary_tsvs.append(str(summary_tsv))
        evaluated_arms += 1

    # 5. Invoke extract_unit_forensics_and_minibam (emitting *.forensics.parquet + *.forensics.minibam.bam)
    if ev_unit.alignment_path.is_file() and ev_unit.ref_fasta_path.is_file():
        arm_a_vcf = ev_unit.arm_vcfs.get("Arm_A")
        if arm_a_vcf is not None and not arm_a_vcf.is_file():
            arm_a_vcf = None
        primary_forensics_arms = [
            a for a in ("Arm_B1", "Arm_B1_gateG", "Arm_B2", "Arm_B2_cal")
            if a in ev_unit.arm_vcfs and ev_unit.arm_vcfs[a].is_file()
            and ev_unit.arm_vcfs[a].name.endswith((".vcf", ".vcf.gz", ".bgz"))
        ]
        if not primary_forensics_arms:
            primary_forensics_arms = [
                a for a, p in sorted(ev_unit.arm_vcfs.items())
                if p.is_file() and p.name.endswith((".vcf", ".vcf.gz", ".bgz"))
            ][:1]
        for f_arm_id in primary_forensics_arms:
            f_stem = f"{ev_unit.dataset_id}.{ev_unit.item_id}.{f_arm_id}"
            pq_p = claim_out_dir / f"{f_stem}.forensics.parquet"
            mb_p = claim_out_dir / f"{f_stem}.forensics.minibam.bam"
            bai_p = Path(f"{mb_p}.bai")
            arm_b_p = ev_unit.arm_vcfs[f_arm_id]
            if (
                eval_runner is subprocess.run
                and pq_p.is_file()
                and pq_p.stat().st_size > 0
                and mb_p.is_file()
                and bai_p.is_file()
                and pq_p.stat().st_mtime >= arm_b_p.stat().st_mtime
            ):
                print(
                    f"[forensics] RESUME-SKIP complete arm={f_arm_id} item={ev_unit.item_id}",
                    flush=True,
                )
                forensics_files.append(str(pq_p))
                continue
            f_eval_bed_path = eval_bed_path
            if ev_unit.is_wgs:
                f_sh_ctgs = _resolve_effective_wgs_eval_contigs(ev_unit, f_arm_id, arm_b_p)
                if 0 < len(f_sh_ctgs) < 22:
                    f_eval_bed_path = _filter_bed_to_contigs(
                        eval_bed_path,
                        f_sh_ctgs,
                        prep_dir / f"{f_stem}.stratum_eval.bed",
                    )
            f_res = extract_unit_forensics_and_minibam(
                ev_unit.alignment_path,
                ev_unit.ref_fasta_path,
                eval_bed=f_eval_bed_path,
                out_dir=claim_out_dir,
                dataset_id=ev_unit.dataset_id,
                item_id=ev_unit.item_id,
                arm_id=f_arm_id,
                arm_a_vcf=arm_a_vcf,
                arm_b_vcf=ev_unit.arm_vcfs[f_arm_id],
                truth_vcf=truth_vcf_gz,
                paired_somatic=ev_unit.paired_somatic,
                is_wt_blank=ev_unit.is_wt_blank,
                single_primer=ev_unit.single_primer,
                force_wgs=ev_unit.is_wgs,
            )
            forensics_files.append(str(f_res.parquet_path))

    return {
        "dataset_id": ev_unit.dataset_id,
        "item_id": ev_unit.item_id,
        "evaluated_arms": evaluated_arms,
        "summary_tsvs": summary_tsvs,
        "forensics_parquets": forensics_files,
    }


def _harmonize_invocation_bed_argv(
    inv: ArmInvocation,
    *,
    study_root: Path,
) -> list[str]:
    """
    Post-materialization safety pass right before executing a VarDictRust invocation:
    when `inv.argv` targets a trailing BED file and `-G <fasta>` / `-b <bam_spec>` are
    now staged on disk, harmonize the BED against both `<fasta>.fai` and every staged
    BAM/CRAM `@SQ` header (O(1) cached no-op when already compatible).
    """
    argv = list(inv.argv)
    if (
        inv.mode in ("soc_local", "soc_published")
        or len(argv) < 4
        or argv[-1].startswith("-")
        or not argv[-1].lower().endswith((".bed", ".bed.gz"))
    ):
        return argv
    if any(t in ("-R", "--region") or t.startswith("--region=") for t in argv):
        return argv
    bed_p = Path(argv[-1])
    if not bed_p.is_file():
        return argv

    fa_val: str | None = None
    bam_val: str | None = None
    for idx, tok in enumerate(argv[:-1]):
        if tok in ("-G", "--reference") and idx + 1 < len(argv) - 1:
            fa_val = argv[idx + 1]
        elif tok in ("-b", "--bam") and idx + 1 < len(argv) - 1:
            bam_val = argv[idx + 1]
    if not fa_val and not bam_val:
        return argv

    harmonized = harmonize_bed_for_reference(
        bed_p,
        fasta_path=fa_val,
        study_root=study_root,
        alignment_paths=_extract_bam_spec_paths(bam_val or ""),
    )
    if harmonized != bed_p:
        argv[-1] = str(harmonized)
    return argv


_PLANE1_MAX_PARALLEL_SHARDS_ENV_VAR: str = "VARDICTRUST_PLANE1_MAX_PARALLEL_SHARDS"


def _read_proc_memtotal_gib(meminfo_path: Path = Path("/proc/meminfo")) -> float:
    """Read host `MemTotal` in GiB from `/proc/meminfo` (fallback `0.0` when unavailable)."""
    try:
        with open(meminfo_path, "r", encoding="utf-8") as fh:
            for line in fh:
                if line.startswith("MemTotal:"):
                    parts = line.split()
                    if len(parts) >= 2:
                        mem_kib = float(parts[1])
                        if math.isfinite(mem_kib) and mem_kib > 0.0:
                            return mem_kib / (1024.0 * 1024.0)
                    break
    except (OSError, ValueError):
        pass
    return 0.0


def _resolve_plane1_parallel_budget(
    *,
    cpu_count: int | None = None,
    total_ram_gib: float | None = None,
    env: Mapping[str, str] | None = None,
) -> tuple[int, int]:
    """
    Resolve hardware-bounded concurrent Plane-1 shard/arm budget `(max_parallel_shards, per_shard_threads)`:
    - Env override `VARDICTRUST_PLANE1_MAX_PARALLEL_SHARDS` (`int >= 1`, clamped `<= max(1, cpu_count)`).
    - Default when unset: read `MemTotal` from `/proc/meminfo` when `total_ram_gib is None`
      (fallback `0.0 -> 1`); `ram_cap = max(1, int((total_ram_gib - 16.0) // 20.0))`;
      `cpu_cap = max(1, cpu_count // 6)`; `max_parallel = min(5, ram_cap, cpu_cap)`.
    - `per_shard_threads = max(1, cpu_count // max_parallel)` if `max_parallel > 1` else `0`.
    """
    eff_cpu = max(1, int(cpu_count if cpu_count is not None else (os.cpu_count() or 1)))
    eff_env = os.environ if env is None else env
    raw_override = str(eff_env.get(_PLANE1_MAX_PARALLEL_SHARDS_ENV_VAR) or "").strip()

    max_parallel: int | None = None
    if raw_override:
        try:
            parsed = int(raw_override)
            max_parallel = max(1, min(eff_cpu, parsed))
        except ValueError:
            max_parallel = None

    if max_parallel is None:
        raw_ram = _read_proc_memtotal_gib() if total_ram_gib is None else float(total_ram_gib)
        eff_ram = raw_ram if (math.isfinite(raw_ram) and raw_ram > 0.0) else 0.0
        ram_cap = max(1, int((eff_ram - 16.0) // 20.0))
        cpu_cap = max(1, eff_cpu // 6)
        max_parallel = min(5, ram_cap, cpu_cap)

    per_shard_threads = max(1, eff_cpu // max_parallel) if max_parallel > 1 else 0
    return max_parallel, per_shard_threads


def run_pod_compute_and_harvest_live(
    plan: ColocatedPodExecutionPlan,
    *,
    ledger: CheckpointLedger,
    dry_run: bool = False,
    arm_runner: Callable[[ArmInvocation], int] | None = None,
    eval_subprocess_runner: Callable[..., subprocess.CompletedProcess[str]] | None = None,
    harvest_cases: Sequence[HarvestCase] | None = None,
    compute_only: bool = False,
    harvest_only: bool = False,
    lock_held: bool = False,
    spend_ledger: OciSpendLedger | None = None,
    vm_hourly_usd: float = 0.611,
    unseen_soc_mode: Literal["auto-canary", "full_autosome_oci", "stratum_320mb_oci"] | None = None,
    unseen_soc_canary_cutoff_usd: float | None = None,
    plane1_max_parallel_shards: int | None = None,
) -> dict[str, Any]:
    """
    Concrete non-stub single-pod worker shared with `reproduce_study.sh`:
    - Materializes missing pod alignments via `materialize_pod` (unless already staged).
    - Seeds baseline `Arm_A`/`Arm_SoC` summaries when `plan.baseline_results_dir` is set.
    - Executes `Plane 1` arm invocations (expanding per-contig WGS shards and merging via
      `bcftools concat -a -D` + summed `stats.json`) + 2-phase unseen SoC invocations
      (`auto-canary` -> `evaluate_unseen_soc_chr22_canary` -> `full_autosome_oci`/`stratum_320mb_oci`,
      finalizing ClairS per-item `--output_dir` VCFs).
    - Runs serialized `rtg vcfeval` + `aardvark v1.3.0` (`compare` + `phase-compare`) subprocesses
      into `results_dir/<claim_id>/`, then invokes `evaluate_unit_arms` and
      `extract_unit_forensics_and_minibam` emitting `*.summary.tsv` and `*.forensics.parquet`
      strictly BEFORE `record_pod_completed`.
    - Harvests G1-G4 goldens strictly into `$CACHE_DIR/goldens/<pod_id>` via
      `harvest_pod_goldens_and_fixtures`, failing G2 if `seed_reads == 0`, and recording
      `HARVESTED` on 100% gate pass.
    - NEVER executes cross-pod `plane2a_claim_shards` per pod.
    """
    if compute_only and harvest_only:
        raise ValueError("compute_only and harvest_only cannot both be True")
    if plane1_max_parallel_shards is not None and (
        isinstance(plane1_max_parallel_shards, bool) or int(plane1_max_parallel_shards) < 1
    ):
        raise ValueError(
            f"plane1_max_parallel_shards must be an int >= 1, got {plane1_max_parallel_shards!r}"
        )

    eff_soc_mode = unseen_soc_mode if unseen_soc_mode is not None else plan.unseen_soc_mode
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
            "evaluation_unit_count": len(plan.evaluation_units),
            "gate_g_bin": str(plan.gate_g_bin) if plan.gate_g_bin else None,
            "available_presets": list(plan.available_presets) if plan.available_presets is not None else None,
            "unseen_soc_enabled": plan.unseen_soc_enabled,
            "unseen_soc_mode": eff_soc_mode,
            "unseen_soc_invocation_count": len(plan.unseen_soc_invocations),
            "plane2a_executed": False,
            "completed_recorded": False,
            "harvested_recorded": False,
        }

    if plane1_max_parallel_shards is not None:
        eff_cpu = max(1, int(os.cpu_count() or 1))
        max_parallel = int(plane1_max_parallel_shards)
        per_shard_threads = max(1, eff_cpu // max_parallel) if max_parallel > 1 else 0
    elif arm_runner is not None:
        max_parallel, per_shard_threads = 1, 0
    else:
        max_parallel, per_shard_threads = _resolve_plane1_parallel_budget()

    study_root, prestage_dir = resolve_cache_paths(plan.cache_dir)
    for d in (plan.run_root, plan.calls_dir, plan.stats_dir, plan.results_dir, plan.soc_dir, plan.goldens_out_dir):
        validate_media_backups_path(d, label="worker_output_dir").mkdir(parents=True, exist_ok=True)

    def _safe_is_dir(path: Path) -> bool:
        try:
            return path.is_dir()
        except OSError:
            return False

    tool_env = _build_tool_env({"STUDY_CACHE_DIR": str(study_root), **os.environ})
    extra_bins = [
        str(p)
        for p in (
            study_root / "venv" / "bin",
            study_root / "conda-cli" / "bin",
            study_root / "conda-clair3" / "bin",
            Path(DEFAULT_CACHE_DIR) / "conda-cli" / "bin",
            Path(DEFAULT_CACHE_DIR) / "conda-clair3" / "bin",
            Path("/home/palak/miniconda3/envs/g4-tools/bin"),
        )
        if _safe_is_dir(p)
    ]
    existing_path = [p for p in tool_env.get("PATH", "").split(os.pathsep) if p and p not in extra_bins]
    tool_env["PATH"] = os.pathsep.join(extra_bins + existing_path)
    eval_runner = eval_subprocess_runner or subprocess.run

    arm_telemetry_lock = threading.Lock()
    bed_harmonize_lock = threading.Lock()
    last_arm_stderr: dict[tuple[str, str, str | None], str] = {}
    arm_wall_sec: dict[tuple[str, str, str | None], float] = {}

    def _get_arm_stderr(key: tuple[str, str, str | None]) -> str:
        with arm_telemetry_lock:
            return last_arm_stderr.get(key, "")

    def _get_arm_wall_sec(key: tuple[str, str, str | None], default: float = 0.0) -> float:
        with arm_telemetry_lock:
            return arm_wall_sec.get(key, default)

    def _try_resume_skip_default_arm(inv: ArmInvocation) -> int | None:
        if _is_arm_invocation_complete(inv):
            print(
                f"[arm_runner] RESUME-SKIP complete arm={inv.arm_id} item={inv.item_id} shard={inv.contig}",
                flush=True,
            )
            return 0
        if _is_arm_invocation_oom_killed(inv):
            print(
                f"[arm_runner] RESUME-SKIP previously OOM_KILLED arm={inv.arm_id} item={inv.item_id} "
                f"shard={inv.contig}",
                flush=True,
            )
            return _SHARD_OOM_EXIT_CODE
        shard_timeout = _resolve_shard_timeout_sec(inv)
        was_timed_out, recorded_timeout = _read_recorded_shard_timeout_sec(inv)
        if was_timed_out and _is_arm_invocation_timed_out(inv, effective_timeout_sec=shard_timeout):
            print(
                f"[arm_runner] RESUME-SKIP previously TIMED_OUT arm={inv.arm_id} item={inv.item_id} "
                f"shard={inv.contig} timeout_sec={recorded_timeout} effective_timeout_sec={shard_timeout}",
                flush=True,
            )
            return _SHARD_TIMEOUT_EXIT_CODE
        return None

    def _default_arm_runner(inv: ArmInvocation) -> int:
        skip_rc = _try_resume_skip_default_arm(inv)
        if skip_rc is not None:
            return skip_rc
        shard_timeout = _resolve_shard_timeout_sec(inv)
        was_timed_out, recorded_timeout = _read_recorded_shard_timeout_sec(inv)
        if was_timed_out:
            print(
                f"[arm_runner] RETRY previously TIMED_OUT arm={inv.arm_id} item={inv.item_id} "
                f"shard={inv.contig} recorded_timeout_sec={recorded_timeout} effective_timeout_sec={shard_timeout}",
                flush=True,
            )
            for cand_stale in (
                inv.out_path,
                Path(f"{inv.out_path}.tmp"),
                Path(f"{inv.out_path}.tbi"),
                Path(f"{inv.out_path}.csi"),
            ):
                try:
                    cand_stale.unlink(missing_ok=True)
                except OSError:
                    pass
        inv.out_path.parent.mkdir(parents=True, exist_ok=True)
        inv.stats_json_path.parent.mkdir(parents=True, exist_ok=True)
        if inv.arm_id == "Arm_SoC_clairs" and "--output_dir" in inv.argv:
            cs_wd = Path(inv.argv[inv.argv.index("--output_dir") + 1])
            _cleanup_clairs_work_dir(cs_wd, plan.soc_dir)
        with bed_harmonize_lock:
            eff_argv = _harmonize_invocation_bed_argv(inv, study_root=study_root)
        has_explicit_threads = any(
            tok in ("-th", "--threads") or str(tok).startswith("--threads=")
            for tok in eff_argv
        )
        if (
            per_shard_threads > 0
            and inv.mode not in ("soc_unseen_oci", "soc_local", "soc_published")
            and not has_explicit_threads
        ):
            run_env: Mapping[str, str] = {
                **tool_env,
                "RAYON_NUM_THREADS": str(per_shard_threads),
            }
        else:
            run_env = tool_env
        t_arm0 = time.monotonic()
        try:
            run_kwargs: dict[str, Any] = {
                "env": run_env,
                "capture_output": True,
                "text": True,
                "check": False,
            }
            if shard_timeout is not None:
                run_kwargs["timeout"] = shard_timeout
            proc = subprocess.run(eff_argv, **run_kwargs)
        except subprocess.TimeoutExpired:
            elapsed = round(max(0.0, time.monotonic() - t_arm0), 3)
            for cand_partial in (inv.out_path, Path(f"{inv.out_path}.tmp"), Path(f"{inv.out_path}.tbi")):
                try:
                    cand_partial.unlink(missing_ok=True)
                except OSError:
                    pass
            to_rec = {
                "arm_id": inv.arm_id,
                "dataset_id": inv.dataset_id,
                "item_id": inv.item_id,
                "contig": inv.contig,
                "timed_out": True,
                "timeout_sec": shard_timeout,
                "wall_seconds": elapsed,
                "exceptions_caught": 1,
            }
            tmp_st = inv.stats_json_path.with_name(
                f".{inv.stats_json_path.name}.tmp.{os.getpid()}.{secrets.token_hex(4)}"
            )
            try:
                tmp_st.write_text(json.dumps(to_rec, indent=2, sort_keys=True) + "\n", encoding="utf-8")
                os.replace(tmp_st, inv.stats_json_path)
            finally:
                tmp_st.unlink(missing_ok=True)
            msg = f"exceeded per-shard timeout ({shard_timeout}s)"
            with arm_telemetry_lock:
                arm_wall_sec[(inv.arm_id, inv.item_id, inv.contig)] = elapsed
                last_arm_stderr[(inv.arm_id, inv.item_id, inv.contig)] = msg
            print(
                f"[arm_runner] TIMEOUT arm={inv.arm_id} item={inv.item_id} shard={inv.contig} "
                f"timeout_sec={shard_timeout} wall_sec={elapsed}",
                file=sys.stderr,
                flush=True,
            )
            return _SHARD_TIMEOUT_EXIT_CODE
        elapsed = round(max(0.0, time.monotonic() - t_arm0), 3)
        rc = int(proc.returncode)
        if rc in _OOM_EXIT_CODES and not inv.expected_unsupported:
            _cleanup_oom_partial_outputs(inv)
            _write_oom_killed_stats_json(inv, exit_code=rc, wall_seconds=elapsed)
            msg = f"OOM-killed by OS (exit_code={rc})"
            with arm_telemetry_lock:
                arm_wall_sec[(inv.arm_id, inv.item_id, inv.contig)] = elapsed
                last_arm_stderr[(inv.arm_id, inv.item_id, inv.contig)] = msg
            print(
                f"[arm_runner] OOM_KILLED arm={inv.arm_id} item={inv.item_id} shard={inv.contig} "
                f"rc={rc} wall_sec={elapsed}",
                file=sys.stderr,
                flush=True,
            )
            return _SHARD_OOM_EXIT_CODE
        if rc != 0 and not inv.expected_unsupported:
            tail = (proc.stderr or proc.stdout or "").strip()[-1200:]
            with arm_telemetry_lock:
                arm_wall_sec[(inv.arm_id, inv.item_id, inv.contig)] = elapsed
                last_arm_stderr[(inv.arm_id, inv.item_id, inv.contig)] = tail
            print(
                f"[arm_runner] FAILED arm={inv.arm_id} item={inv.item_id} shard={inv.contig} "
                f"rc={rc} stderr={tail}",
                file=sys.stderr,
                flush=True,
            )
        else:
            with arm_telemetry_lock:
                arm_wall_sec[(inv.arm_id, inv.item_id, inv.contig)] = elapsed
        return rc

    exec_fn = arm_runner or _default_arm_runner
    executed_arms = 0
    executed_unseen_soc = 0
    unseen_soc_canary_receipt: dict[str, Any] | None = None
    eval_receipts: list[dict[str, Any]] = []
    timed_out_shards_all: list[dict[str, Any]] = []
    oom_killed_shards_all: list[dict[str, Any]] = []
    partial_materialization = False
    missing_item_ids_recorded: list[str] = []
    ready_cohorts_recorded: list[str] = []
    missing_cohorts_recorded: list[str] = []
    skipped_unit_ids_recorded: list[str] = []
    summary_path = _resolve_plane1_summary_path(plan)

    if (
        not harvest_only
        and not plan.force_rerun
        and plan.datasets_filter is None
        and arm_runner is None
        and eval_subprocess_runner is None
        and _is_pod_completed_in_ledger(ledger, plan.pod_id)
        and summary_path.is_file()
        and not _plan_has_retryable_timed_out_shards(plan)
        and not _plan_has_newly_materialized_items(plan, summary_path, prestage_dir)
    ):
        print(f"[compute-pod] RESUME-SKIP already COMPLETED pod={plan.pod_id}", flush=True)
        try:
            prev_summary = json.loads(summary_path.read_text(encoding="utf-8"))
            if isinstance(prev_summary, Mapping):
                eval_receipts = list(prev_summary.get("evaluation_receipts") or [])
                unseen_soc_canary_receipt = prev_summary.get("unseen_soc_canary")
                oom_killed_shards_all = list(prev_summary.get("oom_killed_shards") or [])
                partial_materialization = bool(prev_summary.get("partial_materialization", False))
                missing_item_ids_recorded = list(prev_summary.get("missing_item_ids") or [])
                ready_cohorts_recorded = list(prev_summary.get("ready_cohorts") or [])
                missing_cohorts_recorded = list(prev_summary.get("missing_cohorts") or [])
                skipped_unit_ids_recorded = list(prev_summary.get("skipped_unit_ids") or [])
        except (OSError, ValueError):
            pass
    elif not harvest_only:
        if plan.force_rerun:
            purged = _cleanup_dataset_scoped_outputs(plan)
            print(
                f"[compute-pod] FORCE-RERUN purged {purged} stale output(s) "
                f"pod={plan.pod_id} datasets={list(plan.datasets_filter) if plan.datasets_filter else 'ALL'}",
                flush=True,
            )
        expected_staged = [
            _resolve_dest_under_prestage(str(it["dest"]), prestage_dir)
            for it in plan.pod_items
            if it.get("dest")
        ]
        if expected_staged and not all(_is_staged_alignment_ready(p) for p in expected_staged):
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

        if arm_runner is None and plan.required_retained_item_ids and plan.manifest_path.is_file():
            try:
                _mf_items = {
                    str(it.get("id") or ""): it
                    for it in (json.loads(plan.manifest_path.read_text(encoding="utf-8")).get("items") or [])
                    if isinstance(it, Mapping) and it.get("id")
                }
            except (OSError, ValueError):
                _mf_items = {}
            missing_retained_ids: list[str] = []
            for _ret_id in plan.required_retained_item_ids:
                _ret_it = _mf_items.get(_ret_id)
                _dest_s = str((_ret_it or {}).get("dest") or "").strip() if isinstance(_ret_it, Mapping) else ""
                if not _dest_s:
                    continue
                _p_main = _resolve_dest_under_prestage(_dest_s, prestage_dir)
                _checks = [_p_main]
                if _dest_s.endswith(".cram"):
                    _checks.append(Path(f"{_p_main}.crai"))
                elif _dest_s.endswith(".bam"):
                    _checks.append(Path(f"{_p_main}.bai"))
                if any((not _cp.exists() or (_cp.is_file() and _cp.stat().st_size <= 0)) for _cp in _checks):
                    missing_retained_ids.append(_ret_id)
            if missing_retained_ids:
                try:
                    _rc_conf = resolve_rclone_config_path(study_root)
                except Exception:  # noqa: BLE001
                    _rc_conf = None
                restore_retained_items_multi_tier(
                    missing_retained_ids,
                    manifest_path=plan.manifest_path,
                    cache_dir=study_root,
                    rclone_config=_rc_conf if (_rc_conf and _rc_conf.is_file()) else None,
                    remote=plan.rclone_remote,
                    allow_direct_conveyor_fallback=True,
                    env=tool_env,
                )

        missing_pod_items = [
            str(it.get("id") or it.get("dest"))
            for it in plan.pod_items
            if it.get("dest")
            and not _is_staged_alignment_ready(_resolve_dest_under_prestage(str(it["dest"]), prestage_dir))
        ]
        unit_paths_by_key: dict[tuple[str, str], tuple[Path, ...]] = {
            (ev.dataset_id, ev.item_id): (ev.alignment_path,)
            + ((ev.normal_alignment_path,) if ev.normal_alignment_path is not None else ())
            for ev in plan.evaluation_units
        }
        active_eval_units: list[EvaluationUnitSpec] = list(plan.evaluation_units)
        skipped_unit_keys: set[tuple[str, str]] = set()

        if missing_pod_items:
            partial_materialization = True
            missing_item_ids_recorded = list(missing_pod_items)
            ready_eval_units: list[EvaluationUnitSpec] = []
            skipped_eval_units: list[EvaluationUnitSpec] = []
            for ev in plan.evaluation_units:
                req_paths = unit_paths_by_key.get((ev.dataset_id, ev.item_id), ())
                if req_paths and all(_is_staged_alignment_ready(p) for p in req_paths):
                    ready_eval_units.append(ev)
                else:
                    skipped_eval_units.append(ev)
                    skipped_unit_keys.add((ev.dataset_id, ev.item_id))

            if plan.manifest_path.is_file():
                try:
                    mf_for_ready = json.loads(plan.manifest_path.read_text(encoding="utf-8"))
                    readiness = assess_pod_cohort_readiness(plan.pod_id, prestage_dir, mf_for_ready)
                    ready_cohorts_recorded = list(readiness["ready_cohorts"])
                    missing_cohorts_recorded = list(readiness["missing_cohorts"])
                except (OSError, ValueError):
                    pass
            if not ready_cohorts_recorded:
                ready_cohorts_recorded = list(dict.fromkeys(ev.dataset_id for ev in ready_eval_units))
            if not missing_cohorts_recorded:
                missing_cohorts_recorded = list(dict.fromkeys(ev.dataset_id for ev in skipped_eval_units))
            skipped_unit_ids_recorded = [f"{ev.dataset_id}:{ev.item_id}" for ev in skipped_eval_units]

            has_any_ready_arm = any(
                (inv.dataset_id, inv.item_id) not in skipped_unit_keys
                and all(
                    _is_staged_alignment_ready(p)
                    for p in _extract_invocation_required_alignments(inv, unit_paths_by_key)
                )
                for inv in (*plan.arm_invocations, *plan.unseen_soc_invocations)
                if inv.argv and inv.mode != "soc_published"
            )
            if not ready_eval_units and not has_any_ready_arm:
                raise RuntimeError(
                    f"Pod {plan.pod_id} has 0 runnable cohorts ready on disk "
                    f"(missing_items={missing_item_ids_recorded}, missing_cohorts={missing_cohorts_recorded})"
                )

            active_eval_units = ready_eval_units
            warn_entry = {
                "key": f"pod:{plan.pod_id}:partial_materialization",
                "pod_id": plan.pod_id,
                "phase": "PARTIAL_MATERIALIZATION",
                "status": "PARTIAL",
                "ready_cohorts": ready_cohorts_recorded,
                "missing_cohorts": missing_cohorts_recorded,
                "missing_item_ids": missing_item_ids_recorded,
                "skipped_unit_ids": skipped_unit_ids_recorded,
            }
            _LOGGER.warning(
                "Pod %s running in partial-cohort mode (%d ready cohort(s): %s; "
                "skipping missing_cohorts=%s, missing_items=%s, skipped_units=%s)",
                plan.pod_id,
                len(ready_cohorts_recorded),
                ready_cohorts_recorded,
                missing_cohorts_recorded,
                missing_item_ids_recorded,
                skipped_unit_ids_recorded,
            )
            print(
                f"[compute-pod] WARNING PARTIAL_POD_COHORTS pod={plan.pod_id} "
                f"ready_cohorts={ready_cohorts_recorded} missing_cohorts={missing_cohorts_recorded} "
                f"missing_items={missing_item_ids_recorded}",
                file=sys.stderr,
                flush=True,
            )
            ledger.record(warn_entry)

        if plan.baseline_results_dir is not None and plan.baseline_results_dir.is_dir():
            seed_baseline_summaries(plan.baseline_results_dir, plan.results_dir)

        caps_path = plan.run_root / "engine_capabilities.json"
        if not caps_path.is_file() and plan.vardictrust_bin.is_file():
            caps = introspect_engine(REPO_ROOT, bin_path=plan.vardictrust_bin, allow_detached_bin=True)
            caps_path.write_text(caps.to_json() + "\n", encoding="utf-8")

        def _is_inv_ready_to_run(inv: ArmInvocation) -> bool:
            if not partial_materialization:
                return True
            if (inv.dataset_id, inv.item_id) in skipped_unit_keys:
                return False
            req_p = _extract_invocation_required_alignments(inv, unit_paths_by_key)
            return bool(req_p) and all(_is_staged_alignment_ready(p) for p in req_p)

        # 1. Execute Plane 1 arms (modern candidate arms before 22-autosome legacy Arm_A;
        #    per-contig shards bounded by timeout + merged via bcftools concat -a -D + summed stats.json;
        #    identical full-arm and shard-level VarDictRust invocations materialized directly from earlier arms)
        ordered_plane1_invs = [
            inv for inv in _order_plane1_arm_invocations(plan.arm_invocations) if _is_inv_ready_to_run(inv)
        ]
        completed_arms_by_unit: dict[tuple[str, str, str], ArmInvocation] = {}
        completed_shards_by_unit_contig: dict[tuple[str, str, str, str], ArmInvocation] = {}

        if max_parallel > 1:
            print(
                f"[compute-pod] PLANE1_PARALLEL_SHARDS pod={plan.pod_id} "
                f"max_parallel={max_parallel} per_shard_threads={per_shard_threads}",
                flush=True,
            )

        def _is_dedup_shard_settled(sh_dst: ArmInvocation, sh_src: ArmInvocation) -> bool:
            if (
                _is_arm_invocation_complete(sh_dst)
                and sh_src.out_path.is_file()
                and sh_dst.out_path.stat().st_mtime >= sh_src.out_path.stat().st_mtime
            ):
                return True
            if not sh_src.out_path.is_file():
                if _read_recorded_shard_timeout_sec(sh_src)[0] and _read_recorded_shard_timeout_sec(sh_dst)[0]:
                    return True
                if _is_arm_invocation_oom_killed(sh_src) and _is_arm_invocation_oom_killed(sh_dst):
                    return True
            return False

        def _resolve_shard_dedup_source(sh_cand: ArmInvocation) -> ArmInvocation | None:
            if sh_cand.contig is None or not _is_vardictrust_dedup_eligible(sh_cand):
                return None
            sh_parent_id = _extract_deduped_from_arm(sh_cand.notes)
            if sh_parent_id is not None:
                return completed_shards_by_unit_contig.get(
                    (sh_cand.dataset_id, sh_cand.item_id, sh_parent_id, sh_cand.contig)
                )
            return None

        def _finalize_settled_sharded_arm(
            inv: ArmInvocation,
            *,
            inv_timed_out_contigs: Sequence[str],
            inv_oom_killed_contigs: Sequence[str],
            all_shards_preexisting: bool,
        ) -> None:
            if inv.expected_unsupported:
                return
            if (
                inv_timed_out_contigs
                and not inv_oom_killed_contigs
                and len(inv_timed_out_contigs) >= len(inv.contig_shards)
            ):
                raise RuntimeError(
                    f"Pod {plan.pod_id} Plane 1 arm {inv.arm_id!r} ({inv.item_id}) timed out on ALL "
                    f"{len(inv.contig_shards)} shards ({list(inv_timed_out_contigs)})"
                )
            surviving_shard_vcfs = [sh.out_path for sh in inv.contig_shards if sh.out_path.is_file()]
            if inv_oom_killed_contigs and not surviving_shard_vcfs:
                _cleanup_oom_partial_outputs(inv)
                if all_shards_preexisting and _is_arm_invocation_oom_killed(inv):
                    print(
                        f"[arm_runner] RESUME-SKIP all-OOM arm={inv.arm_id} item={inv.item_id}",
                        flush=True,
                    )
                else:
                    print(
                        f"[arm_runner] ALL_SHARDS_OOM_SKIP_MERGE arm={inv.arm_id} item={inv.item_id} "
                        f"oom_killed_shards={list(inv_oom_killed_contigs)}",
                        file=sys.stderr,
                        flush=True,
                    )
                    _merge_wgs_shard_stats_json(
                        inv.contig_shards,
                        inv.stats_json_path,
                        timed_out_shards=inv_timed_out_contigs,
                        oom_killed_shards=inv_oom_killed_contigs,
                        all_shards_oom=True,
                    )
            else:
                newest_shard_mtime = max(
                    (p.stat().st_mtime for p in surviving_shard_vcfs),
                    default=0.0,
                )
                skip_merge = (
                    all_shards_preexisting
                    and _is_arm_invocation_complete(inv)
                    and inv.out_path.stat().st_mtime >= newest_shard_mtime
                )
                if skip_merge:
                    print(
                        f"[arm_runner] RESUME-SKIP merge arm={inv.arm_id} item={inv.item_id}",
                        flush=True,
                    )
                else:
                    if inv.out_path.name.endswith((".vcf.gz", ".bgz")):
                        _merge_wgs_shard_vcfs(
                            inv.contig_shards, inv.out_path, env=tool_env, runner=eval_runner
                        )
                    _merge_wgs_shard_stats_json(
                        inv.contig_shards,
                        inv.stats_json_path,
                        timed_out_shards=inv_timed_out_contigs,
                        oom_killed_shards=inv_oom_killed_contigs,
                    )
            completed_arms_by_unit[(inv.dataset_id, inv.item_id, inv.arm_id)] = inv

        if max_parallel <= 1:
            for inv in ordered_plane1_invs:
                dedup_parent_id = _extract_deduped_from_arm(inv.notes)
                if dedup_parent_id is not None:
                    if inv.contig is not None:
                        src_inv = completed_shards_by_unit_contig.get(
                            (inv.dataset_id, inv.item_id, dedup_parent_id, inv.contig)
                        )
                    else:
                        src_inv = completed_arms_by_unit.get((inv.dataset_id, inv.item_id, dedup_parent_id))
                    if src_inv is not None:
                        _materialize_deduped_arm_outputs(src_inv, inv)
                        completed_arms_by_unit[(inv.dataset_id, inv.item_id, inv.arm_id)] = inv
                        if inv.contig is not None:
                            completed_shards_by_unit_contig[
                                (inv.dataset_id, inv.item_id, inv.arm_id, inv.contig)
                            ] = inv
                        continue
                    if not inv.argv:
                        raise RuntimeError(
                            f"Pod {plan.pod_id} Plane 1 deduped arm {inv.arm_id!r} ({inv.item_id}, shard={inv.contig}) "
                            f"has empty argv without resolved dedup parent {dedup_parent_id!r}"
                        )

                if inv.arm_id == "Arm_B2_cal":
                    b2_peer = completed_arms_by_unit.get((inv.dataset_id, inv.item_id, "Arm_B2"))
                    if b2_peer is not None and b2_peer.argv and _can_dedup_arm_b2_cal_from_b2(b2_peer, inv):
                        _materialize_deduped_arm_outputs(b2_peer, inv)
                        completed_arms_by_unit[(inv.dataset_id, inv.item_id, inv.arm_id)] = inv
                        continue

                if not inv.argv or inv.mode == "soc_published":
                    continue
                if inv.contig_shards:
                    if arm_runner is None and _has_complete_premerged_without_full_shards_on_disk(inv):
                        print(
                            f"[arm_runner] RESUME-SKIP pre-merged complete arm={inv.arm_id} item={inv.item_id}",
                            flush=True,
                        )
                        completed_arms_by_unit[(inv.dataset_id, inv.item_id, inv.arm_id)] = inv
                        continue

                    all_shards_preexisting = (arm_runner is None) and all(
                        (
                            _is_dedup_shard_settled(sh, src_sh)
                            if (src_sh := _resolve_shard_dedup_source(sh)) is not None
                            else (
                                _is_arm_invocation_complete(sh)
                                or _is_arm_invocation_timed_out(sh)
                                or _is_arm_invocation_oom_killed(sh)
                            )
                        )
                        for sh in inv.contig_shards
                    )
                    inv_timed_out_contigs: list[str] = []
                    inv_oom_killed_contigs: list[str] = []
                    for sh in inv.contig_shards:
                        src_sh = _resolve_shard_dedup_source(sh)
                        if src_sh is not None and src_sh.arm_id != sh.arm_id:
                            _materialize_deduped_arm_outputs(src_sh, sh)
                            if sh.contig is not None:
                                completed_shards_by_unit_contig[
                                    (sh.dataset_id, sh.item_id, sh.arm_id, sh.contig)
                                ] = sh
                            if not src_sh.out_path.is_file():
                                ctg_lbl = str(sh.contig or sh.item_id)
                                if _read_recorded_shard_timeout_sec(src_sh)[0]:
                                    inv_timed_out_contigs.append(ctg_lbl)
                                    timed_out_shards_all.append(
                                        {
                                            "arm_id": sh.arm_id,
                                            "dataset_id": sh.dataset_id,
                                            "item_id": sh.item_id,
                                            "contig": ctg_lbl,
                                        }
                                    )
                                elif _is_arm_invocation_oom_killed(src_sh):
                                    inv_oom_killed_contigs.append(ctg_lbl)
                                    oom_killed_shards_all.append(
                                        {
                                            "arm_id": sh.arm_id,
                                            "dataset_id": sh.dataset_id,
                                            "item_id": sh.item_id,
                                            "contig": ctg_lbl,
                                            "exit_code": _SHARD_OOM_EXIT_CODE,
                                        }
                                    )
                            continue
                        if not sh.argv:
                            raise RuntimeError(
                                f"Pod {plan.pod_id} Plane 1 shard {sh.arm_id!r} ({sh.item_id}, shard={sh.contig}) "
                                f"has empty argv without resolved dedup source ({sh.notes!r})"
                            )

                        rc = int(exec_fn(sh))
                        executed_arms += 1
                        if sh.expected_unsupported:
                            continue
                        if rc == _SHARD_TIMEOUT_EXIT_CODE:
                            if sh.contig is not None and _is_vardictrust_dedup_eligible(sh):
                                completed_shards_by_unit_contig[
                                    (sh.dataset_id, sh.item_id, sh.arm_id, sh.contig)
                                ] = sh
                            ctg_lbl = str(sh.contig or sh.item_id)
                            inv_timed_out_contigs.append(ctg_lbl)
                            timed_out_shards_all.append(
                                {
                                    "arm_id": sh.arm_id,
                                    "dataset_id": sh.dataset_id,
                                    "item_id": sh.item_id,
                                    "contig": ctg_lbl,
                                }
                            )
                            continue
                        if rc in _OOM_EXIT_CODES:
                            ctg_lbl = str(sh.contig or sh.item_id)
                            inv_oom_killed_contigs.append(ctg_lbl)
                            oom_killed_shards_all.append(
                                {
                                    "arm_id": sh.arm_id,
                                    "dataset_id": sh.dataset_id,
                                    "item_id": sh.item_id,
                                    "contig": ctg_lbl,
                                    "exit_code": rc,
                                }
                            )
                            if not _is_arm_invocation_oom_killed(sh):
                                _cleanup_oom_partial_outputs(sh)
                                _write_oom_killed_stats_json(
                                    sh,
                                    exit_code=rc,
                                    wall_seconds=_get_arm_wall_sec((sh.arm_id, sh.item_id, sh.contig), 0.0),
                                )
                            if sh.contig is not None and _is_vardictrust_dedup_eligible(sh):
                                completed_shards_by_unit_contig[
                                    (sh.dataset_id, sh.item_id, sh.arm_id, sh.contig)
                                ] = sh
                            continue
                        if rc != 0:
                            err_tail = _get_arm_stderr((sh.arm_id, sh.item_id, sh.contig))
                            err_suffix = f": {err_tail}" if err_tail else ""
                            raise RuntimeError(
                                f"Pod {plan.pod_id} Plane 1 arm {sh.arm_id!r} ({sh.item_id}, shard={sh.contig}) "
                                f"failed with exit code {rc}{err_suffix}"
                            )
                        if sh.contig is not None and _is_vardictrust_dedup_eligible(sh):
                            completed_shards_by_unit_contig[
                                (sh.dataset_id, sh.item_id, sh.arm_id, sh.contig)
                            ] = sh
                    _finalize_settled_sharded_arm(
                        inv,
                        inv_timed_out_contigs=inv_timed_out_contigs,
                        inv_oom_killed_contigs=inv_oom_killed_contigs,
                        all_shards_preexisting=all_shards_preexisting,
                    )
                else:
                    rc = int(exec_fn(inv))
                    executed_arms += 1
                    if inv.expected_unsupported:
                        continue
                    if rc in _OOM_EXIT_CODES:
                        oom_killed_shards_all.append(
                            {
                                "arm_id": inv.arm_id,
                                "dataset_id": inv.dataset_id,
                                "item_id": inv.item_id,
                                "contig": inv.contig,
                                "exit_code": rc,
                            }
                        )
                        if not _is_arm_invocation_oom_killed(inv):
                            _cleanup_oom_partial_outputs(inv)
                            _write_oom_killed_stats_json(
                                inv,
                                exit_code=rc,
                                wall_seconds=_get_arm_wall_sec((inv.arm_id, inv.item_id, inv.contig), 0.0),
                            )
                        if _is_vardictrust_dedup_eligible(inv):
                            completed_arms_by_unit[(inv.dataset_id, inv.item_id, inv.arm_id)] = inv
                            if inv.contig is not None:
                                completed_shards_by_unit_contig[
                                    (inv.dataset_id, inv.item_id, inv.arm_id, inv.contig)
                                ] = inv
                        continue
                    if rc != 0:
                        err_tail = _get_arm_stderr((inv.arm_id, inv.item_id, inv.contig))
                        err_suffix = f": {err_tail}" if err_tail else ""
                        raise RuntimeError(
                            f"Pod {plan.pod_id} Plane 1 arm {inv.arm_id!r} ({inv.item_id}) "
                            f"failed with exit code {rc}{err_suffix}"
                        )
                    if _is_vardictrust_dedup_eligible(inv):
                        completed_arms_by_unit[(inv.dataset_id, inv.item_id, inv.arm_id)] = inv
                        if inv.contig is not None:
                            completed_shards_by_unit_contig[
                                (inv.dataset_id, inv.item_id, inv.arm_id, inv.contig)
                            ] = inv
        elif ordered_plane1_invs:
            n_invs = len(ordered_plane1_invs)
            arm_idx_by_unit: dict[tuple[str, str, str], int] = {}
            shard_loc_by_unit_contig: dict[tuple[str, str, str, str], tuple[int, int | None]] = {}
            arm_parent_indices: dict[int, tuple[int, ...]] = {}
            arm_contig_parent_loc: dict[int, tuple[int, int | None]] = {}
            shard_parent_locs: dict[tuple[int, int], tuple[int, int | None]] = {}

            for idx, inv in enumerate(ordered_plane1_invs):
                dedup_parent_id = _extract_deduped_from_arm(inv.notes)
                p_idxs: list[int] = []
                if dedup_parent_id is not None:
                    if inv.contig is not None:
                        ploc = shard_loc_by_unit_contig.get(
                            (inv.dataset_id, inv.item_id, dedup_parent_id, inv.contig)
                        )
                        if ploc is not None and ploc[0] != idx:
                            arm_contig_parent_loc[idx] = ploc
                        else:
                            p_idx = arm_idx_by_unit.get((inv.dataset_id, inv.item_id, dedup_parent_id))
                            if p_idx is not None and p_idx != idx:
                                p_idxs.append(p_idx)
                    else:
                        p_idx = arm_idx_by_unit.get((inv.dataset_id, inv.item_id, dedup_parent_id))
                        if p_idx is not None and p_idx != idx:
                            p_idxs.append(p_idx)
                if inv.arm_id == "Arm_B2_cal":
                    b2_idx = arm_idx_by_unit.get((inv.dataset_id, inv.item_id, "Arm_B2"))
                    if b2_idx is not None and b2_idx != idx and b2_idx not in p_idxs:
                        p_idxs.append(b2_idx)
                if p_idxs:
                    arm_parent_indices[idx] = tuple(p_idxs)

                for s_idx, sh in enumerate(inv.contig_shards):
                    if sh.contig is not None and _is_vardictrust_dedup_eligible(sh):
                        sh_parent_id = _extract_deduped_from_arm(sh.notes)
                        if sh_parent_id is not None:
                            ploc = shard_loc_by_unit_contig.get(
                                (sh.dataset_id, sh.item_id, sh_parent_id, sh.contig)
                            )
                            if ploc is not None and ploc[0] != idx:
                                shard_parent_locs[(idx, s_idx)] = ploc
                            else:
                                p_arm_idx = arm_idx_by_unit.get(
                                    (sh.dataset_id, sh.item_id, sh_parent_id)
                                )
                                if p_arm_idx is not None and p_arm_idx != idx:
                                    shard_parent_locs[(idx, s_idx)] = (p_arm_idx, None)

                arm_idx_by_unit[(inv.dataset_id, inv.item_id, inv.arm_id)] = idx
                if inv.contig_shards:
                    for s_idx, sh in enumerate(inv.contig_shards):
                        if sh.contig is not None:
                            shard_loc_by_unit_contig[
                                (sh.dataset_id, sh.item_id, sh.arm_id, sh.contig)
                            ] = (idx, s_idx)
                elif inv.contig is not None:
                    shard_loc_by_unit_contig[
                        (inv.dataset_id, inv.item_id, inv.arm_id, inv.contig)
                    ] = (idx, None)

            arm_state: list[str] = ["PENDING_ARM"] * n_invs
            shard_state: dict[tuple[int, int], str] = {
                (idx, s_idx): "PENDING_SHARD"
                for idx, inv in enumerate(ordered_plane1_invs)
                for s_idx in range(len(inv.contig_shards))
            }
            shard_preexisting: dict[tuple[int, int], bool] = {}
            shard_timeout_records: dict[tuple[int, int], dict[str, Any]] = {}
            shard_oom_records: dict[tuple[int, int], dict[str, Any]] = {}
            unsharded_oom_records: dict[int, dict[str, Any]] = {}

            def _arm_deps_settled(idx: int) -> bool:
                if any(arm_state[p_idx] != "SETTLED_ARM" for p_idx in arm_parent_indices.get(idx, ())):
                    return False
                if idx in arm_contig_parent_loc:
                    cp_idx, cp_sidx = arm_contig_parent_loc[idx]
                    if arm_state[cp_idx] != "SETTLED_ARM" and (
                        cp_sidx is None or shard_state[(cp_idx, cp_sidx)] != "SETTLED_SHARD"
                    ):
                        return False
                return True

            def _shard_deps_settled(idx: int, s_idx: int) -> bool:
                ploc = shard_parent_locs.get((idx, s_idx))
                if ploc is None:
                    return True
                p_idx, p_sidx = ploc
                if arm_state[p_idx] == "SETTLED_ARM":
                    return True
                return p_sidx is not None and shard_state[(p_idx, p_sidx)] == "SETTLED_SHARD"

            def _settle_unsharded_result(idx: int, rc: int) -> None:
                inv_u = ordered_plane1_invs[idx]
                if inv_u.expected_unsupported:
                    arm_state[idx] = "SETTLED_ARM"
                    return
                if rc in _OOM_EXIT_CODES:
                    unsharded_oom_records[idx] = {
                        "arm_id": inv_u.arm_id,
                        "dataset_id": inv_u.dataset_id,
                        "item_id": inv_u.item_id,
                        "contig": inv_u.contig,
                        "exit_code": rc,
                    }
                    if not _is_arm_invocation_oom_killed(inv_u):
                        _cleanup_oom_partial_outputs(inv_u)
                        _write_oom_killed_stats_json(
                            inv_u,
                            exit_code=rc,
                            wall_seconds=_get_arm_wall_sec((inv_u.arm_id, inv_u.item_id, inv_u.contig), 0.0),
                        )
                    if _is_vardictrust_dedup_eligible(inv_u):
                        completed_arms_by_unit[(inv_u.dataset_id, inv_u.item_id, inv_u.arm_id)] = inv_u
                        if inv_u.contig is not None:
                            completed_shards_by_unit_contig[
                                (inv_u.dataset_id, inv_u.item_id, inv_u.arm_id, inv_u.contig)
                            ] = inv_u
                    arm_state[idx] = "SETTLED_ARM"
                    return
                if rc != 0:
                    err_tail = _get_arm_stderr((inv_u.arm_id, inv_u.item_id, inv_u.contig))
                    err_suffix = f": {err_tail}" if err_tail else ""
                    raise RuntimeError(
                        f"Pod {plan.pod_id} Plane 1 arm {inv_u.arm_id!r} ({inv_u.item_id}) "
                        f"failed with exit code {rc}{err_suffix}"
                    )
                if _is_vardictrust_dedup_eligible(inv_u):
                    completed_arms_by_unit[(inv_u.dataset_id, inv_u.item_id, inv_u.arm_id)] = inv_u
                    if inv_u.contig is not None:
                        completed_shards_by_unit_contig[
                            (inv_u.dataset_id, inv_u.item_id, inv_u.arm_id, inv_u.contig)
                        ] = inv_u
                arm_state[idx] = "SETTLED_ARM"

            def _settle_shard_result(idx: int, s_idx: int, rc: int) -> None:
                sh_c = ordered_plane1_invs[idx].contig_shards[s_idx]
                if sh_c.expected_unsupported:
                    shard_state[(idx, s_idx)] = "SETTLED_SHARD"
                    return
                if rc == _SHARD_TIMEOUT_EXIT_CODE:
                    if sh_c.contig is not None and _is_vardictrust_dedup_eligible(sh_c):
                        completed_shards_by_unit_contig[
                            (sh_c.dataset_id, sh_c.item_id, sh_c.arm_id, sh_c.contig)
                        ] = sh_c
                    ctg_lbl = str(sh_c.contig or sh_c.item_id)
                    shard_timeout_records[(idx, s_idx)] = {
                        "arm_id": sh_c.arm_id,
                        "dataset_id": sh_c.dataset_id,
                        "item_id": sh_c.item_id,
                        "contig": ctg_lbl,
                    }
                    shard_state[(idx, s_idx)] = "SETTLED_SHARD"
                    return
                if rc in _OOM_EXIT_CODES:
                    ctg_lbl = str(sh_c.contig or sh_c.item_id)
                    shard_oom_records[(idx, s_idx)] = {
                        "arm_id": sh_c.arm_id,
                        "dataset_id": sh_c.dataset_id,
                        "item_id": sh_c.item_id,
                        "contig": ctg_lbl,
                        "exit_code": rc,
                    }
                    if not _is_arm_invocation_oom_killed(sh_c):
                        _cleanup_oom_partial_outputs(sh_c)
                        _write_oom_killed_stats_json(
                            sh_c,
                            exit_code=rc,
                            wall_seconds=_get_arm_wall_sec((sh_c.arm_id, sh_c.item_id, sh_c.contig), 0.0),
                        )
                    if sh_c.contig is not None and _is_vardictrust_dedup_eligible(sh_c):
                        completed_shards_by_unit_contig[
                            (sh_c.dataset_id, sh_c.item_id, sh_c.arm_id, sh_c.contig)
                        ] = sh_c
                    shard_state[(idx, s_idx)] = "SETTLED_SHARD"
                    return
                if rc != 0:
                    err_tail = _get_arm_stderr((sh_c.arm_id, sh_c.item_id, sh_c.contig))
                    err_suffix = f": {err_tail}" if err_tail else ""
                    raise RuntimeError(
                        f"Pod {plan.pod_id} Plane 1 arm {sh_c.arm_id!r} ({sh_c.item_id}, shard={sh_c.contig}) "
                        f"failed with exit code {rc}{err_suffix}"
                    )
                if sh_c.contig is not None and _is_vardictrust_dedup_eligible(sh_c):
                    completed_shards_by_unit_contig[
                        (sh_c.dataset_id, sh_c.item_id, sh_c.arm_id, sh_c.contig)
                    ] = sh_c
                shard_state[(idx, s_idx)] = "SETTLED_SHARD"

            def _pump_zero_slot_progress() -> None:
                nonlocal executed_arms
                while True:
                    made_progress = False
                    for idx, inv in enumerate(ordered_plane1_invs):
                        st = arm_state[idx]
                        if st == "PENDING_ARM" and _arm_deps_settled(idx):
                            made_progress = True
                            dedup_parent_id = _extract_deduped_from_arm(inv.notes)
                            if dedup_parent_id is not None:
                                if inv.contig is not None:
                                    src_inv = completed_shards_by_unit_contig.get(
                                        (inv.dataset_id, inv.item_id, dedup_parent_id, inv.contig)
                                    )
                                else:
                                    src_inv = completed_arms_by_unit.get(
                                        (inv.dataset_id, inv.item_id, dedup_parent_id)
                                    )
                                if src_inv is not None:
                                    _materialize_deduped_arm_outputs(src_inv, inv)
                                    completed_arms_by_unit[(inv.dataset_id, inv.item_id, inv.arm_id)] = inv
                                    if inv.contig is not None:
                                        completed_shards_by_unit_contig[
                                            (inv.dataset_id, inv.item_id, inv.arm_id, inv.contig)
                                        ] = inv
                                    arm_state[idx] = "SETTLED_ARM"
                                    continue
                                if not inv.argv:
                                    raise RuntimeError(
                                        f"Pod {plan.pod_id} Plane 1 deduped arm {inv.arm_id!r} "
                                        f"({inv.item_id}, shard={inv.contig}) has empty argv without "
                                        f"resolved dedup parent {dedup_parent_id!r}"
                                    )

                            if inv.arm_id == "Arm_B2_cal":
                                b2_peer = completed_arms_by_unit.get((inv.dataset_id, inv.item_id, "Arm_B2"))
                                if (
                                    b2_peer is not None
                                    and b2_peer.argv
                                    and _can_dedup_arm_b2_cal_from_b2(b2_peer, inv)
                                ):
                                    _materialize_deduped_arm_outputs(b2_peer, inv)
                                    completed_arms_by_unit[(inv.dataset_id, inv.item_id, inv.arm_id)] = inv
                                    arm_state[idx] = "SETTLED_ARM"
                                    continue

                            if not inv.argv or inv.mode == "soc_published":
                                arm_state[idx] = "SETTLED_ARM"
                                continue

                            if inv.contig_shards:
                                if arm_runner is None and _has_complete_premerged_without_full_shards_on_disk(inv):
                                    print(
                                        f"[arm_runner] RESUME-SKIP pre-merged complete "
                                        f"arm={inv.arm_id} item={inv.item_id}",
                                        flush=True,
                                    )
                                    completed_arms_by_unit[(inv.dataset_id, inv.item_id, inv.arm_id)] = inv
                                    arm_state[idx] = "SETTLED_ARM"
                                    continue
                                arm_state[idx] = "ACTIVE_SHARDS"
                                st = "ACTIVE_SHARDS"
                            else:
                                if arm_runner is None:
                                    skip_rc = _try_resume_skip_default_arm(inv)
                                    if skip_rc is not None:
                                        executed_arms += 1
                                        _settle_unsharded_result(idx, skip_rc)
                                        continue
                                arm_state[idx] = "READY_UNSHARDED"
                                continue

                        if st == "ACTIVE_SHARDS":
                            for s_idx, sh in enumerate(inv.contig_shards):
                                if shard_state[(idx, s_idx)] != "PENDING_SHARD" or not _shard_deps_settled(idx, s_idx):
                                    continue
                                made_progress = True
                                src_sh = _resolve_shard_dedup_source(sh)
                                if src_sh is not None and src_sh.arm_id != sh.arm_id:
                                    shard_preexisting[(idx, s_idx)] = (
                                        arm_runner is None and _is_dedup_shard_settled(sh, src_sh)
                                    )
                                    _materialize_deduped_arm_outputs(src_sh, sh)
                                    if sh.contig is not None:
                                        completed_shards_by_unit_contig[
                                            (sh.dataset_id, sh.item_id, sh.arm_id, sh.contig)
                                        ] = sh
                                    if not src_sh.out_path.is_file():
                                        ctg_lbl = str(sh.contig or sh.item_id)
                                        if _read_recorded_shard_timeout_sec(src_sh)[0]:
                                            shard_timeout_records[(idx, s_idx)] = {
                                                "arm_id": sh.arm_id,
                                                "dataset_id": sh.dataset_id,
                                                "item_id": sh.item_id,
                                                "contig": ctg_lbl,
                                            }
                                        elif _is_arm_invocation_oom_killed(src_sh):
                                            shard_oom_records[(idx, s_idx)] = {
                                                "arm_id": sh.arm_id,
                                                "dataset_id": sh.dataset_id,
                                                "item_id": sh.item_id,
                                                "contig": ctg_lbl,
                                                "exit_code": _SHARD_OOM_EXIT_CODE,
                                            }
                                    shard_state[(idx, s_idx)] = "SETTLED_SHARD"
                                    continue
                                if not sh.argv:
                                    raise RuntimeError(
                                        f"Pod {plan.pod_id} Plane 1 shard {sh.arm_id!r} "
                                        f"({sh.item_id}, shard={sh.contig}) has empty argv without "
                                        f"resolved dedup source ({sh.notes!r})"
                                    )
                                if arm_runner is None:
                                    skip_rc = _try_resume_skip_default_arm(sh)
                                    if skip_rc is not None:
                                        shard_preexisting[(idx, s_idx)] = True
                                        executed_arms += 1
                                        _settle_shard_result(idx, s_idx, skip_rc)
                                        continue
                                shard_preexisting[(idx, s_idx)] = False
                                shard_state[(idx, s_idx)] = "READY_SHARD"

                            if all(
                                shard_state[(idx, s_idx)] == "SETTLED_SHARD"
                                for s_idx in range(len(inv.contig_shards))
                            ):
                                inv_to_ctgs = [
                                    shard_timeout_records[(idx, s_idx)]["contig"]
                                    for s_idx in range(len(inv.contig_shards))
                                    if (idx, s_idx) in shard_timeout_records
                                ]
                                inv_oom_ctgs = [
                                    shard_oom_records[(idx, s_idx)]["contig"]
                                    for s_idx in range(len(inv.contig_shards))
                                    if (idx, s_idx) in shard_oom_records
                                ]
                                all_pre = (arm_runner is None) and all(
                                    shard_preexisting.get((idx, s_idx), False)
                                    for s_idx in range(len(inv.contig_shards))
                                )
                                _finalize_settled_sharded_arm(
                                    inv,
                                    inv_timed_out_contigs=inv_to_ctgs,
                                    inv_oom_killed_contigs=inv_oom_ctgs,
                                    all_shards_preexisting=all_pre,
                                )
                                arm_state[idx] = "SETTLED_ARM"
                                made_progress = True
                    if not made_progress:
                        break

            executor = concurrent.futures.ThreadPoolExecutor(
                max_workers=max_parallel,
                thread_name_prefix=f"plane1_{plan.pod_id}",
            )
            in_flight: dict[concurrent.futures.Future[int], tuple[int, int | None]] = {}
            try:
                while True:
                    _pump_zero_slot_progress()

                    if len(in_flight) < max_parallel:
                        for idx, inv in enumerate(ordered_plane1_invs):
                            if len(in_flight) >= max_parallel:
                                break
                            st = arm_state[idx]
                            if st == "READY_UNSHARDED":
                                arm_state[idx] = "RUNNING_UNSHARDED"
                                fut = executor.submit(exec_fn, inv)
                                in_flight[fut] = (idx, None)
                            elif st == "ACTIVE_SHARDS":
                                for s_idx, sh in enumerate(inv.contig_shards):
                                    if len(in_flight) >= max_parallel:
                                        break
                                    if shard_state[(idx, s_idx)] == "READY_SHARD":
                                        shard_state[(idx, s_idx)] = "RUNNING_SHARD"
                                        fut = executor.submit(exec_fn, sh)
                                        in_flight[fut] = (idx, s_idx)

                    if all(st == "SETTLED_ARM" for st in arm_state):
                        break
                    if not in_flight:
                        unsettled = [
                            f"{ordered_plane1_invs[i].arm_id}:{ordered_plane1_invs[i].item_id}:{arm_state[i]}"
                            for i in range(n_invs)
                            if arm_state[i] != "SETTLED_ARM"
                        ]
                        raise RuntimeError(
                            f"Pod {plan.pod_id} Plane 1 concurrent scheduler stalled with no in-flight work: "
                            f"{unsettled}"
                        )

                    done, _ = concurrent.futures.wait(
                        tuple(in_flight.keys()),
                        return_when=concurrent.futures.FIRST_COMPLETED,
                    )
                    ordered_done = sorted(
                        done,
                        key=lambda f: (
                            in_flight[f][0],
                            -1 if in_flight[f][1] is None else in_flight[f][1],
                        ),
                    )
                    for fut in ordered_done:
                        d_idx, d_sidx = in_flight.pop(fut)
                        rc = int(fut.result())
                        executed_arms += 1
                        if d_sidx is None:
                            _settle_unsharded_result(d_idx, rc)
                        else:
                            _settle_shard_result(d_idx, d_sidx, rc)
            except BaseException:
                for pending_fut in list(in_flight):
                    pending_fut.cancel()
                executor.shutdown(wait=True, cancel_futures=True)
                for pending_fut in list(in_flight):
                    if not pending_fut.cancelled():
                        try:
                            pending_fut.exception()
                        except BaseException:
                            pass
                raise
            else:
                executor.shutdown(wait=True)

            for idx, inv in enumerate(ordered_plane1_invs):
                if inv.contig_shards:
                    for s_idx in range(len(inv.contig_shards)):
                        if (idx, s_idx) in shard_timeout_records:
                            timed_out_shards_all.append(shard_timeout_records[(idx, s_idx)])
                        if (idx, s_idx) in shard_oom_records:
                            oom_killed_shards_all.append(shard_oom_records[(idx, s_idx)])
                elif idx in unsharded_oom_records:
                    oom_killed_shards_all.append(unsharded_oom_records[idx])

        # 2. Execute Unseen SoC (with 2-phase auto-canary driver + ClairS per-item output finalization)
        if plan.unseen_soc_enabled:
            manifest_data = json.loads(plan.manifest_path.read_text(encoding="utf-8"))
            all_mf_items = [dict(it) for it in (manifest_data.get("items") or [])]
            ready_initial_soc = [inv for inv in plan.unseen_soc_invocations if _is_inv_ready_to_run(inv)]

            if eff_soc_mode == "auto-canary" and ready_initial_soc:
                canary_dir = plan.soc_dir / "_canary_chr22"
                canary_stats = plan.stats_dir / "_canary_chr22"
                raw_canary_invs = _build_unseen_soc_invocations_for_pod(
                    plan.pod_id,
                    manifest_items=all_mf_items,
                    prestage_dir=prestage_dir,
                    soc_dir=canary_dir,
                    stats_dir=canary_stats,
                    references=plan.remapped_references,
                    unseen_soc_mode="canary_chr22",
                )
                canary_invs = [inv for inv in raw_canary_invs if _is_inv_ready_to_run(inv)][:2]
                pair_slug = (
                    re.sub(r"[^A-Za-z0-9._-]+", "_", canary_invs[0].item_id)
                    if canary_invs
                    else plan.pod_id
                )
                scoped_canary_path = plan.results_dir / f"pod_{plan.pod_id}_{pair_slug}_unseen_soc_canary.json"
                legacy_canary_path = plan.results_dir / f"pod_{plan.pod_id}_unseen_soc_canary.json"

                cached_decision: dict[str, Any] | None = None
                if arm_runner is None and scoped_canary_path.is_file():
                    try:
                        loaded_c = json.loads(scoped_canary_path.read_text(encoding="utf-8"))
                        if (
                            isinstance(loaded_c, Mapping)
                            and loaded_c.get("selected_mode") in ("full_autosome_oci", "stratum_320mb_oci")
                        ):
                            cached_decision = dict(loaded_c)
                    except (OSError, ValueError):
                        cached_decision = None

                if cached_decision is not None:
                    print(
                        f"[unseen_soc] RESUME-SKIP chr22 canary pod={plan.pod_id} pair={pair_slug} "
                        f"selected_mode={cached_decision['selected_mode']}",
                        flush=True,
                    )
                    unseen_soc_canary_receipt = cached_decision
                    selected_canary_mode = str(cached_decision["selected_mode"])
                else:
                    t_c0 = time.monotonic()
                    for c_inv in canary_invs:
                        t_c_inv0 = time.monotonic()
                        rc = int(exec_fn(c_inv))
                        executed_unseen_soc += 1
                        if rc != 0:
                            raise RuntimeError(
                                f"Pod {plan.pod_id} chr22 canary {c_inv.arm_id!r} ({c_inv.item_id}) failed (rc={rc})"
                            )
                        if c_inv.arm_id == "Arm_SoC_clairs":
                            _finalize_clairs_output(c_inv, env=tool_env, runner=eval_runner)
                        measured_c_wall = _get_arm_wall_sec(
                            (c_inv.arm_id, c_inv.item_id, c_inv.contig),
                            round(max(0.0, time.monotonic() - t_c_inv0), 3),
                        )
                        _ensure_unseen_soc_index_and_stats(
                            c_inv,
                            measured_c_wall,
                            env=tool_env,
                            runner=eval_runner,
                        )
                    wall_sum = 0.0
                    for c_inv in canary_invs:
                        try:
                            st_obj = json.loads(c_inv.stats_json_path.read_text(encoding="utf-8"))
                            wall_sum += float(st_obj.get("wall_seconds") or 0.0)
                        except (OSError, ValueError, TypeError):
                            pass
                    chr22_elapsed = max(0.001, wall_sum, time.monotonic() - t_c0)
                    eff_spend_ledger = (
                        spend_ledger
                        if spend_ledger is not None
                        else OciSpendLedger(study_root / "logs" / "oci_spend_ledger.jsonl")
                    )
                    decision = evaluate_unseen_soc_chr22_canary(
                        chr22_elapsed_sec=chr22_elapsed,
                        vm_hourly_usd=vm_hourly_usd,
                        pair_count=6,
                        spend_ledger=eff_spend_ledger,
                        canary_cutoff_usd=unseen_soc_canary_cutoff_usd,
                    )
                    unseen_soc_canary_receipt = decision.to_dict()
                    selected_canary_mode = decision.selected_mode
                    canary_json_txt = json.dumps(unseen_soc_canary_receipt, indent=2, sort_keys=True) + "\n"
                    scoped_tmp = scoped_canary_path.with_name(
                        f".{scoped_canary_path.name}.tmp.{os.getpid()}.{secrets.token_hex(4)}"
                    )
                    try:
                        scoped_tmp.write_text(canary_json_txt, encoding="utf-8")
                        os.replace(scoped_tmp, scoped_canary_path)
                    finally:
                        scoped_tmp.unlink(missing_ok=True)
                    if plan.arms_filter is None or not legacy_canary_path.is_file():
                        leg_tmp = legacy_canary_path.with_name(
                            f".{legacy_canary_path.name}.tmp.{os.getpid()}.{secrets.token_hex(4)}"
                        )
                        try:
                            leg_tmp.write_text(canary_json_txt, encoding="utf-8")
                            os.replace(leg_tmp, legacy_canary_path)
                        finally:
                            leg_tmp.unlink(missing_ok=True)

                phase2_invs = _build_unseen_soc_invocations_for_pod(
                    plan.pod_id,
                    manifest_items=all_mf_items,
                    prestage_dir=prestage_dir,
                    soc_dir=plan.soc_dir,
                    stats_dir=plan.stats_dir,
                    references=plan.remapped_references,
                    unseen_soc_mode=selected_canary_mode,  # type: ignore[arg-type]
                )
            elif unseen_soc_mode is not None and unseen_soc_mode != plan.unseen_soc_mode:
                phase2_invs = _build_unseen_soc_invocations_for_pod(
                    plan.pod_id,
                    manifest_items=all_mf_items,
                    prestage_dir=prestage_dir,
                    soc_dir=plan.soc_dir,
                    stats_dir=plan.stats_dir,
                    references=plan.remapped_references,
                    unseen_soc_mode=eff_soc_mode,
                )
            else:
                phase2_invs = list(plan.unseen_soc_invocations)

            phase2_invs = [inv for inv in phase2_invs if _is_inv_ready_to_run(inv)]

            for soc_inv in phase2_invs:
                if not soc_inv.argv:
                    continue
                t_s0 = time.monotonic()
                rc = int(exec_fn(soc_inv))
                executed_unseen_soc += 1
                if rc != 0:
                    raise RuntimeError(
                        f"Pod {plan.pod_id} unseen SoC {soc_inv.arm_id!r} ({soc_inv.item_id}) failed with exit code {rc}"
                    )
                if soc_inv.arm_id == "Arm_SoC_clairs":
                    _finalize_clairs_output(soc_inv, env=tool_env, runner=eval_runner)
                measured_s_wall = _get_arm_wall_sec(
                    (soc_inv.arm_id, soc_inv.item_id, soc_inv.contig),
                    round(max(0.0, time.monotonic() - t_s0), 3),
                )
                _ensure_unseen_soc_index_and_stats(
                    soc_inv,
                    measured_s_wall,
                    env=tool_env,
                    runner=eval_runner,
                )

        # 3. Serialized rtg vcfeval + aardvark + evaluate_unit_arms + forensics BEFORE record_pod_completed
        for ev_unit in active_eval_units:
            ev_rec = _evaluate_and_extract_unit(
                ev_unit,
                results_dir=plan.results_dir,
                study_root=study_root,
                env=tool_env,
                eval_runner=eval_runner,
            )
            eval_receipts.append(ev_rec)

        summary_payload = {
            "pod_id": plan.pod_id,
            "engine_tag": plan.engine_tag,
            "executed_arms": executed_arms,
            "executed_unseen_soc": executed_unseen_soc,
            "unseen_soc_canary": unseen_soc_canary_receipt,
            "evaluation_units_completed": len(eval_receipts),
            "evaluation_receipts": eval_receipts,
            "timed_out_shards": timed_out_shards_all,
            "oom_killed_shards": oom_killed_shards_all,
            "partial_materialization": partial_materialization,
            "ready_cohorts": ready_cohorts_recorded,
            "missing_cohorts": missing_cohorts_recorded,
            "missing_item_ids": missing_item_ids_recorded,
            "skipped_unit_ids": skipped_unit_ids_recorded,
            "plane2a_executed": False,
        }
        summary_path.write_text(json.dumps(summary_payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        if plan.datasets_filter is None:
            record_pod_completed(ledger, plan.pod_id)

    harvest_manifest_path: str | None = None
    harvest_mf_file = plan.goldens_out_dir / "harvest_manifest.json"
    if not compute_only:
        if (
            harvest_cases is None
            and _is_pod_harvested_in_ledger(ledger, plan.pod_id)
            and harvest_mf_file.is_file()
        ):
            print(f"[compute-pod] RESUME-SKIP already HARVESTED pod={plan.pod_id}", flush=True)
            harvest_manifest_path = str(harvest_mf_file)
        else:
            cases = (
                list(harvest_cases)
                if harvest_cases is not None
                else _derive_default_harvest_cases(plan, require_staged=True)
            )
            if not cases:
                raise RuntimeError(f"Pod {plan.pod_id} resolved 0 alignment cases for G1-G4 golden harvest")
            h_manifest = harvest_pod_goldens_and_fixtures(
                plan.pod_id,
                plan.cache_dir,
                cases=cases,
                out_dir=plan.goldens_out_dir,
                ledger=None,
                vardictrust_bin=plan.vardictrust_bin,
                strict=True,
            )
            zero_seed_cases = [
                cid
                for cid, cstats in (h_manifest.closure_stats or {}).items()
                if isinstance(cstats, Mapping) and int(cstats.get("seed_reads") or 0) <= 0
            ]
            if zero_seed_cases:
                raise RuntimeError(
                    f"Pod {plan.pod_id} G2 harvest FAILED: seed_reads == 0 on case(s) {zero_seed_cases} "
                    "(refusing vacuous 0==0 slice equivalence and refusing HARVESTED ledger marker)"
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
        "unseen_soc_canary": unseen_soc_canary_receipt,
        "evaluation_receipts": eval_receipts,
        "oom_killed_shards": oom_killed_shards_all,
        "partial_materialization": partial_materialization,
        "ready_cohorts": ready_cohorts_recorded,
        "missing_cohorts": missing_cohorts_recorded,
        "missing_item_ids": missing_item_ids_recorded,
        "skipped_unit_ids": skipped_unit_ids_recorded,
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
    p_comp.add_argument("--datasets", default=None, help="Comma-separated dataset_id filter for scoped reruns.")
    p_comp.add_argument(
        "--force-rerun",
        action="store_true",
        help="Clean stale outputs for selected invocations/datasets and bypass pod COMPLETED resume-skip.",
    )
    p_comp.add_argument("--baseline-results-dir", default=None)
    p_comp.add_argument("--drive-archive", default="off", choices=sorted(VALID_DRIVE_ARCHIVE_MODES))
    p_comp.add_argument("--rclone-remote", default=DEFAULT_RCLONE_REMOTE)
    p_comp.add_argument(
        "--unseen-soc-mode",
        default="auto-canary",
        choices=list(_VALID_UNSEEN_SOC_MODES),
        help="2-phase unseen SoC execution mode (default: auto-canary).",
    )
    p_comp.add_argument("--no-unseen-soc", action="store_true", help="Disable unseen DeepSomatic/ClairS SoC.")
    p_comp.add_argument("--vm-hourly-usd", type=float, default=0.611)
    p_comp.add_argument("--unseen-soc-canary-cutoff-usd", type=float, default=None)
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
        study_root, _ = resolve_cache_paths(args.cache_dir)
        layout = resolve_run_layout(args.cache_dir, engine_tag=args.engine_tag)
        ledger = CheckpointLedger(layout["ledger_path"])
        gate_g_info = _autoload_gate_g_locked(study_root)
        available_presets = _autoload_available_presets(study_root, layout["run_root"])
        plan = build_colocated_pod_execution_plan(
            args.pod,
            manifest_path=args.manifest,
            cache_dir=args.cache_dir,
            engine_tag=args.engine_tag,
            gate_g_info=gate_g_info,
            available_presets=available_presets,
            include_unseen_soc=not bool(args.no_unseen_soc),
            vardictrust_bin=args.vardictrust_bin,
            arms_filter=args.arms,
            datasets_filter=args.datasets,
            force_rerun=bool(args.force_rerun),
            baseline_results_dir=args.baseline_results_dir,
            unseen_soc_mode=args.unseen_soc_mode,
            drive_archive=args.drive_archive,
            rclone_remote=args.rclone_remote,
        )
        res = run_pod_compute_and_harvest_live(
            plan,
            ledger=ledger,
            dry_run=bool(args.dry_run),
            compute_only=bool(args.compute_only),
            lock_held=bool(args.lock_held),
            unseen_soc_mode=args.unseen_soc_mode,
            vm_hourly_usd=float(args.vm_hourly_usd),
            unseen_soc_canary_cutoff_usd=args.unseen_soc_canary_cutoff_usd,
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
    "EvaluationUnitSpec",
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
