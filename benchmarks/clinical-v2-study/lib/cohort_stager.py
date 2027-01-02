"""
Manifest-anchored cohort matrix loader, donor/family-grouped LOSO splitter,
P1..P10b sub-pod materializer/evictor (<= 506 GiB active cap, COMPLETED && HARVESTED
guard, P0/PERMANENT/INPLACE_SYMLINK protection), and @SQ M5 preflight validator.
"""

from __future__ import annotations

import csv
from dataclasses import dataclass, field
import inspect
import json
import logging
import os
from pathlib import Path, PurePosixPath
import re
import secrets
from typing import Any, Callable, Literal, Mapping, Sequence

from lib._conveyor import (
    DEFAULT_MANIFEST,
    STUDY_DIR,
    VALID_PODS,
    MediaQoSSnapshot,
    pod_sort_key,
    resolve_cache_paths,
    run_conveyor_worker,
    validate_cram_or_bam,
    validate_media_backups_path,
    verify_manifest_and_cache,
)
from lib.drive_archive import (
    DEFAULT_RCLONE_REMOTE,
    DEFAULT_REMOTE_PREFIX,
    DriveQuotaInfo,
    archive_pod_items_to_drive,
    classify_item_prep_tier,
    is_rclone_remote_configured,
    requires_any_prep,
    resolve_rclone_config_path,
    restore_pod_items_from_drive,
)
from lib.resource_governor import CheckpointLedger, acquire_study_compute_lock

DriveArchiveMode = Literal["auto", "on", "off", "restore-only"]
VALID_DRIVE_ARCHIVE_MODES: frozenset[str] = frozenset({"auto", "on", "off", "restore-only"})
_LOGGER = logging.getLogger(__name__)


def _accepts_kwarg(fn: Callable[..., Any], name: str) -> bool:
    try:
        params = inspect.signature(fn).parameters
    except (TypeError, ValueError):
        return False
    return name in params or any(p.kind == inspect.Parameter.VAR_KEYWORD for p in params.values())

DEFAULT_CLAIMS_MATRIX = STUDY_DIR / "config" / "claims_72_matrix.tsv"
C06D4_MOESM10_BED = STUDY_DIR / "config" / "truth" / "c06d4_prjna754686_moesm10_grch38.bed"
C06D4_PRJNA754686_DEST_PREFIX = "a1_cram/C06-D4_MPN_SRR154615"

MAX_SUBPOD_ACTIVE_BYTES = 506 * (1024**3)
SIDECAR_SUFFIXES: tuple[str, ...] = (".crai", ".bai", ".tbi", ".csi")

_TN_ACCESSION_SUFFIX_RE = re.compile(r"_(?:ERR|SRR|DRR)\d+$", re.IGNORECASE)
_TN_ROLE_TOKEN_RE = re.compile(r"_(?:Tumor|Normal|T|N|NP)(?=_|$)", re.IGNORECASE)
_TN_TIMEPOINT_ROLE_RE = re.compile(r"_[TN](\d+h)(?=_|$)", re.IGNORECASE)
_NORMAL_TIMEPOINT_RE = re.compile(r"_N\d+h(?=_|$)", re.IGNORECASE)
_TIN_NORMAL_RE = re.compile(r"_TiN(?:_|$)", re.IGNORECASE)
_HPC_SUBCOHORT_RE = re.compile(r"(?:^|_)(HPC-?\d+[a-z])(?=_|$)", re.IGNORECASE)


def _extract_tn_pair_key(item_id: str) -> str:
    """
    Canonicalize a somatic tumor/normal item ID for matched pairing so multi-patient,
    multi-mass, or fixation-timepoint cohorts (e.g. C04-D4 MPM659..MPM716, C07-D4
    1ng..250ng, C14-D1/D2 T2h/N2h..T24h/N24h) never mispair by manifest order.
    """
    key = _TN_ACCESSION_SUFFIX_RE.sub("", item_id.strip())
    key = re.sub(r"COLO829[TR](?=_|$)", "COLO829_ROLE", key, flags=re.IGNORECASE)
    key = re.sub(r"HCC1395BL(?=_|$)", "HCC1395_ROLE", key, flags=re.IGNORECASE)
    key = _TN_TIMEPOINT_ROLE_RE.sub(r"_ROLE_\1", key)
    key = _TN_ROLE_TOKEN_RE.sub("_ROLE", key)
    return key.lower()

CLAIMS_MATRIX_COLUMNS: tuple[str, ...] = (
    "dataset_id",
    "manifest_dataset_id",
    "claim_id",
    "is_primary",
    "primary_library_key",
    "donor_group_id",
    "family_group_id",
    "specimen_biological_class",
    "max_claim_tier",
    "pod_id",
    "retain_until_pod",
    "ref_fasta_id",
    "mirror_priority",
    "transform_recipe",
    "usecase_ids",
    "focr_tmb_eligible_800kb",
    "sex_karyotype",
    "alt_contig_regime",
    "oncotree_histology",
    "fragmentation_physics",
    "sequencer_chemistry",
    "library_prep",
    "qscore_binning_regime",
    "analytical_metric_class",
    "blank_cohort_ref",
)

EXPECTED_PRIMARY_IDS: frozenset[str] = frozenset(
    f"C{c:02d}-D{d}" for c in range(1, 19) for d in range(1, 5)
)
EXPECTED_COMPANION_IDS: frozenset[str] = frozenset(
    {
        "HPC-1",
        "HPC-2",
        "HPC-3",
        "HPC-4",
        "HPC-5",
        "HPC-6a",
        "HPC-6b",
        "HPC-7",
        "HPC-8a",
        "HPC-8b",
        "HPC-8c",
        "HPC-9a",
        "HPC-9b",
        "HPC-9c",
    }
)
EXPECTED_HPC_MANIFEST_IDS: frozenset[str] = frozenset(f"HPC-{i}" for i in range(1, 10))
GIAB_AJ_TRIO_DONORS: frozenset[str] = frozenset({"HG002", "HG003", "HG004"})
REQUIRED_STRATUM_B1_BLANK_REFS: frozenset[str] = frozenset(
    {"C06-D3", "C07-D2", "C13-D3", "C06-D2", "C13-D1", "C05-D1"}
)
_PAIRED_SOMATIC_DATASETS: frozenset[str] = frozenset(
    {
        "C03-D1",
        "C03-D2",
        "C03-D3",
        "C03-D4",
        "C04-D1",
        "C04-D2",
        "C04-D4",
        "C05-D3",
        "C07-D4",
        "C08-D1",
        "C08-D2",
        "C11-D1",
        "C11-D2",
        "C11-D3",
        "C12-D4",
        "C14-D1",
        "C14-D2",
        "C15-D3",
        "C15-D4",
        "C16-D2",
        "C16-D4",
        "C17-D3",
        "HPC-2",
        "HPC-6a",
        "HPC-6b",
        "HPC-8a",
        "HPC-8b",
        "HPC-9a",
        "HPC-9b",
    }
)
PAIRED_SOMATIC_DATASETS: frozenset[str] = _PAIRED_SOMATIC_DATASETS
CROSS_COHORT_PAIRING_PARTNERS: dict[str, tuple[str, ...]] = {
    "C08-D2": ("P6_C03D3_COLO829R_ERR2752449",),
    "HPC-6a": ("P5_C03D2_HCC1395_WGS_IL_T_1",),
    "HPC-6b": ("P7_C03D4_Hs578_Tumor_Illumina",),
}
_NORMAL_ITEM_TOKENS: tuple[str, ...] = (
    "_N_",
    "_N-",
    "Normal",
    "BL_",
    "HCC1395BL",
    "COLO829R",
    "_NP_",
)


def _parse_bool_strict(raw: str, field: str, row_id: str) -> bool:
    norm = raw.strip().lower()
    if norm == "true":
        return True
    if norm == "false":
        return False
    raise ValueError(f"{row_id}: invalid boolean for {field!r}: {raw!r}")


def _split_pipe(raw: str) -> tuple[str, ...]:
    return tuple(tok.strip() for tok in raw.split("|") if tok.strip())


@dataclass(frozen=True)
class CohortRow:
    """Single primary (C01-D1..C18-D4) or companion (HPC-1..HPC-9c) study cohort entry."""

    dataset_id: str
    manifest_dataset_id: str
    claim_id: str
    is_primary: bool
    primary_library_key: str
    donor_group_id: str
    family_group_id: str
    specimen_biological_class: str
    max_claim_tier: str
    pod_id: str
    retain_until_pod: str
    ref_fasta_id: str
    mirror_priority: str
    transform_recipe: str
    usecase_ids: str
    focr_tmb_eligible_800kb: bool
    sex_karyotype: str
    alt_contig_regime: str
    oncotree_histology: str
    fragmentation_physics: str
    sequencer_chemistry: str
    library_prep: str
    qscore_binning_regime: str
    analytical_metric_class: str
    blank_cohort_ref: str

    @property
    def pod_ids(self) -> tuple[str, ...]:
        return _split_pipe(self.pod_id)

    @property
    def retain_until_pods(self) -> tuple[str, ...]:
        return _split_pipe(self.retain_until_pod)

    @property
    def ref_fasta_ids(self) -> tuple[str, ...]:
        return _split_pipe(self.ref_fasta_id)

    @property
    def transform_recipes(self) -> tuple[str, ...]:
        return _split_pipe(self.transform_recipe)

    @property
    def usecase_id_tuple(self) -> tuple[str, ...]:
        return _split_pipe(self.usecase_ids)

    @property
    def loso_group_key(self) -> str:
        if self.family_group_id not in ("", "NONE"):
            return self.family_group_id
        return self.donor_group_id


@dataclass
class PodManifest:
    """Resolved execution & disk-budget summary for a materialized or dry-run pod."""

    pod_id: str
    items: list[dict[str, Any]]
    total_bytes: int
    active_bytes: int
    staged_paths: list[Path]
    dry_run: bool
    missing_item_ids: list[str] = field(default_factory=list)
    ready_cohorts: list[str] = field(default_factory=list)
    missing_cohorts: list[str] = field(default_factory=list)
    partial_materialization: bool = False


def _resolve_dest_lexical(dest_rel: str, prestage_dir: Path) -> Path:
    """
    Resolve an item's relative dest path strictly inside prestage_dir WITHOUT
    calling .resolve() on the leaf (so symlinks are never dereferenced).
    """
    cleaned = dest_rel[len("prestage/") :] if dest_rel.startswith("prestage/") else dest_rel
    rel_posix = PurePosixPath(cleaned)
    if rel_posix.is_absolute() or ".." in rel_posix.parts or not rel_posix.parts:
        raise ValueError(f"item.dest must be a safe relative path under prestage/, got {dest_rel!r}")
    base = validate_media_backups_path(prestage_dir, label="prestage_dir")
    return base.joinpath(*rel_posix.parts)


def load_claims_matrix(tsv_path: Path | str = DEFAULT_CLAIMS_MATRIX) -> list[CohortRow]:
    """Load and validate config/claims_72_matrix.tsv into typed CohortRow records."""
    path = Path(tsv_path)
    if not path.is_file():
        raise FileNotFoundError(f"Missing claims matrix TSV: {path}")

    with open(path, "r", encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if reader.fieldnames is None:
            raise ValueError(f"Empty claims matrix TSV: {path}")
        if tuple(reader.fieldnames) != CLAIMS_MATRIX_COLUMNS:
            raise ValueError(
                f"Header mismatch in {path}: expected {CLAIMS_MATRIX_COLUMNS}, got {tuple(reader.fieldnames)}"
            )

        rows: list[CohortRow] = []
        for idx, raw in enumerate(reader, start=2):
            if any(v is None for v in raw.values()):
                raise ValueError(f"{path}:{idx}: truncated row (fewer than {len(CLAIMS_MATRIX_COLUMNS)} columns)")
            ds_id = raw["dataset_id"].strip()
            rows.append(
                CohortRow(
                    dataset_id=ds_id,
                    manifest_dataset_id=raw["manifest_dataset_id"].strip(),
                    claim_id=raw["claim_id"].strip(),
                    is_primary=_parse_bool_strict(raw["is_primary"], "is_primary", ds_id),
                    primary_library_key=raw["primary_library_key"].strip(),
                    donor_group_id=raw["donor_group_id"].strip(),
                    family_group_id=raw["family_group_id"].strip(),
                    specimen_biological_class=raw["specimen_biological_class"].strip(),
                    max_claim_tier=raw["max_claim_tier"].strip(),
                    pod_id=raw["pod_id"].strip(),
                    retain_until_pod=raw["retain_until_pod"].strip(),
                    ref_fasta_id=raw["ref_fasta_id"].strip(),
                    mirror_priority=raw["mirror_priority"].strip(),
                    transform_recipe=raw["transform_recipe"].strip(),
                    usecase_ids=raw["usecase_ids"].strip(),
                    focr_tmb_eligible_800kb=_parse_bool_strict(
                        raw["focr_tmb_eligible_800kb"], "focr_tmb_eligible_800kb", ds_id
                    ),
                    sex_karyotype=raw["sex_karyotype"].strip(),
                    alt_contig_regime=raw["alt_contig_regime"].strip(),
                    oncotree_histology=raw["oncotree_histology"].strip(),
                    fragmentation_physics=raw["fragmentation_physics"].strip(),
                    sequencer_chemistry=raw["sequencer_chemistry"].strip(),
                    library_prep=raw["library_prep"].strip(),
                    qscore_binning_regime=raw["qscore_binning_regime"].strip(),
                    analytical_metric_class=raw["analytical_metric_class"].strip(),
                    blank_cohort_ref=raw["blank_cohort_ref"].strip(),
                )
            )
    return rows


def _match_manifest_items_for_row(
    dataset_id: str,
    manifest_dataset_id: str,
    manifest_items: Sequence[Mapping[str, Any]],
) -> list[dict[str, Any]]:
    base = [dict(it) for it in manifest_items if str(it.get("dataset_id") or "") == manifest_dataset_id]
    if dataset_id == manifest_dataset_id:
        return base
    compact = dataset_id.replace("-", "")
    return [
        it
        for it in base
        if dataset_id in str(it.get("id", ""))
        or compact in str(it.get("id", ""))
        or dataset_id in str(it.get("dest", ""))
        or compact in str(it.get("dest", ""))
    ]


def resolve_cohort_items(
    cohort: CohortRow | str,
    manifest: Mapping[str, Any],
) -> list[dict[str, Any]]:
    """
    Resolve exact per-item entries from plane0_pods_manifest.json for a primary cohort
    (C01-D1..C18-D4) or companion split cohort (HPC-1..HPC-9c), returning shallow copies
    with exact per-item BED resolution (including C06-D4's 10 PRJNA754686 SRRs mapped
    to config/truth/c06d4_prjna754686_moesm10_grch38.bed separately from the 101 Wroclaw runs).
    """
    if isinstance(cohort, CohortRow):
        dataset_id = cohort.dataset_id
        manifest_dataset_id = cohort.manifest_dataset_id
    else:
        dataset_id = str(cohort)
        manifest_dataset_id = (
            dataset_id[:-1]
            if dataset_id.startswith("HPC-") and dataset_id[-1].isalpha()
            else dataset_id
        )

    matched = _match_manifest_items_for_row(
        dataset_id=dataset_id,
        manifest_dataset_id=manifest_dataset_id,
        manifest_items=manifest.get("items") or [],
    )

    if dataset_id == "C06-D4":
        resolved: list[dict[str, Any]] = []
        for it in matched:
            copy_it = dict(it)
            dest_str = str(copy_it.get("dest") or "")
            iid_str = str(copy_it.get("id") or "")
            if dest_str.startswith(C06D4_PRJNA754686_DEST_PREFIX) or "SRR154615" in iid_str:
                copy_it["bed_path"] = str(C06D4_MOESM10_BED)
                copy_it["c06d4_subcohort"] = "PRJNA754686_MOESM10"
            else:
                copy_it["c06d4_subcohort"] = "WROCLAW_AMPLISEQ"
            resolved.append(copy_it)
        return resolved

    return matched


def resolve_cohort_calling_items(
    cohort: CohortRow | str,
    manifest: Mapping[str, Any],
    *,
    partner_source_items: Sequence[Mapping[str, Any]] | None = None,
) -> list[dict[str, Any]]:
    """
    Resolve owned manifest items for a cohort plus any cross-cohort Tumor/Normal pairing
    partner(s) declared in `CROSS_COHORT_PAIRING_PARTNERS` (e.g. C08-D2 -> COLO829R,
    HPC-6a -> HCC1395_T, HPC-6b -> Hs578_Tumor). Keeps `resolve_cohort_items()` strictly
    owned-items-only for manifest reconciliation and partition checks.
    """
    items = resolve_cohort_items(cohort, manifest)
    ds_id = cohort.dataset_id if isinstance(cohort, CohortRow) else str(cohort)
    partner_ids = CROSS_COHORT_PAIRING_PARTNERS.get(ds_id)
    if not partner_ids:
        return items

    seen_ids = {str(it.get("id") or "") for it in items}
    source = partner_source_items if partner_source_items is not None else (manifest.get("items") or [])
    by_id = {str(it.get("id") or ""): it for it in source if str(it.get("id") or "")}
    for pid in partner_ids:
        if pid not in seen_ids and pid in by_id:
            items.append(dict(by_id[pid]))
            seen_ids.add(pid)
    return items


def compute_pod_footprint_bytes(manifest: Mapping[str, Any], pod_id: str) -> int:
    """
    Sum est_dest_bytes of all items active at pod_id:
      pod_sort_key(item.pod_id) <= pod_sort_key(pod_id) <= pod_sort_key(item.retain_until_pod),
    excluding P0 / PERMANENT and INPLACE_SYMLINK zero-disk references.
    """
    if pod_id not in VALID_PODS:
        raise ValueError(f"Invalid pod_id {pod_id!r}; expected one of {sorted(VALID_PODS, key=pod_sort_key)}")
    target_key = pod_sort_key(pod_id)
    total = 0
    for it in manifest.get("items") or []:
        it_pod = str(it.get("pod_id") or "")
        it_ret = str(it.get("retain_until_pod") or it_pod)
        it_rec = str(it.get("transform_recipe") or "")
        if it_pod == "P0" or it_ret == "PERMANENT" or it_rec == "INPLACE_SYMLINK":
            continue
        if it_pod not in VALID_PODS or it_ret not in VALID_PODS:
            continue
        if pod_sort_key(it_pod) <= target_key <= pod_sort_key(it_ret):
            total += max(0, int(it.get("est_dest_bytes") or 0))
    return total


def compute_pod_peak_bytes(manifest: Mapping[str, Any], pod_id: str) -> int:
    """
    Compute full sub-pod peak disk usage matching plane0_conveyor.py:
      P0 static bytes + active non-P0 retained/current bytes + peak est_tmp_bytes in pod_id.
    """
    if pod_id not in VALID_PODS:
        raise ValueError(f"Invalid pod_id {pod_id!r}")
    items = manifest.get("items") or []
    p0_bytes = sum(
        max(0, int(it.get("est_dest_bytes") or 0))
        for it in items
        if it.get("pod_id") == "P0" and it.get("transform_recipe") != "INPLACE_SYMLINK"
    )
    active_bytes = compute_pod_footprint_bytes(manifest, pod_id)
    peak_tmp = max(
        (max(0, int(it.get("est_tmp_bytes") or 0)) for it in items if it.get("pod_id") == pod_id),
        default=0,
    )
    return p0_bytes + active_bytes + peak_tmp


def reconcile_matrix_with_manifest(
    rows: Sequence[CohortRow],
    manifest: Mapping[str, Any],
) -> list[str]:
    """
    Verify 100% reconciliation between claims_72_matrix.tsv and plane0_pods_manifest.json:
    - 72/72 unique primary rows (C01-D1..C18-D4, zero duplicate primary_library_key)
    - 14 companion HPC split rows covering HPC-1..HPC-9 with exact 1-to-1 item partition
    - Exact match on pod_id, retain_until_pod, ref_fasta_id, and transform_recipe
    - GIAB_AJ_TRIO lock on all HG002/HG003/HG004 rows & consistent donor->family mapping
    - Required Stratum B1 blank_cohort_ref entries present
    - Every active pod P1..P10b <= 506 GiB active & peak ceiling
    """
    errors: list[str] = []
    references = manifest.get("references") or {}
    manifest_items = manifest.get("items") or []

    seen_ds: set[str] = set()
    primaries: list[CohortRow] = []
    companions: list[CohortRow] = []
    donor_to_family: dict[str, set[str]] = {}

    for row in rows:
        if row.dataset_id in seen_ds:
            errors.append(f"Duplicate dataset_id in matrix: {row.dataset_id}")
        seen_ds.add(row.dataset_id)

        if row.is_primary:
            primaries.append(row)
        else:
            companions.append(row)

        if row.donor_group_id in GIAB_AJ_TRIO_DONORS and row.family_group_id != "GIAB_AJ_TRIO":
            errors.append(
                f"{row.dataset_id}: donor {row.donor_group_id} must set family_group_id='GIAB_AJ_TRIO', got {row.family_group_id!r}"
            )
        donor_to_family.setdefault(row.donor_group_id, set()).add(row.family_group_id)

    for donor, fams in sorted(donor_to_family.items()):
        if len(fams) > 1:
            errors.append(f"Donor {donor!r} mapped to conflicting family_group_id values: {sorted(fams)}")

    primary_ids = {r.dataset_id for r in primaries}
    if len(primaries) != 72 or primary_ids != EXPECTED_PRIMARY_IDS:
        missing = sorted(EXPECTED_PRIMARY_IDS - primary_ids)
        extra = sorted(primary_ids - EXPECTED_PRIMARY_IDS)
        errors.append(f"Primary cohort set mismatch (count={len(primaries)}): missing={missing}, extra={extra}")

    seen_lib_keys: dict[str, str] = {}
    for row in primaries:
        if not row.primary_library_key or row.primary_library_key == "NONE":
            errors.append(f"{row.dataset_id}: missing primary_library_key")
        elif row.primary_library_key in seen_lib_keys:
            errors.append(
                f"Duplicate primary_library_key {row.primary_library_key!r} shared by "
                f"{seen_lib_keys[row.primary_library_key]} and {row.dataset_id}"
            )
        else:
            seen_lib_keys[row.primary_library_key] = row.dataset_id

    companion_ids = {r.dataset_id for r in companions}
    if companion_ids != EXPECTED_COMPANION_IDS:
        missing_c = sorted(EXPECTED_COMPANION_IDS - companion_ids)
        extra_c = sorted(companion_ids - EXPECTED_COMPANION_IDS)
        errors.append(f"Companion HPC split set mismatch: missing={missing_c}, extra={extra_c}")

    companion_manifest_ids = {r.manifest_dataset_id for r in companions}
    if companion_manifest_ids != EXPECTED_HPC_MANIFEST_IDS:
        errors.append(
            f"Companion manifest_dataset_id coverage mismatch: got {sorted(companion_manifest_ids)}"
        )

    by_id = {r.dataset_id: r for r in rows}
    for req_blank_id in sorted(REQUIRED_STRATUM_B1_BLANK_REFS):
        r_b = by_id.get(req_blank_id)
        if r_b is None or not r_b.blank_cohort_ref or r_b.blank_cohort_ref == "NONE":
            errors.append(f"{req_blank_id}: missing required Stratum B1 blank_cohort_ref")

    # Track per-manifest-dataset coverage to guarantee split HPC rows partition items cleanly
    claimed_item_ids_by_mds: dict[str, list[str]] = {}
    for row in rows:
        matched = _match_manifest_items_for_row(row.dataset_id, row.manifest_dataset_id, manifest_items)
        if not matched:
            errors.append(f"{row.dataset_id}: no matching items in manifest for {row.manifest_dataset_id}")
            continue

        claimed_item_ids_by_mds.setdefault(row.manifest_dataset_id, []).extend(
            str(it.get("id") or "") for it in matched
        )

        m_pods = {str(it.get("pod_id") or "") for it in matched}
        if set(row.pod_ids) != m_pods:
            errors.append(f"{row.dataset_id}: pod_id mismatch matrix={sorted(row.pod_ids)} vs manifest={sorted(m_pods)}")

        m_retains = {str(it.get("retain_until_pod") or "") for it in matched}
        if set(row.retain_until_pods) != m_retains:
            errors.append(
                f"{row.dataset_id}: retain_until_pod mismatch matrix={sorted(row.retain_until_pods)} vs manifest={sorted(m_retains)}"
            )

        m_refs = {str(it.get("ref_fasta_id")) for it in matched if it.get("ref_fasta_id")}
        if set(row.ref_fasta_ids) != m_refs:
            errors.append(
                f"{row.dataset_id}: ref_fasta_id mismatch matrix={sorted(row.ref_fasta_ids)} vs manifest={sorted(m_refs)}"
            )
        for ref_id in row.ref_fasta_ids:
            if ref_id not in references:
                errors.append(f"{row.dataset_id}: unknown ref_fasta_id {ref_id!r} not in manifest.references")

        m_recipes = {str(it.get("transform_recipe") or "") for it in matched}
        if set(row.transform_recipes) != m_recipes:
            errors.append(
                f"{row.dataset_id}: transform_recipe mismatch matrix={sorted(row.transform_recipes)} vs manifest={sorted(m_recipes)}"
            )

    # Confirm exact 1-to-1 item partition for every manifest_dataset_id
    for mds, claimed_ids in sorted(claimed_item_ids_by_mds.items()):
        actual_ids = [str(it.get("id") or "") for it in manifest_items if str(it.get("dataset_id") or "") == mds]
        if len(claimed_ids) != len(set(claimed_ids)):
            errors.append(f"{mds}: overlapping manifest items across split matrix rows")
        if set(claimed_ids) != set(actual_ids):
            missing_it = sorted(set(actual_ids) - set(claimed_ids))
            errors.append(f"{mds}: unmapped manifest items ({len(missing_it)}): {missing_it[:5]}")

    # Enforce <= 506 GiB sub-pod budget across every active pod P1..P10b
    active_pods = sorted(
        {
            str(it.get("pod_id"))
            for it in manifest_items
            if str(it.get("pod_id")) in VALID_PODS and str(it.get("pod_id")) != "P0"
        },
        key=pod_sort_key,
    )
    for pod_id in active_pods:
        active_bytes = compute_pod_footprint_bytes(manifest, pod_id)
        if active_bytes > MAX_SUBPOD_ACTIVE_BYTES:
            errors.append(
                f"Pod {pod_id}: active footprint {active_bytes / (1024**3):.2f} GiB exceeds 506 GiB limit"
            )
        peak_bytes = compute_pod_peak_bytes(manifest, pod_id)
        if peak_bytes > MAX_SUBPOD_ACTIVE_BYTES:
            errors.append(
                f"Pod {pod_id}: peak footprint (P0+active+tmp) {peak_bytes / (1024**3):.2f} GiB exceeds 506 GiB limit"
            )

    return errors


def iter_loso_donor_folds(
    rows: Sequence[CohortRow],
    usecase_id: str | None = None,
) -> list[tuple[list[CohortRow], list[CohortRow]]]:
    """
    Build Leave-One-Subject/Family-Out (LOSO) folds grouped by:
      family_group_id if family_group_id not in ("", "NONE") else donor_group_id.

    Guarantees 0 overlap in both donor_group_id and non-empty family_group_id between
    train and test folds (locking {HG002, HG003, HG004} together under GIAB_AJ_TRIO).
    """
    filtered = (
        [r for r in rows if usecase_id in r.usecase_id_tuple]
        if usecase_id is not None
        else list(rows)
    )
    groups = sorted({r.loso_group_key for r in filtered})
    if len(groups) < 2:
        return []

    folds: list[tuple[list[CohortRow], list[CohortRow]]] = []
    for held_out in groups:
        test_rows = [r for r in filtered if r.loso_group_key == held_out]
        train_rows = [r for r in filtered if r.loso_group_key != held_out]

        train_donors = {r.donor_group_id for r in train_rows}
        test_donors = {r.donor_group_id for r in test_rows}
        donor_overlap = train_donors & test_donors
        if donor_overlap:
            raise ValueError(
                f"LOSO donor leakage on held_out={held_out!r}: overlapping donors {sorted(donor_overlap)}"
            )

        train_fams = {r.family_group_id for r in train_rows if r.family_group_id not in ("", "NONE")}
        test_fams = {r.family_group_id for r in test_rows if r.family_group_id not in ("", "NONE")}
        fam_overlap = train_fams & test_fams
        if fam_overlap:
            raise ValueError(
                f"LOSO family leakage on held_out={held_out!r}: overlapping families {sorted(fam_overlap)}"
            )

        folds.append((train_rows, test_rows))
    return folds


def record_pod_completed(ledger: CheckpointLedger, pod_id: str) -> None:
    """Record a durable COMPLETED marker for pod_id in CheckpointLedger."""
    if pod_id not in VALID_PODS:
        raise ValueError(f"Invalid pod_id {pod_id!r}")
    ledger.record({"key": f"pod:{pod_id}:completed", "pod_id": pod_id, "phase": "COMPLETED", "status": "COMPLETED"})


def record_pod_harvested(ledger: CheckpointLedger, pod_id: str) -> None:
    """Record a durable HARVESTED marker for pod_id in CheckpointLedger."""
    if pod_id not in VALID_PODS:
        raise ValueError(f"Invalid pod_id {pod_id!r}")
    ledger.record({"key": f"pod:{pod_id}:harvested", "pod_id": pod_id, "phase": "HARVESTED", "status": "HARVESTED"})


def is_pod_completed_and_harvested(ledger: CheckpointLedger, pod_id: str) -> bool:
    """Return True iff ledger records BOTH COMPLETED and HARVESTED for pod_id."""
    completed = False
    harvested = False
    _neg_statuses = {"failed", "fail", "error", "running", "pending", "aborted", "cancelled", "false"}

    for entry in ledger.load_entries():
        entry_pod = entry.get("pod_id")
        entry_key = str(entry.get("key") or "")
        matches_pod = entry_pod == pod_id or entry_key in {
            pod_id,
            f"pod:{pod_id}",
            f"pod:{pod_id}:completed",
            f"pod:{pod_id}:harvested",
            f"{pod_id}:COMPLETED",
            f"{pod_id}:HARVESTED",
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
            completed = status_raw not in _neg_statuses

        if "harvested" in entry and entry["harvested"] is not None:
            harvested = bool(entry["harvested"])
        elif (
            phase_raw == "HARVESTED"
            or status_raw == "harvested"
            or state_raw in {"HARVESTED", "COMPLETED_AND_HARVESTED"}
            or entry_key.lower() == f"pod:{pod_id.lower()}:harvested"
        ):
            harvested = status_raw not in _neg_statuses

    return completed and harvested


def _resolve_drive_archive_active(
    drive_archive: DriveArchiveMode,
    *,
    study_root: Path,
    rclone_remote: str,
    rclone_config: Path | str | None = None,
    context: str,
) -> bool:
    if drive_archive not in VALID_DRIVE_ARCHIVE_MODES:
        raise ValueError(
            f"Invalid drive_archive mode {drive_archive!r}; expected one of 'auto', 'on', 'off', 'restore-only'"
        )
    if drive_archive == "off":
        return False
    configured = is_rclone_remote_configured(
        rclone_remote,
        cache_dir=study_root,
        rclone_config=rclone_config,
    )
    if drive_archive in ("on", "restore-only") and not configured:
        conf_path = resolve_rclone_config_path(study_root, rclone_config)
        raise RuntimeError(
            f"{context}: drive_archive={drive_archive!r} requires configured rclone remote {rclone_remote!r} in {conf_path}"
        )
    return configured


def _is_staged_dest_ready(dest_path: Path) -> bool:
    """Return True iff `dest_path` exists on disk as a valid symlink target or non-empty file."""
    try:
        if dest_path.is_symlink():
            return dest_path.exists()
        return dest_path.is_file() and dest_path.stat().st_size > 0
    except OSError:
        return False


def _extract_hpc_subcohort_token(item_id: str) -> str | None:
    m = _HPC_SUBCOHORT_RE.search(item_id.strip())
    return m.group(1).replace("-", "").lower() if m else None


def _is_normal_alignment_item_id(item_id: str) -> bool:
    return (
        any(tok in item_id for tok in _NORMAL_ITEM_TOKENS)
        or item_id.endswith(("_N", "Normal"))
        or bool(_NORMAL_TIMEPOINT_RE.search(item_id))
        or bool(_TIN_NORMAL_RE.search(item_id))
    )


def _match_tumor_normal_pairs(
    tumors: Sequence[tuple[Mapping[str, Any], Path]],
    normals: Sequence[tuple[Mapping[str, Any], Path]],
    default_ref: str,
) -> list[tuple[Mapping[str, Any], Path, Mapping[str, Any] | None, Path | None, str]]:
    """
    Shared deterministic Tumor/Normal pairing matcher used by both `cohort_stager`
    and `caller_arms`:
    - Case 1 (1 tumor x >=2 same-ref normals, e.g. HPC-6a / HPC-6b TiN): pair the
      tumor against EVERY matching normal ordered deterministically by normal ID.
    - Case 2 (standard 1:1 or N:M cohorts): match by `_extract_tn_pair_key()`, map
      unpaired `_T1h` fixation timepoints (C14-D1) deterministically to `_N2h`, and
      block cross-subcohort positional fallback (`HPC-9c` vs `HPC-9b`).
    """
    pairs: list[tuple[Mapping[str, Any], Path, Mapping[str, Any] | None, Path | None, str]] = []
    if len(tumors) == 1:
        t_it, t_p = tumors[0]
        t_id = str(t_it.get("id") or "")
        t_ref = str(t_it.get("ref_fasta_id") or default_ref).strip()
        matching_n = [
            n
            for n in normals
            if (n_ref := str(n[0].get("ref_fasta_id") or default_ref).strip())
            and t_ref
            and n_ref == t_ref
        ]
        t_hpc = _extract_hpc_subcohort_token(t_id)
        if t_hpc is not None:
            matching_n = [
                n
                for n in matching_n
                if (n_hpc := _extract_hpc_subcohort_token(str(n[0].get("id") or ""))) is None
                or n_hpc == t_hpc
            ]
        eff_ref = t_ref or default_ref
        if len(matching_n) >= 2:
            for n_it, n_p in sorted(matching_n, key=lambda n: str(n[0].get("id") or "")):
                pairs.append((t_it, t_p, n_it, n_p, eff_ref))
            return pairs

    for idx, (t_it, t_p) in enumerate(tumors):
        t_id = str(t_it.get("id") or "")
        t_ref = str(t_it.get("ref_fasta_id") or default_ref).strip()
        matching_n = [
            n
            for n in normals
            if (n_ref := str(n[0].get("ref_fasta_id") or default_ref).strip())
            and t_ref
            and n_ref == t_ref
        ]
        eff_ref = t_ref or default_ref
        if not matching_n:
            pairs.append((t_it, t_p, None, None, eff_ref))
            continue

        t_key = _extract_tn_pair_key(t_id)
        keyed_n = [n for n in matching_n if _extract_tn_pair_key(str(n[0].get("id") or "")) == t_key]
        if keyed_n:
            n_it, n_p = keyed_n[0]
            pairs.append((t_it, t_p, n_it, n_p, eff_ref))
            continue

        if re.search(r"_T1h(?=_|$)", t_id, re.IGNORECASE):
            fallback_key = t_key.replace("_role_1h", "_role_2h")
            keyed_2h = [
                n for n in matching_n if _extract_tn_pair_key(str(n[0].get("id") or "")) == fallback_key
            ]
            if keyed_2h:
                n_it, n_p = keyed_2h[0]
                pairs.append((t_it, t_p, n_it, n_p, eff_ref))
                continue

        t_hpc = _extract_hpc_subcohort_token(t_id)
        guarded_n = (
            [
                n
                for n in matching_n
                if (n_hpc := _extract_hpc_subcohort_token(str(n[0].get("id") or ""))) is None
                or n_hpc == t_hpc
            ]
            if t_hpc is not None
            else matching_n
        )
        if guarded_n:
            n_it, n_p = guarded_n[min(idx, len(guarded_n) - 1)]
            pairs.append((t_it, t_p, n_it, n_p, eff_ref))
        else:
            pairs.append((t_it, t_p, None, None, eff_ref))
    return pairs


def assess_pod_cohort_readiness(
    pod_id: str,
    prestage_dir: Path,
    manifest: Mapping[str, Any],
    *,
    claims_matrix_path: Path | str = DEFAULT_CLAIMS_MATRIX,
) -> dict[str, Any]:
    """
    Evaluate on-disk readiness of every manifest item and cohort calling unit/pair for `pod_id`:
    - Paired somatic cohorts (`_PAIRED_SOMATIC_DATASETS`) require BOTH tumor and matched
      same-`ref_fasta_id` normal alignments to be staged on disk before counting as runnable
      (a lone staged normal whose tumor failed materialization is NOT runnable).
    - Single-sample cohorts count as runnable when >= 1 alignment unit is staged on disk.
    """
    all_items = [dict(it) for it in (manifest.get("items") or []) if isinstance(it, Mapping)]
    pod_items = [it for it in all_items if str(it.get("pod_id") or "") == pod_id]

    staged_item_ids: list[str] = []
    missing_item_ids: list[str] = []
    for it in pod_items:
        dest_raw = str(it.get("dest") or "").strip()
        iid = str(it.get("id") or dest_raw)
        if not dest_raw:
            continue
        dest_p = _resolve_dest_lexical(dest_raw, prestage_dir)
        if _is_staged_dest_ready(dest_p):
            staged_item_ids.append(iid)
        else:
            missing_item_ids.append(iid)

    if pod_id == "P0" or pod_id not in VALID_PODS:
        return {
            "pod_id": pod_id,
            "staged_item_ids": staged_item_ids,
            "missing_item_ids": missing_item_ids,
            "ready_cohorts": [],
            "missing_cohorts": [],
            "ready_unit_ids": [],
            "missing_unit_ids": [],
        }

    target_key = pod_sort_key(pod_id)
    active_items = [
        it
        for it in all_items
        if str(it.get("pod_id") or "") in VALID_PODS
        and str(it.get("retain_until_pod") or it.get("pod_id") or "") in VALID_PODS
        and pod_sort_key(str(it["pod_id"]))
        <= target_key
        <= pod_sort_key(str(it.get("retain_until_pod") or it["pod_id"]))
    ]
    active_mf = {"items": active_items}

    cohort_groups: list[tuple[str, tuple[str, ...], list[dict[str, Any]]]] = []
    covered_pod_item_ids: set[str] = set()
    matrix_p = Path(claims_matrix_path)
    if matrix_p.is_file():
        for cohort in load_claims_matrix(matrix_p):
            if pod_id not in cohort.pod_ids and pod_id not in cohort.retain_until_pods:
                continue
            owned = resolve_cohort_items(cohort, active_mf)
            if not any(str(it.get("pod_id") or "") == pod_id for it in owned):
                continue
            resolved = resolve_cohort_calling_items(
                cohort, active_mf, partner_source_items=all_items
            )
            for it in owned:
                if str(it.get("pod_id") or "") == pod_id and it.get("id"):
                    covered_pod_item_ids.add(str(it["id"]))
            cohort_groups.append((cohort.dataset_id, cohort.ref_fasta_ids, resolved))

    # Fallback grouping for synthetic unit-test manifests not mapped to claims_72_matrix.tsv pod_ids
    unmatched_by_ds: dict[str, list[dict[str, Any]]] = {}
    for it in pod_items:
        iid = str(it.get("id") or "")
        if iid and iid in covered_pod_item_ids:
            continue
        ds_id = str(it.get("dataset_id") or pod_id)
        unmatched_by_ds.setdefault(ds_id, []).append(it)
    for ds_id, ds_items in unmatched_by_ds.items():
        refs = tuple(dict.fromkeys(str(x.get("ref_fasta_id") or "GRCh38.d1.vd1") for x in ds_items))
        cohort_groups.append((ds_id, refs, ds_items))

    ready_cohorts: list[str] = []
    missing_cohorts: list[str] = []
    ready_unit_ids: list[str] = []
    missing_unit_ids: list[str] = []

    for ds_id, ref_ids, group_items in cohort_groups:
        aln_entries: list[tuple[dict[str, Any], Path]] = []
        aux_entries: list[tuple[dict[str, Any], Path]] = []
        for it in group_items:
            dest_raw = str(it.get("dest") or "").strip()
            bam_explicit = str(it.get("bam_path") or "").strip()
            if bam_explicit:
                aln_entries.append((it, Path(bam_explicit)))
            elif dest_raw.endswith((".cram", ".bam")):
                aln_entries.append((it, _resolve_dest_lexical(dest_raw, prestage_dir)))
            elif dest_raw and str(it.get("pod_id") or "") == pod_id:
                aux_entries.append((it, _resolve_dest_lexical(dest_raw, prestage_dir)))

        if not aln_entries:
            if aux_entries and all(_is_staged_dest_ready(p) for _it, p in aux_entries):
                ready_cohorts.append(ds_id)
            elif aux_entries:
                missing_cohorts.append(ds_id)
            continue

        cohort_ready_units: list[str] = []
        cohort_missing_units: list[str] = []
        is_paired = ds_id in _PAIRED_SOMATIC_DATASETS

        if is_paired:
            tumors = [(it, p) for it, p in aln_entries if not _is_normal_alignment_item_id(str(it.get("id") or ""))]
            normals = [(it, p) for it, p in aln_entries if _is_normal_alignment_item_id(str(it.get("id") or ""))]
            if tumors and normals:
                default_ref = ref_ids[0] if len(ref_ids) == 1 else ""
                for t_it, t_p, n_it, n_p, _eff_ref in _match_tumor_normal_pairs(
                    tumors, normals, default_ref
                ):
                    if n_it is not None and n_p is not None:
                        uid = f"{t_it.get('id', 'T')}_vs_{n_it.get('id', 'N')}"
                        if _is_staged_dest_ready(t_p) and _is_staged_dest_ready(n_p):
                            cohort_ready_units.append(uid)
                        else:
                            cohort_missing_units.append(uid)
                    else:
                        uid = str(t_it.get("id") or t_p.stem)
                        if _is_staged_dest_ready(t_p):
                            cohort_ready_units.append(uid)
                        else:
                            cohort_missing_units.append(uid)
            elif tumors and not normals:
                # Synthetic single-tumor test slice without normal declared in manifest
                for t_it, t_p in tumors:
                    uid = str(t_it.get("id") or t_p.stem)
                    if _is_staged_dest_ready(t_p):
                        cohort_ready_units.append(uid)
                    else:
                        cohort_missing_units.append(uid)
            else:
                # Only normal(s) declared without any tumor: never runnable on its own
                for n_it, n_p in normals:
                    cohort_missing_units.append(str(n_it.get("id") or n_p.stem))
        else:
            for it, p in aln_entries:
                uid = str(it.get("id") or p.stem)
                if _is_staged_dest_ready(p):
                    cohort_ready_units.append(uid)
                else:
                    cohort_missing_units.append(uid)

        ready_unit_ids.extend(cohort_ready_units)
        missing_unit_ids.extend(cohort_missing_units)
        if cohort_ready_units and ds_id not in ready_cohorts:
            ready_cohorts.append(ds_id)
        if cohort_missing_units and ds_id not in missing_cohorts:
            missing_cohorts.append(ds_id)

    return {
        "pod_id": pod_id,
        "staged_item_ids": staged_item_ids,
        "missing_item_ids": missing_item_ids,
        "ready_cohorts": ready_cohorts,
        "missing_cohorts": missing_cohorts,
        "ready_unit_ids": ready_unit_ids,
        "missing_unit_ids": missing_unit_ids,
    }


def _record_partial_pod_materialization(
    study_root: Path,
    payload: Mapping[str, Any],
) -> None:
    """Append a structured JSONL receipt under `<study_root>/logs/partial_pod_materialization.jsonl`."""
    try:
        logs_dir = validate_media_backups_path(study_root / "logs", label="partial_pod_logs_dir")
        logs_dir.mkdir(parents=True, exist_ok=True)
        receipt_p = logs_dir / "partial_pod_materialization.jsonl"
        with open(receipt_p, "a", encoding="utf-8") as fh:
            fh.write(json.dumps(dict(payload), sort_keys=True) + "\n")
    except OSError:
        pass


def materialize_pod(
    pod_id: str,
    cache_dir: Path | str,
    manifest_path: Path = DEFAULT_MANIFEST,
    dry_run: bool = False,
    lock_held: bool = False,
    drive_archive: DriveArchiveMode = "off",
    rclone_remote: str = DEFAULT_RCLONE_REMOTE,
    *,
    remote_prefix: str = DEFAULT_REMOTE_PREFIX,
    rclone_config: Path | str | None = None,
    rclone_bin: str | None = None,
    qos_probe_fn: Callable[[], MediaQoSSnapshot] | None = None,
    ignore_blackout: bool = False,
    min_free_gb: int | None = None,
    claims_matrix_path: Path | str = DEFAULT_CLAIMS_MATRIX,
) -> PodManifest:
    """
    Validate pod_id in VALID_PODS and <= 506 GiB active footprint.
    When dry_run=False and drive_archive is active ('on', 'restore-only', or 'auto' with
    configured remote), attempts Drive-first restore of missing P0 prepped references/indexes
    and pod prepped items before falling back to plane0_conveyor.run_conveyor_worker(..., pods=[pod_id]).
    """
    if pod_id not in VALID_PODS:
        raise ValueError(f"Invalid pod_id {pod_id!r}; expected one of {sorted(VALID_PODS, key=pod_sort_key)}")
    if drive_archive not in VALID_DRIVE_ARCHIVE_MODES:
        raise ValueError(
            f"Invalid drive_archive mode {drive_archive!r}; expected one of 'auto', 'on', 'off', 'restore-only'"
        )
    if min_free_gb is not None and int(min_free_gb) < 0:
        raise ValueError(f"min_free_gb must be >= 0 when specified, got {min_free_gb!r}")

    study_root, prestage_dir = resolve_cache_paths(cache_dir)
    manifest = json.loads(Path(manifest_path).read_text(encoding="utf-8"))

    active_bytes = compute_pod_footprint_bytes(manifest, pod_id)
    if active_bytes > MAX_SUBPOD_ACTIVE_BYTES:
        raise ValueError(
            f"Pod {pod_id} active footprint {active_bytes / (1024**3):.2f} GiB exceeds 506 GiB limit"
        )
    if pod_id != "P0":
        peak_bytes = compute_pod_peak_bytes(manifest, pod_id)
        if peak_bytes > MAX_SUBPOD_ACTIVE_BYTES:
            raise ValueError(
                f"Pod {pod_id} peak footprint {peak_bytes / (1024**3):.2f} GiB exceeds 506 GiB limit"
            )

    all_items = manifest.get("items") or []
    pod_items = [dict(it) for it in all_items if it.get("pod_id") == pod_id]
    total_bytes = sum(
        max(0, int(it.get("est_dest_bytes") or 0))
        for it in pod_items
        if it.get("transform_recipe") != "INPLACE_SYMLINK"
    )
    staged_paths = [
        _resolve_dest_lexical(str(it["dest"]), prestage_dir) for it in pod_items if it.get("dest")
    ]

    if dry_run:
        return PodManifest(
            pod_id=pod_id,
            items=pod_items,
            total_bytes=total_bytes,
            active_bytes=active_bytes,
            staged_paths=staged_paths,
            dry_run=True,
        )

    drive_active = _resolve_drive_archive_active(
        drive_archive,
        study_root=study_root,
        rclone_remote=rclone_remote,
        rclone_config=rclone_config,
        context=f"materialize_pod({pod_id})",
    )

    partial_readiness: dict[str, Any] | None = None

    def _run_conveyor_fallback(*, p0_ok: bool, worker_lock_held: bool) -> None:
        nonlocal partial_readiness
        prebake_pods = set(manifest.get("prebake_pods") or ["P0", "P1"])
        all_present = bool(staged_paths) and all(p.exists() or p.is_symlink() for p in staged_paths)
        if pod_id in prebake_pods and all_present and p0_ok:
            with acquire_study_compute_lock(study_root, stop_plane0=False, lock_held=worker_lock_held):
                ok, report = verify_manifest_and_cache(
                    study_root,
                    manifest_path=Path(manifest_path),
                    allow_partial_matrix=True,
                    require_all_staged=False,
                )
                if not ok:
                    raise RuntimeError(f"Pre-baked pod {pod_id} failed verification: {report.get('errors')}")
        else:
            fallback_pods = ["P0", pod_id] if (not p0_ok and pod_id != "P0") else [pod_id]
            worker_kwargs: dict[str, Any] = {}
            accepts_ib = _accepts_kwarg(run_conveyor_worker, "ignore_blackout")
            accepts_mf = _accepts_kwarg(run_conveyor_worker, "min_free_gb")
            if accepts_ib and ignore_blackout:
                worker_kwargs["ignore_blackout"] = True
            if accepts_mf and min_free_gb is not None:
                worker_kwargs["min_free_gb"] = int(min_free_gb)

            eff_manifest_path = Path(manifest_path)
            tmp_manifest: Path | None = None
            need_manifest_override = (min_free_gb is not None and not accepts_mf) or (
                ignore_blackout and not accepts_ib
            )
            if need_manifest_override:
                overridden = dict(manifest)
                if min_free_gb is not None:
                    overridden["min_free_gb"] = float(min_free_gb)
                if ignore_blackout:
                    overridden.pop("blackout_window_local", None)
                tmp_dir = validate_media_backups_path(study_root / "tmp", label="manifest_override_tmp")
                tmp_dir.mkdir(parents=True, exist_ok=True)
                tmp_manifest = tmp_dir / f".manifest_override_{pod_id}_{os.getpid()}_{secrets.token_hex(4)}.json"
                tmp_manifest.write_text(json.dumps(overridden) + "\n", encoding="utf-8")
                eff_manifest_path = tmp_manifest

            prev_skip = os.environ.get("SKIP_BLACKOUT")
            try:
                if ignore_blackout and not accepts_ib:
                    os.environ["SKIP_BLACKOUT"] = "1"
                res = run_conveyor_worker(
                    cache_dir=study_root,
                    manifest_path=eff_manifest_path,
                    pods=fallback_pods,
                    lock_held=worker_lock_held,
                    qos_probe_fn=qos_probe_fn,
                    **worker_kwargs,
                )
            finally:
                if ignore_blackout and not accepts_ib:
                    if prev_skip is None:
                        os.environ.pop("SKIP_BLACKOUT", None)
                    else:
                        os.environ["SKIP_BLACKOUT"] = prev_skip
                if tmp_manifest is not None:
                    tmp_manifest.unlink(missing_ok=True)
            if res.get("reload_requested") or res.get("state") == "RELOAD_REQUESTED":
                raise RuntimeError(
                    f"Conveyor exited early with RELOAD_REQUESTED while materializing pod {pod_id}: {res}"
                )
            failed_n = int(res.get("failed") or 0)
            if failed_n > 0:
                if pod_id == "P0":
                    raise RuntimeError(f"Conveyor failed materializing pod {pod_id}: {res}")
                readiness = assess_pod_cohort_readiness(
                    pod_id,
                    prestage_dir,
                    manifest,
                    claims_matrix_path=claims_matrix_path,
                )
                if not readiness["ready_cohorts"]:
                    raise RuntimeError(
                        f"Conveyor failed materializing pod {pod_id} "
                        f"(0 runnable cohorts ready on disk; missing_cohorts={readiness['missing_cohorts']}, "
                        f"missing_items={readiness['missing_item_ids']}): {res}"
                    )
                warn_payload = {
                    "event": "PARTIAL_POD_MATERIALIZATION",
                    "pod_id": pod_id,
                    "conveyor_failed_count": failed_n,
                    "ready_cohorts": readiness["ready_cohorts"],
                    "ready_unit_ids": readiness["ready_unit_ids"],
                    "missing_cohorts": readiness["missing_cohorts"],
                    "missing_unit_ids": readiness["missing_unit_ids"],
                    "missing_item_ids": readiness["missing_item_ids"],
                }
                _LOGGER.warning(
                    "Pod %s partially materialized (%d runnable cohort(s) ready on disk: %s; "
                    "missing_cohorts=%s; missing_items=%s): %s",
                    pod_id,
                    len(readiness["ready_cohorts"]),
                    readiness["ready_cohorts"],
                    readiness["missing_cohorts"],
                    readiness["missing_item_ids"],
                    json.dumps(warn_payload, sort_keys=True),
                )
                _record_partial_pod_materialization(study_root, warn_payload)
                partial_readiness = readiness

    if drive_active:
        restore_extra: dict[str, Any] = {}
        if _accepts_kwarg(restore_pod_items_from_drive, "ignore_blackout"):
            restore_extra["ignore_blackout"] = bool(ignore_blackout)
        with acquire_study_compute_lock(study_root, stop_plane0=False, lock_held=lock_held):
            drive_satisfied_all = False
            p0_ok = True
            if pod_id != "P0":
                p0_prepped = [
                    dict(it)
                    for it in all_items
                    if str(it.get("pod_id") or "") == "P0" and requires_any_prep(it)
                ]
                if p0_prepped:
                    p0_res = restore_pod_items_from_drive(
                        pod_id="P0",
                        items=p0_prepped,
                        cache_dir=study_root,
                        manifest_path=Path(manifest_path),
                        remote=rclone_remote,
                        remote_prefix=remote_prefix,
                        rclone_config=rclone_config,
                        rclone_bin=rclone_bin,
                        qos_probe_fn=qos_probe_fn,
                        **restore_extra,
                    )
                    if drive_archive in ("on", "restore-only") and p0_res.get("failed"):
                        raise RuntimeError(
                            f"Drive restore failed for P0 prepped reference(s) while materializing {pod_id}: "
                            f"{p0_res['failed']}"
                        )
                    p0_ok = not p0_res.get("missing_on_remote") and not p0_res.get("failed")

            pod_prepped = [it for it in pod_items if requires_any_prep(it)]
            pod_res: dict[str, Any] | None = None
            if pod_prepped:
                pod_res = restore_pod_items_from_drive(
                    pod_id=pod_id,
                    items=pod_prepped,
                    cache_dir=study_root,
                    manifest_path=Path(manifest_path),
                    remote=rclone_remote,
                    remote_prefix=remote_prefix,
                    rclone_config=rclone_config,
                    rclone_bin=rclone_bin,
                    qos_probe_fn=qos_probe_fn,
                    **restore_extra,
                )
                if drive_archive in ("on", "restore-only") and pod_res.get("failed"):
                    raise RuntimeError(f"Drive restore failed for pod {pod_id}: {pod_res['failed']}")

            prepped_ok = (not pod_prepped) or (
                pod_res is not None
                and not pod_res.get("missing_on_remote")
                and not pod_res.get("failed")
            )
            tier0_paths = [
                _resolve_dest_lexical(str(it["dest"]), prestage_dir)
                for it in pod_items
                if not requires_any_prep(it) and it.get("dest")
            ]
            if p0_ok and prepped_ok and bool(pod_items) and all(p.exists() or p.is_symlink() for p in tier0_paths):
                drive_satisfied_all = True

            if not drive_satisfied_all:
                _run_conveyor_fallback(p0_ok=p0_ok, worker_lock_held=True)
    else:
        _run_conveyor_fallback(p0_ok=True, worker_lock_held=lock_held)

    return PodManifest(
        pod_id=pod_id,
        items=pod_items,
        total_bytes=total_bytes,
        active_bytes=active_bytes,
        staged_paths=staged_paths,
        dry_run=False,
        missing_item_ids=list(partial_readiness["missing_item_ids"]) if partial_readiness else [],
        ready_cohorts=list(partial_readiness["ready_cohorts"]) if partial_readiness else [],
        missing_cohorts=list(partial_readiness["missing_cohorts"]) if partial_readiness else [],
        partial_materialization=bool(partial_readiness and partial_readiness["missing_item_ids"]),
    )


def _sidecar_candidates(dest_path: Path) -> list[Path]:
    cands: list[Path] = [Path(f"{dest_path}{suf}") for suf in SIDECAR_SUFFIXES]
    if dest_path.suffix in {".bam", ".cram"}:
        alt_idx = dest_path.with_suffix(".bai" if dest_path.suffix == ".bam" else ".crai")
        if alt_idx not in cands:
            cands.append(alt_idx)
    return cands


def evict_pod(
    pod_id: str,
    cache_dir: Path | str,
    ledger: CheckpointLedger,
    manifest_path: Path = DEFAULT_MANIFEST,
    lock_held: bool = False,
    drive_archive: DriveArchiveMode = "off",
    rclone_remote: str = DEFAULT_RCLONE_REMOTE,
    *,
    remote_prefix: str = DEFAULT_REMOTE_PREFIX,
    rclone_config: Path | str | None = None,
    rclone_bin: str | None = None,
    quota_probe_fn: Callable[[], DriveQuotaInfo] | None = None,
    qos_probe_fn: Callable[[], MediaQoSSnapshot] | None = None,
    ignore_blackout: bool = False,
    min_free_gb: int | None = None,
) -> list[Path]:
    """
    Evict expired staged artifacts at pod_id under study_compute.lock:
    - Computes max(pod_sort_key(retain_until_pod)) per resolved dest path across the manifest.
    - Refuses eviction (RuntimeError) unless EVERY pod <= pod_id referencing that dest
      is recorded COMPLETED AND HARVESTED in ledger.
    - When drive_archive is active ('on', or 'auto' with configured remote), archives
      all `requires_any_prep(item)` artifacts before unlinking; when `drive_archive == "restore-only"`,
      skips re-uploading already-archived CRAMs to Drive; if `drive_archive == "on"`
      and any Tier-1 remote verification fails, raises RuntimeError with ZERO unlinks.
    - Never unlinks P0/PERMANENT items or INPLACE_SYMLINK targets (for symlinks, only unlinks
      the link itself if explicitly marked disposable_symlink=True, never following targets).
    - Sweeps cross-pod earlier items whose max_retain <= pod_id, unlinking files + sidecars.
    """
    if pod_id not in VALID_PODS:
        raise ValueError(f"Invalid pod_id {pod_id!r}")
    if drive_archive not in VALID_DRIVE_ARCHIVE_MODES:
        raise ValueError(
            f"Invalid drive_archive mode {drive_archive!r}; expected one of 'auto', 'on', 'off', 'restore-only'"
        )
    if min_free_gb is not None and int(min_free_gb) < 0:
        raise ValueError(f"min_free_gb must be >= 0 when specified, got {min_free_gb!r}")
    if pod_id == "P0":
        return []

    study_root, prestage_dir = resolve_cache_paths(cache_dir)
    manifest = json.loads(Path(manifest_path).read_text(encoding="utf-8"))
    target_key = pod_sort_key(pod_id)

    with acquire_study_compute_lock(study_root, stop_plane0=False, lock_held=lock_held):
        # Group all manifest items by lexical dest path inside prestage_dir
        by_dest: dict[Path, list[dict[str, Any]]] = {}
        for it in manifest.get("items") or []:
            dest_raw = it.get("dest")
            if not dest_raw:
                continue
            dest_path = _resolve_dest_lexical(str(dest_raw), prestage_dir)
            by_dest.setdefault(dest_path, []).append(it)

        eligible_dests: list[tuple[Path, bool, list[dict[str, Any]]]] = []
        missing_pods: dict[str, set[str]] = {}

        for dest_path, group in by_dest.items():
            # Protect P0 and PERMANENT items unconditionally
            if any(
                str(it.get("pod_id") or "") == "P0" or str(it.get("retain_until_pod") or "") == "PERMANENT"
                for it in group
            ):
                continue

            pod_keys = [pod_sort_key(str(it.get("pod_id") or "")) for it in group if it.get("pod_id") in VALID_PODS]
            ret_keys = [
                pod_sort_key(str(it.get("retain_until_pod") or it.get("pod_id") or ""))
                for it in group
                if str(it.get("retain_until_pod") or it.get("pod_id") or "") in VALID_PODS
            ]
            if not pod_keys or not ret_keys:
                continue

            min_pod_key = min(pod_keys)
            max_retain_key = max(ret_keys)
            if min_pod_key > target_key or max_retain_key > target_key:
                continue

            # Symlink protection: never follow target; only remove link if explicitly disposable
            is_sym_recipe = any(str(it.get("transform_recipe") or "") == "INPLACE_SYMLINK" for it in group)
            is_sym_on_disk = dest_path.is_symlink()
            if is_sym_recipe or is_sym_on_disk:
                all_disposable = all(bool(it.get("disposable_symlink")) for it in group)
                if not all_disposable:
                    continue

            # Every pod <= pod_id referencing this dest (staging pod + retention endpoint <= pod_id)
            ref_pods: set[str] = set()
            for it in group:
                p_start = str(it.get("pod_id") or "")
                p_end = str(it.get("retain_until_pod") or p_start)
                if p_start in VALID_PODS and pod_sort_key(p_start) <= target_key:
                    ref_pods.add(p_start)
                if p_end in VALID_PODS and pod_sort_key(p_end) <= target_key:
                    ref_pods.add(p_end)

            for rp in sorted(ref_pods, key=pod_sort_key):
                if not is_pod_completed_and_harvested(ledger, rp):
                    missing_pods.setdefault(rp, set()).add(str(dest_path))

            eligible_dests.append((dest_path, is_sym_recipe or is_sym_on_disk, group))

        # Fail closed BEFORE archiving or unlinking anything if any referencing pod is not COMPLETED && HARVESTED
        if missing_pods:
            details = "; ".join(
                f"{p} (not COMPLETED && HARVESTED for {len(paths)} dest(s))"
                for p, paths in sorted(missing_pods.items(), key=lambda kv: pod_sort_key(kv[0]))
            )
            raise RuntimeError(f"Refusing eviction at {pod_id}: {details}")

        drive_active = (
            False
            if drive_archive == "restore-only"
            else _resolve_drive_archive_active(
                drive_archive,
                study_root=study_root,
                rclone_remote=rclone_remote,
                rclone_config=rclone_config,
                context=f"Refusing eviction at {pod_id}",
            )
        )
        if drive_active:
            items_to_archive: list[dict[str, Any]] = []
            seen_item_keys: set[tuple[str, str]] = set()
            expected_tier1_ids: set[str] = set()
            for dest_path, is_disp_symlink, group in eligible_dests:
                if is_disp_symlink or not dest_path.exists() or dest_path.is_symlink():
                    continue
                for it in group:
                    tier = classify_item_prep_tier(it)
                    if tier <= 0:
                        continue
                    iid = str(it.get("id") or it.get("dest") or "")
                    dedupe_key = (iid, str(it.get("dest") or ""))
                    if dedupe_key in seen_item_keys:
                        continue
                    seen_item_keys.add(dedupe_key)
                    items_to_archive.append(dict(it))
                    if tier == 1:
                        expected_tier1_ids.add(iid)

            if items_to_archive:
                arch_res: dict[str, Any] | None = None
                archive_extra: dict[str, Any] = {}
                if _accepts_kwarg(archive_pod_items_to_drive, "ignore_blackout"):
                    archive_extra["ignore_blackout"] = bool(ignore_blackout)
                try:
                    arch_res = archive_pod_items_to_drive(
                        pod_id=pod_id,
                        items=items_to_archive,
                        cache_dir=study_root,
                        manifest_path=Path(manifest_path),
                        remote=rclone_remote,
                        remote_prefix=remote_prefix,
                        rclone_config=rclone_config,
                        rclone_bin=rclone_bin,
                        verify_remote=True,
                        quota_probe_fn=quota_probe_fn,
                        qos_probe_fn=qos_probe_fn,
                        **archive_extra,
                    )
                except Exception as exc:  # noqa: BLE001
                    if drive_archive == "on":
                        raise RuntimeError(
                            f"Refusing eviction at {pod_id}: Tier-1 Drive archive failed before unlink: {exc}"
                        ) from exc
                    _LOGGER.warning(
                        "Drive archive failed during evict_pod(%s) in drive_archive='auto' mode; "
                        "continuing eviction without remote backup: %s",
                        pod_id,
                        exc,
                    )

                if drive_archive == "on" and arch_res is not None:
                    t1_failed = [f for f in (arch_res.get("failed") or []) if int(f.get("tier", 1)) == 1]
                    t1_partial = [
                        p for p in (arch_res.get("skipped_partial") or []) if int(p.get("tier", 1)) == 1
                    ]
                    t1_cap = [
                        d for d in (arch_res.get("deferred_daily_cap") or []) if int(d.get("tier", 1)) == 1
                    ]
                    verified_t1_ids = {
                        str(rec.get("id") or "")
                        for rec in list(arch_res.get("archived") or [])
                        + list(arch_res.get("already_archived") or [])
                        if int(rec.get("tier", 1)) == 1 and rec.get("verified") is True
                    }
                    unverified_t1 = sorted(expected_tier1_ids - verified_t1_ids)
                    if (
                        int(arch_res.get("tier1_failed_count") or 0) > 0
                        or t1_failed
                        or t1_partial
                        or t1_cap
                        or unverified_t1
                    ):
                        raise RuntimeError(
                            f"Refusing eviction at {pod_id}: Tier-1 Drive remote verification failed "
                            f"(failed={t1_failed}, partial={t1_partial}, daily_cap={t1_cap}, "
                            f"unverified={unverified_t1}); 0 local files unlinked"
                        )

        evicted: list[Path] = []
        for dest_path, is_disp_symlink, _group in eligible_dests:
            # Verify parent containment strictly under /mnt/media_backups/ (never following leaf symlink)
            validate_media_backups_path(dest_path.parent, label="evict_parent")
            if is_disp_symlink:
                if dest_path.is_symlink():
                    dest_path.unlink()
                    evicted.append(dest_path)
                continue

            if dest_path.exists() and not dest_path.is_symlink():
                dest_path.unlink()
                evicted.append(dest_path)

            for sc in _sidecar_candidates(dest_path):
                if sc.exists() and not sc.is_symlink():
                    sc.unlink()
                    evicted.append(sc)

        return evicted


def validate_sq_m5_preflight(
    alignment_path: Path | str,
    expected_sq_md5: Mapping[str, str],
    env: Mapping[str, str] | None = None,
) -> None:
    """
    Pre-flight @SQ M5 header verification delegating directly to lib._conveyor.validate_cram_or_bam.
    Raises ValueError on empty expected_sq_md5, missing @SQ M5 tags, or contig M5 digest mismatch.
    """
    if not expected_sq_md5:
        raise ValueError("expected_sq_md5 must be non-empty for @SQ M5 preflight validation")
    ok, msg = validate_cram_or_bam(
        Path(alignment_path),
        expected_sq_md5=expected_sq_md5,
        env=env,
    )
    if not ok:
        raise ValueError(f"@SQ M5 preflight failed on {alignment_path}: {msg}")
