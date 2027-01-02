#!/usr/bin/env python3
"""
Red-Green TDD suite for Task A2:
- config/claims_72_matrix.tsv (72 unique primary cohorts + 14 companion HPC splits)
- lib/cohort_stager.py (matrix reconciliation, GIAB_AJ_TRIO LOSO, <=506 GiB footprint,
  materialize_pod, COMPLETED&&HARVESTED evict_pod, @SQ M5 preflight)
- lib/caller_arms.py (BED8/-a/-sp guard, WGS INFO/END & -R/-z guards, --tbi/--csi
  suppression, no --pass-only, =-attached flags, L0 same-FASTA join, live MRE11a.bam run)

Strict Isolation:
- Never touches live Plane 0 (vardictrust-plane0-conveyor / pid=564042) or live study_compute.lock.
- Uses real VarDictJava integration BAMs and FASTAs (zero synthetic reads).
- Writes all temporary test artifacts strictly under /mnt/media_backups/vardictrust-clinical-v2-study-cache/tmp.
"""

from __future__ import annotations

import dataclasses
import datetime
import json
import os
import pathlib
import subprocess
import uuid
from unittest import mock

import pytest

STUDY_DIR = pathlib.Path(__file__).resolve().parent.parent
REPO_ROOT = STUDY_DIR.parent.parent
STUDY_CACHE_DIR = pathlib.Path("/mnt/media_backups/vardictrust-clinical-v2-study-cache")
READONLY_BIN = pathlib.Path("/mnt/media_backups/VarDictRust/target/release/vardictrust")
MANIFEST_PATH = STUDY_DIR / "config" / "plane0_pods_manifest.json"
MATRIX_PATH = STUDY_DIR / "config" / "claims_72_matrix.tsv"
MOESM10_BED = STUDY_DIR / "config" / "truth" / "c06d4_prjna754686_moesm10_grch38.bed"
S7_BED = REPO_ROOT / "harness" / "slices" / "s7.bed"
VJ_BAMS_DIR = (
    REPO_ROOT
    / "VarDictJava"
    / "src"
    / "test"
    / "resources"
    / "com"
    / "astrazeneca"
    / "vardict"
    / "integrationtests"
)
VJ_FASTAS_DIR = REPO_ROOT / "VarDictJava" / "testdata" / "fastas"

from lib import _conveyor  # noqa: E402
from lib.resource_governor import CheckpointLedger  # noqa: E402

# Targets under test (Red phase fails before implementation exists)
from lib.cohort_stager import (  # noqa: E402
    MAX_SUBPOD_ACTIVE_BYTES,
    CohortRow,
    PodManifest,
    compute_pod_footprint_bytes,
    evict_pod,
    iter_loso_donor_folds,
    load_claims_matrix,
    materialize_pod,
    reconcile_matrix_with_manifest,
    record_pod_completed,
    record_pod_harvested,
    resolve_cohort_items,
    validate_sq_m5_preflight,
)
from lib.caller_arms import (  # noqa: E402
    ArmInvocation,
    _validate_vardictrust_argv,
    build_arm_invocations,
    build_l0_multibam_invocation,
    resolve_vardictrust_mode,
    validate_bed8_for_amplicon,
)


@pytest.fixture
def media_tmp_cache(tmp_path: pathlib.Path) -> pathlib.Path:
    """Return an isolated temp cache strictly under /mnt/media_backups."""
    resolved = tmp_path.resolve()
    if str(resolved).startswith("/mnt/media_backups/"):
        cache = resolved / "study_cache"
        cache.mkdir(parents=True, exist_ok=True)
        return cache
    fallback = STUDY_CACHE_DIR / "tmp" / f"pytest_a2_{uuid.uuid4().hex[:10]}"
    fallback.mkdir(parents=True, exist_ok=True)
    return fallback


@pytest.fixture(scope="module")
def live_manifest() -> dict:
    return json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))


# ---------------------------------------------------------------------------
# 1. claims_72_matrix.tsv + reconciliation + <= 506 GiB sub-pod budgets
# ---------------------------------------------------------------------------


def test_matrix_72_unique_primaries_hpc_splits_reconciliation_and_506gib_budget(
    live_manifest: dict,
) -> None:
    rows = load_claims_matrix(MATRIX_PATH)
    assert all(isinstance(r, CohortRow) for r in rows)

    primaries = [r for r in rows if r.is_primary]
    companions = [r for r in rows if not r.is_primary]

    # Exact 72 primary rows C01-D1..C18-D4 with zero duplicate primary_library_key
    expected_72 = {f"C{c:02d}-D{d}" for c in range(1, 19) for d in range(1, 5)}
    assert len(primaries) == 72
    assert {r.dataset_id for r in primaries} == expected_72
    primary_keys = [r.primary_library_key for r in primaries]
    assert len(set(primary_keys)) == 72, "Duplicate primary_library_key across primary cohorts"
    assert all(k and k != "NONE" for k in primary_keys)

    # Exact 14 companion HPC split rows mapping to HPC-1..HPC-9
    expected_hpc_rows = {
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
    assert {r.dataset_id for r in companions} == expected_hpc_rows
    assert {r.manifest_dataset_id for r in companions} == {f"HPC-{i}" for i in range(1, 10)}

    # Ashkenazi Trio family_group_id invariant
    for r in rows:
        if r.donor_group_id in {"HG002", "HG003", "HG004"}:
            assert r.family_group_id == "GIAB_AJ_TRIO", (
                f"{r.dataset_id} ({r.donor_group_id}) must lock family_group_id=GIAB_AJ_TRIO"
            )

    # Stratum B1 blank_cohort_ref cross-references
    by_id = {r.dataset_id: r for r in rows}
    for cid in ("C06-D3", "C07-D2", "C13-D3", "C06-D2", "C13-D1", "C05-D1"):
        ref = by_id[cid].blank_cohort_ref
        assert ref and ref != "NONE", f"{cid} missing Stratum B1 blank_cohort_ref"

    # Multi-FASTA / multi-pin primary cohort C03-D1 summary
    assert set(by_id["C03-D1"].ref_fasta_id.split("|")) == {"GRCh38_GIABv3", "GRCh38.d1.vd1"}
    assert set(by_id["C03-D1"].retain_until_pod.split("|")) == {"P8a", "P10b"}

    # Full reconciliation with plane0_pods_manifest.json must produce zero errors
    errors = reconcile_matrix_with_manifest(rows, live_manifest)
    assert errors == [], f"Unexpected reconciliation errors: {errors}"

    # Every P1..P10b sub-pod active footprint <= 506 GiB
    active_pods = sorted(
        {
            str(it["pod_id"])
            for it in live_manifest["items"]
            if it.get("pod_id") not in (None, "P0")
        },
        key=_conveyor.pod_sort_key,
    )
    assert active_pods[0] == "P1"
    assert active_pods[-1] == "P10b"
    assert MAX_SUBPOD_ACTIVE_BYTES == 506 * (1024**3)
    for pod_id in active_pods:
        fp_bytes = compute_pod_footprint_bytes(live_manifest, pod_id)
        assert fp_bytes > 0
        assert fp_bytes <= MAX_SUBPOD_ACTIVE_BYTES, (
            f"Pod {pod_id} footprint {fp_bytes / 1024**3:.2f} GiB > 506 GiB"
        )

    # C06-D4 per-item resolution separates 10 PRJNA754686 SRRs onto MOESM10 4-col BED from 101 Wroclaw runs
    c06d4_items = resolve_cohort_items(by_id["C06-D4"], live_manifest)
    assert len(c06d4_items) == 111
    prjna_items = [
        it for it in c06d4_items if str(it.get("dest", "")).startswith("a1_cram/C06-D4_MPN_SRR154615")
    ]
    wroclaw_items = [it for it in c06d4_items if it not in prjna_items]
    assert len(prjna_items) == 10
    assert len(wroclaw_items) == 101
    for it in prjna_items:
        assert str(it.get("bed_path", "")).endswith("c06d4_prjna754686_moesm10_grch38.bed")
    for it in wroclaw_items:
        assert not str(it.get("bed_path", "")).endswith("c06d4_prjna754686_moesm10_grch38.bed")

    # Negative check: tampering with a row's pod_id triggers reconciliation failure
    bad_rows = list(rows)
    bad_rows[0] = CohortRow(**{**bad_rows[0].__dict__, "pod_id": "P9"})
    assert reconcile_matrix_with_manifest(bad_rows, live_manifest) != []


# ---------------------------------------------------------------------------
# 2. iter_loso_donor_folds locks GIAB_AJ_TRIO {HG002, HG003, HG004}
# ---------------------------------------------------------------------------


def test_iter_loso_donor_folds_never_splits_giab_aj_trio() -> None:
    rows = load_claims_matrix(MATRIX_PATH)
    trio_donors = {"HG002", "HG003", "HG004"}

    for uc in (None, "UC-1", "UC-2", "UC-10", "UC-14"):
        folds = iter_loso_donor_folds(rows, usecase_id=uc)
        assert len(folds) >= 2, f"Expected >=2 LOSO folds for usecase_id={uc}"
        seen_trio_test_fold = False
        for train_rows, test_rows in folds:
            assert train_rows and test_rows
            train_donors = {r.donor_group_id for r in train_rows}
            test_donors = {r.donor_group_id for r in test_rows}
            assert train_donors.isdisjoint(test_donors), (
                f"Donor overlap in LOSO fold ({uc}): {train_donors & test_donors}"
            )

            train_fams = {r.family_group_id for r in train_rows if r.family_group_id not in ("", "NONE")}
            test_fams = {r.family_group_id for r in test_rows if r.family_group_id not in ("", "NONE")}
            assert train_fams.isdisjoint(test_fams), (
                f"Family overlap in LOSO fold ({uc}): {train_fams & test_fams}"
            )

            # {HG002, HG003, HG004} must NEVER split across train/test
            in_train = bool(train_donors & trio_donors)
            in_test = bool(test_donors & trio_donors)
            assert not (in_train and in_test), f"GIAB_AJ_TRIO split across train/test in {uc}"
            if in_test:
                seen_trio_test_fold = True
                assert "GIAB_AJ_TRIO" in test_fams
        if uc is None:
            assert seen_trio_test_fold is True


# ---------------------------------------------------------------------------
# 3. validate_sq_m5_preflight on real VarDictJava integration BAMs
# ---------------------------------------------------------------------------


def test_validate_sq_m5_preflight_on_real_vardictjava_bams() -> None:
    bam_ns = VJ_BAMS_DIR / "Count-Depth-With-Ns.bam"
    bam_soobe = VJ_BAMS_DIR / "172T_S8.final.chr1_sliced_SOOBE.bam"
    bam_l861q = VJ_BAMS_DIR / "L861Q.bam"

    # Extract true @SQ M5 from headers via samtools-backed helper and assert preflight passes
    ns_m5 = _conveyor.extract_sq_m5_map(bam_ns)
    assert "chr1" in ns_m5
    validate_sq_m5_preflight(bam_ns, {"chr1": ns_m5["chr1"]})

    soobe_m5 = _conveyor.extract_sq_m5_map(bam_soobe)
    assert "1" in soobe_m5
    validate_sq_m5_preflight(bam_soobe, {"1": soobe_m5["1"]})

    # L861Q.bam has NO @SQ M5 tags -> must raise ValueError
    with pytest.raises(ValueError, match="M5"):
        validate_sq_m5_preflight(bam_l861q, {"chr1": ns_m5["chr1"]})

    # Mismatched M5 digest -> must raise ValueError
    wrong_digest = "0" * 32 if ns_m5["chr1"] != "0" * 32 else "f" * 32
    with pytest.raises(ValueError, match="mismatch"):
        validate_sq_m5_preflight(bam_ns, {"chr1": wrong_digest})


# ---------------------------------------------------------------------------
# 4. materialize_pod and evict_pod lifecycle & safety guards
# ---------------------------------------------------------------------------


def test_materialize_pod_dry_run_and_delegation(
    media_tmp_cache: pathlib.Path,
    live_manifest: dict,
) -> None:
    pm = materialize_pod("P3", media_tmp_cache, manifest_path=MANIFEST_PATH, dry_run=True)
    assert isinstance(pm, PodManifest)
    assert pm.pod_id == "P3"
    assert pm.dry_run is True
    assert len(pm.items) > 0
    assert pm.active_bytes <= MAX_SUBPOD_ACTIVE_BYTES
    assert len(pm.staged_paths) == len(pm.items)

    # Invalid pod rejected
    with pytest.raises(ValueError, match="pod_id"):
        materialize_pod("P99", media_tmp_cache, manifest_path=MANIFEST_PATH, dry_run=True)

    # Over-budget (> 506 GiB) synthetic manifest rejected
    over_manifest = {
        "schema_version": 2,
        "prebake_pods": ["P0", "P1"],
        "references": live_manifest["references"],
        "items": [
            {
                "id": "OVER_1",
                "dataset_id": "C01-D1",
                "pod_id": "P3",
                "retain_until_pod": "P3",
                "transform_recipe": "DIRECT_CRAM",
                "dest": "pods/P3/over.cram",
                "est_dest_bytes": 510 * (1024**3),
                "est_tmp_bytes": 0,
            }
        ],
    }
    over_path = media_tmp_cache / "tmp" / "over_manifest.json"
    over_path.parent.mkdir(parents=True, exist_ok=True)
    over_path.write_text(json.dumps(over_manifest), encoding="utf-8")
    with pytest.raises(ValueError, match="506"):
        materialize_pod("P3", media_tmp_cache, manifest_path=over_path, dry_run=True)

    # dry_run=False delegates directly to run_conveyor_worker(..., pods=[pod_id])
    mini_manifest = {
        "schema_version": 2,
        "prebake_pods": ["P0", "P1"],
        "references": live_manifest["references"],
        "items": [
            {
                "id": "P2_ITEM",
                "dataset_id": "C07-D4",
                "pod_id": "P2",
                "retain_until_pod": "P2",
                "transform_recipe": "DIRECT_CRAM",
                "dest": "pods/P2/item.cram",
                "est_dest_bytes": 1024,
                "est_tmp_bytes": 0,
            }
        ],
    }
    mini_path = media_tmp_cache / "tmp" / "mini_manifest.json"
    mini_path.write_text(json.dumps(mini_manifest), encoding="utf-8")

    with mock.patch("lib.cohort_stager.run_conveyor_worker") as mock_worker:
        mock_worker.return_value = {"state": "COMPLETED", "completed": 1, "skipped": 0, "failed": 0}
        pm_live = materialize_pod("P2", media_tmp_cache, manifest_path=mini_path, dry_run=False)
        assert pm_live.dry_run is False
        mock_worker.assert_called_once()
        _, kwargs = mock_worker.call_args
        assert kwargs["pods"] == ["P2"]
        assert kwargs["lock_held"] is False


def test_materialize_pod_lock_held_succeeds_while_study_compute_lock_is_held(
    tmp_path: pathlib.Path,
) -> None:
    """Regression test: materialize_pod(..., lock_held=True) must not self-deadlock on study_compute.lock."""
    resolved_tmp = tmp_path.resolve()
    assert str(resolved_tmp).startswith("/mnt/media_backups/"), (
        f"Expected tmp_path under /mnt/media_backups/, got {resolved_tmp}"
    )
    cache_dir = resolved_tmp / "lock_held_cache"
    cache_dir.mkdir(parents=True, exist_ok=True)

    # Pick a 1-minute blackout window guaranteed not to overlap current local time
    now = datetime.datetime.now()
    blk_window = (
        {"start": "12:00", "end": "12:01"} if now.hour == 0 else {"start": "00:00", "end": "00:01"}
    )
    mini_manifest = {
        "schema_version": 2,
        "prebake_pods": ["P0", "P1"],
        "min_free_gb": 0.1,
        "min_avail_mem_gb": 0.1,
        "blackout_window_local": blk_window,
        "references": {},
        "items": [
            {
                "id": "P2_LOCAL_SYMLINK",
                "dataset_id": "C05-D1",
                "pod_id": "P2",
                "retain_until_pod": "P2",
                "transform_recipe": "INPLACE_SYMLINK",
                "source_path": str(S7_BED),
                "dest": "pods/P2/s7.bed",
                "est_dest_bytes": 0,
                "est_tmp_bytes": 0,
                "est_duration_sec": 0,
            }
        ],
    }
    manifest_p = cache_dir / "tmp" / "lock_held_manifest.json"
    manifest_p.parent.mkdir(parents=True, exist_ok=True)
    manifest_p.write_text(json.dumps(mini_manifest), encoding="utf-8")

    lock_path = cache_dir / "study_compute.lock"
    orig_env = dict(os.environ)
    try:
        with _conveyor.SingleInstanceLock(lock_path):
            # Without lock_held=True, run_conveyor_worker must still fail fast with AlreadyRunningError
            with pytest.raises(_conveyor.AlreadyRunningError):
                materialize_pod(
                    "P2",
                    cache_dir,
                    manifest_path=manifest_p,
                    dry_run=False,
                    lock_held=False,
                )

            # With lock_held=True, materialize_pod succeeds without self-deadlock while lock is held
            pm = materialize_pod(
                "P2",
                cache_dir,
                manifest_path=manifest_p,
                dry_run=False,
                lock_held=True,
            )
            assert pm.pod_id == "P2"
            assert pm.dry_run is False
            staged_link = cache_dir / "prestage" / "pods" / "P2" / "s7.bed"
            assert staged_link.is_symlink()
            assert staged_link.resolve() == S7_BED.resolve()
    finally:
        os.environ.clear()
        os.environ.update(orig_env)


def test_evict_pod_guards_permanent_symlink_retain_and_cross_pod_sweep(
    media_tmp_cache: pathlib.Path,
) -> None:
    prestage = media_tmp_cache / "prestage"
    external_dir = media_tmp_cache / "external_g4_target"
    external_dir.mkdir(parents=True, exist_ok=True)
    g4_target = external_dir / "HG002.GRCh38.2x250.bam"
    g4_target.write_bytes(b"PROTECTED_G4_BAM")

    # Materialize files on disk inside isolated media_tmp_cache/prestage
    p0_file = prestage / "static" / "ref.fa"
    p0_file.parent.mkdir(parents=True, exist_ok=True)
    p0_file.write_bytes(b"P0_REF")

    p3_ephemeral = prestage / "pods" / "P3" / "ephem.cram"
    p3_ephemeral.parent.mkdir(parents=True, exist_ok=True)
    p3_ephemeral.write_bytes(b"P3_EPHEM")
    p3_ephem_crai = pathlib.Path(f"{p3_ephemeral}.crai")
    p3_ephem_crai.write_bytes(b"CRAI")

    p3_retained = prestage / "pods" / "P3" / "retained_to_p4a.cram"
    p3_retained.write_bytes(b"P3_RETAINED")
    p3_ret_crai = pathlib.Path(f"{p3_retained}.crai")
    p3_ret_crai.write_bytes(b"CRAI_RET")
    p3_ret_tbi = pathlib.Path(f"{p3_retained}.tbi")
    p3_ret_tbi.write_bytes(b"TBI_RET")

    p3_symlink = prestage / "pods" / "P3" / "inplace_g4.bam"
    p3_symlink.symlink_to(g4_target)

    p3_disp_symlink = prestage / "pods" / "P3" / "disposable_link.bam"
    p3_disp_symlink.symlink_to(g4_target)

    p4a_file = prestage / "pods" / "P4" / "p4a_item.cram"
    p4a_file.parent.mkdir(parents=True, exist_ok=True)
    p4a_file.write_bytes(b"P4A_ITEM")
    p4a_csi = pathlib.Path(f"{p4a_file}.csi")
    p4a_csi.write_bytes(b"CSI")

    mini_manifest = {
        "schema_version": 2,
        "prebake_pods": ["P0", "P1"],
        "references": {},
        "items": [
            {
                "id": "P0_REF",
                "dataset_id": "STATIC",
                "pod_id": "P0",
                "retain_until_pod": "PERMANENT",
                "transform_recipe": "STATIC_DOWNLOAD",
                "dest": "static/ref.fa",
                "est_dest_bytes": 6,
                "est_tmp_bytes": 0,
            },
            {
                "id": "P3_EPHEM",
                "dataset_id": "C11-D4",
                "pod_id": "P3",
                "retain_until_pod": "P3",
                "transform_recipe": "DIRECT_CRAM",
                "dest": "pods/P3/ephem.cram",
                "est_dest_bytes": 8,
                "est_tmp_bytes": 0,
            },
            {
                "id": "P3_RET",
                "dataset_id": "C01-D1",
                "pod_id": "P3",
                "retain_until_pod": "P4a",
                "transform_recipe": "DIRECT_CRAM",
                "dest": "pods/P3/retained_to_p4a.cram",
                "est_dest_bytes": 11,
                "est_tmp_bytes": 0,
            },
            {
                "id": "P3_SYM",
                "dataset_id": "C08-D4",
                "pod_id": "P3",
                "retain_until_pod": "P3",
                "transform_recipe": "INPLACE_SYMLINK",
                "dest": "pods/P3/inplace_g4.bam",
                "est_dest_bytes": 0,
                "est_tmp_bytes": 0,
            },
            {
                "id": "P3_DISP_SYM",
                "dataset_id": "C08-D4",
                "pod_id": "P3",
                "retain_until_pod": "P3",
                "transform_recipe": "INPLACE_SYMLINK",
                "disposable_symlink": True,
                "dest": "pods/P3/disposable_link.bam",
                "est_dest_bytes": 0,
                "est_tmp_bytes": 0,
            },
            {
                "id": "P4A_ITEM",
                "dataset_id": "C01-D3",
                "pod_id": "P4a",
                "retain_until_pod": "P4a",
                "transform_recipe": "DIRECT_CRAM",
                "dest": "pods/P4/p4a_item.cram",
                "est_dest_bytes": 8,
                "est_tmp_bytes": 0,
            },
        ],
    }
    manifest_p = media_tmp_cache / "tmp" / "evict_manifest.json"
    manifest_p.parent.mkdir(parents=True, exist_ok=True)
    manifest_p.write_text(json.dumps(mini_manifest), encoding="utf-8")

    ledger = CheckpointLedger(media_tmp_cache / "tmp" / "evict_ledger.jsonl")

    # 1. Refuse eviction before COMPLETED && HARVESTED
    with pytest.raises(RuntimeError, match="COMPLETED"):
        evict_pod("P3", media_tmp_cache, ledger, manifest_path=manifest_p)
    assert p3_ephemeral.exists()

    # 2. Only COMPLETED (not HARVESTED) -> still refuse!
    record_pod_completed(ledger, "P3")
    with pytest.raises(RuntimeError, match="HARVESTED"):
        evict_pod("P3", media_tmp_cache, ledger, manifest_path=manifest_p)
    assert p3_ephemeral.exists()

    # 3. Record HARVESTED for P3 -> evicts P3_EPHEM + sidecars and disposable link only
    record_pod_harvested(ledger, "P3")
    evicted_p3 = evict_pod("P3", media_tmp_cache, ledger, manifest_path=manifest_p)
    assert p3_ephemeral in evicted_p3
    assert p3_ephem_crai in evicted_p3
    assert not p3_ephemeral.exists()
    assert not p3_ephem_crai.exists()

    # Protected: P0/PERMANENT, retain_until_pod > P3, non-disposable INPLACE_SYMLINK, AND symlink target!
    assert p0_file.exists()
    assert p3_retained.exists()
    assert p3_ret_crai.exists()
    assert p3_symlink.is_symlink()
    assert not p3_disp_symlink.exists() and not p3_disp_symlink.is_symlink()
    assert g4_target.exists() and g4_target.read_bytes() == b"PROTECTED_G4_BAM"

    # 4. P4a before COMPLETED && HARVESTED -> refuses eviction of both P4a and cross-pod P3_RET
    with pytest.raises(RuntimeError):
        evict_pod("P4a", media_tmp_cache, ledger, manifest_path=manifest_p)
    assert p3_retained.exists()
    assert p4a_file.exists()

    # 5. Once P4a is COMPLETED && HARVESTED -> sweeps cross-pod P3_RET + sidecars AND P4a_ITEM + sidecars
    record_pod_completed(ledger, "P4a")
    record_pod_harvested(ledger, "P4a")
    evicted_p4a = evict_pod("P4a", media_tmp_cache, ledger, manifest_path=manifest_p)
    assert p3_retained in evicted_p4a
    assert p3_ret_crai in evicted_p4a
    assert p3_ret_tbi in evicted_p4a
    assert p4a_file in evicted_p4a
    assert p4a_csi in evicted_p4a
    assert not p3_retained.exists()
    assert not p3_ret_crai.exists()
    assert not p3_ret_tbi.exists()
    assert not p4a_file.exists()
    assert not p4a_csi.exists()
    assert p0_file.exists()
    assert g4_target.exists()


# ---------------------------------------------------------------------------
# 5. caller_arms.py CLI contracts, BED8 guard, L0 same-FASTA join, & live run
# ---------------------------------------------------------------------------


def test_validate_bed8_for_amplicon_accepts_s7_and_rejects_moesm10_and_malformed(
    media_tmp_cache: pathlib.Path,
) -> None:
    assert validate_bed8_for_amplicon(S7_BED) is True
    assert validate_bed8_for_amplicon(MOESM10_BED) is False

    bad_bed = media_tmp_cache / "tmp" / "bad_amp8.bed"
    bad_bed.parent.mkdir(parents=True, exist_ok=True)
    bad_bed.write_text("chr1\t100\t200\tAMP1\t0\t+\t190\t150\n", encoding="utf-8")
    assert validate_bed8_for_amplicon(bad_bed) is False

    out_of_bounds_bed = media_tmp_cache / "tmp" / "oob_amp8.bed"
    out_of_bounds_bed.write_text("chr1\t100\t200\tAMP1\t0\t+\t90\t180\n", encoding="utf-8")
    assert validate_bed8_for_amplicon(out_of_bounds_bed) is False


def test_build_arm_invocations_cli_guards_and_modalities(
    media_tmp_cache: pathlib.Path,
    live_manifest: dict,
) -> None:
    rows = {r.dataset_id: r for r in load_claims_matrix(MATRIX_PATH)}
    refs = live_manifest["references"]

    def assert_universal_vardictrust_invariants(invs: list[ArmInvocation]) -> None:
        vt_invs = [inv for inv in invs if inv.mode not in ("soc_published", "soc_local")]
        assert len(vt_invs) >= 2
        for inv in vt_invs:
            argv = inv.argv
            # Never pass --pass-only
            assert "--pass-only" not in argv
            assert "--vcfpass" not in argv
            # Always pass --stats-json <path>
            assert "--stats-json" in argv
            sj_idx = argv.index("--stats-json")
            assert sj_idx + 1 < len(argv) and argv[sj_idx + 1] == str(inv.stats_json_path)

            # =-attached flags never bare with space-separated values
            for eq_flag in ("--hotspot", "--orientation-bias", "--noise-model"):
                assert eq_flag not in argv, f"{inv.arm_id}: {eq_flag} must be =-attached, got {argv}"

            # -R forbids -z, -E, --no-end
            if "-R" in argv or "--region" in argv or any(t.startswith("--region=") for t in argv):
                assert "-z" not in argv and not any(t.startswith("-z=") for t in argv), (
                    f"{inv.arm_id}: -z forbidden with -R: {argv}"
                )
                assert "-E" not in argv and "--no-end" not in argv and "--noend" not in argv, (
                    f"{inv.arm_id}: -E/--no-end forbidden with -R: {argv}"
                )

            # Index flag invariants
            has_tbi = "--tbi" in argv or "--index" in argv
            has_csi = "--csi" in argv
            assert not (has_tbi and has_csi), f"{inv.arm_id}: simultaneous --tbi and --csi: {argv}"
            if any(f in argv for f in ("--emit-intermediate", "-i", "--splice", "-h", "--header", "-p")):
                assert not has_tbi and not has_csi, (
                    f"{inv.arm_id}: --tbi/--csi must be suppressed on intermediate/splice/header/pileup: {argv}"
                )
            if has_tbi or has_csi:
                assert "--output" in argv
                out_tok = argv[argv.index("--output") + 1]
                assert out_tok.endswith((".vcf.gz", ".bgz"))

    # (a) C06-D4 PRJNA754686 4-col MOESM10 BED routed WITHOUT -a / -sp / --preset amplicon
    c06d4_items = resolve_cohort_items(rows["C06-D4"], live_manifest)
    prjna_one = [
        it for it in c06d4_items if str(it.get("dest", "")).startswith("a1_cram/C06-D4_MPN_SRR154615")
    ][:1]
    invs_c06d4 = build_arm_invocations(
        rows["C06-D4"],
        prjna_one,
        READONLY_BIN,
        media_tmp_cache,
        refs,
        gate_g_bin=READONLY_BIN,
        gate_g_mask="0x3F",
        include_subarms=True,
    )
    assert_universal_vardictrust_invariants(invs_c06d4)
    for inv in invs_c06d4:
        if inv.mode in ("soc_published", "soc_local"):
            continue
        assert "-a" not in inv.argv and not any(t.startswith("-a=") for t in inv.argv)
        assert "-sp" not in inv.argv and "--amplicon-single-primer" not in inv.argv
        if "--preset" in inv.argv:
            assert inv.argv[inv.argv.index("--preset") + 1] != "amplicon"
    assert any(inv.arm_id == "Arm_B1_gateG" for inv in invs_c06d4)

    # (b) C08-D4 WGS SV: Arm A has NO -E, NO --no-end, NO -z with -R
    c08d4_items = resolve_cohort_items(rows["C08-D4"], live_manifest)
    invs_c08d4 = build_arm_invocations(
        rows["C08-D4"], c08d4_items, READONLY_BIN, media_tmp_cache, refs, include_subarms=True
    )
    assert_universal_vardictrust_invariants(invs_c08d4)
    arm_a_c08d4 = [inv for inv in invs_c08d4 if inv.arm_id == "Arm_A"]
    assert len(arm_a_c08d4) >= 1
    for inv in arm_a_c08d4:
        assert "-R" in inv.argv
        assert "-z" not in inv.argv
        assert "-E" not in inv.argv
        assert "--no-end" not in inv.argv

    # (c) C05-D3 paired amplicon: Arm A marked expected_unsupported=True
    c05d3_items = resolve_cohort_items(rows["C05-D3"], live_manifest)
    invs_c05d3 = build_arm_invocations(
        rows["C05-D3"], c05d3_items, READONLY_BIN, media_tmp_cache, refs, include_subarms=True
    )
    assert_universal_vardictrust_invariants(invs_c05d3)
    arm_a_c05d3 = [inv for inv in invs_c05d3 if inv.arm_id == "Arm_A"]
    assert len(arm_a_c05d3) >= 1
    assert all(inv.expected_unsupported is True for inv in arm_a_c05d3)

    # (d) C09 / C10 / C17: Arm B2 uses --compat=off with preset=None (NO --preset)
    for cid in ("C09-D1", "C10-D1", "C17-D1"):
        items = [
            it
            for it in resolve_cohort_items(rows[cid], live_manifest)
            if str(it.get("dest", "")).endswith((".bam", ".cram"))
        ][:1]
        assert len(items) == 1
        invs = build_arm_invocations(
            rows[cid], items, READONLY_BIN, media_tmp_cache, refs, include_subarms=True
        )
        assert_universal_vardictrust_invariants(invs)
        arm_b2 = [inv for inv in invs if inv.arm_id == "Arm_B2"]
        assert len(arm_b2) >= 1
        for inv in arm_b2:
            assert "--preset" not in inv.argv
            assert "--compat=off" in inv.argv
        if cid == "C10-D1":
            # Splicing -i must suppress --tbi / --csi
            assert any("-i" in inv.argv or "--splice" in inv.argv for inv in arm_b2)
            assert all("--tbi" not in inv.argv and "--csi" not in inv.argv for inv in arm_b2)

    # (d2) Valid BED8 on C05 (two-primer: --preset amplicon WITHOUT -sp) vs C06 (SPE: --preset amplicon WITH -sp)
    bed8_c05_item = {
        "id": "C05_BED8_ITEM",
        "dataset_id": "C05-D1",
        "ref_fasta_id": "GRCh38.d1.vd1",
        "dest": "a1_cram/C05_sample.cram",
        "bed_path": str(S7_BED),
    }
    invs_c05_bed8 = build_arm_invocations(
        rows["C05-D1"], [bed8_c05_item], READONLY_BIN, media_tmp_cache, refs, include_subarms=True
    )
    assert_universal_vardictrust_invariants(invs_c05_bed8)
    b2_c05 = [inv for inv in invs_c05_bed8 if inv.arm_id == "Arm_B2"]
    assert len(b2_c05) == 1
    assert "--preset" in b2_c05[0].argv and b2_c05[0].argv[b2_c05[0].argv.index("--preset") + 1] == "amplicon"
    assert "-sp" not in b2_c05[0].argv
    # Targeted sub-arms check across C05 / C08 / C12 / C13
    assert any("--fisher" in inv.argv for inv in invs_c05_bed8)
    assert any("-u" in inv.argv for inv in invs_c05_bed8)
    assert any("-k" in inv.argv and "0" in inv.argv for inv in invs_c05_bed8)
    assert any("-X" in inv.argv for inv in invs_c05_bed8)
    assert any("--chimeric" in inv.argv for inv in invs_c08d4)
    assert any("--deldupvar" in inv.argv for inv in invs_c08d4)
    assert any("-x" in inv.argv for inv in invs_c08d4)
    assert any(inv.mode in ("soc_published", "soc_local") for inv in invs_c08d4)

    # Verify all UC-1..UC-14 are covered across claims_72_matrix.tsv
    all_ucs = {uc for r in rows.values() for uc in r.usecase_id_tuple}
    assert all_ucs == {f"UC-{i}" for i in range(1, 15)}

    # (e) C12-D1: --pileup-sort & --csi sub-arms enforce index suppression and mutual exclusion
    c12d1_items = resolve_cohort_items(rows["C12-D1"], live_manifest)
    invs_c12 = build_arm_invocations(
        rows["C12-D1"], c12d1_items, READONLY_BIN, media_tmp_cache, refs, include_subarms=True
    )
    assert_universal_vardictrust_invariants(invs_c12)
    assert any("--pileup-sort" in inv.argv for inv in invs_c12)
    assert any("--csi" in inv.argv for inv in invs_c12)

    # (f) C14-D1 FFPE & C15-D1 HiFi: =-attached --orientation-bias= / --noise-model= / --hotspot=
    for cid in ("C14-D1", "C15-D1", "C18-D2"):
        items = resolve_cohort_items(rows[cid], live_manifest)[:2]
        invs = build_arm_invocations(
            rows[cid], items, READONLY_BIN, media_tmp_cache, refs, include_subarms=True
        )
        assert_universal_vardictrust_invariants(invs)
        if cid == "C14-D1":
            assert any(any(t.startswith("--orientation-bias=") for t in inv.argv) for inv in invs)
        if cid == "C15-D1":
            assert any(any(t.startswith("--noise-model=") for t in inv.argv) for inv in invs)
        if cid == "C18-D2":
            assert any(any(t.startswith("--hotspot=") for t in inv.argv) for inv in invs)


def test_build_l0_multibam_invocation_enforces_same_fasta_and_rejects_cross_fasta(
    media_tmp_cache: pathlib.Path,
    live_manifest: dict,
) -> None:
    rows = {r.dataset_id: r for r in load_claims_matrix(MATRIX_PATH)}
    refs = live_manifest["references"]

    # Same-FASTA join: HG008 BCM ILMN (GRCh38_GIABv3) + HG008 Onso (GRCh38_GIABv3)
    c03_giabv3 = [
        it
        for it in resolve_cohort_items(rows["C03-D1"], live_manifest)
        if it.get("ref_fasta_id") == "GRCh38_GIABv3"
    ]
    c11_onso = resolve_cohort_items(rows["C11-D1"], live_manifest)
    t_items = [it for it in c03_giabv3 if "_T_" in it["id"]] + [
        it for it in c11_onso if "_T_" in it["id"]
    ]
    n_items = [it for it in c03_giabv3 if "_N_" in it["id"]] + [
        it for it in c11_onso if "_N_" in it["id"]
    ]
    inv = build_l0_multibam_invocation(
        t_items,
        READONLY_BIN,
        media_tmp_cache,
        refs,
        normal_items=n_items,
        region="chr20:1-64444167",
    )
    assert isinstance(inv, ArmInvocation)
    assert inv.ref_fasta_id == "GRCh38_GIABv3"
    b_arg = inv.argv[inv.argv.index("-b") + 1]
    assert "|" in b_arg and ":" in b_arg.split("|")[0] and ":" in b_arg.split("|")[1]
    assert "-z" not in inv.argv

    # Cross-FASTA join: HG008 GIABv3 + HG008 Ultima GRCh38.d1.vd1 -> MUST raise ValueError
    c11_ultima = resolve_cohort_items(rows["C11-D2"], live_manifest)
    with pytest.raises(ValueError, match="ref_fasta_id"):
        build_l0_multibam_invocation(
            [t_items[0], c11_ultima[0]],
            READONLY_BIN,
            media_tmp_cache,
            refs,
            region="chr20:1-64444167",
        )


def test_live_vardictrust_mre11a_amplicon_sp_exceptions_caught_zero(
    media_tmp_cache: pathlib.Path,
) -> None:
    """Execute real VarDictRust release binary on MRE11a.bam + s7.bed (-a 10:0.95 -sp)."""
    assert READONLY_BIN.is_file(), f"Missing read-only binary: {READONLY_BIN}"
    mre11a_bam = VJ_BAMS_DIR / "MRE11a.bam"
    grch37_fa = VJ_FASTAS_DIR / "GRCh37.fa"
    assert mre11a_bam.is_file()
    assert grch37_fa.is_file()
    assert validate_bed8_for_amplicon(S7_BED) is True

    rows = {r.dataset_id: r for r in load_claims_matrix(MATRIX_PATH)}
    refs = {"GRCh37_test": {"fasta_path": str(grch37_fa)}}
    live_item = {
        "id": "LIVE_MRE11A_SP",
        "dataset_id": "C06-D1",
        "pod_id": "P1",
        "retain_until_pod": "P1",
        "ref_fasta_id": "GRCh37_test",
        "dest": str(mre11a_bam),
        "bam_path": str(mre11a_bam),
        "bed_path": str(S7_BED),
        "sample_name": "SAMPLE",
    }
    invs = build_arm_invocations(
        rows["C06-D1"],
        [live_item],
        READONLY_BIN,
        media_tmp_cache,
        refs,
        include_subarms=False,
    )
    sp_invs = [
        inv
        for inv in invs
        if inv.arm_id == "Arm_B2" and ("-sp" in inv.argv or "--amplicon-single-primer" in inv.argv)
    ]
    assert len(sp_invs) == 1, f"Expected Arm_B2 single-primer invocation, got {[i.arm_id for i in invs]}"
    inv = sp_invs[0]
    assert "-a=10:0.95" in inv.argv or ("-a" in inv.argv and "10:0.95" in inv.argv) or (
        "--preset" in inv.argv and inv.argv[inv.argv.index("--preset") + 1] == "amplicon"
    )
    inv.out_path.parent.mkdir(parents=True, exist_ok=True)
    inv.stats_json_path.parent.mkdir(parents=True, exist_ok=True)

    res = subprocess.run(
        inv.argv,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        check=False,
    )
    assert res.returncode == 0, f"vardictrust failed (rc={res.returncode}):\nstderr={res.stderr}\nargv={inv.argv}"
    assert inv.out_path.is_file() and inv.out_path.stat().st_size > 0
    assert inv.stats_json_path.is_file()
    stats = json.loads(inv.stats_json_path.read_text(encoding="utf-8"))
    assert stats["exceptions_caught"] == 0


# ---------------------------------------------------------------------------
# 6. Task P4: soc_local_wrappers.py, is_wgs-only contigs, 5-dataset Arm A
# ---------------------------------------------------------------------------


def test_soc_local_wrappers_all_9_cohorts_and_conditional_whatshap(
    media_tmp_cache: pathlib.Path,
    live_manifest: dict,
) -> None:
    # Real-data provenance: VarDictJava Colo829-18_S3-sort.bam, hg19.fa, golden/vardict.simple.vcf,
    # config/plane0_pods_manifest.json, config/claims_72_matrix.tsv.
    import pysam

    from lib.caller_arms import SOC_LOCAL_2MB_CALLERS
    from lib.soc_local_wrappers import (
        HAPLOTAG_CANDIDATE_DATASETS,
        alignment_has_hp_tags,
        maybe_run_whatshap_haplotag,
        run_crispresso_pipeline,
        run_filt3r_pipeline,
        run_lofreq_pipeline,
        run_modkit_pileup_pipeline,
        run_msisensor_pro_pipeline,
        run_mutect2_pipeline,
    )

    assert HAPLOTAG_CANDIDATE_DATASETS == frozenset({"C16-D1", "C16-D3", "C15-D3", "C16-D2"})

    rows = {r.dataset_id: r for r in load_claims_matrix(MATRIX_PATH)}
    refs = live_manifest["references"]

    # 1. Verify caller_arms wires all 9 local SoC cohorts through lib.soc_local_wrappers (zero placeholders)
    sample_datasets = {
        "C04-D4": "mutect2",
        "C08-D3": "filt3r",
        "C09-D1": "crispresso2",
        "C14-D3": "lofreq",
        "C14-D4": "mutect2",
        "C15-D3": "ont-modkit",
        "C16-D1": "ont-modkit",
        "HPC-5": "msisensor-pro",
        "HPC-7": "crispresso2",
    }
    assert set(SOC_LOCAL_2MB_CALLERS.keys()) == {
        "C04-D4",
        "C08-D3",
        "C09",
        "C14-D3",
        "C14-D4",
        "C15",
        "C16",
        "HPC-5",
        "HPC-7",
    }
    for ds_id, tool in sample_datasets.items():
        items = [
            it
            for it in resolve_cohort_items(rows[ds_id], live_manifest)
            if str(it.get("dest", "")).endswith((".bam", ".cram"))
        ][:2]
        invs = build_arm_invocations(
            rows[ds_id],
            items,
            READONLY_BIN,
            media_tmp_cache,
            refs,
            include_subarms=False,
            arms_filter="Arm_SoC",
        )
        assert invs, f"Missing Arm_SoC invocation for {ds_id}"
        soc_inv = invs[0]
        assert soc_inv.mode == "soc_local"
        assert soc_inv.arm_id == f"Arm_SoC_{tool}"
        assert soc_inv.argv[1:4] == ["-m", "lib.soc_local_wrappers", tool], soc_inv.argv
        if tool == "ont-modkit":
            assert not str(soc_inv.out_path).endswith((".vcf", ".vcf.gz", ".bgz"))
            assert "--haplotag-if-missing" in soc_inv.argv
        elif tool in ("msisensor-pro", "crispresso2"):
            assert not str(soc_inv.out_path).endswith((".vcf", ".vcf.gz", ".bgz"))
        else:
            assert str(soc_inv.out_path).endswith(".vcf.gz")

    # 2. Prepare real BAM & CRAM 3.1 slice from Colo829-18_S3-sort.bam + hg19.fa
    colo_bam = VJ_BAMS_DIR / "Colo829-18_S3-sort.bam"
    hg19_fa = VJ_FASTAS_DIR / "hg19.fa"
    s3_bed = REPO_ROOT / "harness" / "slices" / "s3.bed"
    golden_vcf = REPO_ROOT / "golden" / "vardict.simple.vcf"
    assert colo_bam.is_file() and hg19_fa.is_file() and s3_bed.is_file() and golden_vcf.is_file()

    # Verify modkit strictly forbids .vcf.gz output
    with pytest.raises(ValueError, match="bedMethyl|vcf"):
        run_modkit_pileup_pipeline(
            str(colo_bam),
            hg19_fa,
            media_tmp_cache / "bad.vcf.gz",
            tmpdir=media_tmp_cache / "tmp",
        )

    # 3. Verify conditional whatshap haplotag: absent HP -> invokes whatshap; present HP -> skips
    assert alignment_has_hp_tags(colo_bam) is False
    hp_bam = media_tmp_cache / "tmp" / "colo_hp_tagged.bam"
    hp_bam.parent.mkdir(parents=True, exist_ok=True)
    with pysam.AlignmentFile(str(colo_bam), "rb") as src:
        with pysam.AlignmentFile(str(hp_bam), "wb", header=src.header) as dst:
            for idx, r in enumerate(src.fetch(until_eof=True)):
                if idx >= 10:
                    break
                r.set_tag("HP", 1 if idx % 2 == 0 else 2)
                dst.write(r)
    pysam.index(str(hp_bam))
    assert alignment_has_hp_tags(hp_bam) is True

    phased_vcf = media_tmp_cache / "tmp" / "real_phased.vcf.gz"
    subprocess.check_call(
        [str(STUDY_CACHE_DIR / "conda-cli" / "bin" / "bgzip"), "-c", str(golden_vcf)],
        stdout=open(phased_vcf, "wb"),
    )

    wh_cmds: list[list[str]] = []

    def fake_wh_runner(cmd, **kw):
        wh_cmds.append(list(cmd))
        if any("whatshap" in str(c) for c in cmd) and "-o" in cmd:
            out_p = pathlib.Path(cmd[cmd.index("-o") + 1])
            out_p.parent.mkdir(parents=True, exist_ok=True)
            out_p.write_bytes(hp_bam.read_bytes())
        return subprocess.CompletedProcess(cmd, 0, "", "")

    # Skip when HP tags already present
    out_p_skip, ran_skip = maybe_run_whatshap_haplotag(
        hp_bam,
        hg19_fa,
        phased_vcf,
        media_tmp_cache / "tmp" / "should_not_exist.bam",
        runner=fake_wh_runner,
    )
    assert ran_skip is False and out_p_skip == hp_bam and wh_cmds == []

    # Run when HP tags absent
    out_p_run, ran_run = maybe_run_whatshap_haplotag(
        colo_bam,
        hg19_fa,
        phased_vcf,
        media_tmp_cache / "tmp" / "tagged_out.bam",
        runner=fake_wh_runner,
    )
    assert ran_run is True
    assert any("whatshap" in str(c[0]) and "haplotag" in c for c in wh_cmds)

    # 4. Verify Mutect2 -> LearnReadOrientationModel -> FilterMutectCalls, LoFreq, FiLT3r,
    #    CRISPResso, cached msisensor-pro scan + msi, and modkit pileup pipelines
    recorded: list[list[str]] = []

    def fake_pipeline_runner(cmd, **kw):
        c_list = [str(x) for x in cmd]
        recorded.append(c_list)
        joined = " ".join(c_list)
        if "Mutect2" in c_list and "-O" in c_list:
            pathlib.Path(c_list[c_list.index("-O") + 1]).write_bytes(phased_vcf.read_bytes())
            if "--f1r2-tar-gz" in c_list:
                pathlib.Path(c_list[c_list.index("--f1r2-tar-gz") + 1]).write_bytes(b"F1R2")
        elif "LearnReadOrientationModel" in c_list and "-O" in c_list:
            pathlib.Path(c_list[c_list.index("-O") + 1]).write_bytes(b"OBM")
        elif "FilterMutectCalls" in c_list and "-O" in c_list:
            pathlib.Path(c_list[c_list.index("-O") + 1]).write_bytes(phased_vcf.read_bytes())
        elif "lofreq" in c_list[0] and "call" in c_list and "-o" in c_list:
            pathlib.Path(c_list[c_list.index("-o") + 1]).write_text(
                golden_vcf.read_text(encoding="utf-8")[:2048], encoding="utf-8"
            )
        elif "lofreq" in c_list[0] and "indelqual" in c_list and "-o" in c_list:
            pathlib.Path(c_list[c_list.index("-o") + 1]).write_bytes(colo_bam.read_bytes())
        elif "filt3r" in c_list[0].lower() and "--out" in c_list:
            out_j = pathlib.Path(c_list[c_list.index("--out") + 1])
            out_j.write_text("{}\n", encoding="utf-8")
            out_v = out_j.with_suffix(".vcf")
            out_v.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n", encoding="utf-8")
        elif "CRISPResso" in c_list[0] and "-o" in c_list:
            od = pathlib.Path(c_list[c_list.index("-o") + 1])
            od.mkdir(parents=True, exist_ok=True)
            (od / "CRISPResso_quantification_of_editing_frequency.txt").write_text("Unmodified\t100\n", encoding="utf-8")
        elif "msisensor-pro" in c_list[0] and "scan" in c_list and "-o" in c_list:
            pathlib.Path(c_list[c_list.index("-o") + 1]).write_text("chr1\t756000\t1\t10\n", encoding="utf-8")
        elif "msisensor-pro" in c_list[0] and ("msi" in c_list or "pro" in c_list) and "-o" in c_list:
            pathlib.Path(c_list[c_list.index("-o") + 1]).write_text("Total_Number_of_Sites\t1\n", encoding="utf-8")
        elif "modkit" in c_list[0] and "pileup" in c_list and "--help" in c_list:
            return subprocess.CompletedProcess(c_list, 0, "--phased\n", "")
        elif "modkit" in c_list[0] and "pileup" in c_list:
            target = pathlib.Path(c_list[-1])
            if "--phased" in c_list or "--partition-tag" in c_list:
                target.mkdir(parents=True, exist_ok=True)
                (target / "combined.bedmethyl").write_text("chr1\t756000\t756001\tm\t10\t+\n", encoding="utf-8")
            else:
                target.parent.mkdir(parents=True, exist_ok=True)
                target.write_text("chr1\t756000\t756001\tm\t10\t+\n", encoding="utf-8")
        elif "samtools" in c_list[0] and "view" in c_list and "-o" in c_list:
            pathlib.Path(c_list[c_list.index("-o") + 1]).write_bytes(colo_bam.read_bytes())
        elif "samtools" in c_list[0] and "collate" in c_list and "-o" in c_list:
            pathlib.Path(c_list[c_list.index("-o") + 1]).write_bytes(colo_bam.read_bytes())
        elif "samtools" in c_list[0] and "fastq" in c_list:
            for fl in ("-1", "-2", "-0"):
                if fl in c_list:
                    dest_fq = c_list[c_list.index(fl) + 1]
                    if dest_fq != "/dev/null":
                        pathlib.Path(dest_fq).write_bytes(b"@r1\nACGT\n+\nIIII\n")
        elif "bgzip" in c_list[0] or "bcftools" in c_list[0]:
            if "-o" in c_list:
                pathlib.Path(c_list[c_list.index("-o") + 1]).write_bytes(phased_vcf.read_bytes())
        elif "whatshap" in c_list[0] and "-o" in c_list:
            pathlib.Path(c_list[c_list.index("-o") + 1]).write_bytes(hp_bam.read_bytes())
        return subprocess.CompletedProcess(c_list, 0, "", "")

    # Mutect2 3-step chain
    recorded.clear()
    m2_out = media_tmp_cache / "soc" / "m2.vcf.gz"
    run_mutect2_pipeline(f"{colo_bam}|{colo_bam}", hg19_fa, m2_out, bed_path=s3_bed, tmpdir=media_tmp_cache / "tmp", runner=fake_pipeline_runner)
    gatk_steps = [c[1] for c in recorded if "gatk" in c[0]]
    assert gatk_steps == ["Mutect2", "LearnReadOrientationModel", "FilterMutectCalls"]

    # LoFreq
    recorded.clear()
    lf_out = media_tmp_cache / "soc" / "lf.vcf.gz"
    run_lofreq_pipeline(str(colo_bam), hg19_fa, lf_out, bed_path=s3_bed, tmpdir=media_tmp_cache / "tmp", runner=fake_pipeline_runner)
    assert any("lofreq" in c[0] and "call" in c for c in recorded)

    # FiLT3r (CRAM/BAM -> FASTQ -> filt3r --vcf)
    recorded.clear()
    f3_out = media_tmp_cache / "soc" / "f3.vcf.gz"
    run_filt3r_pipeline(str(colo_bam), hg19_fa, f3_out, bed_path=s3_bed, tmpdir=media_tmp_cache / "tmp", runner=fake_pipeline_runner)
    assert any("samtools" in c[0] and "fastq" in c for c in recorded)
    assert any("filt3r" in c[0].lower() and "--vcf" in c for c in recorded)

    # CRISPResso (CRAM/BAM -> FASTQ -> CRISPResso)
    recorded.clear()
    cr_out = media_tmp_cache / "soc" / "crispr_out"
    run_crispresso_pipeline(str(colo_bam), hg19_fa, cr_out, region="chr1:755918-756117", tmpdir=media_tmp_cache / "tmp", runner=fake_pipeline_runner)
    assert any("samtools" in c[0] and "fastq" in c for c in recorded)
    assert any("CRISPResso" in c[0] and "-a" in c for c in recorded)

    # msisensor-pro cached scan + msi (2nd call reuses cache!)
    recorded.clear()
    scan_cache = media_tmp_cache / "msisensor_cache"
    run_msisensor_pro_pipeline(f"{colo_bam}|{colo_bam}", hg19_fa, media_tmp_cache / "soc" / "msi1.tsv", scan_cache_dir=scan_cache, tmpdir=media_tmp_cache / "tmp", runner=fake_pipeline_runner)
    assert sum(1 for c in recorded if "msisensor-pro" in c[0] and "scan" in c) == 1
    assert sum(1 for c in recorded if "msisensor-pro" in c[0] and "msi" in c) == 1
    run_msisensor_pro_pipeline(f"{colo_bam}|{colo_bam}", hg19_fa, media_tmp_cache / "soc" / "msi2.tsv", scan_cache_dir=scan_cache, tmpdir=media_tmp_cache / "tmp", runner=fake_pipeline_runner)
    assert sum(1 for c in recorded if "msisensor-pro" in c[0] and "scan" in c) == 1, "scan list must be cached!"
    assert sum(1 for c in recorded if "msisensor-pro" in c[0] and "msi" in c) == 2

    # modkit pileup with conditional whatshap haplotag on C16-D1
    recorded.clear()
    mk_out = media_tmp_cache / "soc" / "c16_d1.bedmethyl"
    run_modkit_pileup_pipeline(
        str(colo_bam),
        hg19_fa,
        mk_out,
        dataset_id="C16-D1",
        phased_vcf=phased_vcf,
        haplotag_if_missing=True,
        tmpdir=media_tmp_cache / "tmp",
        runner=fake_pipeline_runner,
    )
    assert any("whatshap" in c[0] and "haplotag" in c for c in recorded)
    assert any("modkit" in c[0] and "pileup" in c for c in recorded)


def test_is_wgs_only_contig_expansion_hs37d5_naming_and_selective_5_dataset_arm_a(
    media_tmp_cache: pathlib.Path,
    live_manifest: dict,
) -> None:
    # Real-data provenance: config/plane0_pods_manifest.json, config/claims_72_matrix.tsv,
    # VarDictJava Colo829-18_S3-sort.bam (idxstats covered contigs: chr1, chr10).
    from lib.caller_arms import (
        GRCH38_PRIMARY_CONTIGS,
        HS37D5_PRIMARY_CONTIGS,
        SELECTIVE_FULL_AUTOSOME_ARM_A_DATASETS,
    )

    assert SELECTIVE_FULL_AUTOSOME_ARM_A_DATASETS == frozenset({"C08-D4", "C03-D1", "C03-D2", "C03-D3", "C03-D4"})
    assert len(GRCH38_PRIMARY_CONTIGS) == 24 and GRCH38_PRIMARY_CONTIGS[0] == "chr1" and GRCH38_PRIMARY_CONTIGS[-1] == "chrY"
    assert len(HS37D5_PRIMARY_CONTIGS) == 24 and HS37D5_PRIMARY_CONTIGS[0] == "1" and HS37D5_PRIMARY_CONTIGS[-1] == "Y"

    rows = {r.dataset_id: r for r in load_claims_matrix(MATRIX_PATH)}
    refs = live_manifest["references"]

    # 1. Non-WGS BED-less cohorts C08-D3 & C18-D3 MUST stay unexpanded (NEVER 24 contigs!)
    for non_wgs_ds in ("C08-D3", "C18-D3"):
        items = resolve_cohort_items(rows[non_wgs_ds], live_manifest)[:1]
        invs = build_arm_invocations(
            rows[non_wgs_ds], items, READONLY_BIN, media_tmp_cache, refs, include_subarms=False, arms_filter=("Arm_A", "Arm_B1", "Arm_B2")
        )
        for inv in invs:
            assert len(inv.contig_shards) == 0, f"{non_wgs_ds} {inv.arm_id} must NOT expand to 24 contigs"

    # Non-WGS BED-less with real BAM on disk -> scoped strictly to non-empty idxstats contigs (chr1, chr10)
    colo_bam = VJ_BAMS_DIR / "Colo829-18_S3-sort.bam"
    idx_item = {
        "id": "C08D3_IDXSTATS_REAL",
        "dataset_id": "C08-D3",
        "ref_fasta_id": "GRCh38.d1.vd1",
        "dest": str(colo_bam),
        "bam_path": str(colo_bam),
    }
    invs_idx = build_arm_invocations(
        rows["C08-D3"], [idx_item], READONLY_BIN, media_tmp_cache, refs, include_subarms=False, arms_filter=("Arm_B1",)
    )
    assert len(invs_idx) == 1
    assert [s.contig for s in invs_idx[0].contig_shards] == ["chr1", "chr10"]

    # 2. WGS modern arms expand to exact 24 single-region -R shards; hs37d5 derives 1..22,X,Y
    hs37_wgs_item = {
        "id": "WGS_HS37_SAMPLE",
        "dataset_id": "C01-D1",
        "ref_fasta_id": "hs37d5",
        "dest": "pods/P3/hs37_wgs.cram",
    }
    invs_hs37 = build_arm_invocations(
        rows["C01-D1"], [hs37_wgs_item], READONLY_BIN, media_tmp_cache, refs, include_subarms=False, arms_filter=("Arm_A", "Arm_B1", "Arm_B2")
    )
    by_arm_hs37 = {i.arm_id: i for i in invs_hs37}
    assert [s.contig for s in by_arm_hs37["Arm_B1"].contig_shards] == list(HS37D5_PRIMARY_CONTIGS)
    assert [s.contig for s in by_arm_hs37["Arm_B2"].contig_shards] == list(HS37D5_PRIMARY_CONTIGS)
    # Non-selective WGS Arm_A stays on 3-contig stratum (1, 21, 22)
    assert [s.contig for s in by_arm_hs37["Arm_A"].contig_shards] == ["1", "21", "22"]
    for shard in (*by_arm_hs37["Arm_B1"].contig_shards, *by_arm_hs37["Arm_A"].contig_shards):
        reg = shard.argv[shard.argv.index("-R") + 1]
        assert "," not in reg and ":" in reg and "-" in reg
        assert "-z" not in shard.argv and "-E" not in shard.argv and "--no-end" not in shard.argv

    # 3. Selective full-autosome Arm A (22 autosomes) on exact 5 canonical datasets + C03-D1 ref_fasta_id equality
    for sel_ds in ("C08-D4", "C03-D2", "C03-D3", "C03-D4"):
        items = resolve_cohort_items(rows[sel_ds], live_manifest)
        invs = build_arm_invocations(
            rows[sel_ds], items, READONLY_BIN, media_tmp_cache, refs, include_subarms=False, arms_filter=("Arm_A", "Arm_B1")
        )
        arm_a_list = [i for i in invs if i.arm_id == "Arm_A"]
        arm_b1_list = [i for i in invs if i.arm_id == "Arm_B1"]
        assert len(arm_a_list) == 1
        assert [s.contig for s in arm_a_list[0].contig_shards] == [f"chr{i}" for i in range(1, 23)]
        assert [s.contig for s in arm_b1_list[0].contig_shards] == list(GRCH38_PRIMARY_CONTIGS)

    # C03-D1: enforces ref_fasta_id equality -> GIABv3 T_195x+N_169x pair gets 22-autosome Arm_A,
    # while GRCh38.d1.vd1 passages p2/p13 stay unpaired on 3-contig Arm_A stratum!
    c03d1_items = resolve_cohort_items(rows["C03-D1"], live_manifest)
    c03d1_invs = build_arm_invocations(
        rows["C03-D1"], c03d1_items, READONLY_BIN, media_tmp_cache, refs, include_subarms=False, arms_filter=("Arm_A",)
    )
    giab_pair = [i for i in c03d1_invs if i.ref_fasta_id == "GRCh38_GIABv3"]
    d1vd1_singles = [i for i in c03d1_invs if i.ref_fasta_id == "GRCh38.d1.vd1"]
    assert len(giab_pair) == 1
    assert "|" in giab_pair[0].argv[giab_pair[0].argv.index("-b") + 1]
    assert "T_195x" in giab_pair[0].item_id and "N_D_169x" in giab_pair[0].item_id
    assert [s.contig for s in giab_pair[0].contig_shards] == [f"chr{i}" for i in range(1, 23)]
    assert len(d1vd1_singles) == 2
    for single in d1vd1_singles:
        assert "|" not in single.argv[single.argv.index("-b") + 1], "Must never pair mismatched ref_fasta_id!"
        assert [s.contig for s in single.contig_shards] == ["chr1", "chr21", "chr22"]

    # 4. HiFi/ONT WGS Arm_A stays on 3-contig stratum while Arm_B1 expands to 24 contigs
    for lr_ds in ("C15-D1", "C16-D1"):
        items = resolve_cohort_items(rows[lr_ds], live_manifest)
        invs = build_arm_invocations(
            rows[lr_ds], items, READONLY_BIN, media_tmp_cache, refs, include_subarms=False, arms_filter=("Arm_A", "Arm_B1")
        )
        by_arm = {i.arm_id: i for i in invs}
        assert [s.contig for s in by_arm["Arm_A"].contig_shards] == ["chr1", "chr21", "chr22"]
        assert [s.contig for s in by_arm["Arm_B1"].contig_shards] == list(GRCH38_PRIMARY_CONTIGS)


def test_long_read_methylation_decoupled_into_scoped_dmr_subarm_and_modkit(
    media_tmp_cache: pathlib.Path,
    live_manifest: dict,
) -> None:
    """
    Verify `--methylation` is decoupled from 24-contig WGS Arm_B2 / Arm_B2_cal onto
    scoped <=20 kb DMR BED `SubArm_methylation` and `Arm_SoC_ont-modkit`.
    """
    from lib.caller_arms import C15_C16_METHYLATION_DMR_BED, GRCH38_PRIMARY_CONTIGS

    assert C15_C16_METHYLATION_DMR_BED.is_file()
    dmr_intervals: list[tuple[str, int, int]] = []
    for raw in C15_C16_METHYLATION_DMR_BED.read_text(encoding="utf-8").splitlines():
        ln = raw.strip()
        if not ln or ln.startswith("#"):
            continue
        cols = ln.split("\t")
        assert len(cols) >= 4
        s0, e0 = int(cols[1]), int(cols[2])
        assert e0 - s0 == 20_000, f"DMR interval must be <= 20 kb to avoid MAX_STACK_CPGS=1024 overflow: {ln}"
        dmr_intervals.append((cols[0], s0, e0))

    total_bp = sum(e0 - s0 for _, s0, e0 in dmr_intervals)
    assert len(dmr_intervals) == 15
    assert total_bp == 300_000 and total_bp <= 2_000_000

    by_ctg: dict[str, list[tuple[int, int]]] = {}
    for ctg, s0, e0 in dmr_intervals:
        by_ctg.setdefault(ctg, []).append((s0, e0))
    for ctg, spans in by_ctg.items():
        spans.sort()
        for prev, nxt in zip(spans, spans[1:]):
            assert nxt[0] - prev[1] >= 25_000, f"DMR intervals on {ctg} too close: {prev} vs {nxt}"

    rows = {r.dataset_id: r for r in load_claims_matrix(MATRIX_PATH)}
    refs = live_manifest["references"]

    for lr_ds in ("C16-D3", "C15-D1", "HPC-9a"):
        items = [
            it
            for it in resolve_cohort_items(rows[lr_ds], live_manifest)
            if str(it.get("dest", "")).endswith((".cram", ".bam"))
        ][:2]
        invs = build_arm_invocations(
            rows[lr_ds],
            items,
            READONLY_BIN,
            media_tmp_cache,
            refs,
            include_subarms=True,
        )
        b2_list = [i for i in invs if i.arm_id in ("Arm_B2", "Arm_B2_cal")]
        assert len(b2_list) >= 2
        for inv in b2_list:
            expected_ctgs = (
                ["chr1", "chr21", "chr22"]
                if inv.arm_id == "Arm_B2_cal"
                else list(GRCH38_PRIMARY_CONTIGS)
            )
            assert [s.contig for s in inv.contig_shards] == expected_ctgs
            assert "--methylation" not in inv.argv
            for sh in inv.contig_shards:
                assert "--methylation" not in sh.argv

        meth_invs = [i for i in invs if i.arm_id == "SubArm_methylation"]
        assert len(meth_invs) >= 1
        for minv in meth_invs:
            assert len(minv.contig_shards) == 0
            assert "--methylation" in minv.argv
            assert "-R" not in minv.argv
            assert minv.argv[-1] == str(C15_C16_METHYLATION_DMR_BED)

        # Also selectable when include_subarms=False + explicit arms_filter=("SubArm_methylation",)
        filtered_meth = build_arm_invocations(
            rows[lr_ds],
            items,
            READONLY_BIN,
            media_tmp_cache,
            refs,
            include_subarms=False,
            arms_filter=("SubArm_methylation",),
        )
        assert len(filtered_meth) == len(meth_invs)

    # C16-D3 Arm_SoC_ont-modkit must receive the scoped DMR BED, never chr1:1-248956422
    c16d3_items = resolve_cohort_items(rows["C16-D3"], live_manifest)[:1]
    modkit_invs = build_arm_invocations(
        rows["C16-D3"],
        c16d3_items,
        READONLY_BIN,
        media_tmp_cache,
        refs,
        include_subarms=False,
        arms_filter=("Arm_SoC",),
    )
    assert len(modkit_invs) == 1
    mk = modkit_invs[0]
    assert mk.arm_id == "Arm_SoC_ont-modkit"
    assert "--bed" in mk.argv and mk.argv[mk.argv.index("--bed") + 1] == str(C15_C16_METHYLATION_DMR_BED)
    assert "--region" not in mk.argv


def test_discover_nonempty_idxstats_contigs_fast_crai_filters_nonprimary_and_caps_subarms(
    media_tmp_cache: pathlib.Path,
    live_manifest: dict,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """
    Verify `discover_nonempty_idxstats_contigs` reads `.crai` without decoding the CRAM stream,
    filters out non-primary `*_random`/`chrUn_*`/`*_decoy` contigs on `GRCh38.d1.vd1`, falls back
    when zero canonical contigs are mapped, and caps non-WGS BED-less `Arm_A`/`SubArm_*`/`UC-*`
    to the 3-contig stratum while keeping full canonical primary contigs on modern arms.
    """
    import gzip
    import pysam

    import lib.caller_arms as ca

    cram_p = media_tmp_cache / "tmp" / "synthetic_with_decoys.cram"
    crai_p = pathlib.Path(f"{cram_p}.crai")
    cram_p.parent.mkdir(parents=True, exist_ok=True)
    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [
            {"SN": "chr1", "LN": 248956422},
            {"SN": "chr2", "LN": 242193529},
            {"SN": "chr3", "LN": 198295559},
            {"SN": "chr21", "LN": 46709983},
            {"SN": "chr22", "LN": 50818468},
            {"SN": "chr1_KI270706v1_random", "LN": 175055},
            {"SN": "chrUn_JTFH01000424v1_decoy", "LN": 50000},
            {"SN": "HCV-1", "LN": 9500},
        ],
    }
    with pysam.AlignmentFile(str(cram_p), "wc", header=header):
        pass
    # Write gzipped .crai listing all 8 contigs + unmapped (-1)
    crai_rows = "".join(f"{rid}\t1\t100\t0\t0\t50\n" for rid in (*range(8), -1))
    with gzip.open(crai_p, "wt", encoding="utf-8") as gz:
        gz.write(crai_rows)

    def _forbid_idxstats(*_a, **_kw):
        raise AssertionError("CRAM fast path must read .crai rather than decoding CRAM via pysam.idxstats")

    monkeypatch.setattr(pysam, "idxstats", _forbid_idxstats)

    primary_only = ca.discover_nonempty_idxstats_contigs(cram_p)
    assert [c for c, _ in primary_only] == ["chr1", "chr2", "chr3", "chr21", "chr22"]
    all_contigs = ca.discover_nonempty_idxstats_contigs(cram_p, primary_only=False)
    assert len(all_contigs) == 8

    # Fallback when zero canonical contigs have reads (e.g. viral/plasmid contig only)
    viral_crai_rows = "7\t1\t100\t0\t0\t50\n"
    with gzip.open(crai_p, "wt", encoding="utf-8") as gz:
        gz.write(viral_crai_rows)
    assert [c for c, _ in ca.discover_nonempty_idxstats_contigs(cram_p)] == ["HCV-1"]

    # Restore 5 primary + 3 decoy contigs and verify build_arm_invocations sharding split
    with gzip.open(crai_p, "wt", encoding="utf-8") as gz:
        gz.write(crai_rows)
    rows = {r.dataset_id: r for r in load_claims_matrix(MATRIX_PATH)}
    refs = live_manifest["references"]
    item = {
        "id": "C08D3_DECOY_TEST",
        "dataset_id": "C08-D3",
        "ref_fasta_id": "GRCh38.d1.vd1",
        "dest": str(cram_p),
        "bam_path": str(cram_p),
    }
    invs = build_arm_invocations(
        rows["C08-D3"], [item], READONLY_BIN, media_tmp_cache, refs, include_subarms=True
    )
    by_arm = {inv.arm_id: inv for inv in invs}
    # Modern primary arms cover all 5 canonical primary contigs (never the 3 decoys)
    for modern_id in ("Arm_B1", "Arm_B2", "Arm_B2_cal"):
        assert [s.contig for s in by_arm[modern_id].contig_shards] == ["chr1", "chr2", "chr3", "chr21", "chr22"]
    # Arm_A, SubArm_*, and UC-* stay capped to the 3-contig stratum (chr1, chr21, chr22)
    assert [s.contig for s in by_arm["Arm_A"].contig_shards] == ["chr1", "chr21", "chr22"]
    assert [s.contig for s in by_arm["SubArm_fisher"].contig_shards] == ["chr1", "chr21", "chr22"]
    uc_arms = [inv for inv in invs if inv.arm_id.startswith("UC-")]
    assert uc_arms and all([s.contig for s in inv.contig_shards] == ["chr1", "chr21", "chr22"] for inv in uc_arms)


# ---------------------------------------------------------------------------
# 7. SubArm_* CLI mode guards (--pileup-sort Simple-only, all 86 cohorts audit)
# ---------------------------------------------------------------------------


def test_subarm_pileup_sort_and_mode_gating_across_simple_somatic_amplicon_splice(
    media_tmp_cache: pathlib.Path,
    live_manifest: dict,
) -> None:
    """
    Regression proof for w03_p5 C12-D4 failure (`unsupported: --pileup-sort is only
    supported in Simple pileup mode ... resolved mode: Somatic`) and full mode-gating
    coverage across Simple, Paired Somatic (C12-D4), Amplicon (8-col BED), and Splice.
    """
    rows = {r.dataset_id: r for r in load_claims_matrix(MATRIX_PATH)}
    refs = live_manifest["references"]

    # 1. Simple WGS C12-D1 / C12-D2 / C12-D3 MUST emit SubArm_pileup_sort, SubArm_header_h, SubArm_csi
    for simple_c12 in ("C12-D1", "C12-D2", "C12-D3"):
        items = resolve_cohort_items(rows[simple_c12], live_manifest)
        invs = build_arm_invocations(
            rows[simple_c12], items, READONLY_BIN, media_tmp_cache, refs, include_subarms=True
        )
        by_arm = {inv.arm_id: inv for inv in invs}
        assert "SubArm_pileup_sort" in by_arm, f"{simple_c12} must emit SubArm_pileup_sort"
        assert "SubArm_header_h" in by_arm
        assert "SubArm_csi" in by_arm
        ps = by_arm["SubArm_pileup_sort"]
        assert "--emit-intermediate" in ps.argv and "-p" in ps.argv and "--pileup-sort" in ps.argv
        assert "--tbi" not in ps.argv and "--csi" not in ps.argv
        assert resolve_vardictrust_mode(ps.argv, bed8_valid=False) == "Simple"

    # 1b. Simple 4-col BED on non-WGS C12 also resolves Simple -> emits SubArm_pileup_sort
    c12_capture_cohort = dataclasses.replace(rows["C12-D2"], library_prep="HYBRID_CAPTURE_WES")
    c12_bed4_item = {
        "id": "C12_BED4_SINGLE",
        "dataset_id": "C12-D2",
        "ref_fasta_id": "GRCh38.d1.vd1",
        "dest": "pods/P3/c12_bed4.cram",
        "bed_path": str(MOESM10_BED),
    }
    invs_c12_bed4 = build_arm_invocations(
        c12_capture_cohort, [c12_bed4_item], READONLY_BIN, media_tmp_cache, refs, include_subarms=True
    )
    assert any(inv.arm_id == "SubArm_pileup_sort" for inv in invs_c12_bed4)

    # 2. Paired Somatic C12-D4 (P5_C12D4_FFG_IL_T_6h_vs_P5_C12D4_FFG_IL_N_6h) MUST NEVER emit SubArm_pileup_sort
    c12d4_items = resolve_cohort_items(rows["C12-D4"], live_manifest)
    invs_c12d4 = build_arm_invocations(
        rows["C12-D4"], c12d4_items, READONLY_BIN, media_tmp_cache, refs, include_subarms=True
    )
    c12d4_ids = {inv.arm_id for inv in invs_c12d4}
    assert "SubArm_pileup_sort" not in c12d4_ids, "Paired Somatic C12-D4 must NOT emit SubArm_pileup_sort"
    assert all("--pileup-sort" not in inv.argv for inv in invs_c12d4)
    # Companion C12/somatic sub-arms MUST still be emitted and resolve Somatic cleanly
    for expected_arm in (
        "SubArm_header_h",
        "SubArm_csi",
        "SubArm_switch57_loo",
        "SubArm_chimeric",
        "SubArm_fisher",
        "SubArm_unique_u",
        "SubArm_no_realign_k0",
        "SubArm_ext_nuc_X",
        "SubArm_ext_reg_x",
    ):
        assert expected_arm in c12d4_ids, f"C12-D4 missing valid somatic sub-arm {expected_arm}"
    for inv in invs_c12d4:
        if inv.mode not in ("soc_published", "soc_local"):
            assert resolve_vardictrust_mode(inv.argv, bed8_valid=False) == "Somatic"

    # Explicit arms_filter=("SubArm_pileup_sort",) on paired C12-D4 returns [] cleanly
    assert (
        build_arm_invocations(
            rows["C12-D4"],
            c12d4_items,
            READONLY_BIN,
            media_tmp_cache,
            refs,
            include_subarms=True,
            arms_filter=("SubArm_pileup_sort",),
        )
        == []
    )
    # Whereas on single-sample C12-D1 it returns the single SubArm_pileup_sort invocation
    c12d1_filtered = build_arm_invocations(
        rows["C12-D1"],
        resolve_cohort_items(rows["C12-D1"], live_manifest),
        READONLY_BIN,
        media_tmp_cache,
        refs,
        include_subarms=True,
        arms_filter=("SubArm_pileup_sort",),
    )
    assert [inv.arm_id for inv in c12d1_filtered] == ["SubArm_pileup_sort"]

    # 3. Amplicon (8-col BED) MUST NEVER emit SubArm_pileup_sort or SubArm_ext_reg_x
    c12_amp_cohort = dataclasses.replace(rows["C12-D2"], library_prep="TWO_PRIMER_AMPLICON")
    c12_bed8_item = {
        "id": "C12_BED8_AMP",
        "dataset_id": "C12-D2",
        "ref_fasta_id": "GRCh38.d1.vd1",
        "dest": "pods/P3/c12_amp.cram",
        "bed_path": str(S7_BED),
    }
    invs_c12_amp = build_arm_invocations(
        c12_amp_cohort, [c12_bed8_item], READONLY_BIN, media_tmp_cache, refs, include_subarms=True
    )
    c12_amp_ids = {inv.arm_id for inv in invs_c12_amp}
    assert "SubArm_pileup_sort" not in c12_amp_ids
    assert "SubArm_ext_reg_x" not in c12_amp_ids
    assert "SubArm_header_h" in c12_amp_ids
    assert "SubArm_csi" in c12_amp_ids

    # 4. Splice mode (C10-D1) MUST NEVER emit SubArm_pileup_sort or --tbi/--csi
    c10_items = [
        it
        for it in resolve_cohort_items(rows["C10-D1"], live_manifest)
        if str(it.get("dest", "")).endswith((".bam", ".cram"))
    ][:1]
    invs_c10 = build_arm_invocations(
        rows["C10-D1"], c10_items, READONLY_BIN, media_tmp_cache, refs, include_subarms=True
    )
    for inv in invs_c10:
        if inv.mode in ("soc_published", "soc_local"):
            continue
        assert "--pileup-sort" not in inv.argv
        assert "--tbi" not in inv.argv and "--csi" not in inv.argv
        assert resolve_vardictrust_mode(inv.argv, bed8_valid=False) == "Splicing"

    # 5. Fail-closed _validate_vardictrust_argv unit guards matching lib.rs:6273-6458
    base_simple = [
        str(READONLY_BIN),
        "-G",
        "ref.fa",
        "-b",
        "single.bam",
        "-N",
        "S1",
        "--compat=off",
        "-R",
        "chr1:1-1000",
        "--emit-intermediate",
        "-p",
        "--pileup-sort",
        "--output",
        "out.var",
        "--stats-json",
        "out.stats.json",
    ]
    _validate_vardictrust_argv(base_simple, arm_id="SubArm_pileup_sort", bed8_valid=False)

    # 5a. Paired BAM + --pileup-sort -> ValueError (Somatic)
    paired_ps = [t if t != "single.bam" else "t.bam|n.bam" for t in base_simple]
    with pytest.raises(ValueError, match="Simple pileup mode.*Somatic"):
        _validate_vardictrust_argv(paired_ps, arm_id="SubArm_pileup_sort", bed8_valid=False)

    # 5b. 8-col BED (auto-detected Amplicon) + --pileup-sort -> ValueError (Amplicon)
    amp_ps = [
        str(READONLY_BIN),
        "-G",
        "ref.fa",
        "-b",
        "single.bam",
        "-N",
        "S1",
        "--compat=off",
        "-z",
        "--emit-intermediate",
        "-p",
        "--pileup-sort",
        "--output",
        "out.var",
        "--stats-json",
        "out.stats.json",
        str(S7_BED),
    ]
    with pytest.raises(ValueError, match="Simple pileup mode.*Amplicon"):
        _validate_vardictrust_argv(amp_ps, arm_id="SubArm_pileup_sort", bed8_valid=True)

    # 5c. Splice (-i) + --pileup-sort -> ValueError (Splicing)
    splice_ps = [*base_simple[:-4], "-i", *base_simple[-4:]]
    with pytest.raises(ValueError, match="Simple pileup mode.*Splicing"):
        _validate_vardictrust_argv(splice_ps, arm_id="SubArm_pileup_sort", bed8_valid=False)

    # 5d. Missing -p or missing --emit-intermediate -> ValueError
    with pytest.raises(ValueError, match="-p/--pileup"):
        _validate_vardictrust_argv(
            [t for t in base_simple if t != "-p"], arm_id="SubArm_pileup_sort", bed8_valid=False
        )
    with pytest.raises(ValueError, match="--emit-intermediate"):
        _validate_vardictrust_argv(
            [t for t in base_simple if t != "--emit-intermediate"],
            arm_id="SubArm_pileup_sort",
            bed8_valid=False,
        )

    # 5e. --preset conflicts (--preset + --compat=vardictjava, --preset amplicon + -R/-i, -sp + -R)
    preset_base = [
        str(READONLY_BIN),
        "-G",
        "ref.fa",
        "-b",
        "single.bam",
        "-N",
        "S1",
        "--preset",
        "wgs",
        "-R",
        "chr1:1-1000",
        "--output",
        "out.vcf.gz",
        "--stats-json",
        "out.stats.json",
        "--tbi",
    ]
    with pytest.raises(ValueError, match="--preset cannot be combined"):
        _validate_vardictrust_argv(
            [*preset_base, "--compat=vardictjava"], arm_id="Arm_bad", bed8_valid=False
        )
    with pytest.raises(ValueError, match="--preset amplicon cannot be combined with -R"):
        _validate_vardictrust_argv(
            [t if t != "wgs" else "amplicon" for t in preset_base],
            arm_id="Arm_bad",
            bed8_valid=True,
        )
    with pytest.raises(ValueError, match="--preset amplicon cannot be combined with -i"):
        _validate_vardictrust_argv(
            [
                str(READONLY_BIN),
                "-G",
                "ref.fa",
                "-b",
                "single.bam",
                "-N",
                "S1",
                "--preset",
                "amplicon",
                "-i",
                "--output",
                "out.splice.tsv",
                "--stats-json",
                "out.stats.json",
                str(S7_BED),
            ],
            arm_id="Arm_bad",
            bed8_valid=True,
        )
    with pytest.raises(ValueError, match="-sp/--amplicon-single-primer"):
        _validate_vardictrust_argv(
            [*preset_base, "-sp"], arm_id="Arm_bad", bed8_valid=True
        )

    # 6. Live VarDictRust binary proof on real Colo829 BAM + hg19.fa:
    #    - Single-sample Simple C12-D1 SubArm_pileup_sort succeeds (rc=0, exceptions_caught=0)
    #    - Paired Somatic C12-D4 generated sub-arms (incl. SubArm_header_h, SubArm_csi,
    #      SubArm_switch57_loo, SubArm_chimeric, SubArm_fisher) all succeed (rc=0)
    #    - Paired Somatic with forced --pileup-sort reproduces exact upstream unsupported error
    colo_bam = VJ_BAMS_DIR / "Colo829-18_S3-sort.bam"
    hg19_fa = VJ_FASTAS_DIR / "hg19.fa"
    live_refs = {"HG19_test": {"fasta_path": str(hg19_fa)}}

    live_c12d1_item = {
        "id": "LIVE_C12D1_SIMPLE",
        "dataset_id": "C12-D1",
        "ref_fasta_id": "HG19_test",
        "dest": str(colo_bam),
        "bam_path": str(colo_bam),
        "region": "chr1:755918-756117",
        "sample_name": "SAMPLE",
    }
    live_c12d1_ps = build_arm_invocations(
        rows["C12-D1"],
        [live_c12d1_item],
        READONLY_BIN,
        media_tmp_cache,
        live_refs,
        include_subarms=True,
        arms_filter=("SubArm_pileup_sort",),
    )
    assert len(live_c12d1_ps) == 1
    ps_inv = live_c12d1_ps[0]
    ps_inv.out_path.parent.mkdir(parents=True, exist_ok=True)
    ps_inv.stats_json_path.parent.mkdir(parents=True, exist_ok=True)
    ps_res = subprocess.run(ps_inv.argv, capture_output=True, text=True, check=False)
    assert ps_res.returncode == 0, f"Simple SubArm_pileup_sort failed: {ps_res.stderr}"
    assert json.loads(ps_inv.stats_json_path.read_text(encoding="utf-8"))["exceptions_caught"] == 0

    live_c12d4_items = [
        {
            "id": "P5_C12D4_FFG_IL_T_6h",
            "dataset_id": "C12-D4",
            "ref_fasta_id": "HG19_test",
            "dest": str(colo_bam),
            "bam_path": str(colo_bam),
            "region": "chr1:755918-756117",
            "sample_name": "TUMOR",
        },
        {
            "id": "P5_C12D4_FFG_IL_N_6h",
            "dataset_id": "C12-D4",
            "ref_fasta_id": "HG19_test",
            "dest": str(colo_bam),
            "bam_path": str(colo_bam),
            "region": "chr1:755918-756117",
            "sample_name": "NORMAL",
        },
    ]
    live_c12d4_invs = build_arm_invocations(
        rows["C12-D4"],
        live_c12d4_items,
        READONLY_BIN,
        media_tmp_cache,
        live_refs,
        include_subarms=True,
        arms_filter=("SubArms",),
    )
    assert "SubArm_pileup_sort" not in {inv.arm_id for inv in live_c12d4_invs}
    for inv in live_c12d4_invs:
        inv.out_path.parent.mkdir(parents=True, exist_ok=True)
        inv.stats_json_path.parent.mkdir(parents=True, exist_ok=True)
        proc = subprocess.run(inv.argv, capture_output=True, text=True, check=False)
        assert proc.returncode == 0, (
            f"C12-D4 {inv.arm_id} failed (rc={proc.returncode}): {proc.stderr}\nargv={inv.argv}"
        )
        assert json.loads(inv.stats_json_path.read_text(encoding="utf-8"))["exceptions_caught"] == 0

    # Confirm upstream binary indeed rejects forced --pileup-sort on paired somatic
    forced_bad_out = media_tmp_cache / "tmp" / "forced_bad_ps.var"
    forced_bad_stats = media_tmp_cache / "tmp" / "forced_bad_ps.stats.json"
    forced_bad_out.parent.mkdir(parents=True, exist_ok=True)
    bad_proc = subprocess.run(
        [
            str(READONLY_BIN),
            "-G",
            str(hg19_fa),
            "-b",
            f"{colo_bam}|{colo_bam}",
            "-N",
            "TUMOR|NORMAL",
            "--compat=off",
            "-R",
            "chr1:755918-756117",
            "--emit-intermediate",
            "-p",
            "--pileup-sort",
            "--output",
            str(forced_bad_out),
            "--stats-json",
            str(forced_bad_stats),
        ],
        capture_output=True,
        text=True,
        check=False,
    )
    assert bad_proc.returncode != 0
    assert "unsupported: --pileup-sort is only supported in Simple pileup mode" in bad_proc.stderr
    assert "resolved mode: Somatic" in bad_proc.stderr


def test_all_86_cohorts_every_generated_arm_complies_with_vardictrust_core_mode_rules(
    media_tmp_cache: pathlib.Path,
    live_manifest: dict,
) -> None:
    """
    Exhaustive matrix audit across ALL 86 cohorts (72 primaries + 14 HPC splits):
    every generated VarDictRust invocation (including every contig shard and Gate G arm)
    must pass all `vardictrust-core` (`lib.rs` + `cli.rs`) mode-compatibility rules with
    zero `unsupported:` incompatibilities.
    """
    rows = load_claims_matrix(MATRIX_PATH)
    assert len(rows) == 86
    refs = live_manifest["references"]

    # Audit against isolated cache AND (when staged) real STUDY_CACHE_DIR so staged 8-col
    # amplicon BEDs (C05-D2, C06-D1, C06-D3, C13-D3) are exercised end-to-end too.
    audit_caches: list[tuple[str, pathlib.Path]] = [("isolated", media_tmp_cache)]
    if (STUDY_CACHE_DIR / "prestage" / "static" / "truth").is_dir():
        audit_caches.append(("staged_prestage", STUDY_CACHE_DIR))

    unsupported_flags = {"-C", "-Z", "-downsample", "--downsample"}
    checked_runs = 0
    seen_modes: set[str] = set()

    for label, cache_root in audit_caches:
        for cohort in rows:
            items = resolve_cohort_items(cohort, live_manifest)
            invs = build_arm_invocations(
                cohort,
                items,
                READONLY_BIN,
                cache_root,
                refs,
                gate_g_bin=READONLY_BIN,
                gate_g_mask="0x3F",
                include_subarms=True,
            )
            for inv in invs:
                if inv.mode in ("soc_published", "soc_local"):
                    continue
                concrete_runs = list(inv.contig_shards) if inv.contig_shards else [inv]
                for run in concrete_runs:
                    checked_runs += 1
                    argv = run.argv
                    ctx = f"[{label}] {cohort.dataset_id}/{run.item_id}/{run.arm_id}"

                    # No known-unimplemented VarDictJava flags or -VS STRICT
                    assert not (unsupported_flags & set(argv)), f"{ctx}: unsupported flag in {argv}"
                    if "-VS" in argv or "--VS" in argv:
                        vs_idx = argv.index("-VS") if "-VS" in argv else argv.index("--VS")
                        assert argv[vs_idx + 1].upper() != "STRICT", f"{ctx}: -VS STRICT unsupported"

                    has_region = "-R" in argv or "--region" in argv or any(
                        t.startswith("--region=") for t in argv
                    )
                    bed_tok = argv[-1] if (not has_region and not argv[-1].startswith("-")) else None
                    bed8 = bool(bed_tok and validate_bed8_for_amplicon(bed_tok))

                    # Fail-closed validator must accept every emitted invocation
                    _validate_vardictrust_argv(
                        argv,
                        arm_id=run.arm_id,
                        bed8_valid=bed8,
                        is_wgs_sv_arm_a=(run.arm_id == "Arm_A" and cohort.library_prep in {"PCR_FREE_WGS", "FFPE_WGS", "HIFI_SMRTBELL", "ONT_LSK114_UL"}),
                    )

                    rmode = resolve_vardictrust_mode(argv, bed8_valid=bed8)
                    seen_modes.add(rmode)

                    # --pileup-sort strictly Simple + -p + --emit-intermediate (lib.rs:6335-6351)
                    if "--pileup-sort" in argv:
                        assert "-p" in argv and "--emit-intermediate" in argv, f"{ctx}: {argv}"
                        assert rmode == "Simple", f"{ctx}: --pileup-sort resolved to {rmode}"

                    # Paired amplicon VCF under parity (#378, lib.rs:6374) only if expected_unsupported=True
                    bam_spec = argv[argv.index("-b") + 1]
                    paired = "|" in bam_spec
                    preset = argv[argv.index("--preset") + 1] if "--preset" in argv else None
                    compat = next((t.split("=", 1)[1] for t in argv if t.startswith("--compat=")), None)
                    is_parity = preset is None and (
                        compat is None or compat.lower() in ("vardictjava", "vardictjava-1.8.3", "1.8.3")
                    )
                    if rmode == "Amplicon" and paired and is_parity and "--emit-intermediate" not in argv:
                        assert run.expected_unsupported is True, (
                            f"{ctx}: unexpected paired amplicon VCF under parity mode: {argv}"
                        )

                    # -x region extension must never be emitted on 8-col amplicon BEDs
                    if bed8:
                        assert "-x" not in argv, f"{ctx}: -x emitted on 8-col amplicon BED: {argv}"

                    # --vcf conflicts with --emit-intermediate / -i (cli.rs:795)
                    if "--vcf" in argv:
                        assert "--emit-intermediate" not in argv and "-i" not in argv and "--splice" not in argv

    assert checked_runs >= 15_000, f"Expected >=15,000 concrete invocations audited, got {checked_runs}"
    expected_modes = {"Simple", "Somatic", "Splicing"}
    if (STUDY_CACHE_DIR / "prestage" / "static" / "truth").is_dir():
        expected_modes.add("Amplicon")
    assert expected_modes.issubset(seen_modes), f"Missing modes in audit: {expected_modes - seen_modes}"


def test_c07d4_and_seqc2_bed_contig_harmonization_with_live_binary(
    media_tmp_cache: pathlib.Path,
) -> None:
    """
    Regression test for `w01_pilot` (`P2`) `C07-D4` (`Arm_A`) CRAM failure:
    `Error: I/O: invalid reference sequence name` (`bam.rs:9537` / `bam.rs:3114`).
    1. Verifies `harmonize_bed_for_reference` fast-path (clean BED untouched), GRCh38 `*_alt`
       contig filtering, `chr`/no-`chr` and `chrM`/`MT` alias rewriting, `.bed.gz` support,
       paired alignment `@SQ` intersection, and `require_nonempty=True` fail-closed guard.
    2. Reproduces the exact `Error: I/O: invalid reference sequence name` failure against the
       live `vardictrust` binary on a real CRAM 3.1 when passing raw `C07-D4` `*_alt` contigs,
       then proves `build_arm_invocations` for `C07-D4` (`P2_C07D4_LBP_LL_T_1ng_vs_P2_C07D4_LBP_LL_N_10ng`)
       auto-harmonizes the BED so `Arm_A`, `Arm_B1`, and `Arm_B2` all exit 0 with 0 exceptions.
    """
    import gzip
    import shutil
    import pysam
    from lib.caller_arms import harmonize_bed_for_reference

    assert READONLY_BIN.is_file(), f"Read-only VarDictRust binary missing: {READONLY_BIN}"
    hg19_fa = REPO_ROOT / "VarDictJava" / "testdata" / "fastas" / "hg19.fa"
    colo_bam = (
        REPO_ROOT
        / "VarDictJava"
        / "src"
        / "test"
        / "resources"
        / "com"
        / "astrazeneca"
        / "vardict"
        / "integrationtests"
        / "Colo829-18_S3-sort.bam"
    )
    assert hg19_fa.is_file() and colo_bam.is_file()

    # 1. Unit contract checks on harmonize_bed_for_reference
    fake_fa = media_tmp_cache / "prestage" / "static" / "ref" / "GRCh38.noalt.fa"
    fake_fa.parent.mkdir(parents=True, exist_ok=True)
    fake_fa.write_text(">chr1\nACGT\n", encoding="utf-8")
    pathlib.Path(f"{fake_fa}.fai").write_text(
        "chr1\t248956422\t6\t60\t61\n"
        "chr22\t50818468\t250000000\t60\t61\n"
        "chrM\t16569\t301000000\t60\t61\n",
        encoding="utf-8",
    )

    clean_bed = media_tmp_cache / "tmp" / "clean.bed"
    clean_bed.parent.mkdir(parents=True, exist_ok=True)
    clean_bed.write_text("chr1\t100\t200\tTP53\nchr22\t300\t400\tCHEK2\n", encoding="utf-8")
    assert (
        harmonize_bed_for_reference(clean_bed, fasta_path=fake_fa, study_root=media_tmp_cache)
        == clean_bed
    )

    # Alias rewriting (1 -> chr1, MT -> chrM) + dropping all 6 C07-D4 *_alt contigs (.bed.gz)
    mixed_bed_gz = media_tmp_cache / "tmp" / "mixed_alt.bed.gz"
    with gzip.open(mixed_bed_gz, "wt", encoding="utf-8") as gz:
        gz.write("#header\n")
        gz.write("1\t1000\t1200\tGENE1\n")
        gz.write("MT\t100\t200\tMT_ND1\n")
        for alt_ctg in (
            "chr1_KI270766v1_alt",
            "chr7_KI270803v1_alt",
            "chr15_KI270850v1_alt",
            "chr17_KI270909v1_alt",
            "chr19_KI270938v1_alt",
            "chr22_KI270879v1_alt",
        ):
            gz.write(f"{alt_ctg}\t100\t200\tALT_EXON\n")
    harm_mixed = harmonize_bed_for_reference(
        mixed_bed_gz, fasta_path=fake_fa, study_root=media_tmp_cache
    )
    assert harm_mixed != mixed_bed_gz and harm_mixed.is_file()
    assert harm_mixed.read_text(encoding="utf-8").splitlines() == [
        "chr1\t1000\t1200\tGENE1",
        "chrM\t100\t200\tMT_ND1",
    ]

    # Fail-closed guard when require_nonempty=True and 0 contigs overlap
    only_alt_bed = media_tmp_cache / "tmp" / "only_alt.bed"
    only_alt_bed.write_text("chr22_KI270879v1_alt\t270300\t270497\n", encoding="utf-8")
    with pytest.raises(ValueError, match="0 intervals compatible"):
        harmonize_bed_for_reference(
            only_alt_bed,
            fasta_path=fake_fa,
            study_root=media_tmp_cache,
            require_nonempty=True,
        )

    # 2. Live binary repro & fix on real CRAM 3.1 (built from Colo829-18_S3-sort.bam + hg19.fa)
    cram_t = media_tmp_cache / "prestage" / "a1_cram" / "C07-D4_LBP_LL_T_1ng.exome.cram"
    cram_n = media_tmp_cache / "prestage" / "a1_cram" / "C07-D4_LBP_LL_N_10ng.exome.cram"
    cram_t.parent.mkdir(parents=True, exist_ok=True)
    with pysam.AlignmentFile(str(colo_bam), "rb") as src_bam:
        hdr = src_bam.header.to_dict()
        # Keep only chr1 @SQ so we also exercise strict @SQ subset intersection vs hg19.fa.fai (7 contigs)
        hdr["SQ"] = [sq for sq in hdr.get("SQ", []) if sq.get("SN") == "chr1"]
        with pysam.AlignmentFile(
            str(cram_t), "wc", header=hdr, reference_filename=str(hg19_fa)
        ) as dst_cram:
            for read in src_bam.fetch("chr1", 755900, 756200):
                read.reference_id = 0
                if read.next_reference_id not in (-1, 0):
                    read.next_reference_id = -1
                    read.next_reference_start = -1
                dst_cram.write(read)
    pysam.index(str(cram_t))
    shutil.copy2(cram_t, cram_n)
    shutil.copy2(pathlib.Path(f"{cram_t}.crai"), pathlib.Path(f"{cram_n}.crai"))

    c07d4_raw_bed = media_tmp_cache / "prestage" / "static" / "truth" / "seqc2_hg38.exome_regions.bed"
    c07d4_raw_bed.parent.mkdir(parents=True, exist_ok=True)
    c07d4_raw_bed.write_text(
        "chr1\t755917\t756117\n"
        "chr7\t1000\t1200\n"
        "chr1_KI270766v1_alt\t1658\t1778\n"
        "chr7_KI270803v1_alt\t364474\t364832\n"
        "chr15_KI270850v1_alt\t1000\t1200\n"
        "chr17_KI270909v1_alt\t1000\t1200\n"
        "chr19_KI270938v1_alt\t1000\t1200\n"
        "chr22_KI270879v1_alt\t270300\t270497\n",
        encoding="utf-8",
    )

    # Raw BED on paired CRAM reproduces exact w01_pilot stderr
    raw_out = media_tmp_cache / "tmp" / "c07d4_raw.vcf.gz"
    raw_st = media_tmp_cache / "tmp" / "c07d4_raw.stats.json"
    bad_proc = subprocess.run(
        [
            str(READONLY_BIN),
            "-G",
            str(hg19_fa),
            "-b",
            f"{cram_t}|{cram_n}",
            "-N",
            "TUMOR|NORMAL",
            "--compat=vardictjava",
            "-c",
            "1",
            "-S",
            "2",
            "-E",
            "3",
            "-g",
            "4",
            "-z",
            "--output",
            str(raw_out),
            "--stats-json",
            str(raw_st),
            "--tbi",
            str(c07d4_raw_bed),
        ],
        capture_output=True,
        text=True,
        check=False,
    )
    assert bad_proc.returncode == 1
    assert "invalid reference sequence name" in bad_proc.stderr

    # build_arm_invocations for C07-D4 auto-harmonizes against hg19.fa.fai & paired CRAM @SQ (chr1 only!)
    rows = {r.dataset_id: r for r in load_claims_matrix(MATRIX_PATH)}
    c07d4_items = [
        {
            "id": "P2_C07D4_LBP_LL_T_1ng",
            "pod_id": "P2",
            "dataset_id": "C07-D4",
            "ref_fasta_id": "GRCh38.d1.vd1",
            "dest": "a1_cram/C07-D4_LBP_LL_T_1ng.exome.cram",
            "bed_path": "static/truth/seqc2_hg38.exome_regions.bed",
        },
        {
            "id": "P2_C07D4_LBP_LL_N_10ng",
            "pod_id": "P2",
            "dataset_id": "C07-D4",
            "ref_fasta_id": "GRCh38.d1.vd1",
            "dest": "a1_cram/C07-D4_LBP_LL_N_10ng.exome.cram",
            "bed_path": "static/truth/seqc2_hg38.exome_regions.bed",
        },
    ]
    invs = build_arm_invocations(
        rows["C07-D4"],
        c07d4_items,
        READONLY_BIN,
        media_tmp_cache,
        {"GRCh38.d1.vd1": {"fasta_path": str(hg19_fa)}},
        include_subarms=False,
        arms_filter=("Arm_A", "Arm_B1", "Arm_B2"),
    )
    assert {i.arm_id for i in invs} == {"Arm_A", "Arm_B1", "Arm_B2"}
    for inv in invs:
        bed_used = pathlib.Path(inv.argv[-1])
        assert bed_used != c07d4_raw_bed and bed_used.is_file()
        # Both *_alt contigs (missing from .fai) AND chr7 (missing from CRAM @SQ) were stripped!
        assert bed_used.read_text(encoding="utf-8").splitlines() == ["chr1\t755917\t756117"]
        inv.out_path.parent.mkdir(parents=True, exist_ok=True)
        inv.stats_json_path.parent.mkdir(parents=True, exist_ok=True)
        ok_proc = subprocess.run(inv.argv, capture_output=True, text=True, check=False)
        assert ok_proc.returncode == 0, f"C07-D4 {inv.arm_id} failed: {ok_proc.stderr}"
        assert json.loads(inv.stats_json_path.read_text(encoding="utf-8"))["exceptions_caught"] == 0


def test_all_p1_to_p10b_cohorts_bed_and_region_contig_compatibility_against_ref_fai(
    media_tmp_cache: pathlib.Path,
    live_manifest: dict,
) -> None:
    """
    Exhaustive `P1..P10b` contig-compatibility audit across ALL 16 compute pods and 86 cohorts:
    every calling BED, Arm_SoC BED, `-R` region shard, and `EvaluationUnitSpec.eval_bed` built by
    `build_colocated_pod_execution_plan` must reference ONLY contigs present in its assigned
    reference `.fai` (catching all `*_alt` / `GRCh38` vs `hs37d5` mismatches across `C07-D4`,
    `C07-D3`, `C18-D2`, `C04-D1`, `C04-D2`, `C14-D1`, `C14-D2`, and every remaining cohort).
    """
    from lib.oci_colocated_orchestrator import (
        ALL_COMPUTE_PODS,
        _remap_and_sanitize_oci_references,
        build_colocated_pod_execution_plan,
    )

    staged_prestage = STUDY_CACHE_DIR / "prestage"
    if not (staged_prestage / "static" / "ref" / "GRCh38.d1.vd1.fa.fai").is_file():
        pytest.skip("Staged reference .fai files not present under STUDY_CACHE_DIR")

    # Symlink read-only prestage inside media_tmp_cache so zero files are written to STUDY_CACHE_DIR
    audit_cache = media_tmp_cache / "p1_p10b_contig_audit"
    audit_cache.mkdir(parents=True, exist_ok=True)
    (audit_cache / "prestage").symlink_to(staged_prestage)

    refs = _remap_and_sanitize_oci_references(live_manifest["references"], audit_cache / "prestage")
    fai_by_ref: dict[str, dict[str, int]] = {}
    for ref_id, cfg in refs.items():
        fai_p = pathlib.Path(f"{cfg['fasta_path']}.fai")
        assert fai_p.is_file(), f"Missing .fai for {ref_id}: {fai_p}"
        fai_by_ref[ref_id] = {
            parts[0]: int(parts[1])
            for raw in fai_p.read_text(encoding="utf-8").splitlines()
            if len(parts := raw.split("\t")) >= 2 and parts[1].isdigit()
        }

    bed_contigs_cache: dict[pathlib.Path, set[str]] = {}

    def _bed_contigs(bp: pathlib.Path) -> set[str]:
        cached = bed_contigs_cache.get(bp)
        if cached is not None:
            return cached
        ctgs: set[str] = set()
        for raw in bp.read_text(encoding="utf-8", errors="replace").splitlines():
            s = raw.strip()
            if not s or s.startswith(("#", "track ", "browser ")):
                continue
            ctgs.add(s.split("\t", 1)[0])
        bed_contigs_cache[bp] = ctgs
        return ctgs

    bed_mismatches: list[str] = []
    region_mismatches: list[str] = []
    eval_mismatches: list[str] = []
    checked_pods: set[str] = set()
    verified_prev_broken: dict[str, int] = {}

    for pod_id in ALL_COMPUTE_PODS:
        plan = build_colocated_pod_execution_plan(
            pod_id,
            manifest_path=MANIFEST_PATH,
            cache_dir=audit_cache,
            vardictrust_bin=READONLY_BIN,
        )
        checked_pods.add(pod_id)

        for inv in plan.arm_invocations:
            fai = fai_by_ref[inv.ref_fasta_id]
            runs = list(inv.contig_shards) if inv.contig_shards else [inv]
            for run in runs:
                argv = run.argv
                if not argv:
                    continue
                if run.mode == "soc_local":
                    for tok in argv:
                        if tok.endswith((".bed", ".bed.gz")) and pathlib.Path(tok).is_file():
                            miss = sorted(_bed_contigs(pathlib.Path(tok)) - set(fai))
                            if miss:
                                bed_mismatches.append(
                                    f"{pod_id}/{run.dataset_id}/{run.arm_id} SoC BED {tok} missing {miss}"
                                )
                    continue
                if "-R" in argv:
                    reg = argv[argv.index("-R") + 1]
                    ctg, span = reg.split(":", 1)
                    st_s, en_s = span.split("-", 1)
                    if ctg not in fai or int(en_s) > fai[ctg] or int(st_s) < 1:
                        region_mismatches.append(
                            f"{pod_id}/{run.dataset_id}/{run.arm_id} -R {reg} invalid for {run.ref_fasta_id}"
                        )
                elif argv[-1].endswith((".bed", ".bed.gz")):
                    bp = pathlib.Path(argv[-1])
                    assert bp.is_file(), f"Missing calling BED {bp} for {pod_id}/{run.dataset_id}"
                    ctgs = _bed_contigs(bp)
                    assert ctgs, f"Empty calling BED {bp} for {pod_id}/{run.dataset_id}"
                    miss = sorted(ctgs - set(fai))
                    if miss:
                        bed_mismatches.append(
                            f"{pod_id}/{run.dataset_id}/{run.arm_id} BED {bp} missing {miss}"
                        )
                    if run.dataset_id in ("C07-D4", "C07-D3", "C18-D2", "C04-D1", "C04-D2", "C14-D1", "C14-D2"):
                        assert not any("_alt" in c for c in ctgs)
                        verified_prev_broken[run.dataset_id] = verified_prev_broken.get(run.dataset_id, 0) + 1

        for eu in plan.evaluation_units:
            fai = fai_by_ref[eu.ref_fasta_id]
            if eu.eval_bed is not None and eu.eval_bed.is_file():
                ctgs = _bed_contigs(eu.eval_bed)
                miss = sorted(ctgs - set(fai))
                if miss:
                    eval_mismatches.append(
                        f"{pod_id}/{eu.dataset_id}/{eu.item_id} eval_bed {eu.eval_bed} missing {miss}"
                    )

    assert checked_pods == set(ALL_COMPUTE_PODS)
    assert bed_mismatches == [], f"Calling/SoC BED contig mismatches:\n" + "\n".join(bed_mismatches[:20])
    assert region_mismatches == [], f"-R region contig mismatches:\n" + "\n".join(region_mismatches[:20])
    assert eval_mismatches == [], f"eval_bed contig mismatches:\n" + "\n".join(eval_mismatches[:20])
    assert set(verified_prev_broken) == {
        "C07-D4",
        "C07-D3",
        "C18-D2",
        "C04-D1",
        "C04-D2",
        "C14-D1",
        "C14-D2",
    }


def test_tn_pairing_matches_patient_and_mass_across_manifest():
    from lib.caller_arms import _pair_or_singleton_units
    from lib.cohort_stager import _extract_tn_pair_key, assess_pod_cohort_readiness, load_claims_matrix

    manifest = json.loads((STUDY_DIR / "config" / "plane0_pods_manifest.json").read_text(encoding="utf-8"))
    cohorts = {c.dataset_id: c for c in load_claims_matrix(STUDY_DIR / "config" / "claims_72_matrix.tsv")}

    # Verify all 8 C04-D4 pairs match patient ID (MPM659..MPM716, including MPM693)
    c04d4_items = [
        it for it in manifest["items"]
        if it.get("dataset_id") == "C04-D4" and str(it.get("dest", "")).endswith(".cram")
    ]
    c04d4_units = _pair_or_singleton_units(cohorts["C04-D4"], c04d4_items, pathlib.Path("/tmp/fake_prestage"))
    assert len(c04d4_units) == 8
    for u in c04d4_units:
        t_id, n_id = u["item_id"].split("_vs_", 1)
        assert _extract_tn_pair_key(t_id) == _extract_tn_pair_key(n_id), u["item_id"]

    # Verify all 7 C07-D4 pairs match library + input mass (LL/IL, 1ng/10ng/100ng/250ng)
    c07d4_items = [
        it for it in manifest["items"]
        if it.get("dataset_id") == "C07-D4" and str(it.get("dest", "")).endswith(".cram")
    ]
    c07d4_units = _pair_or_singleton_units(cohorts["C07-D4"], c07d4_items, pathlib.Path("/tmp/fake_prestage"))
    assert len(c07d4_units) == 7
    for u in c07d4_units:
        t_id, n_id = u["item_id"].split("_vs_", 1)
        assert _extract_tn_pair_key(t_id) == _extract_tn_pair_key(n_id), u["item_id"]

    # Verify single-normal cohorts still pair cleanly via fallback (C04-D1, C03-D3)
    for ds_id in ("C04-D1", "C03-D3"):
        ds_items = [
            it for it in manifest["items"]
            if it.get("dataset_id") == ds_id and str(it.get("dest", "")).endswith((".cram", ".bam"))
        ]
        units = _pair_or_singleton_units(cohorts[ds_id], ds_items, pathlib.Path("/tmp/fake_prestage"))
        assert len(units) == 1 and units[0]["paired"] is True, (ds_id, units)

    # Verify cohort_stager uses the exact same key matching (0 cross-patient C04-D4 units)
    fake_ps = pathlib.Path("/mnt/media_backups/vardictrust-clinical-v2-study-cache/nonexistent_fake_stager_p1")
    rep_p1 = assess_pod_cohort_readiness("P1", fake_ps, manifest, claims_matrix_path=STUDY_DIR / "config" / "claims_72_matrix.tsv")
    c04d4_uids = [u for u in rep_p1["missing_unit_ids"] if "C04D4" in u and "_vs_" in u]
    assert len(c04d4_uids) == 8
    for uid in c04d4_uids:
        t_id, n_id = uid.split("_vs_", 1)
        assert _extract_tn_pair_key(t_id) == _extract_tn_pair_key(n_id), uid


def test_tn_pairing_c14_c08d2_and_hpc6_tin():
    from lib.caller_arms import _pair_or_singleton_units
    from lib.cohort_stager import (
        assess_pod_cohort_readiness,
        load_claims_matrix,
        resolve_cohort_calling_items,
    )
    from lib.oci_colocated_orchestrator import build_colocated_pod_execution_plan

    manifest = json.loads((STUDY_DIR / "config" / "plane0_pods_manifest.json").read_text(encoding="utf-8"))
    cohorts = {c.dataset_id: c for c in load_claims_matrix(STUDY_DIR / "config" / "claims_72_matrix.tsv")}
    fake_ps = pathlib.Path("/mnt/media_backups/vardictrust-clinical-v2-study-cache/nonexistent_fake_stager_tn")

    # C14-D1: 4 paired fixation-timepoint units (T1h->N2h, T2h->N2h, T6h->N6h, T24h->N24h)
    c14d1_items = resolve_cohort_calling_items(cohorts["C14-D1"], manifest)
    c14d1_units = _pair_or_singleton_units(cohorts["C14-D1"], c14d1_items, fake_ps)
    assert len(c14d1_units) == 4 and all(u["paired"] for u in c14d1_units)
    assert {u["item_id"] for u in c14d1_units} == {
        "P1_C14D1_FFX_IL_T1h_vs_P1_C14D1_FFX_IL_N2h",
        "P1_C14D1_FFX_IL_T2h_vs_P1_C14D1_FFX_IL_N2h",
        "P1_C14D1_FFX_IL_T6h_vs_P1_C14D1_FFX_IL_N6h",
        "P1_C14D1_FFX_IL_T24h_vs_P1_C14D1_FFX_IL_N24h",
    }

    # C14-D2: 1 paired unit (T24h->N24h)
    c14d2_items = resolve_cohort_calling_items(cohorts["C14-D2"], manifest)
    c14d2_units = _pair_or_singleton_units(cohorts["C14-D2"], c14d2_items, fake_ps)
    assert [u["item_id"] for u in c14d2_units] == ["P1_C14D2_FFX_GZ_T24h_vs_P1_C14D2_FFX_GZ_N24h"]
    assert c14d2_units[0]["paired"] is True

    # C08-D2: paired with cross-cohort COLO829R normal
    c08d2_items = resolve_cohort_calling_items(cohorts["C08-D2"], manifest)
    c08d2_units = _pair_or_singleton_units(cohorts["C08-D2"], c08d2_items, fake_ps)
    assert [u["item_id"] for u in c08d2_units] == [
        "P6_C08D2_COLO829_75pct_ERR4093259_vs_P6_C03D3_COLO829R_ERR2752449"
    ]
    assert c08d2_units[0]["paired"] is True

    # HPC-6a & HPC-6b: 1 tumor x 2 contaminated TiN normals each
    hpc6a_items = resolve_cohort_calling_items(cohorts["HPC-6a"], manifest)
    hpc6a_units = _pair_or_singleton_units(cohorts["HPC-6a"], hpc6a_items, fake_ps)
    assert len(hpc6a_units) == 2 and all(u["paired"] for u in hpc6a_units)
    assert {u["item_id"] for u in hpc6a_units} == {
        "P5_C03D2_HCC1395_WGS_IL_T_1_vs_P5_HPC6a_HCC1395_TiN_1xT_33xN",
        "P5_C03D2_HCC1395_WGS_IL_T_1_vs_P5_HPC6a_HCC1395_TiN_3xT_31xN",
    }

    hpc6b_items = resolve_cohort_calling_items(cohorts["HPC-6b"], manifest)
    hpc6b_units = _pair_or_singleton_units(cohorts["HPC-6b"], hpc6b_items, fake_ps)
    assert len(hpc6b_units) == 2 and all(u["paired"] for u in hpc6b_units)
    assert {u["item_id"] for u in hpc6b_units} == {
        "P7_C03D4_Hs578_Tumor_Illumina_vs_P7_HPC6b_Hs578_TiN_1xT_33xN",
        "P7_C03D4_Hs578_Tumor_Illumina_vs_P7_HPC6b_Hs578_TiN_3xT_31xN",
    }

    # Sub-cohort prefix guard: HPC-9c never cross-pairs with HPC-9b normal
    mixed_hpc9 = [
        it for it in manifest["items"]
        if it.get("id") in ("P7_HPC9c_ClinONT_barcode01_cram", "P7_HPC9b_Hs578_Normal_ONT")
    ]
    hpc9c_units = _pair_or_singleton_units(cohorts["HPC-9c"], mixed_hpc9, fake_ps)
    assert all(not u["paired"] for u in hpc9c_units)

    # assess_pod_cohort_readiness agrees 1-to-1 on P1, P5b, P6b, P7
    rep_p1 = assess_pod_cohort_readiness("P1", fake_ps, manifest, claims_matrix_path=STUDY_DIR / "config" / "claims_72_matrix.tsv")
    assert {u["item_id"] for u in c14d1_units}.issubset(set(rep_p1["missing_unit_ids"]))
    assert "P1_C14D2_FFX_GZ_T24h_vs_P1_C14D2_FFX_GZ_N24h" in rep_p1["missing_unit_ids"]

    rep_p5b = assess_pod_cohort_readiness("P5b", fake_ps, manifest, claims_matrix_path=STUDY_DIR / "config" / "claims_72_matrix.tsv")
    assert {u["item_id"] for u in hpc6a_units}.issubset(set(rep_p5b["missing_unit_ids"]))

    rep_p6b = assess_pod_cohort_readiness("P6b", fake_ps, manifest, claims_matrix_path=STUDY_DIR / "config" / "claims_72_matrix.tsv")
    assert "P6_C08D2_COLO829_75pct_ERR4093259_vs_P6_C03D3_COLO829R_ERR2752449" in rep_p6b["missing_unit_ids"]

    rep_p7 = assess_pod_cohort_readiness("P7", fake_ps, manifest, claims_matrix_path=STUDY_DIR / "config" / "claims_72_matrix.tsv")
    assert {u["item_id"] for u in hpc6b_units}.issubset(set(rep_p7["missing_unit_ids"]))

    # Orchestrator plan: P6a must NOT include C08-D2; P6b emits somatic paired C08-D2 invocations
    plan_p6a = build_colocated_pod_execution_plan(
        "P6a",
        manifest_path=STUDY_DIR / "config" / "plane0_pods_manifest.json",
        cache_dir=fake_ps.parent,
        claims_matrix_path=STUDY_DIR / "config" / "claims_72_matrix.tsv",
        drive_archive="off",
        unseen_soc_mode="auto-canary",
    )
    assert all(inv.dataset_id != "C08-D2" for inv in plan_p6a.arm_invocations)

    plan_p6b = build_colocated_pod_execution_plan(
        "P6b",
        manifest_path=STUDY_DIR / "config" / "plane0_pods_manifest.json",
        cache_dir=fake_ps.parent,
        claims_matrix_path=STUDY_DIR / "config" / "claims_72_matrix.tsv",
        drive_archive="off",
        unseen_soc_mode="auto-canary",
    )
    c08d2_invs = [inv for inv in plan_p6b.arm_invocations if inv.dataset_id == "C08-D2" and inv.arm_id == "Arm_A"]
    assert len(c08d2_invs) == 1
    assert c08d2_invs[0].mode == "somatic"
    b_val = c08d2_invs[0].argv[c08d2_invs[0].argv.index("-b") + 1]
    assert "COLO829_75pct_ERR4093259" in b_val and "COLO829R_ERR2752449" in b_val and "|" in b_val
    assert "P6_C03D3_COLO829R_ERR2752449" in plan_p6b.required_retained_item_ids


def test_mutect2_duplicate_sm_reheaders_distinct_tumor_normal_samples(tmp_path):
    from lib.soc_local_wrappers import run_mutect2_pipeline

    ref_fa = tmp_path / "ref.fa"
    ref_fa.write_text(">chr1\nACGT\n", encoding="utf-8")
    t_bam = tmp_path / "tumor.bam"
    n_bam = tmp_path / "normal.bam"
    t_bam.write_bytes(b"BAM")
    n_bam.write_bytes(b"BAM")
    out_vcf = tmp_path / "out.vcf.gz"
    recorded: list[list[str]] = []

    def fake_runner(cmd, **kwargs):
        cl = [str(x) for x in cmd]
        recorded.append(cl)
        if cl[0].endswith("samtools") and len(cl) > 2 and cl[1] == "view" and cl[2] == "-H":
            return subprocess.CompletedProcess(
                cl, 0, "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:4\n@RG\tID:RG1\tSM:C04-D4\n", ""
            )
        if cl[0] == "bash" and "reheader" in cl[2]:
            return subprocess.CompletedProcess(cl, 0, "", "")
        return subprocess.CompletedProcess(cl, 0, "", "")

    with mock.patch("lib.soc_local_wrappers._detect_bam_sample_name", return_value="C04-D4"), mock.patch(
        "lib.soc_local_wrappers._resolve_tool", side_effect=lambda name, _env: name
    ):
        run_mutect2_pipeline(
            f"{t_bam}|{n_bam}",
            ref_fa,
            out_vcf,
            tmpdir=tmp_path,
            runner=fake_runner,
        )

    assert any(c[0] == "bash" and "reheader" in c[2] for c in recorded), recorded
    m2_call = next(c for c in recorded if c[0] == "gatk" and c[1] == "Mutect2")
    assert m2_call[m2_call.index("-tumor") + 1] == "C04-D4_TUMOR"
    assert m2_call[m2_call.index("-normal") + 1] == "C04-D4_NORMAL"

    # Already-distinct SM values must NOT trigger samtools reheader
    recorded.clear()
    with mock.patch(
        "lib.soc_local_wrappers._detect_bam_sample_name",
        side_effect=["MPM659_T", "MPM659_N"],
    ), mock.patch("lib.soc_local_wrappers._resolve_tool", side_effect=lambda name, _env: name):
        run_mutect2_pipeline(
            f"{t_bam}|{n_bam}",
            ref_fa,
            out_vcf,
            tmpdir=tmp_path,
            runner=fake_runner,
        )
    assert not any(c[0] == "bash" and "reheader" in c[2] for c in recorded), recorded
    m2_call2 = next(c for c in recorded if c[0] == "gatk" and c[1] == "Mutect2")
    assert m2_call2[m2_call.index("-tumor") + 1] == "MPM659_T"
    assert m2_call2[m2_call.index("-normal") + 1] == "MPM659_N"


def test_run_checked_preserves_stderr_tail_after_long_argv():
    from lib.soc_local_wrappers import _run_checked

    long_argv = ["gatk", "Mutect2"] + [f"--arg{i}={'x' * 60}" for i in range(25)]
    sentinel_err = "USER ERROR: Missing FASTA sequence dictionary for GRCh38.d1.vd1.fa"

    def fake_fail(cmd, **kwargs):
        return subprocess.CompletedProcess(cmd, 1, "", f"{'noise ' * 300}\n{sentinel_err}\n")

    with pytest.raises(RuntimeError) as exc_info:
        _run_checked(long_argv, runner=fake_fail, env={}, label="gatk Mutect2")

    msg = str(exc_info.value)
    assert sentinel_err in msg
    assert sentinel_err in msg[-600:]
    assert "cmd=gatk Mutect2" in msg and "..." in msg


def test_ensure_fasta_dict_symlinks_target_or_generates(tmp_path):
    from lib.soc_local_wrappers import _ensure_fasta_dict

    # Case 1: symlinked FASTA whose target dir has .dict -> symlink .dict alongside link
    target_dir = tmp_path / "real_ref"
    link_dir = tmp_path / "link_ref"
    target_dir.mkdir()
    link_dir.mkdir()
    real_fa = target_dir / "ref.fa"
    real_dict = target_dir / "ref.dict"
    real_fa.write_text(">chr1\nACGT\n", encoding="utf-8")
    real_dict.write_text("@HD\tVN:1.6\n", encoding="utf-8")
    link_fa = link_dir / "ref.fa"
    link_fa.symlink_to(real_fa)

    calls: list[list[str]] = []

    def fake_runner(cmd, **kwargs):
        calls.append([str(x) for x in cmd])
        out_idx = calls[-1].index("-o") + 1
        pathlib.Path(calls[-1][out_idx]).write_text("@HD\tVN:1.6\n", encoding="utf-8")
        return subprocess.CompletedProcess(cmd, 0, "", "")

    got_sym = _ensure_fasta_dict(link_fa, env={}, runner=fake_runner)
    assert got_sym == link_dir / "ref.dict"
    assert got_sym.is_symlink() and got_sym.resolve() == real_dict.resolve()
    assert calls == []

    # Case 2: standalone FASTA with no .dict anywhere -> invoke samtools dict atomically
    bare_dir = tmp_path / "bare_ref"
    bare_dir.mkdir()
    bare_fa = bare_dir / "bare.fa"
    bare_fa.write_text(">chr1\nACGT\n", encoding="utf-8")
    with mock.patch("lib.soc_local_wrappers._resolve_tool", return_value="samtools"):
        got_gen = _ensure_fasta_dict(bare_fa, env={}, runner=fake_runner)
    assert got_gen == bare_dir / "bare.dict"
    assert got_gen.is_file() and got_gen.read_text(encoding="utf-8").startswith("@HD")
    assert len(calls) == 1 and calls[0][:3] == ["samtools", "dict", str(bare_fa)]


def test_arm_a_stratum3_override_and_roc1_keep_dup_subarm(
    live_manifest: dict,
    media_tmp_cache: pathlib.Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    rows = {r.dataset_id: r for r in load_claims_matrix(MATRIX_PATH)}
    refs = live_manifest["references"]

    # 1. Default unset keeps 22-autosome Arm_A on C03-D4; VARDICTRUST_ARM_A_STRATUM3=1 forces 3-contig stratum
    monkeypatch.delenv("VARDICTRUST_ARM_A_STRATUM3", raising=False)
    c03d4_items = resolve_cohort_items(rows["C03-D4"], live_manifest)
    invs_full = build_arm_invocations(
        rows["C03-D4"], c03d4_items, READONLY_BIN, media_tmp_cache, refs, include_subarms=False, arms_filter=("Arm_A",)
    )
    assert len(invs_full) == 1
    assert len(invs_full[0].contig_shards) == 22

    monkeypatch.setenv("VARDICTRUST_ARM_A_STRATUM3", "1")
    invs_s3 = build_arm_invocations(
        rows["C03-D4"], c03d4_items, READONLY_BIN, media_tmp_cache, refs, include_subarms=False, arms_filter=("Arm_A",)
    )
    assert len(invs_s3) == 1
    assert [s.contig for s in invs_s3[0].contig_shards] == ["chr1", "chr21", "chr22"]

    # 2. C04-D3 and C07-D2 emit SubArm_keep_dup_F0x104 with --preset ctdna -F 0x104; non-ROC1 does not
    for roc_ds in ("C04-D3", "C07-D2"):
        r_items = [it for it in resolve_cohort_items(rows[roc_ds], live_manifest) if str(it.get("dest", "")).endswith(".cram")][:1]
        invs_r = build_arm_invocations(
            rows[roc_ds], r_items, READONLY_BIN, media_tmp_cache, refs, include_subarms=True, available_presets={"ctdna"}
        )
        hits = [i for i in invs_r if i.arm_id == "SubArm_keep_dup_F0x104"]
        assert len(hits) == 1, f"{roc_ds} must emit SubArm_keep_dup_F0x104"
        argv = hits[0].argv
        assert "--preset" in argv and argv[argv.index("--preset") + 1] == "ctdna"
        assert "-F" in argv and argv[argv.index("-F") + 1] == "0x104"

    non_roc_items = resolve_cohort_items(rows["C08-D3"], live_manifest)[:1]
    invs_nr = build_arm_invocations(
        rows["C08-D3"], non_roc_items, READONLY_BIN, media_tmp_cache, refs, include_subarms=True, available_presets={"ctdna", "wes"}
    )
    assert not any(i.arm_id == "SubArm_keep_dup_F0x104" for i in invs_nr)






