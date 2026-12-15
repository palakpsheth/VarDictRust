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
    build_arm_invocations,
    build_l0_multibam_invocation,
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
