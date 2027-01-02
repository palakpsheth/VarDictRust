# Real-data provenance: config/plane0_pods_manifest.json (Pod P6a real items:
# P6_C03D3_COLO829T_ERR2752450, P6_C03D3_COLO829R_ERR2752449, P6_C15D4_COLO829_Revio_HiFi_T,
# P6_C15D4_COLO829_Revio_HiFi_N, P6_C16D4_COLO829_ONT_SUP_T_PAU59949,
# P6_C16D4_COLO829_ONT_SUP_N_PAU59807; Pod P1 C05-D1 real items) and config/claims_72_matrix.tsv.
from __future__ import annotations

import json
import logging
from pathlib import Path
import shutil
from unittest import mock
import uuid

import pytest

from lib._conveyor import DEFAULT_CACHE_DIR, DEFAULT_MANIFEST, REPO_ROOT
from lib.cohort_stager import (
    PodManifest,
    assess_pod_cohort_readiness,
    materialize_pod,
)

COLO829_S3_BAM = (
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


@pytest.fixture
def stager_tmp_dir() -> Path:
    d = Path(DEFAULT_CACHE_DIR) / "tmp" / f"pytest_stager_{uuid.uuid4().hex[:8]}"
    d.mkdir(parents=True, exist_ok=True)
    yield d
    shutil.rmtree(d, ignore_errors=True)


def _write_p6a_manifest_slice(dst_path: Path) -> dict:
    full_manifest = json.loads(Path(DEFAULT_MANIFEST).read_text(encoding="utf-8"))
    p6a_items = [dict(it) for it in full_manifest["items"] if it.get("pod_id") == "P6a"]
    assert len(p6a_items) == 6
    sliced = {
        "schema_version": full_manifest["schema_version"],
        "description": full_manifest["description"],
        "min_free_gb": full_manifest["min_free_gb"],
        "min_avail_mem_gb": full_manifest["min_avail_mem_gb"],
        "blackout_window_local": dict(full_manifest["blackout_window_local"]),
        "prebake_pods": list(full_manifest["prebake_pods"]),
        "references": json.loads(json.dumps(full_manifest["references"])),
        "items": p6a_items,
    }
    dst_path.write_text(json.dumps(sliced, indent=2) + "\n", encoding="utf-8")
    return sliced


def test_materialize_pod_p6a_tolerates_partial_cohort_when_hifi_and_ont_pairs_ready(
    stager_tmp_dir: Path,
    caplog: pytest.LogCaptureFixture,
) -> None:
    """
    Reproduce w04_p6: P6_C03D3_COLO829T_ERR2752450 fails fasterq-dump (`failed=1`) while
    the other 5/6 items (COLO829R normal + C15-D4 COLO829 HiFi T/N + C16-D4 COLO829 ONT T/N)
    are staged on disk. `materialize_pod("P6a", ...)` must tolerate the partial failure,
    log a structured warning, record `partial_pod_materialization.jsonl`, and return a
    `PodManifest` listing ready cohorts `['C15-D4', 'C16-D4']` and missing `['C03-D3']`.
    """
    assert COLO829_S3_BAM.is_file()
    mf_path = stager_tmp_dir / "p6a_manifest.json"
    sliced = _write_p6a_manifest_slice(mf_path)
    prestage = stager_tmp_dir / "prestage"

    def fake_conveyor_worker(**_kwargs):
        for it in sliced["items"]:
            if it["id"] == "P6_C03D3_COLO829T_ERR2752450":
                continue
            dst = prestage / str(it["dest"])
            dst.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(COLO829_S3_BAM, dst)
            Path(f"{dst}.crai").write_bytes(b"crai")
        return {
            "state": "COMPLETED_WITH_FAILURES",
            "completed": 5,
            "skipped": 0,
            "failed": 1,
            "failed_items": ["P6_C03D3_COLO829T_ERR2752450"],
        }

    with caplog.at_level(logging.WARNING, logger="lib.cohort_stager"), mock.patch(
        "lib.cohort_stager.run_conveyor_worker",
        side_effect=fake_conveyor_worker,
    ):
        pm = materialize_pod(
            "P6a",
            stager_tmp_dir,
            manifest_path=mf_path,
            dry_run=False,
            drive_archive="off",
        )

    assert isinstance(pm, PodManifest)
    assert pm.partial_materialization is True
    assert pm.missing_item_ids == ["P6_C03D3_COLO829T_ERR2752450"]
    assert sorted(pm.ready_cohorts) == ["C15-D4", "C16-D4"]
    assert pm.missing_cohorts == ["C03-D3"]

    assert any("PARTIAL_POD_MATERIALIZATION" in rec.message for rec in caplog.records)
    receipt_jsonl = stager_tmp_dir / "logs" / "partial_pod_materialization.jsonl"
    assert receipt_jsonl.is_file()
    logged = json.loads(receipt_jsonl.read_text(encoding="utf-8").strip().splitlines()[-1])
    assert logged["pod_id"] == "P6a"
    assert logged["missing_item_ids"] == ["P6_C03D3_COLO829T_ERR2752450"]
    assert sorted(logged["ready_cohorts"]) == ["C15-D4", "C16-D4"]
    assert logged["missing_cohorts"] == ["C03-D3"]


def test_materialize_pod_p6a_fails_closed_when_zero_runnable_cohort_pairs_exist(
    stager_tmp_dir: Path,
) -> None:
    """
    Verify fail-closed invariant: if ONLY a lone normal (`P6_C03D3_COLO829R_ERR2752449`)
    or ONLY one half of each paired somatic cohort is staged on disk (0 complete tumor+normal
    pairs ready), `assess_pod_cohort_readiness` reports 0 ready cohorts and `materialize_pod`
    still raises `RuntimeError('Conveyor failed materializing pod P6a ...')`.
    """
    assert COLO829_S3_BAM.is_file()
    mf_path = stager_tmp_dir / "p6a_zero_ready.json"
    sliced = _write_p6a_manifest_slice(mf_path)
    prestage = stager_tmp_dir / "prestage"

    # Stage ONLY the 3 normals (zero matching tumors -> 0 runnable pairs!)
    def fake_normals_only_worker(**_kwargs):
        for it in sliced["items"]:
            if it["id"] in {
                "P6_C03D3_COLO829R_ERR2752449",
                "P6_C15D4_COLO829_Revio_HiFi_N",
                "P6_C16D4_COLO829_ONT_SUP_N_PAU59807",
            }:
                dst = prestage / str(it["dest"])
                dst.parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(COLO829_S3_BAM, dst)
                Path(f"{dst}.crai").write_bytes(b"crai")
        return {"state": "FAILED", "completed": 3, "skipped": 0, "failed": 3}

    with mock.patch("lib.cohort_stager.run_conveyor_worker", side_effect=fake_normals_only_worker):
        with pytest.raises(RuntimeError, match="Conveyor failed materializing pod P6a"):
            materialize_pod(
                "P6a",
                stager_tmp_dir,
                manifest_path=mf_path,
                dry_run=False,
                drive_archive="off",
            )

    readiness = assess_pod_cohort_readiness("P6a", prestage, sliced)
    assert readiness["ready_cohorts"] == []
    assert sorted(readiness["missing_cohorts"]) == ["C03-D3", "C15-D4", "C16-D4"]

    # P0 reference materialization failure is never tolerated partially
    p0_mf = stager_tmp_dir / "p0_fail.json"
    full_mf = json.loads(Path(DEFAULT_MANIFEST).read_text(encoding="utf-8"))
    p0_items = [dict(it) for it in full_mf["items"] if it.get("pod_id") == "P0"][:2]
    p0_mf.write_text(
        json.dumps({"schema_version": 2, "references": full_mf["references"], "items": p0_items}),
        encoding="utf-8",
    )
    with mock.patch(
        "lib.cohort_stager.run_conveyor_worker",
        return_value={"state": "FAILED", "completed": 1, "failed": 1},
    ):
        with pytest.raises(RuntimeError, match="Conveyor failed materializing pod P0"):
            materialize_pod("P0", stager_tmp_dir, manifest_path=p0_mf, dry_run=False, drive_archive="off")
