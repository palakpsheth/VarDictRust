"""Validation tests for sample_fingerprint_qc.json provenance and manifest integrity."""
from __future__ import annotations

import json
from pathlib import Path

STUDY_DIR = Path(__file__).resolve().parents[1]
QC_PATH = STUDY_DIR / "config" / "sample_fingerprint_qc.json"
MANIFEST_PATH = STUDY_DIR / "config" / "plane0_pods_manifest.json"


def _collect_manifest_item_ids(manifest: object) -> set[str]:
    ids: set[str] = set()

    def walk(node: object) -> None:
        if isinstance(node, dict):
            item_id = node.get("id")
            if isinstance(item_id, str) and item_id:
                ids.add(item_id)
            for value in node.values():
                walk(value)
        elif isinstance(node, list):
            for value in node:
                walk(value)

    walk(manifest)
    return ids


def test_sample_fingerprint_qc_schema_and_contents() -> None:
    qc = json.loads(QC_PATH.read_text(encoding="utf-8"))
    for key in (
        "schema_version",
        "audit",
        "quarantined_samples",
        "qc_flagged_samples",
        "provenance_corrections",
        "false_alarm_threshold_notes",
    ):
        assert key in qc, f"Missing top-level key: {key}"

    audit = qc["audit"]
    assert audit["somalier_samples_extracted"] == 327
    assert audit["somalier_extract_errors"] == 0
    assert audit["expected_pairs_checked"] == 80
    assert audit["dna_tn_swaps_confirmed"] == 0

    quarantined = {entry["item_id"]: entry for entry in qc["quarantined_samples"]}
    mpm673_id = "P1_C17D4_MPM673_RNA_ERR11242644"
    assert mpm673_id in quarantined
    mpm673 = quarantined[mpm673_id]
    assert mpm673["evidence"], "Quarantined sample must carry non-empty evidence"
    assert mpm673["true_donor_match"] == "MPM659"

    probe = mpm673["recovery_probe_wave1"]
    assert probe["primary_tumor_mpm673_recovered"] is False
    assert probe["cell_line_mpm673_recovered"] is True
    tested_accs = {c["accession"] for c in probe["candidates"]}
    assert tested_accs == {
        "ERR11242642",
        "ERR11242645",
        "ERR11242647",
        "ERR11242649",
        "ERR11242655",
    }

    adopted = mpm673["adopted_recovery_plan"]
    assert adopted["decision"] == "ADD_BOTH_MPM693_PRIMARY_TRIO_AND_MPM673_TC_SECONDARY"
    assert adopted["primary_tumor_recovery"]["item_ids"] == [
        "P1_C04D4_MPM693_N_ERR11478646",
        "P1_C04D4_MPM693_T_ERR11478647",
        "P1_C17D4_MPM693_RNA_ERR11242647",
    ]
    assert adopted["secondary_sensitivity_pairing"]["item_id"] == "P1_C17D4_MPM673_TC_RNA_ERR11242655"
    assert adopted["secondary_sensitivity_pairing"]["already_somalier_verified"] is True

    flagged = {entry["item_id"]: entry for entry in qc["qc_flagged_samples"]}
    contam_id = "P2_C14D4_PRJEB44073_ERR5644725"
    assert contam_id in flagged
    contam = flagged[contam_id]
    assert contam["paired_with"] == "P2_C14D4_PRJEB44073_ERR5644741"
    assert "STRATIFIED_15_CLEAN_VS_16_ALL_PAIRS" in contam["handling"]
    assert contam["analysis_plan"]["keep_in_cohort"] is True


def test_sample_fingerprint_qc_manifest_item_ids_exist() -> None:
    qc = json.loads(QC_PATH.read_text(encoding="utf-8"))
    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    manifest_ids = _collect_manifest_item_ids(manifest)

    referenced: set[str] = set()

    def collect_item_ids(node: object) -> None:
        if isinstance(node, dict):
            for key, value in node.items():
                if key in ("item_id", "paired_with") and isinstance(value, str):
                    referenced.add(value)
                elif key == "spurious_cluster_members" and isinstance(value, list):
                    referenced.update(v for v in value if isinstance(v, str))
                else:
                    collect_item_ids(value)
        elif isinstance(node, list):
            for value in node:
                collect_item_ids(value)

    collect_item_ids(qc["quarantined_samples"])
    collect_item_ids(qc["qc_flagged_samples"])
    for entry in qc["quarantined_samples"]:
        adopted = entry.get("adopted_recovery_plan") or {}
        referenced.update(adopted.get("primary_tumor_recovery", {}).get("item_ids", []))
    assert referenced, "Expected at least one referenced item_id"
    for new_id in (
        "P1_C04D4_MPM693_N_ERR11478646",
        "P1_C04D4_MPM693_T_ERR11478647",
        "P1_C17D4_MPM693_RNA_ERR11242647",
        "P1_C17D4_MPM673_TC_RNA_ERR11242655",
    ):
        assert new_id in referenced, f"Expected new recovery item_id {new_id} to be validated"
    missing = sorted(referenced - manifest_ids)
    assert not missing, f"Referenced item_ids missing from manifest: {missing}"
