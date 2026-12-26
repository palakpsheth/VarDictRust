"""
Task A5 TDD test suite covering:
1. 3-category IMP-*/REG-*/GAP-* RCA taxonomy (`config/rca_taxonomy.json`) & 100% mutually
   exclusive partition enforcement (`lib/rca_classifier.py`, zero unclassified loci).
2. HP-01..HP-14 hypothesis registry (`config/error_mode_hypotheses.yaml`, extensible HP-15..HP-NN)
   and live `lib/hypothesis_probes.py` execution including HP-14 (Issue #185 `--compat=off`)
   suite-schema JSON receipts verified live via `harness/perf_budget.py --tolerance 10.0`
   with 0 edits to `benchmarks/evidence/*.json`.
3. Bounded DuckDB pragmas (`open_bounded_duckdb`: memory_limit='512MB', threads=2,
   per-worker temp_directory='$CACHE/tmp/duckdb/{worker_id}', max_temp_directory_size='8GB'),
   strict LOSO leakage ValueError (donor_group_id and family_group_id), Option 2A vs 2C
   theoretical ceilings, and Gate E additive log-odds equivalence (<= 1e-4).
4. Multi-platform joint calling prototype (`lib/multiplatform_prototype.py`):
   L0 same-FASTA @SQ M5 merge vs L1 (Switch 49) vs L2 platform-aware fusion, explicitly
   barring M5 benchmark-only pairings from Gate C GO.
"""

from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
from typing import Any

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
import pysam
import pytest
import yaml

STUDY_DIR = Path(__file__).resolve().parent.parent
REPO_ROOT = STUDY_DIR.parent.parent
DEFAULT_VARDICTRUST_BIN = Path("/mnt/media_backups/VarDictRust/target/release/vardictrust")
CACHE_ROOT = Path("/mnt/media_backups/vardictrust-clinical-v2-study-cache")


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def _snapshot_benchmarks_evidence() -> dict[str, str]:
    ev_dir = REPO_ROOT / "benchmarks" / "evidence"
    if not ev_dir.is_dir():
        return {}
    return {
        p.name: _sha256_file(p)
        for p in sorted(ev_dir.glob("*.json"))
        if p.is_file()
    }


def _make_mini_fasta_and_bam(
    work_dir: Path,
    name: str,
    *,
    chrom: str = "chr1",
    seq: str = "ACGT" * 60,
    sq_m5: str | None = None,
    alt_pos0: int = 100,
    alt_base: str = "G",
    n_alt: int = 10,
    n_ref: int = 20,
) -> tuple[Path, Path, Path]:
    """Create a tiny indexed FASTA, BED, and BAM (with optional @SQ M5 tag)."""
    work_dir.mkdir(parents=True, exist_ok=True)
    fa_path = work_dir / f"{name}.fa"
    fa_path.write_text(f">{chrom}\n{seq}\n", encoding="utf-8")
    pysam.faidx(str(fa_path))

    bed_path = work_dir / f"{name}.bed"
    bed_path.write_text(f"{chrom}\t50\t180\tGENE1\n", encoding="utf-8")

    sq_entry: dict[str, Any] = {"SN": chrom, "LN": len(seq)}
    if sq_m5 is not None:
        sq_entry["M5"] = sq_m5

    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [sq_entry],
        "RG": [{"ID": "rg1", "SM": name, "PL": "ILLUMINA"}],
    }
    bam_path = work_dir / f"{name}.bam"
    read_start0 = 60
    read_len = 80
    base_seq = seq[read_start0 : read_start0 + read_len]
    offset = alt_pos0 - read_start0
    alt_seq = base_seq[:offset] + alt_base + base_seq[offset + 1 :]

    with pysam.AlignmentFile(str(bam_path), "wb", header=header) as out_bam:
        for i in range(n_ref + n_alt):
            a = pysam.AlignedSegment()
            a.query_name = f"read_{name}_{i:04d}"
            a.query_sequence = alt_seq if i < n_alt else base_seq
            a.flag = 0 if (i % 2 == 0) else 16
            a.reference_id = 0
            a.reference_start = read_start0
            a.mapping_quality = 60
            a.cigar = [(0, read_len)]
            a.query_qualities = pysam.qualitystring_to_array("I" * read_len)
            a.set_tag("RG", "rg1")
            a.set_tag("NM", 1 if i < n_alt else 0)
            out_bam.write(a)

    pysam.index(str(bam_path))
    return fa_path, bed_path, bam_path


def _build_synthetic_loso_records() -> list[dict[str, Any]]:
    """
    Build a deterministic multi-donor + GIAB_AJ_TRIO dataset where core VarDict features
    partially overlap between TPs and FPs, while Tier D1 fragmentomics (ufec, fmed_delta)
    and orientation_asym provide strong orthogonal separation for Option 2C over Option 2A.
    """
    rng = np.random.default_rng(20261215)
    donor_specs = [
        ("HG002", "GIAB_AJ_TRIO"),
        ("HG003", "GIAB_AJ_TRIO"),
        ("HG004", "GIAB_AJ_TRIO"),
        ("DONOR_A", "NONE"),
        ("DONOR_B", "NONE"),
        ("DONOR_C", "NONE"),
        ("DONOR_D", "NONE"),
    ]
    rows: list[dict[str, Any]] = []
    idx = 0
    for donor_id, fam_id in donor_specs:
        for label in (1, 0):
            for _ in range(25):
                idx += 1
                if label == 1:
                    af = float(np.clip(rng.normal(0.06, 0.025), 0.005, 0.45))
                    vd = int(max(2, round(rng.normal(10, 3))))
                    dp = int(max(vd + 20, round(vd / max(af, 0.01))))
                    qual = float(np.clip(rng.normal(34.0, 4.0), 15.0, 50.0))
                    mq = float(np.clip(rng.normal(56.0, 5.0), 20.0, 60.0))
                    nm = float(np.clip(rng.normal(1.2, 0.6), 0.0, 6.0))
                    sb = float(np.clip(rng.normal(0.45, 0.08), 0.1, 0.5))
                    # Strong orthogonal Tier D1 + orientation signal for Option 2C
                    ufec = int(max(3, round(rng.normal(8.5, 1.8))))
                    fmed_delta = float(rng.normal(-18.0, 4.5))
                    orient_asym = float(np.clip(rng.normal(0.08, 0.05), 0.0, 0.35))
                else:
                    # Overlapping core features with TPs so pure threshold (2A) has residual FPs
                    af = float(np.clip(rng.normal(0.045, 0.025), 0.005, 0.30))
                    vd = int(max(2, round(rng.normal(8, 3))))
                    dp = int(max(vd + 20, round(vd / max(af, 0.01))))
                    qual = float(np.clip(rng.normal(30.0, 4.5), 12.0, 45.0))
                    mq = float(np.clip(rng.normal(52.0, 6.0), 15.0, 60.0))
                    nm = float(np.clip(rng.normal(1.8, 0.7), 0.0, 8.0))
                    sb = float(np.clip(rng.normal(0.36, 0.10), 0.0, 0.5))
                    # Artifact signature: collapsed UFEC, unshifted fragment length, skewed F1R2/F2R1
                    ufec = int(max(1, round(rng.normal(1.4, 0.6))))
                    fmed_delta = float(rng.normal(3.0, 4.5))
                    orient_asym = float(np.clip(rng.normal(0.82, 0.10), 0.45, 1.0))

                rows.append(
                    {
                        "locus_id": f"L{idx:05d}",
                        "dataset_id": f"DS_{donor_id}",
                        "donor_group_id": donor_id,
                        "family_group_id": fam_id,
                        "chrom": "chr1",
                        "pos": 10_000 + idx * 10,
                        "ref": "C",
                        "alt": "T",
                        "label": label,
                        "af": af,
                        "vd": vd,
                        "dp": dp,
                        "qual": qual,
                        "mean_mapq_alt": mq,
                        "mean_nm_alt": nm,
                        "strand_balance": sb,
                        "ufec": ufec,
                        "fmed_delta": fmed_delta,
                        "orientation_asym": orient_asym,
                    }
                )
    return rows


# ---------------------------------------------------------------------------
# 1. Config schemas: rca_taxonomy.json & error_mode_hypotheses.yaml
# ---------------------------------------------------------------------------


def test_rca_taxonomy_schema_and_three_category_invariants() -> None:
    from lib.rca_classifier import DEFAULT_RCA_TAXONOMY_PATH, load_rca_taxonomy

    assert DEFAULT_RCA_TAXONOMY_PATH.is_file()
    tax = load_rca_taxonomy(DEFAULT_RCA_TAXONOMY_PATH)

    assert set(tax["categories"].keys()) == {"IMP", "REG", "GAP"}
    assert tax["partition_invariants"]["mutually_exclusive"] is True
    assert tax["partition_invariants"]["exhaustive"] is True
    assert tax["partition_invariants"]["allow_unclassified"] is False

    seen_codes: set[str] = set()
    cats_present: set[str] = set()
    for sub in tax["subcodes"]:
        code = sub["code"]
        cat = sub["category"]
        assert cat in {"IMP", "REG", "GAP"}
        assert code.startswith(f"{cat}-")
        assert code not in seen_codes
        seen_codes.add(code)
        cats_present.add(cat)
    assert cats_present == {"IMP", "REG", "GAP"}


def test_error_mode_hypotheses_hp01_to_hp14_and_extensibility(tmp_path: Path) -> None:
    from lib.hypothesis_probes import (
        CORE_HYPOTHESIS_IDS,
        DEFAULT_HYPOTHESES_PATH,
        load_hypothesis_registry,
        register_extended_hypothesis,
    )

    assert DEFAULT_HYPOTHESES_PATH.is_file()
    reg = load_hypothesis_registry(DEFAULT_HYPOTHESES_PATH)
    ids = [h["id"] for h in reg["hypotheses"]]
    assert ids[:14] == list(CORE_HYPOTHESIS_IDS)
    assert len(CORE_HYPOTHESIS_IDS) == 14
    assert CORE_HYPOTHESIS_IDS[0] == "HP-01"
    assert CORE_HYPOTHESIS_IDS[-1] == "HP-14"

    hp14 = next(h for h in reg["hypotheses"] if h["id"] == "HP-14")
    assert hp14["issue"] == 185
    assert hp14["default_params"]["tolerance_pct"] == pytest.approx(10.0)
    assert hp14["default_params"]["zero_edits_to_benchmarks_evidence"] is True

    # Extensibility: register HP-15 and reload from YAML cleanly
    extended = register_extended_hypothesis(
        reg,
        {
            "id": "HP-15",
            "name": "Extended Plane 2 synthetic discovery probe",
            "probe_type": "metric_threshold",
            "category_focus": ["GAP"],
            "claims": ["C18"],
            "switches": [],
            "null_hypothesis": "No residual bias in extended stratum",
            "acceptance_criterion": "metric <= 0.05",
            "default_params": {"max_value": 0.05},
            "evidence_artifacts": ["extended_probe.json"],
        },
    )
    ext_yaml = tmp_path / "extended_hypotheses.yaml"
    ext_yaml.write_text(yaml.safe_dump(extended, sort_keys=False), encoding="utf-8")
    reloaded = load_hypothesis_registry(ext_yaml)
    assert "HP-15" in [h["id"] for h in reloaded["hypotheses"]]

    from lib.hypothesis_probes import run_hypothesis_probes

    ext_report_path = run_hypothesis_probes(
        cache_dir=tmp_path / "ext_probe_cache",
        out_dir=tmp_path / "ext_probe_out",
        hypotheses_path=ext_yaml,
        hypothesis_ids=["HP-15"],
        probe_inputs={"HP-15": {"value": 0.02}},
    )
    ext_report = json.loads(ext_report_path.read_text(encoding="utf-8"))
    assert ext_report["all_passed"] is True
    assert ext_report["results"][0]["hypothesis_id"] == "HP-15"
    assert ext_report["results"][0]["status"] == "PASS"

    # Malformed ID must fail closed
    with pytest.raises(ValueError, match="HP-"):
        register_extended_hypothesis(reg, {"id": "HP-00", "name": "invalid"})


# ---------------------------------------------------------------------------
# 2. RCA Classifier: 100% mutually exclusive IMP/REG/GAP partition
# ---------------------------------------------------------------------------


def test_rca_classifier_100_percent_mutually_exclusive_partition(tmp_path: Path) -> None:
    from lib.rca_classifier import classify_discordant_loci

    discordant_loci = [
        # IMP variants
        {
            "dataset_id": "C01-D1",
            "item_id": "item1",
            "chrom": "chr1",
            "pos": 101,
            "ref": "A",
            "alt": "G",
            "is_imp": True,
            "is_reg": False,
            "is_fn": False,
            "is_fp": False,
            "arm_a_outcome": "FN",
            "arm_b_outcome": "TP",
            "arm_a_filter": "LowQual",
            "arm_b_filter": "PASS",
        },
        {
            "dataset_id": "C14-D1",
            "item_id": "item2",
            "chrom": "chr2",
            "pos": 202,
            "ref": "C",
            "alt": "T",
            "is_imp": True,
            "is_reg": False,
            "arm_a_outcome": "FP",
            "arm_b_outcome": "TN",
            "arm_a_filter": "PASS",
            "arm_b_filter": "OrientationBias",
            "in_truth": False,
        },
        {
            "dataset_id": "C18-D1",
            "item_id": "item3",
            "chrom": "chr12",
            "pos": 25245350,
            "ref": "C",
            "alt": "A",
            "is_imp": True,
            "is_reg": False,
            "is_hotspot": True,
            "arm_a_outcome": "FN",
            "arm_b_outcome": "TP",
        },
        # REG variants
        {
            "dataset_id": "C03-D1",
            "item_id": "item4",
            "chrom": "chr3",
            "pos": 303,
            "ref": "G",
            "alt": "A",
            "is_imp": False,
            "is_reg": True,
            "is_fn": True,
            "arm_a_outcome": "TP",
            "arm_b_outcome": "FN",
            "arm_a_filter": "PASS",
            "arm_b_filter": "Bias",
        },
        {
            "dataset_id": "C04-D1",
            "item_id": "item5",
            "chrom": "chr4",
            "pos": 404,
            "ref": "T",
            "alt": "C",
            "is_imp": False,
            "is_reg": True,
            "is_fp": True,
            "arm_a_outcome": "TN",
            "arm_b_outcome": "FP",
            "arm_a_filter": "LowAF",
            "arm_b_filter": "PASS",
        },
        # GAP variants (each distinct mechanism + catch-all residual)
        {
            "dataset_id": "C01-D2",
            "item_id": "item6",
            "chrom": "chr5",
            "pos": 505,
            "ref": "A",
            "alt": "T",
            "is_fn": True,
            "raw_dp": 30,
            "raw_alt_count": 0,
        },
        {
            "dataset_id": "C13-D1",
            "item_id": "item7",
            "chrom": "chr6",
            "pos": 606,
            "ref": "G",
            "alt": "C",
            "is_fn": True,
            "raw_dp": 400,
            "raw_alt_count": 2,
            "af": 0.005,
            "mean_mapq_alt": 60.0,
            "mean_nm_alt": 1.0,
        },
        {
            "dataset_id": "C08-D1",
            "item_id": "item8",
            "chrom": "chr7",
            "pos": 707,
            "ref": "A",
            "alt": "AT",
            "is_fn": True,
            "raw_dp": 45,
            "raw_alt_count": 12,
            "mean_mapq_alt": 8.0,
            "sa_tag_alt_count": 5,
            "softclip_alt_count": 6,
        },
        {
            "dataset_id": "C14-D2",
            "item_id": "item9",
            "chrom": "chr8",
            "pos": 808,
            "ref": "C",
            "alt": "T",
            "is_fp": True,
            "raw_dp": 120,
            "raw_alt_count": 10,
            "alt_f1r2": 10,
            "alt_f2r1": 0,
            "alt_fwd": 5,
            "alt_rev": 5,
        },
        {
            "dataset_id": "C07-D1",
            "item_id": "item10",
            "chrom": "chr9",
            "pos": 909,
            "ref": "G",
            "alt": "A",
            "is_fp": True,
            "raw_dp": 200,
            "raw_alt_count": 8,
            "alt_fwd": 4,
            "alt_rev": 4,
            "alt_f1r2": 4,
            "alt_f2r1": 4,
            "alt_n": 6,
            "ufec": 1,
            "fmed_alt": 168.0,
            "fmed_ref": 167.0,
        },
        {
            "dataset_id": "C16-D1",
            "item_id": "item11",
            "chrom": "chr10",
            "pos": 1010,
            "ref": "AA",
            "alt": "A",
            "is_fp": True,
            "raw_dp": 60,
            "raw_alt_count": 15,
            "alt_fwd": 8,
            "alt_rev": 7,
            "alt_f1r2": 8,
            "alt_f2r1": 7,
            "alt_n": 10,
            "ufec": 9,
            "homopolymer_len": 8,
        },
        # Minimal unstructured discordant record -> must still land in GAP-OTHER (zero unclassified)
        {
            "dataset_id": "C11-D1",
            "item_id": "item12",
            "chrom": "chr11",
            "pos": 1111,
            "ref": "T",
            "alt": "G",
        },
    ]

    bundle = classify_discordant_loci(discordant_loci, out_dir=tmp_path / "rca_out")
    assert bundle.total_loci == len(discordant_loci)
    assert bundle.unclassified_count == 0
    assert bundle.partition_coverage == pytest.approx(1.0)
    assert bundle.mutually_exclusive_verified is True
    assert set(bundle.counts_by_category.keys()) == {"IMP", "REG", "GAP"}
    assert sum(bundle.counts_by_category.values()) == len(discordant_loci)
    assert bundle.counts_by_category["IMP"] == 3
    assert bundle.counts_by_category["REG"] == 2
    assert bundle.counts_by_category["GAP"] == 7

    codes = [c.rca_code for c in bundle.classified_loci]
    assert "IMP-TP-RESCUE" in codes
    assert "IMP-FP-SUPPRESSED" in codes
    assert "IMP-BIOMARKER-RECOVERY" in codes
    assert "REG-FN-INTRODUCED" in codes
    assert "REG-FP-INTRODUCED" in codes
    assert "GAP-READ-EVIDENCE-ABSENT" in codes
    assert "GAP-LOW-DEPTH-OR-VAF" in codes
    assert "GAP-ALIGNMENT-COMPLEXITY" in codes
    assert "GAP-STRAND-OR-ORIENTATION-ARTIFACT" in codes
    assert "GAP-FRAGMENTOMICS-ARTIFACT" in codes
    assert "GAP-PLATFORM-CHEMISTRY-ERROR" in codes
    assert "GAP-OTHER" in codes

    for item in bundle.classified_loci:
        assert item.category in {"IMP", "REG", "GAP"}
        assert item.rca_code.startswith(f"{item.category}-")

    assert bundle.parquet_path is not None and bundle.parquet_path.is_file()
    assert bundle.summary_json_path is not None and bundle.summary_json_path.is_file()

    # Round-trip Parquet input support
    reloaded_bundle = classify_discordant_loci(bundle.parquet_path)
    assert reloaded_bundle.total_loci == len(discordant_loci)
    assert reloaded_bundle.unclassified_count == 0


def test_rca_classifier_rejects_mutually_exclusive_imp_reg_conflict() -> None:
    from lib.rca_classifier import classify_discordant_loci

    with pytest.raises(ValueError, match="mutually exclusive"):
        classify_discordant_loci(
            [
                {
                    "dataset_id": "C01-D1",
                    "chrom": "chr1",
                    "pos": 500,
                    "ref": "A",
                    "alt": "C",
                    "is_imp": True,
                    "is_reg": True,
                }
            ]
        )


# ---------------------------------------------------------------------------
# 3. DuckDB pragmas, strict LOSO leakage ValueError, 2A vs 2C, Gate E <= 1e-4
# ---------------------------------------------------------------------------


def test_open_bounded_duckdb_pragmas_and_worker_isolation(tmp_path: Path) -> None:
    from lib.ceiling_estimator import open_bounded_duckdb

    con1 = open_bounded_duckdb(tmp_path, worker_id="worker_alpha", mem_mb=512, threads=2)
    con2 = open_bounded_duckdb(tmp_path, worker_id="worker_beta", mem_mb=512, threads=2)
    try:
        mem1 = str(con1.execute("SELECT current_setting('memory_limit')").fetchone()[0])
        thr1 = int(con1.execute("SELECT current_setting('threads')").fetchone()[0])
        td1 = str(con1.execute("SELECT current_setting('temp_directory')").fetchone()[0])
        max_td1 = str(con1.execute("SELECT current_setting('max_temp_directory_size')").fetchone()[0])

        td2 = str(con2.execute("SELECT current_setting('temp_directory')").fetchone()[0])

        # DuckDB formats SET memory_limit='512MB' as '488.2 MiB' (512,000,000 bytes)
        assert mem1 in ("488.2 MiB", "512.0 MiB", "512MB", "488.3 MiB")
        assert thr1 == 2
        assert td1 == str((tmp_path / "tmp" / "duckdb" / "worker_alpha").resolve())
        assert td2 == str((tmp_path / "tmp" / "duckdb" / "worker_beta").resolve())
        assert td1 != td2
        assert Path(td1).is_dir() and Path(td2).is_dir()
        # DuckDB formats SET max_temp_directory_size='8GB' as '7.4 GiB' (8,000,000,000 bytes)
        assert max_td1 in ("7.4 GiB", "7.5 GiB", "8.0 GiB", "8GB")
    finally:
        con1.close()
        con2.close()

    # Path traversal worker_id rejected
    with pytest.raises(ValueError, match="worker_id"):
        open_bounded_duckdb(tmp_path, worker_id="../escape")

    # Outside /mnt/media_backups rejected (zero spill outside sandbox)
    with pytest.raises(ValueError):
        open_bounded_duckdb(Path("/tmp/illegal_duckdb_spill"), worker_id="main")


def test_loso_leakage_raises_value_error_for_donor_and_family(tmp_path: Path) -> None:
    from lib.ceiling_estimator import estimate_theoretical_ceilings

    rows = _build_synthetic_loso_records()

    # 1. Explicit fold sharing donor_group_id between train and test -> ValueError
    hg002_idx = [i for i, r in enumerate(rows) if r["donor_group_id"] == "HG002"]
    other_idx = [i for i, r in enumerate(rows) if r["donor_group_id"] != "HG002"]
    leaked_donor_train = other_idx + hg002_idx[:5]
    leaked_donor_test = hg002_idx[5:]
    with pytest.raises(ValueError, match="donor_group_id"):
        estimate_theoretical_ceilings(
            rows,
            cache_dir=tmp_path,
            custom_folds=[(leaked_donor_train, leaked_donor_test)],
        )

    # 2. Explicit fold splitting HG002 (train) vs HG003 (test) sharing family_group_id='GIAB_AJ_TRIO' -> ValueError
    hg003_idx = [i for i, r in enumerate(rows) if r["donor_group_id"] == "HG003"]
    non_hg003_idx = [i for i, r in enumerate(rows) if r["donor_group_id"] != "HG003"]
    with pytest.raises(ValueError, match="family_group_id"):
        estimate_theoretical_ceilings(
            rows,
            cache_dir=tmp_path,
            custom_folds=[(non_hg003_idx, hg003_idx)],
        )

    # 3. Conflicting family_group_id assignment for the same donor_group_id -> ValueError
    corrupted = [dict(r) for r in rows]
    corrupted[0]["family_group_id"] = "CONFLICT_FAM"
    with pytest.raises(ValueError, match="donor_group_id|family_group_id"):
        estimate_theoretical_ceilings(corrupted, cache_dir=tmp_path)


def test_estimate_theoretical_ceilings_2a_vs_2c_and_gate_e_equivalence(tmp_path: Path) -> None:
    from lib.ceiling_estimator import (
        GATE_E_MAX_ABS_TOL,
        estimate_theoretical_ceilings,
        validate_gate_e_additive_log_odds,
    )

    rows = _build_synthetic_loso_records()
    pq_path = tmp_path / "loso_features.parquet"
    pq.write_table(pa.Table.from_pylist(rows), pq_path, compression="zstd")

    report = estimate_theoretical_ceilings(
        pq_path,
        cache_dir=tmp_path,
        worker_id="loso_eval",
        mem_mb=512,
        threads=2,
        out_path=tmp_path / "ceiling_report.json",
    )

    assert report.leakage_verified is True
    assert report.n_records == len(rows)
    # 5 distinct LOSO groups: GIAB_AJ_TRIO (HG002+HG003+HG004) + DONOR_A..DONOR_D
    assert report.n_folds == 5
    assert "GIAB_AJ_TRIO" in report.fold_groups
    assert report.duckdb_settings["threads"] == 2
    assert report.duckdb_settings["temp_directory"].endswith("/tmp/duckdb/loso_eval")

    # Option 2C leverages orthogonal Tier D1 + orientation features and beats 2A
    assert report.option_2c.f1 > report.option_2a.f1
    assert report.delta_f1_2c_minus_2a > 0.05
    assert report.recommended_option == "Option_2C"

    # Gate E additive log-odds equivalence <= 1e-4
    assert report.gate_e.tolerance == pytest.approx(GATE_E_MAX_ABS_TOL)
    assert report.gate_e.passed is True
    assert report.gate_e.max_abs_logit_diff <= 1e-4
    assert report.gate_e.max_abs_prob_diff <= 1e-4
    assert report.gate_e.n_evaluated == len(rows)
    assert (tmp_path / "ceiling_report.json").is_file()

    # Negative Gate E check: non-additive interaction perturbation > 1e-4 must FAIL Gate E
    base_logits = np.array([-1.2, 0.4, 2.1, -0.5])
    aux_logits = np.array([0.8, -0.3, 0.5, 1.1])
    intercept = -0.25
    exact_ref = intercept + base_logits + aux_logits
    perturbed_ref = exact_ref + np.array([0.0, 0.0, 0.02, 0.0])  # violates <= 1e-4
    failed_gate_e = validate_gate_e_additive_log_odds(
        reference_logits=perturbed_ref,
        additive_intercept=intercept,
        component_logits={"base": base_logits, "aux": aux_logits},
        tolerance=1e-4,
    )
    assert failed_gate_e.passed is False
    assert failed_gate_e.max_abs_logit_diff > 1e-4


def test_loso_median_imputation_isolated_to_training_fold(tmp_path: Path) -> None:
    """
    Regression test: `_extract_feature_matrix` must preserve NaNs and per-fold median
    imputation must be fitted strictly on `X[tr]` so mutating held-out fold values/NaNs
    causes zero change in training imputation or fitted fold predictions.
    """
    from lib.ceiling_estimator import (
        DEFAULT_AUX_FEATURES,
        DEFAULT_BASE_FEATURES,
        _extract_feature_matrix,
        _impute_fold_medians,
        estimate_theoretical_ceilings,
    )

    rows_clean = [dict(r) for r in _build_synthetic_loso_records()]
    # Inject missing values into BOTH training donors (HG002, DONOR_A..C) and held-out DONOR_D
    for idx, r in enumerate(rows_clean):
        if r["donor_group_id"] in {"HG002", "DONOR_A", "DONOR_B"} and idx % 5 == 0:
            r["qual"] = None
            r["fmed_delta"] = None
        if r["donor_group_id"] == "DONOR_D" and idx % 7 == 0:
            r["qual"] = None
            r["fmed_delta"] = None

    # 1. Raw extraction MUST preserve NaNs (no global pre-split median imputation)
    base_names, X_base_raw = _extract_feature_matrix(rows_clean, DEFAULT_BASE_FEATURES)
    aux_names, X_aux_raw = _extract_feature_matrix(rows_clean, DEFAULT_AUX_FEATURES)
    qual_col = base_names.index("qual")
    fmed_col = aux_names.index("fmed_delta")
    assert np.isnan(X_base_raw[:, qual_col]).any()
    assert np.isnan(X_aux_raw[:, fmed_col]).any()

    # 2. Mutating held-out fold (DONOR_D) values & NaNs must leave training imputation bit-identical
    rows_mutated = [dict(r) for r in rows_clean]
    for i, r in enumerate(rows_mutated):
        if r["donor_group_id"] == "DONOR_D":
            r["qual"] = 999_999.0 if (i % 2 == 0) else None
            r["fmed_delta"] = -999_999.0 if (i % 3 == 0) else None
            r["af"] = 0.999 if (i % 2 == 1) else None

    _, X_base_mut = _extract_feature_matrix(rows_mutated, DEFAULT_BASE_FEATURES)
    _, X_aux_mut = _extract_feature_matrix(rows_mutated, DEFAULT_AUX_FEATURES)

    tr_idx = np.asarray(
        [i for i, r in enumerate(rows_clean) if r["donor_group_id"] not in {"DONOR_C", "DONOR_D"}],
        dtype=np.int64,
    )
    te_donor_d = np.asarray(
        [i for i, r in enumerate(rows_clean) if r["donor_group_id"] == "DONOR_D"],
        dtype=np.int64,
    )
    te_probe_c = [i for i, r in enumerate(rows_clean) if r["donor_group_id"] == "DONOR_C"]

    tr_imp_a, _, med_a = _impute_fold_medians(X_base_raw[tr_idx], X_base_raw[te_donor_d])
    tr_imp_b, _, med_b = _impute_fold_medians(X_base_mut[tr_idx], X_base_mut[te_donor_d])
    assert np.array_equal(med_a, med_b)
    assert np.array_equal(tr_imp_a, tr_imp_b)
    assert np.isfinite(tr_imp_a).all()

    aux_tr_a, _, aux_med_a = _impute_fold_medians(X_aux_raw[tr_idx], X_aux_raw[te_donor_d])
    aux_tr_b, _, aux_med_b = _impute_fold_medians(X_aux_mut[tr_idx], X_aux_mut[te_donor_d])
    assert np.array_equal(aux_med_a, aux_med_b)
    assert np.array_equal(aux_tr_a, aux_tr_b)

    # 3. End-to-end estimate_theoretical_ceilings: held-out DONOR_D mutations MUST NOT shift
    #    fitted Option 2A/2C metrics on an independent held-out fold (DONOR_C) trained on tr_idx
    rep_clean = estimate_theoretical_ceilings(
        rows_clean,
        cache_dir=tmp_path,
        worker_id="loso_imp_clean",
        custom_folds=[(tr_idx.tolist(), te_probe_c)],
    )
    rep_mut = estimate_theoretical_ceilings(
        rows_mutated,
        cache_dir=tmp_path,
        worker_id="loso_imp_mut",
        custom_folds=[(tr_idx.tolist(), te_probe_c)],
    )
    assert rep_clean.option_2a.to_dict() == rep_mut.option_2a.to_dict()
    assert rep_clean.option_2c.to_dict() == rep_mut.option_2c.to_dict()
    assert rep_clean.gate_e.passed is True
    assert rep_mut.gate_e.passed is True

    # 4. Full LOSO with NaNs in both train and test completes cleanly and passes Gate E <= 1e-4
    full_rep = estimate_theoretical_ceilings(
        rows_clean,
        cache_dir=tmp_path,
        worker_id="loso_imp_full",
    )
    assert full_rep.leakage_verified is True
    assert full_rep.gate_e.passed is True
    assert full_rep.gate_e.max_abs_logit_diff <= 1e-4
    assert full_rep.gate_e.max_abs_prob_diff <= 1e-4


# ---------------------------------------------------------------------------
# 4. Multi-platform L0 (@SQ M5) vs L1 (Switch 49) vs L2 & M5 Gate C bar
# ---------------------------------------------------------------------------


def test_multiplatform_l0_sq_m5_merge_vs_l1_switch49_vs_l2(tmp_path: Path) -> None:
    from lib.multiplatform_prototype import (
        PairingSpec,
        PlatformInput,
        check_l0_same_fasta_sq_m5_eligibility,
        evaluate_multiplatform_joint_calling,
        verify_l1_switch49_vcf_interop,
    )

    seq = "ACGT" * 60
    valid_m5 = hashlib.md5(seq.encode("ascii")).hexdigest()
    wrong_m5 = hashlib.md5((seq[:-1] + "A").encode("ascii")).hexdigest()

    fa_a, _, bam_a = _make_mini_fasta_and_bam(tmp_path / "l0_a", "platA", seq=seq, sq_m5=valid_m5)
    _, _, bam_b_same = _make_mini_fasta_and_bam(tmp_path / "l0_b", "platB", seq=seq, sq_m5=valid_m5)
    _, _, bam_c_diff = _make_mini_fasta_and_bam(tmp_path / "l0_c", "platC", seq=seq, sq_m5=wrong_m5)
    _, _, bam_d_nom5 = _make_mini_fasta_and_bam(tmp_path / "l0_d", "platD", seq=seq, sq_m5=None)

    p_a = PlatformInput(
        platform_id="illumina",
        chemistry="ILLUMINA_SBS",
        ref_fasta_id="GRCh38.d1.vd1",
        alignment_path=bam_a,
    )
    p_b = PlatformInput(
        platform_id="element",
        chemistry="ELEMENT_AVITI",
        ref_fasta_id="GRCh38.d1.vd1",
        alignment_path=bam_b_same,
    )
    p_c = PlatformInput(
        platform_id="ultima_diff_m5",
        chemistry="ULTIMA_UG100",
        ref_fasta_id="GRCh38.d1.vd1",
        alignment_path=bam_c_diff,
    )
    p_d = PlatformInput(
        platform_id="hifi_no_m5",
        chemistry="PACBIO_HIFI",
        ref_fasta_id="GRCh38_GIABv3",
        alignment_path=bam_d_nom5,
    )

    ok_l0 = check_l0_same_fasta_sq_m5_eligibility([p_a, p_b])
    assert ok_l0["eligible"] is True
    assert ok_l0["m5_matched_contigs"] == 1

    bad_m5 = check_l0_same_fasta_sq_m5_eligibility([p_a, p_c])
    assert bad_m5["eligible"] is False
    assert "chr1" in bad_m5["mismatched_contigs"]

    bad_fasta_nom5 = check_l0_same_fasta_sq_m5_eligibility([p_a, p_d])
    assert bad_fasta_nom5["eligible"] is False

    # Switch 49 VCF interoperability check (valid VCF vs InDelLikely-violating SV VCF)
    good_vcf = tmp_path / "good_sw49.vcf"
    good_vcf.write_text(
        "##fileformat=VCFv4.3\n"
        f"##contig=<ID=chr1,length={len(seq)}>\n"
        '##INFO=<ID=SVLEN,Number=A,Type=Integer,Description="SV length">\n'
        '##ALT=<ID=INS,Description="Insertion">\n'
        '##FILTER=<ID=PASS,Description="All filters passed">\n'
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n"
        f"chr1\t101\t.\t{seq[100]}\tG\t50\tPASS\t.\tGT\t0/1\n",
        encoding="utf-8",
    )
    sw49_ok = verify_l1_switch49_vcf_interop(good_vcf, ref_fa=fa_a)
    assert sw49_ok["passed"] is True
    assert sw49_ok["bcftools_checked"] is True
    assert sw49_ok["bcftools_returncode"] == 0
    assert sw49_ok["warnings"] == []

    # Live bcftools norm REF-mismatch negative check
    wrong_ref_base = "T" if seq[100] != "T" else "C"
    ref_mismatch_vcf = tmp_path / "ref_mismatch_sw49.vcf"
    ref_mismatch_vcf.write_text(
        "##fileformat=VCFv4.3\n"
        f"##contig=<ID=chr1,length={len(seq)}>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n"
        f"chr1\t101\t.\t{wrong_ref_base}\tG\t50\tPASS\t.\tGT\t0/1\n",
        encoding="utf-8",
    )
    sw49_ref_bad = verify_l1_switch49_vcf_interop(ref_mismatch_vcf, ref_fa=fa_a)
    assert sw49_ref_bad["bcftools_checked"] is True
    assert sw49_ref_bad["passed"] is False

    bad_vcf = tmp_path / "bad_sw49.vcf"
    bad_vcf.write_text(
        "##fileformat=VCFv4.3\n"
        f"##contig=<ID=chr1,length={len(seq)}>\n"
        '##FILTER=<ID=InDelLikely,Description="Bad SV filter">\n'
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n"
        f"chr1\t101\t.\t{seq[100]}\t<INS>\t50\tInDelLikely\t.\tGT\t0/1\n",
        encoding="utf-8",
    )
    sw49_bad = verify_l1_switch49_vcf_interop(bad_vcf, ref_fa=None)
    assert sw49_bad["passed"] is False
    assert any("Switch 49" in w for w in sw49_bad["warnings"])

    # Full L0 vs L1 vs L2 comparison on same-FASTA clinical pairing M1 + cross-FASTA M2
    truth = {
        ("chr1", 101, "A", "G"),
        ("chr1", 120, "C", "T"),
        ("chr1", 140, "G", "A"),  # low-mappability long-read rescue
    }
    m1_pair = PairingSpec(
        pairing_id="M1",
        donor_group_id="CLIN_DONOR_1",
        platforms=[
            PlatformInput(
                platform_id="illumina",
                chemistry="ILLUMINA_SBS",
                ref_fasta_id="GRCh38.d1.vd1",
                alignment_path=bam_a,
                vcf_path=good_vcf,
                homopolymer_error_rate=0.02,
                mappability_weight=0.75,
                calls=[
                    {"chrom": "chr1", "pos": 101, "ref": "A", "alt": "G", "af": 0.48, "dp": 50, "mapq": 60.0},
                    {"chrom": "chr1", "pos": 120, "ref": "C", "alt": "T", "af": 0.45, "dp": 50, "mapq": 60.0},
                ],
            ),
            PlatformInput(
                platform_id="ont_r10",
                chemistry="ONT_R10",
                ref_fasta_id="GRCh38.d1.vd1",
                alignment_path=bam_b_same,
                vcf_path=good_vcf,
                homopolymer_error_rate=0.35,
                mappability_weight=0.95,
                calls=[
                    {"chrom": "chr1", "pos": 101, "ref": "A", "alt": "G", "af": 0.46, "dp": 40, "mapq": 60.0},
                    {"chrom": "chr1", "pos": 120, "ref": "C", "alt": "T", "af": 0.44, "dp": 40, "mapq": 60.0},
                    {"chrom": "chr1", "pos": 140, "ref": "G", "alt": "A", "af": 0.50, "dp": 35, "mapq": 60.0, "low_mappability_region": True},
                    # Single-platform ONT homopolymer indel FP -> L2 suppresses, naive L1 union would include
                    {"chrom": "chr1", "pos": 160, "ref": "AAAAA", "alt": "AAAA", "af": 0.18, "dp": 30, "mapq": 50.0, "homopolymer_len": 8},
                ],
            ),
        ],
        truth_calls=truth,
        eval_bed_bases=1_000_000,
        is_benchmark_only=False,
        clinical_workflow_class="CLINICAL_DUAL_PLATFORM",
        ref_fasta_path=fa_a,
    )

    m2_cross_fasta = PairingSpec(
        pairing_id="M2",
        donor_group_id="CLIN_DONOR_2",
        platforms=[
            PlatformInput(
                platform_id="illumina_giabv3",
                chemistry="ILLUMINA_SBS",
                ref_fasta_id="GRCh38_GIABv3",
                sq_m5_map={"chr1": valid_m5},
                calls=[{"chrom": "chr1", "pos": 101, "ref": "A", "alt": "G", "af": 0.5, "dp": 40, "mapq": 60.0}],
            ),
            PlatformInput(
                platform_id="ultima_d1vd1",
                chemistry="ULTIMA_UG100",
                ref_fasta_id="GRCh38.d1.vd1",
                sq_m5_map={"chr1": wrong_m5},
                calls=[{"chrom": "chr1", "pos": 101, "ref": "A", "alt": "G", "af": 0.48, "dp": 45, "mapq": 60.0}],
            ),
        ],
        truth_calls={("chr1", 101, "A", "G")},
        eval_bed_bases=1_000_000,
        is_benchmark_only=False,
        clinical_workflow_class="CLINICAL_CROSS_FASTA",
    )

    res = evaluate_multiplatform_joint_calling([m1_pair, m2_cross_fasta])
    by_id = {p["pairing_id"]: p for p in res["pairings"]}

    assert by_id["M1"]["tiers"]["L0"]["eligible"] is True
    assert by_id["M1"]["tiers"]["L1"]["switch49_interop_passed"] is True
    assert by_id["M1"]["tiers"]["L2"]["metrics"]["f1"] >= by_id["M1"]["tiers"]["L1"]["metrics"]["f1"]
    assert by_id["M1"]["tiers"]["L2"]["metrics"]["fp"] == 0
    assert by_id["M1"]["tiers"]["L2"]["metrics"]["tp"] == 3

    # Cross-FASTA M2 must be rejected from L0 and routed to L1/L2
    assert by_id["M2"]["tiers"]["L0"]["eligible"] is False
    assert by_id["M2"]["tiers"]["L1"]["metrics"]["tp"] == 1
    assert by_id["M2"]["tiers"]["L2"]["metrics"]["tp"] == 1


def test_m5_benchmark_only_pairing_strictly_barred_from_gate_c_go() -> None:
    from lib.multiplatform_prototype import (
        PairingSpec,
        PlatformInput,
        evaluate_multiplatform_joint_calling,
    )

    seq_m5 = "0123456789abcdef0123456789abcdef"
    truth = {
        ("chr1", 101, "A", "G"),
        ("chr1", 120, "C", "T"),
        ("chr1", 140, "G", "A"),
        ("chr1", 160, "T", "C"),
    }

    # M5 achieves massive joint gain: Illumina calls 2/4 (F1=0.667), HiFi calls 3/4 (F1=0.857),
    # joint L2 rescues all 4/4 (F1=1.000, +0.143 gain > 0.05) with 0 FP.
    m5_pairing = PairingSpec(
        pairing_id="M5",
        donor_group_id="HG002",
        platforms=[
            PlatformInput(
                platform_id="illumina",
                chemistry="ILLUMINA_SBS",
                ref_fasta_id="GRCh38.d1.vd1",
                sq_m5_map={"chr1": seq_m5},
                calls=[
                    {"chrom": "chr1", "pos": 101, "ref": "A", "alt": "G", "af": 0.5, "dp": 50, "mapq": 60.0},
                    {"chrom": "chr1", "pos": 120, "ref": "C", "alt": "T", "af": 0.5, "dp": 50, "mapq": 60.0},
                ],
            ),
            PlatformInput(
                platform_id="pacbio_hifi",
                chemistry="PACBIO_HIFI",
                ref_fasta_id="GRCh38.d1.vd1",
                sq_m5_map={"chr1": seq_m5},
                mappability_weight=0.95,
                calls=[
                    {"chrom": "chr1", "pos": 101, "ref": "A", "alt": "G", "af": 0.5, "dp": 40, "mapq": 60.0},
                    {"chrom": "chr1", "pos": 140, "ref": "G", "alt": "A", "af": 0.5, "dp": 40, "mapq": 60.0, "low_mappability_region": True},
                    {"chrom": "chr1", "pos": 160, "ref": "T", "alt": "C", "af": 0.5, "dp": 40, "mapq": 60.0, "low_mappability_region": True},
                ],
            ),
        ],
        truth_calls=truth,
        eval_bed_bases=1_000_000,
        is_benchmark_only=True,
        clinical_workflow_class="BENCHMARK_ONLY",
    )

    # Case A: M5 alone — passes analytical threshold (+0.143 F1 gain), yet Gate C MUST remain NO_GO
    res_only_m5 = evaluate_multiplatform_joint_calling([m5_pairing], min_f1_gain=0.05)
    p_m5 = res_only_m5["pairings"][0]
    assert p_m5["analytical_pass"] is True
    assert p_m5["f1_gain_vs_best_single"] > 0.10
    assert p_m5["gate_c_eligible"] is False
    assert p_m5["gate_c_barred"] is True
    assert p_m5["gate_c_barred_reason"] == "M5_BENCHMARK_ONLY_BARRED"
    assert p_m5["gate_c_pairing_go"] is False
    assert res_only_m5["gate_c"]["go"] is False
    assert res_only_m5["gate_c"]["decision"] == "NO_GO"
    assert res_only_m5["gate_c"]["m5_barred_from_gate_c_go"] is True
    assert "M5" in res_only_m5["gate_c"]["barred_pairing_ids"]
    assert "M5" not in res_only_m5["gate_c"]["eligible_pairing_ids"]
    assert "M5" not in res_only_m5["gate_c"]["qualifying_pairing_ids"]

    # Case B: M5 even if mislabeled is_benchmark_only=False -> ID 'M5' STILL barred fail-closed
    m5_mislabeled = PairingSpec(
        pairing_id="M5",
        donor_group_id="HG002",
        platforms=m5_pairing.platforms,
        truth_calls=truth,
        eval_bed_bases=1_000_000,
        is_benchmark_only=False,
        clinical_workflow_class="CLINICAL_DUAL_PLATFORM",
    )
    res_mislabeled = evaluate_multiplatform_joint_calling([m5_mislabeled], min_f1_gain=0.01)
    assert res_mislabeled["gate_c"]["go"] is False
    assert res_mislabeled["pairings"][0]["gate_c_barred"] is True

    # Case C: M5 + eligible clinical M1 that meets threshold -> Gate C GO driven strictly by M1
    m1_eligible = PairingSpec(
        pairing_id="M1",
        donor_group_id="CLIN_DONOR_1",
        platforms=m5_pairing.platforms,
        truth_calls=truth,
        eval_bed_bases=1_000_000,
        is_benchmark_only=False,
        clinical_workflow_class="CLINICAL_DUAL_PLATFORM",
    )
    res_mixed = evaluate_multiplatform_joint_calling([m5_pairing, m1_eligible], min_f1_gain=0.05)
    assert res_mixed["gate_c"]["go"] is True
    assert res_mixed["gate_c"]["decision"] == "GO"
    assert res_mixed["gate_c"]["eligible_pairing_ids"] == ["M1"]
    assert res_mixed["gate_c"]["barred_pairing_ids"] == ["M5"]
    assert res_mixed["gate_c"]["qualifying_pairing_ids"] == ["M1"]


# ---------------------------------------------------------------------------
# 5. HP-01..HP-14 Probes & live harness/perf_budget.py on HP-14 (0 edits to benchmarks/evidence/)
# ---------------------------------------------------------------------------


def test_hp01_to_hp14_probes_and_live_perf_budget_issue185(tmp_path: Path) -> None:
    from lib.hypothesis_probes import (
        CORE_HYPOTHESIS_IDS,
        emit_issue185_perf_budget_receipts,
        measure_issue185_compat_pair,
        run_hypothesis_probes,
        verify_issue185_perf_budget,
    )

    evidence_before = _snapshot_benchmarks_evidence()

    # 1. Real-data live measurement on bundled Colo829-18_S3-sort.bam + harness/slices/s3.bed + hg19.fa
    vardict_bin = Path(os.environ.get("VARDICTRUST_BIN", str(DEFAULT_VARDICTRUST_BIN)))
    assert vardict_bin.is_file(), f"Release binary missing at {vardict_bin}"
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
    s3_bed = REPO_ROOT / "harness" / "slices" / "s3.bed"
    hg19_fa = REPO_ROOT / "VarDictJava" / "testdata" / "fastas" / "hg19.fa"
    assert colo_bam.is_file(), f"Missing real BAM: {colo_bam}"
    assert s3_bed.is_file(), f"Missing real BED: {s3_bed}"
    assert hg19_fa.is_file(), f"Missing real FASTA: {hg19_fa}"

    measured = measure_issue185_compat_pair(
        bin_path=vardict_bin,
        fasta_path=hg19_fa,
        bam_path=colo_bam,
        bed_path=s3_bed,
        work_dir=tmp_path / "colo829_live_measure",
        repeats=3,
    )
    assert measured["baseline_exit"] == 0
    assert measured["candidate_exit"] == 0
    assert measured["baseline_wall_s"] > 0.0
    assert measured["candidate_wall_s"] > 0.0
    assert measured["baseline_rss_kb"] > 0
    assert measured["candidate_rss_kb"] > 0
    assert measured["provenance"] == "live_vardictrust_binary"

    # Emit genuine measured Colo829 timings/RSS via live run_hypothesis_probes (no fabricated wall ratios)
    live_cache = tmp_path / "live_hp14_cache"
    live_out = tmp_path / "live_hp14_out"
    live_report_path = run_hypothesis_probes(
        cache_dir=live_cache,
        out_dir=live_out,
        hypothesis_ids=["HP-14"],
        probe_inputs={
            "HP-14": {
                "name": "issue185_colo829_s3_live",
                "bam_path": str(colo_bam),
                "bed_path": str(s3_bed),
                "fasta_path": str(hg19_fa),
                "repeats": 3,
            }
        },
        bin_path=vardict_bin,
        repo_root=REPO_ROOT,
        tolerance_pct=10.0,
    )
    assert live_report_path.is_file()
    live_base_receipt = json.loads(
        (live_cache / "perf_budget_issue185" / "baseline" / "issue185_colo829_s3_live.json").read_text(
            encoding="utf-8"
        )
    )
    live_cand_receipt = json.loads(
        (live_cache / "perf_budget_issue185" / "candidate" / "issue185_colo829_s3_live.json").read_text(
            encoding="utf-8"
        )
    )
    for rec in (live_base_receipt, live_cand_receipt):
        assert rec["provenance"] == "live_vardictrust_binary"
        assert rec["rust_wall_s"] > 0.0
        assert rec["rust_rss_kb"] > 0
        assert rec["rust_exit"] == 0
        assert rec["result"] == "PASS"
        assert "rust_time" not in rec
        assert "java_time" not in rec

    # Normalized Gate G receipt MUST be mirrored to out_dir / "perf_budget_result.json"
    cache_gate_g = live_cache / "perf_budget_issue185" / "perf_budget_result.json"
    mirrored_gate_g = live_out / "perf_budget_result.json"
    assert cache_gate_g.is_file()
    assert mirrored_gate_g.is_file()
    mirrored_payload = json.loads(mirrored_gate_g.read_text(encoding="utf-8"))
    assert mirrored_payload == json.loads(cache_gate_g.read_text(encoding="utf-8"))
    assert isinstance(mirrored_payload["perf_budget_passed"], bool)
    assert mirrored_payload["wall_overhead_pct"] is not None
    assert mirrored_payload["rss_overhead_pct"] is not None
    assert mirrored_payload["returncode"] in (0, 1)

    # 2. Clearly separated deterministic tolerance-boundary receipts (+2% pass <= 10%, +25% fail > 10%)
    probe_inputs = {
        "HP-14": {
            "workloads": [
                {
                    "name": "issue185_compat_off_wgs_slice",
                    "baseline_wall_s": 1.200,
                    "baseline_rss_kb": 42000,
                    "candidate_wall_s": 1.224,  # +2.0% <= 10.0%
                    "candidate_rss_kb": 43260,  # +3.0% <= 10.0%
                    "rust_exit": 0,
                    "result": "PASS",
                    "provenance": "deterministic_tolerance_boundary_pass",
                },
            ]
        }
    }

    report_path = run_hypothesis_probes(
        cache_dir=tmp_path,
        out_dir=tmp_path / "probe_reports",
        probe_inputs=probe_inputs,
        repo_root=REPO_ROOT,
        tolerance_pct=10.0,
    )
    assert report_path.is_file()
    report = json.loads(report_path.read_text(encoding="utf-8"))

    # All 14 core hypotheses evaluated
    evaluated_ids = [r["hypothesis_id"] for r in report["results"]]
    assert evaluated_ids == list(CORE_HYPOTHESIS_IDS)

    hp14_res = next(r for r in report["results"] if r["hypothesis_id"] == "HP-14")
    assert hp14_res["passed"] is True
    assert hp14_res["metrics"]["perf_budget_returncode"] == 0
    assert hp14_res["metrics"]["perf_budget_pass"] is True
    assert hp14_res["metrics"]["perf_budget_passed"] is True
    assert hp14_res["metrics"]["wall_overhead_pct"] == pytest.approx(2.0)
    assert hp14_res["metrics"]["rss_overhead_pct"] == pytest.approx(3.0)

    mirrored_det = tmp_path / "probe_reports" / "perf_budget_result.json"
    assert mirrored_det.is_file()
    det_payload = json.loads(mirrored_det.read_text(encoding="utf-8"))
    assert det_payload["perf_budget_passed"] is True
    assert det_payload["wall_overhead_pct"] == pytest.approx(2.0)
    assert det_payload["rss_overhead_pct"] == pytest.approx(3.0)

    base_dir = tmp_path / "perf_budget_issue185" / "baseline"
    cand_dir = tmp_path / "perf_budget_issue185" / "candidate"
    assert base_dir.is_dir() and cand_dir.is_dir()

    receipt_files = sorted(cand_dir.glob("*.json"))
    assert len(receipt_files) == 1
    for rf in list(base_dir.glob("*.json")) + receipt_files:
        payload = json.loads(rf.read_text(encoding="utf-8"))
        assert "rust_wall_s" in payload and payload["rust_wall_s"] > 0
        assert "rust_rss_kb" in payload and payload["rust_rss_kb"] > 0
        assert payload["rust_exit"] == 0
        assert payload["result"] == "PASS"
        # Suite-schema requirement: MUST omit rust_time and java_time
        assert "rust_time" not in payload
        assert "java_time" not in payload

    # Direct live CLI invocation of harness/perf_budget.py exits 0
    live_proc = subprocess.run(
        [
            sys.executable,
            str(REPO_ROOT / "harness" / "perf_budget.py"),
            "--baseline",
            str(base_dir),
            "--current",
            str(cand_dir),
            "--tolerance",
            "10.0",
        ],
        capture_output=True,
        text=True,
        check=False,
    )
    assert live_proc.returncode == 0, f"perf_budget.py failed: {live_proc.stdout}\n{live_proc.stderr}"
    parsed_live = json.loads(live_proc.stdout)
    assert parsed_live["pass"] is True

    # Negative regression check: > 10% wall-time jump must fail perf_budget.py (exit 1)
    reg_cache = tmp_path / "reg_cache"
    reg_emitted = emit_issue185_perf_budget_receipts(
        reg_cache,
        [
            {
                "name": "issue185_regressed",
                "baseline_wall_s": 1.000,
                "baseline_rss_kb": 40000,
                "candidate_wall_s": 1.250,  # +25% > 10% tolerance
                "candidate_rss_kb": 40000,
                "rust_exit": 0,
                "result": "PASS",
            }
        ],
    )
    reg_check = verify_issue185_perf_budget(
        reg_emitted["baseline_dir"],
        reg_emitted["candidate_dir"],
        repo_root=REPO_ROOT,
        tolerance_pct=10.0,
    )
    assert reg_check["returncode"] == 1
    assert reg_check["passed"] is False

    # Hard code-level guard: refusing any write targeting benchmarks/evidence/
    with pytest.raises(ValueError, match="immutable"):
        emit_issue185_perf_budget_receipts(
            REPO_ROOT / "benchmarks" / "evidence",
            [
                {
                    "name": "forbidden_write",
                    "baseline_wall_s": 1.0,
                    "baseline_rss_kb": 1000,
                    "candidate_wall_s": 1.0,
                    "candidate_rss_kb": 1000,
                }
            ],
            subdir=".",
            repo_root=REPO_ROOT,
        )

    # Zero edits to benchmarks/evidence/*.json
    evidence_after = _snapshot_benchmarks_evidence()
    assert evidence_after == evidence_before


def test_emit_issue185_perf_budget_receipts_purges_stale_schema_smoke(tmp_path: Path) -> None:
    """
    Regression test (B-09): `emit_issue185_perf_budget_receipts` must auto-purge any pre-existing
    `*schema_smoke*.json` (and any stale receipt carrying `schema_smoke` provenance) inside
    `perf_budget_issue185/{baseline,candidate}/` when emitting live receipts, while propagating
    optional `gate_g_mask` metadata cleanly into `perf_budget_result.json`.
    """
    from lib.hypothesis_probes import (
        emit_issue185_perf_budget_receipts,
        run_hypothesis_probes,
        verify_issue185_perf_budget,
    )

    perf_root = tmp_path / "perf_budget_issue185"
    base_dir = perf_root / "baseline"
    cand_dir = perf_root / "candidate"
    base_dir.mkdir(parents=True, exist_ok=True)
    cand_dir.mkdir(parents=True, exist_ok=True)

    # Seed stale schema-smoke artifacts (both filename-matched and provenance-matched)
    stale_payload = {
        "workload": "issue185_compat_off_schema_smoke",
        "hypothesis_id": "HP-14",
        "issue": 185,
        "rust_wall_s": 1.0,
        "rust_rss_kb": 40000,
        "rust_exit": 0,
        "result": "PASS",
        "provenance": "schema_smoke_default",
    }
    for sub in (base_dir, cand_dir):
        (sub / "issue185_compat_off_schema_smoke.json").write_text(
            json.dumps(stale_payload), encoding="utf-8"
        )
        (sub / "stale_prov_only.json").write_text(
            json.dumps({**stale_payload, "workload": "stale_prov_only"}), encoding="utf-8"
        )

    emitted = emit_issue185_perf_budget_receipts(
        tmp_path,
        [
            {
                "name": "issue185_colo829_s3_live",
                "baseline_wall_s": 0.050,
                "baseline_rss_kb": 240000,
                "candidate_wall_s": 0.051,
                "candidate_rss_kb": 241000,
                "rust_exit": 0,
                "result": "PASS",
                "provenance": "live_vardictrust_binary",
            }
        ],
        repo_root=REPO_ROOT,
    )
    assert [Path(p).name for p in sorted(base_dir.glob("*.json"))] == ["issue185_colo829_s3_live.json"]
    assert [Path(p).name for p in sorted(cand_dir.glob("*.json"))] == ["issue185_colo829_s3_live.json"]
    assert len(emitted.get("purged_schema_smoke_files", [])) == 4

    verdict = verify_issue185_perf_budget(
        emitted["baseline_dir"],
        emitted["candidate_dir"],
        repo_root=REPO_ROOT,
        tolerance_pct=10.0,
    )
    assert verdict["passed"] is True
    runs = (verdict["parsed_stdout"] or {}).get("runs") or {}
    assert set(runs.keys()) == {"issue185_colo829_s3_live"}

    # Re-seed stale schema_smoke and verify run_hypothesis_probes purges it and records gate_g_mask
    for sub in (base_dir, cand_dir):
        (sub / "issue185_compat_off_schema_smoke.json").write_text(
            json.dumps(stale_payload), encoding="utf-8"
        )
    report_path = run_hypothesis_probes(
        cache_dir=tmp_path,
        out_dir=tmp_path / "out_probes",
        hypothesis_ids=["HP-14"],
        probe_inputs={
            "HP-14": {
                "gate_g_mask": "0x3F",
                "workloads": [
                    {
                        "name": "issue185_colo829_s3_live",
                        "baseline_wall_s": 0.050,
                        "baseline_rss_kb": 240000,
                        "candidate_wall_s": 0.051,
                        "candidate_rss_kb": 241000,
                        "rust_exit": 0,
                        "result": "PASS",
                        "provenance": "live_vardictrust_binary",
                    }
                ],
            }
        },
        repo_root=REPO_ROOT,
        tolerance_pct=10.0,
    )
    assert report_path.is_file()
    assert not (base_dir / "issue185_compat_off_schema_smoke.json").exists()
    assert not (cand_dir / "issue185_compat_off_schema_smoke.json").exists()
    res_json = json.loads((perf_root / "perf_budget_result.json").read_text(encoding="utf-8"))
    assert res_json["perf_budget_passed"] is True
    assert res_json["gate_g_mask"] == "0x3F"
    assert set(res_json["parsed_stdout"]["runs"].keys()) == {"issue185_colo829_s3_live"}


def test_standalone_rust_ablator_contract_and_live_real_bam_loo(tmp_path: Path) -> None:
    """
    Task P2 contract test:
    1. `benchmarks/clinical-v2-study/.gitignore` ignores `rust_ablator/target/`.
    2. `rust_ablator/Cargo.toml` declares an explicit empty `[workspace]` table, zero `build.rs`,
       and `rust_ablator/src/main.rs` enforces `#![forbid(unsafe_code)]` with zero non-test
       `unwrap()`/`expect()`/`panic!()`.
    3. `git diff -- crates/ Cargo.toml Cargo.lock` in the study worktree is empty (hard firewall).
    4. Live `rust_ablator --help`, `--list` (57 switches + 6 pre-VCF modules), and `--mode switch-loo`
       execute cleanly on real git-tracked `Colo829-18_S3-sort.bam` + `s3.bed` + `hg19.fa`.
    """
    # Real-data provenance: VarDictJava integration BAM Colo829-18_S3-sort.bam + harness/slices/s3.bed + hg19.fa
    study_dir = REPO_ROOT / "benchmarks" / "clinical-v2-study"
    ablator_dir = study_dir / "rust_ablator"
    cargo_toml = ablator_dir / "Cargo.toml"
    cargo_lock = ablator_dir / "Cargo.lock"
    main_rs = ablator_dir / "src" / "main.rs"
    gitignore_txt = (study_dir / ".gitignore").read_text(encoding="utf-8")

    assert "rust_ablator/target/" in gitignore_txt.splitlines()
    assert cargo_toml.is_file() and cargo_lock.is_file() and main_rs.is_file()
    assert not (ablator_dir / "build.rs").exists()

    toml_lines = [ln.strip() for ln in cargo_toml.read_text(encoding="utf-8").splitlines()]
    assert "[workspace]" in toml_lines

    src_txt = main_rs.read_text(encoding="utf-8")
    assert "#![forbid(unsafe_code)]" in src_txt
    non_test_src = src_txt.split("#[cfg(test)]", 1)[0]
    assert ".unwrap(" not in non_test_src
    assert ".expect(" not in non_test_src
    assert "panic!(" not in non_test_src

    diff_proc = subprocess.run(
        ["git", "-C", str(REPO_ROOT), "diff", "--", "crates/", "Cargo.toml", "Cargo.lock"],
        capture_output=True,
        text=True,
        check=True,
    )
    assert diff_proc.stdout == ""

    cache_dir = Path("/mnt/media_backups/vardictrust-clinical-v2-study-cache")
    ablator_bin = cache_dir / "cargo-target" / "release" / "rust_ablator"
    if not ablator_bin.is_file():
        ablator_bin = cache_dir / "ablator-target" / "release" / "rust_ablator"
    assert ablator_bin.is_file(), f"Expected compiled rust_ablator binary at {ablator_bin}"

    help_proc = subprocess.run([str(ablator_bin), "--help"], capture_output=True, text=True, check=True)
    assert "switch-loo" in help_proc.stdout and "pre-vcf-sweep" in help_proc.stdout

    list_proc = subprocess.run([str(ablator_bin), "--list"], capture_output=True, text=True, check=True)
    inv = json.loads(list_proc.stdout)
    assert inv["compat_switch_count"] == 57
    assert inv["pre_vcf_module_count"] == 6
    assert len(inv["switches"]) == 57
    assert len(inv["pre_vcf_modules"]) == 6

    colo_fa = REPO_ROOT / "VarDictJava/testdata/fastas/hg19.fa"
    colo_bam = (
        REPO_ROOT
        / "VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests/Colo829-18_S3-sort.bam"
    )
    colo_bed = REPO_ROOT / "harness/slices/s3.bed"
    loo_out = tmp_path / "colo829_loo"
    subprocess.run(
        [
            str(ablator_bin),
            "--mode",
            "switch-loo",
            "-G",
            str(colo_fa),
            "-b",
            str(colo_bam),
            "--bed",
            str(colo_bed),
            "-N",
            "COLO829_S3",
            "--switches",
            "1,14,57",
            "--threads",
            "2",
            "--out-dir",
            str(loo_out),
        ],
        check=True,
    )
    summary_js = json.loads((loo_out / "switch_loo_summary.json").read_text(encoding="utf-8"))
    assert summary_js["compat_switch_count"] == 57
    assert summary_js["evaluated_rows"] == 3
    assert summary_js["baseline_compat_off"]["vd_gt_dp_violations"] == 0
    assert all(row["vd_gt_dp_violations"] == 0 for row in summary_js["rows"])


def test_issue185_overlay_pre_vcf_gate_mask_pin_and_pass_invariance_on_real_bam(
    tmp_path: Path,
) -> None:
    """
    Task P2 Issue #185 overlay contract test on real git-tracked `Colo829-18_S3-sort.bam`:
    - Unset `--pre-vcf-gate-mask` and `--pre-vcf-gate-mask=0x00` match stock `vardictrust`
      100% line-for-line across `--compat={vardictjava,v1.1,v1.2,v1.3,off}`.
    - `--pre-vcf-gate-mask=0x3F` (and `"all"` / `"switch_185_audit"`) preserves 100% exact
      `PASS` lines, introduces zero `VD > DP` or coordinate-ordering violations, and runs
      cleanly through `rust_ablator --mode pre-vcf-sweep`.
    """
    # Real-data provenance: VarDictJava integration BAM Colo829-18_S3-sort.bam + harness/slices/s3.bed + hg19.fa
    cache_dir = Path("/mnt/media_backups/vardictrust-clinical-v2-study-cache")
    gate_g_bin = cache_dir / "cargo-target" / "release" / "vardictrust-gate-g"
    if not gate_g_bin.is_file():
        gate_g_bin = cache_dir / "ablator-target" / "release" / "vardictrust"
    ablator_bin = cache_dir / "cargo-target" / "release" / "rust_ablator"
    if not ablator_bin.is_file():
        ablator_bin = cache_dir / "ablator-target" / "release" / "rust_ablator"
    stock_bin = Path("/mnt/media_backups/VarDictRust/target/release/vardictrust")
    assert gate_g_bin.is_file() and ablator_bin.is_file() and stock_bin.is_file()

    colo_fa = REPO_ROOT / "VarDictJava/testdata/fastas/hg19.fa"
    colo_bam = (
        REPO_ROOT
        / "VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests/Colo829-18_S3-sort.bam"
    )
    colo_bed = REPO_ROOT / "harness/slices/s3.bed"

    def _pass_lines(vcf_p: Path) -> list[str]:
        out = []
        for ln in vcf_p.read_text(encoding="utf-8").splitlines():
            if ln and not ln.startswith("#"):
                cols = ln.split("\t")
                if cols[6] in ("PASS", "."):
                    out.append(ln)
        return out

    for tier in ("vardictjava", "v1.1", "v1.2", "v1.3", "off"):
        stock_vcf = tmp_path / f"stock_{tier}.vcf"
        unset_vcf = tmp_path / f"unset_{tier}.vcf"
        zero_vcf = tmp_path / f"zero_{tier}.vcf"
        mask_vcf = tmp_path / f"mask_{tier}.vcf"
        base_args = [
            "-G",
            str(colo_fa),
            "-b",
            str(colo_bam),
            "-N",
            "COLO829_S3",
            "-th",
            "2",
            f"--compat={tier}",
            "-c",
            "1",
            "-S",
            "2",
            "-E",
            "3",
            "-g",
            "4",
            "-z",
            str(colo_bed),
        ]
        subprocess.run([str(stock_bin), "--output", str(stock_vcf), *base_args], check=True)
        subprocess.run([str(gate_g_bin), "--output", str(unset_vcf), *base_args], check=True)
        subprocess.run(
            [str(gate_g_bin), "--pre-vcf-gate-mask=0x00", "--output", str(zero_vcf), *base_args],
            check=True,
        )
        subprocess.run(
            [str(gate_g_bin), "--pre-vcf-gate-mask=0x3F", "--output", str(mask_vcf), *base_args],
            check=True,
        )
        assert stock_vcf.read_text(encoding="utf-8") == unset_vcf.read_text(encoding="utf-8")
        assert stock_vcf.read_text(encoding="utf-8") == zero_vcf.read_text(encoding="utf-8")
        assert _pass_lines(unset_vcf) == _pass_lines(mask_vcf)

    # Verify alias spellings ("all" and "switch_185_audit") match "0x3F"
    all_vcf = tmp_path / "alias_all.vcf"
    sw185_vcf = tmp_path / "alias_sw185.vcf"
    off_args = [
        "-G",
        str(colo_fa),
        "-b",
        str(colo_bam),
        "-N",
        "COLO829_S3",
        "-th",
        "2",
        "--compat=off",
        "-c",
        "1",
        "-S",
        "2",
        "-E",
        "3",
        "-g",
        "4",
        "-z",
        str(colo_bed),
    ]
    subprocess.run(
        [str(gate_g_bin), "--pre-vcf-gate-mask=all", "--output", str(all_vcf), *off_args],
        check=True,
    )
    subprocess.run(
        [
            str(gate_g_bin),
            "--pre-vcf-gate-mask=switch_185_audit",
            "--output",
            str(sw185_vcf),
            *off_args,
        ],
        check=True,
    )
    assert all_vcf.read_text(encoding="utf-8") == (tmp_path / "mask_off.vcf").read_text(
        encoding="utf-8"
    )
    assert sw185_vcf.read_text(encoding="utf-8") == (tmp_path / "mask_off.vcf").read_text(
        encoding="utf-8"
    )

    sweep_out = tmp_path / "pre_vcf_sweep"
    subprocess.run(
        [
            str(ablator_bin),
            "--mode",
            "pre-vcf-sweep",
            "-G",
            str(colo_fa),
            "-b",
            str(colo_bam),
            "--bed",
            str(colo_bed),
            "-N",
            "COLO829_S3",
            "--threads",
            "2",
            "--gate-g-bin",
            str(gate_g_bin),
            "--out-dir",
            str(sweep_out),
        ],
        check=True,
    )
    sweep_js = json.loads((sweep_out / "pre_vcf_sweep_summary.json").read_text(encoding="utf-8"))
    assert sweep_js["all_pass_invariant"] is True
    assert sweep_js["recommended_gate_mask"] == "0x3F"


