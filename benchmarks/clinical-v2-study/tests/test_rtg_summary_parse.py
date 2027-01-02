#!/usr/bin/env python3
"""Regression tests for `harness/confusion_ratchet.py::parse_rtg_summary_full`."""

from __future__ import annotations

import gzip
from pathlib import Path

import pytest

from lib import _conveyor

_CR = _conveyor.load_harness_module("confusion_ratchet")

RTG_ZERO_BASELINE_MSG = "0 total baseline variants, no summary statistics available\n"


def _write_gz(path: Path, text: str) -> None:
    with gzip.open(path, "wt", encoding="utf-8") as fh:
        fh.write(text)


def test_parse_rtg_summary_zero_baseline_standalone(tmp_path: Path) -> None:
    summary = tmp_path / "summary.txt"
    summary.write_text(RTG_ZERO_BASELINE_MSG, encoding="utf-8")

    parsed = _CR.parse_rtg_summary_full(summary)
    expected = {
        "threshold": "None",
        "tp_baseline": 0,
        "tp_call": 0,
        "fp": 0,
        "fn": 0,
        "precision": 0.0,
        "sensitivity": 0.0,
        "f1": 0.0,
    }
    assert parsed["none"] == expected
    assert parsed["optimal"] == expected


def test_parse_rtg_summary_zero_baseline_recovers_fp_from_weighted_roc(tmp_path: Path) -> None:
    # Case A: 0 baseline variants, 0 call variants (no data rows in weighted_roc.tsv.gz)
    dir_zero = tmp_path / "rtg_0_0"
    dir_zero.mkdir()
    (dir_zero / "summary.txt").write_text(RTG_ZERO_BASELINE_MSG, encoding="utf-8")
    _write_gz(
        dir_zero / "weighted_roc.tsv.gz",
        "#Version RTG Tools 3.13 / Core c27844a5bb (2025-05-27), ROC output 1.2\n"
        "#selection: ALL\n"
        "#total baseline variants: 0\n"
        "#total call variants: 0\n"
        "#score field: GQ (FORMAT)\n"
        "#score\ttrue_positives_baseline\tfalse_positives\ttrue_positives_call\n",
    )
    parsed_zero = _CR.parse_rtg_summary_full(dir_zero / "summary.txt")
    assert parsed_zero["none"]["fp"] == 0
    assert parsed_zero["none"]["tp_baseline"] == 0
    assert parsed_zero["none"]["fn"] == 0

    # Case B: 0 baseline variants, cumulative scored + unscored FP rows in weighted_roc.tsv.gz
    dir_fp = tmp_path / "rtg_0_5"
    dir_fp.mkdir()
    (dir_fp / "summary.txt").write_text(RTG_ZERO_BASELINE_MSG, encoding="utf-8")
    _write_gz(
        dir_fp / "weighted_roc.tsv.gz",
        "#Version RTG Tools 3.13 / Core c27844a5bb (2025-05-27), ROC output 1.2\n"
        "#selection: ALL\n"
        "#total baseline variants: 0\n"
        "#total call variants: 5\n"
        "#score field: QUAL\n"
        "#score\ttrue_positives_baseline\tfalse_positives\ttrue_positives_call\n"
        "60.000\t0.00\t2.00\t0.00\n"
        "30.000\t0.00\t4.00\t0.00\n"
        "None\t0.00\t5.00\t0.00\n",
    )
    parsed_fp = _CR.parse_rtg_summary_full(dir_fp / "summary.txt")
    assert parsed_fp["none"]["fp"] == 5
    assert parsed_fp["optimal"]["fp"] == 5
    assert parsed_fp["none"]["tp_baseline"] == 0
    assert parsed_fp["none"]["tp_call"] == 0
    assert parsed_fp["none"]["fn"] == 0
    assert parsed_fp["none"]["precision"] == 0.0
    assert parsed_fp["none"]["sensitivity"] == 0.0
    assert parsed_fp["none"]["f1"] == 0.0


def test_compute_rtg_quadrants_zero_baseline_falls_back_to_fp_vcf(tmp_path: Path) -> None:
    bed = tmp_path / "eval.bed"
    bed.write_text("chr7\t94666550\t94666650\n", encoding="utf-8")

    truth_gz = tmp_path / "empty_truth.vcf.gz"
    _write_gz(
        truth_gz,
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
    )

    rtg_dir = tmp_path / "rtg_out"
    rtg_dir.mkdir()
    (rtg_dir / "summary.txt").write_text(RTG_ZERO_BASELINE_MSG, encoding="utf-8")
    _write_gz(
        rtg_dir / "fp.vcf.gz",
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chr7\t94666599\t.\tTA\tT\t60\tPASS\t.\n"
        "chr7\t94666610\t.\tC\tG\t50\tPASS\t.\n",
    )

    res = _CR.compute_rtg_quadrants(rtg_dir, truth_gz, bed)
    assert res["eval_bed_bases"] == 100
    assert res["truth_ref_bases"] == 0
    assert res["fp_ref_span"] == 3  # 2 bp ('TA') + 1 bp ('C')
    assert res["quadrants"] == {
        "tp_baseline": 0,
        "tp_call": 0,
        "fp": 2,
        "fn": 0,
        "tn_bases": 97,
        "tn_sites": 98,
    }


def test_parse_rtg_summary_standard_numeric_rows_unchanged(tmp_path: Path) -> None:
    summary = tmp_path / "summary.txt"
    summary.write_text(
        "Threshold  True-pos-baseline  True-pos-call  False-pos  False-neg  Precision  Sensitivity  F-measure\n"
        "---------------------------------------------------------------------------------------------------\n"
        "   25.000                 95             94          3          5     0.9691       0.9500     0.9595\n"
        "     None                 98             97         20          2     0.8291       0.9800     0.8982\n",
        encoding="utf-8",
    )
    parsed = _CR.parse_rtg_summary_full(summary)
    assert parsed["none"]["threshold"] == "None"
    assert parsed["none"]["tp_baseline"] == 98
    assert parsed["none"]["tp_call"] == 97
    assert parsed["none"]["fp"] == 20
    assert parsed["none"]["fn"] == 2
    assert parsed["optimal"]["threshold"] == "25.000"
    assert parsed["optimal"]["f1"] == pytest.approx(0.9595)


@pytest.mark.parametrize(
    "content",
    [
        "",
        "   \n\n",
        "Threshold  True-pos-baseline  True-pos-call  False-pos  False-neg  Precision  Sensitivity  F-measure\n"
        "---------------------------------------------------------------------------------------------------\n",
        "Threshold  True-pos-baseline  True-pos-call  False-pos  False-neg  Precision  Sensitivity  F-measure\n"
        "---------------------------------------------------------------------------------------------------\n"
        "     None              total              2          1          0     0.6667       1.0000     0.8000\n",
        "0 total unexpected tokens that are not an RTG sentinel\n",
        RTG_ZERO_BASELINE_MSG + "unexpected trailing corruption line with eight tokens here\n",
    ],
)
def test_parse_rtg_summary_rejects_malformed_or_empty_summaries(tmp_path: Path, content: str) -> None:
    summary = tmp_path / "summary.txt"
    summary.write_text(content, encoding="utf-8")
    with pytest.raises(ValueError):
        _CR.parse_rtg_summary_full(summary)


def test_parse_rtg_summary_missing_file_raises(tmp_path: Path) -> None:
    with pytest.raises(FileNotFoundError):
        _CR.parse_rtg_summary_full(tmp_path / "nonexistent_summary.txt")
