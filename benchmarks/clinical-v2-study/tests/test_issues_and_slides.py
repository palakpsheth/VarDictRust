#!/usr/bin/env python3
r"""
Task A7 TDD suite covering:
1. `lib/issue_generator.py`:
   - `evaluate_gates_g_through_a(...) -> dict[str, Any]` in exact execution order
     `Gate G -> F -> D -> E -> C -> B -> A`, requiring demonstrable out-of-donor LOSO
     Recall, Specificity, and F1 lift before `v2.0.0` `GO`.
   - `stage_v200_spec_and_issues(..., publish=False, confirm_owner_approved=False)` +
     `__main__` CLI (`--results-dir`, `--out-dir`, `--spec-out`, `--tsv-out`,
     `--ledger-out`, `--dry-run-only`, `--publish`, `--confirm-owner-approved`,
     `--lock-held`):
       * dry-run default with 0 `gh` calls;
       * requires BOTH `--publish` AND `--confirm-owner-approved` for any `gh` call;
       * zero arbitrary ticket cap;
       * 100% evaluated ideas recorded in `v200_feature_evaluation_ledger.tsv`;
       * routes `#184`/`#185`/`#214` to `existing_issue_{184,185,214}_*_spec.md`;
       * validates all 7 required sections in `issue185_vardictjava62_spec.md`.
   - `lint_claim_defensibility_and_manuscript(texts: Mapping[str, str]) -> list[str]`:
       * flags barred claims, in-sample `QUAL >= 126/128/176` cherry-picks, and
         deterministic-CLI Clopper-Pearson CIs on fixtures AND current `paper/manuscript.md`;
       * enforces `== 0` violations when `STUDY_POST_PHASE_B=1`.
2. `scripts/calibrate_assay.py`:
   - 100% pure Python 3 stdlib (0 PyPI / 0 `lib.*` imports).
   - Closed-form `k=0`/`k=n` + log-space Lentz incomplete-beta Clopper-Pearson 95% CIs
     matching `scipy.stats.beta.ppf` at `atol=1e-9` across `n in {8, 20, 100_000}` and
     `k in {0, 1, n//2, n}`.
   - Mandatory `"NOT CLSI EP17-A2 LoB/LoD95"` banner.
   - Real-data smoke test on `Colo829-18_S3-sort.bam` & `Colo829-19_S4-sort.bam`
     (`harness/slices/s3.bed`, `VarDictJava/testdata/fastas/hg19.fa`, release `vardictrust`).
3. `lib/build_slide_deck.py`:
   - `build_study_slide_deck(results_dir, out_dir) -> dict[str, Path]` + `__main__` CLI
     (`--results-dir`, `--out-dir`, `--lock-held`).
   - `50-60` `16:9` slides (`.pptx`; `.odp`/`.pdf` via headless LibreOffice when present
     using a unique `mktemp` profile under `$CACHE/tmp`).
   - `<= 5` bullets and `<= 12` words/bullet on all bulleted text slides.
4. `reproduce_study.sh` wiring for `run_stage_curated_spec()` and `run_slides()`.
5. `ASSAY_CALIBRATION_RUNBOOK.md` and `README.md` presence and static invariants.
"""

from __future__ import annotations

import ast
import csv
import importlib.util
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
from typing import Any

from pptx import Presentation
import pytest
from scipy.stats import beta as scipy_beta

STUDY_DIR = Path(__file__).resolve().parent.parent
REPO_ROOT = STUDY_DIR.parent.parent
REPRODUCE_SH = STUDY_DIR / "reproduce_study.sh"
CALIBRATE_SCRIPT = STUDY_DIR / "scripts" / "calibrate_assay.py"
MANUSCRIPT_MD = REPO_ROOT / "paper" / "manuscript.md"
RUNBOOK_MD = STUDY_DIR / "ASSAY_CALIBRATION_RUNBOOK.md"
STUDY_README_MD = STUDY_DIR / "README.md"

VARDICTRUST_RELEASE_BIN = Path("/mnt/media_backups/VarDictRust/target/release/vardictrust")
COLO829_CONTROL_BAM = (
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
COLO829_BLANK_BAM = (
    REPO_ROOT
    / "VarDictJava"
    / "src"
    / "test"
    / "resources"
    / "com"
    / "astrazeneca"
    / "vardict"
    / "integrationtests"
    / "Colo829-19_S4-sort.bam"
)
S3_BED = REPO_ROOT / "harness" / "slices" / "s3.bed"
HG19_FA = REPO_ROOT / "VarDictJava" / "testdata" / "fastas" / "hg19.fa"


def _make_passing_gate_evidence() -> dict[str, Any]:
    return {
        "G": {
            "unintended_pass_regressions": 0,
            "frozen_tier_diffs": 0,
            "wall_overhead_pct": 2.4,
            "rss_overhead_pct": 1.8,
            "truth_blind_pass_invariant": True,
            "perf_budget_passed": True,
        },
        "F": {
            "ctdna_auroc_delta": 0.015,
            "lod95_ratio": 0.85,
            "technical_blank_fp": 0,
        },
        "D": {
            "bytes_per_variant": 16,
            "fp_reduction_significant": True,
            "fp_reduction_p_adj": 0.004,
            "gdna_sensitivity_loss": 0.0,
        },
        "E": {
            "max_abs_auroc_diff": 2.5e-5,
            "builtin_solid_myeloid_chip_rescues": 0,
        },
        "C": {
            "eligible_pairings": [
                {
                    "pairing_id": "M1_DNA_RNA",
                    "is_benchmark_only": False,
                    "recall_delta_pp": 1.6,
                    "fp_reduction_pct": 30.0,
                    "internal_read_pooling_delta_pp": 0.2,
                }
            ],
        },
        "B": {
            "out_of_donor_loso_verified": True,
            "loso_recall_delta": 0.021,
            "loso_specificity_delta": 0.012,
            "loso_fp_per_mb_delta": -1.8,
            "loso_f1_delta": 0.019,
            "technical_blank_added_fp": 0,
            "switch57_verified": True,
            "selected_mode": "Hybrid_2A_2C",
        },
        "A": {
            "nccn_tier1_net_loss": 0,
            "co_primary_non_inferior": True,
            "out_of_donor_loso_verified": True,
            "loso_recall_delta": 0.021,
            "loso_specificity_delta": 0.012,
            "loso_fp_per_mb_delta": -1.8,
            "loso_f1_delta": 0.019,
            "issue214_policy_pin_equivalent": True,
            "pileup_sort_independent_of_shift3": True,
            "legacy_var_and_vartovcf_safe": True,
            "cross_arch_bit_identical": True,
        },
    }


def _make_poison_bin(tmp_path: Path, name: str) -> tuple[Path, Path]:
    bin_dir = tmp_path / f"poison_{name}"
    bin_dir.mkdir(parents=True, exist_ok=True)
    marker = tmp_path / f"{name}_invoked.marker"
    shim = bin_dir / name
    shim.write_text(
        f"#!/usr/bin/env bash\necho invoked \"$@\" >> '{marker}'\nexit 99\n",
        encoding="utf-8",
    )
    shim.chmod(0o755)
    return bin_dir, marker


def _load_calibrate_module():
    spec = importlib.util.spec_from_file_location("_test_calibrate_assay", CALIBRATE_SCRIPT)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


# ---------------------------------------------------------------------------
# 1. Gate G -> F -> D -> E -> C -> B -> A Evaluator (`lib/issue_generator.py`)
# ---------------------------------------------------------------------------


def test_evaluate_gates_g_through_a_order_and_go_requires_loso_lift() -> None:
    from lib.issue_generator import evaluate_gates_g_through_a

    # Full passing evidence with demonstrable out-of-donor LOSO lift -> GO
    ev = _make_passing_gate_evidence()
    res = evaluate_gates_g_through_a(gate_evidence=ev)

    assert res["execution_order"] == ["G", "F", "D", "E", "C", "B", "A"]
    assert list(res["gates"].keys()) == ["G", "F", "D", "E", "C", "B", "A"]
    assert res["v200_verdict"] == "GO"
    assert res["go"] is True
    assert res["loso_lift"]["demonstrable_lift"] is True
    assert res["gates"]["G"]["passed"] is True
    assert res["gates"]["A"]["passed"] is True
    assert res["gates"]["C"]["merge_location"] == "external_vcf"

    # Missing or non-positive out-of-donor LOSO Recall, Specificity, or F1 lift -> NO_GO
    for field_name, bad_val in (
        ("loso_recall_delta", 0.0),
        ("loso_recall_delta", -0.005),
        ("loso_f1_delta", 0.0),
        ("out_of_donor_loso_verified", False),
    ):
        ev_bad = _make_passing_gate_evidence()
        ev_bad["A"][field_name] = bad_val
        ev_bad["B"][field_name] = bad_val
        res_bad = evaluate_gates_g_through_a(gate_evidence=ev_bad)
        assert res_bad["v200_verdict"] == "NO_GO", f"Expected NO_GO for {field_name}={bad_val}"
        assert res_bad["go"] is False

    # Specificity regression (specificity_delta <= 0 AND fp_per_mb_delta >= 0) -> NO_GO
    ev_spec_bad = _make_passing_gate_evidence()
    ev_spec_bad["A"]["loso_specificity_delta"] = 0.0
    ev_spec_bad["A"]["loso_fp_per_mb_delta"] = 0.5
    ev_spec_bad["B"]["loso_specificity_delta"] = 0.0
    ev_spec_bad["B"]["loso_fp_per_mb_delta"] = 0.5
    res_spec_bad = evaluate_gates_g_through_a(gate_evidence=ev_spec_bad)
    assert res_spec_bad["v200_verdict"] == "NO_GO"
    assert res_spec_bad["go"] is False


def test_evaluate_gates_blocks_on_gate_g_nccn_loss_m5_and_empty_evidence() -> None:
    from lib.issue_generator import evaluate_gates_g_through_a

    # Empty evidence fails closed -> NO_GO
    empty_res = evaluate_gates_g_through_a(gate_evidence={})
    assert empty_res["v200_verdict"] == "NO_GO"
    assert empty_res["go"] is False

    # Gate G perf regression > 10% blocks v2.0.0 GO
    ev_g = _make_passing_gate_evidence()
    ev_g["G"]["wall_overhead_pct"] = 12.5
    ev_g["G"]["perf_budget_passed"] = False
    res_g = evaluate_gates_g_through_a(gate_evidence=ev_g)
    assert res_g["gates"]["G"]["passed"] is False
    assert res_g["v200_verdict"] == "NO_GO"

    # Gate A NCCN Tier-1 loss blocks v2.0.0 GO
    ev_nccn = _make_passing_gate_evidence()
    ev_nccn["A"]["nccn_tier1_net_loss"] = 1
    res_nccn = evaluate_gates_g_through_a(gate_evidence=ev_nccn)
    assert res_nccn["gates"]["A"]["passed"] is False
    assert res_nccn["v200_verdict"] == "NO_GO"

    # Gate C with ONLY benchmark-only M5 pairing cannot pass Gate C GO
    ev_m5 = _make_passing_gate_evidence()
    ev_m5["C"]["eligible_pairings"] = [
        {
            "pairing_id": "M5",
            "is_benchmark_only": True,
            "recall_delta_pp": 5.0,
            "fp_reduction_pct": 50.0,
        }
    ]
    res_m5 = evaluate_gates_g_through_a(gate_evidence=ev_m5)
    assert res_m5["gates"]["C"]["passed"] is False
    assert res_m5["gates"]["C"]["decision"] != "GO"


def test_load_gate_g_from_perf_budget_and_probes_report_stays_fail_closed(tmp_path: Path) -> None:
    from lib.hypothesis_probes import run_hypothesis_probes
    from lib.issue_generator import _load_gate_evidence_from_results_dir, evaluate_gates_g_through_a

    # 1. Raw perf_budget_result.json (unnormalized `passed` + `parsed_stdout["runs"]`)
    res_raw = tmp_path / "results_raw_perf"
    (res_raw / "gate_g").mkdir(parents=True, exist_ok=True)
    (res_raw / "gate_g" / "perf_budget_result.json").write_text(
        json.dumps(
            {
                "passed": True,
                "returncode": 0,
                "parsed_stdout": {
                    "pass": True,
                    "runs": {
                        "issue185_slice": {
                            "baseline_wall_s": 1.0,
                            "rust_wall_s": 1.02,
                            "baseline_wall_ratio": 1.02,
                            "baseline_rss_kb": 40000,
                            "rust_rss_kb": 41200,
                            "baseline_rss_ratio": 1.03,
                            "pass": True,
                        }
                    },
                },
            }
        ),
        encoding="utf-8",
    )
    ev_raw = _load_gate_evidence_from_results_dir(res_raw)
    assert ev_raw["G"]["perf_budget_passed"] is True
    assert ev_raw["G"]["wall_overhead_pct"] == pytest.approx(2.0)
    assert ev_raw["G"]["rss_overhead_pct"] == pytest.approx(3.0)
    assert "unintended_pass_regressions" not in ev_raw["G"]
    assert "frozen_tier_diffs" not in ev_raw["G"]
    assert "truth_blind_pass_invariant" not in ev_raw["G"]

    verdict_raw = evaluate_gates_g_through_a(results_dir=res_raw)
    assert verdict_raw["gates"]["G"]["passed"] is False
    assert verdict_raw["v200_verdict"] == "NO_GO"
    g_reasons = "\n".join(verdict_raw["gates"]["G"]["reasons"])
    assert "unintended_pass_regressions" in g_reasons
    assert "frozen_tier_diffs" in g_reasons
    assert "truth_blind_pass_invariant" in g_reasons
    assert "wall_overhead_pct" not in g_reasons
    assert "rss_overhead_pct" not in g_reasons

    # 2. Only hypothesis_probes_report.json present (with failing +25% regression)
    res_rep = tmp_path / "results_probes_only"
    (res_rep / "probes").mkdir(parents=True, exist_ok=True)
    (res_rep / "probes" / "hypothesis_probes_report.json").write_text(
        json.dumps(
            {
                "results": [
                    {
                        "hypothesis_id": "HP-14",
                        "probe_type": "perf_budget_issue185",
                        "passed": False,
                        "metrics": {
                            "perf_budget_pass": False,
                            "runs": {
                                "issue185_regressed": {
                                    "baseline_wall_s": 1.0,
                                    "rust_wall_s": 1.25,
                                    "baseline_rss_kb": 40000,
                                    "rust_rss_kb": 40000,
                                    "pass": False,
                                }
                            },
                        },
                    }
                ]
            }
        ),
        encoding="utf-8",
    )
    ev_rep = _load_gate_evidence_from_results_dir(res_rep)
    assert ev_rep["G"]["perf_budget_passed"] is False
    assert ev_rep["G"]["wall_overhead_pct"] == pytest.approx(25.0)
    assert ev_rep["G"]["rss_overhead_pct"] == pytest.approx(0.0)
    verdict_rep = evaluate_gates_g_through_a(results_dir=res_rep)
    assert verdict_rep["gates"]["G"]["passed"] is False
    rep_reasons = "\n".join(verdict_rep["gates"]["G"]["reasons"])
    assert "wall_overhead_pct" in rep_reasons
    assert "perf_budget.py" in rep_reasons
    assert "truth_blind_pass_invariant" in rep_reasons

    # 3. Live integration: run_hypothesis_probes mirrors perf_budget_result.json into results_dir/gate_g
    res_live = tmp_path / "results_hp14_mirror"
    run_hypothesis_probes(
        cache_dir=tmp_path / "cache_hp14_mirror",
        out_dir=res_live / "gate_g",
        hypothesis_ids=["HP-14"],
        probe_inputs={
            "HP-14": {
                "workloads": [
                    {
                        "name": "issue185_mirror_check",
                        "baseline_wall_s": 1.0,
                        "baseline_rss_kb": 40000,
                        "candidate_wall_s": 1.02,
                        "candidate_rss_kb": 40800,
                        "rust_exit": 0,
                        "result": "PASS",
                    }
                ]
            }
        },
        repo_root=REPO_ROOT,
        tolerance_pct=10.0,
    )
    assert (res_live / "gate_g" / "perf_budget_result.json").is_file()
    assert (res_live / "gate_g" / "hypothesis_probes_report.json").is_file()
    ev_live = _load_gate_evidence_from_results_dir(res_live)
    assert ev_live["G"]["perf_budget_passed"] is True
    assert ev_live["G"]["wall_overhead_pct"] == pytest.approx(2.0)
    assert ev_live["G"]["rss_overhead_pct"] == pytest.approx(2.0)
    verdict_live = evaluate_gates_g_through_a(results_dir=res_live)
    assert verdict_live["gates"]["G"]["passed"] is False  # fail-closed on unpopulated truth-blind/frozen-tier


# ---------------------------------------------------------------------------
# 2. Spec Staging, Zero-gh Guard, No Ticket Cap, Ledger, Routing, Issue #185
# ---------------------------------------------------------------------------


def test_stage_v200_spec_dry_run_no_cap_100pct_ledger_and_routing(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    from lib.issue_generator import (
        ISSUE185_REQUIRED_SECTIONS,
        stage_v200_spec_and_issues,
        validate_issue185_spec,
    )

    poison_dir, gh_marker = _make_poison_bin(tmp_path, "gh")
    monkeypatch.setenv("PATH", f"{poison_dir}:{os.environ.get('PATH', '')}")

    results_dir = tmp_path / "results"
    out_dir = tmp_path / "curated_spec"
    spec_out = tmp_path / "v200_curated_spec.md"
    tsv_out = out_dir / "v200_curated_tickets.tsv"
    ledger_out = tmp_path / "v200_feature_evaluation_ledger.tsv"

    # Create 28 net-new verified bugs/features (proving 0 arbitrary cap) + existing #184/#185/#214 updates
    findings: list[dict[str, Any]] = [
        {
            "finding_id": "EX-184",
            "existing_issue": 184,
            "title": "Promote --compat=off to v2.0.0 default with --parity preserved",
            "kind": "existing_issue_update",
            "gate": "A",
            "verified_real_data": True,
            "summary": "Verified on 72-cohort clinical matrix.",
        },
        {
            "finding_id": "EX-185",
            "existing_issue": 185,
            "title": "Convert silent pre-VCF drops to visible soft-FILTER rows (VarDictJava#62)",
            "kind": "existing_issue_update",
            "gate": "G",
            "verified_real_data": True,
            "summary": "Stage-1 truth-blind PASS-invariant soft-FILTER contract.",
        },
        {
            "finding_id": "EX-214",
            "existing_issue": 214,
            "title": "Regroup 57 CompatProfile switches into always-on fixes and policy flags",
            "kind": "existing_issue_update",
            "gate": "A",
            "verified_real_data": True,
            "summary": "Pin-equivalent policy groups with --pileup-sort independent of 3'-shift.",
        },
    ]
    for i in range(1, 29):
        findings.append(
            {
                "finding_id": f"BUG-{i:03d}",
                "title": f"Verified real-data issue #{i:03d} in cohort C{((i - 1) % 18) + 1:02d}",
                "kind": "verified_bug" if i <= 20 else "gate_passing_feature",
                "gate": "B",
                "verified_real_data": True,
                "summary": f"Observed in real alignment slice {i:03d}.",
            }
        )

    evaluated_ideas = [
        {
            "idea_id": f"IDEA-{idx:02d}",
            "title": f"Candidate idea {idx:02d}",
            "category": "preset" if idx % 2 == 0 else "heuristic",
            "gate": ["G", "F", "D", "E", "C", "B", "A"][idx % 7],
            "disposition": ["PROMOTE_V200", "DEFER_V21_PLUS", "CALIBRATION_RUNBOOK", "FALSIFIED"][
                idx % 4
            ],
            "target_issue": "#185" if idx == 0 else f"IDEA-{idx:02d}",
            "loso_recall_delta": 0.01 * (idx % 3),
            "loso_specificity_delta": 0.005,
            "loso_f1_delta": 0.008,
            "blank_fp_delta": 0,
            "evidence_artifact": f"results/idea_{idx:02d}.json",
            "rationale": f"Empirical evaluation outcome for IDEA-{idx:02d}.",
        }
        for idx in range(22)
    ]

    result = stage_v200_spec_and_issues(
        results_dir=results_dir,
        out_dir=out_dir,
        spec_out=spec_out,
        tsv_out=tsv_out,
        ledger_out=ledger_out,
        gate_evidence=_make_passing_gate_evidence(),
        evaluated_ideas=evaluated_ideas,
        findings=findings,
        publish=False,
        confirm_owner_approved=False,
    )

    assert not gh_marker.exists(), "Dry-run default MUST invoke zero gh calls"
    assert result["gh_calls"] == 0
    assert result["verdict"]["v200_verdict"] == "GO"

    # Existing issues #184, #185, #214 routed to existing_issue_{184,185,214}_*_spec.md
    for num in (184, 185, 214):
        matches = sorted(out_dir.glob(f"existing_issue_{num}_*_spec.md"))
        assert len(matches) == 1, f"Expected existing_issue_{num}_*_spec.md in {out_dir}"
        assert matches[0].read_text(encoding="utf-8").strip()

    # Issue #185 spec exists and passes 7-section validator
    spec185 = out_dir / "issue185_vardictjava62_spec.md"
    assert spec185.is_file()
    assert len(ISSUE185_REQUIRED_SECTIONS) == 7
    assert validate_issue185_spec(spec185.read_text(encoding="utf-8")) == []

    # Zero arbitrary ticket cap: all 28 net-new findings drafted individually
    new_drafts = sorted((out_dir / "drafts").glob("new_issue_*.md"))
    assert len(new_drafts) == 28
    assert result["net_new_ticket_count"] == 28

    # Curated TSV contains all 3 existing updates + 28 net-new tickets = 31 rows
    with open(tsv_out, "r", encoding="utf-8", newline="") as fh:
        tsv_rows = list(csv.DictReader(fh, delimiter="\t"))
    assert len(tsv_rows) == 31

    # 100% evaluated ideas appear in v200_feature_evaluation_ledger.tsv
    assert ledger_out.is_file()
    with open(ledger_out, "r", encoding="utf-8", newline="") as fh:
        ledger_rows = list(csv.DictReader(fh, delimiter="\t"))
    assert len(ledger_rows) == len(evaluated_ideas)
    assert {r["idea_id"] for r in ledger_rows} == {i["idea_id"] for i in evaluated_ideas}
    assert {r["disposition"] for r in ledger_rows} >= {
        "PROMOTE_V200",
        "DEFER_V21_PLUS",
        "CALIBRATION_RUNBOOK",
        "FALSIFIED",
    }

    # Main curated spec & Go/No-Go verdict written
    assert spec_out.is_file()
    assert (out_dir / "v200_go_nogo_verdict.json").is_file()
    assert (out_dir / "staged_spec_manifest.json").is_file()


def test_stage_v200_spec_rejects_unapproved_publish_and_incomplete_issue185_spec(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    from lib.issue_generator import stage_v200_spec_and_issues, validate_issue185_spec

    poison_dir, gh_marker = _make_poison_bin(tmp_path, "gh")
    monkeypatch.setenv("PATH", f"{poison_dir}:{os.environ.get('PATH', '')}")

    # publish=True without confirm_owner_approved=True MUST fail closed with 0 gh calls
    with pytest.raises(PermissionError):
        stage_v200_spec_and_issues(
            results_dir=tmp_path / "res",
            out_dir=tmp_path / "out",
            gate_evidence=_make_passing_gate_evidence(),
            publish=True,
            confirm_owner_approved=False,
        )
    assert not gh_marker.exists()

    # Incomplete issue185_vardictjava62_spec.md missing sections MUST fail validation
    bad_spec = "# Issue #185 Spec\n\n## 1. Problem Statement\nOnly one section.\n"
    missing = validate_issue185_spec(bad_spec)
    assert len(missing) == 6

    with pytest.raises(ValueError, match="issue185_vardictjava62_spec"):
        stage_v200_spec_and_issues(
            results_dir=tmp_path / "res",
            out_dir=tmp_path / "out_bad185",
            gate_evidence=_make_passing_gate_evidence(),
            issue185_spec_text=bad_spec,
        )

    # CLI rejects --publish without --confirm-owner-approved with exit 2 and 0 gh calls
    env = dict(os.environ)
    env["PYTHONPATH"] = str(STUDY_DIR)
    env["PATH"] = f"{poison_dir}:{env.get('PATH', '')}"
    proc = subprocess.run(
        [
            sys.executable,
            "-m",
            "lib.issue_generator",
            "--results-dir",
            str(tmp_path / "res"),
            "--out-dir",
            str(tmp_path / "out_cli"),
            "--spec-out",
            str(tmp_path / "spec.md"),
            "--tsv-out",
            str(tmp_path / "tickets.tsv"),
            "--ledger-out",
            str(tmp_path / "ledger.tsv"),
            "--publish",
            "--lock-held",
        ],
        cwd=str(STUDY_DIR),
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 2
    assert not gh_marker.exists()

    # CLI --dry-run-only succeeds with 0 gh calls
    dry_proc = subprocess.run(
        [
            sys.executable,
            "-m",
            "lib.issue_generator",
            "--results-dir",
            str(tmp_path / "res"),
            "--out-dir",
            str(tmp_path / "out_cli_dry"),
            "--spec-out",
            str(tmp_path / "spec_dry.md"),
            "--tsv-out",
            str(tmp_path / "tickets_dry.tsv"),
            "--ledger-out",
            str(tmp_path / "ledger_dry.tsv"),
            "--dry-run-only",
            "--lock-held",
        ],
        cwd=str(STUDY_DIR),
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )
    assert dry_proc.returncode == 0, f"stderr={dry_proc.stderr}\nstdout={dry_proc.stdout}"
    assert not gh_marker.exists()
    assert (tmp_path / "ledger_dry.tsv").is_file()


# ---------------------------------------------------------------------------
# 3. Claim Defensibility & Manuscript Lint (`lint_claim_defensibility_and_manuscript`)
# ---------------------------------------------------------------------------


def test_lint_claim_defensibility_on_fixtures_and_current_manuscript(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    from lib.issue_generator import (
        enforce_manuscript_lint_gate,
        lint_claim_defensibility_and_manuscript,
    )

    # Synthetic fixtures covering all 3 violation classes
    bad_fixtures = {
        "draft_qual.md": (
            "Optimal filtering at QUAL >= 128.000 raises F1, while SEQC2 uses QUAL >= 126.0 "
            "and HG008 uses QUAL >= 176.000.\n"
        ),
        "draft_cp.md": (
            "VarDictRust matches 13/13 operational modes (95% Clopper-Pearson CI 75.29%-100.00%) "
            "and 87/87 comparative sub-arms (95% CI 95.85%-100.00%).\n"
        ),
        "draft_barred.md": (
            "VarDictRust is an FDA-cleared clinical diagnostic test.\n"
            "The 2-5 BAM calibration script establishes CLSI EP17-A2 LoB/LoD95.\n"
            "In tumor-only samples, VarDictRust alone separates somatic from germline mutations.\n"
            "Probit LoD95 was fitted on the 8-locus HD780 panel.\n"
            "Pairing M5 qualifies for Gate C GO.\n"
        ),
    }
    viol = lint_claim_defensibility_and_manuscript(bad_fixtures)
    joined = "\n".join(viol)
    assert "INSAMPLE_QUAL_CHERRYPICK" in joined
    assert "DETERMINISTIC_CLI_CLOPPER_PEARSON" in joined
    assert "BARRED_CLAIM" in joined
    assert sum("INSAMPLE_QUAL_CHERRYPICK" in v for v in viol) >= 3
    assert sum("DETERMINISTIC_CLI_CLOPPER_PEARSON" in v for v in viol) >= 2
    assert sum("BARRED_CLAIM" in v for v in viol) >= 4

    # Clean, properly qualified text MUST yield 0 violations
    clean_fixtures = {
        "clean.md": (
            "VarDictRust is Research Use Only (RUO) software and is not a clinical diagnostic test.\n"
            "This calibrator is NOT CLSI EP17-A2 LoB/LoD95.\n"
            "VarDictRust alone cannot separate somatic mutations from germline variants in tumor-only samples.\n"
            "Out-of-donor LOSO calibrated thresholds improved held-out F1.\n"
            "On NIST Mosaic SNV v1.10, recall was 84/85 (98.82%, 95% CI 93.62%-99.97%) across biological truth variants.\n"
            "M5 benchmark-only pairings are barred from Gate C GO.\n"
        )
    }
    assert lint_claim_defensibility_and_manuscript(clean_fixtures) == []

    # Current paper/manuscript.md (read-only) MUST trigger detection of both QUAL>=126/128/176 and deterministic-CLI CP CIs
    assert MANUSCRIPT_MD.is_file()
    manuscript_text = MANUSCRIPT_MD.read_text(encoding="utf-8")
    ms_viol = lint_claim_defensibility_and_manuscript({"paper/manuscript.md": manuscript_text})
    if os.environ.get("STUDY_POST_PHASE_B") == "1":
        assert ms_viol == [], f"STUDY_POST_PHASE_B=1 requires 0 manuscript lint violations:\n{ms_viol}"
    else:
        ms_joined = "\n".join(ms_viol)
        assert "INSAMPLE_QUAL_CHERRYPICK" in ms_joined
        assert "DETERMINISTIC_CLI_CLOPPER_PEARSON" in ms_joined

    # Gate behavior behind STUDY_POST_PHASE_B=1
    monkeypatch.setenv("STUDY_POST_PHASE_B", "1")
    gate_fail = enforce_manuscript_lint_gate(bad_fixtures)
    assert gate_fail["enforced"] is True
    assert gate_fail["passed"] is False
    assert len(gate_fail["violations"]) > 0

    gate_pass = enforce_manuscript_lint_gate(clean_fixtures)
    assert gate_pass["enforced"] is True
    assert gate_pass["passed"] is True
    assert gate_pass["violations"] == []

    monkeypatch.delenv("STUDY_POST_PHASE_B", raising=False)
    gate_advisory = enforce_manuscript_lint_gate(bad_fixtures)
    assert gate_advisory["enforced"] is False
    assert gate_advisory["passed"] is True
    assert len(gate_advisory["violations"]) > 0


# ---------------------------------------------------------------------------
# 4. Pure-Stdlib Assay Calibrator (`scripts/calibrate_assay.py`)
# ---------------------------------------------------------------------------


def test_calibrate_assay_is_100_percent_pure_stdlib() -> None:
    assert CALIBRATE_SCRIPT.is_file(), f"Missing {CALIBRATE_SCRIPT}"
    tree = ast.parse(CALIBRATE_SCRIPT.read_text(encoding="utf-8"), filename=str(CALIBRATE_SCRIPT))
    stdlib = sys.stdlib_module_names
    violations: list[str] = []
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for alias in node.names:
                top = alias.name.split(".")[0]
                if top not in stdlib:
                    violations.append(f"line {node.lineno}: import {alias.name}")
        elif isinstance(node, ast.ImportFrom):
            if node.level > 0:
                violations.append(f"line {node.lineno}: relative import level={node.level}")
            elif node.module:
                top = node.module.split(".")[0]
                if top not in stdlib:
                    violations.append(f"line {node.lineno}: from {node.module} import ...")
    assert violations == [], f"Non-stdlib imports in calibrate_assay.py: {violations}"


@pytest.mark.parametrize("n", [8, 20, 100_000])
def test_calibrate_assay_clopper_pearson_matches_scipy_at_1e9(n: int) -> None:
    mod = _load_calibrate_module()
    alpha = 0.05
    ks = sorted({0, 1, n // 2, n - 1, n})
    for k in ks:
        lo, hi = mod.clopper_pearson_ci(k, n, alpha=alpha)
        exp_lo = 0.0 if k == 0 else float(scipy_beta.ppf(alpha / 2.0, k, n - k + 1))
        exp_hi = 1.0 if k == n else float(scipy_beta.ppf(1.0 - alpha / 2.0, k + 1, n - k))
        assert abs(lo - exp_lo) <= 1e-9, f"n={n}, k={k}: lo={lo} vs scipy={exp_lo}"
        assert abs(hi - exp_hi) <= 1e-9, f"n={n}, k={k}: hi={hi} vs scipy={exp_hi}"
        assert 0.0 <= lo <= hi <= 1.0


def test_calibrate_assay_real_data_smoke_colo829(tmp_path: Path) -> None:
    assert COLO829_CONTROL_BAM.is_file(), f"Missing real BAM: {COLO829_CONTROL_BAM}"
    assert COLO829_BLANK_BAM.is_file(), f"Missing real BAM: {COLO829_BLANK_BAM}"
    assert S3_BED.is_file(), f"Missing BED: {S3_BED}"
    assert HG19_FA.is_file(), f"Missing FASTA: {HG19_FA}"
    assert VARDICTRUST_RELEASE_BIN.is_file(), f"Missing vardictrust binary: {VARDICTRUST_RELEASE_BIN}"

    out_dir = tmp_path / "cal_smoke"
    # Run with system python3 (outside venv) to prove zero PyPI runtime dependency
    sys_python = shutil.which("python3") or sys.executable
    proc = subprocess.run(
        [
            sys_python,
            str(CALIBRATE_SCRIPT),
            "--controls",
            str(COLO829_CONTROL_BAM),
            "--blanks",
            str(COLO829_BLANK_BAM),
            "--bed",
            str(S3_BED),
            "--ref",
            str(HG19_FA),
            "--vardictrust-bin",
            str(VARDICTRUST_RELEASE_BIN),
            "--out-dir",
            str(out_dir),
        ],
        cwd=str(REPO_ROOT),
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 0, f"stderr={proc.stderr}\nstdout={proc.stdout}"
    assert "NOT CLSI EP17-A2 LoB/LoD95" in proc.stdout

    report_json = out_dir / "calibration_report.json"
    report_md = out_dir / "calibration_report.md"
    summary_tsv = out_dir / "calibration_summary.tsv"
    assert report_json.is_file()
    assert report_md.is_file()
    assert summary_tsv.is_file()

    md_text = report_md.read_text(encoding="utf-8")
    assert "NOT CLSI EP17-A2 LoB/LoD95" in md_text

    data = json.loads(report_json.read_text(encoding="utf-8"))
    assert "NOT CLSI EP17-A2 LoB/LoD95" in data["banner"]
    assert data["recommended_preset"]
    assert len(data["preset_results"]) >= 2
    # Real Colo829 BAMs on s3.bed produce genuine called records
    assert any(p["control_total_pass_calls"] > 0 for p in data["preset_results"])
    for p in data["preset_results"]:
        lo, hi = p["control_detection_ci95"]
        assert 0.0 <= lo <= hi <= 1.0


# ---------------------------------------------------------------------------
# 5. Slide Deck Builder (`lib/build_slide_deck.py`)
# ---------------------------------------------------------------------------


def test_build_study_slide_deck_50_to_60_16x9_bullet_limits_and_conversions(
    tmp_path: Path,
) -> None:
    from lib.build_slide_deck import build_study_slide_deck

    results_dir = tmp_path / "results"
    results_dir.mkdir(parents=True, exist_ok=True)
    # Seed a sample verdict JSON so the deck reflects results_dir content
    (results_dir / "v200_go_nogo_verdict.json").write_text(
        json.dumps(
            {
                "execution_order": ["G", "F", "D", "E", "C", "B", "A"],
                "v200_verdict": "NO_GO",
                "go": False,
                "gates": {g: {"status": "PENDING", "passed": False} for g in ["G", "F", "D", "E", "C", "B", "A"]},
            },
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )

    out_dir = tmp_path / "slides_out"
    cache_tmp = tmp_path / "cache" / "tmp"
    cache_tmp.mkdir(parents=True, exist_ok=True)
    before_profiles = set(cache_tmp.glob("lo_profile_*"))

    outputs = build_study_slide_deck(results_dir, out_dir, cache_dir=tmp_path / "cache")
    assert "pptx" in outputs
    pptx_path = outputs["pptx"]
    assert pptx_path.is_file()
    assert pptx_path.stat().st_size > 10_000

    prs = Presentation(str(pptx_path))
    n_slides = len(prs.slides)
    assert 50 <= n_slides <= 60, f"Expected 50-60 slides, got {n_slides}"

    aspect = prs.slide_width / prs.slide_height
    assert abs(aspect - (16.0 / 9.0)) < 1e-3, f"Expected 16:9 aspect ratio, got {aspect:.5f}"

    # Verify <= 5 bullets and <= 12 words/bullet on every bulleted text slide
    bulleted_slides_checked = 0
    for idx, slide in enumerate(prs.slides, start=1):
        for shape in slide.shapes:
            if not shape.has_text_frame:
                continue
            # Identify body bullet placeholders / text boxes marked with bullet paragraphs
            bullet_paras = [
                p.text.strip()
                for p in shape.text_frame.paragraphs
                if p.text.strip() and (p.text.strip().startswith("• ") or p.text.strip().startswith("- "))
            ]
            if not bullet_paras:
                continue
            bulleted_slides_checked += 1
            assert len(bullet_paras) <= 5, (
                f"Slide {idx} has {len(bullet_paras)} bullets (> 5): {bullet_paras}"
            )
            for b in bullet_paras:
                clean = b[2:].strip()
                wc = len(clean.split())
                assert wc <= 12, f"Slide {idx} bullet exceeds 12 words ({wc}): {clean!r}"
    assert bulleted_slides_checked >= 40, f"Expected >= 40 bulleted text slides, checked {bulleted_slides_checked}"

    # If LibreOffice is installed, verify .odp and .pdf outputs & clean profile cleanup
    if shutil.which("soffice") or shutil.which("libreoffice"):
        assert "odp" in outputs and outputs["odp"].is_file() and outputs["odp"].stat().st_size > 1000
        assert "pdf" in outputs and outputs["pdf"].is_file() and outputs["pdf"].read_bytes().startswith(b"%PDF-")
        after_profiles = set(cache_tmp.glob("lo_profile_*"))
        assert after_profiles == before_profiles, "Temporary LibreOffice profile leaked"


# ---------------------------------------------------------------------------
# 6. `reproduce_study.sh` Wiring for `stage-curated-spec` & `slides`
# ---------------------------------------------------------------------------


def test_reproduce_study_sh_wires_issue_generator_and_slide_deck(tmp_path: Path) -> None:
    cache_dir = tmp_path / "cache_wire"
    results_dir = tmp_path / "results_wire"
    poison_dir, gh_marker = _make_poison_bin(tmp_path, "gh")

    env = dict(os.environ)
    env["PATH"] = f"{poison_dir}:{env.get('PATH', '')}"

    # Dry-run stage-curated-spec prints lib.issue_generator and invokes 0 gh calls
    r_spec_dry = subprocess.run(
        [
            "bash",
            str(REPRODUCE_SH),
            "--stage",
            "stage-curated-spec",
            "--dry-run",
            "--cache-dir",
            str(cache_dir),
            "--results-dir",
            str(results_dir),
        ],
        cwd=str(REPO_ROOT),
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )
    assert r_spec_dry.returncode == 0, f"stderr={r_spec_dry.stderr}\nstdout={r_spec_dry.stdout}"
    assert "lib.issue_generator" in r_spec_dry.stdout
    assert not gh_marker.exists()

    # Live stage-curated-spec without --confirm-owner-approved -> exit 2, 0 gh calls
    r_spec_unapproved = subprocess.run(
        [
            "bash",
            str(REPRODUCE_SH),
            "--stage",
            "stage-curated-spec",
            "--cache-dir",
            str(cache_dir),
            "--results-dir",
            str(results_dir),
        ],
        cwd=str(REPO_ROOT),
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )
    assert r_spec_unapproved.returncode == 2
    assert not gh_marker.exists()

    # Live stage-curated-spec WITH --confirm-owner-approved stages real files with 0 gh calls
    r_spec_live = subprocess.run(
        [
            "bash",
            str(REPRODUCE_SH),
            "--stage",
            "stage-curated-spec",
            "--confirm-owner-approved",
            "--cache-dir",
            str(cache_dir),
            "--results-dir",
            str(results_dir),
        ],
        cwd=str(REPO_ROOT),
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )
    assert r_spec_live.returncode == 0, f"stderr={r_spec_live.stderr}\nstdout={r_spec_live.stdout}"
    assert not gh_marker.exists()
    assert (results_dir / "curated_spec" / "staged_spec_manifest.json").is_file()
    assert (results_dir / "curated_spec" / "issue185_vardictjava62_spec.md").is_file()
    assert (results_dir / "v200_feature_evaluation_ledger.tsv").is_file()

    # Dry-run slides prints lib.build_slide_deck and --lock-held
    r_slides_dry = subprocess.run(
        [
            "bash",
            str(REPRODUCE_SH),
            "--stage",
            "slides",
            "--dry-run",
            "--cache-dir",
            str(cache_dir),
            "--results-dir",
            str(results_dir),
        ],
        cwd=str(REPO_ROOT),
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )
    assert r_slides_dry.returncode == 0, f"stderr={r_slides_dry.stderr}\nstdout={r_slides_dry.stdout}"
    assert "lib.build_slide_deck" in r_slides_dry.stdout
    assert "--lock-held" in r_slides_dry.stdout


# ---------------------------------------------------------------------------
# 7. Runbook & Study README Static Presence & Hygiene Checks
# ---------------------------------------------------------------------------


def test_runbook_and_readme_present_and_hygienic() -> None:
    assert RUNBOOK_MD.is_file(), f"Missing {RUNBOOK_MD}"
    assert STUDY_README_MD.is_file(), f"Missing {STUDY_README_MD}"

    runbook_text = RUNBOOK_MD.read_text(encoding="utf-8")
    readme_text = STUDY_README_MD.read_text(encoding="utf-8")

    assert "NOT CLSI EP17-A2 LoB/LoD95" in runbook_text
    assert "calibrate_assay.py" in runbook_text
    assert "NOT CLSI EP17-A2 LoB/LoD95" in readme_text
    assert "ASSAY_CALIBRATION_RUNBOOK.md" in readme_text
    assert "reproduce_study.sh" in readme_text

    for label, txt in (("ASSAY_CALIBRATION_RUNBOOK.md", runbook_text), ("README.md", readme_text)):
        assert "file://" not in txt, f"Forbidden file:// link in {label}"
        # Future results/* paths must be backticked, never markdown hyperlinks
        assert not re.search(r"\]\(results/", txt), f"Unbacked markdown link to future results/ in {label}"


def test_stage_v200_spec_publish_requires_both_flags_and_routes_gh_cleanly(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    from lib.issue_generator import stage_v200_spec_and_issues

    # Mock `gh` shim that records invocations and succeeds
    gh_dir = tmp_path / "mock_gh"
    gh_dir.mkdir(parents=True, exist_ok=True)
    log_file = tmp_path / "gh_calls.log"
    gh_shim = gh_dir / "gh"
    gh_shim.write_text(
        f"#!/usr/bin/env bash\necho \"$@\" >> '{log_file}'\necho 'https://github.com/palakpsheth/VarDictRust/issues/999'\n",
        encoding="utf-8",
    )
    gh_shim.chmod(0o755)
    monkeypatch.setenv("PATH", f"{gh_dir}:{os.environ.get('PATH', '')}")

    findings = [
        {"finding_id": "EX-184", "existing_issue": 184, "title": "Update #184", "gate": "A"},
        {"finding_id": "EX-185", "existing_issue": 185, "title": "Update #185", "gate": "G"},
        {"finding_id": "EX-214", "existing_issue": 214, "title": "Update #214", "gate": "A"},
        {"finding_id": "SHIP-220", "existing_issue": 220, "title": "Already shipped #220", "gate": "B"},
        {"finding_id": "NEW-001", "title": "Net-new real-data bug 1", "gate": "B"},
    ]

    res = stage_v200_spec_and_issues(
        results_dir=tmp_path / "res_pub",
        out_dir=tmp_path / "out_pub",
        gate_evidence=_make_passing_gate_evidence(),
        findings=findings,
        publish=True,
        confirm_owner_approved=True,
    )
    assert res["gh_calls"] == 4
    recorded = log_file.read_text(encoding="utf-8").splitlines()
    assert len(recorded) == 4
    assert any(line.startswith("issue comment 184 ") for line in recorded)
    assert any(line.startswith("issue comment 185 ") for line in recorded)
    assert any(line.startswith("issue comment 214 ") for line in recorded)
    assert sum(line.startswith("issue create ") for line in recorded) == 1
    assert not any("220" in line for line in recorded)


def test_calibrate_assay_rejects_amplicon_preset_on_non_bed8(tmp_path: Path) -> None:
    mod = _load_calibrate_module()
    with pytest.raises(ValueError, match="BED8"):
        mod.run_assay_calibration(
            controls=[COLO829_CONTROL_BAM],
            blanks=[COLO829_BLANK_BAM],
            bed=S3_BED,
            ref=HG19_FA,
            vardictrust_bin=VARDICTRUST_RELEASE_BIN,
            out_dir=tmp_path / "cal_bad_bed8",
            presets=["amplicon"],
        )


def test_build_slide_deck_cli_respects_lock_held(tmp_path: Path) -> None:
    import fcntl

    cache_dir = tmp_path / "slide_lock_cache"
    results_dir = tmp_path / "slide_lock_results"
    out_dir = tmp_path / "slide_lock_out"
    cache_dir.mkdir(parents=True, exist_ok=True)
    results_dir.mkdir(parents=True, exist_ok=True)

    env = dict(os.environ)
    env["PYTHONPATH"] = str(STUDY_DIR)
    lock_file = cache_dir / "study_compute.lock"

    with open(lock_file, "a+", encoding="utf-8") as lfh:
        fcntl.flock(lfh.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
        try:
            # Without --lock-held: blocked by flock contention
            blocked = subprocess.run(
                [
                    sys.executable,
                    "-m",
                    "lib.build_slide_deck",
                    "--results-dir",
                    str(results_dir),
                    "--out-dir",
                    str(out_dir),
                    "--cache-dir",
                    str(cache_dir),
                ],
                cwd=str(STUDY_DIR),
                env=env,
                capture_output=True,
                text=True,
                check=False,
            )
            assert blocked.returncode != 0

            # With --lock-held: succeeds cleanly without self-deadlock
            ok = subprocess.run(
                [
                    sys.executable,
                    "-m",
                    "lib.build_slide_deck",
                    "--results-dir",
                    str(results_dir),
                    "--out-dir",
                    str(out_dir),
                    "--cache-dir",
                    str(cache_dir),
                    "--lock-held",
                ],
                cwd=str(STUDY_DIR),
                env=env,
                capture_output=True,
                text=True,
                check=False,
            )
            assert ok.returncode == 0, f"stderr={ok.stderr}\nstdout={ok.stdout}"
            assert (out_dir / "vardictrust_v200_clinical_study.pptx").is_file()
        finally:
            fcntl.flock(lfh.fileno(), fcntl.LOCK_UN)

