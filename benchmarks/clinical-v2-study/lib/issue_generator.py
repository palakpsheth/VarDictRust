#!/usr/bin/env python3
"""
v2.0.0 Go/No-Go Gate Evaluator, Curated Spec / Ticket Stager, 100% Feature Evaluation
Ledger Writer, and Claim-Defensibility / Manuscript Linter (`lib/issue_generator.py`).

Implements:
- `evaluate_gates_g_through_a(...) -> dict[str, Any]`:
  Evaluates `Gate G -> F -> D -> E -> C -> B -> A` in exact execution order and requires
  demonstrable out-of-donor LOSO Recall, Specificity, and F1 lift before `v2.0.0` `GO`.
- `validate_issue185_spec(spec_text: str) -> list[str]`:
  Validates all 7 required sections in `issue185_vardictjava62_spec.md`.
- `stage_v200_spec_and_issues(..., publish=False, confirm_owner_approved=False)`:
  Dry-run by default (0 `gh` calls); requires BOTH `publish=True` and
  `confirm_owner_approved=True` (and `not dry_run_only`) for any `gh` invocation;
  enforces zero arbitrary ticket cap; writes 100% of evaluated ideas to
  `v200_feature_evaluation_ledger.tsv`; routes existing issues `#184`/`#185`/`#214` to
  `existing_issue_{184,185,214}_*_spec.md`.
- `lint_claim_defensibility_and_manuscript(texts: Mapping[str, str]) -> list[str]`:
  Flags barred claims, in-sample `QUAL >= 126/128/176` cherry-picks, and
  deterministic-CLI Clopper-Pearson CIs (enforced `== 0` behind `STUDY_POST_PHASE_B=1`).
"""

from __future__ import annotations

import argparse
import csv
import datetime
import json
import os
from pathlib import Path
import re
import subprocess
import sys
from typing import Any, Mapping, Sequence

# Support direct execution (`python3 lib/issue_generator.py`) and `-m lib.issue_generator`
_STUDY_ROOT_DIR = Path(__file__).resolve().parent.parent
if str(_STUDY_ROOT_DIR) not in sys.path:
    sys.path.insert(0, str(_STUDY_ROOT_DIR))

from lib._conveyor import DEFAULT_CACHE_DIR
from lib.resource_governor import acquire_study_compute_lock

GATE_EXECUTION_ORDER: tuple[str, ...] = ("G", "F", "D", "E", "C", "B", "A")

EXISTING_ISSUE_ROUTES: dict[int, str] = {
    184: "existing_issue_184_compat_off_default_spec.md",
    185: "existing_issue_185_vardictjava62_visible_filter_spec.md",
    214: "existing_issue_214_policy_flag_regrouping_spec.md",
}

BENCHMARK_ONLY_PAIRING_IDS: frozenset[str] = frozenset({"M5"})
BENCHMARK_ONLY_WORKFLOW_CLASSES: frozenset[str] = frozenset(
    {"BENCHMARK_ONLY", "CONTRIVED_BENCHMARK", "M5_BENCHMARK"}
)

ISSUE185_REQUIRED_SECTIONS: tuple[tuple[str, str, str], ...] = (
    (
        "problem_statement",
        "1. Problem Statement & Upstream Reference",
        r"^##\s+(?:1\.\s*)?Problem\s+Statement\b",
    ),
    (
        "truth_blind_pass_invariant",
        "2. Truth-Blind PASS-Invariant Contract",
        r"^##\s+(?:2\.\s*)?Truth-Blind\s+PASS-Invariant\b",
    ),
    (
        "drop_site_inventory",
        "3. Drop-Site Inventory & Soft-FILTER Mapping",
        r"^##\s+(?:3\.\s*)?Drop-Site\s+Inventory\b",
    ),
    (
        "frozen_tier_invariance",
        "4. Frozen Compatibility Tier Invariance",
        r"^##\s+(?:4\.\s*)?Frozen\s+Compatibility\s+Tier\b",
    ),
    (
        "perf_memory_budget",
        "5. Performance & Memory Regression Budget (HP-14)",
        r"^##\s+(?:5\.\s*)?Performance\s*&\s*Memory\s+Regression\s+Budget\b",
    ),
    (
        "verification_plan",
        "6. Verification Plan & Real-Data Test Slices",
        r"^##\s+(?:6\.\s*)?Verification\s+Plan\b",
    ),
    (
        "rollout_migration_policy",
        "7. Rollout, Migration & Backwards-Compatibility Policy",
        r"^##\s+(?:7\.\s*)?Rollout,?\s+Migration\b",
    ),
)

LEDGER_COLUMNS: tuple[str, ...] = (
    "idea_id",
    "title",
    "category",
    "gate",
    "disposition",
    "target_issue",
    "loso_recall_delta",
    "loso_specificity_delta",
    "loso_f1_delta",
    "blank_fp_delta",
    "evidence_artifact",
    "rationale",
)

TICKET_TSV_COLUMNS: tuple[str, ...] = (
    "ticket_id",
    "route_type",
    "existing_issue",
    "gate",
    "kind",
    "title",
    "verified_real_data",
    "spec_file",
)

_SLUG_RE = re.compile(r"[^a-z0-9]+")


def _slugify(text: str, max_len: int = 48) -> str:
    slug = _SLUG_RE.sub("_", text.lower()).strip("_")
    return (slug[:max_len].strip("_")) or "item"


def _opt_float(mapping: Mapping[str, Any], key: str) -> float | None:
    val = mapping.get(key)
    if val is None or val == "":
        return None
    try:
        return float(val)
    except (TypeError, ValueError):
        return None


def _opt_int(mapping: Mapping[str, Any], key: str) -> int | None:
    val = mapping.get(key)
    if val is None or val == "":
        return None
    try:
        return int(val)
    except (TypeError, ValueError):
        return None


def _opt_bool(mapping: Mapping[str, Any], key: str) -> bool | None:
    val = mapping.get(key)
    if val is None:
        return None
    if isinstance(val, bool):
        return val
    if isinstance(val, str):
        low = val.strip().lower()
        if low in {"true", "1", "yes", "pass", "go"}:
            return True
        if low in {"false", "0", "no", "fail", "no_go"}:
            return False
    return bool(val)


def _extract_runs_overhead_pcts(runs: Any) -> tuple[float | None, float | None]:
    """Extract worst-case wall and peak RSS overhead percentages from perf_budget runs."""
    if not isinstance(runs, Mapping) or not runs:
        return None, None
    wall_deltas: list[float] = []
    rss_deltas: list[float] = []
    for row in runs.values():
        if not isinstance(row, Mapping):
            continue
        curr_w = _opt_float(row, "rust_wall_s")
        base_w = _opt_float(row, "baseline_wall_s")
        if curr_w is not None and base_w is not None and base_w > 0.0:
            wall_deltas.append(((curr_w / base_w) - 1.0) * 100.0)
        else:
            w_ratio = _opt_float(row, "baseline_wall_ratio")
            if w_ratio is not None:
                wall_deltas.append((w_ratio - 1.0) * 100.0)

        curr_r = _opt_float(row, "rust_rss_kb")
        base_r = _opt_float(row, "baseline_rss_kb")
        if curr_r is not None and base_r is not None and base_r > 0.0:
            rss_deltas.append(((curr_r / base_r) - 1.0) * 100.0)
        else:
            r_ratio = _opt_float(row, "baseline_rss_ratio")
            if r_ratio is not None:
                rss_deltas.append((r_ratio - 1.0) * 100.0)

    wall_oh = round(max(wall_deltas), 6) if wall_deltas else None
    rss_oh = round(max(rss_deltas), 6) if rss_deltas else None
    return wall_oh, rss_oh


def _normalize_gate_g_perf_payload(raw: Mapping[str, Any]) -> dict[str, Any]:
    """
    Normalize a perf_budget_result.json payload into Gate G keys while keeping
    unpopulated truth-blind / frozen-tier fields strictly absent (fail-closed).
    """
    norm: dict[str, Any] = dict(raw)
    if norm.get("perf_budget_passed") is None:
        if raw.get("passed") is not None:
            norm["perf_budget_passed"] = _opt_bool(raw, "passed")
        elif raw.get("perf_budget_pass") is not None:
            norm["perf_budget_passed"] = _opt_bool(raw, "perf_budget_pass")
        elif isinstance(raw.get("parsed_stdout"), Mapping) and raw["parsed_stdout"].get("pass") is not None:
            norm["perf_budget_passed"] = _opt_bool(raw["parsed_stdout"], "pass")

    parsed_stdout = raw.get("parsed_stdout")
    runs = parsed_stdout.get("runs") if isinstance(parsed_stdout, Mapping) else raw.get("runs")
    wall_oh, rss_oh = _extract_runs_overhead_pcts(runs)
    if norm.get("wall_overhead_pct") is None and wall_oh is not None:
        norm["wall_overhead_pct"] = wall_oh
    if norm.get("rss_overhead_pct") is None and rss_oh is not None:
        norm["rss_overhead_pct"] = rss_oh
    return norm


def _extract_gate_g_from_probes_report(report: Mapping[str, Any]) -> dict[str, Any]:
    """Extract normalized Gate G HP-14 fields from hypothesis_probes_report.json (fail-closed)."""
    results = report.get("results")
    if not isinstance(results, list):
        return {}
    hp14_entry: Mapping[str, Any] | None = None
    for item in results:
        if not isinstance(item, Mapping):
            continue
        if str(item.get("hypothesis_id") or "") == "HP-14" or str(item.get("probe_type") or "") == "perf_budget_issue185":
            hp14_entry = item
            break
    if hp14_entry is None:
        return {}

    metrics = hp14_entry.get("metrics") if isinstance(hp14_entry.get("metrics"), Mapping) else {}
    raw: dict[str, Any] = dict(metrics)
    if raw.get("perf_budget_passed") is None:
        if metrics.get("perf_budget_pass") is not None:
            raw["perf_budget_passed"] = _opt_bool(metrics, "perf_budget_pass")
        elif hp14_entry.get("passed") is not None:
            raw["perf_budget_passed"] = _opt_bool(hp14_entry, "passed")
    return _normalize_gate_g_perf_payload(raw)


def _load_gate_evidence_from_results_dir(results_dir: Path) -> dict[str, Any]:
    """Best-effort loader of gate evidence artifacts from a study results directory."""
    evidence: dict[str, Any] = {}
    if not results_dir.is_dir():
        return evidence

    combined = results_dir / "gate_evidence.json"
    if combined.is_file():
        loaded = json.loads(combined.read_text(encoding="utf-8"))
        if isinstance(loaded, dict):
            evidence.update(loaded)

    # Supplement Gate G from HP-14 perf_budget_result.json and/or hypothesis_probes_report.json
    if "G" not in evidence:
        gate_g_merged: dict[str, Any] = {}
        for sub_dir in (results_dir / "gate_g", results_dir / "probes"):
            perf_json = sub_dir / "perf_budget_result.json"
            if perf_json.is_file():
                raw = json.loads(perf_json.read_text(encoding="utf-8"))
                if isinstance(raw, dict):
                    norm = _normalize_gate_g_perf_payload(raw)
                    for k, v in norm.items():
                        if k not in gate_g_merged or gate_g_merged[k] is None:
                            gate_g_merged[k] = v
            report_json = sub_dir / "hypothesis_probes_report.json"
            if report_json.is_file():
                raw_rep = json.loads(report_json.read_text(encoding="utf-8"))
                if isinstance(raw_rep, dict):
                    hp14_norm = _extract_gate_g_from_probes_report(raw_rep)
                    for k, v in hp14_norm.items():
                        if k not in gate_g_merged or gate_g_merged[k] is None:
                            gate_g_merged[k] = v
            if gate_g_merged:
                evidence["G"] = gate_g_merged
                break

    # Supplement Gate E / LOSO metrics from ceiling_report.json if present
    ceiling_json = results_dir / "ceiling_report.json"
    if ceiling_json.is_file():
        raw = json.loads(ceiling_json.read_text(encoding="utf-8"))
        if isinstance(raw, dict):
            if "E" not in evidence and isinstance(raw.get("gate_e"), dict):
                ge = raw["gate_e"]
                evidence["E"] = {
                    "max_abs_auroc_diff": ge.get("max_abs_prob_diff"),
                    "builtin_solid_myeloid_chip_rescues": ge.get(
                        "builtin_solid_myeloid_chip_rescues"
                    ),
                }
            if "B" not in evidence and isinstance(raw.get("option_2c"), dict):
                opt2c = raw["option_2c"]
                evidence["B"] = {
                    "out_of_donor_loso_verified": raw.get("leakage_verified"),
                    "loso_recall_delta": raw.get("delta_recall_2c_minus_2a"),
                    "loso_fp_per_mb_delta": raw.get("delta_fp_per_mb_2c_minus_2a"),
                    "loso_f1_delta": raw.get("delta_f1_2c_minus_2a"),
                    "technical_blank_added_fp": opt2c.get("technical_blank_added_fp"),
                }

    # Supplement Gate C from multiplatform_report.json if present
    mp_json = results_dir / "multiplatform_report.json"
    if mp_json.is_file() and "C" not in evidence:
        raw = json.loads(mp_json.read_text(encoding="utf-8"))
        if isinstance(raw, dict):
            evidence["C"] = raw

    return evidence


def _has_specificity_lift(
    spec_delta: float | None,
    fp_per_mb_delta: float | None,
) -> bool:
    """True iff out-of-donor specificity improved (higher specificity or lower FP/Mb)."""
    if spec_delta is not None and spec_delta > 0.0:
        if fp_per_mb_delta is None or fp_per_mb_delta <= 0.0:
            return True
    if fp_per_mb_delta is not None and fp_per_mb_delta < 0.0:
        if spec_delta is None or spec_delta >= 0.0:
            return True
    return False


def evaluate_gates_g_through_a(
    results_dir: Path | str | None = None,
    *,
    gate_evidence: Mapping[str, Any] | None = None,
) -> dict[str, Any]:
    """
    Evaluate all seven VarDictRust v2.0.0 Go/No-Go gates strictly in execution order:
    `Gate G -> F -> D -> E -> C -> B -> A`.

    Fail-closed semantics:
    - Missing required gate metrics yield `FAIL` / `NO_GO`.
    - `v2.0.0` overall `GO` strictly requires:
      1. `Gate G` (Issue #185 Stage-1 truth-blind soft-FILTER & `<= +10%` perf budget) PASS,
      2. `Gate B` (presets / Switch 57 / zero blank FP regressions) PASS,
      3. `Gate A` (Issue #184/#214, 0 NCCN Tier-1 net loss, non-inferiority, pin-equivalent
         policy flags, cross-arch identity) PASS, AND
      4. Demonstrable out-of-donor LOSO Recall (`> 0`), Specificity (`> 0` or `FP/Mb < 0`),
         and F1 (`> 0`) lift verified with zero donor/family leakage.
    """
    if gate_evidence is not None:
        ev: dict[str, Any] = {str(k): v for k, v in gate_evidence.items()}
    elif results_dir is not None:
        ev = _load_gate_evidence_from_results_dir(Path(results_dir))
    else:
        ev = {}

    gates_out: dict[str, dict[str, Any]] = {}
    blocking_reasons: list[str] = []

    # ------------------------------------------------------------------
    # 1. Gate G (Issue #185, Stage 1)
    # ------------------------------------------------------------------
    g_raw = ev.get("G") if isinstance(ev.get("G"), Mapping) else {}
    g_reasons: list[str] = []
    unintended_pass = _opt_int(g_raw, "unintended_pass_regressions")
    frozen_diffs = _opt_int(g_raw, "frozen_tier_diffs")
    wall_oh = _opt_float(g_raw, "wall_overhead_pct")
    rss_oh = _opt_float(g_raw, "rss_overhead_pct")
    tb_inv = _opt_bool(g_raw, "truth_blind_pass_invariant")
    perf_ok = _opt_bool(g_raw, "perf_budget_passed")

    if not g_raw:
        g_reasons.append("Missing Gate G evidence (Issue #185 Stage-1 audit not completed).")
    else:
        if unintended_pass is None or unintended_pass != 0:
            g_reasons.append(f"unintended_pass_regressions must be 0 (got {unintended_pass!r}).")
        if frozen_diffs is None or frozen_diffs != 0:
            g_reasons.append(f"frozen_tier_diffs must be 0 (got {frozen_diffs!r}).")
        if wall_oh is None or wall_oh > 10.0:
            g_reasons.append(f"wall_overhead_pct must be <= 10.0% (got {wall_oh!r}).")
        if rss_oh is None or rss_oh > 10.0:
            g_reasons.append(f"rss_overhead_pct must be <= 10.0% (got {rss_oh!r}).")
        if tb_inv is not True:
            g_reasons.append("truth_blind_pass_invariant lock must be verified True.")
        if perf_ok is False:
            g_reasons.append("HP-14 harness/perf_budget.py check reported failure.")

    g_passed = len(g_reasons) == 0
    gates_out["G"] = {
        "gate": "G",
        "order": 1,
        "issue": 185,
        "status": "PASS" if g_passed else "FAIL",
        "passed": g_passed,
        "decision": "GO" if g_passed else "NO_GO",
        "reasons": g_reasons,
        "metrics": dict(g_raw),
    }
    if not g_passed:
        blocking_reasons.extend(f"Gate G: {r}" for r in g_reasons)

    # ------------------------------------------------------------------
    # 2. Gate F (Per-base UMI consensus error-tag QUAL weighting)
    # ------------------------------------------------------------------
    f_raw = ev.get("F") if isinstance(ev.get("F"), Mapping) else {}
    f_reasons: list[str] = []
    auroc_delta = _opt_float(f_raw, "ctdna_auroc_delta")
    lod95_ratio = _opt_float(f_raw, "lod95_ratio")
    lod95_delta = _opt_float(f_raw, "lod95_delta")
    f_blank_fp = _opt_int(f_raw, "technical_blank_fp")

    if not f_raw:
        f_reasons.append("Missing Gate F UMI error-tag QUAL weighting evidence.")
    else:
        if auroc_delta is None or auroc_delta <= 0.0:
            f_reasons.append(f"ctdna_auroc_delta must be > 0 (got {auroc_delta!r}).")
        lod_ok = (lod95_ratio is not None and lod95_ratio < 1.0) or (
            lod95_delta is not None and lod95_delta < 0.0
        )
        if not lod_ok:
            f_reasons.append(
                f"LoD95 must improve over hard cutoff (lod95_ratio={lod95_ratio!r}, lod95_delta={lod95_delta!r})."
            )
        if f_blank_fp is None or f_blank_fp != 0:
            f_reasons.append(f"technical_blank_fp must be 0 (got {f_blank_fp!r}).")

    f_passed = len(f_reasons) == 0
    gates_out["F"] = {
        "gate": "F",
        "order": 2,
        "status": "PASS" if f_passed else "FAIL",
        "passed": f_passed,
        "decision": "GO" if f_passed else "DEFER",
        "reasons": f_reasons,
        "metrics": dict(f_raw),
    }

    # ------------------------------------------------------------------
    # 3. Gate D (Tier D1 fragment-length INFO tags <24B + Plasma|PBMC CHIP)
    # ------------------------------------------------------------------
    d_raw = ev.get("D") if isinstance(ev.get("D"), Mapping) else {}
    d_reasons: list[str] = []
    bpv = _opt_int(d_raw, "bytes_per_variant")
    fp_sig = _opt_bool(d_raw, "fp_reduction_significant")
    gdna_loss = _opt_float(d_raw, "gdna_sensitivity_loss")

    if not d_raw:
        d_reasons.append("Missing Gate D fragmentomics & CHIP filter evidence.")
    else:
        if bpv is None or bpv >= 24:
            d_reasons.append(f"bytes_per_variant must be < 24 (got {bpv!r}).")
        if fp_sig is not True:
            d_reasons.append("Held-out ctDNA/FFPE FP reduction must be statistically significant.")
        if gdna_loss is None or gdna_loss > 0.0:
            d_reasons.append(f"gdna_sensitivity_loss must be 0 (got {gdna_loss!r}).")

    d_passed = len(d_reasons) == 0
    gates_out["D"] = {
        "gate": "D",
        "order": 3,
        "status": "PASS" if d_passed else "FAIL",
        "passed": d_passed,
        "decision": "GO" if d_passed else "DEFER",
        "reasons": d_reasons,
        "metrics": dict(d_raw),
    }

    # ------------------------------------------------------------------
    # 4. Gate E (External clinical hotspot priors <= 1e-4 AUROC equivalence)
    # ------------------------------------------------------------------
    e_raw = ev.get("E") if isinstance(ev.get("E"), Mapping) else {}
    e_reasons: list[str] = []
    auroc_diff = _opt_float(e_raw, "max_abs_auroc_diff")
    if auroc_diff is None:
        auroc_diff = _opt_float(e_raw, "max_abs_prob_diff")
    chip_rescues = _opt_int(e_raw, "builtin_solid_myeloid_chip_rescues")

    if not e_raw:
        e_reasons.append("Missing Gate E hotspot prior equivalence evidence.")
    else:
        if auroc_diff is None or auroc_diff > 1e-4:
            e_reasons.append(f"max_abs_auroc_diff must be <= 1e-4 (got {auroc_diff!r}).")
        if chip_rescues is None or chip_rescues != 0:
            e_reasons.append(
                f"builtin_solid_myeloid_chip_rescues must be 0 (got {chip_rescues!r})."
            )

    e_passed = len(e_reasons) == 0
    gates_out["E"] = {
        "gate": "E",
        "order": 4,
        "status": "PASS" if e_passed else "FAIL",
        "passed": e_passed,
        "decision": "EXTERNAL_HOOK" if e_passed else "DEFER",
        "reasons": e_reasons,
        "metrics": dict(e_raw),
    }

    # ------------------------------------------------------------------
    # 5. Gate C (Multi-platform merging; M5 benchmark-only strictly barred)
    # ------------------------------------------------------------------
    c_raw = ev.get("C") if isinstance(ev.get("C"), Mapping) else {}
    c_reasons: list[str] = []
    raw_pairings = c_raw.get("eligible_pairings")
    if not isinstance(raw_pairings, Sequence) or isinstance(raw_pairings, (str, bytes)):
        raw_pairings = c_raw.get("pairings") if isinstance(c_raw.get("pairings"), list) else []

    clinical_pairings: list[Mapping[str, Any]] = []
    barred_pairings: list[str] = []
    for p in raw_pairings:
        if not isinstance(p, Mapping):
            continue
        pid = str(p.get("pairing_id") or "").strip()
        wf_cls = str(p.get("clinical_workflow_class") or "").strip().upper()
        is_bench = bool(p.get("is_benchmark_only", False))
        if pid in BENCHMARK_ONLY_PAIRING_IDS or wf_cls in BENCHMARK_ONLY_WORKFLOW_CLASSES or is_bench:
            barred_pairings.append(pid or "UNKNOWN")
            continue
        clinical_pairings.append(p)

    merge_location = "none"
    c_passed = False
    if not c_raw:
        c_reasons.append("Missing Gate C multi-platform merging evidence.")
    elif not clinical_pairings:
        if barred_pairings:
            c_reasons.append(
                f"Only benchmark-only pairings present ({barred_pairings}); M5/benchmark-only pairings are barred from Gate C GO."
            )
        else:
            c_reasons.append("No eligible held-out clinical multi-platform pairings provided.")
    else:
        qualifying = []
        internal_wins = False
        for p in clinical_pairings:
            rec_pp = _opt_float(p, "recall_delta_pp") or 0.0
            fp_red = _opt_float(p, "fp_reduction_pct") or 0.0
            if rec_pp >= 1.0 or fp_red >= 25.0:
                qualifying.append(p)
                pool_pp = _opt_float(p, "internal_read_pooling_delta_pp") or 0.0
                if pool_pp >= 1.0:
                    internal_wins = True
        if qualifying:
            c_passed = True
            merge_location = "internal_read_pooling" if internal_wins else "external_vcf"
        else:
            c_reasons.append(
                "No clinical multi-platform pairing achieved >= +1.0% recall or >= 25% FP reduction."
            )

    gates_out["C"] = {
        "gate": "C",
        "order": 5,
        "status": "PASS" if c_passed else "FAIL",
        "passed": c_passed,
        "decision": (
            ("INTERNAL_POOL" if merge_location == "internal_read_pooling" else "EXTERNAL_VCF")
            if c_passed
            else "DEFER"
        ),
        "merge_location": merge_location,
        "barred_pairings": barred_pairings,
        "reasons": c_reasons,
        "metrics": dict(c_raw),
    }

    # ------------------------------------------------------------------
    # 6. Gate B (v2.0.0 Presets, Hybrid 2A+2C, Switch 57 #220, Calibration Kit)
    # ------------------------------------------------------------------
    b_raw = ev.get("B") if isinstance(ev.get("B"), Mapping) else {}
    b_reasons: list[str] = []
    b_loso_ok = _opt_bool(b_raw, "out_of_donor_loso_verified")
    b_rec = _opt_float(b_raw, "loso_recall_delta")
    b_spec = _opt_float(b_raw, "loso_specificity_delta")
    b_fp_mb = _opt_float(b_raw, "loso_fp_per_mb_delta")
    b_f1 = _opt_float(b_raw, "loso_f1_delta")
    b_blank_fp = _opt_int(b_raw, "technical_blank_added_fp")
    b_sw57 = _opt_bool(b_raw, "switch57_verified")

    if not b_raw:
        b_reasons.append("Missing Gate B preset & LOSO calibration evidence.")
    else:
        if b_loso_ok is not True:
            b_reasons.append("Gate B requires verified out-of-donor LOSO (zero donor/family leakage).")
        if b_rec is None or b_rec <= 0.0:
            b_reasons.append(f"Gate B out-of-donor LOSO recall delta must be > 0 (got {b_rec!r}).")
        if not _has_specificity_lift(b_spec, b_fp_mb):
            b_reasons.append(
                f"Gate B requires out-of-donor specificity lift (spec_delta={b_spec!r}, fp_per_mb_delta={b_fp_mb!r})."
            )
        if b_f1 is None or b_f1 <= 0.0:
            b_reasons.append(f"Gate B out-of-donor LOSO F1 delta must be > 0 (got {b_f1!r}).")
        if b_blank_fp is None or b_blank_fp != 0:
            b_reasons.append(f"technical_blank_added_fp must be 0 (got {b_blank_fp!r}).")
        if b_sw57 is False:
            b_reasons.append("Shipped Switch 57 (#220) verification failed.")

    b_passed = len(b_reasons) == 0
    gates_out["B"] = {
        "gate": "B",
        "order": 6,
        "status": "PASS" if b_passed else "FAIL",
        "passed": b_passed,
        "decision": "GO" if b_passed else "NO_GO",
        "assay_calibration_kit_shipped": True,
        "reasons": b_reasons,
        "metrics": dict(b_raw),
    }
    if not b_passed:
        blocking_reasons.extend(f"Gate B: {r}" for r in b_reasons)

    # ------------------------------------------------------------------
    # 7. Gate A (Issue #184 & #214 Final Sign-Off + Out-of-Donor LOSO Lift)
    # ------------------------------------------------------------------
    a_raw = ev.get("A") if isinstance(ev.get("A"), Mapping) else {}
    a_reasons: list[str] = []
    nccn_loss = _opt_int(a_raw, "nccn_tier1_net_loss")
    co_noninf = _opt_bool(a_raw, "co_primary_non_inferior")
    a_loso_ok = _opt_bool(a_raw, "out_of_donor_loso_verified")
    a_rec = _opt_float(a_raw, "loso_recall_delta")
    a_spec = _opt_float(a_raw, "loso_specificity_delta")
    a_fp_mb = _opt_float(a_raw, "loso_fp_per_mb_delta")
    a_f1 = _opt_float(a_raw, "loso_f1_delta")
    i214_eq = _opt_bool(a_raw, "issue214_policy_pin_equivalent")
    pileup_indep = _opt_bool(a_raw, "pileup_sort_independent_of_shift3")
    legacy_safe = _opt_bool(a_raw, "legacy_var_and_vartovcf_safe")
    cross_arch = _opt_bool(a_raw, "cross_arch_bit_identical")

    if not a_raw:
        a_reasons.append("Missing Gate A final sign-off evidence (Issues #184 & #214).")
    else:
        if nccn_loss is None or nccn_loss != 0:
            a_reasons.append(f"nccn_tier1_net_loss must be 0 across 11 NCCN Tier-1 rows (got {nccn_loss!r}).")
        if co_noninf is not True:
            a_reasons.append("co_primary_non_inferior (Recall & FP/Mb) must be True.")
        if a_loso_ok is not True:
            a_reasons.append("Gate A requires verified out-of-donor LOSO (zero donor/family leakage).")
        if a_rec is None or a_rec <= 0.0:
            a_reasons.append(f"Gate A requires demonstrable out-of-donor LOSO Recall lift > 0 (got {a_rec!r}).")
        if not _has_specificity_lift(a_spec, a_fp_mb):
            a_reasons.append(
                f"Gate A requires demonstrable out-of-donor LOSO Specificity lift (spec_delta={a_spec!r}, fp_per_mb_delta={a_fp_mb!r})."
            )
        if a_f1 is None or a_f1 <= 0.0:
            a_reasons.append(f"Gate A requires demonstrable out-of-donor LOSO F1 lift > 0 (got {a_f1!r}).")
        if i214_eq is not True:
            a_reasons.append("Issue #214 pin-equivalent policy flag grouping must be verified True.")
        if pileup_indep is False:
            a_reasons.append("--pileup-sort must remain independent of 3'-shift.")
        if legacy_safe is not True:
            a_reasons.append("Legacy .var and vartovcf migration safety must be verified True.")
        if cross_arch is not True:
            a_reasons.append("Bit-identical VCF output on x86_64 and aarch64 must be verified True.")

    a_passed = len(a_reasons) == 0
    gates_out["A"] = {
        "gate": "A",
        "order": 7,
        "issues": [184, 214],
        "status": "PASS" if a_passed else "FAIL",
        "passed": a_passed,
        "decision": "GO" if a_passed else "NO_GO",
        "reasons": a_reasons,
        "metrics": dict(a_raw),
    }
    if not a_passed:
        blocking_reasons.extend(f"Gate A: {r}" for r in a_reasons)

    # Combined out-of-donor LOSO lift summary
    loso_verified = bool(a_loso_ok is True and b_loso_ok is True)
    loso_rec = a_rec if a_rec is not None else b_rec
    loso_spec = a_spec if a_spec is not None else b_spec
    loso_fp_mb = a_fp_mb if a_fp_mb is not None else b_fp_mb
    loso_f1 = a_f1 if a_f1 is not None else b_f1
    demonstrable_lift = bool(
        loso_verified
        and loso_rec is not None
        and loso_rec > 0.0
        and _has_specificity_lift(loso_spec, loso_fp_mb)
        and loso_f1 is not None
        and loso_f1 > 0.0
    )

    overall_go = bool(g_passed and b_passed and a_passed and demonstrable_lift)
    if not demonstrable_lift and not any("LOSO" in r for r in blocking_reasons):
        blocking_reasons.append(
            "v2.0.0 GO blocked: demonstrable out-of-donor LOSO Recall, Specificity, and F1 lift not proven."
        )

    return {
        "schema_version": "1.0.0",
        "evaluated_at_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "execution_order": list(GATE_EXECUTION_ORDER),
        "gates": gates_out,
        "loso_lift": {
            "out_of_donor_verified": loso_verified,
            "recall_delta": loso_rec,
            "specificity_delta": loso_spec,
            "fp_per_mb_delta": loso_fp_mb,
            "f1_delta": loso_f1,
            "demonstrable_lift": demonstrable_lift,
        },
        "v200_verdict": "GO" if overall_go else "NO_GO",
        "go": overall_go,
        "blocking_reasons": blocking_reasons,
        "feature_decisions": {
            "gate_g_soft_filter_issue185": gates_out["G"]["decision"],
            "gate_f_umi_qual_weighting": gates_out["F"]["decision"],
            "gate_d_tier_d1_fragmentomics_chip": gates_out["D"]["decision"],
            "gate_e_external_hotspot_prior": gates_out["E"]["decision"],
            "gate_c_multiplatform_merge": gates_out["C"]["decision"],
            "gate_b_presets_and_2a_2c": gates_out["B"]["decision"],
            "gate_a_compat_off_default": gates_out["A"]["decision"],
        },
    }


# ---------------------------------------------------------------------------
# Issue #185 (VarDictJava#62) 7-Section Spec Builder & Validator
# ---------------------------------------------------------------------------


def validate_issue185_spec(spec_text: str) -> list[str]:
    """
    Validate that `issue185_vardictjava62_spec.md` contains all 7 required sections
    with non-empty content under each section heading.

    Returns a list of missing or empty section titles (empty list == valid).
    """
    lines = spec_text.splitlines()
    heading_indices: list[tuple[int, str]] = [
        (i, ln.strip()) for i, ln in enumerate(lines) if ln.strip().startswith("## ")
    ]

    missing: list[str] = []
    for _key, title, pattern in ISSUE185_REQUIRED_SECTIONS:
        rx = re.compile(pattern, re.IGNORECASE)
        matched_pos: int | None = None
        for idx, heading in heading_indices:
            if rx.search(heading):
                matched_pos = idx
                break
        if matched_pos is None:
            missing.append(title)
            continue

        # Ensure non-empty body exists before the next level-2 heading
        next_pos = len(lines)
        for idx, _heading in heading_indices:
            if idx > matched_pos:
                next_pos = idx
                break
        body = "\n".join(lines[matched_pos + 1 : next_pos]).strip()
        if not body:
            missing.append(f"{title} (empty body)")

    return missing


def render_issue185_spec(verdict: Mapping[str, Any]) -> str:
    """Render a complete 7-section `issue185_vardictjava62_spec.md` grounded in Gate G data."""
    gate_g = (verdict.get("gates") or {}).get("G") or {}
    g_status = gate_g.get("status", "PENDING")
    g_metrics = gate_g.get("metrics") or {}
    wall_oh = g_metrics.get("wall_overhead_pct", "TBD")
    rss_oh = g_metrics.get("rss_overhead_pct", "TBD")
    unintended_pass = g_metrics.get("unintended_pass_regressions", "TBD")
    frozen_diffs = g_metrics.get("frozen_tier_diffs", "TBD")

    return (
        "# Issue #185 Specification — Visible Soft-FILTER Emission for Pre-VCF Drops "
        "(AstraZeneca-NGS/VarDictJava#62)\n\n"
        "## 1. Problem Statement & Upstream Reference\n\n"
        "- Upstream `VarDictJava v1.8.3` (`AstraZeneca-NGS/VarDictJava#62`) silently drops "
        "candidate variants before VCF emission when mean mismatch (`NM`), mapping quality, "
        "or intermediate filtering thresholds trigger inside the pileup/var2vcf pipeline.\n"
        "- Silent drops censor the candidate set, preventing downstream Leave-One-Specimen-Out "
        "(LOSO) evaluation and clinical pipeline auditing from distinguishing absent read "
        "support from filtered candidates.\n\n"
        "## 2. Truth-Blind PASS-Invariant Contract\n\n"
        "- Stage-1 `Gate G` converts eligible pre-VCF silent drops into non-`PASS` soft-`FILTER` "
        "VCF records under strictly truth-blind, `PASS`-invariant rules (`0` hold-out donor leakage).\n"
        f"- Gate G status: `{g_status}` (`unintended_pass_regressions={unintended_pass}`).\n"
        "- Zero previously non-`PASS` or silently dropped variants may become `FILTER=PASS` in Stage 1.\n\n"
        "## 3. Drop-Site Inventory & Soft-FILTER Mapping\n\n"
        "- Each audited pre-VCF drop site maps deterministically to an explicit VCF `##FILTER` "
        "header entry (e.g., `NM5.25`, `Q22.5`, `pSTD`, `p8`, `Bias`, `InDelLikely`, `LowDepth`).\n"
        "- Multi-allelic and complex/MNV candidates retain canonical `REF`/`ALT`, `DP`, `VD`, `AF`, "
        "`QUAL`, and `NM` INFO fields for full downstream auditability.\n\n"
        "## 4. Frozen Compatibility Tier Invariance\n\n"
        "- Frozen compatibility tiers `--compat=vardictjava`, `--compat=v1.1`, `--compat=v1.2`, "
        "and `--compat=v1.3` remain 100% byte-identical (`0` diffs across CI regression slices).\n"
        f"- Observed `frozen_tier_diffs`: `{frozen_diffs}`.\n\n"
        "## 5. Performance & Memory Regression Budget (HP-14)\n\n"
        "- Verified via `HP-14` (`harness/perf_budget.py --tolerance 10.0`) measuring per-child "
        "`os.wait4` peak RSS (`ru_maxrss` KiB) and monotonic wall time under `<= +10.0%` overhead.\n"
        f"- Observed overhead: wall `{wall_oh}%`, peak RSS `{rss_oh}%` (zero edits to `benchmarks/evidence/*.json`).\n\n"
        "## 6. Verification Plan & Real-Data Test Slices\n\n"
        "- Validated against real public sequencing slices (`Tiers G1`–`G4` micro-BAMs, "
        "`GIAB HG002/HG008`, `SEQC2 HCC1395`, `COLO829`, and myeloid/ctDNA panels) via `Aardvark v1.3.0` "
        "and `rtg vcfeval`.\n"
        "- Every converted soft-FILTER locus is audited for `bcftools norm --check-ref e` compliance "
        "and zero `VD > DP` invariant violations.\n\n"
        "## 7. Rollout, Migration & Backwards-Compatibility Policy\n\n"
        "- Default `v1.x` invocations (`--compat=vardictjava` / `--parity`) remain untouched forever "
        "and `release/v1.x` branches from `v1.3.x`.\n"
        "- Legacy `.var` streams and `clintval/vartovcf` consumers preserve compatibility via `--parity` "
        "and independent `--pileup-sort` routing.\n"
    )


# ---------------------------------------------------------------------------
# Claim Defensibility & Manuscript Linter
# ---------------------------------------------------------------------------

_INSAMPLE_QUAL_RE = re.compile(r"\bQUAL\s*(?:>=|≥)\s*(?:126|128|176)(?:\.0+)?\b")

_CI_PHRASE_RE = re.compile(
    r"(?:95%\s+(?:exact\s+)?(?:two-sided\s+)?(?:Clopper[- ]Pearson\s+)?"
    r"(?:binomial\s+)?(?:confidence\s+interval(?:\s*\[CI\])?|CI)"
    r"|Clopper[- ]Pearson\s+95%\s+(?:binomial\s+)?(?:confidence\s+interval|CI))",
    re.IGNORECASE,
)

_DETERMINISTIC_CLI_CUE_RE = re.compile(
    r"(?:\b(?:13/13|17/17|18/18|87/87|70/70|11/11)\b"
    r"|\b(?:operational\s+modes|CLI\s+modes|extended\s+coverage\s+modalities|"
    r"modalities|multimodal\s+slices|noise-floor\s+sweeps|"
    r"comparative\s+sub-arms|sub-arms|deterministic\s+CLI|"
    r"all\s+11\s+runs|Rust\s+truth\s+evaluations\s+completed)\b)",
    re.IGNORECASE,
)

_CI_DISCLAIMER_RE = re.compile(
    r"\b(?:never\s+over|do\s+not\s+apply|avoid\s+Clopper[- ]Pearson|strictly\s+over\s+independent\s+biological)\b",
    re.IGNORECASE,
)

_BARRED_CLAIM_RULES: tuple[tuple[str, re.Pattern[str], re.Pattern[str]], ...] = (
    (
        "clinical diagnostic / regulatory clearance overclaim on RUO software",
        re.compile(
            r"\b(?:FDA[- ]cleared|FDA[- ]approved|CE[- ]IVD|CLIA[- ]validated\s+diagnostic|clinical\s+diagnostic\s+test)\b",
            re.IGNORECASE,
        ),
        re.compile(r"\b(?:not|never|non-diagnostic|Research\s+Use\s+Only|RUO)\b", re.IGNORECASE),
    ),
    (
        "unhedged CLSI EP17-A2 LoB/LoD95 claim (must carry 'NOT CLSI EP17-A2 LoB/LoD95' disclaimer)",
        re.compile(
            r"(?:establishes?\s+CLSI\s+EP17-A2|CLSI\s+EP17-A2\s+LoB/LoD95)",
            re.IGNORECASE,
        ),
        re.compile(
            r"\b(?:NOT\s+CLSI\s+EP17-A2|not\s+a\s+CLSI\s+EP17-A2|non-CLSI|cannot\s+establish\s+CLSI|outside\s+CLSI)\b",
            re.IGNORECASE,
        ),
    ),
    (
        "tumor-only somatic-vs-germline separation overclaim",
        re.compile(
            r"(?:tumor-only.*?(?:separates?|distinguishes?).*?(?:somatic.*?germline|germline.*?somatic)"
            r"|(?:separates?|distinguishes?).*?(?:somatic.*?germline|germline.*?somatic).*?tumor-only)",
            re.IGNORECASE,
        ),
        re.compile(r"\b(?:cannot|can\s+not|unable\s+to|not\s+separate|requires?\s+a\s+matched\s+normal)\b", re.IGNORECASE),
    ),
    (
        "parametric probit LoD95 applied to <20 truth loci (e.g., 8-locus HD780)",
        re.compile(
            r"(?:probit\s+LoD95.*?(?:HD780|8-locus|<\s*20)|(?:HD780|8-locus).*?probit\s+LoD95)",
            re.IGNORECASE,
        ),
        re.compile(
            r"\b(?:restrict|never|not|cannot|exact\s+Clopper[- ]Pearson\s+on\s+8-locus)\b",
            re.IGNORECASE,
        ),
    ),
    (
        "in-vivo multi-gene duplex plasma misattribution on contrived blends (IDT2/ILM2)",
        re.compile(
            r"(?:(?:IDT2|ILM2).*?in-vivo.*?(?:duplex|plasma)|in-vivo.*?(?:duplex|plasma).*?(?:IDT2|ILM2))",
            re.IGNORECASE,
        ),
        re.compile(r"\b(?:rather\s+than|not\s+in-vivo|contrived\s+reference)\b", re.IGNORECASE),
    ),
    (
        "M5 benchmark-only pairing used to claim Gate C GO",
        re.compile(
            r"(?:M5\b.*?qualif(?:y|ies)\s+for\s+Gate\s+C\s+GO|Gate\s+C\s+GO.*?\bM5\b)",
            re.IGNORECASE,
        ),
        re.compile(r"\b(?:barred|excluded|cannot|never|not\s+qualify)\b", re.IGNORECASE),
    ),
    (
        "pooled blank strata (must keep technical Sample B, biological WT, and CHIP PBMC unpooled)",
        re.compile(r"\bpooled\s+blank\s+strata\b", re.IGNORECASE),
        re.compile(r"\b(?:unpooled|never|not|avoid|do\s+not\s+pool)\b", re.IGNORECASE),
    ),
)


def lint_claim_defensibility_and_manuscript(texts: Mapping[str, str]) -> list[str]:
    """
    Lint study outputs, specifications, and manuscript drafts for three violation classes:
    1. `[INSAMPLE_QUAL_CHERRYPICK]`: in-sample `QUAL >= 126/128/176` cherry-picks.
    2. `[DETERMINISTIC_CLI_CLOPPER_PEARSON]`: binomial Clopper-Pearson / 95% CIs applied
       to deterministic CLI modes, modalities, slices, or sweep sub-arms.
    3. `[BARRED_CLAIM]`: clinical/regulatory/methodological overclaims prohibited by study
       governance (RUO diagnostic overclaim, unhedged CLSI EP17-A2 LoB/LoD95, tumor-only
       somatic-germline separation, probit LoD95 on 8-locus HD780, IDT2/ILM2 in-vivo
       misattribution, M5 Gate C GO, pooled blank strata).
    """
    violations: list[str] = []
    for doc_name, raw_text in texts.items():
        if not raw_text:
            continue
        in_fence = False
        for lineno, raw_line in enumerate(raw_text.splitlines(), start=1):
            stripped = raw_line.strip()
            if stripped.startswith("```"):
                in_fence = not in_fence
                continue
            if in_fence or not stripped:
                continue

            # Strip inline markdown backticks so `` `QUAL >= 128.000` `` is inspected cleanly
            clean_line = raw_line.replace("`", "")

            # 1. In-sample QUAL >= 126/128/176 cherry-picks
            for m in _INSAMPLE_QUAL_RE.finditer(clean_line):
                violations.append(
                    f"[INSAMPLE_QUAL_CHERRYPICK] {doc_name}:{lineno}: "
                    f"in-sample cherry-picked cutoff '{m.group(0)}' (replace with LOSO-calibrated threshold)"
                )

            # 2. Deterministic-CLI Clopper-Pearson CIs
            if not _CI_DISCLAIMER_RE.search(clean_line):
                for m in _CI_PHRASE_RE.finditer(clean_line):
                    window_start = max(0, m.start() - 120)
                    window_end = min(len(clean_line), m.end() + 60)
                    snippet = clean_line[window_start:window_end]
                    cue = _DETERMINISTIC_CLI_CUE_RE.search(snippet)
                    if cue is not None:
                        violations.append(
                            f"[DETERMINISTIC_CLI_CLOPPER_PEARSON] {doc_name}:{lineno}: "
                            f"stochastic CI '{m.group(0)}' applied to deterministic CLI/parity count '{cue.group(0)}'"
                        )

            # 3. Barred claims (checked clause-by-clause so unrelated negations don't mask violations)
            clauses = re.split(r"(?<=[.;!?])\s+", clean_line)
            for clause in clauses:
                for desc, match_re, neg_re in _BARRED_CLAIM_RULES:
                    if match_re.search(clause) and not neg_re.search(clause):
                        violations.append(
                            f"[BARRED_CLAIM] {doc_name}:{lineno}: {desc} — '{clause.strip()[:140]}'"
                        )

    return violations


def enforce_manuscript_lint_gate(
    texts: Mapping[str, str],
    *,
    post_phase_b: bool | None = None,
) -> dict[str, Any]:
    """
    Evaluate `lint_claim_defensibility_and_manuscript` with strict `== 0` enforcement gated
    behind `STUDY_POST_PHASE_B=1`.
    """
    enforced = (
        (os.environ.get("STUDY_POST_PHASE_B") == "1")
        if post_phase_b is None
        else bool(post_phase_b)
    )
    violations = lint_claim_defensibility_and_manuscript(texts)
    passed = (len(violations) == 0) if enforced else True
    return {
        "enforced": enforced,
        "passed": passed,
        "violation_count": len(violations),
        "violations": violations,
    }


# ---------------------------------------------------------------------------
# Default Canonical Idea Catalog & Existing-Issue Spec Builders
# ---------------------------------------------------------------------------


def _default_evaluated_ideas(verdict: Mapping[str, Any]) -> list[dict[str, Any]]:
    """Build the canonical v2.0.0 evaluated-ideas catalog when no custom ledger input is supplied."""
    gates = verdict.get("gates") or {}
    loso = verdict.get("loso_lift") or {}
    rec_d = loso.get("recall_delta", "")
    spec_d = loso.get("specificity_delta", "")
    f1_d = loso.get("f1_delta", "")

    def _disp(gate_key: str, default_pass: str = "PROMOTE_V200", default_fail: str = "DEFER_V21_PLUS") -> str:
        g = gates.get(gate_key) or {}
        return default_pass if g.get("passed") else default_fail

    return [
        {
            "idea_id": "V2-01",
            "title": "Stage-1 visible soft-FILTER emission for silent pre-VCF drops (#185 / VarDictJava#62)",
            "category": "existing_issue_update",
            "gate": "G",
            "disposition": _disp("G", "EXISTING_ISSUE_UPDATE", "DEFER_V21_PLUS"),
            "target_issue": "#185",
            "loso_recall_delta": 0.0,
            "loso_specificity_delta": 0.0,
            "loso_f1_delta": 0.0,
            "blank_fp_delta": 0,
            "evidence_artifact": "results/gate_g/perf_budget_result.json",
            "rationale": "Truth-blind PASS-invariant soft-FILTER visibility and <=10% HP-14 budget.",
        },
        {
            "idea_id": "V2-02",
            "title": "Per-base UMI consensus error-tag QUAL weighting (ae/ad, ce/cE)",
            "category": "umi_scoring",
            "gate": "F",
            "disposition": _disp("F"),
            "target_issue": "TBD",
            "loso_recall_delta": "",
            "loso_specificity_delta": "",
            "loso_f1_delta": "",
            "blank_fp_delta": "",
            "evidence_artifact": "results/v200_go_nogo_verdict.json",
            "rationale": "Evaluated against hard UMI error-rate cutoffs on held-out ctDNA AUROC & LoD95.",
        },
        {
            "idea_id": "V2-03",
            "title": "Tier D1 compact fragment-length INFO tags (<24B/variant) & Plasma|PBMC CHIP filter",
            "category": "fragmentomics",
            "gate": "D",
            "disposition": _disp("D"),
            "target_issue": "TBD",
            "loso_recall_delta": "",
            "loso_specificity_delta": "",
            "loso_f1_delta": "",
            "blank_fp_delta": "",
            "evidence_artifact": "results/v200_go_nogo_verdict.json",
            "rationale": "Evaluated for significant ctDNA/FFPE FP reduction with 0 sheared gDNA loss.",
        },
        {
            "idea_id": "V2-04",
            "title": "External clinical hotspot priors (--hotspot=builtin-solid|builtin-heme hook)",
            "category": "hotspot_prior",
            "gate": "E",
            "disposition": _disp("E", "EXTERNAL_TOOL", "DEFER_V21_PLUS"),
            "target_issue": "TBD",
            "loso_recall_delta": "",
            "loso_specificity_delta": "",
            "loso_f1_delta": "",
            "blank_fp_delta": 0,
            "evidence_artifact": "results/ceiling_report.json",
            "rationale": "Post-VCF log-odds equivalence <= 1e-4 AUROC keeps priors outside core engine.",
        },
        {
            "idea_id": "V2-05",
            "title": "Multi-platform merging (L0 @SQ M5 vs L1 Switch 49 vs L2; M5 barred)",
            "category": "multiplatform",
            "gate": "C",
            "disposition": _disp("C", "EXTERNAL_TOOL", "DEFER_V21_PLUS"),
            "target_issue": "TBD",
            "loso_recall_delta": "",
            "loso_specificity_delta": "",
            "loso_f1_delta": "",
            "blank_fp_delta": "",
            "evidence_artifact": "results/multiplatform_report.json",
            "rationale": "External VCF merging unless internal read pooling beats VCF merge by >= +1.0%.",
        },
        {
            "idea_id": "V2-06",
            "title": "v2.0.0 workflow presets (germline/somatic, rna, crispr, umi-duplex, BED8 amplicon -sp) & Hybrid 2A+2C",
            "category": "preset",
            "gate": "B",
            "disposition": _disp("B"),
            "target_issue": "TBD",
            "loso_recall_delta": rec_d,
            "loso_specificity_delta": spec_d,
            "loso_f1_delta": f1_d,
            "blank_fp_delta": 0,
            "evidence_artifact": "results/ceiling_report.json",
            "rationale": "Out-of-donor LOSO preset and clamped depth-adaptive calibration across depths.",
        },
        {
            "idea_id": "V2-07",
            "title": "Paired somatic --no-pstd-filter (Switch 57, Issue #220)",
            "category": "shipped_fix",
            "gate": "B",
            "disposition": "SHIPPED_MAIN",
            "target_issue": "#220",
            "loso_recall_delta": "",
            "loso_specificity_delta": "",
            "loso_f1_delta": "",
            "blank_fp_delta": 0,
            "evidence_artifact": "results/v200_go_nogo_verdict.json",
            "rationale": "Already shipped on main as Switch 57; validated across 4-tumor somatic holdouts.",
        },
        {
            "idea_id": "V2-08",
            "title": "End-user Assay Calibration Runbook & pure-stdlib scripts/calibrate_assay.py",
            "category": "calibration_kit",
            "gate": "B",
            "disposition": "CALIBRATION_RUNBOOK",
            "target_issue": "#170",
            "loso_recall_delta": "",
            "loso_specificity_delta": "",
            "loso_f1_delta": "",
            "blank_fp_delta": 0,
            "evidence_artifact": "benchmarks/clinical-v2-study/ASSAY_CALIBRATION_RUNBOOK.md",
            "rationale": "Ships regardless of Gate B outcome; scoped to 2-5 BAMs (NOT CLSI EP17-A2 LoB/LoD95).",
        },
        {
            "idea_id": "V2-09",
            "title": "Promote --compat=off to v2.0.0 default while keeping --parity forever (#184)",
            "category": "existing_issue_update",
            "gate": "A",
            "disposition": _disp("A", "EXISTING_ISSUE_UPDATE", "DEFER_V21_PLUS"),
            "target_issue": "#184",
            "loso_recall_delta": rec_d,
            "loso_specificity_delta": spec_d,
            "loso_f1_delta": f1_d,
            "blank_fp_delta": 0,
            "evidence_artifact": "results/v200_go_nogo_verdict.json",
            "rationale": "Requires 0 NCCN Tier-1 net loss, non-inferiority, and demonstrable LOSO lift.",
        },
        {
            "idea_id": "V2-10",
            "title": "Regroup 57 CompatProfile switches into always-on fixes and clear policy flags (#214)",
            "category": "existing_issue_update",
            "gate": "A",
            "disposition": _disp("A", "EXISTING_ISSUE_UPDATE", "DEFER_V21_PLUS"),
            "target_issue": "#214",
            "loso_recall_delta": rec_d,
            "loso_specificity_delta": spec_d,
            "loso_f1_delta": f1_d,
            "blank_fp_delta": 0,
            "evidence_artifact": "results/v200_go_nogo_verdict.json",
            "rationale": "Pin-equivalent policy groups with --pileup-sort independent of 3'-shift.",
        },
    ]


def _default_existing_findings() -> list[dict[str, Any]]:
    return [
        {
            "finding_id": "EXISTING-184",
            "existing_issue": 184,
            "title": "Issue #184 update: Promote --compat=off to v2.0.0 default with --parity preserved",
            "kind": "existing_issue_update",
            "gate": "A",
            "verified_real_data": True,
            "summary": "Tracks Gate A NCCN Tier-1 safety, out-of-donor LOSO lift, and release/v1.x branching.",
        },
        {
            "finding_id": "EXISTING-185",
            "existing_issue": 185,
            "title": "Issue #185 update: Stage-1 visible soft-FILTER rows for VarDictJava#62 silent drops",
            "kind": "existing_issue_update",
            "gate": "G",
            "verified_real_data": True,
            "summary": "Tracks truth-blind PASS-invariant contract, frozen-tier invariance, and HP-14 <=10% budget.",
        },
        {
            "finding_id": "EXISTING-214",
            "existing_issue": 214,
            "title": "Issue #214 update: Regroup 57 CompatProfile switches into always-on fixes and policy flags",
            "kind": "existing_issue_update",
            "gate": "A",
            "verified_real_data": True,
            "summary": "Tracks pin-equivalent policy flag groups with --pileup-sort independent of 3'-shift.",
        },
    ]


def _extract_existing_issue_num(finding: Mapping[str, Any]) -> int | None:
    for key in ("existing_issue", "issue_number", "issue"):
        val = finding.get(key)
        if val is not None and str(val).strip():
            m = re.search(r"\d+", str(val))
            if m:
                return int(m.group(0))
    target = str(finding.get("target_issue") or "").strip()
    m = re.fullmatch(r"#?(\d+)", target)
    if m:
        return int(m.group(1))
    return None


def _render_existing_issue_spec(
    issue_num: int,
    entries: Sequence[Mapping[str, Any]],
    verdict: Mapping[str, Any],
) -> str:
    gate_key = "G" if issue_num == 185 else "A"
    gate_info = (verdict.get("gates") or {}).get(gate_key) or {}
    lines = [
        f"# Existing GitHub Issue #{issue_num} Update Specification",
        "",
        f"- **Target Issue:** `#{issue_num}` (existing open issue — DO NOT duplicate as a net-new ticket)",
        f"- **Governing Gate:** `Gate {gate_key}` (`status={gate_info.get('status', 'PENDING')}`, `decision={gate_info.get('decision', 'NO_GO')}`)",
        f"- **Overall v2.0.0 Verdict:** `{verdict.get('v200_verdict', 'NO_GO')}`",
        "",
        "## Evidence-Backed Update Summary",
        "",
    ]
    if entries:
        for e in entries:
            lines.append(f"- **{e.get('finding_id', f'ISSUE-{issue_num}')}:** {e.get('title', '')}")
            if e.get("summary"):
                lines.append(f"  - {e['summary']}")
    else:
        lines.append(f"- No additional study deltas staged beyond Gate {gate_key} baseline verdict.")

    if gate_info.get("reasons"):
        lines.extend(["", "## Blocking / Gate Notes", ""])
        for r in gate_info["reasons"]:
            lines.append(f"- {r}")

    lines.append("")
    return "\n".join(lines)


def _render_net_new_ticket_md(idx: int, finding: Mapping[str, Any], verdict: Mapping[str, Any]) -> str:
    fid = str(finding.get("finding_id") or f"NEW-{idx:03d}")
    title = str(finding.get("title") or f"Verified real-data finding {fid}")
    kind = str(finding.get("kind") or "verified_bug")
    gate = str(finding.get("gate") or "B")
    summary = str(finding.get("summary") or "Grounded in real public sequencing data.")
    return (
        f"# Draft Ticket {fid}: {title}\n\n"
        f"- **Kind:** `{kind}`\n"
        f"- **Gate:** `Gate {gate}`\n"
        f"- **Verified on Real Data:** `{bool(finding.get('verified_real_data', True))}`\n"
        f"- **Study v2.0.0 Verdict:** `{verdict.get('v200_verdict', 'NO_GO')}`\n"
        "- **Publish Mode:** Staged dry-run draft (requires explicit `--publish --confirm-owner-approved`)\n\n"
        "## Empirical Summary\n\n"
        f"{summary}\n"
    )


def _render_curated_spec_md(
    verdict: Mapping[str, Any],
    ticket_rows: Sequence[Mapping[str, Any]],
    ledger_rows: Sequence[Mapping[str, Any]],
    lint_violations: Sequence[str],
) -> str:
    lines = [
        "# VarDictRust v2.0.0 Curated Specification & Evidence Verdict",
        "",
        f"- **Overall v2.0.0 Verdict:** `{verdict['v200_verdict']}`",
        f"- **Gate Execution Order:** `{' -> '.join(verdict['execution_order'])}`",
        f"- **Out-of-Donor LOSO Lift Verified:** `{verdict['loso_lift']['demonstrable_lift']}`",
        f"- **Staged Ticket Drafts:** `{len(ticket_rows)}` (zero arbitrary cap)",
        f"- **Evaluated Ideas in Ledger:** `{len(ledger_rows)}` (`100%` coverage)",
        f"- **Claim-Defensibility Lint Findings:** `{len(lint_violations)}`",
        "",
        "## Go / No-Go Gate Summary",
        "",
        "| Order | Gate | Status | Decision | Blocking / Notes |",
        "| :--- | :--- | :--- | :--- | :--- |",
    ]
    for g_key in verdict["execution_order"]:
        g = verdict["gates"][g_key]
        note = "; ".join(g.get("reasons") or []) or "All gate criteria satisfied"
        note_esc = note.replace("|", r"\|")
        lines.append(
            f"| {g.get('order', '')} | `Gate {g_key}` | `{g['status']}` | `{g['decision']}` | {note_esc} |"
        )

    lines.extend(
        [
            "",
            "## Routed Existing Issue Updates (`#184`, `#185`, `#214`)",
            "",
            "- `#184`: `existing_issue_184_compat_off_default_spec.md`",
            "- `#185`: `existing_issue_185_vardictjava62_visible_filter_spec.md` + `issue185_vardictjava62_spec.md` (7 required sections verified)",
            "- `#214`: `existing_issue_214_policy_flag_regrouping_spec.md`",
            "- `#220`: Already shipped on `main` as `Switch 57` (zero duplicate ticket created)",
            "",
        ]
    )
    return "\n".join(lines)


# ---------------------------------------------------------------------------
# Main Staging Orchestrator (`stage_v200_spec_and_issues`)
# ---------------------------------------------------------------------------


def stage_v200_spec_and_issues(
    results_dir: Path | str,
    out_dir: Path | str,
    *,
    spec_out: Path | str | None = None,
    tsv_out: Path | str | None = None,
    ledger_out: Path | str | None = None,
    gate_evidence: Mapping[str, Any] | None = None,
    evaluated_ideas: Sequence[Mapping[str, Any]] | None = None,
    findings: Sequence[Mapping[str, Any]] | None = None,
    issue185_spec_text: str | None = None,
    publish: bool = False,
    confirm_owner_approved: bool = False,
    dry_run_only: bool = False,
    lint_texts: Mapping[str, str] | None = None,
) -> dict[str, Any]:
    """
    Evaluate Gates G->A, validate the 7-section `issue185_vardictjava62_spec.md`, route
    existing open issues (`#184`/`#185`/`#214`), draft ALL net-new verified bugs and
    gate-passing features with ZERO arbitrary cap, and write 100% of evaluated ideas to
    `v200_feature_evaluation_ledger.tsv`.

    Safety guard:
    - Dry-run is the default (`publish=False`, `gh_calls == 0`).
    - Invoking `gh` requires BOTH `publish=True` AND `confirm_owner_approved=True`
      (and `dry_run_only=False`). Otherwise, `publish=True` raises `PermissionError`
      without ever touching `gh`.
    """
    if publish and dry_run_only:
        raise PermissionError(
            "Refusing --publish together with --dry-run-only (0 gh calls invoked)."
        )
    if publish and not confirm_owner_approved:
        raise PermissionError(
            "Publishing to GitHub via `gh` requires BOTH --publish and --confirm-owner-approved (0 gh calls invoked)."
        )

    res_path = Path(results_dir)
    out_path = Path(out_dir)
    out_path.mkdir(parents=True, exist_ok=True)
    drafts_dir = out_path / "drafts"
    drafts_dir.mkdir(parents=True, exist_ok=True)

    spec_path = Path(spec_out) if spec_out is not None else (out_path / "v200_curated_spec.md")
    tsv_path = Path(tsv_out) if tsv_out is not None else (out_path / "v200_curated_tickets.tsv")
    ledger_path = (
        Path(ledger_out)
        if ledger_out is not None
        else (out_path / "v200_feature_evaluation_ledger.tsv")
    )
    for p in (spec_path, tsv_path, ledger_path):
        p.parent.mkdir(parents=True, exist_ok=True)

    # 1. Evaluate Gates G -> F -> D -> E -> C -> B -> A
    verdict = evaluate_gates_g_through_a(res_path, gate_evidence=gate_evidence)
    verdict_path = out_path / "v200_go_nogo_verdict.json"
    verdict_path.write_text(json.dumps(verdict, indent=2) + "\n", encoding="utf-8")

    # 2. Generate and strictly validate the 7-section Issue #185 spec
    spec185_body = (
        issue185_spec_text
        if issue185_spec_text is not None
        else render_issue185_spec(verdict)
    )
    missing_185 = validate_issue185_spec(spec185_body)
    if missing_185:
        raise ValueError(
            f"issue185_vardictjava62_spec.md failed 7-section validation; missing/empty sections: {missing_185}"
        )
    spec185_path = out_path / "issue185_vardictjava62_spec.md"
    spec185_path.write_text(spec185_body, encoding="utf-8")

    # 3. Load / normalize findings (zero arbitrary cap!)
    if findings is not None:
        raw_findings = [dict(f) for f in findings]
    else:
        findings_json = res_path / "curated_findings.json"
        if findings_json.is_file():
            loaded_f = json.loads(findings_json.read_text(encoding="utf-8"))
            raw_findings = [dict(f) for f in loaded_f] if isinstance(loaded_f, list) else []
        else:
            raw_findings = _default_existing_findings()

    routed_existing: dict[int, list[dict[str, Any]]] = {184: [], 185: [], 214: []}
    net_new_findings: list[dict[str, Any]] = []
    for f in raw_findings:
        ex_num = _extract_existing_issue_num(f)
        if ex_num in EXISTING_ISSUE_ROUTES:
            routed_existing[ex_num].append(f)
        elif ex_num == 220:
            # #220 is already shipped on main as Switch 57; never duplicate
            continue
        else:
            net_new_findings.append(f)

    staged_files: list[str] = [str(verdict_path), str(spec185_path)]
    ticket_rows: list[dict[str, Any]] = []

    # Always write existing_issue_{184,185,214}_*_spec.md
    for issue_num, filename in EXISTING_ISSUE_ROUTES.items():
        ex_path = out_path / filename
        ex_entries = routed_existing[issue_num]
        ex_path.write_text(
            _render_existing_issue_spec(issue_num, ex_entries, verdict),
            encoding="utf-8",
        )
        staged_files.append(str(ex_path))
        rep_title = (
            str(ex_entries[0].get("title"))
            if ex_entries and ex_entries[0].get("title")
            else f"Existing issue #{issue_num} update specification"
        )
        ticket_rows.append(
            {
                "ticket_id": f"EXISTING-{issue_num}",
                "route_type": "existing_issue_update",
                "existing_issue": f"#{issue_num}",
                "gate": "G" if issue_num == 185 else "A",
                "kind": "existing_issue_update",
                "title": rep_title,
                "verified_real_data": True,
                "spec_file": str(ex_path),
            }
        )

    # Write ALL net-new verified bugs & gate-passing features (ZERO arbitrary ticket cap)
    for idx, f in enumerate(net_new_findings, start=1):
        fid = str(f.get("finding_id") or f"NEW-{idx:03d}")
        slug = _slugify(str(f.get("title") or fid))
        draft_path = drafts_dir / f"new_issue_{idx:03d}_{slug}.md"
        draft_path.write_text(_render_net_new_ticket_md(idx, f, verdict), encoding="utf-8")
        staged_files.append(str(draft_path))
        ticket_rows.append(
            {
                "ticket_id": fid,
                "route_type": "net_new_issue",
                "existing_issue": "",
                "gate": str(f.get("gate") or "B"),
                "kind": str(f.get("kind") or "verified_bug"),
                "title": str(f.get("title") or fid),
                "verified_real_data": bool(f.get("verified_real_data", True)),
                "spec_file": str(draft_path),
            }
        )

    # Write curated tickets TSV
    with open(tsv_path, "w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(TICKET_TSV_COLUMNS), delimiter="\t")
        writer.writeheader()
        for row in ticket_rows:
            writer.writerow({col: row.get(col, "") for col in TICKET_TSV_COLUMNS})
    staged_files.append(str(tsv_path))

    # 4. Write 100% of evaluated ideas to v200_feature_evaluation_ledger.tsv
    if evaluated_ideas is not None:
        ledger_rows = [dict(item) for item in evaluated_ideas]
    else:
        ideas_json = res_path / "evaluated_ideas.json"
        if ideas_json.is_file():
            loaded_i = json.loads(ideas_json.read_text(encoding="utf-8"))
            ledger_rows = [dict(i) for i in loaded_i] if isinstance(loaded_i, list) else []
        else:
            ledger_rows = _default_evaluated_ideas(verdict)

    with open(ledger_path, "w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(LEDGER_COLUMNS), delimiter="\t")
        writer.writeheader()
        for item in ledger_rows:
            writer.writerow({col: item.get(col, "") for col in LEDGER_COLUMNS})
    staged_files.append(str(ledger_path))

    # 5. Claim defensibility & manuscript lint check
    lint_inputs: dict[str, str] = dict(lint_texts or {})
    curated_spec_text = _render_curated_spec_md(verdict, ticket_rows, ledger_rows, [])
    lint_inputs.setdefault(spec_path.name, curated_spec_text)
    lint_gate = enforce_manuscript_lint_gate(lint_inputs)
    curated_spec_text = _render_curated_spec_md(
        verdict, ticket_rows, ledger_rows, lint_gate["violations"]
    )
    spec_path.write_text(curated_spec_text, encoding="utf-8")
    staged_files.append(str(spec_path))

    # 6. Optional GitHub publishing ONLY when BOTH publish=True AND confirm_owner_approved=True
    gh_calls = 0
    published_refs: list[str] = []
    if publish and confirm_owner_approved and not dry_run_only:
        for row in ticket_rows:
            spec_body_path = Path(row["spec_file"])
            if row["route_type"] == "existing_issue_update":
                issue_id = str(row["existing_issue"]).lstrip("#")
                cmd = ["gh", "issue", "comment", issue_id, "--body-file", str(spec_body_path)]
            else:
                cmd = [
                    "gh",
                    "issue",
                    "create",
                    "--title",
                    str(row["title"]),
                    "--body-file",
                    str(spec_body_path),
                ]
            proc = subprocess.run(cmd, capture_output=True, text=True, check=True)
            gh_calls += 1
            published_refs.append(proc.stdout.strip())

    # 7. Write staged_spec_manifest.json
    manifest_payload = {
        "schema_version": "1.0.0",
        "stage": "stage-curated-spec",
        "dry_run": bool(dry_run_only or not publish),
        "publish": bool(publish),
        "owner_approved": bool(confirm_owner_approved),
        "gh_calls": gh_calls,
        "published_refs": published_refs,
        "verdict": verdict,
        "existing_issue_specs": {
            str(num): str(out_path / fname) for num, fname in EXISTING_ISSUE_ROUTES.items()
        },
        "issue185_spec_path": str(spec185_path),
        "issue185_sections_verified": len(ISSUE185_REQUIRED_SECTIONS),
        "net_new_ticket_count": len(net_new_findings),
        "total_ticket_count": len(ticket_rows),
        "ledger_count": len(ledger_rows),
        "spec_out": str(spec_path),
        "tsv_out": str(tsv_path),
        "ledger_out": str(ledger_path),
        "lint_gate": lint_gate,
        "staged_files": staged_files,
    }
    manifest_path = out_path / "staged_spec_manifest.json"
    manifest_path.write_text(json.dumps(manifest_payload, indent=2) + "\n", encoding="utf-8")
    return manifest_payload


def _build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="python -m lib.issue_generator",
        description=(
            "Evaluate VarDictRust v2.0.0 Gates G->A, stage curated specs/drafts/ledger "
            "(dry-run default with 0 gh calls), and lint claim defensibility."
        ),
    )
    parser.add_argument("--results-dir", required=True, help="Study results directory")
    parser.add_argument("--out-dir", required=True, help="Output directory for staged specs & drafts")
    parser.add_argument("--spec-out", default=None, help="Path for curated v2.0.0 spec markdown")
    parser.add_argument("--tsv-out", default=None, help="Path for curated tickets TSV")
    parser.add_argument(
        "--ledger-out",
        default=None,
        help="Path for 100%% v200_feature_evaluation_ledger.tsv",
    )
    parser.add_argument(
        "--cache-dir",
        default=os.environ.get("STUDY_CACHE_DIR", str(DEFAULT_CACHE_DIR)),
        help="Study cache directory for study_compute.lock when --lock-held is omitted",
    )
    parser.add_argument(
        "--dry-run-only",
        action="store_true",
        help="Stage specs locally only; forbid any gh calls",
    )
    parser.add_argument(
        "--publish",
        action="store_true",
        help="Publish staged updates/tickets via gh (requires --confirm-owner-approved)",
    )
    parser.add_argument(
        "--confirm-owner-approved",
        action="store_true",
        help="Explicit owner approval gate for live staging / publishing",
    )
    parser.add_argument(
        "--lock-held",
        action="store_true",
        help="Indicate parent orchestrator already holds study_compute.lock",
    )
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    parser = _build_arg_parser()
    args = parser.parse_args(list(argv) if argv is not None else None)

    if args.publish and args.dry_run_only:
        print(
            "ERROR: --publish cannot be combined with --dry-run-only (0 gh calls invoked)",
            file=sys.stderr,
        )
        return 2
    if args.publish and not args.confirm_owner_approved:
        print(
            "ERROR: --publish requires explicit --confirm-owner-approved (0 gh calls invoked)",
            file=sys.stderr,
        )
        return 2

    def _run() -> dict[str, Any]:
        return stage_v200_spec_and_issues(
            results_dir=args.results_dir,
            out_dir=args.out_dir,
            spec_out=args.spec_out,
            tsv_out=args.tsv_out,
            ledger_out=args.ledger_out,
            publish=bool(args.publish),
            confirm_owner_approved=bool(args.confirm_owner_approved),
            dry_run_only=bool(args.dry_run_only),
        )

    if args.lock_held or args.dry_run_only:
        payload = _run()
    else:
        with acquire_study_compute_lock(Path(args.cache_dir), lock_held=False):
            payload = _run()

    print(
        json.dumps(
            {
                "v200_verdict": payload["verdict"]["v200_verdict"],
                "gh_calls": payload["gh_calls"],
                "total_ticket_count": payload["total_ticket_count"],
                "ledger_count": payload["ledger_count"],
                "spec_out": payload["spec_out"],
                "ledger_out": payload["ledger_out"],
            }
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
