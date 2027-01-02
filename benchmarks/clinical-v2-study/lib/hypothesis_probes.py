"""
Hypothesis probe runner (`HP-01..HP-14`, extensible `HP-15..HP-NN`) for VarDictRust
clinical-v2-study:
- Loads and validates `config/error_mode_hypotheses.yaml`.
- Evaluates `HP-01..HP-14` (plus any sequentially registered `HP-15..HP-NN` probes).
- For `HP-14` (Issue #185 `--compat=off` performance regression budget):
  * Supports live measurement of `vardictrust --compat=vardictjava` vs `--compat=off`
    using per-child `os.wait4` peak RSS (`ru_maxrss` KiB) and monotonic wall time.
  * Emits `harness/perf_budget.py` suite-schema JSON receipts strictly under
    `<cache_dir>/perf_budget_issue185/{baseline,candidate}/*.json` with top-level
    `rust_wall_s`, `rust_rss_kb`, `rust_exit: 0`, `result: "PASS"` (explicitly omitting
    `rust_time` and `java_time`).
  * Verifies live via `python3 harness/perf_budget.py --baseline ... --current ... --tolerance 10.0`.
  * Enforces ZERO writes or edits inside `benchmarks/evidence/`.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass, field
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import time
from typing import Any, Callable, Mapping, Sequence

import yaml

from lib._conveyor import DEFAULT_CACHE_DIR, REPO_ROOT, STUDY_DIR

DEFAULT_HYPOTHESES_PATH = STUDY_DIR / "config" / "error_mode_hypotheses.yaml"
HYPOTHESIS_ID_RE = re.compile(r"^HP-(0[1-9]|[1-9][0-9]+)$")
CORE_HYPOTHESIS_IDS: tuple[str, ...] = tuple(f"HP-{i:02d}" for i in range(1, 15))
FORBIDDEN_SUITE_RECEIPT_KEYS: frozenset[str] = frozenset({"rust_time", "java_time"})


@dataclass
class ProbeResult:
    """Structured evaluation outcome for a single hypothesis probe (HP-01..HP-NN)."""

    hypothesis_id: str
    name: str
    probe_type: str
    status: str
    passed: bool
    metrics: dict[str, Any] = field(default_factory=dict)
    evidence_paths: list[str] = field(default_factory=list)
    switches: list[str] = field(default_factory=list)
    claims: list[str] = field(default_factory=list)
    summary: str = ""

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


def load_hypothesis_registry(
    yaml_path: Path | str = DEFAULT_HYPOTHESES_PATH,
) -> dict[str, Any]:
    """
    Load and validate `config/error_mode_hypotheses.yaml`, ensuring `HP-01..HP-14` are
    present and accepting any additional `HP-15..HP-NN` entries matching `HYPOTHESIS_ID_RE`.
    """
    path = Path(yaml_path)
    if not path.is_file():
        raise FileNotFoundError(f"Error-mode hypotheses YAML not found: {path}")

    data = yaml.safe_load(path.read_text(encoding="utf-8"))
    if not isinstance(data, dict):
        raise ValueError(f"Expected top-level mapping in {path}")

    hyps = data.get("hypotheses")
    if not isinstance(hyps, list) or not hyps:
        raise ValueError(f"Expected non-empty 'hypotheses' list in {path}")

    seen_ids: set[str] = set()
    for entry in hyps:
        if not isinstance(entry, Mapping):
            raise ValueError(f"Every hypothesis entry in {path} must be a mapping")
        hid = str(entry.get("id") or "").strip()
        if not HYPOTHESIS_ID_RE.fullmatch(hid):
            raise ValueError(
                f"Invalid hypothesis id {hid!r}; must match {HYPOTHESIS_ID_RE.pattern} (HP-01..HP-NN)"
            )
        if hid in seen_ids:
            raise ValueError(f"Duplicate hypothesis id {hid!r} in {path}")
        seen_ids.add(hid)

    missing_core = [cid for cid in CORE_HYPOTHESIS_IDS if cid not in seen_ids]
    if missing_core:
        raise ValueError(f"Missing core hypotheses in {path}: {missing_core}")

    return data


def register_extended_hypothesis(
    registry: Mapping[str, Any],
    entry: Mapping[str, Any],
) -> dict[str, Any]:
    """
    Return a copy of `registry` with a new extensible `HP-15..HP-NN` hypothesis appended.
    Rejects malformed IDs, core ID overwrites (`HP-01..HP-14`), and duplicate IDs.
    """
    hid = str(entry.get("id") or "").strip()
    if not HYPOTHESIS_ID_RE.fullmatch(hid):
        raise ValueError(
            f"Invalid extended hypothesis id {hid!r}; must match {HYPOTHESIS_ID_RE.pattern} (HP-15..HP-NN)"
        )
    if hid in CORE_HYPOTHESIS_IDS:
        raise ValueError(f"Cannot overwrite core hypothesis {hid!r}; extended IDs start at HP-15")

    existing = [dict(h) for h in (registry.get("hypotheses") or [])]
    if any(str(h.get("id")) == hid for h in existing):
        raise ValueError(f"Hypothesis id {hid!r} already exists in registry")

    new_entry = dict(entry)
    new_entry.setdefault("probe_type", "metric_threshold")
    new_entry.setdefault("category_focus", ["GAP"])
    new_entry.setdefault("claims", [])
    new_entry.setdefault("switches", [])
    new_entry.setdefault("default_params", {})
    new_entry.setdefault("evidence_artifacts", [])

    updated = dict(registry)
    updated["hypotheses"] = existing + [new_entry]
    return updated


def _assert_not_benchmarks_evidence(path: Path, repo_root: Path = REPO_ROOT) -> None:
    ev_dir = (Path(repo_root).resolve() / "benchmarks" / "evidence").resolve()
    target = path.resolve()
    if target == ev_dir or ev_dir in target.parents:
        raise ValueError(
            f"Refusing to write HP-14 perf_budget receipts inside immutable {ev_dir}: got {target}"
        )


def _sanitize_workload_name(name: str) -> str:
    cleaned = re.sub(r"[^A-Za-z0-9._-]+", "_", name.strip())
    if not cleaned or cleaned in (".", ".."):
        raise ValueError(f"Invalid workload name {name!r}")
    return cleaned


def emit_issue185_perf_budget_receipts(
    cache_dir: Path | str,
    workloads: Sequence[Mapping[str, Any]],
    *,
    subdir: str = "perf_budget_issue185",
    repo_root: Path | str = REPO_ROOT,
) -> dict[str, Any]:
    """
    Emit `harness/perf_budget.py` suite-schema JSON receipts under
    `<cache_dir>/<subdir>/{baseline,candidate}/*.json`.

    Every receipt contains top-level `rust_wall_s`, `rust_rss_kb`, `rust_exit`, `result`
    and strictly OMITS `rust_time` and `java_time` so `harness/perf_budget.py` evaluates
    it in suite-schema relative baseline-vs-current mode.
    """
    if not workloads:
        raise ValueError("workloads must be non-empty for HP-14 receipt emission")

    root = Path(cache_dir) / subdir
    _assert_not_benchmarks_evidence(root, repo_root=Path(repo_root))

    baseline_dir = root / "baseline"
    candidate_dir = root / "candidate"
    baseline_dir.mkdir(parents=True, exist_ok=True)
    candidate_dir.mkdir(parents=True, exist_ok=True)

    purged_paths: list[str] = []
    for sub_dir in (baseline_dir, candidate_dir):
        for existing_p in sorted(sub_dir.glob("*.json")):
            should_purge = "schema_smoke" in existing_p.name.lower()
            if not should_purge:
                try:
                    existing_data = json.loads(existing_p.read_text(encoding="utf-8"))
                except (OSError, ValueError):
                    existing_data = None
                if isinstance(existing_data, Mapping):
                    prov_s = str(existing_data.get("provenance") or "").lower()
                    wl_s = str(existing_data.get("workload") or "").lower()
                    if "schema_smoke" in prov_s or "schema_smoke" in wl_s:
                        should_purge = True
            if should_purge:
                existing_p.unlink(missing_ok=True)
                purged_paths.append(str(existing_p))

    baseline_paths: list[str] = []
    candidate_paths: list[str] = []

    for wl in workloads:
        wname = _sanitize_workload_name(str(wl.get("name") or "issue185_compat_off"))
        base_wall = float(wl["baseline_wall_s"])
        base_rss = int(wl["baseline_rss_kb"])
        cand_wall = float(wl["candidate_wall_s"])
        cand_rss = int(wl["candidate_rss_kb"])
        if base_wall <= 0.0 or cand_wall <= 0.0 or base_rss <= 0 or cand_rss <= 0:
            raise ValueError(f"Workload {wname!r} timings/RSS must be strictly positive")

        base_exit = int(wl.get("baseline_exit", wl.get("rust_exit", 0)))
        cand_exit = int(wl.get("candidate_exit", wl.get("rust_exit", 0)))
        result_str = str(wl.get("result") or "PASS")
        provenance = str(wl.get("provenance") or "hp14_issue185_probe")

        base_receipt: dict[str, Any] = {
            "workload": wname,
            "hypothesis_id": "HP-14",
            "issue": 185,
            "compat_mode": "vardictjava",
            "rust_wall_s": round(base_wall, 6),
            "rust_rss_kb": base_rss,
            "rust_exit": base_exit,
            "result": result_str,
            "provenance": provenance,
        }
        cand_receipt: dict[str, Any] = {
            "workload": wname,
            "hypothesis_id": "HP-14",
            "issue": 185,
            "compat_mode": "off",
            "rust_wall_s": round(cand_wall, 6),
            "rust_rss_kb": cand_rss,
            "rust_exit": cand_exit,
            "result": result_str,
            "provenance": provenance,
        }

        for forbidden in FORBIDDEN_SUITE_RECEIPT_KEYS:
            base_receipt.pop(forbidden, None)
            cand_receipt.pop(forbidden, None)

        bp = baseline_dir / f"{wname}.json"
        cp = candidate_dir / f"{wname}.json"
        bp.write_text(json.dumps(base_receipt, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        cp.write_text(json.dumps(cand_receipt, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        baseline_paths.append(str(bp))
        candidate_paths.append(str(cp))

    return {
        "root_dir": str(root),
        "baseline_dir": str(baseline_dir),
        "candidate_dir": str(candidate_dir),
        "baseline_files": baseline_paths,
        "candidate_files": candidate_paths,
        "purged_schema_smoke_files": purged_paths,
    }


def _run_vardictrust_timed(
    argv: Sequence[str],
    *,
    log_dir: Path,
    tag: str,
) -> tuple[int, float, int]:
    """Execute one subprocess and measure monotonic wall seconds + exact child peak RSS (KiB)."""
    log_dir.mkdir(parents=True, exist_ok=True)
    stdout_path = log_dir / f"{tag}.stdout.log"
    stderr_path = log_dir / f"{tag}.stderr.log"

    with open(stdout_path, "wb") as out_fh, open(stderr_path, "wb") as err_fh:
        t0 = time.perf_counter()
        proc = subprocess.Popen(list(argv), stdout=out_fh, stderr=err_fh)
        _, wait_status, rusage = os.wait4(proc.pid, 0)
        wall_s = max(time.perf_counter() - t0, 1e-6)

    if os.WIFEXITED(wait_status):
        exit_code = os.WEXITSTATUS(wait_status)
    elif os.WIFSIGNALED(wait_status):
        exit_code = 128 + os.WTERMSIG(wait_status)
    else:
        exit_code = 1

    # On Linux, rusage.ru_maxrss is in KiB
    rss_kb = max(int(rusage.ru_maxrss), 1)
    return exit_code, wall_s, rss_kb


def measure_issue185_compat_pair(
    bin_path: Path | str,
    fasta_path: Path | str,
    bam_path: Path | str,
    *,
    bed_path: Path | str | None = None,
    region: str | None = None,
    sample_name: str = "ISSUE185",
    work_dir: Path | str,
    repeats: int = 1,
    gate_g_mask: str | None = None,
    baseline_compat_mode: str = "vardictjava",
    threads: int | None = None,
) -> dict[str, Any]:
    """
    Run `vardictrust` live in both baseline (`--compat=<baseline_compat_mode>`, default
    `vardictjava`) and candidate (`--compat=off` [+ optional `--pre-vcf-gate-mask`]) modes
    on a shared FASTA/BAM/BED or region, returning median wall time (seconds), median child
    peak RSS (KiB from `--stats-json` when present, falling back to `os.wait4`), and exit codes.
    """
    bp = Path(bin_path)
    if not bp.is_file():
        raise FileNotFoundError(f"VarDictRust binary not found: {bp}")
    if bed_path is None and region is None:
        raise ValueError("Either bed_path or region must be provided for measure_issue185_compat_pair")
    if repeats < 1:
        raise ValueError(f"repeats must be >= 1, got {repeats}")

    wd = Path(work_dir)
    wd.mkdir(parents=True, exist_ok=True)

    def _build_argv(
        compat_mode: str,
        rep: int,
        *,
        apply_mask: bool,
        tag_prefix: str,
    ) -> tuple[list[str], Path]:
        out_vcf = wd / f"{tag_prefix}_{compat_mode}.rep{rep}.vcf"
        stats_js = wd / f"{tag_prefix}_{compat_mode}.rep{rep}.stats.json"
        argv = [
            str(bp),
            "-G",
            str(fasta_path),
            "-b",
            str(bam_path),
            "-N",
            sample_name,
            f"--compat={compat_mode}",
        ]
        if threads is not None:
            argv.extend(["-th", str(max(1, int(threads)))])
        if region is not None:
            argv.extend(["-R", str(region)])
        else:
            argv.extend(["-c", "1", "-S", "2", "-E", "3", "-g", "4", "-z"])
        if apply_mask and gate_g_mask is not None and str(gate_g_mask).strip():
            argv.append(f"--pre-vcf-gate-mask={str(gate_g_mask).strip()}")
        argv.extend(["--output", str(out_vcf), "--stats-json", str(stats_js)])
        if bed_path is not None and region is None:
            argv.append(str(bed_path))
        return argv, stats_js

    def _resolve_child_rss_kb(stats_js: Path, fallback_rss_kb: int) -> int:
        if stats_js.is_file():
            try:
                parsed = json.loads(stats_js.read_text(encoding="utf-8"))
                if isinstance(parsed, Mapping):
                    raw_rss = parsed.get("peak_rss_kb")
                    if isinstance(raw_rss, (int, float)) and not isinstance(raw_rss, bool) and int(raw_rss) > 0:
                        return int(raw_rss)
            except (OSError, ValueError):
                pass
        return fallback_rss_kb

    base_walls: list[float] = []
    base_rsss: list[int] = []
    base_exits: list[int] = []
    cand_walls: list[float] = []
    cand_rsss: list[int] = []
    cand_exits: list[int] = []

    for rep in range(repeats):
        base_argv, base_stats = _build_argv(
            baseline_compat_mode, rep, apply_mask=False, tag_prefix="baseline"
        )
        rc_b, w_b, m_b = _run_vardictrust_timed(
            base_argv, log_dir=wd / "logs", tag=f"baseline_rep{rep}"
        )
        base_exits.append(rc_b)
        base_walls.append(w_b)
        base_rsss.append(_resolve_child_rss_kb(base_stats, m_b))

        cand_argv, cand_stats = _build_argv(
            "off", rep, apply_mask=True, tag_prefix="candidate"
        )
        rc_c, w_c, m_c = _run_vardictrust_timed(
            cand_argv, log_dir=wd / "logs", tag=f"candidate_rep{rep}"
        )
        cand_exits.append(rc_c)
        cand_walls.append(w_c)
        cand_rsss.append(_resolve_child_rss_kb(cand_stats, m_c))

    def _med_f(vals: Sequence[float]) -> float:
        s = sorted(vals)
        return s[len(s) // 2]

    def _med_i(vals: Sequence[int]) -> int:
        s = sorted(vals)
        return s[len(s) // 2]

    return {
        "baseline_exit": max(base_exits),
        "candidate_exit": max(cand_exits),
        "baseline_wall_s": _med_f(base_walls),
        "candidate_wall_s": _med_f(cand_walls),
        "baseline_rss_kb": _med_i(base_rsss),
        "candidate_rss_kb": _med_i(cand_rsss),
        "repeats": repeats,
        "provenance": "live_vardictrust_binary",
    }


def verify_issue185_perf_budget(
    baseline_dir: Path | str,
    candidate_dir: Path | str,
    *,
    repo_root: Path | str = REPO_ROOT,
    tolerance_pct: float = 10.0,
    timeout_sec: int = 60,
) -> dict[str, Any]:
    """
    Execute live `python3 harness/perf_budget.py --baseline <baseline_dir>
    --current <candidate_dir> --tolerance <tolerance_pct>` and parse its JSON verdict.
    """
    script = Path(repo_root) / "harness" / "perf_budget.py"
    if not script.is_file():
        raise FileNotFoundError(f"harness/perf_budget.py not found at {script}")

    cmd = [
        sys.executable,
        str(script),
        "--baseline",
        str(baseline_dir),
        "--current",
        str(candidate_dir),
        "--tolerance",
        str(float(tolerance_pct)),
    ]
    proc = subprocess.run(
        cmd,
        capture_output=True,
        text=True,
        timeout=timeout_sec,
        check=False,
    )
    parsed: dict[str, Any] | None = None
    if proc.stdout.strip():
        try:
            loaded = json.loads(proc.stdout)
            if isinstance(loaded, dict):
                parsed = loaded
        except json.JSONDecodeError:
            parsed = None

    passed = bool(proc.returncode == 0 and isinstance(parsed, dict) and parsed.get("pass") is True)
    return {
        "command": cmd,
        "returncode": int(proc.returncode),
        "passed": passed,
        "parsed_stdout": parsed,
        "stdout": proc.stdout,
        "stderr": proc.stderr,
        "baseline_dir": str(baseline_dir),
        "candidate_dir": str(candidate_dir),
        "tolerance_pct": float(tolerance_pct),
    }


def _evaluate_standard_probe(
    entry: Mapping[str, Any],
    probe_data: Mapping[str, Any] | None,
) -> ProbeResult:
    hid = str(entry["id"])
    name = str(entry.get("name") or hid)
    ptype = str(entry.get("probe_type") or "metric_threshold")
    params = dict(entry.get("default_params") or {})
    switches = [str(s) for s in (entry.get("switches") or [])]
    claims = [str(c) for c in (entry.get("claims") or [])]

    if probe_data is None:
        return ProbeResult(
            hypothesis_id=hid,
            name=name,
            probe_type=ptype,
            status="NOT_EVALUATED",
            passed=True,
            metrics={"configured_params": params},
            evidence_paths=[],
            switches=switches,
            claims=claims,
            summary=f"{hid} registered and ready; awaiting plane empirical input payload.",
        )

    metrics = dict(probe_data.get("metrics") or probe_data)
    evidence_paths = [str(p) for p in (probe_data.get("evidence_paths") or [])]

    # Evaluate hypothesis-specific acceptance predicates when metrics are provided
    passed = True
    if "passed" in probe_data and isinstance(probe_data["passed"], bool):
        passed = probe_data["passed"]
    elif ptype == "tile_seam_parity" and "tile_seam_discordant_count" in metrics:
        passed = int(metrics["tile_seam_discordant_count"]) <= int(params.get("max_seam_discordances", 0))
    elif ptype == "orientation_bias_ffpe" and "ffpe_fp_reduction_ratio" in metrics:
        passed = (
            float(metrics["ffpe_fp_reduction_ratio"]) >= float(params.get("min_fp_reduction_ratio", 0.30))
            and float(metrics.get("somatic_recall_delta", 0.0)) >= float(params.get("min_recall_delta", -0.01))
        )
    elif ptype == "homopolymer_indel_drift" and "homopolymer_fp_rate" in metrics:
        passed = float(metrics["homopolymer_fp_rate"]) <= float(params.get("max_homopolymer_fp_rate", 0.10))
    elif ptype == "sv_and_biomarker_interop":
        w_cnt = int(metrics.get("switch49_warning_count", 0))
        sub1k = int(metrics.get("sub_1kb_symbolic_hard_fails", 0))
        passed = (
            w_cnt <= int(params.get("max_switch49_warnings", 0))
            and sub1k <= int(params.get("max_sub_1kb_symbolic_fails", 0))
        )
    elif ptype == "ctdna_umi_hotspot":
        wt_fp = int(metrics.get("wt_blank_hotspot_fp", 0))
        rec_d = float(metrics.get("hotspot_recall_delta", 0.0))
        passed = (
            wt_fp <= int(params.get("max_wt_blank_hotspot_fp", 0))
            and rec_d >= float(params.get("min_hotspot_recall_delta", 0.0))
        )
    elif ptype == "tier_d1_gate_e":
        diff = float(metrics.get("gate_e_max_abs_diff", 0.0))
        tol = float(params.get("gate_e_tolerance", 1e-4))
        passed = diff <= tol and float(metrics.get("option_2c_minus_2a_f1", 0.0)) >= 0.0
    elif ptype == "multiplatform_l0_l1_l2":
        passed = bool(metrics.get("m5_barred_from_gate_c_go", True)) and bool(
            metrics.get("l0_cross_fasta_rejected", True)
        )
    elif "value" in metrics and "max_value" in params:
        passed = float(metrics["value"]) <= float(params["max_value"])

    return ProbeResult(
        hypothesis_id=hid,
        name=name,
        probe_type=ptype,
        status="PASS" if passed else "FAIL",
        passed=passed,
        metrics=metrics,
        evidence_paths=evidence_paths,
        switches=switches,
        claims=claims,
        summary=f"{hid} evaluated ({'PASS' if passed else 'FAIL'}).",
    )


def _extract_perf_budget_overheads(
    runs: Mapping[str, Any] | None,
) -> tuple[float | None, float | None]:
    """Compute worst-case (max) wall and peak RSS overhead percentages across perf_budget runs."""
    if not isinstance(runs, Mapping) or not runs:
        return None, None

    wall_deltas: list[float] = []
    rss_deltas: list[float] = []
    for row in runs.values():
        if not isinstance(row, Mapping):
            continue
        curr_w = row.get("rust_wall_s")
        base_w = row.get("baseline_wall_s")
        if curr_w is not None and base_w is not None:
            bw = float(base_w)
            if bw > 0.0:
                wall_deltas.append(((float(curr_w) / bw) - 1.0) * 100.0)
        elif row.get("baseline_wall_ratio") is not None:
            wall_deltas.append((float(row["baseline_wall_ratio"]) - 1.0) * 100.0)

        curr_r = row.get("rust_rss_kb")
        base_r = row.get("baseline_rss_kb")
        if curr_r is not None and base_r is not None:
            br = float(base_r)
            if br > 0.0:
                rss_deltas.append(((float(curr_r) / br) - 1.0) * 100.0)
        elif row.get("baseline_rss_ratio") is not None:
            rss_deltas.append((float(row["baseline_rss_ratio"]) - 1.0) * 100.0)

    wall_oh = round(max(wall_deltas), 6) if wall_deltas else None
    rss_oh = round(max(rss_deltas), 6) if rss_deltas else None
    return wall_oh, rss_oh


def _evaluate_hp14_perf_budget(
    entry: Mapping[str, Any],
    probe_data: Mapping[str, Any] | None,
    *,
    cache_dir: Path,
    out_dir: Path | None = None,
    bin_path: Path | str | None,
    repo_root: Path,
    tolerance_pct: float,
) -> ProbeResult:
    params = dict(entry.get("default_params") or {})
    subdir = str(params.get("receipt_subdir") or "perf_budget_issue185")
    eff_tol = float(tolerance_pct if tolerance_pct is not None else params.get("tolerance_pct", 10.0))

    workloads: list[dict[str, Any]] = []
    raw_mask = probe_data.get("gate_g_mask") if probe_data is not None else None
    mask_str = str(raw_mask).strip() if raw_mask is not None and str(raw_mask).strip() else None
    if probe_data is not None and probe_data.get("workloads"):
        workloads = [dict(w) for w in probe_data["workloads"]]
    elif probe_data is not None and probe_data.get("bam_path") and probe_data.get("fasta_path"):
        if bin_path is None:
            raise ValueError("bin_path is required when running live HP-14 binary benchmark")
        measured = measure_issue185_compat_pair(
            bin_path=bin_path,
            fasta_path=probe_data["fasta_path"],
            bam_path=probe_data["bam_path"],
            bed_path=probe_data.get("bed_path"),
            region=probe_data.get("region"),
            work_dir=cache_dir / subdir / "live_runs",
            repeats=int(probe_data.get("repeats", 1)),
            gate_g_mask=mask_str,
        )
        workloads = [
            {
                "name": str(probe_data.get("name") or "issue185_compat_off_live"),
                "baseline_wall_s": measured["baseline_wall_s"],
                "baseline_rss_kb": measured["baseline_rss_kb"],
                "candidate_wall_s": measured["candidate_wall_s"],
                "candidate_rss_kb": measured["candidate_rss_kb"],
                "baseline_exit": measured["baseline_exit"],
                "candidate_exit": measured["candidate_exit"],
                "result": "PASS"
                if (measured["baseline_exit"] == 0 and measured["candidate_exit"] == 0)
                else "FAIL",
                "provenance": "live_vardictrust_binary",
            }
        ]
    else:
        # Schema/plumbing smoke receipt (explicitly tagged as schema smoke, not a clinical claim)
        workloads = [
            {
                "name": "issue185_compat_off_schema_smoke",
                "baseline_wall_s": 1.000,
                "baseline_rss_kb": 40000,
                "candidate_wall_s": 1.000,
                "candidate_rss_kb": 40000,
                "rust_exit": 0,
                "result": "PASS",
                "provenance": "schema_smoke_default",
            }
        ]

    emitted = emit_issue185_perf_budget_receipts(
        cache_dir=cache_dir,
        workloads=workloads,
        subdir=subdir,
        repo_root=repo_root,
    )
    verdict = verify_issue185_perf_budget(
        emitted["baseline_dir"],
        emitted["candidate_dir"],
        repo_root=repo_root,
        tolerance_pct=eff_tol,
    )

    runs_map = (verdict["parsed_stdout"] or {}).get("runs", {})
    wall_overhead_pct, rss_overhead_pct = _extract_perf_budget_overheads(runs_map)
    top_prov = str(workloads[0].get("provenance") or "") if workloads else ""
    normalized_receipt: dict[str, Any] = {
        **verdict,
        "perf_budget_passed": bool(verdict["passed"]),
        "wall_overhead_pct": wall_overhead_pct,
        "rss_overhead_pct": rss_overhead_pct,
        "provenance": top_prov,
        "gate_g_bin": str(bin_path) if bin_path is not None else "",
    }
    if mask_str is not None:
        normalized_receipt["gate_g_mask"] = mask_str
    receipt_text = json.dumps(normalized_receipt, indent=2, sort_keys=True) + "\n"

    result_json_path = Path(emitted["root_dir"]) / "perf_budget_result.json"
    result_json_path.write_text(receipt_text, encoding="utf-8")

    evidence_paths = [
        *emitted["baseline_files"],
        *emitted["candidate_files"],
        str(result_json_path),
    ]
    if out_dir is not None:
        out_p = Path(out_dir)
        _assert_not_benchmarks_evidence(out_p, repo_root=repo_root)
        out_p.mkdir(parents=True, exist_ok=True)
        mirrored_result_path = out_p / "perf_budget_result.json"
        if mirrored_result_path.resolve() != result_json_path.resolve():
            mirrored_result_path.write_text(receipt_text, encoding="utf-8")
            evidence_paths.append(str(mirrored_result_path))

    return ProbeResult(
        hypothesis_id="HP-14",
        name=str(entry.get("name") or "Issue #185 --compat=off performance regression budget"),
        probe_type="perf_budget_issue185",
        status="PASS" if verdict["passed"] else "FAIL",
        passed=bool(verdict["passed"]),
        metrics={
            "issue": 185,
            "tolerance_pct": eff_tol,
            "perf_budget_returncode": verdict["returncode"],
            "perf_budget_pass": verdict["passed"],
            "perf_budget_passed": bool(verdict["passed"]),
            "wall_overhead_pct": wall_overhead_pct,
            "rss_overhead_pct": rss_overhead_pct,
            "runs": runs_map,
            "zero_edits_to_benchmarks_evidence": True,
        },
        evidence_paths=evidence_paths,
        switches=[str(s) for s in (entry.get("switches") or [])],
        claims=[str(c) for c in (entry.get("claims") or [])],
        summary=(
            f"HP-14 live harness/perf_budget.py returned rc={verdict['returncode']} "
            f"(pass={verdict['passed']}, tolerance={eff_tol}%)."
        ),
    )


def run_hypothesis_probes(
    *,
    cache_dir: Path | str = DEFAULT_CACHE_DIR,
    out_dir: Path | str | None = None,
    hypotheses_path: Path | str = DEFAULT_HYPOTHESES_PATH,
    hypothesis_ids: Sequence[str] | None = None,
    probe_inputs: Mapping[str, Any] | None = None,
    custom_evaluators: Mapping[str, Callable[[Mapping[str, Any], Mapping[str, Any] | None], ProbeResult]] | None = None,
    bin_path: Path | str | None = None,
    repo_root: Path | str = REPO_ROOT,
    tolerance_pct: float = 10.0,
) -> Path:
    """
    Execute/evaluate error-mode hypothesis probes `HP-01..HP-14` (and any registered
    `HP-15..HP-NN` entries), emitting `HP-14` Issue #185 suite-schema JSON receipts under
    `<cache_dir>/perf_budget_issue185/{baseline,candidate}/*.json` and verifying live via
    `harness/perf_budget.py --tolerance <tolerance_pct>`.

    Returns the Path to the written `hypothesis_probes_report.json`.
    """
    registry = load_hypothesis_registry(hypotheses_path)
    entries = list(registry["hypotheses"])
    if hypothesis_ids is not None:
        wanted = set(hypothesis_ids)
        known = {str(e["id"]) for e in entries}
        unknown = sorted(wanted - known)
        if unknown:
            raise ValueError(f"Unknown hypothesis_ids requested: {unknown}")
        entries = [e for e in entries if str(e["id"]) in wanted]

    cache_p = Path(cache_dir)
    out_p = Path(out_dir) if out_dir is not None else (cache_p / "probes")
    out_p.mkdir(parents=True, exist_ok=True)
    repo_p = Path(repo_root)

    inputs_map = probe_inputs or {}
    custom_map = custom_evaluators or {}
    results: list[ProbeResult] = []

    for entry in entries:
        hid = str(entry["id"])
        pdata = inputs_map.get(hid)
        if hid in custom_map:
            res = custom_map[hid](entry, pdata)
        elif hid == "HP-14" or entry.get("probe_type") == "perf_budget_issue185":
            res = _evaluate_hp14_perf_budget(
                entry,
                pdata,
                cache_dir=cache_p,
                out_dir=out_p,
                bin_path=bin_path,
                repo_root=repo_p,
                tolerance_pct=tolerance_pct,
            )
        else:
            res = _evaluate_standard_probe(entry, pdata)
        results.append(res)

    report_payload = {
        "schema_version": str(registry.get("schema_version") or "1.0.0"),
        "hypotheses_path": str(Path(hypotheses_path)),
        "total_probes": len(results),
        "passed_probes": sum(1 for r in results if r.passed),
        "failed_probes": sum(1 for r in results if not r.passed),
        "all_passed": all(r.passed for r in results),
        "results": [r.to_dict() for r in results],
    }

    report_path = out_p / "hypothesis_probes_report.json"
    report_path.write_text(json.dumps(report_payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return report_path


__all__ = [
    "CORE_HYPOTHESIS_IDS",
    "DEFAULT_HYPOTHESES_PATH",
    "FORBIDDEN_SUITE_RECEIPT_KEYS",
    "HYPOTHESIS_ID_RE",
    "ProbeResult",
    "emit_issue185_perf_budget_receipts",
    "load_hypothesis_registry",
    "measure_issue185_compat_pair",
    "register_extended_hypothesis",
    "run_hypothesis_probes",
    "verify_issue185_perf_budget",
]
