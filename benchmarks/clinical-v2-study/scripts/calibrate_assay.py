#!/usr/bin/env python3
"""
Pure-Python Standard-Library End-User Assay Calibration Tool (`scripts/calibrate_assay.py`).

ZERO third-party PyPI imports and ZERO `lib.*` imports (verified by
`harness/tests/test_stdlib_purity.py`).

Scope Banner:
    NOT CLSI EP17-A2 LoB/LoD95 — scoped to 2-5 user control and blank BAM/CRAM files
    for VarDictRust preset selection, operational QC, and exact binomial Clopper-Pearson
    95% confidence intervals (Research Use Only).
"""

from __future__ import annotations

import argparse
import csv
import datetime
import gzip
import json
import math
import os
from pathlib import Path
import shutil
import statistics
import subprocess
import sys
from typing import Any, Sequence

DISCLAIMER_BANNER = (
    "NOT CLSI EP17-A2 LoB/LoD95 — Scoped to 2-5 user control/blank BAMs for "
    "VarDictRust preset selection and exact Clopper-Pearson operational diagnostics only "
    "(Research Use Only; not a clinical diagnostic validation)."
)

DEFAULT_VARDICTRUST_BIN = "/mnt/media_backups/VarDictRust/target/release/vardictrust"
SUPPORTED_PRESETS: tuple[str, ...] = (
    "compat_off_default",
    "wgs",
    "wes",
    "ctdna",
    "amplicon",
    "hifi",
    "ont",
)


# ---------------------------------------------------------------------------
# Pure-Stdlib Log-Space Lentz Incomplete Beta & Exact Clopper-Pearson CIs
# ---------------------------------------------------------------------------


def _betacf_lentz(a: float, b: float, x: float) -> float:
    """
    Evaluate the continued fraction for the regularized incomplete beta function I_x(a, b)
    using Modified Lentz's algorithm (Numerical Recipes §6.4) in IEEE-754 double precision.
    """
    max_iter = 20_000
    eps = 1e-15
    fpmin = 1e-300

    qab = a + b
    qap = a + 1.0
    qam = a - 1.0
    c = 1.0
    d = 1.0 - qab * x / qap
    if abs(d) < fpmin:
        d = fpmin
    d = 1.0 / d
    h = d

    for m in range(1, max_iter + 1):
        m2 = 2 * m
        # Even step
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        if abs(d) < fpmin:
            d = fpmin
        c = 1.0 + aa / c
        if abs(c) < fpmin:
            c = fpmin
        d = 1.0 / d
        h *= d * c

        # Odd step
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        if abs(d) < fpmin:
            d = fpmin
        c = 1.0 + aa / c
        if abs(c) < fpmin:
            c = fpmin
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) <= eps:
            return h

    return h


def regularized_incomplete_beta(x: float, a: float, b: float) -> float:
    """
    Compute regularized incomplete beta function I_x(a, b) in log-space using
    `math.lgamma`, `math.log1p`, and Modified Lentz continued fractions.
    """
    if a <= 0.0 or b <= 0.0:
        raise ValueError(f"Beta parameters must be positive, got a={a}, b={b}")
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0

    # Exact closed-form single-parameter shortcuts
    if a == 1.0:
        return -math.expm1(b * math.log1p(-x))
    if b == 1.0:
        return math.exp(a * math.log(x))

    log_bt = (
        math.lgamma(a + b)
        - math.lgamma(a)
        - math.lgamma(b)
        + a * math.log(x)
        + b * math.log1p(-x)
    )
    bt = math.exp(log_bt) if log_bt > -745.0 else 0.0

    if x < (a + 1.0) / (a + b + 2.0):
        val = bt * _betacf_lentz(a, b, x) / a
    else:
        val = 1.0 - bt * _betacf_lentz(b, a, 1.0 - x) / b

    if val < 0.0:
        return 0.0
    if val > 1.0:
        return 1.0
    return val


def _beta_pdf(x: float, a: float, b: float) -> float:
    if x <= 0.0 or x >= 1.0:
        return 0.0
    log_pdf = (
        math.lgamma(a + b)
        - math.lgamma(a)
        - math.lgamma(b)
        + (a - 1.0) * math.log(x)
        + (b - 1.0) * math.log1p(-x)
    )
    if log_pdf < -745.0:
        return 0.0
    if log_pdf > 700.0:
        return math.exp(700.0)
    return math.exp(log_pdf)


def beta_ppf(p: float, a: float, b: float) -> float:
    """
    Inverse regularized incomplete beta function I_x(a, b) = p via closed forms
    (a == 1 or b == 1) and safeguarded Newton-Raphson with bisection fallback.
    """
    if not (0.0 <= p <= 1.0):
        raise ValueError(f"Probability p must be in [0, 1], got {p}")
    if a <= 0.0 or b <= 0.0:
        raise ValueError(f"Beta parameters must be positive, got a={a}, b={b}")
    if p == 0.0:
        return 0.0
    if p == 1.0:
        return 1.0

    # Closed forms avoid iterative error for boundary Clopper-Pearson cases
    if a == 1.0:
        return -math.expm1(math.log1p(-p) / b)
    if b == 1.0:
        return math.exp(math.log(p) / a)

    lo = 0.0
    hi = 1.0
    # Initial guess near Beta mean (strictly interior to (0, 1))
    x = a / (a + b)
    if x <= lo or x >= hi:
        x = 0.5

    for _ in range(200):
        fx = regularized_incomplete_beta(x, a, b) - p
        if fx < 0.0:
            lo = x
        else:
            hi = x

        tol_x = max(1e-15, 1e-13 * x)
        if abs(fx) <= 1e-14 or (hi - lo) <= tol_x:
            return x

        pdf = _beta_pdf(x, a, b)
        if pdf > 1e-300:
            x_new = x - fx / pdf
            if lo < x_new < hi:
                x = x_new
                continue
        x = 0.5 * (lo + hi)

    return 0.5 * (lo + hi)


def clopper_pearson_ci(k: int, n: int, alpha: float = 0.05) -> tuple[float, float]:
    """
    Compute exact two-sided (1 - alpha) Clopper-Pearson binomial confidence interval
    for `k` successes in `n` independent trials.

    Uses exact closed-form expressions for `k == 0` and `k == n` and log-space Lentz
    incomplete-beta inversion for interior `0 < k < n`.
    """
    if not isinstance(k, int) or not isinstance(n, int):
        raise TypeError(f"k and n must be integers, got k={k!r}, n={n!r}")
    if n <= 0:
        raise ValueError(f"Number of trials n must be > 0, got {n}")
    if k < 0 or k > n:
        raise ValueError(f"Success count k must satisfy 0 <= k <= n, got k={k}, n={n}")
    if not (0.0 < alpha < 1.0):
        raise ValueError(f"Significance level alpha must be in (0, 1), got {alpha}")

    half_alpha = alpha / 2.0
    if k == 0:
        lower = 0.0
        upper = -math.expm1(math.log(half_alpha) / float(n))
        return (lower, min(1.0, max(0.0, upper)))
    if k == n:
        lower = math.exp(math.log(half_alpha) / float(n))
        upper = 1.0
        return (min(1.0, max(0.0, lower)), upper)

    lower = beta_ppf(half_alpha, float(k), float(n - k + 1))
    upper = beta_ppf(1.0 - half_alpha, float(k + 1), float(n - k))
    return (lower, upper)


# ---------------------------------------------------------------------------
# Pure-Stdlib BED, VCF Parsing & VarDictRust Runner
# ---------------------------------------------------------------------------


def _flatten_path_args(raw_values: Sequence[str] | None) -> list[Path]:
    paths: list[Path] = []
    if not raw_values:
        return paths
    for token in raw_values:
        for piece in token.split(","):
            cleaned = piece.strip()
            if cleaned:
                paths.append(Path(cleaned))
    return paths


def inspect_bed(bed_path: Path) -> dict[str, Any]:
    """Inspect a BED file to compute target span, interval count, and BED8 amplicon safety."""
    if not bed_path.is_file():
        raise FileNotFoundError(f"Target BED file not found: {bed_path}")

    intervals = 0
    total_bp = 0
    col_counts: list[int] = []
    bed8_valid = True

    with open(bed_path, "r", encoding="utf-8") as fh:
        for line in fh:
            stripped = line.strip()
            if not stripped or stripped.startswith(("#", "track ", "browser ")):
                continue
            parts = stripped.split("\t")
            if len(parts) < 3:
                parts = stripped.split()
            if len(parts) < 3:
                continue
            start = int(parts[1])
            end = int(parts[2])
            if end < start:
                raise ValueError(f"Malformed BED interval end < start in {bed_path}: {stripped}")
            intervals += 1
            total_bp += max(0, end - start)
            col_counts.append(len(parts))
            if len(parts) < 8:
                bed8_valid = False
            else:
                try:
                    t_start = int(parts[6])
                    t_end = int(parts[7])
                    if t_start < start or t_end > end or t_end < t_start:
                        bed8_valid = False
                except ValueError:
                    bed8_valid = False

    if intervals == 0:
        raise ValueError(f"Target BED contains zero valid intervals: {bed_path}")

    return {
        "bed_path": str(bed_path),
        "intervals": intervals,
        "total_bp": total_bp,
        "total_mb": total_bp / 1_000_000.0,
        "min_columns": min(col_counts),
        "bed8_amplicon_compatible": bed8_valid,
    }


def _open_text_maybe_gz(path: Path):
    if path.suffix.lower() == ".gz":
        return gzip.open(path, "rt", encoding="utf-8")
    return open(path, "r", encoding="utf-8")


def _parse_info_field(info_str: str) -> dict[str, str]:
    parsed: dict[str, str] = {}
    if not info_str or info_str == ".":
        return parsed
    for item in info_str.split(";"):
        if "=" in item:
            k, v = item.split("=", 1)
            parsed[k] = v
        elif item:
            parsed[item] = "1"
    return parsed


def parse_vcf_records(vcf_path: Path) -> list[dict[str, Any]]:
    """Parse VCF records purely in stdlib, extracting PASS status, DP, VD, AF, QUAL, TYPE."""
    records: list[dict[str, Any]] = []
    if not vcf_path.is_file():
        return records
    with _open_text_maybe_gz(vcf_path) as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            cols = line.rstrip("\r\n").split("\t")
            if len(cols) < 8:
                continue
            chrom = cols[0]
            try:
                pos = int(cols[1])
            except ValueError:
                continue
            ref = cols[3]
            alt = cols[4]
            try:
                qual = float(cols[5]) if cols[5] != "." else 0.0
            except ValueError:
                qual = 0.0
            flt = cols[6]
            info = _parse_info_field(cols[7])

            def _to_float(key: str, default: float = 0.0) -> float:
                raw = info.get(key)
                if raw is None:
                    return default
                try:
                    return float(raw.split(",")[0])
                except ValueError:
                    return default

            def _to_int(key: str, default: int = 0) -> int:
                raw = info.get(key)
                if raw is None:
                    return default
                try:
                    return int(float(raw.split(",")[0]))
                except ValueError:
                    return default

            records.append(
                {
                    "key": (chrom, pos, ref, alt),
                    "chrom": chrom,
                    "pos": pos,
                    "ref": ref,
                    "alt": alt,
                    "qual": qual,
                    "filter": flt,
                    "is_pass": flt in ("PASS", "."),
                    "dp": _to_int("DP"),
                    "vd": _to_int("VD"),
                    "af": _to_float("AF"),
                    "var_type": info.get("TYPE", "UNKNOWN"),
                }
            )
    return records


def _parse_truth_keys(truth_vcf: Path | None) -> set[tuple[str, int, str, str]]:
    if truth_vcf is None:
        return set()
    return {r["key"] for r in parse_vcf_records(truth_vcf)}


def _build_vardictrust_cmd(
    vardictrust_bin: Path,
    ref_fa: Path,
    bam_path: Path,
    bed_path: Path,
    preset: str,
    threads: int,
    bed_info: dict[str, Any],
) -> list[str]:
    cmd = [
        str(vardictrust_bin),
        "-G",
        str(ref_fa),
        "-b",
        str(bam_path),
        "-z",
        "-c",
        "1",
        "-S",
        "2",
        "-E",
        "3",
        "-g",
        "4",
        "--fisher",
        "--compat=off",
        "-th",
        str(max(1, threads)),
    ]
    if preset != "compat_off_default":
        if preset == "amplicon" and not bed_info["bed8_amplicon_compatible"]:
            raise ValueError(
                "Refusing --preset amplicon on a non-BED8 target file (requires 8-column amplicon BED)."
            )
        cmd.extend(["--preset", preset])
    cmd.append(str(bed_path))
    return cmd


def _get_vardictrust_version(vardictrust_bin: Path) -> str:
    proc = subprocess.run(
        [str(vardictrust_bin), "--version"],
        capture_output=True,
        text=True,
        check=False,
    )
    if proc.returncode != 0:
        raise RuntimeError(
            f"vardictrust --version failed (rc={proc.returncode}): {proc.stderr.strip()}"
        )
    first_line = (proc.stdout.strip().splitlines() or ["unknown"])[0]
    return first_line


def run_assay_calibration(
    *,
    controls: Sequence[Path],
    blanks: Sequence[Path],
    bed: Path,
    ref: Path,
    vardictrust_bin: Path,
    out_dir: Path,
    presets: Sequence[str] | None = None,
    truth_vcf: Path | None = None,
    threads: int = 2,
    alpha: float = 0.05,
) -> dict[str, Any]:
    """
    Execute VarDictRust across candidate presets on user control and blank BAM/CRAM files,
    compute exact Clopper-Pearson 95% CIs and blank FP/Mb, recommend a preset, and write
    JSON, Markdown, and TSV calibration reports under `out_dir`.
    """
    if not controls:
        raise ValueError("At least one --controls BAM/CRAM file is required.")
    if not blanks:
        raise ValueError("At least one --blanks BAM/CRAM file is required.")
    for p in list(controls) + list(blanks):
        if not p.is_file():
            raise FileNotFoundError(f"Alignment file not found: {p}")
    if not ref.is_file():
        raise FileNotFoundError(f"Reference FASTA not found: {ref}")
    if not vardictrust_bin.is_file():
        raise FileNotFoundError(f"vardictrust binary not found: {vardictrust_bin}")

    bed_info = inspect_bed(bed)
    vt_version = _get_vardictrust_version(vardictrust_bin)
    truth_keys = _parse_truth_keys(truth_vcf)

    if presets:
        candidate_presets = [p.strip() for p in presets if p.strip()]
        for p in candidate_presets:
            if p not in SUPPORTED_PRESETS:
                raise ValueError(f"Unsupported preset {p!r}; allowed: {SUPPORTED_PRESETS}")
    else:
        candidate_presets = ["compat_off_default", "wgs", "wes", "ctdna"]
        if bed_info["bed8_amplicon_compatible"]:
            candidate_presets.append("amplicon")

    out_dir.mkdir(parents=True, exist_ok=True)
    vcfs_dir = out_dir / "vcfs"
    vcfs_dir.mkdir(parents=True, exist_ok=True)

    # First run every preset across controls and blanks
    raw_preset_runs: dict[str, dict[str, list[dict[str, Any]]]] = {}
    all_control_pass_union: set[tuple[str, int, str, str]] = set()

    for preset in candidate_presets:
        ctrl_runs: list[dict[str, Any]] = []
        blank_runs: list[dict[str, Any]] = []

        for role, bam_list, bucket in (
            ("control", controls, ctrl_runs),
            ("blank", blanks, blank_runs),
        ):
            for idx, bam_path in enumerate(bam_list, start=1):
                cmd = _build_vardictrust_cmd(
                    vardictrust_bin=vardictrust_bin,
                    ref_fa=ref,
                    bam_path=bam_path,
                    bed_path=bed,
                    preset=preset,
                    threads=threads,
                    bed_info=bed_info,
                )
                proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
                if proc.returncode != 0:
                    raise RuntimeError(
                        f"vardictrust failed on {role} {bam_path} (preset={preset}, rc={proc.returncode}): "
                        f"{proc.stderr.strip()}"
                    )
                vcf_out = vcfs_dir / f"{preset}.{role}_{idx:02d}.{bam_path.stem}.vcf"
                vcf_out.write_text(proc.stdout, encoding="utf-8")
                records = parse_vcf_records(vcf_out)
                pass_records = [r for r in records if r["is_pass"]]
                if role == "control":
                    for r in pass_records:
                        all_control_pass_union.add(r["key"])
                bucket.append(
                    {
                        "bam": str(bam_path),
                        "vcf": str(vcf_out),
                        "total_records": len(records),
                        "pass_records": len(pass_records),
                        "pass_keys": {r["key"] for r in pass_records},
                        "median_dp": (
                            statistics.median([r["dp"] for r in pass_records])
                            if pass_records
                            else 0.0
                        ),
                        "median_af": (
                            statistics.median([r["af"] for r in pass_records])
                            if pass_records
                            else 0.0
                        ),
                    }
                )

        raw_preset_runs[preset] = {"controls": ctrl_runs, "blanks": blank_runs}

    # Reference denominator for control detection rate:
    # - truth_keys if --truth-vcf was supplied;
    # - otherwise the union of control PASS loci across evaluated presets (min 1 for valid CI).
    ref_targets = truth_keys if truth_keys else all_control_pass_union
    target_source = "truth_vcf" if truth_keys else "cross_preset_control_union"

    preset_results: list[dict[str, Any]] = []
    target_mb = max(bed_info["total_mb"], 1e-9)

    for preset in candidate_presets:
        ctrl_runs = raw_preset_runs[preset]["controls"]
        blank_runs = raw_preset_runs[preset]["blanks"]

        ctrl_pass_total = sum(r["pass_records"] for r in ctrl_runs)
        ctrl_all_total = sum(r["total_records"] for r in ctrl_runs)
        blank_pass_total = sum(r["pass_records"] for r in blank_runs)
        blank_all_total = sum(r["total_records"] for r in blank_runs)

        # Control sensitivity / detection rate (k / n) with exact Clopper-Pearson 95% CI
        if ref_targets:
            ctrl_n = len(ref_targets) * len(ctrl_runs)
            ctrl_k = sum(len(r["pass_keys"] & ref_targets) for r in ctrl_runs)
        else:
            ctrl_n = max(1, len(ctrl_runs))
            ctrl_k = sum(1 for r in ctrl_runs if r["pass_records"] > 0)
        ctrl_rate = ctrl_k / float(ctrl_n)
        ctrl_ci = clopper_pearson_ci(ctrl_k, ctrl_n, alpha=alpha)

        # Blank FP rate per Mb and zero-FP replicate proportion with exact Clopper-Pearson 95% CI
        blank_fp_per_mb = blank_pass_total / (target_mb * float(len(blank_runs)))
        blank_clean_reps = sum(1 for r in blank_runs if r["pass_records"] == 0)
        blank_clean_ci = clopper_pearson_ci(blank_clean_reps, len(blank_runs), alpha=alpha)

        preset_results.append(
            {
                "preset": preset,
                "cli_flag": "" if preset == "compat_off_default" else f"--preset {preset}",
                "target_denominator_source": target_source,
                "control_detected_k": ctrl_k,
                "control_trials_n": ctrl_n,
                "control_detection_rate": round(ctrl_rate, 6),
                "control_detection_ci95": [round(ctrl_ci[0], 6), round(ctrl_ci[1], 6)],
                "control_total_records": ctrl_all_total,
                "control_total_pass_calls": ctrl_pass_total,
                "blank_total_records": blank_all_total,
                "blank_total_pass_calls": blank_pass_total,
                "blank_fp_per_mb": round(blank_fp_per_mb, 4),
                "blank_zero_fp_replicates_k": blank_clean_reps,
                "blank_replicates_n": len(blank_runs),
                "blank_zero_fp_ci95": [round(blank_clean_ci[0], 6), round(blank_clean_ci[1], 6)],
            }
        )

    # Rank presets deterministically:
    # 1) lowest blank PASS FPs, 2) highest control detection rate, 3) highest control PASS count,
    # 4) deterministic preset preference order
    pref_rank = {name: i for i, name in enumerate(SUPPORTED_PRESETS)}
    ranked = sorted(
        preset_results,
        key=lambda r: (
            r["blank_total_pass_calls"],
            -r["control_detection_rate"],
            -r["control_total_pass_calls"],
            pref_rank.get(r["preset"], 99),
        ),
    )
    best = ranked[0]
    best_flag = f" {best['cli_flag']}" if best["cli_flag"] else ""
    recommended_cli = (
        f"{vardictrust_bin} -G {ref} -b <sample.bam> -z -c 1 -S 2 -E 3 -g 4 "
        f"--fisher --compat=off{best_flag} {bed}"
    )

    sample_count_warning = None
    total_bams = len(controls) + len(blanks)
    if total_bams < 2 or total_bams > 5:
        sample_count_warning = (
            f"Note: supplied {total_bams} total BAM(s) ({len(controls)} control, {len(blanks)} blank); "
            "runbook operational scope is 2-5 user BAMs."
        )

    report = {
        "schema_version": "1.0.0",
        "generated_at_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "banner": DISCLAIMER_BANNER,
        "clsi_ep17_a2_compliant": False,
        "vardictrust_version": vt_version,
        "alpha": alpha,
        "bed_summary": bed_info,
        "control_bams": [str(p) for p in controls],
        "blank_bams": [str(p) for p in blanks],
        "truth_vcf": str(truth_vcf) if truth_vcf is not None else None,
        "sample_count_warning": sample_count_warning,
        "recommended_preset": best["preset"],
        "recommended_cli": recommended_cli,
        "preset_results": preset_results,
    }

    # Write JSON report
    json_path = out_dir / "calibration_report.json"
    json_path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")

    # Write TSV summary
    tsv_path = out_dir / "calibration_summary.tsv"
    tsv_cols = [
        "preset",
        "control_detected_k",
        "control_trials_n",
        "control_detection_rate",
        "control_ci95_low",
        "control_ci95_high",
        "control_total_pass_calls",
        "blank_total_pass_calls",
        "blank_fp_per_mb",
        "blank_zero_fp_replicates_k",
        "blank_replicates_n",
    ]
    with open(tsv_path, "w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=tsv_cols, delimiter="\t")
        writer.writeheader()
        for r in preset_results:
            writer.writerow(
                {
                    "preset": r["preset"],
                    "control_detected_k": r["control_detected_k"],
                    "control_trials_n": r["control_trials_n"],
                    "control_detection_rate": r["control_detection_rate"],
                    "control_ci95_low": r["control_detection_ci95"][0],
                    "control_ci95_high": r["control_detection_ci95"][1],
                    "control_total_pass_calls": r["control_total_pass_calls"],
                    "blank_total_pass_calls": r["blank_total_pass_calls"],
                    "blank_fp_per_mb": r["blank_fp_per_mb"],
                    "blank_zero_fp_replicates_k": r["blank_zero_fp_replicates_k"],
                    "blank_replicates_n": r["blank_replicates_n"],
                }
            )

    # Write Markdown report
    md_lines = [
        "# VarDictRust End-User Assay Calibration Report",
        "",
        f"> **WARNING — {DISCLAIMER_BANNER}**",
        "",
        f"- **Engine:** `{vt_version}`",
        f"- **Target BED:** `{bed}` (`{bed_info['intervals']}` intervals, `{bed_info['total_bp']}` bp, `BED8={bed_info['bed8_amplicon_compatible']}`)",
        f"- **Controls (`{len(controls)}`):** " + ", ".join(f"`{p.name}`" for p in controls),
        f"- **Blanks (`{len(blanks)}`):** " + ", ".join(f"`{p.name}`" for p in blanks),
        f"- **Recommended Preset:** `{best['preset']}`",
        "",
        "## Recommended Command",
        "",
        "```bash",
        recommended_cli,
        "```",
        "",
        "## Preset Diagnostics (Exact Clopper-Pearson 95% CIs)",
        "",
        "| Preset | Control `k/n` | Control Rate | Control 95% CP CI | Blank PASS Calls | Blank `FP/Mb` | Zero-FP Blank Replicates (95% CP CI) |",
        "| :--- | :--- | :--- | :--- | :--- | :--- | :--- |",
    ]
    for r in preset_results:
        c_lo, c_hi = r["control_detection_ci95"]
        b_lo, b_hi = r["blank_zero_fp_ci95"]
        md_lines.append(
            f"| `{r['preset']}` | `{r['control_detected_k']}/{r['control_trials_n']}` | "
            f"`{r['control_detection_rate']:.4f}` | `[{c_lo:.4f}, {c_hi:.4f}]` | "
            f"`{r['blank_total_pass_calls']}` | `{r['blank_fp_per_mb']:.2f}` | "
            f"`{r['blank_zero_fp_replicates_k']}/{r['blank_replicates_n']}` `[{b_lo:.4f}, {b_hi:.4f}]` |"
        )
    md_lines.append("")
    md_path = out_dir / "calibration_report.md"
    md_path.write_text("\n".join(md_lines), encoding="utf-8")

    return report


def _build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="calibrate_assay.py",
        description=(
            f"{DISCLAIMER_BANNER} Pure Python 3 stdlib end-user assay calibrator for VarDictRust."
        ),
    )
    parser.add_argument(
        "--controls",
        nargs="+",
        required=True,
        help="One or more positive-control BAM/CRAM paths (space- or comma-separated)",
    )
    parser.add_argument(
        "--blanks",
        nargs="+",
        required=True,
        help="One or more blank/negative-control BAM/CRAM paths (space- or comma-separated)",
    )
    parser.add_argument("--bed", required=True, help="Target BED file (BED3/4 or amplicon BED8)")
    parser.add_argument("--ref", required=True, help="Indexed reference FASTA (.fa + .fai)")
    parser.add_argument(
        "--vardictrust-bin",
        default=os.environ.get(
            "VARDICTRUST_BIN",
            shutil.which("vardictrust") or DEFAULT_VARDICTRUST_BIN,
        ),
        help="Path to vardictrust executable",
    )
    parser.add_argument("--out-dir", required=True, help="Output directory for calibration reports")
    parser.add_argument(
        "--presets",
        default=None,
        help="Optional comma-separated preset subset (e.g. compat_off_default,wgs,wes,ctdna)",
    )
    parser.add_argument(
        "--truth-vcf",
        default=None,
        help="Optional truth VCF for exact control recall scoring",
    )
    parser.add_argument("--threads", type=int, default=2, help="VarDictRust threads (-th, default 2)")
    parser.add_argument(
        "--alpha",
        type=float,
        default=0.05,
        help="Two-sided significance level for exact Clopper-Pearson CIs (default 0.05 -> 95%% CI)",
    )
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    parser = _build_arg_parser()
    args = parser.parse_args(list(argv) if argv is not None else None)

    controls = _flatten_path_args(args.controls)
    blanks = _flatten_path_args(args.blanks)
    presets = [p.strip() for p in args.presets.split(",") if p.strip()] if args.presets else None

    report = run_assay_calibration(
        controls=controls,
        blanks=blanks,
        bed=Path(args.bed),
        ref=Path(args.ref),
        vardictrust_bin=Path(args.vardictrust_bin),
        out_dir=Path(args.out_dir),
        presets=presets,
        truth_vcf=Path(args.truth_vcf) if args.truth_vcf else None,
        threads=args.threads,
        alpha=args.alpha,
    )

    print(f"=== {DISCLAIMER_BANNER} ===")
    print(
        json.dumps(
            {
                "banner": report["banner"],
                "recommended_preset": report["recommended_preset"],
                "recommended_cli": report["recommended_cli"],
                "presets_evaluated": len(report["preset_results"]),
                "report_json": str(Path(args.out_dir) / "calibration_report.json"),
                "report_md": str(Path(args.out_dir) / "calibration_report.md"),
            },
            indent=2,
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
