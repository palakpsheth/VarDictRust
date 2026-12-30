#!/usr/bin/env python3
"""Usage: perf_budget.py [--baseline DIR] [--current DIR] [--tolerance PCT] [--vs-cpp SPEC] [evidence-name...]
Pre-registered (plan rev3, A9/OQ-13):
PASS iff for every named evidence:
  1. rust_exit == 0 (and rust_time.exit == "0", java_time.exit == "0" when present).
  2. result in ("MATCH", "PASS", "EQUAL") when present (and strictly "MATCH" for
     extended_coverage, multimodal_slices, and cram_parity suites).
  3. rust wall <= java wall AND rust peak RSS <= java peak RSS (when java_time & rust_time present).
  4. For cram_parity / hg008-cram-twin: when both rust_bam_wall_s and rust_cram_wall_s are positive,
     rust_cram_wall_s / rust_bam_wall_s <= 1.50 (cram_parity) or <= 2.50 (hg008-cram-twin).
  5. When --baseline DIR is provided, current wall and RSS must not exceed baseline by more than
     --tolerance PCT (default 10.0%).
  6. When --vs-cpp SPEC is provided, rust_wall_s / cpp_wall_s <= threshold (excluding amplicon floor).
Exit 0 = PASS, 1 = FAIL."""

from __future__ import annotations

import argparse
import json
import math
import os
import pathlib
import re
import sys


SUITE_NAMES = frozenset(
    [
        "extended_coverage",
        "extended-coverage-tier2",
        "multimodal_slices",
        "multimodal-slices-tier2",
        "cram_parity",
        "hg008-cram-twin",
    ]
)


def secs(w: object) -> float:
    if isinstance(w, bool):
        raise ValueError(f"invalid wall time boolean: {w!r}")
    if isinstance(w, (int, float)):
        val = float(w)
        if not math.isfinite(val) or val <= 0.0:
            raise ValueError(f"wall time must be finite and > 0: {w!r}")
        return val
    if not isinstance(w, str) or not w.strip():
        raise ValueError(f"invalid wall time string: {w!r}")
    raw_parts = w.strip().split(":")
    if len(raw_parts) not in (1, 2, 3):
        raise ValueError(f"invalid wall time format (expected S, M:S, or H:M:S): {w!r}")
    for leading in raw_parts[:-1]:
        if not re.fullmatch(r"\d+", leading):
            raise ValueError(f"invalid leading integer component in wall time: {w!r}")
    if not re.fullmatch(r"\d+(?:\.\d+)?", raw_parts[-1]):
        raise ValueError(f"invalid seconds component in wall time: {w!r}")
    parts = [float(x) for x in raw_parts]
    if not all(math.isfinite(x) and x >= 0.0 for x in parts):
        raise ValueError(f"non-finite or negative wall time: {w!r}")
    if len(parts) == 2:
        if parts[1] >= 60.0:
            raise ValueError(f"seconds >= 60 in M:S wall time: {w!r}")
        total = parts[0] * 60.0 + parts[1]
    elif len(parts) == 3:
        if parts[1] >= 60.0 or parts[2] >= 60.0:
            raise ValueError(f"minutes or seconds >= 60 in H:M:S wall time: {w!r}")
        total = parts[0] * 3600.0 + parts[1] * 60.0 + parts[2]
    else:
        total = parts[0]
    if not math.isfinite(total) or total <= 0.0:
        raise ValueError(f"wall time must be > 0 seconds: {w!r}")
    return total


def extract_rust_wall(d):
    if d.get("rust_wall_s") is not None:
        return float(d["rust_wall_s"])
    r = d.get("rust_time")
    if isinstance(r, dict) and r.get("wall") is not None:
        return secs(r["wall"])
    if d.get("rust_cram_wall_s") is not None:
        return float(d["rust_cram_wall_s"])
    extra = d.get("extra") or {}
    if extra.get("rust_cram_wall_s") is not None:
        return float(extra["rust_cram_wall_s"])
    return None


def extract_rust_rss(d):
    if d.get("rust_rss_kb") is not None:
        return int(d["rust_rss_kb"])
    r = d.get("rust_time")
    if isinstance(r, dict) and r.get("max_rss_kb") is not None:
        return int(r["max_rss_kb"])
    return None


def parse_vs_cpp(spec):
    if not spec:
        return None, {}
    parts = spec.split(":")
    default_ratio = float(parts[0]) if parts[0] else None
    overrides = {}
    for item in parts[1:]:
        for kv in item.split(","):
            if "=" in kv:
                k, v = kv.split("=", 1)
                overrides[k.strip()] = float(v.strip())
    return default_ratio, overrides


def _safe_dir(raw, label):
    raw_str = os.fspath(raw)
    if not raw_str or "\x00" in raw_str:
        raise ValueError(f"perf_budget: invalid {label} directory: {raw_str!r}")
    return pathlib.Path(os.path.realpath(raw_str))


def _safe_child_json(base_dir, leaf):
    if (
        not leaf
        or "\x00" in leaf
        or "/" in leaf
        or "\\" in leaf
        or leaf in (".", "..")
        or pathlib.Path(leaf).name != leaf
    ):
        raise ValueError(f"perf_budget: invalid target filename: {leaf!r}")
    base_real = os.path.realpath(os.fspath(base_dir))
    cand_real = os.path.realpath(os.path.join(base_real, leaf))
    if os.path.commonpath([base_real, cand_real]) != base_real or cand_real == base_real:
        raise ValueError(
            f"perf_budget: target {leaf!r} escapes directory {base_real!r}"
        )
    return pathlib.Path(cand_real)


def resolve_target_path(name, curr_dir, explicit_dir=False):
    if not isinstance(name, str) or not name or "\x00" in name:
        raise ValueError(f"perf_budget: invalid target name: {name!r}")
    p = pathlib.Path(name)
    if not explicit_dir and p.is_file():
        real_p = os.path.realpath(os.fspath(p))
        parent_real = os.path.realpath(os.path.dirname(real_p))
        if os.path.commonpath([parent_real, real_p]) != parent_real or real_p == parent_real:
            raise ValueError(f"perf_budget: unsafe target path: {name!r}")
        resolved = pathlib.Path(real_p)
        return (p.stem if p.suffix == ".json" else p.name), resolved
    if ".." in p.parts:
        raise ValueError(f"perf_budget: path traversal not allowed in target: {name!r}")
    if explicit_dir and ("/" in name or "\\" in name):
        raise ValueError(f"perf_budget: invalid target name: {name!r}")
    leaf = (
        p.name
        if p.suffix == ".json"
        else (name if name.endswith(".json") else f"{name}.json")
    )
    if (
        not leaf
        or "\x00" in leaf
        or "/" in leaf
        or "\\" in leaf
        or leaf in (".", "..")
        or pathlib.Path(leaf).name != leaf
    ):
        raise ValueError(f"perf_budget: invalid target name: {name!r}")
    stem = pathlib.Path(leaf).stem
    cand1 = _safe_child_json(curr_dir, leaf)
    if cand1.is_file() or explicit_dir:
        return stem, cand1
    ev_dir = _safe_dir("benchmarks/evidence", "evidence")
    cand2 = _safe_child_json(ev_dir, leaf)
    if cand2.is_file():
        return stem, cand2
    return stem, cand1


def main():
    parser = argparse.ArgumentParser(add_help=False)
    parser.add_argument("--baseline", type=str, default=None)
    parser.add_argument("--current", type=str, default=None)
    parser.add_argument("--tolerance", type=float, default=10.0)
    parser.add_argument("--vs-cpp", dest="vs_cpp", type=str, default=None)
    parser.add_argument("names", nargs="*")
    args = parser.parse_args()

    explicit_curr = args.current is not None
    try:
        curr_dir = (
            _safe_dir(args.current, "--current")
            if explicit_curr
            else _safe_dir("benchmarks/evidence", "evidence")
        )
        base_dir = _safe_dir(args.baseline, "--baseline") if args.baseline else None
    except ValueError as exc:
        sys.exit(str(exc))
    cpp_default, cpp_overrides = parse_vs_cpp(args.vs_cpp)

    target_list = list(args.names)
    if not target_list:
        if curr_dir.is_dir():
            for f in sorted(curr_dir.glob("*.json")):
                if f.stem not in ("perf-budget", "perf_budget"):
                    target_list.append(f.stem)
        if not target_list:
            sys.exit("perf_budget: no evidence targets specified or found")
    elif explicit_curr:
        for auto_suite in ("extended_coverage", "multimodal_slices", "cram_parity"):
            if (curr_dir / f"{auto_suite}.json").is_file():
                if (
                    auto_suite not in target_list
                    and f"{auto_suite}.json" not in target_list
                ):
                    target_list.append(auto_suite)

    rows = {}
    ok = True
    max_mult = 1.0 + (args.tolerance / 100.0)

    for raw_name in target_list:
        try:
            n, path = resolve_target_path(raw_name, curr_dir, explicit_dir=explicit_curr)
        except ValueError as exc:
            sys.exit(str(exc))
        path_real = os.path.realpath(os.fspath(path))
        path_parent = os.path.realpath(os.path.dirname(path_real))
        if os.path.commonpath([path_parent, path_real]) != path_parent or not os.path.isfile(path_real):
            sys.exit(f"perf_budget: {n} file not found at {path}")
        with open(path_real, "r", encoding="utf-8") as fh:
            d = json.load(fh)
        j, r = d.get("java_time"), d.get("rust_time")
        rc_time = d.get("rust_cram_time")
        extra = d.get("extra") or {}

        is_suite_schema = (
            n in SUITE_NAMES
            or "rust_bam_wall_s" in d
            or "rust_cram_wall_s" in d
            or "rust_cram_time" in d
            or "rust_bam_wall_s" in extra
            or "rust_cram_wall_s" in extra
            or "modalities" in d
            or "slices" in d
            or (
                j is None
                and r is None
                and ("rust_wall_s" in d or ("result" in d and "rust_exit" in d))
            )
        )

        p = True

        # 1. Check exit status
        if d.get("rust_exit") is not None and int(d["rust_exit"]) != 0:
            p = False
        if isinstance(r, dict) and str(r.get("exit", "0")) != "0":
            p = False
        if isinstance(rc_time, dict) and str(rc_time.get("exit", "0")) != "0":
            p = False
        if isinstance(j, dict) and str(j.get("exit", "0")) != "0":
            p = False

        # 2. Check result status
        res_val = d.get("result")
        if n in SUITE_NAMES:
            if res_val != "MATCH":
                p = False
        elif res_val is not None:
            if res_val not in ("MATCH", "PASS", "EQUAL"):
                p = False

        if isinstance(d.get("modalities"), dict):
            if int(d.get("diff_count", 0)) != 0:
                p = False
            for mod_info in d["modalities"].values():
                if isinstance(mod_info, dict):
                    if (
                        mod_info.get("result") != "MATCH"
                        or int(mod_info.get("rust_exit", 0)) != 0
                    ):
                        p = False
        if isinstance(d.get("slices"), dict):
            for sl_info in d["slices"].values():
                if isinstance(sl_info, dict):
                    if (
                        sl_info.get("result", "MATCH") != "MATCH"
                        or int(sl_info.get("rust_exit", 0)) != 0
                    ):
                        p = False
        if d.get("total_slices") is not None and d.get("slices_passed") is not None:
            if int(d["slices_passed"]) != int(d["total_slices"]):
                p = False

        # 3. Check Java vs Rust wall & RSS when standard benchmark or java_time/rust_time present
        if not is_suite_schema or (j is not None and r is not None):
            if (
                not j
                or not r
                or None
                in (
                    j.get("wall"),
                    r.get("wall"),
                    j.get("max_rss_kb"),
                    r.get("max_rss_kb"),
                )
            ):
                sys.exit(f"perf_budget: {n} lacks java/rust timing")
            try:
                jw, rw = secs(j["wall"]), secs(r["wall"])
                jm, rm = int(j["max_rss_kb"]), int(r["max_rss_kb"])
            except (TypeError, ValueError):
                sys.exit(f"perf_budget: {n} has invalid java/rust timing")
            if jw <= 0 or rw <= 0 or jm <= 0 or rm <= 0:
                sys.exit(f"perf_budget: {n} has invalid java/rust timing")
            p = p and (rw <= jw and rm <= jm)
            row = {
                "java_wall_s": jw,
                "rust_wall_s": rw,
                "java_rss_kb": jm,
                "rust_rss_kb": rm,
                "wall_ratio": round(rw / jw, 4),
                "rss_ratio": round(rm / jm, 4),
                "pass": p,
                "evidence_fingerprint": d.get("fingerprint", ""),
            }
            c = d.get("cpp_time")
            skip_r = str(extra.get("cpp_skip_reason") or "")
            non_exec = skip_r.startswith(
                (
                    "disabled via CPP_SKIP",
                    "conda not on PATH",
                    "vardictcpp not available",
                    "vardictcpp unavailable",
                    "engine failure",
                )
            )
            if (
                c
                and c.get("exit") == "0"
                and c.get("wall") is not None
                and c.get("max_rss_kb") is not None
                and not non_exec
            ):
                cw, cm = secs(c["wall"]), int(c["max_rss_kb"])
                row.update(
                    {
                        "cpp_wall_s": cw,
                        "cpp_maxrss_kb": cm,
                        "cpp_wall_ratio": round(cw / jw, 4),
                        "cpp_rss_ratio": round(cm / jm, 4),
                    }
                )
                cpp_lim = cpp_overrides.get(n, cpp_default)
                if (
                    cpp_lim is not None
                    and not n.startswith("amplicon")
                    and rw >= 0.05
                    and cw > 0
                ):
                    row["rust_vs_cpp_wall_ratio"] = round(rw / cw, 4)
                    if (rw / cw) > cpp_lim:
                        p = False
            else:
                row["cpp"] = "SKIP: no cpp_time in evidence"
        else:
            rw = extract_rust_wall(d)
            rm = extract_rust_rss(d)
            row = {
                "evidence_fingerprint": d.get("fingerprint", ""),
                "result": res_val,
                "rust_exit": int(d.get("rust_exit", 0))
                if d.get("rust_exit") is not None
                else 0,
                "pass": p,
            }
            if rw is not None:
                row["rust_wall_s"] = rw
            if rm is not None:
                row["rust_rss_kb"] = rm
            if isinstance(rc_time, dict):
                if rc_time.get("wall") is not None:
                    row["rust_cram_wall_s"] = secs(rc_time["wall"])
                if rc_time.get("max_rss_kb") is not None:
                    row["rust_cram_rss_kb"] = int(rc_time["max_rss_kb"])

        # 4. CRAM parity wall-time ratio check (<= 1.50 for cram_parity, <= 2.50 for hg008-cram-twin)
        bam_w = d.get("rust_bam_wall_s", extra.get("rust_bam_wall_s"))
        if bam_w is None and isinstance(r, dict) and r.get("wall") is not None:
            bam_w = secs(r["wall"])
        cram_w = d.get("rust_cram_wall_s", extra.get("rust_cram_wall_s"))
        if (
            cram_w is None
            and isinstance(rc_time, dict)
            and rc_time.get("wall") is not None
        ):
            cram_w = secs(rc_time["wall"])
        if bam_w is not None and cram_w is not None:
            bam_wf, cram_wf = float(bam_w), float(cram_w)
            row["rust_bam_wall_s"] = bam_wf
            row["rust_cram_wall_s"] = cram_wf
            if bam_wf > 0.0 and cram_wf > 0.0:
                cram_ratio = cram_wf / bam_wf
                row["cram_bam_wall_ratio"] = round(cram_ratio, 4)
                max_cram_ratio = 2.50 if n == "hg008-cram-twin" else 1.50
                if cram_ratio > max_cram_ratio:
                    p = False

        # 5. Baseline vs current relative regression check
        if base_dir is not None:
            try:
                _, bpath = resolve_target_path(n, base_dir, explicit_dir=True)
            except ValueError as exc:
                sys.exit(str(exc))
            base_real = os.path.realpath(os.fspath(base_dir))
            bpath_real = os.path.realpath(os.fspath(bpath))
            if (
                os.path.commonpath([base_real, bpath_real]) != base_real
                or not os.path.isfile(bpath_real)
            ):
                row["baseline_error"] = f"missing baseline file {bpath}"
                p = False
            else:
                with open(bpath_real, "r", encoding="utf-8") as bfh:
                    bd = json.load(bfh)
                base_rw = extract_rust_wall(bd)
                curr_rw = extract_rust_wall(d)
                if base_rw is not None and base_rw > 0.0 and curr_rw is not None:
                    rel_w = curr_rw / base_rw
                    row["baseline_wall_s"] = base_rw
                    row["baseline_wall_ratio"] = round(rel_w, 4)
                    if rel_w > max_mult:
                        p = False
                base_rm = extract_rust_rss(bd)
                curr_rm = extract_rust_rss(d)
                if base_rm is not None and base_rm > 0 and curr_rm is not None:
                    rel_m = curr_rm / base_rm
                    row["baseline_rss_kb"] = base_rm
                    row["baseline_rss_ratio"] = round(rel_m, 4)
                    if rel_m > max_mult:
                        p = False

        row["pass"] = p
        ok = ok and p
        rows[n] = row

    print(
        json.dumps(
            {"budget": "rust<=java wall and peak RSS (A9)", "runs": rows, "pass": ok},
            indent=2,
            sort_keys=True,
        )
    )
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
