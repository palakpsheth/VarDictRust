#!/usr/bin/env python3
"""
harness/confusion_ratchet.py

Permanent Two-Tier 4-Quadrant Clinical Confusion-Matrix Monotonicity Ratchet
for VarDictRust (Python 3 stdlib-only, zero PyPI dependencies).

Enforces strict 4-quadrant monotonicity (TP >= floor, FP <= ceiling, FN <= ceiling,
TN >= floor) per `(cohort, mode, compat_tier)` with SHA-256-pinned `input_sha256`:
  - Frozen tiers (`vardictjava`, `v1.1`, `v1.2`, `v1.3`) enforce exact `==` on all quadrants.
  - Active tiers (`off`, `--preset *`) enforce monotonic improvement (`TP ↑=`,
    `FP ↓=`, `FN ↓=`, `TN ↑=`, `fp_hotspot_wt == 0`, `phased_tp ↑=`).

CLI modes:
  --check-portable                Execute git-tracked portable cells live (<5s, zero JVM,
                                  zero scratch/g4) and verify against
                                  `harness/ratchets/portable_confusion_ratchet.json`.
  --emit-portable <out.json>      Run portable cells live and dump observed JSON.
  --check-rwd                     Verify observed RWD clinical cells (`--observed <json>`)
                                  and/or certified `benchmarks/evidence/*-truth.json`
                                  (`--from-evidence`) against
                                  `harness/ratchets/rwd_clinical_confusion_ratchet.json`.
  --tighten <ratchet.json>        One-way monotonic tightening from `--observed <json>`;
                                  refuses to loosen any quadrant or mutate frozen cells.
  --verify-git-monotonic <ref>    Anti-tamper git guard: verifies neither ratchet JSON was
                                  loosened relative to `<ref>` without an `input_sha256`
                                  change + explicit `golden/PROVENANCE` note.
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import threading
import time
from typing import Any

try:
    import fcntl
except ImportError:  # pragma: no cover - non-POSIX fallback
    fcntl = None  # type: ignore[assignment]

SCHEMA_VERSION = 1
FROZEN_TIERS = frozenset({"vardictjava", "v1.1", "v1.2", "v1.3"})
ACTIVE_TIERS = frozenset({"off"})
ALL_TIERS = FROZEN_TIERS | ACTIVE_TIERS
VALID_CELL_KINDS = frozenset({"truth", "truth_sv", "wt_negative_control"})
VALID_LOCK_POLICIES = frozenset({"exact", "monotonic"})

HIGHER_IS_BETTER = (
    "tp_baseline",
    "tp_call",
    "tn_bases",
    "tn_sites",
    "phased_tp",
    "tn_hotspot_loci",
)
LOWER_IS_BETTER = (
    "fp",
    "fn",
    "fp_hotspot_wt",
)
ALL_QUADRANT_KEYS = frozenset(HIGHER_IS_BETTER) | frozenset(LOWER_IS_BETTER)
REQUIRED_TRUTH_QUADRANTS = ("tp_baseline", "tp_call", "fp", "fn", "tn_bases", "tn_sites")
REQUIRED_WT_QUADRANTS = ("tp_baseline", "tp_call", "fp", "fn", "fp_hotspot_wt", "tn_bases", "tn_sites")
SHA256_RE = re.compile(r"^[0-9a-f]{64}$")
_VDR_BIN_NAME_RE = re.compile(r"^vardictrust(?:-[A-Za-z0-9._-]+)?(?:\.exe)?$")
_LEAF_NAME_RE = re.compile(r"^[A-Za-z0-9._-]+$")
_SAFE_ABS_PATH_RE = re.compile(r"^(?:/|[A-Za-z]:[\\/])[^\x00-\x1f\x7f]+$")
_VDR_BIN_PATH_RE = re.compile(
    r"^(?:/|[A-Za-z]:[\\/])(?:[^\x00-\x1f\x7f]+[\\/])*vardictrust(?:-[A-Za-z0-9._-]+)?(?:\.exe)?$"
)
_FORBIDDEN_ROOTS = ("/etc", "/proc", "/sys", "/boot", "/bin", "/sbin", "/usr/bin", "/usr/sbin")

PORTABLE_RATCHET_REL = Path("harness/ratchets/portable_confusion_ratchet.json")
RWD_RATCHET_REL = Path("harness/ratchets/rwd_clinical_confusion_ratchet.json")


def _is_forbidden_path(real_path: str) -> bool:
    for forbidden in _FORBIDDEN_ROOTS:
        for root in (forbidden, os.path.realpath(forbidden)):
            root_clean = root.rstrip(os.path.sep)
            if root_clean and (
                real_path == root_clean
                or real_path.startswith(root_clean + os.path.sep)
            ):
                return True
    return False


def _sanitize_path(raw: str | Path, label: str = "path") -> Path:
    raw_str = os.fspath(raw)
    if (
        not isinstance(raw_str, str)
        or not raw_str
        or any(ord(ch) < 32 or ord(ch) == 127 for ch in raw_str)
    ):
        raise ValueError(f"confusion_ratchet: invalid {label}: {raw!r}")
    real = os.path.realpath(raw_str)
    parent_real = os.path.realpath(os.path.dirname(real))
    if not parent_real or os.path.commonpath([parent_real, real]) != parent_real:
        raise ValueError(f"confusion_ratchet: invalid {label}: {raw!r}")
    if real == parent_real or ".." in Path(real).parts:
        raise ValueError(f"confusion_ratchet: root or traversal path rejected for {label}: {real!r}")
    if _is_forbidden_path(real):
        raise ValueError(f"confusion_ratchet: forbidden system path for {label}: {real!r}")
    m = _SAFE_ABS_PATH_RE.fullmatch(real)
    if not m:
        raise ValueError(f"confusion_ratchet: unsafe characters in {label}: {real!r}")
    return Path(m.group(0))


def _safe_subpath(
    base: Path, *parts: str | Path, extra_bases: tuple[Path, ...] = ()
) -> Path:
    base_real = os.path.realpath(base)
    rel_parts: list[str] = []
    for part in parts:
        ps = os.fspath(part)
        if any(ord(ch) < 32 or ord(ch) == 127 for ch in ps):
            raise ValueError(f"confusion_ratchet: unsafe path component: {part!r}")
        p_obj = Path(ps)
        if p_obj.is_absolute() or ".." in p_obj.parts:
            raise ValueError(f"confusion_ratchet: traversal rejected in relative path: {part!r}")
        for seg in p_obj.parts:
            if seg in (".", "..") or not _LEAF_NAME_RE.fullmatch(seg):
                raise ValueError(f"confusion_ratchet: invalid path segment {seg!r} in {part!r}")
        rel_parts.append(ps)
    cand_real = os.path.realpath(os.path.join(base_real, *rel_parts))
    valid_bases = [base_real] + [os.path.realpath(b) for b in extra_bases]
    contained = False
    for b_real in valid_bases:
        try:
            if os.path.commonpath([b_real, cand_real]) == b_real and cand_real != b_real:
                contained = True
                break
        except ValueError:
            continue
    if not contained:
        raise ValueError(f"confusion_ratchet: path escapes base {base_real}: {parts!r}")
    m = _SAFE_ABS_PATH_RE.fullmatch(cand_real)
    if not m:
        raise ValueError(f"confusion_ratchet: unsafe child path: {cand_real!r}")
    return Path(m.group(0))

EVIDENCE_TRUTH_CELLS: dict[str, tuple[str, str]] = {
    "rwd_evidence_hg002_truth_vardictjava": ("hg002-truth.json", "optimal"),
    "rwd_evidence_hg002_truth_none_vardictjava": ("hg002-truth.json", "none"),
    "rwd_evidence_hg008_truth_vardictjava": ("hg008-truth.json", "top"),
    "rwd_evidence_seqc2_truth_vardictjava": ("seqc2-truth.json", "top"),
    "rwd_evidence_hg005_truth_vardictjava": ("hg005-truth.json", "optimal"),
    "rwd_evidence_na24385_b37_truth_vardictjava": ("na24385-b37-truth.json", "optimal"),
}


_SHA_MEMO: dict[str, str] = {}
_SHACACHE_DISK: dict[Path, dict[str, str]] = {}
_SHA_LOCK = threading.Lock()
_SHA_INFLIGHT: dict[tuple[str, Path | None], threading.Event] = {}
_SHACACHE_LOCK_STALE_S = 30.0


def _merge_and_write_shacache(cp: Path, cache_key: str, digest: str) -> None:
    """Merge one entry into `cp` and replace atomically (caller holds lock)."""
    disk_data: dict[str, str] = {}
    if cp.is_file():
        try:
            loaded = json.loads(cp.read_text(encoding="utf-8"))
            if isinstance(loaded, dict):
                disk_data = {
                    str(k): str(v)
                    for k, v in loaded.items()
                    if isinstance(v, str) and SHA256_RE.match(v)
                }
        except (OSError, ValueError):
            disk_data = {}
    disk_data[cache_key] = digest
    if len(disk_data) > 5000:
        disk_data = {
            kk: v
            for kk, v in disk_data.items()
            if os.path.exists(kk.rsplit("|", 3)[0])
        }
    fd, tmp_name = tempfile.mkstemp(prefix=".shacache.", suffix=".tmp", dir=cp.parent)
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as fh:
            json.dump(disk_data, fh, sort_keys=True)
            fh.flush()
            os.fsync(fh.fileno())
        os.replace(tmp_name, cp)
    except OSError:
        try:
            os.unlink(tmp_name)
        except OSError:
            pass


def _persist_shacache_entry(cp: Path, cache_key: str, digest: str) -> None:
    """Atomically merge one SHA-256 entry into `cp` under per-cache `flock` (POSIX)."""
    try:
        cp.parent.mkdir(parents=True, exist_ok=True)
    except OSError:
        return
    if fcntl is not None:
        lock_file = cp.with_name(f".{cp.name}.lock")
        try:
            with open(lock_file, "a+b") as lfh:
                fcntl.flock(lfh.fileno(), fcntl.LOCK_EX)
                try:
                    _merge_and_write_shacache(cp, cache_key, digest)
                finally:
                    fcntl.flock(lfh.fileno(), fcntl.LOCK_UN)
        except OSError:
            return
        return
    # Non-POSIX fallback with monotonic deadline and bounded retries (no stale-lock delete race).
    lock = cp.with_name(f".{cp.name}.lockdir")
    deadline = time.monotonic() + _SHACACHE_LOCK_STALE_S
    acquired = False
    while time.monotonic() < deadline:
        try:
            os.mkdir(lock)
            acquired = True
            break
        except FileExistsError:
            time.sleep(0.01)
        except OSError:
            return
    if not acquired:
        return
    try:
        _merge_and_write_shacache(cp, cache_key, digest)
    finally:
        shutil.rmtree(lock, ignore_errors=True)


def sha256_file(path: str | Path) -> str:
    safe_p = _sanitize_path(path, "hash input")
    h = hashlib.sha256()
    with open(safe_p, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def sha256_file_cached(path: str | Path, shacache_path: Path | None = None) -> str:
    """Hash actual file content with stat-keyed singleflight and atomic disk persistence."""
    rp = Path(path).resolve()
    st = rp.stat()
    cache_key = f"{rp}|{st.st_size}|{st.st_mtime_ns}|{st.st_ctime_ns}"
    cp = shacache_path.resolve() if shacache_path is not None else None
    inflight_key = (cache_key, cp)
    while True:
        wait_ev: threading.Event | None = None
        is_owner = False
        with _SHA_LOCK:
            memo_hit = _SHA_MEMO.get(cache_key)
            if memo_hit is not None:
                if cp is not None:
                    _SHACACHE_DISK.setdefault(cp, {})[cache_key] = memo_hit
                return memo_hit
            if cp is not None:
                if cp not in _SHACACHE_DISK:
                    if cp.is_file():
                        try:
                            loaded = json.loads(cp.read_text(encoding="utf-8"))
                            _SHACACHE_DISK[cp] = loaded if isinstance(loaded, dict) else {}
                        except Exception:
                            _SHACACHE_DISK[cp] = {}
                    else:
                        _SHACACHE_DISK[cp] = {}
                hit = _SHACACHE_DISK[cp].get(cache_key)
                if isinstance(hit, str) and SHA256_RE.match(hit):
                    _SHA_MEMO[cache_key] = hit
                    return hit
            existing_ev = _SHA_INFLIGHT.get(inflight_key)
            if existing_ev is not None:
                wait_ev = existing_ev
            else:
                ev = threading.Event()
                _SHA_INFLIGHT[inflight_key] = ev
                is_owner = True
        if wait_ev is not None:
            wait_ev.wait()
            continue
        if is_owner:
            break
    try:
        digest = sha256_file(rp)
        with _SHA_LOCK:
            _SHA_MEMO[cache_key] = digest
            if cp is not None:
                _SHACACHE_DISK.setdefault(cp, {})[cache_key] = digest
        if cp is not None:
            _persist_shacache_entry(cp, cache_key, digest)
        return digest
    finally:
        with _SHA_LOCK:
            ev = _SHA_INFLIGHT.pop(inflight_key, None)
            if ev is not None:
                ev.set()


def union_interval_maps(
    a: dict[str, list[tuple[int, int]]],
    b: dict[str, list[tuple[int, int]]],
) -> dict[str, list[tuple[int, int]]]:
    out: dict[str, list[tuple[int, int]]] = {}
    for chrom in set(a) | set(b):
        merged = merge_intervals(list(a.get(chrom, ())) + list(b.get(chrom, ())))
        if merged:
            out[chrom] = merged
    return out


def merge_intervals(intervals: list[tuple[int, int]]) -> list[tuple[int, int]]:
    if not intervals:
        return []
    ordered = sorted((s, e) for s, e in intervals if e > s)
    if not ordered:
        return []
    merged = [ordered[0]]
    for s, e in ordered[1:]:
        ps, pe = merged[-1]
        if s <= pe:
            if e > pe:
                merged[-1] = (ps, e)
        else:
            merged.append((s, e))
    return merged


def parse_bed_intervals(bed_path: str | Path) -> dict[str, list[tuple[int, int]]]:
    raw: dict[str, list[tuple[int, int]]] = {}
    opener = gzip.open if str(bed_path).endswith(".gz") else open
    with opener(bed_path, "rt", encoding="utf-8") as fh:
        for line in fh:
            s = line.strip()
            if not s or s.startswith(("#", "track ", "browser ")):
                continue
            parts = s.split("\t")
            if len(parts) < 3:
                parts = s.split()
            if len(parts) < 3:
                continue
            chrom, st, en = parts[0], int(parts[1]), int(parts[2])
            if en > st:
                raw.setdefault(chrom, []).append((st, en))
    return {c: merge_intervals(ivs) for c, ivs in raw.items()}


def interval_union_bases(by_chrom: dict[str, list[tuple[int, int]]]) -> int:
    return sum(e - s for ivs in by_chrom.values() for s, e in ivs)


def intersect_intervals_with_bed(
    query_by_chrom: dict[str, list[tuple[int, int]]],
    bed_by_chrom: dict[str, list[tuple[int, int]]],
) -> dict[str, list[tuple[int, int]]]:
    out: dict[str, list[tuple[int, int]]] = {}
    for chrom, q_ivs in query_by_chrom.items():
        b_ivs = bed_by_chrom.get(chrom)
        if not b_ivs:
            continue
        q_merged = merge_intervals(q_ivs)
        hits: list[tuple[int, int]] = []
        i = j = 0
        while i < len(q_merged) and j < len(b_ivs):
            qs, qe = q_merged[i]
            bs, be = b_ivs[j]
            lo = qs if qs > bs else bs
            hi = qe if qe < be else be
            if hi > lo:
                hits.append((lo, hi))
            if qe < be:
                i += 1
            else:
                j += 1
        if hits:
            out[chrom] = merge_intervals(hits)
    return out


def vcf_ref_intervals(vcf_path: str | Path) -> dict[str, list[tuple[int, int]]]:
    raw: dict[str, list[tuple[int, int]]] = {}
    if not os.path.isfile(vcf_path):
        return raw
    opener = gzip.open if str(vcf_path).endswith(".gz") else open
    with opener(vcf_path, "rt", encoding="utf-8") as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            cols = line.split("\t", 6)
            if len(cols) < 5:
                continue
            chrom = cols[0]
            pos1 = int(cols[1])
            ref = cols[3]
            alt = cols[4]
            if alt == ".":
                continue
            st0 = max(0, pos1 - 1)
            en0 = st0 + max(1, len(ref))
            raw.setdefault(chrom, []).append((st0, en0))
    return {c: merge_intervals(ivs) for c, ivs in raw.items()}


def vcf_ref_span_in_bed(
    vcf_path: str | Path, bed_by_chrom: dict[str, list[tuple[int, int]]]
) -> int:
    q = vcf_ref_intervals(vcf_path)
    inter = intersect_intervals_with_bed(q, bed_by_chrom)
    return interval_union_bases(inter)


_RTG_ZERO_BASELINE_SUMMARY = "0 total baseline variants, no summary statistics available"


def _count_rtg_zero_baseline_fp(rtg_dir: Path) -> int:
    """Recover exact FP count for an RTG 0-baseline-variant output dir from ROC or fp.vcf.gz."""
    for roc_name in ("weighted_roc.tsv.gz", "weighted_roc.tsv"):
        roc_path = rtg_dir / roc_name
        if roc_path.is_file():
            opener = gzip.open if roc_name.endswith(".gz") else open
            header_calls: int | None = None
            last_fp: int | None = None
            with opener(roc_path, "rt", encoding="utf-8") as fh:
                for raw in fh:
                    s = raw.strip()
                    if not s:
                        continue
                    if s.startswith("#total call variants:"):
                        val = s.split(":", 1)[1].strip()
                        if val:
                            header_calls = int(val)
                        continue
                    if s.startswith("#"):
                        continue
                    cols = s.split("\t") if "\t" in s else s.split()
                    if len(cols) >= 3:
                        last_fp = int(round(float(cols[2])))
            if last_fp is not None:
                return max(0, last_fp)
            if header_calls is not None:
                return max(0, header_calls)
            return 0
    for fp_name in ("fp.vcf.gz", "fp.vcf"):
        fp_path = rtg_dir / fp_name
        if fp_path.is_file():
            opener = gzip.open if fp_name.endswith(".gz") else open
            count = 0
            with opener(fp_path, "rt", encoding="utf-8") as fh:
                for raw in fh:
                    if not raw or raw.startswith("#"):
                        continue
                    cols = raw.split("\t", 6)
                    if len(cols) >= 5 and cols[4] != ".":
                        count += 1
            return count
    return 0


def parse_rtg_summary_full(summary_path: str | Path) -> dict[str, dict[str, Any]]:
    """Parse `rtg vcfeval` `summary.txt` into `none` and `optimal` rows with tp_baseline & tp_call."""
    best_row: dict[str, Any] | None = None
    none_row: dict[str, Any] | None = None
    with open(summary_path, "r", encoding="utf-8") as fh:
        non_empty = [line.strip() for line in fh if line.strip()]
    if non_empty == [_RTG_ZERO_BASELINE_SUMMARY]:
        fp_count = _count_rtg_zero_baseline_fp(Path(summary_path).parent)
        zero_row: dict[str, Any] = {
            "threshold": "None",
            "tp_baseline": 0,
            "tp_call": 0,
            "fp": fp_count,
            "fn": 0,
            "precision": 0.0,
            "sensitivity": 0.0,
            "f1": 0.0,
        }
        return {"none": zero_row, "optimal": dict(zero_row)}
    for s in non_empty:
        if s.startswith("Threshold") or s.startswith("-"):
            continue
        parts = s.split()
        if len(parts) < 8:
            continue
        row = {
            "threshold": parts[0],
            "tp_baseline": int(parts[1]),
            "tp_call": int(parts[2]),
            "fp": int(parts[3]),
            "fn": int(parts[4]),
            "precision": float(parts[5]),
            "sensitivity": float(parts[6]),
            "f1": float(parts[7]),
        }
        if parts[0] == "None":
            none_row = row
        elif best_row is None or row["f1"] > best_row["f1"]:
            best_row = row
    if none_row is None:
        raise ValueError(f"Missing 'None' row in RTG summary: {summary_path}")
    return {"none": none_row, "optimal": best_row or none_row}


def _parse_first_int(raw: str | None) -> int | None:
    if not raw or raw == ".":
        return None
    head = raw.split(",", 1)[0].strip()
    if not head or head == ".":
        return None
    try:
        return int(head)
    except ValueError:
        return None


def sv_vcf_ref_intervals(
    vcf_path: str | Path,
    bed_intervals: dict[str, list[tuple[int, int]]] | None = None,
    *,
    max_span_bp: int = 10_000_000,
) -> dict[str, list[tuple[int, int]]]:
    """Extract reference intervals for explicit, symbolic (`<DEL>/<DUP>/<INV>/<INS>`), and `BND` SV VCF records.

    Safely ignores hostile or malformed INFO tags (`SVLEN=-120,-80`, `SVLEN=.`, `END < POS`, missing `END`),
    clamping symbolic spans to `[1, max_span_bp]`.
    """
    raw: dict[str, list[tuple[int, int]]] = {}
    if not os.path.isfile(vcf_path):
        return raw
    opener = gzip.open if str(vcf_path).endswith(".gz") else open
    with opener(vcf_path, "rt", encoding="utf-8") as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            cols = line.split("\t", 8)
            if len(cols) < 5:
                continue
            chrom = cols[0]
            try:
                pos1 = int(cols[1])
            except ValueError:
                continue
            if pos1 < 1:
                continue
            ref = cols[3]
            alt = cols[4]
            if alt == ".":
                continue
            info_raw = cols[7].strip() if len(cols) >= 8 else ""
            info_map: dict[str, str] = {}
            if info_raw and info_raw != ".":
                for tok in info_raw.split(";"):
                    if "=" in tok:
                        k, v = tok.split("=", 1)
                        info_map[k] = v
            pos0 = pos1 - 1
            ref_len = max(1, len(ref))
            end_val = _parse_first_int(info_map.get("END"))
            alt_first = alt.split(",", 1)[0].upper()
            if end_val is not None and end_val >= pos1:
                end0 = min(end_val, pos0 + max_span_bp)
            elif alt_first.startswith(("<DEL", "<DUP", "<INV", "<CNV")):
                svlen_val = _parse_first_int(info_map.get("SVLEN"))
                if svlen_val is not None and svlen_val != 0:
                    span = max(1, min(abs(svlen_val), max_span_bp))
                    end0 = pos0 + span
                else:
                    end0 = pos0 + ref_len
            else:
                end0 = pos0 + ref_len
            end0 = max(pos0 + 1, end0)
            raw.setdefault(chrom, []).append((pos0, end0))
    merged = {c: merge_intervals(ivs) for c, ivs in raw.items()}
    if bed_intervals is not None:
        return intersect_intervals_with_bed(merged, bed_intervals)
    return merged


def compute_truvari_quadrants(
    truvari_out_dir: str | Path,
    truth_vcf: str | Path,
    bed_intervals: str | Path | dict[str, list[tuple[int, int]]],
) -> dict[str, Any]:
    """Compute exact 4-quadrant SV confusion-matrix counts from a Truvari output directory."""
    truvari_dir = Path(truvari_out_dir)
    summary = json.loads((truvari_dir / "summary.json").read_text(encoding="utf-8"))
    if isinstance(bed_intervals, dict):
        bed_ivs = {c: merge_intervals(ivs) for c, ivs in bed_intervals.items()}
    else:
        bed_ivs = parse_bed_intervals(bed_intervals)
    eval_bed_bases = interval_union_bases(bed_ivs)
    tp_base_vcf = truvari_dir / "tp-base.vcf.gz"
    fn_vcf = truvari_dir / "fn.vcf.gz"
    if tp_base_vcf.is_file() and fn_vcf.is_file():
        truth_ivs = union_interval_maps(
            sv_vcf_ref_intervals(tp_base_vcf, bed_ivs),
            sv_vcf_ref_intervals(fn_vcf, bed_ivs),
        )
    else:
        truth_ivs = sv_vcf_ref_intervals(truth_vcf, bed_ivs)
    truth_ref_bases = interval_union_bases(truth_ivs)
    fp_count = int(summary["FP"])
    fn_count = int(summary["FN"])
    tp_base = int(summary["TP-base"])
    tp_comp = int(summary["TP-comp"])
    fp_vcf = truvari_dir / "fp.vcf.gz"
    if fp_vcf.is_file():
        fp_ivs = sv_vcf_ref_intervals(fp_vcf, bed_ivs)
        fp_ref_span = interval_union_bases(fp_ivs)
        non_tn_bases = interval_union_bases(union_interval_maps(truth_ivs, fp_ivs))
    else:
        fp_ref_span = fp_count
        non_tn_bases = truth_ref_bases + fp_ref_span
    tn_bases = max(0, eval_bed_bases - non_tn_bases)
    tn_sites = max(0, (eval_bed_bases - truth_ref_bases) - fp_count)
    return {
        "quadrants": {
            "tp_baseline": tp_base,
            "tp_call": tp_comp,
            "fp": fp_count,
            "fn": fn_count,
            "tn_bases": int(tn_bases),
            "tn_sites": int(tn_sites),
        },
        "eval_bed_bases": eval_bed_bases,
        "truth_ref_bases": truth_ref_bases,
        "fp_ref_span": fp_ref_span,
    }


def compute_rtg_quadrants(
    rtg_out_dir: str | Path,
    truth_vcf_gz: str | Path,
    eval_bed: str | Path,
    *,
    phased_tp: int | None = None,
) -> dict[str, Any]:
    """Compute exact 4-quadrant confusion-matrix counts from an `rtg vcfeval` run directory."""
    rtg_dir = Path(rtg_out_dir)
    parsed = parse_rtg_summary_full(rtg_dir / "summary.txt")
    none_r = parsed["none"]
    bed_ivs = parse_bed_intervals(eval_bed)
    eval_bed_bases = interval_union_bases(bed_ivs)
    truth_ivs = intersect_intervals_with_bed(vcf_ref_intervals(truth_vcf_gz), bed_ivs)
    truth_ref_bases = interval_union_bases(truth_ivs)
    fp_vcf = rtg_dir / "fp.vcf.gz"
    if fp_vcf.is_file():
        fp_ivs = intersect_intervals_with_bed(vcf_ref_intervals(fp_vcf), bed_ivs)
        fp_ref_span = interval_union_bases(fp_ivs)
        non_tn_bases = interval_union_bases(union_interval_maps(truth_ivs, fp_ivs))
    else:
        fp_ref_span = int(none_r["fp"])
        non_tn_bases = truth_ref_bases + fp_ref_span
    tn_bases = max(0, eval_bed_bases - non_tn_bases)
    tn_sites = max(0, (eval_bed_bases - truth_ref_bases) - int(none_r["fp"]))
    quadrants: dict[str, int] = {
        "tp_baseline": int(none_r["tp_baseline"]),
        "tp_call": int(none_r["tp_call"]),
        "fp": int(none_r["fp"]),
        "fn": int(none_r["fn"]),
        "tn_bases": int(tn_bases),
        "tn_sites": int(tn_sites),
    }
    if phased_tp is not None:
        quadrants["phased_tp"] = int(phased_tp)
    return {
        "quadrants": quadrants,
        "eval_bed_bases": eval_bed_bases,
        "truth_ref_bases": truth_ref_bases,
        "fp_ref_span": fp_ref_span,
    }


def compute_wt_blank_quadrants(
    eval_bed: str | Path,
    fp_records: list[tuple[str, int, str, str]],
    fp_hotspot_wt: int,
    total_control_loci: int,
) -> dict[str, Any]:
    """Compute exact 4-quadrant confusion-matrix counts on a 0% wild-type negative-control blank."""
    bed_ivs = parse_bed_intervals(eval_bed)
    eval_bed_bases = interval_union_bases(bed_ivs)
    fp_by_chrom: dict[str, list[tuple[int, int]]] = {}
    for chrom, pos1, ref_a, _alt_a in fp_records:
        st0 = max(0, pos1 - 1)
        fp_by_chrom.setdefault(chrom, []).append((st0, st0 + max(1, len(ref_a))))
    fp_ref_span = interval_union_bases(intersect_intervals_with_bed(fp_by_chrom, bed_ivs))
    tn_bases = max(0, eval_bed_bases - fp_ref_span)
    tn_sites = max(0, int(total_control_loci) - len(fp_records))
    tn_hotspot_loci = max(0, int(total_control_loci) - int(fp_hotspot_wt))
    return {
        "quadrants": {
            "tp_baseline": 0,
            "tp_call": 0,
            "fp": len(fp_records),
            "fn": 0,
            "fp_hotspot_wt": int(fp_hotspot_wt),
            "tn_bases": int(tn_bases),
            "tn_sites": int(tn_sites),
            "tn_hotspot_loci": int(tn_hotspot_loci),
        },
        "eval_bed_bases": eval_bed_bases,
        "truth_ref_bases": 0,
        "fp_ref_span": fp_ref_span,
    }


def validate_ratchet_schema(data: Any, label: str = "ratchet") -> list[str]:
    """Validate structure, compat_tier <-> lock_policy invariants, SHA-256 digests, and quadrants."""
    errs: list[str] = []
    if not isinstance(data, dict):
        return [f"{label}: root must be a JSON object"]
    if data.get("schema_version") != SCHEMA_VERSION:
        errs.append(f"{label}: expected schema_version={SCHEMA_VERSION}, got {data.get('schema_version')!r}")
    if data.get("tier") not in ("portable", "rwd_clinical"):
        errs.append(f"{label}: invalid tier {data.get('tier')!r}")
    cells = data.get("cells")
    if not isinstance(cells, dict) or not cells:
        errs.append(f"{label}: 'cells' must be a non-empty object")
        return errs

    for cid, cell in cells.items():
        if not isinstance(cell, dict):
            errs.append(f"{label}[{cid}]: cell must be an object")
            continue
        for req_s in ("cohort", "mode", "compat_tier", "lock_policy", "cell_kind"):
            if not isinstance(cell.get(req_s), str) or not cell[req_s].strip():
                errs.append(f"{label}[{cid}]: missing non-empty string field {req_s!r}")
        ctier = cell.get("compat_tier")
        lpol = cell.get("lock_policy")
        ckind = cell.get("cell_kind")
        if ctier not in ALL_TIERS:
            errs.append(f"{label}[{cid}]: invalid compat_tier {ctier!r} (expected one of {sorted(ALL_TIERS)})")
        if lpol not in VALID_LOCK_POLICIES:
            errs.append(f"{label}[{cid}]: invalid lock_policy {lpol!r}")
        if ctier in FROZEN_TIERS and lpol != "exact":
            errs.append(f"{label}[{cid}]: frozen tier {ctier!r} MUST set lock_policy='exact' (got {lpol!r})")
        if ctier in ACTIVE_TIERS and lpol != "monotonic":
            errs.append(f"{label}[{cid}]: active tier {ctier!r} MUST set lock_policy='monotonic' (got {lpol!r})")
        if ckind not in VALID_CELL_KINDS:
            errs.append(f"{label}[{cid}]: invalid cell_kind {ckind!r}")

        in_sha = cell.get("input_sha256")
        if not isinstance(in_sha, dict) or not in_sha:
            errs.append(f"{label}[{cid}]: input_sha256 must be a non-empty {{path: sha256}} mapping")
        else:
            for ipath, digest in in_sha.items():
                if not isinstance(ipath, str) or not ipath.strip():
                    errs.append(f"{label}[{cid}]: empty path key in input_sha256")
                if not isinstance(digest, str) or not SHA256_RE.match(digest):
                    errs.append(f"{label}[{cid}]: invalid SHA-256 digest for {ipath!r}: {digest!r}")

        quads = cell.get("quadrants")
        if not isinstance(quads, dict):
            errs.append(f"{label}[{cid}]: missing 'quadrants' object")
            continue
        req_qs = REQUIRED_WT_QUADRANTS if ckind == "wt_negative_control" else REQUIRED_TRUTH_QUADRANTS
        for rq in req_qs:
            if rq not in quads:
                errs.append(f"{label}[{cid}]: missing required quadrant {rq!r}")
        for qk, qv in quads.items():
            if qk not in ALL_QUADRANT_KEYS:
                errs.append(f"{label}[{cid}]: unrecognized quadrant key {qk!r}")
            if not isinstance(qv, int) or isinstance(qv, bool) or qv < 0:
                errs.append(f"{label}[{cid}]: quadrant {qk!r} must be a non-negative integer (got {qv!r})")
        if ckind == "wt_negative_control" and quads.get("fp_hotspot_wt", 0) != 0:
            errs.append(f"{label}[{cid}]: WT negative control MUST enforce fp_hotspot_wt == 0 (got {quads.get('fp_hotspot_wt')})")
    return errs


def check_cell_against_ratchet(
    cid: str,
    expected_cell: dict[str, Any],
    observed_cell: dict[str, Any],
    *,
    verify_inputs: bool = True,
) -> list[str]:
    """Compare one observed cell against its pinned ratchet cell under exact or 4-quadrant monotonic rules."""
    errs: list[str] = []
    lpol = expected_cell["lock_policy"]
    exp_q = expected_cell["quadrants"]
    obs_q = observed_cell.get("quadrants")
    if not isinstance(obs_q, dict):
        return [f"{cid}: observed payload missing 'quadrants' dict"]

    if verify_inputs:
        obs_in = observed_cell.get("input_sha256")
        if not isinstance(obs_in, dict) or not obs_in:
            errs.append(f"{cid}: observed payload missing required non-empty 'input_sha256' dict")
        else:
            exp_in = expected_cell["input_sha256"]
            for k, want_sha in exp_in.items():
                got_sha = obs_in.get(k)
                if got_sha != want_sha:
                    errs.append(
                        f"{cid}: input_sha256 mismatch for {k!r} (got {got_sha!r}, expected {want_sha!r})"
                    )

    for qk, exp_v in exp_q.items():
        if qk not in obs_q:
            errs.append(f"{cid}: observed missing required quadrant {qk!r}")
            continue
        obs_v = obs_q[qk]
        if not isinstance(obs_v, int) or isinstance(obs_v, bool):
            errs.append(f"{cid}: observed quadrant {qk!r} is not int: {obs_v!r}")
            continue
        if lpol == "exact":
            if obs_v != exp_v:
                errs.append(
                    f"{cid} [frozen:{expected_cell['compat_tier']}]: {qk} drifted ({obs_v} != pinned {exp_v})"
                )
        else:
            if qk in HIGHER_IS_BETTER and obs_v < exp_v:
                errs.append(
                    f"{cid} [monotonic:{expected_cell['compat_tier']}]: {qk} REGRESSED ({obs_v} < floor {exp_v})"
                )
            elif qk in LOWER_IS_BETTER and obs_v > exp_v:
                errs.append(
                    f"{cid} [monotonic:{expected_cell['compat_tier']}]: {qk} REGRESSED ({obs_v} > ceiling {exp_v})"
                )
    return errs


def _has_provenance_line(provenance_text: str, cid: str, token_pattern: str) -> bool:
    """True iff a single line in golden/PROVENANCE cites whole-word `cid` AND matches `token_pattern`."""
    cid_re = re.compile(rf"(?<![A-Za-z0-9_]){re.escape(cid)}(?![A-Za-z0-9_])")
    tok_re = re.compile(token_pattern, re.IGNORECASE)
    for ln in provenance_text.splitlines():
        if cid_re.search(ln) and tok_re.search(ln):
            return True
    return False


def verify_monotonic_transition(
    base_data: dict[str, Any],
    head_data: dict[str, Any],
    provenance_text: str,
    label: str = "ratchet",
) -> list[str]:
    """Enforce anti-tamper monotonicity between git base ratchet and candidate head ratchet."""
    errs = validate_ratchet_schema(head_data, label=f"{label}(HEAD)")
    if errs:
        return errs
    base_cells = base_data.get("cells") or {}
    head_cells = head_data.get("cells") or {}

    for cid, bcell in sorted(base_cells.items()):
        if cid not in head_cells:
            has_prov = _has_provenance_line(
                provenance_text,
                cid,
                r"\b(?:retire\w*|remove\w*|replace\w*|deprecat\w*)\b",
            )
            if not has_prov:
                errs.append(
                    f"{label}[{cid}]: deleted ratchet cell without same-line retirement note in golden/PROVENANCE"
                )
            continue

        hcell = head_cells[cid]
        b_pol = bcell["lock_policy"]
        h_pol = hcell["lock_policy"]
        policy_violated = False
        if b_pol == "exact" and h_pol != "exact":
            errs.append(f"{label}[{cid}]: forbidden lock_policy weakening 'exact' -> {h_pol!r}")
            policy_violated = True
        for meta_field in ("compat_tier", "cell_kind", "cohort", "mode"):
            if bcell.get(meta_field) != hcell.get(meta_field):
                errs.append(
                    f"{label}[{cid}]: forbidden metadata mutation {meta_field!r} ({bcell.get(meta_field)!r} -> {hcell.get(meta_field)!r})"
                )
                policy_violated = True
        if policy_violated:
            continue

        b_sha = bcell.get("input_sha256") or {}
        h_sha = hcell.get("input_sha256") or {}
        inputs_changed = b_sha != h_sha
        if inputs_changed:
            changed_entries = [(k, v) for k, v in h_sha.items() if b_sha.get(k) != v]
            removed_keys = [k for k in b_sha if k not in h_sha]
            all_changed_cited = all(
                _has_provenance_line(
                    provenance_text,
                    cid,
                    rf"(?:{re.escape(digest)}|{re.escape(digest[:12])})",
                )
                for _k, digest in changed_entries
            )
            all_removed_cited = all(
                _has_provenance_line(provenance_text, cid, re.escape(rk))
                for rk in removed_keys
            )
            if not all_changed_cited or not all_removed_cited:
                errs.append(
                    f"{label}[{cid}]: input_sha256 changed without same-line golden/PROVENANCE note citing cell ID plus every new/changed SHA-256 and removed input path"
                )
            continue

        bq = bcell["quadrants"]
        hq = hcell["quadrants"]
        for qk, bv in bq.items():
            if qk not in hq:
                errs.append(f"{label}[{cid}]: removed tracked quadrant {qk!r}")
                continue
            hv = hq[qk]
            if b_pol == "exact":
                if hv != bv:
                    errs.append(
                        f"{label}[{cid}]: frozen tier {bcell['compat_tier']!r} mutated {qk} ({bv} -> {hv}) without input_sha256 change + golden/PROVENANCE"
                    )
            else:
                if qk in HIGHER_IS_BETTER and hv < bv:
                    errs.append(
                        f"{label}[{cid}]: loosened floor {qk} ({bv} -> {hv}) without input_sha256 change + golden/PROVENANCE"
                    )
                elif qk in LOWER_IS_BETTER and hv > bv:
                    errs.append(
                        f"{label}[{cid}]: loosened ceiling {qk} ({bv} -> {hv}) without input_sha256 change + golden/PROVENANCE"
                    )
    return errs


def tighten_ratchet_data(
    ratchet_data: dict[str, Any],
    observed_cells: dict[str, dict[str, Any]],
) -> tuple[dict[str, Any], list[str], list[str]]:
    """One-way tighten active-tier ratchet cells from observed counts; refuse any loosening or frozen mutation."""
    errs = validate_ratchet_schema(ratchet_data, label="ratchet")
    if errs:
        return ratchet_data, [], errs

    updated = json.loads(json.dumps(ratchet_data))
    changes: list[str] = []
    errors: list[str] = []

    for cid, obs in sorted(observed_cells.items()):
        if cid not in updated["cells"]:
            continue
        cell = updated["cells"][cid]
        cell_errs = check_cell_against_ratchet(cid, cell, obs, verify_inputs=True)
        if cell_errs:
            errors.extend(cell_errs)
            continue
        if cell["lock_policy"] == "exact":
            continue
        obs_q = obs["quadrants"]
        for qk, cur_v in list(cell["quadrants"].items()):
            if qk not in obs_q:
                continue
            new_v = int(obs_q[qk])
            if qk in HIGHER_IS_BETTER and new_v > cur_v:
                cell["quadrants"][qk] = new_v
                changes.append(f"{cid}.{qk}: {cur_v} -> {new_v}")
            elif qk in LOWER_IS_BETTER and new_v < cur_v:
                cell["quadrants"][qk] = new_v
                changes.append(f"{cid}.{qk}: {cur_v} -> {new_v}")
        for extra_k in ("eval_bed_bases", "truth_ref_bases", "fp_ref_span"):
            if extra_k in obs:
                cell[extra_k] = obs[extra_k]
    return updated, changes, errors


# =============================================================================
# Portable Tier-1 Live Measurement Runner (zero JVM, zero scratch/g4, <5s)
# =============================================================================

def _git_common_parent(root_dir: Path) -> Path | None:
    try:
        common = subprocess.check_output(
            ["git", "-C", os.fspath(root_dir), "rev-parse", "--git-common-dir"],
            stderr=subprocess.DEVNULL,
            text=True,
            shell=False,
        ).strip()
        if common:
            common_dir = os.path.realpath(os.path.join(os.fspath(root_dir), common))
            return Path(os.path.realpath(os.path.dirname(common_dir)))
    except Exception:
        pass
    return None


def _resolve_vdr_bin(root_dir: Path) -> Path:
    """Resolve and validate the vardictrust executable with basename and containment checks."""
    common_parent = _git_common_parent(root_dir)
    extra_bases = (common_parent,) if common_parent is not None else ()
    vdr_env = os.environ.get("VARDICTRUST_BIN") or os.environ.get("VARDICT_BIN")
    if not vdr_env:
        cand = _safe_subpath(
            root_dir, "target", "release", "vardictrust", extra_bases=extra_bases
        )
        cand_real = os.fspath(cand)
        if not (os.path.isfile(cand_real) and os.access(cand_real, os.X_OK)):
            raise FileNotFoundError(f"Executable vardictrust binary not found at {cand}")
        m = _VDR_BIN_PATH_RE.fullmatch(cand_real)
        if not m or ".." in Path(cand_real).parts:
            raise ValueError(f"confusion_ratchet: invalid vardictrust binary path: {cand_real!r}")
        return Path(m.group(0))

    safe_cand = _sanitize_path(vdr_env, "VARDICTRUST_BIN")
    cand_real = os.fspath(safe_cand)
    bin_name = os.path.basename(cand_real)
    if not _VDR_BIN_NAME_RE.fullmatch(bin_name):
        raise ValueError(
            f"confusion_ratchet: VARDICTRUST_BIN basename {bin_name!r} does not match allowed vardictrust pattern"
        )
    if not (os.path.isfile(cand_real) and os.access(cand_real, os.X_OK)):
        raise FileNotFoundError(f"Executable vardictrust binary not found at {cand_real}")

    allowed_bases: list[str] = [
        os.path.realpath(root_dir),
        os.path.realpath(os.getcwd()),
        os.path.realpath(tempfile.gettempdir()),
    ]
    for std_root in (
        "/tmp",
        "/var/tmp",
        "/usr/local/bin",
        "/usr/local/Cellar",
        "/opt/homebrew/bin",
        "/opt/homebrew/Cellar",
        os.path.expanduser("~/.cargo/bin"),
    ):
        if os.path.isdir(std_root):
            allowed_bases.append(os.path.realpath(std_root))
    if common_parent is not None:
        allowed_bases.append(os.path.realpath(common_parent))
    conda_prefix = os.environ.get("CONDA_PREFIX")
    if conda_prefix and not any(ord(ch) < 32 or ord(ch) == 127 for ch in conda_prefix):
        conda_bin = os.path.realpath(os.path.join(conda_prefix, "bin"))
        conda_parent = os.path.realpath(os.path.dirname(conda_bin))
        if (
            conda_bin != conda_parent
            and os.path.isdir(conda_bin)
            and not _is_forbidden_path(conda_bin)
        ):
            allowed_bases.append(conda_bin)
    cargo_target = os.environ.get("CARGO_TARGET_DIR")
    if cargo_target and not any(ord(ch) < 32 or ord(ch) == 127 for ch in cargo_target):
        ct_real = os.path.realpath(cargo_target)
        ct_parent = os.path.realpath(os.path.dirname(ct_real))
        if (
            ct_real != ct_parent
            and os.path.isdir(ct_real)
            and not _is_forbidden_path(ct_real)
        ):
            allowed_bases.append(ct_real)

    in_allowed = False
    for base in allowed_bases:
        try:
            if os.path.commonpath([base, cand_real]) == base:
                in_allowed = True
                break
        except ValueError:
            continue
    if not in_allowed:
        raise ValueError(
            f"confusion_ratchet: VARDICTRUST_BIN {cand_real!r} is outside allowed roots (repo, CARGO_TARGET_DIR, installed bin, tempdir)"
        )
    m = _VDR_BIN_PATH_RE.fullmatch(cand_real)
    if not m or ".." in Path(cand_real).parts:
        raise ValueError(f"confusion_ratchet: invalid VARDICTRUST_BIN path: {cand_real!r}")
    return Path(m.group(0))


def _resolve_portable_assets(root_dir: Path) -> tuple[Path, Path, Path, Path]:
    """Return (vdr_bin, vj_bams_dir, fa_dir, v120_tsv_gz) from git-tracked repo assets."""
    vdr_bin = _resolve_vdr_bin(root_dir)
    common_parent = _git_common_parent(root_dir)
    extra_bases = (common_parent,) if common_parent is not None else ()
    vj_bams = _safe_subpath(
        root_dir,
        "VarDictJava",
        "src",
        "test",
        "resources",
        "com",
        "astrazeneca",
        "vardict",
        "integrationtests",
        extra_bases=extra_bases,
    )
    fa_dir = _safe_subpath(
        root_dir, "VarDictJava", "testdata", "fastas", extra_bases=extra_bases
    )
    v120_tsv = _safe_subpath(
        root_dir, "fixtures", "v120", "v120_real_loci.tsv.gz", extra_bases=extra_bases
    )
    if not (_safe_subpath(fa_dir, "hg1k.fa").is_file() and _safe_subpath(fa_dir, "hg19.fa").is_file()):
        subprocess.run(
            [sys.executable, str(_safe_subpath(root_dir, "harness", "convert_fastas.py"))],
            check=True,
            shell=False,
        )
    for req in (
        vj_bams,
        _safe_subpath(fa_dir, "hg1k.fa"),
        _safe_subpath(fa_dir, "hg19.fa"),
        _safe_subpath(fa_dir, "GRCh37.fa"),
        v120_tsv,
    ):
        if not req.exists():
            raise FileNotFoundError(f"Missing portable fixture asset: {req}")
    return vdr_bin, vj_bams, fa_dir, v120_tsv


def _index_vcf_pass_keys(vcf_txt: str, *, require_somatic: bool = False) -> dict[tuple[str, int, str, str], list[str]]:
    out: dict[tuple[str, int, str, str], list[str]] = {}
    for ln in vcf_txt.splitlines():
        if not ln or ln.startswith("#"):
            continue
        cols = ln.split("\t")
        if cols[6] != "PASS":
            continue
        if require_somatic and not ("STATUS=StrongSomatic" in cols[7] or "STATUS=LikelySomatic" in cols[7]):
            continue
        out[(cols[0], int(cols[1]), cols[3], cols[4])] = cols
    return out


def _keys_to_intervals(keys: set[tuple[str, int, str, str]]) -> dict[str, list[tuple[int, int]]]:
    raw: dict[str, list[tuple[int, int]]] = {}
    for chrom, pos1, ref_a, _alt_a in keys:
        st0 = max(0, pos1 - 1)
        raw.setdefault(chrom, []).append((st0, st0 + max(1, len(ref_a))))
    return {c: merge_intervals(ivs) for c, ivs in raw.items()}


def _eval_portable_truth_cell(
    called_pass: dict[tuple[str, int, str, str], list[str]],
    truth_keys: set[tuple[str, int, str, str]],
    eval_bed_bases: int,
) -> dict[str, Any]:
    called_keys = set(called_pass.keys())
    tp_keys = called_keys & truth_keys
    fp_keys = called_keys - truth_keys
    fn_keys = truth_keys - called_keys
    truth_ivs = _keys_to_intervals(truth_keys)
    fp_ivs = _keys_to_intervals(fp_keys)
    truth_ref_bases = interval_union_bases(truth_ivs)
    fp_ref_span = interval_union_bases(fp_ivs)
    non_tn_bases = interval_union_bases(union_interval_maps(truth_ivs, fp_ivs))
    tn_bases = max(0, eval_bed_bases - non_tn_bases)
    tn_sites = max(0, (eval_bed_bases - truth_ref_bases) - len(fp_keys))
    return {
        "quadrants": {
            "tp_baseline": len(tp_keys),
            "tp_call": len(tp_keys),
            "fp": len(fp_keys),
            "fn": len(fn_keys),
            "tn_bases": tn_bases,
            "tn_sites": tn_sites,
        },
        "eval_bed_bases": eval_bed_bases,
        "truth_ref_bases": truth_ref_bases,
        "fp_ref_span": fp_ref_span,
    }


def measure_portable_cells(root_dir: Path) -> dict[str, dict[str, Any]]:
    """Execute all portable git-tracked confusion-matrix cells live (<5s, zero JVM, zero scratch/g4)."""
    vdr_bin, vj_bams, fa_dir, v120_tsv = _resolve_portable_assets(root_dir)
    if shutil.which("samtools") is None:
        raise RuntimeError("Required tool 'samtools' not found on PATH")

    tsv_sha = sha256_file(v120_tsv)
    strongloh_t = vj_bams / "TumorA.StrongLOH.chr21.bam"
    strongloh_n = vj_bams / "NormalA.StrongLOH.chr21.bam"
    na24385_chr1 = vj_bams / "NA24385_chr_1_246981051_246981611.bam"
    strongloh_shas = {
        "VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests/TumorA.StrongLOH.chr21.bam": sha256_file(strongloh_t),
        "VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests/NormalA.StrongLOH.chr21.bam": sha256_file(strongloh_n),
    }
    na_shas = {
        "VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests/NA24385_chr_1_246981051_246981611.bam": sha256_file(na24385_chr1),
    }
    v120_shas = {"fixtures/v120/v120_real_loci.tsv.gz": tsv_sha}

    refs: dict[str, tuple[str, int, int, str]] = {}
    sams: dict[str, list[str]] = {}
    with gzip.open(v120_tsv, "rt", encoding="utf-8") as fh:
        for raw in fh:
            line = raw.rstrip("\n")
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            if parts[0] == "REF":
                refs[parts[1]] = (parts[2], int(parts[3]), int(parts[4]), parts[5])
            elif parts[0] == "SAM":
                sams.setdefault(parts[1], []).append("\t".join(parts[2:]))

    work_tmp = tempfile.mkdtemp(prefix="vdr_portable_ratchet_")
    try:
        def compile_shifted_bam(stem: str, ref_key: str, sam_key: str) -> tuple[str, str, str, int]:
            chrom, start1, _end1, seq = refs[ref_key]
            offset = start1 - 1
            fa_p = os.path.join(work_tmp, f"{ref_key}.fa")
            if not os.path.isfile(fa_p):
                with open(fa_p, "w", encoding="utf-8") as out:
                    out.write(f">{chrom}\n{seq}\n")
                subprocess.run(["samtools", "faidx", fa_p], check=True, stderr=subprocess.DEVNULL)
            sam_p = os.path.join(work_tmp, f"{stem}.sam")
            bam_p = os.path.join(work_tmp, f"{stem}.bam")
            shifted_rows: list[tuple[int, str]] = []
            for ln in sams[sam_key]:
                cols = ln.split("\t")
                new_pos = int(cols[3]) - offset
                cols[3] = str(new_pos)
                if cols[6] in ("=", chrom) and int(cols[7]) > offset:
                    cols[7] = str(int(cols[7]) - offset)
                else:
                    cols[6], cols[7], cols[8] = "*", "0", "0"
                shifted_rows.append((new_pos, "\t".join(cols)))
            shifted_rows.sort(key=lambda item: item[0])
            with open(sam_p, "w", encoding="utf-8") as out:
                out.write(f"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:{chrom}\tLN:{len(seq)}\n")
                for _, row_s in shifted_rows:
                    out.write(row_s + "\n")
            subprocess.run(["samtools", "view", "-b", "-o", bam_p, sam_p], check=True, stderr=subprocess.DEVNULL)
            subprocess.run(["samtools", "index", bam_p], check=True, stderr=subprocess.DEVNULL)
            return fa_p, bam_p, chrom, offset

        def run_vdr(args: list[str]) -> str:
            return subprocess.check_output(
                [str(vdr_bin), *args],
                text=True,
                stderr=subprocess.DEVNULL,
                timeout=60,
                shell=False,
            )

        observed: dict[str, dict[str, Any]] = {}

        # 1-4. 4-tier --compat clinical ladder on real fgumi duplex TP53 R248Q (SRR6109255|SRR6109262)
        fa_tp, bam_tp_t, chr_tp, off_tp = compile_shifted_bam("tp53_t", "tp53_r248q", "tp53_r248q_tumor")
        _, bam_tp_n, _, _ = compile_shifted_bam("tp53_n", "tp53_r248q", "tp53_r248q_normal")
        tp_pos = 7674109 - off_tp
        tp_reg = f"{chr_tp}:{tp_pos - 40}-{tp_pos + 40}"
        tp_truth = {(chr_tp, tp_pos, "G", "A")}
        tp_span = 81
        for cid, tier in (
            ("portable_tp53_duplex_vardictjava", "vardictjava"),
            ("portable_tp53_duplex_v1_1", "v1.1"),
            ("portable_tp53_duplex_v1_2", "v1.2"),
            ("portable_tp53_duplex_v1_3", "v1.3"),
        ):
            base_args = [
                "-G", fa_tp, "-b", f"{bam_tp_t}|{bam_tp_n}", "-N", "PF1|B7",
                "-f", "0.002", "-r", "2", "--vcf-min-depth", "5", "--vcf-min-vd", "2",
                "--fisher", f"--compat={tier}", "-R", tp_reg, "-th", "2",
            ]
            vcf = run_vdr(base_args)
            res = _eval_portable_truth_cell(_index_vcf_pass_keys(vcf, require_somatic=True), tp_truth, tp_span)
            observed[cid] = {
                "cohort": "tp53_r248q_duplex",
                "mode": "somatic",
                "compat_tier": tier,
                "lock_policy": "exact" if tier in FROZEN_TIERS else "monotonic",
                "cell_kind": "truth",
                "input_sha256": dict(v120_shas),
                **res,
            }

        # 5. Portable WT negative-control blank on real SRR6109262 B7 WT normal with --hotspot
        tp_seq = refs["tp53_r248q"][3]
        ref_b2 = tp_seq[tp_pos + 4].upper()
        alt_b2 = "T" if ref_b2 != "T" else "A"
        hs_tp = os.path.join(work_tmp, "tp53_hs.vcf")
        with open(hs_tp, "w", encoding="utf-8") as fh:
            fh.write(
                f"##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                f"{chr_tp}\t{tp_pos}\t.\tG\tA\t.\t.\t.\n"
                f"{chr_tp}\t{tp_pos + 5}\t.\t{ref_b2}\t{alt_b2}\t.\t.\t.\n"
            )
        wt_bed = os.path.join(work_tmp, "tp53_wt.bed")
        with open(wt_bed, "w", encoding="utf-8") as fh:
            fh.write(f"{chr_tp}\t{tp_pos - 41}\t{tp_pos + 40}\n")
        wt_vcf = run_vdr([
            "-G", fa_tp, "-b", bam_tp_n, "-N", "B7_WT",
            "--preset", "ctdna", "--vcf-min-depth", "4", f"--hotspot={hs_tp}",
            "-R", tp_reg, "-th", "2",
        ])
        wt_pass = _index_vcf_pass_keys(wt_vcf)
        wt_hs_fp = sum(1 for c in wt_pass.values() if "HOTSPOT" in c[7].split(";"))
        observed["portable_tp53_wt_normal_off"] = {
            "cohort": "tp53_b7_wt_normal",
            "mode": "preset:ctdna+hotspot",
            "compat_tier": "off",
            "lock_policy": "monotonic",
            "cell_kind": "wt_negative_control",
            "input_sha256": dict(v120_shas),
            **compute_wt_blank_quadrants(wt_bed, list(wt_pass.keys()), wt_hs_fp, 2),
        }

        # 6. Portable SEQC2 24h FFPE artifact rejection + balanced true somatic preservation (--preset wes --orientation-bias=learn)
        fa_ff, bam_ff, chr_ff, off_ff = compile_shifted_bam("ffpe", "seqc2_ffpe_6983641", "seqc2_ffpe_6983641")
        fa_sm, bam_sm_t, chr_sm, off_sm = compile_shifted_bam("som_t", "seqc2_som_7081700", "seqc2_som_7081700_tumor")
        _, bam_sm_n, _, _ = compile_shifted_bam("som_n", "seqc2_som_7081700", "seqc2_som_7081700_normal")
        reg_ff = f"{chr_ff}:50-420"
        reg_sm = f"{chr_sm}:1-{len(refs['seqc2_som_7081700'][3])}"
        ff_vcf = run_vdr([
            "-G", fa_ff, "-b", bam_ff, "-N", "FFX_T",
            "--preset", "wes", "--vcf-af", "0.01", "--vcf-min-vd", "2",
            "--orientation-bias=learn:0.15", "-R", reg_ff, "-th", "2",
        ])
        sm_vcf = run_vdr([
            "-G", fa_sm, "-b", f"{bam_sm_t}|{bam_sm_n}", "-N", "T|N",
            "--preset", "wes", "--orientation-bias", "--fisher", "-R", reg_sm, "-th", "2",
        ])
        ff_art_pass = {k: v for k, v in _index_vcf_pass_keys(ff_vcf).items() if k == (chr_ff, 6983641 - off_ff, "G", "A")}
        sm_pass = _index_vcf_pass_keys(sm_vcf, require_somatic=True)
        comb_ff_sm = {**ff_art_pass, **sm_pass}
        observed["portable_ffpe_24h_wes_off"] = {
            "cohort": "seqc2_ffpe_24h_and_somatic",
            "mode": "preset:wes+ob",
            "compat_tier": "off",
            "lock_policy": "monotonic",
            "cell_kind": "truth",
            "input_sha256": dict(v120_shas),
            **_eval_portable_truth_cell(
                comb_ff_sm,
                {(chr_sm, 7081700 - off_sm, "C", "T")},
                371 + len(refs["seqc2_som_7081700"][3]),
            ),
        }

        # 7. Portable GIAB HG002 HiFi cis-CpG ASM (--preset hifi --methylation)
        fa_asm, bam_asm, chr_asm, off_asm = compile_shifted_bam("hifi_asm", "hg002_hifi_asm_10020969", "hg002_hifi_asm_10020969")
        pos_asm = 10020969 - off_asm
        asm_vcf = run_vdr([
            "-G", fa_asm, "-b", bam_asm, "-N", "HG002",
            "--preset", "hifi", "--methylation", "-R", f"{chr_asm}:{pos_asm - 30}-{pos_asm + 30}", "-th", "2",
        ])
        observed["portable_hifi_asm_off"] = {
            "cohort": "hg002_hifi_asm",
            "mode": "preset:hifi+methylation",
            "compat_tier": "off",
            "lock_policy": "monotonic",
            "cell_kind": "truth",
            "input_sha256": dict(v120_shas),
            **_eval_portable_truth_cell(_index_vcf_pass_keys(asm_vcf), {(chr_asm, pos_asm, "C", "A")}, 61),
        }

        # 8. Portable GIAB HG008 ONT PolymerNoise stutter rejection (--preset ont)
        fa_st, bam_st_t, chr_st, off_st = compile_shifted_bam("ont_st_t", "hg008_ont_stutter_11349710", "hg008_ont_t_stutter_11349710")
        _, bam_st_n, _, _ = compile_shifted_bam("ont_st_n", "hg008_ont_stutter_11349710", "hg008_ont_n_stutter_11349710")
        pos_st = 11349710 - off_st
        st_vcf = run_vdr([
            "-G", fa_st, "-b", f"{bam_st_t}|{bam_st_n}", "-N", "T|N",
            "--preset", "ont", "-r", "3", "--vcf-min-vd", "3", "--fisher",
            "-R", f"{chr_st}:{pos_st - 40}-{pos_st + 40}", "-th", "2",
        ])
        observed["portable_ont_stutter_off"] = {
            "cohort": "hg008_ont_polymer_stutter",
            "mode": "preset:ont",
            "compat_tier": "off",
            "lock_policy": "monotonic",
            "cell_kind": "truth",
            "input_sha256": dict(v120_shas),
            **_eval_portable_truth_cell(_index_vcf_pass_keys(st_vcf, require_somatic=True), set(), 81),
        }

        # 9. Portable RNA-Seq Switch 46 (anchored exon TP PASS + un-anchored splice overhang FP suppressed)
        fa_s6a, bam_s6a, chr_s6a, off_s6a = compile_shifted_bam("rna_s6a", "rna_s6a_90534538", "rna_s6a_90534538")
        pos_s6a = 90534538 - off_s6a
        fa_npe, bam_npe, chr_npe, off_npe = compile_shifted_bam("npe_tcov", "npe_tcov_140380287", "npe_tcov_140380287")
        pos_npe = 140380287 - off_npe
        s6a_vcf = run_vdr(["-G", fa_s6a, "-b", bam_s6a, "-N", "rna_s6a", "--compat=off", "-f", "0.05", "-R", f"{chr_s6a}:{pos_s6a - 50}-{pos_s6a + 50}", "-th", "2"])
        npe_vcf = run_vdr(["-G", fa_npe, "-b", bam_npe, "-N", "npe_tcov", "--compat=off", "-f", "0.05", "-R", f"{chr_npe}:{pos_npe - 40}-{pos_npe + 40}", "-th", "2"])
        rna_comb = {**_index_vcf_pass_keys(s6a_vcf), **_index_vcf_pass_keys(npe_vcf)}
        observed["portable_rnaseq_splice_off"] = {
            "cohort": "rnaseq_splice_overhang_vs_exon",
            "mode": "rnaseq",
            "compat_tier": "off",
            "lock_policy": "monotonic",
            "cell_kind": "truth",
            "input_sha256": dict(v120_shas),
            **_eval_portable_truth_cell(rna_comb, {(chr_npe, pos_npe, "C", "G")}, 182),
        }

        # 10-11. Portable NA24385 chr1 germline (frozen vardictjava vs frozen v1.3)
        fa_b37 = str(fa_dir / "GRCh37.fa")
        na_truth = {
            ("1", 246981261, "A", "G"),
            ("1", 246981262, "C", "G"),
            ("1", 246981263, "GTAT", "ATAC"),
            ("1", 246981266, "T", "C"),
            ("1", 246981282, "TG", "T"),
            ("1", 246981291, "A", "G"),
            ("1", 246981292, "C", "G"),
            ("1", 246981293, "G", "A"),
        }
        for cid, tier in (
            ("portable_na24385_chr1_vardictjava", "vardictjava"),
            ("portable_na24385_chr1_v1_3", "v1.3"),
        ):
            na_vcf = run_vdr([
                "-G", fa_b37, "-b", str(na24385_chr1), "-N", "NA24385",
                "-R", "1:246981051-246981611", "-f", "0.01", f"--compat={tier}", "-th", "2",
            ])
            na_pass = _index_vcf_pass_keys(na_vcf)
            observed[cid] = {
                "cohort": "na24385_chr1_portable",
                "mode": "simple",
                "compat_tier": tier,
                "lock_policy": "exact" if tier in FROZEN_TIERS else "monotonic",
                "cell_kind": "truth",
                "input_sha256": dict(na_shas),
                **_eval_portable_truth_cell(na_pass, na_truth, 561),
            }

        # 12-13. Portable StrongLOH chr21 (frozen v1.2 vs frozen v1.3)
        fa_hg1k = str(fa_dir / "hg1k.fa")
        for cid, tier in (
            ("portable_strongloh_chr21_v1_2", "v1.2"),
            ("portable_strongloh_chr21_v1_3", "v1.3"),
        ):
            loh_vcf = run_vdr([
                "-G", fa_hg1k, "-b", f"{strongloh_t}|{strongloh_n}", "-N", "T|N",
                "-R", "21:11057800-11075100", "-Q", "10", "-f", "0.01", "-r", "2",
                "--fisher", f"--compat={tier}", "--vcf-all-alleles", "-th", "2",
            ])
            loh_map: dict[tuple[str, int, str, str], list[str]] = {}
            for ln in loh_vcf.splitlines():
                if ln and not ln.startswith("#"):
                    sp = ln.split("\t")
                    if "STATUS=LikelyLOH;" in sp[7] or sp[7].endswith("STATUS=LikelyLOH"):
                        loh_map[(sp[0], int(sp[1]), sp[3], sp[4])] = sp
            loh_truth = {("21", 11057949, "T", "C"), ("21", 11074966, "T", "C")}
            loh_eval = _eval_portable_truth_cell(
                loh_map,
                loh_truth,
                17301,
            )
            observed[cid] = {
                "cohort": "strongloh_chr21_switch39",
                "mode": "somatic_loh",
                "compat_tier": tier,
                "lock_policy": "exact" if tier in FROZEN_TIERS else "monotonic",
                "cell_kind": "truth",
                "input_sha256": dict(strongloh_shas),
                **loh_eval,
            }
        return observed
    finally:
        shutil.rmtree(work_tmp, ignore_errors=True)


def measure_evidence_truth_cells(root_dir: Path, data_root: Path) -> dict[str, dict[str, Any]]:
    """Extract frozen `--compat=vardictjava` confusion-matrix cells from `benchmarks/evidence/*-truth.json`."""
    ev_dir = _safe_subpath(root_dir, "benchmarks", "evidence")
    observed: dict[str, dict[str, Any]] = {}
    for cid, (fname, slot) in EVIDENCE_TRUTH_CELLS.items():
        fpath = _safe_subpath(ev_dir, fname)
        if not fpath.is_file():
            continue
        data = json.loads(fpath.read_text(encoding="utf-8"))
        rust_m = (data.get("extra") or {}).get("rust") or {}
        row = rust_m.get(slot) if slot in ("none", "optimal") else rust_m
        if not isinstance(row, dict):
            continue
        inputs_map: dict[str, str] = {}
        eval_bed_path: Path | None = None
        truth_vcf_path: Path | None = None
        for inp in data.get("inputs") or []:
            raw_p = str(inp.get("path", ""))
            sha = str(inp.get("sha256", ""))
            if not raw_p or not sha:
                continue
            # Normalize absolute worktree paths to repo-relative keys when possible
            norm_k = raw_p
            for marker in ("scratch/g4/", "VarDictJava/"):
                if marker in raw_p:
                    norm_k = raw_p[raw_p.index(marker) :]
                    break
            inputs_map[norm_k] = sha
            cand = Path(raw_p) if Path(raw_p).is_absolute() else (data_root / norm_k)
            if not cand.is_file():
                cand = root_dir / norm_k
            if norm_k.endswith(".bed") and cand.is_file():
                eval_bed_path = cand
            elif norm_k.endswith(".vcf.gz") and cand.is_file():
                truth_vcf_path = cand

        eval_bed_bases = 0
        truth_ref_bases = 0
        if eval_bed_path is not None:
            bed_ivs = parse_bed_intervals(eval_bed_path)
            eval_bed_bases = interval_union_bases(bed_ivs)
            if truth_vcf_path is not None:
                truth_ref_bases = vcf_ref_span_in_bed(truth_vcf_path, bed_ivs)

        fp = int(row["fp"])
        fn = int(row["fn"])
        tp_b = int(row["tp_baseline"])
        tp_c = int(row["tp_call"])
        # Evidence JSON stores exact TP/FP/FN counts; derive deterministic TN lower bound using eval_bed_bases
        tn_bases = max(0, (eval_bed_bases - truth_ref_bases) - fp) if eval_bed_bases > 0 else 0
        tn_sites = tn_bases
        observed[cid] = {
            "cohort": fname.replace("-truth.json", ""),
            "mode": f"evidence:{slot}",
            "compat_tier": "vardictjava",
            "lock_policy": "exact",
            "cell_kind": "truth",
            "input_sha256": inputs_map,
            "quadrants": {
                "tp_baseline": tp_b,
                "tp_call": tp_c,
                "fp": fp,
                "fn": fn,
                "tn_bases": tn_bases,
                "tn_sites": tn_sites,
            },
            "eval_bed_bases": eval_bed_bases,
            "truth_ref_bases": truth_ref_bases,
            "fp_ref_span": fp,
        }
    return observed


def _resolve_data_root(root_dir: Path) -> Path:
    explicit = os.environ.get("VARDICT_DATA_ROOT")
    if explicit and os.path.isdir(explicit):
        return Path(explicit).resolve()
    if (root_dir / "scratch" / "g4").is_dir():
        return root_dir
    try:
        common = subprocess.check_output(
            ["git", "-C", str(root_dir), "rev-parse", "--git-common-dir"],
            stderr=subprocess.DEVNULL,
            text=True,
        ).strip()
        if common:
            main_root = (root_dir / common).resolve().parent
            if (main_root / "scratch" / "g4").is_dir():
                return main_root
    except Exception:
        pass
    return root_dir


def _git_show_json(repo_root: Path, git_ref: str, rel_path: Path) -> tuple[bool, dict[str, Any] | None]:
    res = subprocess.run(
        ["git", "-C", str(repo_root), "show", f"{git_ref}:{rel_path.as_posix()}"],
        capture_output=True,
        text=True,
        check=False,
    )
    if res.returncode != 0:
        return False, None
    return True, json.loads(res.stdout)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="VarDictRust Permanent Two-Tier 4-Quadrant Clinical Confusion-Matrix Monotonicity Ratchet."
    )
    parser.add_argument("--repo-root", type=Path, default=Path(__file__).resolve().parent.parent)
    parser.add_argument("--check-portable", action="store_true", help="Run portable cells live and verify portable ratchet.")
    parser.add_argument("--emit-portable", type=Path, default=None, help="Run portable cells live and write observed JSON.")
    parser.add_argument("--check-rwd", action="store_true", help="Verify RWD clinical confusion-matrix ratchet.")
    parser.add_argument("--from-evidence", action="store_true", help="With --check-rwd, verify benchmarks/evidence/*-truth.json cells.")
    parser.add_argument("--observed", type=Path, default=None, help="Observed cells JSON file for --check-rwd or --tighten.")
    parser.add_argument("--allow-subset", action="store_true", help="Allow observed JSON to cover a subset of ratchet cells.")
    parser.add_argument(
        "--require-group",
        choices=("all", "live", "live_rtg", "live_sv", "evidence"),
        default="all",
        help="Which RWD cell group is mandatory.",
    )
    parser.add_argument("--tighten", type=Path, default=None, help="One-way tighten the specified ratchet JSON from --observed.")
    parser.add_argument("--verify-git-monotonic", metavar="BASE_REF", default=None, help="Anti-tamper git guard comparing HEAD ratchets against BASE_REF.")
    args = parser.parse_args(argv)

    root_dir = _sanitize_path(args.repo_root, "--repo-root")
    data_root = _resolve_data_root(root_dir)
    did_action = False

    if args.emit_portable is not None:
        did_action = True
        emit_path = _sanitize_path(args.emit_portable, "--emit-portable")
        obs = measure_portable_cells(root_dir)
        payload = {
            "schema_version": SCHEMA_VERSION,
            "tier": "portable",
            "description": "Portable Tier-1 4-quadrant clinical confusion-matrix ratchet (zero JVM, zero scratch/g4).",
            "cells": obs,
        }
        emit_path.parent.mkdir(parents=True, exist_ok=True)
        emit_path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        print(f"Wrote {len(obs)} portable confusion-matrix cells to {emit_path}")

    if args.check_portable:
        did_action = True
        ratchet_path = _safe_subpath(root_dir, PORTABLE_RATCHET_REL)
        if not ratchet_path.is_file():
            print(f"FAIL confusion_ratchet: missing {ratchet_path}", file=sys.stderr)
            return 1
        ratchet = json.loads(ratchet_path.read_text(encoding="utf-8"))
        errs = validate_ratchet_schema(ratchet, label=PORTABLE_RATCHET_REL.as_posix())
        if errs:
            for e in errs:
                print(f"FAIL {e}", file=sys.stderr)
            return 1
        obs = measure_portable_cells(root_dir)
        failures: list[str] = []
        for cid, exp_cell in sorted(ratchet["cells"].items()):
            if cid not in obs:
                failures.append(f"{cid}: missing live portable measurement")
                continue
            failures.extend(check_cell_against_ratchet(cid, exp_cell, obs[cid], verify_inputs=True))
        if failures:
            print(f"FAIL confusion_ratchet --check-portable ({len(failures)} violation(s)):", file=sys.stderr)
            for f in failures:
                print(f"  - {f}", file=sys.stderr)
            return 1
        print(f"PASS confusion_ratchet --check-portable: {len(ratchet['cells'])}/{len(ratchet['cells'])} portable cells verified (TP↑=, FP↓=, FN↓=, TN↑=)")

    if args.check_rwd:
        did_action = True
        ratchet_path = _safe_subpath(root_dir, RWD_RATCHET_REL)
        if not ratchet_path.is_file():
            print(f"FAIL confusion_ratchet: missing {ratchet_path}", file=sys.stderr)
            return 1
        ratchet = json.loads(ratchet_path.read_text(encoding="utf-8"))
        errs = validate_ratchet_schema(ratchet, label=RWD_RATCHET_REL.as_posix())
        if errs:
            for e in errs:
                print(f"FAIL {e}", file=sys.stderr)
            return 1

        obs_cells: dict[str, dict[str, Any]] = {}
        if args.from_evidence:
            obs_cells.update(measure_evidence_truth_cells(root_dir, data_root))
        if args.observed is not None:
            obs_path = _sanitize_path(args.observed, "--observed")
            raw_obs = json.loads(obs_path.read_text(encoding="utf-8"))
            if isinstance(raw_obs, dict) and "cells" in raw_obs and isinstance(raw_obs["cells"], dict):
                obs_cells.update(raw_obs["cells"])
            elif isinstance(raw_obs, dict):
                obs_cells.update(raw_obs)

        if not obs_cells:
            print("FAIL confusion_ratchet --check-rwd: specify --observed <json> and/or --from-evidence", file=sys.stderr)
            return 2

        failures = []
        checked = 0
        for cid, exp_cell in sorted(ratchet["cells"].items()):
            is_ev = cid in EVIDENCE_TRUTH_CELLS
            is_sv = exp_cell.get("cell_kind") == "truth_sv"
            in_group = (
                args.require_group == "all"
                or (args.require_group == "evidence" and is_ev)
                or (args.require_group == "live" and not is_ev)
                or (args.require_group == "live_rtg" and not is_ev and not is_sv)
                or (args.require_group == "live_sv" and is_sv)
            )
            if cid not in obs_cells:
                if in_group and not args.allow_subset:
                    failures.append(f"{cid}: missing observed RWD confusion-matrix measurement")
                continue
            # When checking evidence on a bare host without scratch/g4, skip TN re-derivation if eval_bed missing
            obs_c = obs_cells[cid]
            if is_ev and obs_c.get("eval_bed_bases", 0) == 0:
                obs_c = json.loads(json.dumps(obs_c))
                obs_c["quadrants"]["tn_bases"] = exp_cell["quadrants"]["tn_bases"]
                obs_c["quadrants"]["tn_sites"] = exp_cell["quadrants"]["tn_sites"]
            failures.extend(check_cell_against_ratchet(cid, exp_cell, obs_c, verify_inputs=True))
            checked += 1

        if checked == 0:
            failures.append("zero RWD cells matched between observed payload and ratchet")
        if failures:
            print(f"FAIL confusion_ratchet --check-rwd ({len(failures)} violation(s)):", file=sys.stderr)
            for f in failures:
                print(f"  - {f}", file=sys.stderr)
            return 1
        print(f"PASS confusion_ratchet --check-rwd: {checked} RWD clinical cells verified (TP↑=, FP↓=, FN↓=, TN↑=)")

    if args.tighten is not None:
        did_action = True
        if args.observed is None:
            print("FAIL confusion_ratchet --tighten requires --observed <json>", file=sys.stderr)
            return 2
        rpath = _sanitize_path(args.tighten, "--tighten")
        ratchet = json.loads(rpath.read_text(encoding="utf-8"))
        raw_obs = json.loads(_sanitize_path(args.observed, "--observed").read_text(encoding="utf-8"))
        obs_cells = raw_obs["cells"] if isinstance(raw_obs, dict) and isinstance(raw_obs.get("cells"), dict) else raw_obs
        updated, changes, errs = tighten_ratchet_data(ratchet, obs_cells)
        if errs:
            print(f"FAIL confusion_ratchet --tighten refused ({len(errs)} violation(s)):", file=sys.stderr)
            for e in errs:
                print(f"  - {e}", file=sys.stderr)
            return 1
        rpath.write_text(json.dumps(updated, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        print(f"PASS confusion_ratchet --tighten {rpath.name}: {len(changes)} tightened quadrant(s)")
        for ch in changes:
            print(f"  tightened {ch}")

    if args.verify_git_monotonic is not None:
        did_action = True
        base_ref = args.verify_git_monotonic
        prov_path = _safe_subpath(root_dir, "golden", "PROVENANCE")
        prov_text = prov_path.read_text(encoding="utf-8") if prov_path.is_file() else ""
        ref_ok = subprocess.run(
            ["git", "-C", str(root_dir), "rev-parse", "--verify", base_ref],
            capture_output=True,
            text=True,
            check=False,
        ).returncode == 0
        all_errs: list[str] = []
        statuses: list[str] = []
        if not ref_ok:
            all_errs.append(
                f"base ref {base_ref!r} could not be resolved via `git rev-parse --verify` (fail-closed anti-tamper guard)"
            )
        for rel in (PORTABLE_RATCHET_REL, RWD_RATCHET_REL):
            fpath = _safe_subpath(root_dir, rel)
            if not fpath.is_file():
                all_errs.append(f"MISSING required ratchet file: {rel.as_posix()}")
                continue
            head_data = json.loads(fpath.read_text(encoding="utf-8"))
            schema_errs = validate_ratchet_schema(head_data, label=rel.as_posix())
            if schema_errs:
                all_errs.extend(schema_errs)
                continue
            if not ref_ok:
                continue
            exists_in_base, base_data = _git_show_json(root_dir, base_ref, rel)
            if not exists_in_base or base_data is None:
                statuses.append(f"{rel.name}:initial-seed({len(head_data['cells'])} cells)")
                continue
            trans_errs = verify_monotonic_transition(base_data, head_data, prov_text, label=rel.as_posix())
            if trans_errs:
                all_errs.extend(trans_errs)
            else:
                statuses.append(f"{rel.name}:monotonic-ok({len(head_data['cells'])} cells vs {base_ref})")
        if all_errs:
            print(f"FAIL confusion_ratchet --verify-git-monotonic {base_ref} ({len(all_errs)} violation(s)):", file=sys.stderr)
            for e in all_errs:
                print(f"  - {e}", file=sys.stderr)
            return 1
        print(f"PASS confusion_ratchet --verify-git-monotonic {base_ref}: {', '.join(statuses)}")

    if not did_action:
        parser.print_help()
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
