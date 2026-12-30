#!/usr/bin/env python3
"""Usage: record_evidence.py [--input <path>]... [--out-dir <dir>] <name> <result> <dir|-> -- <cmd...>
Writes benchmarks/evidence/<name>.json; reads optional <dir>/compare.txt, java.time, rust.time, extra.json,
plus the first 5 lines of <dir>/compare_cpp.txt into extra.cpp_head (advisory vardictcpp third arm),
plus <dir>/cpp.time into cpp_time (same tv() shape as java/rust for perf_budget.py),
and records SHA-256 + byte size of input files into inputs."""
import datetime
import hashlib
import json
import os
import pathlib
import re
import subprocess
import sys

args = sys.argv[1:]
sep_idx = args.index("--")
pre_args = args[:sep_idx]
cmd = args[sep_idx + 1 :]

_LEAF_RE = re.compile(r"^[A-Za-z0-9._-]+$")
_SAFE_ABS_PATH_RE = re.compile(r"^(?:/|[A-Za-z]:[\\/])[^\x00-\x1f\x7f]+$")
_FORBIDDEN_ROOTS = ("/etc", "/proc", "/sys", "/boot", "/bin", "/sbin", "/usr/bin", "/usr/sbin")


def _validate_leaf(val: str, label: str = "name") -> str:
    if not isinstance(val, str) or not val or val in (".", "..") or "\x00" in val:
        raise ValueError(f"record_evidence: invalid {label}: {val!r}")
    m = _LEAF_RE.fullmatch(val)
    if not m:
        raise ValueError(f"record_evidence: invalid {label}: {val!r}")
    return m.group(0)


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


def _sanitize_path(raw: str, label: str = "path") -> pathlib.Path:
    raw_str = os.fspath(raw)
    if (
        not isinstance(raw_str, str)
        or not raw_str
        or any(ord(ch) < 32 or ord(ch) == 127 for ch in raw_str)
    ):
        raise ValueError(f"record_evidence: invalid {label}: {raw!r}")
    real = os.path.realpath(raw_str)
    parent_real = os.path.realpath(os.path.dirname(real))
    if not parent_real or os.path.commonpath([parent_real, real]) != parent_real:
        raise ValueError(f"record_evidence: invalid {label}: {raw!r}")
    if real == parent_real or ".." in pathlib.PurePath(real).parts:
        raise ValueError(f"record_evidence: root or traversal path rejected for {label}: {real!r}")
    if _is_forbidden_path(real):
        raise ValueError(f"record_evidence: forbidden system path for {label}: {real!r}")
    m = _SAFE_ABS_PATH_RE.fullmatch(real)
    if not m:
        raise ValueError(f"record_evidence: unsafe characters in {label}: {real!r}")
    return pathlib.Path(m.group(0))


def _safe_child(base: pathlib.Path, leaf: str) -> pathlib.Path:
    base_real = os.path.realpath(os.fspath(base))
    safe_leaf = _validate_leaf(leaf, "child filename")
    cand_real = os.path.realpath(os.path.join(base_real, safe_leaf))
    try:
        in_base = os.path.commonpath([base_real, cand_real]) == base_real
    except ValueError:
        in_base = False
    if not in_base or cand_real == base_real:
        raise ValueError(f"record_evidence: child {leaf!r} escapes {base_real!r}")
    m = _SAFE_ABS_PATH_RE.fullmatch(cand_real)
    if not m:
        raise ValueError(f"record_evidence: unsafe child path: {cand_real!r}")
    return pathlib.Path(m.group(0))


explicit_inputs = []
raw_out_dir = "benchmarks/evidence"
raw_cram_time = None
pos_args = []
i = 0
while i < len(pre_args):
    a = pre_args[i]
    if a == "--input":
        explicit_inputs.append(pre_args[i + 1])
        i += 2
    elif a == "--out-dir":
        raw_out_dir = pre_args[i + 1]
        i += 2
    elif a == "--cram-time":
        raw_cram_time = pre_args[i + 1]
        i += 2
    else:
        pos_args.append(a)
        i += 1

name = _validate_leaf(pos_args[0], "evidence name")
result, d = pos_args[1], pos_args[2]
out_dir = _sanitize_path(raw_out_dir, "--out-dir")
cram_time_arg = _sanitize_path(raw_cram_time, "--cram-time") if raw_cram_time is not None else None
keep = None if d == "-" else _sanitize_path(d, "keep dir")

INPUT_EXTS = (
    ".fa",
    ".fasta",
    ".fai",
    ".bam",
    ".bai",
    ".cram",
    ".crai",
    ".bed",
    ".vcf",
    ".vcf.gz",
    ".tbi",
    ".csi",
)


def sha256_file(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        while True:
            chunk = fh.read(1024 * 1024)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def collect_inputs(cmd_tokens, extra_paths):
    explicit_candidates = list(extra_paths)
    env_inputs = os.environ.get("RECORD_EVIDENCE_INPUTS", "")
    if env_inputs:
        for item in env_inputs.split(":"):
            if item.strip():
                explicit_candidates.append(item.strip())
    cmd_candidates = []
    keep_resolved = keep.resolve() if keep is not None and keep.exists() else None
    for tok in cmd_tokens:
        if "=" in tok and not tok.startswith("-"):
            continue
        for part in tok.split("|"):
            part = part.strip()
            if not part or part.startswith("-"):
                continue
            if part.endswith(INPUT_EXTS):
                p_cand = pathlib.Path(part)
                base_name = p_cand.name
                if base_name in ("java.vcf", "rust.vcf", "cpp.vcf") or base_name.endswith(
                    ("_java.vcf", "_rust.vcf", "_cpp.vcf")
                ):
                    continue
                try:
                    rp = p_cand.resolve()
                    if keep_resolved is not None and rp.is_relative_to(keep_resolved):
                        continue
                except Exception:
                    pass
                cmd_candidates.append(part)

    seen = set()
    recorded = []

    def add_path(p_str: str):
        p = _sanitize_path(p_str, "input path")
        if not p.is_file():
            return
        norm = str(pathlib.PurePath(p_str))
        if norm in seen:
            return
        seen.add(norm)
        st = p.stat()
        recorded.append(
            {
                "path": norm,
                "size_bytes": st.st_size,
                "sha256": sha256_file(p),
            }
        )

    for c, is_explicit in (
        [(x, True) for x in explicit_candidates]
        + [(x, False) for x in cmd_candidates]
    ):
        if is_explicit:
            p = _sanitize_path(c, "explicit input")
        else:
            try:
                p = _sanitize_path(c, "input path")
            except ValueError:
                continue
        if not p.is_file():
            continue
        add_path(c)
        if c.endswith((".fa", ".fasta")):
            add_path(c + ".fai")
        elif c.endswith(".bam"):
            add_path(c + ".bai")
        elif c.endswith(".cram"):
            add_path(c + ".crai")
    return recorded


def tv_file(path: pathlib.Path):
    if path is None or not path.exists():
        return None
    t = path.read_text()
    g = lambda k: (re.search(rf"{re.escape(k)}: (.+)", t) or [None, None])[1]
    return {
        "wall": g("Elapsed (wall clock) time (h:mm:ss or m:ss)"),
        "max_rss_kb": g("Maximum resident set size (kbytes)"),
        "exit": g("Exit status"),
    }


def tv(p):
    if keep is None:
        return None
    return tv_file(_safe_child(keep, p))


cmp_path = _safe_child(keep, "compare.txt") if keep is not None else None
cmp_txt = cmp_path.read_text() if cmp_path is not None and cmp_path.exists() else ""
m = re.search(r"^MATCH \((\d+) variants\)", cmp_txt, re.M)
extra_path = _safe_child(keep, "extra.json") if keep is not None else None
extra_in = (
    json.loads(extra_path.read_text())
    if extra_path is not None and extra_path.exists()
    else None
)
cpp_tv = tv("cpp.time")
PRE_EXEC_SKIP = (
    "disabled via CPP_SKIP",
    "conda not on PATH",
    "vardictcpp not available",
    "vardictcpp unavailable",
)
skip_r = str((extra_in or {}).get("cpp_skip_reason") or "") if isinstance(extra_in, dict) else ""
if cpp_tv and (cpp_tv.get("exit") != "0" or skip_r.startswith((*PRE_EXEC_SKIP, "engine failure"))):
    cpp_tv = None

canonical_ev_dir = (pathlib.Path(__file__).resolve().parent.parent / "benchmarks" / "evidence").resolve()
try:
    resolved_out_dir = out_dir.resolve()
except Exception:
    resolved_out_dir = out_dir
is_canonical_ev = resolved_out_dir == canonical_ev_dir

fp_env = os.environ.get("RECORD_EVIDENCE_FP")
if fp_env and not is_canonical_ev:
    fp = fp_env.strip()
else:
    try:
        fp = subprocess.check_output(["bash", "harness/engine_fingerprint.sh"], text=True).strip()
    except subprocess.CalledProcessError:
        if not is_canonical_ev:
            fp = "0000000000000000"
        else:
            raise

inputs_list = collect_inputs(cmd, explicit_inputs)
rust_tv = tv("rust.time") or tv("rust-bam.time")
cram_tv = tv_file(cram_time_arg) if cram_time_arg is not None else tv("rust-cram.time")

rec = {
    "name": name,
    "result": result,
    "n_variants": int(m.group(1)) if m else None,
    "fingerprint": fp,
    "head": subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
    "date": datetime.datetime.now().astimezone().isoformat(timespec="seconds"),
    "cmd": cmd,
    "inputs": inputs_list,
    "java_time": tv("java.time"),
    "rust_time": rust_tv,
    "cpp_time": cpp_tv,
    "compare_head": cmp_txt.splitlines()[:25],
}
if cram_tv is not None:
    rec["rust_cram_time"] = cram_tv
if extra_in is not None:
    rec["extra"] = extra_in
if skip_r.startswith(PRE_EXEC_SKIP):
    extra = rec.get("extra")
    if not isinstance(extra, dict):
        extra = rec["extra"] = {}
    extra["cpp_head"] = [f"CPP: SKIP: {skip_r}"]
elif keep is not None:
    cmp_cpp_path = _safe_child(keep, "compare_cpp.txt")
    if cmp_cpp_path.exists():
        cpp_head = cmp_cpp_path.read_text().splitlines()[:5]
        extra = rec.get("extra")
        if not isinstance(extra, dict):
            extra = rec["extra"] = {}
        extra["cpp_head"] = cpp_head
out = _safe_child(out_dir, f"{name}.json")
out.parent.mkdir(parents=True, exist_ok=True)
out.write_text(json.dumps(rec, indent=2, sort_keys=True) + "\n")
print(out)
