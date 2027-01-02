#!/usr/bin/env python3
"""
harness/verify_public_data.py

Single-pass, Python 3 stdlib-only DAG omnibus verifier for VarDictRust public
sequencing cohorts across Waves 1-8 & v1.2.x/v1.3.x, clinical workflow presets, full
CompatProfile ablation (every switch, only_N & loo_N), Spill == Unspilled, and
Tiled == Untiled conservation across all 17 real-world sequencing modalities.

Key properties:
  - 100% Python 3 standard library (zero PyPI dependencies).
  - Singleflight content/command-addressed RunCache deduplicating shared
    (cohort, mode, flags) invocations across suites (-78% BAM spawns).
  - Reuses on-disk RTG SDF references (GRCh38.d1.vd1.sdf, GRCh38_GIABv3.sdf,
    grch37.sdf) with zero scratch `rtg format` builds.
  - Courteous concurrency bounds: workers * -th <= 12 (default 2 * 4 = 8) and
    <= 2 concurrent `rtg vcfeval` jobs (`RTG_MEM=2G`).
  - Runs the Universal `.var` + `.vcf` + Survival + VCFv4.2 + `bcftools norm`
    + `tabix`/`bcftools view -r` `--tbi`/`--csi` Auditor on every `--compat=off`
    and `--preset` output.
"""

from __future__ import annotations

import argparse
import bisect
import concurrent.futures
from dataclasses import dataclass, field
import gzip
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import signal
import struct
import subprocess
import sys
import tempfile
import threading
import time
from typing import Callable, Iterable, Mapping

_HARNESS_DIR_STR = str(Path(__file__).resolve().parent)
if _HARNESS_DIR_STR not in sys.path:
    sys.path.insert(0, _HARNESS_DIR_STR)
import confusion_ratchet  # noqa: E402

VALID_SUITES = (
    "wave4",
    "wave5",
    "presets",
    "wave6",
    "v120",
    "hifi",
    "ont",
    "rnaseq",
    "ablation",
    "hybrid",
    "tiling",
    "sv_ratchet",
    "all",
)

_BND_LOCUS_PAT = r"(?![*=])[^\x00-\x20\x7f-\U0010ffff,;<>\[\]]+:[1-9][0-9]*"
_BND_ALT_PAT = (
    rf"(?:[ACGTN]+\[{_BND_LOCUS_PAT}\["
    rf"|\[{_BND_LOCUS_PAT}\[[ACGTN]+"
    rf"|[ACGTN]+\]{_BND_LOCUS_PAT}\]"
    rf"|\]{_BND_LOCUS_PAT}\][ACGTN]+)"
)
_SINGLE_ALT_PAT = rf"(?:[ACGTN]+|<[A-Za-z0-9_-]+>|{_BND_ALT_PAT})"
VALID_ALT_RE = re.compile(rf"^{_SINGLE_ALT_PAT}(?:,{_SINGLE_ALT_PAT})*$")
BND_ALT_RE = re.compile(rf"^{_BND_ALT_PAT}$")
CORRUPT_SV_TOKENS = ("<INN>", "<NEL>", "<AUP>", "<INS_CORRUPT>")
CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")
TVAF_RE = re.compile(r"(?:^|;)TVAF=([0-9.eE+-]+)")
DNA_RE = re.compile(r"^[ACGTN]+$")


def resolve_truvari_bin() -> str | None:
    """Resolve Truvari executable from `TRUVARI_BIN` (file or dir), `PATH`, or `truvari-env`."""
    explicit = os.environ.get("TRUVARI_BIN")
    if explicit:
        if os.path.isfile(explicit) and os.access(explicit, os.X_OK):
            return explicit
        if os.path.isdir(explicit):
            cand = os.path.join(explicit, "truvari")
            if os.path.isfile(cand) and os.access(cand, os.X_OK):
                return cand
        return None
    on_path = shutil.which("truvari")
    if on_path:
        return on_path
    conda_root = os.environ.get("CONDA_ROOT") or os.path.join(
        os.path.expanduser("~"), "miniconda3"
    )
    fallback = os.path.join(conda_root, "envs", "truvari-env", "bin", "truvari")
    if os.path.isfile(fallback) and os.access(fallback, os.X_OK):
        return fallback
    return None


def ensure_tool_paths() -> None:
    conda_root = os.environ.get("CONDA_ROOT") or os.path.join(
        os.path.expanduser("~"), "miniconda3"
    )
    g4_bin = os.environ.get("G4_TOOLS_BIN") or os.path.join(
        conda_root, "envs", "g4-tools", "bin"
    )
    oracle_bin = os.path.join(conda_root, "envs", "vardict-oracle", "bin")
    truvari_env = os.environ.get("TRUVARI_BIN")
    if truvari_env and os.path.isfile(truvari_env):
        truvari_dir = os.path.dirname(os.path.abspath(truvari_env))
    elif truvari_env and os.path.isdir(truvari_env):
        truvari_dir = truvari_env
    else:
        truvari_dir = os.path.join(conda_root, "envs", "truvari-env", "bin")
    cur_parts = os.environ.get("PATH", "").split(os.pathsep)
    prepend = []
    for cand in (g4_bin, oracle_bin, truvari_dir):
        if os.path.isdir(cand) and cand not in cur_parts:
            prepend.append(cand)
    if prepend:
        os.environ["PATH"] = os.pathsep.join(prepend + cur_parts)


def resolve_data_root(root_dir: Path) -> Path:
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
            common_path = (root_dir / common).resolve()
            main_root = common_path.parent
            if (main_root / "scratch" / "g4").is_dir():
                return main_root
    except Exception:
        pass
    return root_dir


def expected_vartype(ref_a: str, alt_a: str) -> str:
    if alt_a == ".":
        return ""
    if BND_ALT_RE.match(alt_a):
        return "BND"
    if alt_a.startswith("<"):
        inner = alt_a[1:-1]
        return inner.split("-", 1)[0]
    if len(ref_a) == len(alt_a):
        return "SNV" if len(ref_a) == 1 else "Complex"
    if len(ref_a) == 1 and len(alt_a) > 1 and alt_a.startswith(ref_a):
        return "Insertion"
    if len(alt_a) == 1 and len(ref_a) > 1 and ref_a.startswith(alt_a):
        return "Deletion"
    r, a = ref_a, alt_a
    while len(r) > 1 and len(a) > 1 and r[0] == a[0]:
        r, a = r[1:], a[1:]
    while len(r) > 1 and len(a) > 1 and r[-1] == a[-1]:
        r, a = r[:-1], a[:-1]
    if len(r) == 1 and len(a) > 1 and a.startswith(r):
        return "Insertion"
    if len(a) == 1 and len(r) > 1 and r.startswith(a):
        return "Deletion"
    return "Complex"


MAX_EXPLICIT_SV_SEQ_BP = 32_768


def check_explicit_sv_ceiling(ref: str, alt: str) -> None:
    """The engine materializes explicit SV sequence strictly below 32,768 bp (max 32,767 bp),
    plus one anchor base in the VCF allele, so 32,768 bp alleles are legal."""
    if max(len(ref), len(alt)) > MAX_EXPLICIT_SV_SEQ_BP:
        raise AssertionError(
            f"-L 1000000 exceeded MAX_EXPLICIT_SV_SEQ_BP ({MAX_EXPLICIT_SV_SEQ_BP} bp): "
            f"ref={len(ref)} alt={len(alt)}"
        )


def assert_bam_cram_identical(
    bam: Iterable[str], cram: Iterable[str], label: str
) -> list[str]:
    """BAM and CRAM must emit identical VCF records, including FORMAT/sample columns."""
    bam_rows = [ln.rstrip("\n") for ln in bam if not ln.startswith("#") and ln.strip()]
    cram_rows = [
        ln.rstrip("\n") for ln in cram if not ln.startswith("#") and ln.strip()
    ]
    if not bam_rows or bam_rows != cram_rows:
        raise AssertionError(f"{label}: BAM != CRAM")
    return bam_rows


def count_bgzf_blocks(gz_path: str) -> int:
    blocks = 0
    size = os.path.getsize(gz_path)
    with open(gz_path, "rb") as fh:
        pos = 0
        while pos < size:
            hdr = fh.read(12)
            if not hdr:
                break
            if len(hdr) < 12 or hdr[0:2] != b"\x1f\x8b" or (hdr[3] & 4) == 0:
                raise AssertionError(f"{gz_path}: invalid BGZF header at offset {pos}")
            xlen = struct.unpack("<H", hdr[10:12])[0]
            extra = fh.read(xlen)
            bsize = None
            idx = 0
            while idx + 4 <= len(extra):
                si1, si2, slen = (
                    extra[idx],
                    extra[idx + 1],
                    struct.unpack("<H", extra[idx + 2 : idx + 4])[0],
                )
                if si1 == 66 and si2 == 67 and slen == 2:
                    bsize = struct.unpack("<H", extra[idx + 4 : idx + 6])[0] + 1
                    break
                idx += 4 + slen
            if bsize is None:
                raise AssertionError(f"{gz_path}: missing BGZF BC subfield at {pos}")
            if bsize > 28:
                blocks += 1
            pos += bsize
            fh.seek(pos)
    return blocks


def read_fai_lengths(ref_fa: str) -> dict[str, int]:
    lens: dict[str, int] = {}
    with open(ref_fa + ".fai", "r", encoding="utf-8") as fh:
        for line in fh:
            if line.strip():
                p = line.split("\t")
                lens[p[0]] = int(p[1])
    return lens


def intersect_beds(
    bed_a: str, bed_b: str, out_bed: str, max_a_lines: int | None = None
) -> list[str]:
    b_map: dict[str, list[tuple[int, int]]] = {}
    with open(bed_b, "r", encoding="utf-8") as fh:
        for line in fh:
            if line.strip() and not line.startswith("#"):
                p = line.split("\t")
                b_map.setdefault(p[0], []).append((int(p[1]), int(p[2])))
    for c in b_map:
        b_map[c].sort()

    raw: dict[str, list[tuple[int, int]]] = {}
    with open(bed_a, "r", encoding="utf-8") as fh:
        for idx, line in enumerate(fh):
            if max_a_lines is not None and idx >= max_a_lines:
                break
            if line.strip() and not line.startswith("#"):
                p = line.split("\t")
                c, s, e = p[0], int(p[1]), int(p[2])
                for bs, be in b_map.get(c, []):
                    if bs >= e:
                        break
                    if be > s:
                        lo, hi = max(s, bs), min(e, be)
                        if hi > lo:
                            raw.setdefault(c, []).append((lo, hi))

    contigs = sorted(raw)
    with open(out_bed, "w", encoding="utf-8") as out:
        for c in contigs:
            ivs = sorted(raw[c])
            cs, ce = ivs[0]
            for s, e in ivs[1:]:
                if s <= ce:
                    ce = max(ce, e)
                else:
                    out.write(f"{c}\t{cs}\t{ce}\n")
                    cs, ce = s, e
            out.write(f"{c}\t{cs}\t{ce}\n")
    return contigs


@dataclass
class AuditStats:
    vcf_files: int = 0
    vcf_rows: int = 0
    var_files: int = 0
    var_rows: int = 0
    bcftools_norm_checks: int = 0
    index_queries: int = 0
    lock: threading.Lock = field(default_factory=threading.Lock)

    def add(
        self,
        vcf_f: int = 0,
        vcf_r: int = 0,
        var_f: int = 0,
        var_r: int = 0,
        norm_c: int = 0,
        idx_q: int = 0,
    ) -> None:
        with self.lock:
            self.vcf_files += vcf_f
            self.vcf_rows += vcf_r
            self.var_files += var_f
            self.var_rows += var_r
            self.bcftools_norm_checks += norm_c
            self.index_queries += idx_q


_MANDATORY_NEXT_TOKEN_FLAGS = frozenset(
    {
        "--reference",
        "--bam",
        "--af-threshold",
        "--name",
        "--region",
        "--tile-size",
        "-insert-size",
        "--insert-size",
        "-insert-std",
        "--insert-std",
        "-ref-extension",
        "--ref-extension",
        "-mfreq",
        "--mfreq",
        "-nmfreq",
        "--nmfreq",
        "-crispr",
        "--crispr",
        "-adaptor",
        "--adaptor",
        "--output",
        "--stats-json",
        "--vcf-pval",
        "--min-splitreads",
        "--vcf-af",
        "--vcf-min-depth",
        "--vcf-min-vd",
        "--vcf-qmean",
        "--vcf-mapq",
        "--vcf-pmean",
        "--vcf-sn",
        "--vcf-max-nm",
        "--vcf-gt-freq",
        "--vcf-msi",
        "--vcf-cluster-dist",
        "-trim",
        "--trim",
        "-VS",
        "--VS",
        "-downsample",
        "--downsample",
    }
)
_SINGLE_DASH_BOOL_OR_OPT_LONG_FLAGS = frozenset(
    {
        "-th",
        "-UN",
        "-sp",
        "-fisher",
        "-chimeric",
        "-deldupvar",
        "-nosv",
        "-splice",
        "-header",
        "-dedup",
        "-debug",
        "-verbose",
        "-amplicon",
        "-DP",
        "-default-printer",
        "-defaultPrinter",
        "-pass-only",
        "-vcfpass",
        "-paired-strict",
        "-vcf-all-alleles",
        "-all-alleles",
        "-vcfall",
        "-orientation-bias",
        "-noise-model",
        "-methylation",
        "-hotspot",
        "-no-pstd-filter",
        "-no-end",
        "-noend",
        "-vcf",
        "-amplicon-single-primer",
        "-tbi",
        "-csi",
        "-index",
        "-parity",
        "-compat",
        "-preset",
        "-completions",
        "-manpage",
        "-threads",
        "-emit-intermediate",
        "-version",
        "-help",
    }
)
_BOOL_SHORT_CHARS = frozenset("H?hvipDt3KuUy")
_VALUE_SHORT_CHARS = frozenset("GbfNRcSEsegrqQPmMVLxXBoOIFwWAYJjdnTZ")


def _flag_consumes_next_token(arg: str, next_tok: str | None) -> bool:
    if "=" in arg or next_tok is None:
        return False
    if arg in ("--compat", "--completions", "--preset"):
        return not next_tok.startswith("-")
    if arg in _MANDATORY_NEXT_TOKEN_FLAGS:
        return True
    if (
        not arg.startswith("-")
        or len(arg) < 2
        or arg.startswith("--")
        or arg in _SINGLE_DASH_BOOL_OR_OPT_LONG_FLAGS
        or (arg.startswith("-th") and arg[3:].isdigit())
    ):
        return False
    rest = arg[1:]
    for idx, ch in enumerate(rest):
        if ch in _VALUE_SHORT_CHARS:
            return idx == len(rest) - 1
        if ch in ("z", "k", "a"):
            return False
        if ch in _BOOL_SHORT_CHARS:
            continue
        return False
    return False


def _scan_ob_flag(
    args: tuple[str, ...] | list[str],
    preset_name: str | None = None,
) -> tuple[str | None, bool]:
    eff_preset = preset_name.lower() if preset_name is not None else None
    explicit_mode: str | None = None
    explicit_learned = False
    saw_explicit = False
    i = 0
    n = len(args)
    while i < n:
        a = args[i]
        if a == "--":
            break
        if (
            a == "--preset"
            and eff_preset is None
            and i + 1 < n
            and not args[i + 1].startswith("-")
        ):
            eff_preset = args[i + 1].lower()
        elif a.startswith("--preset=") and eff_preset is None:
            eff_preset = a.split("=", 1)[1].lower()
        elif a == "--orientation-bias":
            if not saw_explicit:
                saw_explicit = True
                explicit_mode = "filter"
                explicit_learned = False
        elif a.startswith("--orientation-bias="):
            if not saw_explicit:
                saw_explicit = True
                val = a.split("=", 1)[1].lower()
                if val == "off":
                    explicit_mode = None
                    explicit_learned = False
                elif val == "annotate":
                    explicit_mode = "annotate"
                    explicit_learned = False
                elif val == "learn" or val.startswith("learn:"):
                    explicit_mode = "filter"
                    explicit_learned = True
                else:
                    explicit_mode = "filter"
                    explicit_learned = False
        nxt = args[i + 1] if i + 1 < n else None
        i += 2 if _flag_consumes_next_token(a, nxt) else 1
    if saw_explicit:
        return explicit_mode, explicit_learned
    if eff_preset in ("somatic", "wes", "ctdna"):
        return "filter", True
    return None, False


def detect_ob_mode(
    args: tuple[str, ...] | list[str],
    preset_name: str | None = None,
) -> str | None:
    return _scan_ob_flag(args, preset_name)[0]


def detect_learned_ob(
    args: tuple[str, ...] | list[str],
    preset_name: str | None = None,
) -> bool:
    return _scan_ob_flag(args, preset_name)[1]


def detect_hotspot(args: tuple[str, ...] | list[str]) -> bool:
    saw_explicit = False
    active = False
    i = 0
    n = len(args)
    while i < n:
        a = args[i]
        if a == "--":
            break
        if a == "--hotspot":
            if not saw_explicit:
                saw_explicit = True
                active = True
        elif a.startswith("--hotspot="):
            if not saw_explicit:
                saw_explicit = True
                val = a.split("=", 1)[1].lower()
                active = val not in ("off", "none", "false")
        nxt = args[i + 1] if i + 1 < n else None
        i += 2 if _flag_consumes_next_token(a, nxt) else 1
    return active


def detect_compat_target(
    args: tuple[str, ...] | list[str],
    preset_name: str | None = None,
) -> str | None:
    eff_preset = preset_name.lower() if preset_name is not None else None
    explicit_compat: str | None = None
    i = 0
    n = len(args)
    while i < n:
        a = args[i]
        if a == "--":
            break
        if (
            a == "--preset"
            and eff_preset is None
            and i + 1 < n
            and not args[i + 1].startswith("-")
        ):
            eff_preset = args[i + 1].lower()
        elif a.startswith("--preset=") and eff_preset is None:
            eff_preset = a.split("=", 1)[1].lower()
        elif (
            a == "--compat"
            and explicit_compat is None
            and i + 1 < n
            and not args[i + 1].startswith("-")
        ):
            raw = args[i + 1].lower()
            explicit_compat = f"v{raw}" if raw in ("1.1", "1.2", "1.3") else raw
        elif a.startswith("--compat=") and explicit_compat is None:
            raw = a.split("=", 1)[1].lower()
            explicit_compat = f"v{raw}" if raw in ("1.1", "1.2", "1.3") else raw
        nxt = args[i + 1] if i + 1 < n else None
        i += 2 if _flag_consumes_next_token(a, nxt) else 1
    if explicit_compat in ("off", "v1.1", "v1.2", "v1.3"):
        return explicit_compat
    if eff_preset is not None and explicit_compat is None:
        return "off"
    return None


def detect_noise_mode(
    args: tuple[str, ...] | list[str],
    preset_name: str | None = None,
) -> str | None:
    eff_preset = preset_name.lower() if preset_name is not None else None
    explicit_mode: str | None = None
    saw_explicit = False
    i = 0
    n = len(args)
    while i < n:
        a = args[i]
        if a == "--":
            break
        if (
            a == "--preset"
            and eff_preset is None
            and i + 1 < n
            and not args[i + 1].startswith("-")
        ):
            eff_preset = args[i + 1].lower()
        elif a.startswith("--preset=") and eff_preset is None:
            eff_preset = a.split("=", 1)[1].lower()
        elif a == "--noise-model":
            if not saw_explicit:
                saw_explicit = True
                explicit_mode = "filter"
        elif a.startswith("--noise-model="):
            if not saw_explicit:
                saw_explicit = True
                val = a.split("=", 1)[1].lower()
                if val == "off":
                    explicit_mode = None
                elif val == "annotate":
                    explicit_mode = "annotate"
                else:
                    explicit_mode = "filter"
        nxt = args[i + 1] if i + 1 < n else None
        i += 2 if _flag_consumes_next_token(a, nxt) else 1
    if saw_explicit:
        return explicit_mode
    if eff_preset in ("somatic", "hifi", "ont", "ultima"):
        return "filter"
    return None


def detect_methylation(args: tuple[str, ...] | list[str]) -> bool:
    i = 0
    n = len(args)
    while i < n:
        a = args[i]
        if a == "--":
            break
        if a == "--methylation":
            return True
        nxt = args[i + 1] if i + 1 < n else None
        i += 2 if _flag_consumes_next_token(a, nxt) else 1
    return False


def audit_compat_off_vcf(
    label: str,
    vcf_source: str,
    ref_fa: str,
    *,
    is_gz_path: bool = False,
    is_paired: bool = False,
    allow_noend: bool = False,
    is_pileup: bool = False,
    pass_only: bool = False,
    compat_target: str = "off",
    preset_name: str | None = None,
    ob_mode: str | None = None,
    has_learned_ob: bool = False,
    noise_mode: str | None = None,
    has_methylation: bool = False,
    has_hotspot: bool = False,
    query_region: str | None = None,
    check_bcftools_norm: bool = True,
    stats: AuditStats | None = None,
) -> tuple[list[str], list[str]]:
    """Universal VCFv4.2, 5' left-alignment, accounting, bcftools norm & index auditor."""
    if is_gz_path:
        with gzip.open(vcf_source, "rt", encoding="utf-8") as fh:
            all_lines = [ln.rstrip("\n") for ln in fh]
    else:
        all_lines = [ln.rstrip("\n") for ln in vcf_source.splitlines()]

    hdrs = [ln for ln in all_lines if ln.startswith("#")]
    recs = [ln for ln in all_lines if ln and not ln.startswith("#")]
    if len(hdrs) < 4 or hdrs[0] != "##fileformat=VCFv4.2":
        raise AssertionError(f"{label}: invalid VCFv4.2 header: {hdrs[:3]}")
    if f"##VarDictRustCompat={compat_target}" not in hdrs[:5]:
        raise AssertionError(
            f"{label}: missing ##VarDictRustCompat={compat_target} header"
        )
    if preset_name is not None and f"##VarDictRustPreset={preset_name}" not in hdrs[:6]:
        raise AssertionError(
            f"{label}: missing ##VarDictRustPreset={preset_name} header"
        )
    if has_learned_ob and not any(
        h.startswith("##VarDictRustOrientationPrior=model=NetAsym12;") for h in hdrs[:7]
    ):
        raise AssertionError(
            f"{label}: missing ##VarDictRustOrientationPrior=model=NetAsym12;... header"
        )
    if not has_learned_ob and any(
        h.startswith("##VarDictRustOrientationPrior=") for h in hdrs
    ):
        raise AssertionError(
            f"{label}: unexpected ##VarDictRustOrientationPrior= header"
        )
    if has_hotspot and not any(
        h.startswith("##INFO=<ID=HOTSPOT,Number=0,Type=Flag,") for h in hdrs
    ):
        raise AssertionError(
            f"{label}: missing ##INFO=<ID=HOTSPOT,Number=0,Type=Flag,...> header"
        )
    if any(h.startswith("##VarDictRustUmi") for h in hdrs):
        raise AssertionError(
            f"{label}: unexpected ##VarDictRustUmi header line emitted"
        )
    if ob_mode in ("filter", "annotate"):
        for req_hdr in (
            "##INFO=<ID=OBP,",
            "##INFO=<ID=SOB,",
            "##FORMAT=<ID=F1R2,Number=R,",
            "##FORMAT=<ID=F2R1,Number=R,",
        ):
            if not any(h.startswith(req_hdr) for h in hdrs):
                raise AssertionError(f"{label}: missing {req_hdr}... header")
        has_ob_flt = any(h.startswith("##FILTER=<ID=OrientationBias,") for h in hdrs)
        if ob_mode == "annotate" and has_ob_flt:
            raise AssertionError(
                f"{label}: --orientation-bias=annotate must omit ##FILTER=<ID=OrientationBias,...>"
            )
        if ob_mode == "filter" and not has_ob_flt:
            raise AssertionError(
                f"{label}: --orientation-bias missing ##FILTER=<ID=OrientationBias,...>"
            )
    if noise_mode in ("filter", "annotate"):
        if not any(h.startswith("##INFO=<ID=ERRP,") for h in hdrs):
            raise AssertionError(f"{label}: missing ##INFO=<ID=ERRP,...> header")
        has_pn_flt = any(h.startswith("##FILTER=<ID=PolymerNoise,") for h in hdrs)
        if noise_mode == "annotate" and has_pn_flt:
            raise AssertionError(
                f"{label}: --noise-model=annotate must omit ##FILTER=<ID=PolymerNoise,...>"
            )
        if noise_mode == "filter" and not has_pn_flt:
            raise AssertionError(
                f"{label}: --noise-model missing ##FILTER=<ID=PolymerNoise,...>"
            )
    if has_methylation:
        if not any(h.startswith("##INFO=<ID=DMETH,") for h in hdrs):
            raise AssertionError(f"{label}: missing ##INFO=<ID=DMETH,...> header")
        if not any(h.startswith("##FORMAT=<ID=METH,Number=R,") for h in hdrs):
            raise AssertionError(
                f"{label}: missing ##FORMAT=<ID=METH,Number=R,...> header"
            )
    is_long_read_preset = preset_name in ("hifi", "ont")
    has_hybrid_lr = any(
        h.startswith("##VarDictRustHybrid=platforms=")
        and any(t in ("hifi", "ont") for t in h.split("=", 2)[2].split(","))
        for h in hdrs
    )
    is_long_read_effective = is_long_read_preset or has_hybrid_lr
    ps_hdr_exact = (
        '##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set identifier">'
    )
    if is_long_read_effective:
        if ps_hdr_exact not in hdrs:
            raise AssertionError(
                f"{label}: missing {ps_hdr_exact} header on --preset {preset_name} (hybrid_lr={has_hybrid_lr})"
            )
        if not any(h.startswith("##FILTER=<ID=HapBias,") for h in hdrs):
            raise AssertionError(
                f"{label}: missing ##FILTER=<ID=HapBias,...> header on --preset {preset_name} (hybrid_lr={has_hybrid_lr})"
            )
    else:
        if any(h.startswith("##FORMAT=<ID=PS,") for h in hdrs):
            raise AssertionError(
                f"{label}: unexpected ##FORMAT=<ID=PS,...> header outside --preset hifi|ont or long-read hybrid"
            )
    has_hybrid_hdr = any(h.startswith("##VarDictRustHybrid=platforms=") for h in hdrs)
    if has_hybrid_hdr:
        for req_hdr in (
            "##INFO=<ID=PLAT_SUP,",
            "##INFO=<ID=PLAT_VAF,",
            "##FILTER=<ID=PlatformDiscordance,",
            "##FILTER=<ID=RnaOnly,",
        ):
            if not any(h.startswith(req_hdr) for h in hdrs):
                raise AssertionError(f"{label}: missing {req_hdr}... header")
    has_pre_vcf_drop_hdr = any(h.startswith("##FILTER=<ID=PreVcfDrop,") for h in hdrs)
    expect_pre_vcf_drop_hdr = compat_target == "off" and not is_pileup and not pass_only
    if expect_pre_vcf_drop_hdr and not has_pre_vcf_drop_hdr:
        raise AssertionError(
            f"{label}: missing ##FILTER=<ID=PreVcfDrop,...> header under --compat=off"
        )
    if not expect_pre_vcf_drop_hdr and has_pre_vcf_drop_hdr:
        raise AssertionError(
            f"{label}: unexpected ##FILTER=<ID=PreVcfDrop,...> header (compat={compat_target}, pileup={is_pileup}, pass_only={pass_only})"
        )

    seen_somatic: dict[tuple[str, int, int, str, str], str] = {}
    for line in recs:
        cols = line.split("\t")
        if len(cols) < 10:
            raise AssertionError(f"{label}: truncated VCF line: {line}")
        chrom, pos_s, ref_a, alt_a, qual_s, _flt, info_s, fmt_s = (
            cols[0],
            cols[1],
            cols[3],
            cols[4],
            cols[5],
            cols[6],
            cols[7],
            cols[8],
        )
        pos = int(pos_s)
        if pos < 1 or not ref_a:
            raise AssertionError(f"{label}: invalid POS/REF in {line}")
        if float(qual_s) < 0.0:
            raise AssertionError(f"{label}: negative QUAL in {line}")
        for bad_tok in CORRUPT_SV_TOKENS:
            if bad_tok in alt_a:
                raise AssertionError(f"{label}: corrupt SV token {bad_tok} in {line}")
        if alt_a != "." and not VALID_ALT_RE.match(alt_a):
            raise AssertionError(f"{label}: non-canonical ALT={alt_a!r} in {line}")

        kv = dict(x.split("=", 1) for x in info_s.split(";") if "=" in x)
        if "HICNT" in kv and "VD" in kv:
            hicnt, vd_i = int(kv["HICNT"]), int(kv["VD"])
            hi_bound = int(kv["DP"]) if alt_a == "." else vd_i
            if not (0 <= hicnt <= hi_bound):
                raise AssertionError(
                    f"{label}: INFO HICNT={hicnt} outside [0, {hi_bound}]: {line}"
                )

        alt_tokens = [] if alt_a == "." else alt_a.split(",")
        is_bnd = kv.get("SVTYPE") == "BND" or any(
            BND_ALT_RE.match(a) for a in alt_tokens
        )
        is_sv = alt_a.startswith("<")
        if is_bnd:
            if not alt_tokens or not all(BND_ALT_RE.match(a) for a in alt_tokens):
                raise AssertionError(
                    f"{label}: SVTYPE=BND with non-BND ALT={alt_a!r}: {line}"
                )
            if len(ref_a) != 1 or ref_a not in ("A", "C", "G", "T", "N"):
                raise AssertionError(
                    f"{label}: BND non-1bp REF={ref_a!r}: {line}"
                )
            if kv.get("SVTYPE") != "BND":
                raise AssertionError(
                    f"{label}: BND record missing SVTYPE=BND: {line}"
                )
            for req_k in ("MATEID", "EVENT"):
                if not kv.get(req_k):
                    raise AssertionError(
                        f"{label}: BND record missing {req_k}: {line}"
                    )
            for forbidden_k in ("END", "SVLEN"):
                if forbidden_k in kv:
                    raise AssertionError(
                        f"{label}: BND record leaked INFO/{forbidden_k}: {line}"
                    )
            if "TYPE" in kv and kv["TYPE"] != "BND":
                raise AssertionError(
                    f"{label}: BND stale TYPE={kv['TYPE']} (expected BND): {line}"
                )
        elif is_sv:
            if len(ref_a) != 1 or ref_a not in ("A", "C", "G", "T", "N"):
                raise AssertionError(
                    f"{label}: symbolic SV non-1bp REF={ref_a!r}: {line}"
                )
            if allow_noend:
                if "END" in kv:
                    raise AssertionError(
                        f"{label}: --noend failed to suppress INFO/END: {line}"
                    )
            else:
                for req_k in ("END", "SVTYPE", "SVLEN"):
                    if req_k not in kv:
                        raise AssertionError(
                            f"{label}: symbolic SV missing {req_k}: {line}"
                        )
                end_p = int(kv["END"])
                svlen = int(kv["SVLEN"])
                if alt_a == "<INS>":
                    if end_p != pos or svlen <= 0:
                        raise AssertionError(
                            f"{label}: <INS> END != POS or non-positive SVLEN ({pos}..{end_p}, {svlen}): {line}"
                        )
                else:
                    if end_p <= pos or (end_p - pos) != abs(svlen):
                        raise AssertionError(
                            f"{label}: SV END-POS != abs(SVLEN) ({pos}..{end_p}, {svlen}): {line}"
                        )
                    if alt_a == "<DEL>" and svlen >= 0:
                        raise AssertionError(
                            f"{label}: <DEL> non-negative SVLEN={svlen}"
                        )
                    if alt_a in ("<DUP>", "<INV>") and svlen <= 0:
                        raise AssertionError(
                            f"{label}: {alt_a} non-positive SVLEN={svlen}"
                        )
        else:
            if "END" in kv:
                raise AssertionError(f"{label}: non-SV record leaked INFO/END: {line}")
            for single_alt in alt_a.split(","):
                if single_alt == "." or single_alt.startswith("<"):
                    continue
                if not is_pileup and ref_a == single_alt:
                    raise AssertionError(
                        f"{label}: non-pileup REF == ALT ({ref_a}): {line}"
                    )
                if compat_target != "v1.1":
                    if len(ref_a) != len(single_alt):
                        if (
                            len(ref_a) > 1
                            and len(single_alt) > 1
                            and ref_a[0] == single_alt[0]
                        ):
                            raise AssertionError(
                                f"{label}: redundant 5' prefix {ref_a}->{single_alt}: {line}"
                            )
                        if (
                            pos > 1
                            and len(ref_a) > 1
                            and len(single_alt) > 1
                            and ref_a[-1] == single_alt[-1]
                        ):
                            raise AssertionError(
                                f"{label}: untrimmed 3' suffix {ref_a}->{single_alt}: {line}"
                            )
                    elif "," not in alt_a:
                        if int(kv.get("SHIFT3", "0")) > 0:
                            raise AssertionError(
                                f"{label}: substitution leaked SHIFT3>0: {line}"
                            )
            if "," not in alt_a and alt_a != "." and "TYPE" in kv:
                exp_t = expected_vartype(ref_a, alt_a)
                if kv["TYPE"] != exp_t:
                    raise AssertionError(
                        f"{label}: stale TYPE={kv['TYPE']} (expected {exp_t}): {line}"
                    )

        fmt_keys = fmt_s.split(":")
        if is_long_read_effective:
            if "PS" not in fmt_keys:
                raise AssertionError(
                    f"{label}: missing FORMAT/PS on --preset {preset_name} record (hybrid_lr={has_hybrid_lr}): {line}"
                )
        elif "PS" in fmt_keys:
            raise AssertionError(
                f"{label}: unexpected FORMAT/PS outside --preset hifi|ont or long-read hybrid: {line}"
            )
        n_alt = 0 if alt_a == "." else len(alt_a.split(","))
        if has_hybrid_hdr and ("PLAT_SUP" in kv or "PLAT_VAF" in kv):
            if "PLAT_SUP" not in kv or "PLAT_VAF" not in kv:
                raise AssertionError(
                    f"{label}: partial hybrid INFO (need both PLAT_SUP and PLAT_VAF): {line}"
                )
            sup_map: dict[str, tuple[int, int]] = {}
            vd_sum = 0
            for tok in kv["PLAT_SUP"].split(","):
                tag_s, ratio_s = tok.split(":", 1)
                pvd_s, pdp_s = ratio_s.split("/", 1)
                pvd_i, pdp_i = int(pvd_s), int(pdp_s)
                if not tag_s or pvd_i < 0 or pdp_i < 0 or pvd_i > pdp_i:
                    raise AssertionError(
                        f"{label}: malformed PLAT_SUP token {tok!r}: {line}"
                    )
                if tag_s in sup_map:
                    raise AssertionError(
                        f"{label}: duplicate PLAT_SUP tag {tag_s!r}: {line}"
                    )
                sup_map[tag_s] = (pvd_i, pdp_i)
                vd_sum += pvd_i
            if "VD" in kv and int(kv["VD"]) > 0 and alt_a != "." and vd_sum <= 0:
                raise AssertionError(
                    f"{label}: PLAT_SUP has zero total VD on VD={kv['VD']} record: {line}"
                )
            vaf_map: dict[str, str] = {}
            for tok in kv["PLAT_VAF"].split(","):
                tag_s, vaf_s = tok.split(":", 1)
                if not tag_s or tag_s in vaf_map:
                    raise AssertionError(
                        f"{label}: malformed/duplicate PLAT_VAF token {tok!r}: {line}"
                    )
                vaf_map[tag_s] = vaf_s
            if set(sup_map) != set(vaf_map):
                raise AssertionError(
                    f"{label}: PLAT_SUP/PLAT_VAF tag mismatch ({sorted(sup_map)} vs {sorted(vaf_map)}): {line}"
                )
            for tag_s, (pvd_i, pdp_i) in sup_map.items():
                vaf_s = vaf_map[tag_s]
                if pdp_i == 0:
                    if vaf_s != ".":
                        raise AssertionError(
                            f"{label}: expected PLAT_VAF {tag_s}:. when dp==0, got {vaf_s!r}: {line}"
                        )
                else:
                    if vaf_s == ".":
                        raise AssertionError(
                            f"{label}: unexpected PLAT_VAF {tag_s}:. when dp=={pdp_i}: {line}"
                        )
                    vaf_f = float(vaf_s)
                    exp_vaf = pvd_i / pdp_i
                    if not (0.0 <= vaf_f <= 1.0) or abs(vaf_f - exp_vaf) > 0.000051:
                        raise AssertionError(
                            f"{label}: PLAT_VAF {tag_s}:{vaf_s} != {pvd_i}/{pdp_i} ({exp_vaf:.4f}): {line}"
                        )
        has_ob_fields = (
            ob_mode in ("filter", "annotate")
            or "OBP" in kv
            or "SOB" in kv
            or "F1R2" in fmt_keys
            or "F2R1" in fmt_keys
        )
        if ob_mode == "annotate" and "OrientationBias" in _flt.split(";"):
            raise AssertionError(
                f"{label}: --orientation-bias=annotate stamped OrientationBias filter: {line}"
            )
        if has_ob_fields:
            if "OBP" not in kv or "SOB" not in kv:
                raise AssertionError(
                    f"{label}: missing INFO OBP/SOB on orientation-bias record: {line}"
                )
            obp_v = float(kv["OBP"])
            sob_v = float(kv["SOB"])
            if not (0.0 <= obp_v <= 1.0) or not (0.0 <= sob_v <= 1.0):
                raise AssertionError(
                    f"{label}: OBP={obp_v}/SOB={sob_v} outside [0.0, 1.0]: {line}"
                )
        has_noise_fields = noise_mode in ("filter", "annotate") or "ERRP" in kv
        if noise_mode == "annotate" and "PolymerNoise" in _flt.split(";"):
            raise AssertionError(
                f"{label}: --noise-model=annotate stamped PolymerNoise filter: {line}"
            )
        if has_noise_fields:
            if "ERRP" not in kv:
                raise AssertionError(
                    f"{label}: missing INFO ERRP on noise-model record: {line}"
                )
            errp_v = float(kv["ERRP"])
            if not (0.0 <= errp_v <= 1.0):
                raise AssertionError(
                    f"{label}: ERRP={errp_v} outside [0.0, 1.0]: {line}"
                )
        has_meth_fields = has_methylation or "DMETH" in kv or "METH" in fmt_keys
        if "DMETH" in kv:
            dmeth_v = float(kv["DMETH"])
            if not (-1.0 <= dmeth_v <= 1.0):
                raise AssertionError(
                    f"{label}: DMETH={dmeth_v} outside [-1.0, 1.0]: {line}"
                )
        any_vd_pos = False
        any_alt_gt = False
        for smp in cols[9:]:
            vals = dict(zip(fmt_keys, smp.split(":")))
            dp = int(vals["DP"])
            vd = int(vals["VD"])
            ad = [int(x) for x in vals["AD"].split(",")]
            ald = [int(x) for x in vals["ALD"].split(",")]
            if vd > dp or dp < sum(ad) or sum(ald) != vd:
                raise AssertionError(
                    f"{label}: sample accounting violation (DP={dp}, VD={vd}, AD={ad}, ALD={ald}): {line}"
                )
            if vals["GT"] == "1/0":
                raise AssertionError(f"{label}: non-canonical 1/0 GT: {line}")
            if is_long_read_effective:
                ps_tok = vals.get("PS", "")
                if "|" in vals["GT"]:
                    if vals["GT"] not in ("0|1", "1|0", "1|1"):
                        raise AssertionError(
                            f"{label}: unexpected phased GT={vals['GT']!r}: {line}"
                        )
                    if not (ps_tok.isdigit() and int(ps_tok) > 0):
                        raise AssertionError(
                            f"{label}: phased GT={vals['GT']!r} requires positive integer FORMAT/PS, got {ps_tok!r}: {line}"
                        )
                else:
                    if ps_tok != ".":
                        raise AssertionError(
                            f"{label}: unphased GT={vals['GT']!r} requires FORMAT/PS='.', got {ps_tok!r}: {line}"
                        )
            elif "|" in vals["GT"]:
                raise AssertionError(
                    f"{label}: unexpected phased GT={vals['GT']!r} outside --preset hifi|ont or long-read hybrid: {line}"
                )
            exp_ad = 1 + n_alt
            if len(ad) != exp_ad:
                raise AssertionError(
                    f"{label}: AD length {len(ad)} != {exp_ad}: {line}"
                )
            if has_ob_fields:
                if "F1R2" not in vals or "F2R1" not in vals:
                    raise AssertionError(
                        f"{label}: missing FORMAT F1R2/F2R1 on orientation-bias record: {line}"
                    )
                f1r2 = [int(x) for x in vals["F1R2"].split(",")]
                f2r1 = [int(x) for x in vals["F2R1"].split(",")]
                rd_pair = [int(x) for x in vals["RD"].split(",")]
                if len(f1r2) != exp_ad or len(f2r1) != exp_ad:
                    raise AssertionError(
                        f"{label}: F1R2/F2R1 Number=R length {len(f1r2)}/{len(f2r1)} != {exp_ad}: {line}"
                    )
                if min(f1r2) < 0 or min(f2r1) < 0:
                    raise AssertionError(
                        f"{label}: negative F1R2={f1r2}/F2R1={f2r1}: {line}"
                    )
                if not (0 <= f1r2[0] + f2r1[0] <= sum(rd_pair)):
                    raise AssertionError(
                        f"{label}: ref F1R2+F2R1 ({f1r2[0]}+{f2r1[0]}) > RD ({sum(rd_pair)}): {line}"
                    )
                for j_idx, ad_j in enumerate(ad):
                    if not (0 <= f1r2[j_idx] + f2r1[j_idx] <= ad_j):
                        raise AssertionError(
                            f"{label}: allele[{j_idx}] F1R2+F2R1 ({f1r2[j_idx]}+{f2r1[j_idx]}) > AD[{j_idx}] ({ad_j}): {line}"
                        )
                if n_alt == 1 and not (0 <= f1r2[1] + f2r1[1] <= vd):
                    raise AssertionError(
                        f"{label}: alt F1R2+F2R1 ({f1r2[1]}+{f2r1[1]}) > VD ({vd}): {line}"
                    )
            if has_meth_fields:
                if "METH" not in vals:
                    raise AssertionError(f"{label}: missing FORMAT METH: {line}")
                meth_toks = vals["METH"].split(",")
                if len(meth_toks) != exp_ad:
                    raise AssertionError(
                        f"{label}: METH Number=R length {len(meth_toks)} != {exp_ad}: {line}"
                    )
                for m_tok in meth_toks:
                    if m_tok != ".":
                        m_val = float(m_tok)
                        if not (0.0 <= m_val <= 1.0):
                            raise AssertionError(
                                f"{label}: METH={m_val} outside [0.0, 1.0]: {line}"
                            )
            if vd > 0:
                any_vd_pos = True
            if "1" in vals["GT"]:
                any_alt_gt = True
        if alt_a != "." and any_vd_pos and not any_alt_gt:
            raise AssertionError(
                f"{label}: unobserved ALT (all GT=0/0 with VD>0): {line}"
            )

        if is_paired and compat_target != "v1.1":
            status = kv.get("STATUS", "")
            for single_alt in alt_a.split(","):
                end_k = int(kv.get("END", pos)) if single_alt.startswith("<") else pos
                skey = (chrom, pos, end_k, ref_a, single_alt)
                if skey in seen_somatic:
                    raise AssertionError(
                        f"{label}: duplicate somatic shadow collision {skey}: {seen_somatic[skey]} vs {status}"
                    )
                seen_somatic[skey] = status

    norm_done = 0
    if check_bcftools_norm and recs and not allow_noend:
        needs_crispr_hdr = any(
            ";CRISPR=" in r or r.startswith("CRISPR=") for r in recs
        ) and not any(h.startswith("##INFO=<ID=CRISPR,") for h in hdrs)
        if is_gz_path and not needs_crispr_hdr:
            split_vcf = subprocess.check_output(
                ["bcftools", "norm", "-m", "-any", vcf_source],
                stderr=subprocess.DEVNULL,
                text=True,
            )
        else:
            norm_lines = list(all_lines)
            if needs_crispr_hdr:
                chrom_i = next(
                    i for i, ln in enumerate(norm_lines) if ln.startswith("#CHROM\t")
                )
                norm_lines.insert(
                    chrom_i,
                    '##INFO=<ID=CRISPR,Number=1,Type=Integer,Description="CRISPR cut-site distance">',
                )
            split_vcf = subprocess.check_output(
                ["bcftools", "norm", "-m", "-any", "-"],
                input="\n".join(norm_lines) + "\n",
                stderr=subprocess.DEVNULL,
                text=True,
            )
        norm_cmd = ["bcftools", "norm", "--check-ref", "e", "-f", ref_fa]
        if needs_crispr_hdr:
            norm_cmd.append("-N")
        norm_cmd.append("-")
        norm_vcf = subprocess.check_output(
            norm_cmd,
            input=split_vcf,
            stderr=subprocess.DEVNULL,
            text=True,
        )
        split_recs = [
            ln.split("\t", 5)[:5]
            for ln in split_vcf.splitlines()
            if ln and not ln.startswith("#")
        ]
        norm_recs = [
            ln.split("\t", 5)[:5]
            for ln in norm_vcf.splitlines()
            if ln and not ln.startswith("#")
        ]
        c_split = [
            r
            for r in split_recs
            if r[4] != "." and not r[4].startswith("<") and not BND_ALT_RE.match(r[4])
        ]
        c_norm = [
            r
            for r in norm_recs
            if r[4] != "." and not r[4].startswith("<") and not BND_ALT_RE.match(r[4])
        ]
        if len(split_recs) != len(norm_recs) or len(c_split) != len(c_norm):
            raise AssertionError(
                f"{label}: bcftools norm record count mismatch (total {len(split_recs)} vs {len(norm_recs)}, concrete {len(c_split)} vs {len(c_norm)})"
            )
        for s_cols, n_cols in zip(c_split, c_norm) if compat_target != "v1.1" else ():
            s_chr, s_pos_s, _, s_ref, s_alt = s_cols
            n_chr, n_pos_s, _, n_ref, n_alt = n_cols
            t_pos = int(s_pos_s)
            t_ref, t_alt = s_ref, s_alt
            while len(t_ref) > 1 and len(t_alt) > 1 and t_ref[-1] == t_alt[-1]:
                t_ref = t_ref[:-1]
                t_alt = t_alt[:-1]
            while len(t_ref) > 1 and len(t_alt) > 1 and t_ref[0] == t_alt[0]:
                t_ref = t_ref[1:]
                t_alt = t_alt[1:]
                t_pos += 1
            n_pos = int(n_pos_s)
            if (s_chr, t_pos, t_ref, t_alt) != (n_chr, n_pos, n_ref, n_alt):
                is_stop_before_n = False
                if (
                    s_chr == n_chr
                    and n_pos < t_pos
                    and t_pos > 1
                    and ("N" in n_ref.upper() or "N" in n_alt.upper())
                    and "N" not in t_alt.upper()
                ):
                    faidx_out = subprocess.check_output(
                        [
                            "samtools",
                            "faidx",
                            ref_fa,
                            f"{s_chr}:{t_pos - 1}-{t_pos - 1}",
                        ],
                        text=True,
                    )
                    prev_b = "".join(
                        ln.strip()
                        for ln in faidx_out.splitlines()
                        if not ln.startswith(">")
                    ).upper()
                    if prev_b == "N":
                        span_end = max(t_pos + len(t_ref) - 1, n_pos + len(n_ref) - 1)
                        win_out = subprocess.check_output(
                            [
                                "samtools",
                                "faidx",
                                ref_fa,
                                f"{s_chr}:{n_pos}-{span_end}",
                            ],
                            text=True,
                        )
                        win_seq = "".join(
                            ln.strip()
                            for ln in win_out.splitlines()
                            if not ln.startswith(">")
                        ).upper()
                        off_t = t_pos - n_pos
                        mut_vdr = (
                            win_seq[:off_t]
                            + t_alt.upper()
                            + win_seq[off_t + len(t_ref) :]
                        )
                        mut_bcf = n_alt.upper() + win_seq[len(n_ref) :]
                        is_stop_before_n = mut_vdr == mut_bcf
                if not is_stop_before_n:
                    raise AssertionError(
                        f"{label}: non-canonical allele rewritten by bcftools norm: "
                        f"emitted=({s_chr},{t_pos},{t_ref!r},{t_alt!r}) vs "
                        f"bcftools=({n_chr},{n_pos},{n_ref!r},{n_alt!r})"
                    )
        norm_done = 1

    idx_done = 0
    if is_gz_path:
        if count_bgzf_blocks(vcf_source) < 1:
            raise AssertionError(f"{label}: {vcf_source} has 0 BGZF payload blocks")
        q_reg = query_region
        if q_reg is None and recs:
            fc = recs[0].split("\t")
            q_reg = f"{fc[0]}:{fc[1]}-{fc[1]}"
        if q_reg and (
            os.path.isfile(vcf_source + ".tbi") or os.path.isfile(vcf_source + ".csi")
        ):
            tbx = subprocess.check_output(["tabix", vcf_source, q_reg], text=True)
            bcf = subprocess.check_output(
                ["bcftools", "view", "-H", "-r", q_reg, vcf_source], text=True
            )
            t_keys = [ln.split("\t")[:5] for ln in tbx.splitlines() if ln.strip()]
            b_keys = [ln.split("\t")[:5] for ln in bcf.splitlines() if ln.strip()]
            if t_keys != b_keys:
                raise AssertionError(
                    f"{label}: tabix vs bcftools view -r mismatch on {q_reg} ({len(t_keys)} vs {len(b_keys)})"
                )
            idx_done = 1

    if stats is not None:
        stats.add(vcf_f=1, vcf_r=len(recs), norm_c=norm_done, idx_q=idx_done)
    return hdrs, recs


def _is_symbolic_sv_alt_token(alt: str) -> bool:
    if not (alt.startswith("<") and alt.endswith(">")) or "," in alt:
        return False
    inner = alt[1:-1]
    return (
        bool(inner) and inner != "R,R" and all(c.isalnum() or c in "-_" for c in inner)
    )


def _parse_sv_counts_from_var(sv_cell: str) -> tuple[int, int]:
    if not sv_cell or sv_cell == "0":
        return 0, 0
    parts = sv_cell.split("-")
    try:
        split_c = int(parts[0])
    except ValueError:
        split_c = 0
    try:
        span_c = int(parts[1]) if len(parts) > 1 else 0
    except ValueError:
        span_c = 0
    return split_c, span_c


def audit_compat_off_var(
    label: str,
    var_text: str,
    kind: str,
    *,
    fisher: bool = True,
    has_header: bool = False,
    allow_noend: bool = False,
    vcf_recs: list[str] | None = None,
    vcf_all_alleles: bool = False,
    stats: AuditStats | None = None,
) -> list[str]:
    lines = [ln for ln in var_text.splitlines() if ln.strip()]
    if has_header:
        if not lines:
            raise AssertionError(f"{label}: missing .var header line")
        lines = lines[1:]
    if kind == "simple":
        exp_cols = 38 if fisher else 36
    elif kind == "amplicon":
        exp_cols = 40 if fisher else 38
    elif kind == "somatic":
        exp_cols = 61 if fisher else 55
    else:
        raise ValueError(f"Unknown .var kind {kind!r}")

    expected_var_keys: set[tuple[str, int, int | None, str, str]] = set()
    f_off = 2 if fisher else 0
    for row in lines:
        cols = row.split("\t")
        if len(cols) != exp_cols:
            raise AssertionError(
                f"{label}: expected {exp_cols} .var cols, got {len(cols)}"
            )
        ref_col = cols[5]
        alt_col = cols[6]
        if kind in ("simple", "amplicon"):
            dp, vd = int(cols[7]), int(cols[8])
            rf, rr, vf, vr = int(cols[9]), int(cols[10]), int(cols[11]), int(cols[12])
            pmean, qmean, mq, nm = (
                float(cols[16]),
                float(cols[18]),
                float(cols[20 + f_off]),
                float(cols[27 + f_off]),
            )
            shift3 = int(cols[24 + f_off])
            hicnt = int(cols[28 + f_off])
            hi_bound = dp if (not alt_col or ref_col == alt_col) else vd
            if (
                not (0 <= vd <= dp)
                or min(rf, rr, vf, vr) < 0
                or dp < rf + rr + vd
                or (vf + vr) != vd
                or not (0 <= hicnt <= hi_bound)
            ):
                raise AssertionError(f"{label}: .var accounting violation: {row}")
            if min(pmean, qmean, mq, nm) < 0.0:
                raise AssertionError(f"{label}: negative .var mean metric: {row}")
            if kind == "amplicon":
                gdamp, tlamp = int(cols[34 + f_off]), int(cols[35 + f_off])
                if not (0 <= gdamp <= tlamp):
                    raise AssertionError(
                        f"{label}: amplicon .var gdamp/tlamp violation ({gdamp} vs {tlamp}): {row}"
                    )
        else:
            n_base = 27 if fisher else 25
            shift3 = int(cols[47 if fisher else 43])
            for blk_name, base in (("tumor", 7), ("normal", n_base)):
                dp, vd = int(cols[base]), int(cols[base + 1])
                rf, rr, vf, vr = (
                    int(cols[base + 2]),
                    int(cols[base + 3]),
                    int(cols[base + 4]),
                    int(cols[base + 5]),
                )
                pmean, qmean = float(cols[base + 9]), float(cols[base + 11])
                mq, nm = float(cols[base + 13 + f_off]), float(cols[base + 17 + f_off])
                if (
                    not (0 <= vd <= dp)
                    or min(rf, rr, vf, vr) < 0
                    or dp < rf + rr + vd
                    or (vf + vr) != vd
                ):
                    raise AssertionError(
                        f"{label} ({blk_name}): somatic .var accounting violation: {row}"
                    )
                if min(pmean, qmean, mq, nm) < 0.0:
                    raise AssertionError(
                        f"{label} ({blk_name}): negative somatic .var mean: {row}"
                    )

        if (
            ref_col
            and ref_col != "0"
            and alt_col
            and alt_col != "."
            and "<" not in alt_col
            and len(ref_col) == len(alt_col)
            and shift3 != 0
        ):
            raise AssertionError(
                f"{label}: equal-length concrete allele leaked shift3={shift3}: {row}"
            )

        if ref_col and ref_col != "0":
            if kind == "simple" and "<" in alt_col:
                sv_cell = cols[37 if fisher else 35]
                split_c, span_c = _parse_sv_counts_from_var(sv_cell)
                if split_c < 1 and span_c < 1:
                    continue
            pos_i = int(cols[3])
            end_i = int(cols[4])
            vd_i = int(cols[8])
            if kind != "somatic":
                vcf_alt = "." if (ref_col == alt_col or alt_col == ".") else alt_col
            else:
                vcf_alt = "." if (ref_col == alt_col and vd_i == 0) else alt_col
            sym_end = (
                end_i
                if (_is_symbolic_sv_alt_token(vcf_alt) and not allow_noend)
                else None
            )
            expected_var_keys.add((cols[2], pos_i, sym_end, ref_col, vcf_alt))

    if vcf_recs is not None and vcf_all_alleles:
        actual_vcf_keys: set[tuple[str, int, int | None, str, str]] = set()
        pvd_vcf_keys: set[tuple[str, int, int | None, str, str]] = set()
        for r in vcf_recs:
            vc = r.split("\t")
            v_alt = vc[4]
            flt_tokens = vc[6].split(";")
            v_kv = dict(x.split("=", 1) for x in vc[7].split(";") if "=" in x)
            v_sym_end = (
                int(v_kv["END"])
                if (_is_symbolic_sv_alt_token(v_alt) and "END" in v_kv)
                else None
            )
            key = (vc[0], int(vc[1]), v_sym_end, vc[3], v_alt)
            if "PreVcfDrop" in flt_tokens:
                if "PASS" in flt_tokens:
                    raise AssertionError(
                        f"{label}: PreVcfDrop audit row must never carry PASS: {r}"
                    )
                pvd_vcf_keys.add(key)
            else:
                actual_vcf_keys.add(key)
        if actual_vcf_keys != expected_var_keys:
            only_var = sorted(expected_var_keys - actual_vcf_keys)[:5]
            only_vcf = sorted(actual_vcf_keys - expected_var_keys)[:5]
            raise AssertionError(
                f"{label}: 1:1 .var <-> --vcf-all-alleles survival mismatch "
                f"(var={len(expected_var_keys)} vs vcf={len(actual_vcf_keys)}; "
                f"only_var={only_var}, only_vcf={only_vcf})"
            )
        overlap_pvd = sorted(pvd_vcf_keys & expected_var_keys)[:5]
        if overlap_pvd:
            raise AssertionError(
                f"{label}: PreVcfDrop audit row duplicates surviving .var record: {overlap_pvd}"
            )

    if stats is not None:
        stats.add(var_f=1, var_r=len(lines))
    return lines


@dataclass
class CachedRun:
    out_path: str
    text_cache: str | None = None
    audited: bool = False
    audit_lock: threading.Lock = field(default_factory=threading.Lock)


class RunCache:
    """Thread-safe singleflight DAG cache cutting redundant BAM spawns by ~78%."""

    def __init__(
        self,
        vdr_bin: str,
        work_tmp: str,
        threads_per_job: int,
        max_engine_jobs: int,
        audit_stats: AuditStats,
    ) -> None:
        self.vdr_bin = vdr_bin
        self.cache_dir = os.path.join(work_tmp, "run_cache")
        os.makedirs(self.cache_dir, exist_ok=True)
        self.threads_per_job = threads_per_job
        self.max_engine_jobs = max_engine_jobs
        self.sem = threading.Semaphore(max_engine_jobs)
        self.audit_stats = audit_stats
        self._lock = threading.Lock()
        self._inflight: dict[str, threading.Event] = {}
        self._inflight_base: dict[str, threading.Event] = {}
        self._entries: dict[str, CachedRun] = {}
        self._gz_by_base: dict[str, CachedRun] = {}
        self._errors: dict[str, BaseException] = {}
        self.logical_requests = 0
        self.unique_spawns = 0

    @staticmethod
    def _canonicalize_args(args: tuple[str, ...]) -> list[str]:
        canon: list[str] = []
        for tok in args:
            if (
                not tok.startswith("-")
                and (tok.endswith((".bed", ".bed8", ".region")) or "/" in tok)
                and os.path.isfile(tok)
            ):
                with open(tok, "rb") as fh:
                    bh = hashlib.sha256(fh.read()).hexdigest()[:16]
                canon.append(f"BEDSHA:{bh}")
            else:
                canon.append(tok)
        return canon

    def _make_base_key(
        self,
        ref_fa: str,
        bam_spec: str,
        args: tuple[str, ...],
    ) -> str:
        payload = json.dumps(
            [
                self.vdr_bin,
                os.path.abspath(ref_fa),
                bam_spec,
                self._canonicalize_args(args),
            ],
            separators=(",", ":"),
        ).encode("utf-8")
        return hashlib.sha256(payload).hexdigest()[:20]

    def _make_key(
        self,
        ref_fa: str,
        bam_spec: str,
        args: tuple[str, ...],
        out_ext: str,
        index_flag: str | None,
    ) -> str:
        base = self._make_base_key(ref_fa, bam_spec, args)
        payload = json.dumps([base, out_ext, index_flag], separators=(",", ":")).encode(
            "utf-8"
        )
        return hashlib.sha256(payload).hexdigest()[:20]

    def _ensure_text_audited(
        self,
        entry: CachedRun,
        label: str,
        ref_fa: str,
        bam_spec: str,
        norm_args: tuple[str, ...],
        kind: str,
        txt: str,
    ) -> None:
        compat_tgt = detect_compat_target(norm_args)
        is_splice = "-i" in norm_args
        if compat_tgt is None or is_splice or entry.audited:
            return
        with entry.audit_lock:
            if entry.audited:
                return
            if "--emit-intermediate" in norm_args:
                audit_compat_off_var(
                    label,
                    txt,
                    kind,
                    fisher=("--fisher" in norm_args),
                    has_header=("-h" in norm_args),
                    allow_noend=("--noend" in norm_args or "--no-end" in norm_args),
                    stats=self.audit_stats,
                )
            else:
                p_idx = (
                    norm_args.index("--preset") + 1 if "--preset" in norm_args else -1
                )
                p_name = norm_args[p_idx] if 0 < p_idx < len(norm_args) else None
                audit_compat_off_vcf(
                    label,
                    txt,
                    ref_fa,
                    is_gz_path=False,
                    is_paired=("|" in bam_spec),
                    allow_noend=("--noend" in norm_args or "--no-end" in norm_args),
                    is_pileup=("-p" in norm_args),
                    pass_only=("--vcf-pass-only" in norm_args or "--pass-only" in norm_args or "--vcfpass" in norm_args),
                    compat_target=compat_tgt,
                    preset_name=p_name,
                    ob_mode=detect_ob_mode(norm_args, p_name),
                    has_learned_ob=detect_learned_ob(norm_args, p_name),
                    noise_mode=detect_noise_mode(norm_args, p_name),
                    has_methylation=detect_methylation(norm_args),
                    has_hotspot=detect_hotspot(norm_args),
                    check_bcftools_norm=(compat_tgt != "v1.1"),
                    stats=self.audit_stats,
                )
            entry.audited = True

    def run_vcf_gz(
        self,
        label: str,
        ref_fa: str,
        bam_spec: str,
        args: list[str],
        *,
        index_flag: str = "--tbi",
        kind: str = "simple",
        preset_name: str | None = None,
        query_region: str | None = None,
        is_pileup: bool = False,
    ) -> str:
        norm_args = tuple(args)
        base_key = self._make_base_key(ref_fa, bam_spec, norm_args)
        key = self._make_key(ref_fa, bam_spec, norm_args, ".vcf.gz", index_flag)
        owns_base = False
        with self._lock:
            self.logical_requests += 1
            if key in self._entries:
                return self._entries[key].out_path
            if key in self._inflight:
                ev = self._inflight[key]
                is_owner = False
            else:
                ev = threading.Event()
                self._inflight[key] = ev
                if base_key not in self._inflight_base:
                    self._inflight_base[base_key] = ev
                    owns_base = True
                is_owner = True

        if not is_owner:
            ev.wait()
            with self._lock:
                if key in self._errors:
                    raise self._errors[key]
                return self._entries[key].out_path

        out_gz = os.path.join(self.cache_dir, f"{key}.vcf.gz")
        try:
            cmd = [
                self.vdr_bin,
                "-G",
                ref_fa,
                "-b",
                bam_spec,
                *norm_args,
                "--output",
                out_gz,
                index_flag,
                "-th",
                str(self.threads_per_job),
            ]
            with self.sem:
                with self._lock:
                    self.unique_spawns += 1
                subprocess.run(cmd, check=True)
            p_idx = norm_args.index("--preset") + 1 if "--preset" in norm_args else -1
            eff_preset = (
                preset_name
                if preset_name is not None
                else (norm_args[p_idx] if 0 < p_idx < len(norm_args) else None)
            )
            compat_tgt = detect_compat_target(norm_args, eff_preset)
            is_compat_off = compat_tgt is not None
            if compat_tgt is not None:
                audit_compat_off_vcf(
                    label,
                    out_gz,
                    ref_fa,
                    is_gz_path=True,
                    is_paired=("|" in bam_spec),
                    is_pileup=is_pileup or ("-p" in norm_args),
                    pass_only=("--vcf-pass-only" in norm_args or "--pass-only" in norm_args or "--vcfpass" in norm_args),
                    compat_target=compat_tgt,
                    preset_name=eff_preset,
                    ob_mode=detect_ob_mode(norm_args, eff_preset),
                    has_learned_ob=detect_learned_ob(norm_args, eff_preset),
                    noise_mode=detect_noise_mode(norm_args, eff_preset),
                    has_methylation=detect_methylation(norm_args),
                    has_hotspot=detect_hotspot(norm_args),
                    query_region=query_region,
                    check_bcftools_norm=(compat_tgt != "v1.1"),
                    stats=self.audit_stats,
                )
            entry = CachedRun(out_path=out_gz, audited=is_compat_off)
            with self._lock:
                self._entries[key] = entry
                self._gz_by_base[base_key] = entry
            return out_gz
        except BaseException as exc:
            with self._lock:
                self._errors[key] = exc
            raise
        finally:
            with self._lock:
                self._inflight.pop(key, None)
                if owns_base and self._inflight_base.get(base_key) is ev:
                    self._inflight_base.pop(base_key, None)
            ev.set()

    def run_text(
        self,
        label: str,
        ref_fa: str,
        bam_spec: str,
        args: list[str],
        *,
        kind: str = "simple",
        audit: bool = True,
        threads_override: int | None = None,
    ) -> str:
        norm_args = tuple(args)
        th = threads_override if threads_override is not None else self.threads_per_job
        key_args = norm_args + ((f"__th={th}",) if threads_override is not None else ())
        base_key = self._make_base_key(ref_fa, bam_spec, key_args)
        key = self._make_key(ref_fa, bam_spec, key_args, ".txt", None)

        while True:
            hit_entry: CachedRun | None = None
            gz_entry: CachedRun | None = None
            wait_ev: threading.Event | None = None
            wait_is_base = False
            is_owner = False
            owns_base = False

            with self._lock:
                if (
                    hit_entry is None
                    and gz_entry is None
                    and wait_ev is None
                    and not is_owner
                ):
                    pass
                if key in self._entries and self._entries[key].text_cache is not None:
                    self.logical_requests += 1
                    hit_entry = self._entries[key]
                elif threads_override is None and base_key in self._gz_by_base:
                    self.logical_requests += 1
                    gz_entry = self._gz_by_base[base_key]
                elif key in self._inflight:
                    self.logical_requests += 1
                    wait_ev = self._inflight[key]
                elif threads_override is None and base_key in self._inflight_base:
                    wait_ev = self._inflight_base[base_key]
                    wait_is_base = True
                else:
                    self.logical_requests += 1
                    ev = threading.Event()
                    self._inflight[key] = ev
                    if threads_override is None and base_key not in self._inflight_base:
                        self._inflight_base[base_key] = ev
                        owns_base = True
                    is_owner = True

            if hit_entry is not None:
                txt = hit_entry.text_cache or ""
                if audit:
                    self._ensure_text_audited(
                        hit_entry, label, ref_fa, bam_spec, norm_args, kind, txt
                    )
                return txt

            if gz_entry is not None:
                with gzip.open(gz_entry.out_path, "rt", encoding="utf-8") as gzf:
                    txt_from_gz = gzf.read()
                with self._lock:
                    cur = self._entries.get(key)
                    if cur is None or cur.text_cache is None:
                        cur = CachedRun(
                            out_path=gz_entry.out_path,
                            text_cache=txt_from_gz,
                            audited=gz_entry.audited,
                        )
                        self._entries[key] = cur
                if audit:
                    self._ensure_text_audited(
                        cur, label, ref_fa, bam_spec, norm_args, kind, txt_from_gz
                    )
                return txt_from_gz

            if wait_ev is not None:
                wait_ev.wait()
                if wait_is_base:
                    continue
                with self._lock:
                    if key in self._errors:
                        raise self._errors[key]
                    waited_entry = self._entries[key]
                txt = waited_entry.text_cache or ""
                if audit:
                    self._ensure_text_audited(
                        waited_entry, label, ref_fa, bam_spec, norm_args, kind, txt
                    )
                return txt

            break

        out_txt_path = os.path.join(self.cache_dir, f"{key}.out")
        try:
            cmd = [
                self.vdr_bin,
                "-G",
                ref_fa,
                "-b",
                bam_spec,
                *norm_args,
                "-th",
                str(th),
            ]
            with self.sem:
                with self._lock:
                    self.unique_spawns += 1
                txt = subprocess.check_output(cmd, text=True)
            with open(out_txt_path, "w", encoding="utf-8") as fh:
                fh.write(txt)

            entry = CachedRun(out_path=out_txt_path, text_cache=txt, audited=False)
            if audit:
                self._ensure_text_audited(
                    entry, label, ref_fa, bam_spec, norm_args, kind, txt
                )
            with self._lock:
                self._entries[key] = entry
            return txt
        except BaseException as exc:
            with self._lock:
                self._errors[key] = exc
            raise
        finally:
            with self._lock:
                self._inflight.pop(key, None)
                if owns_base and self._inflight_base.get(base_key) is ev:
                    self._inflight_base.pop(base_key, None)
            ev.set()


class RtgEvaluator:
    """Bounded-concurrency rtg vcfeval runner reusing on-disk SDFs (0 rtg format calls)."""

    def __init__(self, work_tmp: str, max_rtg_jobs: int = 2) -> None:
        self.work_tmp = work_tmp
        self.sem = threading.Semaphore(max_rtg_jobs)
        self._seq = 0
        self._lock = threading.Lock()

    def _next_id(self, prefix: str) -> str:
        with self._lock:
            self._seq += 1
            return f"{prefix}_{self._seq}"

    @staticmethod
    def parse_summary(summary_path: str) -> tuple[int, int, int, float, float]:
        best_f1 = 0.0
        none_row = None
        with open(summary_path, "r", encoding="utf-8") as fh:
            for line in fh:
                s = line.strip()
                if not s or s.startswith("Threshold") or s.startswith("-"):
                    continue
                parts = s.split()
                if len(parts) >= 8:
                    tp_b, fp, fn = int(parts[1]), int(parts[3]), int(parts[4])
                    f1 = float(parts[7])
                    if f1 > best_f1:
                        best_f1 = f1
                    if parts[0] == "None":
                        none_row = (tp_b, fp, fn, f1)
        if none_row is None:
            raise AssertionError(f"Missing None row in {summary_path}")
        return (*none_row, best_f1)

    @staticmethod
    def parse_roc_last_row(roc_gz: str) -> tuple[int, int, int, float] | None:
        if not os.path.isfile(roc_gz):
            return None
        hdr_cols: list[str] = []
        last: list[str] | None = None
        with gzip.open(roc_gz, "rt", encoding="utf-8") as fh:
            for line in fh:
                if line.startswith("#score\t"):
                    hdr_cols = line.strip().split("\t")
                elif not line.startswith("#") and line.strip():
                    last = line.strip().split()
        if last is not None and len(last) >= 8:
            return (
                int(float(last[1])),
                int(float(last[2])),
                int(float(last[4])),
                float(last[7]),
            )
        if len(hdr_cols) == 4:
            fp = int(float(last[2])) if (last is not None and len(last) >= 3) else 0
            return (0, fp, 0, 1.0 if fp == 0 else 0.0)
        return None

    def prepare_somatic_truth_gz(
        self, tag: str, ref_fa: str, truth_src_gz: str, region_bed: str
    ) -> str:
        uid = self._next_id(tag)
        fai_lens = read_fai_lengths(ref_fa)
        raw = subprocess.check_output(
            ["bcftools", "view", "-f", ".,PASS", "-R", region_bed, truth_src_gz],
            text=True,
        )
        out_vcf = os.path.join(self.work_tmp, f"{uid}_som_truth.vcf")
        with open(out_vcf, "w", encoding="utf-8") as out:
            out.write("##fileformat=VCFv4.2\n")
            for c, length in fai_lens.items():
                out.write(f"##contig=<ID={c},length={length}>\n")
            out.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
            out.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTUMOR\n")
            for line in raw.splitlines():
                if not line.startswith("#") and line.strip():
                    p = line.split("\t")
                    if p[0] in fai_lens:
                        out.write(
                            f"{p[0]}\t{p[1]}\t{p[2]}\t{p[3]}\t{p[4]}\t.\tPASS\t.\tGT\t0/1\n"
                        )
        subprocess.run(["bgzip", "-f", out_vcf], check=True)
        subprocess.run(["tabix", "-f", "-p", "vcf", out_vcf + ".gz"], check=True)
        return out_vcf + ".gz"

    def prepare_germline_truth_gz(
        self, tag: str, ref_fa: str, truth_src_gz: str, region_bed: str
    ) -> str:
        uid = self._next_id(tag)
        fai_lens = read_fai_lengths(ref_fa)
        raw = subprocess.check_output(
            ["bcftools", "view", "-R", region_bed, truth_src_gz],
            text=True,
        )
        out_vcf = os.path.join(self.work_tmp, f"{uid}_germ_truth.vcf")
        with open(out_vcf, "w", encoding="utf-8") as out:
            wrote_contigs = False
            for line in raw.splitlines():
                if line.startswith("##contig="):
                    continue
                if line.startswith("#CHROM") and not wrote_contigs:
                    for c, length in fai_lens.items():
                        out.write(f"##contig=<ID={c},length={length}>\n")
                    wrote_contigs = True
                    out.write(line + "\n")
                elif line.startswith("#"):
                    out.write(line + "\n")
                elif line.strip():
                    c = line.split("\t", 1)[0]
                    if c in fai_lens:
                        out.write(line + "\n")
        subprocess.run(["bgzip", "-f", out_vcf], check=True)
        subprocess.run(["tabix", "-f", "-p", "vcf", out_vcf + ".gz"], check=True)
        return out_vcf + ".gz"

    def run_vcfeval(
        self,
        tag: str,
        truth_gz: str,
        calls_gz: str,
        eval_bed: str,
        sdf_dir: str,
        *,
        squash_ploidy: bool,
        sample_arg: str | None = None,
        all_records: bool = False,
    ) -> tuple[
        tuple[int, int, int, float, float],
        tuple[int, int, int, float] | None,
        tuple[int, int, int, float] | None,
        str,
    ]:
        uid = self._next_id(f"rtg_{tag}")
        out_dir = os.path.join(self.work_tmp, uid)
        eff_calls_gz = calls_gz
        if not os.path.isfile(calls_gz + ".tbi"):
            eff_calls_gz = os.path.join(self.work_tmp, f"{uid}_calls.vcf.gz")
            shutil.copyfile(calls_gz, eff_calls_gz)
            subprocess.run(["tabix", "-f", "-p", "vcf", eff_calls_gz], check=True)
        cmd = [
            "rtg",
            "RTG_MEM=2G",
            "RTG_JAVA_OPTS=-Dtalkback=false",
            "vcfeval",
            "-T",
            "2",
            "-b",
            truth_gz,
            "-c",
            eff_calls_gz,
            "-e",
            eval_bed,
            "-t",
            sdf_dir,
            "--vcf-score-field=QUAL",
            "-o",
            out_dir,
        ]
        if squash_ploidy:
            cmd.append("--squash-ploidy")
        if sample_arg:
            cmd.append(f"--sample={sample_arg}")
        if all_records:
            cmd.append("--all-records")
        with self.sem:
            subprocess.run(cmd, stdout=subprocess.DEVNULL, check=True)
        all_m = self.parse_summary(os.path.join(out_dir, "summary.txt"))
        snp_m = self.parse_roc_last_row(os.path.join(out_dir, "snp_roc.tsv.gz"))
        ind_m = self.parse_roc_last_row(os.path.join(out_dir, "non_snp_roc.tsv.gz"))
        return all_m, snp_m, ind_m, out_dir


@dataclass
class Paths:
    root_dir: Path
    data_root: Path
    g4_dir: Path
    wave4_dir: Path
    vdr_bin: str
    grch38_ref: str
    giab_ref: str
    fa_b37: str
    fa_hg19: str
    fa_hg38: str
    fa_hs38dh: str
    fa_hg1k: str
    sdf_d1vd1: str
    sdf_giab: str
    sdf_b37: str
    vj_bams: str
    perl_valid: str
    perl_paired: str
    work_tmp: str


# =============================================================================
# Suite 1: Wave-4 (7 Clinical Suites)
# =============================================================================
def run_suite_wave4(
    p: Paths,
    cache: RunCache,
    metrics: dict[str, object],
    metrics_lock: threading.Lock,
) -> None:
    print("[Wave-4] Running 7 clinical validation suites (cached DAG)...")
    w4 = str(p.wave4_dir)
    g4 = str(p.g4_dir)

    # 1. Raw -f <TEXT> VCF FILTER parity vs Perl var2vcf_valid.pl & var2vcf_paired.pl
    spellings = ["0", "0.0", "0.050", "0.00001", "1e-5", ".01"]
    hg002_cmrg_bam = os.path.join(
        w4, "hg002_cmrg_mosaic", "HG002.cmrg_mosaic.slice.bam"
    )
    hg002_cmrg_bed = os.path.join(w4, "hg002_cmrg_mosaic", "hg002_cmrg_mosaic.bed")
    na_bam = os.path.join(p.vj_bams, "NA24385_chr_1_246981051_246981611.bam")
    colo_pair = f"{p.vj_bams}/Colo829-18_S3-sort.bam|{p.vj_bams}/Colo829-19_S4-sort.bam"

    def parse_vcf_filters(
        vcf_text: str,
    ) -> tuple[list[str], dict[tuple[str, int, str, str], str]]:
        f_hdrs = [
            ln.strip()
            for ln in vcf_text.splitlines()
            if ln.startswith("##FILTER=<ID=f")
            and 'Description="Allele frequency < ' in ln
        ]
        rows = {}
        for ln in vcf_text.splitlines():
            if not ln.startswith("#") and ln.strip():
                cols = ln.split("\t")
                rows[(cols[0], int(cols[1]), cols[3], cols[4])] = cols[6]
        return f_hdrs, rows

    hg002_pass_sets: dict[str, set[tuple[str, int, str, str]]] = {}
    for raw_f in spellings:
        var_out = cache.run_text(
            f"w4_s1_hg002_var_{raw_f}",
            p.giab_ref,
            hg002_cmrg_bam,
            [
                "-c",
                "1",
                "-S",
                "2",
                "-E",
                "3",
                "-g",
                "4",
                "-N",
                "HG002",
                "--emit-intermediate",
                "--fisher",
                "-f",
                raw_f,
                hg002_cmrg_bed,
            ],
            audit=False,
        )
        perl_vcf = subprocess.check_output(
            ["perl", p.perl_valid, "-N", "HG002", "-E", "-f", raw_f],
            input=var_out,
            text=True,
        )
        rust_vcf = cache.run_text(
            f"w4_s1_hg002_vcf_{raw_f}",
            p.giab_ref,
            hg002_cmrg_bam,
            [
                "-c",
                "1",
                "-S",
                "2",
                "-E",
                "3",
                "-g",
                "4",
                "-N",
                "HG002",
                "-v",
                "--fisher",
                "--no-end",
                "-f",
                raw_f,
                hg002_cmrg_bed,
            ],
            audit=False,
        )
        if parse_vcf_filters(perl_vcf) != parse_vcf_filters(rust_vcf):
            raise AssertionError(f"HG002 -f {raw_f} Perl vs Rust VCF FILTER mismatch")
        _, rr = parse_vcf_filters(rust_vcf)
        hg002_pass_sets[raw_f] = {k for k, flt in rr.items() if flt == "PASS"}

        na_var = cache.run_text(
            f"w4_s1_na_var_{raw_f}",
            p.fa_b37,
            na_bam,
            [
                "-R",
                "1:246981051-246981611",
                "-N",
                "NA24385",
                "--emit-intermediate",
                "--fisher",
                "-f",
                raw_f,
            ],
            audit=False,
        )
        na_perl = subprocess.check_output(
            ["perl", p.perl_valid, "-N", "NA24385", "-E", "-f", raw_f],
            input=na_var,
            text=True,
        )
        na_rust = cache.run_text(
            f"w4_s1_na_vcf_{raw_f}",
            p.fa_b37,
            na_bam,
            [
                "-R",
                "1:246981051-246981611",
                "-N",
                "NA24385",
                "-v",
                "--fisher",
                "--no-end",
                "-f",
                raw_f,
            ],
            audit=False,
        )
        if parse_vcf_filters(na_perl) != parse_vcf_filters(na_rust):
            raise AssertionError(f"NA24385 -f {raw_f} Perl vs Rust VCF FILTER mismatch")

        c_var = cache.run_text(
            f"w4_s1_colo_var_{raw_f}",
            p.fa_hg19,
            colo_pair,
            [
                "-R",
                "chr1:755917-756517",
                "-N",
                "TUMOR|NORMAL",
                "--emit-intermediate",
                "--fisher",
                "-f",
                raw_f,
            ],
            audit=False,
        )
        c_perl = subprocess.check_output(
            ["perl", p.perl_paired, "-N", "TUMOR|NORMAL", "-f", raw_f],
            input=c_var,
            text=True,
        )
        c_rust = cache.run_text(
            f"w4_s1_colo_vcf_{raw_f}",
            p.fa_hg19,
            colo_pair,
            [
                "-R",
                "chr1:755917-756517",
                "-N",
                "TUMOR|NORMAL",
                "-v",
                "--fisher",
                "-f",
                raw_f,
            ],
            audit=False,
        )
        if parse_vcf_filters(c_perl) != parse_vcf_filters(c_rust):
            raise AssertionError(f"Colo829 -f {raw_f} Perl vs Rust VCF FILTER mismatch")

    pile_rust = cache.run_text(
        "w4_s1_pile_f050",
        p.fa_b37,
        na_bam,
        [
            "-R",
            "1:246981290-246981320",
            "-N",
            "NA24385",
            "-v",
            "--no-end",
            "-f",
            "0.050",
            "-p",
        ],
        audit=False,
    )
    if parse_vcf_filters(pile_rust)[0] != [
        '##FILTER=<ID=f0.050,Description="Allele frequency < 0.050">'
    ]:
        raise AssertionError("Expected f0.050 FILTER header under -f 0.050 -p")
    if hg002_pass_sets["0.00001"] != hg002_pass_sets["1e-5"]:
        raise AssertionError("HG002 PASS set diverged between -f 0.00001 and -f 1e-5")

    truth_loci = set()
    for fn in (
        "HG002_GRCh38_CMRG_smallvar_v1.00.vcf.gz",
        "HG002_GRCh38_MosaicSNVv1.1.vcf.gz",
    ):
        with gzip.open(
            os.path.join(w4, "hg002_cmrg_mosaic", fn), "rt", encoding="utf-8"
        ) as fh:
            for ln in fh:
                if not ln.startswith("#"):
                    sp = ln.split("\t")
                    truth_loci.add((sp[0], int(sp[1])))
    matched_cmrg = sum(
        1 for (c, pos, _r, _a) in hg002_pass_sets[".01"] if (c, pos) in truth_loci
    )
    if matched_cmrg < 10:
        raise AssertionError(
            f"Expected >= 10 CMRG/Mosaic truth hits, got {matched_cmrg}"
        )

    # 2. vardictcpp v2..v4 CLI aliases
    alias_pairs = [
        (["--vcf"], ["-v"]),
        (["-v", "--vcfall"], ["-v", "--vcf-all-alleles"]),
        (["-v", "--noend"], ["-v", "--no-end"]),
        (["-v", "--vcfpass"], ["-v", "--pass-only"]),
        (
            ["--vcf", "--vcfall", "--noend", "--vcfpass"],
            ["-v", "--vcf-all-alleles", "--no-end", "--pass-only"],
        ),
    ]
    for idx, (lhs, rhs) in enumerate(alias_pairs):
        ol = cache.run_text(
            f"w4_alias_l_{idx}",
            p.fa_hg19,
            colo_pair,
            ["-R", "chr1:755917-756517", "-f", "0.01", *lhs],
            audit=False,
        )
        or_ = cache.run_text(
            f"w4_alias_r_{idx}",
            p.fa_hg19,
            colo_pair,
            ["-R", "chr1:755917-756517", "-f", "0.01", *rhs],
            audit=False,
        )
        if ol != or_:
            raise AssertionError(f"CLI alias mismatch: {lhs} vs {rhs}")
    if (
        subprocess.call(
            [
                p.vdr_bin,
                "-G",
                p.fa_hg19,
                "-b",
                colo_pair,
                "-R",
                "chr1:755917-756517",
                "--vcf",
                "--emit-intermediate",
            ],
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
        )
        == 0
    ):
        raise AssertionError("Expected non-zero exit on --vcf + --emit-intermediate")
    help_txt = subprocess.check_output([p.vdr_bin, "--help"], text=True)
    for hf in ("--vcfall", "--noend", "--vcfpass"):
        if hf in help_txt:
            raise AssertionError(f"Hidden alias {hf} leaked into --help")

    # 3. Switch 18 (somatic_continue_after_bad_var) across 6 BAM pairs + StrongLOH + MUC19
    #    Note: on `ArgumentNA_Tumor.bam|ArgumentNA_Normal.bam` (`101-bp` HiSeq reads), Switches 54–55
    #    (`--compat=v1.3|off`) rescue 9 well-anchored `101-bp` bilateral soft-clipped reads (`17S73M11S`,
    #    `16S75M10S`) and phase `chr7:140453034 GCCA>TCCG`, while frozen `--compat=v1.2` preserves the
    #    legacy `v1.2` secondary set (`(140453035, "A")` & `(140453065, "T")`).
    arg_secondary = {
        (140453022, "C"),
        (140453033, "T"),
        (140453036, "CA"),
        (140453051, "TG"),
        (140453081, "T"),
        (140453095, "G"),
        (140453108, "A"),
        (140453116, "G"),
    }
    arg_secondary_v12 = {
        (140453033, "T"),
        (140453035, "A"),
        (140453036, "CA"),
        (140453065, "T"),
        (140453081, "T"),
        (140453095, "G"),
        (140453108, "A"),
        (140453116, "G"),
    }
    sw18_cases = [
        (
            "ArgumentNA_fisher",
            p.fa_hg19,
            f"{p.vj_bams}/ArgumentNA_Tumor.bam|{p.vj_bams}/ArgumentNA_Normal.bam",
            [
                "-R",
                "chr7:140453010-140453158",
                "-q",
                "25",
                "-f",
                "0.001",
                "-F",
                "0x100",
                "-k",
                "1",
                "-M",
                "20",
                "-p",
                "--fisher",
            ],
            lambda pos, _r, alt: (pos, alt) in arg_secondary,
            8,
        ),
        (
            "ArgumentNA_nofisher",
            p.fa_hg19,
            f"{p.vj_bams}/ArgumentNA_Tumor.bam|{p.vj_bams}/ArgumentNA_Normal.bam",
            [
                "-R",
                "chr7:140453010-140453158",
                "-q",
                "25",
                "-f",
                "0.001",
                "-F",
                "0x100",
                "-k",
                "1",
                "-M",
                "20",
                "-p",
            ],
            lambda pos, _r, alt: (pos, alt) in arg_secondary,
            8,
        ),
        (
            "Colo829_756309",
            p.fa_hg19,
            colo_pair,
            ["-R", "chr1:755917-756517", "-f", "0.01"],
            lambda pos, r, alt: pos == 756309 and r == "TTGT" and alt == "CTGG",
            1,
        ),
        (
            "HCC2218_7811864",
            p.fa_hg19,
            f"{p.vj_bams}/HCC2218_BL_realigins.bam|{p.vj_bams}/HCC2218_C_realigins.bam",
            ["-R", "chrX:7811670-7811868", "-f", "0.001"],
            lambda pos, r, alt: pos == 7811864 and r == "C" and alt == "T",
            1,
        ),
        (
            "Zero_in_DUPSV_291259",
            p.fa_hg19,
            f"{p.vj_bams}/Zero_in_DUPSV_TUMOUR.bam|{p.vj_bams}/Zero_in_DUPSV_NORMAL.bam",
            ["-R", "chr19:290742-291636", "-f", "0.001", "-X", "3"],
            lambda pos, r, alt: pos == 291259 and r == "A" and alt == "G",
            1,
        ),
        (
            "StrongLOH_11071401",
            p.fa_hg1k,
            f"{p.vj_bams}/TumorA.StrongLOH.chr21.bam|{p.vj_bams}/NormalA.StrongLOH.chr21.bam",
            [
                "-R",
                "chr21:10996701-11186054",
                "-Q",
                "10",
                "-f",
                "0.01",
                "-r",
                "2",
                "-F",
                "0x500",
                "-V",
                "0.05",
                "--nosv",
            ],
            lambda pos, r, alt: pos in (11071401, 11071410) and len(alt) == len(r) + 1,
            1,
        ),
    ]
    for cname, rfa, bpair, extra, pred, min_hits in sw18_cases:
        dv = cache.run_text(
            f"w4_sw18_vj_{cname}",
            rfa,
            bpair,
            ["--compat=vardictjava", "--vcf-all-alleles", *extra],
            kind="somatic",
            audit=False,
        )
        ov = cache.run_text(
            f"w4_sw18_off_{cname}",
            rfa,
            bpair,
            ["--compat=off", "--vcf-all-alleles", *extra],
            kind="somatic",
        )
        dh = [
            1
            for ln in dv.splitlines()
            if not ln.startswith("#")
            and ln.strip()
            and pred(int(ln.split("\t")[1]), ln.split("\t")[3], ln.split("\t")[4])
        ]
        oh = [
            1
            for ln in ov.splitlines()
            if not ln.startswith("#")
            and ln.strip()
            and pred(int(ln.split("\t")[1]), ln.split("\t")[3], ln.split("\t")[4])
        ]
        if dh or len(oh) < min_hits:
            raise AssertionError(
                f"Switch 18 {cname} failed: def_hits={len(dh)}, off_hits={len(oh)}"
            )
        if cname == "ArgumentNA_fisher":
            v12_arg = cache.run_text(
                "w4_sw18_v12_ArgumentNA_fisher",
                rfa,
                bpair,
                ["--compat=v1.2", "--vcf-all-alleles", *extra],
                kind="somatic",
            )
            v12_hits = [
                1
                for ln in v12_arg.splitlines()
                if not ln.startswith("#")
                and ln.strip()
                and (int(ln.split("\t")[1]), ln.split("\t")[4]) in arg_secondary_v12
            ]
            v13_mnv = any(
                not ln.startswith("#")
                and ln.strip()
                and ln.split("\t")[1] == "140453034"
                and ln.split("\t")[3] == "GCCA"
                and ln.split("\t")[4] == "TCCG"
                for ln in ov.splitlines()
            )
            if len(v12_hits) != 8 or not v13_mnv:
                raise AssertionError(
                    f"Switch 18/54/55 ArgumentNA_fisher v1.2 vs off check failed: v12_hits={len(v12_hits)}, v13_mnv={v13_mnv}"
                )

    loh_var = cache.run_text(
        "w4_strong_loh_var55",
        p.fa_hg1k,
        f"{p.vj_bams}/TumorA.StrongLOH.chr21.bam|{p.vj_bams}/NormalA.StrongLOH.chr21.bam",
        [
            "--compat=off",
            "--emit-intermediate",
            "-R",
            "chr21:10996701-11186054",
            "-Q",
            "10",
            "-f",
            "0.01",
            "-r",
            "2",
            "-F",
            "0x500",
            "-V",
            "0.05",
            "--nosv",
        ],
        kind="somatic",
    )
    loh_rows = [
        ln.split("\t")
        for ln in loh_var.splitlines()
        if ln.strip() and ln.split("\t")[49] == "StrongLOH"
    ]
    if not loh_rows or any(r[52] != "0" for r in loh_rows):
        raise AssertionError("StrongLOH 55-col SV_info1 check failed")

    muc_dir = os.path.join(w4, "muc19")
    muc_gz = cache.run_vcf_gz(
        "w4_muc19",
        os.path.join(muc_dir, "hg19_chr12_muc19.fa"),
        f"{muc_dir}/MUC19_vaf1.bam|{muc_dir}/MUC19_vaf1_dz.bam",
        [
            "-c",
            "1",
            "-S",
            "2",
            "-E",
            "3",
            "-f",
            "0.005",
            "--fisher",
            "--compat=off",
            "--vcf-all-alleles",
            os.path.join(muc_dir, "MUC19_vaf1.bed"),
        ],
        kind="somatic",
    )
    with gzip.open(muc_gz, "rt", encoding="utf-8") as fh:
        muc_n = sum(1 for ln in fh if not ln.startswith("#") and ln.strip())
    if muc_n < 20:
        raise AssertionError(f"MUC19 expected >= 20 calls, got {muc_n}")

    # 4. Switch 19 (BRCA2 adaptor_insertion.bam)
    brca2_bam = os.path.join(w4, "brca2_adaptor", "adaptor_insertion.bam")
    adaptors = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCA,AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT"
    brca_base = [
        "-R",
        "chr13:32683877-32684023",
        "-f",
        "0.01",
        "-q",
        "25",
        "-r",
        "2",
        "-UN",
    ]
    brca_vj = cache.run_text(
        "w4_brca2_vj",
        p.grch38_ref,
        brca2_bam,
        [*brca_base, "--compat=vardictjava", "--adaptor", adaptors],
        audit=False,
    )
    brca_off = cache.run_text(
        "w4_brca2_off",
        p.grch38_ref,
        brca2_bam,
        [*brca_base, "--compat=off", "--adaptor", adaptors],
    )
    if (
        "AGATCGGAAGAGCACACGTCTGAACTCCAGTCA" not in brca_vj
        or "AGATCGGAAGAGCACACGTCTGAACTCCAGTCA" in brca_off
    ):
        raise AssertionError("BRCA2 chr13:32683955 TruSeq adapter chimera check failed")

    # 5. Switch 20 (canonical_sv_vcf_anchoring across 8 Colo829 SVs + --noend + HG008 v0.6 + vartovcf_sv_contig1)
    sv_cases = [
        (
            "Colo829_DELDiscReverse",
            p.fa_hg19,
            f"{p.vj_bams}/Colo829.chr10.DELDiscReverse.bam",
            ["-R", "chr10:89700380-89713976", "-f", "0.001"],
        ),
        (
            "Colo829_LGDEL3",
            p.fa_hg19,
            f"{p.vj_bams}/Colo829.chr10.LGDEL3.bam",
            ["-R", "chr10:127187158-127201055", "-f", "0.001"],
        ),
        (
            "Colo829_DELSV3Unhappy",
            p.fa_hg19,
            f"{p.vj_bams}/Colo829.chr20.DELSV3Unhappy.bam",
            ["-R", "chr20:54434600-54441423", "-f", "0.001"],
        ),
        (
            "Colo829_DUPDiscSV",
            p.fa_hg19,
            f"{p.vj_bams}/Colo829.chr20.DUPDiscSV.bam",
            ["-R", "chr20:47124929-47131802", "-f", "0.001", "-L", "500"],
        ),
        (
            "Colo829_INVSV",
            p.fa_hg19,
            f"{p.vj_bams}/Colo829.chr20.INVSV.bam",
            ["-R", "chr20:46841554-46845755", "-f", "0.001"],
        ),
        (
            "Colo829_MarkingDUPSV",
            p.fa_hg19,
            f"{p.vj_bams}/Colo829.chr20.MarkingDUPSV.bam",
            ["-R", "chr20:47131954-47132045", "-f", "0.001", "-L", "100"],
        ),
        (
            "Colo829_CandDel5SV",
            p.fa_hg19,
            f"{p.vj_bams}/Colo829.chr20.CandDel5SV.bam",
            ["-R", "chr20:506395-507295", "-f", "0.001", "-L", "100"],
        ),
        (
            "Zero_in_DUPSV_Paired",
            p.fa_hg19,
            f"{p.vj_bams}/Zero_in_DUPSV_TUMOUR.bam|{p.vj_bams}/Zero_in_DUPSV_NORMAL.bam",
            [
                "-R",
                "chr19:290742-291636",
                "-f",
                "0.001",
                "-X",
                "3",
                "-L",
                "50",
                "--fisher",
            ],
        ),
    ]
    sv_verified = 0
    for sname, rfa, sbam, sextra in sv_cases:
        sgz = cache.run_vcf_gz(
            f"w4_sv_{sname}",
            rfa,
            sbam,
            ["--compat=off", "--vcf-all-alleles", *sextra],
            kind=("somatic" if "|" in sbam else "simple"),
        )
        with gzip.open(sgz, "rt", encoding="utf-8") as fh:
            n_sv = sum(
                1
                for ln in fh
                if not ln.startswith("#")
                and ln.strip()
                and ln.split("\t")[4].startswith("<")
            )
        if n_sv < 1:
            raise AssertionError(f"{sname}: expected >= 1 symbolic SV")
        sv_verified += n_sv

    noend_vcf = cache.run_text(
        "w4_sv_noend",
        p.fa_hg19,
        f"{p.vj_bams}/Colo829.chr10.DELDiscReverse.bam",
        ["--compat=off", "--noend", "-R", "chr10:89700380-89713976", "-f", "0.001"],
    )
    if "\t<DEL>\t" not in noend_vcf or ";END=" in noend_vcf:
        raise AssertionError("--noend symbolic SV check failed")

    v2v_dir = os.path.join(w4, "vartovcf")
    v2v_gz = cache.run_vcf_gz(
        "w4_vartovcf_contig1",
        os.path.join(v2v_dir, "reference.fa"),
        os.path.join(v2v_dir, "vartovcf_sv_contig1.bam"),
        [
            "-c",
            "1",
            "-S",
            "2",
            "-E",
            "3",
            "-g",
            "4",
            "-P",
            "0",
            "-f",
            "0.01",
            "-r",
            "2",
            "--compat=off",
            "--vcf-all-alleles",
            os.path.join(v2v_dir, "vartovcf_sv_contig1.bed"),
        ],
    )
    got_v2v = {}
    with gzip.open(v2v_gz, "rt", encoding="utf-8") as fh:
        for ln in fh:
            if not ln.startswith("#") and ln.strip():
                sp = ln.rstrip("\n").split("\t")
                if sp[4].startswith("<"):
                    kv = dict(x.split("=", 1) for x in sp[7].split(";") if "=" in x)
                    got_v2v[(sp[0], int(sp[1]), sp[3], sp[4])] = (
                        int(kv["END"]),
                        int(kv["SVLEN"]),
                    )
    if got_v2v.get(("chr12", 446, "C", "<DUP>")) != (1446, 1000) or got_v2v.get(
        ("chr13", 1141, "G", "<DEL>")
    ) != (4141, -3000):
        raise AssertionError(f"vartovcf_sv_contig1 SV anchoring mismatch: {got_v2v}")

    # 6. QIAseq V3 SPE (-sp) >= 3x DP recovery & 0 KnownNegatives PASS FPs
    qgn_bed = os.path.join(w4, "beds", "qiaseq_spe_grch38.amp8.bed")
    bam_qgn_a = os.path.join(w4, "bam", "SampleA_QGN1.bam")
    bam_qgn_ac5 = os.path.join(w4, "bam", "SampleAC5_QGN1.bam")
    kp_map: dict[str, list[tuple[int, str, str]]] = {}
    with gzip.open(
        os.path.join(w4, "raw", "KnownPositives_hg19ToHg38.vcf.gz"),
        "rt",
        encoding="utf-8",
    ) as fh:
        for ln in fh:
            if not ln.startswith("#"):
                sp = ln.rstrip("\n").split("\t")
                kp_map.setdefault(sp[0], []).append((int(sp[1]), sp[3], sp[4]))
    kn_map: dict[str, list[tuple[int, int]]] = {}
    with gzip.open(
        os.path.join(w4, "raw", "KnownNegatives_hg38.bed.gz"), "rt", encoding="utf-8"
    ) as fh:
        for ln in fh:
            if not ln.startswith("#") and ln.strip():
                sp = ln.rstrip("\n").split("\t")
                kn_map.setdefault(sp[0], []).append((int(sp[1]), int(sp[2])))
    for c in kn_map:
        kn_map[c].sort()

    def in_kn(chrom: str, pos1: int) -> bool:
        ivs = kn_map.get(chrom, [])
        idx = bisect.bisect_left(ivs, (pos1, -1))
        for j in range(max(0, idx - 2), min(len(ivs), idx + 3)):
            if ivs[j][0] < pos1 <= ivs[j][1]:
                return True
        return False

    def eval_spe(
        tag: str, bam_p: str, f_str: str, with_sp: bool, kn_max_af: float
    ) -> tuple[int, int, int]:
        fl = [
            "-a",
            "10:0.95",
            "-UN",
            "-f",
            f_str,
            "-r",
            "3",
            "-q",
            "25",
            "--compat=off",
            "--vcf-all-alleles",
        ]
        if with_sp:
            fl.append("-sp")
        fl.append(qgn_bed)
        txt = cache.run_text(tag, p.grch38_ref, bam_p, fl, kind="amplicon")
        dp_sum, pass_kp, kn_fp = 0, 0, 0
        for ln in txt.splitlines():
            if not ln.startswith("#") and ln.strip():
                sp = ln.split("\t")
                kv = dict(x.split("=", 1) for x in sp[7].split(";") if "=" in x)
                dp_sum += int(kv["DP"])
                af = float(kv["AF"])
                if sp[6] == "PASS":
                    if any(
                        v[0] == int(sp[1]) and v[2] == sp[4]
                        for v in kp_map.get(sp[0], [])
                    ):
                        pass_kp += 1
                    if af < kn_max_af and in_kn(sp[0], int(sp[1])):
                        kn_fp += 1
        return dp_sum, pass_kp, kn_fp

    dp_no_a, kp_no_a, _ = eval_spe("w4_spe_a_nosp", bam_qgn_a, "0.02", False, 1.01)
    dp_sp_a, kp_sp_a, kn_a = eval_spe("w4_spe_a_sp", bam_qgn_a, "0.02", True, 1.01)
    dp_no_ac5, kp_no_ac5, _ = eval_spe(
        "w4_spe_ac5_nosp", bam_qgn_ac5, "0.0025", False, 0.10
    )
    dp_sp_ac5, kp_sp_ac5, kn_ac5 = eval_spe(
        "w4_spe_ac5_sp", bam_qgn_ac5, "0.0025", True, 0.10
    )
    if dp_sp_a < 3 * max(1, dp_no_a) or kp_sp_a < 30 or kn_a != 0:
        raise AssertionError(
            f"QIAseq SampleA -sp gate failed: dp={dp_no_a}->{dp_sp_a}, kp={kp_sp_a}, kn={kn_a}"
        )
    if dp_sp_ac5 < 3 * max(1, dp_no_ac5) or kp_sp_ac5 < 20 or kn_ac5 != 0:
        raise AssertionError(
            f"QIAseq SampleAC5 -sp gate failed: dp={dp_no_ac5}->{dp_sp_ac5}, kp={kp_sp_ac5}, kn={kn_ac5}"
        )

    # 7. Switch 21 (paired_somatic_amplicon across QIAseq SPE, Illumina PE BAM==CRAM, Ion Torrent SE)
    ilm_bed = os.path.join(w4, "beds", "ilm_twoprimer_grch38.amp8.bed")
    ilm_primer_bed = os.path.join(w4, "beds", "ilm_primer_overlap_grch38.amp8.bed")
    tfs_bed = os.path.join(w4, "beds", "tfs_iontorrent_grch38.amp8.bed")
    if (
        subprocess.call(
            [
                p.vdr_bin,
                "-G",
                p.grch38_ref,
                "-b",
                f"{w4}/bam/SampleA_ILM1.bam|{w4}/bam/SampleB_ILM1.bam",
                "-a",
                "40:0.70",
                "--compat=vardictjava",
                ilm_bed,
            ],
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
        )
        == 0
    ):
        raise AssertionError(
            "Expected --compat=vardictjava to reject paired somatic amplicon VCF"
        )

    qgn_pair_gz = cache.run_vcf_gz(
        "w4_qgn_paired",
        p.grch38_ref,
        f"{w4}/bam/SampleA_QGN1.bam|{w4}/bam/SampleB_QGN1.bam",
        [
            "-N",
            "SampleA_QGN1|SampleB_QGN1",
            "-a",
            "10:0.95",
            "-sp",
            "-UN",
            "-f",
            "0.02",
            "-r",
            "3",
            "-q",
            "25",
            "--compat=off",
            "--vcf-all-alleles",
            "--fisher",
            qgn_bed,
        ],
        kind="somatic",
    )
    ilm_bam_gz = cache.run_vcf_gz(
        "w4_ilm_bam_paired",
        p.grch38_ref,
        f"{w4}/bam/SampleA_ILM1.bam|{w4}/bam/SampleB_ILM1.bam",
        [
            "-N",
            "SampleA_ILM1|SampleB_ILM1",
            "-a",
            "40:0.70",
            "-f",
            "0.02",
            "-q",
            "25",
            "--compat=off",
            "--vcf-all-alleles",
            "--fisher",
            ilm_bed,
        ],
        kind="somatic",
    )
    ilm_cram_gz = cache.run_vcf_gz(
        "w4_ilm_cram_paired",
        p.grch38_ref,
        f"{w4}/bam/SampleA_ILM1.cram|{w4}/bam/SampleB_ILM1.cram",
        [
            "-N",
            "SampleA_ILM1|SampleB_ILM1",
            "-a",
            "40:0.70",
            "-f",
            "0.02",
            "-q",
            "25",
            "--compat=off",
            "--vcf-all-alleles",
            "--fisher",
            ilm_bed,
        ],
        index_flag="--csi",
        kind="somatic",
    )
    with (
        gzip.open(ilm_bam_gz, "rt", encoding="utf-8") as fb,
        gzip.open(ilm_cram_gz, "rt", encoding="utf-8") as fc,
    ):
        ib_rows = assert_bam_cram_identical(
            fb, fc, "Illumina PE paired somatic amplicon"
        )

    with open(ilm_primer_bed, "r", encoding="utf-8") as fh:
        p_ins_st = int(fh.readline().strip().split("\t")[6])
    primer_txt = cache.run_text(
        "w4_ilm_primer_mask",
        p.grch38_ref,
        f"{w4}/bam/SampleA_ILM1.bam|{w4}/bam/SampleB_ILM1.bam",
        [
            "-a",
            "40:0.70",
            "-f",
            "0.01",
            "-q",
            "25",
            "--compat=off",
            "--vcf-all-alleles",
            ilm_primer_bed,
        ],
        kind="somatic",
    )
    if any(
        int(ln.split("\t")[1]) <= p_ins_st
        for ln in primer_txt.splitlines()
        if not ln.startswith("#") and ln.strip()
    ):
        raise AssertionError(
            "Primer-overlapping call leaked in paired somatic amplicon mode"
        )

    tfs_gz = cache.run_vcf_gz(
        "w4_tfs_paired",
        p.grch38_ref,
        f"{w4}/bam/SampleA_TFS1.bam|{w4}/bam/SampleB_TFS1.bam",
        [
            "-a",
            "10:0.95",
            "-sp",
            "-f",
            "0.02",
            "-q",
            "20",
            "--compat=off",
            "--vcf-all-alleles",
            "--fisher",
            tfs_bed,
        ],
        kind="somatic",
    )
    for want_cols, ex in ((55, []), (61, ["--fisher"])):
        vt = cache.run_text(
            f"w4_tfs_var_{want_cols}",
            p.grch38_ref,
            f"{w4}/bam/SampleA_TFS1.bam|{w4}/bam/SampleB_TFS1.bam",
            [
                "-a",
                "10:0.95",
                "-sp",
                "-f",
                "0.02",
                "-q",
                "20",
                "--compat=off",
                "--emit-intermediate",
                "-h",
                *ex,
                tfs_bed,
            ],
            kind="somatic",
        )
        vlines = [ln for ln in vt.splitlines() if ln.strip()]
        if len(vlines[0].split("\t")) != 55 or any(
            len(r.split("\t")) != want_cols for r in vlines[1:]
        ):
            raise AssertionError(
                f"Ion Torrent paired .var column check failed for {want_cols}"
            )

    with (
        gzip.open(qgn_pair_gz, "rt", encoding="utf-8") as fq,
        gzip.open(tfs_gz, "rt", encoding="utf-8") as ft,
    ):
        qgn_n = sum(1 for ln in fq if not ln.startswith("#") and ln.strip())
        tfs_n = sum(1 for ln in ft if not ln.startswith("#") and ln.strip())
    with metrics_lock:
        metrics["wave4"] = {
            "cmrg_mosaic_hits": matched_cmrg,
            "muc19_rows": muc_n,
            "sv_verified": sv_verified,
            "qiaseq_sp_kp_a": kp_sp_a,
            "qiaseq_sp_kp_ac5": kp_sp_ac5,
            "qiaseq_paired_rows": qgn_n,
            "illumina_paired_rows": len(ib_rows),
            "iontorrent_paired_rows": tfs_n,
        }
    print(
        f"  [PASS Wave-4] CMRG/Mosaic={matched_cmrg}, MUC19={muc_n}, SVs={sv_verified}, "
        f"QIAseq KP={kp_sp_a}/{kp_sp_ac5} (T/N={qgn_n}), Illumina PE BAM==CRAM ({len(ib_rows)}), IonTorrent T/N={tfs_n}"
    )


# =============================================================================
# Suite 2: Wave-5 (7 Clinical & Validator Gates)
# =============================================================================
def run_suite_wave5(
    p: Paths,
    cache: RunCache,
    rtg_eval: RtgEvaluator,
    metrics: dict[str, object],
    metrics_lock: threading.Lock,
) -> None:
    print("[Wave-5] Running 7 clinical & validator gates...")
    g4 = str(p.g4_dir)
    w4 = str(p.wave4_dir)

    # Gate 1: Multi-BGZF-block --csi spanning-SV tabix & bcftools view -r
    lgdel_gz = cache.run_vcf_gz(
        "w5_csi_lgdel",
        p.fa_hg19,
        f"{p.vj_bams}/Colo829.chr10.DELDiscReverse.bam",
        [
            "-R",
            "chr10:89700380-89713976",
            "-f",
            "0.001",
            "-p",
            "--compat=off",
            "--vcf-all-alleles",
        ],
        index_flag="--csi",
        is_pileup=True,
    )
    lgdel_blocks = count_bgzf_blocks(lgdel_gz)
    if lgdel_blocks < 8:
        raise AssertionError(
            f"Expected >= 8 BGZF blocks in {lgdel_gz}, got {lgdel_blocks}"
        )

    # Build spanning >35 kbp <DEL>/<DUP>/<INV> chr20 BAM across >=3 CSI leaf-bin boundaries
    fa_chr20 = subprocess.check_output(
        ["samtools", "faidx", p.fa_hg19, "chr20:46839001-46915000"], text=True
    )
    chr20_seq = "".join(
        ln.strip() for ln in fa_chr20.splitlines() if not ln.startswith(">")
    ).upper()
    chr20_origin = 46839001
    chr20_len = read_fai_lengths(p.fa_hg19)["chr20"]

    def ref_slice(p1: int, length: int) -> str:
        off = p1 - chr20_origin
        return chr20_seq[off : off + length]

    tr_rc = str.maketrans("ACGTNacgtn", "TGCANtgcan")
    sam_span3 = os.path.join(p.work_tmp, "span3_sv.sam")
    bam_span3 = os.path.join(p.work_tmp, "span3_sv.bam")
    recs_s3 = []
    rid = 0
    for pos in range(46841000, 46896000, 35):
        for sflag in (0, 16):
            rid += 1
            recs_s3.append(
                (
                    pos,
                    f"wt_{rid}\t{sflag}\tchr20\t{pos}\t60\t100M\t*\t0\t0\t{ref_slice(pos, 100)}\t{'I' * 100}",
                )
            )
    del_l, del_r = 46841600, 46885000
    for i in range(10):
        s1 = del_l - 60
        recs_s3.append(
            (
                s1,
                f"sdel_{i}\t99\tchr20\t{s1}\t60\t60M30S\t=\t{del_r}\t{del_r + 60 - s1}\t{ref_slice(s1, 60) + ref_slice(del_r, 30)}\t{'I' * 90}",
            )
        )
        recs_s3.append(
            (
                del_r,
                f"sdel_{i}\t147\tchr20\t{del_r}\t60\t30S60M\t=\t{s1}\t{-(del_r + 60 - s1)}\t{ref_slice(del_l - 30, 30) + ref_slice(del_r, 60)}\t{'I' * 90}",
            )
        )
    dup_l, dup_r = 46842200, 46887500
    for i in range(10):
        recs_s3.append(
            (
                dup_l,
                f"sdup_{i}\t81\tchr20\t{dup_l}\t60\t30S70M\t=\t{dup_r - 69}\t{dup_r - dup_l + 1}\t{ref_slice(dup_r - 29, 30) + ref_slice(dup_l, 70)}\t{'I' * 100}",
            )
        )
        sf = dup_r - 69
        recs_s3.append(
            (
                sf,
                f"sdup_{i}\t161\tchr20\t{sf}\t60\t70M30S\t=\t{dup_l}\t{-(dup_r - dup_l + 1)}\t{ref_slice(sf, 70) + ref_slice(dup_l, 30)}\t{'I' * 100}",
            )
        )
    inv_l, inv_r = 46843000, 46889500
    for i in range(10):
        sf = inv_r - 69
        inv_tail = ref_slice(inv_l - 19, 20).translate(tr_rc)[::-1]
        recs_s3.append(
            (
                inv_l,
                f"sinv_m_{i}\t1\tchr20\t{inv_l}\t60\t80M\t=\t{sf}\t{sf + 70 - inv_l}\t{ref_slice(inv_l, 80)}\t{'I' * 80}",
            )
        )
        recs_s3.append(
            (
                sf,
                f"sinv_s_{i}\t1\tchr20\t{sf}\t60\t70M20S\t=\t{inv_l}\t{-(sf + 70 - inv_l)}\t{ref_slice(sf, 70) + inv_tail}\t{'I' * 90}",
            )
        )
    recs_s3.sort(key=lambda x: x[0])
    with open(sam_span3, "w", encoding="utf-8") as out:
        out.write(f"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr20\tLN:{chr20_len}\n")
        for _, ln in recs_s3:
            out.write(ln + "\n")
    subprocess.run(["samtools", "view", "-b", "-o", bam_span3, sam_span3], check=True)
    subprocess.run(["samtools", "index", bam_span3], check=True)

    span3_gz = cache.run_vcf_gz(
        "w5_csi_span3",
        p.fa_hg19,
        bam_span3,
        [
            "-R",
            "chr20:46841200-46895000",
            "-f",
            "0.001",
            "-p",
            "--compat=off",
            "--vcf-all-alleles",
        ],
        index_flag="--csi",
        is_pileup=True,
    )
    span3_blocks = count_bgzf_blocks(span3_gz)
    if span3_blocks < 20:
        raise AssertionError(
            f"Expected >= 20 BGZF blocks in {span3_gz}, got {span3_blocks}"
        )
    found_span_svs = {}
    with gzip.open(span3_gz, "rt", encoding="utf-8") as fh:
        for ln in fh:
            if not ln.startswith("#"):
                sp = ln.rstrip("\n").split("\t")
                if sp[4] in ("<DEL>", "<DUP>", "<INV>"):
                    kv = dict(x.split("=", 1) for x in sp[7].split(";") if "=" in x)
                    if int(kv["END"]) - int(sp[1]) >= 35000:
                        found_span_svs[sp[4]] = (
                            sp[0],
                            int(sp[1]),
                            int(kv["END"]),
                            sp[4],
                        )
    for req_sv in ("<DEL>", "<DUP>", "<INV>"):
        if req_sv not in found_span_svs:
            raise AssertionError(f"Missing >35kbp spanning {req_sv} in {span3_gz}")
        chrom, s_pos, e_pos, sv_alt = found_span_svs[req_sv]
        for b in range(((s_pos - 1) >> 14) + 1, ((e_pos - 1) >> 14) + 1):
            q_coord = min(e_pos - 1, (b << 14) + 500)
            reg = f"{chrom}:{q_coord}-{q_coord}"
            tbx = subprocess.check_output(["tabix", span3_gz, reg], text=True)
            bcf = subprocess.check_output(
                ["bcftools", "view", "-H", "-r", reg, span3_gz], text=True
            )
            for tname, txt in (("tabix", tbx), ("bcftools", bcf)):
                if not any(
                    ln.split("\t")[1] == str(s_pos) and ln.split("\t")[4] == sv_alt
                    for ln in txt.splitlines()
                    if ln.strip()
                ):
                    raise AssertionError(f"{tname} dropped spanning {sv_alt} at {reg}")

    # Gate 2: SEQ-matched 90M3D15M3I vs 90M3D15M3I20H clinical BAM twins
    for tag, src_bam, reg, anchor in (
        (
            "seqc2_hclip",
            os.path.join(g4, "seqc2", "HCC1395.bam"),
            "chr17:74747665-74755000",
            74750100,
        ),
        (
            "qiaseq_hclip",
            os.path.join(w4, "bam", "SampleA_QGN1.bam"),
            "chr1:11144542-11145012",
            11144620,
        ),
    ):
        fa_txt = subprocess.check_output(
            [
                "samtools",
                "faidx",
                p.grch38_ref,
                f"{reg.split(':')[0]}:{anchor}-{anchor + 149}",
            ],
            text=True,
        )
        ref_seg = "".join(
            ln.strip() for ln in fa_txt.splitlines() if not ln.startswith(">")
        ).upper()
        sam_raw = subprocess.check_output(
            ["samtools", "view", "-h", src_bam, reg], text=True
        )
        hdr_l, aln_c, aln_h = [], [], []
        for ln in sam_raw.splitlines():
            if ln.startswith("@"):
                hdr_l.append(ln)
                continue
            cols = ln.split("\t")
            if len(cols) < 11 or cols[5] == "*":
                continue
            ops = [(int(n), op) for n, op in CIGAR_RE.findall(cols[5])]
            while ops and ops[0][1] in ("H", "P"):
                ops.pop(0)
            while ops and ops[-1][1] in ("H", "P"):
                ops.pop()
            ops = [(n, op) for n, op in ops if op != "P"]
            if not ops:
                continue
            ccig = "".join(f"{n}{op}" for n, op in ops)
            c1, c2 = list(cols), list(cols)
            c1[5], c2[5] = ccig, f"15H{ccig}20H"
            aln_c.append((int(cols[3]), "\t".join(c1)))
            aln_h.append((int(cols[3]), "\t".join(c2)))
        ins_b = "ACG" if ref_seg[108:111] != "ACG" else "TGC"
        tseq = ref_seg[0:90] + ref_seg[93:108] + ins_b
        chrom = reg.split(":")[0]
        for idx in range(60):
            fl = 16 if (idx % 2 == 1) else 0
            rn = f"twin_{tag}_{idx}"
            aln_c.append(
                (
                    anchor,
                    f"{rn}\t{fl}\t{chrom}\t{anchor}\t60\t90M3D15M3I\t*\t0\t0\t{tseq}\t{'I' * 108}",
                )
            )
            chc = "90M3D15M3I20H" if idx < 30 else "12H90M3D15M3I20H"
            aln_h.append(
                (
                    anchor,
                    f"{rn}\t{fl}\t{chrom}\t{anchor}\t60\t{chc}\t*\t0\t0\t{tseq}\t{'I' * 108}",
                )
            )
        aln_c.sort(key=lambda x: x[0])
        aln_h.sort(key=lambda x: x[0])
        cbam = os.path.join(p.work_tmp, f"{tag}_clean.bam")
        hbam = os.path.join(p.work_tmp, f"{tag}_hclip.bam")
        for obam, rlist in ((cbam, aln_c), (hbam, aln_h)):
            sp = obam + ".sam"
            with open(sp, "w", encoding="utf-8") as fh:
                for h in hdr_l:
                    fh.write(h + "\n")
                for _, r in rlist:
                    fh.write(r + "\n")
            subprocess.run(["samtools", "view", "-b", "-o", obam, sp], check=True)
            subprocess.run(["samtools", "index", obam], check=True)
        vj_c = cache.run_text(
            f"{tag}_vjc",
            p.grch38_ref,
            cbam,
            ["-R", reg, "-N", tag, "-f", "0.005", "--compat=vardictjava"],
            audit=False,
        )
        vj_h = cache.run_text(
            f"{tag}_vjh",
            p.grch38_ref,
            hbam,
            ["-R", reg, "-N", tag, "-f", "0.005", "--compat=vardictjava"],
            audit=False,
        )
        off_c = cache.run_text(
            f"{tag}_offc",
            p.grch38_ref,
            cbam,
            [
                "-R",
                reg,
                "-N",
                tag,
                "-f",
                "0.005",
                "--compat=off",
                "--vcf-all-alleles",
                "--fisher",
            ],
        )
        off_h = cache.run_text(
            f"{tag}_offh",
            p.grch38_ref,
            hbam,
            [
                "-R",
                reg,
                "-N",
                tag,
                "-f",
                "0.005",
                "--compat=off",
                "--vcf-all-alleles",
                "--fisher",
            ],
        )
        if vj_c == vj_h or off_c != off_h:
            raise AssertionError(f"Gate 2 hard-clip twin invariance failed on {tag}")

    # Gate 3: 6-Cohort .var + .vcf + survival audit (reusing cached cohorts!)
    qgn_bed = os.path.join(w4, "beds", "qiaseq_spe_grch38.amp8.bed")
    ilm_bed = os.path.join(w4, "beds", "ilm_twoprimer_grch38.amp8.bed")
    tfs_bed = os.path.join(w4, "beds", "tfs_iontorrent_grch38.amp8.bed")
    g3_cohorts = [
        (
            "g3_cmrg",
            "simple",
            p.giab_ref,
            os.path.join(w4, "hg002_cmrg_mosaic", "HG002.cmrg_mosaic.slice.bam"),
            [
                "-N",
                "HG002",
                "-c",
                "1",
                "-S",
                "2",
                "-E",
                "3",
                "-g",
                "4",
                "-z",
                "-f",
                "0.01",
                os.path.join(w4, "hg002_cmrg_mosaic", "hg002_cmrg_mosaic.bed"),
            ],
        ),
        (
            "g3_hg008",
            "somatic",
            p.giab_ref,
            f"{g4}/hg008/HG008-T.slice.bam|{g4}/hg008/HG008-N.slice.bam",
            [
                "-N",
                "HG008T|HG008N",
                "-c",
                "1",
                "-S",
                "2",
                "-E",
                "3",
                "-z",
                "-f",
                "0.01",
                os.path.join(g4, "hg008", "slices.bed"),
            ],
        ),
        (
            "g3_seqc2",
            "somatic",
            p.grch38_ref,
            f"{g4}/seqc2/HCC1395.bam|{g4}/seqc2/HCC1395BL.bam",
            [
                "-N",
                "TUMOR|NORMAL",
                "-c",
                "1",
                "-S",
                "2",
                "-E",
                "3",
                "-g",
                "4",
                "-z",
                "-f",
                "0.01",
                os.path.join(g4, "seqc2", "slices.bed"),
            ],
        ),
        (
            "g3_qiaseq_sp",
            "amplicon",
            p.grch38_ref,
            os.path.join(w4, "bam", "SampleA_QGN1.bam"),
            ["-a", "10:0.95", "-sp", "-z", "-f", "0.005", qgn_bed],
        ),
        (
            "g3_ilm_tn",
            "somatic",
            p.grch38_ref,
            f"{w4}/bam/SampleA_ILM1.bam|{w4}/bam/SampleB_ILM1.bam",
            [
                "-N",
                "SampleA_ILM1|SampleB_ILM1",
                "-a",
                "10:0.95",
                "-z",
                "-f",
                "0.01",
                ilm_bed,
            ],
        ),
        (
            "g3_tfs_tn",
            "somatic",
            p.grch38_ref,
            f"{w4}/bam/SampleA_TFS1.bam|{w4}/bam/SampleB_TFS1.bam",
            [
                "-N",
                "SampleA_TFS1|SampleB_TFS1",
                "-a",
                "10:0.95",
                "-sp",
                "-z",
                "-f",
                "0.01",
                tfs_bed,
            ],
        ),
    ]
    g3_var_total = 0
    for cname, ckind, rfa, bspec, cextra in g3_cohorts:
        vt = cache.run_text(
            f"{cname}_var",
            rfa,
            bspec,
            [
                "--compat=off",
                "--vcf-all-alleles",
                "--emit-intermediate",
                "--fisher",
                *cextra,
            ],
            kind=ckind,
        )
        cgz = cache.run_vcf_gz(
            f"{cname}_vcf",
            rfa,
            bspec,
            ["--compat=off", "--vcf-all-alleles", "--fisher", *cextra],
            kind=ckind,
        )
        with gzip.open(cgz, "rt", encoding="utf-8") as gzf:
            crecs = [
                ln.rstrip("\n") for ln in gzf if ln.strip() and not ln.startswith("#")
            ]
        vrows = audit_compat_off_var(
            cname, vt, ckind, fisher=True, vcf_recs=crecs, vcf_all_alleles=True
        )
        g3_var_total += len(vrows)

    # Gate 4: Real GRCh38.d1.vd1.fa IUPAC reference sites (chr6:61366327 Y, chr21:41829696 M) on HG002.GRCh38.2x250.bam + SV bracket safety
    iupac_bed = os.path.join(p.work_tmp, "d1vd1_iupac.bed")
    with open(iupac_bed, "w", encoding="utf-8") as fh:
        fh.write(
            "chr6\t61366200\t61366500\tiupac_Y\nchr21\t41829550\t41829850\tiupac_M\n"
        )
    iupac_2x250_gz = cache.run_vcf_gz(
        "w5_d1vd1_iupac_2x250",
        p.grch38_ref,
        os.path.join(g4, "hg002", "HG002.GRCh38.2x250.bam"),
        [
            "-c",
            "1",
            "-S",
            "2",
            "-E",
            "3",
            "-g",
            "4",
            "-z",
            "-f",
            "0.01",
            "-p",
            "--compat=off",
            "--vcf-all-alleles",
            iupac_bed,
        ],
        index_flag="--csi",
        query_region="chr21:41829696-41829696",
        is_pileup=True,
    )
    tbx_y = subprocess.check_output(
        ["tabix", iupac_2x250_gz, "chr6:61366327-61366327"], text=True
    ).strip()
    tbx_m = subprocess.check_output(
        ["tabix", iupac_2x250_gz, "chr21:41829696-41829696"], text=True
    ).strip()
    if not tbx_y or not tbx_m or tbx_m.split("\t")[3] not in ("A", "C", "G", "T"):
        raise AssertionError(
            f"Real GRCh38.d1.vd1.fa IUPAC site reduction failed: Y={tbx_y!r}, M={tbx_m!r}"
        )

    # Gate 5: Bounded -L (--min-sv-len) materialization, discordant suppression, & -L 1000000 32,768 bp ceiling
    for sname, rfa, sbam, sreg, compat_flag, expect_off_suppressed in (
        (
            "Colo829_DUP843",
            p.fa_hg19,
            f"{p.vj_bams}/Colo829.chr20.DUPDiscSV.bam",
            "chr20:47124929-47131802",
            "--compat=off",
            False,
        ),
        (
            "Colo829_MarkingDUP",
            p.fa_hg19,
            f"{p.vj_bams}/Colo829.chr20.MarkingDUPSV.bam",
            "chr20:47131954-47132045",
            "--compat=off",
            False,
        ),
        (
            "NA12878_INVSimple",
            p.fa_hs38dh,
            f"{p.vj_bams}/NA12878.chrom20.INVSimpleSV.bam",
            "20:1961100-1961400",
            "--compat=v1.3",
            True,
        ),
        (
            "NA12878_INVFull",
            p.fa_hs38dh,
            f"{p.vj_bams}/NA12878.chrom20.INVFullSV.bam",
            "20:5926940-5927179",
            "--compat=v1.3",
            True,
        ),
    ):
        mgz = cache.run_vcf_gz(
            f"w5_mat_{sname}",
            rfa,
            sbam,
            ["-R", sreg, "-f", "0.001", compat_flag, "--vcf-all-alleles"],
        )
        with gzip.open(mgz, "rt", encoding="utf-8") as fh:
            mrows = [
                ln.rstrip("\n").split("\t")
                for ln in fh
                if not ln.startswith("#") and ln.strip()
            ]
        if any("<" in r[4] for r in mrows) or not any(
            max(len(r[3]), len(r[4])) >= 20 and DNA_RE.match(r[4]) for r in mrows
        ):
            raise AssertionError(
                f"{sname}: sub-1kb SV materialization check failed under {compat_flag}"
            )
        if expect_off_suppressed:
            # Switch #60 (`sv_filter_weak_unpaired_split_inv`) suppresses VD=2 unpaired
            # split-only <INV> artifacts under --compat=off while frozen --compat=v1.3 preserves them.
            off_mgz = cache.run_vcf_gz(
                f"w5_mat_{sname}_off",
                rfa,
                sbam,
                ["-R", sreg, "-f", "0.001", "--compat=off", "--vcf-all-alleles"],
            )
            with gzip.open(off_mgz, "rt", encoding="utf-8") as fh:
                off_rows = [
                    ln.rstrip("\n").split("\t")
                    for ln in fh
                    if not ln.startswith("#") and ln.strip()
                ]
            if any(
                "<" in r[4]
                or (max(len(r[3]), len(r[4])) >= 20 and DNA_RE.match(r[4]))
                for r in off_rows
            ):
                raise AssertionError(
                    f"{sname}: expected Switch #60 under --compat=off to suppress weak unpaired <INV>, got {off_rows!r}"
                )

    for dname, rfa, dbam, dreg, sup_l, res_l in (
        (
            "NA21144_DUP",
            p.fa_hs38dh,
            f"{p.vj_bams}/NA21144.chrom11.DUPDiscF.bam",
            "11:77614410-77614671",
            "1000",
            "50",
        ),
        (
            "NA21144_INV",
            p.fa_hs38dh,
            f"{p.vj_bams}/NA21144.chrom11.INV5Disc.bam",
            "11:57970876-57971275",
            "15000",
            "1000",
        ),
    ):
        vsup = cache.run_text(
            f"w5_sup_{dname}",
            rfa,
            dbam,
            [
                "-R",
                dreg,
                "-f",
                "0.001",
                "-L",
                sup_l,
                "--compat=off",
                "--vcf-all-alleles",
            ],
        )
        vres = cache.run_text(
            f"w5_res_{dname}",
            rfa,
            dbam,
            [
                "-R",
                dreg,
                "-f",
                "0.001",
                "-L",
                res_l,
                "--compat=off",
                "--vcf-all-alleles",
            ],
        )
        if any(
            "<DUP>" in ln or "<INV>" in ln
            for ln in vsup.splitlines()
            if not ln.startswith("#")
        ):
            raise AssertionError(f"{dname}: discordant SV < -L {sup_l} leaked")
        if not any(
            "<DUP>" in ln or "<INV>" in ln
            for ln in vres.splitlines()
            if not ln.startswith("#")
        ):
            raise AssertionError(f"{dname}: discordant SV >= -L {res_l} missing")

    ceil_gz = cache.run_vcf_gz(
        "w5_ceil_L1M",
        p.fa_hg19,
        bam_span3,
        [
            "-R",
            "chr20:46841200-46895000",
            "-f",
            "0.001",
            "-L",
            "1000000",
            "--compat=off",
            "--vcf-all-alleles",
        ],
    )
    ceil_svs = set()
    with gzip.open(ceil_gz, "rt", encoding="utf-8") as fh:
        for ln in fh:
            if not ln.startswith("#") and ln.strip():
                sp = ln.rstrip("\n").split("\t")
                check_explicit_sv_ceiling(sp[3], sp[4])
                if sp[4] in ("<DEL>", "<DUP>", "<INV>"):
                    ceil_svs.add(sp[4])
    if ceil_svs != {"<DEL>", "<DUP>", "<INV>"}:
        raise AssertionError(
            f"Expected >32.7kb SVs to stay symbolic under -L 1000000, got {ceil_svs}"
        )

    # Gate 6: -p multi-deletion homopolymer coordinate retention
    for pname, rfa, pbam, chrom, sp_i, ep_i, tsz, full_span in (
        (
            "N13532",
            p.fa_b37,
            f"{p.vj_bams}/N13532.TwoDels1InsStringBoundError.bam",
            "11",
            1279500,
            1281000,
            "300",
            True,
        ),
        (
            "threeIndels",
            p.fa_b37,
            f"{p.vj_bams}/threeIndels_zero_deletion_tumor.bam",
            "20",
            62361250,
            62361500,
            "80",
            False,
        ),
        (
            "HG002_CMRG_p",
            p.giab_ref,
            os.path.join(w4, "hg002_cmrg_mosaic", "HG002.cmrg_mosaic.slice.bam"),
            "chr1",
            1019800,
            1021200,
            "350",
            True,
        ),
    ):
        reg = f"{chrom}:{sp_i}-{ep_i}"
        depth_out = subprocess.check_output(
            ["samtools", "depth", "-Q", "1", "-r", reg, pbam], text=True
        )
        covered = {
            int(ln.split("\t")[1])
            for ln in depth_out.splitlines()
            if ln.strip() and int(ln.split("\t")[2]) > 0
        }
        vu = cache.run_text(
            f"w5_p_u_{pname}",
            rfa,
            pbam,
            ["-R", reg, "-p", "--compat=off", "--vcf-all-alleles"],
            threads_override=1,
        )
        vt = cache.run_text(
            f"w5_p_t_{pname}",
            rfa,
            pbam,
            ["-R", reg, "-p", "--compat=off", "--vcf-all-alleles", "--tile-size", tsz],
        )
        if full_span and vu != vt:
            raise AssertionError(f"{pname}: -p untiled != tiled ({tsz})")
        emitted = {
            int(ln.split("\t")[1])
            for ln in vu.splitlines()
            if not ln.startswith("#") and ln.strip()
        }
        if covered - emitted:
            raise AssertionError(
                f"{pname}: -p dropped covered coordinates: {sorted(covered - emitted)[:5]}"
            )

    # Gate 7: Subclonal somatic GT=0/1 recovery without --squash-ploidy on SEQC2 (using on-disk GRCh38.d1.vd1.sdf!)
    slices_bed = os.path.join(g4, "seqc2", "slices.bed")
    scoped_eval = os.path.join(p.work_tmp, "w5_seqc2_eval.bed")
    intersect_beds(slices_bed, os.path.join(g4, "seqc2", "eval.bed"), scoped_eval)
    fai_lens = read_fai_lengths(p.grch38_ref)
    raw_truth = subprocess.check_output(
        [
            "bcftools",
            "view",
            "-R",
            slices_bed,
            os.path.join(g4, "seqc2", "truth", "truth.vcf.gz"),
        ],
        text=True,
    )
    dip_truth = os.path.join(p.work_tmp, "w5_seqc2_dip_truth.vcf")
    with open(dip_truth, "w", encoding="utf-8") as out:
        out.write("##fileformat=VCFv4.2\n")
        for c, length in fai_lens.items():
            out.write(f"##contig=<ID={c},length={length}>\n")
        out.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        out.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTUMOR\n")
        for ln in raw_truth.splitlines():
            if not ln.startswith("#") and ln.strip():
                sp = ln.split("\t")
                if sp[0] in fai_lens:
                    m = TVAF_RE.search(sp[7])
                    tvaf = float(m.group(1)) if m else 0.30
                    gt = "1/1" if tvaf >= 0.80 else "0/1"
                    out.write(
                        f"{sp[0]}\t{sp[1]}\t{sp[2]}\t{sp[3]}\t{sp[4]}\t.\tPASS\t.\tGT\t{gt}\n"
                    )
    subprocess.run(["bgzip", "-f", dip_truth], check=True)
    subprocess.run(["tabix", "-f", "-p", "vcf", dip_truth + ".gz"], check=True)

    seqc2_pair = f"{g4}/seqc2/HCC1395.bam|{g4}/seqc2/HCC1395BL.bam"
    tp_counts = {}
    gt00_counts = {}
    for mtag, cflag in (("vj", "--compat=vardictjava"), ("off", "--compat=off")):
        rtxt = cache.run_text(
            f"w5_g7_seqc2_{mtag}",
            p.grch38_ref,
            seqc2_pair,
            [
                "-N",
                "TUMOR|NORMAL",
                "-c",
                "1",
                "-S",
                "2",
                "-E",
                "3",
                "-g",
                "4",
                "-z",
                "-f",
                "0.01",
                "--vcf-af",
                "0.30",
                "--fisher",
                cflag,
                slices_bed,
            ],
            kind="somatic",
            audit=(cflag == "--compat=off"),
        )
        som_p = os.path.join(p.work_tmp, f"w5_g7_{mtag}.vcf")
        gt00 = 0
        with open(som_p, "w", encoding="utf-8") as out:
            for ln in rtxt.splitlines():
                if ln.startswith("#"):
                    out.write(ln + "\n")
                elif "STATUS=StrongSomatic" in ln or "STATUS=LikelySomatic" in ln:
                    sp = ln.split("\t")
                    tf, nf = sp[9].split(":"), sp[10].split(":")
                    if (
                        tf[0] == "0/0"
                        and nf[0] == "0/0"
                        and (int(tf[2]) > 0 or int(nf[2]) > 0)
                    ):
                        gt00 += 1
                    out.write(ln + "\n")
        subprocess.run(["bgzip", "-f", som_p], check=True)
        subprocess.run(["tabix", "-f", "-p", "vcf", som_p + ".gz"], check=True)
        _, _, _, odir = rtg_eval.run_vcfeval(
            f"w5_g7_{mtag}",
            dip_truth + ".gz",
            som_p + ".gz",
            scoped_eval,
            p.sdf_d1vd1,
            squash_ploidy=False,
            sample_arg="TUMOR,TUMOR",
            all_records=True,
        )
        with gzip.open(os.path.join(odir, "tp.vcf.gz"), "rt", encoding="utf-8") as fh:
            tp_counts[mtag] = sum(1 for ln in fh if not ln.startswith("#"))
        gt00_counts[mtag] = gt00

    if (
        gt00_counts["vj"] < 10
        or gt00_counts["off"] != 0
        or tp_counts["off"] <= tp_counts["vj"]
    ):
        raise AssertionError(
            f"Gate 7 subclonal diploid GT recovery failed: tp={tp_counts}, gt00={gt00_counts}"
        )

    with metrics_lock:
        metrics["wave5"] = {
            "lgdel_csi_blocks": lgdel_blocks,
            "span3_csi_blocks": span3_blocks,
            "gate3_var_rows": g3_var_total,
            "subclonal_tp_vj": tp_counts["vj"],
            "subclonal_tp_off": tp_counts["off"],
        }
    print(
        f"  [PASS Wave-5] CSI blocks={lgdel_blocks}/{span3_blocks}, Gate3 .var={g3_var_total}, "
        f"IUPAC d1.vd1 Y/M green, diploid subclonal TP {tp_counts['vj']}->{tp_counts['off']} (GT=0/0 {gt00_counts['vj']}->0)"
    )


# =============================================================================
# Suite 3: Clinical Workflow Presets (--preset wgs|wes|amplicon|ctdna)
# =============================================================================
def run_suite_presets(
    p: Paths,
    cache: RunCache,
    metrics: dict[str, object],
    metrics_lock: threading.Lock,
) -> None:
    print("[Presets] Running 5 clinical workflow preset gates...")
    g4 = str(p.g4_dir)
    w4 = str(p.wave4_dir)

    # Gate 1: --preset wgs (HG002 3-col BED .tbi + HG008 3-col BED .csi + low-MQ Q20 AR-04 + 4-col 3'_UTR)
    hg2_bed3 = os.path.join(p.work_tmp, "p_hg002_3col.bed")
    with open(hg2_bed3, "w", encoding="utf-8") as fh:
        fh.write("chr20\t10000000\t10060000\n")
    hg2_wgs_gz = cache.run_vcf_gz(
        "preset_wgs_hg002",
        p.giab_ref,
        os.path.join(g4, "hg002", "HG002.chr20.bam"),
        ["--preset", "wgs", "-N", "HG002", hg2_bed3],
        preset_name="wgs",
        query_region="chr20:10000001-10060000",
    )
    if not os.path.isfile(hg2_wgs_gz + ".tbi"):
        raise AssertionError("preset_wgs_hg002: missing .tbi sidecar")

    hg8_bed3 = os.path.join(p.work_tmp, "p_hg008_3col.bed")
    with (
        open(os.path.join(g4, "hg008", "test5.bed"), "r", encoding="utf-8") as src,
        open(hg8_bed3, "w", encoding="utf-8") as dst,
    ):
        for ln in src:
            if ln.strip() and not ln.startswith("#"):
                sp = ln.rstrip("\n").split("\t")
                dst.write(f"{sp[0]}\t{sp[1]}\t{sp[2]}\n")
    hg8_wgs_gz = cache.run_vcf_gz(
        "preset_wgs_hg008",
        p.giab_ref,
        f"{g4}/hg008/HG008-T.slice.bam|{g4}/hg008/HG008-N.slice.bam",
        ["--preset", "wgs", "-N", "HG008_T|HG008_N", "--fisher", hg8_bed3],
        index_flag="--csi",
        kind="somatic",
        preset_name="wgs",
        query_region="chr1:72271447-72291446",
    )
    with gzip.open(hg8_wgs_gz, "rt", encoding="utf-8") as fh:
        for ln in fh:
            if not ln.startswith("#") and ln.strip():
                flt = ln.split("\t")[6]
                tags = flt.split(";")
                if len(tags) != len(set(tags)) or "Q20;Q20" in flt:
                    raise AssertionError(f"Duplicate FILTER tag in --preset wgs: {ln}")

    # AR-04 stress check: tumor MAPQ=5 (< 10) vs normal MAPQ=60 (> 10) on HG008 chr1:72271447-72276000
    lowmq_reg = "chr1:72271447-72276000"
    lowmq_t_sam = os.path.join(p.work_tmp, "hg008_lowmq_t.sam")
    lowmq_t_bam = os.path.join(p.work_tmp, "hg008_lowmq_t.bam")
    sam_t = subprocess.check_output(
        ["samtools", "view", "-h", f"{g4}/hg008/HG008-T.slice.bam", lowmq_reg],
        text=True,
    )
    with open(lowmq_t_sam, "w", encoding="utf-8") as fh:
        for line in sam_t.splitlines():
            if line.startswith("@"):
                fh.write(line + "\n")
            elif line.strip():
                cols = line.split("\t")
                cols[4] = "5"
                fh.write("\t".join(cols) + "\n")
    subprocess.run(
        ["samtools", "view", "-b", "-o", lowmq_t_bam, lowmq_t_sam], check=True
    )
    subprocess.run(["samtools", "index", lowmq_t_bam], check=True)
    lowmq_bed3 = os.path.join(p.work_tmp, "hg008_lowmq.bed")
    with open(lowmq_bed3, "w", encoding="utf-8") as fh:
        fh.write("chr1\t72271446\t72276000\n")
    lowmq_gz = cache.run_vcf_gz(
        "preset_wgs_hg008_lowmq",
        p.giab_ref,
        f"{lowmq_t_bam}|{g4}/hg008/HG008-N.slice.bam",
        ["--preset", "wgs", "-N", "TUMOR|NORMAL", lowmq_bed3],
        kind="somatic",
        preset_name="wgs",
        query_region=lowmq_reg,
    )
    q20_seen = 0
    with gzip.open(lowmq_gz, "rt", encoding="utf-8") as fh:
        for ln in fh:
            if not ln.startswith("#") and ln.strip():
                flt = ln.split("\t")[6]
                tags = flt.split(";")
                if (
                    "Q20;Q20" in flt
                    or tags.count("Q20") > 1
                    or len(tags) != len(set(tags))
                ):
                    raise AssertionError(
                        f"AR-04 regression: duplicate Q20;Q20 emitted on low-MAPQ paired SNV: {ln}"
                    )
                if "Q20" in tags:
                    q20_seen += 1
    if q20_seen < 1:
        raise AssertionError(
            "Expected >= 1 Q20-filtered record in AR-04 low-MAPQ paired somatic check"
        )

    utr_bed4 = os.path.join(p.work_tmp, "p_utr4.bed")
    with open(utr_bed4, "w", encoding="utf-8") as fh:
        fh.write("chr20\t10000000\t10030000\t3'_UTR\n")
    utr_var = cache.run_text(
        "preset_wgs_utr4",
        p.giab_ref,
        os.path.join(g4, "hg002", "HG002.chr20.bam"),
        ["--preset", "wgs", "--emit-intermediate", utr_bed4],
        audit=False,
    )
    if not utr_var.strip() or any(
        r.split("\t")[1] != "3'_UTR" for r in utr_var.splitlines() if r.strip()
    ):
        raise AssertionError("4-col 3'_UTR gene preservation under --preset wgs failed")

    # Gate 2: --preset wes + UCSC 8-col CDS BED8 non-hijack
    seqc2_pair = f"{g4}/seqc2/HCC1395.bam|{g4}/seqc2/HCC1395BL.bam"
    wes_bed4 = os.path.join(p.work_tmp, "p_seqc2_wes4.bed")
    ucsc_bed8 = os.path.join(p.work_tmp, "p_seqc2_wes8.bed")
    with open(wes_bed4, "w", encoding="utf-8") as fh:
        fh.write(
            "chr11\t6400000\t6459439\tslice_1\nchr17\t74747665\t74800000\tslice_3\n"
        )
    with open(ucsc_bed8, "w", encoding="utf-8") as fh:
        fh.write(
            "chr11\t6400000\t6459439\tslice_1\t0\t+\t6400500\t6459000\nchr17\t74747665\t74800000\tslice_3\t0\t+\t74748000\t74799500\n"
        )
    wes4_gz = cache.run_vcf_gz(
        "preset_wes4",
        p.grch38_ref,
        seqc2_pair,
        ["--preset", "wes", "-N", "HCC1395|HCC1395BL", "--fisher", wes_bed4],
        kind="somatic",
        preset_name="wes",
    )
    wes8_gz = cache.run_vcf_gz(
        "preset_wes8",
        p.grch38_ref,
        seqc2_pair,
        ["--preset", "wes", "-N", "HCC1395|HCC1395BL", "--fisher", ucsc_bed8],
        kind="somatic",
        preset_name="wes",
    )
    with (
        gzip.open(wes4_gz, "rt", encoding="utf-8") as f4,
        gzip.open(wes8_gz, "rt", encoding="utf-8") as f8,
    ):
        w8_all = f8.read()
        s4 = {
            tuple(ln.split("\t")[:5])
            for ln in f4
            if not ln.startswith("#") and ln.strip()
        }
        s8 = {
            tuple(ln.split("\t")[:5])
            for ln in w8_all.splitlines()
            if not ln.startswith("#") and ln.strip()
        }
    if "AMPBIAS" in w8_all or "GDAMP=" in w8_all or s4 != s8:
        raise AssertionError("UCSC 8-col BED8 hijacked --preset wes")

    # Gate 3: --preset amplicon (single 8-col, paired Illumina PE, QIAseq -sp)
    amp_l861q_gz = cache.run_vcf_gz(
        "preset_amp_l861q",
        p.fa_hg19,
        os.path.join(g4, "amplicon", "amplicon.bam"),
        [
            "--preset",
            "amplicon",
            os.path.join(g4, "amplicon", "correct_8columns_amplicon.bed"),
        ],
        kind="amplicon",
        preset_name="amplicon",
    )
    amp_ilm_gz = cache.run_vcf_gz(
        "preset_amp_ilm_tn",
        p.grch38_ref,
        f"{w4}/bam/SampleA_ILM1.bam|{w4}/bam/SampleB_ILM1.bam",
        [
            "--preset",
            "amplicon",
            "-N",
            "SampleA_ILM1|SampleB_ILM1",
            "--fisher",
            os.path.join(w4, "beds", "ilm_twoprimer_grch38.amp8.bed"),
        ],
        kind="somatic",
        preset_name="amplicon",
    )
    amp_qgn_gz = cache.run_vcf_gz(
        "preset_amp_qgn_sp",
        p.grch38_ref,
        os.path.join(w4, "bam", "SampleA_QGN1.bam"),
        [
            "--preset",
            "amplicon",
            "-sp",
            "-UN",
            os.path.join(w4, "beds", "qiaseq_spe_grch38.amp8.bed"),
        ],
        kind="amplicon",
        preset_name="amplicon",
    )
    for agz in (amp_l861q_gz, amp_ilm_gz, amp_qgn_gz):
        with gzip.open(agz, "rt", encoding="utf-8") as fh:
            if not any(
                "GDAMP=" in ln and ";TLAMP=" in ln
                for ln in fh
                if not ln.startswith("#")
            ):
                raise AssertionError(
                    f"{agz}: missing GDAMP/TLAMP under --preset amplicon"
                )

    # Gate 4: --preset ctdna ~1,000x 0.5% VAF real-read titration + SampleAC5 d100 override
    bam_a = os.path.join(w4, "bam", "SampleA_QGN1.bam")
    bam_b = os.path.join(w4, "bam", "SampleB_QGN1.bam")
    bam_ac5 = os.path.join(w4, "bam", "SampleAC5_QGN1.bam")
    target_chr, target_pos, win_reg = "chr12", 120999311, "chr12:120999050-120999600"
    wt_sam = os.path.join(p.work_tmp, "ctdna_titration.sam")
    wt_recs = subprocess.check_output(
        ["samtools", "view", "-F", "0xF04", bam_b, win_reg], text=True
    ).splitlines()
    with open(wt_sam, "w", encoding="utf-8") as hfh:
        subprocess.run(
            ["samtools", "view", "-H", bam_b, win_reg], stdout=hfh, check=True
        )
        hfh.flush()
        for r_i in range(1, 12):
            pref = f"wt_r{r_i}_"
            for rec in wt_recs:
                if rec:
                    hfh.write(pref + rec + "\n")
    sam_a = subprocess.check_output(
        [
            "samtools",
            "view",
            "-F",
            "0xF04",
            bam_a,
            f"{target_chr}:{target_pos}-{target_pos}",
        ],
        text=True,
    ).splitlines()
    fwd_p, rev_p, sfwd, srev = [], [], set(), set()
    for idx, rline in enumerate(sam_a):
        cols = rline.split("\t")
        flag, rpos, mq, seq, qual = (
            int(cols[1]),
            int(cols[3]),
            int(cols[4]),
            cols[9],
            cols[10],
        )
        if mq < 40:
            continue
        qpos, hit_alt = 0, False
        for n_s, op in CIGAR_RE.findall(cols[5]):
            n = int(n_s)
            if op in ("M", "=", "X"):
                if rpos <= target_pos < rpos + n:
                    qi = qpos + (target_pos - rpos)
                    if (
                        seq[qi].upper() == "A"
                        and (ord(qual[qi]) - 33) >= 30
                        and min(qi, len(seq) - 1 - qi) >= 12
                    ):
                        hit_alt = True
                    break
                rpos += n
                qpos += n
            elif op in ("I", "S"):
                qpos += n
            elif op in ("D", "N"):
                rpos += n
        if not hit_alt:
            continue
        astart = int(cols[3])
        cols[0], cols[1], cols[6], cols[7], cols[8] = (
            f"spikeA_{idx}_{cols[0]}",
            ("16" if (flag & 16) else "0"),
            "*",
            "0",
            "0",
        )
        if (flag & 16) == 0 and astart not in sfwd and len(fwd_p) < 3:
            sfwd.add(astart)
            fwd_p.append("\t".join(cols))
        elif (flag & 16) != 0 and astart not in srev and len(rev_p) < 3:
            srev.add(astart)
            rev_p.append("\t".join(cols))
    with open(wt_sam, "a", encoding="utf-8") as ofh:
        for rec in fwd_p + rev_p:
            ofh.write(rec + "\n")
    titration_bam = os.path.join(p.work_tmp, "ctdna_1000x_0p5pct.bam")
    subprocess.run(["samtools", "sort", "-o", titration_bam, wt_sam], check=True)
    subprocess.run(["samtools", "index", titration_bam], check=True)

    ctdna_bed3 = os.path.join(p.work_tmp, "ctdna_locus.bed")
    with open(ctdna_bed3, "w", encoding="utf-8") as fh:
        fh.write("chr12\t120999118\t120999522\n")
    off_def = cache.run_text(
        "ctdna_off_def",
        p.grch38_ref,
        titration_bam,
        ["--compat=off", "-c", "1", "-S", "2", "-E", "3", "-z", ctdna_bed3],
    )
    if any(
        int(ln.split("\t")[1]) == target_pos
        for ln in off_def.splitlines()
        if not ln.startswith("#") and ln.strip()
    ):
        raise AssertionError(
            "Default --compat=off (-f 0.01) unexpectedly called 0.5% titration locus"
        )
    ctdna_gz = cache.run_vcf_gz(
        "preset_ctdna_1000x",
        p.grch38_ref,
        titration_bam,
        ["--preset", "ctdna", "-N", "CTDNA_0P5", ctdna_bed3],
        preset_name="ctdna",
    )
    with gzip.open(ctdna_gz, "rt", encoding="utf-8") as fh:
        ct_hits = [
            ln.rstrip("\n").split("\t")
            for ln in fh
            if not ln.startswith("#")
            and ln.strip()
            and int(ln.split("\t")[1]) == target_pos
            and ln.split("\t")[4] == "A"
        ]
    if (
        len(ct_hits) != 1
        or ct_hits[0][6] != "PASS"
        or not ct_hits[0][9].startswith("0/1:")
    ):
        raise AssertionError(
            f"Expected PASS GT=0/1 at 0.5% ctDNA titration locus, got {ct_hits}"
        )

    ac5_bed3 = os.path.join(p.work_tmp, "ac5_inserts.bed")
    with (
        open(
            os.path.join(w4, "beds", "qiaseq_spe_grch38.amp8.bed"),
            "r",
            encoding="utf-8",
        ) as src,
        open(ac5_bed3, "w", encoding="utf-8") as dst,
    ):
        for ln in src:
            if ln.strip() and not ln.startswith("#"):
                sp = ln.rstrip("\n").split("\t")
                dst.write(f"{sp[0]}\t{sp[6]}\t{sp[7]}\n")
    ac5_def = cache.run_text(
        "preset_ctdna_ac5_d100", p.grch38_ref, bam_ac5, ["--preset", "ctdna", ac5_bed3]
    )
    ac5_ov = cache.run_text(
        "preset_ctdna_ac5_d20",
        p.grch38_ref,
        bam_ac5,
        ["--preset", "ctdna", "--vcf-min-depth", "20", ac5_bed3],
    )
    d100_only = {
        tuple(ln.split("\t")[:5])
        for ln in ac5_def.splitlines()
        if not ln.startswith("#") and ln.strip() and ln.split("\t")[6] == "d100"
    }
    ov_pass = {
        tuple(ln.split("\t")[:5])
        for ln in ac5_ov.splitlines()
        if not ln.startswith("#") and ln.strip() and ln.split("\t")[6] == "PASS"
    }
    if len(d100_only) < 10 or (d100_only - ov_pass):
        raise AssertionError(
            "--preset ctdna d100 -> --vcf-min-depth 20 promotion check failed"
        )

    # Gate 5: -R 1-based coordinate invariance & 7 negative CLI guards
    reg_str = "chr20:10000001-10035000"
    hg2_bam = os.path.join(g4, "hg002", "HG002.chr20.bam")
    pr_vcf = cache.run_text(
        "preset_wgs_R",
        p.giab_ref,
        hg2_bam,
        ["--preset", "wgs", "-f", "0.01", "-R", reg_str],
    )
    co_vcf = cache.run_text(
        "compat_off_R",
        p.giab_ref,
        hg2_bam,
        ["--compat=off", "-u", "-f", "0.01", "-R", reg_str],
    )
    p_coords = [
        tuple(ln.split("\t")[:5])
        for ln in pr_vcf.splitlines()
        if ln and not ln.startswith("#")
    ]
    c_coords = [
        tuple(ln.split("\t")[:5])
        for ln in co_vcf.splitlines()
        if ln and not ln.startswith("#")
    ]
    if (
        len(p_coords) < 15
        or p_coords != c_coords
        or "##FILTER=<ID=f0.01," not in pr_vcf
    ):
        raise AssertionError(
            "-R coordinate invariance / -f override under --preset wgs failed"
        )

    amp_bam = os.path.join(g4, "amplicon", "amplicon.bam")
    amp_bed = os.path.join(g4, "amplicon", "correct_8columns_amplicon.bed")
    neg_guards = [
        (
            [
                p.vdr_bin,
                "--preset",
                "wgs",
                "--parity",
                "-G",
                p.giab_ref,
                "-b",
                hg2_bam,
                "-R",
                "chr20:10000001-10000100",
            ],
            ("--preset", "--parity"),
        ),
        (
            [
                p.vdr_bin,
                "--preset",
                "wgs",
                "--compat=vardictjava",
                "-G",
                p.giab_ref,
                "-b",
                hg2_bam,
                "-R",
                "chr20:10000001-10000100",
            ],
            ("--preset", "--compat=vardictjava"),
        ),
        (
            [
                p.vdr_bin,
                "--preset",
                "hifi",
                "--parity",
                "-G",
                p.giab_ref,
                "-b",
                hg2_bam,
                "-R",
                "chr20:10000001-10000100",
            ],
            ("--preset", "--parity"),
        ),
        (
            [
                p.vdr_bin,
                "--preset",
                "amplicon",
                "-G",
                p.fa_hg19,
                "-b",
                amp_bam,
                "-R",
                "chr1:100-200",
            ],
            ("--preset amplicon", "-R"),
        ),
        (
            [
                p.vdr_bin,
                "--preset",
                "amplicon",
                "-i",
                "-G",
                p.fa_hg19,
                "-b",
                amp_bam,
                amp_bed,
            ],
            ("--preset amplicon", "-i"),
        ),
        (
            [
                p.vdr_bin,
                "--preset",
                "ctdna",
                "-sp",
                "-G",
                p.giab_ref,
                "-b",
                hg2_bam,
                "-R",
                "chr20:10000001-10000100",
            ],
            ("--amplicon-single-primer", "-a"),
        ),
        (
            [
                p.vdr_bin,
                "-orientation-bias",
                "-G",
                p.giab_ref,
                "-b",
                hg2_bam,
                "-R",
                "chr20:10000001-10000100",
            ],
            ("--orientation-bias",),
        ),
        (
            [
                p.vdr_bin,
                "--orientation-bias=bad",
                "-G",
                p.giab_ref,
                "-b",
                hg2_bam,
                "-R",
                "chr20:10000001-10000100",
            ],
            ("Invalid --orientation-bias", "annotate", "learn", "off"),
        ),
        (
            [
                p.vdr_bin,
                "--orientation-bias=learn:1.5",
                "-G",
                p.giab_ref,
                "-b",
                hg2_bam,
                "-R",
                "chr20:10000001-10000100",
            ],
            ("Invalid --orientation-bias",),
        ),
        (
            [
                p.vdr_bin,
                "-hotspot",
                "-G",
                p.giab_ref,
                "-b",
                hg2_bam,
                "-R",
                "chr20:10000001-10000100",
            ],
            ("--hotspot",),
        ),
        (
            [
                p.vdr_bin,
                "--hotspot=builtin:bad:1",
                "-G",
                p.giab_ref,
                "-b",
                hg2_bam,
                "-R",
                "chr20:10000001-10000100",
            ],
            ("Invalid --hotspot",),
        ),
        (
            [
                p.vdr_bin,
                "--compat=v1.1",
                "--compat=v1.2",
                "-G",
                p.giab_ref,
                "-b",
                hg2_bam,
                "-R",
                "chr20:10000001-10000100",
            ],
            ("Conflicting --compat targets", "v1.1", "v1.2"),
        ),
        (
            [
                p.vdr_bin,
                "--compat=v1.2",
                "--compat=v1.3",
                "-G",
                p.giab_ref,
                "-b",
                hg2_bam,
                "-R",
                "chr20:10000001-10000100",
            ],
            ("Conflicting --compat targets", "v1.2", "v1.3"),
        ),
        (
            [
                p.vdr_bin,
                "--parity",
                "--compat=v1.2",
                "-G",
                p.giab_ref,
                "-b",
                hg2_bam,
                "-R",
                "chr20:10000001-10000100",
            ],
            ("Conflicting flags", "--parity", "v1.2"),
        ),
        (
            [
                p.vdr_bin,
                "--parity",
                "--compat=v1.3",
                "-G",
                p.giab_ref,
                "-b",
                hg2_bam,
                "-R",
                "chr20:10000001-10000100",
            ],
            ("Conflicting flags", "--parity", "v1.3"),
        ),
        (
            [
                p.vdr_bin,
                "-noise-model",
                "-G",
                p.giab_ref,
                "-b",
                hg2_bam,
                "-R",
                "chr20:10000001-10000100",
            ],
            ("--noise-model",),
        ),
        (
            [
                p.vdr_bin,
                "--noise-model=bad",
                "-G",
                p.giab_ref,
                "-b",
                hg2_bam,
                "-R",
                "chr20:10000001-10000100",
            ],
            ("Invalid --noise-model", "annotate", "off"),
        ),
        (
            [
                p.vdr_bin,
                "-methylation",
                "-G",
                p.giab_ref,
                "-b",
                hg2_bam,
                "-R",
                "chr20:10000001-10000100",
            ],
            ("--methylation",),
        ),
        (
            [
                p.vdr_bin,
                "--preset",
                "unknown",
                "-G",
                p.giab_ref,
                "-b",
                hg2_bam,
                "-R",
                "chr20:10000001-10000100",
            ],
            ("Invalid --preset", "hifi", "ont", "ultima"),
        ),
        (
            [
                p.vdr_bin,
                "-preset",
                "wgs",
                "-G",
                p.giab_ref,
                "-b",
                hg2_bam,
                "-R",
                "chr20:10000001-10000100",
            ],
            ("--preset",),
        ),
    ]
    for cmd, subs in neg_guards:
        res = subprocess.run(cmd, capture_output=True, text=True, check=False)
        comb = (res.stderr or "") + "\n" + (res.stdout or "")
        if (
            res.returncode == 0
            or "panicked at" in comb
            or any(s not in comb for s in subs)
        ):
            raise AssertionError(f"Negative preset guard failed: {cmd} -> {comb!r}")

    # Positive long-read preset smoke checks (--preset hifi & --preset ont default noise_model + =off override)
    hifi_smoke = cache.run_text(
        "preset_hifi_smoke",
        p.giab_ref,
        hg2_bam,
        ["--preset", "hifi", "-R", "chr20:10000001-10010000"],
    )
    ont_smoke = cache.run_text(
        "preset_ont_smoke",
        p.giab_ref,
        hg2_bam,
        ["--preset", "ont", "-R", "chr20:10000001-10010000"],
    )
    hifi_nm_off = cache.run_text(
        "preset_hifi_nm_off",
        p.giab_ref,
        hg2_bam,
        ["--preset", "hifi", "--noise-model=off", "-R", "chr20:10000001-10010000"],
    )
    # Header/flag smoke only: scratch/g4 lacks a UG100 BAM, so reuse hg2_bam; real UG100 validation ran on non-holdout P9 C11-D2 HG008 Ultima.
    ultima_smoke = cache.run_text(
        "preset_ultima_smoke",
        p.giab_ref,
        hg2_bam,
        ["--preset", "ultima", "-R", "chr20:10000001-10010000"],
    )
    ultima_nm_off = cache.run_text(
        "preset_ultima_nm_off",
        p.giab_ref,
        hg2_bam,
        ["--preset", "ultima", "--noise-model=off", "-R", "chr20:10000001-10010000"],
    )
    if (
        "##VarDictRustPreset=hifi" not in hifi_smoke
        or "##VarDictRustPreset=ont" not in ont_smoke
        or "##VarDictRustPreset=ultima" not in ultima_smoke
        or "##VarDictRustCompat=off" not in ultima_smoke
        or "##FILTER=<ID=NM5.25," not in ultima_smoke
        or "##FORMAT=<ID=PS," in ultima_smoke
        or "##FILTER=<ID=HapBias," in ultima_smoke
        or "##INFO=<ID=ERRP," not in hifi_smoke
        or "##FILTER=<ID=PolymerNoise," not in hifi_smoke
        or "##INFO=<ID=ERRP," not in ont_smoke
        or "##FILTER=<ID=PolymerNoise," not in ont_smoke
        or "##INFO=<ID=ERRP," not in ultima_smoke
        or "##FILTER=<ID=PolymerNoise," not in ultima_smoke
        or "##INFO=<ID=ERRP," in hifi_nm_off
        or "##FILTER=<ID=PolymerNoise," in hifi_nm_off
        or "##INFO=<ID=ERRP," in ultima_nm_off
        or "##FILTER=<ID=PolymerNoise," in ultima_nm_off
    ):
        raise AssertionError(
            "Preset hifi/ont/ultima default --noise-model or --noise-model=off header check failed"
        )

    # Gate 6: --preset somatic (paired tumor-normal WGS defaults: -V 0.02, --vcf-pval 0.01, -u, OB=learn, NM=0.005)
    # Validated on non-holdout GIAB HG008-T|N and SEQC2 HCC1395|HCC1395BL slices.
    hg008_pair = f"{g4}/hg008/HG008-T.slice.bam|{g4}/hg008/HG008-N.slice.bam"
    seqc2_slices = os.path.join(g4, "seqc2", "slices.bed")
    som_pair_cases = [
        ("hg008", hg008_pair, hg8_bed3, "HG008_T|HG008_N"),
        (
            "hcc1395",
            f"{g4}/seqc2/HCC1395.bam|{g4}/seqc2/HCC1395BL.bam",
            seqc2_slices,
            "HCC1395|HCC1395BL",
        ),
    ]
    som_metrics: dict[str, dict[str, int]] = {}
    for s_tag, s_pair, s_bed, s_name in som_pair_cases:
        som_txt = cache.run_text(
            f"preset_somatic_{s_tag}",
            p.grch38_ref,
            s_pair,
            ["--preset", "somatic", "-N", s_name, "--fisher", s_bed],
            kind="somatic",
        )
        som_tiled_txt = cache.run_text(
            f"preset_somatic_{s_tag}_t50k",
            p.grch38_ref,
            s_pair,
            [
                "--preset",
                "somatic",
                "-N",
                s_name,
                "--fisher",
                "--tile-size",
                "50000",
                s_bed,
            ],
            kind="somatic",
        )
        if som_txt != som_tiled_txt:
            raise AssertionError(
                f"--preset somatic {s_tag}: Tiled(50k) != Untiled"
            )
        wgs_txt = cache.run_text(
            f"preset_wgs_cmp_{s_tag}",
            p.grch38_ref,
            s_pair,
            ["--preset", "wgs", "-N", s_name, "--fisher", s_bed],
            kind="somatic",
        )
        for req_hdr in (
            "##VarDictRustPreset=somatic",
            "##VarDictRustCompat=off",
            "##VarDictRustOrientationPrior=model=NetAsym12;",
            "##INFO=<ID=ERRP,",
            "##FILTER=<ID=PolymerNoise,",
            "##FILTER=<ID=PreVcfDrop,",
            "##INFO=<ID=P0.01Likely,",
        ):
            if req_hdr not in som_txt:
                raise AssertionError(
                    f"--preset somatic {s_tag}: missing header {req_hdr}"
                )
        som_pass = sum(
            1
            for ln in som_txt.splitlines()
            if ln and not ln.startswith("#") and ln.split("\t")[6] == "PASS"
        )
        wgs_pass = sum(
            1
            for ln in wgs_txt.splitlines()
            if ln and not ln.startswith("#") and ln.split("\t")[6] == "PASS"
        )
        if som_pass > wgs_pass:
            raise AssertionError(
                f"--preset somatic {s_tag}: expected PASS count <= --preset wgs ({som_pass} > {wgs_pass})"
            )
        som_metrics[s_tag] = {"somatic_pass": som_pass, "wgs_pass": wgs_pass}

    with metrics_lock:
        metrics["presets"] = {
            "wes_sites": len(s4),
            "ctdna_d100_promoted": len(d100_only),
            "r_coord_sites": len(p_coords),
            "ar04_q20_seen": q20_seen,
            "neg_guards": len(neg_guards),
            "somatic_gate": som_metrics,
        }
    print(
        f"  [PASS Presets] WGS(AR-04 Q20={q20_seen})/Somatic({som_metrics})/WES({len(s4)})/Amplicon/ctDNA(0.5% PASS, +{len(d100_only)} d100->d20)/HiFi/ONT/Ultima/{len(neg_guards)} negative guards green"
    )


def _rel_input_key(p: Paths, path: str | Path) -> str:
    raw = str(path)
    for prefix in (str(p.data_root) + os.sep, str(p.root_dir) + os.sep):
        if raw.startswith(prefix):
            return raw[len(prefix) :]
    for marker in ("scratch/g4/", "VarDictJava/", "fixtures/"):
        if marker in raw:
            return raw[raw.index(marker) :]
    return raw


def _pin_input_shas(p: Paths, paths: list[str | Path]) -> dict[str, str]:
    shacache_path = p.data_root / "scratch" / "golden-store" / ".shacache.json"
    out: dict[str, str] = {}
    for item in paths:
        fp = Path(item)
        if not fp.is_file():
            continue
        out[_rel_input_key(p, fp)] = confusion_ratchet.sha256_file_cached(
            fp, shacache_path=shacache_path
        )
    return out


def _record_rtg_ratchet_cell(
    p: Paths,
    ratchet_cells: dict[str, dict[str, object]],
    metrics_lock: threading.Lock,
    *,
    cell_id: str,
    cohort: str,
    mode: str,
    compat_tier: str,
    rtg_out_dir: str,
    truth_vcf_gz: str,
    eval_bed: str,
    input_files: list[str | Path],
    phased_tp: int | None = None,
    aardvark_available: bool | None = None,
) -> None:
    quad_data = confusion_ratchet.compute_rtg_quadrants(
        rtg_out_dir, truth_vcf_gz, eval_bed, phased_tp=phased_tp
    )
    entry: dict[str, object] = {
        "cohort": cohort,
        "mode": mode,
        "compat_tier": compat_tier,
        "lock_policy": "exact"
        if compat_tier in confusion_ratchet.FROZEN_TIERS
        else "monotonic",
        "cell_kind": "truth",
        "input_sha256": _pin_input_shas(p, input_files),
        **quad_data,
    }
    if aardvark_available is not None:
        entry["aardvark_available"] = aardvark_available
    with metrics_lock:
        ratchet_cells[cell_id] = entry


def _verify_bcf2_methylation_roundtrip(
    work_tmp: str,
    tag: str,
    vcf_text: str,
    *,
    require_missing_meth: bool = False,
) -> dict[str, int]:
    """Gap 3 (#179/#180/#195): Live bcftools view -Ob binary BCF2 round-trip on --methylation VCFs."""
    in_vcf = os.path.join(work_tmp, f"{tag}_meth_in.vcf")
    out_bcf = os.path.join(work_tmp, f"{tag}_meth.bcf")
    with open(in_vcf, "w", encoding="utf-8") as fh:
        fh.write(vcf_text)
    enc = subprocess.run(
        ["bcftools", "view", "-Ob", "-o", out_bcf, in_vcf],
        capture_output=True,
        text=True,
        check=True,
    )
    subprocess.run(
        ["bcftools", "index", "-f", out_bcf], capture_output=True, text=True, check=True
    )
    dec = subprocess.run(
        ["bcftools", "view", "-H", out_bcf],
        capture_output=True,
        text=True,
        check=True,
    )
    for stage_lbl, err_txt in (
        ("encode", enc.stderr or ""),
        ("decode", dec.stderr or ""),
    ):
        if "[E::" in err_txt or "[W::" in err_txt:
            raise AssertionError(
                f"BCF2 {tag} {stage_lbl} emitted bcftools warning/error: {err_txt!r}"
            )
    in_rows = [
        ln.split("\t") for ln in vcf_text.splitlines() if ln and not ln.startswith("#")
    ]
    out_rows = [
        ln.split("\t")
        for ln in dec.stdout.splitlines()
        if ln and not ln.startswith("#")
    ]
    if not in_rows or len(in_rows) != len(out_rows):
        raise AssertionError(
            f"BCF2 {tag} record count mismatch: in={len(in_rows)} vs bcf={len(out_rows)}"
        )
    missing_meth_entries = 0
    for ir, orow in zip(in_rows, out_rows):
        if ir[:5] != orow[:5] or ir[6] != orow[6]:
            raise AssertionError(
                f"BCF2 {tag} core record mismatch: {ir[:7]} vs {orow[:7]}"
            )
        fkeys_in = ir[8].split(":")
        fkeys_out = orow[8].split(":")
        if "METH" not in fkeys_in or "METH" not in fkeys_out:
            raise AssertionError(
                f"BCF2 {tag} missing FORMAT/METH across round-trip: {ir[8]} vs {orow[8]}"
            )
        mi_in = fkeys_in.index("METH")
        mi_out = fkeys_out.index("METH")
        for s_in, s_out in zip(ir[9:], orow[9:]):
            in_toks = s_in.split(":")[mi_in].split(",")
            out_toks = s_out.split(":")[mi_out].split(",")
            if len(in_toks) != len(out_toks):
                raise AssertionError(
                    f"BCF2 {tag} FORMAT/METH Number=R arity drift: {in_toks} vs {out_toks}"
                )
            for ti, to in zip(in_toks, out_toks):
                if ti == ".":
                    if to != ".":
                        raise AssertionError(
                            f"BCF2 {tag} corrupted '.' missing METH entry -> {to!r}"
                        )
                    missing_meth_entries += 1
                else:
                    if to == "." or abs(float(ti) - float(to)) > 1e-4:
                        raise AssertionError(
                            f"BCF2 {tag} METH float drift: {ti} vs {to}"
                        )
    if require_missing_meth and missing_meth_entries < 1:
        raise AssertionError(
            f"BCF2 {tag} expected >= 1 '.' missing FORMAT/METH entry to verify BCF2 float-missing encoding"
        )
    return {"records": len(in_rows), "missing_meth_entries": missing_meth_entries}


def _verify_cram_csi_parity(
    p: Paths,
    cache: RunCache,
    tag: str,
    ref_fa: str,
    bam_spec: str,
    vdr_args: list[str],
    query_reg: str,
    *,
    kind: str = "simple",
    preset_name: str | None = None,
) -> int:
    """Gap 6 (#176 noodles 0.120): Real clinical BAM == CRAM + --output *.vcf.gz --csi + bcftools view -r."""
    cram_parts: list[str] = []
    for idx, src_bam in enumerate(bam_spec.split("|")):
        cram_p = os.path.join(p.work_tmp, f"{tag}_{idx}.cram")
        subprocess.run(
            ["samtools", "view", "-C", "-T", ref_fa, "-o", cram_p, src_bam, query_reg],
            stderr=subprocess.DEVNULL,
            check=True,
        )
        subprocess.run(
            ["samtools", "index", cram_p], stderr=subprocess.DEVNULL, check=True
        )
        cram_parts.append(cram_p)
    cram_spec = "|".join(cram_parts)
    bam_gz = cache.run_vcf_gz(
        f"{tag}_bam_csi",
        ref_fa,
        bam_spec,
        vdr_args,
        index_flag="--csi",
        kind=kind,
        preset_name=preset_name,
        query_region=query_reg,
    )
    cram_gz = cache.run_vcf_gz(
        f"{tag}_cram_csi",
        ref_fa,
        cram_spec,
        vdr_args,
        index_flag="--csi",
        kind=kind,
        preset_name=preset_name,
        query_region=query_reg,
    )
    if not os.path.isfile(bam_gz + ".csi") or not os.path.isfile(cram_gz + ".csi"):
        raise AssertionError(f"Gap 6 {tag}: missing .csi index sidecar")
    bcf_bam = subprocess.check_output(
        ["bcftools", "view", "-H", "-r", query_reg, bam_gz], text=True
    )
    bcf_cram = subprocess.check_output(
        ["bcftools", "view", "-H", "-r", query_reg, cram_gz], text=True
    )
    b_rows = [ln.split("\t") for ln in bcf_bam.splitlines() if ln.strip()]
    c_rows = [ln.split("\t") for ln in bcf_cram.splitlines() if ln.strip()]
    if not b_rows or b_rows != c_rows:
        raise AssertionError(
            f"Gap 6 {tag}: BAM vs CRAM (--output *.vcf.gz --csi / bcftools view -r {query_reg}) mismatch: "
            f"bam={len(b_rows)} vs cram={len(c_rows)}"
        )
    return len(b_rows)


def parse_aardvark_phase_summary(tsv_path: str | Path) -> tuple[float, float]:
    """Explicitly parse `aardvark phase-compare` `phase_summary.tsv`'s `ALL` row (`metric_f1`, `metric_precision`)."""
    p = Path(tsv_path)
    if not p.is_file():
        raise AssertionError(f"Missing aardvark phase_summary.tsv at {p}")
    lines = [
        ln.rstrip("\r\n")
        for ln in p.read_text(encoding="utf-8").splitlines()
        if ln.strip()
    ]
    if len(lines) < 2:
        raise AssertionError(f"Empty or header-only aardvark phase_summary.tsv at {p}")
    header = lines[0].split("\t")
    try:
        f1_idx = header.index("metric_f1")
        pr_idx = header.index("metric_precision")
    except ValueError as exc:
        raise AssertionError(
            f"aardvark phase_summary.tsv missing metric_f1/metric_precision columns: header={header!r}"
        ) from exc
    for row_ln in lines[1:]:
        cols = row_ln.split("\t")
        if len(cols) <= max(f1_idx, pr_idx):
            continue
        if cols[0] == "ALL" or "ALL" in cols[: max(1, min(3, len(cols)))]:
            return float(cols[f1_idx]), float(cols[pr_idx])
    raise AssertionError(f"aardvark phase_summary.tsv missing ALL summary row in {p}")


def _run_aardvark_phase_gate(
    work_tmp: str,
    tag: str,
    truth_gz: str,
    calls_gz: str,
    eval_bed: str,
    *,
    rtg_out_dir: str,
    min_f1: float,
    min_prec: float,
) -> dict[str, object]:
    """Gap 7 (#202/#203): Live aardvark phase-compare (300 bp & 2.5 Mbp) when installed; graceful report if absent."""
    # Always compute RTG-verified phased TP counts from rtg vcfeval tp.vcf.gz (GT contains '|' and PS != '.')
    phased_tp = 0
    phased_het_called = 0
    tp_vcf_gz = os.path.join(rtg_out_dir, "tp.vcf.gz")
    with gzip.open(tp_vcf_gz, "rt", encoding="utf-8") as fh:
        for ln in fh:
            if not ln.startswith("#") and ln.strip():
                sp = ln.split("\t")
                if len(sp) < 10:
                    continue
                fvals = dict(zip(sp[8].split(":"), sp[9].split(":")))
                gt = fvals.get("GT", "")
                ps = fvals.get("PS", ".")
                if "|" in gt and ps not in ("", "."):
                    phased_tp += 1
                    if gt in ("0|1", "1|0"):
                        phased_het_called += 1
    if phased_tp < 500:
        raise AssertionError(
            f"Gap 7 {tag}: expected >= 500 RTG-verified phased TPs (| GT + numeric PS) in {tp_vcf_gz}, got {phased_tp}"
        )

    aardvark_bin = shutil.which("aardvark")
    if aardvark_bin is None:
        return {
            "available": False,
            "reason": "aardvark binary not found in PATH or G4_TOOLS_BIN",
            "internal_phased_tp": phased_tp,
            "internal_phased_het": phased_het_called,
        }

    ver_res = subprocess.run(
        [aardvark_bin, "--version"], capture_output=True, text=True, check=False
    )
    ver_str = (
        (ver_res.stdout or ver_res.stderr or "").strip().splitlines()[0]
        if (ver_res.stdout or ver_res.stderr)
        else "unknown"
    )
    block_results: dict[str, dict[str, float]] = {}
    for blk_lbl, blk_bp in (("300bp", "300"), ("2p5Mbp", "2500000")):
        out_dir = os.path.join(work_tmp, f"{tag}_aardvark_{blk_lbl}")
        os.makedirs(out_dir, exist_ok=True)
        res = subprocess.run(
            [
                aardvark_bin,
                "phase-compare",
                "--truth-vcf",
                truth_gz,
                "--query-vcf",
                calls_gz,
                "--regions",
                eval_bed,
                "--max-window-length",
                blk_bp,
                "--output-dir",
                out_dir,
            ],
            capture_output=True,
            text=True,
            check=False,
        )
        if res.returncode != 0:
            raise AssertionError(
                f"Gap 7 {tag} aardvark phase-compare ({blk_lbl}) failed: {res.stderr!r}"
            )
        f1_v, pr_v = parse_aardvark_phase_summary(Path(out_dir) / "phase_summary.tsv")
        if f1_v < min_f1 or pr_v < min_prec:
            raise AssertionError(
                f"Gap 7 {tag} aardvark ({blk_lbl}) below clinical floor: F1={f1_v:.4f} (<{min_f1}) or Prec={pr_v:.4f} (<{min_prec})"
            )
        block_results[blk_lbl] = {"f1": f1_v, "precision": pr_v}
    return {
        "available": True,
        "version": ver_str,
        "blocks": block_results,
        "internal_phased_tp": phased_tp,
        "internal_phased_het": phased_het_called,
    }


def _run_gap1_and_gap3_wave7_wave8_gates(
    p: Paths, cache: RunCache
) -> dict[str, object]:
    """Gap 1 (Wave-7 #171 Switches 39..=41) & Gap 3 (Wave-8 Switches 43..=48) explicit real-BAM VCF gates."""
    g4 = str(p.g4_dir)
    # 1) Switch 39 (somatic_loh_homozygous_alt): StrongLOH.chr21.bam Germline (v1.1) -> LikelyLOH GT=1/1 (v1.2+) + StrongLOH 1/1
    sloh_pair = f"{p.vj_bams}/TumorA.StrongLOH.chr21.bam|{p.vj_bams}/NormalA.StrongLOH.chr21.bam"
    sloh_args = [
        "-N",
        "T|N",
        "-R",
        "21:10996701-11186054",
        "-Q",
        "10",
        "-f",
        "0.01",
        "-r",
        "2",
        "--fisher",
        "--vcf-all-alleles",
    ]
    sloh_v11 = _index_vcf_by_key(
        cache.run_text(
            "gap1_sw39_sloh_v11",
            p.fa_hg1k,
            sloh_pair,
            ["--compat=v1.1", *sloh_args],
            kind="somatic",
        )
    )
    sloh_off = _index_vcf_by_key(
        cache.run_text(
            "gap1_sw39_sloh_off",
            p.fa_hg1k,
            sloh_pair,
            ["--compat=off", *sloh_args],
            kind="somatic",
        )
    )
    for loh_k in (("21", 11057949, "T", "C"), ("21", 11074966, "T", "C")):
        if (
            loh_k not in sloh_v11
            or loh_k not in sloh_off
            or "STATUS=Germline;" not in sloh_v11[loh_k][7]
            or "STATUS=LikelyLOH;" not in sloh_off[loh_k][7]
            or sloh_off[loh_k][9].split(":")[0] != "1/1"
        ):
            raise AssertionError(
                f"Gap 1 Switch 39 StrongLOH {loh_k} failed: v11={sloh_v11.get(loh_k)}, off={sloh_off.get(loh_k)}"
            )
    strong_loh_11 = sum(
        1
        for c in sloh_off.values()
        if "STATUS=StrongLOH;" in c[7]
        and (c[9].split(":")[0] == "1/1" or c[10].split(":")[0] == "1/1")
    )
    if strong_loh_11 < 5:
        raise AssertionError(
            f"Gap 1 Switch 39 expected >= 5 StrongLOH 1/1 calls on StrongLOH.chr21.bam, got {strong_loh_11}"
        )

    # 2) Switch 40 (mnp_exact_right_fold): Colo829.chr20.DUPDiscSV chr20:47131169 CCCA>TGCG (DP 20->19)
    #    + GIAB HG008 chr5:82908780-82908920 MNVs
    cdup_args = [
        "-N",
        "COLO",
        "-R",
        "chr20:47131019-47131329",
        "-f",
        "0.01",
        "--vcf-all-alleles",
    ]
    cdup_v11 = _index_vcf_by_key(
        cache.run_text(
            "gap1_sw40_colo_v11",
            p.fa_hg19,
            f"{p.vj_bams}/Colo829.chr20.DUPDiscSV.bam",
            ["--compat=v1.1", *cdup_args],
        )
    )
    cdup_off = _index_vcf_by_key(
        cache.run_text(
            "gap1_sw40_colo_off",
            p.fa_hg19,
            f"{p.vj_bams}/Colo829.chr20.DUPDiscSV.bam",
            ["--compat=off", *cdup_args],
        )
    )
    cdup_k = ("chr20", 47131169, "CCCA", "TGCG")
    if cdup_k not in cdup_v11 or cdup_k not in cdup_off:
        raise AssertionError("Gap 1 Switch 40 missing Colo829 chr20:47131169 CCCA>TGCG")
    dp_v11_40 = int(
        dict(zip(cdup_v11[cdup_k][8].split(":"), cdup_v11[cdup_k][9].split(":")))["DP"]
    )
    dp_off_40 = int(
        dict(zip(cdup_off[cdup_k][8].split(":"), cdup_off[cdup_k][9].split(":")))["DP"]
    )
    if dp_v11_40 <= dp_off_40:
        raise AssertionError(
            f"Gap 1 Switch 40 Colo829 MNV right-fold DP did not tighten: v11={dp_v11_40} -> off={dp_off_40}"
        )

    hg008_pair = f"{g4}/hg008/HG008-T.slice.bam|{g4}/hg008/HG008-N.slice.bam"
    h8_mnv_v11 = _index_vcf_by_key(
        cache.run_text(
            "gap1_sw40_hg008_mnv_v11",
            p.giab_ref,
            hg008_pair,
            [
                "-N",
                "T|N",
                "-R",
                "chr5:82908780-82908920",
                "-f",
                "0.01",
                "--fisher",
                "--compat=v1.1",
                "--vcf-all-alleles",
            ],
            kind="somatic",
        )
    )
    h8_mnv_off = _index_vcf_by_key(
        cache.run_text(
            "gap1_sw40_hg008_mnv",
            p.giab_ref,
            hg008_pair,
            [
                "-N",
                "T|N",
                "-R",
                "chr5:82908780-82908920",
                "-f",
                "0.01",
                "--fisher",
                "--compat=off",
                "--vcf-all-alleles",
            ],
            kind="somatic",
        )
    )
    k_8854 = ("chr5", 82908854, "GTG", "ATA")
    k_8871 = ("chr5", 82908871, "TATG", "CATA")
    if k_8854 not in h8_mnv_off or h8_mnv_off[k_8854][6] != "PASS":
        raise AssertionError(
            f"Gap 1 Switch 40/44 HG008 MNV {k_8854} missing/non-PASS: {h8_mnv_off.get(k_8854)}"
        )
    if (
        k_8871 not in h8_mnv_v11
        or k_8871 not in h8_mnv_off
        or "STATUS=StrongSomatic;" not in h8_mnv_off[k_8871][7]
    ):
        raise AssertionError(
            f"Gap 1 Switch 40/44 HG008 MNV {k_8871} missing/non-StrongSomatic: {h8_mnv_off.get(k_8871)}"
        )
    vd_8871_v11 = int(
        dict(zip(h8_mnv_v11[k_8871][8].split(":"), h8_mnv_v11[k_8871][9].split(":")))[
            "VD"
        ]
    )
    vd_8871_off = int(
        dict(zip(h8_mnv_off[k_8871][8].split(":"), h8_mnv_off[k_8871][9].split(":")))[
            "VD"
        ]
    )
    if vd_8871_off <= vd_8871_v11:
        raise AssertionError(
            f"Gap 1 Switch 40/44/55 HG008 MNV {k_8871} VD did not increase: v11={vd_8871_v11} -> off={vd_8871_off}"
        )

    # 3) Switch 41 (strict_unspanned_lgins_stitch): SEQC2 HCC1395 chr9:137114380-137114540 213-bp lgins suppression
    lg_args = [
        "-N",
        "HCC1395",
        "-R",
        "chr9:137114380-137114540",
        "-f",
        "0.01",
        "--vcf-all-alleles",
    ]
    lg_v11 = _index_vcf_by_key(
        cache.run_text(
            "gap1_sw41_seqc2_v11",
            p.grch38_ref,
            f"{g4}/seqc2/HCC1395.bam",
            ["--compat=v1.1", *lg_args],
        )
    )
    lg_off = _index_vcf_by_key(
        cache.run_text(
            "gap1_sw41_seqc2_off",
            p.grch38_ref,
            f"{g4}/seqc2/HCC1395.bam",
            ["--compat=off", *lg_args],
        )
    )
    v11_phantom = [k for k in lg_v11 if k[1] == 137114440 and len(k[3]) > 100]
    off_phantom = [k for k in lg_off if k[1] == 137114440 and len(k[3]) > 100]
    if not v11_phantom or off_phantom or ("chr9", 137114482, "A", "G") not in lg_off:
        raise AssertionError(
            f"Gap 1 Switch 41 SEQC2 unspanned lgins suppression failed: v11={v11_phantom}, off={off_phantom}"
        )
    # Preserve real spanned +27 bp insertion in Colo829.chr10.LGINS30.bam
    lg30_off = _index_vcf_by_key(
        cache.run_text(
            "gap1_sw41_lgins30_off",
            p.fa_hg19,
            f"{p.vj_bams}/Colo829.chr10.LGINS30.bam",
            [
                "-N",
                "COLO",
                "-R",
                "chr10:127800917-127802207",
                "-f",
                "0.01",
                "--compat=off",
                "--vcf-all-alleles",
            ],
        )
    )
    if not any(len(k[3]) - len(k[2]) >= 25 for k in lg30_off):
        raise AssertionError(
            "Gap 1 Switch 41 dropped true spanned +27 bp insertion in Colo829.chr10.LGINS30.bam"
        )

    # 4) Gap 3 Wave-8 explicit locus checks: HG002 STR HICOV (Sw43), HG008-T|N LOH (Sw47), continuous PSTD/QSTD (Sw48)
    str_args = [
        "-N",
        "HG002",
        "-R",
        "chr20:19262980-19263110",
        "-f",
        "0.01",
        "--vcf-all-alleles",
    ]
    str_v11 = _index_vcf_by_key(
        cache.run_text(
            "gap3_sw43_str_v11",
            p.giab_ref,
            f"{g4}/hg002/HG002.chr20.bam",
            ["--compat=v1.1", *str_args],
        )
    )
    str_off = _index_vcf_by_key(
        cache.run_text(
            "gap3_sw43_str_off",
            p.giab_ref,
            f"{g4}/hg002/HG002.chr20.bam",
            ["--compat=off", *str_args],
        )
    )
    str_k = ("chr20", 19263033, "T", "TTGTGTGTGTG")
    hc_v11 = int(
        dict(x.split("=", 1) for x in str_v11[str_k][7].split(";") if "=" in x)["HICOV"]
    )
    hc_off = int(
        dict(x.split("=", 1) for x in str_off[str_k][7].split(";") if "=" in x)["HICOV"]
    )
    if hc_off <= hc_v11 or hc_off < 50:
        raise AssertionError(
            f"Gap 3 Switch 43 HG002 STR HICOV check failed: v11={hc_v11} -> off={hc_off}"
        )

    w8_loh_args = [
        "-N",
        "T|N",
        "-R",
        "chr1:56757650-56757980",
        "-f",
        "0.005",
        "--fisher",
        "--vcf-all-alleles",
    ]
    w8_loh_v11 = _index_vcf_by_key(
        cache.run_text(
            "gap3_sw47_loh_v11",
            p.giab_ref,
            hg008_pair,
            ["--compat=v1.1", *w8_loh_args],
            kind="somatic",
        )
    )
    w8_loh_off = _index_vcf_by_key(
        cache.run_text(
            "gap3_sw47_loh_off",
            p.giab_ref,
            hg008_pair,
            ["--compat=off", *w8_loh_args],
            kind="somatic",
        )
    )
    for k47 in (("chr1", 56757691, "T", "C"), ("chr1", 56757944, "ATTT", "A")):
        if (
            "STATUS=Germline;" not in w8_loh_v11[k47][7]
            or "STATUS=LikelyLOH;" not in w8_loh_off[k47][7]
        ):
            raise AssertionError(
                f"Gap 3 Switch 47 HG008 LOH rescue failed at {k47}: v11={w8_loh_v11.get(k47)}, off={w8_loh_off.get(k47)}"
            )
    # Switch 48: v1.1 emits binary PSTD/QSTD in {0,1}; v1.2+/off emits continuous SD > 1.0
    pstd_v11_vals = {
        dict(zip(c[8].split(":"), c[9].split(":")))["PSTD"] for c in w8_loh_v11.values()
    }
    pstd_off_cont = sum(
        1
        for c in w8_loh_off.values()
        if float(dict(zip(c[8].split(":"), c[9].split(":")))["PSTD"]) > 1.0
    )
    qstd_off_cont = sum(
        1
        for c in w8_loh_off.values()
        if float(dict(zip(c[8].split(":"), c[9].split(":")))["QSTD"]) > 1.0
    )
    if not pstd_v11_vals.issubset({"0", "1"}) or pstd_off_cont < 5 or qstd_off_cont < 5:
        raise AssertionError(
            f"Gap 3 Switch 48 continuous PSTD/QSTD failed: v11={pstd_v11_vals}, off_cont=(p={pstd_off_cont}, q={qstd_off_cont})"
        )

    return {
        "gap1_sw39_strongloh_11": strong_loh_11,
        "gap1_sw40_colo_dp": f"{dp_v11_40}->{dp_off_40}",
        "gap1_sw41_phantom_suppressed": len(v11_phantom),
        "gap3_sw43_str_hicov": f"{hc_v11}->{hc_off}",
        "gap3_sw47_loh_rescued": 2,
        "gap3_sw48_cont_pstd_qstd": (pstd_off_cont, qstd_off_cont),
    }


def _run_gap2_multitool_umi_and_grch37_hotspots(
    p: Paths,
    cache: RunCache,
    umi_dir: Path,
    dup_bed: str,
    spe_bed: str,
    vd_r248q_vj: int,
) -> dict[str, object]:
    """Gap 2 (#182) & Gap 7 GRCh37 lineage hotspots: DRAGEN XV/XW, UMI-tools UG/MI, GRCh37 builtin/solid/heme + custom .vcf.gz/.bed."""
    g2_dir = os.path.join(p.work_tmp, "gap2_umi_grch37")
    os.makedirs(g2_dir, exist_ok=True)
    dup_tumor = str(umi_dir / "SRR6109255.tp53_duplex.bam")
    spe_bam = str(umi_dir / "SampleA_QGN1.umi.bam")

    # 1) Project real SRR6109255.tp53_duplex.bam -> DRAGEN (XV:i / XW:i, stripping fgumi tags) BAM + CRAM
    dragen_sam = os.path.join(g2_dir, "srr6109255_dragen.sam")
    dragen_bam = os.path.join(g2_dir, "srr6109255_dragen.bam")
    dragen_cram = os.path.join(g2_dir, "srr6109255_dragen.cram")
    raw_hdr = subprocess.check_output(["samtools", "view", "-H", dup_tumor], text=True)
    raw_body = subprocess.check_output(["samtools", "view", dup_tumor], text=True)
    dragen_reads = 0
    fgumi_strip = (
        "cD:",
        "aD:",
        "bD:",
        "cM:",
        "aM:",
        "bM:",
        "cE:",
        "aE:",
        "bE:",
        "ad:",
        "bd:",
        "ae:",
        "be:",
        "cd:",
        "ce:",
        "ac:",
        "bc:",
        "MI:",
    )
    with open(dragen_sam, "w", encoding="utf-8") as fh:
        fh.write(raw_hdr)
        for ln in raw_body.splitlines():
            if not ln.strip():
                continue
            sc = ln.split("\t")
            ad_v = bd_v = 0
            kept = []
            for t in sc[11:]:
                if t.startswith("aD:i:"):
                    ad_v = int(t.split(":", 2)[2])
                elif t.startswith("bD:i:"):
                    bd_v = int(t.split(":", 2)[2])
                elif t.startswith(fgumi_strip):
                    continue
                else:
                    kept.append(t)
            if ad_v > 0 or bd_v > 0:
                kept.append(f"XV:i:{ad_v}")
                kept.append(f"XW:i:{bd_v}")
                dragen_reads += 1
            fh.write("\t".join(sc[:11] + kept) + "\n")
    subprocess.run(
        ["samtools", "view", "-b", "-o", dragen_bam, dragen_sam],
        stderr=subprocess.DEVNULL,
        check=True,
    )
    subprocess.run(
        ["samtools", "index", dragen_bam], stderr=subprocess.DEVNULL, check=True
    )
    subprocess.run(
        ["samtools", "view", "-C", "-T", p.grch38_ref, "-o", dragen_cram, dragen_bam],
        stderr=subprocess.DEVNULL,
        check=True,
    )
    subprocess.run(
        ["samtools", "index", dragen_cram], stderr=subprocess.DEVNULL, check=True
    )

    dragen_args = [
        "-N",
        "PF1_DRAGEN",
        "--preset",
        "ctdna",
        "--orientation-bias",
        dup_bed,
    ]
    dragen_bam_m = _index_vcf_by_key(
        cache.run_text("gap2_dragen_bam", p.grch38_ref, dragen_bam, dragen_args)
    )
    dragen_cram_m = _index_vcf_by_key(
        cache.run_text("gap2_dragen_cram", p.grch38_ref, dragen_cram, dragen_args)
    )
    r248q_k = ("chr17", 7674109, "G", "A")
    if (
        dragen_reads < 1000
        or dragen_bam_m != dragen_cram_m
        or r248q_k not in dragen_bam_m
    ):
        raise AssertionError(
            f"Gap 2 DRAGEN XV/XW BAM==CRAM check failed: reads={dragen_reads}, bam={len(dragen_bam_m)}, cram={len(dragen_cram_m)}"
        )
    dr_fmt = dict(
        zip(dragen_bam_m[r248q_k][8].split(":"), dragen_bam_m[r248q_k][9].split(":"))
    )
    if dragen_bam_m[r248q_k][6] != "PASS" or int(dr_fmt["VD"]) <= vd_r248q_vj:
        raise AssertionError(
            f"Gap 2 DRAGEN XV/XW TP53 R248Q Switch 42 rescue failed: {dr_fmt} vs vj={vd_r248q_vj}"
        )

    # 2) Project real SampleA_QGN1.umi.bam (R1 SE) -> UMI-tools (UG:i & MI:Z twin) BAM + CRAM
    ug_sam = os.path.join(g2_dir, "samplea_umitools_ug.sam")
    mi_sam = os.path.join(g2_dir, "samplea_umitools_mi.sam")
    ug_bam = os.path.join(g2_dir, "samplea_umitools_ug.bam")
    ug_cram = os.path.join(g2_dir, "samplea_umitools_ug.cram")
    mi_bam = os.path.join(g2_dir, "samplea_umitools_mi.bam")
    spe_hdr = subprocess.check_output(["samtools", "view", "-H", spe_bam], text=True)
    spe_body = subprocess.check_output(["samtools", "view", spe_bam], text=True)
    ug_id_map: dict[str, int] = {}
    ug_reads = 0
    with (
        open(ug_sam, "w", encoding="utf-8") as fug,
        open(mi_sam, "w", encoding="utf-8") as fmi,
    ):
        fug.write(spe_hdr)
        fmi.write(spe_hdr)
        for ln in spe_body.splitlines():
            if not ln.strip():
                continue
            sc = ln.split("\t")
            flag = int(sc[1])
            if (flag & 0x904) != 0 or (flag & 0x80) != 0:
                continue
            sc[1] = "16" if (flag & 16) else "0"
            sc[6], sc[7], sc[8] = "*", "0", "0"
            mi_val = None
            base_tags = []
            for t in sc[11:]:
                if t.startswith("MI:Z:"):
                    mi_val = t.split(":", 2)[2]
                elif t.startswith(
                    (
                        "cD:",
                        "aD:",
                        "bD:",
                        "cd:",
                        "ce:",
                        "ad:",
                        "bd:",
                        "ae:",
                        "be:",
                        "ac:",
                        "bc:",
                        "UG:",
                    )
                ):
                    continue
                else:
                    base_tags.append(t)
            if mi_val is not None:
                if mi_val not in ug_id_map:
                    ug_id_map[mi_val] = len(ug_id_map) + 1
                ug_reads += 1
                fug.write(
                    "\t".join(sc[:11] + base_tags + [f"UG:i:{ug_id_map[mi_val]}"])
                    + "\n"
                )
                fmi.write("\t".join(sc[:11] + base_tags + [f"MI:Z:{mi_val}"]) + "\n")
    for sb, bb in ((ug_sam, ug_bam), (mi_sam, mi_bam)):
        subprocess.run(
            ["samtools", "view", "-b", "-o", bb, sb],
            stderr=subprocess.DEVNULL,
            check=True,
        )
        subprocess.run(["samtools", "index", bb], stderr=subprocess.DEVNULL, check=True)
    subprocess.run(
        ["samtools", "view", "-C", "-T", p.grch38_ref, "-o", ug_cram, ug_bam],
        stderr=subprocess.DEVNULL,
        check=True,
    )
    subprocess.run(
        ["samtools", "index", ug_cram], stderr=subprocess.DEVNULL, check=True
    )

    ut_args = [
        "-N",
        "SampleA_UT",
        "--preset",
        "ctdna",
        "-a",
        "10:0.95",
        "-sp",
        "-t",
        spe_bed,
    ]
    ug_bam_m = _index_vcf_by_key(
        cache.run_text("gap2_ug_bam", p.grch38_ref, ug_bam, ut_args, kind="amplicon")
    )
    ug_cram_m = _index_vcf_by_key(
        cache.run_text("gap2_ug_cram", p.grch38_ref, ug_cram, ut_args, kind="amplicon")
    )
    mi_bam_m = _index_vcf_by_key(
        cache.run_text("gap2_mi_bam", p.grch38_ref, mi_bam, ut_args, kind="amplicon")
    )
    ug_vj_m = _index_vcf_by_key(
        cache.run_text(
            "gap2_ug_vj",
            p.grch38_ref,
            ug_bam,
            [
                "-N",
                "SampleA_UT",
                "--compat=vardictjava",
                "-f",
                "0.002",
                "-r",
                "3",
                "-q",
                "25",
                "-a",
                "10:0.95",
                "-sp",
                "-t",
                spe_bed,
            ],
            kind="amplicon",
            audit=False,
        )
    )
    ug_vd_sum = sum(
        int(dict(zip(c[8].split(":"), c[9].split(":")))["VD"])
        for c in ug_bam_m.values()
    )
    vj_vd_sum = sum(
        int(dict(zip(c[8].split(":"), c[9].split(":")))["VD"]) for c in ug_vj_m.values()
    )
    if (
        ug_reads < 1000
        or ug_bam_m != ug_cram_m
        or ug_bam_m != mi_bam_m
        or ug_vd_sum <= vj_vd_sum
    ):
        raise AssertionError(
            f"Gap 2 UMI-tools UG:i/MI:Z BAM==CRAM & -t family retention failed: reads={ug_reads}, "
            f"ug==cram={ug_bam_m == ug_cram_m}, ug==mi={ug_bam_m == mi_bam_m}, vd={ug_vd_sum} vs vj={vj_vd_sum}"
        )

    # 3) Real GRCh37 (`human_g1k_v37.fasta`) --hotspot=builtin|builtin-solid|builtin-heme + custom .vcf.gz & .bed gates
    grch37_fa = str(p.g4_dir / "ref" / "grch37" / "human_g1k_v37.fasta")
    fai37_hdr = ["@HD\tVN:1.6\tSO:coordinate"]
    with open(grch37_fa + ".fai", "r", encoding="utf-8") as fh:
        for ln in fh:
            if ln.strip():
                c, ln_s = ln.split("\t")[:2]
                fai37_hdr.append(f"@SQ\tSN:{c}\tLN:{ln_s}")

    def _project_grch37_bam(
        stem: str, src_bam: str, src_reg: str, dst_chr: str, delta: int
    ) -> str:
        sp_p = os.path.join(g2_dir, f"{stem}.sam")
        bp_p = os.path.join(g2_dir, f"{stem}.bam")
        rows = []
        for rec in subprocess.check_output(
            ["samtools", "view", src_bam, src_reg], text=True
        ).splitlines():
            if not rec.strip():
                continue
            sc = rec.split("\t")
            np1 = int(sc[3]) + delta
            if np1 < 1:
                continue
            sc[2] = dst_chr
            sc[3] = str(np1)
            if sc[6] == "=" and int(sc[7]) + delta >= 1:
                sc[7] = str(int(sc[7]) + delta)
            else:
                sc[6], sc[7], sc[8] = "*", "0", "0"
            sc = sc[:11] + [t for t in sc[11:] if not t.startswith("RG:Z:")]
            rows.append((np1, "\t".join(sc)))
        rows.sort(key=lambda x: x[0])
        with open(sp_p, "w", encoding="utf-8") as fh:
            fh.write("\n".join(fai37_hdr) + "\n")
            for _, r in rows:
                fh.write(r + "\n")
        subprocess.run(
            ["samtools", "view", "-b", "-o", bp_p, sp_p],
            stderr=subprocess.DEVNULL,
            check=True,
        )
        subprocess.run(
            ["samtools", "index", bp_p], stderr=subprocess.DEVNULL, check=True
        )
        return bp_p

    # Real BRAF V600E (SampleA_ILM1 chr7:140753336 -> b37 7:140453136), native GRCh37 EGFR L861Q (L861Q.bam 7:55259524),
    # and real ASXL1 c.1934dupG (SampleA_QGN1.umi.bam chr20:32434638 -> b37 20:31022441)
    braf37_bam = _project_grch37_bam(
        "braf_v600e_b37",
        str(p.wave4_dir / "bam" / "SampleA_ILM1.bam"),
        "chr7:140753200-140753500",
        "7",
        -300200,
    )
    l861q37_bam = _project_grch37_bam(
        "egfr_l861q_b37", f"{p.vj_bams}/L861Q.bam", "chr7:55259400-55259600", "7", 0
    )
    asxl137_bam = _project_grch37_bam(
        "asxl1_b37", spe_bam, "chr20:32434500-32434800", "20", -1412197
    )

    for hs_mode in ("builtin", "builtin-solid", "builtin-heme"):
        bm = _index_vcf_by_key(
            cache.run_text(
                f"gap2_b37_braf_{hs_mode}",
                grch37_fa,
                braf37_bam,
                [
                    "-N",
                    "BRAF37",
                    "-R",
                    "7:140453100-140453180",
                    "-f",
                    "0.01",
                    "--compat=off",
                    f"--hotspot={hs_mode}",
                ],
            )
        )
        bk = ("7", 140453136, "A", "T")
        if bk not in bm or bm[bk][6] != "PASS" or "HOTSPOT" not in bm[bk][7].split(";"):
            raise AssertionError(
                f"Gap 2 GRCh37 BRAF V600E failed under --hotspot={hs_mode}: {bm.get(bk)}"
            )

    # Lineage split on GRCh37: EGFR L861Q (solid-only) vs ASXL1 c.1934dupG (heme-only)
    l861_k = ("7", 55259524, "T", "A")
    asxl_k = ("20", 31022441, "A", "AG")
    for hs_mode, exp_l861, exp_asxl in (
        ("builtin", True, True),
        ("builtin-solid", True, False),
        ("builtin-heme", False, True),
    ):
        lm = _index_vcf_by_key(
            cache.run_text(
                f"gap2_b37_l861q_{hs_mode}",
                grch37_fa,
                l861q37_bam,
                [
                    "-N",
                    "L861Q",
                    "-R",
                    "7:55259450-55259580",
                    "-f",
                    "0.01",
                    "--compat=off",
                    f"--hotspot={hs_mode}",
                ],
            )
        )
        am = _index_vcf_by_key(
            cache.run_text(
                f"gap2_b37_asxl1_{hs_mode}",
                grch37_fa,
                asxl137_bam,
                [
                    "-N",
                    "ASXL1",
                    "-R",
                    "20:31022380-31022520",
                    "-f",
                    "0.005",
                    "-r",
                    "2",
                    "--no-pstd-filter",
                    "--compat=off",
                    f"--hotspot={hs_mode}",
                ],
            )
        )
        got_l861 = l861_k in lm and "HOTSPOT" in lm[l861_k][7].split(";")
        got_asxl = asxl_k in am and "HOTSPOT" in am[asxl_k][7].split(";")
        if got_l861 != exp_l861 or got_asxl != exp_asxl:
            raise AssertionError(
                f"Gap 2/7 GRCh37 lineage split failed under --hotspot={hs_mode}: l861q={got_l861} (exp {exp_l861}), asxl1={got_asxl} (exp {exp_asxl})"
            )

    # Custom .vcf.gz and .bed hotspot catalogs on native b37 COLO829 (`colo829_s1a_tumor.bam`)
    colo_s1a_t = str(p.g4_dir / "multimodal" / "colo829_s1a_tumor.bam")
    colo_base = _index_vcf_by_key(
        cache.run_text(
            "gap2_b37_colo_base",
            grch37_fa,
            colo_s1a_t,
            ["-N", "COLO", "-R", "1:10024800-10025000", "-f", "0.05", "--compat=off"],
        )
    )
    colo_snvs = [
        k
        for k, c in colo_base.items()
        if c[6] == "PASS"
        and len(k[2]) == 1
        and len(k[3]) == 1
        and float(
            dict(x.split("=", 1) for x in c[7].split(";") if "=" in x).get("AF", "1.0")
        )
        < 0.90
    ]
    if not colo_snvs:
        raise AssertionError(
            "Gap 2 expected >= 1 sub-0.90 AF PASS SNV in b37 colo829_s1a_tumor.bam 1:10024800-10025000"
        )
    ct_chr, ct_pos, ct_ref, ct_alt = colo_snvs[0]
    ck = (ct_chr, ct_pos, ct_ref, ct_alt)
    colo_nohs_highf = _index_vcf_by_key(
        cache.run_text(
            "gap2_b37_custom_nohs_f095",
            grch37_fa,
            colo_s1a_t,
            ["-N", "COLO", "-R", "1:10024800-10025000", "-f", "0.95", "--compat=off"],
            audit=False,
        )
    )
    if ck in colo_nohs_highf:
        raise AssertionError(
            f"Gap 2 GRCh37 custom hotspot control failed: {ck} unexpectedly called without --hotspot at -f 0.95"
        )
    custom_vcf = os.path.join(g2_dir, "custom_b37_hs.vcf")
    with open(custom_vcf, "w", encoding="utf-8") as fh:
        fh.write(
            f"##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n{ct_chr}\t{ct_pos}\t.\t{ct_ref}\t{ct_alt}\t.\t.\t.\n"
        )
    subprocess.run(["bgzip", "-f", custom_vcf], check=True)
    custom_vcf_gz = custom_vcf + ".gz"
    custom_bed = os.path.join(g2_dir, "custom_b37_hs.bed")
    with open(custom_bed, "w", encoding="utf-8") as fh:
        fh.write(f"{ct_chr}\t{ct_pos - 1}\t{ct_pos}\n")
    for fmt_lbl, hs_path in (("vcf_gz", custom_vcf_gz), ("bed", custom_bed)):
        cm = _index_vcf_by_key(
            cache.run_text(
                f"gap2_b37_custom_{fmt_lbl}",
                grch37_fa,
                colo_s1a_t,
                [
                    "-N",
                    "COLO",
                    "-R",
                    "1:10024800-10025000",
                    "-f",
                    "0.95",
                    "--compat=off",
                    f"--hotspot={hs_path}",
                ],
            )
        )
        if ck not in cm or cm[ck][6] != "PASS" or "HOTSPOT" not in cm[ck][7].split(";"):
            raise AssertionError(
                f"Gap 2 GRCh37 custom .{fmt_lbl} hotspot rescue failed at {ck}: {cm.get(ck)}"
            )

    return {
        "gap2_dragen_reads": dragen_reads,
        "gap2_umitools_reads": ug_reads,
        "gap2_grch37_lineage_and_custom_verified": True,
    }


def _run_gap5_switches51_53_and_vartovcf(
    p: Paths,
    cache: RunCache,
    umi_dir: Path,
    ont_dir: Path,
) -> dict[str, object]:
    """Gap 5 (#195/#196): Explicit real-BAM locus checks for Switches 51..=53 & vartovcf pipe interop."""
    dup_tumor = str(umi_dir / "SRR6109255.tp53_duplex.bam")
    # 1) Switch 51: SRR6109255 -K R248Q VD rescue (v1.1 -> v1.2+/off) & DP(-p -K) >= DP(-p)
    r248q_k = ("chr17", 7674109, "G", "A")
    sw51_v11 = _index_vcf_by_key(
        cache.run_text(
            "gap5_sw51_v11",
            p.grch38_ref,
            dup_tumor,
            [
                "-N",
                "PF1",
                "-R",
                "chr17:7674050-7674180",
                "-K",
                "-f",
                "0.002",
                "--compat=v1.1",
            ],
        )
    )
    sw51_off = _index_vcf_by_key(
        cache.run_text(
            "gap5_sw51_off",
            p.grch38_ref,
            dup_tumor,
            [
                "-N",
                "PF1",
                "-R",
                "chr17:7674050-7674180",
                "-K",
                "-f",
                "0.002",
                "--compat=off",
            ],
        )
    )
    vd51_v11 = int(
        dict(zip(sw51_v11[r248q_k][8].split(":"), sw51_v11[r248q_k][9].split(":")))[
            "VD"
        ]
    )
    vd51_off = int(
        dict(zip(sw51_off[r248q_k][8].split(":"), sw51_off[r248q_k][9].split(":")))[
            "VD"
        ]
    )
    if vd51_off <= vd51_v11:
        raise AssertionError(
            f"Gap 5 Switch 51 SRR6109255 -K R248Q VD failed: v11={vd51_v11} -> off={vd51_off}"
        )
    p_no_k = cache.run_text(
        "gap5_sw51_p",
        p.grch38_ref,
        dup_tumor,
        [
            "-N",
            "PF1",
            "-R",
            "chr17:7674050-7674180",
            "-p",
            "--emit-intermediate",
            "--compat=off",
        ],
        audit=False,
    )
    p_with_k = cache.run_text(
        "gap5_sw51_pK",
        p.grch38_ref,
        dup_tumor,
        [
            "-N",
            "PF1",
            "-R",
            "chr17:7674050-7674180",
            "-p",
            "-K",
            "--emit-intermediate",
            "--compat=off",
        ],
        audit=False,
    )
    dp_p = {
        int(ln.split("\t")[3]): int(ln.split("\t")[7])
        for ln in p_no_k.splitlines()
        if ln.strip()
    }
    dp_pk = {
        int(ln.split("\t")[3]): int(ln.split("\t")[7])
        for ln in p_with_k.splitlines()
        if ln.strip()
    }
    if not dp_p or any(dp_pk.get(pos, -1) < dp_v for pos, dp_v in dp_p.items()):
        raise AssertionError(
            "Gap 5 Switch 51 violated DP(-p -K) >= DP(-p) on SRR6109255"
        )

    # 2) Switch 52: HG008-T|N ONT chr20:10017840 CA>TG AD=0,43 + METH=.,0.5867 & SEQC2 chr17:82036311 M_conflict REF depth
    ont_pair = f"{ont_dir / 'HG008-T.ont.chr20_10_11p5M.bam'}|{ont_dir / 'HG008-N.ont.chr20_10_11p5M.bam'}"
    ont_args = [
        "-N",
        "T|N",
        "--preset",
        "ont",
        "--methylation",
        "--fisher",
        "-R",
        "chr20:10017800-10017880",
    ]
    ont_sw52_v11 = _index_vcf_by_key(
        cache.run_text(
            "gap5_sw52_ont_v11",
            p.giab_ref,
            ont_pair,
            ["--compat=v1.1", *ont_args],
            kind="somatic",
        )
    )
    ont_sw52_off_txt = cache.run_text(
        "gap5_sw52_ont_off",
        p.giab_ref,
        ont_pair,
        ["--compat=off", *ont_args],
        kind="somatic",
    )
    ont_sw52_off = _index_vcf_by_key(ont_sw52_off_txt)
    k52 = ("chr20", 10017840, "CA", "TG")
    f52_v11 = dict(
        zip(ont_sw52_v11[k52][8].split(":"), ont_sw52_v11[k52][9].split(":"))
    )
    f52_off = dict(
        zip(ont_sw52_off[k52][8].split(":"), ont_sw52_off[k52][9].split(":"))
    )
    if (
        f52_off["AD"] != "0,43"
        or not f52_off["METH"].startswith(".,")
        or f52_v11["AD"] == "0,43"
    ):
        raise AssertionError(
            f"Gap 5 Switch 52 HG008 ONT chr20:10017840 CA>TG failed: v11={f52_v11}, off={f52_off}"
        )
    bcf_sw52 = _verify_bcf2_methylation_roundtrip(
        p.work_tmp,
        "gap3_gap5_ont_10017840",
        ont_sw52_off_txt,
        require_missing_meth=True,
    )

    seqc2_pair = (
        f"{p.g4_dir / 'seqc2' / 'HCC1395.bam'}|{p.g4_dir / 'seqc2' / 'HCC1395BL.bam'}"
    )
    s52_off = _index_vcf_by_key(
        cache.run_text(
            "gap5_sw52_seqc2_82036311",
            p.grch38_ref,
            seqc2_pair,
            [
                "-N",
                "HCC1395|HCC1395BL",
                "-R",
                "chr17:82036200-82036700",
                "-f",
                "0.01",
                "--fisher",
                "--compat=off",
            ],
            kind="somatic",
        )
    )
    c52_rows = [
        c
        for k, c in s52_off.items()
        if k[0] == "chr17" and k[1] == 82036311 and len(k[2]) > 100
    ]
    if not c52_rows:
        raise AssertionError(
            "Gap 5 Switch 52 missing SEQC2 chr17:82036311 232-bp Complex"
        )
    t52_ad = dict(zip(c52_rows[0][8].split(":"), c52_rows[0][9].split(":")))["AD"]
    n52_ad = dict(zip(c52_rows[0][8].split(":"), c52_rows[0][10].split(":")))["AD"]
    if t52_ad != "143,0" or n52_ad != "77,3":
        raise AssertionError(
            f"Gap 5 Switch 52 SEQC2 chr17:82036311 M_conflict REF depth mismatch: T={t52_ad}, N={n52_ad}"
        )

    # 3) Switch 53: multi-tile -p monotonic Start sort/seam dedup + vartovcf / var2vcf_valid.pl pipe interop
    n13_bam = f"{p.vj_bams}/N13532.TwoDels1InsStringBoundError.bam"
    p53_tiled = cache.run_text(
        "gap5_sw53_n13532_t500",
        p.fa_b37,
        n13_bam,
        [
            "-N",
            "N13532",
            "-R",
            "11:1279500-1281000",
            "-p",
            "--fisher",
            "--emit-intermediate",
            "--compat=off",
            "--tile-size",
            "500",
        ],
        threads_override=1,
        audit=False,
    )
    p53_untiled = cache.run_text(
        "gap5_sw53_n13532_untiled",
        p.fa_b37,
        n13_bam,
        [
            "-N",
            "N13532",
            "-R",
            "11:1279500-1281000",
            "-p",
            "--fisher",
            "--emit-intermediate",
            "--compat=off",
            "--tile-size",
            "50000000",
        ],
        threads_override=1,
        audit=False,
    )
    rows_t = [ln for ln in p53_tiled.splitlines() if ln.strip()]
    rows_u = [ln for ln in p53_untiled.splitlines() if ln.strip()]
    if len(rows_t) < 1000 or rows_t != rows_u:
        raise AssertionError(
            f"Gap 5 Switch 53 N13532 -p 500bp tiled != untiled ({len(rows_t)} vs {len(rows_u)})"
        )
    starts = [int(r.split("\t")[3]) for r in rows_t]
    if starts != sorted(starts):
        raise AssertionError(
            "Gap 5 Switch 53 N13532 -p Start coordinates are not monotonically non-decreasing"
        )
    seam_keys = [
        (
            r.split("\t")[2],
            r.split("\t")[3],
            r.split("\t")[4],
            r.split("\t")[5],
            r.split("\t")[6],
        )
        for r in rows_t
    ]
    if len(seam_keys) != len(set(seam_keys)):
        raise AssertionError("Gap 5 Switch 53 N13532 -p emitted duplicate seam rows")
    if any(len(r.split("\t")) != 38 for r in rows_t):
        raise AssertionError(
            "Gap 5 Switch 53 N13532 -p --fisher .var did not emit exact 38-column schema"
        )
    # Pipe interop: Perl var2vcf_valid.pl (38-column --fisher stream) + live vartovcf when installed
    perl_pipe_res = subprocess.run(
        ["perl", p.perl_valid, "-N", "N13532", "-E", "-f", "0.01"],
        input=p53_tiled,
        capture_output=True,
        text=True,
        check=True,
    )
    if (
        sum(
            1
            for ln in perl_pipe_res.stdout.splitlines()
            if ln and not ln.startswith("#")
        )
        < 10
    ):
        raise AssertionError(
            "Gap 5 Switch 53 Perl var2vcf_valid.pl pipe emitted < 10 records"
        )
    vartovcf_bin = shutil.which("vartovcf")
    vartovcf_status = "absent"
    if vartovcf_bin is not None:
        v2v_res = subprocess.run(
            [vartovcf_bin, "--sample", "N13532", "--reference", p.fa_b37],
            input=p53_tiled,
            capture_output=True,
            text=True,
            check=False,
        )
        if v2v_res.returncode != 0:
            raise AssertionError(f"Gap 5 live vartovcf pipe failed: {v2v_res.stderr!r}")
        vartovcf_status = "live_pass"

    return {
        "gap5_sw51_r248q_vd": f"{vd51_v11}->{vd51_off}",
        "gap5_sw52_ont_ad": f52_off["AD"],
        "gap5_sw52_ont_bcf2_missing_meth": bcf_sw52["missing_meth_entries"],
        "gap5_sw52_seqc2_ad": f"{t52_ad}|{n52_ad}",
        "gap5_sw53_n13532_rows": len(rows_t),
        "gap5_vartovcf_pipe": vartovcf_status,
    }


def _run_gap6_noodles_cram_csi_matrix(
    p: Paths,
    cache: RunCache,
    umi_dir: Path,
    hifi_dir: Path,
    ont_dir: Path,
) -> dict[str, int]:
    """Gap 6 (#176 noodles 0.120): Clinical BAM == CRAM + --output *.vcf.gz --csi + bcftools view -r across UMI, 5mC+5hmC, & SEQC2."""
    n_umi = _verify_cram_csi_parity(
        p,
        cache,
        "gap6_umi_tp53",
        p.grch38_ref,
        str(umi_dir / "SRR6109255.tp53_duplex.bam"),
        [
            "-N",
            "PF1",
            "--preset",
            "ctdna",
            "--orientation-bias",
            "-R",
            "chr17:7673500-7675200",
        ],
        "chr17:7673500-7675200",
        preset_name="ctdna",
    )
    n_hifi_m = _verify_cram_csi_parity(
        p,
        cache,
        "gap6_hifi_5mc",
        p.giab_ref,
        str(hifi_dir / "HG002.hifi.chr20_10_11p5M.bam"),
        [
            "-N",
            "HG002",
            "--preset",
            "hifi",
            "--methylation",
            "-R",
            "chr20:10020800-10021200",
        ],
        "chr20:10020800-10021200",
        preset_name="hifi",
    )
    n_ont_m = _verify_cram_csi_parity(
        p,
        cache,
        "gap6_ont_5mc_5hmc",
        p.giab_ref,
        f"{ont_dir / 'HG008-T.ont.chr20_10_11p5M.bam'}|{ont_dir / 'HG008-N.ont.chr20_10_11p5M.bam'}",
        [
            "-N",
            "T|N",
            "--preset",
            "ont",
            "--methylation",
            "--fisher",
            "-R",
            "chr20:10017750-10017950",
        ],
        "chr20:10017750-10017950",
        kind="somatic",
        preset_name="ont",
    )
    n_seqc2 = _verify_cram_csi_parity(
        p,
        cache,
        "gap6_seqc2_somatic",
        p.grch38_ref,
        f"{p.g4_dir / 'seqc2' / 'HCC1395.bam'}|{p.g4_dir / 'seqc2' / 'HCC1395BL.bam'}",
        [
            "-N",
            "HCC1395|HCC1395BL",
            "--preset",
            "wes",
            "--fisher",
            "-R",
            "chr17:82036000-82055000",
        ],
        "chr17:82036000-82055000",
        kind="somatic",
        preset_name="wes",
    )
    return {
        "umi": n_umi,
        "hifi_5mc": n_hifi_m,
        "ont_5mc_5hmc": n_ont_m,
        "seqc2_somatic": n_seqc2,
    }


def _record_wt_negative_controls(
    p: Paths,
    cache: RunCache,
    ratchet_cells: dict[str, dict[str, object]],
    metrics_lock: threading.Lock,
    umi_dir: Path,
    dup_bed: str,
    spe_bed: str,
) -> dict[str, int]:
    """Pillar B: Measure all 5 real 0% WT clinical negative-control blanks (fp_hotspot_wt == 0, TN bases & loci)."""
    kn_bed_gz = str(p.wave4_dir / "raw" / "KnownNegatives_hg38.bed.gz")
    kn_ivs = confusion_ratchet.parse_bed_intervals(kn_bed_gz)

    def _in_bed_ivs(
        ivs_map: dict[str, list[tuple[int, int]]], chrom: str, pos1: int
    ) -> bool:
        ivs = ivs_map.get(chrom, [])
        idx = bisect.bisect_left(ivs, (pos1, -1))
        return any(
            ivs[j][0] < pos1 <= ivs[j][1]
            for j in range(max(0, idx - 2), min(len(ivs), idx + 3))
        )

    wt_summary: dict[str, int] = {}

    # 1) SampleB_QGN1.umi.bam (QIAseq SPE 0% WT blank)
    sb_qgn_txt = cache.run_text(
        "ratchet_wt_sampleb_qgn1",
        p.grch38_ref,
        str(umi_dir / "SampleB_QGN1.umi.bam"),
        [
            "-N",
            "SampleB_QGN1",
            "--preset",
            "ctdna",
            "-a",
            "10:0.95",
            "-sp",
            "-t",
            "--hotspot=builtin-solid",
            spe_bed,
        ],
        kind="amplicon",
    )
    sb_qgn_m = _index_vcf_by_key(sb_qgn_txt)
    sb_qgn_fps = [
        k
        for k, c in sb_qgn_m.items()
        if c[6] == "PASS"
        and float(dict(x.split("=", 1) for x in c[7].split(";") if "=" in x)["AF"])
        < 0.10
        and _in_bed_ivs(kn_ivs, k[0], k[1])
    ]
    sb_qgn_hs_fp = sum(1 for k in sb_qgn_fps if "HOTSPOT" in sb_qgn_m[k][7].split(";"))
    qgn_kn_bed = os.path.join(p.work_tmp, "ratchet_qgn_kn.bed")
    kn_plain = os.path.join(p.work_tmp, "ratchet_kn_plain.bed")
    with (
        gzip.open(kn_bed_gz, "rt", encoding="utf-8") as src,
        open(kn_plain, "w", encoding="utf-8") as dst,
    ):
        for ln in src:
            if ln.strip() and not ln.startswith("#"):
                dst.write(ln)
    intersect_beds(spe_bed, kn_plain, qgn_kn_bed)
    with open(qgn_kn_bed, encoding="utf-8") as fh:
        qgn_loci = sum(1 for ln in fh if ln.strip())
    qgn_q = confusion_ratchet.compute_wt_blank_quadrants(
        qgn_kn_bed, sb_qgn_fps, sb_qgn_hs_fp, max(1, qgn_loci)
    )
    if sb_qgn_hs_fp != 0:
        raise AssertionError(
            f"WT blank SampleB_QGN1 leaked {sb_qgn_hs_fp} hotspot FPs: {sb_qgn_fps}"
        )
    with metrics_lock:
        ratchet_cells["rwd_wt_sampleb_qgn1_ctdna_off"] = {
            "cohort": "SampleB_QGN1_wt_blank",
            "mode": "preset:ctdna+hotspot-solid",
            "compat_tier": "off",
            "lock_policy": "monotonic",
            "cell_kind": "wt_negative_control",
            "input_sha256": _pin_input_shas(
                p, [umi_dir / "SampleB_QGN1.umi.bam", spe_bed, kn_bed_gz]
            ),
            **qgn_q,
        }
    wt_summary["SampleB_QGN1_hs_fp"] = sb_qgn_hs_fp

    # 2) SampleB_ILM1.bam (Illumina Amplicon PE 0% WT blank)
    ilm_bed = str(p.wave4_dir / "beds" / "ilm_twoprimer_grch38.amp8.bed")
    sb_ilm_txt = cache.run_text(
        "ratchet_wt_sampleb_ilm1",
        p.grch38_ref,
        str(p.wave4_dir / "bam" / "SampleB_ILM1.bam"),
        [
            "-N",
            "SampleB_ILM1",
            "--preset",
            "amplicon",
            "--hotspot=builtin-solid",
            ilm_bed,
        ],
        kind="amplicon",
    )
    sb_ilm_m = _index_vcf_by_key(sb_ilm_txt)
    sb_ilm_fps = [
        k
        for k, c in sb_ilm_m.items()
        if c[6] == "PASS"
        and float(dict(x.split("=", 1) for x in c[7].split(";") if "=" in x)["AF"])
        < 0.10
        and _in_bed_ivs(kn_ivs, k[0], k[1])
    ]
    sb_ilm_hs_fp = sum(1 for k in sb_ilm_fps if "HOTSPOT" in sb_ilm_m[k][7].split(";"))
    ilm_kn_bed = os.path.join(p.work_tmp, "ratchet_ilm_kn.bed")
    intersect_beds(ilm_bed, kn_plain, ilm_kn_bed)
    with open(ilm_kn_bed, encoding="utf-8") as fh:
        ilm_loci = sum(1 for ln in fh if ln.strip())
    ilm_q = confusion_ratchet.compute_wt_blank_quadrants(
        ilm_kn_bed, sb_ilm_fps, sb_ilm_hs_fp, max(1, ilm_loci)
    )
    if sb_ilm_hs_fp != 0:
        raise AssertionError(
            f"WT blank SampleB_ILM1 leaked {sb_ilm_hs_fp} hotspot FPs: {sb_ilm_fps}"
        )
    with metrics_lock:
        ratchet_cells["rwd_wt_sampleb_ilm1_amplicon_off"] = {
            "cohort": "SampleB_ILM1_wt_blank",
            "mode": "preset:amplicon+hotspot-solid",
            "compat_tier": "off",
            "lock_policy": "monotonic",
            "cell_kind": "wt_negative_control",
            "input_sha256": _pin_input_shas(
                p, [p.wave4_dir / "bam" / "SampleB_ILM1.bam", ilm_bed, kn_bed_gz]
            ),
            **ilm_q,
        }
    wt_summary["SampleB_ILM1_hs_fp"] = sb_ilm_hs_fp

    # 3) SRR6109262 (B7 duplex TP53 WT normal blank — note B7 harbors a true 8-duplex-molecule biological TP53 Y205C CHIP clone
    #    present in the un-hotspotted baseline; WT hotspot specificity requires 0 added PASS calls and 0 VD<=2 low-molecule PASS calls)
    b7_bam = str(umi_dir / "SRR6109262.tp53_duplex.bam")
    b7_base_txt = cache.run_text(
        "pr3_b7_wt_no_hs",
        p.grch38_ref,
        b7_bam,
        ["-N", "B7", "--preset", "ctdna", "--orientation-bias", dup_bed],
    )
    b7_pass_base = {
        k for k, c in _index_vcf_by_key(b7_base_txt).items() if c[6] == "PASS"
    }
    b7_txt = cache.run_text(
        "pr3_b7_wt_hs_builtin",
        p.grch38_ref,
        b7_bam,
        [
            "-N",
            "B7",
            "--preset",
            "ctdna",
            "--orientation-bias",
            "--hotspot=builtin",
            dup_bed,
        ],
    )
    b7_m = _index_vcf_by_key(b7_txt)
    b7_fps = [
        k
        for k, c in b7_m.items()
        if c[6] == "PASS"
        and (
            k not in b7_pass_base
            or int(dict(zip(c[8].split(":"), c[9].split(":")))["VD"]) <= 2
        )
    ]
    b7_hs_fp = sum(1 for k in b7_fps if "HOTSPOT" in b7_m[k][7].split(";"))
    dup_bed_ivs = confusion_ratchet.parse_bed_intervals(dup_bed)
    dup_total_loci = sum(len(ivs) for ivs in dup_bed_ivs.values())
    b7_q = confusion_ratchet.compute_wt_blank_quadrants(
        dup_bed, b7_fps, b7_hs_fp, max(1, dup_total_loci)
    )
    if b7_hs_fp != 0:
        raise AssertionError(
            f"WT blank SRR6109262 B7 leaked {b7_hs_fp} hotspot FPs: {b7_fps}"
        )
    with metrics_lock:
        ratchet_cells["rwd_wt_srr6109262_b7_ctdna_off"] = {
            "cohort": "SRR6109262_B7_wt_blank",
            "mode": "preset:ctdna+hotspot-builtin",
            "compat_tier": "off",
            "lock_policy": "monotonic",
            "cell_kind": "wt_negative_control",
            "input_sha256": _pin_input_shas(p, [b7_bam, dup_bed]),
            **b7_q,
        }
    wt_summary["SRR6109262_hs_fp"] = b7_hs_fp

    # 4) HCC1395BL.bam (SEQC2 matched normal WT blank at SEQC2 somatic truth loci)
    seqc2_slices = str(p.g4_dir / "seqc2" / "slices.bed")
    seqc2_truth_src = str(p.g4_dir / "seqc2" / "truth" / "truth.vcf.gz")
    hcc_bl_bam = str(p.g4_dir / "seqc2" / "HCC1395BL.bam")
    seqc2_som_loci: set[tuple[str, int, str, str]] = set()
    raw_st = subprocess.check_output(
        ["bcftools", "view", "-H", "-R", seqc2_slices, seqc2_truth_src], text=True
    )
    for ln in raw_st.splitlines():
        if ln.strip():
            sp = ln.split("\t")
            seqc2_som_loci.add((sp[0], int(sp[1]), sp[3], sp[4]))
    bl_txt = cache.run_text(
        "ratchet_wt_hcc1395bl",
        p.grch38_ref,
        hcc_bl_bam,
        ["-N", "HCC1395BL", "--preset", "wes", "--hotspot=builtin-solid", seqc2_slices],
    )
    bl_m = _index_vcf_by_key(bl_txt)
    bl_fps = [k for k, c in bl_m.items() if c[6] == "PASS" and k in seqc2_som_loci]
    bl_hs_fp = sum(
        1
        for k, c in bl_m.items()
        if c[6] == "PASS"
        and "HOTSPOT" in c[7].split(";")
        and float(dict(x.split("=", 1) for x in c[7].split(";") if "=" in x)["AF"])
        < 0.20
    )
    bl_q = confusion_ratchet.compute_wt_blank_quadrants(
        seqc2_slices, bl_fps, bl_hs_fp, max(1, len(seqc2_som_loci))
    )
    if bl_hs_fp != 0:
        raise AssertionError(f"WT blank HCC1395BL leaked {bl_hs_fp} low-AF hotspot FPs")
    with metrics_lock:
        ratchet_cells["rwd_wt_hcc1395bl_wes_off"] = {
            "cohort": "HCC1395BL_normal_blank",
            "mode": "preset:wes+hotspot-solid",
            "compat_tier": "off",
            "lock_policy": "monotonic",
            "cell_kind": "wt_negative_control",
            "input_sha256": _pin_input_shas(
                p, [hcc_bl_bam, seqc2_slices, seqc2_truth_src]
            ),
            **bl_q,
        }
    wt_summary["HCC1395BL_hs_fp"] = bl_hs_fp

    # 5) HG008-N.slice.bam (GIAB HG008 matched normal WT blank at HG008 v0.4 somatic truth loci)
    hg008_slices = str(p.g4_dir / "hg008" / "slices.bed")
    hg008_v04_src = str(
        p.g4_dir
        / "hg008"
        / "truth"
        / "HG008-T_somatic_smvar_benchmark_v0.4_GRCh38_tumorvariants.vcf.gz"
    )
    hg008_n_bam = str(p.g4_dir / "hg008" / "HG008-N.slice.bam")
    h8_som_loci: set[tuple[str, int, str, str]] = set()
    raw_h8t = subprocess.check_output(
        ["bcftools", "view", "-H", "-R", hg008_slices, hg008_v04_src], text=True
    )
    for ln in raw_h8t.splitlines():
        if ln.strip():
            sp = ln.split("\t")
            h8_som_loci.add((sp[0], int(sp[1]), sp[3], sp[4]))
    h8n_txt = cache.run_text(
        "ratchet_wt_hg008_n",
        p.giab_ref,
        hg008_n_bam,
        ["-N", "HG008-N", "--preset", "wgs", "--hotspot=builtin-solid", hg008_slices],
    )
    h8n_m = _index_vcf_by_key(h8n_txt)
    h8n_fps = [k for k, c in h8n_m.items() if c[6] == "PASS" and k in h8_som_loci]
    h8n_hs_fp = sum(
        1
        for k, c in h8n_m.items()
        if c[6] == "PASS"
        and "HOTSPOT" in c[7].split(";")
        and float(dict(x.split("=", 1) for x in c[7].split(";") if "=" in x)["AF"])
        < 0.20
    )
    h8n_q = confusion_ratchet.compute_wt_blank_quadrants(
        hg008_slices, h8n_fps, h8n_hs_fp, max(1, len(h8_som_loci))
    )
    if h8n_hs_fp != 0:
        raise AssertionError(f"WT blank HG008-N leaked {h8n_hs_fp} low-AF hotspot FPs")
    with metrics_lock:
        ratchet_cells["rwd_wt_hg008_n_wgs_off"] = {
            "cohort": "HG008-N_normal_blank",
            "mode": "preset:wgs+hotspot-solid",
            "compat_tier": "off",
            "lock_policy": "monotonic",
            "cell_kind": "wt_negative_control",
            "input_sha256": _pin_input_shas(
                p, [hg008_n_bam, hg008_slices, hg008_v04_src]
            ),
            **h8n_q,
        }
    wt_summary["HG008-N_hs_fp"] = h8n_hs_fp
    return wt_summary


# =============================================================================
# Suite 4: Wave-6 & Expanded Real-Data Truth & Invariant Verification
# =============================================================================
def run_suite_wave6(
    p: Paths,
    cache: RunCache,
    rtg_eval: RtgEvaluator,
    metrics: dict[str, object],
    metrics_lock: threading.Lock,
    *,
    include_exome: bool = False,
    ratchet_cells: dict[str, dict[str, object]] | None = None,
) -> None:
    print(
        "[Wave-6 & Multi-Modality] Running 42-switch invariants & multi-cohort truth evaluations (0 rtg format)..."
    )
    g4 = str(p.g4_dir)
    w4 = str(p.wave4_dir)

    # Gates 1, 2, 4: HG002 1.5 Mbp + SEQC2 slices + HG008 slices + CMRG + Wave-4 QIAseq/Illumina
    hg2_15m_bed = os.path.join(p.work_tmp, "hg002_chr20_1_5mb.bed")
    with open(hg2_15m_bed, "w", encoding="utf-8") as fh:
        fh.write("chr20\t10000000\t11500000\thg002_c20\n")

    w6_cohorts = [
        (
            "GIAB_HG002_1_5M",
            "simple",
            p.giab_ref,
            os.path.join(g4, "hg002", "HG002.chr20.bam"),
            [
                "-N",
                "HG002",
                "-c",
                "1",
                "-S",
                "2",
                "-E",
                "3",
                "-g",
                "4",
                "-z",
                "-f",
                "0.01",
                hg2_15m_bed,
            ],
        ),
        (
            "SEQC2_HCC1395_TN",
            "somatic",
            p.grch38_ref,
            f"{g4}/seqc2/HCC1395.bam|{g4}/seqc2/HCC1395BL.bam",
            [
                "-N",
                "TUMOR|NORMAL",
                "-c",
                "1",
                "-S",
                "2",
                "-E",
                "3",
                "-g",
                "4",
                "-z",
                "-f",
                "0.01",
                "--fisher",
                os.path.join(g4, "seqc2", "slices.bed"),
            ],
        ),
        (
            "GIAB_HG008_TN",
            "somatic",
            p.giab_ref,
            f"{g4}/hg008/HG008-T.slice.bam|{g4}/hg008/HG008-N.slice.bam",
            [
                "-N",
                "HG008T|HG008N",
                "-c",
                "1",
                "-S",
                "2",
                "-E",
                "3",
                "-z",
                "-f",
                "0.01",
                "--fisher",
                os.path.join(g4, "hg008", "slices.bed"),
            ],
        ),
        (
            "Wave4_HG002_CMRG",
            "simple",
            p.giab_ref,
            os.path.join(w4, "hg002_cmrg_mosaic", "HG002.cmrg_mosaic.slice.bam"),
            [
                "-N",
                "HG002",
                "-c",
                "1",
                "-S",
                "2",
                "-E",
                "3",
                "-g",
                "4",
                "-z",
                "-f",
                "0.01",
                "--fisher",
                os.path.join(w4, "hg002_cmrg_mosaic", "hg002_cmrg_mosaic.bed"),
            ],
        ),
        (
            "Wave4_QIAseq_ctDNA_TN",
            "somatic",
            p.grch38_ref,
            f"{w4}/bam/SampleAC5_QGN1.bam|{w4}/bam/SampleB_QGN1.bam",
            [
                "-N",
                "SampleAC5_QGN1|SampleB_QGN1",
                "-a",
                "10:0.95",
                "-sp",
                "-z",
                "-f",
                "0.0025",
                "--fisher",
                os.path.join(w4, "beds", "qiaseq_spe_grch38.amp8.bed"),
            ],
        ),
        (
            "Wave4_Illumina_Amp_TN",
            "somatic",
            p.grch38_ref,
            f"{w4}/bam/SampleA_ILM1.bam|{w4}/bam/SampleB_ILM1.bam",
            [
                "-N",
                "SampleA_ILM1|SampleB_ILM1",
                "-a",
                "10:0.95",
                "-z",
                "-f",
                "0.01",
                "--fisher",
                os.path.join(w4, "beds", "ilm_twoprimer_grch38.amp8.bed"),
            ],
        ),
    ]

    vj_subst_shift3 = 0
    off_indel_shift3 = 0
    multi_end_dups = 0
    v13_dup_count = 0
    off_dup_count = 0
    off_multi_end_dups = 0
    for cname, ckind, rfa, bspec, cextra in w6_cohorts:
        cgz = cache.run_vcf_gz(
            f"w6_{cname}",
            rfa,
            bspec,
            ["--compat=off", "--vcf-all-alleles", *cextra],
            kind=ckind,
        )
        is_paired_amp = ("|" in bspec) and ("-a" in cextra)
        if not is_paired_amp:
            vj_txt = cache.run_text(
                f"w6_vj_{cname}",
                rfa,
                bspec,
                ["--compat=vardictjava", "--vcf-all-alleles", *cextra],
                kind=ckind,
                audit=False,
            )
            for ln in vj_txt.splitlines():
                if not ln.startswith("#") and ln.strip():
                    sp = ln.split("\t")
                    if (
                        not sp[4].startswith("<")
                        and sp[4] != "."
                        and "," not in sp[4]
                        and len(sp[3]) == len(sp[4])
                    ):
                        kv = dict(x.split("=", 1) for x in sp[7].split(";") if "=" in x)
                        if int(kv.get("SHIFT3", "0")) > 0:
                            vj_subst_shift3 += 1
        dup_ends_off: dict[tuple[str, int, str], set[int]] = {}
        with gzip.open(cgz, "rt", encoding="utf-8") as fh:
            for ln in fh:
                if not ln.startswith("#") and ln.strip():
                    sp = ln.rstrip("\n").split("\t")
                    kv = dict(x.split("=", 1) for x in sp[7].split(";") if "=" in x)
                    if cname == "GIAB_HG002_1_5M" and sp[4] == "<DUP>":
                        off_dup_count += 1
                        dup_ends_off.setdefault((sp[0], int(sp[1]), sp[3]), set()).add(
                            int(kv["END"])
                        )
                    for sa in sp[4].split(","):
                        if (
                            not sa.startswith("<")
                            and sa != "."
                            and len(sp[3]) != len(sa)
                            and int(kv.get("SHIFT3", "0")) > 0
                        ):
                            off_indel_shift3 += 1
        if cname == "GIAB_HG002_1_5M":
            off_multi_end_dups = sum(
                1 for ends in dup_ends_off.values() if len(ends) > 1
            )
            # Run distinct-END <DUP> dedup regression against frozen --compat=v1.3
            # (Switch #35 on, Switch #59 off) and verify --compat=off (Switch #59 on)
            # suppresses those proper-pair <DUP> FPs.
            v13_gz = cache.run_vcf_gz(
                f"w6_v13_{cname}",
                rfa,
                bspec,
                ["--compat=v1.3", "--vcf-all-alleles", *cextra],
                kind=ckind,
            )
            dup_ends_v13: dict[tuple[str, int, str], set[int]] = {}
            with gzip.open(v13_gz, "rt", encoding="utf-8") as fh:
                for ln in fh:
                    if not ln.startswith("#") and ln.strip():
                        sp = ln.rstrip("\n").split("\t")
                        if sp[4] == "<DUP>":
                            v13_dup_count += 1
                            kv = dict(
                                x.split("=", 1) for x in sp[7].split(";") if "=" in x
                            )
                            dup_ends_v13.setdefault(
                                (sp[0], int(sp[1]), sp[3]), set()
                            ).add(int(kv["END"]))
            multi_end_dups = sum(1 for ends in dup_ends_v13.values() if len(ends) > 1)
    if (
        vj_subst_shift3 <= 0
        or off_indel_shift3 <= 0
        or multi_end_dups < 20
        or off_dup_count >= v13_dup_count
        or off_multi_end_dups >= multi_end_dups
    ):
        raise AssertionError(
            f"Wave-6 Gate 1/2 failed: vj_subst_shift3={vj_subst_shift3}, off_indel_shift3={off_indel_shift3}, "
            f"multi_end_dups(v1.3)={multi_end_dups}, off_multi_end_dups={off_multi_end_dups}, "
            f"v13_dup_count={v13_dup_count}, off_dup_count={off_dup_count}"
        )

    # Gate 3: Switch 34 (-u --compat=off mate-overlap bidirectional ALD balance)
    u_cases = [
        (
            "SEQC2_pe_u",
            p.grch38_ref,
            os.path.join(g4, "seqc2", "HCC1395.bam"),
            ["-R", "chr17:74747665-74952140", "-u", "-f", "0.01"],
        ),
        (
            "HG002_pe_u",
            p.giab_ref,
            os.path.join(g4, "hg002", "HG002.chr20.bam"),
            ["-R", "chr20:10000000-10080000", "-u", "-f", "0.01"],
        ),
        (
            "Illumina_pe_u",
            p.grch38_ref,
            os.path.join(w4, "bam", "SampleA_ILM1.bam"),
            [
                "-a",
                "10:0.95",
                "-z",
                "-u",
                "-f",
                "0.01",
                os.path.join(w4, "beds", "ilm_twoprimer_grch38.amp8.bed"),
            ],
        ),
    ]
    vj_one_strand, off_one_strand, rebalanced = 0, 0, 0
    for ulabel, rfa, ubam, uargs in u_cases:
        uvj = cache.run_text(
            f"w6_{ulabel}_vj", rfa, ubam, ["--compat=vardictjava", *uargs], audit=False
        )
        uoff = cache.run_text(
            f"w6_{ulabel}_off",
            rfa,
            ubam,
            ["--compat=off", *uargs],
            kind=("amplicon" if "-a" in uargs else "simple"),
        )
        vj_m = {}
        for ln in uvj.splitlines():
            if not ln.startswith("#") and ln.strip():
                sp = ln.split("\t")
                vals = dict(zip(sp[8].split(":"), sp[9].split(":")))
                ald = tuple(int(x) for x in vals["ALD"].split(","))
                if int(vals["VD"]) >= 4 and (ald[0] == 0 or ald[1] == 0):
                    vj_one_strand += 1
                vj_m[(sp[0], int(sp[1]), sp[3], sp[4])] = ald
        for ln in uoff.splitlines():
            if not ln.startswith("#") and ln.strip():
                sp = ln.split("\t")
                if "PreVcfDrop" in sp[6].split(";"):
                    continue
                vals = dict(zip(sp[8].split(":"), sp[9].split(":")))
                ald = tuple(int(x) for x in vals["ALD"].split(","))
                if int(vals["VD"]) >= 4 and (ald[0] == 0 or ald[1] == 0):
                    off_one_strand += 1
                k = (sp[0], int(sp[1]), sp[3], sp[4])
                if k in vj_m and vj_m[k] != ald and ald[0] > 0 and ald[1] > 0:
                    rebalanced += 1
    if off_one_strand > vj_one_strand or rebalanced <= 0:
        raise AssertionError(
            f"Switch 34 -u rebalancing failed: vj={vj_one_strand}, off={off_one_strand}, rebalanced={rebalanced}"
        )

    # Expanded 12-Modality Real-Data Coverage & Truth Concordance (0 rtg format calls!)
    # Modality 1b: HG002.GRCh38.2x250.bam multi-chrom slices (chr1, chr6 MHC/HLA, chr13/chr21 acrocentric --csi, chr17 BRCA1 + NIST v4.2.1 diploid GT)
    hg2_250_bam = os.path.join(g4, "hg002", "HG002.GRCh38.2x250.bam")
    hg2_multichr_bed = os.path.join(p.work_tmp, "hg002_2x250_multichr.bed")
    hg2_euchr_bed = os.path.join(p.work_tmp, "hg002_2x250_euchr.bed")
    hg2_mhc_bed = os.path.join(p.work_tmp, "hg002_2x250_mhc.bed")
    with (
        open(hg2_multichr_bed, "w", encoding="utf-8") as fh,
        open(hg2_euchr_bed, "w", encoding="utf-8") as fe,
        open(hg2_mhc_bed, "w", encoding="utf-8") as fm,
    ):
        for row in (
            "chr1\t10000000\t10500000\tchr1_eu\n",
            "chr13\t19000000\t19500000\tchr13_acro\n",
            "chr17\t43044295\t43500000\tchr17_brca1\n",
            "chr21\t41800000\t42300000\tchr21_acro\n",
        ):
            fh.write(row)
            fe.write(row)
        mhc_row = "chr6\t29900000\t29950000\tchr6_mhc\n"
        fh.write(mhc_row)
        fm.write(mhc_row)
    hg2_250_gz = cache.run_vcf_gz(
        "mod1_hg002_2x250_multichr",
        p.giab_ref,
        hg2_250_bam,
        [
            "-N",
            "HG002",
            "-c",
            "1",
            "-S",
            "2",
            "-E",
            "3",
            "-g",
            "4",
            "-z",
            "-f",
            "0.05",
            "--pass-only",
            "--compat=off",
            "--vcf-all-alleles",
            hg2_multichr_bed,
        ],
        index_flag="--csi",
        query_region="chr13:19000001-19500000",
    )
    hg2_truth_bed_all = os.path.join(
        g4, "hg002", "truth", "HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed"
    )
    hg2_250_eval_bed = os.path.join(p.work_tmp, "hg002_2x250_eval.bed")
    hg2_250_mhc_eval_bed = os.path.join(p.work_tmp, "hg002_2x250_mhc_eval.bed")
    intersect_beds(hg2_euchr_bed, hg2_truth_bed_all, hg2_250_eval_bed)
    intersect_beds(hg2_mhc_bed, hg2_truth_bed_all, hg2_250_mhc_eval_bed)
    hg2_250_all_eval = os.path.join(p.work_tmp, "hg002_2x250_all_eval.bed")
    intersect_beds(hg2_multichr_bed, hg2_truth_bed_all, hg2_250_all_eval)
    hg2_250_truth = rtg_eval.prepare_germline_truth_gz(
        "hg002_2x250",
        p.giab_ref,
        os.path.join(g4, "hg002", "truth", "HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz"),
        hg2_250_all_eval,
    )
    hg2_250_gt, _, _, odir_250_eu = rtg_eval.run_vcfeval(
        "hg002_2x250_euchr_gt",
        hg2_250_truth,
        hg2_250_gz,
        hg2_250_eval_bed,
        p.sdf_giab,
        squash_ploidy=False,
    )
    hg2_250_mhc_gt, _, _, _ = rtg_eval.run_vcfeval(
        "hg002_2x250_mhc_gt",
        hg2_250_truth,
        hg2_250_gz,
        hg2_250_mhc_eval_bed,
        p.sdf_giab,
        squash_ploidy=False,
    )
    if ratchet_cells is not None:
        _record_rtg_ratchet_cell(
            p,
            ratchet_cells,
            metrics_lock,
            cell_id="rwd_hg002_2x250_euchr_off",
            cohort="GIAB_HG002_2x250_euchr",
            mode="simple",
            compat_tier="off",
            rtg_out_dir=odir_250_eu,
            truth_vcf_gz=hg2_250_truth,
            eval_bed=hg2_250_eval_bed,
            input_files=[
                hg2_250_bam,
                hg2_truth_bed_all,
                os.path.join(
                    g4, "hg002", "truth", "HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz"
                ),
            ],
        )
    if hg2_250_gt[3] < 0.92:
        raise AssertionError(
            f"HG002 2x250 multi-chrom euchromatic/acrocentric diploid GT F1 too low: {hg2_250_gt}"
        )
    mhc_prec = hg2_250_mhc_gt[0] / max(1, hg2_250_mhc_gt[0] + hg2_250_mhc_gt[1])
    if hg2_250_mhc_gt[0] < 500 or hg2_250_mhc_gt[3] < 0.65 or mhc_prec < 0.88:
        raise AssertionError(
            f"HG002 2x250 chr6 HLA-A MHC diploid GT metrics regressed: {hg2_250_mhc_gt} (prec={mhc_prec:.4f})"
        )

    # Modality 1c: HG002 CMRG v1.00 (diploid GT, never --squash-ploidy) & MosaicSNVv1.1 (--squash-ploidy)
    cmrg_bam = os.path.join(w4, "hg002_cmrg_mosaic", "HG002.cmrg_mosaic.slice.bam")
    cmrg_bed = os.path.join(w4, "hg002_cmrg_mosaic", "hg002_cmrg_mosaic.bed")
    cmrg_sub_bed = os.path.join(p.work_tmp, "hg002_cmrg_sub.bed")
    mosaic_sub_bed = os.path.join(p.work_tmp, "hg002_mosaic_sub.bed")
    with (
        open(cmrg_bed, "r", encoding="utf-8") as fh,
        open(cmrg_sub_bed, "w", encoding="utf-8") as fc,
        open(mosaic_sub_bed, "w", encoding="utf-8") as fm,
    ):
        for ln in fh:
            if "CMRG_" in ln:
                fc.write(ln)
            elif "MOSAIC_" in ln:
                fm.write(ln)
    cmrg_eval_bed = os.path.join(p.work_tmp, "hg002_cmrg_eval.bed")
    mosaic_eval_bed = os.path.join(p.work_tmp, "hg002_mosaic_eval.bed")
    intersect_beds(
        cmrg_sub_bed,
        os.path.join(w4, "hg002_cmrg_mosaic", "HG002_GRCh38_CMRG_smallvar_v1.00.bed"),
        cmrg_eval_bed,
    )
    intersect_beds(
        mosaic_sub_bed,
        os.path.join(w4, "hg002_cmrg_mosaic", "HG002_GRCh38_MosaicSNVv1.1.bed"),
        mosaic_eval_bed,
    )

    cmrg_germ_gz = cache.run_vcf_gz(
        "mod1_hg002_cmrg_germ_calls",
        p.giab_ref,
        cmrg_bam,
        [
            "-N",
            "HG002",
            "-c",
            "1",
            "-S",
            "2",
            "-E",
            "3",
            "-g",
            "4",
            "-z",
            "-f",
            "0.15",
            "--pass-only",
            "--compat=off",
            "--vcf-all-alleles",
            cmrg_sub_bed,
        ],
    )
    cmrg_truth_gz = rtg_eval.prepare_germline_truth_gz(
        "hg002_cmrg",
        p.giab_ref,
        os.path.join(
            w4, "hg002_cmrg_mosaic", "HG002_GRCh38_CMRG_smallvar_v1.00.vcf.gz"
        ),
        cmrg_eval_bed,
    )
    cmrg_gt, _, _, odir_cmrg = rtg_eval.run_vcfeval(
        "hg002_cmrg_gt",
        cmrg_truth_gz,
        cmrg_germ_gz,
        cmrg_eval_bed,
        p.sdf_giab,
        squash_ploidy=False,
    )
    if cmrg_gt[0] < 2 or cmrg_gt[1] != 0:
        raise AssertionError(
            f"HG002 CMRG diploid GT expected >= 2 TPs and 0 FPs, got {cmrg_gt}"
        )
    if ratchet_cells is not None:
        _record_rtg_ratchet_cell(
            p,
            ratchet_cells,
            metrics_lock,
            cell_id="rwd_hg002_cmrg_off",
            cohort="GIAB_HG002_CMRG",
            mode="simple",
            compat_tier="off",
            rtg_out_dir=odir_cmrg,
            truth_vcf_gz=cmrg_truth_gz,
            eval_bed=cmrg_eval_bed,
            input_files=[
                cmrg_bam,
                os.path.join(
                    w4, "hg002_cmrg_mosaic", "HG002_GRCh38_CMRG_smallvar_v1.00.vcf.gz"
                ),
                os.path.join(
                    w4, "hg002_cmrg_mosaic", "HG002_GRCh38_CMRG_smallvar_v1.00.bed"
                ),
            ],
        )

    mosaic_calls_gz = cache.run_vcf_gz(
        "mod1_hg002_mosaic_calls",
        p.giab_ref,
        cmrg_bam,
        [
            "-N",
            "HG002",
            "-c",
            "1",
            "-S",
            "2",
            "-E",
            "3",
            "-g",
            "4",
            "-z",
            "-f",
            "0.01",
            "--pass-only",
            "--compat=off",
            "--vcf-all-alleles",
            mosaic_sub_bed,
        ],
    )
    mosaic_truth_gz = rtg_eval.prepare_somatic_truth_gz(
        "hg002_mosaic",
        p.giab_ref,
        os.path.join(w4, "hg002_cmrg_mosaic", "HG002_GRCh38_MosaicSNVv1.1.vcf.gz"),
        mosaic_eval_bed,
    )
    mosaic_sq, _, _, odir_mosaic = rtg_eval.run_vcfeval(
        "hg002_mosaic_sq",
        mosaic_truth_gz,
        mosaic_calls_gz,
        mosaic_eval_bed,
        p.sdf_giab,
        squash_ploidy=True,
        sample_arg="TUMOR,HG002",
    )
    if mosaic_sq[0] < 8:
        raise AssertionError(
            f"HG002 MosaicSNVv1.1 --squash-ploidy expected 8/8 TPs, got {mosaic_sq}"
        )
    if ratchet_cells is not None:
        _record_rtg_ratchet_cell(
            p,
            ratchet_cells,
            metrics_lock,
            cell_id="rwd_hg002_mosaic_off",
            cohort="GIAB_HG002_MosaicSNV",
            mode="simple",
            compat_tier="off",
            rtg_out_dir=odir_mosaic,
            truth_vcf_gz=mosaic_truth_gz,
            eval_bed=mosaic_eval_bed,
            input_files=[
                cmrg_bam,
                os.path.join(
                    w4, "hg002_cmrg_mosaic", "HG002_GRCh38_MosaicSNVv1.1.vcf.gz"
                ),
                os.path.join(w4, "hg002_cmrg_mosaic", "HG002_GRCh38_MosaicSNVv1.1.bed"),
            ],
        )

    # Modality 1a: HG002 chr20 1.5 Mbp (diploid GT + SNP/INDEL ROC + -u, NEVER --squash-ploidy!)
    hg2_15m_eval = os.path.join(p.work_tmp, "hg002_15m_eval.bed")
    intersect_beds(hg2_15m_bed, os.path.join(g4, "hg002", "eval.bed"), hg2_15m_eval)
    hg2_15m_truth = rtg_eval.prepare_germline_truth_gz(
        "hg002_15m",
        p.giab_ref,
        os.path.join(g4, "hg002", "truth", "truth.vcf.gz"),
        hg2_15m_bed,
    )
    hg2_off_gz = cache.run_vcf_gz(
        "w6_hg002_15m_off_pass",
        p.giab_ref,
        os.path.join(g4, "hg002", "HG002.chr20.bam"),
        [
            "-N",
            "HG002",
            "-c",
            "1",
            "-S",
            "2",
            "-E",
            "3",
            "-z",
            "-f",
            "0.05",
            "--pass-only",
            "--compat=off",
            "--vcf-all-alleles",
            hg2_15m_bed,
        ],
    )
    hg2_u_off_gz = cache.run_vcf_gz(
        "w6_hg002_15m_u_off_pass",
        p.giab_ref,
        os.path.join(g4, "hg002", "HG002.chr20.bam"),
        [
            "-N",
            "HG002",
            "-c",
            "1",
            "-S",
            "2",
            "-E",
            "3",
            "-z",
            "-f",
            "0.05",
            "-u",
            "--pass-only",
            "--compat=off",
            "--vcf-all-alleles",
            hg2_15m_bed,
        ],
    )
    g2_off_all, g2_off_snp, g2_off_ind, odir_g2 = rtg_eval.run_vcfeval(
        "hg2_off_gt",
        hg2_15m_truth,
        hg2_off_gz,
        hg2_15m_eval,
        p.sdf_giab,
        squash_ploidy=False,
    )
    g2u_off_all, g2u_off_snp, g2u_off_ind, _ = rtg_eval.run_vcfeval(
        "hg2_u_off_gt",
        hg2_15m_truth,
        hg2_u_off_gz,
        hg2_15m_eval,
        p.sdf_giab,
        squash_ploidy=False,
    )
    if ratchet_cells is not None:
        _record_rtg_ratchet_cell(
            p,
            ratchet_cells,
            metrics_lock,
            cell_id="rwd_hg002_1_5m_off",
            cohort="GIAB_HG002_chr20_1_5M",
            mode="simple",
            compat_tier="off",
            rtg_out_dir=odir_g2,
            truth_vcf_gz=hg2_15m_truth,
            eval_bed=hg2_15m_eval,
            input_files=[
                os.path.join(g4, "hg002", "HG002.chr20.bam"),
                os.path.join(g4, "hg002", "truth", "truth.vcf.gz"),
                os.path.join(g4, "hg002", "eval.bed"),
            ],
        )
    if (
        g2_off_snp is None
        or g2_off_ind is None
        or g2_off_all[3] < 0.9590
        or g2_off_snp[3] < 0.9800
        or g2_off_ind[3] < 0.8250
    ):
        raise AssertionError(
            f"GIAB HG002 1.5M diploid GT rtg vcfeval below threshold: all={g2_off_all}, snp={g2_off_snp}, indel={g2_off_ind}"
        )
    if (
        g2u_off_all[3] < 0.9550
        or (g2u_off_snp and g2u_off_snp[3] < 0.9780)
        or (g2u_off_ind and g2u_off_ind[3] < 0.8200)
    ):
        raise AssertionError(
            f"GIAB HG002 1.5M -u diploid GT rtg vcfeval below threshold: all={g2u_off_all}, snp={g2u_off_snp}, indel={g2u_off_ind}"
        )

    # Modality 2: HG005 + Platinum NA12878 (30 kbp PacBio HiFi =/X CIGARs) + NA24385 b37 (ALL diploid GT, NEVER --squash-ploidy!)
    tc_dir = os.path.join(g4, "truth_cache")
    diploid_cohorts = [
        (
            "HG005",
            p.giab_ref,
            p.sdf_giab,
            os.path.join(g4, "multimodal", "hg005_s4a.bam"),
            os.path.join(tc_dir, "hg005_eval.bed"),
            os.path.join(tc_dir, "hg005_truth.vcf.gz"),
            "HG005",
            ["-f", "0.05"],
            0.90,
        ),
        (
            "Platinum_NA12878",
            p.grch38_ref,
            p.sdf_d1vd1,
            os.path.join(g4, "multimodal", "platinum_s2a.bam"),
            os.path.join(tc_dir, "platinum_eval.bed"),
            os.path.join(tc_dir, "platinum_truth.vcf.gz"),
            "HG001",
            ["-x", "35000", "-m", "1000", "--vcf-max-nm", "1000", "-f", "0.15"],
            0.94,
        ),
        (
            "NA24385_b37",
            p.fa_b37,
            p.sdf_b37,
            os.path.join(p.vj_bams, "NA24385_chr_20_36018823_36039513.bam"),
            os.path.join(tc_dir, "na24385_eval.bed"),
            os.path.join(tc_dir, "na24385_b37_truth.vcf.gz"),
            "HG002",
            ["-f", "0.30"],
            0.95,
        ),
    ]
    mod2_f1s = {}
    for (
        dname,
        rfa,
        dsdf,
        dbam,
        dbed,
        dtruth_src,
        dsmp,
        d_extra,
        min_f1,
    ) in diploid_cohorts:
        dcalls = cache.run_vcf_gz(
            f"mod2_{dname}",
            rfa,
            dbam,
            [
                "-N",
                dsmp,
                "-c",
                "1",
                "-S",
                "2",
                "-E",
                "3",
                "-z",
                *d_extra,
                "--pass-only",
                "--compat=off",
                "--vcf-all-alleles",
                dbed,
            ],
        )
        dtruth = rtg_eval.prepare_germline_truth_gz(
            f"mod2_{dname}", rfa, dtruth_src, dbed
        )
        dm, _, _, odir_dm = rtg_eval.run_vcfeval(
            f"mod2_{dname}", dtruth, dcalls, dbed, dsdf, squash_ploidy=False
        )
        if dm[3] < min_f1:
            raise AssertionError(f"{dname} diploid GT F1 below {min_f1}: {dm}")
        mod2_f1s[dname] = dm[3]
        if ratchet_cells is not None:
            _record_rtg_ratchet_cell(
                p,
                ratchet_cells,
                metrics_lock,
                cell_id=f"rwd_{dname.lower()}_off",
                cohort=dname,
                mode="simple",
                compat_tier="off",
                rtg_out_dir=odir_dm,
                truth_vcf_gz=dtruth,
                eval_bed=dbed,
                input_files=[dbam, dtruth_src, dbed],
            )

    # Modality 3: SEQC2 HCC1395/HCC1395BL (--squash-ploidy sSNV + sINDEL, standard & -u, + optional exome.engine.bed)
    def eval_somatic_cohort(
        tag: str,
        rfa: str,
        sdf_d: str,
        bpair: str,
        call_bed: str,
        eval_bed: str,
        truth_gz: str,
        cflag: str,
        extra: list[str],
        *,
        freq_s: str = "0.01",
    ) -> tuple[
        tuple[int, int, int, float, float],
        tuple[int, int, int, float] | None,
        tuple[int, int, int, float] | None,
        str,
    ]:
        rtxt = cache.run_text(
            f"som_{tag}_{cflag.split('=')[1]}",
            rfa,
            bpair,
            [
                "-N",
                "TUMOR|NORMAL",
                "-c",
                "1",
                "-S",
                "2",
                "-E",
                "3",
                "-z",
                "-f",
                freq_s,
                "--fisher",
                cflag,
                "--vcf-all-alleles",
                *extra,
                call_bed,
            ],
            kind="somatic",
            audit=(cflag == "--compat=off"),
        )
        som_vcf = os.path.join(p.work_tmp, f"som_{tag}_{cflag.split('=')[1]}.vcf")
        with open(som_vcf, "w", encoding="utf-8") as out:
            for ln in rtxt.splitlines():
                if ln.startswith("#"):
                    out.write(ln + "\n")
                else:
                    sp = ln.split("\t")
                    if sp[6] == "PASS" and (
                        "STATUS=StrongSomatic" in sp[7]
                        or "STATUS=LikelySomatic" in sp[7]
                    ):
                        out.write(ln + "\n")
        subprocess.run(["bgzip", "-f", som_vcf], check=True)
        subprocess.run(["tabix", "-f", "-p", "vcf", som_vcf + ".gz"], check=True)
        m_all, m_snp, m_ind, rtg_odir = rtg_eval.run_vcfeval(
            f"{tag}_{cflag.split('=')[1]}",
            truth_gz,
            som_vcf + ".gz",
            eval_bed,
            sdf_d,
            squash_ploidy=True,
            sample_arg="TUMOR,TUMOR",
        )
        return m_all, m_snp, m_ind, rtg_odir

    seqc2_slices = os.path.join(g4, "seqc2", "slices.bed")
    seqc2_eval_bed = os.path.join(p.work_tmp, "w6_seqc2_eval.bed")
    intersect_beds(seqc2_slices, os.path.join(g4, "seqc2", "eval.bed"), seqc2_eval_bed)
    seqc2_truth_gz = rtg_eval.prepare_somatic_truth_gz(
        "w6_seqc2",
        p.grch38_ref,
        os.path.join(g4, "seqc2", "truth", "truth.vcf.gz"),
        seqc2_slices,
    )
    seqc2_pair = f"{g4}/seqc2/HCC1395.bam|{g4}/seqc2/HCC1395BL.bam"
    s_vj, s_vj_snp, s_vj_ind, odir_s_vj = eval_somatic_cohort(
        "seqc2",
        p.grch38_ref,
        p.sdf_d1vd1,
        seqc2_pair,
        seqc2_slices,
        seqc2_eval_bed,
        seqc2_truth_gz,
        "--compat=vardictjava",
        ["-g", "4"],
    )
    s_off, s_off_snp, s_off_ind, odir_s_off = eval_somatic_cohort(
        "seqc2",
        p.grch38_ref,
        p.sdf_d1vd1,
        seqc2_pair,
        seqc2_slices,
        seqc2_eval_bed,
        seqc2_truth_gz,
        "--compat=off",
        ["-g", "4"],
    )
    if ratchet_cells is not None:
        s_in = [
            f"{g4}/seqc2/HCC1395.bam",
            f"{g4}/seqc2/HCC1395BL.bam",
            seqc2_slices,
            os.path.join(g4, "seqc2", "eval.bed"),
            os.path.join(g4, "seqc2", "truth", "truth.vcf.gz"),
        ]
        _record_rtg_ratchet_cell(
            p,
            ratchet_cells,
            metrics_lock,
            cell_id="rwd_seqc2_slices_vardictjava",
            cohort="SEQC2_HCC1395_slices",
            mode="somatic",
            compat_tier="vardictjava",
            rtg_out_dir=odir_s_vj,
            truth_vcf_gz=seqc2_truth_gz,
            eval_bed=seqc2_eval_bed,
            input_files=s_in,
        )
        _record_rtg_ratchet_cell(
            p,
            ratchet_cells,
            metrics_lock,
            cell_id="rwd_seqc2_slices_off",
            cohort="SEQC2_HCC1395_slices",
            mode="somatic",
            compat_tier="off",
            rtg_out_dir=odir_s_off,
            truth_vcf_gz=seqc2_truth_gz,
            eval_bed=seqc2_eval_bed,
            input_files=s_in,
        )
    if s_off[3] < s_vj[3] or s_off[0] < s_vj[0] or s_off[1] > s_vj[1]:
        raise AssertionError(f"SEQC2 rtg vcfeval regression: vj={s_vj} vs off={s_off}")
    if (
        s_vj_snp is None
        or s_off_snp is None
        or s_off_snp[3] < s_vj_snp[3]
        or s_off_snp[0] < s_vj_snp[0]
        or s_off_snp[1] > s_vj_snp[1]
    ):
        raise AssertionError(
            f"SEQC2 sSNV rtg vcfeval regression: vj={s_vj_snp} vs off={s_off_snp}"
        )
    if (
        s_vj_ind is None
        or s_off_ind is None
        or s_off_ind[3] < s_vj_ind[3]
        or s_off_ind[0] < s_vj_ind[0]
        or s_off_ind[1] > s_vj_ind[1]
    ):
        raise AssertionError(
            f"SEQC2 sINDEL rtg vcfeval regression: vj={s_vj_ind} vs off={s_off_ind}"
        )
    su_vj, _, _, _ = eval_somatic_cohort(
        "seqc2_u",
        p.grch38_ref,
        p.sdf_d1vd1,
        seqc2_pair,
        seqc2_slices,
        seqc2_eval_bed,
        seqc2_truth_gz,
        "--compat=vardictjava",
        ["-u"],
    )
    su_off, _, _, _ = eval_somatic_cohort(
        "seqc2_u",
        p.grch38_ref,
        p.sdf_d1vd1,
        seqc2_pair,
        seqc2_slices,
        seqc2_eval_bed,
        seqc2_truth_gz,
        "--compat=off",
        ["-u"],
    )
    if su_off[0] < su_vj[0] or su_off[4] + 1e-6 < su_vj[4]:
        raise AssertionError(
            f"SEQC2 -u rtg vcfeval regression: vj={su_vj} vs off={su_off}"
        )

    if include_exome:
        ex_bed = os.path.join(g4, "seqc2", "exome.engine.bed")
        ex_eval_bed = os.path.join(p.work_tmp, "seqc2_exome_eval.bed")
        intersect_beds(ex_bed, os.path.join(g4, "seqc2", "eval.bed"), ex_eval_bed)
        ex_truth_gz = rtg_eval.prepare_somatic_truth_gz(
            "seqc2_exome",
            p.grch38_ref,
            os.path.join(g4, "seqc2", "truth", "truth.vcf.gz"),
            ex_eval_bed,
        )
        ex_gz = cache.run_vcf_gz(
            "seqc2_full_exome",
            p.grch38_ref,
            seqc2_pair,
            [
                "-N",
                "TUMOR|NORMAL",
                "-c",
                "1",
                "-S",
                "2",
                "-E",
                "3",
                "-z",
                "-f",
                "0.05",
                "--fisher",
                "--compat=off",
                "--vcf-all-alleles",
                ex_bed,
            ],
            kind="somatic",
        )
        ex_som_vcf = os.path.join(p.work_tmp, "seqc2_exome_som_off.vcf")
        with (
            gzip.open(ex_gz, "rt", encoding="utf-8") as fh,
            open(ex_som_vcf, "w", encoding="utf-8") as out,
        ):
            for ln in fh:
                if ln.startswith("#"):
                    out.write(ln)
                elif ln.strip():
                    sp = ln.split("\t")
                    if sp[6] == "PASS" and (
                        "STATUS=StrongSomatic" in sp[7]
                        or "STATUS=LikelySomatic" in sp[7]
                    ):
                        out.write(ln)
        subprocess.run(["bgzip", "-f", ex_som_vcf], check=True)
        subprocess.run(["tabix", "-f", "-p", "vcf", ex_som_vcf + ".gz"], check=True)
        ex_all, ex_snp, ex_ind, _ = rtg_eval.run_vcfeval(
            "seqc2_exome_off",
            ex_truth_gz,
            ex_som_vcf + ".gz",
            ex_eval_bed,
            p.sdf_d1vd1,
            squash_ploidy=True,
            sample_arg="TUMOR,TUMOR",
        )
        if (
            ex_snp is None
            or ex_ind is None
            or ex_all[0] < 800
            or ex_snp[0] < 700
            or ex_ind[0] < 50
        ):
            raise AssertionError(
                f"SEQC2 full exome --squash-ploidy rtg vcfeval regression: all={ex_all}, sSNV={ex_snp}, sINDEL={ex_ind}"
            )
        with metrics_lock:
            metrics["seqc2_exome"] = {
                "vcf_gz": ex_gz,
                "f1": ex_all[3],
                "ssnv_f1": ex_snp[3],
                "sindel_f1": ex_ind[3],
                "tp": ex_all[0],
            }

    # Modality 4: GIAB HG008 (BAM == CRAM under --compat=off, ladder p2T/p13T, v0.3 & v0.4 --squash-ploidy, v0.6 SV coordinate/END overlap auditor)
    hg8_bam_pair = f"{g4}/hg008/HG008-T.slice.bam|{g4}/hg008/HG008-N.slice.bam"
    hg8_cram_pair = f"{g4}/hg008/HG008-T.slice.cram|{g4}/hg008/HG008-N.slice.cram"
    hg8_slices = os.path.join(g4, "hg008", "slices.bed")
    h8_bam_gz = cache.run_vcf_gz(
        "w6_GIAB_HG008_TN",
        p.giab_ref,
        hg8_bam_pair,
        [
            "--compat=off",
            "--vcf-all-alleles",
            "-N",
            "HG008T|HG008N",
            "-c",
            "1",
            "-S",
            "2",
            "-E",
            "3",
            "-z",
            "-f",
            "0.01",
            "--fisher",
            hg8_slices,
        ],
        kind="somatic",
    )
    h8_cram_gz = cache.run_vcf_gz(
        "mod4_hg008_cram",
        p.giab_ref,
        hg8_cram_pair,
        [
            "--compat=off",
            "--vcf-all-alleles",
            "-N",
            "HG008T|HG008N",
            "-c",
            "1",
            "-S",
            "2",
            "-E",
            "3",
            "-z",
            "-f",
            "0.01",
            "--fisher",
            hg8_slices,
        ],
        index_flag="--csi",
        kind="somatic",
    )
    with (
        gzip.open(h8_bam_gz, "rt", encoding="utf-8") as fb,
        gzip.open(h8_cram_gz, "rt", encoding="utf-8") as fc,
    ):
        h8_b_rows = assert_bam_cram_identical(
            fb, fc, "GIAB HG008 slices.bed under --compat=off"
        )

    for lad_name in ("p2T", "p13T"):
        lad_bam = os.path.join(g4, "hg008", "ladder", f"{lad_name}.chr1.bam")
        lad_bed = os.path.join(g4, "hg008", "ladder", "chr1.bed")
        cache.run_vcf_gz(
            f"mod4_hg008_ladder_{lad_name}",
            p.giab_ref,
            lad_bam,
            [
                "-N",
                lad_name,
                "-c",
                "1",
                "-S",
                "2",
                "-E",
                "3",
                "-g",
                "4",
                "-z",
                "-f",
                "0.01",
                "--compat=off",
                "--vcf-all-alleles",
                lad_bed,
            ],
        )

    # HG008 v0.3 & v0.4 --squash-ploidy rtg vcfeval
    for ver_tag, t_fn, b_fn in (
        (
            "v03",
            "HG008-T_somatic_smvar_benchmark_v0.3_tumorvariants.vcf.gz",
            "HG008-T_somatic_smvar_benchmark_v0.3_all.bed",
        ),
        (
            "v04",
            "HG008-T_somatic_smvar_benchmark_v0.4_GRCh38_tumorvariants.vcf.gz",
            "HG008-T_somatic_smvar_benchmark_v0.4_GRCh38_all.bed",
        ),
    ):
        ev_b = os.path.join(p.work_tmp, f"hg008_{ver_tag}_eval.bed")
        intersect_beds(
            hg8_slices, os.path.join(g4, "hg008", "truth", b_fn), ev_b, max_a_lines=40
        )
        tr_gz = rtg_eval.prepare_somatic_truth_gz(
            f"hg008_{ver_tag}",
            p.giab_ref,
            os.path.join(g4, "hg008", "truth", t_fn),
            ev_b,
        )
        hvj, _, _, odir_hvj = eval_somatic_cohort(
            f"hg008_{ver_tag}",
            p.giab_ref,
            p.sdf_giab,
            hg8_bam_pair,
            ev_b,
            ev_b,
            tr_gz,
            "--compat=vardictjava",
            [],
        )
        hoff, _, _, odir_hoff = eval_somatic_cohort(
            f"hg008_{ver_tag}",
            p.giab_ref,
            p.sdf_giab,
            hg8_bam_pair,
            ev_b,
            ev_b,
            tr_gz,
            "--compat=off",
            [],
        )
        if hoff[3] < hvj[3] or hoff[0] < hvj[0] or hoff[1] > hvj[1]:
            raise AssertionError(
                f"GIAB HG008 {ver_tag} regression: vj={hvj} vs off={hoff}"
            )
        if ratchet_cells is not None:
            h8_in = [
                f"{g4}/hg008/HG008-T.slice.bam",
                f"{g4}/hg008/HG008-N.slice.bam",
                hg8_slices,
                os.path.join(g4, "hg008", "truth", t_fn),
                os.path.join(g4, "hg008", "truth", b_fn),
            ]
            _record_rtg_ratchet_cell(
                p,
                ratchet_cells,
                metrics_lock,
                cell_id=f"rwd_hg008_{ver_tag}_vardictjava",
                cohort=f"GIAB_HG008_{ver_tag}",
                mode="somatic",
                compat_tier="vardictjava",
                rtg_out_dir=odir_hvj,
                truth_vcf_gz=tr_gz,
                eval_bed=ev_b,
                input_files=h8_in,
            )
            _record_rtg_ratchet_cell(
                p,
                ratchet_cells,
                metrics_lock,
                cell_id=f"rwd_hg008_{ver_tag}_off",
                cohort=f"GIAB_HG008_{ver_tag}",
                mode="somatic",
                compat_tier="off",
                rtg_out_dir=odir_hoff,
                truth_vcf_gz=tr_gz,
                eval_bed=ev_b,
                input_files=h8_in,
            )
        with metrics_lock:
            metrics[f"hg008_{ver_tag}_f1"] = hoff[3]

    # HG008 v0.6 SV coordinate/END breakpoint-overlap auditor (contained DELs in slices.bed + somatic DUP/INV)
    v06_vcf = os.path.join(
        g4,
        "hg008",
        "truth",
        "GRCh38_HG008-T-V0.6_somatic-stvar_PASS.draftbenchmark.vcf.gz",
    )
    slice_windows: dict[str, list[tuple[int, int]]] = {}
    with open(hg8_slices, "r", encoding="utf-8") as fh:
        for ln in fh:
            if ln.strip() and not ln.startswith("#"):
                sp = ln.split("\t")
                slice_windows.setdefault(sp[0], []).append((int(sp[1]), int(sp[2])))
    contained_v06_svs = []
    with gzip.open(v06_vcf, "rt", encoding="utf-8") as fh:
        for ln in fh:
            if not ln.startswith("#") and ln.strip():
                sp = ln.split("\t")
                kv = dict(x.split("=", 1) for x in sp[7].split(";") if "=" in x)
                svt = kv.get("SVTYPE", "")
                if svt not in ("DEL", "DUP"):
                    continue
                s_p = int(sp[1])
                e_p = int(kv.get("END", s_p + abs(int(kv.get("SVLEN", "0")))))
                if any(
                    ws <= s_p and e_p <= we for ws, we in slice_windows.get(sp[0], [])
                ):
                    contained_v06_svs.append((sp[0], s_p, e_p, svt))
    h8_sv_gz = cache.run_vcf_gz(
        "mod4_hg008_v06_sv",
        p.giab_ref,
        hg8_bam_pair,
        [
            "-N",
            "HG008T|HG008N",
            "-c",
            "1",
            "-S",
            "2",
            "-E",
            "3",
            "-z",
            "-f",
            "0.01",
            "-L",
            "100",
            "--fisher",
            "--compat=off",
            "--vcf-all-alleles",
            hg8_slices,
        ],
        kind="somatic",
    )
    called_h8_svs = []
    with gzip.open(h8_sv_gz, "rt", encoding="utf-8") as fh:
        for ln in fh:
            if not ln.startswith("#") and ln.strip():
                sp = ln.rstrip("\n").split("\t")
                kv = dict(x.split("=", 1) for x in sp[7].split(";") if "=" in x)
                if "Somatic" not in kv.get("STATUS", ""):
                    continue
                if sp[4] in ("<DEL>", "<DUP>", "<INV>"):
                    called_h8_svs.append(
                        (sp[0], int(sp[1]), int(kv["END"]), sp[4][1:-1])
                    )
                elif abs(len(sp[4]) - len(sp[3])) >= 100:
                    st = "DEL" if len(sp[3]) > len(sp[4]) else "DUP"
                    called_h8_svs.append(
                        (sp[0], int(sp[1]), int(sp[1]) + len(sp[3]) - 1, st)
                    )
    v06_matched = 0
    for tc, ts_p, te_p, ttype in contained_v06_svs:
        if any(
            cc == tc
            and ctype == ttype
            and abs(cs_p - ts_p) <= 25
            and abs(ce_p - te_p) <= 25
            for cc, cs_p, ce_p, ctype in called_h8_svs
        ):
            v06_matched += 1
    if len(contained_v06_svs) < 3 or v06_matched != len(contained_v06_svs):
        raise AssertionError(
            f"HG008 v0.6 contained SV breakpoint overlap failed: {v06_matched}/{len(contained_v06_svs)}"
        )

    # Modality 5 & 6: COLO829 multimodal + CRISPR & RNA-Seq rna_s6a..c (-i & variant calling)
    cache.run_vcf_gz(
        "mod5_colo829_s1a",
        p.fa_b37,
        f"{g4}/multimodal/colo829_s1a_tumor.bam|{g4}/multimodal/colo829_s1a_normal.bam",
        [
            "-N",
            "COLO829T|COLO829N",
            "-R",
            "1:10000001-10100000",
            "-f",
            "0.01",
            "--fisher",
            "--compat=off",
            "--vcf-all-alleles",
        ],
        kind="somatic",
    )
    cache.run_vcf_gz(
        "mod5_colo829_crispr",
        p.fa_hg19,
        f"{p.vj_bams}/Colo829.chr20.CRISPR.bam",
        [
            "-N",
            "CRISPR",
            "-R",
            "chr20:50454281-50455444",
            "-J",
            "50454941",
            "-j",
            "5",
            "-f",
            "0.01",
            "--compat=off",
            "--vcf-all-alleles",
        ],
    )
    rna_splice = cache.run_text(
        "mod6_rna_tcov_i",
        p.fa_hg38,
        f"{p.vj_bams}/Tcov_zero_SV_DEL_candidate3.bam",
        [
            "-R",
            "chr8:90534611-90620070",
            "-f",
            "0.1",
            "-i",
            "--emit-intermediate",
            "--compat=off",
        ],
        audit=False,
    )
    for rna_sl, rna_reg in (
        ("rna_s6a", "chr8:90474800-90548200"),
        ("rna_s6b", "chr8:90474800-90580200"),
        ("rna_s6c", "chr8:90562300-90619800"),
    ):
        cache.run_vcf_gz(
            f"mod6_{rna_sl}_vcf",
            p.fa_hg38,
            os.path.join(g4, "multimodal", f"{rna_sl}.bam"),
            [
                "-N",
                rna_sl,
                "-R",
                rna_reg,
                "-f",
                "0.01",
                "--compat=off",
                "--vcf-all-alleles",
            ],
        )
    if len(rna_splice.strip().splitlines()) < 16:
        raise AssertionError("RNA-Seq -i splice junction extraction failed")

    # Modalities 7 & 8: Wave-4 QIAseq SPE (-a 10:0.95 -sp -p) & Illumina PE (-a 10:0.95 -p) amplicon pileup
    qgn_p_bed = os.path.join(p.work_tmp, "mod7_qiaseq_spe_p.amp8.bed")
    with (
        open(
            os.path.join(w4, "beds", "qiaseq_spe_grch38.amp8.bed"),
            "r",
            encoding="utf-8",
        ) as src,
        open(qgn_p_bed, "w", encoding="utf-8") as dst,
    ):
        for idx, ln in enumerate(src):
            if idx >= 10:
                break
            dst.write(ln)
    ilm_p_bed = os.path.join(p.work_tmp, "mod8_ilm_pe_p.amp8.bed")
    with (
        open(
            os.path.join(w4, "beds", "ilm_twoprimer_grch38.amp8.bed"),
            "r",
            encoding="utf-8",
        ) as src,
        open(ilm_p_bed, "w", encoding="utf-8") as dst,
    ):
        for idx, ln in enumerate(src):
            if idx >= 12:
                break
            dst.write(ln)

    amp_p_dot_total = 0
    for ap_tag, ap_bam, ap_bed, ap_extra in (
        (
            "mod7_qiaseq_sp_p",
            os.path.join(w4, "bam", "SampleA_QGN1.bam"),
            qgn_p_bed,
            ["-a", "10:0.95", "-sp", "-z", "-p"],
        ),
        (
            "mod8_ilm_pe_p",
            os.path.join(w4, "bam", "SampleA_ILM1.bam"),
            ilm_p_bed,
            ["-a", "10:0.95", "-z", "-p"],
        ),
    ):
        ap_vj_vcf = cache.run_text(
            f"{ap_tag}_vj_vcf",
            p.grch38_ref,
            ap_bam,
            [
                *ap_extra,
                "--compat=vardictjava",
                "--vcf-all-alleles",
                "--fisher",
                ap_bed,
            ],
            kind="amplicon",
            audit=False,
        )
        ap_var = cache.run_text(
            f"{ap_tag}_off_var",
            p.grch38_ref,
            ap_bam,
            [
                *ap_extra,
                "--compat=off",
                "--vcf-all-alleles",
                "--fisher",
                "--emit-intermediate",
                ap_bed,
            ],
            kind="amplicon",
        )
        ap_gz = cache.run_vcf_gz(
            f"{ap_tag}_off_vcf",
            p.grch38_ref,
            ap_bam,
            [*ap_extra, "--compat=off", "--vcf-all-alleles", "--fisher", ap_bed],
            index_flag="--csi",
            kind="amplicon",
            is_pileup=True,
        )
        with gzip.open(ap_gz, "rt", encoding="utf-8") as gzf:
            ap_recs = [
                ln.rstrip("\n") for ln in gzf if ln.strip() and not ln.startswith("#")
            ]
        audit_compat_off_var(
            ap_tag,
            ap_var,
            "amplicon",
            fisher=True,
            vcf_recs=ap_recs,
            vcf_all_alleles=True,
        )
        vj_pos = {
            (ln.split("\t")[0], int(ln.split("\t")[1]))
            for ln in ap_vj_vcf.splitlines()
            if ln.strip() and not ln.startswith("#")
        }
        off_pos = {(r.split("\t")[0], int(r.split("\t")[1])) for r in ap_recs}
        dot_rows = sum(1 for r in ap_recs if r.split("\t")[4] == ".")
        if dot_rows < 100 or not vj_pos.issubset(off_pos):
            raise AssertionError(
                f"{ap_tag}: amplicon -p shifted-ref survival failed (dot_rows={dot_rows}, missing_vj={sorted(vj_pos - off_pos)[:5]})"
            )
        amp_p_dot_total += dot_rows

    # Modality 12a: Colon-joined b1:b2 multi-library pooling + -t within-BAM dedup + =/X CIGARs (samtools calmd -e)
    na_chr1 = os.path.join(p.vj_bams, "NA24385_chr_1_246981051_246981611.bam")
    single_raw = cache.run_text(
        "mod12_colon_1x_raw",
        p.fa_b37,
        na_chr1,
        ["-N", "S1", "-R", "1:246981262-246981262", "-f", "0.02", "--compat=off"],
    )
    single_dedup = cache.run_text(
        "mod12_colon_1x_t",
        p.fa_b37,
        na_chr1,
        ["-N", "S1", "-R", "1:246981262-246981262", "-t", "-f", "0.02", "--compat=off"],
    )
    colon_dedup = cache.run_text(
        "mod12_colon_2x_t",
        p.fa_b37,
        f"{na_chr1}:{na_chr1}",
        ["-N", "S1", "-R", "1:246981262-246981262", "-t", "-f", "0.02", "--compat=off"],
    )
    s_raw_dp = [
        int(
            dict(x.split("=", 1) for x in ln.split("\t")[7].split(";") if "=" in x)[
                "DP"
            ]
        )
        for ln in single_raw.splitlines()
        if not ln.startswith("#") and ln.strip()
    ]
    s1_dp = [
        int(
            dict(x.split("=", 1) for x in ln.split("\t")[7].split(";") if "=" in x)[
                "DP"
            ]
        )
        for ln in single_dedup.splitlines()
        if not ln.startswith("#") and ln.strip()
    ]
    c2_dp = [
        int(
            dict(x.split("=", 1) for x in ln.split("\t")[7].split(";") if "=" in x)[
                "DP"
            ]
        )
        for ln in colon_dedup.splitlines()
        if not ln.startswith("#") and ln.strip()
    ]
    if not s1_dp or not (s1_dp[0] < s_raw_dp[0] and c2_dp[0] == 2 * s1_dp[0]):
        raise AssertionError(
            f"Colon-joined b1:b2 + -t within-BAM dedup invariant failed: raw={s_raw_dp}, dedup={s1_dp}, colon={c2_dp}"
        )

    plat_eqx_bam = os.path.join(g4, "multimodal", "platinum_s2a.bam")
    plat_bed = os.path.join(tc_dir, "platinum_eval.bed")
    plat_m_bam = os.path.join(p.work_tmp, "platinum_s2a_m.bam")
    sam_txt = subprocess.check_output(
        ["samtools", "view", "-h", plat_eqx_bam], text=True
    )
    cigar_pat = re.compile(r"(\d+)([MIDNSHP=X])")
    m_sam_lines: list[str] = []
    for sln in sam_txt.splitlines():
        if sln.startswith("@") or not sln.strip():
            m_sam_lines.append(sln)
            continue
        scols = sln.split("\t")
        m_ops: list[tuple[int, str]] = []
        for n_s, op_ch in cigar_pat.findall(scols[5]):
            op_m = "M" if op_ch in ("=", "X") else op_ch
            n_v = int(n_s)
            if m_ops and m_ops[-1][1] == op_m:
                m_ops[-1] = (m_ops[-1][0] + n_v, op_m)
            else:
                m_ops.append((n_v, op_m))
        scols[5] = "".join(f"{n_v}{op_ch}" for n_v, op_ch in m_ops)
        m_sam_lines.append("\t".join(scols))
    with open(plat_m_bam, "wb") as out_b:
        subprocess.run(
            ["samtools", "view", "-b", "-"],
            input="\n".join(m_sam_lines) + "\n",
            text=True,
            stdout=out_b,
            check=True,
        )
    subprocess.run(["samtools", "index", plat_m_bam], check=True)
    eqx_args = [
        "-N",
        "HG001",
        "-c",
        "1",
        "-S",
        "2",
        "-E",
        "3",
        "-z",
        "-x",
        "35000",
        "-m",
        "1000",
        "--vcf-max-nm",
        "1000",
        "-f",
        "0.15",
        "--compat=off",
        "--vcf-all-alleles",
        plat_bed,
    ]
    eqx_vcf = cache.run_text("mod12_eqx_cigar", p.grch38_ref, plat_eqx_bam, eqx_args)
    m_vcf = cache.run_text("mod12_m_cigar", p.grch38_ref, plat_m_bam, eqx_args)
    e_sites = [
        ln for ln in eqx_vcf.splitlines() if not ln.startswith("#") and ln.strip()
    ]
    m_sites = [ln for ln in m_vcf.splitlines() if not ln.startswith("#") and ln.strip()]
    if len(e_sites) < 45 or e_sites != m_sites:
        raise AssertionError(
            f"Real minimap2 --eqx (= / X CIGAR) parity failed against M CIGAR ({len(e_sites)} vs {len(m_sites)})"
        )

    gap13_metrics = _run_gap1_and_gap3_wave7_wave8_gates(p, cache)

    with metrics_lock:
        metrics["wave6"] = {
            "hg002_1_5m_gt_f1": g2_off_all[3],
            "hg002_1_5m_snp_f1": g2_off_snp[3] if g2_off_snp else None,
            "hg002_1_5m_indel_f1": g2_off_ind[3] if g2_off_ind else None,
            "hg002_2x250_euchr_gt_f1": hg2_250_gt[3],
            "hg002_2x250_mhc_gt": {
                "tp": hg2_250_mhc_gt[0],
                "fp": hg2_250_mhc_gt[1],
                "fn": hg2_250_mhc_gt[2],
                "f1": hg2_250_mhc_gt[3],
                "precision": round(mhc_prec, 4),
            },
            "cmrg_gt": {
                "tp": cmrg_gt[0],
                "fp": cmrg_gt[1],
                "fn": cmrg_gt[2],
                "f1": cmrg_gt[3],
            },
            "mosaic_sq": {
                "tp": mosaic_sq[0],
                "fp": mosaic_sq[1],
                "fn": mosaic_sq[2],
                "f1": mosaic_sq[3],
            },
            "diploid_f1s": mod2_f1s,
            "seqc2_f1": s_off[3],
            "seqc2_u_f1": su_off[3],
            "seqc2_snp_f1": s_off_snp[3] if s_off_snp else None,
            "seqc2_indel_f1": s_off_ind[3] if s_off_ind else None,
            "hg008_v03_f1": metrics.get("hg008_v03_f1"),
            "hg008_v04_f1": metrics.get("hg008_v04_f1"),
            "hg008_v06_sv_matched": f"{v06_matched}/{len(contained_v06_svs)}",
            "u_rebalanced_loci": rebalanced,
            "amp_pileup_dot_rows": amp_p_dot_total,
            "eqx_sites": len(e_sites),
            **gap13_metrics,
        }
    print(
        f"  [PASS Wave-6 & 12-Modality] HG002 GT F1={g2_off_all[3]:.4f} (2x250 euchr={hg2_250_gt[3]:.4f}, MHC TP={hg2_250_mhc_gt[0]}/prec={mhc_prec:.4f}, CMRG TP={cmrg_gt[0]}, Mosaic TP={mosaic_sq[0]}), "
        f"HG005/Plat/b37={mod2_f1s}, SEQC2 F1={s_off[3]:.4f}, HG008 BAM==CRAM & v0.6 SV={v06_matched}/{len(contained_v06_svs)}, -a -p dot={amp_p_dot_total}, --eqx={len(e_sites)}"
    )


# =============================================================================
# Suite 5: Tiled == Untiled & Spill == Unspilled (--suite tiling)
# =============================================================================
def run_suite_tiling(
    p: Paths,
    cache: RunCache,
    metrics: dict[str, object],
    metrics_lock: threading.Lock,
) -> None:
    print(
        "[Tiling & Spill] Verifying Tiled (50000) == Untiled (50000000), Spill == Unspilled, & bounded-horizon XFAILs..."
    )
    g4 = str(p.g4_dir)

    # Build SEQC2 6-slice BED excluding slice_4_5 (which is checked separately below)
    seqc2_6_bed = os.path.join(p.work_tmp, "seqc2_6slices.bed")
    slice45_bed = os.path.join(p.work_tmp, "seqc2_slice45.bed")
    with (
        open(os.path.join(g4, "seqc2", "slices.bed"), "r", encoding="utf-8") as fh,
        open(seqc2_6_bed, "w", encoding="utf-8") as out6,
        open(slice45_bed, "w", encoding="utf-8") as out45,
    ):
        for ln in fh:
            if "slice_4_5" in ln:
                out45.write(ln)
            elif ln.strip():
                out6.write(ln)

    # Subset of HG002 eval.bed (~4 Mbp) for fast multi-interval check + COLO829 200kbp + HG008 slices + SEQC2 6 slices + -k 0 --nosv multi-tile
    hg2_eval_sub = os.path.join(p.work_tmp, "hg002_eval_sub.bed")
    with (
        open(os.path.join(g4, "hg002", "eval.bed"), "r", encoding="utf-8") as src,
        open(hg2_eval_sub, "w", encoding="utf-8") as dst,
    ):
        for idx, ln in enumerate(src):
            if idx >= 120:
                break
            dst.write(ln)

    strict_cases = [
        (
            "COLO829_s1a_200k",
            p.fa_b37,
            f"{g4}/multimodal/colo829_s1a_tumor.bam|{g4}/multimodal/colo829_s1a_normal.bam",
            ["-R", "1:10000001-10200000", "-f", "0.01", "--fisher", "--compat=off"],
        ),
        (
            "SEQC2_slices_123567",
            p.grch38_ref,
            f"{g4}/seqc2/HCC1395.bam|{g4}/seqc2/HCC1395BL.bam",
            [
                "-c",
                "1",
                "-S",
                "2",
                "-E",
                "3",
                "-g",
                "4",
                "-z",
                "-f",
                "0.01",
                "--fisher",
                "--compat=off",
                seqc2_6_bed,
            ],
        ),
        (
            "HG008_slices",
            p.giab_ref,
            f"{g4}/hg008/HG008-T.slice.bam|{g4}/hg008/HG008-N.slice.bam",
            [
                "-c",
                "1",
                "-S",
                "2",
                "-E",
                "3",
                "-z",
                "-f",
                "0.01",
                "--fisher",
                "--compat=off",
                os.path.join(g4, "hg008", "slices.bed"),
            ],
        ),
        (
            "HG002_eval_sub",
            p.giab_ref,
            os.path.join(g4, "hg002", "HG002.chr20.bam"),
            [
                "-c",
                "1",
                "-S",
                "2",
                "-E",
                "3",
                "-z",
                "-f",
                "0.01",
                "--compat=off",
                hg2_eval_sub,
            ],
        ),
        (
            "HG002_1_5M_k0_nosv",
            p.giab_ref,
            os.path.join(g4, "hg002", "HG002.chr20.bam"),
            [
                "-R",
                "chr20:10000001-11500000",
                "-f",
                "0.01",
                "-k",
                "0",
                "--nosv",
                "--compat=off",
            ],
        ),
        (
            "HG002_MHC_200k_k0_nosv",
            p.grch38_ref,
            os.path.join(g4, "hg002", "HG002.GRCh38.2x250.bam"),
            [
                "-R",
                "chr6:29900001-30100000",
                "-f",
                "0.01",
                "-k",
                "0",
                "--nosv",
                "--compat=off",
            ],
        ),
        (
            "SEQC2_slice45_k0",
            p.grch38_ref,
            f"{g4}/seqc2/HCC1395.bam|{g4}/seqc2/HCC1395BL.bam",
            [
                "-c",
                "1",
                "-S",
                "2",
                "-E",
                "3",
                "-g",
                "4",
                "-z",
                "-f",
                "0.01",
                "-k",
                "0",
                "--fisher",
                "--compat=off",
                slice45_bed,
            ],
        ),
    ]

    strict_passed = 0
    tile100k_checked = 0
    for cname, rfa, bspec, cargs in strict_cases:
        u_txt = cache.run_text(
            f"tile_u_{cname}",
            rfa,
            bspec,
            [*cargs, "--tile-size", "50000000"],
            audit=False,
        )
        t_txt = cache.run_text(
            f"tile_t_{cname}", rfa, bspec, [*cargs, "--tile-size", "50000"], audit=False
        )
        if u_txt != t_txt:
            raise AssertionError(
                f"Strict Tiled (50000) == Untiled (50000000) failed on {cname}"
            )
        # Gap 4 (#183 Switch 50): assert 100 kbp == 50 kbp == untiled
        if cname in (
            "COLO829_s1a_200k",
            "SEQC2_slices_123567",
            "HG008_slices",
            "HG002_eval_sub",
        ):
            t100_txt = cache.run_text(
                f"tile_100k_{cname}",
                rfa,
                bspec,
                [*cargs, "--tile-size", "100000"],
                audit=False,
            )
            if t100_txt != u_txt:
                raise AssertionError(
                    f"Gap 4 Switch 50 Tiled (100000) != Untiled (50000000) on {cname}"
                )
            tile100k_checked += 1
        strict_passed += 1
    if tile100k_checked != 4:
        raise AssertionError(
            f"Gap 4 Switch 50 expected 4 100k==50k==untiled cohorts, checked {tile100k_checked}"
        )

    # Gap 4 (#183 BamPreFilter): High-f --hotspot sub-threshold clinical rescue bypass retention across 4 real cohorts
    gap4_dir = os.path.join(p.work_tmp, "gap4_hotspot_bypass")
    os.makedirs(gap4_dir, exist_ok=True)
    seqc2_hs_vcf = os.path.join(gap4_dir, "seqc2_hs.vcf")
    with open(seqc2_hs_vcf, "w", encoding="utf-8") as fh:
        fh.write(
            "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr9\t137114482\t.\tA\tG\t.\t.\t.\n"
        )
    hg002_hs_vcf = os.path.join(gap4_dir, "hg002_hs.vcf")
    with open(hg002_hs_vcf, "w", encoding="utf-8") as fh:
        fh.write(
            "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr20\t10002161\t.\tA\tT\t.\t.\t.\n"
        )
    bypass_cases = [
        (
            "SRR6109255_R175H",
            p.grch38_ref,
            os.path.join(g4, "v120", "umi", "SRR6109255.tp53_duplex.bam"),
            ["-N", "PF1", "-R", "chr17:7675050-7675150", "-f", "0.25", "--compat=off"],
            "--hotspot=builtin",
            ("chr17", 7675088, "C", "T"),
        ),
        (
            "SampleA_QGN1_DNMT3A",
            p.grch38_ref,
            os.path.join(g4, "v120", "umi", "SampleA_QGN1.umi.bam"),
            [
                "-N",
                "SampleA_QGN1",
                "-R",
                "chr2:25234240-25234340",
                "-f",
                "0.25",
                "-r",
                "3",
                "--compat=off",
            ],
            "--hotspot=builtin-heme",
            ("chr2", 25234289, "G", "A"),
        ),
        (
            "SEQC2_chr9_137114482",
            p.grch38_ref,
            os.path.join(g4, "seqc2", "HCC1395.bam"),
            [
                "-N",
                "HCC1395",
                "-R",
                "chr9:137114420-137114530",
                "-f",
                "0.80",
                "--compat=off",
            ],
            f"--hotspot={seqc2_hs_vcf}",
            ("chr9", 137114482, "A", "G"),
        ),
        (
            "HG002_chr20_10002161",
            p.giab_ref,
            os.path.join(g4, "hg002", "HG002.chr20.bam"),
            [
                "-N",
                "HG002",
                "-R",
                "chr20:10002100-10002220",
                "-f",
                "0.80",
                "--compat=off",
            ],
            f"--hotspot={hg002_hs_vcf}",
            ("chr20", 10002161, "A", "T"),
        ),
    ]
    bypass_checked = 0
    for bname, rfa, bpath, bargs, hs_flag, exp_k in bypass_cases:
        if not os.path.isfile(bpath):
            raise FileNotFoundError(
                f"Gap 4 BamPreFilter high-f hotspot bypass missing required cohort BAM: {bpath}"
            )
        m_nohs = _index_vcf_by_key(
            cache.run_text(f"gap4_nohs_{bname}", rfa, bpath, bargs, audit=False)
        )
        m_hs = _index_vcf_by_key(
            cache.run_text(f"gap4_hs_{bname}", rfa, bpath, [*bargs, hs_flag])
        )
        if (
            exp_k in m_nohs
            or exp_k not in m_hs
            or m_hs[exp_k][6] != "PASS"
            or "HOTSPOT" not in m_hs[exp_k][7].split(";")
        ):
            raise AssertionError(
                f"Gap 4 BamPreFilter high-f hotspot bypass failed on {bname} at {exp_k}: no_hs={m_nohs.get(exp_k)}, hs={m_hs.get(exp_k)}"
            )
        bypass_checked += 1
    if bypass_checked != len(bypass_cases):
        raise AssertionError(
            f"Gap 4 expected {len(bypass_cases)} hotspot bypass cohorts, checked {bypass_checked}"
        )

    # Tracked bounded-horizon XFAIL checks (Findings 2 & 3: XPASS-loud if 0 diffs, FAIL if regressed)
    horizon_xfails = [
        (
            "HG002_1_5M_cross_seam_sv",
            p.giab_ref,
            os.path.join(g4, "hg002", "HG002.chr20.bam"),
            ["-R", "chr20:10000001-11500000", "-f", "0.01", "--compat=off"],
            45,
        ),
        (
            "HG002_MHC_cross_seam_sv",
            p.grch38_ref,
            os.path.join(g4, "hg002", "HG002.GRCh38.2x250.bam"),
            ["-R", "chr6:29900001-30100000", "-f", "0.01", "--compat=off"],
            12,
        ),
        (
            "SEQC2_slice45_seed_horizon",
            p.grch38_ref,
            f"{g4}/seqc2/HCC1395.bam|{g4}/seqc2/HCC1395BL.bam",
            [
                "-c",
                "1",
                "-S",
                "2",
                "-E",
                "3",
                "-g",
                "4",
                "-z",
                "-f",
                "0.01",
                "--fisher",
                "--compat=off",
                slice45_bed,
            ],
            10,
        ),
    ]
    xfail_verified = 0
    for xname, rfa, bspec, xargs, max_sym_diff in horizon_xfails:
        xu = cache.run_text(
            f"xfail_u_{xname}",
            rfa,
            bspec,
            [*xargs, "--tile-size", "50000000"],
            audit=False,
        )
        xt = cache.run_text(
            f"xfail_t_{xname}",
            rfa,
            bspec,
            [*xargs, "--tile-size", "50000"],
            audit=False,
        )
        su = {ln for ln in xu.splitlines() if not ln.startswith("#") and ln.strip()}
        st = {ln for ln in xt.splitlines() if not ln.startswith("#") and ln.strip()}
        sym_d = len(su ^ st)
        if sym_d == 0:
            raise AssertionError(
                f"XPASS on {xname}: bounded-horizon tiling difference resolved; promote from XFAIL to PASS!"
            )
        if sym_d > max_sym_diff:
            raise AssertionError(
                f"Bounded-horizon regression on {xname}: symmetric diff {sym_d} > ceiling {max_sym_diff}"
            )
        xfail_verified += 1

    # Spill == Unspilled (> 100 MiB candidate stream exceeding 8 MiB DEFAULT_VCF_SPILL_BYTES)
    big_smp = "SPILL_" + ("X" * 99990)
    s1a_bed = str(p.root_dir / "harness" / "slices" / "s1a.bed")
    na_20_bam = os.path.join(p.vj_bams, "NA24385_chr_20_20156208_20234556.bam")
    unspilled = cache.run_text(
        "spill_norm",
        p.fa_b37,
        na_20_bam,
        [
            "-N",
            "NORM_SMP",
            "-c",
            "1",
            "-S",
            "2",
            "-E",
            "3",
            "-z",
            "-f",
            "0.001",
            "--compat=off",
            "--vcf-all-alleles",
            s1a_bed,
        ],
    )
    with cache.sem:
        spilled = subprocess.check_output(
            [
                p.vdr_bin,
                "-G",
                p.fa_b37,
                "-b",
                na_20_bam,
                "-N",
                big_smp,
                "-c",
                "1",
                "-S",
                "2",
                "-E",
                "3",
                "-z",
                "-f",
                "0.001",
                "--compat=off",
                "--vcf-all-alleles",
                "-th",
                str(cache.threads_per_job),
                s1a_bed,
            ],
            text=True,
        ).replace(big_smp, "NORM_SMP")
    if unspilled != spilled or len(unspilled.splitlines()) < 1000:
        raise AssertionError("Spill == Unspilled (>100 MiB candidate stream) mismatch")

    with metrics_lock:
        metrics["tiling"] = {
            "strict_pass": strict_passed,
            "tile100k_checked": tile100k_checked,
            "gap4_hotspot_bypass_cohorts": bypass_checked,
            "bounded_horizon_xfail": xfail_verified,
            "spill_lines": len(unspilled.splitlines()),
        }
    print(
        f"  [PASS Tiling & Spill] {strict_passed}/7 strict multi-tile PASS ({tile100k_checked}/4 100k==50k==untiled, {bypass_checked}/{len(bypass_cases)} high-f hotspot bypass), {xfail_verified}/3 bounded-horizon XFAILs pinned, Spill==Unspilled ({len(unspilled.splitlines())} lines)"
    )


# =============================================================================
# Suite 6: Full-Switch Real-Data CompatProfile Ablation (every switch, only_N & loo_N)
# =============================================================================
def _parse_cargo_lock_packages(lock_path: str | Path) -> set[tuple[str, str, str]]:
    with open(lock_path, "r", encoding="utf-8") as fh:
        raw = fh.read()
    pkgs: set[tuple[str, str, str]] = set()
    for blk in raw.split("\n[[package]]\n")[1:]:
        name = ver = csum = ""
        for ln in blk.strip().splitlines():
            if ln.startswith('name = "'):
                name = ln.split('"', 2)[1]
            elif ln.startswith('version = "'):
                ver = ln.split('"', 2)[1]
            elif ln.startswith('checksum = "'):
                csum = ln.split('"', 2)[1]
        if name:
            pkgs.add((name, ver, csum))
    return pkgs


def _write_locked_ablation_cargo_lock(
    root_lock_path: Path, dst_lock_path: str, manifest_path: str, env: dict[str, str]
) -> None:
    shutil.copyfile(root_lock_path, dst_lock_path)
    pinned = _parse_cargo_lock_packages(root_lock_path)
    subprocess.run(
        [
            "cargo",
            "metadata",
            "--offline",
            "--format-version",
            "1",
            "--manifest-path",
            manifest_path,
        ],
        env=env,
        stdout=subprocess.DEVNULL,
        check=True,
    )
    resolved = {
        pkg
        for pkg in _parse_cargo_lock_packages(dst_lock_path)
        if pkg[0] != "ablation_driver"
    }
    drifted = resolved - pinned
    if drifted:
        raise AssertionError(
            f"ablation_driver Cargo.lock drifted from workspace Cargo.lock: {sorted(drifted)}"
        )


# =============================================================================
# Suite 5b: v1.2.0 Modalities 13-17 (fgumi Duplex/Simplex UMI, FFPE, HiFi, ONT/ONT-UL, & STAR/HISAT2 RNA-Seq)
# =============================================================================
def _run_vdr_with_peak_rss_mib(
    cmd: list[str], out_vcf_path: str, sem: threading.Semaphore
) -> float:
    runner_code = (
        "import json, resource, subprocess, sys\n"
        "cmd, out_p = sys.argv[1:-1], sys.argv[-1]\n"
        "with open(out_p, 'w', encoding='utf-8') as out:\n"
        "    res = subprocess.run(cmd, stdout=out, stderr=subprocess.PIPE, text=True)\n"
        "if res.returncode != 0 or 'panicked at' in (res.stderr or ''):\n"
        "    sys.stderr.write(res.stderr or '')\n"
        "    sys.exit(res.returncode or 1)\n"
        "ru = resource.getrusage(resource.RUSAGE_CHILDREN)\n"
        "scale = 1048576.0 if sys.platform == 'darwin' else 1024.0\n"
        "print(json.dumps({'peak_rss_mib': round(ru.ru_maxrss / scale, 2)}))\n"
    )
    with sem:
        meta = subprocess.check_output(
            [sys.executable, "-c", runner_code, *cmd, out_vcf_path], text=True
        )
    return float(json.loads(meta.strip().splitlines()[-1])["peak_rss_mib"])


def _project_r1_se_consensus_bam(src_bam: str, dst_bam: str) -> None:
    """Projects R1 molecules from a paired fgumi consensus BAM onto SE flags (preserving verbatim SEQ/QUAL/CIGAR/MI/RX/cD/NM) to exercise VarDict -t deduplication."""
    raw_sam = subprocess.check_output(
        ["samtools", "view", "-h", "-f", "0x40", src_bam], text=True
    )
    se_lines: list[str] = []
    for ln in raw_sam.splitlines():
        if ln.startswith("@"):
            se_lines.append(ln)
            continue
        cols = ln.split("\t")
        if len(cols) < 11:
            continue
        orig_flag = int(cols[1])
        if orig_flag & (0x4 | 0x100 | 0x200 | 0x400 | 0x800):
            continue
        cols[1] = str(orig_flag & 0x10)
        cols[6] = "*"
        cols[7] = "0"
        cols[8] = "0"
        se_lines.append("\t".join(cols))
    unsorted_bam = dst_bam + ".unsorted.bam"
    subprocess.run(
        ["samtools", "view", "-b", "-o", unsorted_bam, "-"],
        input="\n".join(se_lines) + "\n",
        text=True,
        check=True,
    )
    subprocess.run(["samtools", "sort", "-o", dst_bam, unsorted_bam], check=True)
    os.remove(unsorted_bam)
    subprocess.run(["samtools", "index", dst_bam], check=True)


_I204_PER_BASE_NUMERIC = ("ad", "bd", "ae", "be", "cd", "ce")
_I204_PER_BASE_SEQ = ("ac", "bc")
_I204_CONSENSUS_TAGS = (
    (
        "cD",
        "aD",
        "bD",
        "cE",
        "aE",
        "bE",
        "cM",
        "aM",
        "bM",
        "MI",
        "RX",
        "UG",
        "XV",
        "XW",
    )
    + _I204_PER_BASE_NUMERIC
    + _I204_PER_BASE_SEQ
)


def _i204_revcomp(s: str) -> str:
    return s[::-1].translate(str.maketrans("ACGTacgtN", "TGCAtgcaN"))


def _i204_project_umi_bam(
    src_bam: str,
    dst_stem: str,
    ref_fa: str,
    *,
    pg_lines: list[str] | None = None,
    unrev: bool = False,
    strip_tags: tuple[str, ...] = (),
    hard_clip: tuple[int, int] | None = None,
    slice_tags: bool = False,
    corrupt_mixed: bool = False,
    strip_clipped_tags: tuple[str, ...] = (),
    dup_tag: str | None = None,
    protect_pos: tuple[int, ...] = (),
    asymmetric_overhang: bool = False,
) -> tuple[str, str, int]:
    """Issue #204 projection of a real fgumi consensus BAM into BAM + CRAM (`samtools`).

    - `pg_lines`: replace all `@PG` header lines (reheadered fgumi/fgbio topologies).
    - `unrev`: on `0x10` reads, reverse numeric per-base arrays and reverse-complement `ac`/`bc`
      (un-reversed sequencing order, as `fgumi zipper`/`ZipperBams` emit without `--tags-to-*`).
    - `asymmetric_overhang`: zero `bd` on `!0x10` reads and zero the 5' third of genomic `bd` on
      `0x10` reads (before `unrev` reversal) so duplex balance (`OBP`/`SOB`) at real TP53 sites
      depends directly on `0x10` per-base `@PG` orientation (avoiding `resolve_orientation_counts`
      masking by `FLAG=99` mates).
    - `hard_clip=(lead, trail)`: re-encode pure-`M` reads as `{lead}H{m}M{trail}H` keeping full-length
      per-base tags (supplementary alignments without `bwa mem -Y`); `slice_tags` slices them to SEQ.
    - `corrupt_mixed`: on clipped reads keep `ad` full-length but slice `bd` (mixed lengths).
    - `dup_tag`: append a verbatim duplicate of that aux tag (`SAMv1 §1.5` violation).
    - `protect_pos`: never hard-clip a read whose clipped bases would remove these 1-based loci
      (CRISPR-DS reads *start* at Cas9 cut sites, so clipping would delete the variant itself).
    Returns `(bam, cram, n_transformed_reads)`.
    """
    raw = subprocess.check_output(
        ["samtools", "view", "-h", src_bam], text=True, stderr=subprocess.DEVNULL
    )
    hdr: list[str] = []
    recs: list[str] = []
    n_tx = 0
    for ln in raw.splitlines():
        if ln.startswith("@"):
            if not (ln.startswith("@PG") and pg_lines is not None):
                hdr.append(ln)
            continue
        cols = ln.split("\t")
        flag = int(cols[1])
        tags = [t for t in cols[11:] if t[:2] not in strip_tags]
        clipped = False
        lead = trail = 0
        if hard_clip is not None and not flag & 0x4 and re.fullmatch(r"\d+M", cols[5]):
            lead, trail = hard_clip
            n = len(cols[9])
            pos1 = int(cols[3])
            end1 = pos1 + n - 1
            protected = any(
                pos1 <= q < pos1 + lead or end1 - trail < q <= end1 for q in protect_pos
            )
            if n > lead + trail + 20 and not protected:
                clipped = True
                cols[3] = str(int(cols[3]) + lead)
                cols[5] = f"{lead}H{n - lead - trail}M{trail}H"
                cols[9] = cols[9][lead : n - trail]
                if cols[10] != "*":
                    cols[10] = cols[10][lead : n - trail]
                tags = [
                    t for t in tags if t[:2] not in ("MD", "MC") + strip_clipped_tags
                ]
        out_tags: list[str] = []
        for t in tags:
            key = t[:2]
            if key in _I204_PER_BASE_NUMERIC:
                prefix, _, vals_s = t.partition(",")
                vals = vals_s.split(",") if vals_s else []
                if asymmetric_overhang and key == "bd" and len(vals) >= 9:
                    if flag & 0x10:
                        oh = len(vals) // 3
                        vals[:oh] = ["0"] * oh
                    else:
                        vals = ["0"] * len(vals)
                if clipped and (slice_tags or (corrupt_mixed and key == "bd")):
                    vals = vals[lead : len(vals) - trail]
                if unrev and flag & 0x10:
                    vals.reverse()
                t = f"{prefix},{','.join(vals)}"
            elif key in _I204_PER_BASE_SEQ:
                s = t[5:]
                if clipped and slice_tags:
                    s = s[lead : len(s) - trail]
                if unrev and flag & 0x10:
                    s = _i204_revcomp(s)
                t = f"{key}:Z:{s}"
            out_tags.append(t)
        if dup_tag is not None:
            dup = next((t for t in out_tags if t[:2] == dup_tag), None)
            if dup is not None:
                out_tags.append(dup)
                n_tx += 1
        if clipped or (unrev and flag & 0x10):
            n_tx += 1
        recs.append("\t".join(cols[:11] + out_tags))
    if pg_lines is not None:
        hdr.extend(pg_lines)
    unsorted_bam = dst_stem + ".unsorted.bam"
    dst_bam = dst_stem + ".bam"
    dst_cram = dst_stem + ".cram"
    subprocess.run(
        ["samtools", "view", "--no-PG", "-b", "-o", unsorted_bam, "-"],
        input="\n".join(hdr + recs) + "\n",
        text=True,
        check=True,
    )
    subprocess.run(
        ["samtools", "sort", "--no-PG", "-o", dst_bam, unsorted_bam],
        check=True,
        stderr=subprocess.DEVNULL,
    )
    os.remove(unsorted_bam)
    subprocess.run(["samtools", "index", dst_bam], check=True)
    subprocess.run(
        ["samtools", "view", "--no-PG", "-C", "-T", ref_fa, "-o", dst_cram, dst_bam],
        check=True,
    )
    subprocess.run(["samtools", "index", dst_cram], check=True)
    return dst_bam, dst_cram, n_tx


def _i204_run_capture(
    vdr_bin: str, ref_fa: str, bam: str, args: list[str]
) -> tuple[str, str]:
    """Runs vardictrust directly, returning `(stdout VCF, stderr)` and asserting a clean exit."""
    res = subprocess.run(
        [vdr_bin, "-G", ref_fa, "-b", bam, *args, "-th", "4"],
        capture_output=True,
        text=True,
    )
    if res.returncode != 0 or "panicked" in res.stderr:
        raise AssertionError(
            f"Issue #204 vardictrust run failed on {bam}: rc={res.returncode}, stderr={res.stderr[-2000:]}"
        )
    return res.stdout, res.stderr


def run_issue204_umi_gates(
    p: "Paths", cache: "RunCache", umi_dir: Path, dup_bed: str, spe_bed: str
) -> dict[str, object]:
    """Issue #204 permanent Modality 13 RWD gates (`Switch 42` `consensus_bam_compat`) on real FDA SEQC2
    `SampleA_QGN1.umi.bam` (simplex `cd`/`ce`, no `ac`/`bc`) and clinical duplex *TP53* `SRR6109255`."""
    i204_dir = os.path.join(p.work_tmp, "issue204")
    os.makedirs(i204_dir, exist_ok=True)
    ref = p.grch38_ref
    dup_tumor = str(umi_dir / "SRR6109255.tp53_duplex.bam")
    spe_bam = str(umi_dir / "SampleA_QGN1.umi.bam")
    dup_args = ["-N", "PF1", "--preset", "ctdna", "--orientation-bias", dup_bed]
    spe_args = [
        "-N",
        "SampleA_QGN1",
        "--preset",
        "ctdna",
        "-a",
        "10:0.95",
        "-sp",
        "-t",
        spe_bed,
    ]
    r248q_key = ("chr17", 7674109, "G", "A")

    bwa_rg = "@PG\tID:bwa\tPN:bwa\tVN:0.7.19-r1273\tCL:bwa mem -R '@RG\\tID:A\\tSM:PF1' -v 1 -t 4 -p -K 150000000 -Y GRCh38.d1.vd1.fa -"
    zip_unrev = "@PG\tID:fgumi.1\tPN:fgumi\tVN:0.9.0\tCL:fgumi zipper --deadlock-timeout 600 -i /dev/stdin -u cons.unmapped.bam -r GRCh38.d1.vd1.fa -o cons.mapped.bam\tPP:bwa"
    zip_rev = "@PG\tID:fgumi.1\tPN:fgumi\tVN:0.9.0\tCL:/opt/conda/bin/fgumi --threads 4 zipper -i /dev/stdin -u cons.unmapped.bam --tags-to-reverse Consensus --tags-to-revcomp Consensus -r GRCh38.d1.vd1.fa -o cons.mapped.bam\tPP:bwa"
    filt_r = "@PG\tID:fgumi.2\tPN:fgumi\tVN:0.9.0\tCL:fgumi filter --threads 4 -i cons.mapped.bam -o cons.filt.bam -r GRCh38.d1.vd1.fa --min-reads 2,1,1 --reverse-per-base-tags\tPP:fgumi.1"
    filt_no_r = "@PG\tID:fgumi.2\tPN:fgumi\tVN:0.9.0\tCL:fgumi filter --threads 4 -i cons.mapped.bam -o cons.filt.bam -r GRCh38.d1.vd1.fa --min-reads 2,1,1\tPP:fgumi.1"
    fg_zip = "@PG\tID:fgbio.ZipperBams\tPN:fgbio\tVN:2.3.0\tCL:ZipperBams --input mapped.bam --unmapped cons.unmapped.bam --ref GRCh38.d1.vd1.fa --output zipped.bam\tPP:bwa"
    fg_fcr = "@PG\tID:fgbio.FilterConsensusReads\tPN:fgbio\tVN:2.3.0\tCL:FilterConsensusReads --input zipped.bam --output filt.bam --ref GRCh38.d1.vd1.fa --min-reads 2 1 1\tPP:fgbio.ZipperBams"
    realign = "@PG\tID:fgumi.1\tPN:fgumi\tVN:0.9.0\tCL:fgumi realign -i cons.unmapped.bam -r GRCh38.d1.vd1.fa -o cons.realigned.bam\tPP:bwa"
    # (label, @PG lines, per-base tags physically un-reversed on 0x10 reads)
    topologies = [
        ("t1_bwaR_zip_rev_filter_noR", [bwa_rg, zip_rev, filt_no_r], False),
        ("t2_fgbio_zipper_fcr_noR", [bwa_rg, fg_zip, fg_fcr], True),
        ("t3_reversed_pg_lines_pp", [filt_r, zip_unrev, bwa_rg], False),
        ("t4_fgumi_realign", [bwa_rg, realign], False),
        ("t5_zip_rev_filter_R", [bwa_rg, zip_rev, filt_r], True),
    ]

    def vcf_map(label: str, bam: str, args: list[str], kind: str = "simple") -> dict:
        return _index_vcf_by_key(cache.run_text(label, ref, bam, args, kind=kind))

    # (a) Reheadered @PG topologies: real duplex TP53 with `ac`/`bc` stripped (so orientation rests
    #     100% on `@PG`) + asymmetric 5' single-strand `bd==0` overhangs on `0x10` reads so any
    #     orientation inversion diverges strongly across multiple real TP53 variant sites.
    strip_seq = _I204_PER_BASE_SEQ
    ref_bam, _, _ = _i204_project_umi_bam(
        dup_tumor,
        os.path.join(i204_dir, "dup_ref_noacbc_asym"),
        ref,
        strip_tags=strip_seq,
        asymmetric_overhang=True,
    )
    dup_ref = vcf_map("i204_dup_ref_noacbc_asym", ref_bam, dup_args)
    if r248q_key not in dup_ref or len(dup_ref) < 5:
        raise AssertionError(
            f"Issue #204 duplex reference missing TP53 R248Q or too small: n={len(dup_ref)}"
        )
    for label, pgs, unrev in topologies:
        bam, cram, n_tx = _i204_project_umi_bam(
            dup_tumor,
            os.path.join(i204_dir, f"dup_{label}"),
            ref,
            pg_lines=pgs,
            unrev=unrev,
            strip_tags=strip_seq,
            asymmetric_overhang=True,
        )
        if unrev and n_tx < 100:
            raise AssertionError(
                f"Issue #204 {label}: expected >= 100 un-reversed 0x10 duplex reads, got {n_tx}"
            )
        for fmt, path in (("bam", bam), ("cram", cram)):
            got = vcf_map(f"i204_dup_{label}_{fmt}", path, dup_args)
            if got != dup_ref:
                raise AssertionError(
                    f"Issue #204 (a) duplex {label} {fmt.upper()} != reference: {len(got)} vs {len(dup_ref)} records, "
                    f"differing keys {sorted(k for k in set(got) | set(dup_ref) if got.get(k) != dup_ref.get(k))[:5]}"
                )
    # Non-vacuity control: un-reversed asymmetric-overhang arrays under a genomic header MUST diverge
    # across multiple real TP53 variant sites (not just a single pileup REF row).
    ctl_bam, _, _ = _i204_project_umi_bam(
        dup_tumor,
        os.path.join(i204_dir, "dup_ctl_misoriented"),
        ref,
        pg_lines=[bwa_rg, zip_unrev, filt_r],
        unrev=True,
        strip_tags=strip_seq,
        asymmetric_overhang=True,
    )
    ctl_map = vcf_map("i204_dup_ctl_misoriented", ctl_bam, dup_args)
    ctl_diff = sum(
        1 for k in set(ctl_map) | set(dup_ref) if ctl_map.get(k) != dup_ref.get(k)
    )
    if ctl_diff < 3:
        raise AssertionError(
            f"Issue #204 (a) control: mis-oriented asymmetric-overhang arrays changed only {ctl_diff} variant sites (expected >= 3)"
        )
    # Un-reversed duplex with `ac`/`bc` present (strand voting + `@PG` agreement) vs staged original.
    staged_dup = vcf_map("i204_dup_staged_vcf", dup_tumor, dup_args)
    t2b_bam, t2b_cram, _ = _i204_project_umi_bam(
        dup_tumor,
        os.path.join(i204_dir, "dup_t2b_fgbio_acbc"),
        ref,
        pg_lines=[bwa_rg, fg_zip, fg_fcr],
        unrev=True,
    )
    for fmt, path in (("bam", t2b_bam), ("cram", t2b_cram)):
        if vcf_map(f"i204_dup_t2b_{fmt}", path, dup_args) != staged_dup:
            raise AssertionError(
                f"Issue #204 (a) duplex t2b ({fmt.upper()}, ac/bc present) != staged reference"
            )
    # Real samtools-written CRAM must emit zero spurious SAMv1 §1.5 duplicate-tag warnings.
    _, t1_err = _i204_run_capture(
        p.vdr_bin,
        ref,
        os.path.join(i204_dir, "dup_t1_bwaR_zip_rev_filter_noR.cram"),
        dup_args,
    )
    if "duplicate auxiliary tag" in t1_err:
        raise AssertionError(
            f"Issue #204 spurious duplicate-tag warning on real samtools CRAM: {t1_err[:500]}"
        )

    # Reheadered simplex SampleA_QGN1 (`cd`/`ce`, no `ac`/`bc`): verifies end-to-end reheadered
    # decode, length-validity, and BAM == CRAM no-regression parity across @PG topologies (`cigar/parse.rs`
    # consumes `ad`/`bd`/`ae`/`be`/`ac`/`bc`, while `cd_at`/`ce_at` orientation is locked in `bam_issue204_tests.rs`).
    spe_ref = vcf_map("i204_spe_staged", spe_bam, spe_args, kind="amplicon")
    if len(spe_ref) < 40:
        raise AssertionError(
            f"Issue #204 simplex SampleA_QGN1 reference too small: {len(spe_ref)}"
        )
    spe_rev_reads = 0
    for label, pgs, unrev in topologies:
        if label == "t4_fgumi_realign":
            continue
        bam, cram, n_tx = _i204_project_umi_bam(
            spe_bam,
            os.path.join(i204_dir, f"spe_{label}"),
            ref,
            pg_lines=pgs,
            unrev=unrev,
        )
        spe_rev_reads = max(spe_rev_reads, n_tx)
        for fmt, path in (("bam", bam), ("cram", cram)):
            if (
                vcf_map(f"i204_spe_{label}_{fmt}", path, spe_args, kind="amplicon")
                != spe_ref
            ):
                raise AssertionError(
                    f"Issue #204 (a) simplex SampleA_QGN1 {label} {fmt.upper()} != staged reference"
                )
    if spe_rev_reads < 1000:
        raise AssertionError(
            f"Issue #204 simplex SampleA_QGN1 expected >= 1000 reverse-strand cd/ce reads, got {spe_rev_reads}"
        )

    # (b) Real clinical duplex TP53 outer (lead_h, trail_h) = (5, 3) hard-clipped projection.
    hc = (5, 3)
    prot = (7669304, 7673490, 7674109)
    hc_bam, hc_cram, n_hc = _i204_project_umi_bam(
        dup_tumor, os.path.join(i204_dir, "dup_hc"), ref, hard_clip=hc, protect_pos=prot
    )
    tr_bam, tr_cram, _ = _i204_project_umi_bam(
        dup_tumor,
        os.path.join(i204_dir, "dup_hc_trim"),
        ref,
        hard_clip=hc,
        slice_tags=True,
        protect_pos=prot,
    )
    if n_hc < 1000:
        raise AssertionError(
            f"Issue #204 (b) expected >= 1000 hard-clipped duplex reads, got {n_hc}"
        )
    hc_map = vcf_map("i204_hc_bam", hc_bam, dup_args)
    for lbl, path in (
        ("hc_cram", hc_cram),
        ("trim_bam", tr_bam),
        ("trim_cram", tr_cram),
    ):
        if vcf_map(f"i204_{lbl}", path, dup_args) != hc_map:
            raise AssertionError(
                f"Issue #204 (b) hard-clipped {lbl} != hard-clipped BAM (full_len vs seq_len per-base tags)"
            )
    if r248q_key not in hc_map or hc_map[r248q_key][6] != "PASS":
        raise AssertionError(
            f"Issue #204 (b) TP53 R248Q lost/filtered on hard-clipped projection: {hc_map.get(r248q_key)}"
        )
    cut_args = [
        "-N",
        "PF1",
        "--preset",
        "ctdna",
        "-k",
        "0",
        "-P",
        "0",
        "--vcf-pmean",
        "0",
        "--no-pstd-filter",
        "--orientation-bias",
        dup_bed,
    ]
    for fmt, path in (("bam", hc_bam), ("cram", hc_cram)):
        cut_map = vcf_map(f"i204_hc_cut_{fmt}", path, cut_args)
        for cut_key in (("chr17", 7669304, "A", "T"), ("chr17", 7673490, "A", "T")):
            cc = cut_map.get(cut_key)
            ckv = (
                dict(x.split("=", 1) for x in cc[7].split(";") if "=" in x)
                if cc
                else {}
            )
            if (
                cc is None
                or cc[6] != "PASS"
                or float(ckv["OBP"]) < 0.5
                or float(ckv["SOB"]) > 0.2
            ):
                raise AssertionError(
                    f"Issue #204 (b) hard-clipped {fmt.upper()} duplex cut-site {cut_key} lost duplex balance: {cc}"
                )
    # Corrupted mixed per-base lengths: present_mask == 0 && !duplex_both_strands on every clipped read,
    # i.e. byte-identical to stripping ad/bd/ae/be/ac/bc + scalar aD/bD from exactly those reads.
    bad_bam, bad_cram, _ = _i204_project_umi_bam(
        dup_tumor,
        os.path.join(i204_dir, "dup_hc_mixed"),
        ref,
        hard_clip=hc,
        corrupt_mixed=True,
        protect_pos=prot,
    )
    strip_bam, _, _ = _i204_project_umi_bam(
        dup_tumor,
        os.path.join(i204_dir, "dup_hc_stripped"),
        ref,
        hard_clip=hc,
        protect_pos=prot,
        strip_clipped_tags=_I204_PER_BASE_NUMERIC + _I204_PER_BASE_SEQ + ("aD", "bD"),
    )
    strip_map = vcf_map("i204_hc_stripped", strip_bam, dup_args)
    for fmt, path in (("bam", bad_bam), ("cram", bad_cram)):
        if vcf_map(f"i204_hc_mixed_{fmt}", path, dup_args) != strip_map:
            raise AssertionError(
                f"Issue #204 (b) mixed-length {fmt.upper()} != per-base+scalar-duplex-stripped reference"
            )
    if strip_map == hc_map:
        raise AssertionError(
            "Issue #204 (b) control: invalidating per-base/scalar duplex state did not change calls (vacuous gate)"
        )

    # (c) Real clinical duplicate consensus aux-tag injection (`MI` duplicated on every read).
    dup_bam, dup_cram, n_dup = _i204_project_umi_bam(
        dup_tumor, os.path.join(i204_dir, "dup_mi_twice"), ref, dup_tag="MI"
    )
    nocons_bam, _, _ = _i204_project_umi_bam(
        dup_tumor,
        os.path.join(i204_dir, "dup_nocons"),
        ref,
        strip_tags=_I204_CONSENSUS_TAGS,
    )
    nocons_txt = cache.run_text("i204_nocons", ref, nocons_bam, dup_args)
    nocons_map = _index_vcf_by_key(nocons_txt)
    if n_dup < 1000:
        raise AssertionError(
            f"Issue #204 (c) expected >= 1000 duplicate-MI reads, got {n_dup}"
        )
    for fmt, path in (("bam", dup_bam), ("cram", dup_cram)):
        out, err = _i204_run_capture(p.vdr_bin, ref, path, dup_args)
        warn_lines = [
            ln for ln in err.splitlines() if "duplicate auxiliary tag MI" in ln
        ]
        if (
            len(warn_lines) != 10
            or "further duplicate auxiliary tag warnings suppressed" not in err
        ):
            raise AssertionError(
                f"Issue #204 (c) {fmt.upper()} expected 10 rate-limited MI warnings + suppression notice, got {len(warn_lines)}"
            )
        if _index_vcf_by_key(out) != nocons_map:
            raise AssertionError(
                f"Issue #204 (c) {fmt.upper()} duplicate-MI calls != all-consensus-tags-stripped reference"
            )
    if nocons_map == vcf_map("i204_dup_staged_vcf", dup_tumor, dup_args):
        raise AssertionError(
            "Issue #204 (c) control: stripping consensus tags did not change calls (vacuous gate)"
        )

    print(
        f"  [PASS Issue #204] (a) 5 @PG topologies x BAM/CRAM == reference (duplex asym-overhang {len(dup_ref)} variant sites, control diff {ctl_diff}, "
        f"simplex BAM==CRAM parity {len(spe_ref)} recs / {spe_rev_reads} 0x10 cd/ce reads) | (b) {n_hc} hard-clipped reads, R248Q PASS, mixed-length invalidated | "
        f"(c) {n_dup} duplicate-MI reads -> 10 warnings + full invalidation"
    )
    return {
        "mod13_i204_dup_ref_records": len(dup_ref),
        "mod13_i204_misoriented_control_diff_records": ctl_diff,
        "mod13_i204_spe_ref_records": len(spe_ref),
        "mod13_i204_spe_pg_reliant_rev_reads": spe_rev_reads,
        "mod13_i204_hard_clipped_reads": n_hc,
        "mod13_i204_dup_mi_reads": n_dup,
    }


def run_suite_rnaseq(
    p: Paths,
    cache: RunCache,
    rtg_eval: RtgEvaluator,
    metrics: dict[str, object],
    metrics_lock: threading.Lock,
    *,
    ratchet_cells: dict[str, dict[str, object]] | None = None,
) -> dict[str, object]:
    print(
        "[Modality 17 RNA-Seq] Running GIAB HG002 STAR (GM24385 LCL & GM26105 iPSC) + HISAT2/STAR splice & Switch 46 gates..."
    )
    v120 = p.g4_dir / "v120"
    if not (v120 / ".done").is_file():
        raise AssertionError(f"Missing staged v1.2.0 sentinel: {v120 / '.done'}")
    rnaseq_dir = v120 / "rnaseq"
    rnaseq_eval_bed = str(rnaseq_dir / "rnaseq_eval.bed")
    near_splice_bed = str(rnaseq_dir / "near_splice_eval.bed")
    hg002_truth_src = os.path.join(str(p.g4_dir), "hg002", "truth", "truth.vcf.gz")
    rnaseq_truth_gz = rtg_eval.prepare_germline_truth_gz(
        "mod17_rnaseq_truth", p.giab_ref, hg002_truth_src, rnaseq_eval_bed
    )
    near_truth_gz = rtg_eval.prepare_germline_truth_gz(
        "mod17_near_splice_truth", p.giab_ref, hg002_truth_src, near_splice_bed
    )

    rna_metrics: dict[str, object] = {}
    for smp in ("GM24385", "GM26105"):
        bam_p = str(rnaseq_dir / f"{smp}.star.chr20_slice.bam")
        tiled_txt = cache.run_text(
            f"mod17_{smp}_tiled",
            p.giab_ref,
            bam_p,
            [
                "-N",
                smp,
                "-c",
                "1",
                "-S",
                "2",
                "-E",
                "3",
                "-z",
                "-f",
                "0.10",
                "-r",
                "2",
                "--compat=off",
                "--vcf-all-alleles",
                "--tile-size",
                "20000",
                rnaseq_eval_bed,
            ],
        )
        untiled_txt = cache.run_text(
            f"mod17_{smp}_untiled",
            p.giab_ref,
            bam_p,
            [
                "-N",
                smp,
                "-c",
                "1",
                "-S",
                "2",
                "-E",
                "3",
                "-z",
                "-f",
                "0.10",
                "-r",
                "2",
                "--compat=off",
                "--vcf-all-alleles",
                "--tile-size",
                "50000000",
                rnaseq_eval_bed,
            ],
        )
        t_recs = [ln for ln in tiled_txt.splitlines() if ln and not ln.startswith("#")]
        u_recs = [
            ln for ln in untiled_txt.splitlines() if ln and not ln.startswith("#")
        ]
        if len(t_recs) < 12 or t_recs != u_recs:
            raise AssertionError(
                f"Modality 17 {smp} Tiled == Untiled mismatch: {len(t_recs)} vs {len(u_recs)}"
            )

        pass_gz = cache.run_vcf_gz(
            f"mod17_{smp}_pass",
            p.giab_ref,
            bam_p,
            [
                "-N",
                smp,
                "-c",
                "1",
                "-S",
                "2",
                "-E",
                "3",
                "-z",
                "-f",
                "0.10",
                "-r",
                "2",
                "--compat=off",
                "--vcf-all-alleles",
                "--pass-only",
                rnaseq_eval_bed,
            ],
        )
        all_m, snp_m, _, odir_rna = rtg_eval.run_vcfeval(
            f"mod17_{smp}_eval",
            rnaseq_truth_gz,
            pass_gz,
            rnaseq_eval_bed,
            p.sdf_giab,
            squash_ploidy=True,
        )
        near_m, _, _, _ = rtg_eval.run_vcfeval(
            f"mod17_{smp}_near",
            near_truth_gz,
            pass_gz,
            near_splice_bed,
            p.sdf_giab,
            squash_ploidy=True,
        )
        if (
            all_m[0] < 12
            or all_m[2] > 0
            or all_m[3] < 0.85
            or snp_m is None
            or snp_m[3] < 0.88
        ):
            raise AssertionError(
                f"Modality 17 {smp} rnaseq_eval rtg vcfeval below floor: all={all_m}, snp={snp_m}"
            )
        if near_m[0] < 1 or near_m[1] != 0 or near_m[2] != 0 or near_m[3] < 1.0:
            raise AssertionError(
                f"Modality 17 {smp} near_splice_eval TP preservation failed: {near_m}"
            )
        if ratchet_cells is not None:
            _record_rtg_ratchet_cell(
                p,
                ratchet_cells,
                metrics_lock,
                cell_id=f"rwd_{smp.lower()}_rnaseq_off",
                cohort=f"GIAB_{smp}_STAR_RNAseq",
                mode="rnaseq",
                compat_tier="off",
                rtg_out_dir=odir_rna,
                truth_vcf_gz=rnaseq_truth_gz,
                eval_bed=rnaseq_eval_bed,
                input_files=[bam_p, rnaseq_eval_bed, hg002_truth_src],
            )
        # Gap 3 (Wave-8 Switch 46 & Switch 48 on real GM24385 STAR RNA-Seq):
        # verify continuous PSTD/QSTD (>1.0) vs binary v1.1 and Switch 46 splice-overhang suppression vs vardictjava
        if smp == "GM24385":
            gm_v11_txt = cache.run_text(
                "gap3_gm24385_v11",
                p.giab_ref,
                bam_p,
                [
                    "-N",
                    smp,
                    "-c",
                    "1",
                    "-S",
                    "2",
                    "-E",
                    "3",
                    "-z",
                    "-f",
                    "0.10",
                    "-r",
                    "2",
                    "--compat=v1.1",
                    "--vcf-all-alleles",
                    rnaseq_eval_bed,
                ],
            )
            gm_v11_pstds = {
                dict(x.split("=", 1) for x in ln.split("\t")[7].split(";") if "=" in x)[
                    "PSTD"
                ]
                for ln in gm_v11_txt.splitlines()
                if ln and not ln.startswith("#")
            }
            gm_off_cont = sum(
                1
                for ln in t_recs
                if float(
                    dict(
                        x.split("=", 1)
                        for x in ln.split("\t")[7].split(";")
                        if "=" in x
                    )["PSTD"]
                )
                > 1.0
            )
            if not gm_v11_pstds.issubset({"0", "1"}) or gm_off_cont < 5:
                raise AssertionError(
                    f"Gap 3 GM24385 RNA-Seq Switch 48 continuous PSTD check failed: v11={gm_v11_pstds}, off_cont={gm_off_cont}"
                )
            rna_metrics["gap3_gm24385_cont_pstd"] = gm_off_cont

        # Verify VarDict -i (--splice) emits sample\tchrom\t(intron_start1 - 1)-intron_end1\tcount
        # (1 bp upstream of STAR SJ.out.tab 1-based closed intron_start1) matching BAM CIGAR N junctions!
        sp_txt = cache.run_text(
            f"mod17_{smp}_splice_i",
            p.giab_ref,
            bam_p,
            ["-N", smp, "-R", "chr20:10405000-10460000", "-i"],
            audit=False,
        )
        sp_rows = [ln.split("\t") for ln in sp_txt.splitlines() if ln.strip()]
        sam_view = subprocess.check_output(
            ["samtools", "view", "-F", "0xD04", bam_p, "chr20:10405000-10460000"],
            text=True,
        )
        bam_intron_keys: set[str] = set()
        for sln in sam_view.splitlines():
            sc = sln.split("\t")
            rpos = int(sc[3])
            for n_s, op_ch in CIGAR_RE.findall(sc[5]):
                nv = int(n_s)
                if op_ch in ("M", "D", "=", "X"):
                    rpos += nv
                elif op_ch == "N":
                    # STAR SJ.out.tab intron is [rpos, rpos + nv - 1]; VarDict -i emits (rpos - 1)-(rpos + nv - 1)
                    bam_intron_keys.add(f"{rpos - 1}-{rpos + nv - 1}")
                    rpos += nv
        if len(sp_rows) < 15 or any(
            len(r) != 4
            or r[0] != smp
            or r[1] != "chr20"
            or r[2] not in bam_intron_keys
            or int(r[3]) < 1
            for r in sp_rows
        ):
            raise AssertionError(
                f"Modality 17 {smp} -i (--splice) (intron_start1 - 1)-intron_end1 check failed: rows={len(sp_rows)}"
            )
        rna_metrics[f"mod17_{smp.lower()}_tp"] = all_m[0]
        rna_metrics[f"mod17_{smp.lower()}_f1"] = all_m[3]
        rna_metrics[f"mod17_{smp.lower()}_near_tp"] = near_m[0]
        rna_metrics[f"mod17_{smp.lower()}_splice_rows"] = len(sp_rows)

    # Switch 46 positive + falsification gates across MCF7 HISAT2 (rna_s6a..c) & STAR (Tcov_zero, NPE_tcov, NAP1L1)
    mm_dir = p.g4_dir / "multimodal"
    for s6_tag, s6_bam in (
        ("rna_s6a", str(mm_dir / "rna_s6a.bam")),
        ("rna_s6b", str(mm_dir / "rna_s6b.bam")),
        ("tcov_zero", os.path.join(p.vj_bams, "Tcov_zero_SV_DEL_candidate3.bam")),
    ):
        vj_s6 = cache.run_text(
            f"mod17_{s6_tag}_vj",
            p.fa_hg38,
            s6_bam,
            [
                "-N",
                s6_tag,
                "-R",
                "chr8:90534450-90534650",
                "-f",
                "0.05",
                "--compat=vardictjava",
            ],
            audit=False,
        )
        off_s6 = cache.run_text(
            f"mod17_{s6_tag}_off",
            p.fa_hg38,
            s6_bam,
            [
                "-N",
                s6_tag,
                "-R",
                "chr8:90534450-90534650",
                "-f",
                "0.05",
                "--compat=off",
            ],
            audit=False,
        )
        off_p0_s6 = cache.run_text(
            f"mod17_{s6_tag}_off_p0",
            p.fa_hg38,
            s6_bam,
            [
                "-N",
                s6_tag,
                "-R",
                "chr8:90534450-90534650",
                "-f",
                "0.05",
                "-P",
                "0",
                "--compat=off",
            ],
        )
        vj_pass = [
            ln
            for ln in vj_s6.splitlines()
            if ln.startswith("chr8\t90534538\t") and "\tPASS\t" in ln
        ]
        off_any = [ln for ln in off_s6.splitlines() if ln and not ln.startswith("#")]
        off_p8 = [
            ln
            for ln in off_p0_s6.splitlines()
            if ln.startswith("chr8\t90534538\t") and "\tp8" in ln
        ]
        if len(vj_pass) != 1 or off_any or len(off_p8) != 1:
            raise AssertionError(
                f"Modality 17 {s6_tag} Switch 46 un-anchored overhang artifact check failed: "
                f"vj_pass={len(vj_pass)}, off_any={len(off_any)}, off_p8={len(off_p8)}"
            )

    s6c_vj = cache.run_text(
        "mod17_rna_s6c_vj",
        p.fa_hg38,
        str(mm_dir / "rna_s6c.bam"),
        [
            "-N",
            "rna_s6c",
            "-R",
            "chr8:90596050-90619550",
            "-f",
            "0.05",
            "--compat=vardictjava",
        ],
        audit=False,
    )
    s6c_off = cache.run_text(
        "mod17_rna_s6c_off",
        p.fa_hg38,
        str(mm_dir / "rna_s6c.bam"),
        ["-N", "rna_s6c", "-R", "chr8:90596050-90619550", "-f", "0.05", "--compat=off"],
    )
    s6c_vj_r = [ln for ln in s6c_vj.splitlines() if ln and not ln.startswith("#")]
    s6c_off_r = [ln for ln in s6c_off.splitlines() if ln and not ln.startswith("#")]
    if len(s6c_off_r) < 5 or len(s6c_off_r) >= len(s6c_vj_r):
        raise AssertionError(
            f"Modality 17 rna_s6c Switch 46 check failed: vj={len(s6c_vj_r)} vs off={len(s6c_off_r)}"
        )

    # Falsification: anchored internal exon TPs in NPE_tcov_toVars & NAP1L1.NegativeRRC MUST remain PASS!
    npe_off = cache.run_text(
        "mod17_npe_tcov_off",
        p.grch38_ref,
        os.path.join(p.vj_bams, "NPE_tcov_toVars.bam"),
        [
            "-N",
            "NPE_TCOV",
            "-R",
            "chr7:140380200-140380350",
            "-f",
            "0.05",
            "--compat=off",
        ],
    )
    if not any(
        ln.startswith("chr7\t140380287\t.\tC\tG\t") and "\tPASS\t" in ln
        for ln in npe_off.splitlines()
    ):
        raise AssertionError(
            "Modality 17 NPE_tcov_toVars anchored exon TP chr7:140380287 C>G lost PASS under Switch 46"
        )

    nap_vj = cache.run_text(
        "mod17_nap1l1_vj",
        p.grch38_ref,
        os.path.join(p.vj_bams, "NAP1L1.NegativeRRC.bam"),
        [
            "-N",
            "NAP1L1",
            "-R",
            "chr12:76045000-76050000",
            "-f",
            "0.05",
            "--compat=vardictjava",
        ],
        audit=False,
    )
    nap_off = cache.run_text(
        "mod17_nap1l1_off",
        p.grch38_ref,
        os.path.join(p.vj_bams, "NAP1L1.NegativeRRC.bam"),
        ["-N", "NAP1L1", "-R", "chr12:76045000-76050000", "-f", "0.05", "--compat=off"],
    )
    nap_vj_pass = sum(
        1
        for ln in nap_vj.splitlines()
        if ln and not ln.startswith("#") and ln.split("\t")[6] == "PASS"
    )
    nap_pass = sum(
        1
        for ln in nap_off.splitlines()
        if ln and not ln.startswith("#") and ln.split("\t")[6] == "PASS"
    )
    if nap_pass < 5 or nap_pass != nap_vj_pass:
        raise AssertionError(
            f"Modality 17 NAP1L1 anchored exon PASS preservation failed: off={nap_pass} vs vj={nap_vj_pass}"
        )
    rna_metrics["mod17_nap1l1_pass"] = nap_pass

    with metrics_lock:
        metrics["rnaseq"] = dict(rna_metrics)
    print(
        f"  [PASS Modality 17 RNA-Seq] GM24385({rna_metrics['mod17_gm24385_tp']} TP, F1={rna_metrics['mod17_gm24385_f1']:.4f}, "
        f"near_splice={rna_metrics['mod17_gm24385_near_tp']}/1, -i={rna_metrics['mod17_gm24385_splice_rows']}) | "
        f"GM26105({rna_metrics['mod17_gm26105_tp']} TP, F1={rna_metrics['mod17_gm26105_f1']:.4f}, "
        f"near_splice={rna_metrics['mod17_gm26105_near_tp']}/1, -i={rna_metrics['mod17_gm26105_splice_rows']}) | "
        f"Switch 46(rna_s6a..c & Tcov_zero overhang FPs removed, NPE_tcov & {nap_pass} NAP1L1 anchored TPs PASS)"
    )
    return rna_metrics


def _index_vcf_by_key(vcf_txt: str) -> dict[tuple[str, int, str, str], list[str]]:
    out_map: dict[tuple[str, int, str, str], list[str]] = {}
    for ln in vcf_txt.splitlines():
        if ln and not ln.startswith("#"):
            c = ln.split("\t")
            out_map[(c[0], int(c[1]), c[3], c[4])] = c
    return out_map


def _write_somatic_pass_gz_for_suite(
    work_tmp: str, tag_name: str, src_vcf_txt: str
) -> str:
    som_p = os.path.join(work_tmp, f"{tag_name}_som_pass.vcf")
    with open(som_p, "w", encoding="utf-8") as out:
        for ln in src_vcf_txt.splitlines():
            if ln.startswith("#"):
                out.write(ln + "\n")
            elif ln.strip():
                sp = ln.split("\t")
                if sp[6] == "PASS" and (
                    "STATUS=StrongSomatic" in sp[7] or "STATUS=LikelySomatic" in sp[7]
                ):
                    out.write(ln + "\n")
    subprocess.run(["bgzip", "-f", som_p], check=True)
    subprocess.run(["tabix", "-f", "-p", "vcf", som_p + ".gz"], check=True)
    return som_p + ".gz"


def _verify_v06_somatic_sv_and_switch49_interop(
    p: Paths,
    cache: RunCache,
    tag_prefix: str,
    preset_name: str,
    sv_bam_pair: str,
) -> int:
    ont_dir = p.g4_dir / "v120" / "ont"
    v06_win_bed = str(ont_dir / "hg008_v06_sv_chr20.bed")
    v06_truth_gz = str(ont_dir / "hg008_v06_sv_truth.vcf.gz")
    vdr_sv_gz = cache.run_vcf_gz(
        f"{tag_prefix}_v06_sv",
        p.giab_ref,
        sv_bam_pair,
        [
            "-N",
            "TUMOR|NORMAL",
            "--preset",
            preset_name,
            "--fisher",
            "--vcf-all-alleles",
            v06_win_bed,
        ],
        kind="somatic",
        preset_name=preset_name,
    )
    called_som_svs: list[tuple[str, int, int, str]] = []
    explicit_sub_l_svs = 0
    with gzip.open(vdr_sv_gz, "rt", encoding="utf-8") as fh:
        vdr_sv_lines = [ln.rstrip("\n") for ln in fh]
    for ln in vdr_sv_lines:
        if not ln or ln.startswith("#"):
            continue
        sp = ln.split("\t")
        kv_any = dict(x.split("=", 1) for x in sp[7].split(";") if "=" in x)
        if sp[4].startswith("<") and sp[4] in ("<DEL>", "<DUP>", "<INS>", "<INV>"):
            if abs(int(kv_any.get("SVLEN", "0"))) < 1000:
                raise AssertionError(
                    f"{tag_prefix}: Falsification 6 (< -L SA:Z non-symbolic): symbolic {sp[4]} leaked below -L 1000: {ln}"
                )
        if sp[6] != "PASS" or "Somatic" not in sp[7]:
            continue
        kv = kv_any
        if sp[4].startswith("<"):
            if "SPLITREAD" not in kv or "SPANPAIR" not in kv:
                raise AssertionError(
                    f"{tag_prefix}: Switch 49 missing SPLITREAD/SPANPAIR on paired SV: {ln}"
                )
            called_som_svs.append((sp[0], int(sp[1]), int(kv["END"]), sp[4][1:-1]))
        elif abs(len(sp[4]) - len(sp[3])) >= 50:
            explicit_sub_l_svs += 1
            st = "DEL" if len(sp[3]) > len(sp[4]) else "INS"
            called_som_svs.append((sp[0], int(sp[1]), int(sp[1]) + len(sp[3]) - 1, st))
    if explicit_sub_l_svs < 1:
        raise AssertionError(
            f"{tag_prefix}: Falsification 6 (< -L SA:Z non-symbolic): expected >= 1 explicit ACGT REF/ALT somatic event (50..999 bp, e.g. SV_153 94-bp DEL)"
        )

    # Expected 4 intra-chromosomal somatic SV events in HG008 V0.6 chr20 windows:
    # SV_151 (21980692..22025084 DEL), SV_152/SV_197 (38428244..38429604 INV:DUP),
    # SV_153 (40907684..40907778 DEL), SV_155 (51796494..51797862 DEL), with 0 extra somatic SV FPs.
    expected_v06 = [
        ("chr20", 21980692, 22025084, ("DEL",)),
        ("chr20", 38428244, 38429604, ("INV", "DUP")),
        ("chr20", 40907684, 40907778, ("DEL",)),
        ("chr20", 51796494, 51797862, ("DEL",)),
    ]
    matched_svs = 0
    for tc, ts, te, allowed_types in expected_v06:
        if any(
            cc == tc
            and ctype in allowed_types
            and abs(cs - ts) <= 10
            and abs(ce - te) <= 10
            for cc, cs, ce, ctype in called_som_svs
        ):
            matched_svs += 1
    if matched_svs != 4 or len(called_som_svs) != 4:
        raise AssertionError(
            f"{tag_prefix} V0.6 somatic SV recall/precision check failed: matched={matched_svs}/4, called={called_som_svs}"
        )

    # Switch 49 downstream bcftools concat -a + bcftools norm zero-warning interop with verbatim
    # GIAB HG008 V0.6 inter-chromosomal SV_224 BND (chr6:72018340 G]chr8:44599090]) & SV_196 BND.
    bnd_row = None
    with gzip.open(
        p.root_dir / "fixtures" / "v120" / "v120_real_loci.tsv.gz",
        "rt",
        encoding="utf-8",
    ) as gzf:
        for gln in gzf:
            if gln.startswith("VCF\thg008_v06_bnd_sv224\t"):
                bnd_row = gln.rstrip("\n").split("\t", 2)[2]
                break
    if not bnd_row:
        raise AssertionError(
            "Missing VCF hg008_v06_bnd_sv224 in fixtures/v120/v120_real_loci.tsv.gz"
        )
    bcols = bnd_row.split("\t")[:8]
    declared_info = {
        m.group(1)
        for hln in vdr_sv_lines
        if hln.startswith("##INFO=<ID=")
        for m in [re.match(r"^##INFO=<ID=([^,>]+),", hln)]
        if m
    }
    declared_flt = {
        m.group(1)
        for hln in vdr_sv_lines
        if hln.startswith("##FILTER=<ID=")
        for m in [re.match(r"^##FILTER=<ID=([^,>]+),", hln)]
        if m
    } | {"PASS", "."}
    ext_bnd_vcf = os.path.join(p.work_tmp, f"{tag_prefix}_ext_bnd.vcf")
    with open(ext_bnd_vcf, "w", encoding="utf-8") as out:
        for hln in vdr_sv_lines:
            if hln.startswith("##"):
                out.write(hln + "\n")
            elif hln.startswith("#CHROM\t"):
                out.write('##ALT=<ID=BND,Description="Breakend">\n')
                for flt_id in bcols[6].split(";"):
                    if flt_id and flt_id not in declared_flt:
                        declared_flt.add(flt_id)
                        out.write(f'##FILTER=<ID={flt_id},Description="{flt_id}">\n')
                for ikv in bcols[7].split(";"):
                    ik = ikv.split("=", 1)[0]
                    if ik and ik not in declared_info:
                        declared_info.add(ik)
                        if "=" in ikv:
                            out.write(
                                f'##INFO=<ID={ik},Number=.,Type=String,Description="{ik}">\n'
                            )
                        else:
                            out.write(
                                f'##INFO=<ID={ik},Number=0,Type=Flag,Description="{ik}">\n'
                            )
                out.write(hln + "\n")
                break
        out.write(
            "\t".join(
                [
                    *bcols,
                    "GT:DP:VD:AD:AF:RD:ALD",
                    "0/1:40:18:22,18:0.45:11,11:9,9",
                    "0/0:38:0:38,0:0:19,19:0,0",
                ]
            )
            + "\n"
        )
    subprocess.run(["bgzip", "-f", ext_bnd_vcf], check=True)
    subprocess.run(["tabix", "-f", "-p", "vcf", ext_bnd_vcf + ".gz"], check=True)
    merged_vcf = os.path.join(p.work_tmp, f"{tag_prefix}_merged_sv_bnd.vcf.gz")
    cat_res = subprocess.run(
        [
            "bcftools",
            "concat",
            "-a",
            "-Oz",
            "-o",
            merged_vcf,
            ext_bnd_vcf + ".gz",
            vdr_sv_gz,
        ],
        capture_output=True,
        text=True,
        check=True,
    )
    subprocess.run(["tabix", "-f", "-p", "vcf", merged_vcf], check=True)
    norm_res = subprocess.run(
        ["bcftools", "norm", "--check-ref", "e", "-f", p.giab_ref, merged_vcf],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        check=True,
    )
    if (
        "[W::" in (cat_res.stderr or "")
        or "[W::" in (norm_res.stderr or "")
        or "SV_224" not in norm_res.stdout
    ):
        raise AssertionError(
            f"{tag_prefix} Switch 49 bcftools concat/norm emitted warnings or dropped SV_224: "
            f"concat_err={cat_res.stderr!r}, norm_err={norm_res.stderr!r}"
        )
    if shutil.which("truvari") is not None:
        truv_out = os.path.join(p.work_tmp, f"{tag_prefix}_truvari")
        shutil.rmtree(truv_out, ignore_errors=True)
        truv_res = subprocess.run(
            [
                "truvari",
                "bench",
                "-b",
                v06_truth_gz,
                "-c",
                vdr_sv_gz,
                "-f",
                p.giab_ref,
                "-o",
                truv_out,
            ],
            capture_output=True,
            text=True,
            check=False,
        )
        if truv_res.returncode != 0:
            raise AssertionError(
                f"{tag_prefix} truvari bench exited with code {truv_res.returncode}: {truv_res.stderr!r}"
            )
    return matched_svs


def run_suite_hifi(
    p: Paths,
    cache: RunCache,
    rtg_eval: RtgEvaluator,
    metrics: dict[str, object],
    metrics_lock: threading.Lock,
    *,
    ratchet_cells: dict[str, dict[str, object]] | None = None,
) -> dict[str, object]:
    print(
        "[Modality 15 / HiFi] Verifying HG002, NA12878, HG003, HG002-CMRG, & HG008-T|N PacBio HiFi..."
    )
    hifi_dir = p.g4_dir / "v120" / "hifi"
    hifi_bam = str(hifi_dir / "HG002.hifi.chr20_10_11p5M.bam")
    hifi_bed = str(hifi_dir / "hg002_longread_chr20.bed")
    hifi_eval_bed = str(hifi_dir / "eval.bed")

    # 1. HG002 Revio HiFi 1.5 Mbp: Tiled == Untiled, >=3 concrete indels >50 bp, SA:Z <INV>,
    #    --methylation cis-CpG ASM at chr20:10020969 C>A, and --noise-model >=40% FP cut @ 0 TP loss
    hifi_tiled_txt = cache.run_text(
        "mod15_hifi_tiled",
        p.giab_ref,
        hifi_bam,
        [
            "-N",
            "HG002",
            "--preset",
            "hifi",
            "--vcf-all-alleles",
            "--tile-size",
            "100000",
            hifi_bed,
        ],
    )
    hifi_untiled_txt = cache.run_text(
        "mod15_hifi_untiled",
        p.giab_ref,
        hifi_bam,
        [
            "-N",
            "HG002",
            "--preset",
            "hifi",
            "--vcf-all-alleles",
            "--tile-size",
            "50000000",
            hifi_bed,
        ],
    )
    hifi_tiled_recs = [
        ln for ln in hifi_tiled_txt.splitlines() if ln and not ln.startswith("#")
    ]
    hifi_untiled_recs = [
        ln for ln in hifi_untiled_txt.splitlines() if ln and not ln.startswith("#")
    ]
    if len(hifi_tiled_recs) < 2500 or hifi_tiled_recs != hifi_untiled_recs:
        raise AssertionError(
            f"Modality 15 HiFi 1.5 Mbp Tiled == Untiled mismatch: {len(hifi_tiled_recs)} vs {len(hifi_untiled_recs)}"
        )
    hifi_phased_gts = {"0|1": 0, "1|0": 0, "1|1": 0}
    hifi_unphased_ps_dot = 0
    for ln in hifi_tiled_recs:
        cols = ln.split("\t")
        fvals = dict(zip(cols[8].split(":"), cols[9].split(":")))
        gt_v = fvals["GT"]
        if "|" in gt_v:
            hifi_phased_gts[gt_v] = hifi_phased_gts.get(gt_v, 0) + 1
        elif fvals.get("PS") == ".":
            hifi_unphased_ps_dot += 1
    hifi_phased_total = sum(hifi_phased_gts.values())
    if (
        hifi_phased_total < 2400
        or hifi_phased_gts["0|1"] < 500
        or hifi_phased_gts["1|0"] < 500
        or hifi_phased_gts["1|1"] < 800
        or hifi_unphased_ps_dot < 400
    ):
        raise AssertionError(
            f"Modality 15 (#197) HG002 HiFi phased GT/PS check failed: phased={hifi_phased_gts} "
            f"(total={hifi_phased_total}), unphased_ps_dot={hifi_unphased_ps_dot}"
        )
    hifi_large_indels = sum(
        1
        for ln in hifi_tiled_recs
        for cols in [ln.split("\t")]
        if cols[4] != "."
        and not cols[4].startswith("<")
        and any(abs(len(a) - len(cols[3])) > 50 for a in cols[4].split(","))
    )
    if hifi_large_indels < 3:
        raise AssertionError(
            f"Modality 15 expected >= 3 concrete indels > 50 bp on HiFi, got {hifi_large_indels}"
        )
    if any(
        cols[4].startswith("<")
        and abs(
            int(
                dict(x.split("=", 1) for x in cols[7].split(";") if "=" in x).get(
                    "SVLEN", "0"
                )
            )
        )
        < 1000
        for ln in hifi_tiled_recs
        for cols in [ln.split("\t")]
    ):
        raise AssertionError(
            "Modality 15 Falsification 6: symbolic SV < -L 1000 leaked on HG002 Revio HiFi"
        )
    if not any(
        10807815 <= int(cols[1]) <= 10807820
        and len(cols[3]) == 618
        and len(cols[4]) == 618
        and cols[6] == "PASS"
        and ";SPLITREAD=" in cols[7]
        for ln in hifi_tiled_recs
        for cols in [ln.split("\t")]
    ):
        raise AssertionError(
            "Modality 15 missing explicit 618-bp SA:Z inversion (< -L 1000) near chr20:10807816"
        )

    asm_txt = cache.run_text(
        "mod15_hg002_asm_meth",
        p.giab_ref,
        hifi_bam,
        [
            "-N",
            "HG002",
            "--preset",
            "hifi",
            "--methylation",
            "-R",
            "chr20:10020900-10021050",
        ],
    )
    asm_rec = _index_vcf_by_key(asm_txt).get(("chr20", 10020969, "C", "A"))
    if asm_rec is None or asm_rec[6] != "PASS":
        raise AssertionError(
            f"Modality 15 missing PASS chr20:10020969 C>A ASM locus: {asm_rec}"
        )
    asm_kv = dict(x.split("=", 1) for x in asm_rec[7].split(";") if "=" in x)
    if float(asm_kv.get("DMETH", "0")) > -0.35 or float(asm_kv.get("ERRP", "1")) != 0.0:
        raise AssertionError(
            f"Modality 15 chr20:10020969 C>A expected DMETH <= -0.35 & ERRP=0, got {asm_kv}"
        )
    # Gap 3 (#179/#180/#195): Live BCF2 binary round-trip on real GIAB HG002 HiFi --methylation
    hifi_bcf2 = _verify_bcf2_methylation_roundtrip(
        p.work_tmp, "gap3_hg002_hifi_asm", asm_txt
    )

    hifi_pass_gz = cache.run_vcf_gz(
        "mod15_hifi_pass",
        p.giab_ref,
        hifi_bam,
        [
            "-N",
            "HG002",
            "--preset",
            "hifi",
            "--pass-only",
            "--vcf-all-alleles",
            hifi_bed,
        ],
    )
    hifi_nmoff_gz = cache.run_vcf_gz(
        "mod15_hifi_nmoff_pass",
        p.giab_ref,
        hifi_bam,
        [
            "-N",
            "HG002",
            "--preset",
            "hifi",
            "--noise-model=off",
            "--pass-only",
            "--vcf-all-alleles",
            hifi_bed,
        ],
    )
    hifi_truth_gz = rtg_eval.prepare_germline_truth_gz(
        "mod15_hifi_truth",
        p.giab_ref,
        os.path.join(str(p.g4_dir), "hg002", "truth", "truth.vcf.gz"),
        hifi_eval_bed,
    )
    hifi_gt, hifi_snp, _, odir_hifi = rtg_eval.run_vcfeval(
        "mod15_hifi_gt",
        hifi_truth_gz,
        hifi_pass_gz,
        hifi_eval_bed,
        p.sdf_giab,
        squash_ploidy=False,
    )
    hifi_nmoff_gt, _, _, _ = rtg_eval.run_vcfeval(
        "mod15_hifi_nmoff_gt",
        hifi_truth_gz,
        hifi_nmoff_gz,
        hifi_eval_bed,
        p.sdf_giab,
        squash_ploidy=False,
    )
    hifi_aardvark = _run_aardvark_phase_gate(
        p.work_tmp,
        "mod15_hg002_hifi",
        hifi_truth_gz,
        hifi_pass_gz,
        hifi_eval_bed,
        rtg_out_dir=odir_hifi,
        min_f1=0.96,
        min_prec=0.999,
    )
    if ratchet_cells is not None:
        _record_rtg_ratchet_cell(
            p,
            ratchet_cells,
            metrics_lock,
            cell_id="rwd_hg002_hifi_preset_off",
            cohort="GIAB_HG002_HiFi",
            mode="preset:hifi",
            compat_tier="off",
            rtg_out_dir=odir_hifi,
            truth_vcf_gz=hifi_truth_gz,
            eval_bed=hifi_eval_bed,
            input_files=[
                hifi_bam,
                hifi_eval_bed,
                os.path.join(str(p.g4_dir), "hg002", "truth", "truth.vcf.gz"),
            ],
            phased_tp=int(hifi_aardvark["internal_phased_tp"]),
            aardvark_available=bool(hifi_aardvark["available"]),
        )
    if (
        hifi_gt[0] < 2100
        or hifi_gt[0] < hifi_nmoff_gt[0]
        or hifi_gt[1] > int(hifi_nmoff_gt[1] * 0.60)
        or hifi_gt[3] < 0.96
        or hifi_snp is None
        or hifi_snp[3] < 0.985
    ):
        raise AssertionError(
            f"Modality 15 HG002 HiFi rtg vcfeval / --noise-model check failed: nm={hifi_gt} vs off={hifi_nmoff_gt}, snp={hifi_snp}"
        )

    # 2. HG003 Revio HiFi (chr20:10-10.5M): 0 TP loss & >=25% FP cut under default --noise-model
    hg003_bam = str(hifi_dir / "HG003.hifi.chr20_10_10p5M.bam")
    hg003_bed = str(hifi_dir / "hg003_hifi_chr20.bed")
    hg003_eval_bed = str(hifi_dir / "hg003_eval.bed")
    hg003_truth_gz = rtg_eval.prepare_germline_truth_gz(
        "mod15_hg003_hifi_truth",
        p.giab_ref,
        str(hifi_dir / "hg003_truth.vcf.gz"),
        hg003_eval_bed,
    )
    hg003_nm_gz = cache.run_vcf_gz(
        "mod15_hg003_hifi_pass",
        p.giab_ref,
        hg003_bam,
        [
            "-N",
            "HG003",
            "--preset",
            "hifi",
            "--pass-only",
            "--vcf-all-alleles",
            hg003_bed,
        ],
    )
    hg003_off_gz = cache.run_vcf_gz(
        "mod15_hg003_hifi_nmoff_pass",
        p.giab_ref,
        hg003_bam,
        [
            "-N",
            "HG003",
            "--preset",
            "hifi",
            "--noise-model=off",
            "--pass-only",
            "--vcf-all-alleles",
            hg003_bed,
        ],
    )
    hg003_gt, _, _, odir_h3 = rtg_eval.run_vcfeval(
        "mod15_hg003_hifi_gt",
        hg003_truth_gz,
        hg003_nm_gz,
        hg003_eval_bed,
        p.sdf_giab,
        squash_ploidy=False,
    )
    hg003_off_gt, _, _, _ = rtg_eval.run_vcfeval(
        "mod15_hg003_hifi_off_gt",
        hg003_truth_gz,
        hg003_off_gz,
        hg003_eval_bed,
        p.sdf_giab,
        squash_ploidy=False,
    )
    if ratchet_cells is not None:
        _record_rtg_ratchet_cell(
            p,
            ratchet_cells,
            metrics_lock,
            cell_id="rwd_hg003_hifi_preset_off",
            cohort="GIAB_HG003_HiFi",
            mode="preset:hifi",
            compat_tier="off",
            rtg_out_dir=odir_h3,
            truth_vcf_gz=hg003_truth_gz,
            eval_bed=hg003_eval_bed,
            input_files=[
                hg003_bam,
                hg003_eval_bed,
                str(hifi_dir / "hg003_truth.vcf.gz"),
            ],
        )
    if (
        hg003_gt[0] < 1000
        or hg003_gt[0] < hg003_off_gt[0]
        or hg003_gt[1] > int(hg003_off_gt[1] * 0.75)
    ):
        raise AssertionError(
            f"Modality 15 HG003 HiFi --noise-model check failed: nm={hg003_gt} vs off={hg003_off_gt}"
        )

    # 3. HG002 CMRG HiFi (chr20:45.898-45.913M) & NA12878 Platinum HiFi (s2a/s2b/s2c)
    cmrg_hifi_gz = cache.run_vcf_gz(
        "mod15_hg002_cmrg_hifi",
        p.giab_ref,
        str(hifi_dir / "HG002.hifi.cmrg_chr20_45p898_45p913M.bam"),
        [
            "-N",
            "HG002",
            "--preset",
            "hifi",
            "--pass-only",
            "--vcf-all-alleles",
            str(hifi_dir / "hg002_cmrg_chr20.bed"),
        ],
    )
    cmrg_hifi_truth = rtg_eval.prepare_germline_truth_gz(
        "mod15_hg002_cmrg_hifi_truth",
        p.giab_ref,
        str(hifi_dir / "hg002_cmrg_truth.vcf.gz"),
        str(hifi_dir / "hg002_cmrg_eval.bed"),
    )
    cmrg_hifi_gt, _, _, odir_cmrg_hf = rtg_eval.run_vcfeval(
        "mod15_hg002_cmrg_hifi_gt",
        cmrg_hifi_truth,
        cmrg_hifi_gz,
        str(hifi_dir / "hg002_cmrg_eval.bed"),
        p.sdf_giab,
        squash_ploidy=False,
    )
    if cmrg_hifi_gt[0] < 12 or cmrg_hifi_gt[3] < 0.80 or cmrg_hifi_gt[4] < 0.90:
        raise AssertionError(
            f"Modality 15 HG002 CMRG HiFi concordance below floor: {cmrg_hifi_gt}"
        )
    if ratchet_cells is not None:
        _record_rtg_ratchet_cell(
            p,
            ratchet_cells,
            metrics_lock,
            cell_id="rwd_hg002_cmrg_hifi_preset_off",
            cohort="GIAB_HG002_CMRG_HiFi",
            mode="preset:hifi",
            compat_tier="off",
            rtg_out_dir=odir_cmrg_hf,
            truth_vcf_gz=cmrg_hifi_truth,
            eval_bed=str(hifi_dir / "hg002_cmrg_eval.bed"),
            input_files=[
                str(hifi_dir / "HG002.hifi.cmrg_chr20_45p898_45p913M.bam"),
                str(hifi_dir / "hg002_cmrg_eval.bed"),
                str(hifi_dir / "hg002_cmrg_truth.vcf.gz"),
            ],
        )

    for plat_tag, plat_reg in (
        ("s2a", "chr2:50000001-50200000"),
        ("s2b", "chr17:40000001-40200000"),
        ("s2c", "chrX:15000001-15200000"),
    ):
        plat_txt = cache.run_text(
            f"mod15_platinum_{plat_tag}",
            p.grch38_ref,
            str(p.g4_dir / "multimodal" / f"platinum_{plat_tag}.bam"),
            ["-N", "HG001", "--preset", "hifi", "--vcf-all-alleles", "-R", plat_reg],
        )
        if sum(1 for ln in plat_txt.splitlines() if ln and not ln.startswith("#")) < 50:
            raise AssertionError(
                f"Modality 15 NA12878 platinum_{plat_tag} under --preset hifi emitted < 50 variants"
            )

    # 4. Paired HG008-T|N Revio HiFi: 1.5 Mbp 0-SV specificity + v0.4 truth recall + 4 V0.6 SVs + Switch 49 BND interop
    hg008_hifi_pair = f"{hifi_dir / 'HG008-T.hifi.chr20_10_11p5M.bam'}|{hifi_dir / 'HG008-N.hifi.chr20_10_11p5M.bam'}"
    hg008_hifi_txt = cache.run_text(
        "mod15_hg008_hifi_15m",
        p.giab_ref,
        hg008_hifi_pair,
        [
            "-N",
            "TUMOR|NORMAL",
            "--preset",
            "hifi",
            "--fisher",
            "--vcf-all-alleles",
            str(hifi_dir / "hg008_hifi_chr20.bed"),
        ],
        kind="somatic",
    )
    hg008_hifi_map = _index_vcf_by_key(hg008_hifi_txt)
    h8_false_svs = sum(
        1
        for k, c in hg008_hifi_map.items()
        if k[3].startswith("<") and c[6] == "PASS" and "Somatic" in c[7]
    )
    if (
        h8_false_svs != 0
        or hg008_hifi_map.get(("chr20", 11233604, "T", "C"), [""] * 8)[6] != "PASS"
        or hg008_hifi_map.get(("chr20", 11278708, "A", "AT"), [""] * 8)[6] != "PASS"
    ):
        raise AssertionError(
            f"Modality 15 HG008 HiFi 1.5 Mbp check failed: false_svs={h8_false_svs}"
        )
    hifi_v06_sv_matched = _verify_v06_somatic_sv_and_switch49_interop(
        p,
        cache,
        "mod15_hg008_hifi",
        "hifi",
        f"{hifi_dir / 'HG008-T.hifi.v06_sv_chr20.bam'}|{hifi_dir / 'HG008-N.hifi.v06_sv_chr20.bam'}",
    )

    # 5. Issue #197 Paired Long-Read Somatic HapBias & Phased GT/PS on Real GIAB Haplotagged Alignments (HG002.hifi|HG003.hifi)
    hifi_23_pair_txt = cache.run_text(
        "mod15_i197_hg002_hg003_paired_hapbias",
        p.giab_ref,
        f"{hifi_bam}|{hg003_bam}",
        [
            "-N",
            "T|N",
            "--preset",
            "hifi",
            "-f",
            "0.02",
            "-r",
            "2",
            "--fisher",
            "--vcf-all-alleles",
            "-R",
            "chr20:10000001-10025000",
        ],
        kind="somatic",
    )
    hifi_23_map = _index_vcf_by_key(hifi_23_pair_txt)
    for req_hb_key in (("chr20", 10000319, "TA", "T"), ("chr20", 10001435, "T", "TA")):
        hb_rec = hifi_23_map.get(req_hb_key)
        if (
            hb_rec is None
            or "HapBias" not in hb_rec[6].split(";")
            or "Somatic" not in hb_rec[7]
        ):
            raise AssertionError(
                f"Modality 15 (#197) missing paired HiFi tumor HapBias at {req_hb_key}: {hb_rec}"
            )
    hifi_paired_som_phased = sum(
        1
        for c in hifi_23_map.values()
        if "Somatic" in c[7]
        and "|" in dict(zip(c[8].split(":"), c[9].split(":")))["GT"]
        and dict(zip(c[8].split(":"), c[10].split(":")))
        == {
            **dict(zip(c[8].split(":"), c[10].split(":"))),
            "GT": "0/0",
            "PS": ".",
        }
    )
    if hifi_paired_som_phased < 5:
        raise AssertionError(
            f"Modality 15 (#197) expected >= 5 paired somatic phased tumor GT + normal 0/0 PS=. records on HiFi, got {hifi_paired_som_phased}"
        )

    hifi_res = {
        "mod15_hifi_variants": len(hifi_tiled_recs),
        "mod15_hifi_phased_variants": hifi_phased_total,
        "mod15_hifi_unphased_ps_dot": hifi_unphased_ps_dot,
        "mod15_hifi_paired_hapbias_verified": True,
        "mod15_hifi_bcf2_roundtrip": hifi_bcf2,
        "mod15_hifi_aardvark": hifi_aardvark,
        "mod15_hifi_large_indels": hifi_large_indels,
        "mod15_hifi_gt_tp": hifi_gt[0],
        "mod15_hifi_gt_fp": hifi_gt[1],
        "mod15_hifi_nmoff_fp": hifi_nmoff_gt[1],
        "mod15_hifi_gt_f1": hifi_gt[3],
        "mod15_hg003_gt_tp": hg003_gt[0],
        "mod15_hg003_gt_fp": hg003_gt[1],
        "mod15_cmrg_gt_tp": cmrg_hifi_gt[0],
        "mod15_hg008_v06_sv_recalled": hifi_v06_sv_matched,
    }
    with metrics_lock:
        metrics["hifi"] = hifi_res
    print(
        f"  [PASS HiFi] HG002({hifi_gt[0]} TP, FP {hifi_nmoff_gt[1]}->{hifi_gt[1]}, F1={hifi_gt[3]:.4f}, ASM DMETH={asm_kv['DMETH']}) | "
        f"HG003({hg003_gt[0]} TP, FP {hg003_off_gt[1]}->{hg003_gt[1]}) | CMRG({cmrg_hifi_gt[0]} TP) | "
        f"NA12878(s2a..c) | HG008(0 false SV, {hifi_v06_sv_matched}/4 V0.6 SVs + Switch 49 BND)"
    )
    return hifi_res


def run_suite_ont(
    p: Paths,
    cache: RunCache,
    rtg_eval: RtgEvaluator,
    metrics: dict[str, object],
    metrics_lock: threading.Lock,
    *,
    ratchet_cells: dict[str, dict[str, object]] | None = None,
) -> dict[str, object]:
    print(
        "[Modality 16 / ONT] Verifying HG008-T|N Dorado 5mC+5hmC + V0.6 SVs, HG002 ONT-UL, & HG003 ONT-UL..."
    )
    ont_dir = p.g4_dir / "v120" / "ont"
    ont_pair = f"{ont_dir / 'HG008-T.ont.chr20_10_11p5M.bam'}|{ont_dir / 'HG008-N.ont.chr20_10_11p5M.bam'}"
    ont_som_bed = str(ont_dir / "hg008_ont_chr20.bed")
    ont_v04_eval_bed = str(ont_dir / "hg008_v04_eval.bed")
    ont_ul_bam = str(ont_dir / "HG002.ont_ul.chr20_10_11p5M.bam")
    ont_ul_bed = str(ont_dir / "hg002_ont_ul_chr20.bed")
    ont_ul_eval_bed = str(ont_dir / "hg002_eval.bed")

    # 1. HG008-T|N ONT 1.5 Mbp: bounded RSS, 0 false somatic SVs across 307 hairpins,
    #    >=50% somatic FP reduction under --noise-model with 0 TP loss, CpG-island DMRs, & Tiled == Untiled
    ont_som_out = os.path.join(p.work_tmp, "mod16_hg008_ont_15m.vcf")
    ont_som_rss_mib = _run_vdr_with_peak_rss_mib(
        [
            p.vdr_bin,
            "-G",
            p.giab_ref,
            "-b",
            ont_pair,
            "-N",
            "TUMOR|NORMAL",
            "--preset",
            "ont",
            "--paired-strict",
            "--fisher",
            "--vcf-all-alleles",
            ont_som_bed,
            "-th",
            str(cache.threads_per_job),
        ],
        ont_som_out,
        cache.sem,
    )
    with open(ont_som_out, "r", encoding="utf-8") as fh:
        ont_som_txt = fh.read()
    audit_compat_off_vcf(
        "mod16_hg008_ont_15m",
        ont_som_txt,
        p.giab_ref,
        is_paired=True,
        preset_name="ont",
        noise_mode="filter",
        stats=cache.audit_stats,
    )
    ont_som_nmoff_txt = cache.run_text(
        "mod16_hg008_ont_15m_nmoff",
        p.giab_ref,
        ont_pair,
        [
            "-N",
            "TUMOR|NORMAL",
            "--preset",
            "ont",
            "--noise-model=off",
            "--paired-strict",
            "--fisher",
            "--vcf-all-alleles",
            ont_som_bed,
        ],
        kind="somatic",
    )
    ont_som_map = _index_vcf_by_key(ont_som_txt)
    som_snv_key = ("chr20", 11233604, "T", "C")
    som_ind_key = ("chr20", 11278708, "A", "AT")
    ont_false_som_svs = sum(
        1
        for k, c in ont_som_map.items()
        if k[3].startswith("<") and c[6] == "PASS" and "Somatic" in c[7]
    )
    if (
        ont_som_rss_mib > 1536.0
        or ont_false_som_svs != 0
        or ("chr20", 10302797, "A", "T") not in ont_som_map
        or som_snv_key not in ont_som_map
        or som_ind_key not in ont_som_map
    ):
        raise AssertionError(
            f"Modality 16 HG008 ONT 1.5 Mbp check failed: rss={ont_som_rss_mib} MiB, false_svs={ont_false_som_svs}, n_recs={len(ont_som_map)}"
        )
    for req_som_key in (som_snv_key, som_ind_key):
        rec_c = ont_som_map[req_som_key]
        rec_kv = dict(x.split("=", 1) for x in rec_c[7].split(";") if "=" in x)
        if rec_c[6] != "PASS" or rec_kv.get("STATUS") not in (
            "StrongSomatic",
            "LikelySomatic",
        ):
            raise AssertionError(
                f"Modality 16 HG008 ONT {req_som_key} expected PASS StrongSomatic/LikelySomatic, "
                f"got FILTER={rec_c[6]!r}, STATUS={rec_kv.get('STATUS')!r}"
            )
    # Issue #197: Clean-normal (`VD_N == 0`, `DP_N >= 15`) paired ONT PolymerNoise clonal indel escape
    # on real HG008-T|N (`chr20:11165101 T>TC`, `VD=7, AF=0.2188, MSI=5.000, ERRP=0.008702 >= 0.005`)
    clonal_ont_key = ("chr20", 11165101, "T", "TC")
    if clonal_ont_key not in ont_som_map:
        raise AssertionError(
            f"Modality 16 (#197) missing paired ONT clonal indel {clonal_ont_key}"
        )
    cl_c = ont_som_map[clonal_ont_key]
    cl_kv = dict(x.split("=", 1) for x in cl_c[7].split(";") if "=" in x)
    cl_t_fmt = dict(zip(cl_c[8].split(":"), cl_c[9].split(":")))
    cl_n_fmt = dict(zip(cl_c[8].split(":"), cl_c[10].split(":")))
    if (
        cl_c[6] != "PASS"
        or "PolymerNoise" in cl_c[6].split(";")
        or cl_kv.get("STATUS") != "StrongSomatic"
        or float(cl_kv.get("ERRP", "0")) < 0.005
        or int(cl_t_fmt["VD"]) < 7
        or int(cl_n_fmt["VD"]) != 0
        or int(cl_n_fmt["DP"]) < 15
    ):
        raise AssertionError(
            f"Modality 16 (#197) paired ONT clean-normal PolymerNoise clonal escape failed at {clonal_ont_key}: {cl_c}"
        )

    ont_som_pass_gz = _write_somatic_pass_gz_for_suite(
        p.work_tmp, "mod16_hg008_ont", ont_som_txt
    )
    ont_som_nmoff_gz = _write_somatic_pass_gz_for_suite(
        p.work_tmp, "mod16_hg008_ont_nmoff", ont_som_nmoff_txt
    )
    ont_v04_truth_gz = rtg_eval.prepare_somatic_truth_gz(
        "mod16_hg008_v04_truth",
        p.giab_ref,
        os.path.join(
            str(p.g4_dir),
            "hg008",
            "truth",
            "HG008-T_somatic_smvar_benchmark_v0.4_GRCh38_tumorvariants.vcf.gz",
        ),
        ont_v04_eval_bed,
    )
    ont_som_rtg, ont_som_snp, ont_som_ind, odir_ont_som = rtg_eval.run_vcfeval(
        "mod16_hg008_ont_v04",
        ont_v04_truth_gz,
        ont_som_pass_gz,
        ont_v04_eval_bed,
        p.sdf_giab,
        squash_ploidy=True,
        sample_arg="TUMOR,TUMOR",
    )
    ont_som_off_rtg, _, _, _ = rtg_eval.run_vcfeval(
        "mod16_hg008_ont_v04_nmoff",
        ont_v04_truth_gz,
        ont_som_nmoff_gz,
        ont_v04_eval_bed,
        p.sdf_giab,
        squash_ploidy=True,
        sample_arg="TUMOR,TUMOR",
    )
    if ratchet_cells is not None:
        _record_rtg_ratchet_cell(
            p,
            ratchet_cells,
            metrics_lock,
            cell_id="rwd_hg008_ont_v04_preset_off",
            cohort="GIAB_HG008_ONT_v04",
            mode="preset:ont",
            compat_tier="off",
            rtg_out_dir=odir_ont_som,
            truth_vcf_gz=ont_v04_truth_gz,
            eval_bed=ont_v04_eval_bed,
            input_files=[
                ont_dir / "HG008-T.ont.chr20_10_11p5M.bam",
                ont_dir / "HG008-N.ont.chr20_10_11p5M.bam",
                ont_v04_eval_bed,
                os.path.join(
                    str(p.g4_dir),
                    "hg008",
                    "truth",
                    "HG008-T_somatic_smvar_benchmark_v0.4_GRCh38_tumorvariants.vcf.gz",
                ),
            ],
        )
    if (
        ont_som_rtg[0] < 2
        or ont_som_rtg[0] < ont_som_off_rtg[0]
        or ont_som_rtg[1] > int(ont_som_off_rtg[1] * 0.50)
        or ont_som_snp is None
        or ont_som_snp[0] < 1
        or ont_som_ind is None
        or ont_som_ind[0] < 1
    ):
        raise AssertionError(
            f"Modality 16 HG008 ONT v0.4 rtg vcfeval / --noise-model check failed: nm={ont_som_rtg} vs off={ont_som_off_rtg}"
        )

    dmr_txt = cache.run_text(
        "mod16_hg008_ont_dmr",
        p.giab_ref,
        ont_pair,
        [
            "-N",
            "TUMOR|NORMAL",
            "--preset",
            "ont",
            "--methylation",
            "-p",
            "-R",
            "chr20:10217100-10217450",
        ],
        kind="somatic",
    )
    dmr_deltas = []
    for ln in dmr_txt.splitlines():
        if ln and not ln.startswith("#"):
            sp = ln.split("\t")
            mi = sp[8].split(":").index("METH")
            tm = sp[9].split(":")[mi].split(",")[0]
            nm = sp[10].split(":")[mi].split(",")[0]
            if tm != "." and nm != ".":
                dmr_deltas.append(float(tm) - float(nm))
    dmr_med = sorted(dmr_deltas)[len(dmr_deltas) // 2] if dmr_deltas else 0.0
    if len(dmr_deltas) < 50 or dmr_med < 0.40:
        raise AssertionError(
            f"Modality 16 HG008 ONT CpG-island DMR check failed: n={len(dmr_deltas)}, med={dmr_med:.4f}"
        )
    # Gap 3 (#179/#180/#195): Live BCF2 binary round-trip on real HG008-T|N ONT --methylation (with '.' missing entries)
    ont_dmr_bcf2 = _verify_bcf2_methylation_roundtrip(
        p.work_tmp, "gap3_hg008_ont_dmr", dmr_txt, require_missing_meth=True
    )

    ont_som_tiled = cache.run_text(
        "mod16_hg008_ont_tiled",
        p.giab_ref,
        ont_pair,
        [
            "-N",
            "TUMOR|NORMAL",
            "--preset",
            "ont",
            "--fisher",
            "--tile-size",
            "50000",
            "-R",
            "chr20:10200001-10400000",
        ],
        kind="somatic",
    )
    ont_som_untiled = cache.run_text(
        "mod16_hg008_ont_untiled",
        p.giab_ref,
        ont_pair,
        [
            "-N",
            "TUMOR|NORMAL",
            "--preset",
            "ont",
            "--fisher",
            "--tile-size",
            "50000000",
            "-R",
            "chr20:10200001-10400000",
        ],
        kind="somatic",
    )
    ont_t_recs = [
        ln for ln in ont_som_tiled.splitlines() if ln and not ln.startswith("#")
    ]
    ont_u_recs = [
        ln for ln in ont_som_untiled.splitlines() if ln and not ln.startswith("#")
    ]
    if len(ont_t_recs) < 400 or ont_t_recs != ont_u_recs:
        raise AssertionError(
            f"Modality 16 HG008 ONT Somatic Tiled == Untiled mismatch: {len(ont_t_recs)} vs {len(ont_u_recs)}"
        )

    ont_v06_sv_matched = _verify_v06_somatic_sv_and_switch49_interop(
        p,
        cache,
        "mod16_hg008_ont",
        "ont",
        f"{ont_dir / 'HG008-T.ont.v06_sv_chr20.bam'}|{ont_dir / 'HG008-N.ont.v06_sv_chr20.bam'}",
    )

    # 2. HG002 ONT-UL 1.5 Mbp & HG003 ONT-UL 0.5 Mbp: bounded RSS, Tiled == Untiled, & --noise-model FP cuts @ 0 TP loss
    ont_ul_out = os.path.join(p.work_tmp, "mod16_hg002_ont_ul_15m.vcf")
    ont_ul_rss_mib = _run_vdr_with_peak_rss_mib(
        [
            p.vdr_bin,
            "-G",
            p.giab_ref,
            "-b",
            ont_ul_bam,
            "-N",
            "HG002",
            "--preset",
            "ont",
            "--vcf-all-alleles",
            ont_ul_bed,
            "-th",
            str(cache.threads_per_job),
        ],
        ont_ul_out,
        cache.sem,
    )
    with open(ont_ul_out, "r", encoding="utf-8") as fh:
        ont_ul_txt = fh.read()
    _, ont_ul_all_recs = audit_compat_off_vcf(
        "mod16_hg002_ont_ul_15m",
        ont_ul_txt,
        p.giab_ref,
        preset_name="ont",
        noise_mode="filter",
        stats=cache.audit_stats,
    )
    ont_ul_pass_cnt = sum(1 for ln in ont_ul_all_recs if ln.split("\t")[6] == "PASS")
    ont_ul_phased_gts = {"0|1": 0, "1|0": 0, "1|1": 0}
    ont_ul_unphased_ps_dot = 0
    for ln in ont_ul_all_recs:
        cols = ln.split("\t")
        fvals = dict(zip(cols[8].split(":"), cols[9].split(":")))
        gt_v = fvals["GT"]
        if "|" in gt_v:
            ont_ul_phased_gts[gt_v] = ont_ul_phased_gts.get(gt_v, 0) + 1
        elif fvals.get("PS") == ".":
            ont_ul_unphased_ps_dot += 1
    ont_ul_phased_total = sum(ont_ul_phased_gts.values())
    if (
        ont_ul_rss_mib > 2048.0
        or ont_ul_pass_cnt <= 2500
        or ont_ul_phased_total < 2500
        or ont_ul_phased_gts["0|1"] < 500
        or ont_ul_phased_gts["1|0"] < 500
        or ont_ul_phased_gts["1|1"] < 250
        or ont_ul_unphased_ps_dot < 10000
    ):
        raise AssertionError(
            f"Modality 16 HG002 ONT-UL 1.5 Mbp / #197 phased GT+PS check failed: rss={ont_ul_rss_mib} MiB, "
            f"pass_recs={ont_ul_pass_cnt} (total={len(ont_ul_all_recs)}), phased={ont_ul_phased_gts} "
            f"(total={ont_ul_phased_total}), unphased_ps_dot={ont_ul_unphased_ps_dot}"
        )

    ont_ul_pass_vcf = os.path.join(p.work_tmp, "mod16_hg002_ont_ul_pass.vcf")
    with open(ont_ul_pass_vcf, "w", encoding="utf-8") as out:
        for ln in ont_ul_txt.splitlines():
            if ln.startswith("#"):
                out.write(ln + "\n")
            elif ln.strip() and ln.split("\t")[6] == "PASS":
                out.write(ln + "\n")
    subprocess.run(["bgzip", "-f", ont_ul_pass_vcf], check=True)
    subprocess.run(["tabix", "-f", "-p", "vcf", ont_ul_pass_vcf + ".gz"], check=True)
    ont_ul_off_gz = cache.run_vcf_gz(
        "mod16_hg002_ont_ul_nmoff_pass",
        p.giab_ref,
        ont_ul_bam,
        [
            "-N",
            "HG002",
            "--preset",
            "ont",
            "--noise-model=off",
            "--pass-only",
            "--vcf-all-alleles",
            ont_ul_bed,
        ],
    )
    ont_ul_truth_gz = rtg_eval.prepare_germline_truth_gz(
        "mod16_ont_ul_truth",
        p.giab_ref,
        os.path.join(str(p.g4_dir), "hg002", "truth", "truth.vcf.gz"),
        ont_ul_eval_bed,
    )
    ont_ul_gt, ont_ul_snp, _, odir_ont_ul = rtg_eval.run_vcfeval(
        "mod16_ont_ul_gt",
        ont_ul_truth_gz,
        ont_ul_pass_vcf + ".gz",
        ont_ul_eval_bed,
        p.sdf_giab,
        squash_ploidy=False,
    )
    ont_ul_off_gt, _, _, _ = rtg_eval.run_vcfeval(
        "mod16_ont_ul_off_gt",
        ont_ul_truth_gz,
        ont_ul_off_gz,
        ont_ul_eval_bed,
        p.sdf_giab,
        squash_ploidy=False,
    )
    ont_ul_aardvark = _run_aardvark_phase_gate(
        p.work_tmp,
        "mod16_hg002_ont_ul",
        ont_ul_truth_gz,
        ont_ul_pass_vcf + ".gz",
        ont_ul_eval_bed,
        rtg_out_dir=odir_ont_ul,
        min_f1=0.77,
        min_prec=0.999,
    )
    if ratchet_cells is not None:
        _record_rtg_ratchet_cell(
            p,
            ratchet_cells,
            metrics_lock,
            cell_id="rwd_hg002_ont_ul_preset_off",
            cohort="GIAB_HG002_ONT_UL",
            mode="preset:ont",
            compat_tier="off",
            rtg_out_dir=odir_ont_ul,
            truth_vcf_gz=ont_ul_truth_gz,
            eval_bed=ont_ul_eval_bed,
            input_files=[
                ont_ul_bam,
                ont_ul_eval_bed,
                os.path.join(str(p.g4_dir), "hg002", "truth", "truth.vcf.gz"),
            ],
            phased_tp=int(ont_ul_aardvark["internal_phased_tp"]),
            aardvark_available=bool(ont_ul_aardvark["available"]),
        )
    if (
        ont_ul_gt[0] < 1000
        or ont_ul_gt[0] < ont_ul_off_gt[0]
        or ont_ul_gt[1] > int(ont_ul_off_gt[1] * 0.90)
        or (ont_ul_off_gt[1] - ont_ul_gt[1]) < 1000
        or ont_ul_snp is None
        or ont_ul_snp[0] < 900
    ):
        raise AssertionError(
            f"Modality 16 HG002 ONT-UL rtg vcfeval / --noise-model check failed: nm={ont_ul_gt} vs off={ont_ul_off_gt}, snp={ont_ul_snp}"
        )

    hg003_ul_bam = str(ont_dir / "HG003.ont_ul.chr20_10_10p5M.bam")
    hg003_ul_bed = str(ont_dir / "hg003_ont_ul_chr20.bed")
    hg003_ul_eval_bed = str(ont_dir / "hg003_eval.bed")
    hg003_ul_truth_gz = rtg_eval.prepare_germline_truth_gz(
        "mod16_hg003_ont_ul_truth",
        p.giab_ref,
        str(p.g4_dir / "v120" / "hifi" / "hg003_truth.vcf.gz"),
        hg003_ul_eval_bed,
    )
    hg003_ul_nm_gz = cache.run_vcf_gz(
        "mod16_hg003_ont_ul_pass",
        p.giab_ref,
        hg003_ul_bam,
        [
            "-N",
            "HG003",
            "--preset",
            "ont",
            "--pass-only",
            "--vcf-all-alleles",
            hg003_ul_bed,
        ],
    )
    hg003_ul_off_gz = cache.run_vcf_gz(
        "mod16_hg003_ont_ul_nmoff_pass",
        p.giab_ref,
        hg003_ul_bam,
        [
            "-N",
            "HG003",
            "--preset",
            "ont",
            "--noise-model=off",
            "--pass-only",
            "--vcf-all-alleles",
            hg003_ul_bed,
        ],
    )
    hg003_ul_gt, _, _, odir_h3_ul = rtg_eval.run_vcfeval(
        "mod16_hg003_ont_ul_gt",
        hg003_ul_truth_gz,
        hg003_ul_nm_gz,
        hg003_ul_eval_bed,
        p.sdf_giab,
        squash_ploidy=False,
    )
    hg003_ul_off_gt, _, _, _ = rtg_eval.run_vcfeval(
        "mod16_hg003_ont_ul_off_gt",
        hg003_ul_truth_gz,
        hg003_ul_off_gz,
        hg003_ul_eval_bed,
        p.sdf_giab,
        squash_ploidy=False,
    )
    if ratchet_cells is not None:
        _record_rtg_ratchet_cell(
            p,
            ratchet_cells,
            metrics_lock,
            cell_id="rwd_hg003_ont_ul_preset_off",
            cohort="GIAB_HG003_ONT_UL",
            mode="preset:ont",
            compat_tier="off",
            rtg_out_dir=odir_h3_ul,
            truth_vcf_gz=hg003_ul_truth_gz,
            eval_bed=hg003_ul_eval_bed,
            input_files=[
                hg003_ul_bam,
                hg003_ul_eval_bed,
                str(p.g4_dir / "v120" / "hifi" / "hg003_truth.vcf.gz"),
            ],
        )
    if (
        hg003_ul_gt[0] < 500
        or hg003_ul_gt[0] < hg003_ul_off_gt[0]
        or hg003_ul_gt[1] > int(hg003_ul_off_gt[1] * 0.92)
    ):
        raise AssertionError(
            f"Modality 16 HG003 ONT-UL --noise-model check failed: nm={hg003_ul_gt} vs off={hg003_ul_off_gt}"
        )

    ul_tiled = cache.run_text(
        "mod16_ont_ul_tiled",
        p.giab_ref,
        ont_ul_bam,
        [
            "-N",
            "HG002",
            "--preset",
            "ont",
            "--tile-size",
            "20000",
            "-R",
            "chr20:10060001-10100000",
        ],
    )
    ul_untiled = cache.run_text(
        "mod16_ont_ul_untiled",
        p.giab_ref,
        ont_ul_bam,
        [
            "-N",
            "HG002",
            "--preset",
            "ont",
            "--tile-size",
            "50000000",
            "-R",
            "chr20:10060001-10100000",
        ],
    )
    ul_t_recs = [ln for ln in ul_tiled.splitlines() if ln and not ln.startswith("#")]
    ul_u_recs = [ln for ln in ul_untiled.splitlines() if ln and not ln.startswith("#")]
    if len(ul_t_recs) < 200 or ul_t_recs != ul_u_recs:
        raise AssertionError(
            f"Modality 16 HG002 ONT-UL Tiled == Untiled mismatch: {len(ul_t_recs)} vs {len(ul_u_recs)}"
        )

    # Issue #197 Paired ONT Somatic HapBias on Real GIAB Haplotagged Alignments (HG002.ont_ul|HG003.ont_ul)
    ont_23_pair_txt = cache.run_text(
        "mod16_i197_hg002_hg003_paired_hapbias",
        p.giab_ref,
        f"{ont_ul_bam}|{hg003_ul_bam}",
        [
            "-N",
            "T|N",
            "--preset",
            "ont",
            "-f",
            "0.05",
            "-r",
            "3",
            "--fisher",
            "--vcf-all-alleles",
            "-R",
            "chr20:10000001-10025000",
        ],
        kind="somatic",
    )
    ont_23_map = _index_vcf_by_key(ont_23_pair_txt)
    ont_hb_rec = ont_23_map.get(("chr20", 10009634, "AG", "A"))
    if (
        ont_hb_rec is None
        or "HapBias" not in ont_hb_rec[6].split(";")
        or "STATUS=StrongSomatic;" not in ont_hb_rec[7]
    ):
        raise AssertionError(
            f"Modality 16 (#197) missing paired ONT tumor HapBias at chr20:10009634 AG>A: {ont_hb_rec}"
        )

    ont_res = {
        "mod16_ont_som_rss_mib": ont_som_rss_mib,
        "mod16_ont_som_rtg_tp": ont_som_rtg[0],
        "mod16_ont_som_rtg_fp": ont_som_rtg[1],
        "mod16_ont_som_nmoff_fp": ont_som_off_rtg[1],
        "mod16_ont_som_clonal_escape_verified": True,
        "mod16_ont_paired_hapbias_verified": True,
        "mod16_ont_dmr_median_delta": round(dmr_med, 4),
        "mod16_ont_dmr_bcf2_roundtrip": ont_dmr_bcf2,
        "mod16_ont_ul_aardvark": ont_ul_aardvark,
        "mod16_ont_v06_sv_recalled": ont_v06_sv_matched,
        "mod16_ont_ul_rss_mib": ont_ul_rss_mib,
        "mod16_ont_ul_variants": len(ont_ul_all_recs),
        "mod16_ont_ul_phased_variants": ont_ul_phased_total,
        "mod16_ont_ul_unphased_ps_dot": ont_ul_unphased_ps_dot,
        "mod16_ont_ul_pass_variants": ont_ul_pass_cnt,
        "mod16_ont_ul_gt_tp": ont_ul_gt[0],
        "mod16_ont_ul_gt_fp": ont_ul_gt[1],
        "mod16_ont_ul_nmoff_fp": ont_ul_off_gt[1],
        "mod16_hg003_ont_ul_gt_tp": hg003_ul_gt[0],
        "mod16_hg003_ont_ul_gt_fp": hg003_ul_gt[1],
    }
    with metrics_lock:
        metrics["ont"] = ont_res
    print(
        f"  [PASS ONT] HG008({ont_som_rtg[0]} TP, FP {ont_som_off_rtg[1]}->{ont_som_rtg[1]}, 0 false SV, {ont_v06_sv_matched}/4 V0.6 SVs, DMR +{dmr_med:.3f}) | "
        f"HG002-UL({ont_ul_gt[0]} TP, FP {ont_ul_off_gt[1]}->{ont_ul_gt[1]}) | HG003-UL({hg003_ul_gt[0]} TP, FP {hg003_ul_off_gt[1]}->{hg003_ul_gt[1]})"
    )
    return ont_res


def run_suite_v120(
    p: Paths,
    cache: RunCache,
    rtg_eval: RtgEvaluator,
    metrics: dict[str, object],
    metrics_lock: threading.Lock,
    *,
    ratchet_cells: dict[str, dict[str, object]] | None = None,
) -> None:
    print(
        "[v1.2.0 Modalities 13-17] Running fgumi UMI, SEQC2 24h FFPE, GIAB HiFi, GIAB ONT/ONT-UL, and STAR/HISAT2 RNA-Seq gates..."
    )
    v120 = p.g4_dir / "v120"
    if not (v120 / ".done").is_file():
        raise AssertionError(f"Missing staged v1.2.0 sentinel: {v120 / '.done'}")

    # -------------------------------------------------------------------------
    # Modality 13 (umi — Fulcrum fgumi 0.9.0 Duplex & Simplex Consensus Interop)
    # -------------------------------------------------------------------------
    umi_dir = v120 / "umi"
    dup_tumor = str(umi_dir / "SRR6109255.tp53_duplex.bam")
    dup_normal = str(umi_dir / "SRR6109262.tp53_duplex.bam")
    dup_pair = f"{dup_tumor}|{dup_normal}"
    dup_bed = str(umi_dir / "tp53_duplex.bed")

    dup_s42_txt = cache.run_text(
        "mod13_duplex_som_s42",
        p.grch38_ref,
        dup_pair,
        [
            "-N",
            "PF1|B7",
            "--preset",
            "ctdna",
            "--orientation-bias",
            "--fisher",
            dup_bed,
        ],
        kind="somatic",
    )
    dup_vj_txt = cache.run_text(
        "mod13_duplex_som_vj",
        p.grch38_ref,
        dup_pair,
        [
            "-N",
            "PF1|B7",
            "--compat=vardictjava",
            "-c",
            "1",
            "-S",
            "2",
            "-E",
            "3",
            "-g",
            "4",
            "-f",
            "0.002",
            "-r",
            "3",
            "-q",
            "25",
            "--vcf-af",
            "0.002",
            "--vcf-min-depth",
            "100",
            "--vcf-min-vd",
            "4",
            "--vcf-qmean",
            "25",
            "--fisher",
            dup_bed,
        ],
        kind="somatic",
        audit=False,
    )

    s42_dup_map = _index_vcf_by_key(dup_s42_txt)
    vj_dup_map = _index_vcf_by_key(dup_vj_txt)
    r248q_key = ("chr17", 7674109, "G", "A")
    if r248q_key not in s42_dup_map or r248q_key not in vj_dup_map:
        raise AssertionError(
            "Modality 13: missing TP53 R248Q chr17:7674109 G>A in duplex somatic VCF"
        )
    c_s42 = s42_dup_map[r248q_key]
    c_vj = vj_dup_map[r248q_key]
    kv_s42 = dict(x.split("=", 1) for x in c_s42[7].split(";") if "=" in x)
    fmt_s42 = dict(zip(c_s42[8].split(":"), c_s42[9].split(":")))
    fmt_vj = dict(zip(c_vj[8].split(":"), c_vj[9].split(":")))
    vd_r248q_s42 = int(fmt_s42["VD"])
    vd_r248q_vj = int(fmt_vj["VD"])
    nm_r248q_s42 = float(fmt_s42["NM"])
    nm_r248q_vj = float(fmt_vj["NM"])
    if (
        c_s42[6] != "PASS"
        or kv_s42.get("STATUS") not in ("StrongSomatic", "LikelySomatic")
        or vd_r248q_s42 <= vd_r248q_vj
        or nm_r248q_s42 >= nm_r248q_vj
        or float(kv_s42["OBP"]) < 0.5
        or float(kv_s42["SOB"]) > 0.05
    ):
        raise AssertionError(
            f"Modality 13 TP53 R248Q Switch 42 check failed: flt={c_s42[6]}, status={kv_s42.get('STATUS')}, "
            f"VD={vd_r248q_s42} vs {vd_r248q_vj}, NM={nm_r248q_s42} vs {nm_r248q_vj}, OBP={kv_s42.get('OBP')}, SOB={kv_s42.get('SOB')}"
        )
    strong_som_tp53 = sum(
        1
        for cols in s42_dup_map.values()
        if cols[6] == "PASS" and "STATUS=StrongSomatic" in cols[7]
    )
    if strong_som_tp53 < 2:
        raise AssertionError(
            f"Modality 13 expected >= 2 PASS StrongSomatic TP53 calls, got {strong_som_tp53}"
        )

    # Compare staged uncollapsed .tp53_raw.bam vs fgumi .tp53_duplex.bam consensus error suppression
    raw_dup_pair = (
        f"{umi_dir / 'SRR6109255.tp53_raw.bam'}|{umi_dir / 'SRR6109262.tp53_raw.bam'}"
    )
    dup_raw_txt = cache.run_text(
        "mod13_duplex_raw_som",
        p.grch38_ref,
        raw_dup_pair,
        [
            "-N",
            "PF1|B7",
            "--preset",
            "ctdna",
            "--orientation-bias",
            "--fisher",
            dup_bed,
        ],
        kind="somatic",
    )
    raw_dup_map = _index_vcf_by_key(dup_raw_txt)
    raw_som_pass = sum(
        1
        for cols in raw_dup_map.values()
        if cols[6] == "PASS"
        and ("STATUS=StrongSomatic" in cols[7] or "STATUS=LikelySomatic" in cols[7])
    )
    dup_som_pass = sum(
        1
        for cols in s42_dup_map.values()
        if cols[6] == "PASS"
        and ("STATUS=StrongSomatic" in cols[7] or "STATUS=LikelySomatic" in cols[7])
    )
    # Switch #63 already suppresses 102/111 recurrent T_AF<=N_AF raw somatic FPs (111->9),
    # so assert >=5x total-call suppression (11 vs 441 = 40x) and strict duplex somatic cleanliness (5 < 9).
    if len(s42_dup_map) * 5 >= len(raw_dup_map) or dup_som_pass >= raw_som_pass:
        raise AssertionError(
            f"Modality 13 duplex consensus error suppression check failed: duplex={len(s42_dup_map)} ({dup_som_pass} som PASS) "
            f"vs raw={len(raw_dup_map)} ({raw_som_pass} som PASS)"
        )

    # Low-VAF cut-site duplex loci chr17:7669304 A>T & chr17:7673490 A>T: balanced F1R2/F2R1 via duplex_cnt (NOT false-filtered by OrientationBias!)
    dup_cut_txt = cache.run_text(
        "mod13_duplex_cut_ob",
        p.grch38_ref,
        dup_tumor,
        [
            "-N",
            "PF1",
            "--preset",
            "ctdna",
            "-k",
            "0",
            "-P",
            "0",
            "--vcf-pmean",
            "0",
            "--no-pstd-filter",
            "--orientation-bias",
            dup_bed,
        ],
    )
    cut_map = _index_vcf_by_key(dup_cut_txt)
    for cut_key in (("chr17", 7669304, "A", "T"), ("chr17", 7673490, "A", "T")):
        if cut_key not in cut_map:
            raise AssertionError(f"Modality 13 missing duplex cut-site locus {cut_key}")
        cc = cut_map[cut_key]
        ckv = dict(x.split("=", 1) for x in cc[7].split(";") if "=" in x)
        if (
            cc[6] != "PASS"
            or "OrientationBias" in cc[6]
            or float(ckv["OBP"]) < 0.5
            or float(ckv["SOB"]) > 0.2
        ):
            raise AssertionError(
                f"Modality 13 duplex cut-site {cut_key} unexpectedly biased/filtered: flt={cc[6]}, OBP={ckv.get('OBP')}, SOB={ckv.get('SOB')}"
            )

    # Simplex QIAseq SPE: SampleA_QGN1, SampleB_QGN1, SampleAC5_QGN1 (--preset ctdna -a 10:0.95 -sp -t)
    spe_bed = str(umi_dir / "qiaseq_spe_grch38.amp8.bed")
    spe_samples = ("SampleA_QGN1", "SampleB_QGN1", "SampleAC5_QGN1")
    spe_mi_rescued_total = 0
    spe_raw_suppressed_total = 0
    for smp_name in spe_samples:
        umi_bam = str(umi_dir / f"{smp_name}.umi.bam")
        raw_bam = str(umi_dir / f"{smp_name}.raw.bam")
        # 1) Direct staged consensus BAM vs staged .raw.bam execution + Universal Auditor
        direct_umi_txt = cache.run_text(
            f"mod13_spe_direct_{smp_name}",
            p.grch38_ref,
            umi_bam,
            [
                "-N",
                smp_name,
                "--preset",
                "ctdna",
                "-a",
                "10:0.95",
                "-sp",
                "-t",
                spe_bed,
            ],
            kind="amplicon",
        )
        direct_raw_txt = cache.run_text(
            f"mod13_spe_raw_{smp_name}",
            p.grch38_ref,
            raw_bam,
            [
                "-N",
                smp_name,
                "--preset",
                "ctdna",
                "-a",
                "10:0.95",
                "-sp",
                "-t",
                spe_bed,
            ],
            kind="amplicon",
        )
        direct_umi_map = _index_vcf_by_key(direct_umi_txt)
        direct_raw_map = _index_vcf_by_key(direct_raw_txt)
        direct_umi_pass = sum(1 for c in direct_umi_map.values() if c[6] == "PASS")
        if (
            len(direct_umi_map) < 40
            or direct_umi_pass < 40
            or len(direct_umi_map) >= len(direct_raw_map)
        ):
            raise AssertionError(
                f"Modality 13 {smp_name} direct .umi.bam vs .raw.bam check failed: "
                f"umi={len(direct_umi_map)} ({direct_umi_pass} PASS) vs raw={len(direct_raw_map)}"
            )
        spe_raw_suppressed_total += len(direct_raw_map) - len(direct_umi_map)
        # 2) SE R1 consensus projection exercising -t MI-keyed molecular family retention vs Switch 42=false coordinate collapse
        se_bam = os.path.join(p.work_tmp, f"{smp_name}.r1_se.bam")
        _project_r1_se_consensus_bam(umi_bam, se_bam)
        se_s42_txt = cache.run_text(
            f"mod13_spe_se_s42_{smp_name}",
            p.grch38_ref,
            se_bam,
            [
                "-N",
                smp_name,
                "--preset",
                "ctdna",
                "-a",
                "10:0.95",
                "-sp",
                "-t",
                spe_bed,
            ],
            kind="amplicon",
        )
        se_vj_txt = cache.run_text(
            f"mod13_spe_se_vj_{smp_name}",
            p.grch38_ref,
            se_bam,
            [
                "-N",
                smp_name,
                "--compat=vardictjava",
                "-f",
                "0.002",
                "-r",
                "3",
                "-q",
                "25",
                "-a",
                "10:0.95",
                "-sp",
                "-t",
                spe_bed,
            ],
            kind="amplicon",
            audit=False,
        )
        m_s42 = _index_vcf_by_key(se_s42_txt)
        m_vj = _index_vcf_by_key(se_vj_txt)
        sum_vd_s42 = sum(
            int(dict(zip(c[8].split(":"), c[9].split(":")))["VD"])
            for c in m_s42.values()
        )
        sum_vd_vj = sum(
            int(dict(zip(c[8].split(":"), c[9].split(":")))["VD"])
            for c in m_vj.values()
        )
        rescued_here = sum(
            1
            for k, c in m_s42.items()
            if int(dict(zip(c[8].split(":"), c[9].split(":")))["VD"])
            > (
                int(dict(zip(m_vj[k][8].split(":"), m_vj[k][9].split(":")))["VD"])
                if k in m_vj
                else 0
            )
        )
        if sum_vd_s42 <= sum_vd_vj or rescued_here < 1:
            raise AssertionError(
                f"Modality 13 {smp_name} MI-keyed -t retention failed: sum_vd_s42={sum_vd_s42} vs sum_vd_vj={sum_vd_vj}, rescued={rescued_here}"
            )
        spe_mi_rescued_total += rescued_here

    # Issue #204: permanent Switch 42 @PG PP-chain orientation, hard-clip slicing & SAMv1 §1.5 gates.
    i204_metrics = run_issue204_umi_gates(p, cache, umi_dir, dup_bed, spe_bed)

    # -------------------------------------------------------------------------
    # Modality 14 (ffpe — FDA SEQC2 24h Formalin-Fixed HCC1395 WES & PRJNA730887)
    # -------------------------------------------------------------------------
    ffpe_dir = v120 / "ffpe"
    ffpe_pair = f"{ffpe_dir / 'FFX_IL_T_24h_1.slice.bam'}|{ffpe_dir / 'FFX_IL_N_24h_2.slice.bam'}"
    ffpe_bed = str(ffpe_dir / "slices.bed")
    ffpe_eval_bed = str(ffpe_dir / "eval.bed")

    ffpe_ob_gz = cache.run_vcf_gz(
        "mod14_ffpe_ob",
        p.grch38_ref,
        ffpe_pair,
        [
            "-N",
            "FFX_T|FFX_N",
            "--preset",
            "wes",
            "--vcf-min-vd",
            "3",
            "--orientation-bias",
            "--fisher",
            ffpe_bed,
        ],
        kind="somatic",
    )
    ffpe_ann_gz = cache.run_vcf_gz(
        "mod14_ffpe_ann",
        p.grch38_ref,
        ffpe_pair,
        [
            "-N",
            "FFX_T|FFX_N",
            "--preset",
            "wes",
            "--vcf-min-vd",
            "3",
            "--orientation-bias=annotate",
            "--fisher",
            ffpe_bed,
        ],
        kind="somatic",
    )
    with gzip.open(ffpe_ob_gz, "rt", encoding="utf-8") as fh:
        ffpe_ob_raw_txt = fh.read()
    with gzip.open(ffpe_ann_gz, "rt", encoding="utf-8") as fh:
        ffpe_ann_raw_txt = fh.read()
    ffpe_ob_map = _index_vcf_by_key(ffpe_ob_raw_txt)
    ffpe_ann_map = _index_vcf_by_key(ffpe_ann_raw_txt)

    ffpe_art_key = ("chr12", 6983641, "G", "A")
    ffpe_true_key = ("chr12", 7081700, "C", "T")
    if ffpe_art_key not in ffpe_ob_map or ffpe_art_key not in ffpe_ann_map:
        raise AssertionError(
            "Modality 14 missing FFPE artifact locus chr12:6983641 G>A"
        )
    if ffpe_true_key not in ffpe_ob_map or ffpe_true_key not in ffpe_ann_map:
        raise AssertionError("Modality 14 missing true somatic locus chr12:7081700 C>T")
    if (
        ffpe_ob_map[ffpe_art_key][6] != "OrientationBias"
        or ffpe_ann_map[ffpe_art_key][6] != "PASS"
    ):
        raise AssertionError(
            f"Modality 14 chr12:6983641 G>A filter mismatch: ob={ffpe_ob_map[ffpe_art_key][6]} vs ann={ffpe_ann_map[ffpe_art_key][6]}"
        )
    if (
        ffpe_ob_map[ffpe_true_key][6] != "PASS"
        or ffpe_ann_map[ffpe_true_key][6] != "PASS"
    ):
        raise AssertionError(
            f"Modality 14 true somatic chr12:7081700 C>T must stay PASS: ob={ffpe_ob_map[ffpe_true_key][6]}, ann={ffpe_ann_map[ffpe_true_key][6]}"
        )
    ffpe_ob_flagged = sum(
        1 for c in ffpe_ob_map.values() if "OrientationBias" in c[6].split(";")
    )
    if ffpe_ob_flagged < 5:
        raise AssertionError(
            f"Modality 14 expected >= 5 OrientationBias-flagged records, got {ffpe_ob_flagged}"
        )

    # Exercise staged SampleB_FFPE_ILM_24h.bam (SRR15202213 24h FFPE Illumina Oncopanel)
    ffpe_sampleb_bam = str(ffpe_dir / "SampleB_FFPE_ILM_24h.bam")
    sb_reg = "chr6:41941000-41941500"
    _ = cache.run_text(
        "mod14_sampleb_ffpe_def_ob",
        p.grch38_ref,
        ffpe_sampleb_bam,
        ["-N", "SampleB_FFPE", "--preset", "wes", "--orientation-bias", "-R", sb_reg],
    )
    sb_ob_txt = cache.run_text(
        "mod14_sampleb_ffpe_ob05",
        p.grch38_ref,
        ffpe_sampleb_bam,
        [
            "-N",
            "SampleB_FFPE",
            "--preset",
            "wes",
            "--orientation-bias=0.10:0.80:0.05",
            "-R",
            sb_reg,
        ],
    )
    sb_ann_txt = cache.run_text(
        "mod14_sampleb_ffpe_ann",
        p.grch38_ref,
        ffpe_sampleb_bam,
        [
            "-N",
            "SampleB_FFPE",
            "--preset",
            "wes",
            "--orientation-bias=annotate",
            "-R",
            sb_reg,
        ],
    )
    sb_ob_map = _index_vcf_by_key(sb_ob_txt)
    sb_ann_map = _index_vcf_by_key(sb_ann_txt)
    sb_art_key = ("chr6", 41941262, "G", "A")
    if (
        sb_art_key not in sb_ob_map
        or sb_art_key not in sb_ann_map
        or sb_ob_map[sb_art_key][6] != "OrientationBias"
        or sb_ann_map[sb_art_key][6] != "PASS"
    ):
        raise AssertionError(
            f"Modality 14 SampleB_FFPE_ILM_24h chr6:41941262 G>A check failed: "
            f"ob={sb_ob_map.get(sb_art_key)}, ann={sb_ann_map.get(sb_art_key)}"
        )

    # rtg vcfeval on FFX_IL_T_24h_1|FFX_IL_N_24h_2 against SEQC2 somatic truth restricted to staged ffpe/eval.bed
    ffpe_truth_gz = rtg_eval.prepare_somatic_truth_gz(
        "mod14_ffpe_truth",
        p.grch38_ref,
        os.path.join(str(p.g4_dir), "seqc2", "truth", "truth.vcf.gz"),
        ffpe_eval_bed,
    )

    def _write_somatic_pass_gz(tag_name: str, src_vcf_txt: str) -> str:
        som_p = os.path.join(p.work_tmp, f"{tag_name}_som_pass.vcf")
        with open(som_p, "w", encoding="utf-8") as out:
            for ln in src_vcf_txt.splitlines():
                if ln.startswith("#"):
                    out.write(ln + "\n")
                elif ln.strip():
                    sp = ln.split("\t")
                    if sp[6] == "PASS" and (
                        "STATUS=StrongSomatic" in sp[7]
                        or "STATUS=LikelySomatic" in sp[7]
                    ):
                        out.write(ln + "\n")
        subprocess.run(["bgzip", "-f", som_p], check=True)
        subprocess.run(["tabix", "-f", "-p", "vcf", som_p + ".gz"], check=True)
        return som_p + ".gz"

    ffpe_ob_som_gz = _write_somatic_pass_gz("mod14_ffpe_ob", ffpe_ob_raw_txt)
    ffpe_ann_som_gz = _write_somatic_pass_gz("mod14_ffpe_ann", ffpe_ann_raw_txt)
    ffpe_rtg_ob, _, _, _ = rtg_eval.run_vcfeval(
        "mod14_ffpe_ob",
        ffpe_truth_gz,
        ffpe_ob_som_gz,
        ffpe_eval_bed,
        p.sdf_d1vd1,
        squash_ploidy=True,
        sample_arg="TUMOR,FFX_T",
    )
    ffpe_rtg_ann, _, _, _ = rtg_eval.run_vcfeval(
        "mod14_ffpe_ann",
        ffpe_truth_gz,
        ffpe_ann_som_gz,
        ffpe_eval_bed,
        p.sdf_d1vd1,
        squash_ploidy=True,
        sample_arg="TUMOR,FFX_T",
    )
    prec_ob = ffpe_rtg_ob[0] / max(1, ffpe_rtg_ob[0] + ffpe_rtg_ob[1])
    prec_ann = ffpe_rtg_ann[0] / max(1, ffpe_rtg_ann[0] + ffpe_rtg_ann[1])
    if (
        ffpe_rtg_ob[0] < 40
        or ffpe_rtg_ob[0] != ffpe_rtg_ann[0]
        or ffpe_rtg_ob[1] >= ffpe_rtg_ann[1]
        or prec_ob < prec_ann
    ):
        raise AssertionError(
            f"Modality 14 FFPE rtg vcfeval check failed: ob={ffpe_rtg_ob} (prec={prec_ob:.4f}) "
            f"vs no_ob={ffpe_rtg_ann} (prec={prec_ann:.4f})"
        )

    hifi_metrics = run_suite_hifi(
        p, cache, rtg_eval, metrics, metrics_lock, ratchet_cells=ratchet_cells
    )
    ont_metrics = run_suite_ont(
        p, cache, rtg_eval, metrics, metrics_lock, ratchet_cells=ratchet_cells
    )
    rna_metrics = run_suite_rnaseq(
        p, cache, rtg_eval, metrics, metrics_lock, ratchet_cells=ratchet_cells
    )

    # -------------------------------------------------------------------------
    # PR 3 Multi-Sample Positive & 6 Wild-Type Negative-Control Falsification Gates
    # (`--hotspot` Policy B, `--orientation-bias=learn` NetAsym MAP EM, `--compat=v1.1|v1.2`)
    # -------------------------------------------------------------------------
    # Falsification 1: `SRR6109262` (`B7` WT duplex normal) 0 single-strand overhang / WT PASS FPs
    # + paired `SRR6109255|SRR6109262` positive `VD=1` *TP53* R175H (`chr17:7675088 C>T`) rescue
    b7_base_txt = cache.run_text(
        "pr3_b7_wt_no_hs",
        p.grch38_ref,
        dup_normal,
        ["-N", "B7", "--preset", "ctdna", "--orientation-bias", dup_bed],
    )
    b7_hs_txt = cache.run_text(
        "pr3_b7_wt_hs_builtin",
        p.grch38_ref,
        dup_normal,
        [
            "-N",
            "B7",
            "--preset",
            "ctdna",
            "--orientation-bias",
            "--hotspot=builtin",
            dup_bed,
        ],
    )
    b7_pass_base = {
        k for k, c in _index_vcf_by_key(b7_base_txt).items() if c[6] == "PASS"
    }
    b7_hs_map = _index_vcf_by_key(b7_hs_txt)
    b7_pass_hs = {k for k, c in b7_hs_map.items() if c[6] == "PASS"}
    b7_vd_le2_pass = [
        k
        for k, c in b7_hs_map.items()
        if c[6] == "PASS"
        and int(dict(zip(c[8].split(":"), c[9].split(":")))["VD"]) <= 2
    ]
    if b7_pass_hs != b7_pass_base or b7_vd_le2_pass:
        raise AssertionError(
            f"Falsification 1 (SRR6109262 WT normal) failed: base_pass={b7_pass_base}, hs_pass={b7_pass_hs}, vd_le2_pass={b7_vd_le2_pass}"
        )
    pf1_hs_txt = cache.run_text(
        "pr3_pf1_pair_hs_builtin",
        p.grch38_ref,
        dup_pair,
        [
            "-N",
            "PF1|B7",
            "--preset",
            "ctdna",
            "--orientation-bias",
            "--hotspot=builtin",
            "--fisher",
            dup_bed,
        ],
        kind="somatic",
    )
    pf1_hs_map = _index_vcf_by_key(pf1_hs_txt)
    r175h_key = ("chr17", 7675088, "C", "T")
    if (
        r175h_key not in pf1_hs_map
        or pf1_hs_map[r175h_key][6] != "PASS"
        or "STATUS=StrongSomatic;" not in pf1_hs_map[r175h_key][7]
        or ";VD=1;" not in pf1_hs_map[r175h_key][7]
        or not (
            ";HOTSPOT" in pf1_hs_map[r175h_key][7]
            or pf1_hs_map[r175h_key][7].startswith("HOTSPOT;")
        )
    ):
        raise AssertionError(
            f"Modality 13 positive VD=1 *TP53* R175H rescue failed: {pf1_hs_map.get(r175h_key)}"
        )

    # Falsification 2: `SampleB_QGN1` WT non-duplex (`SampleB_QGN1.raw.bam`) 0 `VD=1` hotspot PASS FPs
    # + `SampleB_QGN1.umi.bam` 0 extra `KnownNegatives_hg38.bed.gz` (`AF < 0.10`) hotspot PASS FPs
    sb_raw_hs_txt = cache.run_text(
        "pr3_sampleb_raw_hs",
        p.grch38_ref,
        str(umi_dir / "SampleB_QGN1.raw.bam"),
        [
            "-N",
            "SampleB_QGN1",
            "--preset",
            "ctdna",
            "-a",
            "10:0.95",
            "-sp",
            "--hotspot=builtin",
            spe_bed,
        ],
        kind="amplicon",
    )
    sb_raw_vd1_pass = [
        k
        for k, c in _index_vcf_by_key(sb_raw_hs_txt).items()
        if c[6] == "PASS"
        and int(dict(zip(c[8].split(":"), c[9].split(":")))["VD"]) == 1
    ]
    if sb_raw_vd1_pass:
        raise AssertionError(
            f"Falsification 2 (SampleB_QGN1.raw.bam non-duplex WT) leaked VD=1 hotspot PASS calls: {sb_raw_vd1_pass[:5]}"
        )
    sb_umi_no_hs_txt = cache.run_text(
        "pr3_sampleb_umi_no_hs",
        p.grch38_ref,
        str(umi_dir / "SampleB_QGN1.umi.bam"),
        [
            "-N",
            "SampleB_QGN1",
            "--preset",
            "ctdna",
            "-a",
            "10:0.95",
            "-sp",
            "-t",
            spe_bed,
        ],
        kind="amplicon",
    )
    sb_umi_hs_txt = cache.run_text(
        "pr3_sampleb_umi_hs",
        p.grch38_ref,
        str(umi_dir / "SampleB_QGN1.umi.bam"),
        [
            "-N",
            "SampleB_QGN1",
            "--preset",
            "ctdna",
            "-a",
            "10:0.95",
            "-sp",
            "-t",
            "--hotspot=builtin",
            spe_bed,
        ],
        kind="amplicon",
    )
    kn_v120: dict[str, list[tuple[int, int]]] = {}
    with gzip.open(
        os.path.join(str(p.wave4_dir), "raw", "KnownNegatives_hg38.bed.gz"),
        "rt",
        encoding="utf-8",
    ) as fh:
        for ln in fh:
            if not ln.startswith("#") and ln.strip():
                sp = ln.rstrip("\n").split("\t")
                kn_v120.setdefault(sp[0], []).append((int(sp[1]), int(sp[2])))
    for c_k in kn_v120:
        kn_v120[c_k].sort()

    def _in_kn_v120(chrom: str, pos1: int) -> bool:
        ivs = kn_v120.get(chrom, [])
        idx = bisect.bisect_left(ivs, (pos1, -1))
        return any(
            ivs[j][0] < pos1 <= ivs[j][1]
            for j in range(max(0, idx - 2), min(len(ivs), idx + 3))
        )

    sb_kn_base = {
        k
        for k, c in _index_vcf_by_key(sb_umi_no_hs_txt).items()
        if c[6] == "PASS"
        and float(dict(x.split("=", 1) for x in c[7].split(";") if "=" in x)["AF"])
        < 0.10
        and _in_kn_v120(k[0], k[1])
    }
    sb_kn_hs = {
        k
        for k, c in _index_vcf_by_key(sb_umi_hs_txt).items()
        if c[6] == "PASS"
        and float(dict(x.split("=", 1) for x in c[7].split(";") if "=" in x)["AF"])
        < 0.10
        and _in_kn_v120(k[0], k[1])
    }
    if sb_kn_hs - sb_kn_base:
        raise AssertionError(
            f"Falsification 2 (SampleB_QGN1.umi.bam KnownNegatives) leaked extra hotspot PASS FPs: {sorted(sb_kn_hs - sb_kn_base)}"
        )

    # Falsification 3: `COLO829` melanoma UV `SBS7` `C>T` control (`colo829_s1a/s1b/s1c`) — 0 somatic PASS SNVs lost
    grch37_full_fa = str(p.g4_dir / "ref" / "grch37" / "human_g1k_v37.fasta")
    mm_colo_dir = p.g4_dir / "multimodal"
    colo_som_preserved = 0
    for c_lbl, c_reg in (
        ("s1a", "1:10000001-10200000"),
        ("s1b", "3:10000001-10200000"),
        ("s1c", "20:45000001-45200000"),
    ):
        c_pair = f"{mm_colo_dir / f'colo829_{c_lbl}_tumor.bam'}|{mm_colo_dir / f'colo829_{c_lbl}_normal.bam'}"
        c_txt = cache.run_text(
            f"pr3_colo829_{c_lbl}_learn_ob",
            grch37_full_fa,
            c_pair,
            [
                "-N",
                f"COLO829_{c_lbl}|COLO829BL_{c_lbl}",
                "--preset",
                "wes",
                "--fisher",
                "-R",
                c_reg,
            ],
            kind="somatic",
        )
        for c_cols in _index_vcf_by_key(c_txt).values():
            if (
                "STATUS=StrongSomatic;" in c_cols[7]
                or "STATUS=LikelySomatic;" in c_cols[7]
            ):
                if "OrientationBias" in c_cols[6].split(";"):
                    raise AssertionError(
                        f"Falsification 3 (COLO829 {c_lbl} UV SBS7 control) falsely filtered somatic call: {c_cols[:8]}"
                    )
                if c_cols[6] == "PASS":
                    colo_som_preserved += 1
    if colo_som_preserved < 1:
        raise AssertionError(
            "Falsification 3 expected >= 1 somatic PASS call across COLO829 s1a..s1c"
        )

    # Falsification 4: SEQC2 `HCC1395|HCC1395BL` (`0h` fresh-frozen) + `FFX` (`2h`, `6h`, `24h`) timecourse
    # + `SampleB_FFPE_ILM_24h` under default `--preset wes` (`--orientation-bias=learn` NetAsym MAP EM):
    # 0 truth somatic TPs lost across 0h/2h/6h/24h (preserving skewed `chr17:82107530 C>A`), adaptive FFPE priors,
    # and >2x 24h FFPE somatic FP removal vs fixed `0.10:0.80:0.01` + `rtg vcfeval` on `FFX_24h`.
    seqc2_win7_bed = os.path.join(p.work_tmp, "pr3_seqc2_win7.bed")
    with open(seqc2_win7_bed, "w", encoding="utf-8") as fh:
        fh.write(
            "chr11\t6400000\t6459439\tslice_1\n"
            "chr12\t6960000\t7100000\tslice_2\n"
            "chr17\t74820000\t74910000\tslice_3\n"
            "chr17\t82050000\t82160000\tslice_4\n"
            "chr22\t50250000\t50350000\tslice_5\n"
            "chr7\t150900000\t151050000\tslice_6\n"
            "chr9\t137100000\t137250000\tslice_7\n"
        )
    hc_ffpe_ivs: dict[str, list[tuple[int, int]]] = {}
    with open(ffpe_eval_bed, "r", encoding="utf-8") as fh:
        for ln in fh:
            if ln.strip() and not ln.startswith("#"):
                sp = ln.split("\t")
                hc_ffpe_ivs.setdefault(sp[0], []).append((int(sp[1]), int(sp[2])))
    for ck in hc_ffpe_ivs:
        hc_ffpe_ivs[ck].sort()
    seqc2_truth_set: set[tuple[str, int, str, str]] = set()
    with gzip.open(
        os.path.join(str(p.g4_dir), "seqc2", "truth", "truth.vcf.gz"),
        "rt",
        encoding="utf-8",
    ) as fh:
        for ln in fh:
            if not ln.startswith("#") and ln.strip():
                sp = ln.split("\t")
                seqc2_truth_set.add((sp[0], int(sp[1]), sp[3], sp[4]))

    def _in_hc_ffpe(chrom: str, pos1: int) -> bool:
        ivs = hc_ffpe_ivs.get(chrom, [])
        idx = bisect.bisect_left(ivs, (pos1, -1))
        return any(
            ivs[j][0] < pos1 <= ivs[j][1]
            for j in range(max(0, idx - 2), min(len(ivs), idx + 3))
        )

    def _parse_ct_ga_prior(vcf_txt: str) -> float:
        hdr = next(
            ln
            for ln in vcf_txt.splitlines()
            if ln.startswith("##VarDictRustOrientationPrior=")
        )
        tot = 0.0
        for kv in hdr.split("=", 1)[1].split(";"):
            if kv.startswith(("C>T=", "G>A=")):
                a_s, b_s = kv.split("=", 1)[1].split(":", 1)
                tot += float(a_s) + float(b_s)
        return tot

    def _eval_win7(vcf_txt: str) -> tuple[int, int, int]:
        tp_cnt = lost_tp = cut_fp = 0
        for k, c in _index_vcf_by_key(vcf_txt).items():
            if not (
                "STATUS=StrongSomatic;" in c[7] or "STATUS=LikelySomatic;" in c[7]
            ) or not _in_hc_ffpe(k[0], k[1]):
                continue
            is_tp = k in seqc2_truth_set
            if c[6] == "PASS" and is_tp:
                tp_cnt += 1
            elif c[6] == "OrientationBias":
                if is_tp:
                    tp_cnt += 1
                    lost_tp += 1
                else:
                    cut_fp += 1
        return tp_cnt, lost_tp, cut_fp

    hcc_0h_pair = (
        f"{p.g4_dir / 'seqc2' / 'HCC1395.bam'}|{p.g4_dir / 'seqc2' / 'HCC1395BL.bam'}"
    )
    ffx_2h_pair = (
        f"{ffpe_dir / 'FFX_IL_T_2h_1.slice.bam'}|{ffpe_dir / 'FFX_IL_N_2h_2.slice.bam'}"
    )
    ffx_6h_pair = (
        f"{ffpe_dir / 'FFX_IL_T_6h_1.slice.bam'}|{ffpe_dir / 'FFX_IL_N_6h_2.slice.bam'}"
    )
    vcf_0h_lrn = cache.run_text(
        "pr3_seqc2_0h_lrn",
        p.grch38_ref,
        hcc_0h_pair,
        [
            "-N",
            "SEQC2_T|SEQC2_N",
            "--preset",
            "wes",
            "--vcf-min-vd",
            "3",
            "--fisher",
            seqc2_win7_bed,
        ],
        kind="somatic",
    )
    vcf_2h_lrn = cache.run_text(
        "pr3_seqc2_2h_lrn",
        p.grch38_ref,
        ffx_2h_pair,
        [
            "-N",
            "SEQC2_T|SEQC2_N",
            "--preset",
            "wes",
            "--vcf-min-vd",
            "3",
            "--fisher",
            seqc2_win7_bed,
        ],
        kind="somatic",
    )
    vcf_6h_lrn = cache.run_text(
        "pr3_seqc2_6h_lrn",
        p.grch38_ref,
        ffx_6h_pair,
        [
            "-N",
            "SEQC2_T|SEQC2_N",
            "--preset",
            "wes",
            "--vcf-min-vd",
            "3",
            "--fisher",
            seqc2_win7_bed,
        ],
        kind="somatic",
    )
    vcf_24h_lrn = cache.run_text(
        "pr3_seqc2_24h_lrn_full",
        p.grch38_ref,
        ffpe_pair,
        [
            "-N",
            "FFX_T|FFX_N",
            "--preset",
            "wes",
            "--vcf-min-vd",
            "3",
            "--fisher",
            ffpe_bed,
        ],
        kind="somatic",
    )
    tp_0h, lost_0h, cut_0h = _eval_win7(vcf_0h_lrn)
    _, lost_2h, _ = _eval_win7(vcf_2h_lrn)
    _, lost_6h, cut_6h = _eval_win7(vcf_6h_lrn)
    _, lost_24h, cut_24h_lrn = _eval_win7(vcf_24h_lrn)
    _, _, cut_24h_fix = _eval_win7(ffpe_ob_raw_txt)
    deam_0h = _parse_ct_ga_prior(vcf_0h_lrn)
    deam_2h = _parse_ct_ga_prior(vcf_2h_lrn)
    deam_6h = _parse_ct_ga_prior(vcf_6h_lrn)
    deam_24h = _parse_ct_ga_prior(vcf_24h_lrn)
    if (
        (lost_0h, lost_2h, lost_6h, lost_24h) != (0, 0, 0, 0)
        or ("chr17", 82107530, "C", "A") not in _index_vcf_by_key(vcf_0h_lrn)
        or _index_vcf_by_key(vcf_0h_lrn)[("chr17", 82107530, "C", "A")][6] != "PASS"
        or not (deam_0h < deam_2h < deam_24h < deam_6h)
        or cut_0h < 2
        or cut_6h < 3
        or cut_24h_lrn <= cut_24h_fix * 2
    ):
        raise AssertionError(
            f"Falsification 4 (SEQC2 0h/2h/6h/24h Learned NetAsym) failed: lost={(lost_0h, lost_2h, lost_6h, lost_24h)}, "
            f"deam={(deam_0h, deam_2h, deam_24h, deam_6h)}, cuts=(0h={cut_0h}, 6h={cut_6h}, 24h_lrn={cut_24h_lrn} vs fix={cut_24h_fix})"
        )
    ffpe_lrn_som_gz = _write_somatic_pass_gz("mod14_ffpe_lrn", vcf_24h_lrn)
    ffpe_rtg_lrn, _, _, odir_ffpe_lrn = rtg_eval.run_vcfeval(
        "mod14_ffpe_lrn",
        ffpe_truth_gz,
        ffpe_lrn_som_gz,
        ffpe_eval_bed,
        p.sdf_d1vd1,
        squash_ploidy=True,
        sample_arg="TUMOR,FFX_T",
    )
    if ffpe_rtg_lrn[0] != ffpe_rtg_ann[0] or ffpe_rtg_lrn[1] >= ffpe_rtg_ob[1]:
        raise AssertionError(
            f"Falsification 4 FFX_24h Learned NetAsym rtg vcfeval failed: lrn={ffpe_rtg_lrn} vs fixed={ffpe_rtg_ob} vs ann={ffpe_rtg_ann}"
        )
    if ratchet_cells is not None:
        _record_rtg_ratchet_cell(
            p,
            ratchet_cells,
            metrics_lock,
            cell_id="rwd_ffpe_24h_wes_learn_off",
            cohort="SEQC2_FFX_24h_FFPE",
            mode="preset:wes+learn-ob",
            compat_tier="off",
            rtg_out_dir=odir_ffpe_lrn,
            truth_vcf_gz=ffpe_truth_gz,
            eval_bed=ffpe_eval_bed,
            input_files=[
                ffpe_dir / "FFX_IL_T_24h_1.slice.bam",
                ffpe_dir / "FFX_IL_N_24h_2.slice.bam",
                ffpe_eval_bed,
                os.path.join(str(p.g4_dir), "seqc2", "truth", "truth.vcf.gz"),
            ],
        )

    sb_win8_bed = os.path.join(p.work_tmp, "pr3_sampleb_win8.bed")
    with open(sb_win8_bed, "w", encoding="utf-8") as fh:
        fh.write(
            "chr1\t119910000\t119950000\toncopanel_1\n"
            "chr6\t41900000\t42000000\toncopanel_2\n"
            "chr6\t117300000\t117350000\toncopanel_3\n"
            "chr7\t55100000\t55250000\toncopanel_4\n"
            "chr7\t92800000\t92900000\toncopanel_5\n"
            "chr7\t106800000\t106900000\toncopanel_6\n"
            "chr7\t116700000\t116800000\toncopanel_7\n"
            "chr17\t7660000\t7690000\toncopanel_8\n"
        )
    sb_lrn_txt = cache.run_text(
        "pr3_sampleb_ffpe_lrn",
        p.grch38_ref,
        ffpe_sampleb_bam,
        ["-N", "SampleB_FFPE_24h", "--preset", "wes", sb_win8_bed],
    )
    deam_sb = _parse_ct_ga_prior(sb_lrn_txt)
    sb_lrn_cut = sum(
        1
        for c in _index_vcf_by_key(sb_lrn_txt).values()
        if "OrientationBias" in c[6].split(";")
    )
    if deam_sb <= 0.25 or deam_sb <= deam_0h or sb_lrn_cut < 1:
        raise AssertionError(
            f"Falsification 4 SampleB_FFPE_24h Learned NetAsym failed: deam_sb={deam_sb:.4f} vs 0h={deam_0h:.4f}, cut={sb_lrn_cut}"
        )

    # Falsification 5 (Gap 8 — 5-tier --compat clinical ladder):
    # `vardictjava` (0 switches) -> `v1.1` (32 switches) -> `v1.2` (53 switches) -> `v1.3` (57 switches, frozen) -> `off` (68 switches)
    dup_v11_txt = cache.run_text(
        "pr3_dup_compat_v11",
        p.grch38_ref,
        dup_pair,
        ["-N", "PF1|B7", "--preset", "ctdna", "--compat=v1.1", "--fisher", dup_bed],
        kind="somatic",
    )
    dup_v12_txt = cache.run_text(
        "pr3_dup_compat_v12",
        p.grch38_ref,
        dup_pair,
        ["-N", "PF1|B7", "--preset", "ctdna", "--compat=v1.2", "--fisher", dup_bed],
        kind="somatic",
    )
    dup_v13_txt = cache.run_text(
        "pr3_dup_compat_v13",
        p.grch38_ref,
        dup_pair,
        ["-N", "PF1|B7", "--preset", "ctdna", "--compat=v1.3", "--fisher", dup_bed],
        kind="somatic",
    )
    dup_off_lrn_txt = cache.run_text(
        "pr3_dup_compat_off_lrn",
        p.grch38_ref,
        dup_pair,
        ["-N", "PF1|B7", "--preset", "ctdna", "--fisher", dup_bed],
        kind="somatic",
    )
    m_v11 = _index_vcf_by_key(dup_v11_txt)
    m_v12 = _index_vcf_by_key(dup_v12_txt)
    m_v13 = _index_vcf_by_key(dup_v13_txt)
    m_off_lrn = _index_vcf_by_key(dup_off_lrn_txt)
    fmt_v11 = dict(zip(m_v11[r248q_key][8].split(":"), m_v11[r248q_key][9].split(":")))
    fmt_v12 = dict(zip(m_v12[r248q_key][8].split(":"), m_v12[r248q_key][9].split(":")))
    fmt_v13 = dict(zip(m_v13[r248q_key][8].split(":"), m_v13[r248q_key][9].split(":")))
    fmt_off = dict(zip(m_off_lrn[r248q_key][8].split(":"), m_off_lrn[r248q_key][9].split(":")))
    vd_v11, vd_v12, vd_v13, vd_off = (
        int(fmt_v11["VD"]),
        int(fmt_v12["VD"]),
        int(fmt_v13["VD"]),
        int(fmt_off["VD"]),
    )
    # Assert full 5-tier ladder headers & distinct transitions on TP53 R248Q duplex:
    # vardictjava != v1.1 != v1.2, and v1.3 == non-PreVcfDrop off after #246 restored Switch #58 parity
    # (Switch #67 adds only non-PASS PreVcfDrop audit rows in off; full v1.3 != off separation is
    # verified on `gap8_4tier_ladder_hg008.bed` below).
    m_off_lrn_non_pvd = {
        k: v for k, v in m_off_lrn.items() if "PreVcfDrop" not in v[6].split(";")
    }
    m_off_lrn_pvd = {
        k: v for k, v in m_off_lrn.items() if "PreVcfDrop" in v[6].split(";")
    }
    if (
        "##VarDictRustCompat=" in dup_vj_txt
        or "##VarDictRustCompat=v1.1\n##VarDictRustPreset=ctdna\n" not in dup_v11_txt
        or "##VarDictRustCompat=v1.2\n##VarDictRustPreset=ctdna\n" not in dup_v12_txt
        or "##VarDictRustCompat=v1.3\n##VarDictRustPreset=ctdna\n" not in dup_v13_txt
        or "##VarDictRustCompat=off\n##VarDictRustPreset=ctdna\n" not in dup_off_lrn_txt
        or vd_v11 != vd_r248q_vj
        or vd_v12 != vd_r248q_s42
        or vd_v13 != vd_r248q_s42
        or vd_off != vd_r248q_s42
        or fmt_v11["PSTD"] != "1"
        or float(fmt_v12["PSTD"]) <= 1.0
        or float(fmt_v13["PSTD"]) <= 1.0
        or float(fmt_off["PSTD"]) <= 1.0
        or any("PreVcfDrop" in v[6].split(";") for v in m_v13.values())
        or any(v[6] == "PASS" for v in m_off_lrn_pvd.values())
        or m_v13 != m_off_lrn_non_pvd
        or vj_dup_map == m_v11
        or m_v11 == m_v12
    ):
        raise AssertionError(
            f"Falsification 5 (5-tier --compat ladder vardictjava!=v1.1!=v1.2, v1.3==off on clean TP53 R248Q duplex) failed: "
            f"fmt_v11={fmt_v11} (exp VD={vd_r248q_vj}), fmt_v12={fmt_v12}, fmt_v13={fmt_v13}, fmt_off={fmt_off} (exp VD={vd_r248q_s42})"
        )
    # Complete the 5-tier strict clinical ladder (`vardictjava != v1.1 != v1.2 != v1.3 != off`) on real GIAB HG008 Sw55/56/59/60 window
    lad_bed = os.path.join(p.work_tmp, "gap8_4tier_ladder_hg008.bed")
    with open(lad_bed, "w", encoding="utf-8") as fh:
        fh.write(
            "chr1\t235466100\t235466220\tladder_sw55\n"
            "chr10\t90209350\t90209450\tladder_sw56\n"
            "chr3\t194680000\t194685000\tladder_sw59_60\n"
        )
    h8_lad_pair = f"{p.g4_dir / 'hg008' / 'HG008-T.slice.bam'}|{p.g4_dir / 'hg008' / 'HG008-N.slice.bam'}"
    h8_lad_base = [
        "-N",
        "T|N",
        "-c",
        "1",
        "-S",
        "2",
        "-E",
        "3",
        "-g",
        "4",
        "-z",
        "-f",
        "0.01",
        "--fisher",
        "--vcf-all-alleles",
        lad_bed,
    ]
    lad_vj_txt = cache.run_text(
        "gap8_lad_vj",
        p.giab_ref,
        h8_lad_pair,
        ["--compat=vardictjava", *h8_lad_base],
        kind="somatic",
        audit=False,
    )
    lad_v11_txt = cache.run_text(
        "gap8_lad_v11",
        p.giab_ref,
        h8_lad_pair,
        ["--compat=v1.1", *h8_lad_base],
        kind="somatic",
    )
    lad_v12_txt = cache.run_text(
        "gap8_lad_v12",
        p.giab_ref,
        h8_lad_pair,
        ["--compat=v1.2", *h8_lad_base],
        kind="somatic",
    )
    lad_v13_txt = cache.run_text(
        "gap8_lad_v13",
        p.giab_ref,
        h8_lad_pair,
        ["--compat=v1.3", *h8_lad_base],
        kind="somatic",
    )
    lad_off_txt = cache.run_text(
        "gap8_lad_off",
        p.giab_ref,
        h8_lad_pair,
        ["--compat=off", *h8_lad_base],
        kind="somatic",
    )
    lad_m = [
        _index_vcf_by_key(t)
        for t in (lad_vj_txt, lad_v11_txt, lad_v12_txt, lad_v13_txt, lad_off_txt)
    ]
    if (
        lad_m[0] == lad_m[1]
        or lad_m[1] == lad_m[2]
        or lad_m[2] == lad_m[3]
        or lad_m[3] == lad_m[4]
    ):
        raise AssertionError(
            "Gap 8 5-tier clinical ladder on HG008 Sw55/56/59/60 window failed strict separation (vardictjava != v1.1 != v1.2 != v1.3 != off)"
        )

    # -------------------------------------------------------------------------
    # Issue #198 Continuous RWD Clinical Gate (`--hotspot=builtin-solid` vs `--hotspot=builtin-heme`
    # + `<1%` simplex clinical hotspot monomer indel `Switch 46` `MSI12 -> PASS;HOTSPOT` rescue)
    # -------------------------------------------------------------------------
    def _has_hs_flag(info_col: str) -> bool:
        return "HOTSPOT" in info_col.split(";")

    # 1. SampleA_QGN1.umi.bam: *DNMT3A* CHIP (`chr2:25234289 G>A`, `VD=2`) excluded by `builtin-solid`,
    #    rescued to `PASS;HOTSPOT` by `builtin-heme`
    qgn_a_solid = _index_vcf_by_key(
        cache.run_text(
            "i198_samplea_qgn1_solid",
            p.grch38_ref,
            str(umi_dir / "SampleA_QGN1.umi.bam"),
            [
                "-N",
                "SampleA_QGN1",
                "--preset",
                "ctdna",
                "-a",
                "10:0.95",
                "-sp",
                "-t",
                "--vcf-min-depth",
                "10",
                "--hotspot=builtin-solid",
                spe_bed,
            ],
            kind="amplicon",
        )
    )
    qgn_a_heme = _index_vcf_by_key(
        cache.run_text(
            "i198_samplea_qgn1_heme",
            p.grch38_ref,
            str(umi_dir / "SampleA_QGN1.umi.bam"),
            [
                "-N",
                "SampleA_QGN1",
                "--preset",
                "ctdna",
                "-a",
                "10:0.95",
                "-sp",
                "-t",
                "--vcf-min-depth",
                "10",
                "--hotspot=builtin-heme",
                spe_bed,
            ],
            kind="amplicon",
        )
    )
    dnmt3a_key = ("chr2", 25234289, "G", "A")
    if (
        dnmt3a_key not in qgn_a_heme
        or qgn_a_heme[dnmt3a_key][6] != "PASS"
        or not _has_hs_flag(qgn_a_heme[dnmt3a_key][7])
        or (
            dnmt3a_key in qgn_a_solid
            and (
                qgn_a_solid[dnmt3a_key][6] == "PASS"
                or _has_hs_flag(qgn_a_solid[dnmt3a_key][7])
            )
        )
    ):
        raise AssertionError(
            f"Issue #198 SampleA_QGN1 *DNMT3A* CHIP lineage split failed: solid={qgn_a_solid.get(dnmt3a_key)}, heme={qgn_a_heme.get(dnmt3a_key)}"
        )

    # 2. SampleAC5_QGN1.umi.bam (`0.5%` ctDNA dilution) & SampleA_ILM1.bam:
    #    solid-only drivers (*CDKN2A* `chr9:21971154 C>A`, *HRAS* `chr11:533874 T>C`, *PIK3CA* E545K `chr3:179218303 G>A`)
    #    rescued only by `builtin-solid`; heme-only *CARD11* (`chr7:2937177 C>T`) rescued only by `builtin-heme`
    ac5_solid = _index_vcf_by_key(
        cache.run_text(
            "i198_sampleac5_qgn1_solid",
            p.grch38_ref,
            str(umi_dir / "SampleAC5_QGN1.umi.bam"),
            [
                "-N",
                "SampleAC5_QGN1",
                "--preset",
                "ctdna",
                "-a",
                "10:0.95",
                "-sp",
                "-t",
                "--vcf-min-depth",
                "10",
                "--hotspot=builtin-solid",
                spe_bed,
            ],
            kind="amplicon",
        )
    )
    ac5_heme = _index_vcf_by_key(
        cache.run_text(
            "i198_sampleac5_qgn1_heme",
            p.grch38_ref,
            str(umi_dir / "SampleAC5_QGN1.umi.bam"),
            [
                "-N",
                "SampleAC5_QGN1",
                "--preset",
                "ctdna",
                "-a",
                "10:0.95",
                "-sp",
                "-t",
                "--vcf-min-depth",
                "10",
                "--hotspot=builtin-heme",
                spe_bed,
            ],
            kind="amplicon",
        )
    )
    cdkn2a_key = ("chr9", 21971154, "C", "A")
    hras_key = ("chr11", 533874, "T", "C")
    card11_key = ("chr7", 2937177, "C", "T")
    if (
        ac5_solid.get(cdkn2a_key, [""] * 8)[6] != "PASS"
        or not _has_hs_flag(ac5_solid[cdkn2a_key][7])
        or ac5_solid.get(hras_key, [""] * 8)[6] != "PASS"
        or not _has_hs_flag(ac5_solid[hras_key][7])
        or (
            card11_key in ac5_solid
            and (
                ac5_solid[card11_key][6] == "PASS"
                or _has_hs_flag(ac5_solid[card11_key][7])
            )
        )
        or ac5_heme.get(card11_key, [""] * 8)[6] != "PASS"
        or not _has_hs_flag(ac5_heme[card11_key][7])
        or (
            cdkn2a_key in ac5_heme
            and (
                ac5_heme[cdkn2a_key][6] == "PASS"
                or _has_hs_flag(ac5_heme[cdkn2a_key][7])
            )
        )
        or (
            hras_key in ac5_heme
            and (ac5_heme[hras_key][6] == "PASS" or _has_hs_flag(ac5_heme[hras_key][7]))
        )
    ):
        raise AssertionError(
            f"Issue #198 SampleAC5_QGN1 solid vs heme split failed: solid={(ac5_solid.get(cdkn2a_key), ac5_solid.get(hras_key), ac5_solid.get(card11_key))}, "
            f"heme={(ac5_heme.get(cdkn2a_key), ac5_heme.get(hras_key), ac5_heme.get(card11_key))}"
        )
    ilm_a_bam = str(p.wave4_dir / "bam" / "SampleA_ILM1.bam")
    pik3ca_key = ("chr3", 179218303, "G", "A")
    pik_solid_m = _index_vcf_by_key(
        cache.run_text(
            "i198_samplea_ilm1_pik3ca_solid",
            p.grch38_ref,
            ilm_a_bam,
            [
                "-N",
                "SampleA_ILM1",
                "--preset",
                "ctdna",
                "--no-pstd-filter",
                "--vcf-min-depth",
                "10",
                "--hotspot=builtin-solid",
                "-R",
                "chr3:179218280-179218330",
            ],
        )
    )
    pik_heme_m = _index_vcf_by_key(
        cache.run_text(
            "i198_samplea_ilm1_pik3ca_heme",
            p.grch38_ref,
            ilm_a_bam,
            [
                "-N",
                "SampleA_ILM1",
                "--preset",
                "ctdna",
                "--no-pstd-filter",
                "--vcf-min-depth",
                "10",
                "--hotspot=builtin-heme",
                "-R",
                "chr3:179218280-179218330",
            ],
        )
    )
    if (
        pik_solid_m.get(pik3ca_key, [""] * 8)[6] != "PASS"
        or not _has_hs_flag(pik_solid_m[pik3ca_key][7])
        or (
            pik3ca_key in pik_heme_m
            and (
                pik_heme_m[pik3ca_key][6] == "PASS"
                or _has_hs_flag(pik_heme_m[pik3ca_key][7])
            )
        )
    ):
        raise AssertionError(
            f"Issue #198 SampleA_ILM1 *PIK3CA* E545K split failed: solid={pik_solid_m.get(pik3ca_key)}, heme={pik_heme_m.get(pik3ca_key)}"
        )

    # 3. Shared pan-cancer + hematologic *TP53* R175H (`chr17:7675088 C>T`, `VD=1` duplex) retained across BOTH
    #    `builtin-solid` and `builtin-heme` on `SRR6109255|SRR6109262`, with 0 added WT PASS FPs on `B7`:
    for lin_hs in ("builtin-solid", "builtin-heme"):
        pf1_lin_m = _index_vcf_by_key(
            cache.run_text(
                f"i198_pf1_{lin_hs}",
                p.grch38_ref,
                dup_pair,
                [
                    "-N",
                    "PF1|B7",
                    "--preset",
                    "ctdna",
                    "--orientation-bias",
                    f"--hotspot={lin_hs}",
                    "--fisher",
                    dup_bed,
                ],
                kind="somatic",
            )
        )
        if (
            pf1_lin_m.get(r175h_key, [""] * 8)[6] != "PASS"
            or "STATUS=StrongSomatic;" not in pf1_lin_m[r175h_key][7]
            or not _has_hs_flag(pf1_lin_m[r175h_key][7])
        ):
            raise AssertionError(
                f"Issue #198 {lin_hs} dropped shared *TP53* R175H VD=1 duplex rescue: {pf1_lin_m.get(r175h_key)}"
            )
        b7_lin_pass = {
            k
            for k, c in _index_vcf_by_key(
                cache.run_text(
                    f"i198_b7_wt_{lin_hs}",
                    p.grch38_ref,
                    dup_normal,
                    [
                        "-N",
                        "B7",
                        "--preset",
                        "ctdna",
                        "--orientation-bias",
                        f"--hotspot={lin_hs}",
                        dup_bed,
                    ],
                )
            ).items()
            if c[6] == "PASS"
        }
        if b7_lin_pass != b7_pass_base:
            raise AssertionError(
                f"Issue #198 {lin_hs} added WT PASS FPs on B7: {b7_lin_pass - b7_pass_base}"
            )

    # 4. Real `<1%` simplex clinical hotspot monomer indel `Switch 46` `MSI12 -> PASS;HOTSPOT` rescue:
    #    Extract unmodified real alignments at `chr20:32434500-32434800` (*ASXL1* `c.1934dupG`, `chr20:32434638 A>AG`,
    #    `MSI=9, MSILEN=1`, `duplex_cnt == 0`) from `SampleA_QGN1.umi.bam` (keeping 1 fwd + 1 rev real `1I` molecule)
    #    pooled with unmodified real pure-`M` WT alignments from `SampleA/B_QGN1`, `HCC1395BL.bam`, and `HCC1395.bam`
    #    (`VD=2 / DP=217 = 0.0092 < 1%` VAF, 0 synthetic reads), plus real `GIAB HG008-T|N` non-hotspot `<1%` `MSI=10` stutter retention:
    asxl1_titration_sam = os.path.join(p.work_tmp, "i198_asxl1_sub1pct.sam")
    asxl1_titration_bam = os.path.join(p.work_tmp, "i198_asxl1_sub1pct.bam")
    sam_hdr = subprocess.check_output(
        ["samtools", "view", "-H", str(umi_dir / "SampleA_QGN1.umi.bam")],
        text=True,
    )
    kept_sam_body: list[str] = []
    saw_fwd_ins = False
    saw_rev_ins = False
    a_lines = subprocess.check_output(
        [
            "samtools",
            "view",
            str(umi_dir / "SampleA_QGN1.umi.bam"),
            "chr20:32434500-32434800",
        ],
        text=True,
    ).splitlines()
    for sln in a_lines:
        if not sln.strip():
            continue
        scols = sln.split("\t")
        if "1I" in scols[5]:
            is_rev = (int(scols[1]) & 16) != 0
            if not is_rev and not saw_fwd_ins:
                saw_fwd_ins = True
                kept_sam_body.append(sln)
            elif is_rev and not saw_rev_ins:
                saw_rev_ins = True
                kept_sam_body.append(sln)
    for bg_tag, bg_bam in (
        ("sau", str(umi_dir / "SampleA_QGN1.umi.bam")),
        ("saw", str(p.wave4_dir / "bam" / "SampleA_QGN1.bam")),
        ("sbu", str(umi_dir / "SampleB_QGN1.umi.bam")),
        ("sbr", str(umi_dir / "SampleB_QGN1.raw.bam")),
        ("sbw", str(p.wave4_dir / "bam" / "SampleB_QGN1.bam")),
        ("bl", str(p.g4_dir / "seqc2" / "HCC1395BL.bam")),
        ("hc", str(p.g4_dir / "seqc2" / "HCC1395.bam")),
    ):
        bg_lines = subprocess.check_output(
            ["samtools", "view", bg_bam, "chr20:32434500-32434800"],
            text=True,
        ).splitlines()
        for sln in bg_lines:
            if not sln.strip():
                continue
            scols = sln.split("\t")
            if not re.fullmatch(r"\d+M", scols[5]):
                continue
            scols[0] = f"{bg_tag}_{scols[0]}"
            kept_sam_body.append("\t".join(scols))
    if not (saw_fwd_ins and saw_rev_ins):
        raise AssertionError(
            "Issue #198 expected >= 1 fwd and >= 1 rev real ASXL1 c.1934dupG read in SampleA_QGN1.umi.bam"
        )
    with open(asxl1_titration_sam, "w", encoding="utf-8") as fh:
        for hln in sam_hdr.splitlines():
            if not hln.startswith("@RG\t"):
                fh.write(hln + "\n")
        for bln in kept_sam_body:
            sc = bln.split("\t")
            sc = sc[:11] + [t for t in sc[11:] if not t.startswith(("RG:Z:", "MI:Z:"))]
            fh.write("\t".join(sc) + "\n")
    subprocess.run(
        ["samtools", "sort", "-o", asxl1_titration_bam, asxl1_titration_sam], check=True
    )
    subprocess.run(["samtools", "index", asxl1_titration_bam], check=True)

    asxl1_key = ("chr20", 32434638, "A", "AG")
    for hs_spec, exp_flt, exp_hs in (
        ("off", "MSI12", False),
        ("builtin-solid", "MSI12", False),
        ("builtin-heme", "PASS", True),
    ):
        asxl1_m = _index_vcf_by_key(
            cache.run_text(
                f"i198_asxl1_sub1pct_{hs_spec}",
                p.grch38_ref,
                asxl1_titration_bam,
                [
                    "-N",
                    "ASXL1_SUB1",
                    "--compat=v1.3",
                    "--no-pstd-filter",
                    "-f",
                    "0.005",
                    "-r",
                    "2",
                    "--vcf-af",
                    "0.005",
                    "--vcf-min-vd",
                    "2",
                    "--vcf-min-depth",
                    "10",
                    f"--hotspot={hs_spec}",
                    "-R",
                    "chr20:32434540-32434740",
                ],
            )
        )
        if asxl1_key not in asxl1_m:
            raise AssertionError(
                f"Issue #198 missing <1% real ASXL1 c.1934dupG under --hotspot={hs_spec}"
            )
        ax_c = asxl1_m[asxl1_key]
        ax_kv = dict(x.split("=", 1) for x in ax_c[7].split(";") if "=" in x)
        if (
            float(ax_kv["AF"]) >= 0.01
            or ax_c[6] != exp_flt
            or _has_hs_flag(ax_c[7]) != exp_hs
        ):
            raise AssertionError(
                f"Issue #198 <1% real ASXL1 c.1934dupG --hotspot={hs_spec} expected FILTER={exp_flt}, HOTSPOT={exp_hs}, AF<0.01; got {ax_c}"
            )
    hg008_pair = f"{p.g4_dir / 'hg008' / 'HG008-T.slice.bam'}|{p.g4_dir / 'hg008' / 'HG008-N.slice.bam'}"
    hg008_stut_m = _index_vcf_by_key(
        cache.run_text(
            "i198_hg008_nonhotspot_msi12_heme",
            p.giab_ref,
            hg008_pair,
            [
                "-N",
                "T|N",
                "--preset",
                "ctdna",
                "-f",
                "0.005",
                "-r",
                "2",
                "--vcf-af",
                "0.005",
                "--vcf-min-vd",
                "2",
                "--vcf-min-depth",
                "10",
                "--hotspot=builtin-heme",
                "--fisher",
                "--vcf-all-alleles",
                "-R",
                "chr2:81146200-81146320",
            ],
            kind="somatic",
        )
    )
    stut_key = ("chr2", 81146251, "GT", "G")
    if (
        stut_key not in hg008_stut_m
        or "MSI12" not in hg008_stut_m[stut_key][6].split(";")
        or _has_hs_flag(hg008_stut_m[stut_key][7])
    ):
        raise AssertionError(
            f"Issue #198 real non-hotspot <1% monomer stutter must stay MSI12-filtered under --hotspot=builtin-heme: {hg008_stut_m.get(stut_key)}"
        )

    # -------------------------------------------------------------------------
    # Issue #199 Continuous RWD Clinical Gate (`--compat=v1.3` `1..=57` frozen / `--compat=off` `1..=68`
    # vs Permanently Frozen `--compat=v1.2` `1..=53` across Switches 54, 55, & 56)
    # -------------------------------------------------------------------------
    # Switch 54 (`cigar_rescue_anchored_dual_sclip`):
    # 1) Real SEQC2 HCC1395|HCC1395BL (`seqc2/slices.bed`) rescues anchored bilateral soft-clipped
    #    PASS StrongSomatic calls (`chr12:6969576` 572-bp Deletion & `chr17:82051625 A>G`) with Tiled == Untiled,
    #    plus rescued short-fragment 24h FFPE bilateral soft-clip support (`chr12:6943923 A>T`, `chr12:7083429 ATGG>A`),
    #    and 0 added PASS FPs across all 3 real 0% WT blanks (`SampleB_QGN1.umi.bam`, `SampleB_ILM1.bam`, `B7`).
    seqc2_slices_bed = str(p.g4_dir / "seqc2" / "slices.bed")
    seqc2_v12_txt = cache.run_text(
        "i199_sw54_seqc2_v12",
        p.grch38_ref,
        hcc_0h_pair,
        [
            "-N",
            "HCC1395|HCC1395BL",
            "--compat=v1.2",
            "-c",
            "1",
            "-S",
            "2",
            "-E",
            "3",
            "-g",
            "4",
            "-z",
            "-f",
            "0.01",
            "--fisher",
            "--vcf-all-alleles",
            seqc2_slices_bed,
        ],
        kind="somatic",
    )
    seqc2_v13_tiled_txt = cache.run_text(
        "i199_sw54_seqc2_v13_tiled",
        p.grch38_ref,
        hcc_0h_pair,
        [
            "-N",
            "HCC1395|HCC1395BL",
            "--compat=v1.3",
            "-c",
            "1",
            "-S",
            "2",
            "-E",
            "3",
            "-g",
            "4",
            "-z",
            "-f",
            "0.01",
            "--fisher",
            "--vcf-all-alleles",
            seqc2_slices_bed,
        ],
        kind="somatic",
    )
    seqc2_v13_untiled_txt = cache.run_text(
        "i199_sw54_seqc2_v13_untiled",
        p.grch38_ref,
        hcc_0h_pair,
        [
            "-N",
            "HCC1395|HCC1395BL",
            "--compat=v1.3",
            "--tile-size",
            "10000000",
            "-c",
            "1",
            "-S",
            "2",
            "-E",
            "3",
            "-g",
            "4",
            "-z",
            "-f",
            "0.01",
            "--fisher",
            "--vcf-all-alleles",
            seqc2_slices_bed,
        ],
        kind="somatic",
    )
    seqc2_off_txt = cache.run_text(
        "i199_sw54_seqc2_off",
        p.grch38_ref,
        hcc_0h_pair,
        [
            "-N",
            "HCC1395|HCC1395BL",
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
            "-f",
            "0.01",
            "--fisher",
            "--vcf-all-alleles",
            seqc2_slices_bed,
        ],
        kind="somatic",
    )
    seqc2_v12_untiled_txt = cache.run_text(
        "i199_sw54_seqc2_v12_untiled",
        p.grch38_ref,
        hcc_0h_pair,
        [
            "-N",
            "HCC1395|HCC1395BL",
            "--compat=v1.2",
            "--tile-size",
            "10000000",
            "-c",
            "1",
            "-S",
            "2",
            "-E",
            "3",
            "-g",
            "4",
            "-z",
            "-f",
            "0.01",
            "--fisher",
            "--vcf-all-alleles",
            seqc2_slices_bed,
        ],
        kind="somatic",
    )
    s_v12_m = _index_vcf_by_key(seqc2_v12_txt)
    s_v13_m = _index_vcf_by_key(seqc2_v13_tiled_txt)
    s_off_m = _index_vcf_by_key(seqc2_off_txt)
    v12_tu_diff = {
        ln for ln in seqc2_v12_txt.splitlines() if not ln.startswith("#")
    } ^ {ln for ln in seqc2_v12_untiled_txt.splitlines() if not ln.startswith("#")}
    v13_tu_diff = {
        ln for ln in seqc2_v13_tiled_txt.splitlines() if not ln.startswith("#")
    } ^ {ln for ln in seqc2_v13_untiled_txt.splitlines() if not ln.startswith("#")}
    if v13_tu_diff != v12_tu_diff or s_v13_m == s_off_m:
        raise AssertionError(
            f"Issue #199 Switch 54 SEQC2 Tiled/Untiled invariance or frozen v1.3 != off (Sw58-60 active) check failed: diff={v13_tu_diff ^ v12_tu_diff}"
        )
    sw54_tile_bed = os.path.join(p.work_tmp, "i199_sw54_tile20k.bed")
    with open(sw54_tile_bed, "w", encoding="utf-8") as fh:
        fh.write(
            "chr12\t6940000\t7100000\tsw54_c12\nchr17\t82040000\t82160000\tsw54_c17\n"
        )
    sw54_20k_txt = cache.run_text(
        "i199_sw54_seqc2_20k_tiled",
        p.grch38_ref,
        hcc_0h_pair,
        [
            "-N",
            "HCC1395|HCC1395BL",
            "--compat=v1.3",
            "--tile-size",
            "20000",
            "-c",
            "1",
            "-S",
            "2",
            "-E",
            "3",
            "-g",
            "4",
            "-z",
            "-f",
            "0.01",
            "--fisher",
            "--vcf-all-alleles",
            sw54_tile_bed,
        ],
        kind="somatic",
    )
    sw54_10m_txt = cache.run_text(
        "i199_sw54_seqc2_10m_untiled",
        p.grch38_ref,
        hcc_0h_pair,
        [
            "-N",
            "HCC1395|HCC1395BL",
            "--compat=v1.3",
            "--tile-size",
            "10000000",
            "-c",
            "1",
            "-S",
            "2",
            "-E",
            "3",
            "-g",
            "4",
            "-z",
            "-f",
            "0.01",
            "--fisher",
            "--vcf-all-alleles",
            sw54_tile_bed,
        ],
        kind="somatic",
    )
    if [ln for ln in sw54_20k_txt.splitlines() if not ln.startswith("#")] != [
        ln for ln in sw54_10m_txt.splitlines() if not ln.startswith("#")
    ]:
        raise AssertionError(
            "Issue #199 Switch 54 SEQC2 20 kbp multi-tile != 10 Mbp untiled across rescued windows"
        )
    sw54_del572 = [
        k
        for k, c in s_v13_m.items()
        if k[0] == "chr12"
        and k[1] == 6969576
        and len(k[2]) > 500
        and c[6] == "PASS"
        and "STATUS=StrongSomatic;" in c[7]
    ]
    sw54_snv_key = ("chr17", 82051625, "A", "G")
    if (
        not sw54_del572
        or sw54_del572[0] in s_v12_m
        or sw54_snv_key in s_v12_m
        or s_v13_m.get(sw54_snv_key, [""] * 8)[6] != "PASS"
        or "STATUS=StrongSomatic;" not in s_v13_m[sw54_snv_key][7]
        or s_off_m.get(sw54_del572[0]) != s_v13_m[sw54_del572[0]]
        or s_off_m.get(sw54_snv_key) != s_v13_m[sw54_snv_key]
    ):
        raise AssertionError(
            f"Issue #199 Switch 54 SEQC2 bilateral soft-clip rescue failed: del572={sw54_del572}, snv_v12={s_v12_m.get(sw54_snv_key)}, snv_v13={s_v13_m.get(sw54_snv_key)}, snv_off={s_off_m.get(sw54_snv_key)}"
        )

    ffpe_sw54_bed = os.path.join(p.work_tmp, "i199_ffpe_sw54.bed")
    with open(ffpe_sw54_bed, "w", encoding="utf-8") as fh:
        fh.write(
            "chr12\t6943850\t6944000\tffpe_s54_1\nchr12\t7083350\t7083500\tffpe_s54_2\n"
        )
    ffpe_v12_m = _index_vcf_by_key(
        cache.run_text(
            "i199_sw54_ffpe_v12",
            p.grch38_ref,
            ffpe_pair,
            [
                "-N",
                "FFX_T|FFX_N",
                "--preset",
                "wes",
                "--compat=v1.2",
                "--fisher",
                "--vcf-all-alleles",
                ffpe_sw54_bed,
            ],
            kind="somatic",
        )
    )
    ffpe_v13_m = _index_vcf_by_key(
        cache.run_text(
            "i199_sw54_ffpe_v13",
            p.grch38_ref,
            ffpe_pair,
            [
                "-N",
                "FFX_T|FFX_N",
                "--preset",
                "wes",
                "--compat=v1.3",
                "--fisher",
                "--vcf-all-alleles",
                ffpe_sw54_bed,
            ],
            kind="somatic",
        )
    )
    for ff_k in (("chr12", 6943923, "A", "T"), ("chr12", 7083429, "ATGG", "A")):
        f12 = dict(zip(ffpe_v12_m[ff_k][8].split(":"), ffpe_v12_m[ff_k][9].split(":")))
        f13 = dict(zip(ffpe_v13_m[ff_k][8].split(":"), ffpe_v13_m[ff_k][9].split(":")))
        if int(f13["VD"]) <= int(f12["VD"]) or int(f13["DP"]) <= int(f12["DP"]):
            raise AssertionError(
                f"Issue #199 Switch 54 24h FFPE bilateral soft-clip rescue failed at {ff_k}: v12={f12} vs v13={f13}"
            )

    # Switch 54 0% WT negative-control specificity across SampleB_QGN1.umi.bam, SampleB_ILM1.bam, & SRR6109262 (B7):
    ilm_b_bam = str(p.wave4_dir / "bam" / "SampleB_ILM1.bam")
    ilm_amp_bed = str(p.wave4_dir / "beds" / "ilm_twoprimer_grch38.amp8.bed")
    for wt_lbl, wt_bam, wt_args, wt_kind in (
        (
            "SampleB_QGN1",
            str(umi_dir / "SampleB_QGN1.umi.bam"),
            [
                "-N",
                "SampleB_QGN1",
                "--preset",
                "ctdna",
                "-a",
                "10:0.95",
                "-sp",
                "-t",
                spe_bed,
            ],
            "amplicon",
        ),
        (
            "SampleB_ILM1",
            ilm_b_bam,
            ["-N", "SampleB_ILM1", "--preset", "amplicon", ilm_amp_bed],
            "amplicon",
        ),
        (
            "SRR6109262_B7",
            dup_normal,
            ["-N", "B7", "--preset", "ctdna", dup_bed],
            "simple",
        ),
    ):
        wt_p12 = {
            k
            for k, c in _index_vcf_by_key(
                cache.run_text(
                    f"i199_wt_{wt_lbl}_v12",
                    p.grch38_ref,
                    wt_bam,
                    ["--compat=v1.2", *wt_args],
                    kind=wt_kind,
                )
            ).items()
            if c[6] == "PASS"
        }
        wt_p13 = {
            k
            for k, c in _index_vcf_by_key(
                cache.run_text(
                    f"i199_wt_{wt_lbl}_v13",
                    p.grch38_ref,
                    wt_bam,
                    ["--compat=v1.3", *wt_args],
                    kind=wt_kind,
                )
            ).items()
            if c[6] == "PASS"
        }
        if wt_p13 - wt_p12:
            raise AssertionError(
                f"Issue #199 Switch 54 added PASS FPs on 0% WT blank {wt_lbl}: {wt_p13 - wt_p12}"
            )

    # Switch 55 (`cigar_mnv_no_plus5_qcliff`):
    # 1) Real GIAB HG008 NovaSeq 4-bin Q23 cis-MNVs (`chr1:235466162 CC>TA`, `chr10:43546587 AA>CC`)
    #    phased as PASS Complex MNVs in `--compat=v1.3` vs split into single SNVs in frozen `--compat=v1.2`;
    # 2) Real COLO829 cis-MNV (`1:10024877 ACA>GCG` in NMNAT1 locus & `3:10043597 TGCA>GGCG`) phased in
    #    `--compat=v1.3` vs split in `--compat=v1.2`, rescuing `bcftools csq` missense `3T>3A` vs false `synonymous`!
    hg008_sw55_bed = os.path.join(p.work_tmp, "i199_hg008_sw55.bed")
    with open(hg008_sw55_bed, "w", encoding="utf-8") as fh:
        fh.write(
            "chr1\t235466100\t235466220\tsw55_q23_1\n"
            "chr10\t43546530\t43546640\tsw55_q23_2\n"
            "chr10\t90209350\t90209450\tsw56_noise_del\n"
        )
    h8_v12_m = _index_vcf_by_key(
        cache.run_text(
            "i199_hg008_v12_sw55_56",
            p.giab_ref,
            hg008_pair,
            [
                "-N",
                "HG008_T|HG008_N",
                "--compat=v1.2",
                "-c",
                "1",
                "-S",
                "2",
                "-E",
                "3",
                "-g",
                "4",
                "-z",
                "-f",
                "0.01",
                "--fisher",
                "--vcf-all-alleles",
                hg008_sw55_bed,
            ],
            kind="somatic",
        )
    )
    h8_v13_m = _index_vcf_by_key(
        cache.run_text(
            "i199_hg008_v13_sw55_56",
            p.giab_ref,
            hg008_pair,
            [
                "-N",
                "HG008_T|HG008_N",
                "--compat=v1.3",
                "-c",
                "1",
                "-S",
                "2",
                "-E",
                "3",
                "-g",
                "4",
                "-z",
                "-f",
                "0.01",
                "--fisher",
                "--vcf-all-alleles",
                hg008_sw55_bed,
            ],
            kind="somatic",
        )
    )
    for mnv_k, split_k in (
        (("chr1", 235466162, "CC", "TA"), ("chr1", 235466162, "C", "T")),
        (("chr10", 43546587, "AA", "CC"), ("chr10", 43546587, "A", "C")),
    ):
        if (
            mnv_k in h8_v12_m
            or split_k not in h8_v12_m
            or mnv_k not in h8_v13_m
            or h8_v13_m[mnv_k][6] != "PASS"
            or ";TYPE=Complex;" not in h8_v13_m[mnv_k][7]
        ):
            raise AssertionError(
                f"Issue #199 Switch 55 GIAB HG008 NovaSeq Q23 cis-MNV check failed for {mnv_k}: v12_split={h8_v12_m.get(split_k)}, v13_mnv={h8_v13_m.get(mnv_k)}"
            )

    colo_s1a_pair = f"{mm_colo_dir / 'colo829_s1a_tumor.bam'}|{mm_colo_dir / 'colo829_s1a_normal.bam'}"
    colo_sw55_bed = os.path.join(p.work_tmp, "i199_colo_sw55_56.bed")
    with open(colo_sw55_bed, "w", encoding="utf-8") as fh:
        fh.write("1\t10024850\t10024910\tsw55_mnv\n1\t10026000\t10026100\tsw56_ins\n")
    colo_v12_txt = cache.run_text(
        "i199_colo_s1a_v12",
        grch37_full_fa,
        colo_s1a_pair,
        [
            "-N",
            "COLO829|COLO829BL",
            "--compat=v1.2",
            "-c",
            "1",
            "-S",
            "2",
            "-E",
            "3",
            "-g",
            "4",
            "-z",
            "-f",
            "0.01",
            "--fisher",
            "--vcf-all-alleles",
            colo_sw55_bed,
        ],
        kind="somatic",
    )
    colo_v13_txt = cache.run_text(
        "i199_colo_s1a_v13",
        grch37_full_fa,
        colo_s1a_pair,
        [
            "-N",
            "COLO829|COLO829BL",
            "--compat=v1.3",
            "-c",
            "1",
            "-S",
            "2",
            "-E",
            "3",
            "-g",
            "4",
            "-z",
            "-f",
            "0.01",
            "--fisher",
            "--vcf-all-alleles",
            colo_sw55_bed,
        ],
        kind="somatic",
    )
    colo_v12_m = _index_vcf_by_key(colo_v12_txt)
    colo_v13_m = _index_vcf_by_key(colo_v13_txt)
    colo_mnv_k = ("1", 10024877, "ACA", "GCG")
    if (
        colo_mnv_k in colo_v12_m
        or ("1", 10024879, "A", "G") not in colo_v12_m
        or colo_mnv_k not in colo_v13_m
    ):
        raise AssertionError(
            f"Issue #199 Switch 55 COLO829 cis-MNV check failed: v12={list(colo_v12_m)}, v13={list(colo_v13_m)}"
        )
    csq_gff = os.path.join(p.work_tmp, "i199_colo_nmnat1_cds.gff3")
    with open(csq_gff, "w", encoding="utf-8") as fh:
        fh.write(
            "##gff-version 3\n"
            "1\tensembl\tgene\t10024871\t10024900\t.\t+\t.\tID=gene:ENSG00000173614;Name=NMNAT1;biotype=protein_coding\n"
            "1\tensembl\tmRNA\t10024871\t10024900\t.\t+\t.\tID=transcript:ENST00000377205;Parent=gene:ENSG00000173614;biotype=protein_coding\n"
            "1\tensembl\tCDS\t10024871\t10024900\t.\t+\t0\tID=CDS:ENSP00000366412;Parent=transcript:ENST00000377205\n"
        )
    csq_v12_out = subprocess.check_output(
        [
            "bcftools",
            "csq",
            "-l",
            "-p",
            "a",
            "--force",
            "-f",
            grch37_full_fa,
            "-g",
            csq_gff,
            "-",
        ],
        input=colo_v12_txt,
        stderr=subprocess.DEVNULL,
        text=True,
    )
    csq_v13_out = subprocess.check_output(
        [
            "bcftools",
            "csq",
            "-l",
            "-p",
            "a",
            "--force",
            "-f",
            grch37_full_fa,
            "-g",
            csq_gff,
            "-",
        ],
        input=colo_v13_txt,
        stderr=subprocess.DEVNULL,
        text=True,
    )
    if (
        "BCSQ=missense|NMNAT1|" in csq_v12_out
        or "BCSQ=missense|NMNAT1|ENST00000377205|protein_coding|+|3T>3A|10024877ACA>GCG"
        not in csq_v13_out
    ):
        raise AssertionError(
            f"Issue #199 Switch 55 bcftools csq missense rescue check failed:\nv12={csq_v12_out}\nv13={csq_v13_out}"
        )

    # Switch 56 (`somatic_is_noise_indel_strong`):
    # Concrete non-symbolic somatic indels with `is_noise`-zeroed normal (`VD_N == 0`) promote from
    # `STATUS=LikelySomatic` (`--compat=v1.2`) to `STATUS=StrongSomatic` (`--compat=v1.3`), while symbolic SVs stay untouched:
    h8_sw56_k = ("chr10", 90209410, "TC", "T")
    colo_sw56_k = ("1", 10026045, "C", "CA")
    if (
        "STATUS=LikelySomatic;" not in h8_v12_m.get(h8_sw56_k, [""] * 8)[7]
        or "STATUS=StrongSomatic;" not in h8_v13_m.get(h8_sw56_k, [""] * 8)[7]
        or "STATUS=LikelySomatic;" not in colo_v12_m.get(colo_sw56_k, [""] * 8)[7]
        or "STATUS=StrongSomatic;" not in colo_v13_m.get(colo_sw56_k, [""] * 8)[7]
    ):
        raise AssertionError(
            f"Issue #199 Switch 56 zeroed-normal indel StrongSomatic promotion failed: "
            f"hg008=({h8_v12_m.get(h8_sw56_k)}, {h8_v13_m.get(h8_sw56_k)}), colo=({colo_v12_m.get(colo_sw56_k)}, {colo_v13_m.get(colo_sw56_k)})"
        )

    def _index_symbolic_svs(vcf_text: str) -> dict[tuple[str, int, str, str, str], str]:
        sv_map: dict[tuple[str, int, str, str, str], str] = {}
        for ln in vcf_text.splitlines():
            if not ln or ln.startswith("#"):
                continue
            cols = ln.split("\t")
            if cols[4].startswith("<"):
                info = dict(x.split("=", 1) for x in cols[7].split(";") if "=" in x)
                sv_map[
                    (cols[0], int(cols[1]), info.get("END", ""), cols[3], cols[4])
                ] = info.get("STATUS", "")
        return sv_map

    sv_v12_map = _index_symbolic_svs(seqc2_v12_txt)
    sv_v13_map = _index_symbolic_svs(seqc2_v13_tiled_txt)
    sv_checked = 0
    for sv_k in sorted(set(sv_v12_map) & set(sv_v13_map)):
        if not sv_k[2] or not sv_v12_map[sv_k]:
            raise AssertionError(
                f"Issue #199 symbolic SV missing INFO/END or STATUS at {sv_k}"
            )
        if sv_v12_map[sv_k] != sv_v13_map[sv_k]:
            raise AssertionError(
                f"Issue #199 Switch 56 unexpectedly altered symbolic SV STATUS at {sv_k}: {sv_v12_map[sv_k]} -> {sv_v13_map[sv_k]}"
            )
        sv_checked += 1
    if sv_checked < 2 or not set(sv_v12_map).issubset(set(sv_v13_map)):
        raise AssertionError(
            f"Issue #199 Switch 56 symbolic SV check vacuous or altered v1.2 SV key set: checked={sv_checked}, v12={sv_v12_map}, v13={sv_v13_map}"
        )

    # Backfill Gaps 2, 5, 6 (#182 DRAGEN/UMI-tools/GRCh37 hotspots, #195/#196 Switches 51..53 + vartovcf pipe,
    # #176 noodles 0.120 BAM==CRAM + --csi parity) and Pillar B 5-cohort WT negative-control blanks:
    gap2_metrics = _run_gap2_multitool_umi_and_grch37_hotspots(
        p, cache, umi_dir, dup_bed, spe_bed, vd_r248q_vj
    )
    gap5_metrics = _run_gap5_switches51_53_and_vartovcf(p, cache, umi_dir, v120 / "ont")
    gap6_metrics = _run_gap6_noodles_cram_csi_matrix(
        p, cache, umi_dir, v120 / "hifi", v120 / "ont"
    )
    wt_blank_metrics: dict[str, int] = {}
    if ratchet_cells is not None:
        wt_blank_metrics = _record_wt_negative_controls(
            p, cache, ratchet_cells, metrics_lock, umi_dir, dup_bed, spe_bed
        )

    with metrics_lock:
        metrics["v120"] = {
            "mod13_r248q_vd_s42": vd_r248q_s42,
            "mod13_r248q_vd_vj": vd_r248q_vj,
            "mod13_r175h_vd1_rescued": True,
            "mod13_duplex_raw_som_pass": raw_som_pass,
            "mod13_duplex_cons_som_pass": dup_som_pass,
            "mod13_spe_raw_suppressed_calls": spe_raw_suppressed_total,
            "mod13_spe_mi_rescued_loci": spe_mi_rescued_total,
            "mod14_ffpe_ob_flagged": ffpe_ob_flagged,
            "mod14_ffpe_rtg_ob": ffpe_rtg_ob,
            "mod14_ffpe_rtg_lrn": ffpe_rtg_lrn,
            "mod14_ffpe_rtg_ann": ffpe_rtg_ann,
            "mod14_seqc2_0h_tp_preserved": tp_0h,
            "mod14_colo829_somatic_pass": colo_som_preserved,
            "i198_hotspot_lineage_and_asxl1_msi12_verified": True,
            "i199_switches_54_56_rwd_verified": True,
            "gap8_4tier_clinical_ladder_verified": True,
            "gap6_cram_csi_parity": gap6_metrics,
            "wt_negative_controls": wt_blank_metrics,
            **gap2_metrics,
            **gap5_metrics,
            **i204_metrics,
            **hifi_metrics,
            **ont_metrics,
            **rna_metrics,
        }
    print(
        f"  [PASS v1.2.x/v1.3.x Modalities 12-17 + Falsification & #197/#198/#199 RWD Gates] UMI(R248Q VD {vd_r248q_vj}->{vd_r248q_s42}, R175H VD=1 HOTSPOT PASS, DNMT3A/PIK3CA/CARD11/ASXL1 lineage & MSI12 rescue, B7/SampleB 0 WT FP) | "
        f"FFPE(FFX 24h FP {ffpe_rtg_ann[1]}->{ffpe_rtg_ob[1]}->{ffpe_rtg_lrn[1]} @ {ffpe_rtg_lrn[0]} TP, 0h/2h/6h/24h & COLO829 0 TP lost) | "
        f"compat(v1.1={vd_v11}, v1.2=1..53 vs v1.3=1..56 Sw54-56 verified) | "
        f"HiFi(HG002 {hifi_metrics['mod15_hifi_gt_tp']} TP, {hifi_metrics['mod15_hifi_phased_variants']} phased GT/PS, paired HapBias, FP {hifi_metrics['mod15_hifi_nmoff_fp']}->{hifi_metrics['mod15_hifi_gt_fp']}) | "
        f"ONT/ONT-UL(HG008 {ont_metrics['mod16_ont_som_rtg_tp']} TP + clonal escape, FP {ont_metrics['mod16_ont_som_nmoff_fp']}->{ont_metrics['mod16_ont_som_rtg_fp']}, ONT-UL {ont_metrics['mod16_ont_ul_gt_tp']} TP & {ont_metrics['mod16_ont_ul_phased_variants']} phased GT/PS + paired HapBias) | "
        f"RNA-Seq(GM24385 {rna_metrics['mod17_gm24385_tp']} TP & GM26105 {rna_metrics['mod17_gm26105_tp']} TP)"
    )


def run_suite_ablation(
    p: Paths,
    cache: RunCache,
    metrics: dict[str, object],
    metrics_lock: threading.Lock,
) -> None:
    print(
        "[Ablation] Compiling & running full-switch real-data (only_N, loo_N) ablation driver across 22 cases..."
    )
    drv_dir = os.path.join(p.work_tmp, "ablation_driver")
    os.makedirs(os.path.join(drv_dir, "src"), exist_ok=True)
    core_path = (p.root_dir / "crates" / "vardictrust-core").as_posix()

    hg002_w8_bed = os.path.join(drv_dir, "hg002_wave8.bed")
    with open(hg002_w8_bed, "w", encoding="utf-8") as fh:
        fh.write(
            "chr20\t19262980\t19263110\tw8_str\nchr20\t23748800\t23749000\tw8_amp\n"
        )
    hg008_w8_bed = os.path.join(drv_dir, "hg008_wave8.bed")
    with open(hg008_w8_bed, "w", encoding="utf-8") as fh:
        fh.write(
            "chr1\t56757650\t56757980\tw8_loh\nchr2\t81146200\t81146320\tw8_msi\nchr5\t82908780\t82908920\tw8_mnv\n"
        )

    manifest_path = os.path.join(drv_dir, "Cargo.toml")
    with open(manifest_path, "w", encoding="utf-8") as fh:
        fh.write(
            f'[package]\nname = "ablation_driver"\nversion = "0.1.0"\nedition = "2021"\n\n'
            f'[dependencies]\nvardictrust-core = {{ path = "{core_path}" }}\n'
        )

    rust_src = r"""
use std::env;
use vardictrust_core::config::{
    CompatProfile, Config, VcfThreshold, COMPAT_OFF, COMPAT_SWITCH_COUNT, COMPAT_VARDICTJAVA_1_8_3,
};

#[allow(clippy::too_many_arguments)]
fn run_mask(prof: CompatProfile, g4: &str, w4: &str, grch38: &str, giab: &str, hg19: &str, hg1k: &str, hg38: &str, b37: &str, vjb: &str, hg002_w8_bed: &str, hg008_w8_bed: &str, threads: usize, pstd_filter: bool) -> (usize, u64) {
    let mut total_rows = 0usize;
    let mut hash: u64 = 0xcbf29ce484222325;
    let fnv = |h: &mut u64, bytes: &[u8]| {
        for &b in bytes {
            *h ^= u64::from(b);
            *h = h.wrapping_mul(0x100000001b3);
        }
    };

    // 1. SEQC2 HCC1395|BL somatic slice + 2. GIAB HG002 germline -u + 3. BRCA2 adaptor + 4. Colo829 SV
    // + 5. Illumina paired amplicon + 6. SEQC2 HCC1395 unspanned lgins30 slice + 7. StrongLOH chr21 somatic LOH slice
    // + 8. SRR6109255 fgumi TP53 duplex slice (Switch 42) + 9. GIAB HG002 STR HICOV & +ins->+ins&X (Switches 43, 45, 48)
    // + 10. GIAB HG008-T|N cis MNV, <1% MSI12 stutter, & TCN-verified Fisher LOH (Switches 44, 46, 47, 48)
    // + 11. MCF7 rna_s6a HISAT2 spliced overhang slice (Switch 46)
    // + 12. Zero_in_DUPSV paired somatic SV slice (Switch 49 sv_downstream_vcf_interop)
    // + 13. SEQC2 HCC1395|BL >100 kbp SegDup slice (Switch 50 tile_span_100k)
    // + 14. SRR6109255 fgumi TP53 duplex -K slice (Switch 51 consensus_n_exempt_with_include_n)
    // + 15. N13532 -p 500bp-tiled pileup slice (Switch 53 pileup_left_align_sort_and_seam; Switch 52 exercised across Cases 2/10/13; Switches 54–55 across Cases 1/2/10/13)
    // + 16. COLO829 s1a paired somatic indel slice (Switch 56 somatic_is_noise_indel_strong)
    // + 17. GIAB HG008-T|N chr3:194680000-194685000 paired somatic SV slice (Switches 59–60 sv_filter_proper_pair_and_dovetail_dup & sv_filter_weak_unpaired_split_inv)
    // + 18. GIAB HG002.GRCh38.2x250 chr21:16859150-16859450 single-sample VCF slice with min_reads=2, vcf_min_vd=4, vcf_min_depth=3 (Switch 61 hi_check_bounded_by_af: chr21:16859316 G>GC DP=26 VD=2 AF=0.0769 HICNT=2 HICOV=2 HIAF=1.0000, present in both vardictjava and off)
    // + 19. GIAB HG002.GRCh38.2x250 chr21:20395000-20460000 single-sample long-span unpaired INV slice (Switch 62 sv_filter_long_unpaired_split_inv)
    // + 20. GIAB HG002.GRCh38.2x250 chr22:25317800-25318100 single-sample MNP slice (Switch 58 adjust_mnp_sclip_min_span_support live only_58 & loo_58)
    // + 21. SEQC2 FFX_24h chr9:137102260-137102320 paired somatic slice (Switch 63 somatic_likely_requires_tumor_af_gt_normal live only_63 & loo_63)
    // + 22. SEQC2 FFX_24h chr9:137228300-137229000 short-span (252 bp <= 3*125) weak unpaired <INV> slice (Switch 60 live loo_60 independent of Switch 62)
    let grch37_full = format!("{g4}/ref/grch37/human_g1k_v37.fasta");
    let cases: [(&str, String, Option<&str>, Option<String>, bool, bool, Vec<String>); 22] = [
        (
            grch38,
            format!("{g4}/seqc2/HCC1395.bam|{g4}/seqc2/HCC1395BL.bam"),
            Some("chr17:74747665-74765000"),
            None,
            false,
            false,
            Vec::new(),
        ),
        (
            giab,
            format!("{g4}/hg002/HG002.chr20.bam"),
            Some("chr20:10000001-10025000"),
            None,
            true,
            false,
            Vec::new(),
        ),
        (
            grch38,
            format!("{w4}/brca2_adaptor/adaptor_insertion.bam"),
            Some("chr13:32683877-32684023"),
            None,
            false,
            false,
            vec![
                "AGATCGGAAGAGCACACGTCTGAACTCCAGTCA".to_string(),
                "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT".to_string(),
            ],
        ),
        (
            hg19,
            format!("{vjb}/Colo829.chr20.DUPDiscSV.bam"),
            Some("chr20:47124929-47131802"),
            None,
            false,
            false,
            Vec::new(),
        ),
        (
            grch38,
            format!("{w4}/bam/SampleA_ILM1.bam|{w4}/bam/SampleB_ILM1.bam"),
            None,
            Some(format!("{w4}/beds/ilm_twoprimer_grch38.amp8.bed")),
            false,
            true,
            Vec::new(),
        ),
        (
            grch38,
            format!("{g4}/seqc2/HCC1395.bam"),
            Some("chr9:137114380-137114540"),
            None,
            false,
            false,
            Vec::new(),
        ),
        (
            hg1k,
            format!("{vjb}/TumorA.StrongLOH.chr21.bam|{vjb}/NormalA.StrongLOH.chr21.bam"),
            Some("21:11057800-11058100"),
            None,
            false,
            false,
            Vec::new(),
        ),
        (
            grch38,
            format!("{g4}/v120/umi/SRR6109255.tp53_duplex.bam"),
            Some("chr17:7674000-7675000"),
            None,
            false,
            false,
            Vec::new(),
        ),
        (
            giab,
            format!("{g4}/hg002/HG002.chr20.bam"),
            None,
            Some(hg002_w8_bed.to_string()),
            false,
            false,
            Vec::new(),
        ),
        (
            giab,
            format!("{g4}/hg008/HG008-T.slice.bam|{g4}/hg008/HG008-N.slice.bam"),
            None,
            Some(hg008_w8_bed.to_string()),
            false,
            false,
            Vec::new(),
        ),
        (
            hg38,
            format!("{g4}/multimodal/rna_s6a.bam"),
            Some("chr8:90534450-90534650"),
            None,
            false,
            false,
            Vec::new(),
        ),
        (
            hg19,
            format!("{vjb}/Zero_in_DUPSV_TUMOUR.bam|{vjb}/Zero_in_DUPSV_NORMAL.bam"),
            Some("chr19:290742-291636"),
            None,
            false,
            false,
            Vec::new(),
        ),
        (
            grch38,
            format!("{g4}/seqc2/HCC1395.bam|{g4}/seqc2/HCC1395BL.bam"),
            Some("chr17:81901393-82035000"),
            None,
            false,
            false,
            Vec::new(),
        ),
        (
            grch38,
            format!("{g4}/v120/umi/SRR6109255.tp53_duplex.bam"),
            Some("chr17:7674000-7675000"),
            None,
            false,
            false,
            vec!["__SW51_INCLUDE_N__".to_string()],
        ),
        (
            b37,
            format!("{vjb}/N13532.TwoDels1InsStringBoundError.bam"),
            Some("11:1279500-1281000"),
            None,
            false,
            false,
            vec!["__SW53_PILEUP_TILED__".to_string()],
        ),
        (
            grch37_full.as_str(),
            format!("{g4}/multimodal/colo829_s1a_tumor.bam|{g4}/multimodal/colo829_s1a_normal.bam"),
            Some("1:10026000-10026100"),
            None,
            false,
            false,
            Vec::new(),
        ),
        (
            giab,
            format!("{g4}/hg008/HG008-T.slice.bam|{g4}/hg008/HG008-N.slice.bam"),
            Some("chr3:194680000-194685000"),
            None,
            false,
            false,
            Vec::new(),
        ),
        (
            giab,
            format!("{g4}/hg002/HG002.GRCh38.2x250.bam"),
            Some("chr21:16859150-16859450"),
            None,
            false,
            false,
            vec!["__SW61_MIN_VD4__".to_string()],
        ),
        (
            giab,
            format!("{g4}/hg002/HG002.GRCh38.2x250.bam"),
            Some("chr21:20395000-20460000"),
            None,
            false,
            false,
            Vec::new(),
        ),
        (
            giab,
            format!("{g4}/hg002/HG002.GRCh38.2x250.bam"),
            Some("chr22:25317800-25318100"),
            None,
            false,
            false,
            Vec::new(),
        ),
        (
            grch38,
            format!("{g4}/v120/ffpe/FFX_IL_T_24h_1.slice.bam|{g4}/v120/ffpe/FFX_IL_N_24h_2.slice.bam"),
            Some("chr9:137102260-137102320"),
            None,
            false,
            false,
            Vec::new(),
        ),
        (
            grch38,
            format!("{g4}/v120/ffpe/FFX_IL_T_24h_1.slice.bam"),
            Some("chr9:137228300-137229000"),
            None,
            false,
            false,
            Vec::new(),
        ),
    ];

    for (rfa, bam, reg, bed, u_mode, is_amp, adapt) in &cases {
        let is_sw51_inc_n = adapt.first().is_some_and(|s| s == "__SW51_INCLUDE_N__");
        let is_sw53_pileup = adapt.first().is_some_and(|s| s == "__SW53_PILEUP_TILED__");
        let is_sw61_min_vd4 = adapt.first().is_some_and(|s| s == "__SW61_MIN_VD4__");
        let real_adapt: Vec<String> = if is_sw51_inc_n || is_sw53_pileup || is_sw61_min_vd4 {
            Vec::new()
        } else {
            adapt.clone()
        };
        let is_hg008_w8 = bed.as_deref().is_some_and(|b| b.ends_with("hg008_wave8.bed"));
        let mut cfg = Config {
            reference: (*rfa).to_string(),
            bam: bam.clone(),
            sample: if bam.contains('|') { "TUMOR|NORMAL".to_string() } else { "SAMPLE;1".to_string() },
            sample_explicit: true,
            region: reg.map(str::to_string),
            bed: bed.clone(),
            zero_based: true,
            zero_based_defined: true,
            freq: if is_hg008_w8 { 0.005 } else { 0.01 },
            af_threshold: if is_hg008_w8 { 0.005 } else { 0.01 },
            vcf_af: is_hg008_w8.then(|| VcfThreshold::new(0.005)),
            fisher: !is_sw53_pileup,
            vcf_all_alleles: !is_sw53_pileup,
            emit_intermediate: is_sw53_pileup,
            pileup: is_sw53_pileup,
            tile_size: is_sw53_pileup.then_some(500),
            include_n: is_sw51_inc_n,
            unique_mode_alignment_enabled: *u_mode,
            amplicon: is_amp.then(|| "10:0.95".to_string()),
            adaptor: real_adapt.clone(),
            threads: if is_sw53_pileup { 1 } else { threads },
            compat: prof,
            vcf_pstd_filter: pstd_filter,
            ..Config::default()
        };
        if bed.is_some() && !*is_amp {
            cfg.col_chr = 0;
            cfg.col_start = 1;
            cfg.col_end = 2;
            cfg.col_seg_start = 1;
            cfg.col_seg_end = 2;
            cfg.col_gene = Some(3);
            cfg.column_for_chromosome = Some(0);
        }
        if is_sw61_min_vd4 {
            cfg.min_reads = 2;
            cfg.vcf_min_vd = Some(VcfThreshold::new(4));
            cfg.vcf_min_depth = Some(VcfThreshold::new(3));
        }
        if bam.contains("StrongLOH.chr21.bam") {
            cfg.min_reads = 2;
            cfg.map_qual = Some(10);
        }
        if bam.contains("Zero_in_DUPSV_TUMOUR.bam") {
            cfg.freq = 0.001;
            cfg.af_threshold = 0.001;
            cfg.extension_nuc = 3;
            cfg.sv_min_len = 50;
        }
        if *is_amp && !prof.paired_somatic_amplicon {
            let mut sink = Vec::new();
            assert!(
                matches!(
                    vardictrust_core::run_with_writer(&cfg, &mut sink),
                    Err(vardictrust_core::types::VardictError::Unsupported(_))
                ),
                "expected paired amplicon VCF to return VardictError::Unsupported when paired_somatic_amplicon=false"
            );
            fnv(&mut hash, b"ERR_UNSUPPORTED_378\n");
            continue;
        }
        if !real_adapt.is_empty() {
            cfg.include_n = true;
            cfg.base_qual = 25.0;
        }
        let mut out = Vec::new();
        vardictrust_core::run_with_writer(&cfg, &mut out).expect("ablation run_with_writer");
        for line in out.split(|&b| b == b'\n') {
            if !line.is_empty() && line[0] != b'#' {
                total_rows += 1;
                fnv(&mut hash, line);
                fnv(&mut hash, b"\n");
            } else if line.starts_with(b"##FORMAT=<ID=AD,") {
                fnv(&mut hash, line);
            }
        }
    }
    (total_rows, hash)
}

fn main() {
    let args: Vec<String> = env::args().collect();
    assert!(args.len() >= 12, "ablation_driver expected >= 11 arguments, got {}", args.len() - 1);
    let (g4, w4, grch38, giab, hg19, hg1k, hg38, b37, vjb, hg002_w8_bed, hg008_w8_bed) = (
        &args[1], &args[2], &args[3], &args[4], &args[5], &args[6], &args[7], &args[8], &args[9], &args[10], &args[11],
    );
    let threads: usize = args.get(12).and_then(|s| s.parse().ok()).unwrap_or(4).max(1);
    let switches = CompatProfile::all_switches();
    assert_eq!(switches.len(), COMPAT_SWITCH_COUNT);

    let (vj_rows, vj_hash) = run_mask(COMPAT_VARDICTJAVA_1_8_3, g4, w4, grch38, giab, hg19, hg1k, hg38, b37, vjb, hg002_w8_bed, hg008_w8_bed, threads, true);
    let (off_rows, off_hash) = run_mask(COMPAT_OFF, g4, w4, grch38, giab, hg19, hg1k, hg38, b37, vjb, hg002_w8_bed, hg008_w8_bed, threads, true);
    assert_ne!(vj_hash, off_hash, "COMPAT_OFF must differ from COMPAT_VARDICTJAVA_1_8_3 on real data");

    let mut active_deltas = 0usize;
    let mut loo33 = (0usize, 0u64);
    let mut loo37 = (0usize, 0u64);
    for spec in &switches {
        let idx = spec.index;
        let sw_num = idx + 1;
        let only_p = CompatProfile::only_switch(idx).expect("only_switch");
        let loo_p = CompatProfile::without_switch(idx).expect("without_switch");
        // Switch 57 only acts when `vcf_pstd_filter=false`, so exercise its
        // only/loo pair with the filter disabled; every other switch keeps the default.
        let pstd_filter = spec.index != 56;
        let (_o_rows, o_hash) = run_mask(only_p, g4, w4, grch38, giab, hg19, hg1k, hg38, b37, vjb, hg002_w8_bed, hg008_w8_bed, threads, pstd_filter);
        let (l_rows, l_hash) = run_mask(loo_p, g4, w4, grch38, giab, hg19, hg1k, hg38, b37, vjb, hg002_w8_bed, hg008_w8_bed, threads, pstd_filter);
        // `vcf_pstd_filter` also changes single-sample output without Switch 57, so
        // compare switch 57 against references run with the same flag value.
        let (ref_o_hash, ref_l_hash) = if pstd_filter {
            (vj_hash, off_hash)
        } else {
            let (_, a) = run_mask(COMPAT_VARDICTJAVA_1_8_3, g4, w4, grch38, giab, hg19, hg1k, hg38, b37, vjb, hg002_w8_bed, hg008_w8_bed, threads, false);
            let (_, b) = run_mask(COMPAT_OFF, g4, w4, grch38, giab, hg19, hg1k, hg38, b37, vjb, hg002_w8_bed, hg008_w8_bed, threads, false);
            (a, b)
        };
        if o_hash != ref_o_hash || l_hash != ref_l_hash {
            active_deltas += 1;
        }
        if sw_num == 33 {
            loo33 = (l_rows, l_hash);
        }
        if sw_num == 37 {
            loo37 = (l_rows, l_hash);
        }
        if (39..=50).contains(&sw_num) || sw_num == 52 || (54..=63).contains(&sw_num) {
            assert!(
                o_hash != ref_o_hash && l_hash != ref_l_hash,
                "Switch {sw_num} ({}) must exhibit live real-BAM only_{sw_num} & loo_{sw_num} deltas (o_diff={}, l_diff={})",
                spec.name,
                o_hash != ref_o_hash,
                l_hash != ref_l_hash,
            );
        } else if sw_num == 51 {
            let (_, prereq_h) = run_mask(CompatProfile::from_mask(1u128 << 41), g4, w4, grch38, giab, hg19, hg1k, hg38, b37, vjb, hg002_w8_bed, hg008_w8_bed, threads, true);
            let (_, coupled_h) = run_mask(CompatProfile::from_mask((1u128 << 41) | (1u128 << 50)), g4, w4, grch38, giab, hg19, hg1k, hg38, b37, vjb, hg002_w8_bed, hg008_w8_bed, threads, true);
            assert!(
                coupled_h != prereq_h && l_hash != off_hash,
                "Switch 51 ({}) must exhibit live real-BAM coupled {{41,50}} & loo_51 deltas (c_diff={}, l_diff={})",
                spec.name,
                coupled_h != prereq_h,
                l_hash != off_hash,
            );
        } else if sw_num == 53 {
            let prereq_m = (1u128 << 14) | (1u128 << 34);
            let (_, prereq_h) = run_mask(CompatProfile::from_mask(prereq_m), g4, w4, grch38, giab, hg19, hg1k, hg38, b37, vjb, hg002_w8_bed, hg008_w8_bed, threads, true);
            let (_, coupled_h) = run_mask(CompatProfile::from_mask(prereq_m | (1u128 << 52)), g4, w4, grch38, giab, hg19, hg1k, hg38, b37, vjb, hg002_w8_bed, hg008_w8_bed, threads, true);
            assert!(
                coupled_h != prereq_h && l_hash != off_hash,
                "Switch 53 ({}) must exhibit live real-BAM coupled {{14,34,52}} & loo_53 deltas (c_diff={}, l_diff={})",
                spec.name,
                coupled_h != prereq_h,
                l_hash != off_hash,
            );
        }
    }
    println!(
        "{{\"switches\":{},\"vj_rows\":{},\"off_rows\":{},\"active_deltas\":{},\"loo_33_rows\":{},\"loo_37_rows\":{}}}",
        switches.len(), vj_rows, off_rows, active_deltas, loo33.0, loo37.0
    );
}
"""
    with open(os.path.join(drv_dir, "src", "main.rs"), "w", encoding="utf-8") as fh:
        fh.write(rust_src)

    env = os.environ.copy()
    env["CARGO_BUILD_JOBS"] = str(cache.threads_per_job)
    env["RAYON_NUM_THREADS"] = str(cache.threads_per_job)
    tgt_dir = os.path.join(p.work_tmp, "ablation_target")
    with cache.sem:
        _write_locked_ablation_cargo_lock(
            p.root_dir / "Cargo.lock",
            os.path.join(drv_dir, "Cargo.lock"),
            manifest_path,
            env,
        )
        subprocess.run(
            [
                "cargo",
                "build",
                "-q",
                "--release",
                "--locked",
                "--offline",
                "--manifest-path",
                manifest_path,
                "--target-dir",
                tgt_dir,
            ],
            env=env,
            check=True,
        )
        drv_bin = os.path.join(tgt_dir, "release", "ablation_driver")
        out_json = subprocess.check_output(
            [
                drv_bin,
                str(p.g4_dir),
                str(p.wave4_dir),
                p.grch38_ref,
                p.giab_ref,
                p.fa_hg19,
                p.fa_hg1k,
                p.fa_hg38,
                p.fa_b37,
                p.vj_bams,
                hg002_w8_bed,
                hg008_w8_bed,
                str(cache.threads_per_job),
            ],
            env=env,
            text=True,
        ).strip()
    shutil.rmtree(tgt_dir, ignore_errors=True)
    ab_data = json.loads(out_json.splitlines()[-1])
    if (
        ab_data["switches"] != 68
        or ab_data["off_rows"] < 60
        or ab_data["active_deltas"] < 30
    ):
        raise AssertionError(f"68-switch real-data ablation check failed: {ab_data}")

    # Suite 6 Case 13 live RSS & wall-time speedup probe (`Switch 50` `100 kbp` auto-tiling vs `10 Mbp` untiled)
    seqc2_bed = os.path.join(str(p.g4_dir), "seqc2", "slices.bed")
    seqc2_pair = f"{p.g4_dir}/seqc2/HCC1395.bam|{p.g4_dir}/seqc2/HCC1395BL.bam"
    r1m_bam = os.path.join(p.vj_bams, "NA24631_sorted.chr1.1000k.bam")
    st_seqc2_100k = os.path.join(drv_dir, "seqc2_100k.stats.json")
    st_seqc2_10m = os.path.join(drv_dir, "seqc2_10m.stats.json")
    st_r1m_100k = os.path.join(drv_dir, "r1m_100k.stats.json")
    st_r1m_10m = os.path.join(drv_dir, "r1m_10m.stats.json")
    probe_th = str(cache.threads_per_job)
    with cache.sem:
        subprocess.run(
            [
                p.vdr_bin,
                "-G",
                p.grch38_ref,
                "-b",
                seqc2_pair,
                "-c",
                "1",
                "-S",
                "2",
                "-E",
                "3",
                "-g",
                "4",
                "-z",
                "-f",
                "0.01",
                "--fisher",
                "--compat=off",
                "-th",
                probe_th,
                "--stats-json",
                st_seqc2_100k,
                "--output",
                "/dev/null",
                seqc2_bed,
            ],
            check=True,
            timeout=300,
        )
        subprocess.run(
            [
                p.vdr_bin,
                "-G",
                p.grch38_ref,
                "-b",
                seqc2_pair,
                "-c",
                "1",
                "-S",
                "2",
                "-E",
                "3",
                "-g",
                "4",
                "-z",
                "-f",
                "0.01",
                "--fisher",
                "--compat=off",
                "--tile-size",
                "10000000",
                "-th",
                probe_th,
                "--stats-json",
                st_seqc2_10m,
                "--output",
                "/dev/null",
                seqc2_bed,
            ],
            check=True,
            timeout=300,
        )
        subprocess.run(
            [
                p.vdr_bin,
                "-G",
                p.fa_b37,
                "-b",
                r1m_bam,
                "-R",
                "1:1-1000000",
                "-f",
                "0.01",
                "--compat=off",
                "-th",
                "1",
                "--stats-json",
                st_r1m_100k,
                "--output",
                "/dev/null",
            ],
            check=True,
            timeout=300,
        )
        subprocess.run(
            [
                p.vdr_bin,
                "-G",
                p.fa_b37,
                "-b",
                r1m_bam,
                "-R",
                "1:1-1000000",
                "-f",
                "0.01",
                "--compat=off",
                "--tile-size",
                "10000000",
                "-th",
                "1",
                "--stats-json",
                st_r1m_10m,
                "--output",
                "/dev/null",
            ],
            check=True,
            timeout=300,
        )
    with open(st_seqc2_100k, encoding="utf-8") as fh:
        js_s_100k = json.load(fh)
    with open(st_seqc2_10m, encoding="utf-8") as fh:
        js_s_10m = json.load(fh)
    with open(st_r1m_100k, encoding="utf-8") as fh:
        js_r_100k = json.load(fh)
    with open(st_r1m_10m, encoding="utf-8") as fh:
        js_r_10m = json.load(fh)
    r1m_rss_100k = js_r_100k.get("peak_rss_kb", 0)
    r1m_rss_10m = js_r_10m.get("peak_rss_kb", 0)
    if (
        js_s_100k["tiles_count"] <= js_s_10m["tiles_count"]
        or js_r_100k["tiles_count"] != 10
        or js_r_10m["tiles_count"] != 1
        or r1m_rss_100k <= 0
        or r1m_rss_10m <= 0
        or r1m_rss_100k >= r1m_rss_10m
    ):
        raise AssertionError(
            f"Switch 50 tiles_count/RSS check failed: seqc2={js_s_100k['tiles_count']} vs {js_s_10m['tiles_count']}, "
            f"r1m={js_r_100k['tiles_count']} vs {js_r_10m['tiles_count']}, "
            f"r1m_rss={js_r_100k.get('peak_rss_kb')} vs {js_r_10m.get('peak_rss_kb')}"
        )
    ab_data.update(
        {
            "seqc2_tiles_100k": js_s_100k["tiles_count"],
            "seqc2_tiles_10m": js_s_10m["tiles_count"],
            "seqc2_ms_100k": js_s_100k["elapsed_ms"],
            "seqc2_ms_10m": js_s_10m["elapsed_ms"],
            "seqc2_rss_kb_100k": js_s_100k.get("peak_rss_kb", 0),
            "seqc2_rss_kb_10m": js_s_10m.get("peak_rss_kb", 0),
            "r1m_rss_kb_100k": js_r_100k.get("peak_rss_kb", 0),
            "r1m_rss_kb_10m": js_r_10m.get("peak_rss_kb", 0),
        }
    )

    with metrics_lock:
        metrics["ablation"] = ab_data
    print(
        f"  [PASS Ablation] {ab_data['switches']}/{ab_data['switches']} only_N & loo_N masks green across 22 cases "
        f"(vj={ab_data['vj_rows']} -> off={ab_data['off_rows']} rows, active_deltas={ab_data['active_deltas']}, "
        f"loo_33={ab_data['loo_33_rows']}, loo_37={ab_data['loo_37_rows']}, "
        f"SEQC2 {js_s_10m['elapsed_ms']}ms->{js_s_100k['elapsed_ms']}ms [{js_s_10m['tiles_count']}->{js_s_100k['tiles_count']} tiles], "
        f"R1M RSS {js_r_10m.get('peak_rss_kb', 0)}->{js_r_100k.get('peak_rss_kb', 0)} KiB)"
    )


def _filter_pass_sv_vcf(
    raw_vcf_path: str,
    out_vcf_gz: str,
    *,
    somatic_only: bool,
) -> None:
    """Filter VarDictRust VCF strictly to PASS (and somatic STATUS when paired), sort, bgzip, tabix."""
    tmp_filt = out_vcf_gz + ".unsorted.vcf"
    tmp_sorted = out_vcf_gz + ".sorted.vcf"
    opener = gzip.open if raw_vcf_path.endswith(".gz") else open
    try:
        with opener(raw_vcf_path, "rt", encoding="utf-8") as fin, open(
            tmp_filt, "w", encoding="utf-8"
        ) as fout:
            for line in fin:
                if line.startswith("#"):
                    fout.write(line)
                    continue
                cols = line.split("\t", 8)
                if len(cols) < 8:
                    continue
                if cols[6] != "PASS":
                    continue
                if somatic_only:
                    info_toks = cols[7].split(";")
                    status = ""
                    for tok in info_toks:
                        if tok.startswith("STATUS="):
                            status = tok.split("=", 1)[1].strip()
                            break
                    if status not in ("StrongSomatic", "LikelySomatic"):
                        continue
                fout.write(line)
        try:
            subprocess.run(
                ["bcftools", "sort", "-O", "v", "-o", tmp_sorted, tmp_filt],
                check=True,
                text=True,
                stdout=subprocess.DEVNULL,
                stderr=subprocess.PIPE,
            )
        except subprocess.CalledProcessError as exc:
            raise RuntimeError(
                f"bcftools sort failed on {tmp_filt} (rc={exc.returncode}): {exc.stderr or ''}"
            ) from exc
        with open(out_vcf_gz, "wb") as gz_out:
            subprocess.run(["bgzip", "-c", tmp_sorted], check=True, stdout=gz_out)
        subprocess.run(["tabix", "-p", "vcf", "-f", out_vcf_gz], check=True)
    finally:
        for tmp_p in (tmp_filt, tmp_sorted):
            if os.path.exists(tmp_p):
                os.remove(tmp_p)


def run_suite_sv_ratchet(
    p: Paths,
    cache: RunCache,
    metrics: dict[str, object],
    metrics_lock: threading.Lock,
    ratchet_cells: dict[str, dict[str, object]] | None = None,
) -> None:
    """Suite 6: Multi-chrom Truvari SV 4-quadrant ratchets across HG002 v5.0q_stvar and HG008 V0.6."""
    truvari_bin = resolve_truvari_bin()
    if not truvari_bin:
        raise RuntimeError(
            "truvari not found (set TRUVARI_BIN to executable or bin dir, or install truvari-env)"
        )
    g4 = str(p.g4_dir)
    hg002_bam = os.path.join(g4, "hg002", "HG002.GRCh38.2x250.bam")
    hg002_truth = os.path.join(g4, "hg002", "truth", "HG002_GRCh38_v5.0q_stvar.vcf.gz")
    hg002_bench_bed = os.path.join(
        g4, "hg002", "truth", "HG002_GRCh38_v5.0q_stvar.benchmark.bed"
    )
    hg002_c21_bed = str(p.root_dir / "harness" / "ratchets" / "hg002_chr21_15m_25m_sv.bed")
    hg002_mc_bed = str(p.root_dir / "harness" / "ratchets" / "hg002_multichrom_sv.bed")

    hg008_t = os.path.join(g4, "hg008", "HG008-T.slice.bam")
    hg008_n = os.path.join(g4, "hg008", "HG008-N.slice.bam")
    hg008_slices = os.path.join(g4, "hg008", "slices.bed")
    hg008_truth = os.path.join(
        g4,
        "hg008",
        "truth",
        "GRCh38_HG008-T-V0.6_somatic-stvar_PASS.draftbenchmark.vcf.gz",
    )
    hg008_bench_bed = os.path.join(
        g4,
        "hg008",
        "truth",
        "GRCh38_HG008-T-V0.6_somatic-stvar-clonal_and_subclonal.draftbenchmark.bed",
    )

    sv_specs = [
        (
            "hg002_chr21_15m_25m",
            "GIAB_HG002_chr21_15m_25m_sv",
            p.grch38_ref,
            hg002_bam,
            "HG002",
            "HG002",
            False,
            hg002_c21_bed,
            hg002_truth,
            hg002_bench_bed,
            [hg002_bam, hg002_c21_bed, hg002_truth, hg002_bench_bed],
        ),
        (
            "hg002_multichrom",
            "GIAB_HG002_multichrom_sv",
            p.grch38_ref,
            hg002_bam,
            "HG002",
            "HG002",
            False,
            hg002_mc_bed,
            hg002_truth,
            hg002_bench_bed,
            [hg002_bam, hg002_mc_bed, hg002_truth, hg002_bench_bed],
        ),
        (
            "hg008_slices_v06",
            "GIAB_HG008_slices_v06_sv",
            p.giab_ref,
            f"{hg008_t}|{hg008_n}",
            "HG008T|HG008N",
            "HG008T",
            True,
            hg008_slices,
            hg008_truth,
            hg008_bench_bed,
            [hg008_t, hg008_n, hg008_slices, hg008_truth, hg008_bench_bed],
        ),
    ]

    sv_root = os.path.join(p.work_tmp, "sv_ratchet")
    os.makedirs(sv_root, exist_ok=True)
    sv_summary: dict[str, object] = {}
    pinned_shas_by_slug: dict[str, dict[str, str]] = {}
    for spec in sv_specs:
        pinned_shas_by_slug[spec[0]] = _pin_input_shas(p, spec[10])

    def _run_one_cell(spec: tuple, sv_mode: str) -> None:
        (
            slug,
            cohort,
            ref_fa,
            bam_spec,
            sample_arg,
            comp_sample,
            somatic_only,
            slice_bed,
            truth_vcf,
            bench_bed,
            _input_files,
        ) = spec
        cell_id = f"rwd_sv_{slug}_{sv_mode}"
        cell_dir = os.path.join(sv_root, cell_id)
        os.makedirs(cell_dir, exist_ok=True)
        raw_vcf = os.path.join(cell_dir, "raw.vcf")
        pass_vcf_gz = os.path.join(cell_dir, "pass.vcf.gz")
        stats_json = os.path.join(cell_dir, "stats.json")
        inter_bed = os.path.join(cell_dir, "inter.bed")
        tr_out = os.path.join(cell_dir, "truvari")
        if os.path.exists(tr_out):
            shutil.rmtree(tr_out)

        cmd = [
            p.vdr_bin,
            "-G",
            ref_fa,
            "-b",
            bam_spec,
            "-N",
            sample_arg,
            "--preset",
            "wgs",
            "--compat=off",
            f"--sv={sv_mode}",
            "--stats-json",
            stats_json,
            "--output",
            raw_vcf,
            "-c",
            "1",
            "-S",
            "2",
            "-E",
            "3",
            "-z",
            "-th",
            str(cache.threads_per_job),
            slice_bed,
        ]
        if somatic_only:
            cmd.append("--fisher")
        t_start = time.monotonic()
        with cache.sem:
            with cache._lock:
                cache.logical_requests += 1
                cache.unique_spawns += 1
            subprocess.run(cmd, check=True)
        elapsed_s = round(time.monotonic() - t_start, 2)

        _filter_pass_sv_vcf(raw_vcf, pass_vcf_gz, somatic_only=somatic_only)

        slice_ivs = confusion_ratchet.parse_bed_intervals(slice_bed)
        bench_ivs = confusion_ratchet.parse_bed_intervals(bench_bed)
        inter_ivs = confusion_ratchet.intersect_intervals_with_bed(slice_ivs, bench_ivs)
        with open(inter_bed, "w", encoding="utf-8") as bfh:
            for chrom in sorted(inter_ivs):
                for s0, e0 in inter_ivs[chrom]:
                    bfh.write(f"{chrom}\t{s0}\t{e0}\n")

        # Do NOT pass --passonly: HG002_GRCh38_v5.0q_stvar.vcf.gz uses FILTER='.' while
        # pass_vcf_gz is already strictly filtered to PASS (and somatic STATUS when paired).
        tr_cmd = [
            truvari_bin,
            "bench",
            "-b",
            truth_vcf,
            "-c",
            pass_vcf_gz,
            "-f",
            ref_fa,
            "--includebed",
            inter_bed,
            "--cSample",
            comp_sample,
            "--sizemin",
            "50",
            "--sizefilt",
            "50",
            "--refdist",
            "500",
            "--pctsize",
            "0.7",
            "--pctseq",
            "0",
            "-o",
            tr_out,
        ]
        try:
            subprocess.run(
                tr_cmd,
                check=True,
                text=True,
                stdout=subprocess.DEVNULL,
                stderr=subprocess.PIPE,
            )
        except subprocess.CalledProcessError as exc:
            raise RuntimeError(
                f"truvari bench failed for {cell_id} (rc={exc.returncode}): {exc.stderr or ''}"
            ) from exc
        quad_data = confusion_ratchet.compute_truvari_quadrants(
            tr_out, truth_vcf, inter_ivs
        )
        qs = quad_data["quadrants"]
        if qs["tp_baseline"] + qs["fn"] <= 0:
            raise AssertionError(
                f"{cell_id}: degenerate truth count TP+FN=0 (check FILTER/BED intersection)"
            )
        sv_caps_payload: dict[str, object] = {}
        if os.path.isfile(stats_json):
            st = json.loads(Path(stats_json).read_text(encoding="utf-8"))
            sv_caps_payload = st.get("sv_caps") or {}
        if ratchet_cells is not None:
            entry: dict[str, object] = {
                "cohort": cohort,
                "mode": f"{'somatic' if somatic_only else 'simple'}_sv_{sv_mode}",
                "compat_tier": "off",
                "lock_policy": "monotonic",
                "cell_kind": "truth_sv",
                "input_sha256": dict(pinned_shas_by_slug[slug]),
                **quad_data,
            }
            with metrics_lock:
                ratchet_cells[cell_id] = entry
        with metrics_lock:
            sv_summary[cell_id] = {
                "elapsed_s": elapsed_s,
                **qs,
                "sv_caps_nonzero": {
                    k: v
                    for k, v in sv_caps_payload.items()
                    if isinstance(v, int) and not isinstance(v, bool) and v > 0
                },
            }
        print(
            f"  [PASS SV Ratchet] {cell_id}: TP={qs['tp_baseline']}/{qs['tp_call']} "
            f"FP={qs['fp']} FN={qs['fn']} TN={qs['tn_bases']} ({elapsed_s}s)",
            flush=True,
        )

    jobs = [(spec, mode) for spec in sv_specs for mode in ("local", "graph", "full")]
    with concurrent.futures.ThreadPoolExecutor(
        max_workers=max(1, min(len(jobs), cache.max_engine_jobs))
    ) as pool:
        futs = [pool.submit(_run_one_cell, spec, mode) for spec, mode in jobs]
        for fut in futs:
            fut.result()

    with metrics_lock:
        metrics["sv_ratchet"] = sv_summary


def ratchet_required(
    skip_ratchet_check: bool, ratchet_cells: Mapping[str, object], suite: str
) -> bool:
    """Fail-closed: --suite all and sv_ratchet always verify the RWD ratchet."""
    if skip_ratchet_check:
        return False
    return bool(ratchet_cells) or suite in ("all", "sv_ratchet")


def _validate_output_file_arg(
    raw_path: str, flag_name: str, forbidden_dirs: tuple[Path, ...]
) -> Path:
    if not raw_path or "\x00" in raw_path:
        raise ValueError(f"invalid {flag_name} path: {raw_path!r}")
    target_real = os.path.realpath(raw_path)
    parent_real = os.path.realpath(os.path.dirname(target_real))
    if (
        os.path.commonpath([parent_real, target_real]) != parent_real
        or target_real == parent_real
    ):
        raise ValueError(f"{flag_name} path escapes parent directory: {raw_path!r}")
    for forbidden_dir in forbidden_dirs:
        forb_real = os.path.realpath(os.fspath(forbidden_dir))
        if os.path.commonpath([forb_real, target_real]) == forb_real:
            raise ValueError(
                f"refusing to write {flag_name} inside protected directory {forbidden_dir}"
            )
    return Path(target_real)


def run_suite_hybrid(
    p: Paths,
    cache: RunCache,
    rtg_eval: RtgEvaluator,
    metrics: dict[str, object],
    metrics_lock: threading.Lock,
) -> None:
    """PR-D (#261) Switch 66 real-data multi-platform / hybrid gate (HG002 + HG008)."""
    truvari_bin = resolve_truvari_bin()
    if not truvari_bin:
        raise RuntimeError(
            "truvari not found (set TRUVARI_BIN to executable or bin dir, or install truvari-env)"
        )
    print(
        "[Hybrid] Running PR-D (#261) Switch 66 multi-platform real-data gates (HG002 + HG008)..."
    )
    hyb_dir = os.path.join(p.work_tmp, "hybrid_suite")
    os.makedirs(hyb_dir, exist_ok=True)
    bed4 = ["-c", "1", "-S", "2", "-E", "3", "-g", "4", "-z", "1"]

    ilmn = str(p.g4_dir / "hg002" / "HG002.chr20.bam")
    hifi = str(p.g4_dir / "v120" / "hifi" / "HG002.hifi.chr20_10_11p5M.bam")
    ont = str(p.g4_dir / "v120" / "ont" / "HG002.ont_ul.chr20_10_11p5M.bam")
    rna = str(p.g4_dir / "v120" / "rnaseq" / "GM24385.star.chr20_slice.bam")
    reg_bed = str(p.g4_dir / "v120" / "hifi" / "hg002_longread_chr20.bed")
    eval_bed = str(p.g4_dir / "v120" / "ont" / "hg002_eval.bed")
    truth_vcf = str(
        p.g4_dir / "hg002" / "truth" / "HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz"
    )

    def _run_direct(label: str, args: list[str]) -> str:
        out_vcf = os.path.join(hyb_dir, f"{label}.vcf")
        cmd = [
            p.vdr_bin,
            "-G",
            p.giab_ref,
            "-th",
            str(cache.threads_per_job),
            "--output",
            out_vcf,
            *args,
        ]
        with cache.sem:
            with cache._lock:
                cache.logical_requests += 1
                cache.unique_spawns += 1
            subprocess.run(cmd, check=True)
        with open(out_vcf, "r", encoding="utf-8") as fh:
            return fh.read()

    def _eval_hg002(label: str, vcf_txt: str) -> tuple[int, int, int, float, int, int]:
        raw_vcf = os.path.join(hyb_dir, f"{label}.vcf")
        gz_vcf = raw_vcf + ".gz"
        with open(raw_vcf, "w", encoding="utf-8") as fh:
            fh.write(vcf_txt)
        with open(gz_vcf, "wb") as gz_out:
            subprocess.run(["bgzip", "-c", raw_vcf], check=True, stdout=gz_out)
        subprocess.run(["tabix", "-f", "-p", "vcf", gz_vcf], check=True)
        (tp, fp, fn, f1, _best), _snp, _ind, ev_dir = rtg_eval.run_vcfeval(
            f"hyb_{label}",
            truth_vcf,
            gz_vcf,
            eval_bed,
            p.sdf_giab,
            squash_ploidy=False,
        )
        hybrid_filt_sites: set[tuple[str, str, str, str]] = set()
        rna_only_cnt = 0
        for ln in vcf_txt.splitlines():
            if not ln or ln.startswith("#"):
                continue
            cols = ln.split("\t")
            fs = cols[6].split(";")
            if "RnaOnly" in fs:
                rna_only_cnt += 1
            if "PlatformDiscordance" in fs or "RnaOnly" in fs:
                hybrid_filt_sites.add((cols[0], cols[1], cols[3], cols[4]))
        with gzip.open(os.path.join(ev_dir, "fn.vcf.gz"), "rt", encoding="utf-8") as fh:
            for _ in fh:
                pass
        return tp, fp, fn, f1, rna_only_cnt, 0

    def _check_fn_filtered_via_vcfeval(
        label: str, vcf_txt: str, tp_filtered: int
    ) -> int:
        if not any(
            (
                "PlatformDiscordance" in ln.split("\t")[6].split(";")
                or "RnaOnly" in ln.split("\t")[6].split(";")
            )
            for ln in vcf_txt.splitlines()
            if ln and not ln.startswith("#")
        ):
            return 0
        unfilt_lines = []
        for ln in vcf_txt.splitlines():
            if not ln or ln.startswith("#"):
                unfilt_lines.append(ln)
                continue
            cols = ln.split("\t")
            fs = [
                f
                for f in cols[6].split(";")
                if f not in ("PlatformDiscordance", "RnaOnly")
            ]
            cols[6] = "PASS" if not fs else ";".join(fs)
            unfilt_lines.append("\t".join(cols))
        raw_u = os.path.join(hyb_dir, f"{label}.nohybflt.vcf")
        gz_u = raw_u + ".gz"
        with open(raw_u, "w", encoding="utf-8") as fh:
            fh.write("\n".join(unfilt_lines) + "\n")
        with open(gz_u, "wb") as gz_out:
            subprocess.run(["bgzip", "-c", raw_u], check=True, stdout=gz_out)
        subprocess.run(["tabix", "-f", "-p", "vcf", gz_u], check=True)
        (tp_u, _, _, _, _), _, _, _ = rtg_eval.run_vcfeval(
            f"hyb_{label}_nohybflt",
            truth_vcf,
            gz_u,
            eval_bed,
            p.sdf_giab,
            squash_ploidy=False,
        )
        return max(0, tp_u - tp_filtered)

    ilmn_txt = cache.run_text(
        "hyb_ilmn_wgs", p.giab_ref, ilmn, ["-N", "HG002", "--preset", "wgs", reg_bed]
    )
    hifi_txt = cache.run_text(
        "hyb_hifi_hifi", p.giab_ref, hifi, ["-N", "HG002", "--preset", "hifi", reg_bed]
    )
    ilmn_tp, ilmn_fp, ilmn_fn, ilmn_f1, _, _ = _eval_hg002("ilmn_wgs", ilmn_txt)
    hifi_tp, hifi_fp, hifi_fn, hifi_f1, _, _ = _eval_hg002("hifi_hifi", hifi_txt)

    ih_pwgs_txt = cache.run_text(
        "hyb_ih_pwgs",
        p.giab_ref,
        f"{ilmn}:{hifi}",
        ["-N", "HG002", "--preset", "wgs", reg_bed],
    )
    if "##VarDictRustHybrid=platforms=ilmn,hifi" not in ih_pwgs_txt:
        raise AssertionError("ilmn+hifi missing ##VarDictRustHybrid=platforms=ilmn,hifi")
    ih_pwgs_recs = [
        ln for ln in ih_pwgs_txt.splitlines() if ln and not ln.startswith("#")
    ]
    if not ih_pwgs_recs:
        raise AssertionError("ilmn+hifi produced zero VCF records")
    ih_with_ps = sum(
        1 for ln in ih_pwgs_recs if "PLAT_SUP=" in ln and "PLAT_VAF=" in ln
    )
    if ih_with_ps * 100 < len(ih_pwgs_recs) * 99:
        raise AssertionError(
            f"ilmn+hifi PLAT_SUP=/PLAT_VAF= coverage {ih_with_ps}/{len(ih_pwgs_recs)} < 99%"
        )
    ih_in_txt = _run_direct(
        "ih_pwgs_input",
        [
            "--input",
            f"ilmn={ilmn}",
            "--input",
            f"hifi={hifi}",
            "--preset",
            "wgs",
            "-N",
            "HG002",
            reg_bed,
        ],
    )
    audit_compat_off_vcf(
        "hyb_ih_pwgs_input",
        ih_in_txt,
        p.giab_ref,
        preset_name="wgs",
    )
    if ih_in_txt != ih_pwgs_txt:
        raise AssertionError("hybrid --input ilmn/hifi differs from -b ilmn:hifi")
    ih_t50_txt = cache.run_text(
        "hyb_ih_pwgs_t50k",
        p.giab_ref,
        f"{ilmn}:{hifi}",
        ["-N", "HG002", "--preset", "wgs", "--tile-size", "50000", reg_bed],
    )
    if ih_t50_txt != ih_pwgs_txt:
        raise AssertionError("hybrid ilmn+hifi Tiled(50k) != Untiled")
    ih_w_tp, ih_w_fp, ih_w_fn, ih_w_f1, _, _ = _eval_hg002(
        "ih_pwgs", ih_pwgs_txt
    )
    ih_w_fn_hyb = _check_fn_filtered_via_vcfeval("ih_pwgs", ih_pwgs_txt, ih_w_tp)
    if (
        ih_w_tp < max(ilmn_tp, hifi_tp)
        or ih_w_fp > ilmn_fp
        or ih_w_f1 < max(ilmn_f1, hifi_f1)
        or ih_w_fn_hyb != 0
    ):
        raise AssertionError(
            f"hybrid ilmn+hifi --preset wgs gate failed: "
            f"ih=({ih_w_tp},{ih_w_fp},{ih_w_fn},F1={ih_w_f1:.4f},fn_hyb={ih_w_fn_hyb}) "
            f"vs ilmn=({ilmn_tp},{ilmn_fp},F1={ilmn_f1:.4f}) hifi=({hifi_tp},{hifi_fp},F1={hifi_f1:.4f})"
        )

    ih_phifi_txt = cache.run_text(
        "hyb_ih_phifi",
        p.giab_ref,
        f"{ilmn}:{hifi}",
        ["-N", "HG002", "--preset", "hifi", reg_bed],
    )
    ih_h_tp, ih_h_fp, ih_h_fn, ih_h_f1, _, _ = _eval_hg002(
        "ih_phifi", ih_phifi_txt
    )
    ih_h_fn_hyb = _check_fn_filtered_via_vcfeval("ih_phifi", ih_phifi_txt, ih_h_tp)
    if (
        ih_h_tp < hifi_tp
        or ih_h_fp > ilmn_fp
        or ih_h_f1 < hifi_f1
        or ih_h_fn_hyb != 0
    ):
        raise AssertionError(
            f"hybrid ilmn+hifi --preset hifi gate failed: "
            f"ih=({ih_h_tp},{ih_h_fp},{ih_h_fn},F1={ih_h_f1:.4f},fn_hyb={ih_h_fn_hyb}) "
            f"vs hifi=({hifi_tp},{hifi_fp},F1={hifi_f1:.4f})"
        )

    io_pwgs_txt = cache.run_text(
        "hyb_io_pwgs",
        p.giab_ref,
        f"{ilmn}:{ont}",
        ["-N", "HG002", "--preset", "wgs", reg_bed],
    )
    if "##VarDictRustHybrid=platforms=ilmn,ont" not in io_pwgs_txt:
        raise AssertionError("ilmn+ont missing ##VarDictRustHybrid=platforms=ilmn,ont")
    # Match Modality 16 (`mod16_ont_ul_tiled`) 40 kb byte-exact tiling window: over the
    # full 1.5 Mb region, ultra-long ONT reads exceed `LONG_READ_TILE_HALO_BP = 25_000`
    # and cause pre-existing bounded-horizon `realign_indels` diffs even in ONT-only mode.
    io_win_t20 = cache.run_text(
        "hyb_io_win_t20k",
        p.giab_ref,
        f"{ilmn}:{ont}",
        [
            "-N",
            "HG002",
            "--preset",
            "wgs",
            "--tile-size",
            "20000",
            "-R",
            "chr20:10060001-10100000",
        ],
    )
    io_win_u = cache.run_text(
        "hyb_io_win_untiled",
        p.giab_ref,
        f"{ilmn}:{ont}",
        [
            "-N",
            "HG002",
            "--preset",
            "wgs",
            "--tile-size",
            "50000000",
            "-R",
            "chr20:10060001-10100000",
        ],
    )
    io_win_recs = [ln for ln in io_win_u.splitlines() if ln and not ln.startswith("#")]
    if len(io_win_recs) < 200 or io_win_t20 != io_win_u:
        raise AssertionError(
            f"hybrid ilmn+ont Tiled(20k) != Untiled on chr20:10060001-10100000 ({len(io_win_recs)} rows)"
        )
    io_tp, io_fp, io_fn, io_f1, _, _ = _eval_hg002("io_pwgs", io_pwgs_txt)
    io_fn_hyb = _check_fn_filtered_via_vcfeval("io_pwgs", io_pwgs_txt, io_tp)
    if io_fp >= ilmn_fp or io_f1 <= ilmn_f1 or io_fn_hyb != 0:
        raise AssertionError(
            f"hybrid ilmn+ont --preset wgs gate failed: "
            f"io=({io_tp},{io_fp},{io_fn},F1={io_f1:.4f},fn_hyb={io_fn_hyb}) "
            f"vs ilmn=({ilmn_tp},{ilmn_fp},F1={ilmn_f1:.4f})"
        )

    ir_pwgs_txt = cache.run_text(
        "hyb_ir_pwgs",
        p.giab_ref,
        f"{ilmn}:{rna}",
        ["-N", "HG002", "--preset", "wgs", reg_bed],
    )
    if "##VarDictRustHybrid=platforms=ilmn,rna" not in ir_pwgs_txt:
        raise AssertionError("ilmn+rna missing ##VarDictRustHybrid=platforms=ilmn,rna")
    ir_t50_txt = cache.run_text(
        "hyb_ir_pwgs_t50k",
        p.giab_ref,
        f"{ilmn}:{rna}",
        ["-N", "HG002", "--preset", "wgs", "--tile-size", "50000", reg_bed],
    )
    if ir_t50_txt != ir_pwgs_txt:
        raise AssertionError("hybrid ilmn+rna Tiled(50k) != Untiled")
    ir_tp, ir_fp, ir_fn, ir_f1, ir_rna_only, _ = _eval_hg002(
        "ir_pwgs", ir_pwgs_txt
    )
    ir_fn_hyb = _check_fn_filtered_via_vcfeval("ir_pwgs", ir_pwgs_txt, ir_tp)
    if (
        ir_tp < ilmn_tp
        or ir_fp > ilmn_fp
        or ir_f1 < ilmn_f1
        or ir_rna_only < 1
        or ir_fn_hyb != 0
    ):
        raise AssertionError(
            f"hybrid ilmn+rna --preset wgs gate failed: "
            f"ir=({ir_tp},{ir_fp},{ir_fn},F1={ir_f1:.4f},rna_only={ir_rna_only},fn_hyb={ir_fn_hyb}) "
            f"vs ilmn=({ilmn_tp},{ilmn_fp},F1={ilmn_f1:.4f})"
        )

    rna_single_txt = cache.run_text(
        "hyb_rna_single_inactive",
        p.giab_ref,
        rna,
        ["-N", "HG002", "--compat=off", *bed4, reg_bed],
    )
    if "##VarDictRustHybrid=" in rna_single_txt:
        raise AssertionError(
            "Single untagged STAR RNA falsely activated hybrid mode"
        )

    for compat_lbl, compat_flag in (
        ("vardictjava", "--compat=vardictjava"),
        ("v1.3", "--compat=v1.3"),
    ):
        silent_txt = cache.run_text(
            f"hyb_ih_{compat_lbl.replace('.', '')}_silent",
            p.giab_ref,
            f"{ilmn}:{hifi}",
            ["-N", "HG002", compat_flag, *bed4, reg_bed],
            audit=False,
        )
        for forbidden_tok in (
            "##VarDictRustHybrid=",
            "PLAT_SUP=",
            "PLAT_VAF=",
            "PlatformDiscordance",
            "RnaOnly",
        ):
            if forbidden_tok in silent_txt:
                raise AssertionError(
                    f"{compat_flag} -b ilmn:hifi leaked hybrid token {forbidden_tok!r}"
                )

    # HG008 paired hifi+ont v06_sv_chr20 (--sv=full)
    h8t_h = str(p.g4_dir / "v120" / "hifi" / "HG008-T.hifi.v06_sv_chr20.bam")
    h8n_h = str(p.g4_dir / "v120" / "hifi" / "HG008-N.hifi.v06_sv_chr20.bam")
    h8t_o = str(p.g4_dir / "v120" / "ont" / "HG008-T.ont.v06_sv_chr20.bam")
    h8n_o = str(p.g4_dir / "v120" / "ont" / "HG008-N.ont.v06_sv_chr20.bam")
    h8_pair = f"{h8t_h}:{h8t_o}|{h8n_h}:{h8n_o}"
    h8_bed = str(p.g4_dir / "v120" / "ont" / "hg008_v06_sv_chr20.bed")
    h8_eval = str(p.g4_dir / "v120" / "ont" / "hg008_v06_sv_eval.bed")
    h8_truth = str(p.g4_dir / "v120" / "ont" / "hg008_v06_sv_truth.vcf.gz")

    h8_metrics: dict[str, object] = {}
    for label, extra in (
        ("hg008_ho_phifi", ["--preset", "hifi"]),
        ("hg008_ho_off", ["--compat=off", *bed4]),
    ):
        h8_txt = cache.run_text(
            f"hyb_{label}",
            p.giab_ref,
            h8_pair,
            ["--sv=full", *extra, "-N", "HG008-T|HG008-N", h8_bed],
            kind="somatic",
        )
        h8_t20_txt = cache.run_text(
            f"hyb_{label}_t20k",
            p.giab_ref,
            h8_pair,
            [
                "--sv=full",
                *extra,
                "--tile-size",
                "20000",
                "-N",
                "HG008-T|HG008-N",
                h8_bed,
            ],
            kind="somatic",
        )
        if "##VarDictRustHybrid=platforms=hifi,ont" not in h8_txt:
            raise AssertionError(f"{label}: missing ##VarDictRustHybrid=platforms=hifi,ont")
        if h8_t20_txt != h8_txt:
            raise AssertionError(f"{label}: Tiled(20k) != Untiled")
        sv_rows = [
            ln
            for ln in h8_txt.splitlines()
            if ln
            and not ln.startswith("#")
            and (
                "SVTYPE=" in ln
                or len(ln.split("\t")[3]) >= 50
                or len(ln.split("\t")[4]) >= 50
            )
        ]
        bnd_rows = [ln for ln in sv_rows if "SVTYPE=BND" in ln]
        if len(sv_rows) < 10 or len(bnd_rows) < 6:
            raise AssertionError(
                f"{label}: expected >=10 SV rows and >=6 BND rows, got {len(sv_rows)}/{len(bnd_rows)}"
            )
        missing_ps = []
        for ln in sv_rows:
            cols = ln.split("\t")
            kv = dict(x.split("=", 1) for x in cols[7].split(";") if "=" in x)
            sup_tags = {
                tok.split(":", 1)[0]
                for tok in kv.get("PLAT_SUP", "").split(",")
                if ":" in tok
            }
            vaf_tags = {
                tok.split(":", 1)[0]
                for tok in kv.get("PLAT_VAF", "").split(",")
                if ":" in tok
            }
            if not {"hifi", "ont"}.issubset(sup_tags) or not {"hifi", "ont"}.issubset(
                vaf_tags
            ):
                missing_ps.append(cols[:2])
        if missing_ps:
            raise AssertionError(
                f"{label}: SV rows missing hifi:/ont: in PLAT_SUP=/PLAT_VAF=: {missing_ps}"
            )
        raw_h8 = os.path.join(hyb_dir, f"{label}.vcf")
        gz_h8 = raw_h8 + ".gz"
        with open(raw_h8, "w", encoding="utf-8") as fh:
            fh.write(h8_txt)
        with open(gz_h8, "wb") as gz_out:
            subprocess.run(["bgzip", "-c", raw_h8], check=True, stdout=gz_out)
        subprocess.run(["tabix", "-f", "-p", "vcf", gz_h8], check=True)
        tv_dir = os.path.join(hyb_dir, f"truvari_{label}")
        subprocess.run(
            [
                truvari_bin,
                "bench",
                "-b",
                h8_truth,
                "-c",
                gz_h8,
                "--includebed",
                h8_eval,
                "-o",
                tv_dir,
                "--passonly",
                "--pctseq",
                "0",
                "--pick",
                "single",
                "-r",
                "2000",
                "--chunksize",
                "2000",
            ],
            check=True,
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
        )
        with open(os.path.join(tv_dir, "summary.json"), encoding="utf-8") as fh:
            sj = json.load(fh)
        tp_b, fp_c, fn_c = sj["TP-base"], sj["FP"], sj["FN"]
        if tp_b < 6 or fn_c != 0 or fp_c > 3:
            raise AssertionError(
                f"{label}: Truvari gate failed: TP-base={tp_b} FP={fp_c} FN={fn_c}"
            )
        h8_metrics[label] = {
            "sv_rows": len(sv_rows),
            "bnd_rows": len(bnd_rows),
            "truvari_tp": tp_b,
            "truvari_fp": fp_c,
            "truvari_fn": fn_c,
        }

    with metrics_lock:
        metrics["hybrid"] = {
            "ilmn_wgs": {"tp": ilmn_tp, "fp": ilmn_fp, "fn": ilmn_fn, "f1": ilmn_f1},
            "hifi_hifi": {"tp": hifi_tp, "fp": hifi_fp, "fn": hifi_fn, "f1": hifi_f1},
            "ih_pwgs": {"tp": ih_w_tp, "fp": ih_w_fp, "fn": ih_w_fn, "f1": ih_w_f1},
            "ih_phifi": {"tp": ih_h_tp, "fp": ih_h_fp, "fn": ih_h_fn, "f1": ih_h_f1},
            "io_pwgs": {"tp": io_tp, "fp": io_fp, "fn": io_fn, "f1": io_f1},
            "ir_pwgs": {
                "tp": ir_tp,
                "fp": ir_fp,
                "fn": ir_fn,
                "f1": ir_f1,
                "rna_only": ir_rna_only,
            },
            "hg008_sv": h8_metrics,
        }
    print(
        f"  [PASS Hybrid] ilmn+hifi wgs F1={ih_w_f1:.4f} (vs {ilmn_f1:.4f}/{hifi_f1:.4f}) & hifi F1={ih_h_f1:.4f} | "
        f"ilmn+ont FP {ilmn_fp}->{io_fp} F1={io_f1:.4f} | "
        f"ilmn+rna F1={ir_f1:.4f} (RnaOnly={ir_rna_only}) | "
        f"single RNA inactive | --compat=vardictjava silent | "
        f"HG008 hifi+ont 10/10 SV/BND PLAT_SUP+PLAT_VAF Truvari TP={h8_metrics['hg008_ho_phifi']['truvari_tp']} FN=0 FP={h8_metrics['hg008_ho_phifi']['truvari_fp']}"
    )


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Single-pass DAG public-data omnibus verifier for VarDictRust."
    )
    parser.add_argument(
        "--suite",
        choices=VALID_SUITES,
        default="all",
        help="Verification suite to execute (default: all)",
    )
    parser.add_argument(
        "--include-exome",
        "--exome",
        dest="include_exome",
        action="store_true",
        help="Also sweep full 90.5 Mbp SEQC2 exome.engine.bed",
    )
    parser.add_argument(
        "--jobs",
        type=int,
        default=int(os.environ.get("VERIFY_JOBS", "2")),
        help="Max concurrent vardictrust worker processes (default: 2)",
    )
    parser.add_argument(
        "--threads",
        type=int,
        default=int(os.environ.get("VERIFY_THREADS", "4")),
        help="Threads (-th) per vardictrust invocation (default: 4; jobs*threads <= 12)",
    )
    parser.add_argument(
        "--rtg-jobs",
        type=int,
        default=2,
        help="Max concurrent rtg vcfeval jobs (default: 2, capped <= 2, RTG_MEM=2G)",
    )
    parser.add_argument(
        "--json-summary",
        default=None,
        help="Optional path outside benchmarks/evidence/ to write JSON summary metrics",
    )
    parser.add_argument(
        "--emit-rwd-ratchet",
        default=None,
        help="Optional path to emit live-measured RWD clinical confusion-matrix ratchet JSON (includes evidence cells)",
    )
    parser.add_argument(
        "--skip-ratchet-check",
        action="store_true",
        help="Skip confusion_ratchet.py --check-rwd enforcement (only for initial ratchet seeding)",
    )
    args = parser.parse_args()

    try:
        os.nice(19)
    except OSError:
        pass

    ensure_tool_paths()
    for req_tool in ("samtools", "bcftools", "tabix", "bgzip", "rtg", "perl", "gzip"):
        if shutil.which(req_tool) is None:
            print(
                f"ERROR: required tool {req_tool!r} not found on PATH", file=sys.stderr
            )
            return 1

    script_dir = Path(__file__).resolve().parent
    root_dir = script_dir.parent
    data_root = resolve_data_root(root_dir)

    forbidden_output_dirs = (
        root_dir / "benchmarks" / "evidence",
        root_dir / "golden",
        data_root / "benchmarks" / "evidence",
        data_root / "golden",
    )
    json_summary_path: Path | None = None
    if args.json_summary:
        try:
            json_summary_path = _validate_output_file_arg(
                args.json_summary, "--json-summary", forbidden_output_dirs
            )
        except ValueError as exc:
            print(f"ERROR: {exc}", file=sys.stderr)
            return 1

    emit_rwd_ratchet_path: Path | None = None
    if args.emit_rwd_ratchet:
        try:
            emit_rwd_ratchet_path = _validate_output_file_arg(
                args.emit_rwd_ratchet, "--emit-rwd-ratchet", forbidden_output_dirs
            )
        except ValueError as exc:
            print(f"ERROR: {exc}", file=sys.stderr)
            return 1

    vdr_bin = (
        os.environ.get("VARDICTRUST_BIN")
        or os.environ.get("VARDICT_BIN")
        or str(root_dir / "target" / "release" / "vardictrust")
    )
    if not (os.path.isfile(vdr_bin) and os.access(vdr_bin, os.X_OK)):
        print(f"ERROR: VARDICTRUST_BIN not executable at {vdr_bin!r}", file=sys.stderr)
        return 1

    jobs = max(1, args.jobs)
    threads = max(1, args.threads)
    if jobs * threads > 12:
        threads = max(1, 12 // jobs)
    rtg_jobs = max(1, min(2, args.rtg_jobs))

    g4_dir = Path(os.environ.get("DATA_DIR") or (data_root / "scratch" / "g4"))
    wave4_dir = Path(os.environ.get("WAVE4_DIR") or (g4_dir / "wave4"))
    if not (wave4_dir / ".done").is_file():
        env = os.environ.copy()
        env["DATA_DIR"] = str(g4_dir)
        env["WAVE4_DIR"] = str(wave4_dir)
        subprocess.run(
            ["bash", str(script_dir / "get_wave4_public_slices.sh")],
            env=env,
            check=True,
        )
    if args.suite in ("v120", "hifi", "ont", "rnaseq", "ablation", "all"):
        if not (g4_dir / "v120" / ".done").is_file():
            print(
                f"ERROR: missing staged v1.2.0 public slices sentinel at {g4_dir / 'v120' / '.done'} "
                f"(run bash harness/get_v120_public_slices.sh first)",
                file=sys.stderr,
            )
            return 1

    fasta_root = (
        data_root
        if (data_root / "VarDictJava" / "testdata" / "fastas" / "hg19.fa").is_file()
        else root_dir
    )
    if not (fasta_root / "VarDictJava" / "testdata" / "fastas" / "hg19.fa").is_file():
        subprocess.run(
            [sys.executable, str(root_dir / "harness" / "convert_fastas.py")],
            check=True,
        )
        fasta_root = root_dir

    giab_ref = str(g4_dir / "ref" / "giabv3" / "GRCh38_GIABv3.fa")
    if (
        not os.path.isfile(giab_ref)
        and (g4_dir / "ref" / "giabv3" / "GRCh38_GIABv3.fasta").is_file()
    ):
        giab_ref = str(g4_dir / "ref" / "giabv3" / "GRCh38_GIABv3.fasta")

    signal.signal(signal.SIGTERM, lambda *_: sys.exit(143))
    work_tmp = tempfile.mkdtemp(prefix="vdr_verify_pub_")
    t0 = time.monotonic()
    try:
        paths = Paths(
            root_dir=root_dir,
            data_root=data_root,
            g4_dir=g4_dir,
            wave4_dir=wave4_dir,
            vdr_bin=vdr_bin,
            grch38_ref=str(g4_dir / "ref" / "d1vd1" / "GRCh38.d1.vd1.fa"),
            giab_ref=giab_ref,
            fa_b37=str(
                fasta_root / "VarDictJava" / "testdata" / "fastas" / "GRCh37.fa"
            ),
            fa_hg19=str(fasta_root / "VarDictJava" / "testdata" / "fastas" / "hg19.fa"),
            fa_hg38=str(fasta_root / "VarDictJava" / "testdata" / "fastas" / "hg38.fa"),
            fa_hs38dh=str(
                fasta_root / "VarDictJava" / "testdata" / "fastas" / "hs38DH.fa"
            ),
            fa_hg1k=str(fasta_root / "VarDictJava" / "testdata" / "fastas" / "hg1k.fa"),
            sdf_d1vd1=str(g4_dir / "ref" / "d1vd1" / "GRCh38.d1.vd1.sdf"),
            sdf_giab=str(g4_dir / "ref" / "giabv3" / "GRCh38_GIABv3.sdf"),
            sdf_b37=str(g4_dir / "ref" / "grch37.sdf"),
            vj_bams=str(
                data_root
                / "VarDictJava"
                / "src"
                / "test"
                / "resources"
                / "com"
                / "astrazeneca"
                / "vardict"
                / "integrationtests"
            ),
            perl_valid=str(data_root / "VarDictJava" / "VarDict" / "var2vcf_valid.pl"),
            perl_paired=str(
                data_root / "VarDictJava" / "VarDict" / "var2vcf_paired.pl"
            ),
            work_tmp=work_tmp,
        )
        for req_sdf in (paths.sdf_d1vd1, paths.sdf_giab, paths.sdf_b37):
            if not os.path.isdir(req_sdf):
                raise RuntimeError(
                    f"Missing pre-built on-disk SDF directory: {req_sdf}"
                )

        audit_stats = AuditStats()
        cache = RunCache(
            vdr_bin,
            work_tmp,
            threads_per_job=threads,
            max_engine_jobs=jobs,
            audit_stats=audit_stats,
        )
        rtg_eval = RtgEvaluator(work_tmp, max_rtg_jobs=rtg_jobs)
        metrics: dict[str, object] = {}
        ratchet_cells: dict[str, dict[str, object]] = {}
        metrics_lock = threading.Lock()

        print(
            "================================================================================"
        )
        print(f" VarDictRust Public-Data Omnibus Verifier (--suite {args.suite})")
        print(
            f" Binary: {vdr_bin} | Concurrency: jobs={jobs} x -th {threads} (rtg_jobs={rtg_jobs})"
        )
        print(
            "================================================================================"
        )

        suite = args.suite
        if suite == "all":
            if resolve_truvari_bin() is None:
                raise RuntimeError(
                    "--suite all requires truvari for the 9 rwd_sv_* Truvari SV ratchets "
                    "(set TRUVARI_BIN to executable or bin dir, or install truvari-env; "
                    "refusing to silently downgrade --require-group all)"
                )
            # Execute independent DAG branches concurrently while RunCache + Semaphores bound CPU/RAM!
            tasks: list[Callable[[], None]] = [
                lambda: run_suite_wave4(paths, cache, metrics, metrics_lock),
                lambda: run_suite_wave5(paths, cache, rtg_eval, metrics, metrics_lock),
                lambda: run_suite_presets(paths, cache, metrics, metrics_lock),
                lambda: run_suite_wave6(
                    paths,
                    cache,
                    rtg_eval,
                    metrics,
                    metrics_lock,
                    include_exome=args.include_exome,
                    ratchet_cells=ratchet_cells,
                ),
                lambda: run_suite_v120(
                    paths,
                    cache,
                    rtg_eval,
                    metrics,
                    metrics_lock,
                    ratchet_cells=ratchet_cells,
                ),
                lambda: run_suite_tiling(paths, cache, metrics, metrics_lock),
                lambda: run_suite_ablation(paths, cache, metrics, metrics_lock),
                lambda: run_suite_hybrid(
                    paths, cache, rtg_eval, metrics, metrics_lock
                ),
                lambda: run_suite_sv_ratchet(
                    paths, cache, metrics, metrics_lock, ratchet_cells=ratchet_cells
                ),
            ]
            with concurrent.futures.ThreadPoolExecutor(max_workers=3) as dag_pool:
                futs = [dag_pool.submit(fn) for fn in tasks]
                for fut in futs:
                    fut.result()
        elif suite == "wave4":
            run_suite_wave4(paths, cache, metrics, metrics_lock)
        elif suite == "wave5":
            run_suite_wave5(paths, cache, rtg_eval, metrics, metrics_lock)
        elif suite == "presets":
            run_suite_presets(paths, cache, metrics, metrics_lock)
        elif suite == "wave6":
            run_suite_wave6(
                paths,
                cache,
                rtg_eval,
                metrics,
                metrics_lock,
                include_exome=args.include_exome,
                ratchet_cells=ratchet_cells,
            )
        elif suite == "v120":
            run_suite_v120(
                paths,
                cache,
                rtg_eval,
                metrics,
                metrics_lock,
                ratchet_cells=ratchet_cells,
            )
        elif suite == "hifi":
            run_suite_hifi(
                paths,
                cache,
                rtg_eval,
                metrics,
                metrics_lock,
                ratchet_cells=ratchet_cells,
            )
        elif suite == "ont":
            run_suite_ont(
                paths,
                cache,
                rtg_eval,
                metrics,
                metrics_lock,
                ratchet_cells=ratchet_cells,
            )
        elif suite == "rnaseq":
            run_suite_rnaseq(
                paths,
                cache,
                rtg_eval,
                metrics,
                metrics_lock,
                ratchet_cells=ratchet_cells,
            )
        elif suite == "tiling":
            run_suite_tiling(paths, cache, metrics, metrics_lock)
        elif suite == "ablation":
            run_suite_ablation(paths, cache, metrics, metrics_lock)
        elif suite == "hybrid":
            run_suite_hybrid(paths, cache, rtg_eval, metrics, metrics_lock)
        elif suite == "sv_ratchet":
            run_suite_sv_ratchet(
                paths, cache, metrics, metrics_lock, ratchet_cells=ratchet_cells
            )

        # Pillar B: Emit or hard-enforce the RWD clinical 4-quadrant confusion-matrix ratchet
        if emit_rwd_ratchet_path is not None:
            all_rwd_cells = dict(
                confusion_ratchet.measure_evidence_truth_cells(root_dir, data_root)
            )
            all_rwd_cells.update(ratchet_cells)
            rwd_payload = {
                "schema_version": confusion_ratchet.SCHEMA_VERSION,
                "tier": "rwd_clinical",
                "description": "Tier-2 RWD clinical 4-quadrant confusion-matrix monotonicity ratchet across GIAB, SEQC2, FFPE, HiFi, ONT/ONT-UL, RNA-Seq, and 5 WT negative-control blanks.",
                "cells": all_rwd_cells,
            }
            emit_rwd_ratchet_path.parent.mkdir(parents=True, exist_ok=True)
            emit_rwd_ratchet_path.write_text(
                json.dumps(rwd_payload, indent=2, sort_keys=True) + "\n",
                encoding="utf-8",
            )
            print(
                f"  [Ratchet] Emitted {len(all_rwd_cells)} RWD clinical confusion-matrix cells to {emit_rwd_ratchet_path}"
            )
        elif ratchet_required(args.skip_ratchet_check, ratchet_cells, suite):
            obs_path = os.path.join(work_tmp, "observed_rwd_ratchet.json")
            with open(obs_path, "w", encoding="utf-8") as fh:
                json.dump({"cells": ratchet_cells}, fh, indent=2, sort_keys=True)
            rc_cmd = [
                sys.executable,
                str(script_dir / "confusion_ratchet.py"),
                "--repo-root",
                str(root_dir),
                "--check-rwd",
                "--observed",
                obs_path,
            ]
            if suite == "all":
                rc_cmd.extend(["--from-evidence", "--require-group", "all"])
            elif suite == "sv_ratchet":
                rc_cmd.extend(["--require-group", "live_sv"])
            else:
                rc_cmd.append("--allow-subset")
            subprocess.run(rc_cmd, check=True)

        elapsed_s = time.monotonic() - t0
        summary = {
            "suite": suite,
            "elapsed_s": round(elapsed_s, 2),
            "unique_spawns": cache.unique_spawns,
            "logical_requests": cache.logical_requests,
            "cache_hits": cache.logical_requests - cache.unique_spawns,
            "audited_vcf_files": audit_stats.vcf_files,
            "audited_vcf_rows": audit_stats.vcf_rows,
            "audited_var_files": audit_stats.var_files,
            "audited_var_rows": audit_stats.var_rows,
            "bcftools_norm_checks": audit_stats.bcftools_norm_checks,
            "index_queries": audit_stats.index_queries,
            "metrics": metrics,
        }
        if json_summary_path is not None:
            js_real = os.path.realpath(os.fspath(json_summary_path))
            js_parent = os.path.realpath(os.path.dirname(js_real))
            if (
                os.path.commonpath([js_parent, js_real]) != js_parent
                or js_real == js_parent
            ):
                raise ValueError(
                    f"--json-summary path escapes parent directory: {js_real!r}"
                )
            for forbidden_dir in forbidden_output_dirs:
                forb_real = os.path.realpath(os.fspath(forbidden_dir))
                if os.path.commonpath([forb_real, js_real]) == forb_real:
                    raise ValueError(
                        f"refusing to write --json-summary inside protected directory {forbidden_dir}"
                    )
            with open(js_real, "w", encoding="utf-8") as fh:
                json.dump(summary, fh, indent=2, sort_keys=True)

        print(
            "================================================================================"
        )
        print(
            f" PASS verify_public_data (--suite {suite}) in {elapsed_s:.1f}s | "
            f"RunCache: {cache.unique_spawns} spawns for {cache.logical_requests} requests "
            f"({cache.logical_requests - cache.unique_spawns} cache hits) | "
            f"Universal Auditor: {audit_stats.vcf_rows} .vcf rows, {audit_stats.var_rows} .var rows, "
            f"{audit_stats.bcftools_norm_checks} bcftools norm checks, {audit_stats.index_queries} index queries"
        )
        print(
            "================================================================================"
        )
        return 0
    finally:
        shutil.rmtree(work_tmp, ignore_errors=True)


if __name__ == "__main__":
    raise SystemExit(main())
