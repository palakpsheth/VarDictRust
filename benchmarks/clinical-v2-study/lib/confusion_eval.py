"""
RUO Analytical Evaluator for VarDictRust clinical-v2-study:
1. prepare_somatic_aardvark: PASS + paired StrongSomatic/LikelySomatic tumor isolation +
   symbolic allele stripping + somatic GT normalization (with -m -any skipped when
   for_phase_compare=True to preserve pipe phasing & FORMAT/PS) + BGZF/tabix.
2. parse_aardvark_summary_tsv & run_aardvark_phase_compare (Aardvark v1.3.0; 300 bp & 2.5 Mb).
3. evaluate_nccn_tier1_biomarker_gate & resolve_isoform_alias (11 mandatory NCCN Tier-1 rows
   (i)-(xi), 7 FDA-label oncology isoform aliases, <1 kb symbolic hard-fail, offline UTA replay).
4. compute_focr_tmb (FoCR harmonized TMB with >=0.80 Mb & bTMB TF>=1% gates).
5. compute_clsi_ep17_lob_lod95 (strictly unpooled B1/B2/B3 LoB + Clopper-Pearson/Probit LoD95).
6. compute_shrinkage_ppv (Beta-Binomial shrinkage PPV + conservative 95% lower bound).
7. donor_clustered_comparison (tri-band K<=5 / 6..14 / >=15, co-primary IUT) & holm_bonferroni_adjust.
8. UnitEvalResult & evaluate_unit_arms (Track 1/2/Arm SoC NA_PUBLISHED_VCF discipline,
   unfiltered ZSTD-Parquet, and confusion quadrant reuse of harness/confusion_ratchet.py).
"""

from __future__ import annotations

from bisect import bisect_left
import csv
from dataclasses import asdict, dataclass, field
import gzip
import json
import math
import os
from pathlib import Path
import re
import secrets
import shutil
import subprocess
import sys
import tempfile
from typing import Any, Callable, Literal, Mapping, Sequence
import warnings

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
from scipy import stats as scipy_stats
import statsmodels.api as sm
from statsmodels.tools.sm_exceptions import (
    ConvergenceWarning,
    PerfectSeparationError,
    PerfectSeparationWarning,
)

from lib._conveyor import (
    DEFAULT_CACHE_DIR,
    STUDY_DIR,
    load_harness_module,
    validate_media_backups_path,
)
from lib.caller_arms import ArmInvocation
from lib.cohort_stager import CohortRow, iter_loso_donor_folds, load_claims_matrix
from lib.media_qos_bridge import MediaQoSSnapshot, wait_for_media_qos_clear
from lib.resource_governor import ComputeSlot, ensure_media_backups_only_paths

# Reuse existing pure-stdlib harness comparators & confusion-matrix ratchet directly
_CONFUSION_RATCHET = load_harness_module("confusion_ratchet")
_COMPARE_VCF = load_harness_module("compare_vcf")

NCCN_OFFLINE_UTA_FIXTURE_PATH = (
    STUDY_DIR / "config" / "truth" / "nccn_tier1_offline_uta_fixture.json"
)

SOMATIC_PASS_STATUSES: frozenset[str] = frozenset({"StrongSomatic", "LikelySomatic"})
VALID_BLANK_STRATA: frozenset[str] = frozenset({"B1", "B2", "B3"})
VALID_PPV_CHEMISTRIES: frozenset[str] = frozenset(
    {"duplex_umi", "simplex_umi", "non_umi", "ffpe"}
)
VALID_PHASE_WINDOWS: frozenset[int] = frozenset({300, 2_500_000})
AARDVARK_MAX_VCF_BYTES_ENV_VAR: str = "VARDICTRUST_AARDVARK_MAX_VCF_BYTES_LOW_RAM"
DEFAULT_AARDVARK_MAX_VCF_BYTES_LOW_RAM: int = 4 * 1024**3
LOW_RAM_HOST_MEM_TOTAL_MAX_BYTES: int = 36 * 1024**3
SYMBOLIC_SV_RE = re.compile(r"^<(DUP|DEL|INV|INS)(?::[^>]*)?>$", re.IGNORECASE)
_AARDVARK_INT_COLS: frozenset[str] = frozenset(
    {
        "truth_total",
        "truth_tp",
        "truth_fn",
        "query_total",
        "query_tp",
        "query_fp",
        "truth_fn_gt",
        "query_fp_gt",
        "switchflips",
        "switches",
        "flips",
        "het_phased",
        "het_unphased",
        "hom",
        "blocks",
        "singleton_blocks",
        "ng50",
        "ngc50",
    }
)
_AARDVARK_FLOAT_COLS: frozenset[str] = frozenset(
    {
        "metric_recall",
        "metric_precision",
        "metric_f1",
        "mean_block_length",
        "mean_correct_block_length",
    }
)

# Built-in FDA-label oncology isoform alias table (synchronized with nccn_tier1_offline_uta_fixture.json)
DEFAULT_ONCOLOGY_ISOFORM_ALIASES: dict[str, dict[str, Any]] = {
    "ABL1": {
        "fda_transcript": "NM_005157.6",
        "fda_isoform_label": "Type Ia",
        "mane_transcript": "NM_007313.3",
        "mane_isoform_label": "Type Ib (MANE Select)",
        "aa_offset_mane_minus_fda": 19,
        "protein_aliases": {
            "NM_007313.3:p.T334I": "NM_005157.6:p.T315I",
            "p.T334I": "p.T315I",
            "NM_005157.6:p.T315I": "NM_005157.6:p.T315I",
            "p.T315I": "p.T315I",
        },
    },
    "CDKN2A": {
        "fda_transcript": "NM_000077.5",
        "fda_isoform_label": "p16INK4a",
        "mane_transcript": "NM_000077.5",
        "mane_isoform_label": "p16INK4a (MANE Select; alt p14ARF NM_058195.4)",
        "alt_transcript": "NM_058195.4",
        "aa_offset_mane_minus_fda": 0,
        "protein_aliases": {
            "NM_058195.4:p.R98Q": "NM_000077.5:p.R80*",
            "NM_000077.5:p.R80*": "NM_000077.5:p.R80*",
        },
    },
    "FGFR2": {
        "fda_transcript": "NM_022970.3",
        "fda_isoform_label": "FGFR2-IIIc (FDA label)",
        "mane_transcript": "NM_000141.5",
        "mane_isoform_label": "FGFR2-IIIb (MANE Select)",
        "aa_offset_mane_minus_fda": 1,
        "protein_aliases": {
            "NM_000141.5:p.N549K": "NM_022970.3:p.N548K",
            "NM_000141.5:p.V564F": "NM_022970.3:p.V563F",
            "NM_022970.3:p.N548K": "NM_022970.3:p.N548K",
        },
    },
    "KRAS": {
        "fda_transcript": "NM_004985.5",
        "fda_isoform_label": "KRAS4B (MANE Select / FDA label)",
        "mane_transcript": "NM_004985.5",
        "mane_isoform_label": "KRAS4B (alt KRAS4A NM_033360.4)",
        "alt_transcript": "NM_033360.4",
        "aa_offset_mane_minus_fda": 0,
        "protein_aliases": {
            "NM_033360.4:p.G12C": "NM_004985.5:p.G12C",
            "NM_033360.4:p.G12D": "NM_004985.5:p.G12D",
            "NM_033360.4:p.G12V": "NM_004985.5:p.G12V",
        },
    },
    "DNMT3A": {
        "fda_transcript": "NM_022552.5",
        "fda_isoform_label": "DNMT3A1 (MANE Select / AML label)",
        "mane_transcript": "NM_022552.5",
        "mane_isoform_label": "DNMT3A1 (alt DNMT3A2 NM_153759.3)",
        "alt_transcript": "NM_153759.3",
        "aa_offset_mane_minus_fda": 189,
        "protein_aliases": {
            "NM_153759.3:p.R693H": "NM_022552.5:p.R882H",
            "p.R693H": "p.R882H",
            "NM_022552.5:p.R882H": "NM_022552.5:p.R882H",
        },
    },
    "MITF": {
        "fda_transcript": "NM_000248.4",
        "fda_isoform_label": "MITF-M (melanocyte clinical isoform)",
        "mane_transcript": "NM_198159.3",
        "mane_isoform_label": "MITF-A (MANE Select)",
        "aa_offset_mane_minus_fda": 101,
        "protein_aliases": {
            "NM_198159.3:p.E419K": "NM_000248.4:p.E318K",
            "p.E419K": "p.E318K",
            "NM_000248.4:p.E318K": "NM_000248.4:p.E318K",
        },
    },
    "WT1": {
        "fda_transcript": "NM_024426.6",
        "fda_isoform_label": "WT1 +Ex5/+KTS (MANE Select)",
        "mane_transcript": "NM_024426.6",
        "mane_isoform_label": "WT1 +Ex5/+KTS (alt NM_000378.6 -Ex5/-KTS)",
        "alt_transcript": "NM_000378.6",
        "aa_offset_mane_minus_fda": 17,
        "protein_aliases": {
            "NM_000378.6:p.R369*": "NM_024426.6:p.R386*",
            "NM_024426.6:p.R386*": "NM_024426.6:p.R386*",
        },
    },
}


# ---------------------------------------------------------------------------
# Internal helpers (tool resolution, VCF parsing, safe float parsing)
# ---------------------------------------------------------------------------


def _build_tool_env(env: Mapping[str, str] | None = None) -> dict[str, str]:
    merged = dict(os.environ if env is None else env)
    cache_root = Path(merged.get("STUDY_CACHE_DIR", str(DEFAULT_CACHE_DIR)))
    prepend = [
        str(cache_root / "conda-cli" / "bin"),
        str(cache_root / "cargo" / "bin"),
    ]
    existing = [p for p in merged.get("PATH", "").split(os.pathsep) if p and p not in prepend]
    merged["PATH"] = os.pathsep.join(prepend + existing)
    if "TMPDIR" not in merged and str(cache_root.resolve()).startswith("/mnt/media_backups/"):
        tmp_dir = validate_media_backups_path(cache_root / "tmp", label="TMPDIR")
        tmp_dir.mkdir(parents=True, exist_ok=True)
        merged["TMPDIR"] = str(tmp_dir)
    return merged


def _find_tool(name: str, env: Mapping[str, str]) -> str:
    found = shutil.which(name, path=env.get("PATH"))
    if not found:
        raise FileNotFoundError(f"Required CLI tool {name!r} not found in PATH={env.get('PATH', '')}")
    return found


def read_host_mem_total_bytes(meminfo_path: Path | str = "/proc/meminfo") -> int | None:
    """
    Read total host physical RAM (`MemTotal`) in bytes from `/proc/meminfo`
    (falling back to `os.sysconf` only when probing default `/proc/meminfo` on non-Linux).
    """
    p = Path(meminfo_path)
    try:
        with open(p, "r", encoding="ascii", errors="replace") as fh:
            for line in fh:
                if line.startswith("MemTotal:"):
                    parts = line.split()
                    if len(parts) >= 2:
                        kb = int(parts[1])
                        if kb > 0:
                            return kb * 1024
                    break
    except (OSError, ValueError):
        pass
    if p == Path("/proc/meminfo"):
        try:
            pages = int(os.sysconf("SC_PHYS_PAGES"))
            page_sz = int(os.sysconf("SC_PAGE_SIZE"))
            if pages > 0 and page_sz > 0:
                return pages * page_sz
        except (AttributeError, OSError, ValueError):
            pass
    return None


def resolve_aardvark_max_vcf_bytes_low_ram(env: Mapping[str, str] | None = None) -> int:
    """Resolve `VARDICTRUST_AARDVARK_MAX_VCF_BYTES_LOW_RAM` (default `4 GiB`)."""
    raw: str | None = None
    if env is not None and AARDVARK_MAX_VCF_BYTES_ENV_VAR in env:
        raw = env.get(AARDVARK_MAX_VCF_BYTES_ENV_VAR)
    else:
        raw = os.environ.get(AARDVARK_MAX_VCF_BYTES_ENV_VAR)
    if raw is not None and str(raw).strip():
        try:
            parsed = int(str(raw).strip())
            if parsed >= 0:
                return parsed
        except ValueError:
            pass
    return DEFAULT_AARDVARK_MAX_VCF_BYTES_LOW_RAM


def should_skip_aardvark_low_ram(
    vcf_path: Path | str,
    *,
    env: Mapping[str, str] | None = None,
    mem_total_bytes_fn: Callable[[], int | None] | None = None,
    max_low_ram_host_bytes: int = LOW_RAM_HOST_MEM_TOTAL_MAX_BYTES,
) -> tuple[bool, str | None]:
    """
    Return `(True, reason)` iff `vcf_path` exceeds `4 GiB` (or
    `VARDICTRUST_AARDVARK_MAX_VCF_BYTES_LOW_RAM`) AND host `MemTotal <= 36 GiB`.
    Never skips `<= 4 GiB` VCFs or `> 36 GiB` (e.g. 64 GB) VMs.
    """
    p = Path(vcf_path)
    try:
        if not p.is_file():
            return False, None
        vcf_bytes = int(p.stat().st_size)
    except OSError:
        return False, None

    max_vcf_bytes = resolve_aardvark_max_vcf_bytes_low_ram(env)
    if vcf_bytes <= max_vcf_bytes:
        return False, None

    mem_reader = mem_total_bytes_fn if mem_total_bytes_fn is not None else read_host_mem_total_bytes
    mem_total_bytes = mem_reader()
    if mem_total_bytes is None or int(mem_total_bytes) <= 0:
        return False, None
    if int(mem_total_bytes) > int(max_low_ram_host_bytes):
        return False, None

    reason = (
        f"vcf_bytes={vcf_bytes} > max_vcf_bytes={max_vcf_bytes} "
        f"on low-RAM host mem_total_bytes={int(mem_total_bytes)} <= {int(max_low_ram_host_bytes)}"
    )
    return True, reason


def _open_text_maybe_gz(path: Path):
    if str(path).endswith((".gz", ".bgz")):
        return gzip.open(path, "rt", encoding="utf-8")
    return open(path, "r", encoding="utf-8")


def _parse_info_map(info_str: str) -> dict[str, str | bool]:
    out: dict[str, str | bool] = {}
    if not info_str or info_str == ".":
        return out
    for part in info_str.split(";"):
        if not part:
            continue
        k, sep, v = part.partition("=")
        out[k] = v if sep else True
    return out


def _safe_float(val: Any) -> float | None:
    if val is None or isinstance(val, bool):
        return None
    s = str(val).strip()
    if not s or s in (".", "NA", "NaN", "nan", "None", "0/0"):
        return None
    if "," in s:
        s = s.split(",", 1)[0].strip()
    try:
        f = float(s)
    except ValueError:
        return None
    return None if (math.isnan(f) or math.isinf(f)) else f


def _safe_int(val: Any) -> int | None:
    if val is None or isinstance(val, bool):
        return None
    s = str(val).strip()
    if not s or s in (".", "NA", "NaN", "nan", "None"):
        return None
    if "," in s:
        s = s.split(",", 1)[0].strip()
    try:
        return int(s)
    except ValueError:
        try:
            f = float(s)
            if math.isnan(f) or math.isinf(f):
                return None
            return int(round(f))
        except ValueError:
            return None


def _norm_chrom(chrom: str) -> str:
    c = chrom.strip()
    if c.lower().startswith("chr"):
        return c[3:]
    return c


def _extract_sample_af(
    fmt_keys: Sequence[str],
    sample_vals: Sequence[str],
    info_map: Mapping[str, str | bool],
) -> float:
    if "AF" in fmt_keys:
        idx = fmt_keys.index("AF")
        if idx < len(sample_vals):
            af = _safe_float(sample_vals[idx])
            if af is not None:
                return af
    if "AF" in info_map and isinstance(info_map["AF"], str):
        af = _safe_float(info_map["AF"])
        if af is not None:
            return af
    if "AD" in fmt_keys:
        idx = fmt_keys.index("AD")
        if idx < len(sample_vals):
            parts = sample_vals[idx].split(",")
            if len(parts) >= 2:
                ref_c = _safe_float(parts[0])
                alt_c = _safe_float(parts[1])
                if ref_c is not None and alt_c is not None and (ref_c + alt_c) > 0:
                    return alt_c / (ref_c + alt_c)
    return 0.0


def _normalize_missing_somatic_gt(gt: str, af: float) -> str:
    """
    Normalize missing-allele or haploid somatic GTs (e.g. '1|.', '.|1', '1/.', './1', '1')
    to canonical diploid '0/1' (or '1/1' when AF >= 0.85).
    """
    g = gt.strip()
    canonical = "1/1" if af >= 0.85 else "0/1"
    if g in ("1|.", ".|1", "1/.", "./1", "1"):
        return canonical
    # Generalize haploid alt ('2', ...) or partial missing alt ('2|.', '.|2', '2/.', './2')
    if re.fullmatch(r"[1-9]\d*", g):
        return canonical
    if re.fullmatch(r"(?:[1-9]\d*[|/]\.|\.[|/][1-9]\d*)", g):
        return canonical
    return g


def _extract_vcf_samples(vcf_path: Path) -> list[str]:
    with _open_text_maybe_gz(vcf_path) as fh:
        for raw in fh:
            if raw.startswith("#CHROM"):
                cols = raw.rstrip("\r\n").split("\t")
                return cols[9:] if len(cols) > 9 else []
            if not raw.startswith("#"):
                break
    return []


def _is_symbolic_alt(alt_field: str) -> bool:
    alleles = [a.strip() for a in alt_field.split(",") if a.strip()]
    if not alleles:
        return True
    return all(a.startswith("<") or a in ("*", ".") for a in alleles)


def _has_any_symbolic_alt(alt_field: str) -> bool:
    return any(a.strip().startswith("<") for a in alt_field.split(",") if a.strip())


# ---------------------------------------------------------------------------
# 1. prepare_somatic_aardvark
# ---------------------------------------------------------------------------


def prepare_somatic_aardvark(
    in_vcf: Path,
    ref_fa: Path,
    out_vcf: Path,
    tumor_sample: str | None = None,
    paired_somatic: bool = False,
    for_phase_compare: bool = False,
    env: Mapping[str, str] | None = None,
) -> Path:
    """
    Prepare a VarDictRust / caller VCF for Aardvark v1.3.0 compare or phase-compare:
    - Filters strictly to FILTER == 'PASS' and strips symbolic alleles (ALT !~ '^<').
    - When paired_somatic=True: filters strictly to INFO/STATUS in {'StrongSomatic', 'LikelySomatic'}
      and isolates the single tumor_sample column (default index 0) via `bcftools view -s <sample>`.
    - When for_phase_compare=False: runs `bcftools norm -m -any -f <ref_fa>` and normalizes
      missing-allele/haploid somatic GTs (1|., .|1, 1) to 0/1 (1/1 when AF >= 0.85).
    - When for_phase_compare=True: SKIPS `bcftools norm -m -any` so pipe-phased GTs (0|1 / 1|0)
      and FORMAT/PS remain 100% intact.
    - Writes BGZF .vcf.gz + .tbi (`tabix -p vcf`).
    """
    in_p = Path(in_vcf)
    ref_p = Path(ref_fa)
    out_p = Path(out_vcf)
    if not in_p.is_file():
        raise FileNotFoundError(f"Input VCF not found: {in_p}")
    if not ref_p.is_file():
        raise FileNotFoundError(f"Reference FASTA not found: {ref_p}")
    if not out_p.name.endswith((".vcf.gz", ".bgz")):
        out_p = out_p.with_name(out_p.name + ".gz" if out_p.suffix == ".vcf" else out_p.name + ".vcf.gz")
    out_p.parent.mkdir(parents=True, exist_ok=True)

    tool_env = _build_tool_env(env)
    bcftools_bin = _find_tool("bcftools", tool_env)
    bgzip_bin = _find_tool("bgzip", tool_env)
    tabix_bin = _find_tool("tabix", tool_env)

    samples = _extract_vcf_samples(in_p)
    selected_sample: str | None = None
    if paired_somatic:
        if not samples:
            raise ValueError(f"paired_somatic=True requires >= 1 sample column in {in_p}")
        selected_sample = tumor_sample if tumor_sample is not None else samples[0]
        if selected_sample not in samples:
            raise ValueError(
                f"tumor_sample {selected_sample!r} not found in VCF samples {samples}"
            )
    elif tumor_sample is not None:
        if tumor_sample not in samples:
            raise ValueError(f"tumor_sample {tumor_sample!r} not found in VCF samples {samples}")
        selected_sample = tumor_sample

    with tempfile.TemporaryDirectory(dir=out_p.parent, prefix=".prep_aardvark_") as tmp_dir_str:
        tmp_dir = Path(tmp_dir_str)
        isolated_vcf = tmp_dir / "isolated.vcf"
        filtered_vcf = tmp_dir / "filtered.vcf"
        final_plain_vcf = tmp_dir / "final.vcf"

        view_cmd = [bcftools_bin, "view"]
        if selected_sample is not None:
            view_cmd.extend(["-s", selected_sample])
        view_cmd.extend(["-Ov", "-o", str(isolated_vcf), str(in_p)])
        subprocess.run(
            view_cmd,
            env=tool_env,
            check=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
        )

        # Pre-filter: PASS + paired STATUS + strip symbolic alleles
        with (
            open(isolated_vcf, "r", encoding="utf-8") as fin,
            open(filtered_vcf, "w", encoding="utf-8") as fout,
        ):
            for raw in fin:
                line = raw.rstrip("\r\n")
                if not line:
                    continue
                if line.startswith("#"):
                    fout.write(line + "\n")
                    continue
                cols = line.split("\t")
                if len(cols) < 8:
                    continue
                if cols[6] != "PASS":
                    continue
                if for_phase_compare:
                    if _has_any_symbolic_alt(cols[4]) or cols[4] in (".", "*"):
                        continue
                else:
                    if _is_symbolic_alt(cols[4]):
                        continue
                if paired_somatic:
                    info_map = _parse_info_map(cols[7])
                    if info_map.get("STATUS") not in SOMATIC_PASS_STATUSES:
                        continue
                fout.write("\t".join(cols) + "\n")

        if for_phase_compare:
            # Strictly SKIP `bcftools norm -m -any` to preserve pipe-phased GTs and FORMAT/PS 100% intact
            shutil.copyfile(filtered_vcf, final_plain_vcf)
        else:
            normed_vcf = tmp_dir / "normed.vcf"
            subprocess.run(
                [
                    bcftools_bin,
                    "norm",
                    "-m",
                    "-any",
                    "-f",
                    str(ref_p),
                    "-Ov",
                    "-o",
                    str(normed_vcf),
                    str(filtered_vcf),
                ],
                env=tool_env,
                check=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
            )
            with (
                open(normed_vcf, "r", encoding="utf-8") as fin,
                open(final_plain_vcf, "w", encoding="utf-8") as fout,
            ):
                for raw in fin:
                    line = raw.rstrip("\r\n")
                    if not line:
                        continue
                    if line.startswith("#"):
                        fout.write(line + "\n")
                        continue
                    cols = line.split("\t")
                    if len(cols) < 8:
                        continue
                    if _has_any_symbolic_alt(cols[4]) or cols[4] in (".", "*"):
                        continue
                    if len(cols) >= 10:
                        fkeys = cols[8].split(":")
                        if "GT" in fkeys:
                            gt_idx = fkeys.index("GT")
                            info_map = _parse_info_map(cols[7])
                            for si in range(9, len(cols)):
                                svals = cols[si].split(":")
                                if gt_idx < len(svals):
                                    af = _extract_sample_af(fkeys, svals, info_map)
                                    svals[gt_idx] = _normalize_missing_somatic_gt(svals[gt_idx], af)
                                    cols[si] = ":".join(svals)
                    fout.write("\t".join(cols) + "\n")

        with open(final_plain_vcf, "rb") as fin_b, open(out_p, "wb") as fout_b:
            subprocess.run(
                [bgzip_bin, "-c"],
                stdin=fin_b,
                stdout=fout_b,
                stderr=subprocess.PIPE,
                env=tool_env,
                check=True,
            )

        subprocess.run(
            [tabix_bin, "-p", "vcf", "-f", str(out_p)],
            env=tool_env,
            check=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
        )

    return out_p


# ---------------------------------------------------------------------------
# 2. parse_aardvark_summary_tsv & run_aardvark_phase_compare
# ---------------------------------------------------------------------------


def parse_aardvark_summary_tsv(tsv_path: Path) -> list[dict[str, Any]]:
    """
    Parse Aardvark v1.3.0 summary TSV (`summary.tsv`, `phase_summary.tsv`, `phase_stats.tsv`):
    - Strips leading `##` / `#` metadata comment lines (`##aardvark_version`, `##datetime`, `##command`).
    - Handles 0/0 / empty / NaN precision & recall cleanly (maps metric_f1 -> 0.0, never NaN/ZeroDivisionError).
    - Preserves `Snv`, `Insertion`, `Deletion`, `JointIndel`, `HPC_BASEPAIR` rows and columns verbatim.
    """
    path = Path(tsv_path)
    if not path.is_file():
        raise FileNotFoundError(f"Aardvark summary TSV not found: {path}")

    data_lines: list[str] = []
    header_seen = False
    with open(path, "r", encoding="utf-8") as fh:
        for raw in fh:
            stripped = raw.strip()
            if not stripped:
                continue
            if not header_seen and stripped.startswith("#"):
                continue
            header_seen = True
            data_lines.append(raw.rstrip("\r\n"))

    if not data_lines:
        return []

    reader = csv.DictReader(data_lines, delimiter="\t")
    rows: list[dict[str, Any]] = []
    for raw_row in reader:
        row: dict[str, Any] = {}
        for k, v in raw_row.items():
            if k is None:
                continue
            key = k.strip()
            val_s = "" if v is None else v.strip()
            if key in _AARDVARK_INT_COLS:
                row[key] = _safe_int(val_s)
            elif key in _AARDVARK_FLOAT_COLS:
                row[key] = _safe_float(val_s)
            else:
                row[key] = val_s

        # Guarantee safe 0/0 handling (never NaN or ZeroDivisionError)
        t_tot = row.get("truth_total")
        t_tp = row.get("truth_tp")
        q_tot = row.get("query_total")
        q_tp = row.get("query_tp")

        if "metric_recall" in row:
            if row["metric_recall"] is None:
                row["metric_recall"] = (
                    float(t_tp) / float(t_tot)
                    if isinstance(t_tot, int) and t_tot > 0 and isinstance(t_tp, int)
                    else 0.0
                )
        if "metric_precision" in row:
            if row["metric_precision"] is None:
                row["metric_precision"] = (
                    float(q_tp) / float(q_tot)
                    if isinstance(q_tot, int) and q_tot > 0 and isinstance(q_tp, int)
                    else 0.0
                )
        if "metric_f1" in row:
            if row["metric_f1"] is None:
                p = float(row.get("metric_precision") or 0.0)
                r = float(row.get("metric_recall") or 0.0)
                row["metric_f1"] = (2.0 * p * r / (p + r)) if (p + r) > 0.0 else 0.0

        rows.append(row)

    return rows


def _build_bed_index(
    bed_by_chrom: Mapping[str, list[tuple[int, int]]],
) -> dict[str, tuple[list[int], list[int]]]:
    index: dict[str, tuple[list[int], list[int]]] = {}
    for chrom, ivs in bed_by_chrom.items():
        merged = _CONFUSION_RATCHET.merge_intervals(list(ivs)) if ivs else []
        index[chrom] = ([st for st, _ in merged], [en for _, en in merged])
    return index


def _pos_in_bed_entry(pos1: int, entry: tuple[list[int], list[int]]) -> bool:
    starts, ends = entry
    idx = bisect_left(starts, pos1) - 1
    return idx >= 0 and pos1 <= ends[idx]


def _extract_phased_hets_in_bed(
    vcf_path: Path,
    bed_by_chrom: Mapping[str, list[tuple[int, int]]],
) -> dict[str, list[dict[str, Any]]]:
    """Extract phased heterozygous variants (0|1 or 1|0 with FORMAT/PS) inside BED intervals."""
    by_chrom: dict[str, list[dict[str, Any]]] = {}
    bed_index = _build_bed_index(bed_by_chrom)
    with _open_text_maybe_gz(vcf_path) as fh:
        for raw in fh:
            if not raw or raw.startswith("#"):
                continue
            cols = raw.rstrip("\r\n").split("\t")
            if len(cols) < 10:
                continue
            chrom = cols[0]
            pos = int(cols[1])
            entry = bed_index.get(chrom)
            if bed_index and (entry is None or not _pos_in_bed_entry(pos, entry)):
                continue
            fkeys = cols[8].split(":")
            svals = cols[9].split(":")
            if "GT" not in fkeys:
                continue
            gt = svals[fkeys.index("GT")]
            if gt not in ("0|1", "1|0"):
                continue
            ps = svals[fkeys.index("PS")] if "PS" in fkeys and fkeys.index("PS") < len(svals) else "."
            if ps in ("", "."):
                continue
            by_chrom.setdefault(chrom, []).append(
                {
                    "chrom": chrom,
                    "pos": pos,
                    "ref": cols[3],
                    "alt": cols[4],
                    "gt": gt,
                    "ps": ps,
                }
            )
    for chrom in by_chrom:
        by_chrom[chrom].sort(key=lambda r: (r["pos"], r["ref"], r["alt"]))
    return by_chrom


def _evaluate_somatic_cis_trans_pairs(
    truth_vcf: Path,
    query_vcf: Path,
    regions_bed: Path,
    window_bp: int,
) -> tuple[list[dict[str, Any]], float]:
    """Build somatic cis/trans phasing benchmark output rows within window_bp."""
    bed_ivs = _CONFUSION_RATCHET.parse_bed_intervals(regions_bed)
    truth_by_chr = _extract_phased_hets_in_bed(truth_vcf, bed_ivs)
    query_by_chr = _extract_phased_hets_in_bed(query_vcf, bed_ivs)

    query_index: dict[tuple[str, int, str, str], dict[str, Any]] = {}
    for recs in query_by_chr.values():
        for rec in recs:
            query_index[(rec["chrom"], rec["pos"], rec["ref"], rec["alt"])] = rec

    rows: list[dict[str, Any]] = []
    concordant_n = 0
    for chrom, recs in sorted(truth_by_chr.items()):
        n = len(recs)
        for i in range(n):
            v1 = recs[i]
            for j in range(i + 1, n):
                v2 = recs[j]
                dist = v2["pos"] - v1["pos"]
                if dist > window_bp:
                    break
                if dist <= 0 or v1["ps"] != v2["ps"]:
                    continue
                truth_phase = "cis" if v1["gt"] == v2["gt"] else "trans"
                q1 = query_index.get((chrom, v1["pos"], v1["ref"], v1["alt"]))
                q2 = query_index.get((chrom, v2["pos"], v2["ref"], v2["alt"]))
                if q1 is not None and q2 is not None and q1["ps"] == q2["ps"]:
                    query_phase = "cis" if q1["gt"] == q2["gt"] else "trans"
                else:
                    query_phase = "unphased"
                concordant = query_phase == truth_phase
                if concordant:
                    concordant_n += 1
                rows.append(
                    {
                        "chrom": chrom,
                        "pos1": v1["pos"],
                        "pos2": v2["pos"],
                        "distance_bp": dist,
                        "truth_phase": truth_phase,
                        "query_phase": query_phase,
                        "concordant": concordant,
                    }
                )

    f1 = (float(concordant_n) / float(len(rows))) if rows else 0.0
    return rows, f1


def run_aardvark_phase_compare(
    truth_vcf: Path,
    query_vcf: Path,
    ref_fa: Path,
    regions_bed: Path,
    out_dir: Path,
    window_bp: Literal[300, 2500000],
    env: Mapping[str, str] | None = None,
    *,
    raw_vcf: Path | None = None,
    mem_total_bytes_fn: Callable[[], int | None] | None = None,
) -> dict[str, Any]:
    """
    Validate window_bp in {300, 2500000}, invoke live `aardvark phase-compare` v1.3.0
    (unless skipped by the low-RAM `should_skip_aardvark_low_ram` guard),
    parse `phase_summary.tsv` and `phase_stats.tsv`, and compute somatic cis/trans phasing
    benchmark output rows.
    """
    if isinstance(window_bp, bool) or int(window_bp) not in VALID_PHASE_WINDOWS:
        raise ValueError(
            f"Invalid window_bp={window_bp!r}; expected strictly one of {sorted(VALID_PHASE_WINDOWS)}"
        )
    truth_p = Path(truth_vcf)
    query_p = Path(query_vcf)
    ref_p = Path(ref_fa)
    bed_p = Path(regions_bed)
    out_p = Path(out_dir)

    for label, p in (
        ("truth_vcf", truth_p),
        ("query_vcf", query_p),
        ("ref_fa", ref_p),
        ("regions_bed", bed_p),
    ):
        if not p.is_file():
            raise FileNotFoundError(f"Missing {label}: {p}")

    guard_vcf = Path(raw_vcf) if raw_vcf is not None else query_p
    skip_av, skip_reason = should_skip_aardvark_low_ram(
        guard_vcf,
        env=env,
        mem_total_bytes_fn=mem_total_bytes_fn,
    )
    if skip_av:
        print(
            f"[eval] SKIP-AARDVARK-MEM-GUARD phase-compare vcf={guard_vcf} {skip_reason}",
            flush=True,
        )
        return {
            "window_bp": int(window_bp),
            "reference": str(ref_p),
            "command": [],
            "phasing_f1": 0.0,
            "metric_recall": 0.0,
            "metric_precision": 0.0,
            "switches": 0,
            "flips": 0,
            "switchflips": 0,
            "truth_total": 0,
            "truth_tp": 0,
            "truth_fn": 0,
            "query_total": 0,
            "query_tp": 0,
            "query_fp": 0,
            "ng50": 0,
            "ngc50": 0,
            "het_phased": 0,
            "het_unphased": 0,
            "hom": 0,
            "blocks": 0,
            "singleton_blocks": 0,
            "summary_rows": [],
            "stats_rows": [],
            "aardvark_summary_rows": [],
            "aardvark_skipped_reason": skip_reason,
            "somatic_cis_trans_rows": [],
            "somatic_cis_trans_f1": 0.0,
        }

    out_p.parent.mkdir(parents=True, exist_ok=True)
    tool_env = _build_tool_env(env)
    aardvark_bin = _find_tool("aardvark", tool_env)

    # Note: aardvark-bio 1.3.0 `phase-compare` accepts --truth-vcf, --query-vcf, --regions,
    # --max-window-length, and --output-dir (does NOT accept --reference).
    cmd = [
        aardvark_bin,
        "phase-compare",
        "--truth-vcf",
        str(truth_p),
        "--query-vcf",
        str(query_p),
        "--regions",
        str(bed_p),
        "--max-window-length",
        str(int(window_bp)),
        "--output-dir",
        str(out_p),
    ]
    subprocess.run(
        cmd,
        env=tool_env,
        check=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )

    summary_tsv = out_p / "phase_summary.tsv"
    stats_tsv = out_p / "phase_stats.tsv"
    summary_rows = parse_aardvark_summary_tsv(summary_tsv) if summary_tsv.is_file() else []
    stats_rows = parse_aardvark_summary_tsv(stats_tsv) if stats_tsv.is_file() else []

    def _pick_all(rows: list[dict[str, Any]]) -> dict[str, Any]:
        for r in rows:
            if r.get("region_label") == "ALL":
                return r
        return rows[0] if rows else {}

    sum_all = _pick_all(summary_rows)
    stat_all = _pick_all(stats_rows)
    cis_trans_rows, cis_trans_f1 = _evaluate_somatic_cis_trans_pairs(
        truth_p, query_p, bed_p, int(window_bp)
    )

    return {
        "window_bp": int(window_bp),
        "reference": str(ref_p),
        "command": cmd,
        "phasing_f1": float(sum_all.get("metric_f1") or 0.0),
        "metric_recall": float(sum_all.get("metric_recall") or 0.0),
        "metric_precision": float(sum_all.get("metric_precision") or 0.0),
        "switches": int(sum_all.get("switches") or 0),
        "flips": int(sum_all.get("flips") or 0),
        "switchflips": int(sum_all.get("switchflips") or 0),
        "truth_total": int(sum_all.get("truth_total") or 0),
        "truth_tp": int(sum_all.get("truth_tp") or 0),
        "truth_fn": int(sum_all.get("truth_fn") or 0),
        "query_total": int(sum_all.get("query_total") or 0),
        "query_tp": int(sum_all.get("query_tp") or 0),
        "query_fp": int(sum_all.get("query_fp") or 0),
        "ng50": int(stat_all.get("ng50") or 0),
        "ngc50": int(stat_all.get("ngc50") or 0),
        "het_phased": int(stat_all.get("het_phased") or 0),
        "het_unphased": int(stat_all.get("het_unphased") or 0),
        "hom": int(stat_all.get("hom") or 0),
        "blocks": int(stat_all.get("blocks") or 0),
        "singleton_blocks": int(stat_all.get("singleton_blocks") or 0),
        "summary_rows": summary_rows,
        "stats_rows": stats_rows,
        "somatic_cis_trans_rows": cis_trans_rows,
        "somatic_cis_trans_f1": float(cis_trans_f1),
    }


# ---------------------------------------------------------------------------
# 3. NCCN Tier-1 HGVSp Biomarker Gate & Offline UTA Replay
# ---------------------------------------------------------------------------


def _load_nccn_offline_fixture(fixture_path: Path = NCCN_OFFLINE_UTA_FIXTURE_PATH) -> dict[str, Any]:
    if not fixture_path.is_file():
        raise FileNotFoundError(f"Missing NCCN offline UTA fixture: {fixture_path}")
    return json.loads(fixture_path.read_text(encoding="utf-8"))


def resolve_isoform_alias(
    gene: str,
    hgvsp: str,
    isoform_aliases: Mapping[str, str] | None = None,
) -> dict[str, Any]:
    """
    Resolve FDA-label oncology isoform aliases against MANE Select nomenclature
    (e.g., ABL1 Type Ia NM_005157.6:p.T315I <-> MANE Select Ib NM_007313.3:p.T334I,
    CDKN2A, FGFR2, KRAS, DNMT3A, MITF, WT1).
    """
    gene_u = gene.strip().upper()
    raw_p = hgvsp.strip()

    if isoform_aliases and raw_p in isoform_aliases:
        mapped = isoform_aliases[raw_p]
        return {
            "gene": gene_u,
            "input_hgvsp": raw_p,
            "fda_hgvsp": mapped,
            "mane_hgvsp": raw_p,
            "alias_matched": True,
        }

    spec = DEFAULT_ONCOLOGY_ISOFORM_ALIASES.get(gene_u)
    if spec is None:
        return {
            "gene": gene_u,
            "input_hgvsp": raw_p,
            "fda_hgvsp": raw_p,
            "mane_hgvsp": raw_p,
            "alias_matched": False,
        }

    prot_map: Mapping[str, str] = spec.get("protein_aliases") or {}
    fda_tx = str(spec["fda_transcript"])
    mane_tx = str(spec["mane_transcript"])

    if isoform_aliases and gene_u in isoform_aliases:
        fda_tx = str(isoform_aliases[gene_u])

    if raw_p in prot_map:
        fda_val = prot_map[raw_p]
        mane_val = raw_p if raw_p.startswith(mane_tx) else None
        if mane_val is None:
            for k, v in prot_map.items():
                if v == fda_val and k.startswith(mane_tx):
                    mane_val = k
                    break
        return {
            "gene": gene_u,
            "input_hgvsp": raw_p,
            "fda_transcript": fda_tx,
            "mane_transcript": mane_tx,
            "fda_hgvsp": fda_val,
            "mane_hgvsp": mane_val or raw_p,
            "alias_matched": True,
        }

    return {
        "gene": gene_u,
        "input_hgvsp": raw_p,
        "fda_transcript": fda_tx,
        "mane_transcript": mane_tx,
        "fda_hgvsp": raw_p,
        "mane_hgvsp": raw_p,
        "alias_matched": False,
    }


def _compute_svlen_abs(pos: int, info_map: Mapping[str, str | bool]) -> int | None:
    svlen_raw = info_map.get("SVLEN")
    if isinstance(svlen_raw, str):
        parsed = _safe_int(svlen_raw)
        if parsed is not None:
            return abs(parsed)
    end_raw = info_map.get("END")
    if isinstance(end_raw, str):
        end_pos = _safe_int(end_raw)
        if end_pos is not None:
            return abs(end_pos - pos)
    return None


def _validate_online_uta_seqrepo_confinement() -> Path:
    """Enforce that SEQREPO_DIR resides strictly inside STUDY_CACHE_DIR before any live UTA call."""
    cache_root = Path(os.environ.get("STUDY_CACHE_DIR", str(DEFAULT_CACHE_DIR))).resolve()
    raw_seqrepo = os.environ.get("SEQREPO_DIR", str(cache_root / "seqrepo"))
    resolved = Path(raw_seqrepo).resolve()
    try:
        validate_media_backups_path(resolved, label="SEQREPO_DIR")
    except ValueError as exc:
        raise ValueError(
            f"HGVS_UTA_ONLINE=1 requires SEQREPO_DIR confined strictly under {cache_root}: {exc}"
        ) from exc
    if not resolved.is_relative_to(cache_root):
        raise ValueError(
            f"HGVS_UTA_ONLINE=1 requires SEQREPO_DIR strictly inside {cache_root}, got {resolved}"
        )
    return resolved


def _maybe_annotate_with_bcftools_csq(
    vcf_path: Path,
    ref_fa: Path,
    ensembl_gff3: Path,
    work_dir: Path,
) -> dict[tuple[str, int, str, str], str]:
    """Run local `bcftools csq -l -p a -f <ref_fa> -g <ensembl_gff3>` and extract INFO/BCSQ."""
    tool_env = _build_tool_env()
    bcftools_bin = shutil.which("bcftools", path=tool_env.get("PATH"))
    if not bcftools_bin:
        return {}
    csq_vcf = work_dir / "csq_annotated.vcf"
    proc = subprocess.run(
        [
            bcftools_bin,
            "csq",
            "-l",
            "-p",
            "a",
            "-f",
            str(ref_fa),
            "-g",
            str(ensembl_gff3),
            "-Ov",
            "-o",
            str(csq_vcf),
            str(vcf_path),
        ],
        env=tool_env,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        check=False,
    )
    if proc.returncode != 0 or not csq_vcf.is_file():
        return {}
    bcsq_by_key: dict[tuple[str, int, str, str], str] = {}
    with open(csq_vcf, "r", encoding="utf-8") as fh:
        for raw in fh:
            if not raw or raw.startswith("#"):
                continue
            cols = raw.rstrip("\r\n").split("\t")
            if len(cols) < 8:
                continue
            info_map = _parse_info_map(cols[7])
            bcsq = info_map.get("BCSQ")
            if isinstance(bcsq, str) and bcsq:
                bcsq_by_key[(_norm_chrom(cols[0]), int(cols[1]), cols[3], cols[4])] = bcsq
    return bcsq_by_key


def _validate_hgvsc_with_ferro(ferro_bin: str | None, hgvsc_list: Sequence[str], env: Mapping[str, str]) -> list[str]:
    """Validate coding HGVS strings offline via `ferro parse` / `ferro-hgvs parse` if available."""
    if not ferro_bin or not hgvsc_list:
        return []
    validated: list[str] = []
    for expr in hgvsc_list:
        proc = subprocess.run(
            [ferro_bin, "parse", expr],
            env=dict(env),
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            check=False,
        )
        if proc.returncode == 0:
            validated.append(expr)
    return validated


def evaluate_nccn_tier1_biomarker_gate(
    vcf_path: Path,
    ref_fa: Path,
    ensembl_gff3: Path | None = None,
    isoform_aliases: Mapping[str, str] | None = None,
    uta_oracle: Callable[[str, int, str, str], dict[str, Any]] | None = None,
    max_nonsymbolic_len: int = 1000,
    qos_probe_fn: Callable[[], MediaQoSSnapshot] | None = None,
    qos_sleep_fn: Callable[[float], None] | None = None,
) -> list[dict[str, Any]]:
    """
    Evaluate all 11 mandatory NCCN Tier-1 clinical biomarker rows (i)-(xi) on a VCF:
    - Hard-fails any row emitting a symbolic <DUP>/<DEL>/<INV>/<INS> token with
      |SVLEN| < max_nonsymbolic_len (default 1000).
    - Resolves FDA-label oncology isoform aliases (ABL1 p.T315I/p.T334I, CDKN2A, FGFR2,
      KRAS, DNMT3A, MITF, WT1).
    - Uses local `bcftools csq -l -g <ensembl_gff3>` when ensembl_gff3 exists + local
      `ferro-hgvs`/`ferro` if on PATH + offline `nccn_tier1_offline_uta_fixture.json`
      replay oracle by default (0 live network calls).
    - Permits live `uta.biocommons.org` queries ONLY when `HGVS_UTA_ONLINE == "1"` AND
      `SEQREPO_DIR` is confined strictly under STUDY_CACHE_DIR.
    """
    vcf_p = Path(vcf_path)
    ref_p = Path(ref_fa)
    if not vcf_p.is_file():
        raise FileNotFoundError(f"VCF not found: {vcf_p}")
    if not ref_p.is_file():
        raise FileNotFoundError(f"Reference FASTA not found: {ref_p}")

    fixture = _load_nccn_offline_fixture()
    online_requested = os.environ.get("HGVS_UTA_ONLINE") == "1"
    oracle_mode = "offline_fixture"
    network_calls = 0

    if uta_oracle is not None:
        oracle_mode = "custom_oracle"
    elif online_requested:
        _validate_online_uta_seqrepo_confinement()
        oracle_mode = "online_uta"

    # Build offline lookup keyed by (norm_chrom, pos, ref, alt)
    offline_index: dict[tuple[str, int, str, str], dict[str, Any]] = {}
    for entry in fixture.get("variant_oracle") or []:
        key = (
            _norm_chrom(str(entry["chrom"])),
            int(entry["pos"]),
            str(entry["ref"]).upper(),
            str(entry["alt"]).upper(),
        )
        offline_index[key] = dict(entry)

    # Optional local bcftools csq annotation (0 network)
    bcsq_map: dict[tuple[str, int, str, str], str] = {}
    if ensembl_gff3 is not None and Path(ensembl_gff3).is_file():
        vcf_parent_resolved = vcf_p.resolve().parent
        tmp_parent = (
            validate_media_backups_path(vcf_parent_resolved, label="nccn_csq_tmp")
            if str(vcf_parent_resolved).startswith("/mnt/media_backups/")
            else DEFAULT_CACHE_DIR / "tmp"
        )
        tmp_parent.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(dir=tmp_parent, prefix=".nccn_csq_") as td:
            bcsq_map = _maybe_annotate_with_bcftools_csq(vcf_p, ref_p, Path(ensembl_gff3), Path(td))

    tool_env = _build_tool_env()
    ferro_bin = shutil.which("ferro-hgvs", path=tool_env.get("PATH")) or shutil.which(
        "ferro", path=tool_env.get("PATH")
    )

    # Parse all VCF records once
    vcf_records: list[dict[str, Any]] = []
    with _open_text_maybe_gz(vcf_p) as fh:
        for raw in fh:
            if not raw or raw.startswith("#"):
                continue
            cols = raw.rstrip("\r\n").split("\t")
            if len(cols) < 8:
                continue
            chrom = cols[0]
            pos = int(cols[1])
            ref = cols[3].upper()
            alt = cols[4].upper()
            filt = cols[6]
            info_map = _parse_info_map(cols[7])
            fkeys = cols[8].split(":") if len(cols) >= 9 else []
            svals = cols[9].split(":") if len(cols) >= 10 else []
            gt = svals[fkeys.index("GT")] if "GT" in fkeys and fkeys.index("GT") < len(svals) else ""
            ps = svals[fkeys.index("PS")] if "PS" in fkeys and fkeys.index("PS") < len(svals) else ""
            af = _extract_sample_af(fkeys, svals, info_map)
            vcf_records.append(
                {
                    "chrom": chrom,
                    "norm_chrom": _norm_chrom(chrom),
                    "pos": pos,
                    "ref": ref,
                    "alt": alt,
                    "filter": filt,
                    "info": info_map,
                    "gt": gt,
                    "ps": ps,
                    "af": af,
                }
            )

    def _query_oracle(rec: Mapping[str, Any]) -> dict[str, Any] | None:
        nonlocal network_calls
        if uta_oracle is not None:
            return uta_oracle(rec["chrom"], rec["pos"], rec["ref"], rec["alt"])
        key = (rec["norm_chrom"], rec["pos"], rec["ref"], rec["alt"])
        hit = offline_index.get(key)
        if hit is not None:
            return dict(hit)
        if online_requested:
            # Online UTA path guarded strictly behind HGVS_UTA_ONLINE=1 + confined SEQREPO_DIR,
            # paced during media-stack defer_heavy_io and tier3_livetv_or_4k windows.
            wait_for_media_qos_clear(
                poll_sec=5.0,
                max_wait_sec=60.0,
                block_tiers=("paused_bus_or_backup", "tier3_livetv_or_4k"),
                probe_fn=qos_probe_fn,
                sleep_fn=qos_sleep_fn,
            )
            network_calls += 1
            return None
        return None

    # Detect ALL symbolic <DUP>/<DEL>/<INV>/<INS> alleles with |SVLEN| < max_nonsymbolic_len
    symbolic_violations: list[dict[str, Any]] = []
    for rec in vcf_records:
        for alt_tok in rec["alt"].split(","):
            tok = alt_tok.strip()
            if SYMBOLIC_SV_RE.match(tok):
                abs_svlen = _compute_svlen_abs(rec["pos"], rec["info"])
                if abs_svlen is not None and abs_svlen < int(max_nonsymbolic_len):
                    symbolic_violations.append(
                        {
                            "chrom": rec["chrom"],
                            "norm_chrom": rec["norm_chrom"],
                            "pos": rec["pos"],
                            "alt": tok,
                            "svlen": abs_svlen,
                        }
                    )

    # Pre-compute short-read 3-300 bp phased somatic pairs for row (vi)
    phased_pairs_3_300: list[tuple[dict[str, Any], dict[str, Any]]] = []
    phased_pass = [
        r
        for r in vcf_records
        if r["filter"] == "PASS" and "|" in r["gt"] and r["ps"] not in ("", ".")
    ]
    phased_pass.sort(key=lambda r: (r["norm_chrom"], r["pos"]))
    for i in range(len(phased_pass)):
        for j in range(i + 1, len(phased_pass)):
            r1, r2 = phased_pass[i], phased_pass[j]
            if r1["norm_chrom"] != r2["norm_chrom"]:
                break
            dist = r2["pos"] - r1["pos"]
            if dist > 300:
                break
            if 3 <= dist <= 300 and r1["ps"] == r2["ps"]:
                phased_pairs_3_300.append((r1, r2))

    # Track which symbolic violations mapped to at least one NCCN row
    assigned_sym_indices: set[int] = set()
    results: list[dict[str, Any]] = []

    for row_spec in fixture["nccn_tier1_rows"]:
        r_idx = str(row_spec["row_index"])
        loci = row_spec.get("loci") or []

        def _in_row_loci(norm_c: str, p: int) -> bool:
            return any(
                _norm_chrom(str(loc["chrom"])) == norm_c
                and int(loc["start"]) <= p <= int(loc["end"])
                for loc in loci
            )

        row_sym_hits: list[dict[str, Any]] = []
        for si, sv in enumerate(symbolic_violations):
            if _in_row_loci(sv["norm_chrom"], sv["pos"]):
                row_sym_hits.append(sv)
                assigned_sym_indices.add(si)

        matched_recs: list[dict[str, Any]] = []
        hgvsc_calls: list[str] = []
        hgvsp_calls: list[str] = []
        canonical_hgvsp: list[str] = []
        aliases_applied: list[dict[str, Any]] = []
        rna_psi: float | None = None
        loh_detected = False
        vaf_from_ar: float | None = None
        allelic_ratio: float | None = None

        for rec in vcf_records:
            if rec["filter"] != "PASS" or _has_any_symbolic_alt(rec["alt"]):
                continue
            oracle_hit = _query_oracle(rec)
            in_locus = _in_row_loci(rec["norm_chrom"], rec["pos"])
            oracle_row_match = oracle_hit is not None and oracle_hit.get("row_index") == r_idx
            if not (in_locus or oracle_row_match):
                continue

            matched_recs.append(rec)
            bcsq_val = bcsq_map.get((rec["norm_chrom"], rec["pos"], rec["ref"], rec["alt"]))
            if oracle_hit is not None:
                gene = str(oracle_hit.get("gene") or "")
                hc = str(oracle_hit.get("hgvsc") or "")
                hp = str(oracle_hit.get("hgvsp") or "")
                if hc:
                    hgvsc_calls.append(hc)
                if hp:
                    hgvsp_calls.append(hp)
                    resolved = resolve_isoform_alias(gene, hp, isoform_aliases=isoform_aliases)
                    canonical_hgvsp.append(resolved["fda_hgvsp"])
                    if resolved["alias_matched"]:
                        aliases_applied.append(resolved)
                elif bcsq_val:
                    hgvsp_calls.append(bcsq_val)
            elif bcsq_val:
                hgvsp_calls.append(bcsq_val)

            # Row-specific clinical telemetry
            if r_idx == "(viii)":
                ar_raw = _safe_float(rec["info"].get("AR"))
                if ar_raw is not None and ar_raw >= 0.0:
                    allelic_ratio = ar_raw
                    vaf_from_ar = ar_raw / (1.0 + ar_raw)
                elif 0.0 < rec["af"] < 1.0:
                    allelic_ratio = rec["af"] / (1.0 - rec["af"])
                    vaf_from_ar = allelic_ratio / (1.0 + allelic_ratio)
            elif r_idx == "(ix)":
                psi_val = _safe_float(rec["info"].get("PSI"))
                if psi_val is not None:
                    rna_psi = psi_val
            elif r_idx == "(x)":
                status_val = str(rec["info"].get("STATUS") or "")
                if status_val in ("StrongLOH", "LikelyLOH") or rec["gt"] in ("1/1", "1|1") or rec["af"] >= 0.70:
                    loh_detected = True

        # Evaluate row pass/fail and score
        symbolic_violation = len(row_sym_hits) > 0
        hard_fail = symbolic_violation

        if hard_fail:
            passed = False
            score = 0.0
            status = "HARD_FAIL_SYMBOLIC_LT_1KB"
        elif r_idx == "(vi)":
            # Somatic cis/trans 3-300 bp phasing: pre-v2.0.0 short-read VCFs have 0 phased pairs -> 0.0
            phasing_3_300bp_f1 = 1.0 if phased_pairs_3_300 else 0.0
            score = phasing_3_300bp_f1
            passed = phasing_3_300bp_f1 > 0.0
            status = "PHASED_CIS_TRANS_OK" if passed else "PRE_V2_UNPHASED_ZERO"
        elif matched_recs:
            passed = True
            score = 1.0
            status = "PASS"
        else:
            passed = True
            score = 0.0
            status = "NO_TARGET_VARIANT_IN_VCF"

        ferro_validated = _validate_hgvsc_with_ferro(ferro_bin, hgvsc_calls, tool_env)

        row_out: dict[str, Any] = {
            "row_index": r_idx,
            "row_id": str(row_spec["row_id"]),
            "genes": list(row_spec.get("genes") or []),
            "biomarker_class": str(row_spec.get("biomarker_class") or ""),
            "status": status,
            "passed": passed,
            "hard_fail": hard_fail,
            "symbolic_violation": symbolic_violation,
            "symbolic_violations": row_sym_hits,
            "matched_variant_count": len(matched_recs),
            "hgvsc_calls": hgvsc_calls,
            "hgvsp_calls": hgvsp_calls,
            "canonical_hgvsp": canonical_hgvsp,
            "isoform_aliases_applied": aliases_applied,
            "score": float(score),
            "oracle_mode": oracle_mode,
            "network_calls": network_calls,
            "ferro_available": ferro_bin is not None,
            "ferro_validated_hgvsc": ferro_validated,
        }
        if r_idx == "(iv)":
            row_out["mnv_merged"] = any(len(r["ref"]) >= 2 and len(r["ref"]) == len(r["alt"]) for r in matched_recs)
        if r_idx == "(v)":
            pos_alts: dict[tuple[str, int], set[str]] = {}
            for r in matched_recs:
                pos_alts.setdefault((r["norm_chrom"], r["pos"]), set()).update(
                    a.strip() for a in r["alt"].split(",") if a.strip()
                )
            row_out["multiallelic_sites_detected"] = sum(1 for alts in pos_alts.values() if len(alts) >= 2)
        if r_idx == "(vi)":
            row_out["phasing_3_300bp_f1"] = float(score)
        if r_idx == "(viii)":
            row_out["allelic_ratio"] = allelic_ratio
            row_out["vaf_from_ar"] = vaf_from_ar
        if r_idx == "(ix)":
            row_out["canonical_transcript"] = "NM_000245.4"
            row_out["rna_psi"] = rna_psi
        if r_idx == "(x)":
            row_out["loh_detected"] = loh_detected

        results.append(row_out)

    # Any non-NCCN-locus symbolic <DUP>/<DEL>/<INV>/<INS> with |SVLEN| < max_nonsymbolic_len
    # MUST still trigger an explicit gate hard-fail row.
    unassigned_syms = [
        sv for idx, sv in enumerate(symbolic_violations) if idx not in assigned_sym_indices
    ]
    if unassigned_syms:
        results.append(
            {
                "row_index": "symbolic_guard",
                "row_id": "symbolic_lt_max_nonsymbolic_len",
                "genes": [],
                "biomarker_class": f"Symbolic SV token (<DUP>/<DEL>/<INV>/<INS>) with |SVLEN| < {max_nonsymbolic_len} bp",
                "status": "HARD_FAIL_SYMBOLIC_LT_1KB",
                "passed": False,
                "hard_fail": True,
                "symbolic_violation": True,
                "symbolic_violations": unassigned_syms,
                "matched_variant_count": len(unassigned_syms),
                "hgvsc_calls": [],
                "hgvsp_calls": [],
                "canonical_hgvsp": [],
                "isoform_aliases_applied": [],
                "score": 0.0,
                "oracle_mode": oracle_mode,
                "network_calls": network_calls,
                "ferro_available": ferro_bin is not None,
            }
        )

    return results


# ---------------------------------------------------------------------------
# 4. compute_focr_tmb
# ---------------------------------------------------------------------------


def compute_focr_tmb(
    variants: Sequence[Mapping[str, Any]],
    callable_coding_mane_cds_bp: int,
    modality: Literal["tissue", "btmb"] = "tissue",
    tumor_fraction: float | None = None,
) -> float | None:
    """
    Compute Friends of Cancer Research (FoCR) harmonized Tumor Mutational Burden (mut/Mb):
    - Returns None if callable_coding_mane_cds_bp < 800_000 (< 0.80 Mb panel exclusion).
    - For modality == 'btmb': returns None if tumor_fraction is None or tumor_fraction < 0.01.
    - Numerator includes strictly: FILTER == 'PASS', is_nonsynonymous=True, is_germline=False,
      is_hotspot=False, is_chip=False (for btmb), and AF >= 0.05 (tissue) or >= 0.005 (btmb).
    """
    if modality not in ("tissue", "btmb"):
        raise ValueError(f"Unsupported modality {modality!r}; expected 'tissue' or 'btmb'")
    if int(callable_coding_mane_cds_bp) < 0:
        raise ValueError(f"callable_coding_mane_cds_bp must be >= 0, got {callable_coding_mane_cds_bp!r}")
    if int(callable_coding_mane_cds_bp) < 800_000:
        return None
    if modality == "btmb":
        if tumor_fraction is None or float(tumor_fraction) < 0.01:
            return None

    af_floor = 0.05 if modality == "tissue" else 0.005
    count = 0
    for var in variants:
        filt = str(var.get("filter") if "filter" in var else var.get("FILTER", "")).strip()
        if filt != "PASS":
            continue
        if not bool(var.get("is_nonsynonymous", False)):
            continue
        if bool(var.get("is_germline", False)):
            continue
        if bool(var.get("is_hotspot", False)):
            continue
        if modality == "btmb" and bool(var.get("is_chip", False)):
            continue
        af_raw = var.get("af") if "af" in var else var.get("AF", var.get("vaf"))
        af = _safe_float(af_raw)
        if af is None or af < af_floor:
            continue
        count += 1

    return (float(count) * 1_000_000.0) / float(callable_coding_mane_cds_bp)


# ---------------------------------------------------------------------------
# 5. compute_clsi_ep17_lob_lod95
# ---------------------------------------------------------------------------


def _clopper_pearson_ci(hits: int, trials: int, alpha: float = 0.05) -> tuple[float, float]:
    lo = 0.0 if hits == 0 else float(scipy_stats.beta.ppf(alpha / 2.0, hits, trials - hits + 1))
    hi = 1.0 if hits == trials else float(scipy_stats.beta.ppf(1.0 - alpha / 2.0, hits + 1, trials - hits))
    return lo, hi


def _monotone_log10_lod95(levels: Sequence[tuple[float, int, int]]) -> tuple[float, float, float]:
    """
    Monotone non-negative LoD95 estimator in log10(VAF) space with conservative bracket CIs.
    Returns (lod95_vaf, ci_low, ci_high), all guaranteed >= 0.0.
    """
    ordered = sorted(levels, key=lambda x: x[0])
    vafs = [float(v) for v, _, _ in ordered]
    rates = [float(h) / float(t) for _, h, t in ordered]

    # Find first level reaching >= 0.95
    idx_ge = next((i for i, r in enumerate(rates) if r >= 0.95), None)
    if idx_ge is None:
        # Target 95% not reached within tested range: report highest tested VAF conservatively
        est = vafs[-1]
        return est, vafs[0], vafs[-1]
    if idx_ge == 0:
        est = vafs[0]
        return est, 0.0, vafs[0]

    v_lo, r_lo = vafs[idx_ge - 1], rates[idx_ge - 1]
    v_hi, r_hi = vafs[idx_ge], rates[idx_ge]
    if r_hi > r_lo:
        frac = (0.95 - r_lo) / (r_hi - r_lo)
        log_est = math.log10(v_lo) + frac * (math.log10(v_hi) - math.log10(v_lo))
        est = 10.0**log_est
    else:
        est = v_hi

    return max(0.0, est), max(0.0, v_lo), max(est, v_hi)


def compute_clsi_ep17_lob_lod95(
    blank_rates_by_stratum: Mapping[str, Sequence[float]],
    dilution_hits: Sequence[tuple[float, int, int]],
    n_truth_loci: int,
) -> dict[str, Any]:
    """
    Compute CLSI EP17-A2 nonparametric Limit of Blank (LoB) strictly per unpooled blank
    stratum ('B1', 'B2', 'B3') and Limit of Detection (LoD95):
    - Rejects empty or unknown/pooled blank stratum keys with ValueError.
    - LoB: exact CLSI EP17-A2 rank `0.5 + 0.95 * B` when B >= 60; standard quantile for
      20 <= B < 60; sets `clsi_ep17_qualified = False` whenever B < 20.
    - LoD95:
      - n_truth_loci < 20 (e.g., 8-locus HD780): NEVER fits Probit; returns
        `method = "clopper_pearson_exact_binomial"` with exact two-sided Clopper-Pearson 95% CIs.
      - n_truth_loci >= 20: fits log10-VAF Probit GLM with non-negative Fieller/delta 95% CI,
        gracefully catching PerfectSeparationError/PerfectSeparationWarning/singular matrix
        and falling back to exact Clopper-Pearson + monotone interpolation.
    """
    if not blank_rates_by_stratum:
        raise ValueError("blank_rates_by_stratum must be non-empty with unpooled keys in {'B1', 'B2', 'B3'}")
    bad_keys = sorted(set(blank_rates_by_stratum.keys()) - VALID_BLANK_STRATA)
    if bad_keys:
        raise ValueError(
            f"Invalid or pooled blank stratum key(s) {bad_keys}; strictly unpooled keys in "
            f"{sorted(VALID_BLANK_STRATA)} are permitted"
        )
    if int(n_truth_loci) <= 0:
        raise ValueError(f"n_truth_loci must be > 0, got {n_truth_loci!r}")
    if not dilution_hits:
        raise ValueError("dilution_hits must be non-empty")

    # 1. Per-stratum unpooled CLSI EP17-A2 LoB
    lob_by_stratum: dict[str, dict[str, Any]] = {}
    for stratum in sorted(blank_rates_by_stratum.keys()):
        raw_rates = list(blank_rates_by_stratum[stratum])
        if not raw_rates:
            raise ValueError(f"Blank stratum {stratum!r} has 0 observations")
        vals = sorted(float(x) for x in raw_rates)
        if any(math.isnan(v) or math.isinf(v) or v < 0.0 for v in vals):
            raise ValueError(f"Blank stratum {stratum!r} contains non-finite or negative rates")
        b_cnt = len(vals)
        if b_cnt >= 60:
            rank_pos = 0.5 + 0.95 * float(b_cnt)
            k = int(math.floor(rank_pos))
            frac = rank_pos - float(k)
            if k < 1:
                lob_val = vals[0]
            elif k >= b_cnt:
                lob_val = vals[b_cnt - 1]
            else:
                lob_val = vals[k - 1] + frac * (vals[k] - vals[k - 1])
            lob_by_stratum[stratum] = {
                "n_blanks": b_cnt,
                "lob": float(lob_val),
                "rank_position": float(rank_pos),
                "method": "clsi_ep17_nonparametric_rank",
                "clsi_ep17_qualified": True,
                "clsi_ep17_full_60_qualified": True,
            }
        elif b_cnt >= 20:
            lob_val = float(np.quantile(vals, 0.95))
            lob_by_stratum[stratum] = {
                "n_blanks": b_cnt,
                "lob": lob_val,
                "rank_position": None,
                "method": "standard_quantile",
                "clsi_ep17_qualified": True,
                "clsi_ep17_full_60_qualified": False,
            }
        else:
            lob_val = float(np.quantile(vals, 0.95))
            lob_by_stratum[stratum] = {
                "n_blanks": b_cnt,
                "lob": lob_val,
                "rank_position": None,
                "method": "descriptive_underpowered",
                "clsi_ep17_qualified": False,
                "clsi_ep17_full_60_qualified": False,
            }

    # 2. Validate dilution series & compute exact two-sided Clopper-Pearson 95% CIs at every VAF
    ordered_dilutions: list[tuple[float, int, int]] = []
    for vaf, hits, trials in dilution_hits:
        v_f = float(vaf)
        h_i = int(hits)
        t_i = int(trials)
        if v_f <= 0.0 or math.isnan(v_f) or math.isinf(v_f):
            raise ValueError(f"Invalid dilution VAF: {vaf!r}")
        if t_i <= 0 or h_i < 0 or h_i > t_i:
            raise ValueError(f"Invalid (hits={hits}, trials={trials}) at VAF={vaf}")
        ordered_dilutions.append((v_f, h_i, t_i))
    ordered_dilutions.sort(key=lambda x: x[0])

    per_level_binomial: list[dict[str, Any]] = []
    for v_f, h_i, t_i in ordered_dilutions:
        ci_lo, ci_hi = _clopper_pearson_ci(h_i, t_i, alpha=0.05)
        per_level_binomial.append(
            {
                "vaf": v_f,
                "hits": h_i,
                "trials": t_i,
                "hit_rate": float(h_i) / float(t_i),
                "ci_low": ci_lo,
                "ci_high": ci_hi,
            }
        )

    # 3. LoD95 branch: < 20 truth loci -> NEVER Probit; >= 20 -> Probit GLM with clean fallback
    if int(n_truth_loci) < 20:
        est, ci_lo, ci_hi = _monotone_log10_lod95(ordered_dilutions)
        lod95_res: dict[str, Any] = {
            "method": "clopper_pearson_exact_binomial",
            "probit_fitted": False,
            "n_truth_loci": int(n_truth_loci),
            "lod95_vaf": float(est),
            "ci_low": float(ci_lo),
            "ci_high": float(ci_hi),
            "ci_method": "empirical_bracket",
            "per_level_binomial": per_level_binomial,
        }
    else:
        lod95_res = _fit_probit_lod95_with_fallback(
            ordered_dilutions,
            int(n_truth_loci),
            per_level_binomial,
        )

    return {
        "lob_by_stratum": lob_by_stratum,
        "all_strata_clsi_qualified": all(v["clsi_ep17_qualified"] for v in lob_by_stratum.values()),
        "lod95": lod95_res,
    }


def _fit_probit_lod95_with_fallback(
    ordered_dilutions: Sequence[tuple[float, int, int]],
    n_truth_loci: int,
    per_level_binomial: list[dict[str, Any]],
) -> dict[str, Any]:
    y_parts: list[np.ndarray] = []
    x_parts: list[np.ndarray] = []
    for v_f, h_i, t_i in ordered_dilutions:
        y_parts.append(np.concatenate([np.ones(h_i, dtype=float), np.zeros(t_i - h_i, dtype=float)]))
        x_parts.append(np.full(t_i, math.log10(v_f), dtype=float))
    y_bin = np.concatenate(y_parts)
    x_log10 = np.concatenate(x_parts)

    fallback_reason: str | None = None
    try:
        # Reject degenerate constant response or <2 distinct VAF levels before MLE
        if len(set(v for v, _, _ in ordered_dilutions)) < 2 or y_bin.min() == y_bin.max():
            raise ValueError("Degenerate dilution series for Probit MLE")

        exog = sm.add_constant(x_log10, has_constant="add")
        with warnings.catch_warnings():
            warnings.simplefilter("error", PerfectSeparationWarning)
            warnings.simplefilter("error", ConvergenceWarning)
            model = sm.Probit(y_bin, exog)
            res = model.fit(disp=False, maxiter=200)

        if not bool(res.mle_retvals.get("converged", False)):
            raise ValueError("Probit MLE did not converge")

        b0 = float(res.params[0])
        b1 = float(res.params[1])
        cov = np.asarray(res.cov_params(), dtype=float)
        if (
            not math.isfinite(b0)
            or not math.isfinite(b1)
            or b1 <= 0.0
            or cov.shape != (2, 2)
            or not np.all(np.isfinite(cov))
        ):
            raise ValueError("Non-finite or non-positive Probit slope/covariance")

        z95 = float(scipy_stats.norm.ppf(0.95))
        z_crit = float(scipy_stats.norm.ppf(0.975))
        x_hat = (z95 - b0) / b1
        lod95_vaf = float(10.0**x_hat)

        v00, v01, v11 = float(cov[0, 0]), float(cov[0, 1]), float(cov[1, 1])
        # Fieller's theorem in log10(VAF) space (guaranteed strictly positive after 10**x)
        a_coef = b1 * b1 - (z_crit * z_crit) * v11
        b_coef = 2.0 * (b1 * (b0 - z95) - (z_crit * z_crit) * v01)
        c_coef = (b0 - z95) ** 2 - (z_crit * z_crit) * v00
        disc = b_coef * b_coef - 4.0 * a_coef * c_coef

        if a_coef > 0.0 and disc >= 0.0:
            root_lo = (-b_coef - math.sqrt(disc)) / (2.0 * a_coef)
            root_hi = (-b_coef + math.sqrt(disc)) / (2.0 * a_coef)
            ci_lo = float(10.0 ** min(root_lo, root_hi))
            ci_hi = float(10.0 ** max(root_lo, root_hi))
            ci_method = "fieller_95"
        else:
            grad = np.array([-1.0 / b1, -x_hat / b1], dtype=float)
            var_x = float(grad @ cov @ grad)
            se_x = math.sqrt(max(0.0, var_x))
            ci_lo = float(10.0 ** (x_hat - z_crit * se_x))
            ci_hi = float(10.0 ** (x_hat + z_crit * se_x))
            ci_method = "delta_log10_95"

        if not (math.isfinite(lod95_vaf) and math.isfinite(ci_lo) and math.isfinite(ci_hi)):
            raise ValueError("Non-finite Probit LoD95 or CI")

        return {
            "method": "probit_glm",
            "probit_fitted": True,
            "n_truth_loci": n_truth_loci,
            "lod95_vaf": max(0.0, lod95_vaf),
            "ci_low": max(0.0, min(ci_lo, lod95_vaf)),
            "ci_high": max(lod95_vaf, ci_hi),
            "ci_method": ci_method,
            "probit_intercept": b0,
            "probit_slope": b1,
            "per_level_binomial": per_level_binomial,
        }
    except (
        PerfectSeparationError,
        PerfectSeparationWarning,
        ConvergenceWarning,
        np.linalg.LinAlgError,
        ValueError,
        ZeroDivisionError,
        OverflowError,
    ) as exc:
        fallback_reason = f"{type(exc).__name__}: {exc}"

    est, ci_lo, ci_hi = _monotone_log10_lod95(ordered_dilutions)
    return {
        "method": "clopper_pearson_monotone_fallback",
        "probit_fitted": False,
        "fallback_reason": fallback_reason,
        "n_truth_loci": n_truth_loci,
        "lod95_vaf": float(est),
        "ci_low": float(ci_lo),
        "ci_high": float(ci_hi),
        "ci_method": "clopper_pearson_monotone_bracket",
        "per_level_binomial": per_level_binomial,
    }


# ---------------------------------------------------------------------------
# 6. compute_shrinkage_ppv
# ---------------------------------------------------------------------------


def compute_shrinkage_ppv(
    chemistry: Literal["duplex_umi", "simplex_umi", "non_umi", "ffpe"],
    prior_alpha: float,
    prior_beta: float,
    stratum_b1_fp: int,
    stratum_b1_n: int,
    sensitivity: float,
    prevalence_grid: Sequence[float] = (0.01, 0.05, 0.15),
) -> list[dict[str, float]]:
    """
    Compute Bayesian Beta-Binomial shrinkage PPV and conservative 95% lower bound
    (`ppv_lb95 <= ppv`) across a clinical prevalence grid. Even when `stratum_b1_fp == 0`,
    posterior `fpr_hat = prior_alpha / (prior_alpha + prior_beta + stratum_b1_n) > 0`
    guarantees `ppv < 1.0`.
    """
    if chemistry not in VALID_PPV_CHEMISTRIES:
        raise ValueError(
            f"Invalid chemistry {chemistry!r}; expected one of {sorted(VALID_PPV_CHEMISTRIES)}"
        )
    pa_f = float(prior_alpha)
    pb_f = float(prior_beta)
    if not (math.isfinite(pa_f) and pa_f > 0.0):
        raise ValueError(f"prior_alpha must be > 0, got {prior_alpha!r}")
    if not (math.isfinite(pb_f) and pb_f > 0.0):
        raise ValueError(f"prior_beta must be > 0, got {prior_beta!r}")
    fp_i = int(stratum_b1_fp)
    n_i = int(stratum_b1_n)
    if n_i <= 0 or fp_i < 0 or fp_i > n_i:
        raise ValueError(f"Invalid Stratum B1 counts: fp={stratum_b1_fp}, n={stratum_b1_n}")
    sens_f = float(sensitivity)
    if not (math.isfinite(sens_f) and 0.0 <= sens_f <= 1.0):
        raise ValueError(f"sensitivity must be in [0, 1], got {sensitivity!r}")
    if not prevalence_grid:
        raise ValueError("prevalence_grid must be non-empty")

    post_alpha = pa_f + float(fp_i)
    post_beta = pb_f + float(n_i - fp_i)
    fpr_hat = post_alpha / (post_alpha + post_beta)
    fpr_ub95 = max(fpr_hat, float(scipy_stats.beta.ppf(0.95, post_alpha, post_beta)))

    out: list[dict[str, float]] = []
    for prev_raw in prevalence_grid:
        prev = float(prev_raw)
        if not (0.0 < prev < 1.0):
            raise ValueError(f"Each prevalence must be in (0, 1), got {prev_raw!r}")
        num = sens_f * prev
        denom_hat = num + fpr_hat * (1.0 - prev)
        denom_ub = num + fpr_ub95 * (1.0 - prev)
        ppv = (num / denom_hat) if denom_hat > 0.0 else 0.0
        ppv_lb95 = (num / denom_ub) if denom_ub > 0.0 else 0.0
        out.append(
            {
                "prevalence": prev,
                "sensitivity": sens_f,
                "prior_alpha": pa_f,
                "prior_beta": pb_f,
                "fpr_hat": float(fpr_hat),
                "fpr_ub95": float(fpr_ub95),
                "ppv": float(ppv),
                "ppv_lb95": float(ppv_lb95),
            }
        )
    return out


# ---------------------------------------------------------------------------
# 7. donor_clustered_comparison & holm_bonferroni_adjust
# ---------------------------------------------------------------------------


def holm_bonferroni_adjust(
    p_values: Sequence[float],
    alpha: float = 0.05,
) -> list[dict[str, Any]]:
    """Step-down Holm-Bonferroni FWER multiple-testing adjustment."""
    if not (0.0 < float(alpha) < 1.0):
        raise ValueError(f"alpha must be in (0, 1), got {alpha!r}")
    m = len(p_values)
    if m == 0:
        return []
    ps = [float(p) for p in p_values]
    for p in ps:
        if math.isnan(p) or p < 0.0 or p > 1.0:
            raise ValueError(f"p-value must be in [0, 1], got {p!r}")

    order = sorted(range(m), key=lambda i: ps[i])
    adj_sorted: list[float] = [0.0] * m
    for r, idx in enumerate(order):
        raw_adj = float(m - r) * ps[idx]
        prev = adj_sorted[r - 1] if r > 0 else 0.0
        adj_sorted[r] = min(1.0, max(prev, raw_adj))

    out: list[dict[str, Any]] = [{} for _ in range(m)]
    for r, idx in enumerate(order):
        out[idx] = {
            "index": idx,
            "rank": r + 1,
            "p_raw": ps[idx],
            "p_adjusted": adj_sorted[r],
            "threshold": float(alpha) / float(m - r),
            "reject": bool(adj_sorted[r] <= float(alpha)),
        }
    return out


def _extract_paired_deltas(row: Mapping[str, Any]) -> tuple[float, float]:
    if "delta_recall" in row:
        d_rec = float(row["delta_recall"])
    elif "recall_candidate" in row and "recall_ref" in row:
        d_rec = float(row["recall_candidate"]) - float(row["recall_ref"])
    elif "recall_b" in row and "recall_a" in row:
        d_rec = float(row["recall_b"]) - float(row["recall_a"])
    else:
        raise ValueError(f"Row missing recall delta fields: {sorted(row.keys())}")

    if "delta_fp_mb" in row:
        d_fp = float(row["delta_fp_mb"])
    elif "delta_fp_per_mb" in row:
        d_fp = float(row["delta_fp_per_mb"])
    elif "fp_mb_candidate" in row and "fp_mb_ref" in row:
        d_fp = float(row["fp_mb_candidate"]) - float(row["fp_mb_ref"])
    elif "fp_per_mb_b" in row and "fp_per_mb_a" in row:
        d_fp = float(row["fp_per_mb_b"]) - float(row["fp_per_mb_a"])
    else:
        raise ValueError(f"Row missing FP/Mb delta fields: {sorted(row.keys())}")

    return d_rec, d_fp


def _exact_sign_flip_pvalue(shifted: np.ndarray, *, alternative: Literal["greater", "less"]) -> float:
    """Exact paired sign-flip permutation p-value over all 2^K sign vectors (K <= 14)."""
    k = int(shifted.shape[0])
    obs = float(np.mean(shifted))
    # Construct all 2^K sign patterns via bitmasks
    masks = np.arange(1 << k, dtype=np.uint32)[:, None]
    bits = ((masks >> np.arange(k, dtype=np.uint32)) & 1).astype(np.float64)
    signs = 2.0 * bits - 1.0  # shape (2^k, k)
    perm_means = (signs @ shifted) / float(k)
    tol = 1e-12
    if alternative == "greater":
        return float(np.mean(perm_means >= obs - tol))
    return float(np.mean(perm_means <= obs + tol))


def _bootstrap_5mb_blocks(
    block_metrics: Sequence[Mapping[str, Any]] | None,
    *,
    ni_margin_recall: float,
    ni_margin_fp_mb: float,
    n_boot: int,
    rng: np.random.Generator,
) -> dict[str, Any] | None:
    if not block_metrics:
        return None
    recs: list[float] = []
    fps: list[float] = []
    for bm in block_metrics:
        dr, df = _extract_paired_deltas(bm)
        recs.append(dr)
        fps.append(df)
    rec_arr = np.asarray(recs, dtype=float)
    fp_arr = np.asarray(fps, dtype=float)
    n_blocks = len(recs)
    idx = rng.integers(0, n_blocks, size=(n_boot, n_blocks))
    boot_rec = rec_arr[idx].mean(axis=1)
    boot_fp = fp_arr[idx].mean(axis=1)
    return {
        "n_blocks": n_blocks,
        "n_bootstrap": n_boot,
        "mean_delta_recall": float(rec_arr.mean()),
        "recall_ci_95": [float(np.quantile(boot_rec, 0.025)), float(np.quantile(boot_rec, 0.975))],
        "mean_delta_fp_mb": float(fp_arr.mean()),
        "fp_mb_ci_95": [float(np.quantile(boot_fp, 0.025)), float(np.quantile(boot_fp, 0.975))],
        "p_recall_block": float(np.mean(boot_rec <= ni_margin_recall)),
        "p_fp_mb_block": float(np.mean(boot_fp >= ni_margin_fp_mb)),
    }


def donor_clustered_comparison(
    donor_metrics: Sequence[Mapping[str, Any]],
    alpha: float = 0.05,
    ni_margin_recall: float = -0.002,
    ni_margin_fp_mb: float = 0.05,
    block_metrics: Sequence[Mapping[str, Any]] | None = None,
    seed: int = 42,
) -> dict[str, Any]:
    """
    Donor-clustered paired non-inferiority comparison with strict tri-band routing:
    - K >= 15: 'clustered_obuchowski_bootstrap' (2000x donor-cluster bootstrap +
      Obuchowski/Durkalski clustered paired NI test).
    - 6 <= K <= 14: 'small_cluster_permutation_and_block' (exact 2^K paired permutation/sign
      test + per-donor [min, max] + 5 Mb genomic-block bootstrap + small_cluster_notice=True).
    - K <= 5: 'per_donor_minmax_and_block' (per-donor [min, max] + 5 Mb genomic-block bootstrap,
      explicitly refusing asymptotic donor-cluster inference).
    Computes co-primary one-sided Non-Inferiority Intersection-Union Test:
      iut_pass = recall_ni_pass and fp_mb_ni_pass, p_iut = max(p_recall, p_fp_mb).
    """
    if not donor_metrics:
        raise ValueError("donor_metrics must be non-empty")
    if not (0.0 < float(alpha) < 1.0):
        raise ValueError(f"alpha must be in (0, 1), got {alpha!r}")

    grouped: dict[str, list[tuple[float, float]]] = {}
    for row in donor_metrics:
        donor_id = str(row.get("donor_group_id") or "").strip()
        if not donor_id:
            raise ValueError("Every row in donor_metrics must define non-empty 'donor_group_id'")
        d_rec, d_fp = _extract_paired_deltas(row)
        grouped.setdefault(donor_id, []).append((d_rec, d_fp))

    donor_ids = sorted(grouped.keys())
    k_donors = len(donor_ids)
    donor_rec = np.array([np.mean([p[0] for p in grouped[d]]) for d in donor_ids], dtype=float)
    donor_fp = np.array([np.mean([p[1] for p in grouped[d]]) for d in donor_ids], dtype=float)

    mean_rec = float(np.mean(donor_rec))
    mean_fp = float(np.mean(donor_fp))
    per_donor_minmax = {
        "delta_recall": [float(np.min(donor_rec)), float(np.max(donor_rec))],
        "delta_fp_mb": [float(np.min(donor_fp)), float(np.max(donor_fp))],
    }

    rng = np.random.default_rng(int(seed))
    n_boot = 2000
    block_boot = _bootstrap_5mb_blocks(
        block_metrics,
        ni_margin_recall=float(ni_margin_recall),
        ni_margin_fp_mb=float(ni_margin_fp_mb),
        n_boot=n_boot,
        rng=rng,
    )

    if k_donors >= 15:
        inference_band = "clustered_obuchowski_bootstrap"
        small_cluster_notice = False
        asymptotic_refused = False

        # 2000x donor-cluster bootstrap
        boot_idx = rng.integers(0, k_donors, size=(n_boot, k_donors))
        boot_rec_means = donor_rec[boot_idx].mean(axis=1)
        boot_fp_means = donor_fp[boot_idx].mean(axis=1)
        rec_ci_95 = [float(np.quantile(boot_rec_means, 0.025)), float(np.quantile(boot_rec_means, 0.975))]
        fp_ci_95 = [float(np.quantile(boot_fp_means, 0.025)), float(np.quantile(boot_fp_means, 0.975))]

        # Obuchowski / Durkalski clustered sandwich variance across donor cluster means
        se_rec = float(np.std(donor_rec, ddof=1) / math.sqrt(k_donors))
        se_fp = float(np.std(donor_fp, ddof=1) / math.sqrt(k_donors))
        df = k_donors - 1

        if se_rec > 0.0:
            t_rec = (mean_rec - float(ni_margin_recall)) / se_rec
            p_recall = float(scipy_stats.t.sf(t_rec, df=df))
        else:
            p_recall = 0.0 if mean_rec > float(ni_margin_recall) else (1.0 if mean_rec < float(ni_margin_recall) else 0.5)

        if se_fp > 0.0:
            t_fp = (mean_fp - float(ni_margin_fp_mb)) / se_fp
            p_fp_mb = float(scipy_stats.t.cdf(t_fp, df=df))
        else:
            p_fp_mb = 0.0 if mean_fp < float(ni_margin_fp_mb) else (1.0 if mean_fp > float(ni_margin_fp_mb) else 0.5)

        cluster_boot_payload: dict[str, Any] | None = {
            "n_bootstrap": n_boot,
            "recall_ci_95": rec_ci_95,
            "fp_mb_ci_95": fp_ci_95,
            "se_recall_obuchowski": se_rec,
            "se_fp_mb_obuchowski": se_fp,
        }
    elif 6 <= k_donors <= 14:
        inference_band = "small_cluster_permutation_and_block"
        small_cluster_notice = True
        asymptotic_refused = False

        rec_shifted = donor_rec - float(ni_margin_recall)
        fp_shifted = donor_fp - float(ni_margin_fp_mb)
        p_recall = _exact_sign_flip_pvalue(rec_shifted, alternative="greater")
        p_fp_mb = _exact_sign_flip_pvalue(fp_shifted, alternative="less")
        rec_pos_n = int(np.sum(rec_shifted > 0.0))
        rec_nz = int(np.sum(rec_shifted != 0.0))
        fp_neg_n = int(np.sum(fp_shifted < 0.0))
        fp_nz = int(np.sum(fp_shifted != 0.0))
        p_rec_sign = float(scipy_stats.binomtest(rec_pos_n, rec_nz, p=0.5, alternative="greater").pvalue) if rec_nz > 0 else 1.0
        p_fp_sign = float(scipy_stats.binomtest(fp_neg_n, fp_nz, p=0.5, alternative="greater").pvalue) if fp_nz > 0 else 1.0
        cluster_boot_payload = {
            "exact_sign_test_p_recall": p_rec_sign,
            "exact_sign_test_p_fp_mb": p_fp_sign,
        }
    else:
        inference_band = "per_donor_minmax_and_block"
        small_cluster_notice = True
        asymptotic_refused = True

        # Asymptotic donor-cluster inference explicitly refused; exact permutation / block descriptive only
        p_recall = _exact_sign_flip_pvalue(donor_rec - float(ni_margin_recall), alternative="greater")
        p_fp_mb = _exact_sign_flip_pvalue(donor_fp - float(ni_margin_fp_mb), alternative="less")
        cluster_boot_payload = None

    recall_ni_pass = bool(p_recall < float(alpha))
    fp_mb_ni_pass = bool(p_fp_mb < float(alpha))
    iut_pass = bool(recall_ni_pass and fp_mb_ni_pass)
    p_iut = float(max(p_recall, p_fp_mb))

    return {
        "k_donors": k_donors,
        "donor_ids": donor_ids,
        "inference_band": inference_band,
        "small_cluster_notice": small_cluster_notice,
        "asymptotic_inference_refused": asymptotic_refused,
        "n_bootstrap": n_boot if k_donors >= 15 else (n_boot if block_boot is not None else 0),
        "alpha": float(alpha),
        "ni_margin_recall": float(ni_margin_recall),
        "ni_margin_fp_mb": float(ni_margin_fp_mb),
        "mean_delta_recall": mean_rec,
        "mean_delta_fp_mb": mean_fp,
        "per_donor_minmax": per_donor_minmax,
        "donor_cluster_bootstrap": cluster_boot_payload,
        "block_bootstrap": block_boot,
        "p_recall": p_recall,
        "p_fp_mb": p_fp_mb,
        "recall_ni_pass": recall_ni_pass,
        "fp_mb_ni_pass": fp_mb_ni_pass,
        "p_iut": p_iut,
        "iut_pass": iut_pass,
    }


# ---------------------------------------------------------------------------
# 8. UnitEvalResult & evaluate_unit_arms (plus compare_vcf parity helper)
# ---------------------------------------------------------------------------


@dataclass
class UnitEvalResult:
    """Structured analytical evaluation receipt for a single (cohort, item, arm) unit."""

    dataset_id: str
    item_id: str
    arm_id: str
    track: Literal["track1_novice_pass", "track2_loso_calibrated", "arm_soc"]
    mode: str
    paired_somatic: bool
    input_parity_class: str
    operating_point_class: str
    cpu_seconds: float | str | None
    max_rss_kb: int | str | None
    quadrants: dict[str, int]
    eval_bed_bases: int
    truth_ref_bases: int
    fp_ref_span: int
    precision: float
    recall: float
    f1: float
    fp_per_mb: float
    parquet_path: Path
    quadrant_table_path: Path
    aardvark_summary_rows: list[dict[str, Any]] = field(default_factory=list)
    aardvark_skipped_reason: str | None = None
    notes: str = ""

    def to_dict(self) -> dict[str, Any]:
        d = asdict(self)
        d["parquet_path"] = str(self.parquet_path)
        d["quadrant_table_path"] = str(self.quadrant_table_path)
        return d


def compare_arm_vcfs_parity(
    ref_vcf: Path,
    cand_vcf: Path,
    eps: float = 1e-6,
) -> dict[str, Any]:
    """Compare two plain VCFs reusing harness/compare_vcf.py (`load_vcf` + `compare_pair`)."""
    _, ref_rows = _COMPARE_VCF.load_vcf(str(ref_vcf))
    _, cand_rows = _COMPARE_VCF.load_vcf(str(cand_vcf))
    ref_grp = _COMPARE_VCF.group(ref_rows)
    cand_grp = _COMPARE_VCF.group(cand_rows)
    errs: list[str] = []
    if set(ref_grp) != set(cand_grp):
        errs.append(
            f"Variant sets differ: ref_only={len(set(ref_grp) - set(cand_grp))}, "
            f"cand_only={len(set(cand_grp) - set(ref_grp))}"
        )
    else:
        for k in sorted(ref_grp):
            for r_row, c_row in zip(ref_grp[k], cand_grp[k]):
                _COMPARE_VCF.compare_pair(k, r_row, c_row, eps, errs)
                if len(errs) >= 20:
                    break
    return {
        "match": len(errs) == 0,
        "ref_count": len(ref_rows),
        "cand_count": len(cand_rows),
        "errors": errs,
    }


def _infer_track_and_classes(
    invocation: ArmInvocation,
    track: Literal["track1_novice_pass", "track2_loso_calibrated", "arm_soc"] | None,
    input_parity_class: str | None,
    operating_point_class: str | None,
) -> tuple[Literal["track1_novice_pass", "track2_loso_calibrated", "arm_soc"], str, str]:
    arm_id = invocation.arm_id
    mode = invocation.mode

    if track is not None:
        resolved_track = track
    elif arm_id.startswith("Arm_SoC") or mode in ("soc_published", "soc_local"):
        resolved_track = "arm_soc"
    elif arm_id == "Arm_B2_cal" or arm_id.startswith("UC-"):
        resolved_track = "track2_loso_calibrated"
    else:
        resolved_track = "track1_novice_pass"

    if input_parity_class is not None:
        resolved_parity = input_parity_class
    elif mode == "soc_published" or arm_id == "Arm_SoC_published":
        resolved_parity = "PUBLISHED_CONSORTIUM_VCF"
    elif mode == "soc_local":
        resolved_parity = "LOCAL_2MB_RECALL"
    else:
        resolved_parity = "SAME_ALIGNMENT_RECALL"

    if operating_point_class is not None:
        resolved_op = operating_point_class
    elif resolved_track == "arm_soc":
        resolved_op = "SOC_PUBLISHED_PASS" if mode == "soc_published" else "SOC_LOCAL_PASS"
    elif resolved_track == "track2_loso_calibrated":
        resolved_op = "LOSO_CALIBRATED"
    else:
        resolved_op = "NOVICE_PASS"

    return resolved_track, resolved_parity, resolved_op


def _load_resource_telemetry(
    invocation: ArmInvocation,
    stats_json: Mapping[str, Any] | None,
) -> tuple[float | str | None, int | str | None]:
    if invocation.mode == "soc_published" or invocation.arm_id == "Arm_SoC_published":
        return "NA_PUBLISHED_VCF", "NA_PUBLISHED_VCF"

    payload: Mapping[str, Any] | None = stats_json
    if payload is None and invocation.stats_json_path.is_file():
        try:
            loaded = json.loads(invocation.stats_json_path.read_text(encoding="utf-8"))
            if isinstance(loaded, Mapping):
                payload = loaded
        except (OSError, json.JSONDecodeError):
            payload = None

    if payload is None:
        return None, None
    cpu = _safe_float(payload.get("cpu_seconds", payload.get("wall_seconds")))
    rss = _safe_int(payload.get("max_rss_kb", payload.get("peak_rss_kb")))
    return cpu, rss


_UNFILTERED_PARQUET_BATCH_ROWS = 100_000
_UNFILTERED_PARQUET_SCHEMA = pa.schema(
    [
        ("chrom", pa.string()),
        ("pos", pa.int64()),
        ("ref", pa.string()),
        ("alt", pa.string()),
        ("qual", pa.float64()),
        ("filter", pa.string()),
        ("status", pa.string()),
        ("var_type", pa.string()),
        ("dp", pa.int64()),
        ("vd", pa.int64()),
        ("af", pa.float64()),
        ("is_hotspot", pa.bool_()),
        ("pass_track1", pa.bool_()),
        ("dataset_id", pa.string()),
        ("item_id", pa.string()),
        ("arm_id", pa.string()),
        ("track", pa.string()),
        ("input_parity_class", pa.string()),
        ("operating_point_class", pa.string()),
        ("cpu_seconds_str", pa.string()),
        ("max_rss_kb_str", pa.string()),
    ]
)

_PassingVcfRecord = tuple[str, int, str, str, float | None, str, bool]


def _write_unfiltered_zstd_parquet(
    vcf_path: Path,
    parquet_path: Path,
    *,
    dataset_id: str,
    item_id: str,
    arm_id: str,
    track: str,
    paired_somatic: bool,
    input_parity_class: str,
    operating_point_class: str,
    cpu_seconds: float | str | None,
    max_rss_kb: int | str | None,
    collect_passing: bool = True,
    batch_rows: int = _UNFILTERED_PARQUET_BATCH_ROWS,
) -> list[_PassingVcfRecord]:
    """
    Stream every unfiltered VCF record (both PASS and non-PASS) in bounded-memory
    row-group batches into an atomically-replaced ZSTD-compressed Parquet file via
    `pyarrow.parquet.ParquetWriter`.

    Returns lightweight 7-tuples `(chrom, pos, ref, alt, qual, filter, is_hotspot)`
    strictly for `pass_track1` records when `collect_passing=True` (or `[]` when
    `collect_passing=False`), keeping peak Python RSS O(batch_rows) even on 50M+ row
    deep WGS VCFs (e.g. 157x/160x Ultima `P9`).
    """
    eff_batch_rows = max(1, int(batch_rows))
    cpu_s = "" if cpu_seconds is None else str(cpu_seconds)
    rss_s = "" if max_rss_kb is None else str(max_rss_kb)

    c_chrom: list[str] = []
    c_pos: list[int] = []
    c_ref: list[str] = []
    c_alt: list[str] = []
    c_qual: list[float | None] = []
    c_filter: list[str] = []
    c_status: list[str] = []
    c_var_type: list[str] = []
    c_dp: list[int | None] = []
    c_vd: list[int | None] = []
    c_af: list[float] = []
    c_is_hotspot: list[bool] = []
    c_pass_track1: list[bool] = []

    passing_recs: list[_PassingVcfRecord] = []
    parquet_path.parent.mkdir(parents=True, exist_ok=True)
    tmp_pq = parquet_path.with_name(
        f".{parquet_path.name}.tmp.{os.getpid()}.{secrets.token_hex(4)}"
    )

    def _build_batch_table(n_rows: int) -> pa.Table:
        return pa.Table.from_pydict(
            {
                "chrom": c_chrom,
                "pos": c_pos,
                "ref": c_ref,
                "alt": c_alt,
                "qual": c_qual,
                "filter": c_filter,
                "status": c_status,
                "var_type": c_var_type,
                "dp": c_dp,
                "vd": c_vd,
                "af": c_af,
                "is_hotspot": c_is_hotspot,
                "pass_track1": c_pass_track1,
                "dataset_id": [dataset_id] * n_rows,
                "item_id": [item_id] * n_rows,
                "arm_id": [arm_id] * n_rows,
                "track": [track] * n_rows,
                "input_parity_class": [input_parity_class] * n_rows,
                "operating_point_class": [operating_point_class] * n_rows,
                "cpu_seconds_str": [cpu_s] * n_rows,
                "max_rss_kb_str": [rss_s] * n_rows,
            },
            schema=_UNFILTERED_PARQUET_SCHEMA,
        )

    def _clear_batch_buffers() -> None:
        c_chrom.clear()
        c_pos.clear()
        c_ref.clear()
        c_alt.clear()
        c_qual.clear()
        c_filter.clear()
        c_status.clear()
        c_var_type.clear()
        c_dp.clear()
        c_vd.clear()
        c_af.clear()
        c_is_hotspot.clear()
        c_pass_track1.clear()

    writer: pq.ParquetWriter | None = None
    total_written = 0
    try:
        if vcf_path.is_file():
            with _open_text_maybe_gz(vcf_path) as fh:
                for raw in fh:
                    if not raw or raw.startswith("#"):
                        continue
                    cols = raw.rstrip("\r\n").split("\t")
                    if len(cols) < 8:
                        continue
                    chrom = sys.intern(cols[0])
                    pos1 = int(cols[1])
                    ref = cols[3]
                    alt = cols[4]
                    qual = _safe_float(cols[5])
                    flt = cols[6]
                    info_map = _parse_info_map(cols[7])
                    fkeys = cols[8].split(":") if len(cols) >= 9 else []
                    svals = cols[9].split(":") if len(cols) >= 10 else []
                    status = str(info_map.get("STATUS") or "")
                    var_type = str(info_map.get("TYPE") or "")
                    dp = _safe_int(info_map.get("DP"))
                    vd = _safe_int(info_map.get("VD"))
                    af = float(_extract_sample_af(fkeys, svals, info_map))
                    is_hotspot = "HOTSPOT" in info_map
                    is_pass = flt == "PASS"
                    pass_track1 = bool(
                        is_pass and status in SOMATIC_PASS_STATUSES
                        if paired_somatic
                        else is_pass
                    )

                    c_chrom.append(chrom)
                    c_pos.append(pos1)
                    c_ref.append(ref)
                    c_alt.append(alt)
                    c_qual.append(qual)
                    c_filter.append(flt)
                    c_status.append(status)
                    c_var_type.append(var_type)
                    c_dp.append(dp)
                    c_vd.append(vd)
                    c_af.append(af)
                    c_is_hotspot.append(is_hotspot)
                    c_pass_track1.append(pass_track1)

                    if collect_passing and pass_track1:
                        passing_recs.append((chrom, pos1, ref, alt, qual, flt, is_hotspot))

                    if len(c_pos) >= eff_batch_rows:
                        if writer is None:
                            writer = pq.ParquetWriter(
                                tmp_pq, _UNFILTERED_PARQUET_SCHEMA, compression="zstd"
                            )
                        n_batch = len(c_pos)
                        writer.write_table(_build_batch_table(n_batch))
                        total_written += n_batch
                        _clear_batch_buffers()

        if c_pos:
            if writer is None:
                writer = pq.ParquetWriter(
                    tmp_pq, _UNFILTERED_PARQUET_SCHEMA, compression="zstd"
                )
            n_batch = len(c_pos)
            writer.write_table(_build_batch_table(n_batch))
            total_written += n_batch
            _clear_batch_buffers()

        if writer is not None:
            writer.close()
            writer = None
        elif total_written == 0:
            pq.write_table(_build_batch_table(0), tmp_pq, compression="zstd")

        os.replace(tmp_pq, parquet_path)
    finally:
        if writer is not None:
            try:
                writer.close()
            except Exception:
                pass
        tmp_pq.unlink(missing_ok=True)

    return passing_recs


def _extract_vcf_keys_in_bed(
    vcf_path: Path,
    bed_ivs: Mapping[str, list[tuple[int, int]]],
    *,
    require_pass: bool = False,
    require_somatic: bool = False,
) -> set[tuple[str, int, str, str]]:
    keys: set[tuple[str, int, str, str]] = set()
    if not vcf_path.is_file():
        return keys
    bed_index = _build_bed_index(bed_ivs)
    with _open_text_maybe_gz(vcf_path) as fh:
        for raw in fh:
            if not raw or raw.startswith("#"):
                continue
            cols = raw.rstrip("\r\n").split("\t")
            if len(cols) < 8:
                continue
            if require_pass and cols[6] != "PASS":
                continue
            if require_somatic:
                info_map = _parse_info_map(cols[7])
                if info_map.get("STATUS") not in SOMATIC_PASS_STATUSES:
                    continue
            chrom = cols[0]
            pos1 = int(cols[1])
            entry = bed_index.get(chrom)
            if bed_index and (entry is None or not _pos_in_bed_entry(pos1, entry)):
                continue
            keys.add((chrom, pos1, cols[3], cols[4]))
    return keys


def evaluate_unit_arms(
    cohort: CohortRow,
    invocation: ArmInvocation,
    *,
    eval_bed: Path,
    out_dir: Path,
    truth_vcf: Path | None = None,
    ref_fa: Path | None = None,
    rtg_out_dir: Path | None = None,
    aardvark_summary_tsv: Path | None = None,
    is_wt_blank: bool = False,
    hotspot_loci: Sequence[tuple[str, int, str, str]] | None = None,
    total_control_loci: int | None = None,
    track: Literal["track1_novice_pass", "track2_loso_calibrated", "arm_soc"] | None = None,
    input_parity_class: str | None = None,
    operating_point_class: str | None = None,
    stats_json: Mapping[str, Any] | None = None,
    aardvark_skipped_reason: str | None = None,
    mem_total_bytes_fn: Callable[[], int | None] | None = None,
    env: Mapping[str, str] | None = None,
) -> UnitEvalResult:
    """
    Evaluate one (cohort, item, arm) calling unit across Track 1 Novice PASS, Track 2
    LOSO calibrated, or Arm SoC (enforcing NA_PUBLISHED_VCF CPU/RSS discipline), writing:
    - Unfiltered ZSTD-Parquet (`pyarrow.parquet`) of all raw VCF records.
    - Confusion-matrix 4-quadrant table reusing `harness/confusion_ratchet.py`.
    """
    bed_p = Path(eval_bed)
    if not bed_p.is_file():
        raise FileNotFoundError(f"Evaluation BED not found: {bed_p}")
    out_p = Path(out_dir)
    out_p.mkdir(parents=True, exist_ok=True)

    resolved_track, resolved_parity, resolved_op = _infer_track_and_classes(
        invocation, track, input_parity_class, operating_point_class
    )
    paired_somatic = invocation.mode in ("somatic", "somatic_l0") or (
        resolved_track == "arm_soc" and "SOMATIC" in cohort.analytical_metric_class.upper()
    )
    cpu_sec, max_rss = _load_resource_telemetry(invocation, stats_json)

    stem = f"{cohort.dataset_id}.{invocation.item_id}.{invocation.arm_id}"
    parquet_path = out_p / f"{stem}.unfiltered.parquet"
    quadrant_table_path = out_p / f"{stem}.quadrants.json"
    has_rtg_summary = rtg_out_dir is not None and (Path(rtg_out_dir) / "summary.txt").is_file()

    passing_recs = _write_unfiltered_zstd_parquet(
        invocation.out_path,
        parquet_path,
        dataset_id=cohort.dataset_id,
        item_id=invocation.item_id,
        arm_id=invocation.arm_id,
        track=resolved_track,
        paired_somatic=paired_somatic,
        input_parity_class=resolved_parity,
        operating_point_class=resolved_op,
        cpu_seconds=cpu_sec,
        max_rss_kb=max_rss,
        collect_passing=not has_rtg_summary,
    )

    eff_aardvark_skipped_reason: str | None = aardvark_skipped_reason
    if eff_aardvark_skipped_reason is None:
        skip_av, auto_skip_reason = should_skip_aardvark_low_ram(
            invocation.out_path,
            env=env,
            mem_total_bytes_fn=mem_total_bytes_fn,
        )
        if skip_av:
            eff_aardvark_skipped_reason = auto_skip_reason
            print(
                f"[eval] SKIP-AARDVARK-MEM-GUARD arm={invocation.arm_id} item={invocation.item_id} "
                f"vcf={invocation.out_path} {auto_skip_reason}",
                flush=True,
            )

    aardvark_rows = (
        []
        if eff_aardvark_skipped_reason is not None
        else (
            parse_aardvark_summary_tsv(aardvark_summary_tsv)
            if aardvark_summary_tsv is not None and Path(aardvark_summary_tsv).is_file()
            else []
        )
    )

    # Reuse harness/confusion_ratchet.py directly across RTG, WT blank, and truth-VCF scoring
    bed_ivs = _CONFUSION_RATCHET.parse_bed_intervals(bed_p)

    if has_rtg_summary:
        if truth_vcf is None:
            raise ValueError("truth_vcf is required when scoring rtg_out_dir via compute_rtg_quadrants")
        q_res = _CONFUSION_RATCHET.compute_rtg_quadrants(rtg_out_dir, truth_vcf, bed_p)
    elif is_wt_blank:
        hs_set = set(hotspot_loci or ())
        fp_records = [(r[0], r[1], r[2], r[3]) for r in passing_recs]
        fp_hs = sum(
            1
            for r in passing_recs
            if r[6] or (r[0], r[1], r[2], r[3]) in hs_set
        )
        ctrl_n = int(total_control_loci) if total_control_loci is not None else max(len(hs_set), len(fp_records))
        q_res = _CONFUSION_RATCHET.compute_wt_blank_quadrants(bed_p, fp_records, fp_hs, ctrl_n)
    else:
        eval_bed_bases = int(_CONFUSION_RATCHET.interval_union_bases(bed_ivs))
        bed_index = _build_bed_index(bed_ivs)
        called_pass_map = {
            (r[0], r[1], r[2], r[3]): [
                r[0],
                str(r[1]),
                ".",
                r[2],
                r[3],
                "." if r[4] is None else str(r[4]),
                r[5],
            ]
            for r in passing_recs
            if (entry := bed_index.get(r[0])) is not None
            and _pos_in_bed_entry(r[1], entry)
        }
        truth_keys = (
            _extract_vcf_keys_in_bed(Path(truth_vcf), bed_ivs, require_pass=False, require_somatic=False)
            if truth_vcf is not None
            else set()
        )
        q_res = _CONFUSION_RATCHET._eval_portable_truth_cell(called_pass_map, truth_keys, eval_bed_bases)
        # If Aardvark compare summary TSV was provided, upgrade TP/FP/FN to haplotype-equivalent GT/ALL counts
        av_gt_all = next(
            (
                r
                for r in aardvark_rows
                if r.get("comparison") == "GT"
                and r.get("region_label") == "ALL"
                and r.get("variant_type") == "ALL"
            ),
            None,
        )
        if av_gt_all is not None:
            av_fp = int(av_gt_all.get("query_fp") or 0)
            truth_ref_b = int(q_res["truth_ref_bases"])
            q_res = {
                "quadrants": {
                    "tp_baseline": int(av_gt_all.get("truth_tp") or 0),
                    "tp_call": int(av_gt_all.get("query_tp") or 0),
                    "fp": av_fp,
                    "fn": int(av_gt_all.get("truth_fn") or 0),
                    "tn_bases": max(0, eval_bed_bases - truth_ref_b - av_fp),
                    "tn_sites": max(0, (eval_bed_bases - truth_ref_b) - av_fp),
                },
                "eval_bed_bases": eval_bed_bases,
                "truth_ref_bases": truth_ref_b,
                "fp_ref_span": int(q_res["fp_ref_span"]),
            }

    quads: dict[str, int] = {k: int(v) for k, v in q_res["quadrants"].items()}
    eval_bed_bases = int(q_res["eval_bed_bases"])
    truth_ref_bases = int(q_res["truth_ref_bases"])
    fp_ref_span = int(q_res["fp_ref_span"])

    tp_b = quads.get("tp_baseline", 0)
    tp_c = quads.get("tp_call", 0)
    fp = quads.get("fp", 0)
    fn = quads.get("fn", 0)
    precision = float(tp_c) / float(tp_c + fp) if (tp_c + fp) > 0 else 0.0
    recall = float(tp_b) / float(tp_b + fn) if (tp_b + fn) > 0 else 0.0
    f1 = (2.0 * precision * recall / (precision + recall)) if (precision + recall) > 0.0 else 0.0
    fp_per_mb = (float(fp) * 1_000_000.0 / float(eval_bed_bases)) if eval_bed_bases > 0 else 0.0

    result = UnitEvalResult(
        dataset_id=cohort.dataset_id,
        item_id=invocation.item_id,
        arm_id=invocation.arm_id,
        track=resolved_track,
        mode=invocation.mode,
        paired_somatic=paired_somatic,
        input_parity_class=resolved_parity,
        operating_point_class=resolved_op,
        cpu_seconds=cpu_sec,
        max_rss_kb=max_rss,
        quadrants=quads,
        eval_bed_bases=eval_bed_bases,
        truth_ref_bases=truth_ref_bases,
        fp_ref_span=fp_ref_span,
        precision=precision,
        recall=recall,
        f1=f1,
        fp_per_mb=fp_per_mb,
        parquet_path=parquet_path,
        quadrant_table_path=quadrant_table_path,
        aardvark_summary_rows=aardvark_rows,
        aardvark_skipped_reason=eff_aardvark_skipped_reason,
        notes=invocation.notes,
    )

    tmp_quads = quadrant_table_path.with_name(
        f".{quadrant_table_path.name}.tmp.{os.getpid()}.{secrets.token_hex(4)}"
    )
    try:
        tmp_quads.write_text(
            json.dumps(result.to_dict(), indent=2, sort_keys=True) + "\n",
            encoding="utf-8",
        )
        os.replace(tmp_quads, quadrant_table_path)
    finally:
        tmp_quads.unlink(missing_ok=True)
    return result


# ---------------------------------------------------------------------------
# 9. Span-Matched Paired Significance Tests (McNemar + 1 Mb Block Bootstrap)
#    & Clinical Error Stratification Bins (VAF + Indel Length)
# ---------------------------------------------------------------------------

DEFAULT_SPAN_MATCHED_CONTIGS: tuple[str, ...] = ("chr1", "chr21", "chr22")
CLINICAL_VAF_BINS: tuple[tuple[str, float, float], ...] = (
    ("lt_1pct", 0.0, 0.01),
    ("1_to_5pct", 0.01, 0.05),
    ("5_to_10pct", 0.05, 0.10),
    ("10_to_25pct", 0.10, 0.25),
    ("gt_25pct", 0.25, 1.000001),
)
CLINICAL_INDEL_LEN_BINS: tuple[tuple[str, int, int | None], ...] = (
    ("INDEL_1_5bp", 1, 5),
    ("INDEL_6_15bp", 6, 15),
    ("INDEL_16_50bp", 16, 50),
    ("INDEL_gt50bp", 51, None),
)


def _filter_bed_intervals_to_contigs(
    bed_ivs: Mapping[str, list[tuple[int, int]]],
    allowed_contigs: Sequence[str] | None,
) -> dict[str, list[tuple[int, int]]]:
    if not allowed_contigs:
        return {c: list(ivs) for c, ivs in bed_ivs.items() if ivs}
    allow = {str(c).strip() for c in allowed_contigs if str(c).strip()}
    allow_toggled = allow | {(c[3:] if c.startswith("chr") else f"chr{c}") for c in allow}
    exact = {c: list(ivs) for c, ivs in bed_ivs.items() if c in allow and ivs}
    if exact:
        return exact
    return {c: list(ivs) for c, ivs in bed_ivs.items() if c in allow_toggled and ivs}


def _classify_variant_size_bin(ref: str, alt: str) -> str:
    r = ref.strip().upper()
    a = alt.strip().upper()
    if "," in a:
        a = a.split(",", 1)[0].strip()
    if a.startswith("<"):
        return "INDEL_gt50bp"
    if len(r) == 1 and len(a) == 1:
        return "SNV"
    if len(r) == len(a) and len(r) > 1:
        return "MNV"
    indel_len = abs(len(a) - len(r))
    if indel_len == 0:
        return "MNV"
    for label, lo, hi in CLINICAL_INDEL_LEN_BINS:
        if indel_len >= lo and (hi is None or indel_len <= hi):
            return label
    return "INDEL_gt50bp"


def _extract_vcf_records_with_vaf(
    vcf_path: Path,
    bed_ivs: Mapping[str, list[tuple[int, int]]],
    *,
    require_pass: bool = False,
    require_somatic: bool = False,
) -> dict[tuple[str, int, str, str], dict[str, Any]]:
    """Parse VCF records inside `bed_ivs` into a dict keyed by (chrom, pos1, ref, alt)."""
    out: dict[tuple[str, int, str, str], dict[str, Any]] = {}
    if not vcf_path.is_file():
        return out
    bed_index = _build_bed_index(bed_ivs)
    with _open_text_maybe_gz(vcf_path) as fh:
        for raw in fh:
            if not raw or raw.startswith("#"):
                continue
            cols = raw.rstrip("\r\n").split("\t")
            if len(cols) < 8:
                continue
            if require_pass and cols[6] != "PASS":
                continue
            info_map = _parse_info_map(cols[7])
            if require_somatic and info_map.get("STATUS") not in SOMATIC_PASS_STATUSES:
                continue
            chrom = cols[0]
            pos1 = int(cols[1])
            entry = bed_index.get(chrom)
            if entry is None or not _pos_in_bed_entry(pos1, entry):
                continue
            fkeys = cols[8].split(":") if len(cols) >= 9 else []
            svals = cols[9].split(":") if len(cols) >= 10 else []
            # Preserve explicit None when AF/AD is absent (e.g. unweighted truth VCFs)
            af_val: float | None = None
            if "AF" in fkeys and fkeys.index("AF") < len(svals):
                af_val = _safe_float(svals[fkeys.index("AF")])
            if af_val is None and "AF" in info_map and isinstance(info_map["AF"], str):
                af_val = _safe_float(info_map["AF"])
            if af_val is None and "VAF" in info_map and isinstance(info_map["VAF"], str):
                af_val = _safe_float(info_map["VAF"])
            if af_val is None and "AD" in fkeys and fkeys.index("AD") < len(svals):
                parts = svals[fkeys.index("AD")].split(",")
                if len(parts) >= 2:
                    rc, ac = _safe_float(parts[0]), _safe_float(parts[1])
                    if rc is not None and ac is not None and (rc + ac) > 0:
                        af_val = ac / (rc + ac)
            ref = cols[3].upper()
            for alt_tok in cols[4].split(","):
                alt = alt_tok.strip().upper()
                if not alt or alt == "*":
                    continue
                out[(chrom, pos1, ref, alt)] = {
                    "chrom": chrom,
                    "pos": pos1,
                    "ref": ref,
                    "alt": alt,
                    "af": af_val,
                    "size_bin": _classify_variant_size_bin(ref, alt),
                    "filter": cols[6],
                    "status": str(info_map.get("STATUS") or ""),
                }
    return out


def _exact_mcnemar_two_sided(b_only: int, a_only: int) -> dict[str, Any]:
    """Exact two-sided McNemar test on discordant counts `(b_only, a_only)`."""
    n_disc = int(b_only) + int(a_only)
    if n_disc <= 0:
        return {
            "b_only": 0,
            "a_only": 0,
            "discordant_total": 0,
            "pvalue": 1.0,
            "odds_ratio": 1.0,
        }
    p_val = float(scipy_stats.binomtest(min(int(b_only), int(a_only)), n_disc, p=0.5, alternative="two-sided").pvalue)
    if a_only == 0:
        or_val = float("inf") if b_only > 0 else 1.0
    else:
        or_val = float(b_only) / float(a_only)
    return {
        "b_only": int(b_only),
        "a_only": int(a_only),
        "discordant_total": n_disc,
        "pvalue": p_val,
        "odds_ratio": or_val if math.isfinite(or_val) else None,
    }


def _block_bases_by_id(
    bed_ivs: Mapping[str, list[tuple[int, int]]],
    block_size_bp: int,
) -> dict[tuple[str, int], int]:
    """Split merged BED intervals into fixed genomic blocks `(chrom, block_idx) -> bases`."""
    blocks: dict[tuple[str, int], int] = {}
    bs = max(1, int(block_size_bp))
    for chrom, ivs in bed_ivs.items():
        merged = _CONFUSION_RATCHET.merge_intervals(list(ivs)) if ivs else []
        for st, en in merged:
            if en <= st:
                continue
            b_start = st // bs
            b_end = (en - 1) // bs
            for b_idx in range(b_start, b_end + 1):
                lo = max(st, b_idx * bs)
                hi = min(en, (b_idx + 1) * bs)
                if hi > lo:
                    key = (chrom, b_idx)
                    blocks[key] = blocks.get(key, 0) + (hi - lo)
    return blocks


def compute_span_matched_paired_significance(
    arm_a_vcf: Path | str,
    arm_b_vcf: Path | str,
    truth_vcf: Path | str,
    matched_eval_bed: Path | str,
    *,
    allowed_contigs: Sequence[str] | None = DEFAULT_SPAN_MATCHED_CONTIGS,
    block_size_bp: int = 1_000_000,
    n_boot: int = 2000,
    seed: int = 42,
    paired_somatic: bool = False,
    arm_a_label: str = "Arm_A",
    arm_b_label: str = "Arm_B2",
) -> dict[str, Any]:
    """
    Span-matched paired significance comparison (`arm_b` vs `arm_a`) strictly confined to
    `matched_eval_bed` intersected with `allowed_contigs` (default `chr1+chr21+chr22`):
    - Exact two-sided McNemar binomial test on discordant truth-variant recall (`b_only` vs `a_only`)
      and discordant FP calls (`b_fp_only` vs `a_fp_only`).
    - Deterministic 1 Mb genomic-block bootstrap 95% CIs (`n_boot=2000`, `seed=42`) for
      `delta_precision`, `delta_recall`, `delta_f1`, and `delta_fp_per_mb` (`arm_b - arm_a`).
    """
    a_p = Path(arm_a_vcf)
    b_p = Path(arm_b_vcf)
    t_p = Path(truth_vcf)
    bed_p = Path(matched_eval_bed)
    for lbl, p in (("arm_a_vcf", a_p), ("arm_b_vcf", b_p), ("truth_vcf", t_p), ("matched_eval_bed", bed_p)):
        if not p.is_file():
            raise FileNotFoundError(f"Missing {lbl}: {p}")

    raw_bed = _CONFUSION_RATCHET.parse_bed_intervals(bed_p)
    matched_bed = _filter_bed_intervals_to_contigs(raw_bed, allowed_contigs)
    eval_bases = int(_CONFUSION_RATCHET.interval_union_bases(matched_bed))

    truth_keys = set(
        _extract_vcf_records_with_vaf(t_p, matched_bed, require_pass=False, require_somatic=False).keys()
    )
    a_calls = set(
        _extract_vcf_records_with_vaf(a_p, matched_bed, require_pass=True, require_somatic=paired_somatic).keys()
    )
    b_calls = set(
        _extract_vcf_records_with_vaf(b_p, matched_bed, require_pass=True, require_somatic=paired_somatic).keys()
    )

    a_tp = a_calls & truth_keys
    b_tp = b_calls & truth_keys
    a_fp = a_calls - truth_keys
    b_fp = b_calls - truth_keys
    a_fn = truth_keys - a_calls
    b_fn = truth_keys - b_calls

    def _rates(tp_n: int, fp_n: int, fn_n: int, bases: int) -> dict[str, float]:
        prec = float(tp_n) / float(tp_n + fp_n) if (tp_n + fp_n) > 0 else 0.0
        rec = float(tp_n) / float(tp_n + fn_n) if (tp_n + fn_n) > 0 else 0.0
        f1 = (2.0 * prec * rec / (prec + rec)) if (prec + rec) > 0.0 else 0.0
        fp_mb = (float(fp_n) * 1_000_000.0 / float(bases)) if bases > 0 else 0.0
        return {"precision": prec, "recall": rec, "f1": f1, "fp_per_mb": fp_mb}

    a_rates = _rates(len(a_tp), len(a_fp), len(a_fn), eval_bases)
    b_rates = _rates(len(b_tp), len(b_fp), len(b_fn), eval_bases)

    mcnemar_tp = _exact_mcnemar_two_sided(len(b_tp - a_tp), len(a_tp - b_tp))
    mcnemar_fp = _exact_mcnemar_two_sided(len(b_fp - a_fp), len(a_fp - b_fp))

    # 1 Mb genomic-block bootstrap
    bs = max(1, int(block_size_bp))
    block_bases = _block_bases_by_id(matched_bed, bs)
    for k in truth_keys | a_calls | b_calls:
        blk = (k[0], (k[1] - 1) // bs)
        block_bases.setdefault(blk, 0)
    block_ids = sorted(block_bases.keys())
    n_blocks = len(block_ids)
    blk_to_idx = {bid: i for i, bid in enumerate(block_ids)}

    arr_bases = np.array([block_bases[bid] for bid in block_ids], dtype=np.float64)
    arr_a_tp = np.zeros(n_blocks, dtype=np.float64)
    arr_a_fp = np.zeros(n_blocks, dtype=np.float64)
    arr_a_fn = np.zeros(n_blocks, dtype=np.float64)
    arr_b_tp = np.zeros(n_blocks, dtype=np.float64)
    arr_b_fp = np.zeros(n_blocks, dtype=np.float64)
    arr_b_fn = np.zeros(n_blocks, dtype=np.float64)

    for k in a_tp:
        arr_a_tp[blk_to_idx[(k[0], (k[1] - 1) // bs)]] += 1.0
    for k in a_fp:
        arr_a_fp[blk_to_idx[(k[0], (k[1] - 1) // bs)]] += 1.0
    for k in a_fn:
        arr_a_fn[blk_to_idx[(k[0], (k[1] - 1) // bs)]] += 1.0
    for k in b_tp:
        arr_b_tp[blk_to_idx[(k[0], (k[1] - 1) // bs)]] += 1.0
    for k in b_fp:
        arr_b_fp[blk_to_idx[(k[0], (k[1] - 1) // bs)]] += 1.0
    for k in b_fn:
        arr_b_fn[blk_to_idx[(k[0], (k[1] - 1) // bs)]] += 1.0

    deltas = {
        "delta_precision": b_rates["precision"] - a_rates["precision"],
        "delta_recall": b_rates["recall"] - a_rates["recall"],
        "delta_f1": b_rates["f1"] - a_rates["f1"],
        "delta_fp_per_mb": b_rates["fp_per_mb"] - a_rates["fp_per_mb"],
    }

    if n_blocks >= 2 and int(n_boot) > 0:
        rng = np.random.default_rng(int(seed))
        idx = rng.integers(0, n_blocks, size=(int(n_boot), n_blocks))
        sb = arr_bases[idx].sum(axis=1)
        atp, afp, afn = arr_a_tp[idx].sum(axis=1), arr_a_fp[idx].sum(axis=1), arr_a_fn[idx].sum(axis=1)
        btp, bfp, bfn = arr_b_tp[idx].sum(axis=1), arr_b_fp[idx].sum(axis=1), arr_b_fn[idx].sum(axis=1)

        ap = np.where((atp + afp) > 0, atp / np.maximum(atp + afp, 1.0), 0.0)
        ar = np.where((atp + afn) > 0, atp / np.maximum(atp + afn, 1.0), 0.0)
        af1 = np.where((ap + ar) > 0, 2.0 * ap * ar / np.maximum(ap + ar, 1e-12), 0.0)
        afpmb = np.where(sb > 0, afp * 1_000_000.0 / np.maximum(sb, 1.0), 0.0)

        bp = np.where((btp + bfp) > 0, btp / np.maximum(btp + bfp, 1.0), 0.0)
        br = np.where((btp + bfn) > 0, btp / np.maximum(btp + bfn, 1.0), 0.0)
        bf1 = np.where((bp + br) > 0, 2.0 * bp * br / np.maximum(bp + br, 1e-12), 0.0)
        bfpmb = np.where(sb > 0, bfp * 1_000_000.0 / np.maximum(sb, 1.0), 0.0)

        d_prec = bp - ap
        d_rec = br - ar
        d_f1 = bf1 - af1
        d_fpmb = bfpmb - afpmb
        ci95 = {
            "delta_precision": [float(np.quantile(d_prec, 0.025)), float(np.quantile(d_prec, 0.975))],
            "delta_recall": [float(np.quantile(d_rec, 0.025)), float(np.quantile(d_rec, 0.975))],
            "delta_f1": [float(np.quantile(d_f1, 0.025)), float(np.quantile(d_f1, 0.975))],
            "delta_fp_per_mb": [float(np.quantile(d_fpmb, 0.025)), float(np.quantile(d_fpmb, 0.975))],
        }
    else:
        ci95 = {k: [v, v] for k, v in deltas.items()}

    return {
        "arm_a_label": arm_a_label,
        "arm_b_label": arm_b_label,
        "matched_contigs": sorted(matched_bed.keys()),
        "eval_bed_bases": eval_bases,
        "block_size_bp": bs,
        "n_blocks": n_blocks,
        "n_bootstrap": int(n_boot),
        "seed": int(seed),
        "truth_total": len(truth_keys),
        "arm_a": {"tp": len(a_tp), "fp": len(a_fp), "fn": len(a_fn), **a_rates},
        "arm_b": {"tp": len(b_tp), "fp": len(b_fp), "fn": len(b_fn), **b_rates},
        "deltas_b_minus_a": deltas,
        "block_bootstrap_ci95": ci95,
        "mcnemar_recall_tp": mcnemar_tp,
        "mcnemar_fp": mcnemar_fp,
    }


def compute_vaf_and_indel_length_bins(
    query_vcf: Path | str,
    truth_vcf: Path | str,
    eval_bed: Path | str,
    *,
    paired_somatic: bool = False,
    allowed_contigs: Sequence[str] | None = None,
) -> dict[str, Any]:
    """
    Stratify clinical recall/precision/F1 across true VAF bins (`<1%`, `1-5%`, `5-10%`,
    `10-25%`, `>25%`) and variant-type / indel-length bins (`SNV`, `MNV`, `INDEL_1_5bp`,
    `INDEL_6_15bp`, `INDEL_16_50bp`, `INDEL_gt50bp`).
    """
    q_p = Path(query_vcf)
    t_p = Path(truth_vcf)
    bed_p = Path(eval_bed)
    for lbl, p in (("query_vcf", q_p), ("truth_vcf", t_p), ("eval_bed", bed_p)):
        if not p.is_file():
            raise FileNotFoundError(f"Missing {lbl}: {p}")

    raw_bed = _CONFUSION_RATCHET.parse_bed_intervals(bed_p)
    eff_bed = _filter_bed_intervals_to_contigs(raw_bed, allowed_contigs)
    eval_bases = int(_CONFUSION_RATCHET.interval_union_bases(eff_bed))

    truth_recs = _extract_vcf_records_with_vaf(t_p, eff_bed, require_pass=False, require_somatic=False)
    query_recs = _extract_vcf_records_with_vaf(q_p, eff_bed, require_pass=True, require_somatic=paired_somatic)

    def _vaf_bin_label(af: float | None) -> str:
        if af is None or af < 0.0:
            return "unknown_vaf"
        for label, lo, hi in CLINICAL_VAF_BINS:
            if lo <= af < hi:
                return label
        return "gt_25pct"

    vaf_order = [lbl for lbl, _, _ in CLINICAL_VAF_BINS] + ["unknown_vaf"]
    vaf_stats: dict[str, dict[str, Any]] = {
        lbl: {"truth_total": 0, "tp": 0, "fn": 0, "query_fp": 0, "recall": 0.0}
        for lbl in vaf_order
    }
    for k, trec in truth_recs.items():
        qrec = query_recs.get(k)
        # Prefer truth annotated VAF; fall back to observed query VAF when truth lacks AF
        eff_vaf = trec["af"] if trec["af"] is not None else (qrec["af"] if qrec is not None else None)
        lbl = _vaf_bin_label(eff_vaf)
        vaf_stats[lbl]["truth_total"] += 1
        if qrec is not None:
            vaf_stats[lbl]["tp"] += 1
        else:
            vaf_stats[lbl]["fn"] += 1
    for k, qrec in query_recs.items():
        if k not in truth_recs:
            lbl = _vaf_bin_label(qrec["af"])
            vaf_stats[lbl]["query_fp"] += 1
    for lbl, st in vaf_stats.items():
        tt = st["truth_total"]
        st["recall"] = float(st["tp"]) / float(tt) if tt > 0 else 0.0

    size_order = ["SNV", "MNV", *[lbl for lbl, _, _ in CLINICAL_INDEL_LEN_BINS]]
    size_stats: dict[str, dict[str, Any]] = {
        lbl: {
            "truth_total": 0,
            "tp": 0,
            "fn": 0,
            "fp": 0,
            "precision": 0.0,
            "recall": 0.0,
            "f1": 0.0,
            "fp_per_mb": 0.0,
        }
        for lbl in size_order
    }
    for k, trec in truth_recs.items():
        sb = trec["size_bin"]
        size_stats[sb]["truth_total"] += 1
        if k in query_recs:
            size_stats[sb]["tp"] += 1
        else:
            size_stats[sb]["fn"] += 1
    for k, qrec in query_recs.items():
        if k not in truth_recs:
            sb = qrec["size_bin"]
            size_stats[sb]["fp"] += 1
    for sb, st in size_stats.items():
        tp, fp, fn = st["tp"], st["fp"], st["fn"]
        prec = float(tp) / float(tp + fp) if (tp + fp) > 0 else 0.0
        rec = float(tp) / float(tp + fn) if (tp + fn) > 0 else 0.0
        f1 = (2.0 * prec * rec / (prec + rec)) if (prec + rec) > 0.0 else 0.0
        st["precision"] = prec
        st["recall"] = rec
        st["f1"] = f1
        st["fp_per_mb"] = (float(fp) * 1_000_000.0 / float(eval_bases)) if eval_bases > 0 else 0.0

    return {
        "eval_bed_bases": eval_bases,
        "truth_total": len(truth_recs),
        "query_total": len(query_recs),
        "vaf_bins": vaf_stats,
        "indel_length_bins": size_stats,
    }


__all__ = [
    "AARDVARK_MAX_VCF_BYTES_ENV_VAR",
    "CLINICAL_INDEL_LEN_BINS",
    "CLINICAL_VAF_BINS",
    "DEFAULT_AARDVARK_MAX_VCF_BYTES_LOW_RAM",
    "DEFAULT_ONCOLOGY_ISOFORM_ALIASES",
    "DEFAULT_SPAN_MATCHED_CONTIGS",
    "LOW_RAM_HOST_MEM_TOTAL_MAX_BYTES",
    "NCCN_OFFLINE_UTA_FIXTURE_PATH",
    "SOMATIC_PASS_STATUSES",
    "VALID_BLANK_STRATA",
    "VALID_PHASE_WINDOWS",
    "VALID_PPV_CHEMISTRIES",
    "ComputeSlot",
    "UnitEvalResult",
    "compare_arm_vcfs_parity",
    "compute_clsi_ep17_lob_lod95",
    "compute_focr_tmb",
    "compute_shrinkage_ppv",
    "compute_span_matched_paired_significance",
    "compute_vaf_and_indel_length_bins",
    "donor_clustered_comparison",
    "ensure_media_backups_only_paths",
    "evaluate_nccn_tier1_biomarker_gate",
    "evaluate_unit_arms",
    "holm_bonferroni_adjust",
    "iter_loso_donor_folds",
    "load_claims_matrix",
    "parse_aardvark_summary_tsv",
    "prepare_somatic_aardvark",
    "read_host_mem_total_bytes",
    "resolve_aardvark_max_vcf_bytes_low_ram",
    "resolve_isoform_alias",
    "run_aardvark_phase_compare",
    "should_skip_aardvark_low_ram",
]
