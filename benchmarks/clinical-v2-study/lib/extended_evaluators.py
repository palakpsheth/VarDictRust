#!/usr/bin/env python3
"""
Extended Analytical & Modality Evaluators for VarDictRust clinical-v2-study ($0.00 OCI spend):
1. Expanded 100-locus (2.00 Mb) GRCh38 Methylation Panel (`c15_c16_methylation_extended_2mb_grch38.bed`)
   + Local Haplotagged `ont-modkit` (`whatshap haplotag` via GIAB phased VCFs) Runner & Concordance Scorer.
2. `Truvari` Structural Variant (`>=50 bp`) Evaluator for `C08-D1..D4` against staged SV truth VCFs.
3. `GA4GH v3.6` Genomic-Context Stratification (`CMRG`, Homopolymers, Tandem Repeats, Low-Mappability,
   SegDups, MHC, RefSeq CDS, AllDifficult, NotInAllDifficult, + FASTA GC Extremes `<25%` / `>65%`).
4. Specialized Modality Concordance Scorers:
   - `DMETH` vs haplotagged `ont-modkit` `|beta_H1 - beta_H2|` (`C15`/`C16`/`HPC-8`/`HPC-9`)
   - `.splice.tsv` vs STAR / Iso-Seq + MET exon 14 skipping PSI (`C10-D1..D4`)
   - CRISPR editing % & indel profile vs `CRISPResso2` (`C09-D1..D4`, `HPC-7`)
   - FLT3-ITD vs `FiLT3r` & staged `genescan_sra_corrected.csv` (`C08-D3`)
   - MSI homopolymer indel burden vs `msisensor-pro` (`HPC-5`)
5. Reference truth manifest helpers for `C06-D2` (HD829), `C07-D1` (HD780), `C05-D1` (Canary/HG001),
   and `HPC-1` (1000G non-EUR NYGC).
6. Span-matched (`chr1+chr21+chr22`) exact McNemar + 1 Mb block-bootstrap significance tests
   (re-exported from `lib/confusion_eval.py`).
7. Clinical VAF / indel-length stratification bins, TiN (`1x`/`3x`) degradation curves (`HPC-6a`/`HPC-6b`),
   and local native `VarDictJava v1.8.3` vs `Arm_A` (`--compat=vardictjava`) parity spot-check runner.
"""

from __future__ import annotations

import argparse
from bisect import bisect_left
import csv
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
import time
from typing import Any, Callable, Mapping, Sequence

import numpy as np
from scipy import stats as scipy_stats

_STUDY_DIR = Path(__file__).resolve().parent.parent
if str(_STUDY_DIR) not in sys.path:
    sys.path.insert(0, str(_STUDY_DIR))

from lib._conveyor import (  # noqa: E402
    DEFAULT_CACHE_DIR,
    REPO_ROOT,
    STUDY_DIR,
    load_harness_module,
)
from lib.confusion_eval import (  # noqa: E402
    CLINICAL_INDEL_LEN_BINS,
    CLINICAL_VAF_BINS,
    DEFAULT_SPAN_MATCHED_CONTIGS,
    SOMATIC_PASS_STATUSES,
    _build_bed_index,
    _build_tool_env,
    _extract_vcf_records_with_vaf,
    _filter_bed_intervals_to_contigs,
    _open_text_maybe_gz,
    _parse_info_map,
    _pos_in_bed_entry,
    _safe_float,
    _safe_int,
    compare_arm_vcfs_parity,
    compute_span_matched_paired_significance,
    compute_vaf_and_indel_length_bins,
)
from lib.soc_local_wrappers import run_modkit_pileup_pipeline  # noqa: E402

_CONFUSION_RATCHET = load_harness_module("confusion_ratchet")

C15_C16_METHYLATION_EXTENDED_2MB_BED: Path = (
    STUDY_DIR / "config" / "truth" / "c15_c16_methylation_extended_2mb_grch38.bed"
)
C07D1_HD780_TRUTH_VCF: Path = STUDY_DIR / "config" / "truth" / "c07d1_horizon_hd780_cfdna_grch38.vcf"
C07D1_HD780_TRUTH_BED: Path = STUDY_DIR / "config" / "truth" / "c07d1_horizon_hd780_cfdna_grch38.bed"
C06D2_HD829_TRUTH_VCF: Path = STUDY_DIR / "config" / "truth" / "c06d2_horizon_hd829_myeloid_grch38.vcf"
C06D2_HD829_TRUTH_BED: Path = STUDY_DIR / "config" / "truth" / "c06d2_horizon_hd829_myeloid_grch38.bed"
C05D1_CANARY_PROVENANCE_JSON: Path = STUDY_DIR / "config" / "truth" / "c05d1_canary_na12878_provenance.json"
HPC1_1000G_MANIFEST_JSON: Path = STUDY_DIR / "config" / "truth" / "hpc1_1000g_nygc_truth_manifest.json"

MAX_METHYLATION_INTERVAL_BP: int = 20_000
MIN_METHYLATION_GAP_BP: int = 25_000

# Canonical GA4GH v3.6 stratification BED mapping (under prestage/static/strat/v3.6/ and static/truth/)
GA4GH_STRATIFICATION_SPECS: dict[str, dict[str, str]] = {
    "GRCh38": {
        "CMRG": "truth/HG002_GRCh38_CMRG_smallvar_v1.00.bed",
        "Homopolymer_4to6": "strat/v3.6/GRCh38_SimpleRepeat_homopolymer_4to6_slop5.bed.gz",
        "Homopolymer_7to11": "strat/v3.6/GRCh38_SimpleRepeat_homopolymer_7to11_slop5.bed.gz",
        "Homopolymer_ge12": "strat/v3.6/GRCh38_SimpleRepeat_homopolymer_ge12_slop5.bed.gz",
        "Homopolymer_ge21": "strat/v3.6/GRCh38_SimpleRepeat_homopolymer_ge21_slop5.bed.gz",
        "TandemRepeats_and_Homopolymers": "strat/v3.6/GRCh38_AllTandemRepeatsandHomopolymers_slop5.bed.gz",
        "LowMappability": "strat/v3.6/GRCh38_lowmappabilityall.bed.gz",
        "SegDups": "strat/v3.6/GRCh38_segdups.bed.gz",
        "MHC": "strat/v3.6/GRCh38_MHC.bed.gz",
        "RefSeq_CDS": "strat/v3.6/GRCh38_refseq_cds.bed.gz",
        "AllDifficult": "strat/v3.6/GRCh38_alldifficultregions.bed.gz",
        "NotInAllDifficult": "strat/v3.6/GRCh38_notinalldifficultregions.bed.gz",
    },
    "GRCh37": {
        "Homopolymer_4to6": "strat/v3.6/GRCh37_SimpleRepeat_homopolymer_4to6_slop5.bed.gz",
        "Homopolymer_7to11": "strat/v3.6/GRCh37_SimpleRepeat_homopolymer_7to11_slop5.bed.gz",
        "Homopolymer_ge12": "strat/v3.6/GRCh37_SimpleRepeat_homopolymer_ge12_slop5.bed.gz",
        "Homopolymer_ge21": "strat/v3.6/GRCh37_SimpleRepeat_homopolymer_ge21_slop5.bed.gz",
        "TandemRepeats_and_Homopolymers": "strat/v3.6/GRCh37_AllTandemRepeatsandHomopolymers_slop5.bed.gz",
        "LowMappability": "strat/v3.6/GRCh37_lowmappabilityall.bed.gz",
        "SegDups": "strat/v3.6/GRCh37_segdups.bed.gz",
        "MHC": "strat/v3.6/GRCh37_MHC.bed.gz",
        "RefSeq_CDS": "strat/v3.6/GRCh37_refseq_cds.bed.gz",
        "AllDifficult": "strat/v3.6/GRCh37_alldifficultregions.bed.gz",
        "NotInAllDifficult": "strat/v3.6/GRCh37_notinalldifficultregions.bed.gz",
    },
}

# Optional UCSC RepeatMasker & ENCODE blacklist tracks (kept separate from the 12 GA4GH v3.6 keys)
UCSC_ENCODE_STRATIFICATION_SPECS: dict[str, dict[str, str]] = {
    "GRCh38": {
        "ENCODE_Blacklist": "strat/ucsc/GRCh38_encode_blacklist_v2.bed.gz",
        "UCSC_rmsk_LINE": "strat/ucsc/GRCh38_ucsc_rmsk_LINE.bed.gz",
        "UCSC_rmsk_SINE": "strat/ucsc/GRCh38_ucsc_rmsk_SINE.bed.gz",
        "UCSC_rmsk_LTR": "strat/ucsc/GRCh38_ucsc_rmsk_LTR.bed.gz",
        "UCSC_rmsk_Satellite": "strat/ucsc/GRCh38_ucsc_rmsk_Satellite.bed.gz",
    },
    "GRCh37": {},
}

# Canonical MET exon 14 skipping splice coordinates on GRCh38 (NM_000245.4, + strand)
DEFAULT_MET_EX14_GRCH38: dict[str, Any] = {
    "chrom": "chr7",
    "skip_intron": (116770019, 116774880),
    "canon_intron13": (116770019, 116771840),
    "canon_intron14": (116771981, 116774880),
    "tol_bp": 5,
}


def _safe_is_dir(path: Path) -> bool:
    try:
        return path.is_dir()
    except OSError:
        return False


def _safe_is_file(path: Path) -> bool:
    try:
        return path.is_file()
    except OSError:
        return False


def _extended_tool_env(env: Mapping[str, str] | None = None) -> dict[str, str]:
    merged = _build_tool_env(env)
    cache_root = Path(merged.get("STUDY_CACHE_DIR", str(DEFAULT_CACHE_DIR)))
    extra = [
        str(cache_root / "venv" / "bin"),
        str(cache_root / "conda-cli" / "bin"),
        str(cache_root / "conda-clair3" / "bin"),
        str(cache_root / "conda-truvari" / "bin"),
        "/home/palak/miniconda3/envs/truvari-env/bin",
        "/home/palak/miniconda3/bin",
    ]
    existing = [p for p in merged.get("PATH", "").split(os.pathsep) if p and p not in extra]
    merged["PATH"] = os.pathsep.join([p for p in extra if _safe_is_dir(Path(p))] + existing)
    return merged


def _parse_bed_maybe_gz(bed_path: Path) -> dict[str, list[tuple[int, int]]]:
    """Parse 0-based half-open BED or BED.GZ into merged per-chrom interval lists."""
    by_chrom: dict[str, list[tuple[int, int]]] = {}
    with _open_text_maybe_gz(bed_path) as fh:
        for raw in fh:
            ln = raw.strip()
            if not ln or ln.startswith(("#", "track ", "browser ")):
                continue
            cols = ln.split("\t")
            if len(cols) < 3:
                continue
            try:
                s0, e0 = int(cols[1]), int(cols[2])
            except ValueError:
                continue
            if e0 > s0 >= 0:
                by_chrom.setdefault(cols[0], []).append((s0, e0))
    return {c: _CONFUSION_RATCHET.merge_intervals(ivs) for c, ivs in by_chrom.items() if ivs}


def _intersect_interval_maps(
    a_map: Mapping[str, list[tuple[int, int]]],
    b_map: Mapping[str, list[tuple[int, int]]],
) -> dict[str, list[tuple[int, int]]]:
    """Two-pointer O(N + M) intersection of two merged per-chrom BED interval dicts."""
    out: dict[str, list[tuple[int, int]]] = {}
    for chrom, a_ivs in a_map.items():
        b_ivs = b_map.get(chrom)
        if not b_ivs:
            alt_c = chrom[3:] if chrom.startswith("chr") else f"chr{chrom}"
            b_ivs = b_map.get(alt_c)
        if not b_ivs:
            continue
        ia = ib = 0
        hits: list[tuple[int, int]] = []
        while ia < len(a_ivs) and ib < len(b_ivs):
            as0, ae0 = a_ivs[ia]
            bs0, be0 = b_ivs[ib]
            lo = max(as0, bs0)
            hi = min(ae0, be0)
            if hi > lo:
                if hits and lo <= hits[-1][1]:
                    hits[-1] = (hits[-1][0], max(hits[-1][1], hi))
                else:
                    hits.append((lo, hi))
            if ae0 < be0:
                ia += 1
            else:
                ib += 1
        if hits:
            out[chrom] = hits
    return out


def _safe_pearson_spearman(xs: Sequence[float], ys: Sequence[float]) -> tuple[float | None, float | None]:
    if len(xs) < 2 or len(xs) != len(ys):
        return None, None
    xa = np.asarray(xs, dtype=np.float64)
    ya = np.asarray(ys, dtype=np.float64)
    if float(np.std(xa)) <= 0.0 or float(np.std(ya)) <= 0.0:
        return None, None
    pr = float(scipy_stats.pearsonr(xa, ya).statistic)
    sr = float(scipy_stats.spearmanr(xa, ya).statistic)
    return (
        pr if math.isfinite(pr) else None,
        sr if math.isfinite(sr) else None,
    )


def _compute_binary_roc_pr_auc(
    pos_scores: Sequence[float],
    neg_scores: Sequence[float],
) -> tuple[float | None, float | None]:
    """Exact rank-based ROC-AUC and average-precision PR-AUC (zero sklearn dependency)."""
    if not pos_scores or not neg_scores:
        return None, None
    y_true = np.array([1] * len(pos_scores) + [0] * len(neg_scores), dtype=np.int8)
    y_score = np.array([*pos_scores, *neg_scores], dtype=np.float64)
    # Exact ROC-AUC via Mann-Whitney U statistic with tie handling
    ranks = scipy_stats.rankdata(y_score)
    n_pos = len(pos_scores)
    n_neg = len(neg_scores)
    u_stat = float(np.sum(ranks[:n_pos]) - n_pos * (n_pos + 1) / 2.0)
    roc_auc = u_stat / float(n_pos * n_neg)

    # Average precision (step-wise PR-AUC)
    order = np.argsort(-y_score, kind="mergesort")
    y_sorted = y_true[order]
    tp_cum = np.cumsum(y_sorted)
    denom = np.arange(1, len(y_sorted) + 1, dtype=np.float64)
    prec_at_k = tp_cum / denom
    pr_auc = float(np.sum(prec_at_k * y_sorted) / float(n_pos))
    return float(roc_auc), float(pr_auc)


# ---------------------------------------------------------------------------
# 1. Expanded 100-Locus (2.00 Mb) Methylation Panel & Haplotagged modkit Runner
# ---------------------------------------------------------------------------


def load_methylation_panel_bed(
    bed_path: Path | str = C15_C16_METHYLATION_EXTENDED_2MB_BED,
    *,
    validate_max_span_bp: int = MAX_METHYLATION_INTERVAL_BP,
) -> list[dict[str, Any]]:
    """
    Load and validate the GRCh38 extended methylation panel BED.
    Enforces every interval `<= validate_max_span_bp` (default 20 kb to stay safely below
    VarDictRust's `MAX_STACK_CPGS = 1024`) and returns structured locus dicts.
    """
    p = Path(bed_path)
    if not p.is_file():
        raise FileNotFoundError(f"Methylation panel BED not found: {p}")
    loci: list[dict[str, Any]] = []
    for raw in p.read_text(encoding="utf-8").splitlines():
        ln = raw.strip()
        if not ln or ln.startswith(("#", "track ", "browser ")):
            continue
        cols = ln.split("\t")
        if len(cols) < 4:
            raise ValueError(f"Invalid methylation panel BED row (<4 columns): {ln!r}")
        chrom = cols[0].strip()
        s0, e0 = int(cols[1]), int(cols[2])
        if e0 <= s0 or (e0 - s0) > int(validate_max_span_bp):
            raise ValueError(
                f"Methylation interval {chrom}:{s0}-{e0} span {e0 - s0} bp violates 1..{validate_max_span_bp} bp guard"
            )
        name = cols[3].strip()
        locus_class = cols[4].strip() if len(cols) >= 5 else ("ONCOLOGY_CGI" if "CGI" in name else "IMPRINTED_DMR")
        expected_cls = (
            cols[5].strip()
            if len(cols) >= 6
            else (
                "NEGATIVE_NO_ASM"
                if locus_class.startswith("NEG_CTRL")
                else ("POSITIVE_ASM" if locus_class == "IMPRINTED_DMR" else "ONCOLOGY_BIOMARKER")
            )
        )
        provenance = cols[6].strip() if len(cols) >= 7 else ""
        loci.append(
            {
                "chrom": chrom,
                "start0": s0,
                "end0": e0,
                "span_bp": e0 - s0,
                "locus_name": name,
                "locus_class": locus_class,
                "expected_dmeth_class": expected_cls,
                "provenance": provenance,
            }
        )
    if not loci:
        raise ValueError(f"Methylation panel BED is empty: {p}")
    return loci


def resolve_giab_phased_vcf_for_dataset(
    dataset_id: str,
    prestage_dir: Path | str | None = None,
) -> Path | None:
    """Resolve staged GIAB phased benchmark VCF for `whatshap haplotag` on C15/C16/HPC-8/HPC-9."""
    pdir = Path(prestage_dir) if prestage_dir is not None else (DEFAULT_CACHE_DIR / "prestage")
    tdir = pdir / "static" / "truth"
    ds = str(dataset_id or "").strip()
    mapping = {
        "C15-D1": "HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz",
        "C16-D1": "HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz",
        "C15-D2": "HG003_GRCh38_1_22_v4.2.1_benchmark.vcf.gz",
        "HPC-8c": "HG004_GRCh38_1_22_v4.2.1_benchmark.vcf.gz",
        "C16-D3": "HG005_GRCh38_1_22_v4.2.1_benchmark.vcf.gz",
        "C15-D3": "HG008_v0.4_smvar.vcf.gz",
        "C16-D2": "HG008_v0.4_smvar.vcf.gz",
    }
    rel = mapping.get(ds)
    if not rel:
        return None
    cand = tdir / rel
    return cand if cand.is_file() else None


def _parse_modkit_bedmethyl_file(
    bed_path: Path,
    *,
    min_cov: int = 5,
) -> dict[str, tuple[list[int], list[float], list[int]]]:
    """Parse a modkit bedMethyl file (plain or .gz) aggregating 5mC+5hmC (`m`, `h`) per CpG."""
    by_chr_pos: dict[tuple[str, int], list[float]] = {}
    with _open_text_maybe_gz(bed_path) as fh:
        for raw in fh:
            if not raw or raw.startswith("#"):
                continue
            cols = raw.rstrip("\r\n").split("\t")
            if len(cols) < 11:
                continue
            mod_code = cols[3].strip()
            if mod_code not in ("m", "h", "5mC", "5hmC", "C"):
                continue
            try:
                chrom = cols[0]
                pos1 = int(cols[1]) + 1
                cov = int(cols[9])
                pct_mod = float(cols[10])
            except ValueError:
                continue
            if cov < int(min_cov):
                continue
            beta = max(0.0, min(1.0, pct_mod / 100.0 if pct_mod > 1.0 else pct_mod))
            key = (chrom, pos1)
            prev = by_chr_pos.get(key)
            if prev is None:
                by_chr_pos[key] = [beta, float(cov)]
            else:
                # Aggregate 5mC + 5hmC fraction at identical CpG coordinate (clamped to 1.0)
                prev[0] = min(1.0, prev[0] + beta)
                prev[1] = max(prev[1], float(cov))

    grouped: dict[str, list[tuple[int, float, int]]] = {}
    for (chrom, pos1), (beta, cov_f) in by_chr_pos.items():
        grouped.setdefault(chrom, []).append((pos1, beta, int(cov_f)))

    indexed: dict[str, tuple[list[int], list[float], list[int]]] = {}
    for chrom, recs in grouped.items():
        recs.sort(key=lambda r: r[0])
        indexed[chrom] = (
            [r[0] for r in recs],
            [r[1] for r in recs],
            [r[2] for r in recs],
        )
    return indexed


def _mean_beta_in_window(
    idx_map: Mapping[str, tuple[list[int], list[float], list[int]]],
    chrom: str,
    pos1: int,
    window_bp: int,
) -> tuple[float | None, int]:
    entry = idx_map.get(chrom)
    if entry is None:
        return None, 0
    positions, betas, covs = entry
    lo = pos1 - window_bp
    hi = pos1 + window_bp
    i = bisect_left(positions, lo)
    w_sum = 0.0
    c_sum = 0
    n_cpg = 0
    while i < len(positions) and positions[i] <= hi:
        w_sum += betas[i] * float(covs[i])
        c_sum += covs[i]
        n_cpg += 1
        i += 1
    if c_sum <= 0:
        return None, 0
    return w_sum / float(c_sum), n_cpg


def _locate_modkit_hap_files(modkit_path: Path) -> tuple[Path | None, Path | None, Path | None]:
    """Return `(hp1_bed, hp2_bed, unphased_bed)` from a modkit output directory or file."""
    if modkit_path.is_file():
        return None, None, modkit_path
    if not modkit_path.is_dir():
        return None, None, None
    cands = sorted(
        p
        for p in modkit_path.rglob("*")
        if p.is_file() and p.name.endswith((".bed", ".bed.gz", ".bedmethyl", ".bedmethyl.gz"))
    )
    hp1 = next(
        (p for p in cands if re.search(r"(?:^|[._-])(?:hp)?1(?:\.bed|$)", p.name, re.IGNORECASE)),
        None,
    )
    hp2 = next(
        (p for p in cands if re.search(r"(?:^|[._-])(?:hp)?2(?:\.bed|$)", p.name, re.IGNORECASE)),
        None,
    )
    unph = next(
        (p for p in cands if p != hp1 and p != hp2),
        None,
    )
    return hp1, hp2, unph


def score_methylation_dmeth_vs_modkit(
    vardict_vcf: Path | str,
    modkit_bedmethyl_path: Path | str,
    panel_bed: Path | str | None = C15_C16_METHYLATION_EXTENDED_2MB_BED,
    *,
    dmeth_threshold: float = 0.20,
    min_cpg_cov: int = 5,
    window_bp: int = 200,
) -> dict[str, Any]:
    """
    Score VarDictRust `--methylation` (`INFO/DMETH`, `FORMAT/METH`) concordance against
    haplotagged `ont-modkit` `|beta_H1 - beta_H2|` and evaluate panel-class accuracy
    (`IMPRINTED_DMR` recall, `NEG_CTRL_HOUSEKEEPING` specificity/FPR, ROC-AUC, PR-AUC).
    """
    vcf_p = Path(vardict_vcf)
    mk_p = Path(modkit_bedmethyl_path)
    if not vcf_p.is_file():
        raise FileNotFoundError(f"VarDictRust methylation VCF not found: {vcf_p}")
    if not mk_p.exists():
        raise FileNotFoundError(f"modkit bedMethyl output not found: {mk_p}")

    loci = load_methylation_panel_bed(panel_bed) if (panel_bed is not None and Path(panel_bed).is_file()) else []
    loci_by_chr: dict[str, list[dict[str, Any]]] = {}
    for loc in loci:
        loci_by_chr.setdefault(loc["chrom"], []).append(loc)

    hp1_p, hp2_p, unph_p = _locate_modkit_hap_files(mk_p)
    hp_phased = hp1_p is not None and hp2_p is not None
    hp1_idx = _parse_modkit_bedmethyl_file(hp1_p, min_cov=min_cpg_cov) if hp1_p is not None else {}
    hp2_idx = _parse_modkit_bedmethyl_file(hp2_p, min_cov=min_cpg_cov) if hp2_p is not None else {}
    unph_idx = _parse_modkit_bedmethyl_file(unph_p, min_cov=min_cpg_cov) if (not hp_phased and unph_p is not None) else {}

    dmeth_records: list[dict[str, Any]] = []
    locus_max_abs_dmeth: dict[str, float] = {loc["locus_name"]: 0.0 for loc in loci}
    locus_variant_counts: dict[str, int] = {loc["locus_name"]: 0 for loc in loci}

    matched_vd_abs: list[float] = []
    matched_mk_abs: list[float] = []
    matched_vd_mean_beta: list[float] = []
    matched_mk_mean_beta: list[float] = []

    with _open_text_maybe_gz(vcf_p) as fh:
        for raw in fh:
            if not raw or raw.startswith("#"):
                continue
            cols = raw.rstrip("\r\n").split("\t")
            if len(cols) < 8:
                continue
            info_map = _parse_info_map(cols[7])
            dmeth = _safe_float(info_map.get("DMETH"))
            if dmeth is None:
                continue
            chrom = cols[0]
            pos1 = int(cols[1])
            is_pass = cols[6] == "PASS"

            meth_ref = meth_alt = None
            if len(cols) >= 10:
                fkeys = cols[8].split(":")
                svals = cols[9].split(":")
                if "METH" in fkeys and fkeys.index("METH") < len(svals):
                    mp = svals[fkeys.index("METH")].split(",")
                    if len(mp) >= 2:
                        meth_ref = _safe_float(mp[0])
                        meth_alt = _safe_float(mp[1])

            abs_dmeth = abs(dmeth)
            rec: dict[str, Any] = {
                "chrom": chrom,
                "pos": pos1,
                "filter": cols[6],
                "is_pass": is_pass,
                "dmeth": dmeth,
                "abs_dmeth": abs_dmeth,
                "meth_ref": meth_ref,
                "meth_alt": meth_alt,
            }
            dmeth_records.append(rec)

            if is_pass:
                for loc in loci_by_chr.get(chrom, ()):
                    if loc["start0"] < pos1 <= loc["end0"]:
                        lname = loc["locus_name"]
                        locus_variant_counts[lname] += 1
                        if abs_dmeth > locus_max_abs_dmeth[lname]:
                            locus_max_abs_dmeth[lname] = abs_dmeth
                        break

                if hp_phased:
                    b1, n1 = _mean_beta_in_window(hp1_idx, chrom, pos1, window_bp)
                    b2, n2 = _mean_beta_in_window(hp2_idx, chrom, pos1, window_bp)
                    if b1 is not None and b2 is not None and n1 > 0 and n2 > 0:
                        matched_vd_abs.append(abs_dmeth)
                        matched_mk_abs.append(abs(b1 - b2))
                        if meth_ref is not None and meth_alt is not None:
                            matched_vd_mean_beta.append(0.5 * (meth_ref + meth_alt))
                            matched_mk_mean_beta.append(0.5 * (b1 + b2))
                elif unph_idx and meth_ref is not None and meth_alt is not None:
                    bu, nu = _mean_beta_in_window(unph_idx, chrom, pos1, window_bp)
                    if bu is not None and nu > 0:
                        matched_vd_mean_beta.append(0.5 * (meth_ref + meth_alt))
                        matched_mk_mean_beta.append(bu)

    dmeth_pearson, dmeth_spearman = _safe_pearson_spearman(matched_vd_abs, matched_mk_abs)
    dmeth_mae = (
        float(np.mean(np.abs(np.asarray(matched_vd_abs) - np.asarray(matched_mk_abs))))
        if matched_vd_abs
        else None
    )
    beta_pearson, beta_spearman = _safe_pearson_spearman(matched_vd_mean_beta, matched_mk_mean_beta)
    beta_mae = (
        float(np.mean(np.abs(np.asarray(matched_vd_mean_beta) - np.asarray(matched_mk_mean_beta))))
        if matched_vd_mean_beta
        else None
    )

    # Per-panel-class locus sensitivity, negative-control specificity/FPR, ROC-AUC, PR-AUC
    by_class: dict[str, dict[str, Any]] = {}
    pos_scores: list[float] = []
    neg_scores: list[float] = []
    for loc in loci:
        cls = loc["locus_class"]
        exp = loc["expected_dmeth_class"]
        lname = loc["locus_name"]
        score = locus_max_abs_dmeth[lname]
        called = score >= float(dmeth_threshold)
        has_var = locus_variant_counts[lname] > 0
        bucket = by_class.setdefault(
            cls,
            {"n_loci": 0, "n_loci_with_dmethyl_var": 0, "n_loci_ge_threshold": 0, "call_rate": 0.0},
        )
        bucket["n_loci"] += 1
        if has_var:
            bucket["n_loci_with_dmethyl_var"] += 1
        if called:
            bucket["n_loci_ge_threshold"] += 1
        if exp == "POSITIVE_ASM":
            pos_scores.append(score)
        elif exp == "NEGATIVE_NO_ASM":
            neg_scores.append(score)

    for bucket in by_class.values():
        bucket["call_rate"] = (
            float(bucket["n_loci_ge_threshold"]) / float(bucket["n_loci"])
            if bucket["n_loci"] > 0
            else 0.0
        )

    roc_auc, pr_auc = _compute_binary_roc_pr_auc(pos_scores, neg_scores)
    imp_bucket = by_class.get("IMPRINTED_DMR", {})
    neg_bucket = by_class.get("NEG_CTRL_HOUSEKEEPING", {})
    neg_fpr = float(neg_bucket.get("call_rate", 0.0)) if neg_bucket else None

    pass_recs = [r for r in dmeth_records if r["is_pass"]]
    return {
        "modality": "methylation_dmeth_vs_modkit",
        "hp_phased": hp_phased,
        "dmeth_threshold": float(dmeth_threshold),
        "total_dmeth_variants": len(dmeth_records),
        "pass_dmeth_variants": len(pass_recs),
        "pass_dmeth_ge_threshold": sum(1 for r in pass_recs if r["abs_dmeth"] >= float(dmeth_threshold)),
        "max_abs_dmeth": max((r["abs_dmeth"] for r in pass_recs), default=0.0),
        "matched_phased_loci_n": len(matched_vd_abs),
        "dmeth_pearson_r": dmeth_pearson,
        "dmeth_spearman_rho": dmeth_spearman,
        "dmeth_mae": dmeth_mae,
        "matched_mean_beta_n": len(matched_vd_mean_beta),
        "mean_beta_pearson_r": beta_pearson,
        "mean_beta_spearman_rho": beta_spearman,
        "mean_beta_mae": beta_mae,
        "panel_loci_total": len(loci),
        "by_panel_class": by_class,
        "imprinted_dmr_recall": imp_bucket.get("call_rate") if imp_bucket else None,
        "neg_ctrl_fpr": neg_fpr,
        "neg_ctrl_specificity": (1.0 - neg_fpr) if neg_fpr is not None else None,
        "asm_roc_auc": roc_auc,
        "asm_pr_auc": pr_auc,
    }


def run_extended_methylation_benchmark(
    bam_spec: str,
    ref_fa: Path | str,
    out_dir: Path | str,
    *,
    dataset_id: str,
    sample_name: str = "SAMPLE",
    preset: str = "ont",
    panel_bed: Path | str = C15_C16_METHYLATION_EXTENDED_2MB_BED,
    phased_vcf: Path | str | None = None,
    prestage_dir: Path | str | None = None,
    vardictrust_bin: Path | str | None = None,
    threads: int = 4,
    dmeth_threshold: float = 0.20,
    env: Mapping[str, str] | None = None,
    runner: Callable[..., subprocess.CompletedProcess[str]] = subprocess.run,
) -> dict[str, Any]:
    """
    Local post-Wave-1 ($0.00 OCI spend) extended 100-locus (2.00 Mb) methylation runner:
      1. Validates panel BED (`<= 20 kb` intervals).
      2. Runs `vardictrust --preset <ont|hifi> --methylation` over the 2.00 Mb BED.
      3. Runs `run_modkit_pileup_pipeline(..., haplotag_if_missing=True, phased_vcf=...)`
         auto-resolving staged GIAB phased VCF when omitted.
      4. Scores `DMETH` vs haplotagged `|beta_H1 - beta_H2|` + negative-control FPR / ROC-AUC.
    """
    loci = load_methylation_panel_bed(panel_bed)
    out_p = Path(out_dir)
    out_p.mkdir(parents=True, exist_ok=True)
    tool_env = _extended_tool_env(env)
    ref_p = Path(ref_fa)
    panel_p = Path(panel_bed)

    eff_phased = Path(phased_vcf) if phased_vcf is not None else resolve_giab_phased_vcf_for_dataset(dataset_id, prestage_dir)
    vd_bin = Path(vardictrust_bin) if vardictrust_bin is not None else (REPO_ROOT / "target" / "release" / "vardictrust")
    if not vd_bin.is_file():
        found_vd = shutil.which("vardictrust", path=tool_env.get("PATH"))
        if found_vd:
            vd_bin = Path(found_vd)

    vd_vcf = out_p / f"{dataset_id}.extended_2mb.methylation.vcf.gz"
    vd_stats = out_p / f"{dataset_id}.extended_2mb.methylation.stats.json"
    mk_out = out_p / f"{dataset_id}.extended_2mb.modkit_hap"
    mk_stats = out_p / f"{dataset_id}.extended_2mb.modkit_hap.stats.json"

    t0 = time.monotonic()
    vd_cmd = [
        str(vd_bin),
        "-G",
        str(ref_p),
        "-b",
        str(bam_spec),
        "-N",
        str(sample_name),
        "--preset",
        str(preset),
        "--methylation",
        "-c",
        "1",
        "-S",
        "2",
        "-E",
        "3",
        "-g",
        "4",
        "-z",
        "-th",
        str(max(1, int(threads))),
        "--output",
        str(vd_vcf),
        "--tbi",
        "--stats-json",
        str(vd_stats),
        str(panel_p),
    ]
    proc = runner(vd_cmd, env=tool_env, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, check=False)
    if int(proc.returncode) != 0:
        raise RuntimeError(
            f"vardictrust extended methylation failed (rc={proc.returncode}): {(proc.stderr or '')[-400:]}"
        )
    vd_wall = round(time.monotonic() - t0, 3)

    mk_receipt = run_modkit_pileup_pipeline(
        bam_spec,
        ref_p,
        mk_out,
        bed_path=panel_p,
        dataset_id=dataset_id,
        phased_vcf=eff_phased,
        haplotag_if_missing=True,
        stats_json_path=mk_stats,
        threads=threads,
        env=tool_env,
        runner=runner,
    )
    concordance = score_methylation_dmeth_vs_modkit(
        vd_vcf,
        mk_out,
        panel_bed=panel_p,
        dmeth_threshold=dmeth_threshold,
    )
    receipt = {
        "dataset_id": dataset_id,
        "panel_bed": str(panel_p),
        "panel_loci_n": len(loci),
        "panel_total_bp": sum(loc["span_bp"] for loc in loci),
        "phased_vcf_used": str(eff_phased) if eff_phased is not None else None,
        "vardict_vcf": str(vd_vcf),
        "vardict_wall_sec": vd_wall,
        "modkit_receipt": mk_receipt,
        "concordance": concordance,
    }
    (out_p / f"{dataset_id}.extended_2mb.modality_concordance.json").write_text(
        json.dumps(receipt, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    return receipt


# ---------------------------------------------------------------------------
# 2. Truvari Structural Variant (>=50 bp) Evaluator (C08-D1..D4)
# ---------------------------------------------------------------------------


def resolve_truvari_bin(env: Mapping[str, str] | None = None) -> str:
    """Locate `truvari` binary across PATH, study cache conda-truvari, and miniconda3 truvari-env."""
    tool_env = _extended_tool_env(env)
    found = shutil.which("truvari", path=tool_env.get("PATH"))
    if found:
        return found
    for cand in (
        DEFAULT_CACHE_DIR / "conda-truvari" / "bin" / "truvari",
        Path("/home/palak/miniconda3/envs/truvari-env/bin/truvari"),
    ):
        if _safe_is_file(cand):
            return str(cand)
    raise FileNotFoundError("truvari binary not found in PATH or truvari-env")


def resolve_sv_truth_for_dataset(
    dataset_id: str,
    prestage_dir: Path | str | None = None,
) -> tuple[Path | None, Path | None]:
    """Resolve staged SV truth VCF and benchmark BED for C08-D1/D2/D4 and HG001."""
    pdir = Path(prestage_dir) if prestage_dir is not None else (DEFAULT_CACHE_DIR / "prestage")
    tdir = pdir / "static" / "truth"
    specs = {
        "C08-D4": ("HG002_GRCh38_v5.0q_stvar.vcf.gz", "HG002_GRCh38_v5.0q_stvar.benchmark.bed"),
        "C08-D1": ("HG008_V0.6_stvar_PASS.vcf.gz", "HG008_V0.6_clonal.bed"),
        "C08-D2": ("truthset_somaticSVs_COLO829.grch38.normalized.vcf.gz", None),
        "C12-D2": ("platinum_v121/NA12878_hq_v1.2.svs.vcf.gz", "platinum_v121/NA12878_hq_v1.2.svs.bed.gz"),
    }
    entry = specs.get(str(dataset_id or "").strip())
    if entry is None:
        return None, None
    v_rel, b_rel = entry
    v_p = tdir / v_rel
    b_p = (tdir / b_rel) if b_rel else None
    return (v_p if v_p.is_file() else None), (b_p if (b_p is not None and b_p.is_file()) else None)


def _sv_record_size_bp(pos1: int, ref: str, alt: str, info_map: Mapping[str, str | bool]) -> int:
    svlen = _safe_int(info_map.get("SVLEN"))
    if svlen is not None and svlen != 0:
        return abs(svlen)
    end_pos = _safe_int(info_map.get("END"))
    if end_pos is not None and end_pos > pos1:
        return abs(end_pos - pos1)
    first_alt = alt.split(",", 1)[0].strip()
    if first_alt.startswith("<"):
        return 0
    return abs(len(first_alt) - len(ref))


def run_truvari_sv_bench(
    query_vcf: Path | str,
    truth_vcf: Path | str,
    ref_fa: Path | str,
    out_dir: Path | str,
    *,
    includebed: Path | str | None = None,
    sizemin: int = 50,
    sizemax: int = 10_000_000,
    refdist: int = 500,
    pctsize: float = 0.70,
    pctseq: float = 0.0,
    passonly: bool = True,
    paired_somatic: bool = False,
    env: Mapping[str, str] | None = None,
    runner: Callable[..., subprocess.CompletedProcess[str]] = subprocess.run,
) -> dict[str, Any]:
    """
    Run `truvari bench` (`>= sizemin` bp structural variants) on `query_vcf` vs `truth_vcf`,
    returning normalized TP-base/TP-comp/FP/FN/Precision/Recall/F1/GT-concordance metrics.
    """
    q_p = Path(query_vcf)
    t_p = Path(truth_vcf)
    ref_p = Path(ref_fa)
    out_p = Path(out_dir)
    for lbl, p in (("query_vcf", q_p), ("truth_vcf", t_p), ("ref_fa", ref_p)):
        if not p.is_file():
            raise FileNotFoundError(f"Missing {lbl}: {p}")

    tool_env = _extended_tool_env(env)
    truvari_bin = resolve_truvari_bin(tool_env)
    bgzip_bin = shutil.which("bgzip", path=tool_env.get("PATH")) or "bgzip"
    tabix_bin = shutil.which("tabix", path=tool_env.get("PATH")) or "tabix"

    out_p.parent.mkdir(parents=True, exist_ok=True)
    if out_p.exists():
        shutil.rmtree(out_p)

    with tempfile.TemporaryDirectory(dir=out_p.parent, prefix=".truvari_prep_") as td_s:
        td = Path(td_s)
        filtered_plain = td / "query_sv.vcf"
        filtered_gz = td / "query_sv.vcf.gz"
        kept_sv_count = 0

        with _open_text_maybe_gz(q_p) as fin, open(filtered_plain, "w", encoding="utf-8") as fout:
            for raw in fin:
                if raw.startswith("#"):
                    fout.write(raw)
                    continue
                cols = raw.rstrip("\r\n").split("\t")
                if len(cols) < 8:
                    continue
                if passonly and cols[6] != "PASS":
                    continue
                info_map = _parse_info_map(cols[7])
                if paired_somatic and info_map.get("STATUS") not in SOMATIC_PASS_STATUSES:
                    continue
                is_bnd = (
                    str(info_map.get("SVTYPE") or "").upper() == "BND"
                    or "[" in cols[4]
                    or "]" in cols[4]
                )
                if not is_bnd:
                    sv_sz = _sv_record_size_bp(int(cols[1]), cols[3], cols[4], info_map)
                    if sv_sz < int(sizemin) or sv_sz > int(sizemax):
                        continue
                fout.write("\t".join(cols) + "\n")
                kept_sv_count += 1

        with open(filtered_plain, "rb") as fin_b, open(filtered_gz, "wb") as fout_b:
            bg_p = runner([bgzip_bin, "-c"], stdin=fin_b, stdout=fout_b, stderr=subprocess.PIPE, env=tool_env, check=False)
            if int(bg_p.returncode) != 0:
                raise RuntimeError(f"bgzip failed preparing Truvari query VCF (rc={bg_p.returncode})")
        tb_p = runner(
            [tabix_bin, "-p", "vcf", "-f", str(filtered_gz)],
            env=tool_env,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            check=False,
        )
        if int(tb_p.returncode) != 0:
            raise RuntimeError(f"tabix failed on Truvari query VCF: {(tb_p.stderr or '')[-300:]}")

        cmd = [
            truvari_bin,
            "bench",
            "-b",
            str(t_p),
            "-c",
            str(filtered_gz),
            "-f",
            str(ref_p),
            "-o",
            str(out_p),
            "--sizemin",
            str(int(sizemin)),
            "--sizefilt",
            str(int(sizemin)),
            "--sizemax",
            str(int(sizemax)),
            "--refdist",
            str(int(refdist)),
            "--pctsize",
            str(float(pctsize)),
            "--pctseq",
            str(float(pctseq)),
        ]
        if passonly:
            cmd.append("--passonly")
        if includebed is not None and Path(includebed).is_file():
            cmd.extend(["--includebed", str(includebed)])

        proc = runner(cmd, env=tool_env, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, check=False)
        if int(proc.returncode) != 0:
            raise RuntimeError(
                f"truvari bench failed (rc={proc.returncode}): {(proc.stderr or proc.stdout or '')[-500:]}"
            )

    summary_json = out_p / "summary.json"
    if not summary_json.is_file():
        raise FileNotFoundError(f"Truvari did not emit summary.json in {out_p}")
    raw_sum = json.loads(summary_json.read_text(encoding="utf-8"))

    tp_base = int(raw_sum.get("TP-base") or 0)
    tp_comp = int(raw_sum.get("TP-comp") or 0)
    fp = int(raw_sum.get("FP") or 0)
    fn = int(raw_sum.get("FN") or 0)
    precision = float(raw_sum.get("precision") or 0.0)
    recall = float(raw_sum.get("recall") or 0.0)
    f1 = float(raw_sum.get("f1") or 0.0)
    gt_conc = _safe_float(raw_sum.get("gt_concordance"))

    receipt = {
        "evaluator": "truvari_sv_bench",
        "query_vcf": str(q_p),
        "truth_vcf": str(t_p),
        "includebed": str(includebed) if includebed is not None else None,
        "sizemin": int(sizemin),
        "query_sv_candidates_passed_filter": kept_sv_count,
        "tp_base": tp_base,
        "tp_comp": tp_comp,
        "fp": fp,
        "fn": fn,
        "precision": precision,
        "recall": recall,
        "f1": f1,
        "gt_concordance": gt_conc,
        "raw_summary": raw_sum,
    }
    (out_p / "truvari_receipt.json").write_text(
        json.dumps(receipt, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    return receipt


# ---------------------------------------------------------------------------
# 3. GA4GH v3.6 Genomic-Context Stratification Evaluator
# ---------------------------------------------------------------------------


def resolve_ga4gh_stratification_beds(
    prestage_dir: Path | str | None = None,
    *,
    genome_build: str = "GRCh38",
    include_ucsc: bool = False,
) -> dict[str, Path]:
    """Resolve existing staged GA4GH v3.6 stratification BEDs (+ CMRG, and optional UCSC/ENCODE) under `prestage/static/`."""
    pdir = Path(prestage_dir) if prestage_dir is not None else (DEFAULT_CACHE_DIR / "prestage")
    static_dir = pdir / "static"
    build_key = "GRCh37" if "37" in str(genome_build) else "GRCh38"
    resolved: dict[str, Path] = {}
    for name, rel in GA4GH_STRATIFICATION_SPECS[build_key].items():
        cand = static_dir / rel
        if cand.is_file():
            resolved[name] = cand
    if include_ucsc:
        for name, rel in UCSC_ENCODE_STRATIFICATION_SPECS[build_key].items():
            cand = static_dir / rel
            if cand.is_file():
                resolved[name] = cand
    return resolved


def _read_fai_map(ref_fa: Path) -> dict[str, tuple[int, int, int, int]]:
    fai_p = Path(f"{ref_fa}.fai")
    if not fai_p.is_file():
        return {}
    out: dict[str, tuple[int, int, int, int]] = {}
    with open(fai_p, "r", encoding="utf-8") as fh:
        for raw in fh:
            cols = raw.strip().split("\t")
            if len(cols) >= 5:
                out[cols[0]] = (int(cols[1]), int(cols[2]), int(cols[3]), int(cols[4]))
    return out


def _fetch_window_gc(
    fa_fh: Any,
    fai_map: Mapping[str, tuple[int, int, int, int]],
    chrom: str,
    pos1: int,
    half_win: int,
) -> float | None:
    entry = fai_map.get(chrom)
    if entry is None:
        return None
    clen, off, lb, lw = entry
    s0 = max(0, pos1 - 1 - half_win)
    e0 = min(clen, pos1 + half_win)
    if e0 <= s0:
        return None
    byte_lo = off + (s0 // lb) * lw + (s0 % lb)
    byte_hi = off + (e0 // lb) * lw + (e0 % lb) + lw
    fa_fh.seek(byte_lo)
    seq = fa_fh.read(max(0, byte_hi - byte_lo)).replace(b"\n", b"").replace(b"\r", b"").upper()[: e0 - s0]
    if not seq:
        return None
    acgt = seq.count(b"A") + seq.count(b"C") + seq.count(b"G") + seq.count(b"T")
    if acgt <= 0:
        return None
    return float(seq.count(b"C") + seq.count(b"G")) / float(acgt)


def evaluate_ga4gh_stratifications(
    query_vcf: Path | str,
    truth_vcf: Path | str,
    eval_bed: Path | str,
    strat_beds: Mapping[str, Path | str],
    *,
    ref_fa: Path | str | None = None,
    paired_somatic: bool = False,
    allowed_contigs: Sequence[str] | None = None,
    gc_window_bp: int = 50,
) -> dict[str, Any]:
    """
    Evaluate precision, recall, F1, and FP/Mb across GA4GH v3.6 genomic-context strata
    (`CMRG`, Homopolymers, Tandem Repeats, LowMappability, SegDups, MHC, RefSeq CDS,
    AllDifficult, NotInAllDifficult) plus FASTA-computed GC extremes (`<25%` / `>65%`),
    without re-calling any alignments.
    """
    q_p = Path(query_vcf)
    t_p = Path(truth_vcf)
    bed_p = Path(eval_bed)
    for lbl, p in (("query_vcf", q_p), ("truth_vcf", t_p), ("eval_bed", bed_p)):
        if not p.is_file():
            raise FileNotFoundError(f"Missing {lbl}: {p}")

    raw_eval = _parse_bed_maybe_gz(bed_p)
    eff_eval = _filter_bed_intervals_to_contigs(raw_eval, allowed_contigs)
    total_eval_bases = int(_CONFUSION_RATCHET.interval_union_bases(eff_eval))

    truth_keys = set(
        _extract_vcf_records_with_vaf(t_p, eff_eval, require_pass=False, require_somatic=False).keys()
    )
    query_keys = set(
        _extract_vcf_records_with_vaf(q_p, eff_eval, require_pass=True, require_somatic=paired_somatic).keys()
    )

    def _score_sets(t_set: set[tuple[str, int, str, str]], q_set: set[tuple[str, int, str, str]], bases: int) -> dict[str, Any]:
        tp = len(t_set & q_set)
        fp = len(q_set - t_set)
        fn = len(t_set - q_set)
        prec = float(tp) / float(tp + fp) if (tp + fp) > 0 else 0.0
        rec = float(tp) / float(tp + fn) if (tp + fn) > 0 else 0.0
        f1 = (2.0 * prec * rec / (prec + rec)) if (prec + rec) > 0.0 else 0.0
        fp_mb = (float(fp) * 1_000_000.0 / float(bases)) if bases > 0 else None
        return {
            "eval_bases": int(bases),
            "truth_total": len(t_set),
            "query_total": len(q_set),
            "tp": tp,
            "fp": fp,
            "fn": fn,
            "precision": prec,
            "recall": rec,
            "f1": f1,
            "fp_per_mb": fp_mb,
        }

    strata: dict[str, dict[str, Any]] = {"ALL": _score_sets(truth_keys, query_keys, total_eval_bases)}

    for strat_name, s_path_raw in sorted(strat_beds.items()):
        s_p = Path(s_path_raw)
        if not s_p.is_file():
            continue
        s_ivs = _parse_bed_maybe_gz(s_p)
        inter = _intersect_interval_maps(eff_eval, s_ivs)
        inter_bases = int(_CONFUSION_RATCHET.interval_union_bases(inter))
        if not inter:
            strata[strat_name] = _score_sets(set(), set(), 0)
            continue
        inter_idx = _build_bed_index(inter)
        t_sub = {k for k in truth_keys if (e := inter_idx.get(k[0])) is not None and _pos_in_bed_entry(k[1], e)}
        q_sub = {k for k in query_keys if (e := inter_idx.get(k[0])) is not None and _pos_in_bed_entry(k[1], e)}
        strata[strat_name] = _score_sets(t_sub, q_sub, inter_bases)

    # FASTA-computed local GC-extreme stratification (<25% GC and >65% GC in +/- gc_window_bp)
    if ref_fa is not None and Path(ref_fa).is_file():
        ref_p = Path(ref_fa)
        fai_map = _read_fai_map(ref_p)
        if fai_map:
            t_low: set[tuple[str, int, str, str]] = set()
            q_low: set[tuple[str, int, str, str]] = set()
            t_high: set[tuple[str, int, str, str]] = set()
            q_high: set[tuple[str, int, str, str]] = set()
            gc_cache: dict[tuple[str, int], float | None] = {}
            with open(ref_p, "rb") as fa_fh:
                for k in truth_keys | query_keys:
                    pos_key = (k[0], k[1])
                    if pos_key not in gc_cache:
                        gc_cache[pos_key] = _fetch_window_gc(fa_fh, fai_map, k[0], k[1], int(gc_window_bp))
                    gc = gc_cache[pos_key]
                    if gc is None:
                        continue
                    if gc < 0.25:
                        if k in truth_keys:
                            t_low.add(k)
                        if k in query_keys:
                            q_low.add(k)
                    elif gc > 0.65:
                        if k in truth_keys:
                            t_high.add(k)
                        if k in query_keys:
                            q_high.add(k)
            strata["GC_Extreme_Low_lt25"] = _score_sets(t_low, q_low, 0)
            strata["GC_Extreme_High_gt65"] = _score_sets(t_high, q_high, 0)

    return {
        "evaluator": "ga4gh_v36_stratification",
        "query_vcf": str(q_p),
        "truth_vcf": str(t_p),
        "eval_bed": str(bed_p),
        "total_eval_bases": total_eval_bases,
        "strata_evaluated": sorted(strata.keys()),
        "strata": strata,
    }


_BND_MATE_RE = re.compile(r"[\[\]]([^\[\]:]+):(\d+)[\[\]]")


def _parse_bnd_mate(alt: str) -> tuple[str, int] | None:
    """Parse breakend mate `(chrom, pos1)` from VCF breakend ALT notation (e.g. `N[chr14:58750000[`)."""
    m = _BND_MATE_RE.search(alt)
    if m is None:
        return None
    try:
        return m.group(1), int(m.group(2))
    except ValueError:
        return None


def _pos0_in_bed_entry(pos1: int, entry: tuple[list[int], list[int]]) -> bool:
    starts, ends = entry
    p0 = pos1 - 1
    idx = bisect_left(starts, p0 + 1) - 1
    return idx >= 0 and p0 < ends[idx]


def _span_overlaps_bed_entry(start1: int, end1: int, entry: tuple[list[int], list[int]]) -> bool:
    starts, ends = entry
    s0 = max(0, start1 - 1)
    e0 = max(s0 + 1, end1)
    idx = bisect_left(starts, e0) - 1
    return idx >= 0 and ends[idx] > s0


def _extract_sv_bnd_records(
    vcf_path: Path,
    *,
    require_pass: bool = False,
    require_somatic: bool = False,
    sizemin: int = 50,
    allowed_contigs: Sequence[str] | None = None,
) -> list[dict[str, Any]]:
    """Extract normalized SV (`>=sizemin` or symbolic) and BND records from a VCF/VCF.GZ."""
    if not vcf_path.is_file():
        return []
    allowed = set(allowed_contigs) if allowed_contigs else None
    out: list[dict[str, Any]] = []
    with _open_text_maybe_gz(vcf_path) as fh:
        for raw in fh:
            if not raw or raw.startswith("#"):
                continue
            cols = raw.rstrip("\r\n").split("\t")
            if len(cols) < 8:
                continue
            filt = cols[6]
            if require_pass and filt not in ("PASS", "."):
                continue
            chrom = cols[0]
            if allowed is not None and chrom not in allowed:
                continue
            try:
                pos1 = int(cols[1])
            except ValueError:
                continue
            ref = cols[3]
            alt = cols[4].split(",", 1)[0]
            info_map = _parse_info_map(cols[7])
            status = info_map.get("STATUS")
            if require_somatic and status not in SOMATIC_PASS_STATUSES:
                continue
            svtype_raw = info_map.get("SVTYPE")
            svtype = str(svtype_raw).upper() if isinstance(svtype_raw, str) else ""
            mate = _parse_bnd_mate(alt)
            is_bnd = svtype == "BND" or mate is not None
            svlen = _sv_record_size_bp(pos1, ref, alt, info_map) if not is_bnd else 0
            if not is_bnd and not (alt.startswith("<") or svlen >= int(sizemin)):
                continue
            end_raw = _safe_int(info_map.get("END"))
            end1 = max(pos1, end_raw if end_raw is not None else (pos1 + max(0, len(ref) - 1)))
            if not svtype:
                if is_bnd:
                    svtype = "BND"
                elif alt.startswith("<") and alt.endswith(">"):
                    svtype = alt[1:-1].split(":", 1)[0].upper()
                else:
                    svtype = "INS" if len(alt) > len(ref) else "DEL"
            out.append(
                {
                    "chrom": chrom,
                    "pos": pos1,
                    "end": end1,
                    "svtype": svtype,
                    "is_bnd": is_bnd,
                    "mate_chrom": mate[0] if mate is not None else None,
                    "mate_pos": mate[1] if mate is not None else None,
                    "svlen": svlen,
                    "filter": filt,
                    "somatic_status": status if isinstance(status, str) else None,
                }
            )
    return out


def _sv_prf(tp: int, fp: int, fn: int) -> dict[str, Any]:
    prec = float(tp) / float(tp + fp) if (tp + fp) > 0 else 0.0
    rec = float(tp) / float(tp + fn) if (tp + fn) > 0 else 0.0
    f1 = (2.0 * prec * rec / (prec + rec)) if (prec + rec) > 0.0 else 0.0
    return {"tp": tp, "fp": fp, "fn": fn, "precision": prec, "recall": rec, "f1": f1}


def evaluate_sv_bnd_stratifications(
    query_vcf: Path | str,
    strat_beds: Mapping[str, Path | str],
    *,
    truth_vcf: Path | str | None = None,
    ref_fa: Path | str | None = None,
    paired_somatic: bool = False,
    pass_only: bool = True,
    sizemin: int = 50,
    tol_bp: int = 500,
    gc_window_bp: int = 100,
    allowed_contigs: Sequence[str] | None = None,
) -> dict[str, Any]:
    """
    Stratify SV (`non_bnd`) and breakend (`bnd`) calls and optional truth concordance
    across genomic-context tracks (GA4GH v3.6, UCSC RepeatMasker classes, ENCODE blacklist)
    plus FASTA-computed local GC extremes (`<25%` / `>65%`), explicitly tracking asymmetric
    `1-anchor -> partner_in` BNDs and BNDs anchored on truth non-BND SVs (MEI shadow BNDs).
    """
    q_p = Path(query_vcf)
    if not q_p.is_file():
        raise FileNotFoundError(f"Missing query_vcf: {q_p}")
    t_p = Path(truth_vcf) if truth_vcf is not None else None
    if t_p is not None and not t_p.is_file():
        raise FileNotFoundError(f"Missing truth_vcf: {t_p}")

    tol = max(0, int(tol_bp))
    q_recs = _extract_sv_bnd_records(
        q_p,
        require_pass=pass_only,
        require_somatic=paired_somatic,
        sizemin=sizemin,
        allowed_contigs=allowed_contigs,
    )
    q_bnds = [r for r in q_recs if r["is_bnd"]]
    q_non_bnds = [r for r in q_recs if not r["is_bnd"]]

    t_bnds: list[dict[str, Any]] = []
    t_non_bnds: list[dict[str, Any]] = []
    q_bnd_tp = [False] * len(q_bnds)
    t_bnd_tp = [False] * 0
    q_nb_tp = [False] * len(q_non_bnds)
    t_nb_tp = [False] * 0
    q_bnd_on_nb_truth = 0

    def _near_pt(c1: str, p1: int, c2: str | None, p2: int | None) -> bool:
        return c2 is not None and p2 is not None and c1 == c2 and abs(p1 - p2) <= tol

    if t_p is not None:
        t_recs = _extract_sv_bnd_records(
            t_p,
            require_pass=False,
            require_somatic=False,
            sizemin=sizemin,
            allowed_contigs=allowed_contigs,
        )
        t_bnds = [r for r in t_recs if r["is_bnd"]]
        t_non_bnds = [r for r in t_recs if not r["is_bnd"]]
        t_bnd_tp = [False] * len(t_bnds)
        t_nb_tp = [False] * len(t_non_bnds)

        t_bnd_by_chrom: dict[str, list[tuple[int, dict[str, Any]]]] = {}
        for ti, tr in enumerate(t_bnds):
            t_bnd_by_chrom.setdefault(tr["chrom"], []).append((ti, tr))
            if tr["mate_chrom"] is not None and tr["mate_chrom"] != tr["chrom"]:
                t_bnd_by_chrom.setdefault(tr["mate_chrom"], []).append((ti, tr))

        t_nb_by_chrom: dict[str, list[tuple[int, dict[str, Any]]]] = {}
        for ti, tr in enumerate(t_non_bnds):
            t_nb_by_chrom.setdefault(tr["chrom"], []).append((ti, tr))

        for qi, qr in enumerate(q_bnds):
            cands = t_bnd_by_chrom.get(qr["chrom"], [])
            if qr["mate_chrom"] is not None and qr["mate_chrom"] != qr["chrom"]:
                cands = cands + t_bnd_by_chrom.get(qr["mate_chrom"], [])
            for ti, tr in cands:
                fwd = _near_pt(qr["chrom"], qr["pos"], tr["chrom"], tr["pos"]) and _near_pt(
                    qr["mate_chrom"] or "", qr["mate_pos"] or -10**9, tr["mate_chrom"], tr["mate_pos"]
                )
                rev = _near_pt(qr["chrom"], qr["pos"], tr["mate_chrom"], tr["mate_pos"]) and _near_pt(
                    qr["mate_chrom"] or "", qr["mate_pos"] or -10**9, tr["chrom"], tr["pos"]
                )
                # Also match single-end BND truth records without parsed mate coordinates
                single = (
                    (qr["mate_chrom"] is None or tr["mate_chrom"] is None)
                    and (
                        _near_pt(qr["chrom"], qr["pos"], tr["chrom"], tr["pos"])
                        or _near_pt(qr["chrom"], qr["pos"], tr["mate_chrom"], tr["mate_pos"])
                    )
                )
                if fwd or rev or single:
                    q_bnd_tp[qi] = True
                    t_bnd_tp[ti] = True

            # Check if query BND anchor or mate hits within +/- tol_bp of a truth non-BND SV
            anchored_nb = False
            for _ti, tr in t_nb_by_chrom.get(qr["chrom"], []):
                if _near_pt(qr["chrom"], qr["pos"], tr["chrom"], tr["pos"]) or _near_pt(
                    qr["chrom"], qr["pos"], tr["chrom"], tr["end"]
                ):
                    anchored_nb = True
                    break
            if not anchored_nb and qr["mate_chrom"] is not None and qr["mate_pos"] is not None:
                for _ti, tr in t_nb_by_chrom.get(qr["mate_chrom"], []):
                    if _near_pt(qr["mate_chrom"], qr["mate_pos"], tr["chrom"], tr["pos"]) or _near_pt(
                        qr["mate_chrom"], qr["mate_pos"], tr["chrom"], tr["end"]
                    ):
                        anchored_nb = True
                        break
            if anchored_nb:
                q_bnd_on_nb_truth += 1

        for qi, qr in enumerate(q_non_bnds):
            for ti, tr in t_nb_by_chrom.get(qr["chrom"], []):
                if abs(qr["pos"] - tr["pos"]) <= tol or abs(qr["end"] - tr["end"]) <= tol:
                    q_nb_tp[qi] = True
                    t_nb_tp[ti] = True

    all_block: dict[str, Any] = {
        "query_bnd": len(q_bnds),
        "query_non_bnd": len(q_non_bnds),
    }
    if t_p is not None:
        all_block["truth_bnd"] = len(t_bnds)
        all_block["truth_non_bnd"] = len(t_non_bnds)
        all_block["query_bnd_anchored_on_non_bnd_truth"] = q_bnd_on_nb_truth
        all_block["bnd_metrics"] = _sv_prf(
            sum(q_bnd_tp), len(q_bnds) - sum(q_bnd_tp), len(t_bnds) - sum(t_bnd_tp)
        )
        all_block["non_bnd_metrics"] = _sv_prf(
            sum(q_nb_tp), len(q_non_bnds) - sum(q_nb_tp), len(t_non_bnds) - sum(t_nb_tp)
        )

    def _score_membership(
        q_bnd_flags: list[tuple[bool, bool]],
        q_nb_flags: list[bool],
        t_bnd_flags: list[bool],
        t_nb_flags: list[bool],
        q_nb_bp_flags: list[bool] | None = None,
        t_nb_bp_flags: list[bool] | None = None,
    ) -> dict[str, Any]:
        anchor_in = sum(1 for a, _ in q_bnd_flags if a)
        partner_in = sum(1 for _, p in q_bnd_flags if p)
        either_in = sum(1 for a, p in q_bnd_flags if a or p)
        both_in = sum(1 for a, p in q_bnd_flags if a and p)
        asym_partner = sum(1 for a, p in q_bnd_flags if (not a) and p)
        nb_in = sum(1 for x in q_nb_flags if x)
        nb_bp_in = sum(1 for x in (q_nb_bp_flags if q_nb_bp_flags is not None else q_nb_flags) if x)
        entry: dict[str, Any] = {
            "query_bnd_anchor_in": anchor_in,
            "query_bnd_partner_in": partner_in,
            "query_bnd_either_end_in": either_in,
            "query_bnd_both_ends_in": both_in,
            "asymmetric_unique_anchor_partner_in": asym_partner,
            "query_bnd_either_frac": (float(either_in) / float(len(q_bnds))) if q_bnds else 0.0,
            "query_non_bnd_in": nb_in,
            "query_non_bnd_frac": (float(nb_in) / float(len(q_non_bnds))) if q_non_bnds else 0.0,
            "query_non_bnd_breakpoint_in": nb_bp_in,
        }
        if t_p is not None:
            t_b_in = sum(1 for x in t_bnd_flags if x)
            t_nb_in = sum(1 for x in t_nb_flags if x)
            t_nb_bp_in = sum(1 for x in (t_nb_bp_flags if t_nb_bp_flags is not None else t_nb_flags) if x)
            q_b_tp_in = sum(1 for i, (a, p) in enumerate(q_bnd_flags) if (a or p) and q_bnd_tp[i])
            q_b_fp_in = sum(1 for i, (a, p) in enumerate(q_bnd_flags) if (a or p) and not q_bnd_tp[i])
            t_b_fn_in = sum(1 for i, x in enumerate(t_bnd_flags) if x and not t_bnd_tp[i])
            q_nb_tp_in = sum(1 for i, x in enumerate(q_nb_flags) if x and q_nb_tp[i])
            q_nb_fp_in = sum(1 for i, x in enumerate(q_nb_flags) if x and not q_nb_tp[i])
            t_nb_fn_in = sum(1 for i, x in enumerate(t_nb_flags) if x and not t_nb_tp[i])
            total_b_fp = len(q_bnds) - sum(q_bnd_tp)
            total_nb_fp = len(q_non_bnds) - sum(q_nb_tp)
            entry["truth_bnd_in_stratum"] = t_b_in
            entry["truth_bnd_frac"] = (float(t_b_in) / float(len(t_bnds))) if t_bnds else 0.0
            entry["truth_non_bnd_in_stratum"] = t_nb_in
            entry["truth_non_bnd_frac"] = (float(t_nb_in) / float(len(t_non_bnds))) if t_non_bnds else 0.0
            entry["truth_non_bnd_breakpoint_in"] = t_nb_bp_in
            entry["truth_non_bnd_breakpoint_frac"] = (float(t_nb_bp_in) / float(len(t_non_bnds))) if t_non_bnds else 0.0
            entry["query_bnd_fp_in_stratum"] = q_b_fp_in
            entry["query_bnd_fp_frac"] = (float(q_b_fp_in) / float(total_b_fp)) if total_b_fp > 0 else 0.0
            entry["query_non_bnd_fp_in_stratum"] = q_nb_fp_in
            entry["query_non_bnd_fp_frac"] = (float(q_nb_fp_in) / float(total_nb_fp)) if total_nb_fp > 0 else 0.0
            entry["bnd_metrics"] = _sv_prf(q_b_tp_in, q_b_fp_in, t_b_fn_in)
            entry["non_bnd_metrics"] = _sv_prf(q_nb_tp_in, q_nb_fp_in, t_nb_fn_in)
        return entry

    strata: dict[str, dict[str, Any]] = {}
    for strat_name, s_path_raw in sorted(strat_beds.items()):
        s_p = Path(s_path_raw)
        if not s_p.is_file():
            continue
        s_idx = _build_bed_index(_parse_bed_maybe_gz(s_p))

        def _pt_in(c: str | None, p: int | None) -> bool:
            if c is None or p is None:
                return False
            e = s_idx.get(c)
            return e is not None and _pos0_in_bed_entry(p, e)

        def _span_in(c: str, s1: int, e1: int) -> bool:
            e = s_idx.get(c)
            return e is not None and _span_overlaps_bed_entry(s1, e1, e)

        qb_flags = [(_pt_in(r["chrom"], r["pos"]), _pt_in(r["mate_chrom"], r["mate_pos"])) for r in q_bnds]
        qnb_flags = [_span_in(r["chrom"], r["pos"], r["end"]) for r in q_non_bnds]
        qnb_bp_flags = [_pt_in(r["chrom"], r["pos"]) or _pt_in(r["chrom"], r["end"]) for r in q_non_bnds]
        tb_flags = [_pt_in(r["chrom"], r["pos"]) or _pt_in(r["mate_chrom"], r["mate_pos"]) for r in t_bnds]
        tnb_flags = [_span_in(r["chrom"], r["pos"], r["end"]) for r in t_non_bnds]
        tnb_bp_flags = [_pt_in(r["chrom"], r["pos"]) or _pt_in(r["chrom"], r["end"]) for r in t_non_bnds]
        strata[strat_name] = _score_membership(qb_flags, qnb_flags, tb_flags, tnb_flags, qnb_bp_flags, tnb_bp_flags)

    if ref_fa is not None and Path(ref_fa).is_file():
        ref_p = Path(ref_fa)
        fai_map = _read_fai_map(ref_p)
        if fai_map:
            gc_cache: dict[tuple[str, int], float | None] = {}
            with open(ref_p, "rb") as fa_fh:
                def _get_gc(c: str | None, p: int | None) -> float | None:
                    if c is None or p is None:
                        return None
                    key = (c, p)
                    if key not in gc_cache:
                        gc_cache[key] = _fetch_window_gc(fa_fh, fai_map, c, p, int(gc_window_bp))
                    return gc_cache[key]

                qb_gc = [(_get_gc(r["chrom"], r["pos"]), _get_gc(r["mate_chrom"], r["mate_pos"])) for r in q_bnds]
                qnb_gc = [_get_gc(r["chrom"], r["pos"]) for r in q_non_bnds]
                tb_gc = [(_get_gc(r["chrom"], r["pos"]), _get_gc(r["mate_chrom"], r["mate_pos"])) for r in t_bnds]
                tnb_gc = [_get_gc(r["chrom"], r["pos"]) for r in t_non_bnds]

            for label, pred in (
                ("GC_Extreme_Low_lt25", lambda g: g is not None and g < 0.25),
                ("GC_Extreme_High_gt65", lambda g: g is not None and g > 0.65),
            ):
                qb_flags = [(pred(ga), pred(gp)) for ga, gp in qb_gc]
                qnb_flags = [pred(g) for g in qnb_gc]
                tb_flags = [pred(ga) or pred(gp) for ga, gp in tb_gc]
                tnb_flags = [pred(g) for g in tnb_gc]
                strata[label] = _score_membership(qb_flags, qnb_flags, tb_flags, tnb_flags)

    return {
        "evaluator": "sv_bnd_genomic_stratification",
        "query_vcf": str(q_p),
        "truth_vcf": str(t_p) if t_p is not None else None,
        "paired_somatic": bool(paired_somatic),
        "pass_only": bool(pass_only),
        "sizemin": int(sizemin),
        "tol_bp": tol,
        "gc_window_bp": int(gc_window_bp),
        "all": all_block,
        "strata_evaluated": sorted(strata.keys()),
        "strata": strata,
    }


# ---------------------------------------------------------------------------
# 4. Specialized Modality Concordance Scorers (C10, C09/HPC-7, C08-D3, HPC-5)
# ---------------------------------------------------------------------------


def _parse_vardict_splice_tsv(splice_tsv: Path) -> dict[tuple[str, int, int], int]:
    """Parse VarDictRust `-i` `.splice.tsv` (`sample\\tchrom\\tstart-end\\tcount`)."""
    out: dict[tuple[str, int, int], int] = {}
    with _open_text_maybe_gz(splice_tsv) as fh:
        for raw in fh:
            ln = raw.strip()
            if not ln or ln.startswith("#"):
                continue
            cols = ln.split("\t")
            if len(cols) < 4 or "-" not in cols[2]:
                continue
            chrom = cols[1].strip()
            s_str, e_str = cols[2].split("-", 1)
            try:
                st, en, cnt = int(s_str), int(e_str), int(float(cols[3]))
            except ValueError:
                continue
            if en > st and cnt > 0:
                key = (chrom, st, en)
                out[key] = out.get(key, 0) + cnt
    return out


def _parse_truth_junctions(truth_source: Path | str | Sequence[Mapping[str, Any]]) -> dict[tuple[str, int, int], int]:
    """Parse STAR `SJ.out.tab` (9 cols), BED/TSV (`chrom start end [count]`), or structured rows."""
    out: dict[tuple[str, int, int], int] = {}
    if not isinstance(truth_source, (str, Path)):
        for row in truth_source:
            c = str(row["chrom"]).strip()
            st = int(row["start"])
            en = int(row["end"])
            cnt = int(row.get("count", 1))
            if en > st and cnt > 0:
                out[(c, st, en)] = out.get((c, st, en), 0) + cnt
        return out

    p = Path(truth_source)
    if not p.is_file():
        raise FileNotFoundError(f"Truth splice junctions file not found: {p}")
    with _open_text_maybe_gz(p) as fh:
        for raw in fh:
            ln = raw.strip()
            if not ln or ln.startswith("#"):
                continue
            cols = ln.split("\t")
            if len(cols) < 3:
                continue
            chrom = cols[0].strip()
            try:
                st, en = int(cols[1]), int(cols[2])
            except ValueError:
                continue
            # STAR SJ.out.tab has 9 cols (col 7 = uniquely mapping reads); 4-col TSV has count in col 3
            if len(cols) >= 9 and cols[6].isdigit():
                cnt = int(cols[6])
            elif len(cols) >= 4 and cols[3].isdigit():
                cnt = int(cols[3])
            else:
                cnt = 1
            if en > st and cnt > 0:
                out[(chrom, st, en)] = out.get((chrom, st, en), 0) + cnt
    return out


def score_splice_junctions(
    splice_tsv: Path | str,
    truth_junctions: Path | str | Sequence[Mapping[str, Any]],
    *,
    fuzzy_bp: int = 2,
    min_reads: int = 1,
    met_ex14_coords: Mapping[str, Any] = DEFAULT_MET_EX14_GRCH38,
) -> dict[str, Any]:
    """
    Score VarDictRust `-i` `.splice.tsv` against STAR `SJ.out.tab` / Iso-Seq truth junctions
    (exact and `+/- fuzzy_bp` matching, log10-count correlation) plus MET exon 14 skipping PSI.
    """
    q_p = Path(splice_tsv)
    if not q_p.is_file():
        raise FileNotFoundError(f"VarDictRust splice TSV not found: {q_p}")
    q_raw = _parse_vardict_splice_tsv(q_p)
    t_raw = _parse_truth_junctions(truth_junctions)

    q_filt = {k: v for k, v in q_raw.items() if v >= int(min_reads)}
    t_filt = {k: v for k, v in t_raw.items() if v >= int(min_reads)}

    exact_tp = len(set(q_filt) & set(t_filt))
    exact_fp = len(set(q_filt) - set(t_filt))
    exact_fn = len(set(t_filt) - set(q_filt))

    # Fuzzy matching (+/- fuzzy_bp on both splice donor & acceptor)
    t_by_chr: dict[str, list[tuple[int, int, int]]] = {}
    for (c, st, en), cnt in t_filt.items():
        t_by_chr.setdefault(c, []).append((st, en, cnt))
    for lst in t_by_chr.values():
        lst.sort()

    matched_t: set[tuple[str, int, int]] = set()
    matched_q_counts: list[float] = []
    matched_t_counts: list[float] = []
    fuzzy_tp = 0
    tol = max(0, int(fuzzy_bp))
    for (c, qs, qe), qcnt in sorted(q_filt.items()):
        best: tuple[int, tuple[int, int, int]] | None = None
        for ts, te, tcnt in t_by_chr.get(c, ()):
            if (c, ts, te) in matched_t:
                continue
            d = abs(qs - ts) + abs(qe - te)
            if abs(qs - ts) <= tol and abs(qe - te) <= tol:
                if best is None or d < best[0]:
                    best = (d, (ts, te, tcnt))
        if best is not None:
            ts, te, tcnt = best[1]
            matched_t.add((c, ts, te))
            fuzzy_tp += 1
            matched_q_counts.append(math.log10(float(qcnt) + 1.0))
            matched_t_counts.append(math.log10(float(tcnt) + 1.0))

    fuzzy_fp = len(q_filt) - fuzzy_tp
    fuzzy_fn = len(t_filt) - fuzzy_tp

    def _prf(tp: int, fp: int, fn: int) -> dict[str, float]:
        p = float(tp) / float(tp + fp) if (tp + fp) > 0 else 0.0
        r = float(tp) / float(tp + fn) if (tp + fn) > 0 else 0.0
        f1 = (2.0 * p * r / (p + r)) if (p + r) > 0.0 else 0.0
        return {"tp": tp, "fp": fp, "fn": fn, "precision": p, "recall": r, "f1": f1}

    log_pr, log_sr = _safe_pearson_spearman(matched_q_counts, matched_t_counts)

    # MET exon 14 skipping PSI
    m_chr = str(met_ex14_coords.get("chrom", "chr7"))
    m_tol = int(met_ex14_coords.get("tol_bp", 5))
    skip_s, skip_e = met_ex14_coords["skip_intron"]
    c13_s, c13_e = met_ex14_coords["canon_intron13"]
    c14_s, c14_e = met_ex14_coords["canon_intron14"]

    def _sum_near(jmap: Mapping[tuple[str, int, int], int], ts: int, te: int) -> int:
        return sum(
            cnt
            for (c, s, e), cnt in jmap.items()
            if c == m_chr and abs(s - ts) <= m_tol and abs(e - te) <= m_tol
        )

    skip_reads = _sum_near(q_raw, skip_s, skip_e)
    canon13_reads = _sum_near(q_raw, c13_s, c13_e)
    canon14_reads = _sum_near(q_raw, c14_s, c14_e)
    canon_avg = 0.5 * float(canon13_reads + canon14_reads)
    met_ex14_psi = (
        float(skip_reads) / (float(skip_reads) + canon_avg)
        if (float(skip_reads) + canon_avg) > 0.0
        else None
    )

    return {
        "modality": "rna_splice_junctions",
        "query_junctions": len(q_filt),
        "truth_junctions": len(t_filt),
        "exact": _prf(exact_tp, exact_fp, exact_fn),
        "fuzzy": {"tol_bp": tol, **_prf(fuzzy_tp, fuzzy_fp, fuzzy_fn)},
        "log10_count_pearson_r": log_pr,
        "log10_count_spearman_rho": log_sr,
        "met_ex14": {
            "skip_reads": skip_reads,
            "canon_intron13_reads": canon13_reads,
            "canon_intron14_reads": canon14_reads,
            "psi_skipping": met_ex14_psi,
        },
    }


def _parse_crispresso_quant(crispresso_path: Path) -> dict[str, Any]:
    """Parse CRISPResso2 `CRISPResso_quantification_of_editing_frequency.txt` (file or output dir)."""
    qfile = crispresso_path
    if crispresso_path.is_dir():
        hits = sorted(crispresso_path.rglob("CRISPResso_quantification_of_editing_frequency.txt"))
        if not hits:
            raise FileNotFoundError(
                f"CRISPResso_quantification_of_editing_frequency.txt not found under {crispresso_path}"
            )
        qfile = hits[0]
    with open(qfile, "r", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    if not rows:
        raise ValueError(f"Empty CRISPResso quantification file: {qfile}")
    r0 = rows[0]
    reads_aligned = _safe_float(r0.get("Reads_aligned", r0.get("Reads_aligned_all_amplicons"))) or 0.0
    mod_pct = _safe_float(r0.get("Modified%"))
    if mod_pct is None:
        mod_n = _safe_float(r0.get("Modified")) or 0.0
        mod_pct = (100.0 * mod_n / reads_aligned) if reads_aligned > 0 else 0.0
    ins_n = _safe_float(r0.get("Insertions")) or 0.0
    del_n = _safe_float(r0.get("Deletions")) or 0.0
    sub_n = _safe_float(r0.get("Substitutions")) or 0.0
    return {
        "source_file": str(qfile),
        "reads_aligned": reads_aligned,
        "editing_pct": float(mod_pct),
        "insertions_pct": (100.0 * ins_n / reads_aligned) if reads_aligned > 0 else 0.0,
        "deletions_pct": (100.0 * del_n / reads_aligned) if reads_aligned > 0 else 0.0,
        "substitutions_pct": (100.0 * sub_n / reads_aligned) if reads_aligned > 0 else 0.0,
    }


def score_crispr_vs_crispresso(
    vardict_vcf: Path | str,
    crispresso_path: Path | str,
    *,
    cut_site: int | None = None,
    flank: int = 50,
    concordance_tol_pct: float = 5.0,
) -> dict[str, Any]:
    """
    Score VarDictRust CRISPR calling (`-J` / `-j`) editing % and del/ins/snv profile against
    `CRISPResso2` quantification (`C09-D1..D4`, `HPC-7`).
    """
    vcf_p = Path(vardict_vcf)
    cr_p = Path(crispresso_path)
    if not vcf_p.is_file():
        raise FileNotFoundError(f"VarDictRust CRISPR VCF not found: {vcf_p}")
    if not cr_p.exists():
        raise FileNotFoundError(f"CRISPResso2 output not found: {cr_p}")

    cr = _parse_crispresso_quant(cr_p)
    del_af = 0.0
    ins_af = 0.0
    sub_af = 0.0
    n_pass = 0
    with _open_text_maybe_gz(vcf_p) as fh:
        for raw in fh:
            if not raw or raw.startswith("#"):
                continue
            cols = raw.rstrip("\r\n").split("\t")
            if len(cols) < 8 or cols[6] != "PASS":
                continue
            pos1 = int(cols[1])
            if cut_site is not None and abs(pos1 - int(cut_site)) > int(flank):
                continue
            info_map = _parse_info_map(cols[7])
            fkeys = cols[8].split(":") if len(cols) >= 9 else []
            svals = cols[9].split(":") if len(cols) >= 10 else []
            af = _safe_float(svals[fkeys.index("AF")]) if ("AF" in fkeys and fkeys.index("AF") < len(svals)) else None
            if af is None:
                af = _safe_float(info_map.get("AF")) or 0.0
            ref = cols[3].strip().upper()
            alt = cols[4].split(",", 1)[0].strip().upper()
            n_pass += 1
            if len(alt) > len(ref):
                ins_af += af
            elif len(alt) < len(ref):
                del_af += af
            else:
                sub_af += af

    vd_del_pct = min(100.0, del_af * 100.0)
    vd_ins_pct = min(100.0, ins_af * 100.0)
    vd_sub_pct = min(100.0, sub_af * 100.0)
    vd_edit_pct = min(100.0, (del_af + ins_af + sub_af) * 100.0)

    v_vec = np.array([vd_del_pct, vd_ins_pct, vd_sub_pct], dtype=np.float64)
    c_vec = np.array([cr["deletions_pct"], cr["insertions_pct"], cr["substitutions_pct"]], dtype=np.float64)
    denom = float(np.linalg.norm(v_vec) * np.linalg.norm(c_vec))
    cos_sim = float(np.dot(v_vec, c_vec) / denom) if denom > 0.0 else (1.0 if (vd_edit_pct == 0.0 and cr["editing_pct"] == 0.0) else 0.0)
    abs_diff = abs(vd_edit_pct - cr["editing_pct"])

    return {
        "modality": "crispr_vs_crispresso2",
        "vardict_pass_variants_in_window": n_pass,
        "vardict_editing_pct": vd_edit_pct,
        "vardict_deletions_pct": vd_del_pct,
        "vardict_insertions_pct": vd_ins_pct,
        "vardict_substitutions_pct": vd_sub_pct,
        "crispresso_editing_pct": cr["editing_pct"],
        "crispresso_deletions_pct": cr["deletions_pct"],
        "crispresso_insertions_pct": cr["insertions_pct"],
        "crispresso_substitutions_pct": cr["substitutions_pct"],
        "abs_diff_editing_pct": abs_diff,
        "profile_cosine_similarity": cos_sim,
        "concordant_within_tol": bool(abs_diff <= float(concordance_tol_pct)),
    }


def _extract_flt3_itd_calls_from_vcf(
    vcf_path: Path,
    *,
    flt3_chrom: str = "chr13",
    flt3_start: int = 28033800,
    flt3_end: int = 28034500,
    min_itd_bp: int = 3,
    require_pass: bool = True,
) -> list[dict[str, Any]]:
    calls: list[dict[str, Any]] = []
    if not vcf_path.is_file():
        return calls
    alt_chr = flt3_chrom[3:] if flt3_chrom.startswith("chr") else f"chr{flt3_chrom}"
    with _open_text_maybe_gz(vcf_path) as fh:
        for raw in fh:
            if not raw or raw.startswith("#"):
                continue
            cols = raw.rstrip("\r\n").split("\t")
            if len(cols) < 8:
                continue
            if require_pass and cols[6] != "PASS":
                continue
            if cols[0] not in (flt3_chrom, alt_chr):
                continue
            pos1 = int(cols[1])
            if not (flt3_start <= pos1 <= flt3_end):
                continue
            info_map = _parse_info_map(cols[7])
            ref = cols[3].upper()
            alt = cols[4].split(",", 1)[0].upper()
            if alt.startswith("<DUP") or alt.startswith("<INS"):
                itd_len = _sv_record_size_bp(pos1, ref, alt, info_map)
            else:
                itd_len = len(alt) - len(ref)
            if itd_len < int(min_itd_bp):
                continue
            fkeys = cols[8].split(":") if len(cols) >= 9 else []
            svals = cols[9].split(":") if len(cols) >= 10 else []
            vaf = _safe_float(svals[fkeys.index("AF")]) if ("AF" in fkeys and fkeys.index("AF") < len(svals)) else None
            if vaf is None:
                vaf = _safe_float(info_map.get("AF"))
            ar = (vaf / (1.0 - vaf)) if (vaf is not None and 0.0 <= vaf < 1.0) else None
            calls.append({"chrom": cols[0], "pos": pos1, "itd_len_bp": int(itd_len), "vaf": vaf, "ar": ar})
    return calls


def _load_genescan_flt3_truth(csv_path: Path, sample_srr: str) -> list[dict[str, Any]]:
    """Load expected FLT3-ITD `(itd_len_bp, ar)` rows for `sample_srr` from `genescan_sra_corrected.csv`."""
    rows: list[dict[str, Any]] = []
    if not csv_path.is_file():
        return rows
    with open(csv_path, "r", encoding="utf-8") as fh:
        for raw in fh:
            ln = raw.strip()
            if not ln or ln.startswith("#"):
                continue
            cols = re.split(r"[\t,]+", ln)
            if len(cols) < 3:
                continue
            if cols[0].strip() != sample_srr:
                continue
            length_i = _safe_int(cols[1])
            ar_f = _safe_float(cols[2])
            if length_i is not None and length_i > 0:
                rows.append({"itd_len_bp": int(length_i), "ar": ar_f})
    return rows


def score_flt3_itd_vs_filt3r(
    vardict_vcf: Path | str,
    *,
    filt3r_vcf: Path | str | None = None,
    genescan_truth_csv: Path | str | None = None,
    sample_srr: str | None = None,
    len_tol_bp: int = 3,
) -> dict[str, Any]:
    """
    Score `C08-D3` AML FLT3-ITD detection concordance between VarDictRust, `FiLT3r`, and
    staged `genescan_sra_corrected.csv` orthogonal capillary-electrophoresis truth.
    """
    vd_p = Path(vardict_vcf)
    if not vd_p.is_file():
        raise FileNotFoundError(f"VarDictRust VCF not found: {vd_p}")
    vd_calls = _extract_flt3_itd_calls_from_vcf(vd_p, require_pass=True)
    f3_calls = (
        _extract_flt3_itd_calls_from_vcf(Path(filt3r_vcf), require_pass=False)
        if (filt3r_vcf is not None and Path(filt3r_vcf).is_file())
        else []
    )
    gs_truth = (
        _load_genescan_flt3_truth(Path(genescan_truth_csv), str(sample_srr))
        if (genescan_truth_csv is not None and sample_srr)
        else []
    )

    def _matches(a_lens: Sequence[int], b_lens: Sequence[int]) -> int:
        used: set[int] = set()
        hits = 0
        for al in a_lens:
            for j, bl in enumerate(b_lens):
                if j not in used and abs(al - bl) <= int(len_tol_bp):
                    used.add(j)
                    hits += 1
                    break
        return hits

    vd_lens = [c["itd_len_bp"] for c in vd_calls]
    f3_lens = [c["itd_len_bp"] for c in f3_calls]
    gs_lens = [c["itd_len_bp"] for c in gs_truth]

    vd_detected = len(vd_calls) > 0
    f3_detected = len(f3_calls) > 0
    gs_detected = len(gs_truth) > 0

    vd_max_ar = max((c["ar"] for c in vd_calls if c["ar"] is not None), default=None)
    gs_max_ar = max((c["ar"] for c in gs_truth if c["ar"] is not None), default=None)
    ar_abs_err = abs(vd_max_ar - gs_max_ar) if (vd_max_ar is not None and gs_max_ar is not None) else None

    return {
        "modality": "flt3_itd_vs_filt3r_genescan",
        "sample_srr": sample_srr,
        "len_tol_bp": int(len_tol_bp),
        "vardict_detected": vd_detected,
        "filt3r_detected": f3_detected,
        "genescan_truth_detected": gs_detected if genescan_truth_csv is not None else None,
        "vardict_itd_lengths": vd_lens,
        "filt3r_itd_lengths": f3_lens,
        "genescan_truth_lengths": gs_lens,
        "vardict_vs_filt3r_matched_n": _matches(vd_lens, f3_lens),
        "vardict_vs_genescan_matched_n": _matches(vd_lens, gs_lens),
        "vardict_vs_filt3r_status_concordant": (vd_detected == f3_detected) if filt3r_vcf is not None else None,
        "vardict_vs_genescan_status_concordant": (vd_detected == gs_detected) if genescan_truth_csv is not None else None,
        "vardict_max_ar": vd_max_ar,
        "genescan_max_ar": gs_max_ar,
        "ar_abs_error": ar_abs_err,
    }


def score_msi_vs_msisensor(
    vardict_vcf: Path | str,
    msisensor_output_path: Path | str,
    *,
    homopolymer_bed: Path | str | None = None,
    eval_bed: Path | str | None = None,
    msi_high_pct_threshold: float = 10.0,
    vardict_hp_indel_mb_threshold: float = 20.0,
    expected_msi_status: str | None = None,
    somatic_only_if_paired: bool = True,
) -> dict[str, Any]:
    """
    Score `HPC-5` MSI concordance comparing VarDictRust PASS homopolymer-indel burden
    (indels/Mb) against `msisensor-pro` `%` somatic unstable microsatellite sites.

    When `somatic_only_if_paired=True` (default) and a PASS indel record carries INFO
    `STATUS=` (paired tumor/normal VarDict VCF), only somatic calls in
    `SOMATIC_PASS_STATUSES` (`StrongSomatic`, `LikelySomatic`) are counted so germline
    and LOH PASS indels do not inflate the MSI burden. Unpaired VCFs without `STATUS=`
    continue counting all PASS indels.
    """
    vcf_p = Path(vardict_vcf)
    msi_p = Path(msisensor_output_path)
    if not vcf_p.is_file():
        raise FileNotFoundError(f"VarDictRust VCF not found: {vcf_p}")
    if not msi_p.is_file():
        raise FileNotFoundError(f"msisensor-pro summary output not found: {msi_p}")

    # Parse msisensor-pro summary table (header + 1 data row: Total_Number_of_Sites, Number_of_Somatic_Sites, %)
    lines = [ln.strip() for ln in msi_p.read_text(encoding="utf-8").splitlines() if ln.strip()]
    if len(lines) < 2:
        raise ValueError(f"Malformed msisensor-pro output (<2 lines): {msi_p}")
    vals = lines[1].split("\t")
    if len(vals) < 3:
        vals = lines[1].split()
    total_sites = int(vals[0])
    somatic_sites = int(vals[1])
    msi_pct = float(vals[2])
    msisensor_status = "MSI-H" if msi_pct >= float(msi_high_pct_threshold) else "MSS"

    hp_index = _build_bed_index(_parse_bed_maybe_gz(Path(homopolymer_bed))) if (homopolymer_bed is not None and Path(homopolymer_bed).is_file()) else None
    eval_bases = (
        int(_CONFUSION_RATCHET.interval_union_bases(_parse_bed_maybe_gz(Path(eval_bed))))
        if (eval_bed is not None and Path(eval_bed).is_file())
        else 0
    )

    pass_indels = 0
    hp_indels = 0
    somatic_status_filtered = False
    germline_or_nonsomatic_indels_excluded = 0
    with _open_text_maybe_gz(vcf_p) as fh:
        for raw in fh:
            if not raw or raw.startswith("#"):
                continue
            cols = raw.rstrip("\r\n").split("\t")
            if len(cols) < 8 or cols[6] != "PASS":
                continue
            ref = cols[3].strip().upper()
            alt = cols[4].split(",", 1)[0].strip().upper()
            if len(ref) == len(alt) or alt.startswith("<"):
                continue
            if somatic_only_if_paired:
                info = _parse_info_map(cols[7])
                if "STATUS" in info:
                    somatic_status_filtered = True
                    if info.get("STATUS") not in SOMATIC_PASS_STATUSES:
                        germline_or_nonsomatic_indels_excluded += 1
                        continue
            pass_indels += 1
            if hp_index is None:
                hp_indels += 1
            else:
                entry = hp_index.get(cols[0])
                if entry is not None and _pos_in_bed_entry(int(cols[1]), entry):
                    hp_indels += 1

    hp_indel_per_mb = (float(hp_indels) * 1_000_000.0 / float(eval_bases)) if eval_bases > 0 else None
    vd_status = (
        ("MSI-H" if hp_indel_per_mb >= float(vardict_hp_indel_mb_threshold) else "MSS")
        if hp_indel_per_mb is not None
        else None
    )

    return {
        "modality": "msi_vs_msisensor_pro",
        "msisensor_total_sites": total_sites,
        "msisensor_somatic_sites": somatic_sites,
        "msisensor_pct": msi_pct,
        "msisensor_status": msisensor_status,
        "vardict_pass_indels": pass_indels,
        "vardict_homopolymer_indels": hp_indels,
        "eval_bed_bases": eval_bases,
        "vardict_hp_indels_per_mb": hp_indel_per_mb,
        "vardict_msi_status": vd_status,
        "status_concordant_with_msisensor": (vd_status == msisensor_status) if vd_status is not None else None,
        "expected_msi_status": expected_msi_status,
        "matches_expected_status": (vd_status == expected_msi_status) if (vd_status and expected_msi_status) else None,
        "somatic_status_filtered": somatic_status_filtered,
        "germline_or_nonsomatic_indels_excluded": germline_or_nonsomatic_indels_excluded,
    }


# ---------------------------------------------------------------------------
# 5. Curated Reference Truth Resolvers (C06-D2, C07-D1, C05-D1, HPC-1)
# ---------------------------------------------------------------------------


def resolve_reference_cohort_truth(
    dataset_id: str,
    *,
    sample_id: str | None = None,
    prestage_dir: Path | str | None = None,
) -> dict[str, Any]:
    """Return curated truth VCF/BED paths and provenance for C07-D1, C06-D2, C05-D1, and HPC-1."""
    pdir = Path(prestage_dir) if prestage_dir is not None else (DEFAULT_CACHE_DIR / "prestage")
    tdir = pdir / "static" / "truth"
    ds = str(dataset_id or "").strip()

    if ds == "C07-D1":
        return {
            "dataset_id": "C07-D1",
            "donor_group_id": "HORIZON_HD780",
            "truth_vcf": str(C07D1_HD780_TRUTH_VCF),
            "eval_bed": str(C07D1_HD780_TRUTH_BED),
            "n_truth_loci": 8,
            "staged_ready": C07D1_HD780_TRUTH_VCF.is_file() and C07D1_HD780_TRUTH_BED.is_file(),
        }
    if ds == "C06-D2":
        return {
            "dataset_id": "C06-D2",
            "donor_group_id": "HORIZON_HD829",
            "truth_vcf": str(C06D2_HD829_TRUTH_VCF),
            "eval_bed": str(C06D2_HD829_TRUTH_BED),
            "n_truth_loci": 21,
            "staged_ready": C06D2_HD829_TRUTH_VCF.is_file() and C06D2_HD829_TRUTH_BED.is_file(),
        }
    if ds == "C05-D1":
        prov = json.loads(C05D1_CANARY_PROVENANCE_JSON.read_text(encoding="utf-8"))
        v_p = tdir / prov["truth_vcf_rel"]
        b_p = tdir / prov["truth_bed_rel"]
        return {
            "dataset_id": "C05-D1",
            "donor_group_id": "CANARY_PRJNA417811",
            "truth_vcf": str(v_p),
            "eval_bed": str(b_p),
            "provenance_json": str(C05D1_CANARY_PROVENANCE_JSON),
            "staged_ready": v_p.is_file() and b_p.is_file(),
        }
    if ds == "HPC-1":
        mf = json.loads(HPC1_1000G_MANIFEST_JSON.read_text(encoding="utf-8"))
        sm = sample_id or "NA19240"
        sinfo = mf["samples"].get(sm)
        if sinfo is None:
            raise ValueError(f"Unknown HPC-1 sample_id {sm!r}; expected one of {sorted(mf['samples'])}")
        v_p = tdir / sinfo["staged_truth_vcf_rel"]
        b_p = tdir / sinfo["staged_eval_bed_rel"]
        return {
            "dataset_id": "HPC-1",
            "donor_group_id": "1000G_NON_EUR_N3",
            "sample_id": sm,
            "ancestry": sinfo["ancestry"],
            "truth_vcf": str(v_p),
            "eval_bed": str(b_p),
            "nygc_3202_s3_base": mf["nygc_3202_s3_base"],
            "staged_ready": v_p.is_file(),
        }
    raise ValueError(f"Unsupported reference truth cohort dataset_id: {ds!r}")


# ---------------------------------------------------------------------------
# 7. TiN Degradation Curves (HPC-6a/HPC-6b) & Native VarDictJava v1.8.3 Spot-Check
# ---------------------------------------------------------------------------


def compute_tin_degradation_curve(
    baseline_metrics: Mapping[str, float],
    tin_metrics_by_level: Mapping[str, Mapping[str, float]],
) -> dict[str, Any]:
    """
    Summarize Tumor-in-Normal (TiN) sensitivity/specificity degradation across `0%` (clean
    normal), `1x` (~1% TiN), and `3x` (~3% TiN) cohorts (`HPC-6a` HCC1395, `HPC-6b` Hs578T).
    """
    b_rec = float(baseline_metrics.get("recall", 0.0))
    b_prec = float(baseline_metrics.get("precision", 0.0))
    b_f1 = float(baseline_metrics.get("f1", 0.0))
    b_fpmb = float(baseline_metrics.get("fp_per_mb", 0.0))

    curve: list[dict[str, Any]] = [
        {
            "tin_level": "0x_clean",
            "recall": b_rec,
            "precision": b_prec,
            "f1": b_f1,
            "fp_per_mb": b_fpmb,
            "delta_recall_vs_clean": 0.0,
            "delta_f1_vs_clean": 0.0,
            "relative_recall_retention": 1.0 if b_rec > 0.0 else None,
        }
    ]
    for level in sorted(tin_metrics_by_level.keys()):
        m = tin_metrics_by_level[level]
        rec = float(m.get("recall", 0.0))
        prec = float(m.get("precision", 0.0))
        f1 = float(m.get("f1", 0.0))
        fpmb = float(m.get("fp_per_mb", 0.0))
        curve.append(
            {
                "tin_level": str(level),
                "recall": rec,
                "precision": prec,
                "f1": f1,
                "fp_per_mb": fpmb,
                "delta_recall_vs_clean": rec - b_rec,
                "delta_f1_vs_clean": f1 - b_f1,
                "relative_recall_retention": (rec / b_rec) if b_rec > 0.0 else None,
            }
        )
    return {
        "evaluator": "tin_degradation_curve",
        "baseline_clean": {"recall": b_rec, "precision": b_prec, "f1": b_f1, "fp_per_mb": b_fpmb},
        "curve": curve,
    }


def run_native_vardictjava_spot_check(
    ref_fa: Path | str,
    bam_spec: str,
    bed_path: Path | str,
    out_dir: Path | str,
    *,
    sample_name: str = "SAMPLE",
    vardictrust_bin: Path | str | None = None,
    repo_root: Path | str = REPO_ROOT,
    af_threshold: float = 0.01,
    extra_args: Sequence[str] = (),
    threads: int = 4,
    eps: float = 1e-6,
    env: Mapping[str, str] | None = None,
    runner: Callable[..., subprocess.CompletedProcess[str]] = subprocess.run,
) -> dict[str, Any]:
    """
    Run native local `VarDictJava v1.8.3` (`harness/run_oracle.sh`) alongside
    `vardictrust --compat=vardictjava` (`Arm_A`) on a real `<= 1 Mb` slice, verify exact
    output parity via `compare_arm_vcfs_parity`, and record wall-clock speedup ratio.
    """
    ref_p = Path(ref_fa)
    bed_p = Path(bed_path)
    out_p = Path(out_dir)
    root_p = Path(repo_root)
    oracle_sh = root_p / "harness" / "run_oracle.sh"
    vd_bin = Path(vardictrust_bin) if vardictrust_bin is not None else (root_p / "target" / "release" / "vardictrust")

    for lbl, p in (("ref_fa", ref_p), ("bed_path", bed_p), ("run_oracle.sh", oracle_sh), ("vardictrust_bin", vd_bin)):
        if not p.is_file():
            raise FileNotFoundError(f"Missing {lbl}: {p}")

    out_p.mkdir(parents=True, exist_ok=True)
    tool_env = _extended_tool_env(env)
    tool_env["AF_THR"] = str(af_threshold)

    java_vcf = out_p / f"{sample_name}.vardictjava_v183.vcf"
    rust_vcf = out_p / f"{sample_name}.vardictrust_armA.vcf"
    rust_stats = out_p / f"{sample_name}.vardictrust_armA.stats.json"

    t_j0 = time.monotonic()
    j_cmd = [
        "bash",
        str(oracle_sh),
        str(ref_p),
        str(bam_spec),
        str(bed_p),
        str(java_vcf),
        str(sample_name),
        "-z",
        *[str(a) for a in extra_args],
    ]
    j_proc = runner(j_cmd, cwd=str(root_p), env=tool_env, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, check=False)
    java_wall = round(time.monotonic() - t_j0, 4)
    if int(j_proc.returncode) != 0:
        raise RuntimeError(
            f"Native VarDictJava v1.8.3 oracle failed (rc={j_proc.returncode}): {(j_proc.stderr or j_proc.stdout or '')[-500:]}"
        )

    t_r0 = time.monotonic()
    r_cmd = [
        str(vd_bin),
        "-G",
        str(ref_p),
        "-f",
        str(af_threshold),
        "-N",
        str(sample_name),
        "-b",
        str(bam_spec),
        "--compat=vardictjava",
        "-c",
        "1",
        "-S",
        "2",
        "-E",
        "3",
        "-g",
        "4",
        "-z",
        "-th",
        str(max(1, int(threads))),
        *[str(a) for a in extra_args],
        "--output",
        str(rust_vcf),
        "--stats-json",
        str(rust_stats),
        str(bed_p),
    ]
    r_proc = runner(r_cmd, cwd=str(root_p), env=tool_env, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, check=False)
    rust_wall = round(time.monotonic() - t_r0, 4)
    if int(r_proc.returncode) != 0:
        raise RuntimeError(
            f"VarDictRust Arm_A spot-check failed (rc={r_proc.returncode}): {(r_proc.stderr or r_proc.stdout or '')[-500:]}"
        )

    parity = compare_arm_vcfs_parity(java_vcf, rust_vcf, eps=eps)
    speedup = (java_wall / rust_wall) if rust_wall > 0.0 else None
    receipt = {
        "evaluator": "native_vardictjava_v183_spot_check",
        "sample_name": sample_name,
        "ref_fa": str(ref_p),
        "bam_spec": str(bam_spec),
        "bed_path": str(bed_p),
        "java_vcf": str(java_vcf),
        "rust_vcf": str(rust_vcf),
        "java_wall_sec": java_wall,
        "rust_wall_sec": rust_wall,
        "speedup_ratio": round(speedup, 3) if speedup is not None else None,
        "parity": parity,
    }
    (out_p / f"{sample_name}.java_spot_check.json").write_text(
        json.dumps(receipt, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    return receipt


# ---------------------------------------------------------------------------
# Cross-Platform Concordance, Tumor-Only FFPE Burden & Callable WES BED (R5-R7)
# ---------------------------------------------------------------------------


def _normalize_allele_key(chrom: str, pos1: int, ref: str, alt: str) -> tuple[str, int, str, str]:
    """Trim redundant suffix/prefix bases from (chrom, pos1, ref, alt) without a FASTA."""
    r = ref.upper()
    a = alt.upper()
    p = int(pos1)
    while len(r) > 1 and len(a) > 1 and r[-1] == a[-1]:
        r = r[:-1]
        a = a[:-1]
    while len(r) > 1 and len(a) > 1 and r[0] == a[0]:
        r = r[1:]
        a = a[1:]
        p += 1
    return (chrom, p, r, a)


def _classify_small_variant(ref: str, alt: str) -> str:
    if len(ref) == 1 and len(alt) == 1:
        return "SNP"
    if len(ref) != len(alt):
        return "INDEL"
    return "MNV"


def _extract_normalized_allele_set(
    vcf_path: Path,
    bed_ivs: Mapping[str, list[tuple[int, int]]],
    *,
    require_pass: bool = True,
    paired_somatic: bool = False,
) -> set[tuple[str, int, str, str]]:
    """Extract normalized small-variant alleles inside `bed_ivs` (padding 0)."""
    out: set[tuple[str, int, str, str]] = set()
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
            if paired_somatic:
                info_map = _parse_info_map(cols[7])
                if info_map.get("STATUS") not in SOMATIC_PASS_STATUSES:
                    continue
            chrom = cols[0]
            try:
                pos1 = int(cols[1])
            except ValueError:
                continue
            entry = bed_index.get(chrom)
            if entry is None or not _pos_in_bed_entry(pos1, entry):
                continue
            ref = cols[3]
            for alt in cols[4].split(","):
                if not alt or alt in (".", "*") or alt.startswith("<") or "[" in alt or "]" in alt:
                    continue
                out.add(_normalize_allele_key(chrom, pos1, ref, alt))
    return out


def _filter_allele_class(
    alleles: set[tuple[str, int, str, str]],
    vclass: str,
) -> set[tuple[str, int, str, str]]:
    if vclass == "ALL":
        return alleles
    return {k for k in alleles if _classify_small_variant(k[2], k[3]) == vclass}


def _merge_half_open_intervals(ivs: Sequence[tuple[int, int]]) -> list[tuple[int, int]]:
    if not ivs:
        return []
    ordered = sorted(ivs)
    merged: list[tuple[int, int]] = [ordered[0]]
    for s0, e0 in ordered[1:]:
        ps0, pe0 = merged[-1]
        if s0 <= pe0:
            merged[-1] = (ps0, max(pe0, e0))
        else:
            merged.append((s0, e0))
    return merged


def _interval_map_bp(iv_map: Mapping[str, list[tuple[int, int]]]) -> int:
    return sum(e0 - s0 for ivs in iv_map.values() for s0, e0 in ivs)


def compute_pairwise_site_concordance(
    vcf_a: Path | str,
    vcf_b: Path | str,
    eval_bed: Path | str,
    *,
    truth_vcf: Path | str | None = None,
    require_pass: bool = True,
    paired_somatic: bool = False,
) -> dict[str, Any]:
    """Compute pairwise normalized-allele all-PASS Site F1 vs optional Truth-Hit F1."""
    bed_p = Path(eval_bed)
    bed_ivs = _parse_bed_maybe_gz(bed_p)
    path_a, path_b = Path(vcf_a), Path(vcf_b)
    alleles_a = _extract_normalized_allele_set(
        path_a, bed_ivs, require_pass=require_pass, paired_somatic=paired_somatic
    )
    alleles_b = _extract_normalized_allele_set(
        path_b, bed_ivs, require_pass=require_pass, paired_somatic=paired_somatic
    )
    truth_alleles = (
        _extract_normalized_allele_set(Path(truth_vcf), bed_ivs, require_pass=False, paired_somatic=False)
        if truth_vcf is not None
        else None
    )

    site_concordance: dict[str, dict[str, Any]] = {}
    truth_hit_concordance: dict[str, dict[str, Any]] | None = {} if truth_alleles is not None else None
    for vclass in ("ALL", "SNP", "INDEL"):
        ca = _filter_allele_class(alleles_a, vclass)
        cb = _filter_allele_class(alleles_b, vclass)
        shared = len(ca & cb)
        na, nb = len(ca), len(cb)
        denom = na + nb
        union = na + nb - shared
        site_f1 = round((2.0 * shared) / denom, 6) if denom > 0 else None
        jaccard = round(shared / union, 6) if union > 0 else None
        site_concordance[vclass] = {
            "n_a": na,
            "n_b": nb,
            "shared": shared,
            "a_only": na - shared,
            "b_only": nb - shared,
            "site_f1": site_f1,
            "jaccard": jaccard,
        }
        if truth_alleles is not None and truth_hit_concordance is not None:
            ct = _filter_allele_class(truth_alleles, vclass)
            ah = ca & ct
            bh = cb & ct
            sh_t = len(ah & bh)
            t_tot = len(ct)
            t_denom = len(ah) + len(bh)
            truth_hit_f1 = round((2.0 * sh_t) / t_denom, 6) if t_denom > 0 else None
            diff = (
                round(site_f1 - truth_hit_f1, 6)
                if site_f1 is not None and truth_hit_f1 is not None
                else None
            )
            truth_hit_concordance[vclass] = {
                "truth_total": t_tot,
                "a_truth_hits": len(ah),
                "b_truth_hits": len(bh),
                "shared_truth": sh_t,
                "a_recall": round(len(ah) / t_tot, 6) if t_tot > 0 else None,
                "b_recall": round(len(bh) / t_tot, 6) if t_tot > 0 else None,
                "truth_hit_f1": truth_hit_f1,
                "site_minus_truth_hit_f1": diff,
            }

    return {
        "evaluator": "pairwise_site_concordance",
        "vcf_a": str(path_a),
        "vcf_b": str(path_b),
        "eval_bed": str(bed_p),
        "truth_vcf": str(truth_vcf) if truth_vcf is not None else None,
        "require_pass": bool(require_pass),
        "paired_somatic": bool(paired_somatic),
        "callable_bp": _interval_map_bp(bed_ivs),
        "site_concordance": site_concordance,
        "truth_hit_concordance": truth_hit_concordance,
    }


def evaluate_ffpe_tumor_only_burden(
    query_vcf: Path | str,
    eval_bed: Path | str,
    *,
    truth_vcf: Path | str | None = None,
    wt_blank_vcf: Path | str | None = None,
    wt_blank_bed: Path | str | None = None,
    require_pass: bool = True,
) -> dict[str, Any]:
    """Pair tumor-only FFPE recall with PASS call burden and optional 0% WT blank FP/Mb."""
    q_path = Path(query_vcf)
    bed_p = Path(eval_bed)
    bed_ivs = _parse_bed_maybe_gz(bed_p)
    callable_bp = _interval_map_bp(bed_ivs)
    callable_mb = callable_bp / 1_000_000.0

    q_alleles = _extract_normalized_allele_set(
        q_path, bed_ivs, require_pass=require_pass, paired_somatic=False
    )
    pass_calls: dict[str, int] = {}
    pass_calls_per_mb: dict[str, float | None] = {}
    for vclass in ("ALL", "SNP", "INDEL"):
        cnt = len(_filter_allele_class(q_alleles, vclass))
        pass_calls[vclass] = cnt
        pass_calls_per_mb[vclass] = round(cnt / callable_mb, 6) if callable_mb > 0 else None

    truth_recall: dict[str, dict[str, Any]] | None = None
    if truth_vcf is not None:
        t_alleles = _extract_normalized_allele_set(
            Path(truth_vcf), bed_ivs, require_pass=False, paired_somatic=False
        )
        truth_recall = {}
        for vclass in ("ALL", "SNP", "INDEL"):
            ct = _filter_allele_class(t_alleles, vclass)
            cq = _filter_allele_class(q_alleles, vclass)
            tp = len(cq & ct)
            t_tot = len(ct)
            truth_recall[vclass] = {
                "tp": tp,
                "truth_total": t_tot,
                "recall": round(tp / t_tot, 6) if t_tot > 0 else None,
            }

    wt_blank: dict[str, Any] | None = None
    if wt_blank_vcf is not None:
        wb_bed_p = Path(wt_blank_bed) if wt_blank_bed is not None else bed_p
        wb_ivs = _parse_bed_maybe_gz(wb_bed_p)
        wb_bp = _interval_map_bp(wb_ivs)
        wb_mb = wb_bp / 1_000_000.0
        wb_alleles = _extract_normalized_allele_set(
            Path(wt_blank_vcf), wb_ivs, require_pass=require_pass, paired_somatic=False
        )
        fp_all = len(wb_alleles)
        fp_snp = len(_filter_allele_class(wb_alleles, "SNP"))
        fp_indel = len(_filter_allele_class(wb_alleles, "INDEL"))
        wt_blank = {
            "wt_blank_vcf": str(wt_blank_vcf),
            "wt_blank_bed": str(wb_bed_p),
            "callable_bp": wb_bp,
            "callable_mb": round(wb_mb, 6),
            "fp_all": fp_all,
            "fp_snp": fp_snp,
            "fp_indel": fp_indel,
            "fp_per_mb_all": round(fp_all / wb_mb, 6) if wb_mb > 0 else None,
            "fp_per_mb_snp": round(fp_snp / wb_mb, 6) if wb_mb > 0 else None,
            "fp_per_mb_indel": round(fp_indel / wb_mb, 6) if wb_mb > 0 else None,
        }

    return {
        "evaluator": "ffpe_tumor_only_burden",
        "query_vcf": str(q_path),
        "eval_bed": str(bed_p),
        "truth_vcf": str(truth_vcf) if truth_vcf is not None else None,
        "require_pass": bool(require_pass),
        "callable_bp": callable_bp,
        "callable_mb": round(callable_mb, 6),
        "pass_calls": pass_calls,
        "pass_calls_per_mb": pass_calls_per_mb,
        "truth_recall": truth_recall,
        "wt_blank": wt_blank,
    }


def _collect_callable_intervals_from_lines(
    lines: Sequence[str] | Any,
    min_depth: int,
) -> dict[str, list[tuple[int, int]]]:
    raw_by_chrom: dict[str, list[tuple[int, int]]] = {}
    for raw in lines:
        ln = raw.strip()
        if not ln or ln.startswith(("#", "track ", "browser ")):
            continue
        cols = ln.split("\t")
        if len(cols) == 3:
            try:
                pos1 = int(cols[1])
                dp = float(cols[2])
            except ValueError:
                continue
            if pos1 >= 1 and dp >= min_depth:
                raw_by_chrom.setdefault(cols[0], []).append((pos1 - 1, pos1))
        elif len(cols) >= 4:
            try:
                s0 = int(cols[1])
                e0 = int(cols[2])
                dp = float(cols[3])
            except ValueError:
                continue
            if e0 > s0 >= 0 and dp >= min_depth:
                raw_by_chrom.setdefault(cols[0], []).append((s0, e0))
    return {c: _merge_half_open_intervals(ivs) for c, ivs in raw_by_chrom.items() if ivs}


def build_callable_wes_target_bed(
    depth_source: Path | str,
    base_bed: Path | str,
    out_bed: Path | str,
    *,
    min_depth: int = 15,
    samtools_bin: str | None = None,
    runner: Callable[..., subprocess.CompletedProcess[str]] | None = None,
) -> dict[str, Any]:
    """Intersect empirical >=min_depth coverage intervals strictly with unpadded base_bed."""
    depth_p = Path(depth_source)
    base_p = Path(base_bed)
    out_p = Path(out_bed)
    base_map = _parse_bed_maybe_gz(base_p)
    base_bp = _interval_map_bp(base_map)

    if depth_p.suffix.lower() in (".bam", ".cram"):
        cmd = [samtools_bin or "samtools", "depth", "-a", "-b", str(base_p), str(depth_p)]
        exec_fn = runner or subprocess.run
        proc = exec_fn(cmd, capture_output=True, text=True, check=False)
        if int(proc.returncode) != 0:
            raise RuntimeError(
                f"samtools depth failed (rc={proc.returncode}): {(proc.stderr or proc.stdout or '')[-500:]}"
            )
        cov_map = _collect_callable_intervals_from_lines((proc.stdout or "").splitlines(), min_depth)
    else:
        with _open_text_maybe_gz(depth_p) as fh:
            cov_map = _collect_callable_intervals_from_lines(fh, min_depth)

    callable_map = {
        c: _merge_half_open_intervals(ivs)
        for c, ivs in _intersect_interval_maps(base_map, cov_map).items()
        if ivs
    }
    callable_bp = _interval_map_bp(callable_map)
    n_intervals = sum(len(ivs) for ivs in callable_map.values())

    out_p.parent.mkdir(parents=True, exist_ok=True)
    with out_p.open("w", encoding="utf-8") as fh:
        for chrom in sorted(callable_map):
            for s0, e0 in callable_map[chrom]:
                fh.write(f"{chrom}\t{s0}\t{e0}\n")

    return {
        "evaluator": "wes_callable_target_bed",
        "depth_source": str(depth_p),
        "base_bed": str(base_p),
        "out_bed": str(out_p),
        "min_depth": int(min_depth),
        "base_bed_bp": base_bp,
        "callable_bed_bp": callable_bp,
        "callable_fraction": round(callable_bp / base_bp, 6) if base_bp > 0 else None,
        "n_intervals": n_intervals,
    }


# ---------------------------------------------------------------------------
# CLI Entrypoint (`python -m lib.extended_evaluators <subcommand>`)
# ---------------------------------------------------------------------------


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description="VarDictRust clinical-v2-study extended $0.00 evaluators.")
    sub = p.add_subparsers(dest="cmd", required=True)

    p_m = sub.add_parser("methylation-2mb", help="Run 100-locus (2.00 Mb) methylation + haplotagged modkit benchmark.")
    p_m.add_argument("--input", required=True)
    p_m.add_argument("--reference", required=True)
    p_m.add_argument("--out-dir", required=True)
    p_m.add_argument("--dataset-id", required=True)
    p_m.add_argument("--sample-name", default="SAMPLE")
    p_m.add_argument("--preset", default="ont")
    p_m.add_argument("--panel-bed", default=str(C15_C16_METHYLATION_EXTENDED_2MB_BED))
    p_m.add_argument("--phased-vcf", default=None)
    p_m.add_argument("--threads", type=int, default=4)

    p_tv = sub.add_parser("truvari-sv", help="Run Truvari >=50 bp SV evaluation.")
    p_tv.add_argument("--query-vcf", required=True)
    p_tv.add_argument("--truth-vcf", required=True)
    p_tv.add_argument("--reference", required=True)
    p_tv.add_argument("--out-dir", required=True)
    p_tv.add_argument("--includebed", default=None)
    p_tv.add_argument("--sizemin", type=int, default=50)
    p_tv.add_argument("--paired-somatic", action="store_true")

    p_ga = sub.add_parser("ga4gh-strat", help="Run GA4GH v3.6 genomic-context stratification.")
    p_ga.add_argument("--query-vcf", required=True)
    p_ga.add_argument("--truth-vcf", required=True)
    p_ga.add_argument("--eval-bed", required=True)
    p_ga.add_argument("--reference", default=None)
    p_ga.add_argument("--genome-build", default="GRCh38")
    p_ga.add_argument("--include-ucsc", action="store_true", default=False)
    p_ga.add_argument("--out-json", required=True)
    p_ga.add_argument("--paired-somatic", action="store_true")

    p_svs = sub.add_parser("sv-strat", help="Run SV/BND genomic-context stratification.")
    p_svs.add_argument("--query-vcf", required=True)
    p_svs.add_argument("--truth-vcf", default=None)
    p_svs.add_argument("--reference", default=None)
    p_svs.add_argument("--genome-build", default="GRCh38")
    p_svs.add_argument("--out-json", required=True)
    p_svs.add_argument("--paired-somatic", action="store_true")
    p_svs.add_argument("--sizemin", type=int, default=50)
    p_svs.add_argument("--tol-bp", type=int, default=500)

    p_ps = sub.add_parser("paired-sig", help="Run span-matched McNemar + 1 Mb block bootstrap.")
    p_ps.add_argument("--arm-a-vcf", required=True)
    p_ps.add_argument("--arm-b-vcf", required=True)
    p_ps.add_argument("--truth-vcf", required=True)
    p_ps.add_argument("--eval-bed", required=True)
    p_ps.add_argument("--contigs", default="chr1,chr21,chr22")
    p_ps.add_argument("--out-json", required=True)
    p_ps.add_argument("--paired-somatic", action="store_true")

    p_vb = sub.add_parser("vaf-indel-bins", help="Run clinical VAF & indel-length stratification bins.")
    p_vb.add_argument("--query-vcf", required=True)
    p_vb.add_argument("--truth-vcf", required=True)
    p_vb.add_argument("--eval-bed", required=True)
    p_vb.add_argument("--out-json", required=True)
    p_vb.add_argument("--paired-somatic", action="store_true")

    p_jv = sub.add_parser("java-spot-check", help="Run native VarDictJava v1.8.3 vs Arm_A parity spot-check.")
    p_jv.add_argument("--reference", required=True)
    p_jv.add_argument("--input", required=True)
    p_jv.add_argument("--bed", required=True)
    p_jv.add_argument("--out-dir", required=True)
    p_jv.add_argument("--sample-name", default="SAMPLE")
    p_jv.add_argument("--threads", type=int, default=4)

    p_sc = sub.add_parser("site-concordance", help="Compute pairwise normalized-allele Site F1 vs Truth-Hit F1.")
    p_sc.add_argument("--vcf-a", required=True)
    p_sc.add_argument("--vcf-b", required=True)
    p_sc.add_argument("--eval-bed", required=True)
    p_sc.add_argument("--truth-vcf", default=None)
    p_sc.add_argument("--paired-somatic", action="store_true")
    p_sc.add_argument("--out-json", required=True)

    p_ft = sub.add_parser("ffpe-tumor-only", help="Evaluate tumor-only FFPE recall, PASS burden, and WT blank FP/Mb.")
    p_ft.add_argument("--query-vcf", required=True)
    p_ft.add_argument("--eval-bed", required=True)
    p_ft.add_argument("--truth-vcf", default=None)
    p_ft.add_argument("--wt-blank-vcf", default=None)
    p_ft.add_argument("--wt-blank-bed", default=None)
    p_ft.add_argument("--out-json", required=True)

    p_wc = sub.add_parser("wes-callable-bed", help="Build >=min-depth callable WES target BED intersected with base BED.")
    p_wc.add_argument("--depth-source", required=True)
    p_wc.add_argument("--base-bed", required=True)
    p_wc.add_argument("--out-bed", required=True)
    p_wc.add_argument("--min-depth", type=int, default=15)
    p_wc.add_argument("--out-json", required=True)

    return p


def main(argv: Sequence[str] | None = None) -> int:
    args = build_parser().parse_args(list(argv) if argv is not None else None)
    if args.cmd == "methylation-2mb":
        res = run_extended_methylation_benchmark(
            args.input,
            args.reference,
            args.out_dir,
            dataset_id=args.dataset_id,
            sample_name=args.sample_name,
            preset=args.preset,
            panel_bed=args.panel_bed,
            phased_vcf=args.phased_vcf,
            threads=args.threads,
        )
    elif args.cmd == "truvari-sv":
        res = run_truvari_sv_bench(
            args.query_vcf,
            args.truth_vcf,
            args.reference,
            args.out_dir,
            includebed=args.includebed,
            sizemin=args.sizemin,
            paired_somatic=bool(args.paired_somatic),
        )
    elif args.cmd == "ga4gh-strat":
        beds = resolve_ga4gh_stratification_beds(
            genome_build=args.genome_build,
            include_ucsc=bool(args.include_ucsc),
        )
        res = evaluate_ga4gh_stratifications(
            args.query_vcf,
            args.truth_vcf,
            args.eval_bed,
            beds,
            ref_fa=args.reference,
            paired_somatic=bool(args.paired_somatic),
        )
        out_p = Path(args.out_json)
        out_p.parent.mkdir(parents=True, exist_ok=True)
        out_p.write_text(json.dumps(res, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    elif args.cmd == "sv-strat":
        beds = resolve_ga4gh_stratification_beds(genome_build=args.genome_build, include_ucsc=True)
        res = evaluate_sv_bnd_stratifications(
            args.query_vcf,
            beds,
            truth_vcf=args.truth_vcf,
            ref_fa=args.reference,
            paired_somatic=bool(args.paired_somatic),
            sizemin=int(args.sizemin),
            tol_bp=int(args.tol_bp),
        )
        out_p = Path(args.out_json)
        out_p.parent.mkdir(parents=True, exist_ok=True)
        out_p.write_text(json.dumps(res, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    elif args.cmd == "paired-sig":
        ctgs = [c.strip() for c in args.contigs.split(",") if c.strip()] or None
        res = compute_span_matched_paired_significance(
            args.arm_a_vcf,
            args.arm_b_vcf,
            args.truth_vcf,
            args.eval_bed,
            allowed_contigs=ctgs,
            paired_somatic=bool(args.paired_somatic),
        )
        out_p = Path(args.out_json)
        out_p.parent.mkdir(parents=True, exist_ok=True)
        out_p.write_text(json.dumps(res, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    elif args.cmd == "vaf-indel-bins":
        res = compute_vaf_and_indel_length_bins(
            args.query_vcf,
            args.truth_vcf,
            args.eval_bed,
            paired_somatic=bool(args.paired_somatic),
        )
        out_p = Path(args.out_json)
        out_p.parent.mkdir(parents=True, exist_ok=True)
        out_p.write_text(json.dumps(res, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    elif args.cmd == "java-spot-check":
        res = run_native_vardictjava_spot_check(
            args.reference,
            args.input,
            args.bed,
            args.out_dir,
            sample_name=args.sample_name,
            threads=args.threads,
        )
    elif args.cmd == "site-concordance":
        res = compute_pairwise_site_concordance(
            args.vcf_a,
            args.vcf_b,
            args.eval_bed,
            truth_vcf=args.truth_vcf,
            paired_somatic=bool(args.paired_somatic),
        )
        out_p = Path(args.out_json)
        out_p.parent.mkdir(parents=True, exist_ok=True)
        out_p.write_text(json.dumps(res, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    elif args.cmd == "ffpe-tumor-only":
        res = evaluate_ffpe_tumor_only_burden(
            args.query_vcf,
            args.eval_bed,
            truth_vcf=args.truth_vcf,
            wt_blank_vcf=args.wt_blank_vcf,
            wt_blank_bed=args.wt_blank_bed,
        )
        out_p = Path(args.out_json)
        out_p.parent.mkdir(parents=True, exist_ok=True)
        out_p.write_text(json.dumps(res, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    elif args.cmd == "wes-callable-bed":
        res = build_callable_wes_target_bed(
            args.depth_source,
            args.base_bed,
            args.out_bed,
            min_depth=int(args.min_depth),
        )
        out_p = Path(args.out_json)
        out_p.parent.mkdir(parents=True, exist_ok=True)
        out_p.write_text(json.dumps(res, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    else:
        return 2
    print(json.dumps(res, sort_keys=True))
    return 0


__all__ = [
    "C05D1_CANARY_PROVENANCE_JSON",
    "C06D2_HD829_TRUTH_BED",
    "C06D2_HD829_TRUTH_VCF",
    "C07D1_HD780_TRUTH_BED",
    "C07D1_HD780_TRUTH_VCF",
    "C15_C16_METHYLATION_EXTENDED_2MB_BED",
    "CLINICAL_INDEL_LEN_BINS",
    "CLINICAL_VAF_BINS",
    "DEFAULT_MET_EX14_GRCH38",
    "DEFAULT_SPAN_MATCHED_CONTIGS",
    "GA4GH_STRATIFICATION_SPECS",
    "UCSC_ENCODE_STRATIFICATION_SPECS",
    "HPC1_1000G_MANIFEST_JSON",
    "MAX_METHYLATION_INTERVAL_BP",
    "MIN_METHYLATION_GAP_BP",
    "build_callable_wes_target_bed",
    "build_parser",
    "compute_pairwise_site_concordance",
    "compute_span_matched_paired_significance",
    "compute_tin_degradation_curve",
    "compute_vaf_and_indel_length_bins",
    "evaluate_ffpe_tumor_only_burden",
    "evaluate_ga4gh_stratifications",
    "evaluate_sv_bnd_stratifications",
    "load_methylation_panel_bed",
    "main",
    "resolve_ga4gh_stratification_beds",
    "resolve_giab_phased_vcf_for_dataset",
    "resolve_reference_cohort_truth",
    "resolve_sv_truth_for_dataset",
    "resolve_truvari_bin",
    "run_extended_methylation_benchmark",
    "run_native_vardictjava_spot_check",
    "run_truvari_sv_bench",
    "score_crispr_vs_crispresso",
    "score_flt3_itd_vs_filt3r",
    "score_methylation_dmeth_vs_modkit",
    "score_msi_vs_msisensor",
    "score_splice_junctions",
]


if __name__ == "__main__":
    raise SystemExit(main())
