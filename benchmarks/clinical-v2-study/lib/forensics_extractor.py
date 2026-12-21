"""
Indexed read-level forensics & locus mini-BAM extractor for VarDictRust clinical-v2-study:
- Indexed BAM and CRAM fetch (O(N_loci), never full-BAM scan).
- Retains 100% of Truth FNs + 100% of IMP / REG / FP loci unconditionally.
- On <= 60 Mb panel/exome targets, retains all background candidates with ALT_raw >= 1.
- On > 60 Mb WGS targets, enforces Parquet cap (VD >= 2 or AF >= 0.01) on background raw
  candidates while keeping 100% of Truth FNs, IMP, REG, and FP intact.
- Integrates Tier D1 fragmentomics (`lib.fragmentomics_engine`) and writes:
  1. ZSTD-compressed Forensics Parquet (`pyarrow.parquet`)
  2. Coordinate-sorted indexed mini-BAM (`.bam` + `.bai`) covering strictly the merged
     forensic locus windows.
"""

from __future__ import annotations

from bisect import bisect_left
from dataclasses import dataclass
import gzip
from pathlib import Path
from typing import Any, Mapping, Sequence

import pyarrow as pa
import pyarrow.parquet as pq
import pysam

from lib._conveyor import load_harness_module
from lib.confusion_eval import SOMATIC_PASS_STATUSES, _extract_sample_af, _parse_info_map, _safe_float, _safe_int
from lib.fragmentomics_engine import (
    classify_read_allele,
    compute_locus_fragmentomics_from_open,
    resolve_bam_contig,
)

_CONFUSION_RATCHET = load_harness_module("confusion_ratchet")

WGS_TERRITORY_THRESHOLD_BP = 60_000_000
WGS_CAP_MIN_VD = 2
WGS_CAP_MIN_AF = 0.01
DEFAULT_WGS_MAX_PILEUP_LOCI = 2_500
DEFAULT_WGS_MAX_MINIBAM_WINDOWS = 500

FORENSICS_PARQUET_SCHEMA = pa.schema(
    [
        ("dataset_id", pa.string()),
        ("item_id", pa.string()),
        ("arm_id", pa.string()),
        ("chrom", pa.string()),
        ("pos", pa.int64()),
        ("ref", pa.string()),
        ("alt", pa.string()),
        ("locus_class", pa.string()),
        ("is_fn", pa.bool_()),
        ("is_imp", pa.bool_()),
        ("is_reg", pa.bool_()),
        ("is_fp", pa.bool_()),
        ("is_wgs", pa.bool_()),
        ("arm_a_filter", pa.string()),
        ("arm_b_filter", pa.string()),
        ("vd", pa.int64()),
        ("dp", pa.int64()),
        ("af", pa.float64()),
        ("qual", pa.float64()),
        ("status", pa.string()),
        ("var_type", pa.string()),
        ("raw_dp", pa.int64()),
        ("raw_alt_count", pa.int64()),
        ("raw_ref_count", pa.int64()),
        ("alt_fwd", pa.int64()),
        ("alt_rev", pa.int64()),
        ("ref_fwd", pa.int64()),
        ("ref_rev", pa.int64()),
        ("alt_f1r2", pa.int64()),
        ("alt_f2r1", pa.int64()),
        ("mean_mapq_alt", pa.float64()),
        ("mean_baseq_alt", pa.float64()),
        ("mean_nm_alt", pa.float64()),
        ("softclip_alt_count", pa.int64()),
        ("hardclip_alt_count", pa.int64()),
        ("sa_tag_alt_count", pa.int64()),
        ("mi_tagged_alt_count", pa.int64()),
        ("ug_tagged_alt_count", pa.int64()),
        ("ufec", pa.int64()),
        ("fmed_alt_x2", pa.int64()),
        ("fmed_ref_x2", pa.int64()),
        ("fmed_alt", pa.float64()),
        ("fmed_ref", pa.float64()),
        ("alt_n", pa.int64()),
        ("ref_n", pa.int64()),
    ]
)


@dataclass
class ForensicsExtractResult:
    """Output summary of `extract_unit_forensics_and_minibam`."""

    dataset_id: str
    item_id: str
    arm_id: str
    parquet_path: Path
    minibam_path: Path
    minibam_bai_path: Path
    loci_total: int
    loci_by_class: dict[str, int]
    reads_extracted: int
    eval_bed_bases: int
    wgs_cap_applied: bool
    dropped_by_wgs_cap: int
    records: list[dict[str, Any]]


def _open_vcf_text(path: Path):
    if str(path).endswith((".gz", ".bgz")):
        return gzip.open(path, "rt", encoding="utf-8")
    return open(path, "r", encoding="utf-8")


def _build_bed_index(
    bed_ivs: Mapping[str, list[tuple[int, int]]] | None,
) -> dict[str, tuple[list[int], list[int]]] | None:
    if bed_ivs is None:
        return None
    index: dict[str, tuple[list[int], list[int]]] = {}
    for chrom, ivs in bed_ivs.items():
        merged = _CONFUSION_RATCHET.merge_intervals(list(ivs)) if ivs else []
        index[chrom] = ([st for st, _ in merged], [en for _, en in merged])
    return index


def _in_bed_index(
    chrom: str,
    pos1: int,
    bed_index: Mapping[str, tuple[list[int], list[int]]] | None,
) -> bool:
    if bed_index is None:
        return True
    entry = bed_index.get(chrom)
    if entry is None:
        alt_c = chrom[3:] if chrom.startswith("chr") else f"chr{chrom}"
        entry = bed_index.get(alt_c)
    if not entry:
        return False
    starts, ends = entry
    idx = bisect_left(starts, pos1) - 1
    return idx >= 0 and pos1 <= ends[idx]


def _in_bed_intervals(
    chrom: str,
    pos1: int,
    bed_ivs: Mapping[str, list[tuple[int, int]]] | None,
) -> bool:
    if bed_ivs is None:
        return True
    return _in_bed_index(chrom, pos1, _build_bed_index(bed_ivs))


def _load_vcf_record_map(
    vcf_path: Path | None,
    bed_ivs: Mapping[str, list[tuple[int, int]]] | None,
    *,
    paired_somatic: bool = False,
    bed_index: Mapping[str, tuple[list[int], list[int]]] | None = None,
) -> dict[tuple[str, int, str, str], dict[str, Any]]:
    out: dict[tuple[str, int, str, str], dict[str, Any]] = {}
    if vcf_path is None or not Path(vcf_path).is_file():
        return out
    eff_bed_index = bed_index if bed_index is not None else _build_bed_index(bed_ivs)
    with _open_vcf_text(Path(vcf_path)) as fh:
        for raw in fh:
            if not raw or raw.startswith("#"):
                continue
            cols = raw.rstrip("\r\n").split("\t")
            if len(cols) < 8:
                continue
            chrom = cols[0]
            pos1 = int(cols[1])
            ref = cols[3]
            alt_field = cols[4]
            if not _in_bed_index(chrom, pos1, eff_bed_index):
                continue
            info_map = _parse_info_map(cols[7])
            fkeys = cols[8].split(":") if len(cols) >= 9 else []
            svals = cols[9].split(":") if len(cols) >= 10 else []
            status = str(info_map.get("STATUS") or "")
            var_type = str(info_map.get("TYPE") or "")
            dp = _safe_int(info_map.get("DP"))
            vd = _safe_int(info_map.get("VD"))
            if vd is None and "VD" in fkeys:
                idx = fkeys.index("VD")
                if idx < len(svals):
                    vd = _safe_int(svals[idx])
            if dp is None and "DP" in fkeys:
                idx = fkeys.index("DP")
                if idx < len(svals):
                    dp = _safe_int(svals[idx])
            if (vd is None or dp is None) and "AD" in fkeys:
                idx = fkeys.index("AD")
                if idx < len(svals):
                    ad_parts = svals[idx].split(",")
                    if len(ad_parts) >= 2:
                        ref_c = _safe_int(ad_parts[0])
                        alt_c = _safe_int(ad_parts[1])
                        if vd is None and alt_c is not None:
                            vd = alt_c
                        if dp is None and ref_c is not None and alt_c is not None:
                            dp = ref_c + alt_c
            af = _extract_sample_af(fkeys, svals, info_map)
            qual = _safe_float(cols[5])
            flt = cols[6]
            is_pass = flt == "PASS"
            pass_called = is_pass and status in SOMATIC_PASS_STATUSES if paired_somatic else is_pass
            key = (chrom, pos1, ref, alt_field)
            out[key] = {
                "chrom": chrom,
                "pos": pos1,
                "ref": ref,
                "alt": alt_field,
                "filter": flt,
                "is_pass": bool(pass_called),
                "dp": int(dp) if dp is not None else 0,
                "vd": int(vd) if vd is not None else 0,
                "af": float(af),
                "qual": qual,
                "status": status,
                "var_type": var_type,
            }
    return out


def _read_f1r2_orientation(read: pysam.AlignedSegment) -> str | None:
    if not read.is_paired:
        return None
    if (read.is_read1 and not read.is_reverse) or (read.is_read2 and read.is_reverse):
        return "F1R2"
    if (read.is_read1 and read.is_reverse) or (read.is_read2 and not read.is_reverse):
        return "F2R1"
    return None


def _collect_locus_pileup_forensics(
    af: pysam.AlignmentFile,
    chrom: str,
    pos1: int,
    ref: str,
    alt: str,
    *,
    single_primer: bool = False,
) -> dict[str, Any]:
    """Perform indexed fetch at one locus for read-level forensics + Tier D1 geometry."""
    bam_chrom = resolve_bam_contig(af, chrom)
    pos0 = pos1 - 1
    fetch_end0 = pos0 + max(1, len(ref))

    raw_dp = 0
    raw_alt = 0
    raw_ref = 0
    alt_fwd = 0
    alt_rev = 0
    ref_fwd = 0
    ref_rev = 0
    alt_f1r2 = 0
    alt_f2r1 = 0
    alt_mapqs: list[int] = []
    alt_baseqs: list[int] = []
    alt_nms: list[int] = []
    softclip_alt = 0
    hardclip_alt = 0
    sa_alt = 0
    mi_alt = 0
    ug_alt = 0

    if bam_chrom is not None:
        for read in af.fetch(bam_chrom, pos0, fetch_end0):
            if (
                read.is_unmapped
                or read.is_secondary
                or read.is_supplementary
                or read.is_qcfail
                or read.is_duplicate
            ):
                continue
            label, bq = classify_read_allele(read, pos0, ref, alt)
            if label == "UNCOVERED":
                continue
            raw_dp += 1
            if label == "ALT":
                raw_alt += 1
                if read.is_reverse:
                    alt_rev += 1
                else:
                    alt_fwd += 1
                orient = _read_f1r2_orientation(read)
                if orient == "F1R2":
                    alt_f1r2 += 1
                elif orient == "F2R1":
                    alt_f2r1 += 1
                alt_mapqs.append(int(read.mapping_quality))
                alt_baseqs.append(int(bq))
                if read.has_tag("NM"):
                    alt_nms.append(int(read.get_tag("NM")))
                if read.cigartuples:
                    if any(op == 4 for op, _ in read.cigartuples):
                        softclip_alt += 1
                    if any(op == 5 for op, _ in read.cigartuples):
                        hardclip_alt += 1
                if read.has_tag("SA"):
                    sa_alt += 1
                if read.has_tag("MI"):
                    mi_alt += 1
                if read.has_tag("UG"):
                    ug_alt += 1
            elif label == "REF":
                raw_ref += 1
                if read.is_reverse:
                    ref_rev += 1
                else:
                    ref_fwd += 1

    tier_d1 = compute_locus_fragmentomics_from_open(
        af,
        chrom,
        pos1,
        ref,
        alt,
        single_primer=single_primer,
    )

    return {
        "raw_dp": raw_dp,
        "raw_alt_count": raw_alt,
        "raw_ref_count": raw_ref,
        "alt_fwd": alt_fwd,
        "alt_rev": alt_rev,
        "ref_fwd": ref_fwd,
        "ref_rev": ref_rev,
        "alt_f1r2": alt_f1r2,
        "alt_f2r1": alt_f2r1,
        "mean_mapq_alt": (sum(alt_mapqs) / len(alt_mapqs)) if alt_mapqs else None,
        "mean_baseq_alt": (sum(alt_baseqs) / len(alt_baseqs)) if alt_baseqs else None,
        "mean_nm_alt": (sum(alt_nms) / len(alt_nms)) if alt_nms else None,
        "softclip_alt_count": softclip_alt,
        "hardclip_alt_count": hardclip_alt,
        "sa_tag_alt_count": sa_alt,
        "mi_tagged_alt_count": mi_alt,
        "ug_tagged_alt_count": ug_alt,
        "ufec": tier_d1.ufec,
        "fmed_alt_x2": tier_d1.fmed_alt_x2,
        "fmed_ref_x2": tier_d1.fmed_ref_x2,
        "fmed_alt": tier_d1.fmed_alt,
        "fmed_ref": tier_d1.fmed_ref,
        "alt_n": tier_d1.alt_n,
        "ref_n": tier_d1.ref_n,
    }


def _primary_locus_class(is_fn: bool, is_reg: bool, is_imp: bool, is_fp: bool, is_tp: bool) -> str:
    if is_reg:
        return "REG"
    if is_fn:
        return "FN"
    if is_imp:
        return "IMP"
    if is_fp:
        return "FP"
    if is_tp:
        return "TP"
    return "RAW_ALT"


def extract_unit_forensics_and_minibam(
    alignment_path: Path | str,
    ref_fa: Path | str,
    *,
    eval_bed: Path | str | None = None,
    out_dir: Path | str,
    dataset_id: str,
    item_id: str,
    arm_id: str,
    arm_a_vcf: Path | str | None = None,
    arm_b_vcf: Path | str | None = None,
    truth_vcf: Path | str | None = None,
    explicit_loci: Sequence[tuple[str, int, str, str]] = (),
    paired_somatic: bool = False,
    is_wt_blank: bool = False,
    single_primer: bool = False,
    flank_bp: int = 250,
    force_wgs: bool = False,
    wgs_max_pileup_loci: int = DEFAULT_WGS_MAX_PILEUP_LOCI,
    wgs_max_minibam_windows: int = DEFAULT_WGS_MAX_MINIBAM_WINDOWS,
) -> ForensicsExtractResult:
    """
    Extract read-level forensics Parquet (ZSTD) and a coordinate-sorted indexed mini-BAM
    via indexed BAM/CRAM fetch across:
      - 100% of Truth FNs
      - 100% of IMP / REG / FP loci
      - <= 60 Mb territory: all raw candidates with ALT_raw >= 1
      - > 60 Mb WGS territory: background raw candidates capped at VD >= 2 or AF >= 0.01
    """
    aln_p = Path(alignment_path)
    ref_p = Path(ref_fa)
    out_p = Path(out_dir)
    if not aln_p.is_file():
        raise FileNotFoundError(f"Alignment file not found: {aln_p}")
    if not ref_p.is_file():
        raise FileNotFoundError(f"Reference FASTA not found: {ref_p}")
    out_p.mkdir(parents=True, exist_ok=True)

    bed_ivs: dict[str, list[tuple[int, int]]] | None = None
    eval_bed_bases = 0
    if eval_bed is not None:
        bed_p = Path(eval_bed)
        if not bed_p.is_file():
            raise FileNotFoundError(f"Evaluation BED not found: {bed_p}")
        bed_ivs = _CONFUSION_RATCHET.parse_bed_intervals(bed_p)
        eval_bed_bases = int(_CONFUSION_RATCHET.interval_union_bases(bed_ivs))

    bed_index = _build_bed_index(bed_ivs)
    wgs_cap_applied = bool(force_wgs) or (eval_bed_bases > WGS_TERRITORY_THRESHOLD_BP)

    truth_map = _load_vcf_record_map(
        Path(truth_vcf) if truth_vcf is not None else None,
        bed_ivs,
        paired_somatic=False,
        bed_index=bed_index,
    )
    arm_a_map = _load_vcf_record_map(
        Path(arm_a_vcf) if arm_a_vcf is not None else None,
        bed_ivs,
        paired_somatic=paired_somatic,
        bed_index=bed_index,
    )
    arm_b_map = _load_vcf_record_map(
        Path(arm_b_vcf) if arm_b_vcf is not None else None,
        bed_ivs,
        paired_somatic=paired_somatic,
        bed_index=bed_index,
    )

    truth_keys = set(truth_map.keys())
    a_pass = {k for k, v in arm_a_map.items() if v["is_pass"]}
    b_pass = {k for k, v in arm_b_map.items() if v["is_pass"]}
    primary_pass = b_pass if arm_b_vcf is not None else a_pass

    if truth_vcf is not None:
        fn_keys = truth_keys - primary_pass
        fp_keys = primary_pass - truth_keys
        imp_keys = ((b_pass & truth_keys) - a_pass) | ((a_pass - truth_keys) - b_pass)
        reg_keys = ((a_pass & truth_keys) - b_pass) | ((b_pass - truth_keys) - a_pass)
        tp_keys = primary_pass & truth_keys
    elif is_wt_blank:
        fn_keys = set()
        fp_keys = a_pass | b_pass
        imp_keys = a_pass - b_pass
        reg_keys = b_pass - a_pass
        tp_keys = set()
    else:
        fn_keys = set()
        fp_keys = set()
        imp_keys = b_pass - a_pass
        reg_keys = a_pass - b_pass
        tp_keys = a_pass & b_pass

    if wgs_cap_applied and arm_a_map:
        arm_a_contigs: set[str] = set()
        for ctg, _, _, _ in arm_a_map:
            arm_a_contigs.add(ctg)
            arm_a_contigs.add(ctg[3:] if ctg.startswith("chr") else f"chr{ctg}")
        imp_keys = {k for k in imp_keys if k[0] in arm_a_contigs}
        reg_keys = {k for k in reg_keys if k[0] in arm_a_contigs}

    all_candidate_keys: set[tuple[str, int, str, str]] = (
        truth_keys | set(arm_a_map.keys()) | set(arm_b_map.keys()) | set(explicit_loci)
    )
    explicit_set = set(explicit_loci)

    is_cram = aln_p.suffix.lower() == ".cram"
    open_mode = "rc" if is_cram else "rb"
    open_kwargs: dict[str, Any] = {"reference_filename": str(ref_p)} if is_cram else {}

    records: list[dict[str, Any]] = []
    loci_by_class: dict[str, int] = {}
    dropped_by_wgs_cap = 0
    windows_by_chrom: dict[str, list[tuple[int, int]]] = {}

    surviving_keys: list[tuple[str, int, str, str]] = []
    for key in sorted(all_candidate_keys, key=lambda x: (x[0], x[1], x[2], x[3])):
        is_fn = key in fn_keys
        is_imp = key in imp_keys
        is_reg = key in reg_keys
        is_fp = key in fp_keys
        is_priority = is_fn or is_imp or is_reg or is_fp or (key in explicit_set)
        if not is_priority and wgs_cap_applied:
            src_rec = arm_b_map.get(key) or arm_a_map.get(key) or truth_map.get(key) or {}
            vd = int(src_rec.get("vd") or 0)
            af_val = float(src_rec.get("af") or 0.0)
            if vd < WGS_CAP_MIN_VD and af_val < WGS_CAP_MIN_AF:
                dropped_by_wgs_cap += 1
                continue
        surviving_keys.append(key)

    def _wgs_priority_tier(k: tuple[str, int, str, str]) -> int:
        if k in explicit_set or k in reg_keys:
            return 0
        if k in imp_keys or k in fp_keys:
            return 1
        if k in fn_keys:
            return 2
        return 3

    minibam_keys: set[tuple[str, int, str, str]] | None = None
    if wgs_cap_applied:
        ranked_keys = sorted(
            surviving_keys,
            key=lambda k: (_wgs_priority_tier(k), k[0], k[1], k[2], k[3]),
        )
        max_loci = max(0, int(wgs_max_pileup_loci))
        if len(ranked_keys) > max_loci:
            dropped_by_wgs_cap += len(ranked_keys) - max_loci
            ranked_keys = ranked_keys[:max_loci]
        max_wins = max(0, int(wgs_max_minibam_windows))
        minibam_keys = set(ranked_keys[:max_wins])
        selected_keys = sorted(ranked_keys, key=lambda x: (x[0], x[1], x[2], x[3]))
    else:
        selected_keys = surviving_keys

    with pysam.AlignmentFile(str(aln_p), open_mode, **open_kwargs) as af:
        for key in selected_keys:
            chrom, pos1, ref_a, alt_a = key
            a_rec = arm_a_map.get(key)
            b_rec = arm_b_map.get(key)
            src_rec = b_rec or a_rec or truth_map.get(key) or {}

            is_fn = key in fn_keys
            is_imp = key in imp_keys
            is_reg = key in reg_keys
            is_fp = key in fp_keys
            is_tp = key in tp_keys
            is_priority = is_fn or is_imp or is_reg or is_fp or (key in explicit_set)

            vd = int(src_rec.get("vd") or 0)
            dp = int(src_rec.get("dp") or 0)
            af_val = float(src_rec.get("af") or 0.0)

            pileup_info = _collect_locus_pileup_forensics(
                af,
                chrom,
                pos1,
                ref_a,
                alt_a,
                single_primer=single_primer,
            )

            # On <= 60 Mb targets, non-priority background sites require ALT_raw >= 1
            if not is_priority and not wgs_cap_applied:
                if max(vd, int(pileup_info["raw_alt_count"])) < 1:
                    continue

            lclass = _primary_locus_class(is_fn, is_reg, is_imp, is_fp, is_tp)
            loci_by_class[lclass] = loci_by_class.get(lclass, 0) + 1

            row = {
                "dataset_id": dataset_id,
                "item_id": item_id,
                "arm_id": arm_id,
                "chrom": chrom,
                "pos": int(pos1),
                "ref": ref_a,
                "alt": alt_a,
                "locus_class": lclass,
                "is_fn": bool(is_fn),
                "is_imp": bool(is_imp),
                "is_reg": bool(is_reg),
                "is_fp": bool(is_fp),
                "is_wgs": bool(wgs_cap_applied),
                "arm_a_filter": str(a_rec["filter"]) if a_rec else "",
                "arm_b_filter": str(b_rec["filter"]) if b_rec else "",
                "vd": vd,
                "dp": dp,
                "af": af_val,
                "qual": src_rec.get("qual"),
                "status": str(src_rec.get("status") or ""),
                "var_type": str(src_rec.get("var_type") or ""),
                **pileup_info,
            }
            records.append(row)

            if minibam_keys is None or key in minibam_keys:
                bam_chrom = resolve_bam_contig(af, chrom)
                if bam_chrom is not None:
                    pos0 = max(0, pos1 - 1)
                    win_lo = max(0, pos0 - int(flank_bp))
                    win_hi = pos0 + max(1, len(ref_a)) + int(flank_bp)
                    windows_by_chrom.setdefault(bam_chrom, []).append((win_lo, win_hi))

        # Extract reads across merged forensic windows via indexed fetch -> coordinate-sorted mini-BAM
        stem = f"{dataset_id}.{item_id}.{arm_id}"
        minibam_path = out_p / f"{stem}.forensics.minibam.bam"
        seen_reads: set[tuple[Any, ...]] = set()
        extracted_records: list[pysam.AlignedSegment] = []

        for bam_chrom, raw_wins in sorted(windows_by_chrom.items()):
            merged_wins = _CONFUSION_RATCHET.merge_intervals(raw_wins)
            for w_lo, w_hi in merged_wins:
                for read in af.fetch(bam_chrom, w_lo, w_hi):
                    rkey = (
                        read.query_name,
                        read.flag,
                        read.reference_id,
                        read.reference_start,
                        read.cigarstring,
                        read.next_reference_id,
                        read.next_reference_start,
                    )
                    if rkey in seen_reads:
                        continue
                    seen_reads.add(rkey)
                    extracted_records.append(read)

        extracted_records.sort(
            key=lambda r: (
                r.reference_id if r.reference_id >= 0 else 1_000_000_000,
                r.reference_start if r.reference_start is not None else -1,
                r.query_name or "",
                r.flag,
            )
        )

        with pysam.AlignmentFile(str(minibam_path), "wb", header=af.header) as out_bam:
            for read in extracted_records:
                out_bam.write(read)

    pysam.index(str(minibam_path))
    minibam_bai_path = Path(f"{minibam_path}.bai")

    # Write ZSTD-compressed Forensics Parquet
    parquet_path = out_p / f"{dataset_id}.{item_id}.{arm_id}.forensics.parquet"
    cols_dict: dict[str, list[Any]] = {field.name: [] for field in FORENSICS_PARQUET_SCHEMA}
    for rec in records:
        for field in FORENSICS_PARQUET_SCHEMA:
            cols_dict[field.name].append(rec.get(field.name))

    table = pa.Table.from_pydict(cols_dict, schema=FORENSICS_PARQUET_SCHEMA)
    pq.write_table(table, parquet_path, compression="zstd")

    return ForensicsExtractResult(
        dataset_id=dataset_id,
        item_id=item_id,
        arm_id=arm_id,
        parquet_path=parquet_path,
        minibam_path=minibam_path,
        minibam_bai_path=minibam_bai_path,
        loci_total=len(records),
        loci_by_class=loci_by_class,
        reads_extracted=len(extracted_records),
        eval_bed_bases=eval_bed_bases,
        wgs_cap_applied=wgs_cap_applied,
        dropped_by_wgs_cap=dropped_by_wgs_cap,
        records=records,
    )


__all__ = [
    "DEFAULT_WGS_MAX_MINIBAM_WINDOWS",
    "DEFAULT_WGS_MAX_PILEUP_LOCI",
    "FORENSICS_PARQUET_SCHEMA",
    "WGS_CAP_MIN_AF",
    "WGS_CAP_MIN_VD",
    "WGS_TERRITORY_THRESHOLD_BP",
    "ForensicsExtractResult",
    "extract_unit_forensics_and_minibam",
]
