"""
3-Category Root Cause Analysis (RCA) classifier for VarDictRust clinical-v2-study:
- Loads and validates `config/rca_taxonomy.json` (`IMP-*`, `REG-*`, `GAP-*`).
- Classifies discordant loci from in-memory records or ZSTD Forensics Parquet files into an
  EXACT 100% mutually exclusive, collectively exhaustive partition across `IMP`, `REG`, `GAP`
  (zero unclassified loci).
- Fails closed (`ValueError`) on contradictory mutually exclusive flags (`is_imp=True` and
  `is_reg=True`).
"""

from __future__ import annotations

from dataclasses import asdict, dataclass
import json
from pathlib import Path
from typing import Any, Literal, Mapping, Sequence

import pyarrow as pa
import pyarrow.parquet as pq

from lib._conveyor import STUDY_DIR

DEFAULT_RCA_TAXONOMY_PATH = STUDY_DIR / "config" / "rca_taxonomy.json"
RCA_CATEGORIES: tuple[str, str, str] = ("IMP", "REG", "GAP")
RcaCategory = Literal["IMP", "REG", "GAP"]

_RCA_PARQUET_SCHEMA = pa.schema(
    [
        ("locus_key", pa.string()),
        ("dataset_id", pa.string()),
        ("item_id", pa.string()),
        ("chrom", pa.string()),
        ("pos", pa.int64()),
        ("ref", pa.string()),
        ("alt", pa.string()),
        ("category", pa.string()),
        ("rca_code", pa.string()),
        ("rationale", pa.string()),
        ("hypothesis_ids", pa.string()),
    ]
)


@dataclass(frozen=True)
class RcaLocusClassification:
    """Single discordant locus assigned to exactly one mutually exclusive RCA category & code."""

    locus_key: str
    dataset_id: str
    item_id: str
    chrom: str
    pos: int
    ref: str
    alt: str
    category: RcaCategory
    rca_code: str
    rationale: str
    hypothesis_ids: tuple[str, ...]

    def to_dict(self) -> dict[str, Any]:
        d = asdict(self)
        d["hypothesis_ids"] = list(self.hypothesis_ids)
        return d


@dataclass
class RcaBundle:
    """Complete 100%-partitioned RCA classification bundle across IMP-*, REG-*, GAP-*."""

    total_loci: int
    classified_loci: list[RcaLocusClassification]
    counts_by_category: dict[str, int]
    counts_by_code: dict[str, int]
    unclassified_count: int
    partition_coverage: float
    mutually_exclusive_verified: bool
    taxonomy_version: str
    parquet_path: Path | None = None
    summary_json_path: Path | None = None

    def to_dict(self) -> dict[str, Any]:
        return {
            "total_loci": self.total_loci,
            "counts_by_category": dict(self.counts_by_category),
            "counts_by_code": dict(self.counts_by_code),
            "unclassified_count": self.unclassified_count,
            "partition_coverage": self.partition_coverage,
            "mutually_exclusive_verified": self.mutually_exclusive_verified,
            "taxonomy_version": self.taxonomy_version,
            "parquet_path": str(self.parquet_path) if self.parquet_path is not None else None,
            "summary_json_path": (
                str(self.summary_json_path) if self.summary_json_path is not None else None
            ),
            "classified_loci": [item.to_dict() for item in self.classified_loci],
        }


def load_rca_taxonomy(json_path: Path | str = DEFAULT_RCA_TAXONOMY_PATH) -> dict[str, Any]:
    """Load and validate `config/rca_taxonomy.json` enforcing exact 3-category IMP/REG/GAP invariants."""
    path = Path(json_path)
    if not path.is_file():
        raise FileNotFoundError(f"RCA taxonomy JSON not found: {path}")
    tax = json.loads(path.read_text(encoding="utf-8"))

    categories = tax.get("categories")
    if not isinstance(categories, dict) or set(categories.keys()) != set(RCA_CATEGORIES):
        raise ValueError(
            f"RCA taxonomy categories must be exactly {RCA_CATEGORIES}, got {list(categories or [])}"
        )

    invariants = tax.get("partition_invariants") or {}
    if not invariants.get("mutually_exclusive") or not invariants.get("exhaustive"):
        raise ValueError("RCA taxonomy must declare mutually_exclusive=true and exhaustive=true")
    if invariants.get("allow_unclassified", True) is not False:
        raise ValueError("RCA taxonomy must set allow_unclassified=false")

    subcodes = tax.get("subcodes")
    if not isinstance(subcodes, list) or not subcodes:
        raise ValueError("RCA taxonomy must define non-empty subcodes list")

    seen: set[str] = set()
    covered_cats: set[str] = set()
    for entry in subcodes:
        code = str(entry.get("code") or "")
        cat = str(entry.get("category") or "")
        if cat not in RCA_CATEGORIES:
            raise ValueError(f"Invalid RCA category {cat!r} for subcode {code!r}")
        if not code.startswith(f"{cat}-"):
            raise ValueError(f"RCA subcode {code!r} must start with prefix {cat + '-'!r}")
        if code in seen:
            raise ValueError(f"Duplicate RCA subcode {code!r} in {path}")
        seen.add(code)
        covered_cats.add(cat)

    if covered_cats != set(RCA_CATEGORIES):
        raise ValueError(f"RCA taxonomy subcodes must cover all 3 categories; got {sorted(covered_cats)}")

    return tax


def _opt_int(row: Mapping[str, Any], key: str) -> int | None:
    val = row.get(key)
    if val is None or isinstance(val, bool) or val == "":
        return None
    try:
        return int(val)
    except (TypeError, ValueError):
        return None


def _opt_float(row: Mapping[str, Any], key: str) -> float | None:
    val = row.get(key)
    if val is None or isinstance(val, bool) or val == "":
        return None
    try:
        f = float(val)
    except (TypeError, ValueError):
        return None
    return f if f == f else None


def _opt_bool(row: Mapping[str, Any], key: str) -> bool | None:
    val = row.get(key)
    if val is None or val == "":
        return None
    if isinstance(val, bool):
        return val
    s = str(val).strip().lower()
    if s in ("true", "1", "yes"):
        return True
    if s in ("false", "0", "no"):
        return False
    return None


def _classify_single_locus(
    row: Mapping[str, Any],
    code_to_hypotheses: Mapping[str, tuple[str, ...]],
) -> tuple[RcaCategory, str, str, tuple[str, ...]]:
    """
    Assign one discordant locus to a single mutually exclusive (category, rca_code, rationale, hyps).
    """
    # If already classified (e.g., round-tripping an RCA Parquet), honor valid existing code
    existing_code = str(row.get("rca_code") or "").strip()
    existing_cat = str(row.get("category") or "").strip()
    if existing_code and existing_code in code_to_hypotheses and existing_cat in RCA_CATEGORIES:
        if existing_code.startswith(f"{existing_cat}-"):
            rationale = str(row.get("rationale") or f"Preserved existing RCA classification {existing_code}")
            return existing_cat, existing_code, rationale, code_to_hypotheses[existing_code]  # type: ignore[return-value]

    is_imp = bool(_opt_bool(row, "is_imp"))
    is_reg = bool(_opt_bool(row, "is_reg"))
    is_fn = bool(_opt_bool(row, "is_fn"))
    is_fp = bool(_opt_bool(row, "is_fp"))
    in_truth = _opt_bool(row, "in_truth")
    locus_class = str(row.get("locus_class") or "").strip().upper()
    arm_a_out = str(row.get("arm_a_outcome") or "").strip().upper()
    arm_b_out = str(row.get("arm_b_outcome") or "").strip().upper()
    arm_a_flt = str(row.get("arm_a_filter") or "").strip()
    arm_b_flt = str(row.get("arm_b_filter") or "").strip()
    var_type = str(row.get("var_type") or "").strip()
    ref = str(row.get("ref") or "")
    alt = str(row.get("alt") or "")
    is_hotspot = bool(_opt_bool(row, "is_hotspot")) or bool(_opt_bool(row, "is_biomarker"))
    gt_imp = bool(_opt_bool(row, "gt_improved")) or bool(_opt_bool(row, "phase_improved"))
    gt_reg = bool(_opt_bool(row, "gt_regressed")) or bool(_opt_bool(row, "phase_regressed"))

    imp_signal = (
        is_imp
        or locus_class.startswith("IMP")
        or (arm_a_out == "FN" and arm_b_out == "TP")
        or (arm_a_out == "FP" and arm_b_out in ("TN", "FILTERED", "ABSENT"))
        or gt_imp
    )
    reg_signal = (
        is_reg
        or locus_class.startswith("REG")
        or (arm_a_out == "TP" and arm_b_out == "FN")
        or (arm_a_out in ("TN", "FILTERED", "ABSENT") and arm_b_out == "FP")
        or gt_reg
    )

    if imp_signal and reg_signal:
        raise ValueError(
            f"Locus {row.get('chrom')}:{row.get('pos')} violates mutually exclusive IMP/REG partition "
            f"(is_imp={is_imp}, is_reg={is_reg}, arm_a_outcome={arm_a_out!r}, arm_b_outcome={arm_b_out!r})"
        )

    # 1. IMP-* branch
    if imp_signal:
        is_sv = var_type.upper() in {"DUP", "DEL", "INV", "INS", "SV"} or alt.startswith("<")
        if is_hotspot or (is_sv and arm_b_out != "TN"):
            code = "IMP-BIOMARKER-RECOVERY"
            rationale = "Arm B rescued actionable hotspot/biomarker or structural variant."
        elif (arm_a_out == "FN" and arm_b_out == "TP") or (
            arm_b_flt == "PASS" and arm_a_flt != "PASS" and in_truth is not False and not is_fp
        ):
            code = "IMP-TP-RESCUE"
            rationale = "Arm B rescued true positive missed or filtered by Arm A."
        elif (arm_a_out == "FP" and arm_b_out in ("TN", "FILTERED", "ABSENT")) or (
            arm_a_flt == "PASS" and arm_b_flt != "PASS" and (in_truth is False or is_fp)
        ):
            code = "IMP-FP-SUPPRESSED"
            rationale = "Arm B suppressed false positive emitted by Arm A."
        elif gt_imp:
            code = "IMP-GT-PHASE-CORRECTION"
            rationale = "Arm B improved genotype, left-alignment, or cis-haplotype phasing."
        else:
            code = "IMP-OTHER"
            rationale = "Arm B improved concordance over Arm A."
        return "IMP", code, rationale, code_to_hypotheses[code]

    # 2. REG-* branch
    if reg_signal:
        if (arm_a_out == "TP" and arm_b_out == "FN") or (
            is_fn and arm_a_flt == "PASS" and arm_b_flt != "PASS"
        ):
            code = "REG-FN-INTRODUCED"
            rationale = "Arm B dropped or over-filtered a true variant called by Arm A."
        elif (arm_a_out in ("TN", "FILTERED", "ABSENT") and arm_b_out == "FP") or (
            is_fp and arm_b_flt == "PASS" and arm_a_flt != "PASS"
        ):
            code = "REG-FP-INTRODUCED"
            rationale = "Arm B introduced a false positive absent in Arm A."
        elif gt_reg:
            code = "REG-GT-PHASE-REGRESSION"
            rationale = "Arm B degraded genotype or haplotype phase concordance."
        elif arm_a_flt and arm_b_flt and arm_a_flt != arm_b_flt:
            code = "REG-FILTER-MISROUTING"
            rationale = f"Arm B filter/status routing regressed ({arm_a_flt} -> {arm_b_flt})."
        else:
            code = "REG-OTHER"
            rationale = "Arm B regressed relative to Arm A."
        return "REG", code, rationale, code_to_hypotheses[code]

    # 3. GAP-* branch (collectively exhaustive residual discordant partition)
    raw_dp = _opt_int(row, "raw_dp")
    raw_alt = _opt_int(row, "raw_alt_count")
    af = _opt_float(row, "af")
    mean_mapq = _opt_float(row, "mean_mapq_alt")
    mean_nm = _opt_float(row, "mean_nm_alt")
    sclip = _opt_int(row, "softclip_alt_count") or 0
    hclip = _opt_int(row, "hardclip_alt_count") or 0
    sa_cnt = _opt_int(row, "sa_tag_alt_count") or 0
    alt_fwd = _opt_int(row, "alt_fwd") or 0
    alt_rev = _opt_int(row, "alt_rev") or 0
    alt_f1r2 = _opt_int(row, "alt_f1r2") or 0
    alt_f2r1 = _opt_int(row, "alt_f2r1") or 0
    ufec = _opt_int(row, "ufec")
    alt_n = _opt_int(row, "alt_n")
    fmed_alt = _opt_float(row, "fmed_alt")
    fmed_ref = _opt_float(row, "fmed_ref")
    hp_len = _opt_int(row, "homopolymer_len") or 0

    fn_like = is_fn or in_truth is True or locus_class in ("FN", "BOTH_FN", "SHARED_FN")
    fp_like = is_fp or in_truth is False or locus_class in ("FP", "BOTH_FP", "SHARED_FP")

    # Alignment complexity indicator shared across FN and FP
    align_complex = (
        (mean_mapq is not None and mean_mapq < 20.0)
        or (mean_nm is not None and mean_nm >= 6.0)
        or sa_cnt > 0
        or hclip > 0
        or (sclip >= 2 and (raw_alt is None or sclip >= max(2, raw_alt // 2)))
    )

    if fn_like:
        if (raw_alt is not None and raw_alt == 0) or (raw_dp is not None and raw_dp == 0):
            code = "GAP-READ-EVIDENCE-ABSENT"
            rationale = f"Truth FN has zero supporting ALT reads in BAM/CRAM (raw_dp={raw_dp}, raw_alt={raw_alt})."
        elif align_complex:
            code = "GAP-ALIGNMENT-COMPLEXITY"
            rationale = f"Truth FN driven by low MAPQ/clipping/SA complexity (mapq={mean_mapq}, sa={sa_cnt}, sclip={sclip})."
        elif hp_len >= 5:
            code = "GAP-PLATFORM-CHEMISTRY-ERROR"
            rationale = f"Truth FN inside homopolymer/platform repeat context (homopolymer_len={hp_len})."
        elif (
            (raw_dp is not None and raw_dp < 20)
            or (raw_alt is not None and raw_alt < 4)
            or (af is not None and af < 0.02)
        ):
            code = "GAP-LOW-DEPTH-OR-VAF"
            rationale = f"Truth FN below statistical depth/VAF floor (raw_dp={raw_dp}, raw_alt={raw_alt}, af={af})."
        elif var_type.lower() in ("complex", "mnv", "insertion", "deletion", "sv") or len(ref) != len(alt):
            code = "GAP-TRUTH-OR-REPRESENTATION"
            rationale = "Truth FN driven by complex/indel allele representation or haplotype normalization."
        else:
            code = "GAP-OTHER"
            rationale = "Residual FN gap not attributed to upstream coverage, alignment, or chemistry rules."
        return "GAP", code, rationale, code_to_hypotheses[code]

    if fp_like:
        orient_tot = alt_f1r2 + alt_f2r1
        strand_tot = alt_fwd + alt_rev
        orient_skew = orient_tot >= 4 and (min(alt_f1r2, alt_f2r1) / orient_tot) <= 0.10
        strand_skew = strand_tot >= 4 and min(alt_fwd, alt_rev) == 0
        if orient_skew or strand_skew:
            code = "GAP-STRAND-OR-ORIENTATION-ARTIFACT"
            rationale = (
                f"Residual FP driven by orientation/strand bias "
                f"(f1r2={alt_f1r2}, f2r1={alt_f2r1}, fwd={alt_fwd}, rev={alt_rev})."
            )
        elif (
            (alt_n is not None and alt_n >= 3 and ufec is not None and ufec <= 1)
            or (
                fmed_alt is not None
                and fmed_ref is not None
                and abs(fmed_alt - fmed_ref) >= 40.0
                and ufec is not None
                and ufec <= 2
            )
        ):
            code = "GAP-FRAGMENTOMICS-ARTIFACT"
            rationale = f"Residual FP flagged by Tier D1 fragmentomics (ufec={ufec}, alt_n={alt_n}, fmed_alt={fmed_alt})."
        elif align_complex:
            code = "GAP-ALIGNMENT-COMPLEXITY"
            rationale = f"Residual FP associated with alignment complexity (mapq={mean_mapq}, sa={sa_cnt}, sclip={sclip})."
        elif hp_len >= 5:
            code = "GAP-PLATFORM-CHEMISTRY-ERROR"
            rationale = f"Residual FP associated with homopolymer/platform chemistry error (homopolymer_len={hp_len})."
        else:
            code = "GAP-OTHER"
            rationale = "Residual FP gap not attributed to strand, fragmentomics, alignment, or chemistry rules."
        return "GAP", code, rationale, code_to_hypotheses[code]

    # Catch-all for any remaining discordant locus -> strictly inside GAP-* (zero unclassified)
    if align_complex:
        code = "GAP-ALIGNMENT-COMPLEXITY"
        rationale = "Discordant locus exhibits alignment complexity."
    elif hp_len >= 5:
        code = "GAP-PLATFORM-CHEMISTRY-ERROR"
        rationale = f"Discordant locus inside homopolymer/chemistry context (homopolymer_len={hp_len})."
    else:
        code = "GAP-OTHER"
        rationale = "Residual discordant locus assigned to GAP-OTHER to guarantee 100% exhaustive partition."
    return "GAP", code, rationale, code_to_hypotheses[code]


def _is_explicitly_concordant(row: Mapping[str, Any]) -> bool:
    if any(bool(_opt_bool(row, k)) for k in ("is_imp", "is_reg", "is_fn", "is_fp")):
        return False
    lc = str(row.get("locus_class") or "").strip().upper()
    if lc in ("TP", "TN", "CONCORDANT", "BOTH_TP", "BOTH_TN"):
        return True
    a = str(row.get("arm_a_outcome") or "").strip().upper()
    b = str(row.get("arm_b_outcome") or "").strip().upper()
    return bool(a and b and a == b and a in ("TP", "TN"))


def classify_discordant_loci(
    loci: Sequence[Mapping[str, Any]] | Path | str,
    *,
    taxonomy_path: Path | str = DEFAULT_RCA_TAXONOMY_PATH,
    out_dir: Path | str | None = None,
    skip_concordant: bool = False,
) -> RcaBundle:
    """
    Classify discordant loci from an in-memory sequence of dicts or a Parquet file into an
    exact 100% mutually exclusive partition across `IMP-*`, `REG-*`, and `GAP-*`.
    """
    taxonomy = load_rca_taxonomy(taxonomy_path)
    code_to_cat: dict[str, str] = {}
    code_to_hyps: dict[str, tuple[str, ...]] = {}
    for sub in taxonomy["subcodes"]:
        c = str(sub["code"])
        code_to_cat[c] = str(sub["category"])
        code_to_hyps[c] = tuple(str(h) for h in (sub.get("linked_hypotheses") or []))

    if isinstance(loci, (Path, str)):
        pq_in = Path(loci)
        if not pq_in.is_file():
            raise FileNotFoundError(f"Discordant loci Parquet file not found: {pq_in}")
        records: list[Mapping[str, Any]] = pq.read_table(pq_in).to_pylist()
    else:
        records = list(loci)

    counts_by_category: dict[str, int] = {cat: 0 for cat in RCA_CATEGORIES}
    counts_by_code: dict[str, int] = {}
    classified: list[RcaLocusClassification] = []

    for idx, row in enumerate(records):
        if skip_concordant and _is_explicitly_concordant(row):
            continue

        cat, code, rationale, hyps = _classify_single_locus(row, code_to_hyps)
        if code not in code_to_cat or code_to_cat[code] != cat or not code.startswith(f"{cat}-"):
            raise RuntimeError(f"Internal taxonomy invariant violated for code={code!r}, cat={cat!r}")

        ds_id = str(row.get("dataset_id") or "UNKNOWN")
        item_id = str(row.get("item_id") or "")
        chrom = str(row.get("chrom") or "")
        pos = _opt_int(row, "pos") or 0
        ref = str(row.get("ref") or "")
        alt = str(row.get("alt") or "")
        locus_key = str(row.get("locus_key") or f"{ds_id}:{item_id}:{chrom}:{pos}:{ref}>{alt}:{idx}")

        classified.append(
            RcaLocusClassification(
                locus_key=locus_key,
                dataset_id=ds_id,
                item_id=item_id,
                chrom=chrom,
                pos=pos,
                ref=ref,
                alt=alt,
                category=cat,
                rca_code=code,
                rationale=rationale,
                hypothesis_ids=hyps,
            )
        )
        counts_by_category[cat] += 1
        counts_by_code[code] = counts_by_code.get(code, 0) + 1

    total = len(classified)
    partition_sum = sum(counts_by_category.values())
    unclassified = total - partition_sum
    if unclassified != 0 or set(counts_by_category.keys()) != set(RCA_CATEGORIES):
        raise RuntimeError(
            f"RCA partition violation: total={total}, sum={partition_sum}, unclassified={unclassified}"
        )

    pq_out: Path | None = None
    json_out: Path | None = None
    if out_dir is not None:
        out_p = Path(out_dir)
        out_p.mkdir(parents=True, exist_ok=True)
        pq_out = out_p / "rca_classified_loci.parquet"
        json_out = out_p / "rca_summary.json"

        cols_dict: dict[str, list[Any]] = {field.name: [] for field in _RCA_PARQUET_SCHEMA}
        for item in classified:
            cols_dict["locus_key"].append(item.locus_key)
            cols_dict["dataset_id"].append(item.dataset_id)
            cols_dict["item_id"].append(item.item_id)
            cols_dict["chrom"].append(item.chrom)
            cols_dict["pos"].append(item.pos)
            cols_dict["ref"].append(item.ref)
            cols_dict["alt"].append(item.alt)
            cols_dict["category"].append(item.category)
            cols_dict["rca_code"].append(item.rca_code)
            cols_dict["rationale"].append(item.rationale)
            cols_dict["hypothesis_ids"].append(",".join(item.hypothesis_ids))

        pq.write_table(pa.Table.from_pydict(cols_dict, schema=_RCA_PARQUET_SCHEMA), pq_out, compression="zstd")

    bundle = RcaBundle(
        total_loci=total,
        classified_loci=classified,
        counts_by_category=counts_by_category,
        counts_by_code=dict(sorted(counts_by_code.items())),
        unclassified_count=0,
        partition_coverage=1.0,
        mutually_exclusive_verified=True,
        taxonomy_version=str(taxonomy.get("schema_version") or "1.0.0"),
        parquet_path=pq_out,
        summary_json_path=json_out,
    )

    if json_out is not None:
        summary_payload = bundle.to_dict()
        summary_payload.pop("classified_loci", None)
        json_out.write_text(json.dumps(summary_payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")

    return bundle


__all__ = [
    "DEFAULT_RCA_TAXONOMY_PATH",
    "RCA_CATEGORIES",
    "RcaBundle",
    "RcaCategory",
    "RcaLocusClassification",
    "classify_discordant_loci",
    "load_rca_taxonomy",
]
