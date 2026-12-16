"""
VarDictRust clinical-v2-study caller-arm builder enforcing exact CLI contracts:
- BED8 / -a / -sp guard (PR #212): only emit -a / -sp / --preset amplicon when
  validate_bed8_for_amplicon(bed_path) is True; route 4-col BEDs (incl. C06-D4
  PRJNA754686 MOESM10) via --compat=off without -a.
- WGS INFO/END & -R / -z guards (cli.rs:2165, regions.rs:1187): forbid -E and
  --no-end on Arm A WGS SVs, and forbid -z whenever -R is used.
- Index flags guard (lib.rs:6422-6458): suppress --tbi/--csi on --emit-intermediate,
  -i/--splice, -h/--header, or -p; forbid simultaneous --tbi + --csi; require
  .vcf.gz/.bgz --output whenever --tbi or --csi is set.
- Never emit --pass-only; always emit --stats-json; use =-attached --hotspot=,
  --orientation-bias=, --noise-model=.
- Builds Arm A, Arm B1, Arm B1_gateG, Arm B2 (verbatim Config::from_preset;
  preset=None on C09/C10/C17), Arm B2_cal, targeted sub-arms, published-first
  Arm SoC (<= 2 Mb local-only external callers), UC-1..UC-14 Hybrid 2A+2C grids,
  and same-FASTA L0 -b multi-BAM joins.
"""

from __future__ import annotations

from dataclasses import dataclass
import os
from pathlib import Path
import re
import secrets
import shutil
from typing import Any, Literal, Mapping, Sequence

from lib._conveyor import REPO_ROOT, STUDY_DIR, resolve_cache_paths, validate_media_backups_path
from lib.cohort_stager import (
    C06D4_MOESM10_BED,
    C06D4_PRJNA754686_DEST_PREFIX,
    CohortRow,
)

ALIGNMENT_SUFFIXES: tuple[str, ...] = (".bam", ".cram")
BGZF_VCF_SUFFIXES: tuple[str, ...] = (".vcf.gz", ".bgz")
ENGINE_TAG_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]{0,127}$")
ARM_TOKEN_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_-]{0,127}$")
DEFAULT_BASELINE_SEED_ARMS: tuple[str, ...] = ("Arm_A", "Arm_SoC")

# Reference contig-1 lengths for default unmasked WGS -R <chr>:1-<len> spans
DEFAULT_CONTIG_SPAN_BY_REF: dict[str, str] = {
    "GRCh38.d1.vd1": "chr1:1-248956422",
    "GRCh38_GIABv3": "chr1:1-248956422",
    "GRCh38.d1.vd1_plus_IS_decoys": "chr1:1-248956422",
    "hs37d5": "1:1-249250621",
}

# Published-first vs <= 2 Mb local-only Arm SoC descriptors
SOC_LOCAL_2MB_CALLERS: dict[str, tuple[str, str]] = {
    "C04-D4": ("mutect2", "Local Mutect2 LearnReadOrientationModel strictly <= 2 Mb cancer-driver exons"),
    "C08-D3": ("filt3r", "Local FiLT3r AML FLT3-ITD locus comparator (<= 2 Mb myeloid panel)"),
    "C09": ("crispresso2", "Local CRISPResso2 strictly on <= 2 Mb CRISPR target amplicons"),
    "C14-D3": ("lofreq", "Local LoFreq + Mutect2 strictly on <= 2 Mb FFPE oncopanel"),
    "C14-D4": ("mutect2", "Local Mutect2 LearnReadOrientationModel strictly <= 2 Mb cancer-driver exons"),
    "C15": ("ont-modkit", "Local ont-modkit pileup --partition-tag HP methylation comparator"),
    "C16": ("ont-modkit", "Local ont-modkit pileup --partition-tag HP methylation comparator"),
    "HPC-5": ("msisensor-pro", "Local MSIsensor-pro strictly on <= 2 Mb dMMR/MSS panel"),
    "HPC-7": ("crispresso2", "Local CRISPResso2 strictly on <= 2 Mb CRISPR mock/edited amplicons"),
}

# UC-1..UC-14 Hybrid 2A + 2C tuning grid parameter overrides
USECASE_TUNING_GRIDS: dict[str, tuple[tuple[str, tuple[str, ...]], ...]] = {
    "UC-1": (
        ("2A_af005_dp10", ("-f", "0.05", "--vcf-min-depth", "10")),
        ("2C_af010_q22", ("-f", "0.10", "--vcf-qmean", "22.5")),
    ),
    "UC-2": (
        ("2A_af002_dp20", ("--vcf-af", "0.02", "--vcf-min-depth", "20")),
        ("2C_af005_vd4", ("--vcf-af", "0.05", "--vcf-min-vd", "4")),
    ),
    "UC-3": (
        ("2A_V005_af005", ("-V", "0.05", "--vcf-af", "0.05")),
        ("2C_V002_pval001", ("-V", "0.02", "--paired-strict", "--vcf-pval", "0.01")),
    ),
    "UC-4": (
        ("2A_ob_learn_vd4", ("--orientation-bias=learn", "--vcf-min-vd", "4")),
        ("2C_ob_fdr002_V003", ("--orientation-bias=learn:0.02", "-V", "0.03")),
    ),
    "UC-5": (
        ("2A_amp_vd5", ("--vcf-af", "0.01", "--vcf-min-vd", "5")),
        ("2C_amp_dp50_q25", ("--vcf-min-depth", "50", "--vcf-qmean", "25.0")),
    ),
    "UC-6": (
        ("2A_spe_af001_vd3", ("-f", "0.01", "--vcf-min-vd", "3")),
        ("2C_spe_af0005_vd4", ("-f", "0.005", "--vcf-min-vd", "4")),
    ),
    "UC-7": (
        ("2A_ctdna_vd4_q25", ("--vcf-min-vd", "4", "--vcf-qmean", "25.0")),
        ("2C_ctdna_hs_solid", ("--hotspot=builtin-solid", "--orientation-bias=learn")),
    ),
    "UC-8": (
        ("2A_sv_L1000_I50", ("-L", "1000", "-I", "50")),
        ("2C_sv_chimeric_deldup", ("--chimeric", "--deldupvar")),
    ),
    "UC-9": (
        ("2A_crispr_flank50", ("-j", "50")),
        ("2C_crispr_flank100", ("-j", "100")),
    ),
    "UC-10": (
        ("2A_splice_default", ()),
        ("2C_splice_q20", ("-q", "20")),
    ),
    "UC-11": (
        ("2A_chem_nm005", ("--noise-model=0.005",)),
        ("2C_chem_nm_annot", ("--noise-model=annotate",)),
    ),
    "UC-12": (
        ("2A_tile_100k", ("--tile-size", "100000")),
        ("2C_tile_untiled_10m", ("--tile-size", "10000000")),
    ),
    "UC-13": (
        ("2A_umi_hs_solid", ("--hotspot=builtin-solid", "--vcf-min-vd", "2")),
        ("2C_umi_V0002_all", ("-V", "0.002", "--vcf-all-alleles")),
    ),
    "UC-14": (
        ("2A_ffpe_lr_nm005", ("--noise-model=0.005", "--orientation-bias=learn")),
        ("2C_ffpe_lr_fdr002", ("--orientation-bias=learn:0.02",)),
    ),
}

HEME_DATASETS: frozenset[str] = frozenset({"C06-D2", "C06-D4", "C08-D3"})
PAIRED_SOMATIC_DATASETS: frozenset[str] = frozenset(
    {
        "C03-D1",
        "C03-D2",
        "C03-D3",
        "C03-D4",
        "C04-D1",
        "C04-D2",
        "C04-D4",
        "C05-D3",
        "C07-D4",
        "C08-D1",
        "C11-D1",
        "C11-D2",
        "C11-D3",
        "C12-D4",
        "C14-D1",
        "C14-D2",
        "C15-D3",
        "C15-D4",
        "C16-D2",
        "C16-D4",
        "C17-D3",
        "HPC-2",
        "HPC-8a",
        "HPC-8b",
        "HPC-9a",
        "HPC-9b",
    }
)


@dataclass(frozen=True)
class ArmInvocation:
    """Single concrete invocation descriptor for a VarDictRust arm or SoC comparator."""

    arm_id: str
    dataset_id: str
    item_id: str
    argv: list[str]
    out_path: Path
    stats_json_path: Path
    expected_unsupported: bool
    mode: str
    ref_fasta_id: str
    notes: str


def validate_bed8_for_amplicon(bed_path: Path | str) -> bool:
    """
    Return True iff bed_path exists, has >= 1 non-comment BED row, and EVERY data row
    has >= 8 tab columns with integer coordinates satisfying col2 <= col7 <= col8 <= col3.
    """
    path = Path(bed_path)
    if not path.is_file():
        return False

    row_count = 0
    try:
        with open(path, "r", encoding="utf-8") as fh:
            for raw_line in fh:
                line = raw_line.strip()
                if not line or line.startswith(("#", "track ", "browser ")):
                    continue
                cols = line.split("\t")
                if len(cols) < 8:
                    return False
                try:
                    c2 = int(cols[1])
                    c3 = int(cols[2])
                    c7 = int(cols[6])
                    c8 = int(cols[7])
                except ValueError:
                    return False
                if c2 > c3 or c7 > c8 or c7 < c2 or c8 > c3:
                    return False
                row_count += 1
    except OSError:
        return False

    return row_count > 0


def _resolve_bed_path(
    raw_bed: str | None,
    prestage_dir: Path,
) -> Path | None:
    if not raw_bed:
        return None
    p = Path(raw_bed)
    if p.is_absolute():
        return p
    for base in (prestage_dir, STUDY_DIR, REPO_ROOT):
        cand = base / raw_bed
        if cand.is_file():
            return cand
    return prestage_dir / raw_bed


def _resolve_item_alignment_path(item: Mapping[str, Any], prestage_dir: Path) -> Path | None:
    explicit = item.get("bam_path")
    if explicit:
        return Path(str(explicit))
    dest = str(item.get("dest") or "")
    if not dest:
        return None
    if not dest.endswith(ALIGNMENT_SUFFIXES):
        return None
    p = Path(dest)
    if p.is_absolute():
        return p
    cleaned = dest[len("prestage/") :] if dest.startswith("prestage/") else dest
    return prestage_dir / cleaned


def _resolve_fasta_path(ref_fasta_id: str, references: Mapping[str, Any]) -> str:
    ref_entry = references.get(ref_fasta_id)
    if isinstance(ref_entry, Mapping) and ref_entry.get("fasta_path"):
        return str(ref_entry["fasta_path"])
    if isinstance(ref_entry, str) and ref_entry:
        return ref_entry
    raise ValueError(f"Unknown ref_fasta_id {ref_fasta_id!r} in references map")


def validate_engine_tag(engine_tag: str) -> str:
    """Validate a candidate engine_tag for safe isolated runs/<engine_tag>/ paths."""
    tag = str(engine_tag or "").strip()
    if not tag or "/" in tag or "\\" in tag or ".." in tag or not ENGINE_TAG_RE.match(tag):
        raise ValueError(
            f"Invalid engine_tag {engine_tag!r}; expected safe identifier matching {ENGINE_TAG_RE.pattern}"
        )
    return tag


def resolve_run_layout(
    cache_dir: Path | str,
    engine_tag: str | None = None,
) -> dict[str, Path]:
    """
    Resolve run output paths for legacy default runs (engine_tag=None) or isolated
    versioned runs under `$STUDY_CACHE_DIR/runs/<engine_tag>/{calls,stats,results,checkpoint_ledger.jsonl}`.
    """
    study_root, _ = resolve_cache_paths(cache_dir)
    if engine_tag is None or engine_tag == "":
        run_root = study_root
    else:
        tag = validate_engine_tag(engine_tag)
        run_root = validate_media_backups_path(study_root / "runs" / tag, label="run_root")
    return {
        "run_root": run_root,
        "calls_dir": run_root / "calls",
        "stats_dir": run_root / "stats",
        "results_dir": run_root / "results",
        "soc_dir": run_root / "soc",
        "ledger_path": run_root / "checkpoint_ledger.jsonl",
    }


def _normalize_preset_token(token: str) -> str:
    s = str(token).strip()
    s = re.sub(r"([a-z0-9])([A-Z])", r"\1-\2", s)
    return s.replace("_", "-").lower()


def _parse_arms_filter(arms_filter: Sequence[str] | str | None) -> set[str] | None:
    if arms_filter is None:
        return None
    if isinstance(arms_filter, str):
        raw_tokens = [tok.strip() for tok in arms_filter.split(",")]
        if any(tok == "" for tok in raw_tokens):
            raise ValueError(f"Invalid arms_filter {arms_filter!r}: empty token")
    else:
        raw_tokens = [str(tok).strip() for tok in arms_filter]
    if not raw_tokens:
        raise ValueError("arms_filter must be non-empty when provided")
    cleaned: set[str] = set()
    for tok in raw_tokens:
        if not tok or not ARM_TOKEN_RE.match(tok):
            raise ValueError(f"Invalid arm token in arms_filter: {tok!r}")
        cleaned.add(tok)
    return cleaned


def _arm_matches_filter(arm_id: str, allowed_arms: set[str] | None) -> bool:
    if allowed_arms is None:
        return True
    if arm_id in allowed_arms:
        return True
    if "Arm_SoC" in allowed_arms and arm_id.startswith("Arm_SoC_"):
        return True
    if "SubArms" in allowed_arms and arm_id.startswith("SubArm_"):
        return True
    if "UC" in allowed_arms and arm_id.startswith("UC-"):
        return True
    return False


def _select_arm_b2_preset(
    cohort: CohortRow,
    bed8_valid: bool,
    available_presets: Sequence[str] | None = None,
) -> str | None:
    """
    Return verbatim Config::from_preset token or None.
    When available_presets is None, preserves exact v1.3.0 6-preset routing (strictly None on
    C09/C10/C17 and non-BED8 amplicons). When available_presets is supplied, auto-routes
    future `rna`, `crispr`, `umi-duplex`, and `germline`/`somatic` presets when available
    while still enforcing the BED8 guard on C05/C06.
    """
    claim = cohort.claim_id
    ds = cohort.dataset_id

    if available_presets is None:
        if claim in ("C09", "C10", "C17") or ds == "HPC-7":
            return None
        if claim in ("C05", "C06"):
            return "amplicon" if bed8_valid else None
        if claim in ("C01", "C03", "C11", "C12") or ds in ("C08-D1", "C08-D2", "C08-D4", "HPC-1", "HPC-3", "HPC-6a", "HPC-6b"):
            return "wgs"
        if claim == "C02" or ds in ("C04-D1", "C04-D2", "C04-D4", "C14-D1", "C14-D2", "C14-D4", "HPC-2", "HPC-4"):
            return "wes"
        if claim in ("C07", "C13", "C18") or ds in ("C04-D3", "C08-D3", "C14-D3", "HPC-5"):
            return "ctdna"
        if claim == "C15" or ds.startswith("HPC-8"):
            return "hifi"
        if claim == "C16" or ds.startswith("HPC-9"):
            return "ont"
        return None

    avail_map: dict[str, str] = {}
    for raw in available_presets:
        norm = _normalize_preset_token(raw)
        if not norm:
            continue
        avail_map[norm] = norm
        compact = norm.replace("-", "")
        avail_map.setdefault(compact, norm)

    def _pick(*candidates: str) -> str | None:
        for cand in candidates:
            norm = _normalize_preset_token(cand)
            if norm in avail_map:
                return avail_map[norm]
            compact = norm.replace("-", "")
            if compact in avail_map:
                return avail_map[compact]
        return None

    if claim == "C09" or ds == "HPC-7":
        return _pick("crispr")
    if claim in ("C10", "C17"):
        return _pick("rna")
    if claim in ("C05", "C06"):
        return _pick("amplicon") if bed8_valid else None
    if claim == "C15" or ds.startswith("HPC-8"):
        return _pick("hifi")
    if claim == "C16" or ds.startswith("HPC-9"):
        return _pick("ont")
    if claim == "C13" or cohort.library_prep == "DUPLEX_UMI_CAPTURE":
        return _pick("umi-duplex", "ctdna")
    if claim in ("C07", "C18") or ds in ("C04-D3", "C08-D3", "C14-D3", "HPC-5"):
        return _pick("ctdna")
    if claim == "C01" or ds == "HPC-1":
        return _pick("germline", "wgs")
    if claim == "C02" or ds == "HPC-4":
        return _pick("germline", "wes")
    if claim == "C03" or ds in ("C08-D1", "C11-D1", "C11-D2", "C11-D3", "C12-D4", "HPC-6a", "HPC-6b"):
        return _pick("somatic", "wgs")
    if ds in ("C04-D1", "C04-D2", "C04-D4", "C14-D1", "C14-D2", "C14-D4", "HPC-2"):
        return _pick("somatic", "wes")
    if claim in ("C11", "C12") or ds in ("C08-D2", "C08-D4", "HPC-3"):
        if cohort.specimen_biological_class == "EBV_LCL":
            return _pick("germline", "wgs")
        return _pick("somatic", "wgs")
    return None


def _validate_vardictrust_argv(
    argv: Sequence[str],
    *,
    arm_id: str,
    bed8_valid: bool,
    is_wgs_sv_arm_a: bool = False,
) -> None:
    """Fail-closed verifier enforcing every VarDictRust CLI contract before returning an invocation."""
    if "--pass-only" in argv or "--vcfpass" in argv:
        raise ValueError(f"{arm_id}: --pass-only/--vcfpass is strictly forbidden")

    if "--stats-json" not in argv:
        raise ValueError(f"{arm_id}: --stats-json <path> is mandatory on every VarDictRust invocation")

    for eq_flag in ("--hotspot", "--orientation-bias", "--noise-model"):
        if eq_flag in argv:
            raise ValueError(f"{arm_id}: {eq_flag} must be passed as '='-attached ({eq_flag}=<SPEC>)")

    uses_region = (
        "-R" in argv
        or "--region" in argv
        or any(tok.startswith("--region=") for tok in argv)
    )
    if uses_region:
        if "-z" in argv or any(tok.startswith("-z=") for tok in argv):
            raise ValueError(f"{arm_id}: -z is forbidden whenever -R/--region is used (regions.rs:1187)")
        if "-E" in argv or "--no-end" in argv or "--noend" in argv:
            raise ValueError(f"{arm_id}: -E/--no-end is forbidden with -R WGS regions (cli.rs:2165)")

    if is_wgs_sv_arm_a and ("-E" in argv or "--no-end" in argv or "--noend" in argv):
        raise ValueError(f"{arm_id}: -E/--no-end is forbidden on Arm A WGS SVs (preserves INFO/END)")

    uses_amplicon_flag = (
        "-a" in argv
        or any(tok.startswith("-a=") or tok.startswith("--amplicon") for tok in argv)
        or "-sp" in argv
        or "--amplicon-single-primer" in argv
        or ("--preset" in argv and argv[argv.index("--preset") + 1] == "amplicon")
    )
    if uses_amplicon_flag and not bed8_valid:
        raise ValueError(f"{arm_id}: -a/-sp/--preset amplicon requires a validated 8-col amplicon BED")

    has_tbi = "--tbi" in argv or "--index" in argv
    has_csi = "--csi" in argv
    if has_tbi and has_csi:
        raise ValueError(f"{arm_id}: --tbi and --csi cannot be combined (lib.rs:6423)")

    non_vcf_mode = any(tok in argv for tok in ("--emit-intermediate", "-i", "--splice", "-h", "--header", "-p"))
    if non_vcf_mode and (has_tbi or has_csi):
        raise ValueError(
            f"{arm_id}: --tbi/--csi must be suppressed with --emit-intermediate, -i/--splice, -h/--header, or -p"
        )
    if has_tbi or has_csi:
        if "--output" not in argv:
            raise ValueError(f"{arm_id}: --tbi/--csi requires --output <PATH>")
        out_val = argv[argv.index("--output") + 1]
        if out_val == "-" or not out_val.endswith(BGZF_VCF_SUFFIXES):
            raise ValueError(f"{arm_id}: --tbi/--csi requires .vcf.gz or .bgz --output, got {out_val!r}")


def _assemble_vardictrust_argv(
    *,
    bin_path: Path,
    fasta_path: str,
    bam_spec: str,
    sample_name: str,
    out_path: Path,
    stats_json_path: Path,
    compat: str | None = None,
    preset: str | None = None,
    bed_path: Path | None = None,
    bed8_valid: bool = False,
    region: str | None = None,
    amplicon_spec: str | None = None,
    single_primer: bool = False,
    splice_mode: bool = False,
    pileup_mode: bool = False,
    pileup_sort: bool = False,
    emit_intermediate: bool = False,
    column_header: bool = False,
    index_kind: str | None = "tbi",
    extra_args: Sequence[str] = (),
    arm_id: str = "Arm",
    is_wgs_sv_arm_a: bool = False,
) -> list[str]:
    argv: list[str] = [str(bin_path), "-G", fasta_path, "-b", bam_spec, "-N", sample_name]

    if preset is not None:
        argv.extend(["--preset", preset])
    elif compat is not None:
        argv.append(f"--compat={compat}")

    if bed_path is not None and region is None:
        if bed8_valid:
            if preset != "amplicon" and amplicon_spec is not None:
                argv.append(f"-a={amplicon_spec}")
            if single_primer:
                argv.append("-sp")
            if preset is None:
                argv.append("-z")
        else:
            # 4-col capture BED: never emit -a / -sp / --preset amplicon
            if preset is None:
                argv.extend(["-c", "1", "-S", "2", "-E", "3", "-g", "4", "-z"])
    elif region is not None:
        # 1-based -R region: NEVER pass -z, -E, or --no-end
        argv.extend(["-R", region])

    if splice_mode:
        argv.append("-i")
    if emit_intermediate or pileup_mode or pileup_sort:
        argv.append("--emit-intermediate")
    if pileup_mode:
        argv.append("-p")
    if pileup_sort:
        argv.append("--pileup-sort")
    if column_header:
        argv.append("-h")

    for tok in extra_args:
        argv.append(str(tok))

    argv.extend(["--output", str(out_path), "--stats-json", str(stats_json_path)])

    # Suppress --tbi/--csi whenever intermediate/splice/header/pileup or non-BGZF VCF output
    non_vcf = splice_mode or emit_intermediate or pileup_mode or pileup_sort or column_header
    if not non_vcf and str(out_path).endswith(BGZF_VCF_SUFFIXES):
        if index_kind == "tbi":
            argv.append("--tbi")
        elif index_kind == "csi":
            argv.append("--csi")

    if bed_path is not None and region is None:
        argv.append(str(bed_path))

    _validate_vardictrust_argv(
        argv,
        arm_id=arm_id,
        bed8_valid=bed8_valid,
        is_wgs_sv_arm_a=is_wgs_sv_arm_a,
    )
    return argv


def _pair_or_singleton_units(
    cohort: CohortRow,
    item_entries: Sequence[Mapping[str, Any]],
    prestage_dir: Path,
) -> list[dict[str, Any]]:
    """
    Collapse alignment items into calling units (paired tumor|normal when paired somatic
    cohort has matching tumor & normal items on the same ref_fasta_id; otherwise single-sample).
    """
    aln_items: list[tuple[Mapping[str, Any], Path]] = []
    for it in item_entries:
        p = _resolve_item_alignment_path(it, prestage_dir)
        if p is not None:
            aln_items.append((it, p))

    if not aln_items:
        return []

    is_paired_cohort = cohort.dataset_id in PAIRED_SOMATIC_DATASETS
    if is_paired_cohort and len(aln_items) >= 2:
        tumors: list[tuple[Mapping[str, Any], Path]] = []
        normals: list[tuple[Mapping[str, Any], Path]] = []
        for it, p in aln_items:
            iid = str(it.get("id") or "")
            if any(tok in iid for tok in ("_N_", "_N-", "Normal", "BL_", "HCC1395BL", "COLO829R", "_NP_")) or iid.endswith(("_N", "Normal")):
                normals.append((it, p))
            else:
                tumors.append((it, p))
        if tumors and normals:
            units: list[dict[str, Any]] = []
            for idx, (t_it, t_p) in enumerate(tumors):
                t_ref = str(t_it.get("ref_fasta_id") or cohort.ref_fasta_ids[0])
                matching_n = [n for n in normals if str(n[0].get("ref_fasta_id") or t_ref) == t_ref]
                if matching_n:
                    n_it, n_p = matching_n[min(idx, len(matching_n) - 1)]
                    units.append(
                        {
                            "item_id": f"{t_it.get('id', 'T')}_vs_{n_it.get('id', 'N')}",
                            "bam_spec": f"{t_p}|{n_p}",
                            "sample_name": f"{t_it.get('sample_name', t_it.get('id', 'TUMOR'))}|{n_it.get('sample_name', n_it.get('id', 'NORMAL'))}",
                            "ref_fasta_id": t_ref,
                            "item": t_it,
                            "paired": True,
                        }
                    )
                else:
                    units.append(
                        {
                            "item_id": str(t_it.get("id") or "ITEM"),
                            "bam_spec": str(t_p),
                            "sample_name": str(t_it.get("sample_name") or t_it.get("id") or "SAMPLE"),
                            "ref_fasta_id": t_ref,
                            "item": t_it,
                            "paired": False,
                        }
                    )
            return units

    units_single: list[dict[str, Any]] = []
    for it, p in aln_items:
        ref_id = str(it.get("ref_fasta_id") or cohort.ref_fasta_ids[0])
        units_single.append(
            {
                "item_id": str(it.get("id") or p.stem),
                "bam_spec": str(p),
                "sample_name": str(it.get("sample_name") or it.get("id") or "SAMPLE"),
                "ref_fasta_id": ref_id,
                "item": it,
                "paired": False,
            }
        )
    return units_single


def build_arm_invocations(
    cohort: CohortRow,
    item_entries: Sequence[Mapping[str, Any]],
    bin_path: Path,
    cache_dir: Path,
    references: Mapping[str, Any],
    gate_g_bin: Path | None = None,
    gate_g_mask: str | None = None,
    include_subarms: bool = True,
    *,
    engine_tag: str | None = None,
    arms_filter: Sequence[str] | str | None = None,
    available_presets: Sequence[str] | None = None,
) -> list[ArmInvocation]:
    """
    Build all validated VarDictRust arm invocations (Arm A, Arm B1, Arm B1_gateG,
    Arm B2, Arm B2_cal, targeted sub-arms, published-first/<=2Mb Arm SoC, and
    UC-1..UC-14 Hybrid 2A+2C grids) for a cohort and its resolved manifest item entries.

    Supports multi-version incremental reruns via `engine_tag` (isolating outputs under
    `$STUDY_CACHE_DIR/runs/<engine_tag>/{calls,stats,soc}`), `arms_filter` (subsetting
    candidate arms while reusing baseline `Arm_A`/`Arm_SoC`), and `available_presets`
    (auto-routing future `rna`, `crispr`, `umi-duplex`, `germline`, `somatic` presets).
    """
    _study_root, prestage_dir = resolve_cache_paths(cache_dir)
    layout = resolve_run_layout(cache_dir, engine_tag=engine_tag)
    allowed_arms = _parse_arms_filter(arms_filter)
    bin_p = Path(bin_path)
    out_base = layout["calls_dir"] / cohort.dataset_id
    stats_base = layout["stats_dir"] / cohort.dataset_id
    soc_base = layout["soc_dir"] / cohort.dataset_id

    units = _pair_or_singleton_units(cohort, item_entries, prestage_dir)
    invocations: list[ArmInvocation] = []

    is_spe = cohort.claim_id == "C06"
    is_crispr = cohort.claim_id == "C09" or cohort.dataset_id == "HPC-7"
    is_splice = cohort.claim_id == "C10"
    is_rna_var = cohort.claim_id == "C17"
    is_long_read = cohort.claim_id in ("C15", "C16") or cohort.dataset_id.startswith(("HPC-8", "HPC-9"))
    is_ffpe = cohort.claim_id == "C14" or cohort.dataset_id == "C12-D4"
    is_wgs = cohort.library_prep in ("PCR_FREE_WGS", "FFPE_WGS", "HIFI_SMRTBELL", "ONT_LSK114_UL")

    for unit in units:
        item = unit["item"]
        item_id = unit["item_id"]
        bam_spec = unit["bam_spec"]
        sample_name = unit["sample_name"]
        ref_id = unit["ref_fasta_id"]
        is_paired = bool(unit["paired"])
        fasta_path = _resolve_fasta_path(ref_id, references)

        # Resolve per-item BED (with C06-D4 PRJNA754686 10-SRR -> 4-col MOESM10 routing)
        raw_bed = item.get("bed_path")
        dest_s = str(item.get("dest") or "")
        if cohort.dataset_id == "C06-D4" and (
            dest_s.startswith(C06D4_PRJNA754686_DEST_PREFIX) or "SRR154615" in item_id
        ):
            raw_bed = str(C06D4_MOESM10_BED)
        bed_path = _resolve_bed_path(str(raw_bed) if raw_bed else None, prestage_dir)
        bed8_valid = bed_path is not None and validate_bed8_for_amplicon(bed_path)

        region: str | None = None
        if bed_path is None:
            region = str(item.get("region") or DEFAULT_CONTIG_SPAN_BY_REF.get(ref_id, "chr1:1-248956422"))

        base_extra: list[str] = []
        if is_crispr:
            cut_site = str(item.get("crispr_cut_site") or "1000500")
            flank = str(item.get("crispr_flank") or "50")
            base_extra.extend(["-J", cut_site, "-j", flank])
        if is_rna_var:
            base_extra.append("-U")

        mode_label = "splicing" if is_splice else ("somatic" if is_paired else "simple")
        out_ext = ".splice.tsv" if is_splice else ".vcf.gz"

        # 1. Arm A: --compat=vardictjava (C05-D3 paired 8-col amplicon VCF -> expected_unsupported=True)
        arm_a_unsupported = cohort.dataset_id == "C05-D3"
        arm_a_out = out_base / f"{item_id}.Arm_A{out_ext}"
        arm_a_stats = stats_base / f"{item_id}.Arm_A.stats.json"
        arm_a_argv = _assemble_vardictrust_argv(
            bin_path=bin_p,
            fasta_path=fasta_path,
            bam_spec=bam_spec,
            sample_name=sample_name,
            out_path=arm_a_out,
            stats_json_path=arm_a_stats,
            compat="vardictjava",
            bed_path=bed_path,
            bed8_valid=bed8_valid,
            region=region,
            amplicon_spec="10:0.95" if (cohort.claim_id in ("C05", "C06") and bed8_valid) else None,
            single_primer=is_spe and bed8_valid,
            splice_mode=is_splice,
            index_kind="tbi",
            extra_args=base_extra,
            arm_id="Arm_A",
            is_wgs_sv_arm_a=is_wgs,
        )
        invocations.append(
            ArmInvocation(
                arm_id="Arm_A",
                dataset_id=cohort.dataset_id,
                item_id=item_id,
                argv=arm_a_argv,
                out_path=arm_a_out,
                stats_json_path=arm_a_stats,
                expected_unsupported=arm_a_unsupported,
                mode=mode_label,
                ref_fasta_id=ref_id,
                notes="VarDictJava v1.8.3 parity baseline"
                + (" (paired amplicon VCF unsupported in parity mode)" if arm_a_unsupported else ""),
            )
        )

        # 2. Arm B1: --compat=off
        arm_b1_out = out_base / f"{item_id}.Arm_B1{out_ext}"
        arm_b1_stats = stats_base / f"{item_id}.Arm_B1.stats.json"
        arm_b1_argv = _assemble_vardictrust_argv(
            bin_path=bin_p,
            fasta_path=fasta_path,
            bam_spec=bam_spec,
            sample_name=sample_name,
            out_path=arm_b1_out,
            stats_json_path=arm_b1_stats,
            compat="off",
            bed_path=bed_path,
            bed8_valid=bed8_valid,
            region=region,
            amplicon_spec="10:0.95" if (cohort.claim_id in ("C05", "C06") and bed8_valid) else None,
            single_primer=is_spe and bed8_valid,
            splice_mode=is_splice,
            index_kind="tbi",
            extra_args=base_extra,
            arm_id="Arm_B1",
        )
        invocations.append(
            ArmInvocation(
                arm_id="Arm_B1",
                dataset_id=cohort.dataset_id,
                item_id=item_id,
                argv=arm_b1_argv,
                out_path=arm_b1_out,
                stats_json_path=arm_b1_stats,
                expected_unsupported=False,
                mode=mode_label,
                ref_fasta_id=ref_id,
                notes="Full 57-switch CompatProfile (--compat=off)",
            )
        )

        # 3. Arm B1_gateG (Issue #185 ephemeral study-pre-vcf-audit overlay)
        if gate_g_bin is not None or gate_g_mask is not None:
            gg_bin = Path(gate_g_bin) if gate_g_bin is not None else bin_p
            gg_extra = list(base_extra)
            if gate_g_mask:
                gg_extra.append(f"--pre-vcf-gate-mask={gate_g_mask}")
            gg_out = out_base / f"{item_id}.Arm_B1_gateG{out_ext}"
            gg_stats = stats_base / f"{item_id}.Arm_B1_gateG.stats.json"
            gg_argv = _assemble_vardictrust_argv(
                bin_path=gg_bin,
                fasta_path=fasta_path,
                bam_spec=bam_spec,
                sample_name=sample_name,
                out_path=gg_out,
                stats_json_path=gg_stats,
                compat="off",
                bed_path=bed_path,
                bed8_valid=bed8_valid,
                region=region,
                amplicon_spec="10:0.95" if (cohort.claim_id in ("C05", "C06") and bed8_valid) else None,
                single_primer=is_spe and bed8_valid,
                splice_mode=is_splice,
                index_kind="tbi",
                extra_args=gg_extra,
                arm_id="Arm_B1_gateG",
            )
            invocations.append(
                ArmInvocation(
                    arm_id="Arm_B1_gateG",
                    dataset_id=cohort.dataset_id,
                    item_id=item_id,
                    argv=gg_argv,
                    out_path=gg_out,
                    stats_json_path=gg_stats,
                    expected_unsupported=False,
                    mode=mode_label,
                    ref_fasta_id=ref_id,
                    notes=f"Issue #185 Gate G pre-VCF audit (mask={gate_g_mask or 'all'})",
                )
            )

        # 4. Arm B2: verbatim Config::from_preset (preset=None + --compat=off on C09/C10/C17 & non-BED8 unless in available_presets)
        b2_preset = _select_arm_b2_preset(
            cohort,
            bed8_valid=bed8_valid,
            available_presets=available_presets,
        )
        b2_extra = list(base_extra)
        if is_long_read:
            b2_extra.append("--methylation")
        arm_b2_out = out_base / f"{item_id}.Arm_B2{out_ext}"
        arm_b2_stats = stats_base / f"{item_id}.Arm_B2.stats.json"
        arm_b2_argv = _assemble_vardictrust_argv(
            bin_path=bin_p,
            fasta_path=fasta_path,
            bam_spec=bam_spec,
            sample_name=sample_name,
            out_path=arm_b2_out,
            stats_json_path=arm_b2_stats,
            compat=None if b2_preset is not None else "off",
            preset=b2_preset,
            bed_path=bed_path,
            bed8_valid=bed8_valid,
            region=region,
            amplicon_spec="10:0.95" if (b2_preset == "amplicon" and bed8_valid) else None,
            single_primer=is_spe and bed8_valid,
            splice_mode=is_splice,
            index_kind="tbi",
            extra_args=b2_extra,
            arm_id="Arm_B2",
        )
        invocations.append(
            ArmInvocation(
                arm_id="Arm_B2",
                dataset_id=cohort.dataset_id,
                item_id=item_id,
                argv=arm_b2_argv,
                out_path=arm_b2_out,
                stats_json_path=arm_b2_stats,
                expected_unsupported=False,
                mode=mode_label,
                ref_fasta_id=ref_id,
                notes=f"Verbatim Config::from_preset ({b2_preset or 'preset=None --compat=off'})",
            )
        )

        # 5. Arm B2_cal: calibrated arm with =-attached --hotspot=, --orientation-bias=, --noise-model=
        cal_extra = list(b2_extra)
        if cohort.dataset_id in HEME_DATASETS:
            cal_extra.append("--hotspot=builtin-heme")
        elif cohort.claim_id in ("C03", "C04", "C05", "C06", "C07", "C13", "C14", "C18"):
            cal_extra.append("--hotspot=builtin-solid")
        if is_ffpe or cohort.claim_id in ("C04", "C07", "C13", "C18"):
            cal_extra.append("--orientation-bias=learn")
        if is_long_read or cohort.dataset_id in ("C11-D2", "C11-D3"):
            cal_extra.append("--noise-model=0.005")
        if cohort.dataset_id in ("C06-D4", "C08-D3") or cohort.claim_id in ("C13", "C18"):
            cal_extra.append("--vcf-all-alleles")

        arm_b2cal_out = out_base / f"{item_id}.Arm_B2_cal{out_ext}"
        arm_b2cal_stats = stats_base / f"{item_id}.Arm_B2_cal.stats.json"
        arm_b2cal_argv = _assemble_vardictrust_argv(
            bin_path=bin_p,
            fasta_path=fasta_path,
            bam_spec=bam_spec,
            sample_name=sample_name,
            out_path=arm_b2cal_out,
            stats_json_path=arm_b2cal_stats,
            compat=None if b2_preset is not None else "off",
            preset=b2_preset,
            bed_path=bed_path,
            bed8_valid=bed8_valid,
            region=region,
            amplicon_spec="10:0.95" if (b2_preset == "amplicon" and bed8_valid) else None,
            single_primer=is_spe and bed8_valid,
            splice_mode=is_splice,
            index_kind="tbi",
            extra_args=cal_extra,
            arm_id="Arm_B2_cal",
        )
        invocations.append(
            ArmInvocation(
                arm_id="Arm_B2_cal",
                dataset_id=cohort.dataset_id,
                item_id=item_id,
                argv=arm_b2cal_argv,
                out_path=arm_b2cal_out,
                stats_json_path=arm_b2cal_stats,
                expected_unsupported=False,
                mode=mode_label,
                ref_fasta_id=ref_id,
                notes="Calibrated study arm (=-attached hotspot/orientation-bias/noise-model)",
            )
        )

        if not include_subarms:
            continue

        # 6. Targeted sub-arms (--fisher, -u, -k 0, -X, -x, --chimeric, --deldupvar, --pileup-sort, Switch 57 loo, -K, --csi, -h)
        subarm_specs: list[dict[str, Any]] = [
            {"id": "SubArm_fisher", "extra": ["--fisher"], "note": "In-engine Fisher test sub-arm"},
            {"id": "SubArm_unique_u", "extra": ["-u"], "note": "Overlapping mate-pair dedup (-u)"},
            {"id": "SubArm_no_realign_k0", "extra": ["-k", "0"], "note": "Local realignment disabled (-k 0)"},
            {"id": "SubArm_ext_nuc_X", "extra": ["-X", "3"], "note": "Nucleotide extension (-X 3)"},
        ]
        if not bed8_valid:
            subarm_specs.append({"id": "SubArm_ext_reg_x", "extra": ["-x", "10"], "note": "Region extension (-x 10)"})
        if cohort.claim_id in ("C08", "C12", "C15", "C16"):
            subarm_specs.append({"id": "SubArm_chimeric", "extra": ["--chimeric"], "note": "Chimeric read handling"})
        if cohort.claim_id == "C08" or cohort.dataset_id == "C06-D4":
            subarm_specs.append({"id": "SubArm_deldupvar", "extra": ["--deldupvar"], "note": "Del/dup variant handling"})
        if is_paired:
            subarm_specs.append(
                {
                    "id": "SubArm_switch57_loo",
                    "extra": ["--no-pstd-filter"],
                    "note": "Switch 57 paired pSTD leave-one-out ablation",
                }
            )
        if cohort.claim_id == "C13":
            subarm_specs.append({"id": "SubArm_switch51_K", "extra": ["-K"], "note": "Switch 51 consensus-N -K audit"})
        if cohort.claim_id == "C12":
            subarm_specs.extend(
                [
                    {
                        "id": "SubArm_pileup_sort",
                        "extra": [],
                        "pileup_mode": True,
                        "pileup_sort": True,
                        "emit_intermediate": True,
                        "ext": ".pileup.var",
                        "index_kind": None,
                        "note": "Issue #211 --emit-intermediate -p --pileup-sort (index suppressed)",
                    },
                    {
                        "id": "SubArm_header_h",
                        "extra": [],
                        "emit_intermediate": True,
                        "column_header": True,
                        "ext": ".header.var",
                        "index_kind": None,
                        "note": "Intermediate -h header check (index suppressed)",
                    },
                    {
                        "id": "SubArm_csi",
                        "extra": [],
                        "index_kind": "csi",
                        "note": "CSI index twin (--csi without --tbi)",
                    },
                ]
            )

        for sa in subarm_specs:
            sa_id = str(sa["id"])
            sa_ext = str(sa.get("ext", out_ext))
            sa_out = out_base / f"{item_id}.{sa_id}{sa_ext}"
            sa_stats = stats_base / f"{item_id}.{sa_id}.stats.json"
            sa_argv = _assemble_vardictrust_argv(
                bin_path=bin_p,
                fasta_path=fasta_path,
                bam_spec=bam_spec,
                sample_name=sample_name,
                out_path=sa_out,
                stats_json_path=sa_stats,
                compat="off",
                bed_path=bed_path,
                bed8_valid=bed8_valid,
                region=region,
                amplicon_spec="10:0.95" if (cohort.claim_id in ("C05", "C06") and bed8_valid) else None,
                single_primer=is_spe and bed8_valid,
                splice_mode=is_splice and not sa.get("pileup_mode", False),
                pileup_mode=bool(sa.get("pileup_mode", False)),
                pileup_sort=bool(sa.get("pileup_sort", False)),
                emit_intermediate=bool(sa.get("emit_intermediate", False)),
                column_header=bool(sa.get("column_header", False)),
                index_kind=sa.get("index_kind", "tbi"),
                extra_args=[*base_extra, *sa["extra"]],
                arm_id=sa_id,
            )
            invocations.append(
                ArmInvocation(
                    arm_id=sa_id,
                    dataset_id=cohort.dataset_id,
                    item_id=item_id,
                    argv=sa_argv,
                    out_path=sa_out,
                    stats_json_path=sa_stats,
                    expected_unsupported=False,
                    mode="pileup" if sa.get("pileup_mode") else mode_label,
                    ref_fasta_id=ref_id,
                    notes=str(sa["note"]),
                )
            )

        # 7. UC-1..UC-14 Hybrid 2A + 2C parameter-tuning grid
        for uc_id in cohort.usecase_id_tuple:
            for grid_label, grid_flags in USECASE_TUNING_GRIDS.get(uc_id, ()):
                uc_arm_id = f"{uc_id}_{grid_label}"
                uc_out = out_base / f"{item_id}.{uc_arm_id}{out_ext}"
                uc_stats = stats_base / f"{item_id}.{uc_arm_id}.stats.json"
                # Avoid duplicate -j flag on C09 when grid overrides -j
                uc_base_extra = (
                    [tok for i, tok in enumerate(base_extra) if tok != "-j" and (i == 0 or base_extra[i - 1] != "-j")]
                    if "-j" in grid_flags
                    else list(base_extra)
                )
                uc_argv = _assemble_vardictrust_argv(
                    bin_path=bin_p,
                    fasta_path=fasta_path,
                    bam_spec=bam_spec,
                    sample_name=sample_name,
                    out_path=uc_out,
                    stats_json_path=uc_stats,
                    compat=None if b2_preset is not None else "off",
                    preset=b2_preset,
                    bed_path=bed_path,
                    bed8_valid=bed8_valid,
                    region=region,
                    amplicon_spec="10:0.95" if (b2_preset == "amplicon" and bed8_valid) else None,
                    single_primer=is_spe and bed8_valid,
                    splice_mode=is_splice,
                    index_kind="tbi",
                    extra_args=[*uc_base_extra, *grid_flags],
                    arm_id=uc_arm_id,
                )
                invocations.append(
                    ArmInvocation(
                        arm_id=uc_arm_id,
                        dataset_id=cohort.dataset_id,
                        item_id=item_id,
                        argv=uc_argv,
                        out_path=uc_out,
                        stats_json_path=uc_stats,
                        expected_unsupported=False,
                        mode=mode_label,
                        ref_fasta_id=ref_id,
                        notes=f"{uc_id} Hybrid 2A+2C LOSO tuning grid ({grid_label})",
                    )
                )

        # 8. Published-first Arm SoC descriptor (<= 2 Mb-only local external callers)
        local_soc = SOC_LOCAL_2MB_CALLERS.get(cohort.dataset_id) or SOC_LOCAL_2MB_CALLERS.get(cohort.claim_id)
        if local_soc is not None:
            tool_name, soc_note = local_soc
            soc_out = soc_base / f"{item_id}.{tool_name}.vcf.gz"
            soc_stats = stats_base / f"{item_id}.Arm_SoC_{tool_name}.stats.json"
            invocations.append(
                ArmInvocation(
                    arm_id=f"Arm_SoC_{tool_name}",
                    dataset_id=cohort.dataset_id,
                    item_id=item_id,
                    argv=[tool_name, "--input", bam_spec, "--reference", fasta_path, "--output", str(soc_out)],
                    out_path=soc_out,
                    stats_json_path=soc_stats,
                    expected_unsupported=False,
                    mode="soc_local",
                    ref_fasta_id=ref_id,
                    notes=soc_note,
                )
            )
        else:
            soc_out = prestage_dir / "static" / "soc" / f"{cohort.dataset_id}.published_soc.vcf.gz"
            soc_stats = stats_base / f"{item_id}.Arm_SoC_published.stats.json"
            invocations.append(
                ArmInvocation(
                    arm_id="Arm_SoC_published",
                    dataset_id=cohort.dataset_id,
                    item_id=item_id,
                    argv=[],
                    out_path=soc_out,
                    stats_json_path=soc_stats,
                    expected_unsupported=False,
                    mode="soc_published",
                    ref_fasta_id=ref_id,
                    notes="Published consortium/DeepSomatic/GIAB/SEQC2 Arm SoC VCF ingestion (NA_PUBLISHED_VCF)",
                )
            )

    if allowed_arms is not None:
        return [inv for inv in invocations if _arm_matches_filter(inv.arm_id, allowed_arms)]
    return invocations


def seed_baseline_summaries(
    baseline_results_dir: Path | str,
    target_results_dir: Path | str,
    *,
    arm_prefixes: Sequence[str] = DEFAULT_BASELINE_SEED_ARMS,
    mode: Literal["symlink", "copy"] = "symlink",
    overwrite: bool = False,
) -> dict[str, Any]:
    """
    Seed frozen baseline summaries (`Arm_A`, `Arm_SoC*` by default) from a completed
    baseline run (`--baseline-results-dir`) into a candidate run's isolated results
    directory (`$STUDY_CACHE_DIR/runs/<engine_tag>/results/`), never overwriting fresh
    candidate arm outputs unless `overwrite=True`.
    """
    if mode not in ("symlink", "copy"):
        raise ValueError(f"Invalid seed mode {mode!r}; expected 'symlink' or 'copy'")
    norm_prefixes = tuple(str(p).strip() for p in arm_prefixes if str(p).strip())
    if not norm_prefixes:
        raise ValueError("arm_prefixes must contain at least one non-empty arm prefix")

    src_root = validate_media_backups_path(baseline_results_dir, label="baseline_results_dir")
    dst_root = validate_media_backups_path(target_results_dir, label="target_results_dir")
    if not src_root.is_dir():
        raise FileNotFoundError(f"Baseline results directory not found: {src_root}")

    # Convenience: if caller passed runs/<tag> instead of runs/<tag>/results, descend cleanly
    if (
        (src_root / "results").is_dir()
        and not any(
            child.is_dir() and re.match(r"^(C\d\d|HPC)$", child.name)
            for child in src_root.iterdir()
        )
        and not any(child.is_file() and child.name.endswith(".tsv") for child in src_root.iterdir())
    ):
        src_root = validate_media_backups_path(src_root / "results", label="baseline_results_dir")

    dst_root.mkdir(parents=True, exist_ok=True)
    if src_root.resolve() == dst_root.resolve():
        return {
            "baseline_results_dir": str(src_root),
            "target_results_dir": str(dst_root),
            "arm_prefixes": list(norm_prefixes),
            "mode": mode,
            "seeded": [],
            "skipped_existing": [],
            "seeded_count": 0,
            "skipped_count": 0,
        }

    patterns = [re.compile(rf"(?:^|[._]){re.escape(pref)}(?:[._]|$)") for pref in norm_prefixes]
    seeded: list[str] = []
    skipped_existing: list[str] = []

    for src_file in sorted(src_root.rglob("*")):
        if not src_file.is_file():
            continue
        low_name = src_file.name.lower()
        if any(
            low_name.endswith(suf)
            for suf in (".part", ".tmp", ".aria2", ".lock", ".duckdb.wal")
        ) or ".part." in low_name or ".tmp." in low_name:
            continue

        rel = src_file.relative_to(src_root)
        matches_arm = any(pat.search(src_file.name) for pat in patterns) or any(
            part == pref or part.startswith(f"{pref}_")
            for part in rel.parts[:-1]
            for pref in norm_prefixes
        )
        if not matches_arm:
            continue

        dst_file = validate_media_backups_path(dst_root / rel, label="seeded_target_file")
        dst_file.parent.mkdir(parents=True, exist_ok=True)
        if dst_file.exists() or dst_file.is_symlink():
            if not overwrite:
                skipped_existing.append(str(dst_file))
                continue
            dst_file.unlink()

        if mode == "symlink":
            dst_file.symlink_to(src_file.resolve())
        else:
            tmp_dst = dst_file.with_name(f".{dst_file.name}.tmp.{os.getpid()}.{secrets.token_hex(4)}")
            try:
                shutil.copy2(src_file, tmp_dst)
                os.replace(tmp_dst, dst_file)
            finally:
                if tmp_dst.exists():
                    tmp_dst.unlink(missing_ok=True)
        seeded.append(str(dst_file))

    return {
        "baseline_results_dir": str(src_root),
        "target_results_dir": str(dst_root),
        "arm_prefixes": list(norm_prefixes),
        "mode": mode,
        "seeded": seeded,
        "skipped_existing": skipped_existing,
        "seeded_count": len(seeded),
        "skipped_count": len(skipped_existing),
    }


def build_l0_multibam_invocation(
    items: Sequence[Mapping[str, Any]],
    bin_path: Path,
    cache_dir: Path,
    references: Mapping[str, Any],
    *,
    normal_items: Sequence[Mapping[str, Any]] | None = None,
    region: str | None = None,
    bed_path: Path | None = None,
    arm_id: str = "L0_multibam",
    dataset_id: str = "MULTI_PLATFORM",
    sample_name: str = "SAMPLE",
    compat: str = "off",
    preset: str | None = None,
    extra_args: Sequence[str] = (),
    engine_tag: str | None = None,
) -> ArmInvocation:
    """
    Build a same-FASTA L0 multi-BAM `-b "T1:T2"` / `-b "T1:T2|N1:N2"` invocation.
    Raises ValueError if joined items have missing or mismatched ref_fasta_id
    (routing cross-FASTA pairs like HG008 GIABv3 + Ultima d1.vd1 to L1/L2).
    """
    _study_root, prestage_dir = resolve_cache_paths(cache_dir)
    layout = resolve_run_layout(cache_dir, engine_tag=engine_tag)
    all_items = list(items) + list(normal_items or [])
    if len(items) < 2 and not normal_items:
        raise ValueError("build_l0_multibam_invocation requires >= 2 tumor items or paired tumor+normal items")

    refs_seen = {str(it.get("ref_fasta_id") or "") for it in all_items}
    if "" in refs_seen or len(refs_seen) != 1:
        raise ValueError(
            f"L0 -b multi-BAM join requires identical non-empty ref_fasta_id across all inputs; "
            f"got {sorted(refs_seen)} — route cross-FASTA pairs to L1/L2"
        )
    ref_id = next(iter(refs_seen))
    fasta_path = _resolve_fasta_path(ref_id, references)

    def resolve_group_paths(group: Sequence[Mapping[str, Any]]) -> list[str]:
        out: list[str] = []
        for it in group:
            p = _resolve_item_alignment_path(it, prestage_dir)
            if p is None:
                raise ValueError(f"Item {it.get('id')!r} has no BAM/CRAM alignment path")
            out.append(str(p))
        return out

    t_paths = resolve_group_paths(items)
    if normal_items:
        n_paths = resolve_group_paths(normal_items)
        bam_spec = f"{':'.join(t_paths)}|{':'.join(n_paths)}"
        mode = "somatic_l0"
        eff_sample = sample_name if "|" in sample_name else f"{sample_name}_T|{sample_name}_N"
    else:
        bam_spec = ":".join(t_paths)
        mode = "simple_l0"
        eff_sample = sample_name

    resolved_bed = Path(bed_path) if bed_path is not None else None
    bed8_valid = resolved_bed is not None and validate_bed8_for_amplicon(resolved_bed)
    eff_region = region if resolved_bed is None else None
    if resolved_bed is None and eff_region is None:
        eff_region = DEFAULT_CONTIG_SPAN_BY_REF.get(ref_id, "chr1:1-248956422")

    item_id = "+".join(str(it.get("id") or "item") for it in items)
    out_path = layout["calls_dir"] / dataset_id / f"{item_id}.{arm_id}.vcf.gz"
    stats_path = layout["stats_dir"] / dataset_id / f"{item_id}.{arm_id}.stats.json"

    argv = _assemble_vardictrust_argv(
        bin_path=Path(bin_path),
        fasta_path=fasta_path,
        bam_spec=bam_spec,
        sample_name=eff_sample,
        out_path=out_path,
        stats_json_path=stats_path,
        compat=None if preset is not None else compat,
        preset=preset,
        bed_path=resolved_bed,
        bed8_valid=bed8_valid,
        region=eff_region,
        index_kind="tbi",
        extra_args=extra_args,
        arm_id=arm_id,
    )
    return ArmInvocation(
        arm_id=arm_id,
        dataset_id=dataset_id,
        item_id=item_id,
        argv=argv,
        out_path=out_path,
        stats_json_path=stats_path,
        expected_unsupported=False,
        mode=mode,
        ref_fasta_id=ref_id,
        notes=f"Same-FASTA L0 multi-BAM join ({ref_id})",
    )
