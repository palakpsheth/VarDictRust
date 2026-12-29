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
- Pileup-sort mode guard (lib.rs:6335-6351): --pileup-sort requires -p,
  --emit-intermediate, and Simple calling mode (single BAM, no -a/-sp/8-col
  amplicon BED, no -i/--splice); gate SubArm_pileup_sort strictly to Simple
  mode (never paired Somatic like C12-D4, Amplicon, or Splicing).
- BED / reference `.fai` + alignment `@SQ` contig harmonization (`bam.rs:9537`,
  `bam.rs:3114`): strip or `chr`-toggle BED intervals on contigs absent from the
  target reference `.fai` or staged BAM/CRAM `@SQ` header (e.g. GRCh38 `*_alt`
  scaffolds in SEQC2 `seqc2_hg38.exome_regions.bed`, `SEQC2_AGL_hg38.bed`, and
  `SEQC2_BRP_hg38.bed` against no-alt `GRCh38.d1.vd1`), preventing CRAM
  `Error: I/O: invalid reference sequence name` failures while leaving already-
  compatible BED files untouched.
- Never emit --pass-only; always emit --stats-json; use =-attached --hotspot=,
  --orientation-bias=, --noise-model=.
- Builds Arm A, Arm B1, Arm B1_gateG, Arm B2 (verbatim Config::from_preset;
  preset=None on C09/C10/C17), Arm B2_cal, targeted sub-arms, published-first
  Arm SoC (<= 2 Mb local-only external callers), UC-1..UC-14 Hybrid 2A+2C grids,
  and same-FASTA L0 -b multi-BAM joins.
"""

from __future__ import annotations

from collections.abc import Set as AbstractSet
from dataclasses import dataclass
import gzip
import hashlib
import json
import os
from pathlib import Path
import re
import secrets
import shutil
import subprocess
from typing import Any, Literal, Mapping, Sequence

from lib._conveyor import REPO_ROOT, STUDY_DIR, resolve_cache_paths, validate_media_backups_path
from lib.cohort_stager import (
    C06D4_MOESM10_BED,
    C06D4_PRJNA754686_DEST_PREFIX,
    CohortRow,
    _extract_tn_pair_key,
)
from lib.soc_local_wrappers import build_local_soc_wrapper_argv, local_soc_output_path

ALIGNMENT_SUFFIXES: tuple[str, ...] = (".bam", ".cram")
BGZF_VCF_SUFFIXES: tuple[str, ...] = (".vcf.gz", ".bgz")
ENGINE_TAG_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]{0,127}$")
ARM_TOKEN_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_-]{0,127}$")
DEFAULT_BASELINE_SEED_ARMS: tuple[str, ...] = ("Arm_A", "Arm_SoC")
C15_C16_METHYLATION_DMR_BED: Path = (
    STUDY_DIR / "config" / "truth" / "c15_c16_methylation_dmr_grch38.bed"
)

# Reference contig-1 lengths for default unmasked WGS -R <chr>:1-<len> spans
DEFAULT_CONTIG_SPAN_BY_REF: dict[str, str] = {
    "GRCh38.d1.vd1": "chr1:1-248956422",
    "GRCh38_GIABv3": "chr1:1-248956422",
    "GRCh38.d1.vd1_plus_IS_decoys": "chr1:1-248956422",
    "hs37d5": "1:1-249250621",
}

GRCH38_CONTIG_LENGTHS: dict[str, int] = {
    "chr1": 248956422,
    "chr2": 242193529,
    "chr3": 198295559,
    "chr4": 190214555,
    "chr5": 181538259,
    "chr6": 170805979,
    "chr7": 159345973,
    "chr8": 145138636,
    "chr9": 138394717,
    "chr10": 133797422,
    "chr11": 135086622,
    "chr12": 133275309,
    "chr13": 114364328,
    "chr14": 107043718,
    "chr15": 101991189,
    "chr16": 90338345,
    "chr17": 83257441,
    "chr18": 80373285,
    "chr19": 58617616,
    "chr20": 64444167,
    "chr21": 46709983,
    "chr22": 50818468,
    "chrX": 156040895,
    "chrY": 57227415,
}
HS37D5_CONTIG_LENGTHS: dict[str, int] = {
    "1": 249250621,
    "2": 243199373,
    "3": 198022430,
    "4": 191154276,
    "5": 180915260,
    "6": 171115067,
    "7": 159138663,
    "8": 146364022,
    "9": 141213431,
    "10": 135534747,
    "11": 135006516,
    "12": 133851895,
    "13": 115169878,
    "14": 107349540,
    "15": 102531392,
    "16": 90354753,
    "17": 81195210,
    "18": 78077248,
    "19": 59128983,
    "20": 63025520,
    "21": 48129895,
    "22": 51304566,
    "X": 155270560,
    "Y": 59373566,
}
GRCH38_PRIMARY_CONTIGS: tuple[str, ...] = tuple(GRCH38_CONTIG_LENGTHS.keys())
HS37D5_PRIMARY_CONTIGS: tuple[str, ...] = tuple(HS37D5_CONTIG_LENGTHS.keys())
PRIMARY_CANONICAL_CONTIGS: frozenset[str] = frozenset(
    (*GRCH38_PRIMARY_CONTIGS, *HS37D5_PRIMARY_CONTIGS)
)
GRCH38_AUTOSOME_CONTIGS: tuple[str, ...] = tuple(f"chr{i}" for i in range(1, 23))
HS37D5_AUTOSOME_CONTIGS: tuple[str, ...] = tuple(str(i) for i in range(1, 23))
GRCH38_STRATUM_3_CONTIGS: tuple[str, ...] = ("chr1", "chr21", "chr22")
HS37D5_STRATUM_3_CONTIGS: tuple[str, ...] = ("1", "21", "22")

# Canonical 5 SR-WGS cohorts approved for selective full-autosome Arm A (--compat=vardictjava);
# HiFi/ONT and remaining WGS Arm A stay on 3-contig (chr1,chr21,chr22 / 1,21,22) shards.
SELECTIVE_FULL_AUTOSOME_ARM_A_DATASETS: frozenset[str] = frozenset(
    {"C08-D4", "C03-D1", "C03-D2", "C03-D3", "C03-D4"}
)
WGS_LIBRARY_PREPS: frozenset[str] = frozenset(
    {"PCR_FREE_WGS", "FFPE_WGS", "HIFI_SMRTBELL", "ONT_LSK114_UL"}
)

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
    contig_shards: tuple["ArmInvocation", ...] = ()
    contig: str | None = None


def is_grch37_ref(ref_fasta_id: str) -> bool:
    """Return True iff `ref_fasta_id` names a GRCh37/hs37d5/b37 reference (1..22,X,Y)."""
    low = str(ref_fasta_id or "").strip().lower()
    if "38" in low:
        return False
    return low in {"hs37d5", "grch37", "b37"} or low.startswith(("hs37", "grch37"))


_FAI_LENGTHS_CACHE: dict[tuple[str, int, int], dict[str, int]] = {}
_ALIGNMENT_SQ_CACHE: dict[tuple[str, int, int], frozenset[str]] = {}
_HARMONIZED_BED_CACHE: dict[tuple[str, int, int, str, str], Path] = {}


def _read_fai_lengths(fasta_path: Path | str | None) -> dict[str, int]:
    if not fasta_path:
        return {}
    fai_p = Path(f"{fasta_path}.fai")
    if not fai_p.is_file():
        return {}
    try:
        st = fai_p.stat()
        cache_key = (str(fai_p.resolve()), int(st.st_mtime_ns), int(st.st_size))
    except OSError:
        return {}
    cached = _FAI_LENGTHS_CACHE.get(cache_key)
    if cached is not None:
        return dict(cached)
    out: dict[str, int] = {}
    try:
        with open(fai_p, "r", encoding="utf-8") as fh:
            for raw in fh:
                cols = raw.strip().split("\t")
                if len(cols) >= 2 and cols[0] and cols[1].isdigit():
                    out[cols[0]] = int(cols[1])
    except OSError:
        return {}
    _FAI_LENGTHS_CACHE[cache_key] = out
    return dict(out)


def _extract_bam_spec_paths(bam_spec: str) -> tuple[Path, ...]:
    """Split a VarDict `-b` spec (`T`, `T1:T2`, `T|N`, `T1:T2|N1:N2`) into unique ordered alignment paths."""
    seen: set[str] = set()
    out: list[Path] = []
    for side in str(bam_spec or "").split("|"):
        for tok in side.split(":"):
            cleaned = tok.strip()
            if not cleaned or cleaned in seen:
                continue
            seen.add(cleaned)
            out.append(Path(cleaned))
    return tuple(out)


def _read_alignment_sq_contigs(alignment_path: Path | str | None) -> frozenset[str] | None:
    """Read `@SQ` reference sequence names from an existing BAM/CRAM header (cached by path/mtime/size)."""
    if not alignment_path:
        return None
    aln_p = Path(alignment_path)
    if not aln_p.is_file():
        return None
    try:
        st = aln_p.stat()
        if st.st_size <= 0:
            return None
        cache_key = (str(aln_p.resolve()), int(st.st_mtime_ns), int(st.st_size))
    except OSError:
        return None
    cached = _ALIGNMENT_SQ_CACHE.get(cache_key)
    if cached is not None:
        return cached

    mode = "rc" if aln_p.suffix.lower() == ".cram" else "rb"
    refs: frozenset[str] | None = None
    try:
        import pysam

        with pysam.AlignmentFile(str(aln_p), mode, check_sq=False) as af:
            names = tuple(str(r).strip() for r in af.references if str(r).strip())
            if names:
                refs = frozenset(names)
    except Exception:
        samtools_bin = shutil.which("samtools")
        if samtools_bin:
            proc = subprocess.run(
                [samtools_bin, "view", "-H", str(aln_p)],
                capture_output=True,
                text=True,
                check=False,
            )
            if proc.returncode == 0:
                parsed: list[str] = []
                for line in proc.stdout.splitlines():
                    if not line.startswith("@SQ\t"):
                        continue
                    for field in line.split("\t")[1:]:
                        if field.startswith("SN:"):
                            sn = field[3:].strip()
                            if sn:
                                parsed.append(sn)
                            break
                if parsed:
                    refs = frozenset(parsed)
    if refs is not None:
        _ALIGNMENT_SQ_CACHE[cache_key] = refs
    return refs


def _resolve_bed_contig_alias(chrom: str, allowed_contigs: AbstractSet[str]) -> str | None:
    """Resolve `chrom` to an exact contig present in `allowed_contigs` (supporting chr/MT aliases)."""
    if chrom in allowed_contigs:
        return chrom
    toggled = chrom[3:] if chrom.startswith("chr") else f"chr{chrom}"
    if toggled in allowed_contigs:
        return toggled
    if chrom == "chrM" and "MT" in allowed_contigs:
        return "MT"
    if chrom == "MT" and "chrM" in allowed_contigs:
        return "chrM"
    return None


def harmonize_bed_for_reference(
    bed_path: Path | str,
    *,
    fasta_path: Path | str | None,
    study_root: Path | str,
    alignment_paths: Sequence[Path | str] = (),
    extra_allowed_contigs: AbstractSet[str] = frozenset(),
    require_nonempty: bool = False,
) -> Path:
    """
    Ensure every data row in `bed_path` targets a contig present in the target reference `.fai`
    and (when staged on disk) every alignment BAM/CRAM `@SQ` header, preventing VarDictRust CRAM
    `Error: I/O: invalid reference sequence name` (`bam.rs:9537` / `bam.rs:3114`) failures when
    upstream BEDs include GRCh38 `*_alt` scaffolds absent from no-alt `GRCh38.d1.vd1`.

    - Fast-path: returns `bed_path` verbatim (zero extra files) whenever every data row already
      matches an allowed contig exactly.
    - When filtering or `chr`/MT alias rewriting is needed, atomically materializes a cached
      BED under `<study_root>/tmp/ref_harmonized_beds/` preserving all columns verbatim.
    - When neither `<fasta_path>.fai` nor any alignment in `alignment_paths` exists on disk,
      returns `bed_path` unchanged.
    """
    bed_p = Path(bed_path)
    if not bed_p.is_file():
        return bed_p

    allowed: set[str] | None = None
    fai_lens = _read_fai_lengths(fasta_path)
    if fai_lens:
        allowed = set(fai_lens.keys())
    for aln in alignment_paths:
        sq_ctgs = _read_alignment_sq_contigs(aln)
        if sq_ctgs:
            allowed = set(sq_ctgs) if allowed is None else (allowed & set(sq_ctgs))

    if allowed is None:
        return bed_p
    if extra_allowed_contigs:
        allowed |= set(extra_allowed_contigs)
    if not allowed:
        if require_nonempty:
            raise ValueError(
                f"BED {bed_p} cannot be harmonized: empty contig intersection between "
                f"FASTA {fasta_path!r} and alignments {[str(a) for a in alignment_paths]!r}"
            )
        return bed_p

    try:
        st = bed_p.stat()
        resolved_bed = str(bed_p.resolve())
        bed_mtime_ns = int(st.st_mtime_ns)
        bed_size = int(st.st_size)
    except OSError:
        return bed_p

    study_root_p = Path(study_root)
    allowed_sha10 = hashlib.sha256("\n".join(sorted(allowed)).encode("utf-8")).hexdigest()[:10]
    cache_key = (resolved_bed, bed_mtime_ns, bed_size, str(study_root_p), allowed_sha10)
    cached = _HARMONIZED_BED_CACHE.get(cache_key)
    if cached is not None and cached.is_file():
        return cached

    bed_stem = bed_p.name
    if bed_stem.endswith(".bed.gz"):
        bed_stem = bed_stem[:-7]
    elif bed_stem.endswith(".bed"):
        bed_stem = bed_stem[:-4]
    bed_stem = re.sub(r"[^A-Za-z0-9._-]+", "_", bed_stem) or "target"
    bed_sha8 = hashlib.sha256(
        f"{resolved_bed}::{bed_mtime_ns}::{bed_size}".encode("utf-8")
    ).hexdigest()[:8]
    dst = study_root_p / "tmp" / "ref_harmonized_beds" / f"{bed_stem}.{bed_sha8}.{allowed_sha10}.bed"
    if dst.is_file() and dst.stat().st_size > 0:
        _HARMONIZED_BED_CACHE[cache_key] = dst
        try:
            dst_st = dst.stat()
            _HARMONIZED_BED_CACHE[
                (str(dst.resolve()), int(dst_st.st_mtime_ns), int(dst_st.st_size), str(study_root_p), allowed_sha10)
            ] = dst
        except OSError:
            pass
        return dst

    try:
        with open(bed_p, "rb") as raw_fh:
            is_gz = raw_fh.read(2) == b"\x1f\x8b"
    except OSError:
        return bed_p

    opener = (
        (lambda p: gzip.open(p, "rt", encoding="utf-8", errors="replace"))
        if is_gz
        else (lambda p: open(p, "r", encoding="utf-8", errors="replace"))
    )

    kept_lines: list[str] = []
    dropped_rows = 0
    dropped_contigs: set[str] = set()
    needs_rewrite = False

    with opener(bed_p) as fh:
        for raw in fh:
            stripped = raw.strip()
            if not stripped or stripped.startswith(("#", "track ", "browser ")):
                continue
            cols = stripped.split("\t")
            if len(cols) < 3:
                dropped_rows += 1
                needs_rewrite = True
                continue
            chrom = cols[0]
            alias = _resolve_bed_contig_alias(chrom, allowed)
            if alias is None:
                dropped_rows += 1
                dropped_contigs.add(chrom)
                needs_rewrite = True
                continue
            if alias != chrom:
                cols[0] = alias
                needs_rewrite = True
                kept_lines.append("\t".join(cols) + "\n")
            else:
                kept_lines.append(stripped + "\n")

    if not needs_rewrite:
        _HARMONIZED_BED_CACHE[cache_key] = bed_p
        return bed_p

    if not kept_lines:
        if require_nonempty:
            raise ValueError(
                f"BED {bed_p} has 0 intervals compatible with target reference/alignment contigs "
                f"(dropped {dropped_rows} rows across {sorted(dropped_contigs)[:10]})"
            )
        return bed_p

    dst.parent.mkdir(parents=True, exist_ok=True)
    tmp = dst.with_name(f".{dst.name}.tmp.{os.getpid()}.{secrets.token_hex(4)}")
    try:
        tmp.write_text("".join(kept_lines), encoding="utf-8")
        os.replace(tmp, dst)
    finally:
        tmp.unlink(missing_ok=True)

    _HARMONIZED_BED_CACHE[cache_key] = dst
    try:
        dst_st = dst.stat()
        _HARMONIZED_BED_CACHE[
            (str(dst.resolve()), int(dst_st.st_mtime_ns), int(dst_st.st_size), str(study_root_p), allowed_sha10)
        ] = dst
    except OSError:
        pass
    return dst


def get_contig_spans_for_ref(
    ref_fasta_id: str,
    *,
    mode: Literal["primary24", "autosome22", "stratum3"] = "primary24",
    fasta_path: Path | str | None = None,
) -> list[tuple[str, str]]:
    """Derive ordered `(contig, '<contig>:1-<len>')` spans strictly from `ref_fasta_id`."""
    use_37 = is_grch37_ref(ref_fasta_id)
    lengths_map = HS37D5_CONTIG_LENGTHS if use_37 else GRCH38_CONTIG_LENGTHS
    if mode == "primary24":
        contigs = HS37D5_PRIMARY_CONTIGS if use_37 else GRCH38_PRIMARY_CONTIGS
    elif mode == "autosome22":
        contigs = HS37D5_AUTOSOME_CONTIGS if use_37 else GRCH38_AUTOSOME_CONTIGS
    elif mode == "stratum3":
        contigs = HS37D5_STRATUM_3_CONTIGS if use_37 else GRCH38_STRATUM_3_CONTIGS
    else:
        raise ValueError(f"Invalid contig span mode {mode!r}")

    fai_lens = _read_fai_lengths(fasta_path)
    spans: list[tuple[str, str]] = []
    for ctg in contigs:
        clen = fai_lens.get(ctg, lengths_map[ctg])
        spans.append((ctg, f"{ctg}:1-{clen}"))
    return spans


def discover_nonempty_idxstats_contigs(
    alignment_path: Path | str,
    fasta_path: Path | str | None = None,
    *,
    primary_only: bool = True,
) -> list[tuple[str, int]]:
    """
    Return `[(contig, length), ...]` for contigs with >= 1 mapped read via indexed metadata.
    For `.cram` with `.crai`, reads `@SQ` header + gzipped `.crai` slice ref_ids in <5 ms
    (avoiding full-file CRAM stream decompression under `htslib` `idxstats`). When
    `primary_only=True` (default), filters to canonical primary contigs (`chr1..22,chrX,chrY`
    / `1..22,X,Y`) whenever at least one canonical contig has mapped reads, preventing
    unplaced/alt/random/decoy contig shard explosions on `GRCh38.d1.vd1`.
    Returns `[]` safely when the alignment or its index is not yet staged on disk.
    """
    aln_p = Path(alignment_path)
    if not aln_p.is_file():
        return []
    crai_p = Path(f"{aln_p}.crai")
    has_index = any(
        Path(f"{aln_p}{ext}").is_file()
        for ext in (".bai", ".crai", ".csi")
    ) or aln_p.with_suffix(".bai").is_file()
    if not has_index:
        return []

    fai_lens = _read_fai_lengths(fasta_path)

    def _filter_primary(pairs: list[tuple[str, int]]) -> list[tuple[str, int]]:
        if not primary_only or not pairs:
            return pairs
        prim = [(c, clen) for c, clen in pairs if c in PRIMARY_CANONICAL_CONTIGS]
        return prim if prim else pairs

    if aln_p.suffix == ".cram" and crai_p.is_file():
        try:
            import pysam

            with pysam.AlignmentFile(str(aln_p), "rc", check_sq=False) as af:
                refs = tuple(af.references)
                lens = tuple(af.lengths)
            ref_ids: set[int] = set()
            with gzip.open(crai_p, "rt", encoding="utf-8", errors="ignore") as gz:
                for line in gz:
                    parts = line.split("\t", 2)
                    if not parts or not parts[0] or parts[0] == "-1":
                        continue
                    try:
                        rid = int(parts[0])
                    except ValueError:
                        continue
                    if 0 <= rid < len(refs):
                        ref_ids.add(rid)
            covered_cram: list[tuple[str, int]] = []
            for rid in sorted(ref_ids):
                ctg = refs[rid]
                clen = int(lens[rid])
                if clen > 0:
                    eff_len = min(clen, fai_lens[ctg]) if ctg in fai_lens and fai_lens[ctg] > 0 else clen
                    covered_cram.append((ctg, eff_len))
            return _filter_primary(covered_cram)
        except Exception:
            pass

    try:
        import pysam

        raw_txt = pysam.idxstats(str(aln_p))
    except Exception:
        samtools_bin = shutil.which("samtools")
        if not samtools_bin:
            return []
        proc = subprocess.run(
            [samtools_bin, "idxstats", str(aln_p)],
            capture_output=True,
            text=True,
            check=False,
        )
        if proc.returncode != 0:
            return []
        raw_txt = proc.stdout

    covered: list[tuple[str, int]] = []
    for line in str(raw_txt).splitlines():
        parts = line.strip().split("\t")
        if len(parts) < 3:
            continue
        ctg = parts[0]
        if not ctg or ctg == "*":
            continue
        try:
            clen = int(parts[1])
            mapped = int(parts[2])
        except ValueError:
            continue
        if mapped > 0 and clen > 0:
            eff_len = min(clen, fai_lens[ctg]) if ctg in fai_lens and fai_lens[ctg] > 0 else clen
            covered.append((ctg, eff_len))
    return _filter_primary(covered)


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


def _extract_opt_value(
    argv: Sequence[str],
    names: Sequence[str],
) -> str | None:
    """Return the first value supplied for any option in `names` (supporting `--opt=val`)."""
    for idx, tok in enumerate(argv):
        if tok in names:
            return argv[idx + 1] if idx + 1 < len(argv) else ""
        for name in names:
            prefix = f"{name}="
            if tok.startswith(prefix):
                return tok[len(prefix) :]
    return None


def resolve_vardictrust_mode(
    argv: Sequence[str],
    *,
    bed8_valid: bool | None = None,
) -> Literal["Simple", "Somatic", "Amplicon", "Splicing"]:
    """
    Resolve VarDictRust's effective `CallingMode` from CLI `argv`, mirroring
    `crates/vardictrust-core/src/lib.rs:6204-6334` (`resolve_mode` +
    `resolve_effective_config`).
    """
    bam_spec = _extract_opt_value(argv, ("-b", "--bam")) or ""
    paired = "|" in bam_spec
    has_region = (
        "-R" in argv
        or "--region" in argv
        or any(tok.startswith("--region=") for tok in argv)
    )
    splice = "-i" in argv or "--splice" in argv or "-splice" in argv
    preset = _extract_opt_value(argv, ("--preset",))
    explicit_amplicon = (
        "-a" in argv
        or "--amplicon" in argv
        or "-amplicon" in argv
        or any(tok.startswith(("-a=", "--amplicon=", "-amplicon=")) for tok in argv)
        or preset == "amplicon"
    )

    if bed8_valid is None:
        eff_bed8 = False
        if not has_region and len(argv) >= 2 and not argv[-1].startswith("-"):
            prev = argv[-2]
            if prev not in {
                "-G",
                "--reference",
                "-b",
                "--bam",
                "-N",
                "--name",
                "-R",
                "--region",
                "--output",
                "--stats-json",
                "--preset",
                "--compat",
                "-c",
                "-S",
                "-E",
                "-s",
                "-e",
                "-g",
                "-x",
                "-X",
                "-k",
                "-f",
                "-q",
                "-V",
                "-L",
                "-I",
                "-J",
                "-j",
                "--tile-size",
                "--vcf-af",
                "--vcf-min-depth",
                "--vcf-min-vd",
                "--vcf-qmean",
                "--vcf-pval",
            }:
                eff_bed8 = validate_bed8_for_amplicon(argv[-1])
    else:
        eff_bed8 = bool(bed8_valid)

    if has_region:
        amplicon_effective = False
    elif explicit_amplicon:
        amplicon_effective = True
    elif preset is None and eff_bed8:
        amplicon_effective = True
    else:
        amplicon_effective = False

    if splice:
        return "Splicing"
    if has_region or not amplicon_effective:
        return "Somatic" if paired else "Simple"
    return "Amplicon"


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
        reg_val = _extract_opt_value(argv, ("-R", "--region")) or ""
        if "," in reg_val or ":" not in reg_val:
            raise ValueError(
                f"{arm_id}: -R/--region must be a single <contig>:<start>-<end> region (regions.rs:1207), got {reg_val!r}"
            )
        if "-z" in argv or any(tok.startswith("-z=") for tok in argv):
            raise ValueError(f"{arm_id}: -z is forbidden whenever -R/--region is used (regions.rs:1187)")
        if "-E" in argv or "--no-end" in argv or "--noend" in argv:
            raise ValueError(f"{arm_id}: -E/--no-end is forbidden with -R WGS regions (cli.rs:2165)")

    if is_wgs_sv_arm_a and ("-E" in argv or "--no-end" in argv or "--noend" in argv):
        raise ValueError(f"{arm_id}: -E/--no-end is forbidden on Arm A WGS SVs (preserves INFO/END)")

    preset = _extract_opt_value(argv, ("--preset",))
    compat = _extract_opt_value(argv, ("--compat",))
    splice_flag = "-i" in argv or "--splice" in argv or "-splice" in argv
    if preset is not None and (
        "--parity" in argv
        or (compat is not None and compat.strip().lower() in ("vardictjava", "vardictjava-1.8.3", "1.8.3"))
    ):
        raise ValueError(
            f"{arm_id}: --preset cannot be combined with --parity or --compat=vardictjava (lib.rs:6273)"
        )
    if preset == "amplicon" and uses_region:
        raise ValueError(
            f"{arm_id}: --preset amplicon cannot be combined with -R/--region (lib.rs:6280)"
        )
    if preset == "amplicon" and splice_flag:
        raise ValueError(
            f"{arm_id}: --preset amplicon cannot be combined with -i/--splice (lib.rs:6287)"
        )

    explicit_amplicon = (
        "-a" in argv
        or "--amplicon" in argv
        or "-amplicon" in argv
        or any(tok.startswith(("-a=", "--amplicon=", "-amplicon=")) for tok in argv)
        or preset == "amplicon"
    )
    uses_sp = "-sp" in argv or "--amplicon-single-primer" in argv
    uses_amplicon_flag = explicit_amplicon or uses_sp
    if uses_amplicon_flag and not bed8_valid:
        raise ValueError(f"{arm_id}: -a/-sp/--preset amplicon requires a validated 8-col amplicon BED")
    if uses_sp and (uses_region or (preset is not None and not explicit_amplicon)):
        raise ValueError(
            f"{arm_id}: -sp/--amplicon-single-primer requires amplicon mode without -R (lib.rs:6319)"
        )

    resolved_mode = resolve_vardictrust_mode(argv, bed8_valid=bed8_valid)
    if "--pileup-sort" in argv:
        if "-p" not in argv:
            raise ValueError(f"{arm_id}: --pileup-sort requires -p/--pileup (lib.rs:6336)")
        if "--emit-intermediate" not in argv:
            raise ValueError(f"{arm_id}: --pileup-sort requires --emit-intermediate (lib.rs:6341)")
        if resolved_mode != "Simple":
            raise ValueError(
                f"{arm_id}: --pileup-sort is only supported in Simple pileup mode "
                f"(single BAM, no -a/-sp/8-col BED, no -i/--splice); resolved mode: {resolved_mode} (lib.rs:6346)"
            )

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
            default_ref = cohort.ref_fasta_ids[0] if len(cohort.ref_fasta_ids) == 1 else ""
            for idx, (t_it, t_p) in enumerate(tumors):
                t_ref = str(t_it.get("ref_fasta_id") or default_ref).strip()
                matching_n = [
                    n
                    for n in normals
                    if (n_ref := str(n[0].get("ref_fasta_id") or default_ref).strip())
                    and t_ref
                    and n_ref == t_ref
                ]
                eff_ref = t_ref or cohort.ref_fasta_ids[0]
                if matching_n:
                    t_key = _extract_tn_pair_key(str(t_it.get("id") or ""))
                    keyed_n = [n for n in matching_n if _extract_tn_pair_key(str(n[0].get("id") or "")) == t_key]
                    n_it, n_p = keyed_n[0] if keyed_n else matching_n[min(idx, len(matching_n) - 1)]
                    units.append(
                        {
                            "item_id": f"{t_it.get('id', 'T')}_vs_{n_it.get('id', 'N')}",
                            "bam_spec": f"{t_p}|{n_p}",
                            "sample_name": f"{t_it.get('sample_name', t_it.get('id', 'TUMOR'))}|{n_it.get('sample_name', n_it.get('id', 'NORMAL'))}",
                            "ref_fasta_id": eff_ref,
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
                            "ref_fasta_id": eff_ref,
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


def _is_valid_bgzf_vcf_with_index(vcf_path: Path) -> bool:
    """Return True iff `vcf_path` is a non-empty file (with gzip magic + .tbi/.csi when BGZF VCF)."""
    try:
        if not (vcf_path.is_file() and vcf_path.stat().st_size > 0):
            return False
        if vcf_path.name.endswith(BGZF_VCF_SUFFIXES):
            if vcf_path.stat().st_size < 28:
                return False
            with open(vcf_path, "rb") as fh:
                if fh.read(2) != b"\x1f\x8b":
                    return False
            has_idx = any(
                Path(f"{vcf_path}{ext}").is_file() and Path(f"{vcf_path}{ext}").stat().st_size > 0
                for ext in (".tbi", ".csi")
            )
            if not has_idx:
                return False
    except OSError:
        return False
    return True


def _vcf_index_has_non_stratum3_contigs(
    vcf_path: Path,
    stratum3_contigs: Sequence[str] = (*GRCH38_STRATUM_3_CONTIGS, *HS37D5_STRATUM_3_CONTIGS),
) -> bool:
    """
    Return True iff an indexed `.vcf.gz`/`.bgz` contains >=1 indexed contig outside the 3-contig
    stratum (`chr1,chr21,chr22` / `1,21,22`), inspected in O(1) via the `.tbi`/`.csi` header.
    """
    if not vcf_path.is_file() or not vcf_path.name.endswith(BGZF_VCF_SUFFIXES):
        return False
    if not any(Path(f"{vcf_path}{ext}").is_file() for ext in (".tbi", ".csi")):
        return False
    allowed = {str(c).strip() for c in stratum3_contigs if str(c).strip()}
    allowed |= {(c[3:] if c.startswith("chr") else f"chr{c}") for c in allowed}
    try:
        import pysam

        with pysam.TabixFile(str(vcf_path)) as tbx:
            ctgs = [str(c).strip() for c in tbx.contigs if str(c).strip()]
        if len(ctgs) > 3 or any(c not in allowed for c in ctgs):
            return True
    except Exception:
        return False
    return False


def _is_nm005_only_cal_extra(
    cal_extra: Sequence[str],
    b2_extra: Sequence[str],
) -> bool:
    """
    Return True iff `cal_extra` differs from `b2_extra` strictly by `--noise-model=0.005`
    and carries ZERO `--hotspot*`, `--orientation-bias*`, or `--vcf-all-alleles` flags.
    """
    prefix_n = len(b2_extra)
    if len(cal_extra) != prefix_n + 1 or list(cal_extra[:prefix_n]) != list(b2_extra):
        return False
    if cal_extra[prefix_n] != "--noise-model=0.005":
        return False
    for tok in cal_extra:
        if tok in ("--hotspot", "--orientation-bias", "--noise-model", "--vcf-all-alleles", "--all-alleles"):
            return False
        if tok.startswith(("--hotspot=", "--orientation-bias=", "--noise-model=")) and tok != "--noise-model=0.005":
            return False
    return True


def _has_completed_full_wgs_arm_on_disk(
    *,
    out_base: Path,
    stats_base: Path,
    item_id: str,
    arm_id: str,
    out_ext: str,
    full_wgs_spans: Sequence[tuple[str, str]] | None,
    stratum3_spans: Sequence[tuple[str, str]] | None,
) -> bool:
    """
    Return True iff all 24 WGS contig shards (or an already-completed >3-contig / 24-contig
    merged output + stats JSON) already exist on disk for `(item_id, arm_id)`.
    """
    if not full_wgs_spans or len(full_wgs_spans) < 24:
        return False
    stratum3_ctgs = tuple(c for c, _ in (stratum3_spans or ())) or (
        *GRCH38_STRATUM_3_CONTIGS,
        *HS37D5_STRATUM_3_CONTIGS,
    )
    stratum3_set = set(stratum3_ctgs) | {
        (c[3:] if c.startswith("chr") else f"chr{c}") for c in stratum3_ctgs
    }

    any_shard_complete = False
    any_shard_artifact = False
    all_shards_settled = True
    for ctg, _span in full_wgs_spans:
        sh_out = out_base / f"{item_id}.{arm_id}.shard_{ctg}{out_ext}"
        sh_st = stats_base / f"{item_id}.{arm_id}.shard_{ctg}.stats.json"
        if sh_out.is_file():
            any_shard_artifact = True
        st_obj: Mapping[str, Any] | None = None
        if sh_st.is_file() and sh_st.stat().st_size > 2:
            try:
                loaded_sh = json.loads(sh_st.read_text(encoding="utf-8"))
                if isinstance(loaded_sh, Mapping):
                    st_obj = loaded_sh
            except (OSError, ValueError):
                st_obj = None
        if st_obj is not None and (st_obj.get("timed_out") is True or st_obj.get("oom_killed") is True):
            any_shard_artifact = True
            continue
        if st_obj is not None and _is_valid_bgzf_vcf_with_index(sh_out):
            any_shard_complete = True
            any_shard_artifact = True
            continue
        all_shards_settled = False

    if all_shards_settled and any_shard_complete:
        return True

    merged_out = out_base / f"{item_id}.{arm_id}{out_ext}"
    merged_st = stats_base / f"{item_id}.{arm_id}.stats.json"
    if not (_is_valid_bgzf_vcf_with_index(merged_out) and merged_st.is_file() and merged_st.stat().st_size > 2):
        return False
    try:
        m_obj = json.loads(merged_st.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return False
    if not isinstance(m_obj, Mapping) or m_obj.get("timed_out") is True or m_obj.get("oom_killed") is True:
        return False

    if _vcf_index_has_non_stratum3_contigs(merged_out, stratum3_ctgs):
        return True
    raw_ctgs = m_obj.get("contigs")
    if isinstance(raw_ctgs, list) and raw_ctgs:
        clean_ctgs = [str(c).strip() for c in raw_ctgs if str(c).strip()]
        if clean_ctgs:
            return len(clean_ctgs) >= 22 or any(c not in stratum3_set for c in clean_ctgs)
    if "shard_count" in m_obj:
        try:
            return int(m_obj.get("shard_count") or 0) >= 22
        except (TypeError, ValueError):
            return False
    return not any_shard_artifact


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
    is_wgs = cohort.library_prep in WGS_LIBRARY_PREPS

    for unit in units:
        item = unit["item"]
        item_id = unit["item_id"]
        bam_spec = unit["bam_spec"]
        sample_name = unit["sample_name"]
        ref_id = unit["ref_fasta_id"]
        is_paired = bool(unit["paired"])
        fasta_path = _resolve_fasta_path(ref_id, references)
        primary_aln_path = Path(bam_spec.split("|", 1)[0].split(":", 1)[0])

        # Resolve per-item BED (with C06-D4 PRJNA754686 10-SRR -> 4-col MOESM10 routing)
        raw_bed = item.get("bed_path")
        dest_s = str(item.get("dest") or "")
        if cohort.dataset_id == "C06-D4" and (
            dest_s.startswith(C06D4_PRJNA754686_DEST_PREFIX) or "SRR154615" in item_id
        ):
            raw_bed = str(C06D4_MOESM10_BED)
        bed_path = _resolve_bed_path(str(raw_bed) if raw_bed else None, prestage_dir)
        unit_aln_paths = _extract_bam_spec_paths(bam_spec)
        if bed_path is not None and bed_path.is_file():
            bed_path = harmonize_bed_for_reference(
                bed_path,
                fasta_path=fasta_path,
                study_root=_study_root,
                alignment_paths=unit_aln_paths,
            )
        bed8_valid = bed_path is not None and validate_bed8_for_amplicon(bed_path)

        explicit_region = str(item.get("region") or "").strip() or None
        region: str | None = None
        wgs_modern_spans: list[tuple[str, str]] | None = None
        wgs_arm_a_spans: list[tuple[str, str]] | None = None
        wgs_stratum3_spans: list[tuple[str, str]] | None = None
        non_wgs_idxstats_spans: list[tuple[str, str]] | None = None
        non_wgs_subarm_spans: list[tuple[str, str]] | None = None

        if bed_path is None:
            if explicit_region is not None:
                region = explicit_region
            elif is_wgs:
                # Restrict 24-contig expansion STRICTLY to is_wgs, deriving naming from ref_fasta_id
                wgs_modern_spans = get_contig_spans_for_ref(ref_id, mode="primary24", fasta_path=fasta_path)
                wgs_stratum3_spans = get_contig_spans_for_ref(ref_id, mode="stratum3", fasta_path=fasta_path)
                # Pin 5-dataset selective full-autosome Arm A, enforcing ref_fasta_id equality on C03-D1
                is_selective_arm_a = (
                    cohort.dataset_id in SELECTIVE_FULL_AUTOSOME_ARM_A_DATASETS
                    and (cohort.dataset_id != "C03-D1" or (is_paired and ref_id == "GRCh38_GIABv3"))
                )
                wgs_arm_a_spans = (
                    get_contig_spans_for_ref(ref_id, mode="autosome22", fasta_path=fasta_path)
                    if is_selective_arm_a
                    else list(wgs_stratum3_spans)
                )
                region = wgs_modern_spans[0][1]
            else:
                # Non-WGS BED-less cohorts NEVER expand to non-primary/decoy contigs: use canonical primary contigs when staged
                covered = discover_nonempty_idxstats_contigs(primary_aln_path, fasta_path=fasta_path)
                if len(covered) == 1:
                    region = f"{covered[0][0]}:1-{covered[0][1]}"
                elif len(covered) > 1:
                    non_wgs_idxstats_spans = [(ctg, f"{ctg}:1-{clen}") for ctg, clen in covered]
                    region = non_wgs_idxstats_spans[0][1]
                    if len(non_wgs_idxstats_spans) > 3:
                        stratum_set = set(
                            HS37D5_STRATUM_3_CONTIGS if is_grch37_ref(ref_id) else GRCH38_STRATUM_3_CONTIGS
                        )
                        stratum_hits = [sp for sp in non_wgs_idxstats_spans if sp[0] in stratum_set]
                        non_wgs_subarm_spans = stratum_hits if stratum_hits else non_wgs_idxstats_spans[:3]
                    else:
                        non_wgs_subarm_spans = non_wgs_idxstats_spans
                else:
                    default_span = DEFAULT_CONTIG_SPAN_BY_REF.get(
                        ref_id,
                        "1:1-249250621" if is_grch37_ref(ref_id) else "chr1:1-248956422",
                    )
                    region = default_span

        base_extra: list[str] = []
        if is_crispr:
            cut_site = str(item.get("crispr_cut_site") or "1000500")
            flank = str(item.get("crispr_flank") or "50")
            base_extra.extend(["-J", cut_site, "-j", flank])
        if is_rna_var:
            base_extra.append("-U")

        mode_label = "splicing" if is_splice else ("somatic" if is_paired else "simple")
        out_ext = ".splice.tsv" if is_splice else ".vcf.gz"

        def _make_invocation(
            *,
            arm_id: str,
            exec_bin: Path,
            out_file: Path,
            stats_file: Path,
            compat: str | None = None,
            preset: str | None = None,
            amplicon_spec: str | None = None,
            single_primer: bool = False,
            splice_mode: bool = False,
            pileup_mode: bool = False,
            pileup_sort: bool = False,
            emit_intermediate: bool = False,
            column_header: bool = False,
            index_kind: str | None = "tbi",
            extra_args: Sequence[str] = (),
            expected_unsupported: bool = False,
            inv_mode: str = mode_label,
            notes: str = "",
            is_wgs_sv_arm_a: bool = False,
            shard_spans: list[tuple[str, str]] | None = None,
            shard_ext: str = out_ext,
            bed_path_override: Path | None = None,
        ) -> ArmInvocation:
            eff_bed = bed_path_override if bed_path_override is not None else bed_path
            eff_bed8 = (
                validate_bed8_for_amplicon(eff_bed)
                if bed_path_override is not None
                else bed8_valid
            )
            eff_spans = shard_spans if (eff_bed is None and explicit_region is None) else None
            if eff_spans and len(eff_spans) >= 2:
                shards: list[ArmInvocation] = []
                for ctg, ctg_span in eff_spans:
                    sh_out = out_base / f"{item_id}.{arm_id}.shard_{ctg}{shard_ext}"
                    sh_stats = stats_base / f"{item_id}.{arm_id}.shard_{ctg}.stats.json"
                    sh_argv = _assemble_vardictrust_argv(
                        bin_path=exec_bin,
                        fasta_path=fasta_path,
                        bam_spec=bam_spec,
                        sample_name=sample_name,
                        out_path=sh_out,
                        stats_json_path=sh_stats,
                        compat=compat,
                        preset=preset,
                        bed_path=None,
                        bed8_valid=False,
                        region=ctg_span,
                        amplicon_spec=None,
                        single_primer=False,
                        splice_mode=splice_mode,
                        pileup_mode=pileup_mode,
                        pileup_sort=pileup_sort,
                        emit_intermediate=emit_intermediate,
                        column_header=column_header,
                        index_kind=index_kind,
                        extra_args=extra_args,
                        arm_id=arm_id,
                        is_wgs_sv_arm_a=is_wgs_sv_arm_a,
                    )
                    shards.append(
                        ArmInvocation(
                            arm_id=arm_id,
                            dataset_id=cohort.dataset_id,
                            item_id=item_id,
                            argv=sh_argv,
                            out_path=sh_out,
                            stats_json_path=sh_stats,
                            expected_unsupported=expected_unsupported,
                            mode=inv_mode,
                            ref_fasta_id=ref_id,
                            notes=f"{notes} [shard {ctg}]",
                            contig=ctg,
                        )
                    )
                parent_argv = _assemble_vardictrust_argv(
                    bin_path=exec_bin,
                    fasta_path=fasta_path,
                    bam_spec=bam_spec,
                    sample_name=sample_name,
                    out_path=out_file,
                    stats_json_path=stats_file,
                    compat=compat,
                    preset=preset,
                    bed_path=None,
                    bed8_valid=False,
                    region=eff_spans[0][1],
                    amplicon_spec=None,
                    single_primer=False,
                    splice_mode=splice_mode,
                    pileup_mode=pileup_mode,
                    pileup_sort=pileup_sort,
                    emit_intermediate=emit_intermediate,
                    column_header=column_header,
                    index_kind=index_kind,
                    extra_args=extra_args,
                    arm_id=arm_id,
                    is_wgs_sv_arm_a=is_wgs_sv_arm_a,
                )
                return ArmInvocation(
                    arm_id=arm_id,
                    dataset_id=cohort.dataset_id,
                    item_id=item_id,
                    argv=parent_argv,
                    out_path=out_file,
                    stats_json_path=stats_file,
                    expected_unsupported=expected_unsupported,
                    mode=inv_mode,
                    ref_fasta_id=ref_id,
                    notes=notes,
                    contig_shards=tuple(shards),
                )

            single_region = eff_spans[0][1] if (eff_spans and len(eff_spans) == 1) else region
            single_ctg = eff_spans[0][0] if (eff_spans and len(eff_spans) == 1) else None
            argv = _assemble_vardictrust_argv(
                bin_path=exec_bin,
                fasta_path=fasta_path,
                bam_spec=bam_spec,
                sample_name=sample_name,
                out_path=out_file,
                stats_json_path=stats_file,
                compat=compat,
                preset=preset,
                bed_path=eff_bed,
                bed8_valid=eff_bed8,
                region=single_region if eff_bed is None else None,
                amplicon_spec=amplicon_spec,
                single_primer=single_primer,
                splice_mode=splice_mode,
                pileup_mode=pileup_mode,
                pileup_sort=pileup_sort,
                emit_intermediate=emit_intermediate,
                column_header=column_header,
                index_kind=index_kind,
                extra_args=extra_args,
                arm_id=arm_id,
                is_wgs_sv_arm_a=is_wgs_sv_arm_a,
            )
            return ArmInvocation(
                arm_id=arm_id,
                dataset_id=cohort.dataset_id,
                item_id=item_id,
                argv=argv,
                out_path=out_file,
                stats_json_path=stats_file,
                expected_unsupported=expected_unsupported,
                mode=inv_mode,
                ref_fasta_id=ref_id,
                notes=notes,
                contig=single_ctg,
            )

        # 1. Arm A: --compat=vardictjava (C05-D3 paired 8-col amplicon VCF -> expected_unsupported=True)
        arm_a_unsupported = cohort.dataset_id == "C05-D3"
        invocations.append(
            _make_invocation(
                arm_id="Arm_A",
                exec_bin=bin_p,
                out_file=out_base / f"{item_id}.Arm_A{out_ext}",
                stats_file=stats_base / f"{item_id}.Arm_A.stats.json",
                compat="vardictjava",
                amplicon_spec="10:0.95" if (cohort.claim_id in ("C05", "C06") and bed8_valid) else None,
                single_primer=is_spe and bed8_valid,
                splice_mode=is_splice,
                index_kind="tbi",
                extra_args=base_extra,
                expected_unsupported=arm_a_unsupported,
                notes="VarDictJava v1.8.3 parity baseline"
                + (" (paired amplicon VCF unsupported in parity mode)" if arm_a_unsupported else ""),
                is_wgs_sv_arm_a=is_wgs,
                shard_spans=wgs_arm_a_spans if is_wgs else non_wgs_subarm_spans,
            )
        )

        # 2. Arm B1: --compat=off
        invocations.append(
            _make_invocation(
                arm_id="Arm_B1",
                exec_bin=bin_p,
                out_file=out_base / f"{item_id}.Arm_B1{out_ext}",
                stats_file=stats_base / f"{item_id}.Arm_B1.stats.json",
                compat="off",
                amplicon_spec="10:0.95" if (cohort.claim_id in ("C05", "C06") and bed8_valid) else None,
                single_primer=is_spe and bed8_valid,
                splice_mode=is_splice,
                index_kind="tbi",
                extra_args=base_extra,
                notes="Full 57-switch CompatProfile (--compat=off)",
                shard_spans=wgs_modern_spans if is_wgs else non_wgs_idxstats_spans,
            )
        )

        # 3. Arm B1_gateG (Issue #185 ephemeral study-pre-vcf-audit overlay)
        #    Item 2a: Scoped on WGS to the 3-contig stratum (chr1,chr21,chr22 / 1,21,22)
        #    matching SubArm_* ablations & 3-contig Arm_A, unless 24-contig outputs already exist on disk.
        if gate_g_bin is not None or gate_g_mask is not None:
            gg_bin = Path(gate_g_bin) if gate_g_bin is not None else bin_p
            gg_extra = list(base_extra)
            if gate_g_mask:
                gg_extra.append(f"--pre-vcf-gate-mask={gate_g_mask}")
            gg_preserve_24 = is_wgs and _has_completed_full_wgs_arm_on_disk(
                out_base=out_base,
                stats_base=stats_base,
                item_id=item_id,
                arm_id="Arm_B1_gateG",
                out_ext=out_ext,
                full_wgs_spans=wgs_modern_spans,
                stratum3_spans=wgs_stratum3_spans,
            )
            invocations.append(
                _make_invocation(
                    arm_id="Arm_B1_gateG",
                    exec_bin=gg_bin,
                    out_file=out_base / f"{item_id}.Arm_B1_gateG{out_ext}",
                    stats_file=stats_base / f"{item_id}.Arm_B1_gateG.stats.json",
                    compat="off",
                    amplicon_spec="10:0.95" if (cohort.claim_id in ("C05", "C06") and bed8_valid) else None,
                    single_primer=is_spe and bed8_valid,
                    splice_mode=is_splice,
                    index_kind="tbi",
                    extra_args=gg_extra,
                    notes=f"Issue #185 Gate G pre-VCF audit (mask={gate_g_mask or 'all'})",
                    shard_spans=(
                        (wgs_modern_spans if gg_preserve_24 else wgs_stratum3_spans)
                        if is_wgs
                        else non_wgs_idxstats_spans
                    ),
                )
            )

        # 4. Arm B2: verbatim Config::from_preset (preset=None + --compat=off on C09/C10/C17 & non-BED8 unless in available_presets)
        b2_preset = _select_arm_b2_preset(
            cohort,
            bed8_valid=bed8_valid,
            available_presets=available_presets,
        )
        b2_extra = list(base_extra)
        invocations.append(
            _make_invocation(
                arm_id="Arm_B2",
                exec_bin=bin_p,
                out_file=out_base / f"{item_id}.Arm_B2{out_ext}",
                stats_file=stats_base / f"{item_id}.Arm_B2.stats.json",
                compat=None if b2_preset is not None else "off",
                preset=b2_preset,
                amplicon_spec="10:0.95" if (b2_preset == "amplicon" and bed8_valid) else None,
                single_primer=is_spe and bed8_valid,
                splice_mode=is_splice,
                index_kind="tbi",
                extra_args=b2_extra,
                notes=f"Verbatim Config::from_preset ({b2_preset or 'preset=None --compat=off'})",
                shard_spans=wgs_modern_spans if is_wgs else non_wgs_idxstats_spans,
            )
        )

        # 5. Arm B2_cal: calibrated arm with =-attached --hotspot=, --orientation-bias=, --noise-model=
        #    Item 2b: Scope ANY WGS cohort where Arm_B2_cal differs from Arm_B2 ONLY by
        #    --noise-model=0.005 (e.g. C11-D2 Ultima, C11-D3, C15/C16/HPC-8/HPC-9 long-read) to
        #    the 3-contig stratum (chr1,chr21,chr22 / 1,21,22) unless 24-contig outputs already
        #    exist on disk, while keeping full 24 contigs whenever --hotspot=*,
        #    --orientation-bias=*, or --vcf-all-alleles is present (or Arm_B2_cal == Arm_B2).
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

        cal_scope_stratum3 = (
            is_wgs
            and _is_nm005_only_cal_extra(cal_extra, b2_extra)
            and not _has_completed_full_wgs_arm_on_disk(
                out_base=out_base,
                stats_base=stats_base,
                item_id=item_id,
                arm_id="Arm_B2_cal",
                out_ext=out_ext,
                full_wgs_spans=wgs_modern_spans,
                stratum3_spans=wgs_stratum3_spans,
            )
        )
        invocations.append(
            _make_invocation(
                arm_id="Arm_B2_cal",
                exec_bin=bin_p,
                out_file=out_base / f"{item_id}.Arm_B2_cal{out_ext}",
                stats_file=stats_base / f"{item_id}.Arm_B2_cal.stats.json",
                compat=None if b2_preset is not None else "off",
                preset=b2_preset,
                amplicon_spec="10:0.95" if (b2_preset == "amplicon" and bed8_valid) else None,
                single_primer=is_spe and bed8_valid,
                splice_mode=is_splice,
                index_kind="tbi",
                extra_args=cal_extra,
                notes="Calibrated study arm (=-attached hotspot/orientation-bias/noise-model)",
                shard_spans=(
                    (wgs_stratum3_spans if cal_scope_stratum3 else wgs_modern_spans)
                    if is_wgs
                    else non_wgs_idxstats_spans
                ),
            )
        )

        if not include_subarms:
            # Still emit Arm SoC below when filtered for Arm_SoC with include_subarms=False
            pass
        else:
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
                # lib.rs:6335-6351: --pileup-sort is supported ONLY in Simple pileup mode
                # (single BAM, no -a/-sp/8-col amplicon BED, no -i/--splice). Never emit
                # on paired somatic cohorts (e.g. C12-D4), Amplicon, or Splicing cohorts.
                if not is_paired and "|" not in bam_spec and not bed8_valid and not is_splice:
                    subarm_specs.append(
                        {
                            "id": "SubArm_pileup_sort",
                            "extra": [],
                            "pileup_mode": True,
                            "pileup_sort": True,
                            "emit_intermediate": True,
                            "ext": ".pileup.var",
                            "index_kind": None,
                            "note": "Issue #211 --emit-intermediate -p --pileup-sort (Simple mode only; index suppressed)",
                        }
                    )
                subarm_specs.append(
                    {
                        "id": "SubArm_header_h",
                        "extra": [],
                        "emit_intermediate": True,
                        "column_header": True,
                        "ext": ".header.var",
                        "index_kind": None,
                        "note": "Intermediate -h header check (index suppressed)",
                    }
                )
                if not is_splice:
                    subarm_specs.append(
                        {
                            "id": "SubArm_csi",
                            "extra": [],
                            "index_kind": "csi",
                            "note": "CSI index twin (--csi without --tbi)",
                        }
                    )

            for sa in subarm_specs:
                sa_id = str(sa["id"])
                sa_ext = str(sa.get("ext", out_ext))
                sa_is_inter = bool(sa.get("emit_intermediate", False) or sa.get("pileup_mode", False))
                invocations.append(
                    _make_invocation(
                        arm_id=sa_id,
                        exec_bin=bin_p,
                        out_file=out_base / f"{item_id}.{sa_id}{sa_ext}",
                        stats_file=stats_base / f"{item_id}.{sa_id}.stats.json",
                        compat="off",
                        amplicon_spec="10:0.95" if (cohort.claim_id in ("C05", "C06") and bed8_valid) else None,
                        single_primer=is_spe and bed8_valid,
                        splice_mode=is_splice,
                        pileup_mode=bool(sa.get("pileup_mode", False)),
                        pileup_sort=bool(sa.get("pileup_sort", False)),
                        emit_intermediate=bool(sa.get("emit_intermediate", False)),
                        column_header=bool(sa.get("column_header", False)),
                        index_kind=sa.get("index_kind", "tbi"),
                        extra_args=[*base_extra, *sa["extra"]],
                        inv_mode="pileup" if sa.get("pileup_mode") else mode_label,
                        notes=str(sa["note"]),
                        shard_spans=(
                            None
                            if sa_is_inter
                            else (wgs_stratum3_spans if is_wgs else non_wgs_subarm_spans)
                        ),
                        shard_ext=sa_ext,
                    )
                )

            # 7. UC-1..UC-14 Hybrid 2A + 2C parameter-tuning grid
            for uc_id in cohort.usecase_id_tuple:
                for grid_label, grid_flags in USECASE_TUNING_GRIDS.get(uc_id, ()):
                    uc_arm_id = f"{uc_id}_{grid_label}"
                    uc_base_extra = (
                        [tok for i, tok in enumerate(base_extra) if tok != "-j" and (i == 0 or base_extra[i - 1] != "-j")]
                        if "-j" in grid_flags
                        else list(base_extra)
                    )
                    invocations.append(
                        _make_invocation(
                            arm_id=uc_arm_id,
                            exec_bin=bin_p,
                            out_file=out_base / f"{item_id}.{uc_arm_id}{out_ext}",
                            stats_file=stats_base / f"{item_id}.{uc_arm_id}.stats.json",
                            compat=None if b2_preset is not None else "off",
                            preset=b2_preset,
                            amplicon_spec="10:0.95" if (b2_preset == "amplicon" and bed8_valid) else None,
                            single_primer=is_spe and bed8_valid,
                            splice_mode=is_splice,
                            index_kind="tbi",
                            extra_args=[*uc_base_extra, *grid_flags],
                            notes=f"{uc_id} Hybrid 2A+2C LOSO tuning grid ({grid_label})",
                            shard_spans=wgs_stratum3_spans if is_wgs else non_wgs_subarm_spans,
                        )
                    )

        if is_long_read and (
            include_subarms
            or (
                allowed_arms is not None
                and ("SubArm_methylation" in allowed_arms or "SubArms" in allowed_arms)
            )
        ):
            dmr_bed_override = (
                harmonize_bed_for_reference(
                    C15_C16_METHYLATION_DMR_BED,
                    fasta_path=fasta_path,
                    study_root=_study_root,
                    alignment_paths=unit_aln_paths,
                )
                if (
                    bed_path is None
                    and explicit_region is None
                    and not is_grch37_ref(ref_id)
                    and C15_C16_METHYLATION_DMR_BED.is_file()
                )
                else None
            )
            invocations.append(
                _make_invocation(
                    arm_id="SubArm_methylation",
                    exec_bin=bin_p,
                    out_file=out_base / f"{item_id}.SubArm_methylation{out_ext}",
                    stats_file=stats_base / f"{item_id}.SubArm_methylation.stats.json",
                    compat=None if b2_preset is not None else "off",
                    preset=b2_preset,
                    index_kind="tbi",
                    extra_args=[*base_extra, "--methylation"],
                    notes="Scoped <=2Mb DMR + CpG-island cis-CpG methylation sub-arm (<=20kb intervals avoiding MAX_STACK_CPGS=1024 overflow)",
                    shard_spans=None,
                    bed_path_override=dmr_bed_override,
                )
            )

        # 8. Published-first Arm SoC descriptor (<= 2 Mb-only local external callers wired to soc_local_wrappers)
        local_soc = SOC_LOCAL_2MB_CALLERS.get(cohort.dataset_id) or SOC_LOCAL_2MB_CALLERS.get(cohort.claim_id)
        if local_soc is not None:
            tool_name, soc_note = local_soc
            soc_out = local_soc_output_path(soc_base, item_id, tool_name)
            soc_stats = stats_base / f"{item_id}.Arm_SoC_{tool_name}.stats.json"
            soc_bed = (
                harmonize_bed_for_reference(
                    C15_C16_METHYLATION_DMR_BED,
                    fasta_path=fasta_path,
                    study_root=_study_root,
                    alignment_paths=unit_aln_paths,
                )
                if (
                    tool_name == "ont-modkit"
                    and bed_path is None
                    and explicit_region is None
                    and not is_grch37_ref(ref_id)
                    and C15_C16_METHYLATION_DMR_BED.is_file()
                )
                else bed_path
            )
            soc_argv = build_local_soc_wrapper_argv(
                tool_name=tool_name,
                bam_spec=bam_spec,
                fasta_path=fasta_path,
                out_path=soc_out,
                stats_json_path=soc_stats,
                dataset_id=cohort.dataset_id,
                bed_path=soc_bed,
                region=region if soc_bed is None else None,
                paired=bool(item.get("paired", True)),
                cut_site=str(item.get("crispr_cut_site") or "") or None if is_crispr else None,
                flank=str(item.get("crispr_flank") or "") or None if is_crispr else None,
                phased_vcf=item.get("phased_vcf"),
                scan_cache_dir=_study_root / "tmp" / "msisensor_scan_cache",
            )
            invocations.append(
                ArmInvocation(
                    arm_id=f"Arm_SoC_{tool_name}",
                    dataset_id=cohort.dataset_id,
                    item_id=item_id,
                    argv=soc_argv,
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
    if resolved_bed is not None and resolved_bed.is_file():
        resolved_bed = harmonize_bed_for_reference(
            resolved_bed,
            fasta_path=fasta_path,
            study_root=_study_root,
            alignment_paths=_extract_bam_spec_paths(bam_spec),
        )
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
